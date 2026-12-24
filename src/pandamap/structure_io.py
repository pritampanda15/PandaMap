"""
Reading structure files, separate protein + ligand docking files, and choosing
the ligand.

Parsers for PDB, mmCIF, PDBQT, SDF/MOL (V2000 & V3000) and Tripos MOL2,
separate receptor + ligand merging (single pose & multi-pose docking ensembles),
the list of HETATM groups that are never the ligand of interest, and the rules
for selecting one ligand residue.
"""
import copy
import io
import logging
import os
import re
import tempfile
from collections import defaultdict

import numpy as np
from Bio.PDB import PDBParser, MMCIFParser, PDBIO
from Bio.PDB.Atom import Atom
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure

from .ligand_charges import parse_formal_charge_token

logger = logging.getLogger("pandamap")

LIGAND_FILE_EXTENSIONS = ('.pdbqt', '.pdb', '.ent', '.cif', '.mmcif', '.sdf', '.mol', '.mol2')

_TWO_LETTER_ELEMENTS = {
    'CL', 'BR', 'FE', 'ZN', 'MG', 'MN', 'CA', 'CU', 'CO', 'NI', 'NA', 'LI',
    'SE', 'SI', 'AS', 'AL', 'CD', 'HG', 'PT', 'PD', 'AU', 'AG', 'SR', 'BA',
    'RU', 'MO',
}

# Biological & medicinal-chemistry metal ions recognized across crystal and
# docking workflows (PDB, mmCIF, PDBQT, SDF, MOL2).
METAL_ELEMENTS = frozenset({
    'MG', 'ZN', 'CA', 'FE', 'MN', 'CU', 'NA', 'K', 'LI', 'CO', 'NI',
    'CD', 'HG', 'PT', 'PD', 'RU', 'MO', 'V', 'W', 'SR', 'BA',
})

# Porphyrin / heme cofactors whose central metal ion mediates ligand binding
# (e.g., CYP450, IDO1, nitric oxide synthase, myoglobin, peroxidases).
HEME_RESNAMES = frozenset({
    'HEM', 'HEC', 'HEA', 'HEB', 'HDD', 'DDH', 'SRM', 'FDE', 'HAS', 'HEO',
    'DHE', 'VER', 'CLN', 'CLA', 'BCL',
})

# Multi-atom metalloprotein cofactors deprioritized behind real small-molecule
# ligands during auto-selection (still selectable explicitly via --ligand).
METAL_COFACTOR_RESNAMES = HEME_RESNAMES | frozenset({
    'SF4', 'FES', 'F3S', 'CLF', 'B12', 'CNC', 'CBL', 'COH', 'F43', 'MGD', 'MOS',
})

# AutoDock4Zn tetrahedral zinc pseudo-atom types stripped during PDBQT parsing.
_PDBQT_PSEUDO_TYPES = frozenset({'TZ', 'LP', 'DU'})


def is_ligand_file(value):
    """True when ``value`` is an existing file with a supported ligand extension."""
    if not value or not isinstance(value, str):
        return False
    return (os.path.isfile(value)
            and os.path.splitext(value)[1].lower() in LIGAND_FILE_EXTENSIONS)


def _norm_element(raw, pdbqt=False):
    """Normalize element / Sybyl / AutoDock atom type string to PDB element."""
    s = (raw or '').strip()
    if not s:
        return 'C'
    # Strip Sybyl dot suffix (e.g. 'C.ar' -> 'C', 'N.pl3' -> 'N', 'O.co2' -> 'O')
    if '.' in s:
        s = s.split('.', 1)[0]
    u = s.upper()
    if pdbqt and u in _PDBQT_ELEMENT_MAP:
        return _PDBQT_ELEMENT_MAP[u]
    alpha = ''.join(ch for ch in u if ch.isalpha())
    if not alpha:
        return 'C'
    if len(alpha) >= 2 and alpha[:2] in _TWO_LETTER_ELEMENTS:
        return alpha[:2]
    return alpha[0]


def _make_unique_atom_names(elements, raw_names=None):
    """Ensure every ligand atom has a valid unique <=4-char PDB atom name."""
    seen = set()
    counters = {}
    out = []
    for idx, el in enumerate(elements):
        el_clean = (el or 'C').strip().upper()
        cand = ''
        if raw_names is not None and idx < len(raw_names):
            rn = re.sub(r'[^A-Za-z0-9]', '', (raw_names[idx] or '').strip())
            if rn and len(rn) <= 4 and rn.upper() not in seen:
                cand = rn.upper()
        if not cand:
            base = el_clean[:2] if len(el_clean) == 2 else el_clean[:1]
            n = counters.get(base, 0) + 1
            while True:
                cand = f"{base}{n}"
                if len(cand) > 4:
                    cand = f"{base[:1]}{n}"[:4]
                if cand.upper() not in seen:
                    counters[base] = n
                    break
                n += 1
        seen.add(cand.upper())
        out.append(cand)
    return out


_V2000_CHARGE_MAP = {1: 3, 2: 2, 3: 1, 5: -1, 6: -2, 7: -3}


def _parse_sdf_poses(path):
    """Zero-dependency pure-Python parser for V2000 and V3000 SDF/MOL files."""
    with open(path, 'r', encoding='utf-8', errors='replace') as fh:
        content = fh.read()
    blocks = [b for b in content.split('$$$$') if b.strip()]
    if not blocks:
        raise ValueError(f"No molecule records found in SDF/MOL file: {path}")

    poses = []
    for pidx, raw_blk in enumerate(blocks, 1):
        # Strip the single newline immediately following the previous '$$$$' delimiter
        # while preserving a legitimate blank molecule title on line 1.
        blk = raw_blk
        if pidx > 1:
            if blk.startswith('\r\n'):
                blk = blk[2:]
            elif blk.startswith('\n'):
                blk = blk[1:]
        lines = blk.splitlines()
        if len(lines) < 4:
            continue
        mol_title = lines[0].strip()
        counts_line = lines[3]
        atoms = []
        atom_charges = []

        if 'V3000' in counts_line or any('M  V30 BEGIN ATOM' in ln for ln in lines[:12]):
            in_atom = False
            for ln in lines:
                if 'M  V30 BEGIN ATOM' in ln:
                    in_atom = True
                    continue
                if 'M  V30 END ATOM' in ln:
                    in_atom = False
                    break
                if in_atom and ln.startswith('M  V30'):
                    parts = ln[6:].split()
                    if len(parts) >= 6:
                        el = _norm_element(parts[1])
                        x, y, z = float(parts[2]), float(parts[3]), float(parts[4])
                        chg = 0
                        for tok in parts[6:]:
                            if tok.upper().startswith('CHG='):
                                chg = parse_formal_charge_token(tok.split('=', 1)[1])
                                break
                        atoms.append((el, x, y, z, None))
                        atom_charges.append(chg)
        else:
            try:
                n_atoms = int(counts_line[0:3].strip())
            except ValueError:
                parts = counts_line.split()
                n_atoms = int(parts[0]) if parts else 0
            for ln in lines[4:4 + n_atoms]:
                chg = 0
                if len(ln) < 34:
                    parts = ln.split()
                    if len(parts) >= 4:
                        x, y, z, el = float(parts[0]), float(parts[1]), float(parts[2]), _norm_element(parts[3])
                        if len(parts) >= 6:
                            try:
                                chg = _V2000_CHARGE_MAP.get(int(parts[5]), 0)
                            except ValueError:
                                chg = 0
                        atoms.append((el, x, y, z, None))
                        atom_charges.append(chg)
                else:
                    x = float(ln[0:10])
                    y = float(ln[10:20])
                    z = float(ln[20:30])
                    el = _norm_element(ln[31:34])
                    if len(ln) >= 39:
                        try:
                            chg = _V2000_CHARGE_MAP.get(int(ln[36:39].strip() or '0'), 0)
                        except ValueError:
                            chg = 0
                    atoms.append((el, x, y, z, None))
                    atom_charges.append(chg)

            # Per CTfile V2000 spec, M  CHG property lines supersede atom-block charge codes.
            m_chg_entries = []
            for ln in lines[4 + n_atoms:]:
                if ln.startswith('M  END'):
                    break
                if ln.startswith('M  CHG'):
                    parts = ln[6:].split()
                    if parts:
                        try:
                            n_pairs = int(parts[0])
                        except ValueError:
                            n_pairs = (len(parts) - 1) // 2
                        for p in range(n_pairs):
                            i_tok = 1 + 2 * p
                            if i_tok + 1 < len(parts):
                                try:
                                    aidx = int(parts[i_tok]) - 1
                                    achg = int(parts[i_tok + 1])
                                    m_chg_entries.append((aidx, achg))
                                except ValueError:
                                    pass
            if m_chg_entries:
                atom_charges = [0] * len(atoms)
                for aidx, achg in m_chg_entries:
                    if 0 <= aidx < len(atom_charges):
                        atom_charges[aidx] = achg

        if not atoms:
            continue

        # Parse optional SD data properties (e.g. docking score / Vina affinity)
        props = {}
        dock_score = None
        i_ln = 0
        while i_ln < len(lines):
            m = re.match(r'^>\s*<([^>]+)>', lines[i_ln].strip())
            if m and i_ln + 1 < len(lines):
                key = m.group(1).strip()
                val = lines[i_ln + 1].strip()
                props[key] = val
                kl = key.lower()
                if dock_score is None and any(t in kl for t in ('affinity', 'vina', 'docking_score', 'score', 'smina')):
                    try:
                        dock_score = float(val.split()[0])
                    except ValueError:
                        pass
                i_ln += 2
            else:
                i_ln += 1

        names = _make_unique_atom_names([a[0] for a in atoms])
        atom_recs = [
            {'name': names[k], 'element': atoms[k][0],
             'coord': np.array([atoms[k][1], atoms[k][2], atoms[k][3]], dtype=float),
             'bfactor': 0.0, 'occupancy': 1.0,
             'formal_charge': atom_charges[k] if k < len(atom_charges) else 0}
            for k in range(len(atoms))
        ]
        resname = 'LIG'
        if mol_title and re.fullmatch(r'[A-Za-z0-9]{1,3}', mol_title) and mol_title.upper() not in WATER_RESNAMES:
            resname = mol_title.upper()
        poses.append({
            'pose': pidx,
            'title': mol_title or f"pose_{pidx}",
            'resname': resname,
            'atoms': atom_recs,
            'docking_score': dock_score,
            'properties': props,
        })

    if not poses:
        raise ValueError(f"Could not read any atoms from SDF/MOL file: {path}")
    return poses


def _parse_mol2_poses(path):
    """Zero-dependency pure-Python parser for single- or multi-pose Tripos MOL2 files."""
    with open(path, 'r', encoding='utf-8', errors='replace') as fh:
        content = fh.read()
    chunks = content.split('@<TRIPOS>MOLECULE')
    poses = []
    for pidx, chunk in enumerate(chunks[1:], 1):
        lines = chunk.splitlines()
        mol_title = lines[0].strip() if lines else ''
        in_atom = False
        atoms = []
        raw_names = []
        resname = None
        for ln in lines[1:]:
            s = ln.strip()
            if s.startswith('@<TRIPOS>'):
                in_atom = (s == '@<TRIPOS>ATOM')
                continue
            if in_atom and s:
                parts = s.split()
                if len(parts) >= 6:
                    sybyl_raw = parts[5].strip()
                    sybyl_base = sybyl_raw.split('.', 1)[0].strip().upper()
                    if sybyl_base in ('LP', 'DU', 'DUMMY'):
                        continue
                    aname = parts[1]
                    x, y, z = float(parts[2]), float(parts[3]), float(parts[4])
                    el = _norm_element(sybyl_raw, pdbqt=False)
                    fchg = 1 if sybyl_raw.lower() == 'n.4' else 0
                    if len(parts) >= 8 and resname is None:
                        cand_r = re.sub(r'[^A-Za-z0-9]', '', parts[7])[:3].upper()
                        if cand_r and cand_r not in WATER_RESNAMES:
                            resname = cand_r
                    atoms.append((el, x, y, z, fchg, sybyl_raw))
                    raw_names.append(aname)
        if not atoms:
            continue
        names = _make_unique_atom_names([a[0] for a in atoms], raw_names)
        atom_recs = [
            {'name': names[k], 'element': atoms[k][0],
             'coord': np.array([atoms[k][1], atoms[k][2], atoms[k][3]], dtype=float),
             'bfactor': 0.0, 'occupancy': 1.0,
             'formal_charge': atoms[k][4],
             'sybyl_type': atoms[k][5]}
            for k in range(len(atoms))
        ]
        poses.append({
            'pose': pidx,
            'title': mol_title or f"pose_{pidx}",
            'resname': resname or 'LIG',
            'atoms': atom_recs,
            'docking_score': None,
            'properties': {},
        })
    if not poses:
        raise ValueError(f"No @<TRIPOS>ATOM records found in MOL2 file: {path}")
    return poses


def _extract_pdbqt_vina_scores(path):
    """Extract per-pose REMARK VINA RESULT affinities (kcal/mol) if present."""
    scores = []
    with open(path, 'r', encoding='utf-8', errors='replace') as fh:
        for line in fh:
            if line.startswith('REMARK VINA RESULT:'):
                parts = line.split()
                if len(parts) >= 4:
                    try:
                        scores.append(float(parts[3]))
                    except ValueError:
                        pass
    return scores


def parse_ligand_poses(ligand_file, resname_override=None):
    """
    Parse one or more ligand poses from a standalone ligand file
    (``.pdbqt``, ``.pdb``, ``.ent``, ``.cif``, ``.mmcif``, ``.sdf``,
    ``.mol``, or ``.mol2``).

    Returns a list of pose dicts:
    ``{'pose': int (1-based), 'title': str, 'resname': str, 'atoms': [...],
       'docking_score': float|None, 'properties': dict}``.
    """
    if not os.path.isfile(ligand_file):
        raise FileNotFoundError(f"Ligand file not found: {ligand_file}")
    ext = os.path.splitext(ligand_file)[1].lower()

    if ext in ('.sdf', '.mol'):
        poses = _parse_sdf_poses(ligand_file)
    elif ext == '.mol2':
        poses = _parse_mol2_poses(ligand_file)
    else:
        vina_scores = _extract_pdbqt_vina_scores(ligand_file) if ext == '.pdbqt' else []
        struct = MultiFormatParser().parse_structure(ligand_file)
        models = list(struct.get_models())
        if not models:
            raise ValueError(f"No atoms could be read from ligand file: {ligand_file}")
        poses = []
        stem = os.path.splitext(os.path.basename(ligand_file))[0]
        for pidx, mod in enumerate(models, 1):
            all_atoms = [a for a in mod.get_atoms()
                         if a.get_parent().resname.strip().upper() not in WATER_RESNAMES]
            if not all_atoms:
                continue
            first_rn = all_atoms[0].get_parent().resname.strip().upper()
            resname = first_rn if (first_rn and first_rn not in ('UNL', 'UNK', '') and len(first_rn) <= 3) else (first_rn[:3] or 'LIG')
            els = [_norm_element(a.element or a.get_name()) for a in all_atoms]
            raw_names = [a.get_name().strip() for a in all_atoms]
            names = _make_unique_atom_names(els, raw_names)
            atom_recs = [
                {
                    'name': names[k],
                    'element': els[k],
                    'coord': np.asarray(all_atoms[k].coord, dtype=float),
                    'bfactor': float(all_atoms[k].get_bfactor()),
                    'occupancy': float(all_atoms[k].get_occupancy() if all_atoms[k].get_occupancy() is not None else 1.0),
                    'formal_charge': int(getattr(all_atoms[k], '_pandamap_charge', 0) or 0),
                    'sybyl_type': getattr(all_atoms[k], '_pandamap_sybyl', None),
                }
                for k in range(len(all_atoms))
            ]
            dscore = vina_scores[pidx - 1] if pidx - 1 < len(vina_scores) else None
            poses.append({
                'pose': pidx,
                'title': f"{stem}_pose{pidx}" if len(models) > 1 else stem,
                'resname': resname or 'LIG',
                'atoms': atom_recs,
                'docking_score': dscore,
                'properties': {},
            })
        if not poses:
            raise ValueError(f"No ligand atoms found in {ligand_file}")

    if resname_override:
        clean_rn = str(resname_override).strip().upper()[:3]
        for p in poses:
            p['resname'] = clean_rn
    return poses


def _choose_free_chain_id(model):
    used = {ch.id for ch in model.get_chains()}
    for cand in ('L', 'Z', 'X', 'Y') + tuple('ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789'):
        if cand not in used:
            return cand
    return 'L'


def _build_ligand_residue(pose_dict, resnum=999):
    """Build a BioPython HETATM Residue from a parsed ligand pose dict."""
    rname = (pose_dict.get('resname') or 'LIG').strip().upper()[:3]
    res = Residue((f'H_{rname}', int(resnum), ' '), rname, ' ')
    for idx, rec in enumerate(pose_dict['atoms'], 1):
        aname = rec['name']
        el = (rec['element'] or 'C').strip().upper()
        fullname = f" {aname:<3}" if len(aname) < 4 and len(el) == 1 else f"{aname:<4}"
        atom = Atom(
            name=aname,
            coord=np.asarray(rec['coord'], dtype=np.float32),
            bfactor=float(rec.get('bfactor', 0.0)),
            occupancy=float(rec.get('occupancy', 1.0)),
            altloc=' ',
            fullname=fullname,
            serial_number=idx,
            element=el,
        )
        fchg = int(rec.get('formal_charge', 0) or 0)
        if fchg != 0:
            atom._pandamap_charge = fchg
        if rec.get('sybyl_type'):
            atom._pandamap_sybyl = rec['sybyl_type']
        res.add(atom)
    return res


def merge_protein_ligand(protein_file, ligand_file, ligand_resname=None, pose=1, output_pdb=None):
    """
    Merge a separate protein structure (PDB, mmCIF/CIF, or PDBQT) and a
    separate ligand file (PDBQT, PDB, mmCIF, SDF/MOL, or MOL2) into a single
    BioPython ``Structure`` with the ligand placed as a collision-free HETATM
    residue on a dedicated chain.

    Parameters
    ----------
    protein_file : str
        Path to the receptor file (PDB, mmCIF/CIF, or PDBQT).
    ligand_file : str
        Path to the docked/separate ligand file.
    ligand_resname : str, optional
        Override the 3-letter ligand residue name (defaults to the ligand's
        own residue name or ``'LIG'``).
    pose : int
        1-based pose index when ``ligand_file`` contains multiple docked poses
        (default: 1).
    output_pdb : str, optional
        If provided, also write the merged complex to this PDB path.

    Returns
    -------
    tuple ``(structure, info_dict)`` where ``info_dict`` contains
    ``resname``, ``chain``, ``resnum``, ``pose``, ``n_poses``,
    ``docking_score``, ``title``, and ``pdb_path`` (if written).
    """
    prot_struct = MultiFormatParser().parse_structure(protein_file)
    prot_models = list(prot_struct.get_models())
    if not prot_models:
        raise ValueError(f"No atoms could be read from protein file: {protein_file}")
    model = prot_models[0]

    poses = parse_ligand_poses(ligand_file, resname_override=ligand_resname)
    if pose < 1 or pose > len(poses):
        raise ValueError(
            f"Requested ligand pose {pose}, but {ligand_file} contains {len(poses)} pose(s)."
        )
    chosen = poses[pose - 1]

    chain_id = _choose_free_chain_id(model)
    resnum = 999
    lig_chain = Chain(chain_id)
    lig_res = _build_ligand_residue(chosen, resnum=resnum)
    lig_chain.add(lig_res)
    model.add(lig_chain)

    pdb_written = None
    if output_pdb is not None:
        os.makedirs(os.path.dirname(os.path.abspath(output_pdb)), exist_ok=True)
        io_obj = PDBIO()
        io_obj.set_structure(prot_struct)
        io_obj.save(output_pdb)
        pdb_written = output_pdb

    info = {
        'resname': chosen['resname'],
        'chain': chain_id,
        'resnum': resnum,
        'pose': pose,
        'n_poses': len(poses),
        'docking_score': chosen.get('docking_score'),
        'title': chosen.get('title', ''),
        'pdb_path': pdb_written,
    }
    return prot_struct, info


def merge_protein_ligand_ensemble(protein_file, ligand_file, output_pdb, ligand_resname=None):
    """
    Combine one receptor structure with ALL poses in a multi-pose ligand file
    (``.pdbqt``, ``.sdf``, ``.mol2``, or multi-MODEL ``.pdb``) into a single
    multi-MODEL PDB suitable for PandaMap's Rust ensemble/trajectory engine.

    Returns ``(output_pdb, info_dict)``.
    """
    prot_struct = MultiFormatParser().parse_structure(protein_file)
    prot_models = list(prot_struct.get_models())
    if not prot_models:
        raise ValueError(f"No atoms could be read from protein file: {protein_file}")
    base_model = prot_models[0]
    poses = parse_ligand_poses(ligand_file, resname_override=ligand_resname)
    canon_resname = poses[0]['resname']
    expected_n = len(poses[0]['atoms'])
    for p in poses[1:]:
        if len(p['atoms']) != expected_n:
            raise ValueError(
                f"Pose {p['pose']} in '{ligand_file}' has {len(p['atoms'])} atoms, "
                f"expected {expected_n} (matching pose 1). Use --all-poses (batch mode) "
                "for multi-compound libraries with differing atom counts."
            )
    chain_id = _choose_free_chain_id(base_model)
    resnum = 999

    ens = Structure('docking_ensemble')
    for midx, p in enumerate(poses):
        m = copy.deepcopy(base_model)
        m.id = midx
        m.serial_num = midx + 1
        lc = Chain(chain_id)
        p_norm = dict(p, resname=canon_resname)
        lc.add(_build_ligand_residue(p_norm, resnum=resnum))
        m.add(lc)
        ens.add(m)

    os.makedirs(os.path.dirname(os.path.abspath(output_pdb)), exist_ok=True)
    io_obj = PDBIO()
    io_obj.set_structure(ens)
    io_obj.save(output_pdb)
    return output_pdb, {
        'resname': poses[0]['resname'],
        'chain': chain_id,
        'resnum': resnum,
        'n_poses': len(poses),
        'docking_scores': [p.get('docking_score') for p in poses],
    }


# AutoDock4 / PDBQT atom types -> standard 1- or 2-letter PDB element symbols.
_PDBQT_ELEMENT_MAP = {
    'A': 'C', 'C': 'C', 'N': 'N', 'NA': 'N', 'NS': 'N', 'O': 'O', 'OA': 'O',
    'OS': 'O', 'S': 'S', 'SA': 'S', 'H': 'H', 'HD': 'H', 'HS': 'H', 'P': 'P',
    'F': 'F', 'CL': 'CL', 'BR': 'BR', 'I': 'I', 'SI': 'SI', 'B': 'B',
    'FE': 'FE', 'ZN': 'ZN', 'MG': 'MG', 'MN': 'MN', 'CA': 'CA', 'CU': 'CU',
    'CO': 'CO', 'NI': 'NI', 'NA+': 'NA', 'K': 'K', 'LI': 'LI', 'SE': 'SE',
    'CD': 'CD', 'HG': 'HG', 'PT': 'PT', 'PD': 'PD', 'RU': 'RU', 'MO': 'MO',
    'SR': 'SR', 'BA': 'BA',
}

_SODIUM_RESNAMES = frozenset({'NA', 'SOD', 'NA+'})


def _pdbqt_line_to_pdb(line):
    """Convert one PDBQT ATOM/HETATM line to valid PDB while preserving element.

    Returns ``None`` for AutoDock4Zn tetrahedral pseudo-atoms (``TZ``) and
    lone-pair dummy sites (``LP``/``DU``) so they do not pollute coordinates.
    """
    raw = line.rstrip('\r\n')
    ad_type = raw[76:].strip().upper() if len(raw) > 76 else ''
    atom_name = raw[12:16].strip().upper() if len(raw) >= 16 else ''
    resname = raw[17:20].strip().upper() if len(raw) >= 20 else ''

    # Strip AutoDock4Zn tetrahedral zinc pseudo-atoms (TZ) and dummy sites
    if ad_type in _PDBQT_PSEUDO_TYPES or (atom_name == 'TZ' and resname in ('TZ', 'ZN', 'ZNP')):
        return None

    # Disambiguate AutoDock4 'NA' (H-bond acceptor N vs. sodium ion Na+)
    if ad_type == 'NA' and resname in _SODIUM_RESNAMES:
        elem = 'NA'
    else:
        elem = _PDBQT_ELEMENT_MAP.get(ad_type, '')
    if not elem and ad_type:
        # Fallback for two-letter element types not listed above
        alpha = ''.join(ch for ch in ad_type if ch.isalpha())
        elem = alpha[:2] if len(alpha) >= 2 else alpha
    body = raw[:66].ljust(76)
    if elem:
        return f"{body}{elem:>2}\n"
    return raw[:66] + '\n'


def parse_pdbqt(pdbqt_file):
    """
    Convert PDBQT to PDB format by stripping AutoDock charges/torsion records
    while preserving element symbols and multi-pose MODEL/ENDMDL boundaries.
    Returns a temporary file path to the converted PDB.
    """
    temp_pdb = tempfile.NamedTemporaryFile(suffix='.pdb', delete=False)
    temp_pdb_path = temp_pdb.name
    temp_pdb.close()

    with open(pdbqt_file, 'r', encoding='utf-8', errors='replace') as f_pdbqt, \
            open(temp_pdb_path, 'w', encoding='utf-8') as f_pdb:
        for line in f_pdbqt:
            if line.startswith(('ATOM', 'HETATM')):
                converted = _pdbqt_line_to_pdb(line)
                if converted is not None:
                    f_pdb.write(converted)
            elif line.startswith(('MODEL', 'ENDMDL', 'TER', 'END')):
                f_pdb.write(line)
            elif not line.startswith(('REMARK', 'TORSDOF', 'ROOT', 'ENDROOT', 'BRANCH', 'ENDBRANCH')):
                f_pdb.write(line)

    return temp_pdb_path

def _base36(n):
    chars = '0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ'
    if n <= 0:
        return '0'
    out = []
    while n:
        n, r = divmod(n, 36)
        out.append(chars[r])
    return ''.join(reversed(out))


def _deduplicate_pdb_lines(lines):
    """
    Detect and uniquely number duplicate ``(atom_name, altloc)`` entries within
    the same residue of a PDB/PDBQT file before handing it to BioPython's
    ``PDBParser``.

    Tools such as Avogadro, OpenBabel, Meeko, and AutoDockTools frequently emit
    unnumbered element-only atom names (``C``, ``C``, ``C``, ``O``, ``F``, ...)
    inside a ligand residue.  Because ``Bio.PDB.Residue`` indexes child atoms
    by name, duplicate names silently collapse into a single atom per element
    (e.g., 40 heavy atoms reduced to 5 disconnected atoms).

    Legitimate alternate conformations carry distinct ``altloc`` characters
    (e.g. ``'A'`` vs ``'B'``) and are never renamed.  When no duplicates exist
    this function returns ``None`` so standard PDBs take the unmodified path.
    """
    counts = defaultdict(int)
    res_names = defaultdict(set)
    model_idx = 0
    saw_model = False
    for ln in lines:
        if ln.startswith('MODEL'):
            if saw_model:
                model_idx += 1
            saw_model = True
        elif ln.startswith(('ATOM  ', 'HETATM')) and len(ln) >= 27:
            rec_type = ln[:6].strip()
            aname = ln[12:16].strip()
            alt = ln[16:17]
            res_key = (model_idx, rec_type, ln[21:22], ln[22:27], ln[17:20].strip())
            counts[(res_key, aname, alt)] += 1
            res_names[res_key].add(aname.upper())

    dup_keys = {k for k, cnt in counts.items() if cnt > 1}
    if not dup_keys:
        return None

    # Keep all non-duplicated names reserved per residue so generated names never collide
    used_names = defaultdict(set)
    for (res_key, aname, _alt), cnt in counts.items():
        if cnt == 1:
            used_names[res_key].add(aname.upper())

    _ad_remap = {'A', 'OA', 'NA', 'SA', 'HD', 'HS', 'NS', 'OS'}
    counters = defaultdict(int)
    out = []
    model_idx = 0
    saw_model = False
    n_renamed = 0
    for ln in lines:
        if ln.startswith('MODEL'):
            if saw_model:
                model_idx += 1
            saw_model = True
            out.append(ln)
            continue
        if ln.startswith(('ATOM  ', 'HETATM')) and len(ln) >= 27:
            rec_type = ln[:6].strip()
            aname = ln[12:16].strip()
            alt = ln[16:17]
            res_key = (model_idx, rec_type, ln[21:22], ln[22:27], ln[17:20].strip())
            if (res_key, aname, alt) in dup_keys:
                el_col = ln[76:78].strip().upper() if len(ln) >= 78 else ''
                if el_col and aname.upper() in _ad_remap:
                    prefix = el_col
                else:
                    alpha = ''.join(ch for ch in aname.upper() if ch.isalpha())
                    prefix = (alpha[:2] if alpha[:2] in _TWO_LETTER_ELEMENTS else alpha[:1]) or (el_col or 'X')
                n = counters[(res_key, prefix)]
                while True:
                    n += 1
                    cand = f"{prefix}{n}"
                    if len(cand) > 4:
                        cand = f"{prefix[:1]}{n}"
                    if len(cand) > 4:
                        cand = f"{prefix[:1]}{_base36(n)}"[:4]
                    if cand.upper() not in used_names[res_key]:
                        counters[(res_key, prefix)] = n
                        used_names[res_key].add(cand.upper())
                        break
                is_two_letter = len(el_col) == 2 or (len(prefix) == 2 and prefix in _TWO_LETTER_ELEMENTS)
                fmt_name = f" {cand:<3}" if (len(cand) < 4 and not is_two_letter) else f"{cand:<4}"
                ln = ln[:12] + fmt_name + ln[16:]
                n_renamed += 1
        out.append(ln)

    logger.info(
        "Uniquely numbered %d duplicate atom name(s) in PDB/PDBQT structure so all atoms are preserved.",
        n_renamed,
    )
    return out


def _attach_pdb_formal_charges(structure, source):
    """Read PDB columns 79-80 formal charges (e.g. ``1+``, ``1-``) onto Atom objects.

    ``source`` may be a file path or an iterable of already-read PDB lines.
    """
    charges_full = {}
    charges_short = {}
    model_idx = 0
    saw_model = False
    try:
        if isinstance(source, (str, os.PathLike)):
            with open(source, 'r', encoding='utf-8', errors='replace') as fh:
                line_iter = fh.readlines()
        else:
            line_iter = source
        for line in line_iter:
            if line.startswith('MODEL'):
                if saw_model:
                    model_idx += 1
                saw_model = True
            elif line.startswith(('ATOM  ', 'HETATM')) and len(line) >= 79:
                tok = line[78:80].strip()
                if not tok:
                    continue
                chg = parse_formal_charge_token(tok)
                if chg == 0:
                    continue
                atom_name = line[12:16].strip()
                altloc = line[16:17] or ' '
                resname = line[17:20].strip()
                chain_id = line[21:22]
                try:
                    resseq = int(line[22:26].strip())
                except ValueError:
                    continue
                icode = line[26:27] or ' '
                charges_full[(model_idx, chain_id, resseq, icode, resname, atom_name, altloc)] = chg
                charges_short[(model_idx, chain_id, resseq, atom_name)] = chg
    except OSError:
        return
    if not charges_full:
        return

    for m_i, model in enumerate(structure.get_models()):
        for chain in model.get_chains():
            for res in chain.get_residues():
                resseq = res.id[1]
                icode = res.id[2]
                resname = res.resname.strip()
                for atom in res.get_atoms():
                    aname = atom.get_name().strip()
                    alt = atom.get_altloc() or ' '
                    chg = charges_full.get(
                        (m_i, chain.id, resseq, icode, resname, aname, alt),
                        charges_short.get((m_i, chain.id, resseq, aname), 0),
                    )
                    if chg != 0:
                        atom._pandamap_charge = chg


def _attach_mmcif_formal_charges(structure, file_path):
    """Read mmCIF ``_atom_site.pdbx_formal_charge`` values onto Atom objects."""
    try:
        with open(file_path, 'r', encoding='utf-8', errors='replace') as fh:
            if 'pdbx_formal_charge' not in fh.read():
                return
    except OSError:
        return

    try:
        from Bio.PDB.MMCIF2Dict import MMCIF2Dict
        mm = MMCIF2Dict(file_path)
    except Exception:
        return

    raw_charges = mm.get('_atom_site.pdbx_formal_charge')
    if not raw_charges:
        return
    if isinstance(raw_charges, str):
        raw_charges = [raw_charges]

    def _col(primary, fallback=None):
        vals = mm.get(primary)
        if vals is None and fallback:
            vals = mm.get(fallback)
        if vals is None:
            return None
        return [vals] if isinstance(vals, str) else vals

    chains = _col('_atom_site.auth_asym_id', '_atom_site.label_asym_id')
    seqs = _col('_atom_site.auth_seq_id', '_atom_site.label_seq_id')
    atoms = _col('_atom_site.auth_atom_id', '_atom_site.label_atom_id')
    models = _col('_atom_site.pdbx_PDB_model_num')
    if not (chains and seqs and atoms):
        return

    charges_by_model = {}
    charges_any_model = {}
    n_rows = min(len(raw_charges), len(chains), len(seqs), len(atoms))
    for i in range(n_rows):
        chg = parse_formal_charge_token(raw_charges[i])
        if chg == 0:
            continue
        ch = chains[i].strip()
        try:
            seq = int(seqs[i])
        except (ValueError, TypeError):
            continue
        aname = atoms[i].strip().strip('"').strip("'")
        m_num = str(models[i]).strip() if models and i < len(models) else '1'
        charges_by_model[(m_num, ch, seq, aname)] = chg
        charges_any_model[(ch, seq, aname)] = chg

    if not charges_any_model:
        return

    for m_i, model in enumerate(structure.get_models()):
        m_num = str(getattr(model, 'serial_num', m_i + 1))
        for chain in model.get_chains():
            for res in chain.get_residues():
                seq = res.id[1]
                for atom in res.get_atoms():
                    aname = atom.get_name().strip()
                    chg = charges_by_model.get(
                        (m_num, chain.id, seq, aname),
                        charges_any_model.get((chain.id, seq, aname), 0),
                    )
                    if chg != 0:
                        atom._pandamap_charge = chg


class MultiFormatParser:
    """
    Parser class that can handle multiple molecular file formats.
    Supports: PDB, mmCIF/CIF, PDBQT
    """
    def __init__(self):
        self.pdb_parser = PDBParser(QUIET=True)
        self.mmcif_parser = MMCIFParser(QUIET=True)
    
    def _parse_pdb_safe(self, file_path):
        """Parse a PDB file while preserving duplicate-named ligand atoms (e.g. Avogadro/OpenBabel)."""
        with open(file_path, 'r', encoding='utf-8', errors='replace') as fh:
            raw_lines = fh.readlines()
        deduped = _deduplicate_pdb_lines(raw_lines)
        if deduped is not None:
            structure = self.pdb_parser.get_structure('complex', io.StringIO(''.join(deduped)))
            _attach_pdb_formal_charges(structure, deduped)
            return structure
        structure = self.pdb_parser.get_structure('complex', file_path)
        _attach_pdb_formal_charges(structure, raw_lines)
        return structure

    def parse_structure(self, file_path):
        """
        Parse a molecular structure file and return a BioPython structure object.
        Automatically detects file format based on extension.
        
        Parameters:
        -----------
        file_path : str
            Path to the structure file
            
        Returns:
        --------
        structure : Bio.PDB.Structure.Structure
            BioPython structure object
        """
        file_ext = os.path.splitext(file_path)[1].lower()
        
        if file_ext == '.pdb':
            return self._parse_pdb_safe(file_path)
        
        elif file_ext in ('.cif', '.mmcif'):
            structure = self.mmcif_parser.get_structure('complex', file_path)
            _attach_mmcif_formal_charges(structure, file_path)
            return structure
        
        elif file_ext == '.pdbqt':
            # Convert PDBQT to PDB format temporarily
            temp_pdb_path = parse_pdbqt(file_path)
            try:
                structure = self._parse_pdb_safe(temp_pdb_path)
            finally:
                # Clean up the temporary file
                try:
                    os.unlink(temp_pdb_path)
                except OSError:
                    pass
            return structure
        
        else:
            # Unknown extension (e.g. .ent, .pdb1, no extension): decide from
            # the content rather than refusing or prompting the user.
            if _looks_like_mmcif(file_path):
                structure = self.mmcif_parser.get_structure('complex', file_path)
                _attach_mmcif_formal_charges(structure, file_path)
                return structure
            return self._parse_pdb_safe(file_path)


def _looks_like_mmcif(file_path):
    """True if the first meaningful line of the file is an mmCIF data block."""
    try:
        with open(file_path, 'r', encoding='utf-8', errors='replace') as fh:
            for line in fh:
                line = line.strip()
                if line and not line.startswith('#'):
                    return line.startswith('data_')
    except OSError:
        pass
    return False


# HETATM residue names that are never the ligand of interest.
WATER_RESNAMES = frozenset({'HOH', 'WAT', 'H2O', 'DOD', 'TIP', 'TIP3', 'SOL'})
# Ions, buffer/cryo additives and modified amino acids: valid when requested
# explicitly, but skipped when the ligand is auto-detected.
NON_LIGAND_RESNAMES = frozenset({
    'NA', 'K', 'LI', 'CL', 'BR', 'IOD', 'MG', 'CA', 'ZN', 'FE', 'FE2', 'MN',
    'CU', 'CU1', 'CO', 'NI', 'CD', 'HG', 'SR', 'BA', 'CS', 'RB',
    'SO4', 'PO4', 'NO3', 'ACT', 'ACE', 'NH2', 'NH4', 'FMT', 'CO3', 'SCN', 'AZI',
    'GOL', 'EDO', 'PEG', 'PGE', 'PG4', '1PE', 'P6G', 'MPD', 'DMS', 'IPA',
    'EOH', 'MOH', 'BME', 'DTT', 'TRS', 'MES', 'EPE', 'CIT', 'IMD',
    'MSE', 'SEP', 'TPO', 'PTR', 'CSO', 'CME', 'KCX', 'MLY', 'HYP', 'PCA',
})


def _describe_ligand(residue):
    return (f"{residue.resname.strip()} (chain {residue.get_parent().id}, "
            f"residue {residue.id[1]}, {len(residue)} atoms)")


def _ligand_candidates(model):
    """All non-water HETATM residues of a model, largest first."""
    candidates = [r for r in model.get_residues()
                  if r.id[0] != ' ' and r.resname.strip().upper() not in WATER_RESNAMES]
    # sorted() is stable, so equal-sized copies keep file order
    return sorted(candidates, key=lambda r: -len(r))


def list_ligands(structure_file):
    """
    List the candidate ligands (non-water HETATM residues) in a structure file.

    Returns a list of dicts with keys ``resname``, ``chain``, ``resnum`` and
    ``n_atoms``, largest first.  Use it to find the name to pass as
    ``ligand_resname`` / ``--ligand``.
    """
    structure = MultiFormatParser().parse_structure(structure_file)
    models = list(structure.get_models())
    if not models:
        raise ValueError(f"No atoms could be read from {structure_file}. "
                         "Is it a valid PDB, mmCIF or PDBQT file?")
    return [{'resname': r.resname.strip(), 'chain': r.get_parent().id,
             'resnum': r.id[1], 'n_atoms': len(r)}
            for r in _ligand_candidates(models[0])]


def _select_ligand(model, structure_file, resname=None, chain=None, resnum=None):
    """Pick the single HETATM residue to analyse as the ligand."""
    candidates = _ligand_candidates(model)
    if not candidates:
        raise ValueError(f"No ligand (HETATM) found in the file: {structure_file}")
    available = ", ".join(_describe_ligand(r) for r in candidates[:15])

    matches = candidates
    if resname is not None:
        wanted = str(resname).strip().upper()
        matches = [r for r in matches if r.resname.strip().upper() == wanted]
    if chain is not None:
        matches = [r for r in matches if r.get_parent().id == str(chain)]
    if resnum is not None:
        matches = [r for r in matches if r.id[1] == int(resnum)]

    if not matches:
        wanted = " ".join(
            part for part in (
                f"'{resname}'" if resname is not None else "",
                f"chain {chain}" if chain is not None else "",
                f"residue {resnum}" if resnum is not None else "",
            ) if part)
        raise ValueError(f"Ligand {wanted} not found in {structure_file}. "
                         f"Available ligands: {available}")

    if resname is None:
        # Auto-detect: prefer real small molecules over ions, additives, and
        # catalytic metalloprotein cofactors (e.g. heme HEM in CYP450s),
        # falling back to cofactors when no other organic ligand is present.
        preferred = [r for r in matches
                     if r.resname.strip().upper() not in NON_LIGAND_RESNAMES
                     and r.resname.strip().upper() not in METAL_COFACTOR_RESNAMES]
        if not preferred:
            preferred = [r for r in matches
                         if r.resname.strip().upper() not in NON_LIGAND_RESNAMES]
        matches = preferred or matches
        ligand = matches[0]
        others = [r for r in candidates if r is not ligand]
        if others and resnum is None:
            logger.info(f"Auto-selected ligand {_describe_ligand(ligand)}. "
                  f"Other HETATM groups: "
                  f"{', '.join(_describe_ligand(r) for r in others[:8])}. "
                  "Use --ligand / ligand_resname to choose another.")
        return ligand

    # Several copies of the named ligand: analyse one, in file order.
    match_ids = {id(r) for r in matches}
    matches = [r for r in model.get_residues() if id(r) in match_ids]
    ligand = matches[0]
    if len(matches) > 1:
        logger.info(f"Found {len(matches)} copies of {ligand.resname.strip()}; using "
              f"chain {ligand.get_parent().id} residue {ligand.id[1]}. "
              "Use --chain / --resnum (ligand_chain / ligand_resnum) to choose another.")
    return ligand
