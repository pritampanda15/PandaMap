"""
Multi-Ligand Comparative Interaction & Occupancy Analysis
(``compare_ligands`` / ``--compare-ligands``).

Compares N >= 2 ligands bound to the same target protein across any mix of:
  - Individual static PDB / mmCIF / PDBQT complexes
  - Separate receptor + docked ligand files (SDF, MOL, MOL2, PDBQT, PDB, mmCIF)
  - Multi-pose docked ligand files or multi-MODEL ensemble PDB/PDBQT files
  - Live MD trajectories (``topology:trajectory`` pairs via PandaMap's Rust
    engine — GROMACS .xtc, OpenMM/CHARMM/NAMD .dcd/.h5, AMBER .nc/.mdcrd)
  - Precomputed PandaMap trajectory output folders (or ``trajectory_occupancy.csv``
    / ``contact_occupancy.csv`` files) for instantaneous (< 1 s) comparison

Produces:
  1. ``comparative_occupancy_table.csv`` — wide residue-wise occupancy,
     prevalence, selectivity index, specificity class (Conserved Core /
     Differential / Ligand-Specific), and Relative Importance Score table.
  2. ``comparative_contact_types.csv`` — long-format per-(ligand, residue,
     interaction_type) occupancy & mean distance breakdown.
  3. ``comparative_occupancy.json`` — machine-readable summary + pairwise
     ligand similarity matrix (cosine & Jaccard).
  4. ``comparative_occupancy_report.txt`` — concise 80-column text summary.
  5. ``comparative_occupancy_heatmap.png`` (or .svg / .pdf) — Nature 183 mm
     3-panel comparative occupancy heatmap, residue importance chemistry stack,
     and Conservation-vs-Selectivity quadrant plate.
  6. ``comparative_occupancy_heatmap.html`` — self-contained offline interactive
     explorer with category filters, sortable columns, per-type hover tooltips,
     and one-click CSV download.

Zero extra dependencies beyond NumPy, Matplotlib, and BioPython.
"""
from collections import defaultdict
import csv
import html as _html
import json
import logging
import math
import os
import re

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.patches import FancyBboxPatch, Patch, Rectangle

from .campaign_sar import _average_linkage_order
from .colorschemes import load_color_scheme
from .diagram import INTERACTION_STYLE, _PRIORITY
from .figure_parts import apply_nature_typography, colours, type_colour

logger = logging.getLogger("pandamap")

_TRAJ_EXTENSIONS = (
    '.xtc', '.dcd', '.nc', '.ncdf', '.ncrst', '.h5', '.hdf5', '.mdcrd', '.rst7',
)

_SHORT_SYM = {
    'hydrogen_bonds': 'HB',
    'water_bridges': 'W',
    'ionic': 'I',
    'salt_bridge': 'I',
    'attractive_charge': 'I',
    'halogen_bonds': 'X',
    'metal_coordination': 'M',
    'covalent': 'Cv',
    'pi_pi_stacking': 'π',
    'pi_cation': 'π+',
    'cation_pi': 'cπ',
    'donor_pi': 'dπ',
    'amide_pi': 'aπ',
    'carbon_pi': 'Cπ',
    'alkyl_pi': 'Aπ',
    'hydrophobic': 'H',
    'repulsion': 'R',
}

# Chemical specificity weight for Relative Importance Score
_CHEM_WEIGHT = {
    'covalent': 1.30,
    'metal_coordination': 1.28,
    'ionic': 1.25,
    'salt_bridge': 1.25,
    'attractive_charge': 1.22,
    'hydrogen_bonds': 1.20,
    'halogen_bonds': 1.15,
    'water_bridges': 1.12,
    'pi_pi_stacking': 1.10,
    'cation_pi': 1.12,
    'pi_cation': 1.12,
    'donor_pi': 1.04,
    'amide_pi': 1.04,
    'carbon_pi': 0.96,
    'alkyl_pi': 0.96,
    'hydrophobic': 0.92,
    'repulsion': 0.70,
}

# Broad chemistry bucket for Panel b stacked bars
_CHEM_BUCKET = {
    'hydrogen_bonds': 'Polar / H-bond',
    'water_bridges': 'Polar / H-bond',
    'halogen_bonds': 'Polar / H-bond',
    'ionic': 'Ionic / Metal',
    'salt_bridge': 'Ionic / Metal',
    'attractive_charge': 'Ionic / Metal',
    'metal_coordination': 'Ionic / Metal',
    'covalent': 'Ionic / Metal',
    'pi_pi_stacking': 'Aromatic / π',
    'cation_pi': 'Aromatic / π',
    'pi_cation': 'Aromatic / π',
    'donor_pi': 'Aromatic / π',
    'amide_pi': 'Aromatic / π',
    'hydrophobic': 'Hydrophobic',
    'alkyl_pi': 'Hydrophobic',
    'carbon_pi': 'Hydrophobic',
    'repulsion': 'Ionic / Metal',
}

_BUCKET_ORDER = ('Polar / H-bond', 'Ionic / Metal', 'Aromatic / π', 'Hydrophobic')
_BUCKET_COLORS = {
    'Polar / H-bond': '#00A087',
    'Ionic / Metal': '#E64B35',
    'Aromatic / π': '#3C5488',
    'Hydrophobic': '#D97706',
}

_CLASS_COLORS = {
    'Conserved Core': '#3C5488',
    'Differential': '#D97706',
    'Ligand-Specific': '#E64B35',
}

_CLASS_ORDER = {'Conserved Core': 0, 'Differential': 1, 'Ligand-Specific': 2}

# Normalise Rust dominant_types short labels or canonical type names
_TYPE_ALIASES = {
    'hbond': 'hydrogen_bonds',
    'h-bond': 'hydrogen_bonds',
    'hydrogen_bond': 'hydrogen_bonds',
    'hydrogen_bonds': 'hydrogen_bonds',
    'water': 'water_bridges',
    'water_bridge': 'water_bridges',
    'water_bridges': 'water_bridges',
    'ionic': 'ionic',
    'salt_bridge': 'ionic',
    'attractive_charge': 'ionic',
    'halogen': 'halogen_bonds',
    'halogen_bond': 'halogen_bonds',
    'halogen_bonds': 'halogen_bonds',
    'metal': 'metal_coordination',
    'metal_coordination': 'metal_coordination',
    'covalent': 'covalent',
    'pi_pi': 'pi_pi_stacking',
    'pi_pi_stacking': 'pi_pi_stacking',
    'pi_cation': 'pi_cation',
    'cation_pi': 'cation_pi',
    'donor_pi': 'donor_pi',
    'amide_pi': 'amide_pi',
    'carbon_pi': 'carbon_pi',
    'alkyl_pi': 'alkyl_pi',
    'hydrophobic': 'hydrophobic',
    'repulsion': 'repulsion',
}


def _norm_type(raw):
    key = str(raw or '').strip().lower().replace(' ', '_').replace('-', '_')
    return _TYPE_ALIASES.get(key, key or 'hydrophobic')


def _is_dark_theme(theme):
    c = colours(theme)
    paper = to_rgb(c.get('paper', '#ffffff'))
    return (0.299 * paper[0] + 0.587 * paper[1] + 0.114 * paper[2]) < 0.45


def _parse_residue_label(label, resname=None, resnum=None):
    """Parse residue key ``(RESNAME, resnum)`` from CSV columns or label string."""
    rn = (resname or '').strip().upper()
    if rn and resnum is not None and str(resnum).strip():
        try:
            return rn, int(resnum)
        except ValueError:
            pass
    m = re.match(r'^([A-Za-z0-9]{2,4})\s*(-?\d+)', str(label or '').strip())
    if m:
        return m.group(1).upper(), int(m.group(2))
    return str(label or 'UNK').strip().upper(), 0


_TOP_EXTENSIONS = (
    '.pdb', '.ent', '.cif', '.mmcif', '.pdbqt', '.gro', '.prmtop', '.parm7', '.psf', '.top',
)


def _split_top_traj_spec(spec):
    """
    Split a ``topology:trajectory`` string safely on POSIX and Windows (where
    both paths may contain drive letters such as ``D:\\a\\top.pdb:C:\\b\\sim.xtc``).
    Returns ``(top, traj)`` or ``(spec, None)``.
    """
    if not isinstance(spec, str) or ':' not in spec:
        return spec, None
    if os.path.exists(spec):
        return spec, None

    colon_indices = [i for i, ch in enumerate(spec) if ch == ':']
    # First pass: prefer an exact split where both files exist on disk.
    for idx in colon_indices:
        left, right = spec[:idx], spec[idx + 1:]
        if not left or not right:
            continue
        if idx == 1 and left.isalpha():
            continue
        if os.path.exists(left) and os.path.exists(right):
            return left, right

    # Second pass: match by topology + trajectory extensions (handles non-existent paths in unit tests).
    for idx in colon_indices:
        left, right = spec[:idx], spec[idx + 1:]
        if not left or not right:
            continue
        if idx == 1 and left.isalpha():
            continue
        # Skip the drive-letter colon of the right-hand Windows path (e.g. '...pdb:C:\...')
        if len(left) >= 2 and left[-1].isalpha() and left[-2] == ':' and right[:1] in ('\\', '/'):
            continue
        if right.lower().endswith(_TRAJ_EXTENSIONS) and (
            os.path.exists(left) or left.lower().endswith(_TOP_EXTENSIONS)
        ):
            return left, right

    return spec, None


def _count_pdb_models(path):
    """Fast count of MODEL records in a PDB/PDBQT file (returns 1 if none)."""
    ext = os.path.splitext(path)[1].lower()
    if ext not in ('.pdb', '.pdbqt', '.ent'):
        return 1
    n = 0
    try:
        with open(path, 'r', encoding='utf-8', errors='replace') as fh:
            for ln in fh:
                if ln.startswith('MODEL'):
                    n += 1
                    if n >= 2:
                        return n
    except OSError:
        return 1
    return max(1, n)


def _profile_from_mapper(mapper, label):
    """Build a normalized ligand occupancy profile from a single HybridProtLigMapper."""
    if not any(mapper.interactions.values()):
        mapper.detect_interactions()

    residues = {}
    for itype, contacts in (mapper.interactions or {}).items():
        canon_t = _norm_type(itype)
        for c in contacts or ():
            res = c.get('protein_residue')
            if res is None:
                continue
            rkey = (res.resname.strip().upper(), int(res.id[1]))
            dist = float(c.get('distance', 3.5))
            slot = residues.setdefault(rkey, {
                'occupancy_pct': 100.0,
                'types': {},
                'dists': [],
            })
            slot['types'][canon_t] = 100.0
            slot['dists'].append(dist)

    cleaned = {}
    for rkey, slot in residues.items():
        cleaned[rkey] = {
            'occupancy_pct': 100.0,
            'types': slot['types'],
            'mean_dist': float(np.mean(slot['dists'])) if slot['dists'] else 0.0,
        }
    lig_resname = getattr(getattr(mapper, 'ligand_residue', None), 'resname', '') or ''
    return {
        'label': label,
        'mode': 'static',
        'n_frames': 1,
        'ligand_resname': lig_resname.strip(),
        'source': str(getattr(mapper, 'ligand_file', None) or getattr(mapper, 'structure_file', '')),
        'residues': cleaned,
    }


def _profile_from_occupancy_csvs(occ_csv=None, contact_csv=None, label='Ligand', n_frames=None, source=''):
    """Load a normalized ligand profile from PandaMap trajectory occupancy CSV(s)."""
    residues = {}

    if occ_csv and os.path.isfile(occ_csv):
        with open(occ_csv, encoding='utf-8') as fh:
            for row in csv.DictReader(fh):
                rkey = _parse_residue_label(
                    row.get('label'), row.get('residue'), row.get('resnum')
                )
                occ = float(row.get('occupancy_pct', 0.0))
                mdist = float(row.get('mean_min_dist_A', 0.0) or 0.0)
                dom_raw = (row.get('dominant_types') or '').strip()
                types = {}
                if dom_raw:
                    for part in re.split(r'[;,|+]', dom_raw):
                        pt = part.strip()
                        if not pt:
                            continue
                        # Handle optional "hydrogen_bonds(80%)" or plain "hydrogen_bonds"
                        m_pct = re.match(r'^([A-Za-z0-9_\- ]+)\s*\(\s*([\d.]+)\s*%?\s*\)$', pt)
                        if m_pct:
                            types[_norm_type(m_pct.group(1))] = float(m_pct.group(2))
                        else:
                            types[_norm_type(pt)] = occ
                prev = residues.get(rkey)
                if prev is None or occ > prev['occupancy_pct']:
                    residues[rkey] = {
                        'occupancy_pct': min(100.0, max(0.0, occ)),
                        'types': types,
                        'mean_dist': mdist,
                    }
                if n_frames is None and row.get('n_frames') and occ > 0:
                    try:
                        est = int(round(float(row['n_frames']) * 100.0 / occ))
                        if est > 0:
                            n_frames = est
                    except ValueError:
                        pass

    if contact_csv and os.path.isfile(contact_csv):
        by_res_types = defaultdict(lambda: defaultdict(float))
        by_res_total = {}
        by_res_dists = defaultdict(list)
        with open(contact_csv, encoding='utf-8') as fh:
            for row in csv.DictReader(fh):
                rkey = _parse_residue_label(
                    row.get('label'), row.get('residue'), row.get('resnum')
                )
                itype = _norm_type(row.get('interaction_type'))
                t_occ = float(row.get('occupancy_pct', 0.0))
                r_occ = float(row.get('residue_occupancy_pct', t_occ) or t_occ)
                mdist = float(row.get('mean_dist_A', 0.0) or 0.0)
                if t_occ > by_res_types[rkey][itype]:
                    by_res_types[rkey][itype] = min(100.0, max(0.0, t_occ))
                if r_occ > by_res_total.get(rkey, 0.0):
                    by_res_total[rkey] = min(100.0, max(0.0, r_occ))
                if mdist > 0:
                    by_res_dists[rkey].append(mdist)
                if n_frames is None and row.get('n_frames') and t_occ > 0:
                    try:
                        est = int(round(float(row['n_frames']) * 100.0 / t_occ))
                        if est > 0:
                            n_frames = est
                    except ValueError:
                        pass

        for rkey, tmap in by_res_types.items():
            if rkey not in residues:
                residues[rkey] = {
                    'occupancy_pct': by_res_total.get(rkey, max(tmap.values(), default=0.0)),
                    'types': dict(tmap),
                    'mean_dist': float(np.mean(by_res_dists[rkey])) if by_res_dists[rkey] else 0.0,
                }
            else:
                # Replace rough dominant_types parse with exact per-type occupancies
                residues[rkey]['types'] = dict(tmap)
                if residues[rkey]['mean_dist'] <= 0 and by_res_dists[rkey]:
                    residues[rkey]['mean_dist'] = float(np.mean(by_res_dists[rkey]))

    # Try reading exact n_frames from trajectory_summary.csv if living alongside occ_csv
    ref_dir = os.path.dirname(occ_csv or contact_csv or '')
    summary_csv = os.path.join(ref_dir, 'trajectory_summary.csv') if ref_dir else ''
    if summary_csv and os.path.isfile(summary_csv):
        try:
            with open(summary_csv, encoding='utf-8') as fh:
                n_rows = sum(1 for _ in csv.DictReader(fh))
            if n_rows > 0:
                n_frames = n_rows
        except OSError:
            pass

    return {
        'label': label,
        'mode': 'md',
        'n_frames': int(n_frames or 0),
        'ligand_resname': '',
        'source': source or (occ_csv or contact_csv or ''),
        'residues': residues,
    }


def _profile_from_multi_pose_ligand(protein_file, ligand_file, label,
                                    ligand_resname=None, mapper_kwargs=None):
    """Aggregate residue & interaction-type occupancy across all poses of a ligand file."""
    from .core import HybridProtLigMapper
    from .structure_io import parse_ligand_poses

    poses = parse_ligand_poses(ligand_file, resname_override=ligand_resname)
    n_poses = len(poses)
    if n_poses <= 1:
        mp = HybridProtLigMapper(
            protein_file,
            ligand_resname=ligand_resname,
            ligand_file=ligand_file,
            ligand_pose=1,
            **(mapper_kwargs or {}),
        )
        return _profile_from_mapper(mp, label)

    res_pose_hits = defaultdict(int)
    type_pose_hits = defaultdict(lambda: defaultdict(int))
    res_dists = defaultdict(list)
    lig_rn = ''

    for pidx in range(1, n_poses + 1):
        mp = HybridProtLigMapper(
            protein_file,
            ligand_resname=ligand_resname,
            ligand_file=ligand_file,
            ligand_pose=pidx,
            **(mapper_kwargs or {}),
        )
        mp.detect_interactions()
        if not lig_rn and mp.ligand_residue is not None:
            lig_rn = mp.ligand_residue.resname.strip()

        seen_res = set()
        seen_rt = set()
        for itype, contacts in (mp.interactions or {}).items():
            canon_t = _norm_type(itype)
            for c in contacts or ():
                res = c.get('protein_residue')
                if res is None:
                    continue
                rkey = (res.resname.strip().upper(), int(res.id[1]))
                seen_res.add(rkey)
                seen_rt.add((rkey, canon_t))
                res_dists[rkey].append(float(c.get('distance', 3.5)))
        for rkey in seen_res:
            res_pose_hits[rkey] += 1
        for rkey, canon_t in seen_rt:
            type_pose_hits[rkey][canon_t] += 1

    residues = {}
    for rkey, hits in res_pose_hits.items():
        residues[rkey] = {
            'occupancy_pct': 100.0 * hits / n_poses,
            'types': {t: 100.0 * cnt / n_poses for t, cnt in type_pose_hits[rkey].items()},
            'mean_dist': float(np.mean(res_dists[rkey])) if res_dists[rkey] else 0.0,
        }
    return {
        'label': label,
        'mode': 'ensemble',
        'n_frames': n_poses,
        'ligand_resname': lig_rn,
        'source': str(ligand_file),
        'residues': residues,
    }


def _extract_ligand_profile(
    entry,
    index,
    label_override=None,
    protein_file=None,
    ligand_resname=None,
    work_dir=None,
    aggregate_poses=True,
    mapper_kwargs=None,
    traj_kwargs=None,
):
    """Normalise any supported input entry into a standard ligand occupancy profile."""
    from .core import HybridProtLigMapper
    from .trajectory import analyze_md_trajectory

    mapper_kwargs = dict(mapper_kwargs or {})
    traj_kwargs = dict(traj_kwargs or {})

    # 1. Pre-built profile dict (direct Python API / unit testing)
    if isinstance(entry, dict) and 'residues' in entry:
        lbl = label_override or entry.get('label') or f"Ligand_{index}"
        norm_res = {}
        for rk, rdata in entry['residues'].items():
            if isinstance(rk, tuple) and len(rk) == 2:
                rkey = (str(rk[0]).strip().upper(), int(rk[1]))
            else:
                rkey = _parse_residue_label(rk)
            occ = float(rdata.get('occupancy_pct', 0.0))
            tmap = {_norm_type(k): float(v) for k, v in (rdata.get('types') or {}).items()}
            if not tmap and occ > 0:
                tmap = {'hydrophobic': occ}
            norm_res[rkey] = {
                'occupancy_pct': min(100.0, max(0.0, occ)),
                'types': tmap,
                'mean_dist': float(rdata.get('mean_dist', 0.0)),
            }
        return {
            'label': lbl,
            'mode': entry.get('mode', 'md'),
            'n_frames': int(entry.get('n_frames', 1)),
            'ligand_resname': str(entry.get('ligand_resname', '')),
            'source': str(entry.get('source', lbl)),
            'residues': norm_res,
        }

    # 2. Dict specification {'topology': ..., 'traj': ..., 'label': ..., 'ligand_resname': ...}
    if isinstance(entry, dict):
        lbl = label_override or entry.get('label')
        lig_rn = entry.get('ligand_resname', ligand_resname)
        if entry.get('traj'):
            top = entry['topology']
            traj = entry['traj']
            lbl = lbl or os.path.splitext(os.path.basename(str(traj)))[0]
            sub = os.path.join(work_dir or '.', 'trajectories', re.sub(r'[^A-Za-z0-9._-]', '_', lbl))
            res = analyze_md_trajectory(
                topology_file=top,
                traj_file=traj,
                output_dir=sub,
                ligand_resname=lig_rn,
                ligand_file=entry.get('ligand_file'),
                diagrams=(),
                write_fingerprints=False,
                write_timeline=False,
                write_occupancy_map=False,
                write_chord=False,
                write_microstates=False,
                **traj_kwargs,
            )
            return _profile_from_occupancy_csvs(
                occ_csv=res.get('occupancy_csv'),
                contact_csv=res.get('contact_occupancy_csv'),
                label=lbl,
                n_frames=res.get('n_frames'),
                source=f"{top}:{traj}",
            )
        if entry.get('structure') or entry.get('ligand_file'):
            pfile = entry.get('protein_file') or protein_file
            sfile = entry.get('structure') or pfile
            lfile = entry.get('ligand_file')
            lbl = lbl or os.path.splitext(os.path.basename(str(lfile or sfile)))[0]
            if lfile and pfile and aggregate_poses:
                return _profile_from_multi_pose_ligand(
                    pfile, lfile, lbl, ligand_resname=lig_rn, mapper_kwargs=mapper_kwargs
                )
            mp = HybridProtLigMapper(
                sfile, ligand_resname=lig_rn, ligand_file=lfile, **mapper_kwargs
            )
            return _profile_from_mapper(mp, lbl)

    # 3. Already-instantiated HybridProtLigMapper
    if hasattr(entry, 'ligand_atoms') and hasattr(entry, 'detect_interactions'):
        src = getattr(entry, 'ligand_file', None) or getattr(entry, 'structure_file', f"Ligand_{index}")
        lbl = label_override or os.path.splitext(os.path.basename(str(src)))[0]
        return _profile_from_mapper(entry, lbl)

    # 4. Tuple (label, mapper_or_path) or (topology, traj)
    if isinstance(entry, (tuple, list)) and len(entry) == 2:
        a, b = entry
        if isinstance(a, str) and isinstance(b, str) and b.lower().endswith(_TRAJ_EXTENSIONS):
            lbl = label_override or os.path.splitext(os.path.basename(b))[0]
            return _extract_ligand_profile(
                {'topology': a, 'traj': b, 'label': lbl},
                index,
                label_override=lbl,
                protein_file=protein_file,
                ligand_resname=ligand_resname,
                work_dir=work_dir,
                aggregate_poses=aggregate_poses,
                mapper_kwargs=mapper_kwargs,
                traj_kwargs=traj_kwargs,
            )
        return _extract_ligand_profile(
            b,
            index,
            label_override=label_override or str(a),
            protein_file=protein_file,
            ligand_resname=ligand_resname,
            work_dir=work_dir,
            aggregate_poses=aggregate_poses,
            mapper_kwargs=mapper_kwargs,
            traj_kwargs=traj_kwargs,
        )

    # 5. String path or topology:trajectory spec
    if not isinstance(entry, str):
        raise ValueError(f"Unsupported ligand comparison entry #{index}: {type(entry).__name__}")

    top_path, traj_path = _split_top_traj_spec(entry)
    if traj_path is not None:
        if not os.path.isfile(top_path):
            raise FileNotFoundError(f"Topology file not found: {top_path}")
        if not os.path.isfile(traj_path):
            raise FileNotFoundError(f"Trajectory file not found: {traj_path}")
        lbl = label_override or os.path.splitext(os.path.basename(traj_path))[0]
        sub = os.path.join(work_dir or '.', 'trajectories', f"{index:02d}_{re.sub(r'[^A-Za-z0-9._-]', '_', lbl)}")
        res = analyze_md_trajectory(
            topology_file=top_path,
            traj_file=traj_path,
            output_dir=sub,
            ligand_resname=ligand_resname,
            diagrams=(),
            write_fingerprints=False,
            write_timeline=False,
            write_occupancy_map=False,
            write_chord=False,
            write_microstates=False,
            **traj_kwargs,
        )
        return _profile_from_occupancy_csvs(
            occ_csv=res.get('occupancy_csv'),
            contact_csv=res.get('contact_occupancy_csv'),
            label=lbl,
            n_frames=res.get('n_frames'),
            source=entry,
        )

    if not os.path.exists(entry):
        raise FileNotFoundError(f"Comparison entry not found: {entry}")

    # Precomputed PandaMap trajectory directory
    if os.path.isdir(entry):
        occ_csv = os.path.join(entry, 'trajectory_occupancy.csv')
        contact_csv = os.path.join(entry, 'contact_occupancy.csv')
        if not os.path.isfile(occ_csv) and not os.path.isfile(contact_csv):
            raise ValueError(
                f"Directory '{entry}' does not contain trajectory_occupancy.csv or "
                "contact_occupancy.csv. Pass individual structure files, topology:traj "
                "pairs, or completed PandaMap trajectory output folders."
            )
        lbl = label_override or os.path.basename(os.path.normpath(entry))
        return _profile_from_occupancy_csvs(
            occ_csv=occ_csv if os.path.isfile(occ_csv) else None,
            contact_csv=contact_csv if os.path.isfile(contact_csv) else None,
            label=lbl,
            source=entry,
        )

    # Direct occupancy CSV path
    if entry.lower().endswith('.csv'):
        lbl = label_override or os.path.splitext(os.path.basename(entry))[0]
        base = os.path.basename(entry).lower()
        if 'contact' in base:
            sib = os.path.join(os.path.dirname(entry), 'trajectory_occupancy.csv')
            return _profile_from_occupancy_csvs(
                occ_csv=sib if os.path.isfile(sib) else None,
                contact_csv=entry,
                label=lbl,
                source=entry,
            )
        sib = os.path.join(os.path.dirname(entry), 'contact_occupancy.csv')
        return _profile_from_occupancy_csvs(
            occ_csv=entry,
            contact_csv=sib if os.path.isfile(sib) else None,
            label=lbl,
            source=entry,
        )

    # Separate protein + docked ligand file
    if protein_file is not None:
        lbl = label_override or os.path.splitext(os.path.basename(entry))[0]
        if aggregate_poses:
            return _profile_from_multi_pose_ligand(
                protein_file, entry, lbl,
                ligand_resname=ligand_resname,
                mapper_kwargs=mapper_kwargs,
            )
        mp = HybridProtLigMapper(
            protein_file, ligand_resname=ligand_resname, ligand_file=entry, **mapper_kwargs
        )
        return _profile_from_mapper(mp, lbl)

    # Monolithic PDB / mmCIF / PDBQT complex (auto-detect multi-MODEL ensemble)
    lbl = label_override or os.path.splitext(os.path.basename(entry))[0]
    if aggregate_poses and _count_pdb_models(entry) >= 2:
        sub = os.path.join(work_dir or '.', 'trajectories', f"{index:02d}_{re.sub(r'[^A-Za-z0-9._-]', '_', lbl)}")
        try:
            res = analyze_md_trajectory(
                topology_file=entry,
                traj_file=None,
                output_dir=sub,
                ligand_resname=ligand_resname,
                diagrams=(),
                write_fingerprints=False,
                write_timeline=False,
                write_occupancy_map=False,
                write_chord=False,
                write_microstates=False,
                **traj_kwargs,
            )
            prof = _profile_from_occupancy_csvs(
                occ_csv=res.get('occupancy_csv'),
                contact_csv=res.get('contact_occupancy_csv'),
                label=lbl,
                n_frames=res.get('n_frames'),
                source=entry,
            )
            prof['mode'] = 'ensemble'
            return prof
        except Exception as exc:
            logger.debug("Multi-MODEL Rust ensemble fallback to first model (%s)", exc)

    mp = HybridProtLigMapper(entry, ligand_resname=ligand_resname, **mapper_kwargs)
    return _profile_from_mapper(mp, lbl)


# ---------------------------------------------------------------------------
# Comparative Statistical Analysis
# ---------------------------------------------------------------------------

def _dominant_type(type_map):
    """Pick the strongest / most persistent interaction type for a (ligand, residue) cell."""
    if not type_map:
        return ''
    # Sort by highest occupancy first, breaking ties by chemical priority (H-bond/ionic > pi > hydrophobic)
    return min(
        type_map.items(),
        key=lambda kv: (-round(kv[1], 1), _PRIORITY.get(kv[0], 99), kv[0]),
    )[0]


def analyze_comparative_occupancy(profiles, min_occupancy=5.0, presence_threshold=None):
    """
    Compute comparative residue-wise occupancy profiles, selectivity indices,
    conserved-vs-specific classifications, relative residue importance scores,
    and pairwise ligand similarity matrices across ``N >= 2`` ligand profiles.
    """
    if len(profiles) < 2:
        raise ValueError("Comparative ligand analysis requires at least 2 ligands/complexes.")

    # Ensure unique ligand labels
    seen_lbl = {}
    ligands = []
    for p in profiles:
        base = str(p['label']).strip() or 'Ligand'
        seen_lbl[base] = seen_lbl.get(base, 0) + 1
        lbl = base if seen_lbl[base] == 1 else f"{base}_{seen_lbl[base]}"
        p_copy = dict(p, label=lbl)
        ligands.append(p_copy)

    n_lig = len(ligands)
    all_static = all(l['mode'] == 'static' for l in ligands)
    eff_min = 0.0 if all_static else float(min_occupancy)
    eff_pres = float(presence_threshold) if presence_threshold is not None else (
        1.0 if all_static else max(eff_min, 10.0)
    )

    # Collect union of all binding-site residues
    all_rkeys = sorted(
        {rk for l in ligands for rk in l['residues']},
        key=lambda rk: (rk[1], rk[0]),
    )

    residue_rows = []
    for rkey in all_rkeys:
        resname, resnum = rkey
        rlabel = f"{resname} {resnum}"
        occ_vec = []
        dom_types = []
        type_maps = []
        mean_dists = []

        for l in ligands:
            entry = l['residues'].get(rkey)
            if entry is None:
                occ_vec.append(0.0)
                dom_types.append('')
                type_maps.append({})
                mean_dists.append(0.0)
            else:
                occ = float(entry.get('occupancy_pct', 0.0))
                tmap = dict(entry.get('types') or {})
                occ_vec.append(occ)
                dom_types.append(_dominant_type(tmap) if occ > 0 else '')
                type_maps.append(tmap)
                mean_dists.append(float(entry.get('mean_dist', 0.0)))

        occ_arr = np.array(occ_vec, dtype=float)
        max_occ = float(occ_arr.max())
        if max_occ < eff_min or max_occ <= 0.0:
            continue

        min_occ = float(occ_arr.min())
        mean_occ = float(occ_arr.mean())
        std_occ = float(occ_arr.std())
        delta_occ = max_occ - min_occ
        n_pres = int(np.sum(occ_arr >= eff_pres))
        prevalence = 100.0 * n_pres / n_lig

        # Normalized Shannon specificity index in [0.0, 1.0]
        total_s = float(occ_arr.sum())
        if total_s > 1e-9 and n_lig >= 2:
            probs = occ_arr / total_s
            nz = probs[probs > 0]
            h_norm = float(-np.sum(nz * np.log(nz)) / math.log(n_lig))
            selectivity = float(np.clip(1.0 - h_norm, 0.0, 1.0))
        else:
            selectivity = 0.0

        dom_idx = int(np.argmax(occ_arr))
        dom_ligand = ligands[dom_idx]['label']

        # Aggregate interaction types across ligands for chemistry profile
        agg_types = defaultdict(float)
        bucket_totals = {b: 0.0 for b in _BUCKET_ORDER}
        for i_l, tmap in enumerate(type_maps):
            if occ_vec[i_l] <= 0:
                continue
            for t, t_occ in tmap.items():
                agg_types[t] += t_occ
            # Distribute this ligand's occupancy across chemistry buckets present
            if tmap:
                b_raw = defaultdict(float)
                for t, t_occ in tmap.items():
                    b_raw[_CHEM_BUCKET.get(t, 'Hydrophobic')] += max(t_occ, 1.0)
                b_sum = sum(b_raw.values()) or 1.0
                for b, bv in b_raw.items():
                    bucket_totals[b] += occ_vec[i_l] * (bv / b_sum)
            else:
                bucket_totals['Hydrophobic'] += occ_vec[i_l]

        dom_overall = _dominant_type({t: v / n_lig for t, v in agg_types.items()})
        chem_w = _CHEM_WEIGHT.get(dom_overall, 1.0)

        # Specificity classification
        if n_pres == 1 or selectivity >= 0.55:
            spec_class = 'Ligand-Specific'
        elif (prevalence >= 75.0 or (n_lig == 2 and n_pres == 2)) and selectivity < 0.25 and (
            delta_occ < 45.0 or min_occ >= 50.0
        ):
            spec_class = 'Conserved Core'
        else:
            spec_class = 'Differential'

        # Composite Relative Importance Score (0-100)
        raw_imp = (0.55 * mean_occ + 0.30 * prevalence + 0.15 * max_occ) * chem_w
        importance = float(np.clip(raw_imp / 1.25, 0.0, 100.0))

        # Mean chemistry bucket contributions (summing to mean_occ)
        bucket_mean = {b: bucket_totals[b] / n_lig for b in _BUCKET_ORDER}

        residue_rows.append({
            'residue': rlabel,
            'resname': resname,
            'resnum': resnum,
            'specificity_class': spec_class,
            'importance_score': round(importance, 2),
            'prevalence_pct': round(prevalence, 1),
            'n_ligands_present': n_pres,
            'mean_occupancy_pct': round(mean_occ, 2),
            'max_occupancy_pct': round(max_occ, 2),
            'min_occupancy_pct': round(min_occ, 2),
            'delta_occupancy_pct': round(delta_occ, 2),
            'std_occupancy_pct': round(std_occ, 2),
            'selectivity_index': round(selectivity, 3),
            'dominant_ligand': dom_ligand,
            'dominant_ligand_idx': dom_idx,
            'dominant_interaction': dom_overall,
            'occupancies': [round(v, 2) for v in occ_vec],
            'dominant_types': dom_types,
            'type_maps': type_maps,
            'mean_dists': [round(d, 2) for d in mean_dists],
            'bucket_mean': {b: round(v, 2) for b, v in bucket_mean.items()},
        })

    # Rank primarily by importance descending
    residue_rows.sort(
        key=lambda r: (-r['importance_score'], -r['mean_occupancy_pct'], r['resnum'], r['resname'])
    )

    # Pairwise ligand similarity (cosine similarity on occupancy vector + Jaccard on contacts)
    n_res = len(residue_rows)
    occ_matrix = np.zeros((n_lig, n_res), dtype=float)
    for j, r in enumerate(residue_rows):
        occ_matrix[:, j] = r['occupancies']

    cosine_mat = np.ones((n_lig, n_lig), dtype=float)
    jaccard_mat = np.ones((n_lig, n_lig), dtype=float)
    for i in range(n_lig):
        for j in range(i + 1, n_lig):
            vi, vj = occ_matrix[i], occ_matrix[j]
            ni, nj = float(np.linalg.norm(vi)), float(np.linalg.norm(vj))
            cos = float(np.dot(vi, vj) / (ni * nj)) if (ni > 1e-9 and nj > 1e-9) else 0.0
            si = set(np.where(vi >= eff_pres)[0].tolist())
            sj = set(np.where(vj >= eff_pres)[0].tolist())
            jac = float(len(si & sj) / len(si | sj)) if (si | sj) else 0.0
            cosine_mat[i, j] = cosine_mat[j, i] = round(cos, 3)
            jaccard_mat[i, j] = jaccard_mat[j, i] = round(jac, 3)

    counts_by_class = {
        cls: sum(1 for r in residue_rows if r['specificity_class'] == cls)
        for cls in ('Conserved Core', 'Differential', 'Ligand-Specific')
    }

    return {
        'all_static': all_static,
        'min_occupancy': eff_min,
        'presence_threshold': eff_pres,
        'ligands': [
            {
                'label': l['label'],
                'mode': l['mode'],
                'n_frames': l['n_frames'],
                'ligand_resname': l.get('ligand_resname', ''),
                'source': l.get('source', ''),
                'n_residues': sum(1 for r in residue_rows if r['occupancies'][idx] >= eff_pres),
            }
            for idx, l in enumerate(ligands)
        ],
        'residues': residue_rows,
        'counts_by_class': counts_by_class,
        'pairwise_cosine': cosine_mat.tolist(),
        'pairwise_jaccard': jaccard_mat.tolist(),
    }


# ---------------------------------------------------------------------------
# CSV, JSON, and 80-Column Text Report Writers
# ---------------------------------------------------------------------------

def _write_comparative_csvs(data, output_dir):
    lig_labels = [l['label'] for l in data['ligands']]
    table_csv = os.path.join(output_dir, 'comparative_occupancy_table.csv')
    fieldnames = [
        'residue', 'resname', 'resnum', 'specificity_class', 'importance_score',
        'prevalence_pct', 'n_ligands_present', 'mean_occupancy_pct',
        'max_occupancy_pct', 'min_occupancy_pct', 'delta_occupancy_pct',
        'std_occupancy_pct', 'selectivity_index', 'dominant_ligand',
        'dominant_interaction',
    ]
    for lbl in lig_labels:
        fieldnames.extend([f"{lbl}_occ_pct", f"{lbl}_type"])

    with open(table_csv, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        for r in data['residues']:
            row = {k: r[k] for k in fieldnames[:15]}
            for idx, lbl in enumerate(lig_labels):
                row[f"{lbl}_occ_pct"] = r['occupancies'][idx]
                row[f"{lbl}_type"] = r['dominant_types'][idx]
            w.writerow(row)

    types_csv = os.path.join(output_dir, 'comparative_contact_types.csv')
    with open(types_csv, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=[
            'ligand', 'mode', 'n_frames', 'residue', 'resname', 'resnum',
            'total_occupancy_pct', 'interaction_type', 'type_occupancy_pct',
            'mean_dist_A',
        ])
        w.writeheader()
        for idx, lig in enumerate(data['ligands']):
            for r in data['residues']:
                tot = r['occupancies'][idx]
                if tot <= 0:
                    continue
                tmap = r['type_maps'][idx] or {r['dominant_types'][idx] or 'hydrophobic': tot}
                for itype, t_occ in sorted(tmap.items(), key=lambda kv: (-kv[1], kv[0])):
                    w.writerow({
                        'ligand': lig['label'],
                        'mode': lig['mode'],
                        'n_frames': lig['n_frames'],
                        'residue': r['residue'],
                        'resname': r['resname'],
                        'resnum': r['resnum'],
                        'total_occupancy_pct': tot,
                        'interaction_type': itype,
                        'type_occupancy_pct': round(t_occ, 2),
                        'mean_dist_A': r['mean_dists'][idx],
                    })

    return table_csv, types_csv


def _write_comparative_json(data, output_dir):
    json_path = os.path.join(output_dir, 'comparative_occupancy.json')
    with open(json_path, 'w', encoding='utf-8') as fh:
        json.dump(data, fh, indent=2)
    return json_path


def _write_comparative_report(data, output_dir):
    report_path = os.path.join(output_dir, 'comparative_occupancy_report.txt')
    ligs = data['ligands']
    rows = data['residues']
    cnts = data['counts_by_class']
    n_lig = len(ligs)

    lines = [
        '=' * 80,
        'PandaMap · Multi-Ligand Comparative Interaction & Occupancy Report',
        '=' * 80,
        f"  Ligands compared : {n_lig} ({'static complexes' if data['all_static'] else 'MD / ensemble occupancy'})",
        f"  Pocket residues  : {len(rows)} total "
        f"({cnts['Conserved Core']} conserved core · {cnts['Differential']} differential · "
        f"{cnts['Ligand-Specific']} ligand-specific)",
        '',
        'LIGAND PANEL',
        '-' * 80,
        f"  {'Ligand':<24}{'Mode':<12}{'Frames/Poses':>14}{'Contacting Residues':>22}",
    ]
    for l in ligs:
        lines.append(
            f"  {l['label'][:23]:<24}{l['mode']:<12}{l['n_frames']:>14d}{l['n_residues']:>22d}"
        )

    lines += [
        '',
        'TOP BINDING-SITE RESIDUES BY RELATIVE IMPORTANCE',
        '-' * 80,
        f"  {'Residue':<11}{'Class':<17}{'Imp':>6}{'Mean%':>8}{'Prev':>8}{'Sel':>6}  {'Dominant Type / Ligand'}",
    ]
    for r in rows[:20]:
        prev_s = f"{r['n_ligands_present']}/{n_lig}"
        dom_t = INTERACTION_STYLE.get(r['dominant_interaction'], (r['dominant_interaction'],))[0]
        lines.append(
            f"  {r['residue']:<11}{r['specificity_class']:<17}"
            f"{r['importance_score']:>6.1f}{r['mean_occupancy_pct']:>7.1f}%{prev_s:>8}"
            f"{r['selectivity_index']:>6.2f}  {dom_t} ({r['dominant_ligand']})"
        )

    # Ligand-specific signatures
    spec_by_lig = defaultdict(list)
    for r in rows:
        if r['specificity_class'] == 'Ligand-Specific':
            spec_by_lig[r['dominant_ligand']].append(
                f"{r['residue']} ({r['max_occupancy_pct']:.0f}% {_SHORT_SYM.get(r['dominant_interaction'], '')})"
            )
    if spec_by_lig:
        lines += ['', 'LIGAND-SPECIFIC RECOGNITION SIGNATURES', '-' * 80]
        for l in ligs:
            sigs = spec_by_lig.get(l['label'], [])
            if sigs:
                lines.append(f"  {l['label']}: {', '.join(sigs[:10])}")

    # Pairwise cosine similarity
    lines += ['', 'PAIRWISE BINDING-SITE SIMILARITY (COSINE / JACCARD)', '-' * 80]
    cos_m = data['pairwise_cosine']
    jac_m = data['pairwise_jaccard']
    for i in range(n_lig):
        for j in range(i + 1, n_lig):
            lines.append(
                f"  {ligs[i]['label']} vs {ligs[j]['label']}: "
                f"cosine = {cos_m[i][j]:.3f}, Jaccard = {jac_m[i][j]:.3f}"
            )
    lines.append('=' * 80)

    with open(report_path, 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(lines) + '\n')
    return report_path


# ---------------------------------------------------------------------------
# Nature 183 mm 3-Panel Comparative Heatmap & Specificity Plate
# ---------------------------------------------------------------------------

def _repel_scatter_labels(pts_norm, texts, steps=320):
    """Simple collision repeller in normalized axes coordinates [0, 1] x [0, 1]."""
    anchors = [np.array(p, dtype=float) for p in pts_norm]
    pos = []
    for idx, p in enumerate(anchors):
        # Nudge top-edge points slightly right & down, bottom-edge points up & slightly left
        if p[1] > 0.86:
            off = np.array([0.085 + 0.02 * (idx % 2), -0.055 - 0.055 * (idx % 4)])
        elif p[1] < 0.14:
            off = np.array([-0.035 + 0.025 * (idx % 2), 0.11 + 0.055 * (idx % 4)])
        else:
            off = np.array([0.04, 0.05])
        pos.append(np.clip(p + off, [0.10, 0.09], [0.91, 0.91]))
    boxes = [np.array([0.0155 * max(len(t), 5) + 0.055, 0.068]) for t in texts]
    for _ in range(steps):
        moved = False
        for i in range(len(pos)):
            d_anc = pos[i] - anchors[i]
            dist_a = float(np.linalg.norm(d_anc))
            if dist_a > 0.24:
                pos[i] -= 0.06 * (dist_a - 0.24) * d_anc / max(dist_a, 1e-6)
            for j in range(i + 1, len(pos)):
                d = pos[i] - pos[j]
                need = 0.5 * (boxes[i] + boxes[j]) - np.abs(d)
                if need[0] > 0 and need[1] > 0:
                    axis = 1 if need[1] < need[0] else 0
                    sgn = 1.0 if d[axis] >= 0 else -1.0
                    if abs(d[axis]) < 1e-4:
                        sgn = 1.0 if (i % 2 == 0) else -1.0
                    shift = 0.52 * need[axis] + 0.004
                    pos[i][axis] += sgn * shift
                    pos[j][axis] -= sgn * shift
                    moved = True
            pos[i][0] = float(np.clip(pos[i][0], 0.10, 0.91))
            pos[i][1] = float(np.clip(pos[i][1], 0.09, 0.91))
        if not moved:
            break
    return pos


def draw_comparative_occupancy(
    data,
    output_file='comparative_occupancy_heatmap.png',
    dpi=300,
    title=None,
    theme=None,
    max_residues=22,
    interactive=True,
):
    """
    Render the Nature 183 mm 3-panel **Multi-Ligand Comparative Interaction &
    Occupancy Plate** (plus optional offline interactive HTML companion).
    """
    apply_nature_typography()
    c_theme = colours(theme)
    dark = _is_dark_theme(theme)
    bg = c_theme.get('paper', '#0E1218' if dark else '#FFFFFF')
    ink = c_theme.get('ink', '#E8EEF5' if dark else '#1A202C')
    sub_ink = '#9AA6B8' if dark else '#526071'
    grid_col = '#242C38' if dark else '#E2E8F0'
    empty_cell = '#151B26' if dark else '#F8FAFC'
    card_bg = '#151B26' if dark else '#F8FAFC'

    ligs = data['ligands']
    all_rows = data['residues']
    n_lig = len(ligs)
    if not all_rows:
        raise ValueError("No binding-site contacts detected across the compared ligands.")

    # Select top residues cleanly (preserving representation across Conserved, Differential, Specific)
    if len(all_rows) > max_residues:
        top_rows = list(all_rows[:max_residues])
    else:
        top_rows = list(all_rows)

    # Order columns cleanly by specificity group: Conserved Core -> Differential -> Ligand-Specific
    ordered_cols = sorted(
        top_rows,
        key=lambda r: (
            _CLASS_ORDER.get(r['specificity_class'], 9),
            r['dominant_ligand_idx'] if r['specificity_class'] == 'Ligand-Specific' else 0,
            -r['importance_score'],
            -r['mean_occupancy_pct'],
            r['resnum'],
        ),
    )
    n_col = len(ordered_cols)

    # Hierarchical clustering of ligands on their comparative occupancy profiles
    mat_raw = np.zeros((n_lig, n_col), dtype=float)
    for j, r in enumerate(ordered_cols):
        mat_raw[:, j] = r['occupancies']
    lig_order, merges = _average_linkage_order(mat_raw / 100.0)
    ordered_ligs = [(orig_i, ligs[orig_i]) for orig_i in lig_order]

    # Occupancy colormap (perceptual warm-slate -> Nature teal -> deep navy)
    if dark:
        occ_cmap = LinearSegmentedColormap.from_list(
            'pm_occ_dark', ['#151B26', '#164E63', '#00A087', '#4DBBD5']
        )
    else:
        occ_cmap = LinearSegmentedColormap.from_list(
            'pm_occ_light', ['#F8FAFC', '#B2EBE0', '#00A087', '#1E3A5F']
        )

    all_static = bool(data.get('all_static', False))
    fig_h = max(7.9, min(11.0, 6.5 + 0.36 * n_lig))
    fig = plt.figure(figsize=(11.4, fig_h), facecolor=bg)

    # Clean non-overlapping 3-panel geometry
    has_dend = n_lig >= 3
    den_w = 0.065 if has_dend else 0.0
    mat_left = 0.205 if has_dend else 0.145
    mat_w = 0.725 if has_dend else 0.785
    top_h = min(0.35, max(0.18, 0.042 * n_lig + 0.085))
    mat_bottom = 0.830 - top_h

    ax_den = fig.add_axes([0.022, mat_bottom, den_w, top_h]) if has_dend else None
    ax_mat = fig.add_axes([mat_left, mat_bottom, mat_w, top_h])
    ax_cbar = fig.add_axes([mat_left + mat_w + 0.014, mat_bottom, 0.013, top_h]) if not all_static else None

    bot_top = mat_bottom - 0.130
    bot_h = max(0.24, bot_top - 0.082)
    ax_imp = fig.add_axes([0.095, 0.082, 0.435, bot_h])
    ax_quad = fig.add_axes([0.595, 0.082, 0.365, bot_h])

    for a in (ax_mat, ax_imp, ax_quad):
        a.set_facecolor(bg)
    if ax_den is not None:
        ax_den.set_facecolor(bg)

    # ── Header ───────────────────────────────────────────────────────────────
    cnts = data['counts_by_class']
    main_title = title or "Multi-ligand comparative interaction & occupancy profile"
    fig.text(0.025, 0.968, main_title, fontsize=12.0, fontweight='bold', color=ink, va='top')
    mode_desc = (
        f"{n_lig} static complexes"
        if all_static
        else f"{n_lig} ligands (MD / ensemble occupancy)"
    )
    subtitle = (
        f"{mode_desc} · {len(all_rows)} pocket residues "
        f"({cnts['Conserved Core']} conserved core · {cnts['Differential']} differential · "
        f"{cnts['Ligand-Specific']} ligand-specific)"
    )
    fig.text(0.025, 0.938, subtitle, fontsize=8.3, color=sub_ink, va='top')
    fig.add_artist(plt.Line2D([0.025, 0.975], [0.912, 0.912],
                              transform=fig.transFigure, color=grid_col, lw=0.8))

    # ── Dendrogram (Panel a left margin) ─────────────────────────────────────
    if ax_den is not None:
        row_of_orig = {orig_idx: row for row, orig_idx in enumerate(lig_order)}
        node_y = {orig: float(row) for orig, row in row_of_orig.items()}
        node_x = {orig: 0.0 for orig in row_of_orig}
        max_d = max((m[2] for m in merges), default=1.0) or 1.0
        for c1, c2, dist, nid in merges:
            y1, y2 = node_y[c1], node_y[c2]
            x1, x2 = node_x[c1], node_x[c2]
            xn = dist if dist > 1e-6 else max_d * 0.15
            ax_den.plot([x1, xn, xn, x2], [y1, y1, y2, y2], color=sub_ink, lw=1.05)
            node_y[nid] = 0.5 * (y1 + y2)
            node_x[nid] = xn
        ax_den.set_xlim(max_d * 1.12, -0.05)
        ax_den.set_ylim(n_lig - 0.5, -0.5)
        ax_den.axis('off')

    # ── Panel a: Clustered Ligand x Residue Comparative Occupancy Heatmap ────
    ax_mat.set_xlim(-0.5, n_col - 0.5)
    ax_mat.set_ylim(n_lig - 0.5, -0.5)

    for row_i, (orig_i, lig_meta) in enumerate(ordered_ligs):
        for col_j, r in enumerate(ordered_cols):
            occ = r['occupancies'][orig_i]
            itype = r['dominant_types'][orig_i]
            mdist = r['mean_dists'][orig_i]

            ax_mat.add_patch(Rectangle(
                (col_j - 0.48, row_i - 0.46), 0.96, 0.92,
                facecolor=empty_cell, edgecolor=grid_col, lw=0.45, zorder=1,
            ))
            if occ <= 0:
                continue

            sym = _SHORT_SYM.get(itype, '•')
            if all_static:
                cell_col = type_colour(c_theme, itype)
                alp = float(np.clip(1.06 - (mdist - 2.4) / 4.4, 0.55, 0.95)) if mdist > 0 else 0.85
                ax_mat.add_patch(FancyBboxPatch(
                    (col_j - 0.43, row_i - 0.40), 0.86, 0.80,
                    boxstyle='round,pad=0.015,rounding_size=0.10',
                    facecolor=cell_col, edgecolor=bg, lw=0.55, alpha=alp, zorder=3,
                ))
                ax_mat.text(
                    col_j, row_i - (0.10 if mdist > 0 else 0.0), sym,
                    fontsize=6.5, fontweight='bold', color='#FFFFFF',
                    ha='center', va='center', zorder=5,
                )
                if mdist > 0:
                    ax_mat.text(
                        col_j, row_i + 0.20, f"{mdist:.1f} Å",
                        fontsize=4.7, color='#FFFFFF', alpha=0.92,
                        ha='center', va='center', zorder=5,
                    )
            else:
                frac = float(np.clip(occ / 100.0, 0.0, 1.0))
                rgba = occ_cmap(frac)
                ax_mat.add_patch(FancyBboxPatch(
                    (col_j - 0.44, row_i - 0.41), 0.88, 0.82,
                    boxstyle='round,pad=0.015,rounding_size=0.08',
                    facecolor=rgba, edgecolor=bg, lw=0.50, zorder=3,
                ))
                lum = 0.299 * rgba[0] + 0.587 * rgba[1] + 0.114 * rgba[2]
                txt_col = '#FFFFFF' if lum < 0.54 else '#1A202C'
                occ_str = f"{occ:.0f}%" if occ >= 10 else f"{occ:.1f}%"
                ax_mat.text(
                    col_j, row_i - 0.11, occ_str,
                    fontsize=6.1 if n_col <= 18 else 5.3, fontweight='bold',
                    color=txt_col, ha='center', va='center', zorder=5,
                )
                if sym:
                    ax_mat.text(
                        col_j, row_i + 0.21, sym,
                        fontsize=5.0 if n_col <= 18 else 4.5, fontweight='bold',
                        color=txt_col, alpha=0.88, ha='center', va='center', zorder=5,
                    )

    # Top specificity-class group strips & crisp vertical separators between classes
    class_spans = []
    cur_cls = None
    start_c = 0
    for col_j, r in enumerate(ordered_cols):
        cls = r['specificity_class']
        if cls != cur_cls:
            if cur_cls is not None:
                class_spans.append((cur_cls, start_c, col_j - 1))
            cur_cls = cls
            start_c = col_j
    if cur_cls is not None:
        class_spans.append((cur_cls, start_c, n_col - 1))

    for span_i, (cls, c0, c1) in enumerate(class_spans):
        cls_col = _CLASS_COLORS.get(cls, sub_ink)
        if span_i > 0:
            ax_mat.axvline(c0 - 0.5, color=ink, lw=1.0, ls='--', alpha=0.35, zorder=6)
        # Colored header strip above columns using axes-x / data-x blended transform
        trans = ax_mat.get_xaxis_transform()
        ax_mat.add_patch(Rectangle(
            (c0 - 0.45, 1.02), (c1 - c0) + 0.90, 0.055,
            transform=trans, facecolor=cls_col, edgecolor='none',
            alpha=0.88, clip_on=False, zorder=6,
        ))
        span_len = c1 - c0 + 1
        short_cls = cls if span_len >= 3 else (
            'Core' if cls == 'Conserved Core' else ('Diff.' if cls == 'Differential' else 'Spec.')
        )
        ax_mat.text(
            0.5 * (c0 + c1), 1.095, short_cls,
            transform=trans, fontsize=6.4, fontweight='bold', color=cls_col,
            ha='center', va='bottom', clip_on=False,
        )

    ax_mat.set_xticks(np.arange(n_col))
    ax_mat.set_xticklabels(
        [r['residue'] for r in ordered_cols],
        rotation=42, ha='right', fontsize=6.5, color=ink,
    )
    ylabels = []
    for _, lm in ordered_ligs:
        tag = f"({lm['n_frames']}f)" if lm['mode'] == 'md' and lm['n_frames'] else (
            f"({lm['n_frames']}p)" if lm['mode'] == 'ensemble' and lm['n_frames'] else "(static)"
        )
        name_s = lm['label'][:18]
        ylabels.append(f"{name_s} {tag}")
    ax_mat.set_yticks(np.arange(n_lig))
    ax_mat.set_yticklabels(ylabels, fontsize=6.8, fontweight='bold', color=ink)
    ax_mat.tick_params(length=0)
    for sp in ax_mat.spines.values():
        sp.set_color(grid_col)

    # Panel a label aligned cleanly with left margin below header rule
    panel_a_y = mat_bottom + top_h + 0.048
    fig.text(0.025, panel_a_y, 'a', fontsize=11.0, fontweight='bold', color=ink, va='bottom')
    panel_a_title = (
        f"Comparative interaction fingerprint ({n_lig} complexes × {n_col} pocket residues)"
        if all_static else
        f"Residue-wise interaction occupancy heatmap ({n_lig} ligands × {n_col} pocket residues)"
    )
    fig.text(0.048, panel_a_y, panel_a_title, fontsize=8.3, fontweight='bold', color=ink, va='bottom')

    if ax_cbar is not None:
        grad = np.linspace(0, 100, 256).reshape(-1, 1)
        ax_cbar.imshow(grad, aspect='auto', origin='lower', cmap=occ_cmap, extent=[0, 1, 0, 100])
        ax_cbar.set_xticks([])
        ax_cbar.yaxis.tick_right()
        ax_cbar.set_yticks([0, 25, 50, 75, 100])
        ax_cbar.set_yticklabels(['0%', '25%', '50%', '75%', '100%'], fontsize=6.0, color=sub_ink)
        ax_cbar.set_ylabel('Occupancy (%)', fontsize=6.6, color=sub_ink, labelpad=4)
        ax_cbar.yaxis.set_label_position('right')
        for sp in ax_cbar.spines.values():
            sp.set_color(grid_col)
            sp.set_linewidth(0.6)

    # ── Panel b: Residue Importance & Chemistry Stack ────────────────────────
    imp_rows = all_rows[:12]
    n_imp = len(imp_rows)
    ys = np.arange(n_imp)
    lefts = np.zeros(n_imp, dtype=float)
    for b in _BUCKET_ORDER:
        vals = np.array([r['bucket_mean'][b] for r in imp_rows], dtype=float)
        ax_imp.barh(
            ys, vals, left=lefts, height=0.66,
            color=_BUCKET_COLORS[b], edgecolor=bg, lw=0.4, alpha=0.92, label=b,
        )
        lefts += vals

    for idx_y, r in enumerate(imp_rows):
        cls_col = _CLASS_COLORS.get(r['specificity_class'], sub_ink)
        ax_imp.text(
            lefts[idx_y] + 1.6, idx_y,
            f"Imp {r['importance_score']:.0f} · {r['n_ligands_present']}/{n_lig}",
            fontsize=6.2, fontweight='bold', color=cls_col, va='center', ha='left',
        )

    ax_imp.set_yticks(ys)
    ax_imp.set_yticklabels([r['residue'] for r in imp_rows], fontsize=6.8, fontweight='bold', color=ink)
    ax_imp.invert_yaxis()
    ax_imp.set_xlim(0, max(124.0, float(lefts.max()) + 28.0))
    ax_imp.set_xlabel('Mean interaction occupancy across ligands (%)', fontsize=7.2, color=sub_ink)
    ax_imp.tick_params(axis='x', labelsize=6.5, colors=sub_ink)
    ax_imp.grid(axis='x', color=grid_col, lw=0.5, alpha=0.7)
    ax_imp.set_axisbelow(True)
    ax_imp.spines['top'].set_visible(False)
    ax_imp.spines['right'].set_visible(False)
    ax_imp.spines['left'].set_color(grid_col)
    ax_imp.spines['bottom'].set_color(grid_col)
    ax_imp.legend(
        loc='lower right', frameon=True, facecolor=card_bg, edgecolor=grid_col,
        fontsize=5.9, ncol=2, handlelength=1.1, columnspacing=0.9, labelcolor=ink,
    )
    ax_imp.text(-0.15, 1.04, 'b', transform=ax_imp.transAxes, fontsize=11.0, fontweight='bold', color=ink)
    ax_imp.text(
        -0.09, 1.04, "Residue importance & contact chemistry profile",
        transform=ax_imp.transAxes, fontsize=8.1, fontweight='bold', color=ink,
    )

    # ── Panel c: Conservation vs. Ligand Selectivity Quadrant ────────────────
    ax_quad.axvline(50.0, color=grid_col, lw=0.9, ls='--', zorder=1)
    ax_quad.axhline(0.45, color=grid_col, lw=0.9, ls='--', zorder=1)

    ax_quad.text(98, 0.42, 'Conserved core\nanchors', fontsize=6.0, color=_CLASS_COLORS['Conserved Core'],
                 ha='right', va='top', style='italic', alpha=0.85)
    ax_quad.text(98, 0.97, 'High-persistence\nselective', fontsize=6.0, color=_CLASS_COLORS['Differential'],
                 ha='right', va='top', style='italic', alpha=0.85)
    ax_quad.text(2, 0.97, 'Ligand-specific\nswitches', fontsize=6.0, color=_CLASS_COLORS['Ligand-Specific'],
                 ha='left', va='top', style='italic', alpha=0.85)

    for r in all_rows:
        col = _CLASS_COLORS.get(r['specificity_class'], sub_ink)
        sz = 26.0 + 1.15 * r['importance_score']
        ax_quad.scatter(
            [r['mean_occupancy_pct']], [r['selectivity_index']],
            s=sz, color=col, edgecolors=bg, linewidths=0.8, alpha=0.88, zorder=4,
        )

    # Annotate top representative residues cleanly without overlap
    to_label = []
    # Pick top conserved, top differential, and top specific so all quadrants have crisp callouts
    for cls, cap in (('Conserved Core', 5), ('Differential', 4), ('Ligand-Specific', 5)):
        picks = [r for r in all_rows if r['specificity_class'] == cls][:cap]
        to_label.extend(picks)
    seen_lb = set()
    uniq_label = []
    for r in to_label:
        if r['residue'] not in seen_lb:
            seen_lb.add(r['residue'])
            uniq_label.append(r)

    if uniq_label:
        pts_norm = [(r['mean_occupancy_pct'] / 100.0, r['selectivity_index']) for r in uniq_label]
        lbl_texts = [r['residue'] for r in uniq_label]
        placed = _repel_scatter_labels(pts_norm, lbl_texts)
        for r, p_norm in zip(uniq_label, placed):
            x0, y0 = r['mean_occupancy_pct'], r['selectivity_index']
            x1, y1 = p_norm[0] * 100.0, p_norm[1]
            col = _CLASS_COLORS.get(r['specificity_class'], sub_ink)
            ax_quad.plot([x0, x1], [y0, y1], color=sub_ink, lw=0.55, alpha=0.55, zorder=3)
            ax_quad.text(
                x1, y1, r['residue'], fontsize=5.8, fontweight='bold', color=col,
                ha='center', va='center', zorder=6,
                bbox=dict(boxstyle='round,pad=0.14', fc=bg, ec=col, lw=0.45, alpha=0.92),
            )

    ax_quad.set_xlim(-4, 105)
    ax_quad.set_ylim(-0.06, 1.08)
    ax_quad.set_xlabel('Mean occupancy across ligands (%)', fontsize=7.2, color=sub_ink)
    ax_quad.set_ylabel('Selectivity index (0 = universal, 1 = specific)', fontsize=7.0, color=sub_ink)
    ax_quad.tick_params(labelsize=6.5, colors=sub_ink)
    ax_quad.spines['top'].set_visible(False)
    ax_quad.spines['right'].set_visible(False)
    ax_quad.spines['left'].set_color(grid_col)
    ax_quad.spines['bottom'].set_color(grid_col)
    ax_quad.text(-0.14, 1.04, 'c', transform=ax_quad.transAxes, fontsize=11.0, fontweight='bold', color=ink)
    ax_quad.text(
        -0.07, 1.04, "Conservation vs. ligand selectivity",
        transform=ax_quad.transAxes, fontsize=8.1, fontweight='bold', color=ink,
    )

    # Compact footer note explaining glyphs
    glyph_legend = "Glyphs: HB H-bond · W water bridge · I ionic · X halogen · M metal · π aromatic · Aπ alkyl-π · H hydrophobic"
    fig.text(0.025, 0.014, glyph_legend, fontsize=6.4, color=sub_ink)

    out_dir = os.path.dirname(os.path.abspath(output_file))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    fig.savefig(output_file, dpi=dpi, facecolor=bg)
    plt.close(fig)

    if interactive:
        html_path = os.path.splitext(output_file)[0] + '.html'
        _write_comparative_html(data, html_path, title=main_title, dark=dark)

    logger.info("Comparative occupancy heatmap saved to %s", output_file)
    return output_file


def _write_comparative_html(data, html_path, title='Multi-Ligand Comparative Occupancy', dark=False):
    """Write a self-contained offline interactive comparative heatmap & table explorer."""
    payload = json.dumps(data)
    esc_title = _html.escape(title)
    bg = '#0E1218' if dark else '#F8FAFC'
    card = '#151B26' if dark else '#FFFFFF'
    ink = '#E8EEF5' if dark else '#1A202C'
    muted = '#9AA6B8' if dark else '#526071'
    border = '#242C38' if dark else '#E2E8F0'

    html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>{esc_title} · PandaMap</title>
<style>
  * {{ box-sizing: border-box; }}
  body {{
    font-family: Arial, Helvetica, -apple-system, sans-serif;
    background: {bg}; color: {ink}; margin: 0; padding: 24px 28px;
  }}
  h1 {{ margin: 0 0 6px; font-size: 20px; }}
  .sub {{ color: {muted}; font-size: 13px; margin-bottom: 16px; }}
  .bar {{ display: flex; flex-wrap: wrap; gap: 8px; align-items: center; margin-bottom: 16px; }}
  .pill {{
    border: 1px solid {border}; background: {card}; color: {ink};
    padding: 6px 12px; border-radius: 999px; font-size: 12px; font-weight: 700;
    cursor: pointer;
  }}
  .pill.active {{ background: #3C5488; color: #fff; border-color: #3C5488; }}
  .btn {{
    margin-left: auto; border: 1px solid #00A087; background: #00A087; color: #fff;
    padding: 6px 14px; border-radius: 6px; font-size: 12px; font-weight: 700; cursor: pointer;
  }}
  .panel {{
    background: {card}; border: 1px solid {border}; border-radius: 10px;
    padding: 14px 16px; overflow-x: auto; margin-bottom: 18px;
  }}
  table {{ border-collapse: collapse; width: 100%; font-size: 12px; }}
  th, td {{ padding: 7px 9px; border-bottom: 1px solid {border}; text-align: center; white-space: nowrap; }}
  th {{ cursor: pointer; user-select: none; color: {muted}; font-weight: 700; }}
  th:first-child, td:first-child {{ text-align: left; font-weight: 700; }}
  .badge {{
    display: inline-block; padding: 2px 8px; border-radius: 999px;
    font-size: 11px; font-weight: 700; color: #fff;
  }}
  .cls-core {{ background: #3C5488; }}
  .cls-diff {{ background: #D97706; }}
  .cls-spec {{ background: #E64B35; }}
  .cell-box {{
    border-radius: 5px; padding: 4px 6px; font-weight: 700; min-width: 54px; display: inline-block;
  }}
  #tip {{
    position: fixed; display: none; pointer-events: none; z-index: 99;
    background: #1A202C; color: #F8FAFC; padding: 8px 10px; border-radius: 6px;
    font-size: 11.5px; box-shadow: 0 6px 18px rgba(0,0,0,0.28); max-width: 280px;
  }}
</style>
</head>
<body>
  <h1>{esc_title}</h1>
  <div class="sub" id="summary"></div>
  <div class="bar">
    <button class="pill active" data-filter="All">All</button>
    <button class="pill" data-filter="Conserved Core">Conserved Core</button>
    <button class="pill" data-filter="Differential">Differential</button>
    <button class="pill" data-filter="Ligand-Specific">Ligand-Specific</button>
    <button class="btn" id="dlCsv">Download CSV</button>
  </div>
  <div class="panel">
    <table id="tbl"></table>
  </div>
  <div id="tip"></div>
<script>
const DATA = {payload};
const SYM = {json.dumps(_SHORT_SYM)};
let activeFilter = 'All';
let sortKey = 'importance_score';
let sortAsc = false;

const cnts = DATA.counts_by_class;
document.getElementById('summary').textContent =
  `${{DATA.ligands.length}} ligands · ${{DATA.residues.length}} pocket residues (` +
  `${{cnts['Conserved Core']}} Conserved Core · ${{cnts['Differential']}} Differential · ` +
  `${{cnts['Ligand-Specific']}} Ligand-Specific) — click any column header to sort`;

function occBg(v) {{
  if (v <= 0) return ['transparent', '{muted}'];
  if (v < 30) return ['#D1F2EB', '#1A202C'];
  if (v < 65) return ['#48C9B0', '#1A202C'];
  if (v < 85) return ['#00A087', '#FFFFFF'];
  return ['#1E3A5F', '#FFFFFF'];
}}

function clsBadge(c) {{
  const k = c === 'Conserved Core' ? 'cls-core' : (c === 'Differential' ? 'cls-diff' : 'cls-spec');
  return `<span class="badge ${{k}}">${{c}}</span>`;
}}

function render() {{
  let rows = DATA.residues.filter(r => activeFilter === 'All' || r.specificity_class === activeFilter);
  rows = rows.slice().sort((a, b) => {{
    let va, vb;
    if (sortKey.startsWith('lig_')) {{
      const idx = parseInt(sortKey.slice(4), 10);
      va = a.occupancies[idx]; vb = b.occupancies[idx];
    }} else {{
      va = a[sortKey]; vb = b[sortKey];
    }}
    if (typeof va === 'string') return sortAsc ? va.localeCompare(vb) : vb.localeCompare(va);
    return sortAsc ? (va - vb) : (vb - va);
  }});

  const hdrs = [
    ['residue', 'Residue'],
    ['specificity_class', 'Class'],
    ['importance_score', 'Importance'],
    ['prevalence_pct', 'Prevalence'],
    ['mean_occupancy_pct', 'Mean %'],
    ['selectivity_index', 'Selectivity'],
  ];
  DATA.ligands.forEach((l, i) => hdrs.push([`lig_${{i}}`, l.label]));

  let h = '<thead><tr>' + hdrs.map(([k, lbl]) =>
    `<th data-sort="${{k}}">${{lbl}}${{sortKey === k ? (sortAsc ? ' ▲' : ' ▼') : ''}}</th>`
  ).join('') + '</tr></thead><tbody>';

  for (const r of rows) {{
    h += `<tr><td>${{r.residue}}</td><td>${{clsBadge(r.specificity_class)}}</td>` +
      `<td><strong>${{r.importance_score.toFixed(1)}}</strong></td>` +
      `<td>${{r.n_ligands_present}}/${{DATA.ligands.length}} (${{r.prevalence_pct.toFixed(0)}}%)</td>` +
      `<td>${{r.mean_occupancy_pct.toFixed(1)}}%</td>` +
      `<td>${{r.selectivity_index.toFixed(2)}}</td>`;
    r.occupancies.forEach((occ, idx) => {{
      const [bgc, fgc] = occBg(occ);
      const sym = SYM[r.dominant_types[idx]] || '';
      const txt = occ > 0 ? `${{occ.toFixed(0)}}% ${{sym}}` : '—';
      const tipJson = encodeURIComponent(JSON.stringify({{
        lig: DATA.ligands[idx].label, res: r.residue, occ, dist: r.mean_dists[idx],
        types: r.type_maps[idx]
      }}));
      h += `<td><span class="cell-box" style="background:${{bgc}};color:${{fgc}}" data-tip="${{tipJson}}">${{txt}}</span></td>`;
    }});
    h += '</tr>';
  }}
  h += '</tbody>';
  const tbl = document.getElementById('tbl');
  tbl.innerHTML = h;

  tbl.querySelectorAll('th').forEach(th => {{
    th.onclick = () => {{
      const k = th.dataset.sort;
      if (sortKey === k) sortAsc = !sortAsc;
      else {{ sortKey = k; sortAsc = (k === 'residue'); }}
      render();
    }};
  }});

  const tip = document.getElementById('tip');
  tbl.querySelectorAll('.cell-box').forEach(el => {{
    el.onmousemove = (e) => {{
      const d = JSON.parse(decodeURIComponent(el.dataset.tip));
      const parts = Object.entries(d.types || {{}}).map(([k, v]) => `${{k.replace(/_/g,' ')}}: ${{v.toFixed(1)}}%`);
      tip.innerHTML = `<strong>${{d.lig}} × ${{d.res}}</strong><br>Total occupancy: ${{d.occ.toFixed(1)}}%` +
        (d.dist > 0 ? `<br>Mean dist: ${{d.dist.toFixed(2)}} Å` : '') +
        (parts.length ? `<br><hr style="border-color:#334155;margin:4px 0">` + parts.join('<br>') : '');
      tip.style.display = 'block';
      tip.style.left = (e.clientX + 14) + 'px';
      tip.style.top = (e.clientY + 14) + 'px';
    }};
    el.onmouseleave = () => {{ tip.style.display = 'none'; }};
  }});
}}

document.querySelectorAll('.pill').forEach(btn => {{
  btn.onclick = () => {{
    document.querySelectorAll('.pill').forEach(b => b.classList.remove('active'));
    btn.classList.add('active');
    activeFilter = btn.dataset.filter;
    render();
  }};
}});

document.getElementById('dlCsv').onclick = () => {{
  const ligs = DATA.ligands.map(l => l.label);
  const cols = ['residue','specificity_class','importance_score','prevalence_pct','mean_occupancy_pct','selectivity_index',...ligs];
  const lines = [cols.join(',')];
  for (const r of DATA.residues) {{
    lines.push([r.residue, r.specificity_class, r.importance_score, r.prevalence_pct, r.mean_occupancy_pct, r.selectivity_index, ...r.occupancies].join(','));
  }}
  const blob = new Blob([lines.join('\\n')], {{type: 'text/csv'}});
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = 'comparative_occupancy_table.csv';
  a.click();
}};

render();
</script>
</body>
</html>
"""
    with open(html_path, 'w', encoding='utf-8') as fh:
        fh.write(html_doc)
    return html_path


# ---------------------------------------------------------------------------
# High-Level Orchestrator: compare_ligands(...)
# ---------------------------------------------------------------------------

def compare_ligands(
    entries,
    output_dir='pandamap_comparative',
    labels=None,
    protein_file=None,
    ligand_resname=None,
    ligand_resnames=None,
    min_occupancy=5.0,
    presence_threshold=None,
    max_residues=22,
    aggregate_poses=True,
    dpi=300,
    title=None,
    color_scheme=None,
    interactive=True,
    output_format='.png',
    strict_halogens=False,
    strict_hbond_geometry=False,
    water_angle_check=True,
    protonate=False,
    ph=7.4,
    charge_overrides=None,
    smiles=None,
    start=None,
    end=None,
    threads=0,
):
    """
    Compare multiple ligands bound to the same target protein across individual
    PDB/mmCIF/docked complexes, multiple MD trajectories (``topology:traj``),
    or precomputed PandaMap trajectory output folders.

    Returns a dict with paths to ``heatmap_png``, ``heatmap_html``,
    ``occupancy_table_csv``, ``contact_types_csv``, ``json_path``,
    ``report_txt``, and the computed ``data`` dictionary.
    """
    entries = list(entries or ())
    if len(entries) < 2:
        raise ValueError(
            "compare_ligands requires at least 2 complexes, ligand files, "
            "topology:trajectory pairs, or trajectory folders."
        )
    if labels is not None and len(labels) != len(entries):
        raise ValueError(
            f"--labels count ({len(labels)}) must match number of compared ligands ({len(entries)})."
        )
    if ligand_resnames is not None and len(ligand_resnames) != len(entries):
        raise ValueError(
            f"ligand_resnames count ({len(ligand_resnames)}) must match number of entries ({len(entries)})."
        )

    os.makedirs(output_dir, exist_ok=True)
    theme = load_color_scheme(color_scheme)

    mapper_kwargs = {
        'strict_halogens': strict_halogens,
        'strict_hbond_geometry': strict_hbond_geometry,
        'water_angle_check': water_angle_check,
        'protonate': protonate,
        'ph': ph,
        'charge_overrides': charge_overrides,
        'smiles': smiles,
    }
    traj_kwargs = {
        'strict_halogens': strict_halogens,
        'strict_hbond_geometry': strict_hbond_geometry,
        'water_angle_check': water_angle_check,
        'start': start,
        'end': end,
        'threads': threads,
    }

    profiles = []
    for idx, entry in enumerate(entries, 1):
        lbl = labels[idx - 1] if labels is not None else None
        rn = ligand_resnames[idx - 1] if ligand_resnames is not None else ligand_resname
        logger.info("[%d/%d] Profiling %s...", idx, len(entries), lbl or entry)
        prof = _extract_ligand_profile(
            entry,
            index=idx,
            label_override=lbl,
            protein_file=protein_file,
            ligand_resname=rn,
            work_dir=output_dir,
            aggregate_poses=aggregate_poses,
            mapper_kwargs=mapper_kwargs,
            traj_kwargs=traj_kwargs,
        )
        profiles.append(prof)

    data = analyze_comparative_occupancy(
        profiles,
        min_occupancy=min_occupancy,
        presence_threshold=presence_threshold,
    )

    table_csv, types_csv = _write_comparative_csvs(data, output_dir)
    json_path = _write_comparative_json(data, output_dir)
    report_txt = _write_comparative_report(data, output_dir)

    ext = output_format if str(output_format).startswith('.') else f".{output_format}"
    heatmap_path = os.path.join(output_dir, f"comparative_occupancy_heatmap{ext}")
    draw_comparative_occupancy(
        data,
        output_file=heatmap_path,
        dpi=dpi,
        title=title,
        theme=theme,
        max_residues=max_residues,
        interactive=interactive,
    )
    html_path = os.path.splitext(heatmap_path)[0] + '.html' if interactive else None

    return {
        'output_dir': output_dir,
        'heatmap_png': heatmap_path,
        'heatmap_html': html_path,
        'occupancy_table_csv': table_csv,
        'contact_types_csv': types_csv,
        'json_path': json_path,
        'report_txt': report_txt,
        'data': data,
    }
