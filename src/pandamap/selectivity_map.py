"""
PandaMap 2D Selectivity & Clinical Resistance Map (``draw_selectivity_map``).

Bridges 3D protein-ligand contacts, target-family sequence conservation, and
known clinical resistance mutations onto a single Nature Portfolio 183 mm
double-column 2D chemical map:

* **Panel a — 2D Selectivity & Clinical Resistance Map**:
  * Ligand atoms carry flat NPG contact halos colored by partner-residue
    family conservation: **Potency anchors** (>= 80%, NPG Navy ``#3C5488``),
    **Intermediate** (45-79%, NPG Blue ``#4DBBD5``), and **Selectivity
    pockets** (< 45%, NPG Teal ``#00A087``).
  * Residues carrying clinical resistance mutations (e.g. EGFR ``T790M``,
    ``C797S``, ``G719S``; ABL1 ``T315I``) are flagged in NPG Red (``#E64B35``)
    both on the residue badge and directly on the contacting ligand atom.
* **Panel b — Conservation & Resistance Liability Ranking**:
  * Horizontal family-conservation profile (0-100%) separating conserved
    pan-family anchors from variable isoform-selectivity handles, with
    clinical resistance mutations annotated directly alongside affected bars.

Supports custom JSON tables (``--selectivity-data FILE``), built-in curated
clinical panels for canonical drug targets (EGFR, ABL1, BRAF, ALK, HIV-PR,
SARS-CoV-2 Mpro), optional live UniProt variant queries via ``requests``
(``fetch_uniprot=True``), and a transparent structural burial proxy when no
family MSA is supplied.
"""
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
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyBboxPatch, Patch
from Bio.PDB import NeighborSearch

from .diagram import _element
from .energy_attribution import NATURE_RC
from .figure_parts import (
    colours,
    contact_list,
    default_title,
    ligand_drawing,
    place_residues,
    residue_label,
)
from .ligand_charges import atom_display_label

logger = logging.getLogger("pandamap")

_AA3_TO_1 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
}

# ---------------------------------------------------------------------------
# Curated Offline Clinical Benchmark Panels (Canonical Drug Targets)
# Note: PDB 1M17 uses mature EGFR numbering (UniProt P00533 = PDB + 24),
# e.g. PDB THR 766 = UniProt T790 (clinical gatekeeper mutation T790M).
# ---------------------------------------------------------------------------

_CURATED_PANELS = {
    'egfr_1m17': {
        'pdb_ids': {'1M17', '4HJO', '1XKK', '2ITY', '2ITZ', '3POZ', '4ZAU', '5UG9'},
        'source': 'Human TK kinome conservation + clinical EGFR variants (P00533)',
        'uniprot': 'P00533',
        # Keys accept mature PDB numbering (offset -24) AND UniProt numbering
        'residues': {
            # Mature numbering (1M17)
            'LEU 694': {'conservation': 88, 'role': 'P-loop floor'},
            'GLY 695': {'conservation': 95, 'role': 'G-loop', 'mutations': [{'label': 'G719S', 'fold_shift': 'Sensitizing', 'clinical': True}]},
            'VAL 702': {'conservation': 91, 'role': 'Hydrophobic spine'},
            'ALA 719': {'conservation': 96, 'role': 'VAIK motif'},
            'LYS 721': {'conservation': 99, 'role': 'Catalytic Lys'},
            'GLU 738': {'conservation': 97, 'role': 'αC-helix Glu'},
            'MET 742': {'conservation': 54, 'role': 'Back pocket'},
            'LEU 764': {'conservation': 62, 'role': 'Back hydrophobic'},
            'THR 766': {'conservation': 38, 'role': 'Gatekeeper', 'mutations': [{'label': 'T790M', 'fold_shift': '>100× resist.', 'clinical': True}]},
            'GLN 767': {'conservation': 29, 'role': 'Hinge +1'},
            'LEU 768': {'conservation': 41, 'role': 'Hinge +2'},
            'MET 769': {'conservation': 86, 'role': 'Hinge backbone'},
            'PRO 770': {'conservation': 22, 'role': 'Solvent front'},
            'GLY 772': {'conservation': 74, 'role': 'Front rim'},
            'CYS 773': {'conservation': 11, 'role': 'Covalent Cys', 'mutations': [{'label': 'C797S', 'fold_shift': '>50× resist.', 'clinical': True}]},
            'LEU 820': {'conservation': 92, 'role': 'C-lobe floor'},
            'THR 830': {'conservation': 34, 'role': 'DFG−1 selectivity'},
            'ASP 831': {'conservation': 99, 'role': 'DFG Asp'},
            # UniProt P00533 numbering (2ITY / 4ZAU / AF3 models)
            'LEU 718': {'conservation': 88, 'role': 'P-loop floor', 'mutations': [{'label': 'L718Q', 'fold_shift': 'Resist.', 'clinical': True}]},
            'GLY 719': {'conservation': 95, 'role': 'G-loop', 'mutations': [{'label': 'G719S', 'fold_shift': 'Sensitizing', 'clinical': True}]},
            'VAL 726': {'conservation': 91, 'role': 'Hydrophobic spine'},
            'ALA 743': {'conservation': 96, 'role': 'VAIK motif'},
            'LYS 745': {'conservation': 99, 'role': 'Catalytic Lys'},
            'GLU 762': {'conservation': 97, 'role': 'αC-helix Glu'},
            'MET 766': {'conservation': 54, 'role': 'Back pocket'},
            'LEU 788': {'conservation': 62, 'role': 'Back hydrophobic'},
            'THR 790': {'conservation': 38, 'role': 'Gatekeeper', 'mutations': [{'label': 'T790M', 'fold_shift': '>100× resist.', 'clinical': True}]},
            'GLN 791': {'conservation': 29, 'role': 'Hinge +1'},
            'LEU 792': {'conservation': 41, 'role': 'Hinge +2', 'mutations': [{'label': 'L792H', 'fold_shift': 'Resist.', 'clinical': True}]},
            'MET 793': {'conservation': 86, 'role': 'Hinge backbone'},
            'PRO 794': {'conservation': 22, 'role': 'Solvent front'},
            'GLY 796': {'conservation': 74, 'role': 'Front rim', 'mutations': [{'label': 'G796S', 'fold_shift': 'Resist.', 'clinical': True}]},
            'CYS 797': {'conservation': 11, 'role': 'Covalent Cys', 'mutations': [{'label': 'C797S', 'fold_shift': '>50× resist.', 'clinical': True}]},
            'LEU 844': {'conservation': 92, 'role': 'C-lobe floor'},
            'THR 854': {'conservation': 34, 'role': 'DFG−1 selectivity'},
            'ASP 855': {'conservation': 99, 'role': 'DFG Asp'},
        },
    },
    'abl1': {
        'pdb_ids': {'1IEP', '2HYY', '1OPJ', '3CS9', '3QRJ'},
        'source': 'Human TK kinome conservation + clinical BCR-ABL1 variants (P00519)',
        'uniprot': 'P00519',
        'residues': {
            'TYR 253': {'conservation': 76, 'role': 'P-loop', 'mutations': [{'label': 'Y253H', 'fold_shift': '>50× resist.', 'clinical': True}]},
            'GLU 255': {'conservation': 68, 'role': 'P-loop', 'mutations': [{'label': 'E255K', 'fold_shift': '>30× resist.', 'clinical': True}]},
            'LYS 271': {'conservation': 99, 'role': 'Catalytic Lys'},
            'GLU 286': {'conservation': 97, 'role': 'αC-helix Glu'},
            'THR 315': {'conservation': 38, 'role': 'Gatekeeper', 'mutations': [{'label': 'T315I', 'fold_shift': '>100× resist.', 'clinical': True}]},
            'PHE 317': {'conservation': 42, 'role': 'Hinge', 'mutations': [{'label': 'F317L', 'fold_shift': '10× resist.', 'clinical': True}]},
            'MET 318': {'conservation': 85, 'role': 'Hinge backbone'},
            'ASP 381': {'conservation': 99, 'role': 'DFG Asp'},
            'PHE 382': {'conservation': 96, 'role': 'DFG Phe'},
        },
    },
    'hiv_pr': {
        'pdb_ids': {'1HSG', '1HVR', '2BPV', '3OXC'},
        'source': 'HIV-1 protease clade conservation + Stanford HIVdb resistance',
        'uniprot': 'P03367',
        'residues': {
            'ASP 25': {'conservation': 100, 'role': 'Catalytic triad'},
            'GLY 27': {'conservation': 99, 'role': 'Active-site loop'},
            'ASP 29': {'conservation': 96, 'role': 'Backbone anchor'},
            'ASP 30': {'conservation': 64, 'role': 'S2 subsite', 'mutations': [{'label': 'D30N', 'fold_shift': 'NFV resist.', 'clinical': True}]},
            'ILE 47': {'conservation': 58, 'role': 'Flap', 'mutations': [{'label': 'I47V', 'fold_shift': 'Resist.', 'clinical': True}]},
            'ILE 50': {'conservation': 62, 'role': 'Flap tip', 'mutations': [{'label': 'I50V', 'fold_shift': '>20× resist.', 'clinical': True}]},
            'VAL 82': {'conservation': 39, 'role': 'S1 subsite', 'mutations': [{'label': 'V82A', 'fold_shift': '>15× resist.', 'clinical': True}]},
            'ILE 84': {'conservation': 45, 'role': 'S1/S1′ subsite', 'mutations': [{'label': 'I84V', 'fold_shift': '>30× resist.', 'clinical': True}]},
        },
    },
    'sars2_mpro': {
        'pdb_ids': {'6LU7', '7VH8', '7SI9', '7RFS'},
        'source': 'Betacoronavirus Mpro conservation + clinical nirmatrelvir variants',
        'uniprot': 'P0DTD1',
        'residues': {
            'HIS 41':  {'conservation': 100, 'role': 'Catalytic dyad'},
            'MET 49':  {'conservation': 36, 'role': 'S2 subsite'},
            'PHE 140': {'conservation': 94, 'role': 'S1 oxyanion'},
            'CYS 145': {'conservation': 100, 'role': 'Catalytic Cys'},
            'HIS 163': {'conservation': 98, 'role': 'S1 specificity'},
            'MET 165': {'conservation': 72, 'role': 'S2/S4 wall'},
            'GLU 166': {'conservation': 92, 'role': 'S1 anchor', 'mutations': [{'label': 'E166V', 'fold_shift': '>100× resist.', 'clinical': True}]},
            'GLN 189': {'conservation': 31, 'role': 'S4 selectivity'},
        },
    },
}


def _normalize_res_key(resname, resnum, chain=''):
    return f"{resname.strip().upper()} {int(resnum)}"


def _lookup_residue_entry(res_dict, res):
    """Flexible lookup matching 'THR 766', 'THR 766 A', 'T766', '766', or 'A:766'."""
    rn = res.resname.strip().upper()
    num = int(res.id[1])
    ch = res.get_parent().id.strip() if res.get_parent() is not None else ''
    one = _AA3_TO_1.get(rn, '')
    candidates = [
        f"{rn} {num} {ch}".strip(),
        f"{rn} {num}",
        f"{rn}{num}",
        f"{ch}:{num}" if ch else '',
        f"{one}{num}" if one else '',
        str(num),
    ]
    lower_map = {str(k).strip().upper(): v for k, v in res_dict.items()}
    for cand in candidates:
        if cand and cand.upper() in lower_map:
            return lower_map[cand.upper()]
    return None


def _match_curated_panel(mapper, contacting_residues):
    """Match a built-in curated panel by PDB ID or canonical residue signature."""
    stem = os.path.splitext(os.path.basename(getattr(mapper, 'structure_file', '') or ''))[0].upper()
    pdb_guess = stem[:4] if len(stem) >= 4 else stem
    for panel in _CURATED_PANELS.values():
        if pdb_guess in panel['pdb_ids']:
            hits = sum(1 for r in contacting_residues if _lookup_residue_entry(panel['residues'], r) is not None)
            if hits >= 2:
                return panel
    # Signature match even if file was renamed (e.g. complex.pdb)
    for panel in _CURATED_PANELS.values():
        hits = sum(1 for r in contacting_residues if _lookup_residue_entry(panel['residues'], r) is not None)
        if hits >= max(4, int(0.55 * len(contacting_residues))):
            return panel
    return None


def _fetch_uniprot_variants(uniprot_id, timeout=4.0):
    """Best-effort live UniProt REST variant fetch using PandaMap's ``requests`` dep."""
    try:
        import requests
        url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.json"
        resp = requests.get(url, timeout=timeout, headers={'Accept': 'application/json'})
        if resp.status_code != 200:
            return {}
        data = resp.json()
        out = {}
        for feat in data.get('features', ()):
            ftype = (feat.get('type') or '').lower()
            if 'variant' not in ftype and 'mutagenesis' not in ftype:
                continue
            loc = feat.get('location', {})
            pos = loc.get('start', {}).get('value')
            if not pos:
                continue
            alt = feat.get('alternativeSequence', {})
            orig = alt.get('originalSequence', '')
            muts = alt.get('alternativeSequences', [])
            desc = (feat.get('description') or '').lower()
            if not orig or not muts:
                continue
            if any(k in desc for k in ('resist', 'drug', 'inhibitor', 'loss of binding', 'imatinib', 'erlotinib', 'gefitinib', 'osimertinib')):
                lbl = f"{orig}{pos}{muts[0]}"
                out.setdefault(str(pos), {'mutations': []})['mutations'].append({
                    'label': lbl, 'fold_shift': 'Variant', 'clinical': True,
                })
        return out
    except Exception:
        return {}


def load_selectivity_data(source):
    """Load custom conservation & clinical resistance JSON file or dict."""
    if source is None:
        return None
    if isinstance(source, str):
        with open(source, 'r', encoding='utf-8') as fh:
            data = json.load(fh)
    elif isinstance(source, dict):
        data = dict(source)
    else:
        raise TypeError("selectivity_data must be a JSON file path or dict")
    if 'residues' not in data:
        # Allow flat {residue_key: {...}} JSON directly
        data = {'source': 'Custom selectivity JSON', 'residues': data}
    return data


def analyze_selectivity(mapper, selectivity_data=None, uniprot_id=None, fetch_uniprot=False):
    """
    Compute per-contacting-residue conservation scores (0-100%), selectivity
    tier (``anchor`` / ``intermediate`` / ``selectivity``), and clinical
    resistance flags for the analyzed complex.
    """
    drawing = ligand_drawing(mapper.ligand_atoms)
    contacts = contact_list(mapper, drawing)
    multi_chain = len({c['residue'].get_parent().id for c in contacts}) > 1 if contacts else False

    by_res = {}
    for c in contacts:
        res = c['residue']
        rkey = id(res)
        if rkey not in by_res:
            by_res[rkey] = {'residue': res, 'contacts': []}
        by_res[rkey]['contacts'].append(c)
    contacting_residues = [v['residue'] for v in by_res.values()]

    custom = load_selectivity_data(selectivity_data)
    curated = None if custom is not None else _match_curated_panel(mapper, contacting_residues)
    live_muts = _fetch_uniprot_variants(uniprot_id) if (fetch_uniprot and uniprot_id) else {}

    if custom is not None:
        source_label = custom.get('source', 'Custom selectivity & resistance JSON')
        ref_table = custom.get('residues', {})
        is_estimated = False
    elif curated is not None:
        source_label = curated['source']
        ref_table = curated['residues']
        is_estimated = False
    else:
        source_label = 'Structural pocket conservation proxy (pass --selectivity-data JSON for MSA/variants)'
        ref_table = {}
        is_estimated = True

    # Precompute structural burial proxy (buried polar/catalytic residues tend to be more conserved)
    heavy_prot = [a for a in mapper.protein_atoms if _element(a) != 'H']
    ns_prot = NeighborSearch(heavy_prot) if heavy_prot else None
    catalytic_bonus = {'ASP': 18, 'GLU': 16, 'HIS': 16, 'LYS': 15, 'ARG': 12, 'CYS': 14, 'GLY': 14, 'SER': 8, 'PRO': -10}

    records = []
    for rkey, item in by_res.items():
        res = item['residue']
        rn = res.resname.strip().upper()
        lbl = residue_label(res, multi_chain)
        entry = _lookup_residue_entry(ref_table, res) if ref_table else None
        live_entry = _lookup_residue_entry(live_muts, res) if live_muts else None

        if entry is not None and 'conservation' in entry:
            cons = float(max(0.0, min(100.0, entry['conservation'])))
            role = entry.get('role', '')
            est_flag = False
        else:
            # Deterministic structural burial + physicochemical conservation proxy (20-95%)
            ca = res['CA'].coord if 'CA' in res else np.mean([a.coord for a in res.get_atoms()], axis=0)
            nbrs = len(ns_prot.search(ca, 7.5)) if ns_prot else 25
            hb_bonus = 10 if any(c['type'] in ('hydrogen_bonds', 'metal_coordination', 'ionic') for c in item['contacts']) else 0
            cons = float(max(18.0, min(95.0, 28.0 + 0.85 * nbrs + catalytic_bonus.get(rn, 0) + hb_bonus)))
            role = 'Buried pocket' if nbrs >= 42 else ('Rim / exit' if nbrs < 26 else 'Pocket wall')
            est_flag = True

        muts = []
        if entry is not None and entry.get('mutations'):
            muts.extend(entry['mutations'])
        if live_entry is not None and live_entry.get('mutations'):
            existing_lbls = {m['label'] for m in muts}
            for lm in live_entry['mutations']:
                if lm['label'] not in existing_lbls:
                    muts.append(lm)

        tier = 'anchor' if cons >= 80.0 else ('intermediate' if cons >= 45.0 else 'selectivity')
        lig_atom_indices = sorted({
            drawing['index_of'](c['ligand_atom'])
            for c in item['contacts']
            if c.get('ligand_atom') is not None
        })
        records.append({
            'res_id': rkey,
            'residue': res,
            'label': lbl,
            'conservation': round(cons, 1),
            'tier': tier,
            'role': role,
            'mutations': muts,
            'has_resistance': len(muts) > 0,
            'estimated': est_flag,
            'n_contacts': len(item['contacts']),
            'lig_atom_indices': lig_atom_indices,
            'contacts': item['contacts'],
        })

    # Order from most variable (selectivity handles) to most conserved (potency anchors)
    records.sort(key=lambda r: (r['conservation'], -r['n_contacts']))

    return {
        'records': records,
        'contacts': contacts,
        'drawing': drawing,
        'source': source_label,
        'is_estimated': is_estimated,
        'n_anchors': sum(1 for r in records if r['tier'] == 'anchor'),
        'n_selectivity': sum(1 for r in records if r['tier'] == 'selectivity'),
        'n_resistance': sum(1 for r in records if r['has_resistance']),
    }


# ---------------------------------------------------------------------------
# Main Public Renderer: draw_selectivity_map (Nature 183 mm Double-Column)
# ---------------------------------------------------------------------------

def draw_selectivity_map(
    mapper,
    output_file='selectivity_map.png',
    figsize=(7.20, 4.75),
    dpi=300,
    title=None,
    theme=None,
    selectivity_data=None,
    uniprot_id=None,
    fetch_uniprot=False,
    interactive=True,
):
    """
    Render PandaMap's Nature-grade (183 mm double-column, Arial/Helvetica
    5-8 pt, NPG flat palette) 2D Selectivity & Clinical Resistance Map.
    """
    c = colours(theme)
    paper = c['paper']
    dark = paper.lower() in ('#16181b', '#111111', '#000000', 'black')
    if dark:
        paper = '#12151A'
    ink = '#E5E7EB' if dark else '#222222'
    charcoal = '#94A3B8' if dark else '#424242'
    grid = '#242B35' if dark else '#EAEAEA'
    rule = '#2B3240' if dark else '#D9D9D9'

    # NPG Palette
    col_anchor = '#7AA2F7' if dark else '#3C5488'    # >=80% conserved potency anchor
    col_mid = '#56CCF2' if dark else '#4DBBD5'       # 45-79% tunable
    col_sel = '#2EC4B6' if dark else '#00A087'       # <45% selectivity pocket
    col_res = '#F36C5B' if dark else '#E64B35'       # clinical resistance mutation flag

    tier_col = {'anchor': col_anchor, 'intermediate': col_mid, 'selectivity': col_sel}

    data = analyze_selectivity(
        mapper,
        selectivity_data=selectivity_data,
        uniprot_id=uniprot_id,
        fetch_uniprot=fetch_uniprot,
    )
    drawing = data['drawing']
    pts = drawing['pts']
    heavy = drawing['heavy']
    layout = drawing['layout']
    unit = max(0.8, float(drawing['unit']))
    contacts = data['contacts']
    records = data['records']
    rec_by_id = {r['res_id']: r for r in records}

    with plt.rc_context(NATURE_RC):
        fig = plt.figure(figsize=figsize, facecolor=paper)
        gs = fig.add_gridspec(
            1, 2,
            width_ratios=[1.48, 1.00],
            wspace=0.28,
            left=0.032, right=0.968, top=0.848, bottom=0.145,
        )
        ax_a = fig.add_subplot(gs[0, 0])
        ax_b = fig.add_subplot(gs[0, 1])

        # ---- Panel a: 2D Selectivity & Resistance Map ----
        ax_a.set_facecolor(paper)
        ax_a.set_aspect('equal')
        ax_a.axis('off')

        # 1. Per-ligand-atom conservation & clinical-resistance contact halos
        atom_tiers = {}
        atom_resist = {}
        for r in records:
            for ai in r['lig_atom_indices']:
                # Keep strongest resistance flag or highest conservation anchor
                if r['has_resistance']:
                    atom_resist[ai] = r['mutations'][0]['label']
                if ai not in atom_tiers or r['conservation'] > atom_tiers[ai][0]:
                    atom_tiers[ai] = (r['conservation'], tier_col[r['tier']])

        for ai, (cons, hcol) in atom_tiers.items():
            ax_a.add_patch(Circle(pts[ai], unit * 0.48, fc=hcol, alpha=0.22 if not dark else 0.30,
                                  ec=hcol, lw=0.55, zorder=1.5))
        for ai, mlbl in atom_resist.items():
            ax_a.add_patch(Circle(pts[ai], unit * 0.62, fc='none', ec=col_res,
                                  lw=1.15, ls='--', zorder=5.8))

        # 2. Place contacting residues cleanly around the ligand
        centres = place_residues(contacts, pts) if contacts else {}
        box_w = unit * 2.25
        box_h = unit * 0.88

        # Draw contact connectors
        seen_pair = set()
        for cnt in contacts:
            rid = id(cnt['residue'])
            if rid not in centres or rid not in rec_by_id:
                continue
            rec = rec_by_id[rid]
            target = cnt['target']
            rxy = centres[rid]
            pkey = (rid, round(float(target[0]), 2), round(float(target[1]), 2))
            if pkey in seen_pair:
                continue
            seen_pair.add(pkey)
            d = rxy - target
            ln = max(1e-6, float(np.linalg.norm(d)))
            u = d / ln
            p_start = target + u * (unit * 0.32)
            p_end = rxy - u * (unit * 0.56)
            lcol = col_res if rec['has_resistance'] else tier_col[rec['tier']]
            ax_a.plot([p_start[0], p_end[0]], [p_start[1], p_end[1]],
                      color=lcol, lw=1.05 if rec['has_resistance'] else 0.72,
                      ls='--' if rec['has_resistance'] else '-',
                      alpha=0.88 if rec['has_resistance'] else 0.68, zorder=2.2)

        # Draw crisp skeletal 2D ligand
        double_set = set(layout.get('double', ()))
        for i, j in layout['bonds']:
            p1, p2 = pts[i], pts[j]
            key = (min(i, j), max(i, j))
            if key in double_set:
                dv = p2 - p1
                ln = max(1e-6, float(np.linalg.norm(dv)))
                off = np.array([-dv[1], dv[0]]) / ln * (unit * 0.055)
                ax_a.plot([p1[0] + off[0], p2[0] + off[0]], [p1[1] + off[1], p2[1] + off[1]],
                          color=ink, lw=1.10, solid_capstyle='round', zorder=4)
                ax_a.plot([p1[0] - off[0], p2[0] - off[0]], [p1[1] - off[1], p2[1] - off[1]],
                          color=ink, lw=1.10, solid_capstyle='round', zorder=4)
            else:
                ax_a.plot([p1[0], p2[0]], [p1[1], p2[1]],
                          color=ink, lw=1.30, solid_capstyle='round', zorder=4)

        for ring in layout.get('rings', ()):
            rpts = pts[list(ring)]
            rc = rpts.mean(axis=0)
            rad_r = float(np.mean(np.linalg.norm(rpts - rc, axis=1))) * 0.62
            ax_a.add_patch(Circle(rc, rad_r, fc='none', ec=charcoal, lw=0.70, ls='--', zorder=3.5))

        for i, a in enumerate(heavy):
            el = _element(a)
            lbl, is_chg = atom_display_label(a, fmt='mpl')
            if el != 'C' or is_chg:
                ecol = {'O': '#E64B35', 'N': col_anchor, 'S': '#B45309',
                        'P': '#C2410C', 'F': '#00A087', 'CL': '#00A087'}.get(el, ink)
                if is_chg:
                    ax_a.text(pts[i, 0], pts[i, 1], lbl, ha='center', va='center',
                              fontsize=5.3, fontweight='bold', color=ecol, zorder=5.5,
                              bbox=dict(boxstyle='round,pad=0.12', fc=paper, ec='none'))
                else:
                    ax_a.scatter([pts[i, 0]], [pts[i, 1]], s=54, fc=paper, ec='none', zorder=5)
                    ax_a.text(pts[i, 0], pts[i, 1], lbl, ha='center', va='center',
                              fontsize=5.8, fontweight='bold', color=ecol, zorder=5.5)

        # Draw flat Nature-style residue badges color-coded by conservation + resistance callout
        extents = [pts.copy()]
        for rid, rxy in centres.items():
            rec = rec_by_id[rid]
            tcol = tier_col[rec['tier']]
            ec_col = col_res if rec['has_resistance'] else tcol
            lw_b = 1.15 if rec['has_resistance'] else 0.70
            fc_box = '#231618' if (dark and rec['has_resistance']) else ('#FFF5F4' if rec['has_resistance'] else paper)

            ax_a.add_patch(FancyBboxPatch(
                (rxy[0] - box_w * 0.5, rxy[1] - box_h * 0.5), box_w, box_h,
                boxstyle='square,pad=0.02', fc=fc_box, ec=ec_col, lw=lw_b, zorder=6.5,
            ))
            # Left conservation accent bar inside card
            ax_a.add_patch(FancyBboxPatch(
                (rxy[0] - box_w * 0.5, rxy[1] - box_h * 0.5), unit * 0.14, box_h,
                boxstyle='square,pad=0.0', fc=tcol, ec='none', zorder=7.0,
            ))
            sub_txt = f"{rec['conservation']:.0f}%"
            if rec['has_resistance']:
                sub_txt = f"{rec['mutations'][0]['label']} · {rec['conservation']:.0f}%"
            ax_a.text(rxy[0] + unit * 0.06, rxy[1] + box_h * 0.16, rec['label'],
                      ha='center', va='center', fontsize=5.1, fontweight='bold', color=ink, zorder=7.5)
            ax_a.text(rxy[0] + unit * 0.06, rxy[1] - box_h * 0.21, sub_txt,
                      ha='center', va='center', fontsize=4.6,
                      fontweight='bold' if rec['has_resistance'] else 'normal',
                      color=col_res if rec['has_resistance'] else tcol, zorder=7.5)
            extents.append(np.array([rxy - np.array([box_w * 0.58, box_h * 0.65]),
                                     rxy + np.array([box_w * 0.58, box_h * 0.65])]))

        ext_all = np.vstack(extents)
        ax_a.set_xlim(ext_all[:, 0].min() - unit * 0.45, ext_all[:, 0].max() + unit * 0.45)
        ax_a.set_ylim(ext_all[:, 1].min() - unit * 0.45, ext_all[:, 1].max() + unit * 0.45)

        # ---- Panel b: Conservation & Clinical Resistance Bar Chart ----
        ax_b.set_facecolor(paper)
        top_recs = records[:14]
        if top_recs:
            y_idx = np.arange(len(top_recs))[::-1]
            for yi, rec in zip(y_idx, top_recs):
                bcol = tier_col[rec['tier']]
                ax_b.barh(yi, rec['conservation'], height=0.60, color=bcol, edgecolor='none', alpha=0.90, zorder=3)
                if rec['has_resistance']:
                    m_lbl = rec['mutations'][0]['label']
                    f_sh = rec['mutations'][0].get('fold_shift', '')
                    tag = f"{rec['conservation']:.0f}%  {m_lbl}" + (f" ({f_sh})" if f_sh else "")
                    ax_b.scatter([rec['conservation']], [yi], s=18, fc=col_res, ec=paper, lw=0.5, zorder=5)
                    ax_b.text(rec['conservation'] + 2.5, yi, tag, ha='left', va='center',
                              fontsize=5.0, fontweight='bold', color=col_res, zorder=5)
                else:
                    role_s = f" · {rec['role']}" if rec['role'] and len(rec['role']) <= 16 else ""
                    ax_b.text(rec['conservation'] + 2.0, yi, f"{rec['conservation']:.0f}%{role_s}",
                              ha='left', va='center', fontsize=4.9, color=charcoal, zorder=4)
            ax_b.set_yticks(y_idx)
            ax_b.set_yticklabels([r['label'] for r in top_recs], fontsize=5.3, color=ink)
            for tlbl, rec in zip(ax_b.get_yticklabels(), top_recs):
                if rec['has_resistance']:
                    tlbl.set_color(col_res)
                    tlbl.set_fontweight('bold')
            ax_b.axvline(45.0, color=col_sel, lw=0.55, ls=':', alpha=0.80, zorder=2)
            ax_b.axvline(80.0, color=col_anchor, lw=0.55, ls=':', alpha=0.80, zorder=2)
            ax_b.set_xlim(0.0, 152.0)
            ax_b.set_xticks([0, 25, 50, 75, 100])
            ax_b.set_xticklabels(['0%', '25%', '50%', '75%', '100%'], fontsize=5.3, color=charcoal)
        else:
            ax_b.text(0.5, 0.5, 'No contacting residues detected', ha='center', va='center',
                      fontsize=6.0, color=charcoal, transform=ax_b.transAxes)
            ax_b.set_yticks([])
            ax_b.set_xlim(0, 100)

        ax_b.set_xlabel('Family conservation (%) — variable ↑ vs. conserved ↓', fontsize=5.9, color=charcoal)
        ax_b.grid(axis='x', color=grid, lw=0.4)
        for sp in ('top', 'right'):
            ax_b.spines[sp].set_visible(False)
        for sp in ('left', 'bottom'):
            ax_b.spines[sp].set_color(charcoal)

        # ---- Uniform Nature 8 pt bold lowercase panel labels ----
        fig.canvas.draw()
        top_y_ref = ax_b.get_position().y1 + 0.015
        for ax_p, letter, desc in (
            (ax_a, 'a', '2D selectivity pockets, potency anchors & resistance flags'),
            (ax_b, 'b', 'Residue conservation & clinical mutation liabilities'),
        ):
            bb = ax_p.get_position()
            fig.text(bb.x0, top_y_ref, letter, fontsize=8.0, fontweight='bold', color=ink, ha='left', va='bottom')
            fig.text(bb.x0 + 0.018, top_y_ref, desc, fontsize=6.3, color=charcoal, ha='left', va='bottom')

        # Quiet Nature masthead
        main_title = title or default_title(mapper, 'Selectivity & clinical resistance map')
        fig.text(0.032, 0.952, main_title, fontsize=7.6, fontweight='bold', color=ink, va='center')
        fig.text(
            0.032, 0.922,
            f"{data['n_anchors']} potency anchors (≥80%)  ·  {data['n_selectivity']} selectivity pockets (<45%)  ·  "
            f"{data['n_resistance']} clinical resistance site{'s' if data['n_resistance'] != 1 else ''}  ·  "
            f"Source: {data['source']}",
            fontsize=5.5, color=charcoal, va='center',
        )
        fig.add_artist(Line2D([0.032, 0.968], [0.896, 0.896], transform=fig.transFigure, color=rule, lw=0.55))

        # Flat bottom legend
        handles = [
            Patch(fc=col_anchor, ec='none', label='Conserved potency anchor (≥80%)'),
            Patch(fc=col_mid, ec='none', label='Intermediate conservation (45–79%)'),
            Patch(fc=col_sel, ec='none', label='Variable selectivity pocket (<45%)'),
            Line2D([0], [0], color=col_res, lw=1.2, ls='--', marker='o', ms=4.0, mfc=col_res,
                   label='Clinical resistance mutation site'),
        ]
        fig.legend(
            handles=handles, loc='lower center', bbox_to_anchor=(0.50, 0.014),
            ncol=4, frameon=False, fontsize=5.3, handlelength=1.2, columnspacing=1.0,
            labelcolor=charcoal,
        )

        os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)
        is_html_only = os.path.splitext(output_file)[1].lower() == '.html'
        if not is_html_only:
            fig.savefig(output_file, dpi=dpi, facecolor=paper)
            logger.info(f"Selectivity & resistance map saved to {output_file}")
        plt.close(fig)

    if interactive or is_html_only:
        html_path = output_file if is_html_only else os.path.splitext(output_file)[0] + '.html'
        _write_selectivity_html(html_path, main_title, data, dark)
    return output_file


def _write_selectivity_html(path, title, data, dark):
    esc = lambda s: _html.escape(str(s), quote=True)
    paper = '#12151A' if dark else '#FFFFFF'
    card = '#171C24' if dark else '#F8FAFC'
    ink = '#E5E7EB' if dark else '#222222'
    muted = '#94A3B8' if dark else '#424242'
    bdr = '#242B35' if dark else '#E2E8F0'

    def _fmt_muts(r):
        if not r['mutations']:
            return '—'
        return ', '.join(
            f"{m['label']}" + (f" ({m['fold_shift']})" if m.get('fold_shift') else '')
            for m in r['mutations']
        )

    rows = ''.join(
        f"<tr><td><b>{esc(r['label'])}</b></td><td>{r['conservation']:.0f}%</td><td>{esc(r['tier'])}</td>"
        f"<td>{esc(r['role'] or '—')}</td><td>{esc(_fmt_muts(r))}</td><td>{r['n_contacts']}</td></tr>"
        for r in data['records']
    )
    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{esc(title)}</title>
<style>
  body{{margin:0;background:{paper};color:{ink};font:13px/1.5 "Helvetica Neue",Helvetica,Arial,sans-serif}}
  main{{max-width:980px;margin:0 auto;padding:24px 18px}}
  h1{{font-size:17px;margin:0 0 6px}} p{{color:{muted};margin:0 0 14px}}
  table{{width:100%;border-collapse:collapse;background:{card};border:1px solid {bdr}}}
  th,td{{padding:7px 10px;border-bottom:1px solid {bdr};text-align:left;font-size:12.5px}}
  th{{color:{muted};font-weight:600}}
</style></head><body><main>
<h1>{esc(title)}</h1>
<p>Source: {esc(data['source'])}</p>
<table><thead><tr><th>Residue</th><th>Conservation</th><th>Tier</th><th>Pocket Role</th><th>Clinical Mutations</th><th>Contacts</th></tr></thead>
<tbody>{rows or '<tr><td colspan="6">No contacting residues</td></tr>'}</tbody></table>
</main></body></html>"""
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(page)
    logger.info(f"Interactive selectivity table saved to {path}")
