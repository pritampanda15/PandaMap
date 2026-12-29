"""
MetalloMap: Nature-grade (183 mm double-column, NPG palette, Helvetica/Arial
5–8 pt) Metalloprotein Coordination Wheel & Heme Site-of-Metabolism (SoM)
Audit (``--diagrams metallo``, ``analyze_metal_coordination``,
``draw_metallo_map``).

Zero extra dependencies (pure NumPy + Matplotlib + BioPython):

* **Mode 1 — Coordination Wheel & Quantitative Bond-Valence Plate** (Zn2+,
  Mg2+, Mn2+, Cu2+, Ca2+, non-heme Fe2+/3+, Co2+, Ni2+, etc.):
    - **Panel a**: 1st-shell coordination sphere (protein donors in NPG Navy,
      ligand MBG chelation in NPG Red with subtle translucent chelate bite
      wedge) and 2nd-shell H-bond halo (NPG Teal).
    - **Panel b**: Quantitative 1st-shell bond-length & Brown–Altermatt bond
      valence (``s_ij``) bar chart against ideal crystallographic reference
      ranges.
    - **Panel c**: Nature booktabs coordination validation & pocket
      stratigraphy table (CN, denticity, Yang tau_4 / Addison tau_5 /
      octahedral distortion, BVS, chelate bite angle, Kabsch ideal-polyhedron
      RMSD, channel walls, and solvent rim).

* **Mode 2 — Heme / CYP450 Cross-Section & Site-of-Metabolism (SoM) Plate**
  (automatically selected when the active metal resides in a heme/porphyrin
  cofactor such as ``HEM``/``HEC``/``HEA``/``HEB``):
    - **Panel a**: Side-elevation Protoporphyrin IX heme plane
      (``NA — NB — [Fe] — NC — ND``), proximal axial ligand, concentric
      Type-II (<= 3.0 A) & Compound-I SoM (<= 5.0 A) distal half-shells,
      3D-projected ligand skeleton, and key distal pocket anchors.
    - **Panel b**: Quantitative radial distance-to-Fe profile across direct
      coordinating donors and putative C–H / N / S Sites of Metabolism with
      3.0 A (Type-II) and 5.0 A (SoM) mechanistic thresholds.
    - **Panel c**: Nature booktabs heme geometry & DDI audit table.

* Optionally writes a standalone offline interactive ``*_metallo.html`` report.
"""
import html as _html
import itertools
import logging
import math
import os

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Arc, Circle, Polygon, RegularPolygon, Wedge
from Bio.PDB import NeighborSearch

from .diagram import _PRIORITY, _element
from .figure_parts import NATURE_FONT_RC, apply_nature_typography, colours
from .ligand2d import find_bonds
from .structure_io import HEME_RESNAMES

logger = logging.getLogger("pandamap")

# ---------------------------------------------------------------------------
# Strict Nature / NPG Color Palette (Nature_Figure_SKILL.md)
# ---------------------------------------------------------------------------
_NPG_RED = '#E64B35'      # Ligand MBG chelation / Type-II Fe ligation / emphasis
_NPG_BLUE = '#4DBBD5'     # Solvent rim / coordinating waters / outer reference
_NPG_TEAL = '#00A087'     # 2nd-shell H-bonds / validated OK / distal polar anchors
_NPG_NAVY = '#3C5488'     # Protein 1st-shell donors / heme frame / reference
_NPG_SALMON = '#F39B7F'   # Soft chelate wedge / 5.0 A SoM accent
_NPG_CHARCOAL = '#424242' # Neutral text / axes / booktabs rules
_NPG_DEEP = '#3D1B24'     # Alternate deep warm neutral

_NATURE_RC = {
    **NATURE_FONT_RC,
    'axes.linewidth': 0.65,
    'axes.edgecolor': _NPG_CHARCOAL,
    'xtick.major.width': 0.60,
    'ytick.major.width': 0.60,
    'xtick.major.size': 2.6,
    'ytick.major.size': 2.6,
    'xtick.labelsize': 5.8,
    'ytick.labelsize': 5.8,
}

# ---------------------------------------------------------------------------
# Inorganic chemistry constants (Brown-Altermatt 1985 / Brese-O'Keeffe 1991 /
# Gagne-Hawthorne 2015 bond-valence parameters, B = 0.37 A)
# ---------------------------------------------------------------------------
_BVS_B = 0.37

_BVS_R0 = {
    'ZN': {'O': 1.704, 'N': 1.776, 'S': 2.090, 'CL': 2.010, 'F': 1.620, 'P': 2.130, 'C': 1.850},
    'MG': {'O': 1.693, 'N': 1.850, 'S': 2.180, 'CL': 2.080, 'F': 1.578},
    'FE': {'O': 1.759, 'N': 1.860, 'S': 2.149, 'CL': 2.090, 'C': 1.840},
    'MN': {'O': 1.790, 'N': 1.880, 'S': 2.200, 'CL': 2.130},
    'CA': {'O': 1.967, 'N': 2.140, 'S': 2.450, 'CL': 2.370, 'F': 1.842},
    'CU': {'O': 1.679, 'N': 1.713, 'S': 2.054, 'CL': 2.000},
    'CO': {'O': 1.692, 'N': 1.760, 'S': 2.060, 'CL': 2.010},
    'NI': {'O': 1.654, 'N': 1.750, 'S': 2.040, 'CL': 2.020},
    'NA': {'O': 1.803, 'N': 1.930, 'S': 2.280, 'CL': 2.150},
    'K':  {'O': 2.132, 'N': 2.260, 'CL': 2.519},
    'LI': {'O': 1.466, 'N': 1.610},
    'CD': {'O': 1.904, 'N': 1.960, 'S': 2.290, 'CL': 2.230},
    'HG': {'O': 1.972, 'N': 2.030, 'S': 2.308, 'CL': 2.250},
    'PT': {'O': 1.879, 'N': 1.930, 'S': 2.240, 'CL': 2.170},
    'PD': {'O': 1.792, 'N': 1.850, 'S': 2.170, 'CL': 2.110},
    'MO': {'O': 1.907, 'N': 1.980, 'S': 2.280},
}

# Typical crystallographic 1st-shell bond-length band (low, high) in A (Harding 2006)
_TYPICAL_BOND_BAND = {
    'ZN': (1.95, 2.20), 'MG': (2.00, 2.25), 'FE': (1.95, 2.35),
    'MN': (2.05, 2.30), 'CA': (2.25, 2.55), 'CU': (1.90, 2.20),
    'CO': (1.95, 2.20), 'NI': (1.95, 2.20), 'NA': (2.30, 2.60),
    'K':  (2.65, 2.95),
}

_EXPECTED_VALENCE = {
    'ZN': 2.0, 'MG': 2.0, 'FE': 2.0, 'MN': 2.0, 'CA': 2.0, 'CU': 2.0,
    'CO': 2.0, 'NI': 2.0, 'CD': 2.0, 'HG': 2.0, 'PT': 2.0, 'PD': 2.0,
    'SR': 2.0, 'BA': 2.0, 'NA': 1.0, 'K': 1.0, 'LI': 1.0, 'RU': 2.0,
    'MO': 4.0, 'V': 4.0, 'W': 4.0,
}

_ION_CHARGE_LABEL = {
    'ZN': 'Zn2+', 'MG': 'Mg2+', 'CA': 'Ca2+', 'MN': 'Mn2+', 'CU': 'Cu2+',
    'CO': 'Co2+', 'NI': 'Ni2+', 'CD': 'Cd2+', 'HG': 'Hg2+', 'PT': 'Pt2+',
    'PD': 'Pd2+', 'SR': 'Sr2+', 'BA': 'Ba2+', 'FE': 'Fe2+', 'NA': 'Na+',
    'K': 'K+', 'LI': 'Li+', 'RU': 'Ru2+', 'MO': 'Mo',
}

_ION_MATH_LABEL = {
    'Zn2+': r'$\mathbf{Zn^{2+}}$',
    'Mg2+': r'$\mathbf{Mg^{2+}}$',
    'Ca2+': r'$\mathbf{Ca^{2+}}$',
    'Mn2+': r'$\mathbf{Mn^{2+}}$',
    'Cu2+': r'$\mathbf{Cu^{2+}}$',
    'Co2+': r'$\mathbf{Co^{2+}}$',
    'Ni2+': r'$\mathbf{Ni^{2+}}$',
    'Cd2+': r'$\mathbf{Cd^{2+}}$',
    'Hg2+': r'$\mathbf{Hg^{2+}}$',
    'Pt2+': r'$\mathbf{Pt^{2+}}$',
    'Pd2+': r'$\mathbf{Pd^{2+}}$',
    'Sr2+': r'$\mathbf{Sr^{2+}}$',
    'Ba2+': r'$\mathbf{Ba^{2+}}$',
    'Fe2+': r'$\mathbf{Fe^{2+}}$',
    'Fe3+': r'$\mathbf{Fe^{3+}}$',
    'Na+':  r'$\mathbf{Na^{+}}$',
    'K+':   r'$\mathbf{K^{+}}$',
    'Li+':  r'$\mathbf{Li^{+}}$',
    'Ru2+': r'$\mathbf{Ru^{2+}}$',
}
_ION_MATH_REGULAR = {k: v.replace(r'\mathbf{', r'\mathrm{') for k, v in _ION_MATH_LABEL.items()}

_GREEK_ATOMS = {
    'OD1': 'Oδ1', 'OD2': 'Oδ2', 'OE1': 'Oε1', 'OE2': 'Oε2',
    'ND1': 'Nδ1', 'ND2': 'Nδ2', 'NE': 'Nε', 'NE1': 'Nε1', 'NE2': 'Nε2',
    'NH1': 'Nη1', 'NH2': 'Nη2', 'NZ': 'Nζ',
    'OG': 'Oγ', 'OG1': 'Oγ1', 'OH': 'Oη',
    'SG': 'Sγ', 'SD': 'Sδ',
}

_DONOR_ELEMENTS = frozenset({'O', 'N', 'S', 'P', 'SE', 'CL', 'F', 'BR'})
_HYDROPHOBIC_AA = frozenset({'ALA', 'VAL', 'LEU', 'ILE', 'MET', 'PHE', 'TRP', 'PRO', 'TYR'})
_AROMATIC_WALL_AA = frozenset({'PHE', 'TYR', 'TRP'})

_IDEAL_POLYHEDRA = {
    2: {'Linear': np.array([[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]])},
    3: {
        'Trigonal Planar': np.array([
            [1.0, 0.0, 0.0],
            [-0.5, math.sqrt(3) / 2, 0.0],
            [-0.5, -math.sqrt(3) / 2, 0.0],
        ]),
    },
    4: {
        'Tetrahedral': np.array([
            [1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1],
        ], dtype=float) / math.sqrt(3.0),
        'Square Planar': np.array([
            [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0],
        ], dtype=float),
    },
    5: {
        'Square Pyramidal': np.array([
            [0, 0, 1], [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0],
        ], dtype=float),
        'Trigonal Bipyramidal': np.array([
            [0, 0, 1], [0, 0, -1],
            [1, 0, 0], [-0.5, math.sqrt(3) / 2, 0], [-0.5, -math.sqrt(3) / 2, 0],
        ], dtype=float),
    },
    6: {
        'Octahedral': np.array([
            [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1],
        ], dtype=float),
    },
}


def _is_dark_theme(theme):
    c = colours(theme)
    paper = to_rgb(c.get('paper', '#ffffff'))
    return (0.299 * paper[0] + 0.587 * paper[1] + 0.114 * paper[2]) < 0.45


def _ion_mpl(ion_label, bold=True):
    tbl = _ION_MATH_LABEL if bold else _ION_MATH_REGULAR
    return tbl.get(ion_label, ion_label)


def _fmt_atom_greek(atom_name):
    nm = (atom_name or '').strip().upper()
    return _GREEK_ATOMS.get(nm, nm)


def _fmt_res_short(res):
    rn = res.resname.strip().capitalize()
    return f"{rn}{res.id[1]}"


def _angle_deg(a_xyz, center_xyz, b_xyz):
    u = np.asarray(a_xyz, dtype=float) - np.asarray(center_xyz, dtype=float)
    v = np.asarray(b_xyz, dtype=float) - np.asarray(center_xyz, dtype=float)
    nu = float(np.linalg.norm(u))
    nv = float(np.linalg.norm(v))
    if nu < 1e-6 or nv < 1e-6:
        return 0.0
    cos_t = max(-1.0, min(1.0, float(np.dot(u, v) / (nu * nv))))
    return math.degrees(math.acos(cos_t))


def _first_shell_limit(m_el, d_el, default_lim, is_heme_flag=False):
    m_u = (m_el or '').strip().upper()
    d_u = (d_el or '').strip().upper()
    is_large_donor = d_u in ('S', 'P', 'CL', 'BR', 'SE')
    if is_heme_flag and is_large_donor:
        return max(default_lim, 2.90)
    if m_u in ('ZN', 'CU', 'NI', 'CO'):
        return min(default_lim, 2.65 if is_large_donor else 2.48)
    if m_u in ('MG', 'MN', 'FE'):
        return min(default_lim, 2.75 if is_large_donor else 2.58)
    return default_lim


def _filter_chelator_donors(metal_xyz, candidates):
    """Drop non-chelating covalent bridge atoms (e.g. hydroxamate N1 bonded to
    O1 at < 1.65 A with O1-Zn-N1 angle < 50 deg)."""
    accepted = []
    for rec in sorted(candidates, key=lambda r: r['distance']):
        skip = False
        for prev in accepted:
            if float(np.linalg.norm(rec['coord'] - prev['coord'])) < 1.65:
                if _angle_deg(prev['coord'], metal_xyz, rec['coord']) < 50.0:
                    skip = True
                    break
        if not skip:
            accepted.append(rec)
    return accepted


def _kabsch_rmsd(P, Q):
    H = P.T @ Q
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, -1.0 if d < 0 else 1.0])
    R = Vt.T @ D @ U.T
    diff = (P @ R.T) - Q
    return float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))


def _best_ideal_polyhedron_rmsd(center_xyz, donor_xyz_list, preferred_geom=None):
    n = len(donor_xyz_list)
    if n < 2 or n not in _IDEAL_POLYHEDRA:
        return None, None
    vecs = np.asarray(donor_xyz_list, dtype=float) - np.asarray(center_xyz, dtype=float)
    mean_d = float(np.mean(np.linalg.norm(vecs, axis=1)))
    if mean_d < 1e-4:
        return None, None
    candidates = _IDEAL_POLYHEDRA[n]
    geom_items = ([(preferred_geom, candidates[preferred_geom])]
                  if preferred_geom and preferred_geom in candidates
                  else list(candidates.items()))
    best_rmsd, best_name = None, None
    for gname, ideal_u in geom_items:
        Q_base = ideal_u * mean_d
        local_best = float('inf')
        for perm in itertools.permutations(range(n)):
            r = _kabsch_rmsd(vecs, Q_base[list(perm)])
            if r < local_best:
                local_best = r
        if best_rmsd is None or local_best < best_rmsd:
            best_rmsd, best_name = local_best, gname
    return best_rmsd, best_name


def _compute_bvs(metal_el, donors, is_heme=False):
    el_u = (metal_el or '').strip().upper()
    params = _BVS_R0.get(el_u, {})
    total = 0.0
    contributions = []
    for d in donors:
        d_el = (d.get('element') or '').strip().upper()
        dist = float(d['distance'])
        r0 = params.get(d_el, params.get('O', 1.75))
        s_ij = math.exp((r0 - dist) / _BVS_B)
        total += s_ij
        contributions.append(s_ij)
    expected = 3.0 if (el_u == 'FE' and is_heme) else _EXPECTED_VALENCE.get(el_u, 2.0)
    if expected <= 1.2:
        ok_lo, ok_hi = 0.65, 1.45
    elif expected >= 2.8:
        ok_lo, ok_hi = 2.10, 3.65
    else:
        ok_lo, ok_hi = 1.55, 2.55
    status = 'OK' if (ok_lo <= total <= ok_hi) else ('Low' if total < ok_lo else 'High')
    return total, expected, status, contributions


def _classify_geometry(center_xyz, donors):
    cn = len(donors)
    if cn == 0:
        return {
            'cn': 0, 'geometry': 'Uncoordinated', 'short_geom': 'None',
            'index_label': None, 'index_mpl': None, 'index_short_mpl': None,
            'index_value': None, 'rmsd_A': None, 'all_angles': [],
        }
    coords = [d['coord'] for d in donors]
    angles = sorted(
        (_angle_deg(coords[i], center_xyz, coords[j])
         for i in range(cn) for j in range(i + 1, cn)),
        reverse=True,
    )
    index_label = index_mpl = index_short_mpl = None
    index_value = None
    preferred_ideal = None

    if cn == 1:
        geom, short_g = 'Monocoordinated', 'Mono'
    elif cn == 2:
        geom = 'Linear' if angles[0] >= 150.0 else 'Bent'
        short_g, preferred_ideal = geom, 'Linear'
    elif cn == 3:
        geom = 'Trigonal Planar' if sum(angles) >= 345.0 else 'Trigonal Pyramidal'
        short_g = 'Trig. pl.' if 'Planar' in geom else 'Trig. pyr.'
        preferred_ideal = 'Trigonal Planar'
    elif cn == 4:
        tau4 = max(0.0, min(1.0, (360.0 - (angles[0] + angles[1])) / 141.0))
        index_label, index_mpl, index_short_mpl, index_value = 'Yang tau_4', r'Yang $\tau_4$', r'$\tau_4$', tau4
        if tau4 >= 0.72:
            geom, short_g, preferred_ideal = 'Tetrahedral', 'Tetrahedral', 'Tetrahedral'
        elif tau4 <= 0.28:
            geom, short_g, preferred_ideal = 'Square Planar', 'Sq. planar', 'Square Planar'
        else:
            geom, short_g, preferred_ideal = 'Seesaw / Dist. Tet.', 'Dist. tet.', 'Tetrahedral'
    elif cn == 5:
        tau5 = max(0.0, min(1.0, (angles[0] - angles[1]) / 60.0))
        index_label, index_mpl, index_short_mpl, index_value = 'Addison tau_5', r'Addison $\tau_5$', r'$\tau_5$', tau5
        if tau5 < 0.45:
            geom, short_g, preferred_ideal = 'Square Pyramidal', 'Sq. pyr.', 'Square Pyramidal'
        elif tau5 > 0.55:
            geom, short_g, preferred_ideal = 'Trigonal Bipyramidal', 'TBP', 'Trigonal Bipyramidal'
        else:
            geom, short_g, preferred_ideal = 'Intermediate (SP/TBP)', 'Interm.', 'Square Pyramidal'
    elif cn == 6:
        cis_angles = angles[3:]
        cis_rmsd = float(np.sqrt(np.mean([(a - 90.0) ** 2 for a in cis_angles]))) if cis_angles else 0.0
        index_label, index_mpl, index_short_mpl, index_value = 'Oct. Cis Dev.', 'Oct. cis dev.', 'Cis dev.', cis_rmsd
        geom, short_g, preferred_ideal = 'Octahedral', 'Octahedral', 'Octahedral'
    else:
        geom, short_g = f'CN-{cn} Polyhedron', f'CN-{cn}'

    rmsd_a, _ = _best_ideal_polyhedron_rmsd(center_xyz, coords, preferred_geom=preferred_ideal)
    return {
        'cn': cn,
        'geometry': geom,
        'short_geom': short_g,
        'index_label': index_label,
        'index_mpl': index_mpl,
        'index_short_mpl': index_short_mpl,
        'index_value': round(index_value, 2) if index_value is not None else None,
        'rmsd_A': round(rmsd_a, 2) if rmsd_a is not None else None,
        'all_angles': angles,
    }


def _denticity_label(n_lig_donors):
    return {0: 'Non-coord.', 1: 'Monodentate', 2: 'Bidentate', 3: 'Tridentate'}.get(
        n_lig_donors, f'{n_lig_donors}-dentate')


def _analyze_heme_environment(metal_atom, cofactor_res, mapper, prot_donors, lig_donors):
    fe_xyz = np.asarray(metal_atom.coord, dtype=float)
    cof_atoms = [a for a in cofactor_res.get_atoms() if _element(a) != 'H']
    porph_n = [a for a in cof_atoms if _element(a) == 'N' and float(metal_atom - a) <= 2.65]
    core_pts = np.array([
        a.coord for a in cof_atoms
        if a is not metal_atom and float(metal_atom - a) <= 4.7
    ], dtype=float)
    if len(core_pts) >= 4:
        _, _, vt = np.linalg.svd(core_pts - core_pts.mean(axis=0))
        normal = vt[-1] / (np.linalg.norm(vt[-1]) or 1.0)
    else:
        normal = np.array([0.0, 0.0, 1.0])

    heavy_lig = [a for a in mapper.ligand_atoms if _element(a) != 'H']
    lig_xyz = np.array([a.coord for a in heavy_lig], dtype=float)
    lig_center = lig_xyz.mean(axis=0) if len(lig_xyz) else fe_xyz + np.array([0, 0, 3.0])
    if float(np.dot(lig_center - fe_xyz, normal)) < 0:
        normal = -normal

    rel_lig = lig_xyz - fe_xyz
    in_plane = rel_lig - np.outer(rel_lig @ normal, normal)
    if len(in_plane) >= 2 and np.linalg.norm(in_plane) > 1e-4:
        _, _, vt2 = np.linalg.svd(in_plane)
        u_x = vt2[0] - np.dot(vt2[0], normal) * normal
        u_x /= (np.linalg.norm(u_x) or 1.0)
    else:
        ref = np.array([1.0, 0.0, 0.0]) if abs(normal[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        u_x = np.cross(normal, ref)
        u_x /= (np.linalg.norm(u_x) or 1.0)

    proximal = None
    best_prox_d = float('inf')
    for pd in prot_donors:
        if float(np.dot(pd['coord'] - fe_xyz, normal)) < -0.5 and pd['distance'] < best_prox_d:
            best_prox_d, proximal = pd['distance'], pd
    if proximal is None and prot_donors:
        proximal = min(prot_donors, key=lambda d: d['distance'])

    heme_n_donors = [{
        'role': 'heme',
        'atom': na,
        'atom_name': na.get_name().strip(),
        'atom_greek': na.get_name().strip(),
        'element': 'N',
        'residue': cofactor_res,
        'res_label': cofactor_res.resname.strip(),
        'distance': round(float(metal_atom - na), 2),
        'coord': np.asarray(na.coord, dtype=float),
    } for na in sorted(porph_n, key=lambda a: a.get_name().strip())]

    lig_projected = []
    som_candidates = []
    for a in heavy_lig:
        v = np.asarray(a.coord, dtype=float) - fe_xyz
        z_h = float(np.dot(v, normal))
        x_lat = float(np.dot(v, u_x))
        r_plane = float(np.linalg.norm(v - z_h * normal))
        sign_x = 1.0 if x_lat >= 0 else -1.0
        dist_fe = float(np.linalg.norm(v))
        el = _element(a)
        rec = {
            'atom': a,
            'name': a.get_name().strip(),
            'element': el,
            'distance_fe': round(dist_fe, 2),
            'height_z': round(z_h, 2),
            'signed_r': round(sign_x * r_plane, 2),
            'x_lat': round(x_lat, 2),
        }
        lig_projected.append(rec)
        if z_h > 0.4 and dist_fe <= 6.5 and el in ('C', 'N', 'S'):
            som_candidates.append(rec)

    direct_lig = lig_donors[0] if lig_donors else None
    if direct_lig is not None:
        d_coord = direct_lig['coord']
        non_adj = [
            r for r in som_candidates
            if id(r['atom']) != id(direct_lig['atom'])
            and float(np.linalg.norm(np.asarray(r['atom'].coord, dtype=float) - d_coord)) >= 1.58
        ]
        if non_adj:
            som_candidates = non_adj

    som_candidates.sort(key=lambda r: (0 if r['element'] == 'C' else 1, r['distance_fe']))
    c_som_only = sorted((r for r in som_candidates if r['element'] == 'C'),
                        key=lambda r: r['distance_fe'])
    closest_ch_som = c_som_only[0] if c_som_only else (som_candidates[0] if som_candidates else None)

    axial_angle = None
    if proximal is not None and direct_lig is not None:
        axial_angle = round(_angle_deg(proximal['coord'], fe_xyz, direct_lig['coord']), 1)
    elif proximal is not None and closest_ch_som is not None:
        axial_angle = round(_angle_deg(proximal['coord'], fe_xyz,
                                       np.asarray(closest_ch_som['atom'].coord, dtype=float)), 1)

    min_lig_dist = min((r['distance_fe'] for r in lig_projected), default=99.0)
    if direct_lig is not None and direct_lig['distance'] <= 3.0:
        cyp_mode = 'TYPE-II INHIBITOR'
        ddi_risk = f"Direct {direct_lig['atom_name']}→Fe (high DDI risk)"
        spin_mode = 'Low-spin lock'
        medchem_fix = f"Block / steric {direct_lig['atom_name']}"
    elif min_lig_dist <= 6.0:
        cyp_mode = 'TYPE-I SUBSTRATE'
        ddi_risk = (f"SoM {closest_ch_som['name']} at {closest_ch_som['distance_fe']:.2f} Å (Comp.-I)"
                    if closest_ch_som is not None else f"Distal approach ({min_lig_dist:.2f} Å)")
        spin_mode = 'High-spin substrate'
        medchem_fix = (f"Block C–H at {closest_ch_som['name']} (F/CD3)"
                       if closest_ch_som is not None else "Shield distal soft spot")
    else:
        cyp_mode = 'DISTAL BINDER'
        ddi_risk = f"No direct Fe contact ({min_lig_dist:.1f} Å)"
        spin_mode = 'Non-coordinating'
        medchem_fix = 'Low direct heme DDI risk'

    distal_contacts = []
    seen_res = set()
    for itype, items in sorted(mapper.interactions.items(),
                               key=lambda kv: _PRIORITY.get(kv[0], 99)):
        if itype == 'metal_coordination':
            continue
        for c in items:
            res, pa, la = c.get('protein_residue'), c.get('protein_atom'), c.get('ligand_atom')
            if res is None or pa is None:
                continue
            rkey = (res.resname.strip(), res.id[1], res.get_parent().id)
            if (proximal is not None and res is proximal['residue']) or rkey in seen_res:
                continue
            v_p = np.asarray(pa.coord, dtype=float) - fe_xyz
            z_p = float(np.dot(v_p, normal))
            if z_p < 0.0:
                continue
            seen_res.add(rkey)
            la_rec = None
            if la is not None:
                la_v = np.asarray(la.coord, dtype=float) - fe_xyz
                la_z = float(np.dot(la_v, normal))
                la_x = float(np.dot(la_v, u_x))
                la_r = float(np.linalg.norm(la_v - la_z * normal))
                la_rec = ((1.0 if la_x >= 0 else -1.0) * la_r, la_z)
            distal_contacts.append({
                'residue': res,
                'res_label': _fmt_res_short(res),
                'itype': itype,
                'distance': round(float(c['distance']), 2),
                'x_lat': float(np.dot(v_p, u_x)),
                'height_z': z_p,
                'lig_anchor_rz': la_rec,
            })

    return {
        'is_heme': True,
        'cofactor_name': cofactor_res.resname.strip(),
        'normal': normal,
        'u_x': u_x,
        'proximal': proximal,
        'heme_n_donors': heme_n_donors,
        'axial_angle': axial_angle,
        'cyp_mode': cyp_mode,
        'ddi_risk': ddi_risk,
        'spin_mode': spin_mode,
        'medchem_fix': medchem_fix,
        'closest_ch_som': closest_ch_som,
        'som_candidates': som_candidates[:6],
        'lig_projected': lig_projected,
        'distal_contacts': distal_contacts[:6],
    }


def _collect_second_shell(metal_xyz, first_shell_donors, mapper, cutoff=3.5):
    prot_polar = [a for a in mapper.protein_atoms if _element(a) in ('O', 'N', 'S')]
    if not prot_polar or not first_shell_donors:
        return []
    first_res_ids = {id(d['residue']) for d in first_shell_donors if d['role'] == 'protein'}
    first_atom_ids = {id(d['atom']) for d in first_shell_donors}
    ns = NeighborSearch(prot_polar)
    hits_by_res = {}

    ordered_donors = sorted(
        first_shell_donors,
        key=lambda d: (0 if d['role'] == 'ligand' else 1, d['distance']),
    )
    for donor in ordered_donors:
        if donor['role'] == 'heme':
            continue
        d_xyz = donor['coord']
        for pa in ns.search(d_xyz, cutoff):
            if id(pa) in first_atom_ids:
                continue
            pres = pa.get_parent()
            if pres is None or id(pres) in first_res_ids:
                continue
            dist = float(np.linalg.norm(np.asarray(pa.coord, dtype=float) - d_xyz))
            if dist < 2.2 or dist > cutoff:
                continue
            aname = pa.get_name().strip().upper()
            is_backbone = aname in ('N', 'O')
            if is_backbone and dist > 3.25:
                continue
            rkey = (pres.resname.strip(), pres.id[1], pres.get_parent().id)
            rec = {
                'residue': pres,
                'res_label': _fmt_res_short(pres),
                'atom_name': aname,
                'atom_greek': _fmt_atom_greek(aname),
                'target_role': donor['role'],
                'target_donor': donor['atom_name'],
                'target_greek': donor['atom_greek'],
                'distance': round(dist, 2),
                'metal_distance': round(float(np.linalg.norm(
                    np.asarray(pa.coord, dtype=float) - metal_xyz)), 2),
                'priority': (0 if donor['role'] == 'ligand' else 1,
                             0 if not is_backbone else 1, dist),
            }
            prev = hits_by_res.get(rkey)
            if prev is None or rec['priority'] < prev['priority']:
                hits_by_res[rkey] = rec
    return sorted(hits_by_res.values(), key=lambda r: r['priority'])[:4]


def _compute_pocket_stratigraphy(metal_xyz, lig_donors, mapper):
    zones = {
        'rim': {'residues': [], 'hbonds': []},
        'channel': {'residues': [], 'aromatic': [], 'hydrophobic': []},
        'mbg': {'donors': [d['atom_name'] for d in lig_donors],
                'denticity': _denticity_label(len(lig_donors))},
    }
    seen = set()
    for itype, items in sorted(mapper.interactions.items(),
                               key=lambda kv: _PRIORITY.get(kv[0], 99)):
        if itype == 'metal_coordination':
            continue
        for c in items:
            res, pa = c.get('protein_residue'), c.get('protein_atom')
            if res is None or pa is None:
                continue
            rkey = (res.resname.strip(), res.id[1], res.get_parent().id)
            if rkey in seen:
                continue
            seen.add(rkey)
            d_m = float(np.linalg.norm(np.asarray(pa.coord, dtype=float) - metal_xyz))
            rn = res.resname.strip().upper()
            lbl = _fmt_res_short(res)
            entry = {'label': lbl, 'resname': rn, 'itype': itype, 'dist_metal': round(d_m, 1)}
            if d_m > 7.5:
                zones['rim']['residues'].append(entry)
                if itype in ('hydrogen_bonds', 'water_bridges', 'salt_bridge', 'ionic'):
                    zones['rim']['hbonds'].append(lbl)
            elif d_m > 3.0:
                zones['channel']['residues'].append(entry)
                if rn in _AROMATIC_WALL_AA:
                    zones['channel']['aromatic'].append(lbl)
                if rn in _HYDROPHOBIC_AA:
                    zones['channel']['hydrophobic'].append(lbl)

    heavy_lig = [a for a in mapper.ligand_atoms if _element(a) != 'H']
    zones['span_A'] = round(
        max((float(np.linalg.norm(np.asarray(a.coord, dtype=float) - metal_xyz))
             for a in heavy_lig), default=0.0), 1)
    return zones


def analyze_metal_coordination(mapper, metal_coord_cutoff=2.8, ligand_cutoff=3.0):
    """
    Analyze all catalytic / ligand-adjacent metal centers in ``mapper``.

    Returns a dictionary containing ``has_metal``, ``primary`` (full 1st/2nd
    coordination shell, Yang tau_4 / Addison tau_5 / octahedral distortion,
    Brown–Altermatt Bond Valence Sum, chelate bite angle, Kabsch ideal-polyhedron
    RMSD, pocket stratigraphy, and heme SoM audit when applicable), and
    ``centers``.
    """
    if not getattr(mapper, 'interactions', None) or not any(mapper.interactions.values()):
        mapper.detect_interactions()

    heavy_lig = [a for a in mapper.ligand_atoms if _element(a) != 'H']
    prot_atoms = [a for a in mapper.protein_atoms if _element(a) != 'H']
    prot_ns = NeighborSearch(prot_atoms) if prot_atoms else None
    cof_map = getattr(mapper, 'metal_cofactor_residues', {}) or {}
    water_atoms = getattr(mapper, 'water_atoms', []) or []

    centers = []
    for metal_atom in getattr(mapper, 'metal_atoms', []) or ():
        m_xyz = np.asarray(metal_atom.coord, dtype=float)
        m_el = (_element(metal_atom) or metal_atom.get_parent().resname.strip()).upper()
        cof_res = cof_map.get(id(metal_atom))
        is_heme = cof_res is not None and cof_res.resname.strip().upper() in HEME_RESNAMES

        lig_dists = sorted((float(metal_atom - a), a) for a in heavy_lig)
        if not lig_dists:
            continue
        min_lig_d = lig_dists[0][0]
        if min_lig_d > (7.5 if is_heme else 4.5):
            continue

        # Direct ligand donors (element-aware 1st-shell + covalent bridge filter)
        tight_lig, loose_lig = [], []
        for d_lm, la in lig_dists:
            el_l = _element(la)
            if el_l in _DONOR_ELEMENTS and d_lm <= ligand_cutoff:
                rec = {
                    'role': 'ligand',
                    'atom': la,
                    'atom_name': la.get_name().strip(),
                    'atom_greek': la.get_name().strip(),
                    'element': el_l,
                    'residue': la.get_parent(),
                    'res_label': la.get_parent().resname.strip(),
                    'distance': round(d_lm, 2),
                    'coord': np.asarray(la.coord, dtype=float),
                }
                loose_lig.append(rec)
                if d_lm <= _first_shell_limit(m_el, el_l, ligand_cutoff, is_heme):
                    tight_lig.append(rec)
        lig_donors = _filter_chelator_donors(m_xyz, tight_lig or loose_lig)
        if not lig_donors and min_lig_d <= 2.6:
            la = lig_dists[0][1]
            lig_donors.append({
                'role': 'ligand',
                'atom': la,
                'atom_name': la.get_name().strip(),
                'atom_greek': la.get_name().strip(),
                'element': _element(la),
                'residue': la.get_parent(),
                'res_label': la.get_parent().resname.strip(),
                'distance': round(min_lig_d, 2),
                'coord': np.asarray(la.coord, dtype=float),
            })

        # 1st-shell protein donors
        eff_cut = max(metal_coord_cutoff, 2.95) if is_heme else metal_coord_cutoff
        tight_prot, loose_prot = [], []
        if prot_ns is not None:
            for pa in prot_ns.search(m_xyz, eff_cut):
                el_p = _element(pa)
                aname = pa.get_name().strip().upper()
                if el_p in ('O', 'N', 'S') or aname in ('SD', 'OD1', 'OD2', 'OE1', 'OE2', 'NE2', 'ND1', 'SG'):
                    dist = float(metal_atom - pa)
                    if dist <= eff_cut:
                        pres = pa.get_parent()
                        rec = {
                            'role': 'protein',
                            'atom': pa,
                            'atom_name': aname,
                            'atom_greek': _fmt_atom_greek(aname),
                            'element': el_p,
                            'residue': pres,
                            'res_label': _fmt_res_short(pres),
                            'distance': round(dist, 2),
                            'coord': np.asarray(pa.coord, dtype=float),
                        }
                        loose_prot.append(rec)
                        if dist <= _first_shell_limit(m_el, el_p, eff_cut, is_heme):
                            tight_prot.append(rec)
        prot_donors = sorted(tight_prot or loose_prot,
                             key=lambda d: (d['residue'].id[1], d['distance']))

        water_donors = []
        for wa in water_atoms:
            d_w = float(metal_atom - wa)
            if d_w <= 2.60:
                wres = wa.get_parent()
                water_donors.append({
                    'role': 'water',
                    'atom': wa,
                    'atom_name': 'O',
                    'atom_greek': 'H₂O',
                    'element': 'O',
                    'residue': wres,
                    'res_label': f"H₂O {wres.id[1]}",
                    'distance': round(d_w, 2),
                    'coord': np.asarray(wa.coord, dtype=float),
                })

        heme_info = None
        all_donors = list(prot_donors) + list(lig_donors) + list(water_donors)
        if is_heme:
            heme_info = _analyze_heme_environment(
                metal_atom, cof_res, mapper, prot_donors, lig_donors,
            )
            all_donors = (
                ([heme_info['proximal']] if heme_info['proximal'] is not None else [])
                + list(heme_info['heme_n_donors'])
                + list(lig_donors)
                + list(water_donors)
            )

        geom = _classify_geometry(m_xyz, all_donors)
        bvs, expected_v, bvs_status, bvs_parts = _compute_bvs(m_el, all_donors, is_heme=is_heme)
        for d_rec, s_ij in zip(all_donors, bvs_parts):
            d_rec['bvs_contribution'] = round(s_ij, 3)

        bite_angle = None
        if len(lig_donors) >= 2:
            bite_angle = round(min(
                _angle_deg(lig_donors[i]['coord'], m_xyz, lig_donors[j]['coord'])
                for i in range(len(lig_donors)) for j in range(i + 1, len(lig_donors))
            ), 1)

        second_shell = _collect_second_shell(m_xyz, prot_donors + lig_donors, mapper)
        stratigraphy = _compute_pocket_stratigraphy(m_xyz, lig_donors, mapper)

        ion_label = 'Fe3+' if (m_el == 'FE' and is_heme) else _ION_CHARGE_LABEL.get(m_el, m_el.capitalize())
        m_res = metal_atom.get_parent()
        centers.append({
            'metal_atom': metal_atom,
            'metal_element': m_el,
            'ion_label': ion_label,
            'metal_resname': m_res.resname.strip() if m_res is not None else m_el,
            'metal_resnum': int(m_res.id[1]) if m_res is not None else 0,
            'metal_chain': m_res.get_parent().id if (m_res is not None and m_res.get_parent() is not None) else '',
            'metal_coord': m_xyz,
            'is_heme': is_heme,
            'min_ligand_distance': round(min_lig_d, 2),
            'protein_donors': prot_donors,
            'ligand_donors': lig_donors,
            'water_donors': water_donors,
            'all_donors': all_donors,
            'denticity': _denticity_label(len(lig_donors)),
            'bite_angle': bite_angle,
            'geometry': geom,
            'bvs': round(bvs, 2),
            'expected_valence': expected_v,
            'bvs_status': bvs_status,
            'second_shell': second_shell,
            'stratigraphy': stratigraphy,
            'heme': heme_info,
        })

    centers.sort(key=lambda c: (
        0 if c['ligand_donors'] else 1,
        0 if c['is_heme'] else 1,
        c['min_ligand_distance'],
    ))
    return {
        'has_metal': bool(centers),
        'primary': centers[0] if centers else None,
        'centers': centers,
    }


# ---------------------------------------------------------------------------
# Nature Booktabs Table & Minimal Axes Helpers
# ---------------------------------------------------------------------------
def _style_nature_axes(ax, pal):
    ax.set_facecolor(pal['paper'])
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_color(pal['axis'])
    ax.spines['bottom'].set_color(pal['axis'])
    ax.spines['left'].set_linewidth(0.65)
    ax.spines['bottom'].set_linewidth(0.65)
    ax.tick_params(colors=pal['charcoal'], labelsize=5.8, width=0.60, length=2.6)


def _draw_booktabs_table(ax, rows, pal, header=('Metric', 'Value')):
    """Clean Nature-journal booktabs table: thin horizontal rules, zero boxes."""
    ax.set_facecolor(pal['paper'])
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.axis('off')

    # Top heavy rule, mid header rule, bottom heavy rule
    y_top = 0.96
    y_hdr = 0.87
    y_mid = 0.80
    n = max(1, len(rows))
    step = (y_mid - 0.10) / n
    y_bot = y_mid - n * step - 0.03

    ax.plot([0.0, 1.0], [y_top, y_top], color=pal['ink'], lw=0.85, clip_on=False)
    ax.text(0.01, y_hdr, header[0], ha='left', va='center', fontsize=5.8,
            fontweight='bold', color=pal['charcoal'])
    ax.text(0.99, y_hdr, header[1], ha='right', va='center', fontsize=5.8,
            fontweight='bold', color=pal['charcoal'])
    ax.plot([0.0, 1.0], [y_mid, y_mid], color=pal['rule_mid'], lw=0.55, clip_on=False)

    for idx, (k, v, v_col, bold_v) in enumerate(rows):
        yy = y_mid - (idx + 0.55) * step
        ax.text(0.01, yy, k, ha='left', va='center', fontsize=6.0,
                color=pal['charcoal'], fontweight='normal')
        ax.text(0.99, yy, v, ha='right', va='center', fontsize=6.0,
                color=v_col or pal['ink'], fontweight='bold' if bold_v else 'normal')
        if idx < n - 1:
            yr = y_mid - (idx + 1.04) * step
            ax.plot([0.0, 1.0], [yr, yr], color=pal['rule_faint'], lw=0.35)

    ax.plot([0.0, 1.0], [y_bot, y_bot], color=pal['ink'], lw=0.85, clip_on=False)


def _fmt_cyp_mode(cyp_mode):
    return {
        'TYPE-II INHIBITOR': 'Type-II inhibitor',
        'TYPE-I SUBSTRATE': 'Type-I substrate',
        'DISTAL BINDER': 'Distal binder',
    }.get(cyp_mode, cyp_mode.title())


def _stamp_panel_headers(fig, panels, pal):
    """Nature panel labels: 8 pt bold lowercase upright + 6.6 pt subordinate subtitle.

    Top-row panels share an identical y baseline for strict Nature grid alignment.
    """
    fig.canvas.draw()
    positions = [(ax_p, letter, desc, ax_p.get_position()) for ax_p, letter, desc in panels]
    top_y1 = max(bb.y1 for _, letter, _, bb in positions if letter in ('a', 'b'))
    for _, letter, desc, bb in positions:
        y_lbl = (top_y1 if letter in ('a', 'b') else bb.y1) + 0.016
        fig.text(bb.x0, y_lbl, letter, fontsize=8.0, fontweight='bold',
                 color=pal['ink'], ha='left', va='bottom')
        fig.text(bb.x0 + 0.019, y_lbl, desc, fontsize=6.6, fontweight='normal',
                 color=pal['charcoal'], ha='left', va='bottom')


# ---------------------------------------------------------------------------
# Mode 1: Nature 183 mm Coordination Wheel + Bond-Valence Bar + Booktabs Table
# ---------------------------------------------------------------------------
def _draw_coordination_wheel_plate(fig, center, mapper, title, pal):
    gs = GridSpec(
        2, 2, figure=fig,
        width_ratios=[1.36, 1.0], height_ratios=[1.05, 1.0],
        left=0.032, right=0.968, top=0.850, bottom=0.092,
        wspace=0.16, hspace=0.34,
    )
    ax_a = fig.add_subplot(gs[:, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 1])

    lig_name = mapper.ligand_residue.resname.strip() if mapper.ligand_residue else 'LIG'
    stem = os.path.splitext(os.path.basename(mapper.structure_file))[0].upper()
    geom = center['geometry']

    # Compact Nature header + hairline rule
    main_title = title or (
        f"MetalloMap {_ion_mpl(center['ion_label'], bold=True)} coordination audit: "
        f"{stem} · {lig_name}"
    )
    meta_bits = [f"CN = {geom['cn']} ({center['denticity'].lower()})", geom['geometry']]
    if geom.get('index_short_mpl') and geom['index_value'] is not None:
        meta_bits.append(f"{geom['index_short_mpl']} = {geom['index_value']:.2f}")
    meta_bits.append(f"BVS = {center['bvs']:.2f} v.u. ({center['bvs_status']})")
    if center['bite_angle'] is not None:
        meta_bits.append(f"bite = {center['bite_angle']:.1f}°")

    fig.text(0.032, 0.955, main_title, fontsize=7.6, fontweight='bold', color=pal['ink'], va='center')
    fig.text(0.032, 0.924, '  ·  '.join(meta_bits), fontsize=5.8, color=pal['charcoal'], va='center')
    fig.add_artist(Line2D([0.032, 0.968], [0.903, 0.903], transform=fig.transFigure,
                          color=pal['rule_mid'], lw=0.55))

    # ---------------- PANEL a: 1st / 2nd-Shell Coordination Wheel -----------
    ax_a.set_facecolor(pal['paper'])
    ax_a.set_xlim(-5.95, 5.75)
    ax_a.set_ylim(-4.55, 4.55)
    ax_a.set_aspect('equal')
    ax_a.axis('off')

    r1, r2 = 2.15, 3.45
    ax_a.add_patch(Circle((0, 0), r2, fc='none', ec=pal['ring2'], lw=0.65,
                          ls=(0, (3.2, 3.0)), zorder=1))
    ax_a.add_patch(Circle((0, 0), r1, fc=pal['shell1_tint'], ec=pal['navy'],
                          lw=0.75, ls=(0, (3.5, 2.5)), alpha=0.85, zorder=1.2))
    ax_a.text(0.0, r2 + 0.16, '2nd-shell H-bond halo', ha='center', va='bottom',
              fontsize=5.5, color=pal['muted'], zorder=4)
    ax_a.text(0.0, r1 + 0.14, '1st shell', ha='center', va='bottom',
              fontsize=5.7, fontweight='bold', color=pal['navy'], zorder=4)

    prot_donors = list(center['protein_donors']) + list(center['water_donors'])
    lig_donors = list(center['ligand_donors'])

    def _arc_angles(n, a_start, a_end):
        if n == 0:
            return []
        if n == 1:
            return [0.5 * (a_start + a_end)]
        return list(np.linspace(a_start, a_end, n))

    n_p = len(prot_donors)
    p_span = min(106.0, 38.0 * max(1, n_p - 1))
    p_angles = _arc_angles(n_p, 180.0 - p_span / 2.0, 180.0 + p_span / 2.0)

    n_l = len(lig_donors)
    l_span = min(88.0, 44.0 * max(1, n_l - 1))
    l_angles = _arc_angles(n_l, l_span / 2.0, -l_span / 2.0)

    # Subtle translucent salmon chelate wedge when multidentate
    if n_l >= 2:
        top_a, bot_a = math.radians(l_angles[0]), math.radians(l_angles[-1])
        wedge_pts = [
            (0.0, 0.0),
            (r1 * math.cos(top_a), r1 * math.sin(top_a)),
            (r1 * 1.46, 0.0),
            (r1 * math.cos(bot_a), r1 * math.sin(bot_a)),
        ]
        ax_a.add_patch(Polygon(wedge_pts, closed=True, facecolor=pal['salmon_wash'],
                               edgecolor=pal['red'], lw=0.75, ls=(0, (3, 2)), zorder=1.5))
        if center['bite_angle'] is not None:
            bite_y = 0.0 if (n_l % 2 == 0) else 0.72
            ax_a.text(1.58, bite_y, f"{center['bite_angle']:.1f}°",
                      ha='center', va='center', fontsize=6.2, fontweight='bold',
                      color=pal['red'], zorder=6)

    # Protein / water 1st-shell donors (NPG Navy / NPG Blue)
    donor_xy = {}
    for d, ang_deg in zip(prot_donors, p_angles):
        rad = math.radians(ang_deg)
        x_d, y_d = r1 * math.cos(rad), r1 * math.sin(rad)
        donor_xy[(d['role'], d['atom_name'], d['res_label'])] = (x_d, y_d, ang_deg)
        col = pal['blue'] if d['role'] == 'water' else pal['navy']

        ax_a.plot([0.0, x_d], [0.0, y_d], color=col, lw=1.45, solid_capstyle='round', zorder=3)
        mx, my = x_d * 0.56, y_d * 0.56
        ax_a.text(mx, my, f"{d['distance']:.2f} Å", ha='center', va='center',
                  fontsize=5.5, fontweight='bold', color=col, zorder=7,
                  bbox=dict(boxstyle='round,pad=0.14', fc=pal['paper'], ec='none', alpha=0.95))

        ax_a.add_patch(Circle((x_d, y_d), 0.34, fc=pal['paper'], ec=col, lw=1.15, zorder=6))
        ax_a.text(x_d, y_d, d['atom_greek'], ha='center', va='center',
                  fontsize=5.8, fontweight='bold', color=col, zorder=7)

        # Clean outer residue label with hairline border (no pastel box!)
        box_y = max(-3.1, min(3.1, y_d * 1.35 if abs(y_d) > 0.3 else 0.0))
        box_x = -4.55
        ax_a.plot([x_d - 0.34, box_x + 1.12], [y_d, box_y], color=col, lw=0.70, alpha=0.70, zorder=2.5)
        lbl = f"{d['res_label']} ({d['atom_greek']})" if d['role'] == 'protein' else d['res_label']
        ax_a.text(box_x, box_y, lbl, ha='center', va='center', fontsize=6.1,
                  fontweight='bold', color=pal['ink'], zorder=8,
                  bbox=dict(boxstyle='round,pad=0.26', fc=pal['paper'], ec=col, lw=0.75))

    # Ligand MBG donors (NPG Red)
    lig_node_xy = {}
    for d, ang_deg in zip(lig_donors, l_angles):
        rad = math.radians(ang_deg)
        x_d, y_d = r1 * math.cos(rad), r1 * math.sin(rad)
        lig_node_xy[d['atom_name']] = (x_d, y_d, ang_deg)
        ax_a.plot([0.0, x_d], [0.0, y_d], color=pal['red'], lw=1.60, solid_capstyle='round', zorder=3.2)
        mx, my = x_d * 0.54, y_d * 0.54
        ax_a.text(mx, my, f"{d['distance']:.2f} Å", ha='center', va='center',
                  fontsize=5.6, fontweight='bold', color=pal['red'], zorder=7,
                  bbox=dict(boxstyle='round,pad=0.14', fc=pal['paper'], ec='none', alpha=0.95))

        ax_a.add_patch(Circle((x_d, y_d), 0.34, fc=pal['paper'], ec=pal['red'], lw=1.25, zorder=6))
        ax_a.text(x_d, y_d, d['atom_name'], ha='center', va='center',
                  fontsize=5.9, fontweight='bold', color=pal['red'], zorder=7)

    # Central Metal Hexagon (NPG Navy frame on clean white)
    ax_a.add_patch(RegularPolygon((0, 0), numVertices=6, radius=0.66, orientation=0.0,
                                  facecolor=pal['metal_core'], edgecolor=pal['navy'],
                                  linewidth=1.55, zorder=8))
    ax_a.text(0, 0, _ion_mpl(center['ion_label'], bold=True), ha='center', va='center',
              fontsize=7.6, fontweight='bold', color=pal['navy'], zorder=9)

    # 2nd-shell H-bond stabilizers (NPG Teal, hemisphere-matched so lines never cross)
    avail_r = {'top': (3.55, 3.25), 'bot': (3.55, -3.25)}
    avail_l = {'top': (-2.60, 3.35), 'bot': (-2.60, -3.35)}
    for s in center['second_shell']:
        if s['target_role'] == 'ligand' and s['target_donor'] in lig_node_xy:
            sx, sy, _ = lig_node_xy[s['target_donor']]
            pref = 'top' if sy >= 0 else 'bot'
            other = 'bot' if pref == 'top' else 'top'
            sk = pref if pref in avail_r else (other if other in avail_r else None)
            if sk is None:
                continue
            tx, ty = avail_r.pop(sk)
        else:
            match_xy = next((v for k, v in donor_xy.items() if k[1] == s['target_donor']), None)
            if match_xy is None:
                continue
            sx, sy, _ = match_xy
            pref = 'top' if sy >= 0 else 'bot'
            other = 'bot' if pref == 'top' else 'top'
            sk = pref if pref in avail_l else (other if other in avail_l else None)
            if sk is None:
                continue
            tx, ty = avail_l.pop(sk)

        ax_a.plot([sx, tx], [sy, ty], color=pal['teal'], lw=1.05,
                  ls=(0, (3.0, 2.0)), zorder=4)
        txt = f"{s['res_label']} (2nd shell)\n{s['atom_greek']}···{s['target_greek']} · {s['distance']:.2f} Å"
        ax_a.text(tx, ty, txt, ha='center', va='center', fontsize=5.6,
                  fontweight='normal', color=pal['ink'], zorder=9,
                  bbox=dict(boxstyle='round,pad=0.25', fc=pal['paper'],
                            ec=pal['teal'], lw=0.75))

    # ---------------- PANEL b: Quantitative 1st-Shell Distances & BVS -------
    _style_nature_axes(ax_b, pal)
    donors_sorted = sorted(center['all_donors'], key=lambda d: d['distance'])
    y_pos = np.arange(len(donors_sorted))
    dists = [d['distance'] for d in donors_sorted]
    bar_cols = [
        pal['red'] if d['role'] == 'ligand'
        else (pal['blue'] if d['role'] == 'water' else pal['navy'])
        for d in donors_sorted
    ]
    ylabels = [
        f"{lig_name} {d['atom_name']}" if d['role'] == 'ligand'
        else f"{d['res_label']} {d['atom_greek']}"
        for d in donors_sorted
    ]

    band = _TYPICAL_BOND_BAND.get(center['metal_element'], (1.95, 2.30))
    ax_b.axvspan(band[0], band[1], color=pal['band_fill'], zorder=0)
    ax_b.axvline(band[0], color=pal['rule_mid'], lw=0.55, ls=':', zorder=1)
    ax_b.axvline(band[1], color=pal['rule_mid'], lw=0.55, ls=':', zorder=1)

    ax_b.barh(y_pos, dists, height=0.54, color=bar_cols, edgecolor='none', alpha=0.92, zorder=3)
    xmax = max(2.95, (max(dists) if dists else 2.4) + 1.05)
    ax_b.set_xlim(0.0, xmax)
    ax_b.set_ylim(-0.98, max(0.6, len(donors_sorted) - 0.35))
    ax_b.invert_yaxis()
    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels(ylabels, fontsize=5.8, color=pal['ink'])
    ax_b.set_xlabel('Metal–donor distance (Å)', fontsize=6.2, color=pal['charcoal'], labelpad=2.5)
    for yi, d in zip(y_pos, donors_sorted):
        s_ij = d.get('bvs_contribution', 0.0)
        ax_b.text(d['distance'] + 0.06, yi, f"{d['distance']:.2f} Å ({s_ij:.2f})",
                  ha='left', va='center', fontsize=5.4, color=pal['charcoal'])
    ax_b.text(0.5 * (band[0] + band[1]), -0.72, 'typical', ha='center', va='center',
              fontsize=5.2, color=pal['muted'])

    # ---------------- PANEL c: Booktabs Validation & Stratigraphy Table -----
    strat = center['stratigraphy']
    ch_aro = strat['channel']['aromatic'][:2]
    ch_hyd = strat['channel']['hydrophobic'][:2]
    ch_str = (' · '.join(ch_aro) if len(ch_aro) >= 2
              else (' · '.join(ch_hyd) if ch_hyd else f"{len(strat['channel']['residues'])} residues"))
    rim_hb = strat['rim']['hbonds'][:2]
    rim_res = [r['label'] for r in strat['rim']['residues'][:2]]
    rim_str = (f"{', '.join(rim_hb)} (H-bond)" if rim_hb
               else (', '.join(rim_res) if rim_res else f"Buried ({strat['span_A']:.1f} Å)"))

    bvs_col = pal['teal'] if center['bvs_status'] == 'OK' else pal['red']
    idx_k = geom['index_mpl'] if geom.get('index_mpl') else 'Geometry'
    if geom.get('index_mpl') and geom['index_value'] is not None:
        unit = '°' if 'Dev' in (geom['index_label'] or '') else ''
        idx_v = f"{geom['index_value']:.2f}{unit} ({geom['short_geom']})"
    else:
        idx_v = geom['short_geom']

    bite_k = 'Chelate bite angle' if center['bite_angle'] is not None else 'Min donor distance'
    bite_v = (f"{center['bite_angle']:.1f}°"
              if center['bite_angle'] is not None
              else f"{center['min_ligand_distance']:.2f} Å")
    rmsd_v = f"{geom['rmsd_A']:.2f} Å" if geom['rmsd_A'] is not None else 'N/A'

    rows = [
        ('Coord. number (CN)', f"{geom['cn']} ({center['denticity']})", pal['ink'], True),
        (idx_k, idx_v, pal['navy'], True),
        ('Bond valence sum', f"{center['bvs']:.2f} v.u. ({center['bvs_status']})", bvs_col, True),
        (bite_k, bite_v, pal['red'], True),
        ('Ideal polyhedron RMSD', rmsd_v, pal['ink'], False),
        ('Channel wall (3–7.5 Å)', f"{ch_str} ({strat['span_A']:.1f} Å)", pal['charcoal'], False),
        ('Solvent rim (>7.5 Å)', rim_str, pal['blue'], False),
    ]
    _draw_booktabs_table(ax_c, rows, pal, header=('Coordination & pocket parameter', 'Measured'))

    _stamp_panel_headers(fig, [
        (ax_a, 'a', '1st-shell coordination sphere & 2nd-shell H-bond halo'),
        (ax_b, 'b', 'Bond lengths & valence (v.u.)'),
        (ax_c, 'c', 'Geometry & stratigraphy audit'),
    ], pal)

    # Compact bottom legend (Nature style: 5.8 pt, horizontal, no box)
    leg_handles = [
        Line2D([0], [0], color=pal['navy'], lw=1.5, label='Protein → metal'),
        Line2D([0], [0], color=pal['red'], lw=1.6, label='Ligand MBG chelation'),
        Line2D([0], [0], color=pal['teal'], lw=1.1, ls='--', label='2nd-shell H-bond'),
        Line2D([0], [0], color=pal['blue'], lw=1.5, label='Water / solvent rim'),
    ]
    fig.legend(handles=leg_handles, loc='lower center', bbox_to_anchor=(0.32, 0.014),
               ncol=4, frameon=False, fontsize=5.7, handlelength=1.6,
               columnspacing=1.2, labelcolor=pal['charcoal'])


# ---------------------------------------------------------------------------
# Mode 2: Nature 183 mm Heme Cross-Section + SoM Profile + Booktabs Audit
# ---------------------------------------------------------------------------
def _draw_heme_som_plate(fig, center, mapper, title, pal):
    gs = GridSpec(
        2, 2, figure=fig,
        width_ratios=[1.36, 1.0], height_ratios=[1.05, 1.0],
        left=0.032, right=0.968, top=0.850, bottom=0.092,
        wspace=0.16, hspace=0.34,
    )
    ax_a = fig.add_subplot(gs[:, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 1])

    heme = center['heme']
    geom = center['geometry']
    prox = heme['proximal']
    direct_donor = center['ligand_donors'][0] if center['ligand_donors'] else None
    top_som = heme['closest_ch_som']
    lig_name = mapper.ligand_residue.resname.strip() if mapper.ligand_residue else 'LIG'
    stem = os.path.splitext(os.path.basename(mapper.structure_file))[0].upper()

    # Compact Nature header + hairline rule
    main_title = title or (
        f"MetalloMap heme & site-of-metabolism audit: {stem} · {lig_name}"
    )
    meta_bits = [
        _fmt_cyp_mode(heme['cyp_mode']),
        heme['ddi_risk'],
        f"{geom['short_geom']} (CN = {geom['cn']})",
        f"BVS = {center['bvs']:.2f} v.u. ({center['bvs_status']})",
    ]
    fig.text(0.032, 0.955, main_title, fontsize=7.6, fontweight='bold', color=pal['ink'], va='center')
    fig.text(0.032, 0.924, '  ·  '.join(meta_bits), fontsize=5.8, color=pal['charcoal'], va='center')
    fig.add_artist(Line2D([0.032, 0.968], [0.903, 0.903], transform=fig.transFigure,
                          color=pal['rule_mid'], lw=0.55))

    # ---------------- PANEL a: Distal Heme Cross-Section --------------------
    ax_a.set_facecolor(pal['paper'])
    ax_a.set_xlim(-7.3, 7.3)
    ax_a.set_ylim(-2.9, 7.6)
    ax_a.set_aspect('equal')
    ax_a.axis('off')

    r_type2, r_som, r_outer = 3.0, 5.0, 6.65
    # Concentric distal half-shells (flat low-alpha NPG tints, thin crisp arcs)
    ax_a.add_patch(Arc((0, 0), 2 * r_outer, 2 * r_outer, angle=0, theta1=0, theta2=180,
                       ec=pal['ring2'], lw=0.65, ls=(0, (3.2, 3.0)), zorder=1))
    ax_a.add_patch(Wedge((0, 0), r_som, 0, 180, facecolor=pal['som_wash'],
                         edgecolor='none', zorder=1.2))
    ax_a.add_patch(Arc((0, 0), 2 * r_som, 2 * r_som, angle=0, theta1=0, theta2=180,
                       ec=pal['salmon_edge'], lw=0.90, ls=(0, (3.8, 2.5)), zorder=1.5))
    ax_a.add_patch(Wedge((0, 0), r_type2, 0, 180, facecolor=pal['red_wash'],
                         edgecolor='none', zorder=1.7))
    ax_a.add_patch(Arc((0, 0), 2 * r_type2, 2 * r_type2, angle=0, theta1=0, theta2=180,
                       ec=pal['red'], lw=0.95, ls=(0, (3.2, 2.2)), zorder=2.0))

    lig_proj = heme['lig_projected']
    n_low_r = sum(1 for r in lig_proj if r['signed_r'] > 2.8 and r['height_z'] < 3.6)
    n_low_l = sum(1 for r in lig_proj if r['signed_r'] < -2.8 and r['height_z'] < 3.6)
    z_sign = -1.0 if n_low_r > n_low_l else 1.0
    z_ha = 'right' if z_sign < 0 else 'left'
    ax_a.text(z_sign * 3.16, 1.02, 'Type-II Fe\n(≤ 3.0 Å)', ha=z_ha, va='center',
              fontsize=5.5, fontweight='bold', color=pal['red'], zorder=6.8,
              bbox=dict(boxstyle='round,pad=0.12', fc=pal['paper'], ec='none', alpha=0.88))
    ax_a.text(z_sign * 5.18, 2.02, '5.0 Å SoM\nzone', ha=z_ha, va='center',
              fontsize=5.5, fontweight='bold', color=pal['salmon_edge'], zorder=6.8,
              bbox=dict(boxstyle='round,pad=0.12', fc=pal['paper'], ec='none', alpha=0.88))

    # Horizontal Protoporphyrin IX heme plane (NPG Navy outline on clean pale tint)
    heme_poly = Polygon([
        (-5.7, -0.30), (5.7, -0.30), (5.95, 0.0), (5.7, 0.30),
        (-5.7, 0.30), (-5.95, 0.0),
    ], closed=True, facecolor=pal['heme_plane'], edgecolor=pal['navy'], lw=1.05, zorder=4)
    ax_a.add_patch(heme_poly)
    for nx, nlbl in [(-4.75, 'NA'), (-2.40, 'NB'), (2.40, 'NC'), (4.75, 'ND')]:
        ax_a.text(nx, 0.0, nlbl, ha='center', va='center', fontsize=6.0,
                  fontweight='bold', color=pal['navy'], zorder=6)

    # Proximal axial ligand below plane
    if prox is not None:
        ax_a.plot([0.0, 0.0], [-0.55, -1.78], color=pal['navy'], lw=1.65, zorder=3.5)
        ax_a.text(0.28, -1.16, f"{prox['atom_greek']} · {prox['distance']:.2f} Å",
                  ha='left', va='center', fontsize=5.8, fontweight='bold',
                  color=pal['navy'], zorder=6)
        prox_role = ('proximal thiolate' if prox['residue'].resname.strip().upper() == 'CYS'
                     else 'proximal axial')
        ax_a.text(0.0, -2.18, f"{prox['res_label']} ({prox_role})",
                  ha='center', va='center', fontsize=6.1, fontweight='bold',
                  color=pal['ink'], zorder=7,
                  bbox=dict(boxstyle='round,pad=0.26', fc=pal['paper'], ec=pal['navy'], lw=0.75))

    # Central Fe3+ Hexagon (NPG Red highlight)
    ax_a.add_patch(RegularPolygon((0, 0), numVertices=6, radius=0.68, orientation=0.0,
                                  facecolor=pal['paper'], edgecolor=pal['red'],
                                  linewidth=1.60, zorder=8))
    ax_a.text(0, 0, _ion_mpl(center['ion_label'], bold=True), ha='center', va='center',
              fontsize=7.4, fontweight='bold', color=pal['red'], zorder=9)

    def _map_pt(sr, hz):
        rad = math.hypot(sr, max(0.0, hz))
        if rad <= 5.0:
            return sr, max(0.55, hz)
        eff_r = 5.0 + 1.22 * math.tanh((rad - 5.0) / 5.0)
        f = eff_r / rad
        return sr * f, max(0.65, hz * f)

    coord_map = {id(rec['atom']): _map_pt(rec['signed_r'], rec['height_z']) for rec in lig_proj}
    heavy_lig = [r['atom'] for r in lig_proj]
    for i, j in find_bonds(heavy_lig):
        p, q = coord_map[id(heavy_lig[i])], coord_map[id(heavy_lig[j])]
        ax_a.plot([p[0], q[0]], [p[1], q[1]], color=pal['skeleton'], lw=1.25,
                  alpha=0.72, solid_capstyle='round', zorder=4.2)

    som_ids = {id(s['atom']) for s in heme['som_candidates'][:3]}
    direct_id = id(direct_donor['atom']) if direct_donor is not None else None
    for rec in lig_proj:
        px, py = coord_map[id(rec['atom'])]
        aid, el = id(rec['atom']), rec['element']
        if aid == direct_id:
            continue
        if aid in som_ids:
            ax_a.scatter(px, py, s=46, fc=pal['salmon'], ec=pal['red'], lw=0.95, zorder=6.5)
        elif el in ('N', 'O', 'S'):
            ec_h = pal['navy'] if el == 'N' else (pal['red'] if el == 'O' else pal['salmon_edge'])
            ax_a.scatter(px, py, s=22, fc=pal['paper'], ec=ec_h, lw=0.90, zorder=5.2)
        else:
            ax_a.scatter(px, py, s=10, fc=pal['skeleton'], ec='none', alpha=0.58, zorder=4.6)

    if direct_donor is not None:
        dx, dy = coord_map[id(direct_donor['atom'])]
        ax_a.plot([0.0, dx], [0.55, dy], color=pal['red'], lw=1.90, zorder=6.2)
        ax_a.scatter(dx, dy, s=90, fc=pal['paper'], ec=pal['red'], lw=1.40, zorder=7.5)
        ax_a.text(dx, dy + 0.36, direct_donor['atom_name'], ha='center', va='bottom',
                  fontsize=5.9, fontweight='bold', color=pal['red'], zorder=8.2,
                  bbox=dict(boxstyle='round,pad=0.14', fc=pal['paper'], ec=pal['red'], lw=0.70))
        ax_a.text(dx * 0.5, max(1.18, dy * 0.52),
                  f"{direct_donor['atom_name']}→Fe ({direct_donor['distance']:.2f} Å)",
                  ha='center', va='center', fontsize=5.7, fontweight='bold',
                  color=pal['red'], zorder=8.5,
                  bbox=dict(boxstyle='round,pad=0.18', fc=pal['paper'], ec=pal['red'], lw=0.75))

    if top_som is not None and id(top_som['atom']) != direct_id:
        sx, sy = coord_map[id(top_som['atom'])]
        ax_a.plot([0.0, sx], [0.55, sy], color=pal['salmon_edge'], lw=1.05,
                  ls=(0, (2.8, 2.0)), alpha=0.88, zorder=5.5)
        off_x = 1.95 if sx >= 0 else -1.95
        lbl_x = max(-5.4, min(5.4, sx + off_x))
        lbl_y = max(2.2, min(5.35, sy + 0.85 if sy < 4.5 else sy + 0.55))
        ax_a.annotate(
            f"SoM {top_som['name']} ({top_som['distance_fe']:.2f} Å)",
            xy=(sx, sy), xytext=(lbl_x, lbl_y),
            ha='center', va='center', fontsize=5.6, fontweight='bold',
            color=pal['ink'], zorder=8.6,
            bbox=dict(boxstyle='round,pad=0.18', fc=pal['paper'], ec=pal['salmon_edge'], lw=0.75),
            arrowprops=dict(arrowstyle='->', color=pal['salmon_edge'], lw=0.85, shrinkA=2, shrinkB=3),
        )

    # Distal pocket anchors (restrained white-backed thin NPG borders)
    distal_slots = [(-4.85, 6.25), (4.85, 6.25)]
    polar_d = [c for c in heme['distal_contacts']
               if c['itype'] in ('hydrogen_bonds', 'water_bridges', 'salt_bridge', 'ionic')]
    hydro_d = [c for c in heme['distal_contacts']
               if c['itype'] not in ('hydrogen_bonds', 'water_bridges', 'salt_bridge', 'ionic')]
    chosen = []
    if hydro_d:
        chosen.append(('hydro', hydro_d[:2]))
    if polar_d:
        chosen.append(('polar', polar_d[:1]))
    for slot_idx, (kind, grp) in enumerate(chosen[:2]):
        bx, by = distal_slots[slot_idx]
        c0 = grp[0]
        ec_b = pal['teal'] if kind == 'polar' else pal['navy']
        txt = (f"{c0['res_label']} (distal H-bond)\n{c0['distance']:.2f} Å"
               if kind == 'polar'
               else f"{' · '.join(g['res_label'] for g in grp)}\nDistal cavity wall")
        if c0.get('lig_anchor_rz') is not None:
            ax_l, ay_l = _map_pt(c0['lig_anchor_rz'][0], c0['lig_anchor_rz'][1])
            ax_a.plot([ax_l, bx], [ay_l, by - 0.50], color=ec_b, lw=0.90,
                      ls=(0, (3.0, 2.0)), zorder=4.0)
        ax_a.text(bx, by, txt, ha='center', va='center', fontsize=5.6,
                  color=pal['ink'], zorder=8.8,
                  bbox=dict(boxstyle='round,pad=0.25', fc=pal['paper'], ec=ec_b, lw=0.75))

    # ---------------- PANEL b: Quantitative Atom–Fe Distance & SoM Profile --
    _style_nature_axes(ax_b, pal)
    profile_items = []
    seen_ids = set()
    if direct_donor is not None:
        profile_items.append((f"{direct_donor['atom_name']} (Fe donor)", direct_donor['distance'], 'type2'))
        seen_ids.add(id(direct_donor['atom']))
    for s in heme['som_candidates'][:5]:
        if id(s['atom']) not in seen_ids:
            tag = 'som' if s['distance_fe'] <= 5.0 else 'outer'
            profile_items.append((f"{s['name']} ({s['element']})", s['distance_fe'], tag))
            seen_ids.add(id(s['atom']))
    profile_items = profile_items[:6]

    y_pos = np.arange(len(profile_items))
    vals = [p[1] for p in profile_items]
    pcols = [
        pal['red'] if p[2] == 'type2' else (pal['teal'] if p[2] == 'som' else pal['navy'])
        for p in profile_items
    ]
    ax_b.axvspan(0.0, 3.0, color=pal['red_wash'], zorder=0)
    ax_b.axvspan(3.0, 5.0, color=pal['som_wash'], zorder=0)
    ax_b.axvline(3.0, color=pal['red'], lw=0.70, ls='--', zorder=1)
    ax_b.axvline(5.0, color=pal['salmon_edge'], lw=0.70, ls='--', zorder=1)

    ax_b.barh(y_pos, vals, height=0.54, color=pcols, edgecolor='none', alpha=0.92, zorder=3)
    xmax = max(6.8, (max(vals) if vals else 5.5) + 1.25)
    ax_b.set_xlim(0.0, xmax)
    ax_b.set_ylim(-1.02, max(0.6, len(profile_items) - 0.35))
    ax_b.invert_yaxis()
    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels([p[0] for p in profile_items], fontsize=5.7, color=pal['ink'])
    ax_b.set_xlabel('Distance to heme Fe (Å)', fontsize=6.2, color=pal['charcoal'], labelpad=2.5)
    for yi, (_, dv, _) in zip(y_pos, profile_items):
        ax_b.text(dv + 0.12, yi, f"{dv:.2f} Å", ha='left', va='center',
                  fontsize=5.4, color=pal['charcoal'])
    ax_b.text(1.5, -0.74, 'Type-II', ha='center', va='center', fontsize=5.2, color=pal['red'])
    ax_b.text(4.0, -0.74, 'SoM', ha='center', va='center', fontsize=5.2, color=pal['salmon_edge'])

    # ---------------- PANEL c: Nature Booktabs Heme & DDI Audit Table -------
    is_t2 = heme['cyp_mode'] == 'TYPE-II INHIBITOR'
    mode_col = pal['red'] if is_t2 else (pal['teal'] if heme['cyp_mode'] == 'TYPE-I SUBSTRATE' else pal['navy'])
    bvs_col = pal['teal'] if center['bvs_status'] == 'OK' else pal['red']

    dist_k = f"Fe–{direct_donor['atom_name']} distance" if direct_donor else 'Closest atom–Fe'
    dist_v = f"{direct_donor['distance']:.2f} Å" if direct_donor else f"{center['min_ligand_distance']:.2f} Å"
    prox_sym = prox['atom_greek'] if prox else 'Ax'
    distal_sym = direct_donor['atom_name'] if direct_donor else (top_som['name'] if top_som else 'Lig')
    ang_v = f"{heme['axial_angle']:.1f}°" if heme['axial_angle'] is not None else 'N/A'
    som_v = f"{top_som['name']} ({top_som['distance_fe']:.2f} Å)" if top_som else 'None ≤ 6.5 Å'

    rows = [
        ('Binding mode', _fmt_cyp_mode(heme['cyp_mode']), mode_col, True),
        (dist_k, dist_v, pal['red'] if direct_donor else pal['ink'], True),
        (f"{prox_sym}–Fe–{distal_sym} angle", ang_v, pal['ink'], False),
        ('Coordination', f"{geom['short_geom']} (CN = {geom['cn']})", pal['ink'], False),
        ('Closest C–H SoM', som_v, pal['teal'] if top_som else pal['muted'], True),
        ('Bond valence sum', f"{center['bvs']:.2f} v.u. ({center['bvs_status']})", bvs_col, True),
        ('Design lever', heme['medchem_fix'], pal['navy'], True),
    ]
    _draw_booktabs_table(ax_c, rows, pal, header=('Heme & DDI parameter', 'Measured'))

    _stamp_panel_headers(fig, [
        (ax_a, 'a', 'Distal heme cross-section & reaction shells'),
        (ax_b, 'b', 'Ligand atom distances to Fe (Å)'),
        (ax_c, 'c', 'Heme geometry & DDI audit'),
    ], pal)

    leg_handles = [
        Line2D([0], [0], color=pal['red'], lw=1.6, label='Type-II Fe ligation (DDI)'),
        Line2D([0], [0], color=pal['salmon_edge'], lw=1.0, ls='--', label='5.0 Å Compound-I SoM zone'),
        Line2D([0], [0], marker='s', ls='', ms=5.5, mfc=pal['heme_plane'], mec=pal['navy'],
               mew=0.9, label='Protoporphyrin IX plane'),
        Line2D([0], [0], marker='o', ls='', ms=5.0, mfc=pal['salmon'], mec=pal['red'],
               mew=0.9, label='Putative C–H / N / S SoM'),
    ]
    fig.legend(handles=leg_handles, loc='lower center', bbox_to_anchor=(0.35, 0.014),
               ncol=4, frameon=False, fontsize=5.6, handlelength=1.6,
               columnspacing=1.2, labelcolor=pal['charcoal'])


# ---------------------------------------------------------------------------
# Companion Offline Interactive HTML Report
# ---------------------------------------------------------------------------
def _write_metallo_html(html_path, analysis, mapper):
    c = analysis['primary']
    lig = mapper.ligand_residue.resname.strip() if mapper.ligand_residue else 'LIG'
    stem = os.path.splitext(os.path.basename(mapper.structure_file))[0]
    mode = 'Heme / CYP450 SoM Audit' if c['is_heme'] else 'Coordination Wheel'
    donor_rows = ''.join(
        f"<tr><td>{_html.escape(d['role'].capitalize())}</td>"
        f"<td><b>{_html.escape(d['res_label'])}</b></td>"
        f"<td>{_html.escape(d['atom_greek'])} ({_html.escape(d['element'])})</td>"
        f"<td>{d['distance']:.2f} Å</td>"
        f"<td>{d.get('bvs_contribution', 0.0):.3f} v.u.</td></tr>"
        for d in c['all_donors']
    )
    sec_rows = ''.join(
        f"<tr><td><b>{_html.escape(s['res_label'])}</b></td>"
        f"<td>{_html.escape(s['atom_greek'])}</td>"
        f"<td>{_html.escape(s['target_role'])} {_html.escape(s['target_greek'])}</td>"
        f"<td>{s['distance']:.2f} Å</td></tr>"
        for s in c['second_shell']
    )
    som_section = ''
    if c['is_heme'] and c['heme']:
        h = c['heme']
        s_rows = ''.join(
            f"<tr><td><b>{_html.escape(s['name'])}</b></td><td>{_html.escape(s['element'])}</td>"
            f"<td>{s['distance_fe']:.2f} Å</td><td>{s['height_z']:.2f} Å</td></tr>"
            for s in h['som_candidates']
        )
        som_section = (
            f"<h2>Heme / CYP450 Site-of-Metabolism (SoM)</h2>"
            f"<p><b>Mode:</b> {_html.escape(h['cyp_mode'])} — {_html.escape(h['ddi_risk'])} "
            f"| <b>Spin:</b> {_html.escape(h['spin_mode'])} | <b>MedChem Fix:</b> {_html.escape(h['medchem_fix'])}</p>"
            f"<table><thead><tr><th>Atom</th><th>Element</th><th>Dist. to Fe</th><th>Height Above Heme</th></tr></thead>"
            f"<tbody>{s_rows or '<tr><td colspan=4>None within 6.5 Å</td></tr>'}</tbody></table>"
        )

    doc = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>PandaMap MetalloMap — {_html.escape(stem)} ({_html.escape(lig)})</title>
<style>
body{{font-family:Helvetica,Arial,sans-serif;margin:28px auto;max-width:880px;color:#222;background:#fff;line-height:1.45}}
h1{{font-size:18px;margin-bottom:4px;color:#222}} .sub{{color:#424242;font-size:12.5px;margin-bottom:16px}}
h2{{font-size:14px;margin-top:20px;border-bottom:1px solid #d9d9d9;padding-bottom:4px;color:#3C5488}}
.cards{{display:grid;grid-template-columns:repeat(4,1fr);gap:10px;margin:12px 0}}
.card{{border-top:2px solid #3C5488;border-bottom:1px solid #d9d9d9;padding:8px 10px;background:#fff}}
.k{{font-size:10.5px;color:#424242;text-transform:uppercase;letter-spacing:.03em}}
.v{{font-size:15px;font-weight:700;margin-top:3px;color:#222}}
table{{width:100%;border-collapse:collapse;font-size:12.5px;margin-top:8px}}
th,td{{text-align:left;padding:6px 9px;border-bottom:1px solid #e5e7eb}}
th{{border-top:1.5px solid #222;border-bottom:1px solid #424242;color:#222;font-size:11.5px}}
</style></head><body>
<h1>PandaMap MetalloMap: {_html.escape(stem)} · {_html.escape(lig)} ({_html.escape(c['ion_label'])})</h1>
<div class="sub">{_html.escape(mode)} · Geometry: {_html.escape(c['geometry']['geometry'])} · Denticity: {_html.escape(c['denticity'])}</div>
<div class="cards">
  <div class="card"><div class="k">Coord. Number</div><div class="v">{c['geometry']['cn']}</div></div>
  <div class="card"><div class="k">Bond Valence Sum</div><div class="v">{c['bvs']:.2f} v.u. ({_html.escape(c['bvs_status'])})</div></div>
  <div class="card"><div class="k">{_html.escape(c['geometry']['index_label'] or 'Geometry')}</div><div class="v">{c['geometry']['index_value'] if c['geometry']['index_value'] is not None else _html.escape(c['geometry']['short_geom'])}</div></div>
  <div class="card"><div class="k">Ideal Geom. RMSD</div><div class="v">{f"{c['geometry']['rmsd_A']:.2f} Å" if c['geometry']['rmsd_A'] is not None else 'N/A'}</div></div>
</div>
<h2>1st-Shell Coordination Sphere</h2>
<table><thead><tr><th>Role</th><th>Residue</th><th>Donor Atom</th><th>Distance</th><th>BVS s_ij</th></tr></thead>
<tbody>{donor_rows}</tbody></table>
<h2>2nd-Shell H-Bond Halo</h2>
<table><thead><tr><th>Residue</th><th>Atom</th><th>Stabilizes</th><th>Distance</th></tr></thead>
<tbody>{sec_rows or '<tr><td colspan=4>None detected within 3.5 Å</td></tr>'}</tbody></table>
{som_section}
</body></html>"""
    with open(html_path, 'w', encoding='utf-8') as fh:
        fh.write(doc)
    return html_path


# ---------------------------------------------------------------------------
# Public Entrypoint
# ---------------------------------------------------------------------------
def draw_metallo_map(mapper, output_file='metallo_map.png', dpi=300,
                     title=None, theme=None, interactive=True):
    """
    Draw the Nature 183 mm PandaMap MetalloMap plate (Mode 1 Coordination
    Wheel or Mode 2 Heme / CYP450 Site-of-Metabolism Audit, automatically
    chosen from the structure).
    """
    apply_nature_typography()
    c = colours(theme)
    dark = _is_dark_theme(theme)
    paper = '#12151A' if dark else '#FFFFFF'

    pal = {
        'paper': paper,
        'ink': '#E5E7EB' if dark else '#222222',
        'charcoal': '#9CA3AF' if dark else _NPG_CHARCOAL,
        'muted': '#6B7280' if dark else '#6E7681',
        'axis': '#6B7280' if dark else _NPG_CHARCOAL,
        'rule_mid': '#374151' if dark else '#BFC5CE',
        'rule_faint': '#242B35' if dark else '#E6E9EE',
        'ring2': '#374151' if dark else '#C7CDD6',
        'band_fill': '#1F2937' if dark else '#F3F5F8',
        'shell1_tint': '#1B243838' if dark else '#F4F6FA',
        'metal_core': '#1B2438' if dark else '#F4F6FA',
        'heme_plane': '#1B2438' if dark else '#F2F5FA',
        'navy': '#7CA0DC' if dark else _NPG_NAVY,
        'red': '#F06A57' if dark else _NPG_RED,
        'teal': '#22C7AA' if dark else _NPG_TEAL,
        'blue': '#5CC9E2' if dark else _NPG_BLUE,
        'salmon': _NPG_SALMON,
        'salmon_edge': '#E0866B' if dark else '#C96B4F',
        'salmon_wash': '#F39B7F26' if dark else '#F39B7F2E',
        'red_wash': '#E64B3522' if dark else '#E64B3516',
        'som_wash': '#F39B7F1E' if dark else '#F39B7F24',
        'skeleton': '#9CA3AF' if dark else '#333333',
    }

    analysis = analyze_metal_coordination(mapper)
    with plt.rc_context(_NATURE_RC):
        fig = plt.figure(figsize=(7.20, 4.35), facecolor=paper)
        if not analysis['has_metal']:
            ax = fig.add_axes([0.05, 0.10, 0.90, 0.78])
            ax.set_facecolor(paper)
            ax.axis('off')
            lig_name = mapper.ligand_residue.resname.strip() if mapper.ligand_residue else 'LIG'
            stem = os.path.splitext(os.path.basename(mapper.structure_file))[0].upper()
            fig.text(0.05, 0.94, title or f"MetalloMap: {stem} · {lig_name}",
                     fontsize=7.6, fontweight='bold', color=pal['ink'], va='center')
            fig.add_artist(Line2D([0.05, 0.95], [0.90, 0.90], transform=fig.transFigure,
                                  color=pal['rule_mid'], lw=0.55))
            ax.text(0.5, 0.56, 'No catalytic or ligand-adjacent metal ions detected',
                    ha='center', va='center', fontsize=8.0, fontweight='bold', color=pal['ink'])
            ax.text(0.5, 0.44,
                    'MetalloMap activates automatically when a metal ion (Zn, Mg, Fe, Mn, Ca, Cu, Co, Ni, …)\n'
                    'sits within 4.5 Å of the ligand, or a heme cofactor (HEM/HEC) sits within 7.5 Å.',
                    ha='center', va='center', fontsize=6.2, color=pal['charcoal'])
        else:
            center = analysis['primary']
            if center['is_heme']:
                _draw_heme_som_plate(fig, center, mapper, title, pal)
            else:
                _draw_coordination_wheel_plate(fig, center, mapper, title, pal)

        out_dir = os.path.dirname(os.path.abspath(output_file))
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        fig.savefig(output_file, dpi=dpi, facecolor=paper)
        plt.close(fig)

    if interactive and analysis['has_metal'] and not output_file.lower().endswith('.html'):
        html_path = os.path.splitext(output_file)[0] + '.html'
        _write_metallo_html(html_path, analysis, mapper)

    logger.info(f"MetalloMap saved to {output_file}")
    return output_file
