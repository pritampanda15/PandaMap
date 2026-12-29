"""
PandaMap 2D Torsion Strain & Conformational Entropy Map (``draw_torsion_strain``).

Evaluates internal conformational strain on every acyclic rotatable bond of
the bound ligand using a zero-dependency empirical CSD torsion-energy library
(inspired by Shoichet *TLDR* / Rarey *TorsionLibrary* dihedral profiles) and
projects **mini circular dihedral strain gauges** directly onto PandaMap's
2D ligand layout in Nature Portfolio 183 mm double-column print craft:

* **Single PDB / pose mode**: Computes empirical torsion strain ``dE`` (kcal/mol)
  for each rotatable bond from its 3D dihedral angle and local chemical family
  (aryl-ether, aryl-amine, glycol O-C-C-O gauche effect, aryl-amide, biaryl,
  aryl-alkyl, ester, sulfonamide, phosphonate, sp3-sp3 alkane).
* **MD / multi-MODEL ensemble mode**: Automatically computes per-rotor
  conformational entropy loss ``-TdS`` (kcal/mol at 298 K) and angular spread
  from dihedral distributions across frames when ``traj_coords`` (or a
  multi-MODEL structure) is available, overlaying rotor entropy clouds on
  every circular gauge.

Zero new external dependencies (pure NumPy + Matplotlib + BioPython).
Optionally writes a minimalist zero-CDN offline HTML table (``*_strain.html``).
"""
import html as _html
import logging
import math
import os

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Patch, Wedge

from .diagram import _element
from .energy_attribution import NATURE_RC
from .figure_parts import colours, default_title, ligand_drawing
from .ligand2d import find_bonds, smallest_ring
from .ligand_charges import atom_display_label

logger = logging.getLogger("pandamap")

_RT_298 = 0.59248  # kcal/mol at 298.15 K

# ---------------------------------------------------------------------------
# Zero-Dependency Empirical CSD Torsion-Energy Library (kcal/mol)
# Each profile is defined by cosine Fourier terms:
#   E_raw(theta) = sum_n  k_n * (1 + cos(n * theta - phase_n_deg))
# shifted so min_theta E(theta) = 0.0 kcal/mol.
# ---------------------------------------------------------------------------

_CSD_PROFILES = {
    # Ar-O-CH2 (anisole / alkoxyaryl): strong planar conjugation at 0 / 180 deg
    'aryl_ether': {
        'label': 'Ar–O–C (aryl ether)',
        'terms': [(2, 1.35, 180.0), (4, 0.18, 180.0)],
    },
    # Ar-NH-Ar / Ar-NH-C (aniline / diarylamine hinge): planar-preferred with soft ortho twist
    'aryl_amine': {
        'label': 'Ar–N–C (aryl amine)',
        'terms': [(2, 0.95, 180.0), (4, 0.22, 0.0)],
    },
    # Ar-C(=O)-N / Ar-N-C(=O) (aryl amide): conjugated near 0 / 180 deg, ortho-tolerant ~25 deg
    'aryl_amide': {
        'label': 'Ar–amide',
        'terms': [(2, 1.15, 180.0), (4, 0.18, 0.0)],
    },
    # O-C-C-O (1,2-dialkoxy / PEG chain): classic gauche effect (+/-65 deg optimal, 180 deg +0.35)
    'glycol_cc': {
        'label': 'O–C–C–O (glycol)',
        'terms': [(1, 0.28, 0.0), (2, 0.42, 0.0), (3, 1.15, 0.0)],
    },
    # C-O-C-C (aliphatic ether C-O): trans (180) & gauche (+/-75), high 0 deg eclipse
    'glycol_co': {
        'label': 'C–O–C–C (ether)',
        'terms': [(1, 0.45, 0.0), (2, 0.22, 180.0), (3, 0.72, 0.0)],
    },
    # Ar-Ar (biaryl): twisted optima around +/-40 / +/-140 deg
    'biaryl': {
        'label': 'Ar–Ar (biaryl)',
        'terms': [(2, 0.25, 180.0), (4, 0.65, 0.0)],
    },
    # Ar-CH2-X (benzylic sp2-sp3): orthogonal +/-90 deg preferred
    'aryl_alkyl': {
        'label': 'Ar–C(sp³) (benzylic)',
        'terms': [(2, 0.80, 0.0), (4, 0.12, 180.0)],
    },
    # Ester C(=O)-O-C: Z-planar (180 deg) strongly favored
    'ester_co': {
        'label': 'C(=O)–O–C (ester)',
        'terms': [(1, 0.95, 0.0), (2, 1.30, 180.0)],
    },
    # Sulfonamide S(=O)2-N / Ar-SO2: orthogonal +/-90 deg preferred
    'sulfonamide': {
        'label': 'SO₂–N / Ar–SO₂',
        'terms': [(2, 1.05, 0.0), (3, 0.25, 0.0)],
    },
    # Phosphonate P-C / P-O: staggered 3-fold
    'phosphonate': {
        'label': 'P–C / P–O (phosphonate)',
        'terms': [(3, 0.65, 0.0), (1, 0.15, 0.0)],
    },
    # Generic sp3-sp3 alkane (C-C): trans (180) optimal, gauche (+/-60) +0.45, eclipsed +2.8
    'alkane_sp3': {
        'label': 'C(sp³)–C(sp³) (alkane)',
        'terms': [(1, 0.32, 0.0), (2, 0.12, 180.0), (3, 1.18, 0.0)],
    },
    # Generic sp2-sp3 heteroatom / nitrile-adjacent
    'generic_hetero': {
        'label': 'C–X (heteroatom)',
        'terms': [(2, 0.45, 180.0), (3, 0.65, 0.0)],
    },
}


def _eval_csd_profile(family, angles_deg):
    """Evaluate shifted empirical CSD torsion energy (kcal/mol, min = 0) at ``angles_deg``."""
    prof = _CSD_PROFILES.get(family, _CSD_PROFILES['alkane_sp3'])
    # Pre-find exact minimum on 1-degree grid so baseline is strictly 0.0 kcal/mol
    grid_rad = np.deg2rad(np.arange(-180.0, 180.0, 1.0))
    e_grid = np.zeros_like(grid_rad)
    for n, k, ph in prof['terms']:
        e_grid += k * (1.0 + np.cos(n * grid_rad - math.radians(ph)))
    e_min = float(e_grid.min())

    arr = np.asarray(angles_deg, dtype=float)
    rad = np.deg2rad(arr)
    e = np.zeros_like(rad, dtype=float)
    for n, k, ph in prof['terms']:
        e += k * (1.0 + np.cos(n * rad - math.radians(ph)))
    e = np.maximum(0.0, e - e_min)
    return float(e) if np.ndim(angles_deg) == 0 else e


def _dihedral_deg(p0, p1, p2, p3):
    """Signed IUPAC dihedral angle in degrees in (-180, 180]."""
    b0 = -(p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    b1_norm = float(np.linalg.norm(b1))
    if b1_norm < 1e-8:
        return 0.0
    b1 = b1 / b1_norm
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    x = float(np.dot(v, w))
    y = float(np.dot(np.cross(b1, v), w))
    return math.degrees(math.atan2(y, x))


def _atom_is_sp2(idx, atoms, xyz, adj, ring_atoms, double_set):
    """Heuristic hybridization check from 3D bond geometry & ring membership."""
    if idx in ring_atoms:
        # Check local planarity of ring atom via bond-angle sum or double bond
        for nb in adj[idx]:
            if (min(idx, nb), max(idx, nb)) in double_set:
                return True
        if len(adj[idx]) == 2:
            v1 = xyz[adj[idx][0]] - xyz[idx]
            v2 = xyz[adj[idx][1]] - xyz[idx]
            cos_a = float(np.dot(v1, v2) / max(1e-8, np.linalg.norm(v1) * np.linalg.norm(v2)))
            ang = math.degrees(math.acos(max(-1.0, min(1.0, cos_a))))
            if ang >= 115.0:
                return True
        if len(adj[idx]) == 3:
            ang_sum = 0.0
            nbs = adj[idx]
            for a_i, b_i in ((0, 1), (1, 2), (0, 2)):
                v1 = xyz[nbs[a_i]] - xyz[idx]
                v2 = xyz[nbs[b_i]] - xyz[idx]
                cos_a = float(np.dot(v1, v2) / max(1e-8, np.linalg.norm(v1) * np.linalg.norm(v2)))
                ang_sum += math.degrees(math.acos(max(-1.0, min(1.0, cos_a))))
            if ang_sum >= 352.0:
                return True
    for nb in adj[idx]:
        if (min(idx, nb), max(idx, nb)) in double_set:
            return True
    return False


def _has_carbonyl_o(idx, atoms, xyz, adj, double_set):
    if _element(atoms[idx]) != 'C':
        return False
    for nb in adj[idx]:
        if _element(atoms[nb]) == 'O' and len(adj[nb]) == 1:
            d = float(np.linalg.norm(xyz[idx] - xyz[nb]))
            if d < 1.30 or (min(idx, nb), max(idx, nb)) in double_set:
                return True
    return False


def _classify_rotor(i, j, k, l, atoms, xyz, adj, ring_atoms, double_set):
    """Assign rotatable bond (j, k) with dihedral (i, j, k, l) to a CSD torsion family."""
    ej, ek = _element(atoms[j]), _element(atoms[k])
    ei, el = _element(atoms[i]), _element(atoms[l])
    pair = {ej, ek}
    sp2_j = _atom_is_sp2(j, atoms, xyz, adj, ring_atoms, double_set)
    sp2_k = _atom_is_sp2(k, atoms, xyz, adj, ring_atoms, double_set)
    ring_j = j in ring_atoms
    ring_k = k in ring_atoms

    if 'P' in pair:
        return 'phosphonate'
    if 'S' in pair:
        return 'sulfonamide'

    # Amide / ester adjacent bonds
    if (_has_carbonyl_o(j, atoms, xyz, adj, double_set) and ek == 'O') or \
       (_has_carbonyl_o(k, atoms, xyz, adj, double_set) and ej == 'O'):
        return 'ester_co'
    if (_has_carbonyl_o(j, atoms, xyz, adj, double_set) and ring_k) or \
       (_has_carbonyl_o(k, atoms, xyz, adj, double_set) and ring_j):
        return 'aryl_amide'
    if (ej == 'N' and any(_has_carbonyl_o(nb, atoms, xyz, adj, double_set) for nb in adj[j]) and ring_k) or \
       (ek == 'N' and any(_has_carbonyl_o(nb, atoms, xyz, adj, double_set) for nb in adj[k]) and ring_j):
        return 'aryl_amide'

    # Aryl-ether Ar-O-C
    if pair == {'C', 'O'}:
        c_idx = j if ej == 'C' else k
        if c_idx in ring_atoms and _atom_is_sp2(c_idx, atoms, xyz, adj, ring_atoms, double_set):
            return 'aryl_ether'
        return 'glycol_co'

    # Aryl-amine Ar-N-C / Ar-NH-Ar
    if pair == {'C', 'N'}:
        if ring_j or ring_k:
            return 'aryl_amine'
        return 'generic_hetero'

    # C-C bonds
    if pair == {'C'}:
        if ring_j and ring_k and sp2_j and sp2_k:
            return 'biaryl'
        if (ring_j and sp2_j) or (ring_k and sp2_k):
            return 'aryl_alkyl'
        if ei == 'O' and el == 'O':
            return 'glycol_cc'
        return 'alkane_sp3'

    return 'generic_hetero'


def _pick_reference_neighbor(center, other, atoms, xyz, adj, ring_atoms):
    """Deterministic IUPAC-like choice of heavy neighbor on ``center`` != ``other``."""
    cands = [nb for nb in adj[center] if nb != other]
    if not cands:
        return None
    # Prefer heteroatom > ring atom > highest degree > atomic mass proxy
    def _rank(idx):
        el = _element(atoms[idx])
        het = 1 if el != 'C' else 0
        rng = 1 if idx in ring_atoms else 0
        return (het, rng, len(adj[idx]), -idx)
    cands.sort(key=_rank, reverse=True)
    return cands[0]


def _extract_multimodel_coords(mapper, heavy_atoms):
    """If structure file has multiple MODELs (NMR/docking ensemble), collect coords."""
    struct = getattr(mapper, 'structure', None)
    if struct is None:
        return None
    models = list(struct.get_models())
    if len(models) < 3:
        return None
    lig_res = heavy_atoms[0].get_parent()
    chain_id = lig_res.get_parent().id
    res_id = lig_res.id
    atom_names = [a.get_name().strip() for a in heavy_atoms]
    frames = []
    for mod in models:
        if chain_id not in mod or res_id not in mod[chain_id]:
            continue
        r = mod[chain_id][res_id]
        pts = []
        ok = True
        for an in atom_names:
            if an in r:
                pts.append(r[an].coord)
            else:
                ok = False
                break
        if ok:
            frames.append(np.array(pts, dtype=float))
    return np.array(frames, dtype=float) if len(frames) >= 3 else None


def compute_torsion_strain(mapper, traj_coords=None):
    """
    Identify all acyclic rotatable bonds of the bound ligand, measure their 3D
    dihedrals, evaluate empirical CSD torsion strain energies (kcal/mol), and
    optionally compute MD conformational rotor entropy ``-TdS`` (kcal/mol)
    when ``traj_coords`` (shape ``(n_frames, n_heavy, 3)``) or a multi-MODEL
    structure is provided.
    """
    drawing = ligand_drawing(mapper.ligand_atoms)
    heavy = drawing['heavy']
    pts_2d = drawing['pts']
    xyz = np.array([a.coord for a in heavy], dtype=float)
    n = len(heavy)

    bonds = list(drawing['layout']['bonds'])
    double_set = set(drawing['layout'].get('double', ()))
    adj = [[] for _ in range(n)]
    for i, j in bonds:
        adj[i].append(j)
        adj[j].append(i)

    # Identify all ring bonds and ring atoms
    ring_bonds = set()
    ring_atoms = set()
    for i in range(n):
        r = smallest_ring(i, adj)
        if r and 3 <= len(r) <= 8:
            ring_atoms.update(r)
            for idx_k in range(len(r)):
                a, b = r[idx_k], r[(idx_k + 1) % len(r)]
                ring_bonds.add((min(a, b), max(a, b)))

    # Optional multi-frame coordinates for rotor conformational entropy (-TdS)
    if traj_coords is not None:
        frames = np.asarray(traj_coords, dtype=float)
        if frames.ndim != 3 or frames.shape[1] != n or frames.shape[0] < 3:
            frames = None
    else:
        frames = _extract_multimodel_coords(mapper, heavy)

    rotors = []
    for j, k in bonds:
        bkey = (min(j, k), max(j, k))
        if bkey in ring_bonds or bkey in double_set:
            continue
        # Exclude triple bonds (e.g. alkyne C#C, nitrile C#N: dist < 1.24 A)
        blen = float(np.linalg.norm(xyz[j] - xyz[k]))
        if blen < 1.25:
            continue
        # Exclude linear sp-hybridized centers (angle > 165 deg)
        if len(adj[j]) < 2 or len(adj[k]) < 2:
            continue
        # Exclude amide C(=O)-N peptide/amide bond (partial double bond, non-rotatable)
        ej, ek = _element(heavy[j]), _element(heavy[k])
        if (_has_carbonyl_o(j, heavy, xyz, adj, double_set) and ek == 'N' and blen < 1.40) or \
           (_has_carbonyl_o(k, heavy, xyz, adj, double_set) and ej == 'N' and blen < 1.40):
            continue

        i_nb = _pick_reference_neighbor(j, k, heavy, xyz, adj, ring_atoms)
        l_nb = _pick_reference_neighbor(k, j, heavy, xyz, adj, ring_atoms)
        if i_nb is None or l_nb is None:
            continue
        # Check linear bond angles (> 165 deg -> sp triple bond)
        def _ang_deg(a_i, b_i, c_i):
            v1 = xyz[a_i] - xyz[b_i]
            v2 = xyz[c_i] - xyz[b_i]
            return math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(v1, v2) / max(1e-8, np.linalg.norm(v1) * np.linalg.norm(v2)))))))
        if _ang_deg(i_nb, j, k) > 162.0 or _ang_deg(j, k, l_nb) > 162.0:
            continue

        fam = _classify_rotor(i_nb, j, k, l_nb, heavy, xyz, adj, ring_atoms, double_set)
        theta = _dihedral_deg(xyz[i_nb], xyz[j], xyz[k], xyz[l_nb])
        strain = _eval_csd_profile(fam, theta)

        tier = 'strained' if strain >= 1.50 else ('moderate' if strain >= 0.50 else 'relaxed')

        # Optional MD conformational rotor entropy (-TdS) from angular distribution
        entropy_tdS = None
        circ_var = None
        md_angles = None
        if frames is not None:
            ang_seq = np.array([
                _dihedral_deg(fr[i_nb], fr[j], fr[k], fr[l_nb]) for fr in frames
            ], dtype=float)
            rad_seq = np.deg2rad(ang_seq)
            R_len = float(np.hypot(np.mean(np.cos(rad_seq)), np.mean(np.sin(rad_seq))))
            circ_var = round(max(0.0, 1.0 - R_len), 3)
            # 24-bin discrete Shannon entropy relative to free uniform rotor (ln 24)
            hist, _ = np.histogram(ang_seq, bins=24, range=(-180.0, 180.0))
            probs = hist[hist > 0] / float(len(ang_seq))
            H_obs = float(-np.sum(probs * np.log(probs)))
            H_free = math.log(24.0)
            entropy_tdS = round(max(0.0, _RT_298 * (H_free - H_obs)), 2)
            md_angles = ang_seq

        rotors.append({
            'bond': (j, k),
            'quad': (i_nb, j, k, l_nb),
            'bond_label': f"{heavy[j].get_name().strip()}–{heavy[k].get_name().strip()}",
            'family': fam,
            'family_label': _CSD_PROFILES[fam]['label'],
            'angle_deg': round(theta, 1),
            'strain_kcal': round(strain, 2),
            'tier': tier,
            'entropy_tdS': entropy_tdS,
            'circ_var': circ_var,
            'md_angles': md_angles,
        })

    # Sort rotors deterministically from left-to-right on 2D ligand for intuitive R1..Rk numbering
    rotors.sort(key=lambda r: (float(0.5 * (pts_2d[r['bond'][0], 0] + pts_2d[r['bond'][1], 0])),
                               -float(0.5 * (pts_2d[r['bond'][0], 1] + pts_2d[r['bond'][1], 1]))))
    for idx_r, r in enumerate(rotors, 1):
        r['id'] = f"R{idx_r}"

    total_strain = round(sum(r['strain_kcal'] for r in rotors), 2)
    total_tdS = round(sum(r['entropy_tdS'] for r in rotors if r['entropy_tdS'] is not None), 2) if any(r['entropy_tdS'] is not None for r in rotors) else None
    n_strained = sum(1 for r in rotors if r['tier'] == 'strained')
    n_moderate = sum(1 for r in rotors if r['tier'] == 'moderate')

    return {
        'rotors': rotors,
        'total_strain_kcal': total_strain,
        'total_entropy_tdS': total_tdS,
        'has_md_entropy': total_tdS is not None,
        'n_strained': n_strained,
        'n_moderate': n_moderate,
        'drawing': drawing,
    }


# ---------------------------------------------------------------------------
# Main Public Renderer: draw_torsion_strain (Nature 183 mm Double-Column)
# ---------------------------------------------------------------------------

def draw_torsion_strain(
    mapper,
    output_file='torsion_strain.png',
    figsize=(7.20, 4.75),
    dpi=300,
    title=None,
    theme=None,
    traj_coords=None,
    interactive=True,
):
    """
    Render PandaMap's Nature-grade (183 mm double-column, Arial/Helvetica
    5-8 pt, NPG flat palette) 2D Torsion Strain & Conformational Entropy Map.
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

    col_ok = '#2EC4B6' if dark else '#00A087'       # NPG Teal (< 0.5 kcal/mol)
    col_mod = '#F59E0B' if dark else '#D97706'      # Warm amber (0.5 - 1.5 kcal/mol)
    col_bad = '#F36C5B' if dark else '#E64B35'      # NPG Red (> 1.5 kcal/mol)
    col_ent = '#A78BFA' if dark else '#7C3AED'      # Soft violet (conformational entropy cloud)
    col_navy = '#7AA2F7' if dark else '#3C5488'

    tier_color = {'relaxed': col_ok, 'moderate': col_mod, 'strained': col_bad}

    res = compute_torsion_strain(mapper, traj_coords=traj_coords)
    drawing = res['drawing']
    pts = drawing['pts']
    heavy = drawing['heavy']
    layout = drawing['layout']
    unit = max(0.8, float(drawing['unit']))
    rotors = res['rotors']

    with plt.rc_context(NATURE_RC):
        fig = plt.figure(figsize=figsize, facecolor=paper)
        gs = fig.add_gridspec(
            2, 2,
            width_ratios=[1.48, 1.00],
            height_ratios=[1.08, 1.00],
            wspace=0.25, hspace=0.45,
            left=0.042, right=0.968, top=0.852, bottom=0.145,
        )
        ax_a = fig.add_subplot(gs[:, 0])
        ax_b = fig.add_subplot(gs[0, 1])
        ax_c = fig.add_subplot(gs[1, 1])

        # ---- Panel a: 2D Ligand with Mini Circular Dihedral Strain Gauges ----
        ax_a.set_facecolor(paper)
        ax_a.set_aspect('equal')
        ax_a.axis('off')

        rotor_bond_map = {(min(r['bond'][0], r['bond'][1]), max(r['bond'][0], r['bond'][1])): r for r in rotors}
        double_set = set(layout.get('double', ()))

        # Soft violet conformational rotor-entropy ribbons along connected flexible chains
        # (atoms touching >=2 rotatable bonds -> floppy tail entropy region)
        rot_deg = {}
        for r in rotors:
            a, b = r['bond']
            rot_deg[a] = rot_deg.get(a, 0) + 1
            rot_deg[b] = rot_deg.get(b, 0) + 1
        for r in rotors:
            a, b = r['bond']
            if rot_deg.get(a, 0) >= 2 or rot_deg.get(b, 0) >= 2:
                ax_a.plot([pts[a, 0], pts[b, 0]], [pts[a, 1], pts[b, 1]],
                          color=col_ent, lw=10.5, alpha=0.12 if not dark else 0.18,
                          solid_capstyle='round', zorder=1.0)

        # Subtle pre-organized rigid-core dashed ellipse around fused ring systems
        ring_list = list(layout.get('rings', ()))
        if ring_list:
            for ring in ring_list:
                rpts = pts[list(ring)]
                rc = rpts.mean(axis=0)
                rad_r = float(np.mean(np.linalg.norm(rpts - rc, axis=1))) * 1.18
                ax_a.add_patch(Circle(rc, rad_r, fc=col_ok, alpha=0.06 if not dark else 0.10,
                                      ec='none', zorder=0.8))

        # Draw skeletal bonds first (rotatable bonds highlighted in strain tier color)
        for i, j in layout['bonds']:
            p1, p2 = pts[i], pts[j]
            bkey = (min(i, j), max(i, j))
            if bkey in rotor_bond_map:
                r_col = tier_color[rotor_bond_map[bkey]['tier']]
                ax_a.plot([p1[0], p2[0]], [p1[1], p2[1]],
                          color=r_col, lw=3.8, alpha=0.28 if not dark else 0.36,
                          solid_capstyle='round', zorder=2)
                ax_a.plot([p1[0], p2[0]], [p1[1], p2[1]],
                          color=r_col, lw=1.65, solid_capstyle='round', zorder=4)
            elif bkey in double_set:
                dv = p2 - p1
                ln = max(1e-6, float(np.linalg.norm(dv)))
                off = np.array([-dv[1], dv[0]]) / ln * (unit * 0.055)
                ax_a.plot([p1[0] + off[0], p2[0] + off[0]], [p1[1] + off[1], p2[1] + off[1]],
                          color=ink, lw=1.10, solid_capstyle='round', zorder=3.5)
                ax_a.plot([p1[0] - off[0], p2[0] - off[0]], [p1[1] - off[1], p2[1] - off[1]],
                          color=ink, lw=1.10, solid_capstyle='round', zorder=3.5)
            else:
                ax_a.plot([p1[0], p2[0]], [p1[1], p2[1]],
                          color=ink, lw=1.25, solid_capstyle='round', zorder=3.5)

        for ring in layout.get('rings', ()):
            rpts = pts[list(ring)]
            rc = rpts.mean(axis=0)
            rad_r = float(np.mean(np.linalg.norm(rpts - rc, axis=1))) * 0.62
            ax_a.add_patch(Circle(rc, rad_r, fc='none', ec=charcoal, lw=0.70, ls='--', zorder=3))

        for i, a in enumerate(heavy):
            el = _element(a)
            lbl, is_chg = atom_display_label(a, fmt='mpl')
            if el != 'C' or is_chg:
                ecol = {'O': '#E64B35', 'N': col_navy, 'S': '#B45309',
                        'P': '#C2410C', 'F': '#00A087', 'CL': '#00A087',
                        'BR': '#A0522D'}.get(el, ink)
                if is_chg:
                    ax_a.text(pts[i, 0], pts[i, 1], lbl, ha='center', va='center',
                              fontsize=5.4, fontweight='bold', color=ecol, zorder=5.2,
                              bbox=dict(boxstyle='round,pad=0.12', fc=paper, ec='none'))
                else:
                    ax_a.scatter([pts[i, 0]], [pts[i, 1]], s=54, fc=paper, ec='none', zorder=4.8)
                    ax_a.text(pts[i, 0], pts[i, 1], lbl, ha='center', va='center',
                              fontsize=6.0, fontweight='bold', color=ecol, zorder=5.2)

        # Place mini circular dihedral strain gauges cleanly near each rotatable bond
        cent = pts.mean(axis=0)
        gauge_r = unit * 0.44
        placed_gauges = []
        extents = [pts.copy()]

        for r in rotors:
            j, k = r['bond']
            mid = 0.5 * (pts[j] + pts[k])
            bvec = pts[k] - pts[j]
            bln = max(1e-6, float(np.linalg.norm(bvec)))
            perp = np.array([-bvec[1], bvec[0]]) / bln
            # Choose perpendicular side pointing away from ligand centroid
            if float(np.dot(perp, mid - cent)) < 0:
                perp = -perp

            # Find clean non-overlapping gauge center outside bond & away from other gauges/atoms
            g_pos = mid + perp * (unit * 1.12)
            for step_k in range(36):
                ok_g = all(np.linalg.norm(g_pos - pg) >= gauge_r * 2.95 for pg in placed_gauges)
                ok_a = float(np.min(np.linalg.norm(pts - g_pos[None, :], axis=1))) >= gauge_r * 1.70
                if ok_g and ok_a:
                    break
                ang_s = math.atan2(perp[1], perp[0]) + (0.28 * ((step_k // 2) + 1) * (1 if step_k % 2 == 0 else -1))
                rad_s = unit * (1.12 + 0.28 * (step_k // 6))
                g_pos = mid + np.array([math.cos(ang_s), math.sin(ang_s)]) * rad_s
            placed_gauges.append(g_pos)

            r_col = tier_color[r['tier']]
            # Subtle leader line connecting bond midpoint to its circular dihedral gauge
            ax_a.plot([mid[0], g_pos[0]], [mid[1], g_pos[1]],
                      color=r_col, lw=0.65, ls=':', alpha=0.82, zorder=5.5)
            ax_a.scatter([mid[0]], [mid[1]], s=14, fc=r_col, ec=paper, lw=0.5, zorder=6)

            # Gauge white backing disc
            ax_a.add_patch(Circle(g_pos, gauge_r, fc=paper, ec=charcoal, lw=0.65, zorder=6.5))

            # Draw 24 mini angular CSD energy sectors around the gauge rim
            n_sec = 24
            sec_w = 360.0 / n_sec
            for si in range(n_sec):
                a_mid = -180.0 + (si + 0.5) * sec_w
                e_val = _eval_csd_profile(r['family'], a_mid)
                scol = col_bad if e_val >= 1.5 else (col_mod if e_val >= 0.5 else col_ok)
                ax_a.add_patch(Wedge(
                    g_pos, gauge_r, a_mid - sec_w * 0.5, a_mid + sec_w * 0.5,
                    width=gauge_r * 0.34, fc=scol, alpha=0.35 if not dark else 0.45,
                    ec='none', zorder=6.8,
                ))

            # Optional MD conformational rotor entropy cloud (angular spread around gauge)
            if r['md_angles'] is not None and len(r['md_angles']) >= 3:
                hist_m, edges_m = np.histogram(r['md_angles'], bins=24, range=(-180.0, 180.0))
                h_max = max(1, int(hist_m.max()))
                for bi, cnt in enumerate(hist_m):
                    if cnt > 0:
                        ax_a.add_patch(Wedge(
                            g_pos, gauge_r * 0.66, edges_m[bi], edges_m[bi + 1],
                            fc=col_ent, alpha=0.22 + 0.45 * (cnt / h_max),
                            ec='none', zorder=7.0,
                        ))

            # Crisp dihedral needle at measured bound angle theta
            th_rad = math.radians(r['angle_deg'])
            nx_pt = g_pos[0] + math.cos(th_rad) * (gauge_r * 0.90)
            ny_pt = g_pos[1] + math.sin(th_rad) * (gauge_r * 0.90)
            ax_a.plot([g_pos[0], nx_pt], [g_pos[1], ny_pt],
                      color=ink, lw=1.15, solid_capstyle='round', zorder=7.5)
            ax_a.scatter([nx_pt], [ny_pt], s=8, fc=r_col, ec=ink, lw=0.4, zorder=8)
            ax_a.scatter([g_pos[0]], [g_pos[1]], s=6, fc=ink, ec='none', zorder=8)

            # Compact tag beneath gauge: R1 · 0.2 (or +TdS)
            lbl_txt = f"{r['id']} · {r['strain_kcal']:.1f}"
            if r['entropy_tdS'] is not None:
                lbl_txt += f"\n−TΔS {r['entropy_tdS']:.1f}"
            ax_a.text(
                g_pos[0], g_pos[1] - gauge_r - unit * 0.16, lbl_txt,
                ha='center', va='top', fontsize=5.0, fontweight='bold',
                color=r_col if r['tier'] != 'relaxed' else ink,
                bbox=dict(boxstyle='square,pad=0.10', fc=paper, ec='none', alpha=0.86),
                zorder=8.5,
            )
            extents.append(np.array([
                g_pos - np.array([gauge_r * 1.4, gauge_r * 1.8]),
                g_pos + np.array([gauge_r * 1.4, gauge_r * 1.3]),
            ]))

        if not rotors:
            ax_a.text(0.5, 0.04, 'Rigid scaffold — 0 acyclic rotatable bonds detected',
                      ha='center', va='bottom', fontsize=6.0, color=charcoal, transform=ax_a.transAxes)

        ext_all = np.vstack(extents)
        ax_a.set_xlim(ext_all[:, 0].min() - unit * 0.45, ext_all[:, 0].max() + unit * 0.45)
        ax_a.set_ylim(ext_all[:, 1].min() - unit * 0.55, ext_all[:, 1].max() + unit * 0.45)

        # ---- Panel b: Per-Rotor Torsion Strain (+ MD -TdS) ----
        ax_b.set_facecolor(paper)
        if rotors:
            sorted_r = sorted(rotors, key=lambda r: -r['strain_kcal'])[:8]
            y_idx = np.arange(len(sorted_r))[::-1]
            max_e = max(2.2, max(r['strain_kcal'] for r in sorted_r) * 1.35)
            for yi, r in zip(y_idx, sorted_r):
                r_col = tier_color[r['tier']]
                ax_b.barh(yi, r['strain_kcal'], height=0.58, color=r_col, edgecolor='none', zorder=3)
                if r['entropy_tdS'] is not None:
                    ax_b.barh(yi, r['entropy_tdS'], left=r['strain_kcal'], height=0.58,
                              color=col_ent, edgecolor='none', alpha=0.80, zorder=3)
                x_end = r['strain_kcal'] + (r['entropy_tdS'] or 0.0)
                max_e = max(max_e, x_end * 1.35)
                ax_b.text(x_end + max_e * 0.025, yi, f"{r['strain_kcal']:.2f} ({r['angle_deg']:+.0f}°)",
                          ha='left', va='center', fontsize=5.1, fontweight='bold' if r['tier'] != 'relaxed' else 'normal',
                          color=r_col if r['tier'] == 'strained' else ink, zorder=4)
            ax_b.set_yticks(y_idx)
            ax_b.set_yticklabels([f"{r['id']}  {r['bond_label']}" for r in sorted_r], fontsize=5.3, color=ink)
            ax_b.axvline(0.5, color=col_mod, lw=0.55, ls=':', alpha=0.75, zorder=2)
            ax_b.axvline(1.5, color=col_bad, lw=0.60, ls='--', alpha=0.80, zorder=2)
            ax_b.set_xlim(0.0, max_e)
        else:
            ax_b.text(0.5, 0.5, '0 rotatable bonds\n(rigid ligand)', ha='center', va='center',
                      fontsize=6.0, color=charcoal, transform=ax_b.transAxes)
            ax_b.set_yticks([])
            ax_b.set_xlim(0, 2.5)
        ax_b.set_xlabel('Torsion strain ΔE (kcal/mol)' + (' + −TΔS' if res['has_md_entropy'] else ''),
                        fontsize=5.9, color=charcoal)
        ax_b.tick_params(axis='x', labelsize=5.3, colors=charcoal)
        ax_b.grid(axis='x', color=grid, lw=0.4)
        for sp in ('top', 'right'):
            ax_b.spines[sp].set_visible(False)
        for sp in ('left', 'bottom'):
            ax_b.spines[sp].set_color(charcoal)

        # ---- Panel c: Empirical CSD Torsion Potential Profiles for Top Rotors ----
        ax_c.set_facecolor(paper)
        if rotors:
            top_r = sorted(rotors, key=lambda r: -r['strain_kcal'])[:3]
            ang_grid = np.linspace(-180.0, 180.0, 361)
            curve_cols = [col_bad, col_navy, col_ok]
            line_styles = ['-', '--', '-']
            max_curve_y = 2.0
            seen_fams = set()
            for ci, r in enumerate(top_r):
                ey = _eval_csd_profile(r['family'], ang_grid)
                max_curve_y = max(max_curve_y, float(ey.max()) * 1.20)
                cc = curve_cols[ci % len(curve_cols)]
                ls_i = '--' if r['family'] in seen_fams else line_styles[ci % len(line_styles)]
                seen_fams.add(r['family'])
                ax_c.plot(ang_grid, ey, color=cc, lw=1.10, ls=ls_i,
                          label=f"{r['id']} ({r['family_label'].split(' ')[0]})", zorder=3 + 0.1 * ci)
                ax_c.scatter([r['angle_deg']], [r['strain_kcal']], s=22, fc=cc, ec=paper, lw=0.6, zorder=5)
                ax_c.plot([r['angle_deg'], r['angle_deg']], [0.0, r['strain_kcal']],
                          color=cc, lw=0.6, ls=':', alpha=0.75, zorder=2.5)
            ax_c.axhline(1.5, color=col_bad, lw=0.5, ls='--', alpha=0.55, zorder=1.5)
            ax_c.set_xlim(-180.0, 180.0)
            ax_c.set_xticks([-180, -90, 0, 90, 180])
            ax_c.set_xticklabels(['−180°', '−90°', '0°', '+90°', '+180°'], fontsize=5.2, color=charcoal)
            ax_c.set_ylim(0.0, max_curve_y)
            ax_c.legend(loc='upper right', frameon=False, fontsize=5.0, handlelength=1.1, labelcolor=ink)
        else:
            ax_c.text(0.5, 0.5, 'No dihedral profiles', ha='center', va='center',
                      fontsize=6.0, color=charcoal, transform=ax_c.transAxes)
            ax_c.set_xlim(-180, 180)
            ax_c.set_ylim(0, 3.0)
        ax_c.set_xlabel('Dihedral angle θ (°)', fontsize=5.9, color=charcoal)
        ax_c.set_ylabel('CSD ΔE (kcal/mol)', fontsize=5.9, color=charcoal)
        ax_c.tick_params(axis='y', labelsize=5.2, colors=charcoal)
        ax_c.grid(color=grid, lw=0.35)
        for sp in ('top', 'right'):
            ax_c.spines[sp].set_visible(False)
        for sp in ('left', 'bottom'):
            ax_c.spines[sp].set_color(charcoal)

        # ---- Uniform Nature 8 pt bold lowercase panel labels ----
        fig.canvas.draw()
        top_y_ref = ax_b.get_position().y1 + 0.014
        for ax_p, letter, desc, use_top in (
            (ax_a, 'a', '2D ligand dihedral strain gauges' + (' & MD entropy clouds' if res['has_md_entropy'] else ''), True),
            (ax_b, 'b', 'Per-rotor strain (kcal/mol)', True),
            (ax_c, 'c', 'Empirical CSD torsion profiles (top rotors)', False),
        ):
            bb = ax_p.get_position()
            y_l = top_y_ref if use_top else (bb.y1 + 0.014)
            fig.text(bb.x0, y_l, letter, fontsize=8.0, fontweight='bold', color=ink, ha='left', va='bottom')
            fig.text(bb.x0 + 0.018, y_l, desc, fontsize=6.3, color=charcoal, ha='left', va='bottom')

        # Quiet Nature masthead
        main_title = title or default_title(mapper, 'Torsion strain & conformational entropy map')
        sub = (
            f"{len(rotors)} rotatable bond{'s' if len(rotors) != 1 else ''}  ·  "
            f"ΣΔE = {res['total_strain_kcal']:.2f} kcal/mol  ·  "
            f"{res['n_strained']} strained (>1.5), {res['n_moderate']} moderate (0.5–1.5)"
        )
        if res['has_md_entropy']:
            sub += f"  ·  MD Σ(−TΔS) = {res['total_entropy_tdS']:.2f} kcal/mol"
        fig.text(0.042, 0.952, main_title, fontsize=7.6, fontweight='bold', color=ink, va='center')
        fig.text(0.042, 0.922, sub, fontsize=5.8, color=charcoal, va='center')
        fig.add_artist(Line2D([0.042, 0.968], [0.898, 0.898], transform=fig.transFigure, color=rule, lw=0.55))

        # Flat bottom legend
        handles = [
            Patch(fc=col_ok, ec='none', label='Relaxed (< 0.5 kcal/mol)'),
            Patch(fc=col_mod, ec='none', label='Moderate (0.5–1.5 kcal/mol)'),
            Patch(fc=col_bad, ec='none', label='Strained (> 1.5 kcal/mol)'),
            Patch(fc=col_ent, alpha=0.35, ec='none', label='Flexible rotor entropy (−TΔS)'),
            Line2D([0], [0], color=ink, lw=1.15, marker='o', ms=3.5, mfc=col_bad, label='Bound dihedral θ'),
        ]
        fig.legend(
            handles=handles, loc='lower center', bbox_to_anchor=(0.50, 0.012),
            ncol=len(handles), frameon=False, fontsize=5.4, handlelength=1.1, columnspacing=1.0,
            labelcolor=charcoal,
        )

        os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)
        is_html_only = os.path.splitext(output_file)[1].lower() == '.html'
        if not is_html_only:
            fig.savefig(output_file, dpi=dpi, facecolor=paper)
            logger.info(f"Torsion strain & entropy map saved to {output_file}")
        plt.close(fig)

    if interactive or is_html_only:
        html_path = output_file if is_html_only else os.path.splitext(output_file)[0] + '.html'
        _write_strain_html(html_path, main_title, res, dark)
    return output_file


def _write_strain_html(path, title, res, dark):
    esc = lambda s: _html.escape(str(s), quote=True)
    paper = '#12151A' if dark else '#FFFFFF'
    card = '#171C24' if dark else '#F8FAFC'
    ink = '#E5E7EB' if dark else '#222222'
    muted = '#94A3B8' if dark else '#424242'
    bdr = '#242B35' if dark else '#E2E8F0'

    def _fmt_ent(r):
        return '—' if r['entropy_tdS'] is None else f"{r['entropy_tdS']:.2f}"

    rows = ''.join(
        f"<tr><td><b>{esc(r['id'])}</b></td><td>{esc(r['bond_label'])}</td><td>{esc(r['family_label'])}</td>"
        f"<td>{r['angle_deg']:+.1f}°</td><td><b>{r['strain_kcal']:.2f}</b></td><td>{esc(r['tier'])}</td>"
        f"<td>{_fmt_ent(r)}</td></tr>"
        for r in res['rotors']
    )
    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{esc(title)}</title>
<style>
  body{{margin:0;background:{paper};color:{ink};font:13px/1.5 "Helvetica Neue",Helvetica,Arial,sans-serif}}
  main{{max-width:980px;margin:0 auto;padding:24px 18px}}
  h1{{font-size:17px;margin:0 0 8px}} p{{color:{muted};margin:0 0 14px}}
  table{{width:100%;border-collapse:collapse;background:{card};border:1px solid {bdr}}}
  th,td{{padding:7px 10px;border-bottom:1px solid {bdr};text-align:left;font-size:12.5px}}
  th{{color:{muted};font-weight:600}}
</style></head><body><main>
<h1>{esc(title)}</h1>
<p>Total empirical CSD torsion strain: <b>{res['total_strain_kcal']:.2f} kcal/mol</b> across {len(res['rotors'])} rotatable bonds.</p>
<table><thead><tr><th>Rotor</th><th>Bond</th><th>CSD Family</th><th>Dihedral θ</th><th>Strain (kcal/mol)</th><th>Tier</th><th>MD −TΔS (kcal/mol)</th></tr></thead>
<tbody>{rows or '<tr><td colspan="7">No acyclic rotatable bonds detected</td></tr>'}</tbody></table>
</main></body></html>"""
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(page)
    logger.info(f"Interactive torsion strain table saved to {path}")
