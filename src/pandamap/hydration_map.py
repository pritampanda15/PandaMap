"""
Hydration network map: the waters around the ligand drawn as a hydrogen-bond
graph between the ligand, the waters and the protein.

* The ligand sits in the centre as a skeletal formula.
* Waters hydrogen-bonded to the ligand form the first shell; waters that link
  a first-shell water to the protein form the second shell.  Each water is
  placed on the side of the ligand it binds and shaded by how buried it is
  (or by its B-factor, e.g. a 3D-RISM / Placevent density).
* Bold lines are the water bridges PandaMap reports (distance and angle
  rules); thin dashed lines are the other links within hydrogen-bond distance.
* **RustWater / GIST thermodynamics hook (``--gist`` / ``gist_data``)**:
  Accepts GIST / RustWater hydration-site tables (JSON, CSV/TSV, apo-water PDB,
  or OpenDX ``.dx`` free-energy grids). Retained waters are colored by free
  energy ``dG`` (happy Teal ``dG < 0`` vs. unhappy Red ``dG > 0``), and
  **displaced apo-waters** sitting inside the ligand's heavy-atom envelope
  (``<= 2.4 A``) are drawn as **dashed amber ghost discs underneath the ligand**
  with their displacement payoff (kcal/mol).
"""
import csv
import json
import math
import os
from collections import defaultdict

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
from Bio.PDB import NeighborSearch

from .diagram import _BOX_W, _R_RESIDUES, _box_edge, _element, _spread_angles
from .figure_parts import (colours, default_title, draw_ligand, ligand_drawing,
                           residue_box, residue_fill, residue_label, save, type_colour)

_BURIAL_RADIUS = 6.0      # protein heavy atoms within this many A of a water
_GIST_DISPLACE_CUTOFF = 2.45   # apo-water within this many A of a ligand heavy atom = displaced
_GIST_MATCH_CUTOFF = 2.00      # retained water matched to nearest GIST peak within 2.0 A

# Diverging NPG thermodynamic colormap for GIST dG: Teal (happy < 0) -> White (0) -> Red (unhappy > 0)
_GIST_CMAP = LinearSegmentedColormap.from_list(
    'pandamap_gist_dg',
    ['#00796B', '#00A087', '#A7DBD3', '#F8FAFC', '#F39B7F', '#E64B35', '#B91C1C'],
)


def load_gist_data(source):
    """
    Load RustWater / GIST / WaterMap / 3D-RISM hydration-site thermodynamics
    from a JSON file, CSV/TSV table, apo-water PDB (dG in B-factor column),
    OpenDX (``.dx``) free-energy grid, or Python list/dict.

    Returns a list of dicts: ``{'id', 'coord': np.ndarray(3), 'dG': float,
    'dH': float|None, 'minus_TdS': float|None, 'occupancy': float|None}``.
    """
    if source is None:
        return []

    def _norm_rec(raw, idx):
        if 'coord' in raw:
            xyz = np.asarray(raw['coord'], dtype=float)
        else:
            xyz = np.array([
                float(raw.get('x', raw.get('X', 0.0))),
                float(raw.get('y', raw.get('Y', 0.0))),
                float(raw.get('z', raw.get('Z', 0.0))),
            ], dtype=float)
        dg = raw.get('dG', raw.get('dg', raw.get('delta_g', raw.get('deltaG', raw.get('energy', 0.0)))))
        dh = raw.get('dH', raw.get('dh', raw.get('delta_h', None)))
        tds = raw.get('minus_TdS', raw.get('-TdS', raw.get('tds', None)))
        occ = raw.get('occupancy', raw.get('occ', raw.get('g_O', raw.get('gO', None))))
        wid = str(raw.get('id', raw.get('site', raw.get('name', f"W{idx + 1}"))))
        return {
            'id': wid,
            'coord': xyz,
            'dG': float(dg),
            'dH': None if dh is None else float(dh),
            'minus_TdS': None if tds is None else float(tds),
            'occupancy': None if occ is None else float(occ),
        }

    if isinstance(source, list):
        return [_norm_rec(r, i) for i, r in enumerate(source)]
    if isinstance(source, dict):
        items = source.get('waters', source.get('sites', source.get('hydration_sites', [])))
        return [_norm_rec(r, i) for i, r in enumerate(items)]
    if not isinstance(source, str):
        raise TypeError("gist_data must be a file path, list of sites, or dict")

    ext = os.path.splitext(source)[1].lower()
    if ext == '.json':
        with open(source, 'r', encoding='utf-8') as fh:
            obj = json.load(fh)
        return load_gist_data(obj)

    if ext in ('.csv', '.tsv'):
        delim = '\t' if ext == '.tsv' else ','
        sites = []
        with open(source, 'r', encoding='utf-8', newline='') as fh:
            reader = csv.DictReader(fh, delimiter=delim)
            for idx, row in enumerate(reader):
                clean = {k.strip(): v.strip() for k, v in row.items() if k is not None and v is not None and v.strip() != ''}
                if any(k in clean for k in ('x', 'X')):
                    sites.append(_norm_rec(clean, idx))
        return sites

    if ext in ('.pdb', '.ent'):
        sites = []
        with open(source, 'r', encoding='utf-8', errors='replace') as fh:
            for line in fh:
                if line.startswith(('ATOM  ', 'HETATM')):
                    atom_name = line[12:16].strip().upper()
                    if atom_name.startswith('H'):
                        continue
                    try:
                        x = float(line[30:38])
                        y = float(line[38:46])
                        z = float(line[46:54])
                        occ = float(line[54:60]) if line[54:60].strip() else 1.0
                        bf = float(line[60:66]) if line[60:66].strip() else 0.0
                        resseq = line[22:26].strip() or str(len(sites) + 1)
                    except ValueError:
                        continue
                    sites.append({
                        'id': f"W{resseq}",
                        'coord': np.array([x, y, z], dtype=float),
                        'dG': bf,
                        'dH': None,
                        'minus_TdS': None,
                        'occupancy': occ,
                    })
        return sites

    if ext == '.dx':
        return _parse_gist_dx(source)

    raise ValueError(f"Unsupported GIST/RustWater file format '{ext}' (use .json, .csv, .tsv, .pdb, or .dx)")


def _parse_gist_dx(path, peak_abs_threshold=0.8, min_sep=2.2):
    """Pure-NumPy OpenDX GIST free-energy grid peak extractor."""
    nx = ny = nz = 0
    origin = np.zeros(3, dtype=float)
    deltas = []
    vals = []
    in_data = False
    with open(path, 'r', encoding='utf-8', errors='replace') as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith('#'):
                continue
            if s.startswith('object 1') and 'gridpositions counts' in s:
                parts = s.split()
                nx, ny, nz = int(parts[-3]), int(parts[-2]), int(parts[-1])
            elif s.startswith('origin'):
                parts = s.split()
                origin = np.array([float(parts[1]), float(parts[2]), float(parts[3])], dtype=float)
            elif s.startswith('delta'):
                parts = s.split()
                deltas.append(np.array([float(parts[1]), float(parts[2]), float(parts[3])], dtype=float))
            elif s.startswith('object 3') and 'data follows' in s:
                in_data = True
            elif in_data:
                if s.startswith(('attribute', 'object')):
                    break
                for tok in s.split():
                    try:
                        vals.append(float(tok))
                    except ValueError:
                        pass
    if not (nx and ny and nz and len(deltas) == 3 and len(vals) >= nx * ny * nz):
        return []
    grid = np.array(vals[:nx * ny * nz], dtype=float).reshape((nx, ny, nz))
    dmat = np.array(deltas, dtype=float)
    # Extract local magnitude extrema above threshold
    cand = np.argwhere(np.abs(grid) >= peak_abs_threshold)
    if not len(cand):
        return []
    order = np.argsort(-np.abs(grid[cand[:, 0], cand[:, 1], cand[:, 2]]))
    peaks = []
    for idx in order[:400]:
        i, j, k = int(cand[idx, 0]), int(cand[idx, 1]), int(cand[idx, 2])
        pt = origin + i * dmat[0] + j * dmat[1] + k * dmat[2]
        if any(np.linalg.norm(pt - p['coord']) < min_sep for p in peaks):
            continue
        peaks.append({
            'id': f"G{len(peaks) + 1}",
            'coord': pt,
            'dG': round(float(grid[i, j, k]), 2),
            'dH': None,
            'minus_TdS': None,
            'occupancy': None,
        })
        if len(peaks) >= 60:
            break
    return peaks


def _project_3d_to_ligand_2d(coord_3d, lig_xyz, pts_2d):
    """Map an apo-water 3D point inside/near the ligand onto the 2D ligand plane."""
    dists = np.linalg.norm(lig_xyz - coord_3d[None, :], axis=1)
    k_near = int(np.argmin(dists))
    w = np.exp(-dists / 3.0)
    w_sum = float(w.sum())
    x_mean = (lig_xyz * w[:, None]).sum(axis=0) / w_sum
    p_mean = (pts_2d * w[:, None]).sum(axis=0) / w_sum
    Xc = lig_xyz - x_mean
    Pc = pts_2d - p_mean
    Ws = np.sqrt(w)[:, None]
    M = np.linalg.solve((Xc * Ws).T @ (Xc * Ws) + 1e-3 * np.eye(3), (Xc * Ws).T @ (Pc * Ws))
    return pts_2d[k_near] + (coord_3d - lig_xyz[k_near]) @ M


def _polar(atom):
    return _element(atom) in ('N', 'O')


def _circular_mean(angles):
    return math.atan2(np.mean(np.sin(angles)), np.mean(np.cos(angles)))


def hydration_network(mapper):
    """
    The waters around the ligand and their hydrogen-bond links.

    Returns a dict with ``shell1`` and ``shell2`` (lists of water oxygens),
    ``edges`` (list of (atom_a, atom_b, distance, kind) with kind one of
    'ligand', 'water', 'protein') and ``bridge_pairs`` (set of frozensets of
    atom ids on the water bridges in ``mapper.interactions``).
    """
    from .core import WATER_BRIDGE_MAX, WATER_BRIDGE_MIN
    waters = list(getattr(mapper, 'water_atoms', []) or [])
    out = {'shell1': [], 'shell2': [], 'edges': [], 'bridge_pairs': set()}
    if not waters:
        return out

    def hbond(a, b):
        return WATER_BRIDGE_MIN <= a - b <= WATER_BRIDGE_MAX

    water_ns = NeighborSearch(waters)
    protein_polar = [a for a in mapper.protein_atoms if _polar(a)]
    protein_ns = NeighborSearch(protein_polar) if protein_polar else None

    def protein_partners(water):
        if protein_ns is None:
            return []
        return [p for p in protein_ns.search(water.coord, WATER_BRIDGE_MAX) if hbond(p, water)]

    shell1 = {}
    for lig in (a for a in mapper.ligand_atoms if _polar(a)):
        for w in water_ns.search(lig.coord, WATER_BRIDGE_MAX):
            if hbond(lig, w):
                shell1[id(w)] = w
                out['edges'].append((lig, w, lig - w, 'ligand'))

    # second shell: waters that join a first-shell water to the protein,
    # plus every water on a bridge PandaMap reports
    shell2 = {}
    for w in shell1.values():
        for w2 in water_ns.search(w.coord, WATER_BRIDGE_MAX):
            if id(w2) not in shell1 and hbond(w, w2) and protein_partners(w2):
                shell2[id(w2)] = w2
    water_ids = {id(w): w for w in waters}
    for bridge in mapper.interactions.get('water_bridges', []):
        path_waters = []
        for wres in bridge.get('water_residues') or [bridge.get('water_residue')]:
            oxygen = next((a for a in wres if id(a) in water_ids), None) if wres else None
            if oxygen is not None:
                path_waters.append(oxygen)
                if id(oxygen) not in shell1:
                    shell2[id(oxygen)] = oxygen
        path = [bridge['ligand_atom'], *path_waters, bridge['protein_atom']]
        out['bridge_pairs'].update(frozenset((id(a), id(b))) for a, b in zip(path, path[1:]))

    nodes = list(shell1.values()) + list(shell2.values())
    for i, a in enumerate(nodes):
        for b in nodes[i + 1:]:
            if hbond(a, b):
                out['edges'].append((a, b, a - b, 'water'))
        for p in protein_partners(a):
            out['edges'].append((a, p, a - p, 'protein'))
    out['shell1'], out['shell2'] = list(shell1.values()), list(shell2.values())
    return out


def draw_hydration_map(mapper, output_file='hydration_map.png', figsize=(11, 11.6),
                       dpi=300, title=None, shade_by='burial', show_distances=True,
                       theme=None, gist_data=None):
    """
    Draw the hydration network map (see module docstring).

    Parameters
    ----------
    mapper : HybridProtLigMapper
        A mapper on which ``detect_interactions()`` has been run.
    shade_by : {'burial', 'bfactor', 'gist'}
        Water colour: number of protein heavy atoms within 6 A, the
        water's B-factor column, or GIST / RustWater free energy ``dG``
        (automatically used when ``gist_data`` is provided).
    theme : dict, optional
        Colour scheme (see ``pandamap.colorschemes``).
    gist_data : str, list, or dict, optional
        Path to a RustWater / GIST hydration-site file (``.json``, ``.csv``,
        ``.tsv``, ``.pdb``, or ``.dx``) or preloaded site list/dict. Enables
        dashed amber displaced apo-water ghosts underneath the ligand and
        ``dG``-colored happy/unhappy retained water beads.

    Returns the path written.
    """
    if shade_by not in ('burial', 'bfactor', 'gist'):
        raise ValueError("shade_by must be 'burial', 'bfactor', or 'gist'")
    gist_sites = load_gist_data(gist_data) if gist_data is not None else []
    use_gist = len(gist_sites) > 0
    if use_gist:
        shade_by = 'gist'
    c = colours(theme)
    net = hydration_network(mapper)
    drawing = ligand_drawing(mapper.ligand_atoms)
    pts = drawing['pts']
    lig_xyz = np.array([a.coord for a in drawing['heavy']], dtype=float)
    angle_of = lambda xy: math.atan2(xy[1], xy[0])

    # Identify displaced apo-waters sitting inside the bound ligand envelope
    displaced_waters = []
    if use_gist and len(lig_xyz):
        for s in gist_sites:
            min_d = float(np.min(np.linalg.norm(lig_xyz - s['coord'][None, :], axis=1)))
            if min_d <= _GIST_DISPLACE_CUTOFF:
                p2 = _project_3d_to_ligand_2d(s['coord'], lig_xyz, pts)
                displaced_waters.append({**s, 'xy': p2, 'min_lig_dist': round(min_d, 2)})
        # Deduplicate overlapping 2D ghosts within 0.65 layout units
        displaced_waters.sort(key=lambda w: -abs(w['dG']))
        dedup_disp = []
        for dw in displaced_waters:
            if any(np.linalg.norm(dw['xy'] - k['xy']) < 0.65 for k in dedup_disp):
                continue
            dedup_disp.append(dw)
        displaced_waters = dedup_disp[:10]

    # ---- layout: shells that follow the ligand's outline ---------------------
    # Each shell is the ligand outline pushed outwards by a fixed margin: at
    # angle t its radius is the ligand's extent in that direction plus the margin.
    def outline(t, margin):
        return float((pts @ np.array([math.cos(t), math.sin(t)])).max()) + margin

    shell2 = net['shell2']
    m1, m2 = 1.9, 4.2
    anchors = defaultdict(list)               # water id -> ligand points it binds
    neighbours = defaultdict(list)            # atom id -> linked atoms
    for a, b, _, kind in net['edges']:
        neighbours[id(a)].append(b)
        neighbours[id(b)].append(a)
        if kind == 'ligand':
            anchors[id(b)].append(pts[drawing['index_of'](a)])

    pos = {}

    def place(nodes, preferred, margin, gap):
        mean_r = np.mean([outline(t, margin) for t in np.linspace(0, 2 * math.pi, 24)])
        order, angles = _spread_angles(preferred, gap / mean_r)
        for i, a in zip(order, angles):
            pos[id(nodes[i])] = np.array([math.cos(a), math.sin(a)]) * outline(a, margin)

    shell1 = net['shell1']
    place(shell1, [angle_of(np.mean(anchors[id(w)], axis=0)) for w in shell1], m1, 1.15)

    def preferred_from_placed(atom):
        placed = [angle_of(pos[id(n)]) for n in neighbours[id(atom)] if id(n) in pos]
        return _circular_mean(placed) if placed else 0.0

    place(shell2, [preferred_from_placed(w) for w in shell2], m2, 1.15)

    residues = {}                              # residue key -> (residue, [protein atoms])
    for a, b, _, kind in net['edges']:
        if kind == 'protein':
            res = b.get_parent()
            key = (res.get_parent().id, res.id[1], res.resname)
            residues.setdefault(key, (res, []))[1].append(b)
    keys = list(residues)
    m3 = (m2 if shell2 else m1) + 2.9
    # enough room around the ring for every residue box
    m3 = max(m3, len(keys) * (_BOX_W + 0.4) / (2 * math.pi)
             - float(np.linalg.norm(pts, axis=1).max()))
    res_pref = []
    for key in keys:
        linked = [(w, p) for p in residues[key][1] for w in neighbours[id(p)] if id(w) in pos]
        # a residue sits next to the waters it bridges through, if any
        bridged = [w for w, p in linked if frozenset((id(w), id(p))) in net['bridge_pairs']]
        res_pref.append(_circular_mean([angle_of(pos[id(w)]) for w in bridged
                                        or [w for w, _ in linked]]))
    mean_r3 = np.mean([outline(t, m3) for t in np.linspace(0, 2 * math.pi, 24)])
    order, angles = _spread_angles(res_pref, (_BOX_W + 0.3) / mean_r3)
    res_pos = {keys[i]: np.array([math.cos(a), math.sin(a)]) * outline(a, m3)
               for i, a in zip(order, angles)}
    for key in keys:
        for p in residues[key][1]:
            pos[id(p)] = res_pos[key]

    # crop to what is drawn; the figure takes the content's aspect ratio
    extent = np.vstack([pts - 0.6, pts + 0.6]
                       + [[p - (1.4, 0.6), p + (1.4, 0.6)] for p in res_pos.values()]
                       + [[pos[id(w)] - 0.6, pos[id(w)] + 0.6] for w in net['shell1'] + shell2])
    lo, hi = extent.min(axis=0) - 0.4, extent.max(axis=0) + 0.4
    if net['shell1']:
        hi[1] += 1.6                               # band for the colour bar
    width, height = hi - lo
    font = min(1.0, 2 * (_R_RESIDUES + 1.7) / max(width, height))
    figsize = (figsize[0], max(6.0, figsize[0] * height / width + 1.6))

    # ---- water colours ------------------------------------------------------
    waters = shell1 + shell2
    if shade_by == 'gist':
        site_coords = np.array([s['coord'] for s in gist_sites], dtype=float) if gist_sites else np.zeros((0, 3))
        values = []
        for w in waters:
            if len(site_coords):
                ds = np.linalg.norm(site_coords - w.coord[None, :], axis=1)
                k = int(np.argmin(ds))
                values.append(float(gist_sites[k]['dG']) if ds[k] <= _GIST_MATCH_CUTOFF else 0.0)
            else:
                values.append(0.0)
        vmax = max([2.5] + [abs(v) for v in values] + [abs(dw['dG']) for dw in displaced_waters])
        cmap = _GIST_CMAP
        label = 'GIST ΔG (kcal/mol): happy (−) vs. unhappy (+)'
        norm = TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)
    elif shade_by == 'burial':
        heavy = [a for a in mapper.protein_atoms if _element(a) != 'H']
        protein_ns = NeighborSearch(heavy) if heavy else None
        values = [len(protein_ns.search(w.coord, _BURIAL_RADIUS)) if protein_ns else 0
                  for w in waters]
        cmap, label = plt.get_cmap('Blues'), f'Protein atoms within {_BURIAL_RADIUS:.0f} Å'
        norm = plt.Normalize(0, max([60] + values))
    else:
        values = [float(w.get_bfactor()) for w in waters]
        cmap, label = plt.get_cmap('Oranges'), 'B-factor column'
        lo_b = min(values, default=0.0)
        hi_b = max(values, default=1.0)
        if hi_b <= lo_b:
            hi_b = lo_b + 1.0
        norm = plt.Normalize(lo_b, hi_b)
    value_of = {id(w): v for w, v in zip(waters, values)}

    # ---- draw ----------------------------------------------------------------
    fig, ax = plt.subplots(figsize=figsize, facecolor=c['paper'])
    ax.set_facecolor(c['paper'])
    ax.set_aspect('equal')
    ax.axis('off')

    # Draw dashed amber displaced apo-water ghosts directly underneath the ligand
    # + subtle indigo desolvation-cost halos on buried ligand polar atoms
    if use_gist:
        heavy_prot = [a for a in mapper.protein_atoms if _element(a) != 'H']
        ns_p = NeighborSearch(heavy_prot) if heavy_prot else None
        for idx_a, la in enumerate(drawing['heavy']):
            if _element(la) in ('N', 'O') and ns_p and len(ns_p.search(la.coord, 4.5)) >= 10:
                ax.add_patch(Circle(pts[idx_a], 0.42, fc='#6366F1', alpha=0.14,
                                    ec='#4F46E5', lw=0.9 * font, zorder=0.6))

    for dw in displaced_waters:
        gxy = dw['xy']
        dg_v = dw['dG']
        ghost_ec = '#E64B35' if dg_v > 0.5 else ('#D97706' if dg_v >= -0.3 else '#00A087')
        ghost_fc = '#FEF3C7' if dg_v >= -0.3 else '#E0F2FE'
        ax.add_patch(Circle(gxy, 0.54, fc=ghost_fc, ec=ghost_ec,
                            lw=1.6 * font, ls=(0, (3, 2)), alpha=0.68, zorder=0.8))

    draw_ligand(ax, drawing, c, font)

    # Crisp pill labels for displaced apo-waters placed cleanly above bonds so text never clips
    for dw in displaced_waters:
        gxy = dw['xy']
        dg_v = dw['dG']
        ghost_ec = '#B91C1C' if dg_v > 0.5 else ('#B45309' if dg_v >= -0.3 else '#00796B')
        ax.text(gxy[0], gxy[1] + 0.60, f"{dw['id']} ({dg_v:+.1f})", ha='center', va='bottom',
                fontsize=6.6 * font, fontweight='bold', color=ghost_ec,
                bbox=dict(boxstyle='round,pad=0.14', fc=c['paper'], ec=ghost_ec, lw=0.7 * font, alpha=0.92),
                zorder=6.5)

    bridge_colour = type_colour(c, 'water_bridges')
    lig_ids = {id(a) for a in drawing['heavy']}
    node_r = 0.42
    for a, b, d, kind in net['edges']:
        p = pts[drawing['index_of'](a)] if kind == 'ligand' else pos[id(a)]
        q = pos[id(b)]
        if kind == 'protein':
            q = _box_edge(q, p)
        u = q - p
        length = np.linalg.norm(u)
        if length < 1e-6:
            continue
        u /= length
        start = p + u * (0.3 if kind == 'ligand' and id(a) in lig_ids else node_r)
        end = q - u * (0 if kind == 'protein' else node_r)
        bold = frozenset((id(a), id(b))) in net['bridge_pairs']
        ax.plot(*zip(start, end), color=bridge_colour if bold else c['muted'],
                lw=(2.6 if bold else 1.1) * font, ls='-' if bold else (0, (3, 2)),
                alpha=1.0 if bold else 0.8, zorder=2)
        if show_distances and bold:
            mid = start + (end - start) * 0.5
            ax.text(*mid, f"{d:.1f}", ha='center', va='center', fontsize=8.5 * font,
                    color=bridge_colour if bold else c['muted'], zorder=4,
                    bbox=dict(boxstyle='round,pad=0.12', fc=c['paper'], ec='none', alpha=0.9))

    first = {id(w) for w in shell1}
    for w in waters:
        xy = pos[id(w)]
        val = value_of[id(w)]
        fill = cmap(norm(val))
        dark_fill = sum(fill[:3]) < 1.5
        if use_gist and val > 0.5:
            ax.add_patch(Circle(xy, node_r * 1.42, fc='#E64B35', alpha=0.14, ec='none', zorder=4.5))
        ax.add_patch(Circle(xy, node_r if id(w) in first else node_r * 0.82, fc=fill,
                            ec=c['ink'], lw=(1.8 if id(w) in first else 1.0) * font, zorder=5))
        if use_gist:
            ax.text(xy[0], xy[1] + 0.09, str(w.get_parent().id[1]), ha='center', va='center',
                    fontsize=6.8 * font, fontweight='bold', zorder=6,
                    color='white' if dark_fill else '#212529')
            ax.text(xy[0], xy[1] - 0.14, f"{val:+.1f}", ha='center', va='center',
                    fontsize=6.2 * font, fontweight='bold', zorder=6,
                    color='white' if dark_fill else '#212529')
        else:
            ax.text(*xy, str(w.get_parent().id[1]), ha='center', va='center',
                    fontsize=8 * font, fontweight='bold', zorder=6,
                    color='white' if dark_fill else '#212529')       # follows the fill, not the theme

    multi_chain = len({k[0] for k in keys}) > 1
    classes = []
    for key in keys:
        res = residues[key][0]
        cls, fill = residue_fill(c, res.resname.strip())
        if (cls, fill) not in classes:
            classes.append((cls, fill))
        residue_box(ax, res_pos[key], residue_label(res, multi_chain), fill, c['edge'], c,
                    size=(10.8 if multi_chain else 12) * font, lw=1.3 * font)

    if not waters and not displaced_waters:
        ax.text(0, lo[1] + 0.2, 'No waters within hydrogen-bond distance of the ligand',
                ha='center', fontsize=12, color=c['muted'])
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[1], hi[1])

    # ---- legend and colour bar ---------------------------------------------
    handles = [Line2D([0], [0], color=bridge_colour, lw=2.6, label='Water bridge (reported)'),
               Line2D([0], [0], color=c['muted'], lw=1.1, ls=(0, (3, 2)),
                      label='Other link within H-bond distance')]
    if displaced_waters:
        handles.append(Line2D([0], [0], marker='o', ls='', ms=12, mfc='#FEF3C7', mec='#D97706',
                              mew=1.8, label=f'Displaced apo-water ({len(displaced_waters)} sites, ΔG)'))
    handles += [Line2D([0], [0], marker='o', ls='', ms=12, mfc=cmap(0.25 if use_gist else 0.55), mec=c['ink'],
                       mew=1.8, label='Water, first shell')] if shell1 else []
    handles += [Line2D([0], [0], marker='o', ls='', ms=12, mfc=cmap(0.75 if use_gist else 0.55), mec=c['ink'],
                       mew=1.0, label='Water, second shell')] if shell2 else []
    handles += [Line2D([0], [0], marker='s', ls='', ms=13, mfc=fill, mec=c['edge'], label=cls)
                for cls, fill in classes]
    if waters or displaced_waters:
        cax = fig.add_axes([0.66 if use_gist else 0.74, 1 - 1.0 / figsize[1], 0.28 if use_gist else 0.2, 0.14 / figsize[1]])
        bar = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax,
                           orientation='horizontal')
        bar.set_label(label, fontsize=8.5 if use_gist else 9, color=c['title'])
        bar.ax.tick_params(labelsize=8, colors=c['title'])
        bar.outline.set_edgecolor(c['muted'])
    if use_gist:
        disp_sum = sum(dw['dG'] for dw in displaced_waters)
        note = (f"GIST / RustWater overlay: {len(displaced_waters)} displaced apo-waters "
                f"(ΣΔG = {disp_sum:+.1f} kcal/mol; positive = favorable displacement); "
                f"retained waters shaded by ΔG.")
    else:
        note = ('Numbers are water residue numbers; distances (Å) are shown on the '
                'bridges.') if waters else None
    return save(fig, ax, output_file, dpi, title or default_title(mapper, 'Hydration network'),
                handles, c, note=note)
