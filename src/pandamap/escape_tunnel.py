"""
Escape Tunnel & Bottleneck Channel Map (``--diagrams tunnel``,
``analyze_escape_tunnels``, ``draw_escape_tunnel``).

Zero extra dependencies (pure NumPy + Matplotlib + BioPython — no Java/CAVER):
* Builds a 3D protein surface-clearance grid around the binding pocket and runs
  a pure-Python/NumPy 3D widest-path (max-min bottleneck radius) Dijkstra search
  from ligand atoms to bulk solvent to locate the **Primary Solvent Egress (T1)**
  and an independent **Secondary Back-Pocket / Water Channel (T2)**.
* Renders a Nature 183 mm 3-panel kinetic & PROTAC linker clearance plate:
    a) Top-down pocket cavity silhouette with projected 3D egress tunnels and
       bottleneck diamonds.
    b) Straightened "Bottleneck River" radius profile ``±r(s)`` with top-rim wall
       polarity striping (polar vs. hydrophobic), PROTAC linker clearance line
       (``2.2 Å``), water probe radius (``1.4 Å``), and bottleneck caliper callout.
    c) Ranked primary tunnel gatekeeper residues controlling drug residence time.
"""
import heapq
import logging
import math
import os

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Patch

from .diagram import _element
from .figure_parts import apply_nature_typography, colours, residue_label
from .ligand2d import find_bonds
from .pocket_section import _PROBE, _fast_edt_2d, _pca_frame
from .validation import radius_of

logger = logging.getLogger("pandamap")

_NPG_TEAL = '#00A087'
_NPG_RED = '#E64B35'
_NPG_BLUE = '#3C5488'
_NPG_VIOLET = '#6D599E'
_POLAR_RES = frozenset({'ARG', 'LYS', 'ASP', 'GLU', 'ASN', 'GLN', 'SER', 'THR', 'HIS', 'TYR', 'CYS'})


def _is_dark_theme(theme):
    c = colours(theme)
    paper = to_rgb(c.get('paper', '#ffffff'))
    return (0.299 * paper[0] + 0.587 * paper[1] + 0.114 * paper[2]) < 0.45


def _find_widest_tunnel(clr_grid, start_ijk, exit_mask, forbidden=None):
    """3D widest-path Dijkstra maximizing the minimum clearance radius to bulk solvent."""
    nx, ny, nz = clr_grid.shape
    best_r = np.full((nx, ny, nz), -1.0, dtype=np.float32)
    parent = {}
    pq = []
    for i, j, k in start_ijk:
        if forbidden is not None and forbidden[i, j, k]:
            continue
        r0 = float(clr_grid[i, j, k])
        if r0 > best_r[i, j, k]:
            best_r[i, j, k] = r0
            heapq.heappush(pq, (-r0, i, j, k))
    nbrs = (
        (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1),
        (1, 1, 0), (1, -1, 0), (-1, 1, 0), (-1, -1, 0),
        (1, 0, 1), (1, 0, -1), (-1, 0, 1), (-1, 0, -1),
        (0, 1, 1), (0, 1, -1), (0, -1, 1), (0, -1, -1),
    )
    goal = None
    while pq:
        neg_r, i, j, k = heapq.heappop(pq)
        cur_r = -neg_r
        if cur_r < best_r[i, j, k] - 1e-5:
            continue
        if exit_mask[i, j, k]:
            goal = (i, j, k)
            break
        for di, dj, dk in nbrs:
            ni, nj, nk = i + di, j + dj, k + dk
            if 0 <= ni < nx and 0 <= nj < ny and 0 <= nk < nz:
                if forbidden is not None and forbidden[ni, nj, nk]:
                    continue
                nr = min(cur_r, float(clr_grid[ni, nj, nk]))
                if nr > best_r[ni, nj, nk] + 1e-4 and nr > 0.35:
                    best_r[ni, nj, nk] = nr
                    parent[(ni, nj, nk)] = (i, j, k)
                    heapq.heappush(pq, (-nr, ni, nj, nk))
    if goal is None:
        return []
    path = [goal]
    cur = goal
    while cur in parent:
        cur = parent[cur]
        path.append(cur)
    path.reverse()
    return path


def analyze_escape_tunnels(mapper, grid_step=0.90, pad=12.5):
    """
    Locate the primary solvent egress tunnel (``T1``) and secondary independent
    channel (``T2``) from the bound ligand to bulk solvent using a pure-NumPy
    3D widest-path clearance search.
    """
    lig_atoms = [a for a in mapper.ligand_atoms if _element(a) != 'H']
    if not lig_atoms:
        raise ValueError("No ligand heavy atoms found for escape-tunnel analysis.")
    lig_3d = np.array([a.coord for a in lig_atoms], dtype=float)
    bonds = find_bonds(lig_atoms)

    prot_atoms = []
    chains_seen = set()
    for chain in mapper.structure[0]:
        for res in chain:
            if res == mapper.ligand_residue:
                continue
            rn = res.resname.strip().upper()
            if rn in ('HOH', 'WAT', 'TIP3', 'SOL'):
                continue
            chains_seen.add(chain.id)
            for a in res:
                if _element(a) != 'H':
                    prot_atoms.append(a)
    multi_chain = len(chains_seen) > 1
    prot_3d = np.array([a.coord for a in prot_atoms], dtype=float) if prot_atoms else np.zeros((0, 3))
    prot_radii = np.array([radius_of(a) for a in prot_atoms], dtype=float) if prot_atoms else np.zeros((0,))
    origin, R = _pca_frame(lig_3d, prot_3d if len(prot_3d) else lig_3d)
    lig_local = (lig_3d - origin) @ R.T
    prot_local = (prot_3d - origin) @ R.T if len(prot_3d) else np.zeros((0, 3))

    xmin, xmax = float(lig_local[:, 0].min() - pad), float(lig_local[:, 0].max() + pad)
    ymin, ymax = float(lig_local[:, 1].min() - pad), float(lig_local[:, 1].max() + pad)
    zmin, zmax = float(lig_local[:, 2].min() - 10.0), float(lig_local[:, 2].max() + 10.0)
    xs = np.arange(xmin, xmax, grid_step, dtype=np.float32)
    ys = np.arange(ymin, ymax, grid_step, dtype=np.float32)
    zs = np.arange(zmin, zmax, grid_step, dtype=np.float32)
    nx, ny, nz = len(xs), len(ys), len(zs)

    if len(prot_local):
        in_box = (
            (prot_local[:, 0] >= xmin - 6) & (prot_local[:, 0] <= xmax + 6)
            & (prot_local[:, 1] >= ymin - 6) & (prot_local[:, 1] <= ymax + 6)
            & (prot_local[:, 2] >= zmin - 6) & (prot_local[:, 2] <= zmax + 6)
        )
        p_xyz = prot_local[in_box].astype(np.float32)
        p_rad = prot_radii[in_box].astype(np.float32)
        p_idx_map = np.where(in_box)[0]
    else:
        p_xyz, p_rad, p_idx_map = np.zeros((0, 3), dtype=np.float32), np.zeros((0,), dtype=np.float32), np.zeros((0,), dtype=int)

    clr = np.full((nx, ny, nz), 9.0, dtype=np.float32)
    GX2, GY2 = np.meshgrid(xs, ys, indexing='ij')
    for k, z0 in enumerate(zs):
        if len(p_xyz) == 0:
            continue
        dz = np.abs(p_xyz[:, 2] - z0)
        sel = np.where(dz < 8.5)[0]
        if len(sel) == 0:
            continue
        best_d = np.full((nx, ny), 9.0, dtype=np.float32)
        for s in sel:
            dx = GX2 - p_xyz[s, 0]
            dy = GY2 - p_xyz[s, 1]
            d_surf = np.sqrt(dx * dx + dy * dy + (z0 - p_xyz[s, 2]) ** 2) - p_rad[s]
            upd = d_surf < best_d
            best_d[upd] = d_surf[upd]
        clr[:, :, k] = best_d

    start_ijk = []
    for p in lig_local:
        i = int(np.clip(round((p[0] - xmin) / grid_step), 1, nx - 2))
        j = int(np.clip(round((p[1] - ymin) / grid_step), 1, ny - 2))
        k = int(np.clip(round((p[2] - zmin) / grid_step), 1, nz - 2))
        start_ijk.append((i, j, k))
    start_ijk = list(dict.fromkeys(start_ijk))

    G3X, G3Y, G3Z = np.meshgrid(xs, ys, zs, indexing='ij')
    dist_center = np.sqrt(G3X ** 2 + G3Y ** 2 + G3Z ** 2)
    boundary = (
        (G3X <= xmin + grid_step * 1.5) | (G3X >= xmax - grid_step * 1.5)
        | (G3Y <= ymin + grid_step * 1.5) | (G3Y >= ymax - grid_step * 1.5)
        | (G3Z <= zmin + grid_step * 1.5) | (G3Z >= zmax - grid_step * 1.5)
    )
    exit_mask = ((clr >= 4.2) & (dist_center >= 8.5)) | (boundary & (clr >= 2.0))
    if not np.any(exit_mask):
        exit_mask = boundary

    path1 = _find_widest_tunnel(clr, start_ijk, exit_mask)
    forb = np.zeros_like(exit_mask)
    if len(path1) > 4:
        for pi, pj, pk in path1[max(2, len(path1) // 4):]:
            x0, y0, z0 = xs[pi], ys[pj], zs[pk]
            forb |= ((G3X - x0) ** 2 + (G3Y - y0) ** 2 + (G3Z - z0) ** 2) <= 4.8 ** 2
    path2 = _find_widest_tunnel(clr, start_ijk, exit_mask, forbidden=forb)

    def summarize(path):
        if len(path) < 2:
            return None
        pts = np.array([[xs[i], ys[j], zs[k]] for i, j, k in path], dtype=float)
        if len(pts) >= 5:
            sm = pts.copy()
            sm[1:-1] = 0.25 * pts[:-2] + 0.50 * pts[1:-1] + 0.25 * pts[2:]
            pts = sm
        rads = np.array([max(0.35, float(clr[i, j, k])) for i, j, k in path], dtype=float)
        segs = np.linalg.norm(np.diff(pts, axis=0), axis=1)
        s_arc = np.concatenate([[0.0], np.cumsum(segs)])
        lining, polar_frac = [], []
        for idx_pt in range(len(path)):
            res_set = {}
            if len(p_xyz):
                d_all = np.linalg.norm(p_xyz - pts[idx_pt], axis=1) - p_rad
                close_s = np.where(d_all <= rads[idx_pt] + 1.8)[0]
                for s in close_s:
                    res = prot_atoms[p_idx_map[s]].get_parent()
                    rn = res.resname.strip().upper()
                    lbl = residue_label(res, multi_chain)
                    if lbl not in res_set or d_all[s] < res_set[lbl][0]:
                        res_set[lbl] = (float(d_all[s]), rn in _POLAR_RES)
            lining.append(res_set)
            polar_frac.append(
                (sum(1 for _, isp in res_set.values() if isp) / len(res_set)) if res_set else 0.5
            )
        bn_idx = int(np.argmin(rads[1:-1]) + 1) if len(rads) > 2 else int(np.argmin(rads))
        return {
            'pts': pts, 'rads': rads, 's': s_arc, 'lining': lining,
            'polar': np.array(polar_frac), 'bn_idx': bn_idx,
            'bottleneck_radius': float(rads[bn_idx]), 'length': float(s_arc[-1]),
        }

    t1 = summarize(path1)
    t2 = summarize(path2)
    # Fallback synthetic straight egress if structure had no enclosing protein
    if t1 is None:
        pts = np.linspace(np.zeros(3), np.array([10.0, 0.0, 0.0]), 10)
        t1 = {
            'pts': pts, 'rads': np.full(10, 4.0), 's': np.linspace(0.0, 10.0, 10),
            'lining': [{} for _ in range(10)], 'polar': np.full(10, 0.5),
            'bn_idx': 5, 'bottleneck_radius': 4.0, 'length': 10.0,
        }

    return {
        'primary': t1,
        'secondary': t2,
        '_lig_atoms': lig_atoms,
        '_lig_local': lig_local,
        '_bonds': bonds,
        '_p_xyz': p_xyz,
        '_p_rad': p_rad,
    }


def draw_escape_tunnel(mapper, output_file='escape_tunnel.png', dpi=300,
                       title=None, theme=None):
    """
    Draw PandaMap's **Escape Tunnel & Bottleneck Channel Map** (``--diagrams tunnel``).
    """
    apply_nature_typography()
    dark = _is_dark_theme(theme)
    c_theme = colours(theme)
    bg = c_theme.get('paper', '#0E1218' if dark else '#FFFFFF')
    ink = c_theme.get('ink', '#E8EEF5' if dark else '#1A202C')
    sub_ink = '#9AA6B8' if dark else '#526071'
    grid_col = '#242C38' if dark else '#E5EAF0'
    bond_col = '#F1F5F9' if dark else '#1E2430'
    badge_bg = '#1A202C' if dark else '#FFFFFF'
    polar_col = '#60A5FA' if dark else '#2563EB'
    hyd_col = '#F59E0B' if dark else '#D97706'

    D = analyze_escape_tunnels(mapper)
    T1 = D['primary']
    T2 = D['secondary']
    lig_local = D['_lig_local']
    lig_atoms = D['_lig_atoms']
    bonds = D['_bonds']
    p_xyz = D['_p_xyz']
    p_rad = D['_p_rad']

    all_x = [lig_local[:, 0].min() - 6.0, lig_local[:, 0].max() + 6.0, T1['pts'][:, 0].min() - 2.0, T1['pts'][:, 0].max() + 2.0]
    all_y = [lig_local[:, 1].min() - 5.5, lig_local[:, 1].max() + 5.5, T1['pts'][:, 1].min() - 2.0, T1['pts'][:, 1].max() + 2.0]
    if T2 is not None:
        all_x += [T2['pts'][:, 0].min() - 2.0, T2['pts'][:, 0].max() + 2.0]
        all_y += [T2['pts'][:, 1].min() - 2.0, T2['pts'][:, 1].max() + 2.0]
    xlim2 = (float(min(all_x)), float(max(all_x)))
    ylim2 = (float(min(all_y)), float(max(all_y)))

    gw = 220
    gh = max(80, int(round(gw * (ylim2[1] - ylim2[0]) / max(1e-5, xlim2[1] - xlim2[0]))))
    cx2 = np.linspace(xlim2[0], xlim2[1], gw, dtype=np.float32)
    cy2 = np.linspace(ylim2[0], ylim2[1], gh, dtype=np.float32)
    sas2 = np.zeros((gh, gw), dtype=bool)
    cpx = (xlim2[1] - xlim2[0]) / max(1, gw - 1)
    for i in range(len(p_xyz)):
        rs = float(p_rad[i]) + _PROBE
        dz = abs(float(p_xyz[i, 2]))
        if dz < rs:
            rad = math.sqrt(max(0.0, rs * rs - dz * dz))
            xi, yi = float(p_xyz[i, 0]), float(p_xyz[i, 1])
            ix0 = max(0, int(math.floor((xi - rad - xlim2[0]) / cpx)))
            ix1 = min(gw, int(math.ceil((xi + rad - xlim2[0]) / cpx)) + 1)
            iy0 = max(0, int(math.floor((yi - rad - ylim2[0]) / cpx)))
            iy1 = min(gh, int(math.ceil((yi + rad - ylim2[0]) / cpx)) + 1)
            if ix1 > ix0 and iy1 > iy0:
                dx = cx2[ix0:ix1][None, :] - xi
                dy = cy2[iy0:iy1][:, None] - yi
                sas2[iy0:iy1, ix0:ix1] |= (dx * dx + dy * dy) <= rad * rad
    prot_mask2 = (_fast_edt_2d(~sas2) * cpx) >= _PROBE

    fig = plt.figure(figsize=(11.2, 7.2), facecolor=bg)
    gs = fig.add_gridspec(
        2, 2, width_ratios=[1.15, 1.35], height_ratios=[1.18, 1.0],
        left=0.055, right=0.965, top=0.855, bottom=0.105, wspace=0.22, hspace=0.36,
    )
    ax_map = fig.add_subplot(gs[:, 0])
    ax_riv = fig.add_subplot(gs[0, 1])
    ax_res = fig.add_subplot(gs[1, 1])
    for a in (ax_map, ax_riv, ax_res):
        a.set_facecolor(bg)

    sil = np.ones((gh, gw, 3), dtype=np.float32)
    sil[~prot_mask2] = [0.09, 0.12, 0.16] if dark else [0.97, 0.985, 0.992]
    sil[prot_mask2] = [0.18, 0.23, 0.29] if dark else [0.87, 0.90, 0.93]
    edge2 = prot_mask2 & (_fast_edt_2d(~prot_mask2) <= 1.6)
    sil[edge2] = [0.35, 0.65, 0.80] if dark else [0.22, 0.41, 0.52]
    ax_map.imshow(sil, origin='lower', extent=[xlim2[0], xlim2[1], ylim2[0], ylim2[1]],
                  interpolation='bilinear', zorder=1)

    for T, col, name, ls in ((T1, _NPG_TEAL, 'T1 Primary Egress', '-'),
                             (T2, '#A78BFA' if dark else _NPG_VIOLET, 'T2 Back Channel', '--')):
        if T is None:
            continue
        pts, rads = T['pts'], T['rads']
        for k in range(len(pts)):
            ax_map.add_patch(Circle((pts[k, 0], pts[k, 1]), min(rads[k], 3.4),
                                    facecolor=col, edgecolor='none', alpha=0.18, zorder=4))
        ax_map.plot(pts[:, 0], pts[:, 1], color=col, lw=2.4, ls=ls, zorder=8)
        if len(pts) >= 2:
            ax_map.annotate(
                '', xy=(pts[-1, 0], pts[-1, 1]), xytext=(pts[-2, 0], pts[-2, 1]),
                arrowprops=dict(arrowstyle='-|>,head_width=0.35,head_length=0.55', color=col, lw=2.0),
                zorder=9,
            )
            ly_off = 1.0 if pts[-1, 1] >= 0 else -1.0
            tx_c = float(np.clip(pts[-1, 0], xlim2[0] + 3.2, xlim2[1] - 3.2))
            ty_c = float(np.clip(pts[-1, 1] + ly_off, ylim2[0] + 1.4, ylim2[1] - 1.4))
            ax_map.text(tx_c, ty_c, f"{name}\nR_min = {T['bottleneck_radius']:.2f} Å",
                        fontsize=6.1, fontweight='bold', color=col, ha='center', va='center', zorder=20,
                        bbox=dict(boxstyle='round,pad=0.20', facecolor=badge_bg, edgecolor=col, lw=0.85, alpha=0.94))
        bi = T['bn_idx']
        ax_map.scatter([pts[bi, 0]], [pts[bi, 1]], s=65, marker='D', color=badge_bg,
                       edgecolors=_NPG_RED if T is T1 else col, lw=1.6, zorder=19)

    cpk = {'N': '#2563EB', 'O': '#DC2626', 'S': '#D97706', 'F': '#059669',
           'CL': '#059669', 'BR': '#991B1B', 'P': '#EA580C', 'C': bond_col}
    for i, j in bonds:
        ax_map.plot([lig_local[i, 0], lig_local[j, 0]], [lig_local[i, 1], lig_local[j, 1]],
                    color=bg, lw=4.0, solid_capstyle='round', zorder=11)
        ax_map.plot([lig_local[i, 0], lig_local[j, 0]], [lig_local[i, 1], lig_local[j, 1]],
                    color=bond_col, lw=2.0, solid_capstyle='round', zorder=12)
    for i, a in enumerate(lig_atoms):
        el = _element(a)
        if el != 'C':
            ax_map.scatter([lig_local[i, 0]], [lig_local[i, 1]], s=62, color=cpk.get(el, '#64748B'),
                           edgecolors=bg, lw=0.9, zorder=13)
            ax_map.text(lig_local[i, 0], lig_local[i, 1], el, fontsize=5.0, fontweight='bold',
                        color='#FFFFFF', ha='center', va='center', zorder=14)

    ax_map.set_xlim(*xlim2)
    ax_map.set_ylim(*ylim2)
    ax_map.set_aspect('equal', adjustable='box')
    ax_map.set_xlabel('Pocket X (Å)', fontsize=7.0, color=ink)
    ax_map.set_ylabel('Pocket Y (Å)', fontsize=7.0, color=ink)
    ax_map.tick_params(labelsize=6.3, colors=sub_ink)
    for sp in ax_map.spines.values():
        sp.set_color(grid_col)
    ax_map.text(0.0, 1.02, 'a', transform=ax_map.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax_map.text(0.045, 1.02, 'Projected 3D egress channels & bottlenecks',
                transform=ax_map.transAxes, fontsize=7.9, fontweight='bold', color=ink, va='bottom')

    # Panel b: Straightened Bottleneck River
    s1, r1 = T1['s'], T1['rads']
    t2_col = '#A78BFA' if dark else _NPG_VIOLET
    ax_riv.fill_between(s1, -r1, r1, color=_NPG_TEAL, alpha=0.20, zorder=2)
    ax_riv.plot(s1, r1, color=_NPG_TEAL, lw=2.0, zorder=4, label='T1 Primary egress')
    ax_riv.plot(s1, -r1, color=_NPG_TEAL, lw=2.0, zorder=4)
    if T2 is not None:
        ax_riv.plot(T2['s'], T2['rads'], color=t2_col, lw=1.35, ls='--', alpha=0.85, zorder=3, label='T2 Back channel')
        ax_riv.plot(T2['s'], -T2['rads'], color=t2_col, lw=1.35, ls='--', alpha=0.85, zorder=3)

    for k in range(len(s1) - 1):
        pcol = polar_col if T1['polar'][k] >= 0.45 else hyd_col
        ax_riv.plot([s1[k], s1[k + 1]], [r1[k] + 0.25, r1[k + 1] + 0.25],
                    color=pcol, lw=3.2, solid_capstyle='butt', alpha=0.84, zorder=5)

    ax_riv.axhline(2.2, color='#60A5FA' if dark else _NPG_BLUE, lw=0.85, ls=':', alpha=0.75)
    ax_riv.axhline(-2.2, color='#60A5FA' if dark else _NPG_BLUE, lw=0.85, ls=':', alpha=0.75)
    ax_riv.axhline(1.4, color=_NPG_RED, lw=0.8, ls='--', alpha=0.65)
    ax_riv.axhline(-1.4, color=_NPG_RED, lw=0.8, ls='--', alpha=0.65)
    s_max = max(float(s1[-1]), float(T2['s'][-1]) if T2 is not None else 0.0, 1.0)
    ax_riv.text(s_max * 0.99, 2.32, 'PROTAC linker (2.2 Å)', fontsize=5.8,
                color='#60A5FA' if dark else _NPG_BLUE, ha='right', fontweight='bold')
    ax_riv.text(s_max * 0.99, 1.48, 'Water probe (1.4 Å)', fontsize=5.7, color=_NPG_RED, ha='right')

    bi = T1['bn_idx']
    bn_s, bn_r = float(s1[bi]), float(r1[bi])
    bn_res_top = sorted(T1['lining'][bi].items(), key=lambda kv: kv[1][0])[:2]
    bn_names = ' / '.join(k for k, _ in bn_res_top) if bn_res_top else 'pocket rim'
    ax_riv.annotate('', xy=(bn_s, bn_r), xytext=(bn_s, -bn_r),
                    arrowprops=dict(arrowstyle='<->', color=_NPG_RED, lw=1.5), zorder=9)
    ax_riv.text(min(bn_s + 0.55, s_max * 0.62), -bn_r - 1.2,
                f"Bottleneck: R_min = {bn_r:.2f} Å\n({bn_names})",
                fontsize=6.2, fontweight='bold', color=_NPG_RED, va='top',
                bbox=dict(boxstyle='round,pad=0.20', facecolor=badge_bg, edgecolor=_NPG_RED, lw=0.8, alpha=0.95))

    rmax_y = max(4.8, float(np.max(r1)) + 1.1)
    ax_riv.set_xlim(0, s_max * 1.03)
    ax_riv.set_ylim(-rmax_y, rmax_y)
    ax_riv.set_xlabel('Distance along tunnel centerline s: Ligand (0 Å) → Bulk Solvent (Å)', fontsize=6.9, color=ink)
    ax_riv.set_ylabel('Channel radius ±r(s) (Å)', fontsize=6.9, color=ink)
    ax_riv.tick_params(labelsize=6.2, colors=sub_ink)
    ax_riv.grid(color=grid_col, lw=0.5)
    ax_riv.set_axisbelow(True)
    for sp in ('top', 'right'):
        ax_riv.spines[sp].set_visible(False)
    ax_riv.spines['left'].set_color(grid_col)
    ax_riv.spines['bottom'].set_color(grid_col)
    ax_riv.legend(loc='upper left', frameon=False, fontsize=6.2, labelcolor=ink)
    ax_riv.text(-0.12, 1.05, 'b', transform=ax_riv.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax_riv.text(-0.04, 1.05, 'Straightened bottleneck river profile & wall polarity strip',
                transform=ax_riv.transAxes, fontsize=7.9, fontweight='bold', color=ink, va='bottom')

    # Panel c: Gatekeeper lining residues
    gate = {}
    for step_map in T1['lining']:
        for lbl, (dmin, is_p) in step_map.items():
            if lbl not in gate or dmin < gate[lbl][0]:
                gate[lbl] = (dmin, is_p)
    top_g = sorted(gate.items(), key=lambda kv: kv[1][0])[:10]
    if top_g:
        yi = np.arange(len(top_g))
        g_vals = [v[0] for _, v in top_g]
        g_cols = [polar_col if v[1] else hyd_col for _, v in top_g]
        ax_res.barh(yi, g_vals, height=0.62, color=g_cols, alpha=0.86)
        ax_res.axvline(2.2, color='#60A5FA' if dark else _NPG_BLUE, lw=0.9, ls=':', alpha=0.75)
        ax_res.set_yticks(yi)
        ax_res.set_yticklabels([k for k, _ in top_g], fontsize=6.5, color=ink)
        ax_res.invert_yaxis()
    else:
        ax_res.text(0.5, 0.5, 'Open surface binding site (no enclosing tunnel residues)',
                    ha='center', va='center', fontsize=7.5, color=sub_ink, transform=ax_res.transAxes)
    ax_res.set_xlabel('Minimum clearance to T1 egress centerline (Å)', fontsize=6.9, color=ink)
    ax_res.tick_params(axis='x', labelsize=6.2, colors=sub_ink)
    ax_res.grid(axis='x', color=grid_col, lw=0.5)
    ax_res.set_axisbelow(True)
    for sp in ('top', 'right'):
        ax_res.spines[sp].set_visible(False)
    ax_res.spines['left'].set_color(grid_col)
    ax_res.spines['bottom'].set_color(grid_col)
    ax_res.text(-0.12, 1.06, 'c', transform=ax_res.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax_res.text(-0.04, 1.06, 'Primary tunnel gatekeeper residues (blue = polar · amber = hydrophobic)',
                transform=ax_res.transAxes, fontsize=7.9, fontweight='bold', color=ink, va='bottom')

    stem = os.path.splitext(os.path.basename(str(mapper.structure_file)))[0].upper()
    lig_rn = mapper.ligand_residue.resname.strip()
    t2_txt = f"  ·  T2 back channel R_min = {T2['bottleneck_radius']:.2f} Å ({T2['length']:.1f} Å)" if T2 else ""
    fig.text(0.055, 0.960, title or f"Escape tunnel & bottleneck channel map: {stem} · {lig_rn}",
             fontsize=12.4, fontweight='bold', color=ink, va='top')
    fig.text(0.055, 0.927,
             f"T1 primary egress R_min = {T1['bottleneck_radius']:.2f} Å (length {T1['length']:.1f} Å){t2_txt}  ·  "
             f"3D widest-path EDT (pure NumPy · zero Java/CAVER deps)",
             fontsize=7.7, color=sub_ink, va='top')

    handles = [
        Patch(facecolor=_NPG_TEAL, alpha=0.80, label='T1 Primary solvent egress'),
        Patch(facecolor=t2_col, alpha=0.80, label='T2 Secondary back channel'),
        Line2D([0], [0], color=polar_col, lw=3.0, label='Polar wall segment'),
        Line2D([0], [0], color=hyd_col, lw=3.0, label='Hydrophobic wall segment'),
    ]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.50, 0.008),
               ncol=4, frameon=False, fontsize=6.5, labelcolor=ink)

    out_dir = os.path.dirname(os.path.abspath(output_file))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    fig.savefig(output_file, dpi=dpi, facecolor=bg)
    plt.close(fig)
    logger.info("Escape tunnel map saved to: %s", output_file)
    return output_file
