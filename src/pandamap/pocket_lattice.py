"""
Nature-Style Pocket-Grid Cavity Lattice & Force-Field Attribution
(``draw_pocket_lattice``).

A flat-vector computational-geometry visualization inspired by classic
LIGSITE / Cartesian pocket-lattice schematics and formatted strictly to
Nature Portfolio publication standards (183 mm double-column width,
Arial/Helvetica 5–8 pt typography, NPG categorical palette, flat shapes,
zero decorative gradients or drop shadows):

* **a — Solvent-excluded cavity grid (1 Å Cartesian slice)**: Three flat
  monochrome zones (white bulk solvent, medium-gray 1.4 Å SAS shell, deep
  charcoal vdW protein interior) over a 1 Å fine / 5 Å coarse spatial-hash
  Cartesian grid with the active ligand search box highlighted.
* **b — Connected PSP pocket lattice**: Exact 3D Protein–Solvent–Protein
  (LIGSITE-style) cavity lattice graph (``•—•—•``) on the 1 Å grid, cleanly
  separating ligand-occupied nodes (charcoal), unoccupied exploitable
  sub-pocket void nodes (NPG Teal ``#00A087``), and crystallographic water
  nodes (NPG Blue ``#4DBBD5``).
* **c — Zoomed pocket grid & atomic energy projection**: Active pocket box
  zoomed onto the 1 Å Cartesian lattice showing the skeletal ligand in crisp
  charcoal, AtomDockExplain per-atom force-field attribution markers
  (NPG Teal stabilizing vs. NPG Red repulsive clash), and sparse dashed
  vectors to primary anchoring residues.
* **d — Force-field energy & cavity occupancy breakdown**: Nature-grade
  diverging stacked residue energy bars (``kcal/mol``, NPG palette) plus
  exact pocket lattice occupancy and volume metrics.
"""
import logging
import math
import os
from collections import deque

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Patch, Rectangle

from .diagram import INTERACTION_STYLE, _PRIORITY, _element
from .energy_attribution import NATURE_RC, _TERM_COLORS_DARK, _TERM_COLORS_LIGHT, attribute_energies
from .figure_parts import colours, default_title, residue_label
from .ligand2d import find_bonds, smallest_ring
from .pocket_section import _PROBE, _fast_edt_2d, _pca_frame
from .validation import radius_of

logger = logging.getLogger("pandamap")

# Approved NPG flat colors (Nature_Figure_SKILL.md §2)
NPG_BLUE = '#4DBBD5'
NPG_RED = '#E64B35'
NPG_TEAL = '#00A087'
NPG_NAVY = '#3C5488'
NPG_ORANGE = '#F39B7F'
NPG_CHARCOAL = '#424242'


# ---------------------------------------------------------------------------
# Flat-Vector 3-Zone Protein Slice + Exact 3D PSP Pocket Lattice Graph
# ---------------------------------------------------------------------------

def _compute_lattice_slice(prot_pca, prot_radii, lig_pca, lig_radii, water_pca, xlim, ylim, h_res=320):
    """
    Compute:
      1. High-resolution flat 3-zone protein cross-section at z = 0:
           * 0 = bulk solvent (white)
           * 1 = SAS boundary shell (1.4 Å rolling-probe envelope, medium gray)
           * 2 = protein vdW interior core (deep charcoal)
      2. Integer 1 Å Cartesian PSP (Protein-Solvent-Protein) pocket lattice graph:
           * nodes classified as 'ligand', 'void', or 'water'
           * 4-connected lattice edges between adjacent pocket nodes
    """
    x0, x1 = xlim
    y0, y1 = ylim
    aspect = (y1 - y0) / max(1e-6, (x1 - x0))
    w_res = max(140, int(round(h_res / max(0.3, aspect))))
    xs = np.linspace(x0, x1, w_res, dtype=np.float32)
    ys = np.linspace(y0, y1, h_res, dtype=np.float32)
    px_s = float((x1 - x0) / (w_res - 1))

    px, py, pz = prot_pca[:, 0], prot_pca[:, 1], prot_pca[:, 2]
    pr = prot_radii
    margin = float(pr.max()) + _PROBE + 2.0
    in_b = (px >= x0 - margin) & (px <= x1 + margin) & (py >= y0 - margin) & (py <= y1 + margin)
    px_f, py_f, pz_f, pr_f = px[in_b], py[in_b], pz[in_b], pr[in_b]

    # High-res flat masks at z = 0 slice (with gentle ±1.8 Å slab inclusion for smooth organic silhouette)
    sas_mask = np.zeros((h_res, w_res), dtype=bool)
    vdw_mask = np.zeros((h_res, w_res), dtype=bool)
    for xi, yi, zi, ri in zip(px_f, py_f, pz_f, pr_f):
        r_s = float(ri) + _PROBE
        if abs(zi) < r_s:
            rad = math.sqrt(max(0.0, r_s * r_s - zi * zi))
            ix0 = max(0, int(math.floor((xi - rad - x0) / px_s)))
            ix1 = min(w_res, int(math.ceil((xi + rad - x0) / px_s)) + 1)
            iy0 = max(0, int(math.floor((yi - rad - y0) / px_s)))
            iy1 = min(h_res, int(math.ceil((yi + rad - y0) / px_s)) + 1)
            if ix1 > ix0 and iy1 > iy0:
                dx = xs[ix0:ix1][None, :] - xi
                dy = ys[iy0:iy1][:, None] - yi
                sas_mask[iy0:iy1, ix0:ix1] |= (dx * dx + dy * dy) <= rad * rad

        # Protein core slightly eroded inside SAS shell (exact Connolly core + rim band!)
        if abs(zi) < float(ri) + 0.35:
            r_v = float(ri) + 0.35
            rad = math.sqrt(max(0.0, r_v * r_v - zi * zi))
            ix0 = max(0, int(math.floor((xi - rad - x0) / px_s)))
            ix1 = min(w_res, int(math.ceil((xi + rad - x0) / px_s)) + 1)
            iy0 = max(0, int(math.floor((yi - rad - y0) / px_s)))
            iy1 = min(h_res, int(math.ceil((yi + rad - y0) / px_s)) + 1)
            if ix1 > ix0 and iy1 > iy0:
                dx = xs[ix0:ix1][None, :] - xi
                dy = ys[iy0:iy1][:, None] - yi
                vdw_mask[iy0:iy1, ix0:ix1] |= (dx * dx + dy * dy) <= rad * rad

    # Smooth SAS envelope -> erode inward by 1.05 Å for exact Connolly outer shell,
    # then erode another 1.15 Å for the clean uniform inner core band (exact Image-1A visual craft!)
    d_in = _fast_edt_2d(~sas_mask) * px_s
    outer_shell = d_in >= 0.95
    inner_core = d_in >= 2.20

    # --- 1 Å Integer Cartesian Grid for LIGSITE PSP Pocket Cavity Detection ---
    gx = np.arange(math.ceil(x0) + 0.5, math.floor(x1) - 0.1, 1.0, dtype=np.float32)
    gy = np.arange(math.ceil(y0) + 0.5, math.floor(y1) - 0.1, 1.0, dtype=np.float32)
    ngy, ngx = len(gy), len(gx)
    GX, GY = np.meshgrid(gx, gy)

    # Sample the EXACT drawn `outer_shell` contour at every 1 Å grid node so ZERO lattice nodes
    # ever overlap the gray/charcoal protein wall (100% geometric consistency between Panels a & b!)
    ix_map = np.clip(np.round((GX - x0) / px_s).astype(np.int32), 0, w_res - 1)
    iy_map = np.clip(np.round((GY - y0) / px_s).astype(np.int32), 0, h_res - 1)
    prot_slice_3d = outer_shell[iy_map, ix_map].copy()
    wall_back = np.zeros((ngy, ngx), dtype=bool)
    wall_front = np.zeros((ngy, ngx), dtype=bool)

    p_slab = (np.abs(pz_f) < 11.0)
    px_s3, py_s3, pz_s3, pr_s3 = px_f[p_slab], py_f[p_slab], pz_f[p_slab], pr_f[p_slab]

    for xi, yi, zi, ri in zip(px_s3, py_s3, pz_s3, pr_s3):
        if -10.5 <= zi <= -1.2:
            wall_back |= ((GX - xi) ** 2 + (GY - yi) ** 2) <= (float(ri) + 1.1) ** 2
        if 1.2 <= zi <= 10.5:
            wall_front |= ((GX - xi) ** 2 + (GY - yi) ** 2) <= (float(ri) + 1.1) ** 2

    # LIGSITE PSP scan along 4 planar directions (0°, 90°, 45°, 135°) + z-sandwich
    free = ~prot_slice_3d
    psp_count = np.zeros((ngy, ngx), dtype=np.int32)
    max_scan = 12

    for dy_s, dx_s in ((0, 1), (1, 0), (1, 1), (1, -1)):
        for iy in range(ngy):
            for ix in range(ngx):
                if not free[iy, ix]:
                    continue
                hit_pos = False
                for step in range(1, max_scan + 1):
                    ny_, nx_ = iy + dy_s * step, ix + dx_s * step
                    if not (0 <= ny_ < ngy and 0 <= nx_ < ngx):
                        break
                    if prot_slice_3d[ny_, nx_]:
                        hit_pos = True
                        break
                if not hit_pos:
                    continue
                hit_neg = False
                for step in range(1, max_scan + 1):
                    ny_, nx_ = iy - dy_s * step, ix - dx_s * step
                    if not (0 <= ny_ < ngy and 0 <= nx_ < ngx):
                        break
                    if prot_slice_3d[ny_, nx_]:
                        hit_neg = True
                        break
                if hit_neg:
                    psp_count[iy, ix] += 1

    # Add +1 PSP score if sandwiched along z (back wall AND front roof both present!)
    psp_count += (free & wall_back & wall_front).astype(np.int32)

    # Candidate pocket nodes: PSP >= 2 (true buried cleft) OR directly occupied by ligand
    lig_occ = np.zeros((ngy, ngx), dtype=bool)
    for lpt, lr in zip(lig_pca, lig_radii):
        if abs(lpt[2]) < lr + 1.8:
            lig_occ |= ((GX - lpt[0]) ** 2 + (GY - lpt[1]) ** 2) <= (float(lr) + 0.35) ** 2
    lig_occ &= free

    water_occ = np.zeros((ngy, ngx), dtype=bool)
    for wpt in water_pca:
        if abs(wpt[2]) < 3.0:
            water_occ |= ((GX - wpt[0]) ** 2 + (GY - wpt[1]) ** 2) <= 1.25 ** 2
    water_occ &= free & (~lig_occ)

    raw_pocket = free & ((psp_count >= 2) | lig_occ | water_occ)

    # Keep connected pocket components within 4.5 Å of the ligand (plus any major secondary pocket >= 4 nodes)
    visited = np.zeros((ngy, ngx), dtype=bool)
    pocket_mask = np.zeros((ngy, ngx), dtype=bool)
    lig_xy = lig_pca[:, :2]
    for iy in range(ngy):
        for ix in range(ngx):
            if not raw_pocket[iy, ix] or visited[iy, ix]:
                continue
            comp = []
            q = deque([(iy, ix)])
            visited[iy, ix] = True
            while q:
                cy_, cx_ = q.popleft()
                comp.append((cy_, cx_))
                for ddy, ddx in ((-1, 0), (1, 0), (0, -1), (0, 1)):
                    ny_, nx_ = cy_ + ddy, cx_ + ddx
                    if 0 <= ny_ < ngy and 0 <= nx_ < ngx and raw_pocket[ny_, nx_] and not visited[ny_, nx_]:
                        visited[ny_, nx_] = True
                        q.append((ny_, nx_))
            # Keep component if it touches the ligand or is a genuine >= 4-node secondary pocket
            comp_pts = np.array([[gx[c[1]], gy[c[0]]] for c in comp])
            min_d_lig = float(np.linalg.norm(comp_pts[:, None, :] - lig_xy[None, :, :], axis=2).min())
            if min_d_lig <= 3.5 or len(comp) >= 4:
                for cy_, cx_ in comp:
                    pocket_mask[cy_, cx_] = True

    # Build explicit node & 4-connected lattice edge lists
    nodes = []
    node_idx = {}
    for iy in range(ngy):
        for ix in range(ngx):
            if not pocket_mask[iy, ix]:
                continue
            kind = 'ligand' if lig_occ[iy, ix] else ('water' if water_occ[iy, ix] else 'void')
            node_idx[(iy, ix)] = len(nodes)
            nodes.append((float(gx[ix]), float(gy[iy]), kind))

    edges = []
    for (iy, ix), u in node_idx.items():
        for ddy, ddx in ((0, 1), (1, 0)):
            v = node_idx.get((iy + ddy, ix + ddx))
            if v is not None:
                edges.append((u, v))

    return {
        'xs': xs, 'ys': ys,
        'outer_shell': outer_shell,
        'inner_core': inner_core,
        'gx': gx, 'gy': gy,
        'nodes': nodes,
        'edges': edges,
        'n_ligand': sum(1 for _, _, k in nodes if k == 'ligand'),
        'n_void': sum(1 for _, _, k in nodes if k == 'void'),
        'n_water': sum(1 for _, _, k in nodes if k == 'water'),
    }


def _draw_flat_protein_grid(ax, lat, xlim, ylim, dark=False):
    """Draw the exact Image-1A / Image-2B flat-vector 3-zone protein + 1 Å / 5 Å Cartesian grid."""
    paper = '#12151A' if dark else '#FFFFFF'
    shell_col = '#525864' if dark else '#A9ADB3'
    core_col = '#252932' if dark else '#36393F'
    outline_col = '#D1D5DB' if dark else '#1E1E1E'
    fine_grid = '#232830' if dark else '#E2E4E7'
    coarse_grid = '#363D4A' if dark else '#BCBEC2'

    ax.set_facecolor(paper)
    xs, ys = lat['xs'], lat['ys']
    x0, x1 = xlim
    y0, y1 = ylim

    # Flat 3-zone raster (pure crisp monochrome, zero shading/gradients!)
    h, w = lat['outer_shell'].shape
    rgb = np.ones((h, w, 3), dtype=np.float32)
    from matplotlib.colors import to_rgb
    rgb[:] = to_rgb(paper)
    rgb[lat['outer_shell']] = to_rgb(shell_col)
    rgb[lat['inner_core']] = to_rgb(core_col)
    ax.imshow(rgb, origin='lower', extent=[x0, x1, y0, y1], interpolation='nearest', zorder=1)

    # Crisp vector contour boundaries (0.7 pt charcoal lines tracing outer shell & inner core!)
    ax.contour(xs, ys, lat['outer_shell'].astype(float), levels=[0.5],
               colors=[outline_col], linewidths=0.72, zorder=3)
    ax.contour(xs, ys, lat['inner_core'].astype(float), levels=[0.5],
               colors=[outline_col], linewidths=0.55, zorder=3)

    # 1 Å fine Cartesian measurement grid + 5 Å coarse spatial-hash macro-cells (Image 1 & 2B!)
    g_xs = np.arange(math.ceil(x0), math.floor(x1) + 1, 1.0)
    g_ys = np.arange(math.ceil(y0), math.floor(y1) + 1, 1.0)
    for xv in g_xs:
        is_c = (int(round(xv)) % 5 == 0)
        ax.axvline(xv, color=coarse_grid if is_c else fine_grid,
                   lw=0.45 if is_c else 0.25, alpha=0.65 if is_c else 0.55, zorder=2)
    for yv in g_ys:
        is_c = (int(round(yv)) % 5 == 0)
        ax.axhline(yv, color=coarse_grid if is_c else fine_grid,
                   lw=0.45 if is_c else 0.25, alpha=0.65 if is_c else 0.55, zorder=2)

    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect('equal')
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor(coarse_grid)
        sp.set_linewidth(0.55)


# ---------------------------------------------------------------------------
# Main Public Renderer: draw_pocket_lattice (Nature 183 mm Double-Column)
# ---------------------------------------------------------------------------

def draw_pocket_lattice(
    mapper,
    output_file='pocket_lattice.png',
    figsize=(7.20, 5.55),
    dpi=300,
    title=None,
    theme=None,
):
    """
    Render PandaMap's Nature-grade (183 mm double-column, Arial/Helvetica 5–8 pt,
    NPG flat vector palette) 4-panel Pocket-Grid Cavity Lattice & Energy figure.
    """
    c = colours(theme)
    paper = c['paper']
    dark = paper.lower() in ('#16181b', '#111111', '#000000', 'black')
    if dark:
        paper = '#12151A'
    ink = '#E5E7EB' if dark else '#222222'
    charcoal = '#94A3B8' if dark else NPG_CHARCOAL
    rule = '#242B35' if dark else '#D9D9D9'
    tcols = _TERM_COLORS_DARK if dark else _TERM_COLORS_LIGHT

    attr = attribute_energies(mapper)
    tot = attr['totals']

    lig_atoms = attr['lig_atoms']
    prot_atoms = [a for a in mapper.protein_atoms if _element(a) != 'H']
    lig_xyz = np.array([a.coord for a in lig_atoms], dtype=float)
    prot_xyz = np.array([a.coord for a in prot_atoms], dtype=float)
    lig_radii = np.array([radius_of(a) for a in lig_atoms], dtype=float)
    prot_radii = np.array([radius_of(a) for a in prot_atoms], dtype=float)

    origin, R = _pca_frame(lig_xyz, prot_xyz)
    to_pca = lambda pts: (np.asarray(pts, dtype=float) - origin) @ R.T
    lig_pca = to_pca(lig_xyz)
    prot_pca = to_pca(prot_xyz)

    # Collect water oxygen coordinates in PCA frame (from detected water bridges)
    water_pca = []
    seen_w = set()
    for wb in mapper.interactions.get('water_bridges', ()):
        for w in wb.get('water_residues') or ():
            if id(w) not in seen_w and 'O' in w:
                seen_w.add(id(w))
                water_pca.append(to_pca(w['O'].coord))
    water_pca = np.array(water_pca, dtype=float) if water_pca else np.empty((0, 3))

    # Global slice bounds (shows organic protein envelope lobes around the pocket, like Image 1A/1B!)
    lx0, lx1 = float(lig_pca[:, 0].min()), float(lig_pca[:, 0].max())
    ly0, ly1 = float(lig_pca[:, 1].min()), float(lig_pca[:, 1].max())
    mid_x, mid_y = 0.5 * (lx0 + lx1), 0.5 * (ly0 + ly1)

    # Active zoomed pocket box (for Panel c & framed in Panel a!)
    zx_span = max(13.0, (lx1 - lx0) + 9.2)
    zy_span = max(10.0, (ly1 - ly0) + 7.8)
    if zx_span / zy_span < 1.24:
        zx_span = zy_span * 1.24
    elif zx_span / zy_span > 1.38:
        zy_span = zx_span / 1.38
    zxlim = (mid_x - 0.5 * zx_span, mid_x + 0.5 * zx_span)
    zylim = (mid_y - 0.5 * zy_span, mid_y + 0.5 * zy_span)

    # Wider macro-frame for Panels a & b (integer-aligned 1 Å grid!)
    gx_span = max(28.0, zx_span * 1.85)
    gy_span = gx_span / 1.30
    xlim = (math.floor(mid_x - 0.5 * gx_span), math.ceil(mid_x + 0.5 * gx_span))
    ylim = (math.floor(mid_y - 0.5 * gy_span), math.ceil(mid_y + 0.5 * gy_span))

    lat = _compute_lattice_slice(prot_pca, prot_radii, lig_pca, lig_radii, water_pca, xlim, ylim, h_res=320)

    # Also compute crisp high-res slice strictly for zoomed Panel c
    lat_zoom = _compute_lattice_slice(prot_pca, prot_radii, lig_pca, lig_radii, water_pca, zxlim, zylim, h_res=280)

    bonds = find_bonds(lig_atoms)
    neighbours = [[] for _ in lig_atoms]
    for i, j in bonds:
        neighbours[i].append(j)
        neighbours[j].append(i)
    rings, seen_r = [], set()
    for i in range(len(lig_atoms)):
        r = smallest_ring(i, neighbours)
        if r and len(r) in (5, 6):
            k = tuple(sorted(r))
            if k not in seen_r:
                seen_r.add(k)
                rings.append(r)

    with plt.rc_context(NATURE_RC):
        fig = plt.figure(figsize=figsize, facecolor=paper)
        gs = fig.add_gridspec(
            2, 2,
            width_ratios=[1.0, 1.0],
            height_ratios=[1.02, 1.0],
            wspace=0.16, hspace=0.30,
            left=0.045, right=0.965, top=0.865, bottom=0.095,
        )
        ax_a = fig.add_subplot(gs[0, 0])
        ax_b = fig.add_subplot(gs[0, 1])
        ax_c = fig.add_subplot(gs[1, 0])
        ax_d = fig.add_subplot(gs[1, 1])

        # ---- Panel a: Solvent-excluded 3-zone protein + 1 Å / 5 Å grid + active search frame ----
        _draw_flat_protein_grid(ax_a, lat, xlim, ylim, dark=dark)
        # Active pocket box highlighted cleanly in NPG Navy (like Image 2B's query frame!)
        ax_a.add_patch(Rectangle(
            (zxlim[0], zylim[0]), zxlim[1] - zxlim[0], zylim[1] - zylim[0],
            fill=False, ec=NPG_NAVY if not dark else NPG_BLUE, lw=0.90, ls='--', zorder=5,
        ))
        # Subtle ligand core trace inside the cleft
        for i, j in bonds:
            ax_a.plot([lig_pca[i, 0], lig_pca[j, 0]], [lig_pca[i, 1], lig_pca[j, 1]],
                      color=NPG_RED, lw=0.85, solid_capstyle='round', zorder=6)
        # High-contrast 5 Å scale bar (crisp paper backing so it reads clearly over dark protein or white solvent)
        sb_x0, sb_x1, sb_y = xlim[1] - 6.6, xlim[1] - 1.6, ylim[0] + 1.6
        ax_a.add_patch(Rectangle(
            (sb_x0 - 0.7, sb_y - 0.55), 6.4, 2.35,
            fc=paper, ec='none', alpha=0.88, zorder=6.5,
        ))
        ax_a.plot([sb_x0, sb_x1], [sb_y, sb_y],
                  color=ink, lw=1.1, solid_capstyle='butt', zorder=7)
        ax_a.text(0.5 * (sb_x0 + sb_x1), sb_y + 0.45, '5 Å', ha='center', va='bottom',
                  fontsize=5.5, fontweight='bold', color=ink, zorder=7)

        # ---- Panel b: Connected PSP Pocket Lattice Graph (exact Image-1B aesthetic!) ----
        _draw_flat_protein_grid(ax_b, lat, xlim, ylim, dark=dark)
        nodes = lat['nodes']
        edge_col = '#111111' if not dark else '#E5E7EB'
        for u, v in lat['edges']:
            x_u, y_u, ku = nodes[u]
            x_v, y_v, kv = nodes[v]
            ecol = NPG_TEAL if (ku == 'void' and kv == 'void') else edge_col
            ax_b.plot([x_u, x_v], [y_u, y_v], color=ecol, lw=0.55, alpha=0.85, zorder=5)
        for xn, yn, kind in nodes:
            if kind == 'ligand':
                fc, ec = ('#111111', '#111111') if not dark else ('#F8FAFC', '#F8FAFC')
            elif kind == 'water':
                fc, ec = NPG_BLUE, '#111111' if not dark else '#F8FAFC'
            else:
                fc, ec = NPG_TEAL, '#006B5A' if not dark else '#A7F3D0'
            ax_b.scatter([xn], [yn], s=8.5, facecolors=fc, edgecolors=ec, linewidths=0.35, zorder=6)

        # Compact inline pocket-lattice legend right below Panel b
        n_tot_nodes = max(1, lat['n_ligand'] + lat['n_void'] + lat['n_water'])
        occ_pct = 100.0 * lat['n_ligand'] / n_tot_nodes
        handles_b = [
            Line2D([], [], marker='o', ls='-', lw=0.6, ms=3.2, color='#111111' if not dark else '#F8FAFC',
                   label=f"Occupied ({lat['n_ligand']}, {occ_pct:.0f}%)"),
            Line2D([], [], marker='o', ls='-', lw=0.6, ms=3.2, color=NPG_TEAL,
                   label=f"Sub-pocket void ({lat['n_void']})"),
        ]
        if lat['n_water']:
            handles_b.append(Line2D([], [], marker='o', ls='none', ms=3.2, mfc=NPG_BLUE,
                                    mec='#111111', label=f"Water ({lat['n_water']})"))
        ax_b.legend(handles=handles_b, loc='upper center', bbox_to_anchor=(0.5, -0.02),
                    ncol=len(handles_b), frameon=False, fontsize=5.3, handlelength=1.1,
                    columnspacing=0.9, labelcolor=charcoal)

        # Compact 3-zone legend right below Panel a
        handles_a = [
            Patch(fc='#FFFFFF' if not dark else '#12151A', ec='#BCBEC2', lw=0.5, label='Solvent'),
            Patch(fc='#A9ADB3' if not dark else '#525864', ec='#1E1E1E', lw=0.4, label='SAS rim (1.4 Å)'),
            Patch(fc='#36393F' if not dark else '#252932', ec='#1E1E1E', lw=0.4, label='Protein core'),
            Line2D([], [], color=NPG_NAVY if not dark else NPG_BLUE, lw=0.85, ls='--', label='Panel c'),
        ]
        ax_a.legend(handles=handles_a, loc='upper center', bbox_to_anchor=(0.5, -0.02),
                    ncol=4, frameon=False, fontsize=5.2, handlelength=1.0,
                    columnspacing=0.65, labelcolor=charcoal)

        # ---- Panel c: Zoomed 1 Å Grid + Flat Protein Wall + Skeletal Ligand + Atomic Energy ----
        ax_c.set_facecolor(paper)
        h_z, w_z = lat_zoom['outer_shell'].shape
        from matplotlib.colors import to_rgb
        rgb_z = np.ones((h_z, w_z, 3), dtype=np.float32)
        rgb_z[:] = to_rgb(paper)
        rgb_z[lat_zoom['outer_shell']] = to_rgb('#E6E8EB' if not dark else '#252A33')
        rgb_z[lat_zoom['inner_core']] = to_rgb('#D4D7DC' if not dark else '#1D2129')
        ax_c.imshow(rgb_z, origin='lower', extent=[zxlim[0], zxlim[1], zylim[0], zylim[1]],
                    interpolation='nearest', zorder=1)
        ax_c.contour(lat_zoom['xs'], lat_zoom['ys'], lat_zoom['outer_shell'].astype(float), levels=[0.5],
                     colors=['#6B7280' if not dark else '#9CA3AF'], linewidths=0.65, zorder=2.5)

        # 1 Å fine measurement grid inside zoomed pocket
        for xv in np.arange(math.ceil(zxlim[0]), math.floor(zxlim[1]) + 1, 1.0):
            ax_c.axvline(xv, color='#DCDFE4' if not dark else '#232830', lw=0.25, zorder=2)
        for yv in np.arange(math.ceil(zylim[0]), math.floor(zylim[1]) + 1, 1.0):
            ax_c.axhline(yv, color='#DCDFE4' if not dark else '#232830', lw=0.25, zorder=2)

        # Show empty sub-pocket void lattice nodes lightly inside zoomed Panel c!
        for xn, yn, kind in lat_zoom['nodes']:
            if kind == 'void':
                ax_c.scatter([xn], [yn], s=7.0, facecolors='none', edgecolors=NPG_TEAL,
                             linewidths=0.55, alpha=0.72, zorder=3)

        # Flat NPG atomic energy attribution discs (area proportional to |ΔE|, NO muddy gradients!)
        e_atoms = np.array([a['total'] for a in attr['atoms']], dtype=float)
        e_scale = max(0.6, float(np.max(np.abs(e_atoms))))
        for i, ev in enumerate(e_atoms):
            if abs(ev) < 0.14:
                continue
            col_e = NPG_TEAL if ev < 0 else NPG_RED
            sz = 22.0 + 135.0 * min(1.0, abs(ev) / e_scale)
            ax_c.scatter([lig_pca[i, 0]], [lig_pca[i, 1]], s=sz, facecolors=col_e,
                         alpha=0.28, edgecolors=col_e, linewidths=0.75, zorder=4)

        # Crisp flat charcoal skeletal ligand
        for i, j in bonds:
            ax_c.plot([lig_pca[i, 0], lig_pca[j, 0]], [lig_pca[i, 1], lig_pca[j, 1]],
                      color=ink, lw=1.25, solid_capstyle='round', zorder=6)
        for r in rings:
            pts_r = lig_pca[r, :2]
            mid = pts_r.mean(axis=0)
            rad = float(np.linalg.norm(pts_r - mid, axis=1).mean()) * 0.48
            if rad > 0.25:
                ax_c.add_patch(Circle(mid, rad, fill=False, ec=ink, lw=0.55, ls=':', alpha=0.55, zorder=6))
        for i, a in enumerate(lig_atoms):
            el = _element(a)
            if el != 'C':
                ecol = {'O': NPG_RED, 'N': NPG_NAVY if not dark else NPG_BLUE,
                        'P': '#C2410C', 'S': '#B45309'}.get(el, ink)
                ax_c.scatter([lig_pca[i, 0]], [lig_pca[i, 1]], s=46, fc=paper, ec='none', alpha=0.92, zorder=6.5)
                ax_c.text(lig_pca[i, 0], lig_pca[i, 1], el.capitalize(), ha='center', va='center',
                          fontsize=5.8, fontweight='bold', color=ecol, zorder=7)

        # Sparse high-priority polar/ionic/clash contact lines to top 6 residues (clean 5.4 pt labels!)
        top_res_set = {r['label'] for r in sorted(attr['residues'], key=lambda x: -abs(x['total']))[:7]}
        multi_chain = len({
            cnt['protein_residue'].get_parent().id
            for items in mapper.interactions.values() for cnt in items
            if cnt.get('protein_residue') is not None
        }) > 1
        placed_res_lbl = []
        seen_res_drawn = set()
        for itype in ('hydrogen_bonds', 'metal_coordination', 'ionic', 'water_bridges', 'pi_cation'):
            for cnt in mapper.interactions.get(itype, ()):
                res = cnt.get('protein_residue')
                pa, la = cnt.get('protein_atom'), cnt.get('ligand_atom')
                if res is None or pa is None or la is None:
                    continue
                rlbl = residue_label(res, multi_chain)
                if rlbl not in top_res_set or rlbl in seen_res_drawn:
                    continue
                seen_res_drawn.add(rlbl)
                p_p = to_pca(pa.coord)[:2]
                l_p = to_pca(la.coord)[:2]
                lcol = NPG_TEAL if itype == 'hydrogen_bonds' else (NPG_BLUE if itype == 'water_bridges' else NPG_NAVY)
                ax_c.plot([l_p[0], p_p[0]], [l_p[1], p_p[1]], color=lcol, lw=0.75, ls='--', zorder=5.5)
                ax_c.scatter([p_p[0]], [p_p[1]], s=12, fc=lcol, ec=paper, lw=0.4, zorder=6.5)
                # Place clean label radially outward from ligand center
                v = p_p - np.array([mid_x, mid_y])
                vn = float(np.linalg.norm(v))
                v = v / vn if vn > 1e-4 else np.array([1.0, 0.0])
                lp = p_p + v * 1.45
                lp[0] = np.clip(lp[0], zxlim[0] + 1.8, zxlim[1] - 1.8)
                lp[1] = np.clip(lp[1], zylim[0] + 0.9, zylim[1] - 0.9)
                for q in placed_res_lbl:
                    if abs(lp[0] - q[0]) < 2.6 and abs(lp[1] - q[1]) < 1.1:
                        lp[1] += 1.15 if lp[1] >= q[1] else -1.15
                placed_res_lbl.append(lp)
                ax_c.text(lp[0], lp[1], rlbl, ha='center', va='center', fontsize=5.3,
                          fontweight='bold', color=ink,
                          bbox=dict(boxstyle='square,pad=0.10', fc=paper, ec='none', alpha=0.84), zorder=8)

        ax_c.set_xlim(zxlim)
        ax_c.set_ylim(zylim)
        ax_c.set_aspect('equal')
        ax_c.set_xticks([])
        ax_c.set_yticks([])
        for sp in ax_c.spines.values():
            sp.set_edgecolor(NPG_NAVY if not dark else NPG_BLUE)
            sp.set_linewidth(0.75)

        handles_c = [
            Line2D([], [], marker='o', ls='none', ms=4.5, mfc=NPG_TEAL, mec=NPG_TEAL, alpha=0.55, label='ΔE < 0'),
            Line2D([], [], marker='o', ls='none', ms=4.5, mfc=NPG_RED, mec=NPG_RED, alpha=0.55, label='ΔE > 0 (clash)'),
            Line2D([], [], marker='o', ls='none', ms=3.2, mfc='none', mec=NPG_TEAL, mew=0.6, label='Free lattice void'),
        ]
        ax_c.legend(handles=handles_c, loc='upper center', bbox_to_anchor=(0.5, -0.02),
                    ncol=3, frameon=False, fontsize=5.2, handlelength=0.9, columnspacing=0.8, labelcolor=charcoal)

        # ---- Panel d: Nature NPG Residue Force-Field Decomposition ----
        ax_d.set_facecolor(paper)
        all_res = attr['residues']
        neg_res = [r for r in all_res if r['total'] < -0.04]
        pos_res = sorted([r for r in all_res if r['total'] > 0.06], key=lambda r: -r['total'])
        n_pos = min(2, len(pos_res))
        shown = neg_res[:10 - n_pos] + pos_res[:n_pos][::-1]
        if not shown:
            shown = all_res[:10]

        n_r = len(shown)
        ys = np.arange(n_r)[::-1]
        min_x, max_x = -0.3, 0.2
        for idx, r in enumerate(shown):
            y = ys[idx]
            nl, pr_v = 0.0, 0.0
            for key in ('hbond', 'vdw', 'hydrophobic', 'elec'):
                val = r[key]
                if abs(val) < 1e-4:
                    continue
                if val < 0:
                    ax_d.barh(y, val, left=nl, height=0.60, color=tcols[key],
                              edgecolor=paper, linewidth=0.35, zorder=3)
                    nl += val
                else:
                    ax_d.barh(y, val, left=pr_v, height=0.60,
                              color=tcols['repulsive'] if key == 'vdw' else tcols[key],
                              edgecolor=paper, linewidth=0.35, zorder=3)
                    pr_v += val
            min_x, max_x = min(min_x, nl), max(max_x, pr_v)

        span_x = max(0.8, max_x - min_x)
        x_lo, x_hi = min_x - span_x * 0.08, max_x + span_x * 0.28
        ax_d.axvline(0.0, color=charcoal, lw=0.60, zorder=4)
        for idx, r in enumerate(shown):
            tot_r = r['total']
            col_t = ('#007360' if not dark else '#2DD4BF') if tot_r < 0 else ('#C93320' if not dark else '#F87171')
            if r['vdw'] > 0.1 or r['elec'] > 0.1:
                ax_d.scatter([tot_r], [ys[idx]], s=8, color=ink, zorder=5)
            ax_d.text(x_hi - span_x * 0.02, ys[idx], f"{tot_r:+.2f}", ha='right', va='center',
                      fontsize=5.6, fontweight='bold', color=col_t, zorder=5)

        ax_d.set_xlim(x_lo, x_hi)
        ax_d.set_ylim(min(-0.7, n_r - 5.5) if n_r < 5 else -0.7, n_r - 0.3)
        ax_d.set_yticks(ys)
        ax_d.set_yticklabels([r['label'] for r in shown], fontsize=5.6, color=charcoal)
        ax_d.set_xlabel('Force-field ΔE (kcal/mol)', fontsize=6.5, color=charcoal, labelpad=2.5)
        ax_d.tick_params(axis='x', colors=charcoal, labelsize=5.4)
        ax_d.tick_params(axis='y', length=0, pad=3.5)
        for sp in ('top', 'right', 'left'):
            ax_d.spines[sp].set_visible(False)
        ax_d.spines['bottom'].set_color(charcoal)
        ax_d.grid(axis='x', color='#EBEBEB' if not dark else '#242B35', lw=0.4)

        handles_d = [
            Patch(fc=tcols['hbond'], label='H-bond'),
            Patch(fc=tcols['vdw'], label='vdW (−)'),
            Patch(fc=tcols['hydrophobic'], label='Hydro.'),
            Patch(fc=tcols['elec'], label='Elec.'),
            Patch(fc=tcols['repulsive'], label='Steric (+)'),
        ]
        ax_d.legend(handles=handles_d, loc='upper center', bbox_to_anchor=(0.48, -0.22),
                    ncol=5, frameon=False, fontsize=5.1, handlelength=0.85, columnspacing=0.6, labelcolor=charcoal)

        # ---- Uniform Nature 8 pt Bold Lowercase Panel Labels (a, b, c, d) ----
        fig.canvas.draw()
        # Snap Panel c left edge to Panel a, and align Panel d neatly with Panel b
        ba, bb, bc, bd = ax_a.get_position(), ax_b.get_position(), ax_c.get_position(), ax_d.get_position()
        ax_c.set_position([ba.x0, bc.y0, ba.width, ba.height])
        ax_d.set_position([bb.x0 + 0.045, bc.y0 + 0.015, bb.width - 0.045, ba.height - 0.015])
        fig.canvas.draw()

        for ax_p, letter, desc in (
            (ax_a, 'a', 'Solvent-excluded cavity grid (1 Å)'),
            (ax_b, 'b', 'Connected PSP pocket lattice'),
            (ax_c, 'c', 'Zoomed lattice & atomic ΔE'),
            (ax_d, 'd', 'Residue energy decomposition'),
        ):
            pos_p = ax_p.get_position()
            x_l = bb.x0 if letter == 'd' else pos_p.x0
            y_l = pos_p.y1 + 0.014
            fig.text(x_l, y_l, letter, fontsize=8.0, fontweight='bold', color=ink, ha='left', va='bottom')
            fig.text(x_l + 0.018, y_l, desc, fontsize=6.6, fontweight='normal', color=charcoal, ha='left', va='bottom')

        # Quiet compact Nature metadata header with generous clearance above panel labels
        main_title = title or default_title(mapper, 'Pocket lattice & energy attribution')
        fig.text(ba.x0, 0.962, main_title, fontsize=7.5, fontweight='bold', color=ink, va='center')
        fig.text(
            ba.x0, 0.936,
            f"1 Å Cartesian PSP lattice  ·  {lat['n_ligand']} occupied / {lat['n_void']} void nodes  ·  "
            f"ΔE = {tot['total']:+.2f} kcal/mol (vdW {tot['vdw']:+.2f}, H-bond {tot['hbond']:+.2f})",
            fontsize=5.8, color=charcoal, va='center',
        )
        fig.add_artist(Line2D([ba.x0, bb.x1], [0.916, 0.916], transform=fig.transFigure, color=rule, lw=0.55))

        os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)
        fig.savefig(output_file, dpi=dpi, facecolor=paper)
        logger.info(f"Nature-style Pocket Lattice figure saved to {output_file}")
        plt.close(fig)
    return output_file
