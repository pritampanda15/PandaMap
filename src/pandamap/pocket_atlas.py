"""
PandaMap Pocket Atlas — 3-View Orthographic Binding-Pocket Blueprint
(``draw_pocket_atlas``).

An original PandaMap engineering-blueprint visualization of a 3D protein-ligand
binding pocket with zero external ray-tracers or C dependencies (pure NumPy +
Matplotlib + Pillow):

* **XY Plan View (Hero, top-left)**: Bathymetric topographic relief of the
  Connolly Solvent-Excluded Surface (SES) cavity carved into a warm limestone
  (light) or obsidian (dark) cut slab, stepped 1.5 Å elevation contours,
  subtle physicochemical residue halos, PandaMap charcoal/CPK ligand sticks
  with bond order / aromatic rings, real 3D water bridges, and zero-overlap
  precision callouts.
* **YZ Transverse Elevation (top-right, locked 1:1 vertically in Y)**: Shows
  the back-pocket floor (−z) vs. lifted front roof (+z), transverse bottlenecks,
  and contacting anchor depths aligned pixel-for-pixel with every ligand atom
  and cavity feature in the XY Plan View.
* **XZ Longitudinal Elevation (bottom-left, locked 1:1 horizontally in X)**:
  Shows deep burial cleft vs. solvent mouth along the ligand's principal axis,
  locked pixel-for-pixel underneath the XY Plan View.
* **Pocket Telemetry Card (bottom-right)**: Live 3D geometric enclosure gauge
  (solid-angle burial %), max pocket depth & roof clearance, back-vs-roof
  hemisphere balance, contact composition bar, and bathymetric elevation key.

Optionally writes a self-contained offline **synchronized 3-view interactive
HTML explorer** (``*_atlas.html``) with real-time 3-axis crosshairs and
simultaneous residue/contact highlighting across XY, XZ, and YZ views.
"""
import base64
import html as _html
import io
import json
import logging
import math
import os

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyBboxPatch, Patch, Rectangle, Wedge

from .diagram import INTERACTION_STYLE, _PRIORITY, _RING_TYPES, _element
from .figure_parts import colours, default_title, residue_fill, residue_label, type_colour
from .ligand2d import find_bonds, smallest_ring
from .pocket_section import (
    _HYDROPHOBIC_SET,
    _PROBE,
    _fast_edt_2d,
    _gauss_blur_2d,
    _gauss_kernel_1d,
    _masked_blur,
    _pca_frame,
    _place_perimeter_labels,
)
from .validation import radius_of

logger = logging.getLogger("pandamap")

# PandaMap Bathymetric Relief Colormaps (depth below cut plane 0 -> 10 Å)
# Light: serene seafoam-jade -> Nordic slate-teal -> deep midnight canyon
_BATHY_LIGHT = LinearSegmentedColormap.from_list(
    'pandamap_bathy_light',
    ['#EFF6F4', '#D1E7E2', '#99C7C4', '#5596A3', '#2A637C', '#163850'],
)
# Dark: deep slate-teal -> luminous bioluminescent cyan-jade -> obsidian abyss
_BATHY_DARK = LinearSegmentedColormap.from_list(
    'pandamap_bathy_dark',
    ['#3B6B76', '#2A5564', '#1E4050', '#162F3F', '#0F2230', '#091520'],
)

# Subtle physicochemical aura tints matching PandaMap's native residue palette
_ATLAS_CHEM_TINT = {
    'Hydrophobic residue': np.array([0.46, 0.68, 0.50]),   # PandaMap botanical sage
    'Polar residue':       np.array([0.28, 0.58, 0.78]),   # PandaMap cerulean
    'Negative residue':    np.array([0.82, 0.42, 0.44]),   # PandaMap coral-rose
    'Positive residue':    np.array([0.46, 0.48, 0.82]),   # PandaMap periwinkle-violet
}


# ---------------------------------------------------------------------------
# Pure-NumPy 3D Bathymetric Connolly SES Relief Renderer
# ---------------------------------------------------------------------------

def _render_bathymetric_slice(
    prot_xyz,
    prot_radii,
    prot_res_idx,
    res_meta,
    lig_xyz,
    xlim,
    ylim,
    width=680,
    z_sign=1.0,
    dark=False,
):
    """
    Render a smooth bathymetric topographic Connolly SES pocket carved into a
    warm architectural stone/obsidian cut slab (zero diagonal hatching).
    """
    x0, x1 = xlim
    y0, y1 = ylim
    aspect = (y1 - y0) / max(1e-6, (x1 - x0))
    height = max(120, int(round(width * aspect)))
    xs = np.linspace(x0, x1, width, dtype=np.float32)
    ys = np.linspace(y0, y1, height, dtype=np.float32)
    px_size = float((x1 - x0) / (width - 1))

    px = prot_xyz[:, 0].astype(np.float32)
    py = prot_xyz[:, 1].astype(np.float32)
    pz = (prot_xyz[:, 2] * z_sign).astype(np.float32)
    pr = prot_radii.astype(np.float32)

    margin = float(pr.max()) + _PROBE + 2.0
    in_box = (
        (px >= x0 - margin) & (px <= x1 + margin)
        & (py >= y0 - margin) & (py <= y1 + margin)
        & (pz <= float(pr.max()) + _PROBE)
        & (pz >= -16.0)
    )
    px, py, pz, pr, pres = px[in_box], py[in_box], pz[in_box], pr[in_box], prot_res_idx[in_box]

    sas_cut = np.zeros((height, width), dtype=bool)
    z_vdw = np.full((height, width), -100.0, dtype=np.float32)
    z_sas = np.full((height, width), -100.0, dtype=np.float32)
    res_grid = np.full((height, width), -1, dtype=np.int32)
    contact_field = np.zeros((height, width), dtype=np.float32)

    if len(px) and len(lig_xyz):
        p_3d = np.column_stack([px, py, pz * z_sign])
        dists_to_lig = np.linalg.norm(
            p_3d[:, None, :] - lig_xyz[None, :, :].astype(np.float32), axis=2
        ).min(axis=1)
    else:
        dists_to_lig = np.full(len(px), 99.0, dtype=np.float32)

    for i in range(len(px)):
        xi, yi, zi, ri = float(px[i]), float(py[i]), float(pz[i]), float(pr[i])
        r_sas = ri + _PROBE

        if abs(zi) < r_sas:
            rad0 = math.sqrt(max(0.0, r_sas * r_sas - zi * zi))
            ix0 = max(0, int(math.floor((xi - rad0 - x0) / px_size)))
            ix1 = min(width, int(math.ceil((xi + rad0 - x0) / px_size)) + 1)
            iy0 = max(0, int(math.floor((yi - rad0 - y0) / px_size)))
            iy1 = min(height, int(math.ceil((yi + rad0 - y0) / px_size)) + 1)
            if ix1 > ix0 and iy1 > iy0:
                dx = xs[ix0:ix1][None, :] - xi
                dy = ys[iy0:iy1][:, None] - yi
                sas_cut[iy0:iy1, ix0:ix1] |= (dx * dx + dy * dy) <= rad0 * rad0

        if zi - r_sas <= 0.0:
            r_sm = ri + 1.15
            ix0 = max(0, int(math.floor((xi - r_sm - x0) / px_size)))
            ix1 = min(width, int(math.ceil((xi + r_sm - x0) / px_size)) + 1)
            iy0 = max(0, int(math.floor((yi - r_sm - y0) / px_size)))
            iy1 = min(height, int(math.ceil((yi + r_sm - y0) / px_size)) + 1)
            if ix1 > ix0 and iy1 > iy0:
                dx = xs[ix0:ix1][None, :] - xi
                dy = ys[iy0:iy1][:, None] - yi
                d2 = dx * dx + dy * dy
                sub_sas = z_sas[iy0:iy1, ix0:ix1]
                hit_s = d2 <= r_sm * r_sm
                if np.any(hit_s):
                    zh = zi + np.sqrt(np.maximum(0.0, r_sm * r_sm - d2)) - 1.15
                    zh = np.minimum(zh, 0.0)
                    upd = hit_s & (zh > sub_sas)
                    if np.any(upd):
                        sub_sas[upd] = zh[upd]
                        sub_r = res_grid[iy0:iy1, ix0:ix1]
                        sub_r[upd] = pres[i]
                        sub_c = contact_field[iy0:iy1, ix0:ix1]
                        prox = float(np.clip((5.8 - dists_to_lig[i]) / 2.4, 0.0, 1.0))
                        sub_c[upd] = np.maximum(sub_c[upd], prox)

                hit_v = d2 <= ri * ri
                if np.any(hit_v):
                    zv = zi + np.sqrt(np.maximum(0.0, ri * ri - d2))
                    zv = np.minimum(zv, 0.0)
                    sub_v = z_vdw[iy0:iy1, ix0:ix1]
                    upd_v = hit_v & (zv > sub_v)
                    if np.any(upd_v):
                        sub_v[upd_v] = zv[upd_v]
                        sub_r = res_grid[iy0:iy1, ix0:ix1]
                        sub_r[upd_v] = pres[i]

    dist_to_open = _fast_edt_2d(~sas_cut) * px_size
    cut_mask = dist_to_open >= (_PROBE - 0.08)
    dist_outside_cut = _fast_edt_2d(cut_mask) * px_size
    dist_inside_cut = _fast_edt_2d(~cut_mask) * px_size

    valid_wall = (~cut_mask) & ((z_vdw > -50.0) | (z_sas > -50.0))
    raw_z = np.where(z_vdw > -50.0, np.maximum(z_vdw, z_sas), z_sas)
    raw_z = np.where(valid_wall, np.clip(raw_z, -14.5, 0.0), -14.5)
    z_smooth = _masked_blur(raw_z, valid_wall, sigma=2.1)
    z_wall = np.where(valid_wall, z_smooth, np.nan)

    # Bathymetric depth value (0 at rim -> 1 at >= 9 Å depth), blended with soft stepped terrace cues!
    depth_ang = np.clip(-z_smooth, 0.0, 10.5)
    # Subtle 1.5 Å terrace quantization blended 35% with smooth depth -> sculpted cartographic relief!
    step = 1.5
    depth_terrace = np.floor(depth_ang / step) * step
    depth_mix = 0.68 * depth_ang + 0.32 * depth_terrace
    depth_norm = np.clip(depth_mix / 9.2, 0.0, 1.0)

    cmap = _BATHY_DARK if dark else _BATHY_LIGHT
    base_rgb = cmap(depth_norm)[..., :3].astype(np.float32)

    # Blend subtle physicochemical chemistry halos ONLY on directly contacting wall surfaces
    c_smooth = _masked_blur(contact_field, valid_wall, sigma=2.4)
    if res_meta:
        tint_rgb = base_rgb.copy()
        for ridx, meta in res_meta.items():
            if not meta['contacting']:
                continue
            rmask = valid_wall & (res_grid == ridx)
            if not np.any(rmask):
                continue
            tcol = _ATLAS_CHEM_TINT.get(meta['cls'])
            if tcol is not None:
                w_blend = (0.30 * np.clip(c_smooth[rmask], 0.15, 1.0))[:, None]
                tint_rgb[rmask] = (1.0 - w_blend) * tint_rgb[rmask] + w_blend * tcol[None, :]
        base_rgb = tint_rgb

    # Cartographic directional hillshade + gentle two-scale SSAO
    z_for_grad = np.where(valid_wall, z_smooth, -14.5)
    gy, gx = np.gradient(z_for_grad, px_size)
    nx, ny, nz = -gx, -gy, np.ones_like(gx)
    nlen = np.sqrt(nx * nx + ny * ny + nz * nz) + 1e-6
    nx /= nlen
    ny /= nlen
    nz /= nlen

    L1 = np.array([-0.46, 0.50, 0.73], dtype=np.float32)
    L1 /= np.linalg.norm(L1)
    diff = np.clip(nx * L1[0] + ny * L1[1] + nz * L1[2], 0.0, 1.0)

    z_occ_src = np.where(cut_mask, 0.5, np.where(valid_wall, z_smooth, -14.0))
    z_avg_near = _gauss_blur_2d(z_occ_src, sigma=max(2.0, 1.5 / px_size))
    z_avg_far = _gauss_blur_2d(z_occ_src, sigma=max(4.0, 3.8 / px_size))
    crevice = np.clip((z_avg_near - z_smooth) / 3.4, 0.0, 1.0) * 0.28 + \
              np.clip((z_avg_far - z_smooth) / 5.8, 0.0, 1.0) * 0.18
    rim_shadow = np.clip(1.0 - 0.26 * np.exp(-dist_outside_cut / 0.78), 0.72, 1.0)
    ao = np.clip(1.0 - crevice, 0.52, 1.0) * rim_shadow

    shade = (0.58 + 0.44 * diff) * ao
    wall_rgb = np.clip(base_rgb * shade[..., None], 0.0, 1.0)

    # Crisp cartographic bathymetric contour lines every 1.5 Å!
    iso_mask = np.zeros((height, width), dtype=bool)
    major_iso = np.zeros((height, width), dtype=bool)
    for k in range(1, 8):
        level = -k * step
        above = z_smooth >= level
        e = np.zeros((height, width), dtype=bool)
        e[:-1, :] |= (above[:-1, :] != above[1:, :])
        e[:, :-1] |= (above[:, :-1] != above[:, 1:])
        if k % 2 == 0:
            major_iso |= e
        else:
            iso_mask |= e
    iso_mask &= valid_wall & (dist_outside_cut > 0.20)
    major_iso &= valid_wall & (dist_outside_cut > 0.20)
    if dark:
        wall_rgb[iso_mask] = wall_rgb[iso_mask] * 0.78 + np.array([0.45, 0.78, 0.88]) * 0.22
        wall_rgb[major_iso] = wall_rgb[major_iso] * 0.62 + np.array([0.55, 0.88, 0.96]) * 0.38
    else:
        wall_rgb[iso_mask] = wall_rgb[iso_mask] * 0.80 + np.array([0.08, 0.22, 0.30]) * 0.20
        wall_rgb[major_iso] = wall_rgb[major_iso] * 0.64 + np.array([0.06, 0.18, 0.26]) * 0.36

    # Build final RGBA: smooth architectural limestone (light) or obsidian slate (dark) cut slab!
    bg_col = np.array([0.075, 0.088, 0.105] if dark else [0.992, 0.994, 0.996], dtype=np.float32)
    slab_col = np.array([0.145, 0.165, 0.195] if dark else [0.949, 0.941, 0.922], dtype=np.float32)
    dot_col = np.array([0.195, 0.220, 0.258] if dark else [0.892, 0.882, 0.858], dtype=np.float32)
    rim_col = np.array([0.46, 0.62, 0.70] if dark else [0.22, 0.29, 0.36], dtype=np.float32)
    inner_bevel_col = np.array([0.24, 0.28, 0.34] if dark else [0.82, 0.80, 0.76], dtype=np.float32)

    rgba = np.ones((height, width, 4), dtype=np.float32)
    rgba[..., :3] = bg_col

    # Solvent mouth: crisp light dot-grid watermark on open bulk solvent (reads unmistakably as OPEN SPACE)
    solvent_mask = (~cut_mask) & (~valid_wall)
    if np.any(solvent_mask):
        yy, xx = np.mgrid[0:height, 0:width]
        g_step = max(12, int(round(1.0 / px_size)))
        s_grid = ((xx % g_step) == 0) & ((yy % g_step) == 0)
        s_col = np.array([0.16, 0.20, 0.25] if dark else [0.84, 0.88, 0.92], dtype=np.float32)
        rgba[solvent_mask & s_grid, :3] = s_col

    # Cavity bathymetric relief
    rgba[valid_wall, :3] = wall_rgb[valid_wall]

    # Cut slab: ultra-clean architectural stone/obsidian with delicate staggered micro-stipple (NO diagonal hatching!)
    yy, xx = np.mgrid[0:height, 0:width]
    st = max(9, int(round(0.65 / px_size)))
    stipple = (((xx % st) == 0) & ((yy % st) == 0)) | ((((xx + st // 2) % st) == 0) & (((yy + st // 2) % st) == 0))
    solid_rgb = np.where(stipple[..., None], dot_col, slab_col)
    # Soft topographic chamfer right inside the cut boundary
    chamfer = np.clip(dist_inside_cut / 0.65, 0.0, 1.0)
    solid_rgb = solid_rgb * (0.94 + 0.06 * chamfer[..., None])
    # Architectural double-line inset rim 0.35 Å inside cut slab (blueprint precision!)
    inset_line = (dist_inside_cut >= 0.32) & (dist_inside_cut <= 0.32 + 1.15 * px_size)
    solid_rgb[inset_line] = inner_bevel_col
    rgba[cut_mask, :3] = solid_rgb[cut_mask]

    # Crisp outer architectural rim tracing z = 0 cavity lip
    rim_band = (dist_inside_cut > 0.0) & (dist_inside_cut <= 1.75 * px_size)
    rgba[rim_band, :3] = rim_col

    # Crisp edge where cavity wall opens into bulk solvent
    cav_edge = valid_wall & (_fast_edt_2d(solvent_mask) <= 1.35)
    rgba[cav_edge, :3] = rgba[cav_edge, :3] * 0.68 + rim_col * 0.32

    return {
        'rgba': rgba,
        'cut_mask': cut_mask,
        'valid_wall': valid_wall,
        'z_wall': z_wall,
        'res_grid': res_grid,
        'xs': xs,
        'ys': ys,
        'px_size': px_size,
    }


# ---------------------------------------------------------------------------
# Quantitative 3D Pocket Enclosure & Geometry Metrics (Pure NumPy)
# ---------------------------------------------------------------------------

def _compute_pocket_metrics(lig_pca, prot_pca, prot_radii, back_res, front_res, contacts, res_side):
    """Compute true 3D solid-angle ligand burial %, canyon dimensions, and contact summary."""
    # 26 uniformly distributed directions on the unit sphere (cubic/octahedral lattice)
    dirs = []
    for dx in (-1.0, 0.0, 1.0):
        for dy in (-1.0, 0.0, 1.0):
            for dz in (-1.0, 0.0, 1.0):
                if dx == 0 and dy == 0 and dz == 0:
                    continue
                v = np.array([dx, dy, dz], dtype=np.float32)
                dirs.append(v / np.linalg.norm(v))
    dirs = np.array(dirs, dtype=np.float32)  # (26, 3)

    # Filter protein atoms within 9.5 Å of ligand bounding box for speed
    lo = lig_pca.min(axis=0) - 9.5
    hi = lig_pca.max(axis=0) + 9.5
    near = np.all((prot_pca >= lo) & (prot_pca <= hi), axis=1)
    p_near = prot_pca[near].astype(np.float32)
    r_near = (prot_radii[near] + 1.0).astype(np.float32)

    burials = []
    if len(p_near):
        for atom_p in lig_pca.astype(np.float32):
            rel = p_near - atom_p[None, :]
            d2 = np.sum(rel * rel, axis=1)
            loc = d2 < 8.0 ** 2
            if not np.any(loc):
                burials.append(0.0)
                continue
            rl = rel[loc]
            rad = r_near[loc]
            # Ray-sphere intersection test along all 26 unit rays up to 7.5 Å
            proj = rl @ dirs.T                    # (N_near, 26)
            perp2 = np.sum(rl * rl, axis=1)[:, None] - proj * proj
            hit = (proj > 0.0) & (proj < 7.5) & (perp2 <= (rad[:, None] ** 2))
            burials.append(float(np.any(hit, axis=0).mean()))
    enclosure_pct = 100.0 * float(np.mean(burials)) if burials else 0.0

    # Canyon depth & ceiling clearance along ligand footprint
    lx0, lx1 = float(lig_pca[:, 0].min()) - 1.2, float(lig_pca[:, 0].max()) + 1.2
    ly0, ly1 = float(lig_pca[:, 1].min()) - 1.2, float(lig_pca[:, 1].max()) + 1.2

    xb = (back_res['xs'] >= lx0) & (back_res['xs'] <= lx1)
    yb = (back_res['ys'] >= ly0) & (back_res['ys'] <= ly1)
    sub_b = back_res['z_wall'][np.ix_(yb, xb)]
    fin_b = sub_b[np.isfinite(sub_b)]
    max_floor = float(-np.percentile(fin_b, 5)) if len(fin_b) >= 4 else 0.0

    xf = (front_res['xs'] >= lx0) & (front_res['xs'] <= lx1)
    yf = (front_res['ys'] >= ly0) & (front_res['ys'] <= ly1)
    sub_f = front_res['z_wall'][np.ix_(yf, xf)]
    fin_f = sub_f[np.isfinite(sub_f)]
    max_roof = float(-np.percentile(fin_f, 5)) if len(fin_f) >= 4 else 0.0

    n_back = sum(1 for s in res_side.values() if s == 'back')
    n_front = sum(1 for s in res_side.values() if s == 'front')

    # Group contact types for clean stacked breakdown
    groups = {'H-bond': 0, 'Water': 0, 'Ionic/Metal': 0, 'π-type': 0, 'Hydrophobic': 0}
    for ct in contacts:
        t = ct['type']
        if t == 'hydrogen_bonds':
            groups['H-bond'] += 1
        elif t == 'water_bridges':
            groups['Water'] += 1
        elif t in ('ionic', 'metal_coordination', 'halogen_bonds'):
            groups['Ionic/Metal'] += 1
        elif t in ('pi_stacking', 'pi_cation', 'donor_pi', 'amide_pi', 'sulfur_pi', 'cation_pi'):
            groups['π-type'] += 1
        else:
            groups['Hydrophobic'] += 1

    return {
        'enclosure_pct': enclosure_pct,
        'max_floor': max_floor,
        'max_roof': max_roof,
        'canyon_height': max_floor + max_roof,
        'lig_length': float(lig_pca[:, 0].max() - lig_pca[:, 0].min()),
        'n_back': n_back,
        'n_front': n_front,
        'n_contacts': len(contacts),
        'groups': groups,
    }


# ---------------------------------------------------------------------------
# PandaMap Native Charcoal/CPK Ligand Renderer (Distinct from BindView Orange!)
# ---------------------------------------------------------------------------

def _draw_pandamap_ligand(ax, lig_atoms, lig_pca, c, dark=False):
    """Draw ligand in PandaMap's signature crisp charcoal/white-halo CPK style."""
    bonds = find_bonds(lig_atoms)
    neighbours = [[] for _ in lig_atoms]
    for i, j in bonds:
        neighbours[i].append(j)
        neighbours[j].append(i)
    rings = []
    seen = set()
    for i in range(len(lig_atoms)):
        r = smallest_ring(i, neighbours)
        if r and len(r) in (5, 6):
            key = tuple(sorted(r))
            if key not in seen:
                seen.add(key)
                rings.append(r)

    halo = '#FFFFFF' if not dark else '#0D131A'
    core = '#1E293B' if not dark else '#F1F5F9'

    for i, j in bonds:
        p, q = lig_pca[i, :2], lig_pca[j, :2]
        # Crisp bright/dark halo separates charcoal sticks effortlessly over deep bathymetry
        ax.plot([p[0], q[0]], [p[1], q[1]], color=halo, lw=4.5,
                solid_capstyle='round', alpha=0.88, zorder=6)
        ax.plot([p[0], q[0]], [p[1], q[1]], color=core, lw=2.35,
                solid_capstyle='round', zorder=7)

    # Subtle aromatic ring inner circles (signature PandaMap chemistry detail)
    for r in rings:
        pts_r = lig_pca[r, :2]
        mid = pts_r.mean(axis=0)
        rad = float(np.linalg.norm(pts_r - mid, axis=1).mean()) * 0.48
        if rad > 0.28:
            ax.add_patch(Circle(mid, rad, fill=False, ec=halo, lw=2.0, alpha=0.65, zorder=6.5))
            ax.add_patch(Circle(mid, rad, fill=False, ec=core, lw=0.95, alpha=0.72, zorder=7.5))

    # CPK heteroatom discs
    for i, atom in enumerate(lig_atoms):
        el = _element(atom)
        if el != 'C' or not neighbours[i]:
            col = c['atoms'].get(el, '#1F2937')
            p = lig_pca[i, :2]
            ax.add_patch(Circle(p, 0.36, fc='#FFFFFF' if not dark else '#111827',
                                ec=col, lw=1.45, zorder=8.5))
            ax.text(p[0], p[1], el.capitalize(), ha='center', va='center',
                    fontsize=7.3, fontweight='bold', color=col, zorder=9.5)


# ---------------------------------------------------------------------------
# 1D Corridor Profile Extractor (Shared by XZ Longitudinal & YZ Transverse!)
# ---------------------------------------------------------------------------

def _extract_corridor_profile(res_dict, axis, lo, hi, invert=False):
    """
    Extract smoothed 1D canyon wall profile along:
      * axis == 'x': scan columns x inside y in [lo, hi]
      * axis == 'y': scan rows y inside x in [lo, hi]
    Returns (coords_1d, wall_z_1d).
    """
    z_grid = res_dict['z_wall']
    cut_grid = res_dict['cut_mask']
    if axis == 'x':
        coords = res_dict['xs']
        band = (res_dict['ys'] >= lo) & (res_dict['ys'] <= hi)
        if not np.any(band):
            band = np.ones(len(res_dict['ys']), dtype=bool)
        z_sub = z_grid[band, :]
        c_sub = cut_grid[band, :]
        n = len(coords)
        out = np.full(n, np.nan, dtype=np.float32)
        for k in range(n):
            v = z_sub[:, k]
            v = v[np.isfinite(v)]
            if len(v) >= 1:
                out[k] = float(np.percentile(v, 20))
            elif np.any(c_sub[:, k]):
                out[k] = 0.0
    else:
        coords = res_dict['ys']
        band = (res_dict['xs'] >= lo) & (res_dict['xs'] <= hi)
        if not np.any(band):
            band = np.ones(len(res_dict['xs']), dtype=bool)
        z_sub = z_grid[:, band]
        c_sub = cut_grid[:, band]
        n = len(coords)
        out = np.full(n, np.nan, dtype=np.float32)
        for k in range(n):
            v = z_sub[k, :]
            v = v[np.isfinite(v)]
            if len(v) >= 1:
                out[k] = float(np.percentile(v, 20))
            elif np.any(c_sub[k, :]):
                out[k] = 0.0

    if invert:
        out = -out

    # Bridge tiny 1-4 px NaN slits flanked by finite values
    i = 0
    while i < n:
        if not np.isfinite(out[i]):
            j = i
            while j < n and not np.isfinite(out[j]):
                j += 1
            if i > 0 and j < n and (j - i) <= 4:
                out[i:j] = np.linspace(out[i - 1], out[j], j - i + 2)[1:-1]
            i = j
        else:
            i += 1

    # Smooth valid samples
    ok = np.isfinite(out)
    if ok.sum() >= 5:
        k_arr = _gauss_kernel_1d(3.2)
        r = len(k_arr) // 2
        vals = np.where(ok, out, 0.0)
        w = ok.astype(np.float32)
        pv = np.pad(vals, (r, r), mode='edge')
        pw = np.pad(w, (r, r), mode='edge')
        num = np.zeros_like(vals)
        den = np.zeros_like(vals)
        for idx, ki in enumerate(k_arr):
            num += ki * pv[idx:idx + len(vals)]
            den += ki * pw[idx:idx + len(vals)]
        out[ok] = num[ok] / np.maximum(den[ok], 1e-4)

    return coords, out


# ---------------------------------------------------------------------------
# Orthographic Elevation Panels (XZ Bottom & YZ Right)
# ---------------------------------------------------------------------------

def _draw_xz_elevation(ax, back_res, front_res, lig_atoms, lig_pca, contacts, res_side, xlim, c, dark=False):
    """Bottom orthographic elevation (x vs z), locked pixel-exact horizontally to XY Plan."""
    ly0, ly1 = float(lig_pca[:, 1].min()) - 1.5, float(lig_pca[:, 1].max()) + 1.5
    xs_b, floor_x = _extract_corridor_profile(back_res, 'x', ly0, ly1, invert=False)
    xs_f, ceil_x = _extract_corridor_profile(front_res, 'x', ly0, ly1, invert=True)

    paper = '#11151B' if dark else '#FFFFFF'
    ink = '#E2E8F0' if dark else '#1E293B'
    muted = '#94A3B8' if dark else '#64748B'
    grid = '#242B35' if dark else '#E6EBF0'
    floor_col = '#38BDF8' if dark else '#1D6F8A'
    roof_col = '#94A3B8' if dark else '#7C7365'
    lig_col = '#F1F5F9' if dark else '#1E293B'

    ax.set_facecolor(paper)
    z_lim = 9.2
    vf, vc = np.isfinite(floor_x), np.isfinite(ceil_x)
    if np.any(vc):
        ax.fill_between(xs_f, ceil_x, z_lim, where=vc, color=roof_col, alpha=0.16, zorder=1)
        ax.plot(xs_f, ceil_x, color=roof_col, lw=1.45, ls='--', label='Front roof (+z)', zorder=3)
    if np.any(vf):
        ax.fill_between(xs_b, -z_lim, floor_x, where=vf, color=floor_col, alpha=0.18, zorder=1)
        ax.plot(xs_b, floor_x, color=floor_col, lw=1.75, label='Back floor (−z)', zorder=3)

    ax.axhline(0.0, color=muted, lw=0.85, ls=':', alpha=0.75, zorder=2)

    # Plot contacting protein anchors in (x, z) so 3D roof vs floor contacts are visible directly!
    for ct in contacts:
        col = type_colour(c, ct['type'])
        is_f = res_side.get(ct['ridx']) == 'front'
        pz = float(np.clip(ct['p_pt'][2], -z_lim + 0.4, z_lim - 0.4))
        ax.scatter([ct['p_pt'][0]], [pz], s=18, facecolors=paper if is_f else col,
                   edgecolors=col, lw=0.95, alpha=0.82, zorder=3.5)

    # Ligand skeleton inside the longitudinal canyon
    bonds = find_bonds(lig_atoms)
    for i, j in bonds:
        ax.plot([lig_pca[i, 0], lig_pca[j, 0]], [lig_pca[i, 2], lig_pca[j, 2]],
                color=lig_col, lw=2.0, alpha=0.90, zorder=4)
    for i, atom in enumerate(lig_atoms):
        el = _element(atom)
        col = c['atoms'].get(el, lig_col) if el != 'C' else lig_col
        ax.scatter([lig_pca[i, 0]], [lig_pca[i, 2]], s=24 if el != 'C' else 13,
                   color=col, edgecolors=paper, lw=0.55, zorder=5)

    # Architectural ligand span projection ticks at top edge
    ax.axvline(float(lig_pca[:, 0].min()), color=muted, lw=0.65, ls=':', alpha=0.45, zorder=1.5)
    ax.axvline(float(lig_pca[:, 0].max()), color=muted, lw=0.65, ls=':', alpha=0.45, zorder=1.5)

    ax.set_xlim(xlim)
    ax.set_ylim(-z_lim, z_lim)
    ax.set_yticks([-8, -4, 0, 4, 8])
    ax.set_ylabel('Depth z (Å)', fontsize=8.3, color=ink)
    ax.set_xlabel('Longitudinal axis x (Å)   ·   ← buried cleft   |   1:1 locked to XY Plan   |   solvent mouth →',
                  fontsize=8.1, color=muted, labelpad=3)
    ax.tick_params(colors=muted, labelsize=7.7)
    for sp in ('top', 'right'):
        ax.spines[sp].set_visible(False)
    for sp in ('left', 'bottom'):
        ax.spines[sp].set_color(grid)
    ax.grid(axis='y', color=grid, lw=0.55)
    ax.legend(loc='upper right', frameon=False, fontsize=7.5, ncol=2, labelcolor=ink)
    return (xs_b, floor_x), (xs_f, ceil_x)


def _draw_yz_elevation(ax, back_res, front_res, lig_atoms, lig_pca, contacts, res_side, ylim, c, dark=False):
    """Right orthographic elevation (z vs y), locked pixel-exact vertically to XY Plan."""
    lx0, lx1 = float(lig_pca[:, 0].min()) - 1.5, float(lig_pca[:, 0].max()) + 1.5
    ys_b, floor_y = _extract_corridor_profile(back_res, 'y', lx0, lx1, invert=False)
    ys_f, ceil_y = _extract_corridor_profile(front_res, 'y', lx0, lx1, invert=True)

    paper = '#11151B' if dark else '#FFFFFF'
    ink = '#E2E8F0' if dark else '#1E293B'
    muted = '#94A3B8' if dark else '#64748B'
    grid = '#242B35' if dark else '#E6EBF0'
    floor_col = '#38BDF8' if dark else '#1D6F8A'
    roof_col = '#94A3B8' if dark else '#7C7365'
    lig_col = '#F1F5F9' if dark else '#1E293B'

    ax.set_facecolor(paper)
    z_lim = 9.2
    vf, vc = np.isfinite(floor_y), np.isfinite(ceil_y)
    if np.any(vf):
        ax.fill_betweenx(ys_b, -z_lim, floor_y, where=vf, color=floor_col, alpha=0.18, zorder=1)
        ax.plot(floor_y, ys_b, color=floor_col, lw=1.75, zorder=3)
    if np.any(vc):
        ax.fill_betweenx(ys_f, ceil_y, z_lim, where=vc, color=roof_col, alpha=0.16, zorder=1)
        ax.plot(ceil_y, ys_f, color=roof_col, lw=1.45, ls='--', zorder=3)

    ax.axvline(0.0, color=muted, lw=0.85, ls=':', alpha=0.75, zorder=2)

    # Contacting protein anchors in (z, y)
    for ct in contacts:
        col = type_colour(c, ct['type'])
        is_f = res_side.get(ct['ridx']) == 'front'
        pz = float(np.clip(ct['p_pt'][2], -z_lim + 0.4, z_lim - 0.4))
        ax.scatter([pz], [ct['p_pt'][1]], s=18, facecolors=paper if is_f else col,
                   edgecolors=col, lw=0.95, alpha=0.82, zorder=3.5)

    # Ligand skeleton in (z, y)
    bonds = find_bonds(lig_atoms)
    for i, j in bonds:
        ax.plot([lig_pca[i, 2], lig_pca[j, 2]], [lig_pca[i, 1], lig_pca[j, 1]],
                color=lig_col, lw=2.0, alpha=0.90, zorder=4)
    for i, atom in enumerate(lig_atoms):
        el = _element(atom)
        col = c['atoms'].get(el, lig_col) if el != 'C' else lig_col
        ax.scatter([lig_pca[i, 2]], [lig_pca[i, 1]], s=24 if el != 'C' else 13,
                   color=col, edgecolors=paper, lw=0.55, zorder=5)

    ax.axhline(float(lig_pca[:, 1].min()), color=muted, lw=0.65, ls=':', alpha=0.45, zorder=1.5)
    ax.axhline(float(lig_pca[:, 1].max()), color=muted, lw=0.65, ls=':', alpha=0.45, zorder=1.5)

    # Crisp directional header labels inside the top corners
    ax.text(-z_lim + 0.45, ylim[1] - 0.55, '← back (−z)', ha='left', va='top',
            fontsize=7.3, fontweight='bold', color=floor_col, zorder=6)
    ax.text(z_lim - 0.45, ylim[1] - 0.55, 'roof (+z) →', ha='right', va='top',
            fontsize=7.3, fontweight='bold', color=roof_col, zorder=6)

    ax.set_xlim(-z_lim, z_lim)
    ax.set_ylim(ylim)
    ax.set_xticks([-8, -4, 0, 4, 8])
    ax.yaxis.tick_right()
    ax.yaxis.set_label_position('right')
    ax.set_ylabel('Transverse axis y (Å) — 1:1 locked', fontsize=8.1, color=muted, labelpad=4)
    ax.set_xlabel('Depth z (Å)', fontsize=8.2, color=ink, labelpad=3)
    ax.tick_params(colors=muted, labelsize=7.7)
    for sp in ('top', 'left'):
        ax.spines[sp].set_visible(False)
    for sp in ('right', 'bottom'):
        ax.spines[sp].set_color(grid)
    ax.grid(axis='x', color=grid, lw=0.55)
    return (ys_b, floor_y), (ys_f, ceil_y)


# ---------------------------------------------------------------------------
# Bottom-Right Quantitative Pocket Telemetry & Bathymetry Key Card
# ---------------------------------------------------------------------------

def _draw_telemetry_card(ax, metrics, aspect_wh=1.55, dark=False):
    """Draw compact architectural telemetry dashboard in the lower-right corner."""
    card_bg = '#161B23' if dark else '#FAF9F6'
    border = '#293240' if dark else '#DCD8CF'
    ink = '#E2E8F0' if dark else '#1E293B'
    muted = '#94A3B8' if dark else '#64748B'
    accent = '#38BDF8' if dark else '#1D6F8A'
    track = '#26303E' if dark else '#E7E4DC'

    ax.set_facecolor(card_bg)
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor(border)
        sp.set_linewidth(0.95)

    # Header inside card
    ax.text(0.45, 9.28, 'POCKET TELEMETRY', fontsize=8.2, fontweight='bold',
            color=muted, va='center', ha='left')
    ax.plot([0.45, 9.55], [8.72, 8.72], color=border, lw=0.8)

    # 1. Mathematically circular Enclosure Donut Gauge (compensated for card aspect ratio!)
    pct = metrics['enclosure_pct']
    gx, gy = 1.98, 6.45
    r_out_y = 1.65
    r_in_y = 1.12
    r_out_x = r_out_y / max(0.5, aspect_wh)
    r_in_x = r_in_y / max(0.5, aspect_wh)

    def _draw_arc_ring(deg_start, deg_end, fc, z):
        th = np.linspace(np.deg2rad(deg_start), np.deg2rad(deg_end), 96)
        ox = gx + r_out_x * np.cos(th)
        oy = gy + r_out_y * np.sin(th)
        ix = gx + r_in_x * np.cos(th[::-1])
        iy = gy + r_in_y * np.sin(th[::-1])
        pts = np.column_stack([np.concatenate([ox, ix]), np.concatenate([oy, iy])])
        ax.add_patch(plt.Polygon(pts, closed=True, fc=fc, ec='none', zorder=z))

    _draw_arc_ring(0.0, 360.0, track, 2)
    ang = max(4.0, 360.0 * pct / 100.0)
    _draw_arc_ring(90.0 - ang, 90.0, accent, 3)
    ax.text(gx, gy + 0.16, f"{pct:.0f}%", ha='center', va='center',
            fontsize=11.4, fontweight='bold', color=ink, zorder=4)
    ax.text(gx, gy - 0.54, 'enclosed', ha='center', va='center',
            fontsize=6.5, color=muted, zorder=4)

    # 2. Numeric geometric readouts (right side of top row)
    kv = [
        ('Back floor', f"−{metrics['max_floor']:.1f} Å"),
        ('Roof arch', f"+{metrics['max_roof']:.1f} Å"),
        ('Span / Height', f"{metrics['lig_length']:.1f} × {metrics['canyon_height']:.1f} Å"),
        ('Floor / Roof res.', f"{metrics['n_back']} / {metrics['n_front']}"),
    ]
    y_cur = 7.78
    for k_lbl, v_str in kv:
        ax.text(3.85, y_cur, k_lbl, fontsize=7.4, color=muted, ha='left', va='center')
        ax.text(9.55, y_cur, v_str, fontsize=7.7, fontweight='bold', color=ink, ha='right', va='center')
        y_cur -= 0.90

    # 3. Contact Composition Stacked Bar
    ax.text(0.45, 3.88, f"CONTACT MIX  ({metrics['n_contacts']} total)",
            fontsize=7.0, fontweight='bold', color=muted, ha='left', va='center')
    g_cols = {
        'H-bond':      '#15803D' if not dark else '#4ADE80',
        'Water':       '#0369A1' if not dark else '#38BDF8',
        'Ionic/Metal': '#C2410C' if not dark else '#FB923C',
        'π-type':      '#BE185D' if not dark else '#F472B6',
        'Hydrophobic': '#64748B' if not dark else '#94A3B8',
    }
    tot = max(1, sum(metrics['groups'].values()))
    x_bar = 0.45
    bar_w = 9.10
    legend_parts = []
    for gname, gcnt in metrics['groups'].items():
        if gcnt <= 0:
            continue
        w = bar_w * (gcnt / tot)
        ax.add_patch(Rectangle((x_bar, 2.95), w, 0.52, fc=g_cols[gname], ec=card_bg, lw=0.7, zorder=3))
        x_bar += w
        short_lbl = {'H-bond': 'H-bond', 'Water': 'Water', 'Ionic/Metal': 'Ionic',
                     'π-type': 'π', 'Hydrophobic': 'Hydroph.'}[gname]
        legend_parts.append((short_lbl, gcnt, g_cols[gname]))

    # Evenly spaced inline counts directly beneath the stacked bar (never clips right edge!)
    n_lp = len(legend_parts)
    if n_lp:
        slot = 9.10 / max(n_lp, 1)
        for idx, (gname, gcnt, gcol) in enumerate(legend_parts):
            lx = 0.45 + idx * slot
            ax.add_patch(plt.Polygon(
                np.column_stack([
                    lx + 0.11 + (0.11 / max(0.5, aspect_wh)) * np.cos(np.linspace(0, 2 * np.pi, 24)),
                    2.38 + 0.14 * np.sin(np.linspace(0, 2 * np.pi, 24)),
                ]),
                closed=True, fc=gcol, ec='none', zorder=3,
            ))
            ax.text(lx + 0.25, 2.38, f"{gname} {gcnt}", fontsize=6.4, color=ink, va='center', ha='left')

    # 4. Bathymetric Elevation Ramp Swatch (0 -> -9 Å)
    ax.text(0.45, 1.48, 'BATHYMETRIC CAVITY DEPTH (1.5 Å terraces)',
            fontsize=6.9, fontweight='bold', color=muted, ha='left', va='center')
    cmap = _BATHY_DARK if dark else _BATHY_LIGHT
    n_sw = 36
    sw_w = 9.10 / n_sw
    for i in range(n_sw):
        col_i = cmap(i / (n_sw - 1))
        ax.add_patch(Rectangle((0.45 + i * sw_w, 0.72), sw_w + 0.02, 0.44,
                               fc=col_i, ec='none', zorder=2))
    ax.add_patch(Rectangle((0.45, 0.72), 9.10, 0.44, fill=False, ec=border, lw=0.75, zorder=3))
    for frac, lbl in ((0.0, '0 Å (rim)'), (0.33, '−3 Å'), (0.67, '−6 Å'), (1.0, '−9 Å')):
        ha = 'left' if frac == 0.0 else ('right' if frac == 1.0 else 'center')
        ax.text(0.45 + 9.10 * frac, 0.34, lbl, fontsize=6.6, color=muted, ha=ha, va='center')


# ---------------------------------------------------------------------------
# Main Public Renderer: draw_pocket_atlas
# ---------------------------------------------------------------------------

def draw_pocket_atlas(
    mapper,
    output_file='pocket_atlas.png',
    figsize=(14.4, 9.8),
    dpi=240,
    title=None,
    theme=None,
    show_hydrophobic=True,
    interactive=True,
    projection='ortho',
):
    """
    Render PandaMap's Binding-Pocket Atlas:

    * ``projection='ortho'`` (default): 3-View Orthographic Blueprint
      (XY Plan + 1:1 XZ Longitudinal + 1:1 YZ Transverse + Telemetry Card)
      and optional synchronized 3-view offline interactive HTML explorer.
    * ``projection='mollweide'``: Single-frame 360° equal-area Mollweide
      spherical cavity projection (zero front/back occlusion) with solid-angle
      radial depth distribution and hemisphere chemistry telemetry.
    """
    if projection == 'mollweide':
        m_size = (7.20, 5.15) if figsize == (14.4, 9.8) else figsize
        return draw_pocket_mollweide(
            mapper,
            output_file=output_file,
            figsize=m_size,
            dpi=dpi,
            title=title,
            theme=theme,
            show_hydrophobic=show_hydrophobic,
        )
    if projection != 'ortho':
        raise ValueError(f"Unknown atlas projection '{projection}'. Use 'ortho' or 'mollweide'.")
    c = colours(theme)
    paper = c['paper']
    dark = paper.lower() in ('#16181b', '#111111', '#000000', 'black')
    if dark:
        paper = '#11151B'
    ink = '#F1F5F9' if dark else '#15202B'
    muted = '#94A3B8' if dark else '#64748B'

    lig_atoms = [a for a in mapper.ligand_atoms if _element(a) != 'H'] or list(mapper.ligand_atoms)
    prot_atoms = [a for a in mapper.protein_atoms if _element(a) != 'H']
    if not lig_atoms or not prot_atoms:
        raise ValueError("Pocket atlas requires both ligand and protein heavy atoms.")

    lig_xyz_raw = np.array([a.coord for a in lig_atoms], dtype=float)
    prot_xyz_raw = np.array([a.coord for a in prot_atoms], dtype=float)
    prot_radii = np.array([radius_of(a) for a in prot_atoms], dtype=float)

    origin, R = _pca_frame(lig_xyz_raw, prot_xyz_raw)
    to_pca = lambda pts: (np.asarray(pts, dtype=float) - origin) @ R.T
    lig_pca = to_pca(lig_xyz_raw)
    prot_pca = to_pca(prot_xyz_raw)

    # Map protein atoms to residue metadata
    res_to_idx = {}
    prot_res_idx = np.empty(len(prot_atoms), dtype=np.int32)
    res_meta = {}
    for i, a in enumerate(prot_atoms):
        res = a.get_parent()
        rid = id(res)
        if rid not in res_to_idx:
            ridx = len(res_to_idx)
            res_to_idx[rid] = ridx
            cls, fill = residue_fill(c, res.resname.strip())
            res_meta[ridx] = {
                'res': res, 'cls': cls, 'fill': fill,
                'contacting': False, 'contacts': [],
            }
        prot_res_idx[i] = res_to_idx[rid]

    lig_id_to_i = {id(a): i for i, a in enumerate(lig_atoms)}
    bonds = find_bonds(lig_atoms)
    neighbours = [[] for _ in lig_atoms]
    for i, j in bonds:
        neighbours[i].append(j)
        neighbours[j].append(i)

    contacts = []
    multi_chain = len({
        cnt['protein_residue'].get_parent().id
        for items in mapper.interactions.values() for cnt in items
        if cnt.get('protein_residue') is not None
    }) > 1

    for itype, items in mapper.interactions.items():
        for cnt in items:
            res = cnt.get('protein_residue')
            pa = cnt.get('protein_atom')
            la = cnt.get('ligand_atom')
            if res is None or pa is None or la is None:
                continue
            ridx = res_to_idx.get(id(res))
            if ridx is None:
                continue
            res_meta[ridx]['contacting'] = True
            li = lig_id_to_i.get(id(la))
            if li is None:
                li = int(np.argmin(np.linalg.norm(lig_xyz_raw - la.coord, axis=1)))
            ring = smallest_ring(li, neighbours) if itype in _RING_TYPES else []
            l_pt = lig_pca[ring].mean(axis=0) if ring else lig_pca[li]
            p_pt = to_pca(pa.coord)
            waters = []
            for w in cnt.get('water_residues') or ():
                if 'O' in w:
                    waters.append(to_pca(w['O'].coord))
            rec = {
                'type': itype,
                'ridx': ridx,
                'res': res,
                'label': residue_label(res, multi_chain),
                'pa_name': pa.get_name().strip(),
                'la_name': la.get_name().strip(),
                'l_pt': l_pt,
                'p_pt': p_pt,
                'waters': waters,
                'distance': float(cnt['distance']),
                'is_front': bool(p_pt[2] > 0.35),
            }
            contacts.append(rec)
            res_meta[ridx]['contacts'].append(rec)

    contacts.sort(key=lambda r: -_PRIORITY.get(r['type'], 99))

    # Pocket window framed to ~1.58:1 landscape to fill the orthographic XY cell cleanly
    lx_lo, lx_hi = float(lig_pca[:, 0].min()), float(lig_pca[:, 0].max())
    ly_lo, ly_hi = float(lig_pca[:, 1].min()), float(lig_pca[:, 1].max())
    cx_pts = [lx_lo, lx_hi] + [r['p_pt'][0] for r in contacts]
    cy_pts = [ly_lo, ly_hi] + [r['p_pt'][1] for r in contacts]
    x_span = max(16.2, (max(cx_pts) - min(cx_pts)) + 11.2)
    y_span = max(10.6, (max(cy_pts) - min(cy_pts)) + 8.4)
    if x_span / y_span < 1.54:
        x_span = y_span * 1.54
    elif x_span / y_span > 1.66:
        y_span = x_span / 1.66
    mid_x = 0.5 * (min(cx_pts) + max(cx_pts))
    mid_y = 0.5 * (min(cy_pts) + max(cy_pts))
    xlim = (mid_x - 0.5 * x_span, mid_x + 0.5 * x_span)
    ylim = (mid_y - 0.5 * y_span, mid_y + 0.5 * y_span)

    # Render back bathymetric cavity (z <= 0) & front roof (z >= 0)
    back_res = _render_bathymetric_slice(
        prot_pca, prot_radii, prot_res_idx, res_meta, lig_pca,
        xlim, ylim, width=700, z_sign=1.0, dark=dark,
    )
    front_res = _render_bathymetric_slice(
        prot_pca, prot_radii, prot_res_idx, res_meta, lig_pca,
        xlim, ylim, width=420, z_sign=-1.0, dark=dark,
    )

    res_side, res_anchor = {}, {}
    for ridx, meta in res_meta.items():
        if not meta['contacting']:
            continue
        pts_p = np.array([ct['p_pt'] for ct in meta['contacts']])
        res_side[ridx] = 'front' if float(pts_p[:, 2].mean()) > 0.35 else 'back'
        res_anchor[ridx] = pts_p[:, :2].mean(axis=0)

    metrics = _compute_pocket_metrics(lig_pca, prot_pca, prot_radii, back_res, front_res, contacts, res_side)

    # ---- Assemble 2×2 True Orthographic Engineering Grid ----
    fig = plt.figure(figsize=figsize, facecolor=paper)
    gs = fig.add_gridspec(
        2, 2,
        width_ratios=[1.92, 1.0],
        height_ratios=[2.26, 1.0],
        wspace=0.042, hspace=0.115,
        left=0.052, right=0.948, top=0.875, bottom=0.112,
    )
    ax_xy = fig.add_subplot(gs[0, 0])
    ax_yz = fig.add_subplot(gs[0, 1])
    ax_xz = fig.add_subplot(gs[1, 0])
    ax_card = fig.add_subplot(gs[1, 1])

    border_col = '#293240' if dark else '#D4D0C7'
    ax_xy.set_facecolor(paper)
    for sp in ax_xy.spines.values():
        sp.set_edgecolor(border_col)
        sp.set_linewidth(0.95)

    # --- Top-Left HERO: XY Orthographic Plan View ---
    ax_xy.imshow(back_res['rgba'], origin='lower',
                 extent=[xlim[0], xlim[1], ylim[0], ylim[1]],
                 interpolation='bilinear', zorder=1)

    # Delicate orthographic alignment guide hairlines framing ligand bounds across the slab
    guide_col = '#475569' if dark else '#94A3B8'
    ax_xy.axvline(lx_lo, color=guide_col, lw=0.6, ls=':', alpha=0.35, zorder=2)
    ax_xy.axvline(lx_hi, color=guide_col, lw=0.6, ls=':', alpha=0.35, zorder=2)
    ax_xy.axhline(ly_lo, color=guide_col, lw=0.6, ls=':', alpha=0.35, zorder=2)
    ax_xy.axhline(ly_hi, color=guide_col, lw=0.6, ls=':', alpha=0.35, zorder=2)

    _draw_pandamap_ligand(ax_xy, lig_atoms, lig_pca, c, dark=dark)

    # Scale bar reserved in bottom-right of XY Plan
    sb_len = 5.0
    sb_x1 = xlim[1] - x_span * 0.032
    sb_x0 = sb_x1 - sb_len
    sb_y = ylim[0] + y_span * 0.048
    sb_rect = (sb_x0 - 0.6, ylim[0], sb_x1 + 0.6, sb_y + y_span * 0.11)

    water_pts, contact_pts = [], []
    for ct in contacts:
        if not show_hydrophobic and ct['type'] in _HYDROPHOBIC_SET:
            continue
        contact_pts.append(ct['p_pt'][:2])
        for w in ct['waters']:
            water_pts.append(w[:2])

    hero_anchors = {
        ridx: res_anchor[ridx]
        for ridx in res_anchor
        if show_hydrophobic or any(ct['type'] not in _HYDROPHOBIC_SET for ct in res_meta[ridx]['contacts'])
    }
    hero_box_w = x_span * 0.104
    hero_box_h = y_span * 0.056
    hero_pos = _place_perimeter_labels(
        hero_anchors, lig_pca, xlim, ylim,
        box_w=hero_box_w, box_h=hero_box_h,
        avoid_pts=water_pts + contact_pts,
        exclude_rects=[sb_rect],
    )

    used_types = set()
    hbond_candidates = []
    for ct in contacts:
        itype = ct['type']
        if not show_hydrophobic and itype in _HYDROPHOBIC_SET:
            continue
        used_types.add(itype)
        col = type_colour(c, itype)
        ls = INTERACTION_STYLE.get(itype, ('', '', '--'))[2]
        is_front = res_side.get(ct['ridx']) == 'front'
        lw = 2.05 if itype in ('hydrogen_bonds', 'water_bridges') else (1.55 if not is_front else 1.15)
        alpha = 0.94 if not is_front else 0.60

        if ct['waters']:
            pts_chain = [ct['l_pt'][:2]] + [w[:2] for w in ct['waters']] + [ct['p_pt'][:2]]
            for a, b in zip(pts_chain, pts_chain[1:]):
                ax_xy.plot([a[0], b[0]], [a[1], b[1]], color=col, lw=lw, ls=':', alpha=alpha, zorder=9)
            for w in ct['waters']:
                ax_xy.add_patch(Circle(w[:2], 0.42, fc='#E0F2FE', ec=col, lw=1.35, zorder=10))
                ax_xy.text(w[0], w[1], 'W', ha='center', va='center', fontsize=6.6,
                           fontweight='bold', color='#0C4A6E', zorder=11)
        else:
            ax_xy.plot([ct['l_pt'][0], ct['p_pt'][0]], [ct['l_pt'][1], ct['p_pt'][1]],
                       color=col, lw=lw, ls=ls, alpha=alpha, zorder=9)
            if itype == 'hydrogen_bonds':
                hbond_candidates.append((ct['distance'], ct, col))

        ax_xy.scatter(
            [ct['p_pt'][0]], [ct['p_pt'][1]],
            s=38 if not is_front else 26,
            facecolors=col if not is_front else paper,
            edgecolors=paper if not is_front else col,
            linewidths=1.15, zorder=10,
        )

    # Collision-free H-bond distance pills
    pill_w = x_span * 0.055
    pill_h = y_span * 0.036
    placed_pills = []
    het_xy = np.array([lig_pca[i, :2] for i, a in enumerate(lig_atoms) if _element(a) != 'C']) \
        if any(_element(a) != 'C' for a in lig_atoms) else np.empty((0, 2))
    badge_centers = list(hero_pos.values())
    hbond_candidates.sort(key=lambda item: item[0])
    seen_hb_res = set()
    for dist_val, ct, col in hbond_candidates:
        if ct['ridx'] in seen_hb_res and len(hbond_candidates) > 5:
            continue
        p0, p1 = ct['l_pt'][:2], ct['p_pt'][:2]
        seg = p1 - p0
        slen = float(np.linalg.norm(seg)) + 1e-6
        perp = np.array([-seg[1], seg[0]]) / slen
        chosen = None
        het_cx, het_cy = 0.5 * pill_w + 0.44, 0.5 * pill_h + 0.44
        for t, off in (
            (0.55, 0.0), (0.68, 0.0), (0.42, 0.0),
            (0.55, 0.48), (0.55, -0.48),
            (0.75, 0.46), (0.75, -0.46),
            (0.50, 0.92), (0.50, -0.92),
        ):
            cand = p0 + t * seg + off * perp
            if any(abs(cand[0] - px0) < pill_w * 1.05 and abs(cand[1] - py0) < pill_h * 1.12
                   for px0, py0 in placed_pills):
                continue
            if any(abs(cand[0] - bx) < 0.5 * (hero_box_w + pill_w) and abs(cand[1] - by) < 0.5 * (hero_box_h + pill_h)
                   for bx, by in badge_centers):
                continue
            if len(het_xy) and np.any((np.abs(het_xy[:, 0] - cand[0]) < het_cx)
                                      & (np.abs(het_xy[:, 1] - cand[1]) < het_cy)):
                continue
            if water_pts and any(np.linalg.norm(np.asarray(w) - cand) < 0.90 for w in water_pts):
                continue
            chosen = cand
            break
        if chosen is not None:
            placed_pills.append(chosen)
            seen_hb_res.add(ct['ridx'])
            ax_xy.text(
                chosen[0], chosen[1], f"{dist_val:.1f} Å", ha='center', va='center',
                fontsize=6.4, fontweight='bold', color=col, zorder=11,
                bbox=dict(boxstyle='round,pad=0.13', fc=paper, ec=col, lw=0.75, alpha=0.95),
            )

    # Crisp PandaMap rounded pill residue badges
    for ridx, lp in hero_pos.items():
        anc = hero_anchors[ridx]
        is_front = res_side[ridx] == 'front'
        ax_xy.plot([anc[0], lp[0]], [anc[1], lp[1]],
                   color='#64748B' if not dark else '#94A3B8',
                   lw=0.85, ls='--' if is_front else '-', alpha=0.72, zorder=8)
        lbl = residue_label(res_meta[ridx]['res'], multi_chain) + (' ↑' if is_front else '')
        ax_xy.text(
            lp[0], lp[1], lbl, ha='center', va='center', fontsize=8.0, fontweight='bold',
            color=c['text'], zorder=12,
            bbox=dict(
                boxstyle='round,pad=0.26',
                fc=res_meta[ridx]['fill'],
                ec=c['edge'],
                lw=1.15 if not is_front else 1.0,
                ls='-' if not is_front else '--',
                alpha=0.96 if not is_front else 0.90,
            ),
        )

    # 5 Å scale bar
    ax_xy.plot([sb_x0, sb_x1], [sb_y, sb_y], color=ink, lw=2.2, solid_capstyle='butt', zorder=13)
    ax_xy.plot([sb_x0, sb_x0], [sb_y - 0.16, sb_y + 0.16], color=ink, lw=1.4, zorder=13)
    ax_xy.plot([sb_x1, sb_x1], [sb_y - 0.16, sb_y + 0.16], color=ink, lw=1.4, zorder=13)
    ax_xy.text(0.5 * (sb_x0 + sb_x1), sb_y + 0.24, '5 Å', ha='center', va='bottom',
               fontsize=8.2, fontweight='bold', color=ink, zorder=13)

    # Subtle open-solvent watermark label if ample unobstructed open space exists
    solvent_cols = (~back_res['cut_mask']) & (~back_res['valid_wall'])
    if solvent_cols.sum() > 450:
        dist_from_solid = _fast_edt_2d(~solvent_cols) * back_res['px_size']
        sy_idx, sx_idx = np.where(dist_from_solid >= 1.0)
        if len(sx_idx):
            step = max(1, len(sx_idx) // 300)
            best_score, best_pt = -1.0, None
            for k in range(0, len(sx_idx), step):
                sx_v = float(back_res['xs'][sx_idx[k]])
                sy_v = float(back_res['ys'][sy_idx[k]])
                if sx_v < xlim[0] + 1.6 or sx_v > xlim[1] - 1.6 or sy_v < ylim[0] + 1.1 or sy_v > ylim[1] - 1.1:
                    continue
                if sb_rect[0] - 1.2 <= sx_v <= sb_rect[2] + 0.5 and sb_rect[1] <= sy_v <= sb_rect[3] + 1.0:
                    continue
                if any(abs(sx_v - bx) < hero_box_w * 0.95 and abs(sy_v - by) < hero_box_h * 1.45
                       for bx, by in badge_centers):
                    continue
                sc = float(dist_from_solid[sy_idx[k], sx_idx[k]])
                if sc > best_score:
                    best_score, best_pt = sc, (sx_v, sy_v)
            if best_pt is not None and best_score >= 1.15:
                ax_xy.text(best_pt[0], best_pt[1], 'SOLVENT\nOPEN', ha='center', va='center',
                           fontsize=7.0, fontweight='bold',
                           color='#0284C7' if not dark else '#38BDF8', alpha=0.72, zorder=12)

    ax_xy.set_xlim(xlim)
    ax_xy.set_ylim(ylim)
    ax_xy.set_aspect('equal')
    ax_xy.set_anchor('W')
    ax_xy.set_xticks([])
    ax_xy.set_yticks([])
    ax_xy.set_title('XY PLAN VIEW  ·  Bathymetric Connolly Pocket & Contact Map',
                    loc='left', fontsize=9.8, fontweight='bold', color=ink, pad=7)

    # --- Top-Right: YZ Transverse Orthographic Elevation (1:1 locked in Y) ---
    yz_curves = _draw_yz_elevation(ax_yz, back_res, front_res, lig_atoms, lig_pca, contacts, res_side, ylim, c, dark=dark)
    ax_yz.set_title('YZ TRANSVERSE ELEVATION', loc='left', fontsize=9.2, fontweight='bold', color=ink, pad=7)

    # --- Bottom-Left: XZ Longitudinal Orthographic Elevation (1:1 locked in X) ---
    xz_curves = _draw_xz_elevation(ax_xz, back_res, front_res, lig_atoms, lig_pca, contacts, res_side, xlim, c, dark=dark)
    ax_xz.set_title('XZ LONGITUDINAL ELEVATION  ·  Back Floor vs. Front Roof',
                    loc='left', fontsize=9.2, fontweight='bold', color=ink, pad=6)

    # Pixel-exact 3-view orthographic alignment with crisp uniform architectural gutter!
    fig.canvas.draw()
    b_xy = ax_xy.get_position()
    b_yz = ax_yz.get_position()
    b_xz = ax_xz.get_position()
    gap_x = 0.026
    right_x0 = b_xy.x1 + gap_x
    right_w = max(0.24, 0.948 - right_x0)
    ax_xz.set_position([b_xy.x0, b_xz.y0, b_xy.width, b_xz.height])
    ax_yz.set_position([right_x0, b_xy.y0, right_w, b_xy.height])
    ax_card.set_position([right_x0, b_xz.y0, right_w, b_xz.height])

    # Now draw the Telemetry Card using its EXACT realized physical aspect ratio so donut is a true circle!
    card_aspect = (right_w * figsize[0]) / max(1e-4, b_xz.height * figsize[1])
    _draw_telemetry_card(ax_card, metrics, aspect_wh=card_aspect, dark=dark)

    # Editorial Swiss Masthead
    main_title = title or default_title(mapper, 'Pocket Atlas')
    fig.text(b_xy.x0, 0.960, main_title, fontsize=14.6, fontweight='bold', color=ink, va='center')
    fig.text(
        b_xy.x0, 0.929,
        f"3-View Orthographic Connolly SES Blueprint  ·  {metrics['enclosure_pct']:.0f}% enclosed  ·  "
        f"{metrics['n_contacts']} contacts ({metrics['n_back']} floor, {metrics['n_front']} roof residues)",
        fontsize=9.0, color=muted, va='center',
    )
    fig.add_artist(Line2D(
        [b_xy.x0, right_x0 + right_w], [0.908, 0.908],
        transform=fig.transFigure, color=border_col, lw=0.95,
    ))

    # Unified bottom legend strip
    slab_fc = '#252A32' if dark else '#F2F0EB'
    badge_fc = residue_fill(c, 'LEU')[1]
    handles = [
        Patch(fc=slab_fc, ec=border_col, lw=1.0, label='Protein cut slab (z = 0)'),
        Patch(fc='#5596A3' if not dark else '#2A5564', ec='none', label='Bathymetric cavity (1.5 Å steps)'),
        Patch(fc=badge_fc, ec=c['edge'], lw=1.1, label='Back floor residue'),
        Patch(fc=badge_fc, ec=c['edge'], lw=1.0, ls='--', label='Front roof residue (↑)'),
    ]
    for t in INTERACTION_STYLE:
        if t in used_types:
            lbl, _, ls, _ = INTERACTION_STYLE[t]
            handles.append(Line2D([], [], color=type_colour(c, t), lw=2.0, ls=ls, label=lbl))
    fig.legend(
        handles=handles, loc='lower center', bbox_to_anchor=(0.50, 0.012),
        ncol=min(6, len(handles)), frameon=False, fontsize=8.0,
        handlelength=1.8, columnspacing=1.2, labelcolor=ink,
    )

    os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)
    is_html_only = os.path.splitext(output_file)[1].lower() == '.html'
    if not is_html_only:
        fig.savefig(output_file, dpi=dpi, facecolor=paper)
        logger.info(f"3-View Orthographic Pocket Atlas saved to {output_file}")
    plt.close(fig)

    if interactive or is_html_only:
        html_path = output_file if is_html_only else os.path.splitext(output_file)[0] + '.html'
        _write_atlas_html(
            html_path, main_title, back_res, front_res, xz_curves, yz_curves,
            lig_atoms, lig_pca, contacts, res_meta, res_side, res_anchor, hero_pos,
            xlim, ylim, metrics, multi_chain, c, dark,
        )
    return output_file


# ---------------------------------------------------------------------------
# Synchronized 3-View Interactive Offline HTML Explorer (*_atlas.html)
# ---------------------------------------------------------------------------

def _rgba_data_uri(rgba):
    from PIL import Image
    arr = np.clip(rgba * 255.0, 0, 255).astype(np.uint8)[::-1]
    buf = io.BytesIO()
    Image.fromarray(arr, mode='RGBA').save(buf, format='PNG', optimize=True)
    return 'data:image/png;base64,' + base64.b64encode(buf.getvalue()).decode('ascii')


def _polyline_path(xs, ys, map_x, map_y):
    segs = []
    cur = []
    for xv, yv in zip(xs, ys):
        if np.isfinite(xv) and np.isfinite(yv):
            cur.append(f"{map_x(float(xv)):.1f},{map_y(float(yv)):.1f}")
        elif cur:
            if len(cur) > 1:
                segs.append('M' + ' L'.join(cur))
            cur = []
    if len(cur) > 1:
        segs.append('M' + ' L'.join(cur))
    return ' '.join(segs)


def _write_atlas_html(
    path, title, back_res, front_res, xz_curves, yz_curves,
    lig_atoms, lig_pca, contacts, res_meta, res_side, res_anchor, hero_pos,
    xlim, ylim, metrics, multi_chain, c, dark,
):
    """Write a self-contained offline 3-view synchronized CAD HTML explorer."""
    esc = lambda s: _html.escape(str(s), quote=True)
    bg_back = _rgba_data_uri(back_res['rgba'])
    bg_front = _rgba_data_uri(front_res['rgba'])

    x0, x1 = xlim
    y0, y1 = ylim
    z_lim = 9.2

    # Master SVG coordinate grid: XY (660 x 440), YZ (240 x 440), XZ (660 x 190), Card (240 x 190)
    W_xy = 660.0
    H_xy = round(W_xy * (y1 - y0) / max(1e-6, (x1 - x0)))
    W_yz = 230.0
    H_xz = 195.0
    GAP = 22.0
    TOT_W = W_xy + GAP + W_yz
    TOT_H = H_xy + GAP + H_xz

    sx_xy = lambda x: (x - x0) / (x1 - x0) * W_xy
    sy_xy = lambda y: (y1 - y) / (y1 - y0) * H_xy
    # XZ panel origin: (0, H_xy + GAP)
    sx_xz = sx_xy
    sy_xz = lambda z: (H_xy + GAP) + (z_lim - z) / (2.0 * z_lim) * H_xz
    # YZ panel origin: (W_xy + GAP, 0)
    sx_yz = lambda z: (W_xy + GAP) + (z + z_lim) / (2.0 * z_lim) * W_yz
    sy_yz = sy_xy

    paper = '#11151B' if dark else '#FFFFFF'
    card_bg = '#161B23' if dark else '#FAF9F6'
    ink = '#F1F5F9' if dark else '#15202B'
    muted = '#94A3B8' if dark else '#64748B'
    bdr = '#293240' if dark else '#D4D0C7'
    floor_col = '#38BDF8' if dark else '#1D6F8A'
    roof_col = '#94A3B8' if dark else '#7C7365'
    lig_core = '#F1F5F9' if dark else '#1E293B'
    lig_halo = '#0D131A' if dark else '#FFFFFF'

    bonds = find_bonds(lig_atoms)
    # XY, XZ, YZ ligand SVG layers
    lig_xy, lig_xz, lig_yz = [], [], []
    for i, j in bonds:
        lig_xy.append(
            f'<line x1="{sx_xy(lig_pca[i,0]):.1f}" y1="{sy_xy(lig_pca[i,1]):.1f}" '
            f'x2="{sx_xy(lig_pca[j,0]):.1f}" y2="{sy_xy(lig_pca[j,1]):.1f}" '
            f'stroke="{lig_halo}" stroke-width="4.6" stroke-linecap="round" opacity="0.88"/>'
            f'<line x1="{sx_xy(lig_pca[i,0]):.1f}" y1="{sy_xy(lig_pca[i,1]):.1f}" '
            f'x2="{sx_xy(lig_pca[j,0]):.1f}" y2="{sy_xy(lig_pca[j,1]):.1f}" '
            f'stroke="{lig_core}" stroke-width="2.4" stroke-linecap="round"/>'
        )
        lig_xz.append(
            f'<line x1="{sx_xz(lig_pca[i,0]):.1f}" y1="{sy_xz(lig_pca[i,2]):.1f}" '
            f'x2="{sx_xz(lig_pca[j,0]):.1f}" y2="{sy_xz(lig_pca[j,2]):.1f}" '
            f'stroke="{lig_core}" stroke-width="2.2" stroke-linecap="round"/>'
        )
        lig_yz.append(
            f'<line x1="{sx_yz(lig_pca[i,2]):.1f}" y1="{sy_yz(lig_pca[i,1]):.1f}" '
            f'x2="{sx_yz(lig_pca[j,2]):.1f}" y2="{sy_yz(lig_pca[j,1]):.1f}" '
            f'stroke="{lig_core}" stroke-width="2.2" stroke-linecap="round"/>'
        )

    for i, atom in enumerate(lig_atoms):
        el = _element(atom)
        col = c['atoms'].get(el, lig_core) if el != 'C' else lig_core
        if el != 'C':
            cx, cy = sx_xy(lig_pca[i, 0]), sy_xy(lig_pca[i, 1])
            lig_xy.append(
                f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="8.2" fill="{lig_halo}" stroke="{col}" stroke-width="1.6"/>'
                f'<text x="{cx:.1f}" y="{cy:.1f}" fill="{col}" font-size="9.5" font-weight="700" '
                f'text-anchor="middle" dominant-baseline="central">{esc(el.capitalize())}</text>'
            )
        lig_xz.append(f'<circle cx="{sx_xz(lig_pca[i,0]):.1f}" cy="{sy_xz(lig_pca[i,2]):.1f}" r="{4.2 if el!="C" else 2.8}" fill="{col}" stroke="{paper}" stroke-width="0.9"/>')
        lig_yz.append(f'<circle cx="{sx_yz(lig_pca[i,2]):.1f}" cy="{sy_yz(lig_pca[i,1]):.1f}" r="{4.2 if el!="C" else 2.8}" fill="{col}" stroke="{paper}" stroke-width="0.9"/>')

    # Elevation canyon curve paths (subsampled cleanly)
    (xs_b, fl_x), (xs_f, cl_x) = xz_curves
    (ys_b, fl_y), (ys_f, cl_y) = yz_curves
    p_fl_x = _polyline_path(xs_b[::3], fl_x[::3], sx_xz, sy_xz)
    p_cl_x = _polyline_path(xs_f[::2], cl_x[::2], sx_xz, sy_xz)
    p_fl_y = _polyline_path(fl_y[::3], ys_b[::3], sx_yz, sy_yz)
    p_cl_y = _polyline_path(cl_y[::2], ys_f[::2], sx_yz, sy_yz)

    # Contacts across ALL THREE VIEWS simultaneously tagged with data-res="r{ridx}"!
    edges_svg, elev_dots_svg, nodes_svg = [], [], []
    dash_map = {'-': '', '--': '6 4', ':': '2 4'}
    for ct in contacts:
        ridx = ct['ridx']
        side = res_side[ridx]
        col = type_colour(c, ct['type'])
        ls = dash_map.get(INTERACTION_STYLE.get(ct['type'], ('', '', '--'))[2], '')
        hyd = 'hyd' if ct['type'] in _HYDROPHOBIC_SET else 'pol'
        tip = (f"{ct['label']} {ct['pa_name']} ↔ {ct['la_name']} · "
               f"{INTERACTION_STYLE.get(ct['type'], (ct['type'],))[0]} · "
               f"{ct['distance']:.2f} Å · z = {ct['p_pt'][2]:+.1f} Å ({'roof' if side == 'front' else 'floor'})")
        xa, ya = sx_xy(ct['l_pt'][0]), sy_xy(ct['l_pt'][1])
        xb, yb = sx_xy(ct['p_pt'][0]), sy_xy(ct['p_pt'][1])
        edges_svg.append(
            f'<line class="sync r{ridx} side-{side} {hyd}" x1="{xa:.1f}" y1="{ya:.1f}" '
            f'x2="{xb:.1f}" y2="{yb:.1f}" stroke="{col}" stroke-width="2.2" '
            f'stroke-dasharray="{ls}" data-tip="{esc(tip)}" data-res="r{ridx}"/>'
            f'<circle class="sync r{ridx} side-{side} {hyd}" cx="{xb:.1f}" cy="{yb:.1f}" '
            f'r="4.2" fill="{paper if side=="front" else col}" stroke="{col}" stroke-width="1.5" '
            f'data-tip="{esc(tip)}" data-res="r{ridx}"/>'
        )
        # Synchronized 3D anchor dots on XZ and YZ elevations!
        pz = float(np.clip(ct['p_pt'][2], -z_lim + 0.4, z_lim - 0.4))
        elev_dots_svg.append(
            f'<circle class="sync r{ridx} side-{side} {hyd}" cx="{sx_xz(ct["p_pt"][0]):.1f}" '
            f'cy="{sy_xz(pz):.1f}" r="4.0" fill="{paper if side=="front" else col}" '
            f'stroke="{col}" stroke-width="1.4" data-tip="{esc(tip)}" data-res="r{ridx}"/>'
            f'<circle class="sync r{ridx} side-{side} {hyd}" cx="{sx_yz(pz):.1f}" '
            f'cy="{sy_yz(ct["p_pt"][1]):.1f}" r="4.0" fill="{paper if side=="front" else col}" '
            f'stroke="{col}" stroke-width="1.4" data-tip="{esc(tip)}" data-res="r{ridx}"/>'
        )

    for ridx, lp in hero_pos.items():
        side = res_side[ridx]
        anc = res_anchor[ridx]
        lbl = residue_label(res_meta[ridx]['res'], multi_chain) + (' ↑' if side == 'front' else '')
        types = ', '.join(dict.fromkeys(
            INTERACTION_STYLE.get(ct['type'], (ct['type'],))[0] for ct in res_meta[ridx]['contacts']
        ))
        is_hyd_only = all(ct['type'] in _HYDROPHOBIC_SET for ct in res_meta[ridx]['contacts'])
        hyd = 'hyd' if is_hyd_only else 'pol'
        tip = f"{lbl.replace(' ↑','')} ({'front roof' if side == 'front' else 'back floor'}): {types}"
        lx, ly = sx_xy(lp[0]), sy_xy(lp[1])
        axp, ayp = sx_xy(anc[0]), sy_xy(anc[1])
        nodes_svg.append(
            f'<line class="sync r{ridx} side-{side} {hyd}" x1="{axp:.1f}" y1="{ayp:.1f}" '
            f'x2="{lx:.1f}" y2="{ly:.1f}" stroke="{muted}" stroke-width="1.0" '
            f'stroke-dasharray="{"4 3" if side=="front" else ""}"/>'
            f'<g class="sync badge r{ridx} side-{side} {hyd}" transform="translate({lx:.1f} {ly:.1f})" '
            f'data-tip="{esc(tip)}" data-res="r{ridx}">'
            f'<rect x="-36" y="-10.5" width="72" height="21" rx="6" fill="{res_meta[ridx]["fill"]}" '
            f'stroke="{c["edge"]}" stroke-width="1.3" stroke-dasharray="{"4 3" if side=="front" else ""}"/>'
            f'<text x="0" y="0" fill="{c["text"]}" font-size="10" font-weight="700" '
            f'text-anchor="middle" dominant-baseline="central">{esc(lbl)}</text></g>'
        )

    card_x = W_xy + GAP
    card_y = H_xy + GAP
    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{esc(title)} — PandaMap 3-View Pocket Atlas</title>
<style>
  body{{margin:0;background:{paper};color:{ink};font:14px/1.45 "Helvetica Neue",Helvetica,Arial,sans-serif}}
  main{{max-width:980px;margin:0 auto;padding:18px 16px;text-align:center}}
  h1{{font-size:20px;margin:0 0 4px}}
  .sub{{color:{muted};font-size:12.5px;margin:0 0 12px}}
  .bar{{display:flex;flex-wrap:wrap;gap:8px;justify-content:center;margin-bottom:10px}}
  button,label{{font:inherit;font-size:12.5px;padding:5px 12px;border-radius:8px;border:1px solid {bdr};
               background:transparent;color:{ink};cursor:pointer;user-select:none}}
  button.on{{background:{floor_col};color:{paper if dark else "#fff"};border-color:{floor_col};font-weight:600}}
  svg{{width:100%;max-width:{TOT_W:.0f}px;height:auto;display:block;margin:0 auto}}
  .sync{{transition:opacity .14s;cursor:pointer}}
  svg.focus .sync{{opacity:.11}}
  svg.focus .hi{{opacity:1 !important}}
  svg.no-front .side-front{{display:none}}
  svg.no-hyd .hyd{{display:none}}
  #tip{{position:fixed;display:none;pointer-events:none;background:#0f172a;color:#f8fafc;
       padding:6px 10px;border-radius:6px;font-size:12.5px;z-index:20;box-shadow:0 4px 14px rgba(0,0,0,.28)}}
</style></head><body><main>
<h1>{esc(title)}</h1>
<p class="sub">3-View Orthographic Connolly SES Blueprint · {metrics['enclosure_pct']:.0f}% enclosed · Move cursor over XY Plan for synchronized 3-axis crosshairs</p>
<div class="bar">
  <button id="v-back" class="on">Back Floor (XY)</button>
  <button id="v-front">Lifted Roof (XY)</button>
  <label><input id="chk-front" type="checkbox" checked> Roof Contacts (↑)</label>
  <label><input id="chk-hyd" type="checkbox" checked> Hydrophobic / Alkyl-π</label>
</div>
<svg id="atlas" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {TOT_W:.0f} {TOT_H:.0f}">
  <!-- XY Plan View -->
  <g id="pane-xy">
    <image id="bg-back" href="{bg_back}" x="0" y="0" width="{W_xy:.0f}" height="{H_xy:.0f}"/>
    <image id="bg-front" href="{bg_front}" x="0" y="0" width="{W_xy:.0f}" height="{H_xy:.0f}" style="display:none"/>
    <rect x="0" y="0" width="{W_xy:.0f}" height="{H_xy:.0f}" fill="none" stroke="{bdr}" stroke-width="1.2"/>
    <g id="lig-xy">{''.join(lig_xy)}</g>
    <g id="edges-xy">{''.join(edges_svg)}</g>
    <g id="nodes-xy">{''.join(nodes_svg)}</g>
  </g>
  <!-- YZ Transverse Elevation -->
  <g id="pane-yz">
    <rect x="{W_xy+GAP:.0f}" y="0" width="{W_yz:.0f}" height="{H_xy:.0f}" fill="{paper}" stroke="{bdr}" stroke-width="1.2"/>
    <line x1="{sx_yz(0):.1f}" y1="0" x2="{sx_yz(0):.1f}" y2="{H_xy:.0f}" stroke="{muted}" stroke-dasharray="3 3" opacity="0.6"/>
    <path d="{p_fl_y}" fill="none" stroke="{floor_col}" stroke-width="2"/>
    <path d="{p_cl_y}" fill="none" stroke="{roof_col}" stroke-width="1.6" stroke-dasharray="5 3"/>
    <g>{''.join(lig_yz)}</g>
    <text x="{W_xy+GAP+8:.0f}" y="15" fill="{floor_col}" font-size="10" font-weight="700">← back (−z)</text>
    <text x="{TOT_W-8:.0f}" y="15" fill="{roof_col}" font-size="10" font-weight="700" text-anchor="end">roof (+z) →</text>
  </g>
  <!-- XZ Longitudinal Elevation -->
  <g id="pane-xz">
    <rect x="0" y="{H_xy+GAP:.0f}" width="{W_xy:.0f}" height="{H_xz:.0f}" fill="{paper}" stroke="{bdr}" stroke-width="1.2"/>
    <line x1="0" y1="{sy_xz(0):.1f}" x2="{W_xy:.0f}" y2="{sy_xz(0):.1f}" stroke="{muted}" stroke-dasharray="3 3" opacity="0.6"/>
    <path d="{p_fl_x}" fill="none" stroke="{floor_col}" stroke-width="2"/>
    <path d="{p_cl_x}" fill="none" stroke="{roof_col}" stroke-width="1.6" stroke-dasharray="5 3"/>
    <g>{''.join(lig_xz)}</g>
    <text x="10" y="{H_xy+GAP+15:.0f}" fill="{muted}" font-size="10" font-weight="700">XZ LONGITUDINAL ELEVATION (1:1 locked in X)</text>
  </g>
  <!-- Synchronized 3D anchor dots on XZ & YZ -->
  <g id="elev-dots">{''.join(elev_dots_svg)}</g>
  <!-- Telemetry Card -->
  <g id="pane-card">
    <rect x="{card_x:.0f}" y="{card_y:.0f}" width="{W_yz:.0f}" height="{H_xz:.0f}" rx="6" fill="{card_bg}" stroke="{bdr}" stroke-width="1.2"/>
    <text x="{card_x+14:.0f}" y="{card_y+24:.0f}" fill="{muted}" font-size="10.5" font-weight="700">POCKET TELEMETRY</text>
    <text x="{card_x+14:.0f}" y="{card_y+62:.0f}" fill="{floor_col}" font-size="28" font-weight="800">{metrics['enclosure_pct']:.0f}%</text>
    <text x="{card_x+86:.0f}" y="{card_y+56:.0f}" fill="{ink}" font-size="11.5" font-weight="600">3D enclosed</text>
    <text x="{card_x+86:.0f}" y="{card_y+71:.0f}" fill="{muted}" font-size="10.5">solid-angle burial</text>
    <text x="{card_x+14:.0f}" y="{card_y+105:.0f}" fill="{muted}" font-size="11">Back floor: <tspan fill="{ink}" font-weight="700">−{metrics['max_floor']:.1f} Å</tspan></text>
    <text x="{card_x+14:.0f}" y="{card_y+125:.0f}" fill="{muted}" font-size="11">Roof arch: <tspan fill="{ink}" font-weight="700">+{metrics['max_roof']:.1f} Å</tspan></text>
    <text x="{card_x+14:.0f}" y="{card_y+145:.0f}" fill="{muted}" font-size="11">Floor / Roof res.: <tspan fill="{ink}" font-weight="700">{metrics['n_back']} / {metrics['n_front']}</tspan></text>
    <text x="{card_x+14:.0f}" y="{card_y+165:.0f}" fill="{muted}" font-size="11">Total contacts: <tspan fill="{ink}" font-weight="700">{metrics['n_contacts']}</tspan></text>
  </g>
  <!-- Live 3-axis synchronized crosshairs -->
  <line id="xh-v" x1="0" y1="0" x2="0" y2="{TOT_H:.0f}" stroke="{floor_col}" stroke-width="1" stroke-dasharray="4 3" opacity="0" pointer-events="none"/>
  <line id="xh-h" x1="0" y1="0" x2="{TOT_W:.0f}" y2="0" stroke="{floor_col}" stroke-width="1" stroke-dasharray="4 3" opacity="0" pointer-events="none"/>
</svg>
</main><div id="tip"></div>
<script>
const svg=document.getElementById('atlas'),tip=document.getElementById('tip');
const bgB=document.getElementById('bg-back'),bgF=document.getElementById('bg-front');
const bB=document.getElementById('v-back'),bF=document.getElementById('v-front');
const xhv=document.getElementById('xh-v'),xhh=document.getElementById('xh-h');
bB.onclick=()=>{{bgB.style.display='';bgF.style.display='none';bB.classList.add('on');bF.classList.remove('on');}};
bF.onclick=()=>{{bgF.style.display='';bgB.style.display='none';bF.classList.add('on');bB.classList.remove('on');}};
document.getElementById('chk-front').onchange=e=>svg.classList.toggle('no-front',!e.target.checked);
document.getElementById('chk-hyd').onchange=e=>svg.classList.toggle('no-hyd',!e.target.checked);
svg.addEventListener('mousemove',ev=>{{
  const pt=svg.createSVGPoint();pt.x=ev.clientX;pt.y=ev.clientY;
  const p=pt.matrixTransform(svg.getScreenCTM().inverse());
  if(p.x>=0&&p.x<={W_xy:.1f}&&p.y>=0&&p.y<={H_xy:.1f}){{
    xhv.setAttribute('x1',p.x);xhv.setAttribute('x2',p.x);xhv.setAttribute('opacity','0.55');
    xhh.setAttribute('y1',p.y);xhh.setAttribute('y2',p.y);xhh.setAttribute('opacity','0.55');
  }}else{{xhv.setAttribute('opacity','0');xhh.setAttribute('opacity','0');}}
}});
svg.addEventListener('mouseleave',()=>{{xhv.setAttribute('opacity','0');xhh.setAttribute('opacity','0');}});
svg.querySelectorAll('[data-res]').forEach(el=>{{
  el.addEventListener('mouseenter',()=>{{
    svg.classList.add('focus');
    svg.querySelectorAll('.'+el.dataset.res).forEach(x=>x.classList.add('hi'));
  }});
  el.addEventListener('mousemove',ev=>{{
    tip.textContent=el.dataset.tip;tip.style.display='block';
    tip.style.left=Math.min(ev.clientX+14,innerWidth-tip.offsetWidth-8)+'px';
    tip.style.top=Math.min(ev.clientY+14,innerHeight-tip.offsetHeight-8)+'px';
  }});
  el.addEventListener('mouseleave',()=>{{
    svg.classList.remove('focus');
    svg.querySelectorAll('.hi').forEach(x=>x.classList.remove('hi'));
    tip.style.display='none';
  }});
}});
</script></body></html>"""
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(page)
    logger.info(f"Interactive 3-View Pocket Atlas saved to {path}")
    return path


# ---------------------------------------------------------------------------
# 360-Degree Equal-Area Mollweide Cavity Projection (Zero Occlusion)
# ---------------------------------------------------------------------------

def _mollweide_raycast(prot_pca, prot_radii, prot_classes, n_lon=240, n_lat=120, r_max=13.5):
    """
    Vectorized 360° spherical ray-casting from the ligand centroid (origin in
    PCA frame) onto a (n_lat, n_lon) longitude x latitude grid.

    Returns ``lon`` (n_lon,), ``lat`` (n_lat,), ``r_wall`` (n_lat, n_lon) in A,
    ``is_solvent`` (n_lat, n_lon) bool mask, and ``chem_id`` (n_lat, n_lon)
    int8 class map (0=Hydrophobic, 1=Polar, 2=Negative, 3=Positive, -1=Solvent).
    """
    lon = np.linspace(-math.pi, math.pi, n_lon, dtype=np.float32)
    lat = np.linspace(-0.5 * math.pi, 0.5 * math.pi, n_lat, dtype=np.float32)
    LON, LAT = np.meshgrid(lon, lat)
    ux = (np.cos(LAT) * np.cos(LON)).ravel()
    uy = (np.cos(LAT) * np.sin(LON)).ravel()
    uz = np.sin(LAT).ravel()
    U = np.column_stack([ux, uy, uz]).astype(np.float32)   # (M, 3)
    M = U.shape[0]

    # Restrict to protein atoms within r_max + max_r of centroid
    p_dist = np.linalg.norm(prot_pca, axis=1)
    keep = p_dist <= (r_max + 4.5)
    P = prot_pca[keep].astype(np.float32)
    R = (prot_radii[keep] + 0.35).astype(np.float32)
    C = prot_classes[keep].astype(np.int8)

    r_wall = np.full(M, r_max, dtype=np.float32)
    chem_id = np.full(M, -1, dtype=np.int8)

    if len(P):
        p2 = np.sum(P * P, axis=1)      # (K,)
        r2 = R * R                      # (K,)
        # Chunk over protein atoms to keep peak RAM tiny (< 10 MB)
        chunk = 160
        for s in range(0, len(P), chunk):
            Pc = P[s:s + chunk]
            p2c = p2[s:s + chunk]
            r2c = r2[s:s + chunk]
            Cc = C[s:s + chunk]
            # t_proj = U @ Pc.T -> (M, chunk)
            t_proj = U @ Pc.T
            perp2 = p2c[None, :] - t_proj * t_proj
            disc = r2c[None, :] - perp2
            valid = (t_proj > 0.0) & (disc > 0.0)
            t_hit = np.where(valid, t_proj - np.sqrt(np.maximum(0.0, disc)), np.float32(1e6))
            t_hit = np.where(t_hit > 0.25, t_hit, np.float32(1e6))
            best_k = np.argmin(t_hit, axis=1)
            best_t = t_hit[np.arange(M), best_k]
            upd = best_t < r_wall
            r_wall[upd] = best_t[upd]
            chem_id[upd] = Cc[best_k[upd]]

    r_wall = r_wall.reshape((n_lat, n_lon))
    chem_id = chem_id.reshape((n_lat, n_lon))
    is_solvent = r_wall >= (r_max - 0.5)
    return lon, lat, r_wall, is_solvent, chem_id


def draw_pocket_mollweide(
    mapper,
    output_file='pocket_mollweide.png',
    figsize=(7.20, 5.15),
    dpi=300,
    title=None,
    theme=None,
    show_hydrophobic=True,
):
    """
    Render PandaMap's 360° Equal-Area Mollweide Binding-Pocket Projection
    in Nature Portfolio 183 mm double-column print craft (zero occlusion):

    * **a — 360° Equal-Area Mollweide Cavity Globe**: Full-sphere radial wall
      bathymetry around the ligand centroid, dashed cyan solvent-exit portals,
      projected ligand scaffold skeleton, and collision-free contacting
      residue markers across all 4π steradians.
    * **b — Solid-Angle Radial Wall Distribution**: Equal-area (cos φ weighted)
      distribution of tight wall (<5.5 Å), spacious pocket bay (5.5–12.5 Å),
      and open solvent exit (>12.5 Å).
    * **c — Hemisphere Enclosure & Wall Chemistry**: Solid-angle enclosure
      balance across pocket hemispheres plus hydrophobic vs. polar/charged
      wall area composition.
    """
    from .energy_attribution import NATURE_RC

    c = colours(theme)
    paper = c['paper']
    dark = paper.lower() in ('#16181b', '#111111', '#000000', 'black')
    if dark:
        paper = '#12151A'
    ink = '#E5E7EB' if dark else '#222222'
    charcoal = '#94A3B8' if dark else '#424242'
    grid_c = '#242B35' if dark else '#EAEAEA'
    rule = '#2B3240' if dark else '#D9D9D9'

    lig_atoms = [a for a in mapper.ligand_atoms if _element(a) != 'H'] or list(mapper.ligand_atoms)
    prot_atoms = [a for a in mapper.protein_atoms if _element(a) != 'H']
    if not lig_atoms or not prot_atoms:
        raise ValueError("Mollweide pocket projection requires both ligand and protein heavy atoms.")

    lig_xyz_raw = np.array([a.coord for a in lig_atoms], dtype=float)
    prot_xyz_raw = np.array([a.coord for a in prot_atoms], dtype=float)
    prot_radii = np.array([radius_of(a) for a in prot_atoms], dtype=float)

    origin, R = _pca_frame(lig_xyz_raw, prot_xyz_raw)
    to_pca = lambda pts: (np.asarray(pts, dtype=float) - origin) @ R.T
    lig_pca = to_pca(lig_xyz_raw)
    prot_pca = to_pca(prot_xyz_raw)

    cls_to_id = {
        'Hydrophobic residue': 0,
        'Polar residue': 1,
        'Negative residue': 2,
        'Positive residue': 3,
    }
    prot_classes = np.array([
        cls_to_id.get(residue_fill(c, a.get_parent().resname.strip())[0], 1)
        for a in prot_atoms
    ], dtype=np.int8)

    r_max = 13.5
    lon, lat, r_wall, is_solvent, chem_id = _mollweide_raycast(
        prot_pca, prot_radii, prot_classes, n_lon=240, n_lat=120, r_max=r_max,
    )
    LON, LAT = np.meshgrid(lon, lat)
    # Area weights proportional to cos(lat) for true solid-angle steradian statistics
    W_area = np.maximum(1e-6, np.cos(LAT))
    W_tot = float(W_area.sum())
    pct_encl = 100.0 * float(W_area[~is_solvent].sum()) / W_tot
    pct_solv = 100.0 - pct_encl
    pct_tight = 100.0 * float(W_area[r_wall < 5.5].sum()) / W_tot

    # Hemisphere enclosure percentages
    hemi_stats = [
        ('Back (−z)',   100.0 * float(W_area[(LAT < 0) & (~is_solvent)].sum()) / float(W_area[LAT < 0].sum())),
        ('Front (+z)',  100.0 * float(W_area[(LAT >= 0) & (~is_solvent)].sum()) / float(W_area[LAT >= 0].sum())),
        ('Deep (−x)',   100.0 * float(W_area[(np.abs(LON) > 0.5 * math.pi) & (~is_solvent)].sum()) / float(W_area[np.abs(LON) > 0.5 * math.pi].sum())),
        ('Mouth (+x)',  100.0 * float(W_area[(np.abs(LON) <= 0.5 * math.pi) & (~is_solvent)].sum()) / float(W_area[np.abs(LON) <= 0.5 * math.pi].sum())),
    ]

    # Collect contacting residues & spherical coordinates (lon, lat)
    multi_chain = len({a.get_parent().get_parent().id for a in prot_atoms}) > 1
    res_best = {}
    for itype, items in mapper.interactions.items():
        if not show_hydrophobic and itype in _HYDROPHOBIC_SET:
            continue
        prio = _PRIORITY.get(itype, 99)
        for rec in items or ():
            res = rec.get('protein_residue')
            pa = rec.get('protein_atom')
            if res is None or pa is None:
                continue
            rid = id(res)
            if rid not in res_best or prio < res_best[rid]['prio']:
                p3 = to_pca(pa.coord)
                rn = float(np.linalg.norm(p3))
                if rn < 1e-6:
                    continue
                rlon = math.atan2(p3[1], p3[0])
                rlat = math.asin(max(-1.0, min(1.0, p3[2] / rn)))
                cls_name, _ = residue_fill(c, res.resname.strip())
                res_best[rid] = {
                    'label': residue_label(res, multi_chain),
                    'lon': rlon,
                    'lat': rlat,
                    'type': itype,
                    'prio': prio,
                    'cls': cls_name,
                    'dist': float(rec.get('distance', rn)),
                }

    # Colormap: reversed bathymetry so tight wall (3 A) = deep navy/teal, spacious (11 A) = pale mist, open portal = paper/ice
    moll_cmap = LinearSegmentedColormap.from_list(
        'pandamap_moll_dark' if dark else 'pandamap_moll_light',
        ['#0B253A', '#1B4F6B', '#2F8293', '#77B9BC', '#C5E3E0', '#1B222C' if dark else '#F7FAFC'],
    )
    col_port = '#56CCF2' if dark else '#0EA5E9'
    col_navy = '#7AA2F7' if dark else '#3C5488'
    col_teal = '#2EC4B6' if dark else '#00A087'
    col_red = '#F36C5B' if dark else '#E64B35'
    col_coral = '#F39B7F'

    with plt.rc_context(NATURE_RC):
        fig = plt.figure(figsize=figsize, facecolor=paper)
        gs = fig.add_gridspec(
            2, 2,
            height_ratios=[1.92, 1.00],
            width_ratios=[1.15, 1.00],
            wspace=0.30, hspace=0.45,
            left=0.065, right=0.955, top=0.865, bottom=0.132,
        )
        ax_m = fig.add_subplot(gs[0, :], projection='mollweide')
        ax_b = fig.add_subplot(gs[1, 0])
        ax_c = fig.add_subplot(gs[1, 1])

        # ---- Panel a: 360-degree Equal-Area Mollweide Globe ----
        ax_m.set_facecolor('#161C24' if dark else '#F7FAFC')
        mesh = ax_m.pcolormesh(
            LON, LAT, r_wall, cmap=moll_cmap, vmin=3.2, vmax=r_max,
            shading='auto', rasterized=True, zorder=1,
        )
        # Iso-distance contours (5.5 A tight wall & 12.5 A solvent portal outline)
        ax_m.contour(LON, LAT, r_wall, levels=[5.5, 8.5], colors=[ink], linewidths=0.45,
                     alpha=0.30, zorder=2)
        if np.any(is_solvent) and not np.all(is_solvent):
            ax_m.contour(LON, LAT, r_wall, levels=[r_max - 0.6], colors=[col_port],
                         linewidths=1.05, linestyles='--', zorder=2.5)

        ax_m.grid(True, color=charcoal, alpha=0.22, lw=0.38, ls=':')
        ax_m.tick_params(labelsize=4.9, colors=charcoal)
        ax_m.set_xticklabels(['', '−120°', '', '−60°', '', '0°',
                              '', '+60°', '', '+120°', ''], fontsize=4.6, color=charcoal, alpha=0.65)
        for sp in ax_m.spines.values():
            sp.set_edgecolor(charcoal)
            sp.set_linewidth(0.75)

        # Project ligand scaffold onto the sphere (great-circle arcs, skipping +-180 deg seam)
        lig_lon = np.arctan2(lig_pca[:, 1], lig_pca[:, 0])
        lig_r = np.maximum(1e-6, np.linalg.norm(lig_pca, axis=1))
        lig_lat = np.arcsin(np.clip(lig_pca[:, 2] / lig_r, -1.0, 1.0))
        bonds = find_bonds(lig_atoms)
        for i, j in bonds:
            if abs(lig_lon[i] - lig_lon[j]) > math.pi * 0.85:
                continue
            ax_m.plot([lig_lon[i], lig_lon[j]], [lig_lat[i], lig_lat[j]],
                      color='#F59E0B' if dark else '#D97706', lw=1.15, alpha=0.88, zorder=3.5)
        for i, a in enumerate(lig_atoms):
            el = _element(a)
            ecol = {'O': '#E64B35', 'N': '#3C5488' if not dark else '#6FA8DC',
                    'S': '#B45309', 'P': '#C2410C'}.get(el, '#F59E0B' if dark else '#D97706')
            ax_m.scatter([lig_lon[i]], [lig_lat[i]], s=11 if el != 'C' else 5,
                         fc=ecol, ec=paper, lw=0.35, zorder=4)

        # Place contacting residue markers & collision-repelled labels
        cls_marker_col = {
            'Hydrophobic residue': col_teal,
            'Polar residue': col_port,
            'Negative residue': col_red,
            'Positive residue': col_navy,
        }
        placed_lbl = []
        for rec in sorted(res_best.values(), key=lambda r: (r['prio'], r['dist'])):
            mc = cls_marker_col.get(rec['cls'], ink)
            ax_m.scatter([rec['lon']], [rec['lat']], s=20, fc=mc, ec=paper, lw=0.6, zorder=5)
            lx, ly = rec['lon'], rec['lat'] + 0.13
            if ly > 1.25:
                ly = rec['lat'] - 0.16
            # Simple repulsion in (lon, lat) space so labels stay crisp
            for step_k in range(12):
                if all(abs(lx - px) > 0.42 or abs(ly - py) > 0.19 for px, py in placed_lbl):
                    break
                ly += (0.14 if step_k % 2 == 0 else -0.14) * ((step_k // 2) + 1)
                ly = max(-1.32, min(1.32, ly))
            placed_lbl.append((lx, ly))
            ax_m.text(
                lx, ly, rec['label'], ha='center', va='center',
                fontsize=4.7, fontweight='bold', color=ink,
                bbox=dict(boxstyle='square,pad=0.12', fc=paper, ec=mc, lw=0.45, alpha=0.88),
                zorder=6,
            )

        # Compact horizontal colorbar tucked at right of Panel a
        fig.canvas.draw()
        bb_m = ax_m.get_position()
        cax = fig.add_axes([bb_m.x1 - 0.18, bb_m.y0 - 0.032, 0.18, 0.014])
        cb = fig.colorbar(mesh, cax=cax, orientation='horizontal')
        cb.set_ticks([3.5, 6.5, 9.5, 13.0])
        cb.set_ticklabels(['3.5', '6.5', '9.5', 'Open'], fontsize=4.8, color=charcoal)
        cb.set_label('Radial wall distance (Å)', fontsize=5.1, color=charcoal, labelpad=1.5)
        cb.outline.set_edgecolor(charcoal)
        cb.outline.set_linewidth(0.45)

        # ---- Panel b: Equal-Area Radial Distance Histogram ----
        ax_b.set_facecolor(paper)
        bins = np.linspace(3.0, r_max, 18)
        hist_w, edges = np.histogram(r_wall.ravel(), bins=bins, weights=W_area.ravel())
        hist_pct = 100.0 * hist_w / W_tot
        centers = 0.5 * (edges[:-1] + edges[1:])
        bar_cols = [col_navy if x < 5.5 else (col_port if x >= r_max - 0.8 else col_teal) for x in centers]
        ax_b.bar(centers, hist_pct, width=(edges[1] - edges[0]) * 0.84, color=bar_cols, edgecolor='none', zorder=3)
        ax_b.axvline(5.5, color=charcoal, lw=0.55, ls=':', alpha=0.8, zorder=4)
        ax_b.axvline(r_max - 0.6, color=col_port, lw=0.65, ls='--', alpha=0.85, zorder=4)
        ax_b.set_xlabel('Centroid-to-pocket wall radius (Å)', fontsize=5.8, color=charcoal)
        ax_b.set_ylabel('Solid angle (% 4π sr)', fontsize=5.8, color=charcoal)
        ax_b.tick_params(labelsize=5.2, colors=charcoal)
        ax_b.grid(axis='y', color=grid_c, lw=0.4)
        for sp in ('top', 'right'):
            ax_b.spines[sp].set_visible(False)
        for sp in ('left', 'bottom'):
            ax_b.spines[sp].set_color(charcoal)

        # ---- Panel c: Hemisphere Enclosure Balance ----
        ax_c.set_facecolor(paper)
        y_idx = np.arange(len(hemi_stats))[::-1]
        for yi, (hlbl, hpct) in zip(y_idx, hemi_stats):
            ax_c.barh(yi, hpct, height=0.55, color=col_navy if hpct >= 70 else col_teal, edgecolor='none', zorder=3)
            ax_c.text(hpct + 2.0, yi, f"{hpct:.0f}%", ha='left', va='center', fontsize=5.2, fontweight='bold', color=ink)
        ax_c.set_yticks(y_idx)
        ax_c.set_yticklabels([h[0] for h in hemi_stats], fontsize=5.4, color=ink)
        ax_c.set_xlim(0.0, 118.0)
        ax_c.set_xticks([0, 25, 50, 75, 100])
        ax_c.set_xticklabels(['0%', '25%', '50%', '75%', '100%'], fontsize=5.2, color=charcoal)
        ax_c.set_xlabel('Hemisphere enclosure (%)', fontsize=5.8, color=charcoal)
        ax_c.grid(axis='x', color=grid_c, lw=0.4)
        for sp in ('top', 'right'):
            ax_c.spines[sp].set_visible(False)
        for sp in ('left', 'bottom'):
            ax_c.spines[sp].set_color(charcoal)

        # ---- Uniform Nature 8 pt bold lowercase panel labels ----
        fig.canvas.draw()
        for ax_p, letter, desc, y_off in (
            (ax_m, 'a', '360° equal-area Mollweide cavity map (zero occlusion)', 0.012),
            (ax_b, 'b', 'Solid-angle wall radius distribution', 0.014),
            (ax_c, 'c', 'Hemisphere enclosure balance', 0.014),
        ):
            bb = ax_p.get_position()
            fig.text(bb.x0, bb.y1 + y_off, letter, fontsize=8.0, fontweight='bold', color=ink, ha='left', va='bottom')
            fig.text(bb.x0 + 0.018, bb.y1 + y_off, desc, fontsize=6.2, color=charcoal, ha='left', va='bottom')

        # Quiet Nature masthead
        main_title = title or default_title(mapper, 'Mollweide 360° pocket projection')
        fig.text(0.065, 0.954, main_title, fontsize=7.6, fontweight='bold', color=ink, va='center')
        fig.text(
            0.065, 0.925,
            f"3D enclosure {pct_encl:.0f}%  ·  Solvent portal {pct_solv:.0f}%  ·  "
            f"Tight wall (<5.5 Å) {pct_tight:.0f}%  ·  {len(res_best)} contacting residues mapped across 4π sr",
            fontsize=5.8, color=charcoal, va='center',
        )
        fig.add_artist(Line2D([0.065, 0.955], [0.902, 0.902], transform=fig.transFigure, color=rule, lw=0.55))

        # Flat bottom legend
        handles = [
            Line2D([0], [0], color='#D97706', lw=1.3, label='Projected ligand scaffold'),
            Line2D([0], [0], color=col_port, lw=1.1, ls='--', label='Solvent exit portal (>12.5 Å)'),
            Line2D([0], [0], marker='o', ls='', ms=4.5, mfc=col_teal, mec=paper, label='Hydrophobic res.'),
            Line2D([0], [0], marker='o', ls='', ms=4.5, mfc=col_port, mec=paper, label='Polar res.'),
            Line2D([0], [0], marker='o', ls='', ms=4.5, mfc=col_red, mec=paper, label='Negative res.'),
            Line2D([0], [0], marker='o', ls='', ms=4.5, mfc=col_navy, mec=paper, label='Positive res.'),
        ]
        fig.legend(
            handles=handles, loc='lower center', bbox_to_anchor=(0.51, 0.008),
            ncol=6, frameon=False, fontsize=5.1, handlelength=1.1, columnspacing=0.85,
            labelcolor=charcoal,
        )

        os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)
        fig.savefig(output_file, dpi=dpi, facecolor=paper)
        logger.info(f"Mollweide 360° pocket projection saved to {output_file}")
        plt.close(fig)

    return output_file
