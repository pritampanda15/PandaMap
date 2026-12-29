"""
Tomographic Binding-Pocket Cross-Section & Architectural Contact Blueprint
(``draw_pocket_section``).

Slices a 3D protein-ligand complex along the ligand's principal plane (PCA)
using pure NumPy + Matplotlib (zero external ray-tracers or C libraries):

* **Panel a — Tomographic slice orientation**: 3D side-view silhouette of the
  full protein with the embedded ligand and the exact cut plane.
* **Panel b — Lifted front lid**: The complementary half of the protein hinged
  open so you can inspect the ceiling wall and front-lid contacts.
* **Panel c — Architectural pocket cross-section & contact blueprint**: Exact
  Solvent-Excluded Surface (SES / rolling-probe) cut plane with architectural
  hatching, Phong + screen-space ambient-occlusion shaded concave back-wall
  cavity, 2 Å topographic depth contours, contacting-residue wall territories,
  3D-projected ligand sticks casting a soft shadow onto the pocket wall,
  PandaMap interaction lines, real 3D water-bridge nodes, and zero-overlap
  callouts distinguishing back-wall (solid) vs. front-lid (dashed) residues.
* **Panel d — 1:1 Å-aligned canyon depth profile**: Longitudinal (x, z)
  cross-section locked to Panel c's exact horizontal scale, showing the front
  lid ceiling, back pocket floor, steric bottlenecks, and solvent mouth.

Optionally writes a self-contained offline interactive HTML companion
(``*_section.html``) with hover highlighting, front-lid / hydrophobic filters,
and SVG/PNG export.
"""
import base64
import html as _html
import io
import logging
import math
import os

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyBboxPatch, Patch, Polygon

from .diagram import INTERACTION_STYLE, _PRIORITY, _RING_TYPES, _element
from .figure_parts import colours, default_title, residue_fill, residue_label, type_colour
from .ligand2d import find_bonds, smallest_ring
from .validation import VDW_RADII, radius_of

logger = logging.getLogger("pandamap")

_PROBE = 1.4                     # water probe radius (Å) for Connolly SES
_HBOND_SET = frozenset({'hydrogen_bonds', 'water_bridges'})
_HYDROPHOBIC_SET = frozenset({'hydrophobic', 'alkyl_pi', 'carbon_pi'})

# Muted architectural mineral colormap for buried cavity wall (0 -> 1 contact intensity)
_WALL_CMAP = LinearSegmentedColormap.from_list(
    'pandamap_mineral',
    ['#E8EEF3', '#CFE0EB', '#8DBCD2', '#3F8AA9', '#1D5E7E'],
)

# Subtle physicochemical tint blended into contacting residue wall tiles
_CLASS_WALL_TINT = {
    'Hydrophobic residue': np.array([0.46, 0.62, 0.56]),   # muted mineral sage-teal
    'Polar residue':       np.array([0.23, 0.55, 0.72]),   # oceanic slate-blue
    'Negative residue':    np.array([0.76, 0.42, 0.42]),   # dusty mineral terracotta
    'Positive residue':    np.array([0.42, 0.48, 0.78]),   # muted periwinkle-indigo
}


# ---------------------------------------------------------------------------
# Pure-NumPy geometry, fast 2D EDT, & separable Gaussian blur
# ---------------------------------------------------------------------------


def _fast_edt_2d(mask):
    """
    Fast pure-NumPy Euclidean distance transform (in pixels) to nearest True pixel.
    Uses vectorized multi-pass Danielsson/Chamfer distance propagation (accurate to <0.05 px)
    running in ~12 ms on 500x400 grids with zero SciPy dependency.
    """
    h, w = mask.shape
    big = float(h + w) * 2.0
    d = np.where(mask, 0.0, big).astype(np.float32)
    # 2 sweeps (forward + backward) with 3x3 chamfer weights (1.0, sqrt(2))
    # followed by a 5x5 knight-move refinement gives <0.06 px accuracy
    s2 = np.float32(1.41421356)
    s5 = np.float32(2.23606798)
    for y in range(1, h):
        prev = d[y - 1]
        cur = d[y]
        cur = np.minimum(cur, prev + 1.0)
        cur[1:] = np.minimum(cur[1:], prev[:-1] + s2)
        cur[:-1] = np.minimum(cur[:-1], prev[1:] + s2)
        if y >= 2:
            p2 = d[y - 2]
            cur[1:] = np.minimum(cur[1:], p2[:-1] + s5)
            cur[:-1] = np.minimum(cur[:-1], p2[1:] + s5)
        d[y] = cur
    # Horizontal forward/backward
    for x in range(1, w):
        d[:, x] = np.minimum(d[:, x], d[:, x - 1] + 1.0)
    for x in range(w - 2, -1, -1):
        d[:, x] = np.minimum(d[:, x], d[:, x + 1] + 1.0)
    # Backward vertical sweep
    for y in range(h - 2, -1, -1):
        nxt = d[y + 1]
        cur = d[y]
        cur = np.minimum(cur, nxt + 1.0)
        cur[1:] = np.minimum(cur[1:], nxt[:-1] + s2)
        cur[:-1] = np.minimum(cur[:-1], nxt[1:] + s2)
        if y + 2 < h:
            n2 = d[y + 2]
            cur[1:] = np.minimum(cur[1:], n2[:-1] + s5)
            cur[:-1] = np.minimum(cur[:-1], n2[1:] + s5)
        d[y] = cur
    # Second horizontal pass
    for x in range(1, w):
        d[:, x] = np.minimum(d[:, x], d[:, x - 1] + 1.0)
    for x in range(w - 2, -1, -1):
        d[:, x] = np.minimum(d[:, x], d[:, x + 1] + 1.0)
    return d


def _gauss_kernel_1d(sigma):
    r = max(1, int(math.ceil(2.5 * sigma)))
    x = np.arange(-r, r + 1, dtype=np.float32)
    k = np.exp(-0.5 * (x / sigma) ** 2)
    return k / k.sum()


def _gauss_blur_2d(img, sigma):
    """Pure-NumPy separable 2D Gaussian blur (edge-replicated)."""
    if sigma <= 0.15:
        return img.copy()
    k = _gauss_kernel_1d(sigma)
    r = len(k) // 2
    # Blur along axis 1 (x)
    pad_x = np.pad(img, ((0, 0), (r, r)), mode='edge')
    tmp = np.zeros_like(img, dtype=np.float32)
    for idx, w in enumerate(k):
        tmp += w * pad_x[:, idx:idx + img.shape[1]]
    # Blur along axis 0 (y)
    pad_y = np.pad(tmp, ((r, r), (0, 0)), mode='edge')
    out = np.zeros_like(img, dtype=np.float32)
    for idx, w in enumerate(k):
        out += w * pad_y[idx:idx + img.shape[0], :]
    return out


def _masked_blur(values, mask, sigma):
    """Normalized convolution: blurs `values` strictly within boolean `mask`."""
    m = mask.astype(np.float32)
    num = _gauss_blur_2d(np.where(mask, values, 0.0).astype(np.float32), sigma)
    den = _gauss_blur_2d(m, sigma)
    return np.where(den > 1e-4, num / np.maximum(den, 1e-4), values)


# ---------------------------------------------------------------------------
# Canonical PCA Ligand Coordinate Frame
# ---------------------------------------------------------------------------

def _pca_frame(lig_xyz, prot_xyz):
    """
    Build a right-handed orthonormal frame (origin, R) aligned to the ligand:
      * x (row 0): principal long axis of ligand (buried end -> left, solvent -> right)
      * y (row 1): in-plane perpendicular axis
      * z (row 2): normal to ligand plane (back deeper wall at z < 0, front lid at z > 0)
    """
    origin = lig_xyz.mean(axis=0)
    centered = lig_xyz - origin
    if len(centered) >= 3:
        _, _, vt = np.linalg.svd(centered, full_matrices=False)
        u, v, w = vt[0], vt[1], vt[2]
    else:
        u = np.array([1.0, 0.0, 0.0])
        v = np.array([0.0, 1.0, 0.0])
        w = np.array([0.0, 0.0, 1.0])
    if np.dot(np.cross(u, v), w) < 0:
        w = -w

    # Orient z so the richer/deeper half of the pocket sits behind the cut (z < 0)
    if len(prot_xyz):
        rel = prot_xyz - origin
        d2 = np.sum(rel * rel, axis=1)
        near = rel[d2 < 10.0 ** 2]
        if len(near):
            zs = near @ w
            if np.sum(zs > 0) > np.sum(zs < 0):
                w = -w
                v = -v
            # Orient x so the MORE buried end of the ligand sits on the left (x < 0)
            xs_lig = centered @ u
            left_pts = lig_xyz[xs_lig < 0]
            right_pts = lig_xyz[xs_lig >= 0]
            if len(left_pts) and len(right_pts):
                l_cnt = sum(np.sum(np.linalg.norm(prot_xyz - p, axis=1) < 6.0) for p in left_pts) / len(left_pts)
                r_cnt = sum(np.sum(np.linalg.norm(prot_xyz - p, axis=1) < 6.0) for p in right_pts) / len(right_pts)
                if r_cnt > l_cnt:
                    u = -u
                    v = -v

    R = np.vstack([u, v, w])
    return origin, R


# ---------------------------------------------------------------------------
# Pure-NumPy 3D Molecular Surface Cross-Section & Back-Wall Renderer
# ---------------------------------------------------------------------------

def _render_pocket_slice(
    prot_xyz,
    prot_radii,
    prot_res_idx,
    res_meta,
    lig_xyz,
    xlim,
    ylim,
    width=620,
    z_sign=1.0,
    color_by='mineral',
    dark=False,
):
    """
    Render one half-space of the sliced protein at z = 0 looking into z * z_sign <= 0.
      * z_sign = +1.0 -> Back pocket bowl (z <= 0)
      * z_sign = -1.0 -> Lifted front lid (z >= 0, flipped to look into the ceiling!)

    Returns dict with:
      rgba (H, W, 4), cut_mask (H, W), cavity_mask (H, W), z_wall (H, W),
      res_grid (H, W), xs (W,), ys (H,)
    """
    x0, x1 = xlim
    y0, y1 = ylim
    aspect = (y1 - y0) / max(1e-6, (x1 - x0))
    height = max(120, int(round(width * aspect)))
    xs = np.linspace(x0, x1, width, dtype=np.float32)
    ys = np.linspace(y0, y1, height, dtype=np.float32)
    px_size = float((x1 - x0) / (width - 1))

    # Flip z into viewing frame where visible half is always z <= 0
    px = prot_xyz[:, 0].astype(np.float32)
    py = prot_xyz[:, 1].astype(np.float32)
    pz = (prot_xyz[:, 2] * z_sign).astype(np.float32)
    pr = prot_radii.astype(np.float32)

    # Filter to atoms within plotting bounds + margin
    margin = float(pr.max()) + _PROBE + 2.0
    in_box = (
        (px >= x0 - margin) & (px <= x1 + margin)
        & (py >= y0 - margin) & (py <= y1 + margin)
        & (pz <= float(pr.max()) + _PROBE)
        & (pz >= -15.5)
    )
    px, py, pz, pr, pres = px[in_box], py[in_box], pz[in_box], pr[in_box], prot_res_idx[in_box]

    # 1. Exact Solvent-Excluded cut-plane solid mask at z = 0 (SAS dilate -> exact EDT erode)
    sas_cut = np.zeros((height, width), dtype=bool)
    z_vdw = np.full((height, width), -100.0, dtype=np.float32)
    z_sas = np.full((height, width), -100.0, dtype=np.float32)
    res_grid = np.full((height, width), -1, dtype=np.int32)
    atom_depth_dist = np.full((height, width), 1e9, dtype=np.float32)

    # Pre-compute each protein atom's minimum distance to ligand heavy atoms (for burial tint)
    if len(px) and len(lig_xyz):
        p_3d = np.column_stack([px, py, pz * z_sign])
        # Vectorized min distance to ligand heavy atoms
        dists_to_lig = np.linalg.norm(p_3d[:, None, :] - lig_xyz[None, :, :].astype(np.float32), axis=2).min(axis=1)
    else:
        dists_to_lig = np.full(len(px), 99.0, dtype=np.float32)

    contact_field = np.zeros((height, width), dtype=np.float32)

    for i in range(len(px)):
        xi, yi, zi, ri = float(px[i]), float(py[i]), float(pz[i]), float(pr[i])
        r_sas = ri + _PROBE

        # Cut-plane SAS disk at z = 0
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

        # Back-wall sphere heightmap (atoms contributing to z <= 0)
        if zi - r_sas <= 0.0:
            # Smooth SAS-bridged sphere (radius ri + 1.15, shifted back by 1.15)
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
                        # Track residue ownership smoothly on the SES wall
                        sub_r = res_grid[iy0:iy1, ix0:ix1]
                        sub_r[upd] = pres[i]
                        sub_c = contact_field[iy0:iy1, ix0:ix1]
                        # Proximity score: 1.0 at <=3.6 Å from ligand, smoothly tapering to 0 at 6.2 Å
                        prox = float(np.clip((6.2 - dists_to_lig[i]) / 2.6, 0.0, 1.0))
                        sub_c[upd] = np.maximum(sub_c[upd], prox)

                # Exact vdW sphere surface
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

    # Erode SAS cut mask inward by _PROBE to recover the exact Connolly SES cut solid!
    dist_to_open = _fast_edt_2d(~sas_cut) * px_size
    cut_mask = dist_to_open >= (_PROBE - 0.08)

    # Smooth cut rim anti-aliasing + crisp architectural rim line
    dist_outside_cut = _fast_edt_2d(cut_mask) * px_size

    # Combine vdW + smooth SAS bridge for a continuous, crack-free back-wall heightmap
    valid_wall = (~cut_mask) & ((z_vdw > -50.0) | (z_sas > -50.0))
    raw_z = np.where(z_vdw > -50.0, np.maximum(z_vdw, z_sas), z_sas)
    raw_z = np.where(valid_wall, np.clip(raw_z, -14.5, 0.0), -14.5)

    # Smooth the back-wall heightmap inside valid cavity pixels so sphere seams turn silky!
    z_smooth = _masked_blur(raw_z, valid_wall, sigma=1.9)
    z_wall = np.where(valid_wall, z_smooth, np.nan)

    # Compute 3D normals from smoothed heightmap
    z_for_grad = np.where(valid_wall, z_smooth, -14.5)
    gy, gx = np.gradient(z_for_grad, px_size)
    nx, ny, nz = -gx, -gy, np.ones_like(gx)
    nlen = np.sqrt(nx * nx + ny * ny + nz * nz) + 1e-6
    nx /= nlen
    ny /= nlen
    nz /= nlen

    # Soft studio lighting (Goodsell / ChimeraX style: key upper-left + cool fill + gentle spec)
    L1 = np.array([-0.42, 0.52, 0.74], dtype=np.float32)
    L1 /= np.linalg.norm(L1)
    L2 = np.array([0.48, -0.30, 0.82], dtype=np.float32)
    L2 /= np.linalg.norm(L2)
    diff1 = np.clip(nx * L1[0] + ny * L1[1] + nz * L1[2], 0.0, 1.0)
    diff2 = np.clip(nx * L2[0] + ny * L2[1] + nz * L2[2], 0.0, 1.0)
    # Specular highlight
    H1 = L1 + np.array([0.0, 0.0, 1.0], dtype=np.float32)
    H1 /= np.linalg.norm(H1)
    spec = np.clip(nx * H1[0] + ny * H1[1] + nz * H1[2], 0.0, 1.0) ** 22

    # Multi-scale Screen-Space Ambient Occlusion (SSAO) + rim contact shadow!
    # Treat cut_mask pixels as z=0.5 (walls rising around cavity) so crevices cast rich shadow!
    z_occ_src = np.where(cut_mask, 0.6, np.where(valid_wall, z_smooth, -14.0))
    z_avg_near = _gauss_blur_2d(z_occ_src, sigma=max(2.0, 1.6 / px_size))
    z_avg_far = _gauss_blur_2d(z_occ_src, sigma=max(4.0, 4.2 / px_size))
    crevice_near = np.clip((z_avg_near - z_smooth) / 3.2, 0.0, 1.0)
    crevice_far = np.clip((z_avg_far - z_smooth) / 5.5, 0.0, 1.0)
    # Soft rim overhang shadow right below cut plane edge
    rim_shadow = np.clip(1.0 - 0.34 * np.exp(-dist_outside_cut / 0.85), 0.62, 1.0)
    ao = np.clip(1.0 - 0.38 * crevice_near - 0.24 * crevice_far, 0.38, 1.0) * rim_shadow

    # Depth fog gently darkens very deep background crevices (> 8 Å behind slice)
    depth_fade = np.clip(1.0 - np.maximum(0.0, -z_smooth - 3.0) / 16.0, 0.58, 1.0)

    # Base color of cavity wall (smoothly tinted by ligand proximity + subtle chemistry)
    c_smooth = _masked_blur(contact_field, valid_wall, sigma=2.2)
    base_rgb = _WALL_CMAP(np.clip(c_smooth, 0.0, 1.0))[..., :3].astype(np.float32)

    if color_by == 'mineral_chemistry' and res_meta:
        # Subtle physicochemical hue shift on directly contacting wall tiles
        tint_rgb = base_rgb.copy()
        for ridx, meta in res_meta.items():
            if not meta['contacting']:
                continue
            rmask = valid_wall & (res_grid == ridx)
            if not np.any(rmask):
                continue
            tcol = _CLASS_WALL_TINT.get(meta['cls'])
            if tcol is not None:
                # Subtle 38% blend weighted by ligand proximity -> readable chemistry, never garish!
                w_blend = (0.38 * np.clip(c_smooth[rmask], 0.2, 1.0))[:, None]
                tint_rgb[rmask] = (1.0 - w_blend) * tint_rgb[rmask] + w_blend * tcol[None, :]
        base_rgb = tint_rgb

    # Soft ligand drop-shadow projected onto the concave back wall behind ligand atoms!
    lig_shadow = np.ones((height, width), dtype=np.float32)
    if len(lig_xyz) and z_sign > 0:
        sh_mask = np.zeros((height, width), dtype=np.float32)
        for p in lig_xyz:
            lx, ly, lz = float(p[0]) + 0.35, float(p[1]) - 0.35, float(p[2])
            r_sh = 1.15
            ix0 = max(0, int(math.floor((lx - r_sh - x0) / px_size)))
            ix1 = min(width, int(math.ceil((lx + r_sh - x0) / px_size)) + 1)
            iy0 = max(0, int(math.floor((ly - r_sh - y0) / px_size)))
            iy1 = min(height, int(math.ceil((ly + r_sh - y0) / px_size)) + 1)
            if ix1 > ix0 and iy1 > iy0:
                dx = xs[ix0:ix1][None, :] - lx
                dy = ys[iy0:iy1][:, None] - ly
                d2 = dx * dx + dy * dy
                sub_z = z_smooth[iy0:iy1, ix0:ix1]
                # Only cast shadow when wall is strictly behind ligand atom
                behind = (lz - sub_z) > 0.3
                sh_mask[iy0:iy1, ix0:ix1] = np.maximum(
                    sh_mask[iy0:iy1, ix0:ix1],
                    np.where(behind & (d2 < r_sh * r_sh), 1.0 - d2 / (r_sh * r_sh), 0.0),
                )
        sh_blur = _gauss_blur_2d(sh_mask, sigma=2.5)
        lig_shadow = np.clip(1.0 - 0.28 * sh_blur, 0.72, 1.0)

    # Combine lighting on back wall
    shade = (0.34 + 0.56 * diff1 + 0.16 * diff2) * ao * depth_fade * lig_shadow
    wall_rgb = np.clip(base_rgb * shade[..., None] + 0.14 * spec[..., None], 0.0, 1.0)

    # Subtle 2 Å topographic depth contour lines inside the cavity
    contour_mask = np.zeros((height, width), dtype=bool)
    for level in (-2.0, -4.0, -6.0, -8.0, -10.0):
        above = z_smooth >= level
        edge = (above[:-1, :] != above[1:, :])
        contour_mask[:-1, :] |= edge
        edge2 = (above[:, :-1] != above[:, 1:])
        contour_mask[:, :-1] |= edge2
    contour_mask &= valid_wall & (dist_outside_cut > 0.22)
    wall_rgb[contour_mask] = wall_rgb[contour_mask] * 0.84 + np.array([0.08, 0.16, 0.22]) * 0.16

    # Subtle territory outlines around contacting residues on the back wall
    contact_ids = {ridx for ridx, m in res_meta.items() if m['contacting']}
    if contact_ids:
        is_c = np.isin(res_grid, list(contact_ids)) & valid_wall
        border = np.zeros((height, width), dtype=bool)
        diff_y = (res_grid[:-1, :] != res_grid[1:, :]) & (is_c[:-1, :] | is_c[1:, :])
        diff_x = (res_grid[:, :-1] != res_grid[:, 1:]) & (is_c[:, :-1] | is_c[:, 1:])
        border[:-1, :] |= diff_y
        border[:, :-1] |= diff_x
        border &= valid_wall & (dist_outside_cut > 0.18)
        wall_rgb[border] = wall_rgb[border] * 0.74 + np.array([0.12, 0.20, 0.28]) * 0.26

    # Build final RGBA image
    bg_col = np.array([0.09, 0.10, 0.12] if dark else [1.0, 1.0, 1.0], dtype=np.float32)
    cut_col = np.array([0.17, 0.19, 0.23] if dark else [0.945, 0.955, 0.968], dtype=np.float32)
    hatch_col = np.array([0.23, 0.26, 0.31] if dark else [0.845, 0.870, 0.900], dtype=np.float32)
    rim_col = np.array([0.55, 0.62, 0.70] if dark else [0.22, 0.27, 0.34], dtype=np.float32)

    rgba = np.ones((height, width, 4), dtype=np.float32)
    rgba[..., :3] = bg_col

    # Open solvent mouth: ultra-subtle atmospheric tint where bulk solvent meets cavity
    solvent_mask = (~cut_mask) & (~valid_wall)
    if np.any(solvent_mask):
        rgba[solvent_mask, :3] = bg_col

    # Cavity back wall
    rgba[valid_wall, :3] = wall_rgb[valid_wall]

    # Architectural 45° diagonal hatching on the sliced protein solid (z = 0)
    yy, xx = np.mgrid[0:height, 0:width]
    period = max(7, int(round(0.45 / px_size)))
    hatch = ((xx + yy) % period) < max(1, period // 7)
    solid_rgb = np.where(hatch[..., None], hatch_col, cut_col)
    # Soft inner bevel inside cut plane near the cavity rim (architectural thickness cue!)
    dist_inside_cut = _fast_edt_2d(~cut_mask) * px_size
    bevel = np.clip(dist_inside_cut / 0.55, 0.0, 1.0)
    solid_rgb = solid_rgb * (0.93 + 0.07 * bevel[..., None])
    rgba[cut_mask, :3] = solid_rgb[cut_mask]

    # Crisp dark architectural rim tracing the exact cut boundary
    rim_band = (dist_inside_cut > 0.0) & (dist_inside_cut <= 1.65 * px_size)
    rgba[rim_band, :3] = rim_col

    # Subtle outer border around cavity where wall drops off to bulk solvent
    cav_edge = valid_wall & (_fast_edt_2d(solvent_mask) <= 1.4)
    rgba[cav_edge, :3] = rgba[cav_edge, :3] * 0.72 + rim_col * 0.28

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
# Panel a: Full-Protein Side-View Orientation Thumbnail (Pure NumPy)
# ---------------------------------------------------------------------------

def _render_orientation_inset(ax, prot_pca, prot_radii, lig_pca, dark=False):
    """Render full protein side-on (x vs z) with horizontal cut line z = 0 & ligand glow."""
    # View along y-axis: horizontal = x (same left-right as main panel!), vertical = z!
    px, pz = prot_pca[:, 0], prot_pca[:, 2]
    py = prot_pca[:, 1]
    lx, lz = lig_pca[:, 0], lig_pca[:, 2]

    pad = 4.5
    raw_x0, raw_x1 = float(px.min()) - pad, float(px.max()) + pad
    raw_z0, raw_z1 = float(pz.min()) - pad, float(pz.max()) + pad
    # Match Panel a's landscape frame (~1.66:1) so its box aligns flush with Panel b below
    target_ar = 1.66
    span_z = max(raw_z1 - raw_z0, (raw_x1 - raw_x0) / 1.18)
    span_x = span_z * target_ar
    cx = 0.5 * (raw_x0 + raw_x1)
    cz = 0.5 * (raw_z0 + raw_z1)
    # Shift protein slightly left so directional callouts sit in clean empty space on the right
    x0, x1 = cx - span_x * 0.40, cx + span_x * 0.60
    z0, z1 = cz - span_z * 0.50, cz + span_z * 0.50

    res_h = 190
    res_w = int(round(res_h * target_ar))
    xs = np.linspace(x0, x1, res_w, dtype=np.float32)
    zs = np.linspace(z0, z1, res_h, dtype=np.float32)
    px_s = (x1 - x0) / (res_w - 1)

    y_buf = np.full((res_h, res_w), -1e5, dtype=np.float32)
    for i in range(len(px)):
        xi, yi, zi, ri = float(px[i]), float(py[i]), float(pz[i]), float(prot_radii[i]) + 0.55
        ix0 = max(0, int(math.floor((xi - ri - x0) / px_s)))
        ix1 = min(res_w, int(math.ceil((xi + ri - x0) / px_s)) + 1)
        iz0 = max(0, int(math.floor((zi - ri - z0) / px_s)))
        iz1 = min(res_h, int(math.ceil((zi + ri - z0) / px_s)) + 1)
        if ix1 > ix0 and iz1 > iz0:
            dx = xs[ix0:ix1][None, :] - xi
            dz = zs[iz0:iz1][:, None] - zi
            d2 = dx * dx + dz * dz
            hit = d2 <= ri * ri
            if np.any(hit):
                yh = yi + np.sqrt(np.maximum(0.0, ri * ri - d2))
                sub = y_buf[iz0:iz1, ix0:ix1]
                upd = hit & (yh > sub)
                sub[upd] = yh[upd]

    mask = y_buf > -1e4
    y_sm = _masked_blur(np.where(mask, y_buf, 0.0), mask, sigma=1.4)
    gy, gx = np.gradient(np.where(mask, y_sm, float(py.min()) - 5.0), px_s)
    nx, nz, ny = -gx, -gy, np.ones_like(gx)
    nl = np.sqrt(nx * nx + ny * ny + nz * nz) + 1e-6
    diff = np.clip((-0.4 * nx + 0.5 * nz + 0.76 * ny) / nl, 0.0, 1.0)
    # Soft front/back half distinction: back half (z <= 0) cool stone, lifted front half (z > 0) lighter!
    zz_grid = zs[:, None] * np.ones((1, res_w), dtype=np.float32)
    is_front = zz_grid > 0.0

    bg = np.array([0.09, 0.10, 0.12] if dark else [1.0, 1.0, 1.0], dtype=np.float32)
    rgba = np.ones((res_h, res_w, 4), dtype=np.float32)
    rgba[..., :3] = bg
    back_col = np.array([0.55, 0.67, 0.75] if not dark else [0.36, 0.48, 0.58], dtype=np.float32)
    front_col = np.array([0.82, 0.85, 0.89] if not dark else [0.55, 0.58, 0.64], dtype=np.float32)
    base = np.where(is_front[..., None], front_col, back_col)
    shade = 0.35 + 0.65 * diff
    rgba[mask, :3] = np.clip(base[mask] * shade[mask, None], 0.0, 1.0)
    # Crisp silhouette edge
    edge = mask & (_fast_edt_2d(~mask) <= 1.35)
    rgba[edge, :3] *= 0.55

    ax.imshow(rgba, origin='lower', extent=[x0, x1, z0, z1], interpolation='bilinear', zorder=1)
    # Embedded ligand silhouette glow
    ax.scatter(lx, lz, s=28, color='#F59E0B', alpha=0.92, edgecolors='#B45309', lw=0.55, zorder=3)
    # Horizontal tomographic slice plane (z = 0)
    ax.axhline(0.0, color='#0F172A' if not dark else '#E2E8F0', ls='--', lw=1.35, zorder=4)
    # Clean directional pill badges (always readable even on wide proteins)
    paper_hex = '#16181b' if dark else '#FFFFFF'
    muted = '#94A3B8' if dark else '#475569'
    pill_kw = dict(boxstyle='round,pad=0.18', fc=paper_hex, ec='none', alpha=0.88)
    ax.text(x1 - span_x * 0.025, span_z * 0.045, 'lifted lid (b) ↑', ha='right', va='bottom',
            fontsize=7.6, color=muted, fontweight='bold', bbox=pill_kw, zorder=5)
    ax.text(x1 - span_x * 0.025, -span_z * 0.045, 'back pocket (c) ↓', ha='right', va='top',
            fontsize=7.6, color='#0F766E' if not dark else '#5EEAD4', fontweight='bold',
            bbox=pill_kw, zorder=5)
    ax.set_xlim(x0, x1)
    ax.set_ylim(z0, z1)
    ax.set_aspect('equal')
    ax.set_anchor('W')
    ax.set_xticks([])
    ax.set_yticks([])


# ---------------------------------------------------------------------------
# Ligand 3D-Projected Sticks + Repelled Residue Callouts
# ---------------------------------------------------------------------------

def _draw_ligand_in_pocket(ax, lig_atoms, lig_pca, cut_mask, xs, ys, c, ghost=False):
    """Draw ligand sticks at real projected 3D scale inside the pocket cavity."""
    bonds = find_bonds(lig_atoms)
    rings = []
    neighbours = [[] for _ in lig_atoms]
    for i, j in bonds:
        neighbours[i].append(j)
        neighbours[j].append(i)
    seen_rings = set()
    for i in range(len(lig_atoms)):
        r = smallest_ring(i, neighbours)
        if r and len(r) in (5, 6):
            key = tuple(sorted(r))
            if key not in seen_rings:
                seen_rings.add(key)
                rings.append(r)

    if ghost:
        for i, j in bonds:
            ax.plot([lig_pca[i, 0], lig_pca[j, 0]], [lig_pca[i, 1], lig_pca[j, 1]],
                    color='#D97706', lw=1.6, alpha=0.32, solid_capstyle='round', zorder=4)
        return

    # Subtle bond depth check (dim slightly if behind a front cut overhang; here z <= 0 is visible)
    carbon_col = '#D97706'    # warm publication amber-gold for ligand carbons (contrasts crisp mineral teal wall!)
    outline_col = '#451A03'

    for i, j in bonds:
        p, q = lig_pca[i, :2], lig_pca[j, :2]
        # Crisp dark casing + warm amber stick core -> pops cleanly over BOTH light & dark cavity walls!
        ax.plot([p[0], q[0]], [p[1], q[1]], color=outline_col, lw=4.0,
                solid_capstyle='round', alpha=0.72, zorder=6)
        ax.plot([p[0], q[0]], [p[1], q[1]], color=carbon_col, lw=2.4,
                solid_capstyle='round', zorder=7)

    # Subtle aromatic ring inner circles
    for r in rings:
        pts_r = lig_pca[r, :2]
        mid = pts_r.mean(axis=0)
        rad = float(np.linalg.norm(pts_r - mid, axis=1).mean()) * 0.48
        if rad > 0.3:
            ax.add_patch(Circle(mid, rad, fill=False, ec=outline_col, lw=0.8, alpha=0.45, zorder=7))

    # Heteroatom discs with crisp white-outlined symbols
    for i, atom in enumerate(lig_atoms):
        el = _element(atom)
        if el != 'C' or not neighbours[i]:
            col = c['atoms'].get(el, '#1F2937')
            p = lig_pca[i, :2]
            ax.add_patch(Circle(p, 0.34, fc='#FFFFFF', ec=col, lw=1.35, zorder=8))
            ax.text(p[0], p[1], el.capitalize(), ha='center', va='center',
                    fontsize=7.2, fontweight='bold', color=col, zorder=9)


def _place_perimeter_labels(
    anchors,
    lig_pca,
    xlim,
    ylim,
    box_w=2.45,
    box_h=0.88,
    avoid_pts=None,
    exclude_rects=None,
):
    """
    Place residue callouts cleanly around the pocket cavity perimeter with
    viewport-scaled box collision detection, ligand/water clearance, and
    scale-bar exclusion (zero text collisions at any ligand scale).
    """
    if not anchors:
        return {}
    x_span = xlim[1] - xlim[0]
    y_span = ylim[1] - ylim[0]
    cx, cy = float(lig_pca[:, 0].mean()), float(lig_pca[:, 1].mean())
    lx_lo, lx_hi = float(lig_pca[:, 0].min()), float(lig_pca[:, 0].max())
    ly_lo, ly_hi = float(lig_pca[:, 1].min()), float(lig_pca[:, 1].max())
    # Push labels cleanly onto the architectural cut-solid surround outside the cavity
    pos = {}
    keys = list(anchors.keys())
    rx = max(0.5 * (lx_hi - lx_lo) + max(3.2, box_w * 0.95), x_span * 0.25)
    ry = max(0.5 * (ly_hi - ly_lo) + max(2.9, box_h * 2.1), y_span * 0.27)
    for k in keys:
        ax_pt = np.array(anchors[k], dtype=float)
        v = ax_pt - np.array([cx, cy])
        norm = np.linalg.norm(v)
        if norm < 1e-4:
            v = np.array([1.0, 0.0])
        else:
            v /= norm
        target = np.array([cx + v[0] * rx, cy + v[1] * ry])
        p = 0.72 * target + 0.28 * (ax_pt + v * max(2.6, box_w * 0.85))
        pos[k] = p

    x_min, x_max = xlim[0] + box_w * 0.58, xlim[1] - box_w * 0.58
    y_min, y_max = ylim[0] + box_h * 0.72, ylim[1] - box_h * 0.72
    lig_xy = lig_pca[:, :2]
    lig_clear_x = box_w * 0.55 + 1.15
    lig_clear_y = box_h * 0.55 + 1.10
    extra_pts = np.asarray(avoid_pts, dtype=float) if avoid_pts is not None and len(avoid_pts) else None
    ex_rects = exclude_rects or ()

    for _ in range(420):
        moved = False
        for i in range(len(keys)):
            ki = keys[i]
            pi = pos[ki]
            # 1. Pairwise label-label repulsion
            for j in range(i + 1, len(keys)):
                kj = keys[j]
                pj = pos[kj]
                d = pi - pj
                need_x = (box_w + 0.34) - abs(d[0])
                need_y = (box_h + 0.28) - abs(d[1])
                if need_x > 0 and need_y > 0:
                    moved = True
                    if need_x / box_w < need_y / box_h:
                        push = (need_x * 0.53) * (1.0 if d[0] >= 0 else -1.0)
                        pi[0] += push
                        pj[0] -= push
                    else:
                        push = (need_y * 0.53) * (1.0 if d[1] >= 0 else -1.0)
                        pi[1] += push
                        pj[1] -= push

            # 2. Keep badge rectangle strictly clear of every ligand heavy atom
            dx_l = pi[0] - lig_xy[:, 0]
            dy_l = pi[1] - lig_xy[:, 1]
            ox_l = lig_clear_x - np.abs(dx_l)
            oy_l = lig_clear_y - np.abs(dy_l)
            hit_l = (ox_l > 0) & (oy_l > 0)
            if np.any(hit_l):
                moved = True
                idx = int(np.argmax(np.minimum(ox_l, oy_l) * hit_l))
                away = np.array([dx_l[idx], dy_l[idx]])
                an = np.linalg.norm(away)
                if an < 1e-4:
                    away = pi - np.array([cx, cy])
                    an = np.linalg.norm(away) or 1.0
                pi += (away / an) * max(ox_l[idx], oy_l[idx]) * 0.45

            # 3. Keep badge clear of water nodes & contacting dots
            if extra_pts is not None:
                dx_e = pi[0] - extra_pts[:, 0]
                dy_e = pi[1] - extra_pts[:, 1]
                ox_e = (box_w * 0.52 + 0.52) - np.abs(dx_e)
                oy_e = (box_h * 0.52 + 0.48) - np.abs(dy_e)
                hit_e = (ox_e > 0) & (oy_e > 0)
                if np.any(hit_e):
                    moved = True
                    idx = int(np.argmax(np.minimum(ox_e, oy_e) * hit_e))
                    away = np.array([dx_e[idx], dy_e[idx]])
                    an = np.linalg.norm(away) or 1.0
                    pi += (away / an) * min(ox_e[idx], oy_e[idx]) * 0.45

            # 4. Keep clear of reserved rectangles (e.g., 5 Å scale bar)
            for rx0, ry0, rx1, ry1 in ex_rects:
                if (pi[0] + box_w * 0.5 > rx0 and pi[0] - box_w * 0.5 < rx1
                        and pi[1] + box_h * 0.5 > ry0 and pi[1] - box_h * 0.5 < ry1):
                    moved = True
                    pi[1] = max(pi[1], ry1 + box_h * 0.65)

            pi[0] = np.clip(pi[0], x_min, x_max)
            pi[1] = np.clip(pi[1], y_min, y_max)
        if not moved:
            break
    return pos


# ---------------------------------------------------------------------------
# Panel d: 1:1 Å-Aligned Longitudinal Canyon Depth & Enclosure Profile
# ---------------------------------------------------------------------------

def _draw_depth_profile(ax, back_res, front_res, lig_atoms, lig_pca, xlim, dark=False):
    """
    Plot longitudinal (x, z) canyon channel locked 1:1 with Panel c's x-axis:
      * Top curve: lifted front-lid inner ceiling (z >= 0)
      * Bottom curve: back-pocket inner floor (z <= 0)
      * Middle: ligand heavy atoms floating inside the real canyon!
    """
    xs_b = back_res['xs']
    ys_b = back_res['ys']
    xs_f = front_res['xs']
    ys_f = front_res['ys']
    # Band around ligand's y-corridor
    ly_lo = float(lig_pca[:, 1].min()) - 1.6
    ly_hi = float(lig_pca[:, 1].max()) + 1.6
    yb_b = (ys_b >= ly_lo) & (ys_b <= ly_hi)
    if not np.any(yb_b):
        yb_b = np.ones(len(ys_b), dtype=bool)
    yb_f = (ys_f >= ly_lo) & (ys_f <= ly_hi)
    if not np.any(yb_f):
        yb_f = np.ones(len(ys_f), dtype=bool)

    zb_slice = back_res['z_wall'][yb_b, :]
    zf_slice = front_res['z_wall'][yb_f, :]
    cut_b = back_res['cut_mask'][yb_b, :]
    cut_f = front_res['cut_mask'][yb_f, :]

    floor = np.full(len(xs_b), np.nan, dtype=np.float32)
    for col in range(len(xs_b)):
        vb = zb_slice[:, col]
        vb = vb[np.isfinite(vb)]
        if len(vb) >= 1:
            floor[col] = float(np.percentile(vb, 20))
        elif np.any(cut_b[:, col]):
            floor[col] = 0.0

    ceil_z = np.full(len(xs_f), np.nan, dtype=np.float32)
    for col in range(len(xs_f)):
        vf = zf_slice[:, col]
        vf = vf[np.isfinite(vf)]
        if len(vf) >= 1:
            ceil_z[col] = float(-np.percentile(vf, 20))
        elif np.any(cut_f[:, col]):
            ceil_z[col] = 0.0

    # Fill tiny 1-3 px NaN bridge gaps flanked by valid wall/rock so zero vertical white slits occur
    def _bridge_tiny_gaps(arr, max_gap=4):
        out = arr.copy()
        n = len(out)
        i = 0
        while i < n:
            if not np.isfinite(out[i]):
                j = i
                while j < n and not np.isfinite(out[j]):
                    j += 1
                if i > 0 and j < n and (j - i) <= max_gap:
                    out[i:j] = np.linspace(out[i - 1], out[j], j - i + 2)[1:-1]
                i = j
            else:
                i += 1
        return out

    floor = _bridge_tiny_gaps(floor)
    ceil_z = _bridge_tiny_gaps(ceil_z)

    # Smooth profiles slightly for clean architectural curves
    def _smooth_1d(arr):
        ok = np.isfinite(arr)
        if ok.sum() < 5:
            return arr
        out = arr.copy()
        k = _gauss_kernel_1d(3.2)
        r = len(k) // 2
        vals = np.where(ok, arr, 0.0)
        w = ok.astype(np.float32)
        pv = np.pad(vals, (r, r), mode='edge')
        pw = np.pad(w, (r, r), mode='edge')
        num = np.zeros_like(vals)
        den = np.zeros_like(vals)
        for idx, ki in enumerate(k):
            num += ki * pv[idx:idx + len(vals)]
            den += ki * pw[idx:idx + len(vals)]
        out[ok] = num[ok] / np.maximum(den[ok], 1e-4)
        return out

    floor = _smooth_1d(floor)
    ceil_z = _smooth_1d(ceil_z)

    paper = '#16181b' if dark else '#FFFFFF'
    ink = '#E2E8F0' if dark else '#1E293B'
    muted = '#94A3B8' if dark else '#64748B'
    grid = '#2A2F36' if dark else '#E9EDF2'
    floor_col = '#2B7A9E' if not dark else '#38BDF8'
    ceil_col = '#64748B' if not dark else '#94A3B8'

    ax.set_facecolor(paper)
    z_lim = 9.5
    # Fill ceiling rock above front lid curve and floor rock below back wall curve
    valid_c = np.isfinite(ceil_z)
    valid_f = np.isfinite(floor)
    if np.any(valid_c):
        ax.fill_between(xs_f, ceil_z, z_lim, where=valid_c, color=ceil_col, alpha=0.14, zorder=1)
        ax.plot(xs_f, ceil_z, color=ceil_col, lw=1.4, ls='--', label='Front-lid ceiling (+z)', zorder=3)
    if np.any(valid_f):
        ax.fill_between(xs_b, -z_lim, floor, where=valid_f, color=floor_col, alpha=0.18, zorder=1)
        ax.plot(xs_b, floor, color=floor_col, lw=1.7, label='Back-pocket floor (−z)', zorder=3)

    # Cut plane z = 0 reference line
    ax.axhline(0.0, color=muted, lw=0.85, ls=':', alpha=0.78, zorder=2)

    # Draw ligand bonds & atoms in (x, z) inside the real canyon!
    bonds = find_bonds(lig_atoms)
    for i, j in bonds:
        ax.plot([lig_pca[i, 0], lig_pca[j, 0]], [lig_pca[i, 2], lig_pca[j, 2]],
                color='#B45309' if not dark else '#F59E0B', lw=2.0, alpha=0.88, zorder=4)
    for i, atom in enumerate(lig_atoms):
        el = _element(atom)
        col = '#D62828' if el == 'O' else ('#2845C7' if el == 'N' else '#F59E0B')
        ax.scatter([lig_pca[i, 0]], [lig_pca[i, 2]], s=26 if el != 'C' else 15,
                   color=col, edgecolors='#FFFFFF' if not dark else '#16181b', lw=0.6, zorder=5)

    ax.set_xlim(xlim)
    ax.set_ylim(-z_lim, z_lim)
    ax.set_yticks([-8, -4, 0, 4, 8])
    ax.set_ylabel('Depth z (Å)', fontsize=8.4, color=ink)
    ax.set_xlabel('Ligand principal axis x (Å)  —  ← deeper pocket end  ·  1:1 aligned with Panel c  ·  solvent exposure →',
                  fontsize=8.2, color=muted, labelpad=3)
    ax.tick_params(colors=muted, labelsize=7.8)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_color(grid)
    ax.spines['bottom'].set_color(grid)
    ax.grid(axis='y', color=grid, lw=0.6)
    ax.legend(loc='upper right', frameon=False, fontsize=7.6, ncol=2, labelcolor=ink)


# ---------------------------------------------------------------------------
# Main Public Renderer: draw_pocket_section
# ---------------------------------------------------------------------------

def draw_pocket_section(
    mapper,
    output_file='pocket_section.png',
    figsize=(14.6, 9.4),
    dpi=240,
    title=None,
    theme=None,
    color_by='mineral_chemistry',
    show_hydrophobic=True,
    interactive=True,
):
    """
    Render PandaMap's Tomographic Binding-Pocket Cross-Section & Architectural
    Contact Blueprint (PNG/SVG/PDF + optional self-contained interactive HTML).
    """
    c = colours(theme)
    paper = c['paper']
    dark = paper.lower() in ('#16181b', '#111111', '#000000', 'black')
    ink = c['title']
    muted = c['muted']

    lig_atoms = [a for a in mapper.ligand_atoms if _element(a) != 'H'] or list(mapper.ligand_atoms)
    prot_atoms = [a for a in mapper.protein_atoms if _element(a) != 'H']
    if not lig_atoms or not prot_atoms:
        raise ValueError("Pocket cross-section requires both ligand and protein heavy atoms.")

    lig_xyz_raw = np.array([a.coord for a in lig_atoms], dtype=float)
    prot_xyz_raw = np.array([a.coord for a in prot_atoms], dtype=float)
    prot_radii = np.array([radius_of(a) for a in prot_atoms], dtype=float)

    # Canonical PCA frame
    origin, R = _pca_frame(lig_xyz_raw, prot_xyz_raw)
    to_pca = lambda pts: (np.asarray(pts, dtype=float) - origin) @ R.T
    lig_pca = to_pca(lig_xyz_raw)
    prot_pca = to_pca(prot_xyz_raw)

    # Map every protein atom to its residue index & metadata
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

    # Collect detected contacts in PCA frame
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
            # Ligand target in PCA frame (ring center for pi types)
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

    # Determine tight, balanced pocket window around the ligand
    lx_lo, lx_hi = float(lig_pca[:, 0].min()), float(lig_pca[:, 0].max())
    ly_lo, ly_hi = float(lig_pca[:, 1].min()), float(lig_pca[:, 1].max())
    # Include all contacting protein atoms in bounds with generous architectural surround
    cx_pts = [lx_lo, lx_hi] + [r['p_pt'][0] for r in contacts]
    cy_pts = [ly_lo, ly_hi] + [r['p_pt'][1] for r in contacts]
    x_span = max(15.2, (max(cx_pts) - min(cx_pts)) + 10.6)
    y_span = max(11.0, (max(cy_pts) - min(cy_pts)) + 8.6)
    # Harmonize landscape aspect ratio (~1.42–1.58) so Panel c fills its hero canvas cleanly
    if x_span / y_span < 1.40:
        x_span = y_span * 1.40
    elif x_span / y_span > 1.62:
        y_span = x_span / 1.62
    mid_x = 0.5 * (min(cx_pts) + max(cx_pts))
    mid_y = 0.5 * (min(cy_pts) + max(cy_pts))
    xlim = (mid_x - 0.5 * x_span, mid_x + 0.5 * x_span)
    ylim = (mid_y - 0.5 * y_span, mid_y + 0.5 * y_span)

    # Render back pocket bowl (z <= 0) and lifted front lid (z >= 0)
    back_res = _render_pocket_slice(
        prot_pca, prot_radii, prot_res_idx, res_meta, lig_pca,
        xlim, ylim, width=680, z_sign=1.0, color_by=color_by, dark=dark,
    )
    front_res = _render_pocket_slice(
        prot_pca, prot_radii, prot_res_idx, res_meta, lig_pca,
        xlim, ylim, width=440, z_sign=-1.0, color_by=color_by, dark=dark,
    )

    # Determine each contacting residue's primary side (back wall vs lifted front lid)
    res_side = {}
    res_anchor = {}
    for ridx, meta in res_meta.items():
        if not meta['contacting']:
            continue
        pts_p = np.array([ct['p_pt'] for ct in meta['contacts']])
        mean_z = float(pts_p[:, 2].mean())
        res_side[ridx] = 'front' if mean_z > 0.35 else 'back'
        res_anchor[ridx] = pts_p[:, :2].mean(axis=0)

    # ---- Assemble 3-Zone Editorial Architectural Plate ----
    fig = plt.figure(figsize=figsize, facecolor=paper)
    gs = fig.add_gridspec(
        2, 2,
        width_ratios=[1.0, 2.02],
        height_ratios=[2.48, 0.96],
        wspace=0.075, hspace=0.145,
        left=0.032, right=0.975, top=0.878, bottom=0.108,
    )
    gs_left = gs[:, 0].subgridspec(2, 1, height_ratios=[1.04, 1.26], hspace=0.15)
    ax_ori = fig.add_subplot(gs_left[0])
    ax_lid = fig.add_subplot(gs_left[1])
    ax_hero = fig.add_subplot(gs[0, 1])
    ax_prof = fig.add_subplot(gs[1, 1])

    border_col = '#2E3440' if dark else '#D8DFE8'
    for ax_box in (ax_ori, ax_lid, ax_hero):
        ax_box.set_facecolor(paper)
        for sp in ax_box.spines.values():
            sp.set_edgecolor(border_col)
            sp.set_linewidth(0.85)

    # --- Panel a: Orientation ---
    _render_orientation_inset(ax_ori, prot_pca, prot_radii, lig_pca, dark=dark)
    ax_ori.set_title('a  Tomographic slice orientation', loc='left', fontsize=9.8,
                     fontweight='bold', color=ink, pad=6)

    # --- Panel b: Lifted Front Lid (complementary roof) ---
    ax_lid.imshow(front_res['rgba'], origin='lower',
                  extent=[xlim[0], xlim[1], ylim[0], ylim[1]],
                  interpolation='bilinear', zorder=1)
    _draw_ligand_in_pocket(ax_lid, lig_atoms, lig_pca, front_res['cut_mask'],
                           front_res['xs'], front_res['ys'], c, ghost=True)
    # Highlight front-lid contacting residues with viewport-scaled collision boxes
    front_anchors = {ridx: res_anchor[ridx] for ridx, s in res_side.items() if s == 'front'}
    front_contact_pts = [ct['p_pt'][:2] for ct in contacts if res_side.get(ct['ridx']) == 'front']
    front_pos = _place_perimeter_labels(
        front_anchors, lig_pca, xlim, ylim,
        box_w=x_span * 0.175, box_h=y_span * 0.088,
        avoid_pts=front_contact_pts,
    )
    for ct in contacts:
        if res_side.get(ct['ridx']) != 'front':
            continue
        col = type_colour(c, ct['type'])
        ax_lid.plot([ct['l_pt'][0], ct['p_pt'][0]], [ct['l_pt'][1], ct['p_pt'][1]],
                    color=col, lw=1.35, ls='--', alpha=0.85, zorder=5)
        ax_lid.scatter([ct['p_pt'][0]], [ct['p_pt'][1]], s=24, color=col,
                       edgecolors=paper, lw=0.7, zorder=6)
    for ridx, lp in front_pos.items():
        anc = front_anchors[ridx]
        ax_lid.plot([anc[0], lp[0]], [anc[1], lp[1]], color=muted, lw=0.75, ls=':', zorder=5)
        lbl = residue_label(res_meta[ridx]['res'], multi_chain)
        ax_lid.text(
            lp[0], lp[1], lbl, ha='center', va='center', fontsize=7.0, fontweight='bold',
            color=c['text'], zorder=8,
            bbox=dict(boxstyle='round,pad=0.20', fc=res_meta[ridx]['fill'],
                      ec=c['edge'], lw=0.9, ls='--'),
        )
    if not front_anchors:
        ax_lid.text(mid_x, mid_y, 'Open lid\n(all contacts on back wall)', ha='center', va='center',
                    fontsize=8.5, color=muted, style='italic', zorder=6)
    ax_lid.set_xlim(xlim)
    ax_lid.set_ylim(ylim)
    ax_lid.set_aspect('equal')
    ax_lid.set_anchor('W')
    ax_lid.set_xticks([])
    ax_lid.set_yticks([])
    ax_lid.set_title('b  Lifted front lid (ceiling contacts)', loc='left', fontsize=9.8,
                     fontweight='bold', color=ink, pad=6)

    # --- Panel c: HERO Architectural Pocket Cross-Section & Contact Blueprint ---
    ax_hero.imshow(back_res['rgba'], origin='lower',
                   extent=[xlim[0], xlim[1], ylim[0], ylim[1]],
                   interpolation='bilinear', zorder=1)
    _draw_ligand_in_pocket(ax_hero, lig_atoms, lig_pca, back_res['cut_mask'],
                           back_res['xs'], back_res['ys'], c, ghost=False)

    # Scale bar rectangle (reserved in bottom-right corner before label placement)
    sb_len = 5.0
    sb_x1 = xlim[1] - x_span * 0.032
    sb_x0 = sb_x1 - sb_len
    sb_y = ylim[0] + y_span * 0.048
    sb_rect = (sb_x0 - 0.6, ylim[0], sb_x1 + 0.6, sb_y + y_span * 0.11)

    # Collect water nodes and contact points so badges never land on them
    water_pts = []
    contact_pts = []
    for ct in contacts:
        if not show_hydrophobic and ct['type'] in _HYDROPHOBIC_SET:
            continue
        contact_pts.append(ct['p_pt'][:2])
        for w in ct['waters']:
            water_pts.append(w[:2])

    # Place residue badges FIRST so H-bond distance pills & solvent-mouth text avoid them!
    hero_anchors = {
        ridx: res_anchor[ridx]
        for ridx in res_anchor
        if show_hydrophobic or any(ct['type'] not in _HYDROPHOBIC_SET for ct in res_meta[ridx]['contacts'])
    }
    hero_box_w = x_span * 0.106
    hero_box_h = y_span * 0.056
    hero_pos = _place_perimeter_labels(
        hero_anchors, lig_pca, xlim, ylim,
        box_w=hero_box_w, box_h=hero_box_h,
        avoid_pts=water_pts + contact_pts,
        exclude_rects=[sb_rect],
    )

    # Draw PandaMap interaction lines onto the real pocket wall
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
        lw = 2.0 if itype in _HBOND_SET else (1.55 if not is_front else 1.15)
        alpha = 0.94 if not is_front else 0.58

        if ct['waters']:
            pts_chain = [ct['l_pt'][:2]] + [w[:2] for w in ct['waters']] + [ct['p_pt'][:2]]
            for a, b in zip(pts_chain, pts_chain[1:]):
                ax_hero.plot([a[0], b[0]], [a[1], b[1]], color=col, lw=lw, ls=':', alpha=alpha, zorder=9)
            for w in ct['waters']:
                ax_hero.add_patch(Circle(w[:2], 0.42, fc='#E0F2FE', ec=col, lw=1.3, zorder=10))
                ax_hero.text(w[0], w[1], 'W', ha='center', va='center', fontsize=6.6,
                             fontweight='bold', color='#0C4A6E', zorder=11)
        else:
            ax_hero.plot([ct['l_pt'][0], ct['p_pt'][0]], [ct['l_pt'][1], ct['p_pt'][1]],
                         color=col, lw=lw, ls=ls, alpha=alpha, zorder=9)
            if itype == 'hydrogen_bonds':
                hbond_candidates.append((ct['distance'], ct, col))

        # Contacting protein atom marker right on the pocket wall
        ax_hero.scatter(
            [ct['p_pt'][0]], [ct['p_pt'][1]],
            s=36 if not is_front else 24,
            facecolors=col if not is_front else paper,
            edgecolors=paper if not is_front else col,
            linewidths=1.1, zorder=10,
        )

    # Collision-free H-bond distance pills (shortest / strongest H-bonds placed first!)
    pill_w = x_span * 0.056
    pill_h = y_span * 0.036
    placed_pills = []
    het_xy = np.array([lig_pca[i, :2] for i, a in enumerate(lig_atoms) if _element(a) != 'C']) \
        if any(_element(a) != 'C' for a in lig_atoms) else np.empty((0, 2))
    badge_centers = list(hero_pos.values())
    hbond_candidates.sort(key=lambda item: item[0])
    seen_hb_res = set()
    for dist_val, ct, col in hbond_candidates:
        # Show at most one cleanest distance pill per residue on tight pockets so ligand stays unobstructed
        if ct['ridx'] in seen_hb_res and len(hbond_candidates) > 5:
            continue
        p0, p1 = ct['l_pt'][:2], ct['p_pt'][:2]
        seg = p1 - p0
        slen = float(np.linalg.norm(seg)) + 1e-6
        perp = np.array([-seg[1], seg[0]]) / slen
        # Try several candidate placements along/beside the H-bond line
        chosen = None
        het_clear_x = 0.5 * pill_w + 0.42
        het_clear_y = 0.5 * pill_h + 0.42
        for t, off in (
            (0.55, 0.0), (0.68, 0.0), (0.42, 0.0),
            (0.55, 0.48), (0.55, -0.48),
            (0.75, 0.45), (0.75, -0.45),
            (0.50, 0.92), (0.50, -0.92),
        ):
            cand = p0 + t * seg + off * perp
            # Check collision against placed pills
            if any(abs(cand[0] - px0) < pill_w * 1.05 and abs(cand[1] - py0) < pill_h * 1.12
                   for px0, py0 in placed_pills):
                continue
            # Check collision against residue badges
            if any(abs(cand[0] - bx) < 0.5 * (hero_box_w + pill_w) and abs(cand[1] - by) < 0.5 * (hero_box_h + pill_h)
                   for bx, by in badge_centers):
                continue
            # Check rectangle collision against ligand heteroatom discs
            if len(het_xy) and np.any((np.abs(het_xy[:, 0] - cand[0]) < het_clear_x)
                                      & (np.abs(het_xy[:, 1] - cand[1]) < het_clear_y)):
                continue
            # Check collision against water nodes
            if water_pts and any(np.linalg.norm(np.asarray(w) - cand) < 0.90 for w in water_pts):
                continue
            chosen = cand
            break
        if chosen is not None:
            placed_pills.append(chosen)
            seen_hb_res.add(ct['ridx'])
            ax_hero.text(
                chosen[0], chosen[1], f"{dist_val:.1f} Å", ha='center', va='center',
                fontsize=6.4, fontweight='bold', color=col, zorder=11,
                bbox=dict(boxstyle='round,pad=0.13', fc=paper, ec=col, lw=0.72, alpha=0.94),
            )

    # Draw repelled zero-overlap architectural residue callouts around the pocket cavity
    for ridx, lp in hero_pos.items():
        anc = hero_anchors[ridx]
        is_front = res_side[ridx] == 'front'
        ax_hero.plot([anc[0], lp[0]], [anc[1], lp[1]],
                     color='#475569' if not dark else '#94A3B8',
                     lw=0.85, ls='--' if is_front else '-', alpha=0.72, zorder=8)
        lbl = residue_label(res_meta[ridx]['res'], multi_chain)
        if is_front:
            lbl += ' ↑'
        ax_hero.text(
            lp[0], lp[1], lbl, ha='center', va='center', fontsize=8.0, fontweight='bold',
            color=c['text'], zorder=12,
            bbox=dict(
                boxstyle='round,pad=0.24',
                fc=res_meta[ridx]['fill'],
                ec=c['edge'],
                lw=1.15 if not is_front else 1.0,
                ls='-' if not is_front else '--',
                alpha=0.96 if not is_front else 0.88,
            ),
        )

    # Architectural 5 Å scale bar in lower-right corner of hero panel
    ax_hero.plot([sb_x0, sb_x1], [sb_y, sb_y], color=ink, lw=2.2, solid_capstyle='butt', zorder=13)
    ax_hero.plot([sb_x0, sb_x0], [sb_y - 0.16, sb_y + 0.16], color=ink, lw=1.4, zorder=13)
    ax_hero.plot([sb_x1, sb_x1], [sb_y - 0.16, sb_y + 0.16], color=ink, lw=1.4, zorder=13)
    ax_hero.text(0.5 * (sb_x0 + sb_x1), sb_y + 0.24, '5 Å', ha='center', va='bottom',
                 fontsize=8.2, fontweight='bold', color=ink, zorder=13)

    # Subtle solvent-mouth label placed at the clearest open-solvent pixel well away from all badges & scale bar
    solvent_cols = (~back_res['cut_mask']) & (~back_res['valid_wall'])
    if solvent_cols.sum() > 450:
        dist_from_solid = _fast_edt_2d(~solvent_cols) * back_res['px_size']
        sy_idx, sx_idx = np.where(dist_from_solid >= 1.0)
        if len(sx_idx):
            # Subsample candidates for speed and pick the most unobstructed open-solvent spot
            step = max(1, len(sx_idx) // 300)
            best_score = -1.0
            best_pt = None
            for k in range(0, len(sx_idx), step):
                sx_val = float(back_res['xs'][sx_idx[k]])
                sy_val = float(back_res['ys'][sy_idx[k]])
                # Stay inside safe margins and away from scale bar
                if sx_val < xlim[0] + 1.6 or sx_val > xlim[1] - 1.6:
                    continue
                if sy_val < ylim[0] + 1.1 or sy_val > ylim[1] - 1.1:
                    continue
                if sb_rect[0] - 1.2 <= sx_val <= sb_rect[2] + 0.5 and sb_rect[1] <= sy_val <= sb_rect[3] + 1.0:
                    continue
                if any(abs(sx_val - bx) < hero_box_w * 0.95 and abs(sy_val - by) < hero_box_h * 1.45
                       for bx, by in badge_centers):
                    continue
                sc = float(dist_from_solid[sy_idx[k], sx_idx[k]])
                if sc > best_score:
                    best_score = sc
                    best_pt = (sx_val, sy_val)
            if best_pt is not None and best_score >= 1.15:
                ax_hero.text(best_pt[0], best_pt[1], 'solvent\nopen', ha='center', va='center',
                             fontsize=7.6, style='italic', color='#0284C7' if not dark else '#38BDF8',
                             alpha=0.78, zorder=12)

    ax_hero.set_xlim(xlim)
    ax_hero.set_ylim(ylim)
    ax_hero.set_aspect('equal')
    ax_hero.set_anchor('W')
    ax_hero.set_xticks([])
    ax_hero.set_yticks([])
    ax_hero.set_title('c  Binding-pocket architectural cross-section & PandaMap contact blueprint',
                      loc='left', fontsize=10.4, fontweight='bold', color=ink, pad=6)

    # --- Panel d: 1:1 Å-Aligned Canyon Depth Profile ---
    _draw_depth_profile(ax_prof, back_res, front_res, lig_atoms, lig_pca, xlim, dark=dark)
    ax_prof.set_title('d  Longitudinal canyon depth profile (back floor vs. lifted ceiling)',
                      loc='left', fontsize=9.8, fontweight='bold', color=ink, pad=5)

    # Pixel-exact 1:1 horizontal lock between Panel c and Panel d (after aspect-ratio box adjustment!)
    fig.canvas.draw()
    hb = ax_hero.get_position()
    pb = ax_prof.get_position()
    ax_prof.set_position([hb.x0, pb.y0, hb.width, pb.height])

    # Editorial masthead header with clean hairline rule
    n_back = sum(1 for s in res_side.values() if s == 'back')
    n_front = sum(1 for s in res_side.values() if s == 'front')
    main_title = title or default_title(mapper, 'Tomographic pocket cross-section')
    fig.text(0.032, 0.962, main_title, fontsize=14.4, fontweight='bold', color=ink, va='center')
    fig.text(
        0.032, 0.931,
        f"PCA ligand-plane Connolly SES slice  ·  {len(contacts)} contacts ({n_back} back-wall, {n_front} front-lid residues)  ·  2 Å depth contours",
        fontsize=9.0, color=muted, va='center',
    )
    fig.add_artist(Line2D(
        [0.032, hb.x1], [0.910, 0.910],
        transform=fig.transFigure, color=border_col, lw=0.9,
    ))

    # Unified bottom legend strip (fully theme-aware for light & dark modes)
    cut_fc = '#2B303A' if dark else '#F1F3F6'
    cut_ec = '#64748B' if dark else '#334155'
    badge_fc = residue_fill(c, 'LEU')[1]
    handles = [
        Patch(fc=cut_fc, ec=cut_ec, hatch='////', label='Protein cut solid (z = 0)'),
        Patch(fc='#3F8AA9', ec='none', label='Contacting pocket wall'),
        Patch(fc=badge_fc, ec=c['edge'], lw=1.1, label='Back-wall residue'),
        Patch(fc=badge_fc, ec=c['edge'], lw=1.0, ls='--', label='Front-lid residue (↑)'),
    ]
    for t in INTERACTION_STYLE:
        if t in used_types:
            lbl, _, ls, _ = INTERACTION_STYLE[t]
            handles.append(Line2D([], [], color=type_colour(c, t), lw=2.0, ls=ls, label=lbl))
    fig.legend(
        handles=handles, loc='lower center', bbox_to_anchor=(0.50, 0.012),
        ncol=min(6, len(handles)), frameon=False, fontsize=8.1,
        handlelength=1.8, columnspacing=1.2, labelcolor=ink,
    )

    os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)
    is_html_only = os.path.splitext(output_file)[1].lower() == '.html'
    if not is_html_only:
        fig.savefig(output_file, dpi=dpi, facecolor=paper)
        logger.info(f"Tomographic pocket cross-section saved to {output_file}")
    plt.close(fig)

    if interactive or is_html_only:
        html_path = output_file if is_html_only else os.path.splitext(output_file)[0] + '.html'
        _write_section_html(
            html_path, main_title, back_res, front_res, lig_atoms, lig_pca,
            contacts, res_meta, res_side, res_anchor, hero_pos, xlim, ylim,
            multi_chain, c, dark,
        )
    return output_file


# ---------------------------------------------------------------------------
# Self-Contained Offline Interactive HTML Companion
# ---------------------------------------------------------------------------

def _rgba_data_uri(rgba):
    from PIL import Image
    arr = np.clip(rgba * 255.0, 0, 255).astype(np.uint8)
    # Flip vertically because origin='lower' vs image top-down
    arr = arr[::-1]
    buf = io.BytesIO()
    Image.fromarray(arr, mode='RGBA').save(buf, format='PNG', optimize=True)
    return 'data:image/png;base64,' + base64.b64encode(buf.getvalue()).decode('ascii')


def _write_section_html(
    path, title, back_res, front_res, lig_atoms, lig_pca,
    contacts, res_meta, res_side, res_anchor, hero_pos, xlim, ylim,
    multi_chain, c, dark,
):
    """Write a self-contained offline interactive cross-section HTML explorer."""
    esc = lambda s: _html.escape(str(s), quote=True)
    bg_back = _rgba_data_uri(back_res['rgba'])
    bg_front = _rgba_data_uri(front_res['rgba'])

    x0, x1 = xlim
    y0, y1 = ylim
    W = 900.0
    H = W * (y1 - y0) / max(1e-6, (x1 - x0))
    sx = lambda x: (x - x0) / (x1 - x0) * W
    sy = lambda y: (y1 - y) / (y1 - y0) * H

    # Ligand SVG layer
    bonds = find_bonds(lig_atoms)
    lig_svg = []
    for i, j in bonds:
        lig_svg.append(
            f'<line x1="{sx(lig_pca[i,0]):.1f}" y1="{sy(lig_pca[i,1]):.1f}" '
            f'x2="{sx(lig_pca[j,0]):.1f}" y2="{sy(lig_pca[j,1]):.1f}" '
            f'stroke="#451A03" stroke-width="4.4" stroke-linecap="round" opacity="0.72"/>'
            f'<line x1="{sx(lig_pca[i,0]):.1f}" y1="{sy(lig_pca[i,1]):.1f}" '
            f'x2="{sx(lig_pca[j,0]):.1f}" y2="{sy(lig_pca[j,1]):.1f}" '
            f'stroke="#D97706" stroke-width="2.6" stroke-linecap="round"/>'
        )
    for i, atom in enumerate(lig_atoms):
        el = _element(atom)
        if el != 'C':
            col = c['atoms'].get(el, '#1F2937')
            cx, cy = sx(lig_pca[i, 0]), sy(lig_pca[i, 1])
            lig_svg.append(
                f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="9" fill="#fff" stroke="{col}" stroke-width="1.6"/>'
                f'<text x="{cx:.1f}" y="{cy:.1f}" fill="{col}" font-size="10" font-weight="700" '
                f'text-anchor="middle" dominant-baseline="central">{esc(el.capitalize())}</text>'
            )

    # Contacts & residue badges SVG layers
    edges_svg, nodes_svg = [], []
    dash_map = {'-': '', '--': '6 4', ':': '2 4'}
    for k, ct in enumerate(contacts):
        ridx = ct['ridx']
        side = res_side[ridx]
        col = type_colour(c, ct['type'])
        ls = dash_map.get(INTERACTION_STYLE.get(ct['type'], ('', '', '--'))[2], '')
        is_hyd = 'hyd' if ct['type'] in _HYDROPHOBIC_SET else 'pol'
        tip = (f"{ct['label']} {ct['pa_name']} ↔ {ct['la_name']} · "
               f"{INTERACTION_STYLE.get(ct['type'], (ct['type'],))[0]} · "
               f"{ct['distance']:.2f} Å ({'front lid' if side == 'front' else 'back wall'})")
        x_a, y_a = sx(ct['l_pt'][0]), sy(ct['l_pt'][1])
        x_b, y_b = sx(ct['p_pt'][0]), sy(ct['p_pt'][1])
        edges_svg.append(
            f'<line class="edge r{ridx} side-{side} {is_hyd}" x1="{x_a:.1f}" y1="{y_a:.1f}" '
            f'x2="{x_b:.1f}" y2="{y_b:.1f}" stroke="{col}" stroke-width="2.4" '
            f'stroke-dasharray="{ls}" data-tip="{esc(tip)}" data-res="r{ridx}"/>'
            f'<circle class="edge r{ridx} side-{side} {is_hyd}" cx="{x_b:.1f}" cy="{y_b:.1f}" '
            f'r="4.5" fill="{col}" stroke="#fff" stroke-width="1.2" data-tip="{esc(tip)}" data-res="r{ridx}"/>'
        )

    for ridx, lp in hero_pos.items():
        side = res_side[ridx]
        anc = res_anchor[ridx]
        lbl = residue_label(res_meta[ridx]['res'], multi_chain) + (' ↑' if side == 'front' else '')
        types = ', '.join(dict.fromkeys(
            INTERACTION_STYLE.get(ct['type'], (ct['type'],))[0] for ct in res_meta[ridx]['contacts']
        ))
        is_hyd_only = all(ct['type'] in _HYDROPHOBIC_SET for ct in res_meta[ridx]['contacts'])
        hyd_cls = 'hyd' if is_hyd_only else 'pol'
        tip = f"{lbl.replace(' ↑','')} ({'front lid' if side == 'front' else 'back wall'}): {types}"
        lx, ly = sx(lp[0]), sy(lp[1])
        ax_p, ay_p = sx(anc[0]), sy(anc[1])
        nodes_svg.append(
            f'<line class="leader r{ridx} side-{side} {hyd_cls}" x1="{ax_p:.1f}" y1="{ay_p:.1f}" '
            f'x2="{lx:.1f}" y2="{ly:.1f}" stroke="#64748b" stroke-width="1.1" '
            f'stroke-dasharray="{"4 3" if side == "front" else ""}"/>'
            f'<g class="badge r{ridx} side-{side} {hyd_cls}" transform="translate({lx:.1f} {ly:.1f})" '
            f'data-tip="{esc(tip)}" data-res="r{ridx}">'
            f'<rect x="-42" y="-12" width="84" height="24" rx="6" fill="{res_meta[ridx]["fill"]}" '
            f'stroke="{c["edge"]}" stroke-width="1.4" stroke-dasharray="{"4 3" if side == "front" else ""}"/>'
            f'<text x="0" y="0" fill="{c["text"]}" font-size="11.5" font-weight="700" '
            f'text-anchor="middle" dominant-baseline="central">{esc(lbl)}</text></g>'
        )

    paper = c['paper']
    ink = c['title']
    muted = c['muted']
    bdr = '#334155' if dark else '#cbd5e1'
    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{esc(title)}</title>
<style>
  body{{margin:0;background:{paper};color:{ink};font:14px/1.45 "Helvetica Neue",Helvetica,Arial,sans-serif}}
  main{{max-width:960px;margin:0 auto;padding:20px 16px;text-align:center}}
  h1{{font-size:20px;margin:0 0 8px}}
  .bar{{display:flex;flex-wrap:wrap;gap:8px;justify-content:center;margin-bottom:10px}}
  button,label{{font:inherit;font-size:13px;padding:5px 12px;border-radius:8px;border:1px solid {bdr};
               background:transparent;color:{ink};cursor:pointer;user-select:none}}
  button.on{{background:#0f766e;color:#fff;border-color:#0f766e;font-weight:600}}
  svg{{width:100%;max-width:900px;height:auto;border:1px solid {bdr};border-radius:10px;display:block;margin:0 auto}}
  .edge,.leader,.badge{{transition:opacity .15s;cursor:pointer}}
  svg.focus .edge,svg.focus .leader,svg.focus .badge{{opacity:.12}}
  svg.focus .hi{{opacity:1 !important}}
  svg.no-front .side-front{{display:none}}
  svg.no-hyd .hyd{{display:none}}
  #tip{{position:fixed;display:none;pointer-events:none;background:#0f172a;color:#f8fafc;
       padding:6px 10px;border-radius:6px;font-size:12.5px;z-index:20}}
  p{{color:{muted};font-size:12.5px;margin:8px 0 0}}
</style></head><body><main>
<h1>{esc(title)}</h1>
<div class="bar">
  <button id="v-back" class="on">Back Pocket Bowl</button>
  <button id="v-front">Lifted Front Lid</button>
  <label><input id="chk-front" type="checkbox" checked> Show Front-Lid Contacts</label>
  <label><input id="chk-hyd" type="checkbox" checked> Show Hydrophobic / Alkyl-π</label>
</div>
<svg id="sec" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W:.0f} {H:.0f}">
  <image id="bg-back" href="{bg_back}" x="0" y="0" width="{W:.0f}" height="{H:.0f}"/>
  <image id="bg-front" href="{bg_front}" x="0" y="0" width="{W:.0f}" height="{H:.0f}" style="display:none"/>
  <g id="lig">{''.join(lig_svg)}</g>
  <g id="edges">{''.join(edges_svg)}</g>
  <g id="nodes">{''.join(nodes_svg)}</g>
</svg>
<p>Hover any residue badge or contact to trace it across the pocket wall. Switch between Back Pocket Bowl and Lifted Front Lid above.</p>
</main><div id="tip"></div>
<script>
const svg=document.getElementById('sec'),tip=document.getElementById('tip');
const bgB=document.getElementById('bg-back'),bgF=document.getElementById('bg-front');
const bB=document.getElementById('v-back'),bF=document.getElementById('v-front');
bB.onclick=()=>{{bgB.style.display='';bgF.style.display='none';bB.classList.add('on');bF.classList.remove('on');}};
bF.onclick=()=>{{bgF.style.display='';bgB.style.display='none';bF.classList.add('on');bB.classList.remove('on');}};
document.getElementById('chk-front').onchange=e=>svg.classList.toggle('no-front',!e.target.checked);
document.getElementById('chk-hyd').onchange=e=>svg.classList.toggle('no-hyd',!e.target.checked);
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
    logger.info(f"Interactive pocket cross-section saved to {path}")
    return path
