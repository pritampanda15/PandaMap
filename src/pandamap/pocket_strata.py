"""
Original 3D Binding-Pocket Cutaway Suite for PandaMap (zero external C/ray-tracing
dependencies — pure NumPy + Matplotlib + Pillow):

1. ``draw_pocket_strata`` (``--diagrams strata``):
   **3-Layer Exploded Pocket Stratigraphy** — vertically explodes the pocket
   into three aligned isometric strata (Roof Canopy ``z > 0``, Suspended Ligand
   Core ``z = 0``, and Extruded Floor Basin ``z < 0``) with zero mirror-flipping,
   vertical plumb-line contact rays, Floor vs. Roof ``AtomicDockExplain`` ΔE
   asymmetry bars, a signed Z-elevation contact ladder, and an offline interactive
   ``.html`` companion with a live **Explode Slider (0% → 100%)**.
2. ``draw_pocket_peel`` (``--diagrams peel``):
   **Azimuthal "Peel-Back" Pocket Dome** — one unified circular composition
   pairing the inner Pocket Floor basin with a radially peeled concentric Roof
   Collar preserving every residue's exact compass bearing, plus an Azimuthal
   Enclosure Compass Rose and Floor vs. Roof ΔE anchors.
3. ``draw_pocket_xray`` (``--diagrams xray``):
   **Translucent X-Ray Glass Lid & Serial CT/MRI Z-Tomography** — single 3D
   pocket view overlaying a frosted violet glass ceiling contour mesh onto the
   solid mineral floor, paired with a signed Z-depth ladder, 4 serial CT
   Z-slices (``z = -3, -1, +1, +3 Å``), and an offline interactive ``.html``
   companion with a live **CT Z-Plane Scrubber & Glass Opacity slider**.
4. ``render_strata_movie``:
   Renders a smooth animated looping ``.gif`` exploding and closing the 3-Layer
   Pocket Stratigraphy.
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
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyBboxPatch, Patch, Polygon
from matplotlib.transforms import Affine2D

from .diagram import (
    INTERACTION_STYLE,
    _OTHER_RESIDUE,
    _PRIORITY,
    _RESIDUE_CLASS,
    _RING_TYPES,
    _element,
)
from .energy_attribution import attribute_energies
from .figure_parts import (
    apply_nature_typography,
    colours,
    residue_label,
    type_colour,
)
from .ligand2d import find_bonds, smallest_ring
from .pocket_atlas import _render_bathymetric_slice
from .pocket_section import _HYDROPHOBIC_SET, _PROBE, _fast_edt_2d, _pca_frame
from .validation import radius_of

logger = logging.getLogger("pandamap")

_ROOF_LIGHT = LinearSegmentedColormap.from_list(
    'pandamap_roof_light',
    ['#F3F0F7', '#DFD9EC', '#B6ACD4', '#7C6FAD', '#4E4480', '#302857'],
)
_ROOF_DARK = LinearSegmentedColormap.from_list(
    'pandamap_roof_dark',
    ['#5B5085', '#473D6E', '#352D57', '#262042', '#1B1630', '#120E22'],
)


def _is_dark_theme(theme):
    c = colours(theme)
    paper = to_rgb(c.get('paper', '#ffffff'))
    lum = 0.299 * paper[0] + 0.587 * paper[1] + 0.114 * paper[2]
    return lum < 0.45


def _iso_project(x, y, z_lift, cos_a, sin_a, sin_b):
    """Axonometric orthographic projection keeping constant-u vertical plumb-lines."""
    u = x * cos_a - y * sin_a
    v = (x * sin_a + y * cos_a) * sin_b + z_lift
    return u, v


def _slab_affine(cos_a, sin_a, sin_b, z_lift):
    """Exact matplotlib Affine2D mapping flat (x, y) coords onto a tilted slab at z_lift."""
    m = np.array([
        [cos_a, -sin_a, 0.0],
        [sin_a * sin_b, cos_a * sin_b, z_lift],
        [0.0, 0.0, 1.0],
    ], dtype=float)
    return Affine2D(m)


def _prepare_pocket_data(mapper, show_hydrophobic=True):
    """Extract ligand/protein PCA frame, Floor/Roof contact classification, and ΔE."""
    if not getattr(mapper, 'interactions', None):
        mapper.detect_interactions()
    energy = attribute_energies(mapper)

    res_dE = {}
    for r in energy.get('residues', []):
        res_obj = r.get('res')
        if res_obj is not None:
            rk = (res_obj.get_parent().id, res_obj.resname.strip(), int(res_obj.id[1]))
            res_dE[rk] = float(r.get('total', 0.0))
    atom_dE = {a['name']: float(a['total']) for a in energy.get('atoms', [])}

    lig_atoms = [a for a in mapper.ligand_atoms if _element(a) != 'H']
    if not lig_atoms:
        lig_atoms = list(mapper.ligand_atoms)
    lig_raw = np.array([a.coord for a in lig_atoms], dtype=float)
    lig_idx_map = {a: i for i, a in enumerate(lig_atoms)}

    prot_atoms = [a for a in mapper.protein_atoms if _element(a) != 'H']
    if not prot_atoms:
        prot_atoms = list(mapper.protein_atoms)
    prot_raw = np.array([a.coord for a in prot_atoms], dtype=float) if prot_atoms else np.zeros((0, 3))
    prot_radii = np.array([radius_of(a) for a in prot_atoms], dtype=float) if prot_atoms else np.zeros((0,))

    origin, R = _pca_frame(lig_raw, prot_raw)
    lig_xyz = (lig_raw - origin) @ R.T
    prot_xyz = (prot_raw - origin) @ R.T if len(prot_raw) else np.zeros((0, 3))
    multi_chain = len({a.get_parent().get_parent().id for a in prot_atoms}) > 1

    res_id_to_i = {}
    res_meta = {}
    prot_res_idx = np.full(len(prot_atoms), -1, dtype=np.int32)
    for i, a in enumerate(prot_atoms):
        res = a.get_parent()
        key = (res.get_parent().id, res.resname.strip(), int(res.id[1]))
        if key not in res_id_to_i:
            idx = len(res_id_to_i)
            res_id_to_i[key] = idx
            res_meta[idx] = {
                'key': key,
                'label': residue_label(res, multi_chain),
                'resname': res.resname.strip(),
                'cls': _RESIDUE_CLASS.get(res.resname.strip(), _OTHER_RESIDUE)[0],
                'contacting': False,
            }
        prot_res_idx[i] = res_id_to_i[key]

    bonds = find_bonds(lig_atoms)
    neighbours = [[] for _ in lig_atoms]
    for i, j in bonds:
        neighbours[i].append(j)
        neighbours[j].append(i)

    contacts = []
    res_contacts = {}
    water_nodes = {}

    for itype, items in mapper.interactions.items():
        if not show_hydrophobic and itype in _HYDROPHOBIC_SET:
            continue
        for c in items:
            res = c.get('protein_residue')
            la = c.get('ligand_atom')
            pa = c.get('protein_atom')
            if res is None or la is None or pa is None:
                continue
            key = (res.get_parent().id, res.resname.strip(), int(res.id[1]))
            if key in res_id_to_i:
                res_meta[res_id_to_i[key]]['contacting'] = True

            li = lig_idx_map.get(la)
            if li is None:
                li = int(np.argmin(np.linalg.norm(lig_raw - np.asarray(la.coord, dtype=float), axis=1)))
            if itype in _RING_TYPES:
                ring = smallest_ring(li, neighbours)
                l_pt = lig_xyz[ring].mean(axis=0) if ring else lig_xyz[li]
            else:
                l_pt = lig_xyz[li]

            p_pt = (np.asarray(pa.coord, dtype=float) - origin) @ R.T
            waters = []
            for w in (c.get('water_residues') or []):
                if 'O' in w:
                    w_pt = (np.asarray(w['O'].coord, dtype=float) - origin) @ R.T
                    wk = (w.get_parent().id, int(w.id[1]))
                    water_nodes[wk] = w_pt
                    waters.append(w_pt)

            rec = {
                'type': itype, 'prio': _PRIORITY.get(itype, 99),
                'res': res, 'key': key, 'label': residue_label(res, multi_chain),
                'l_pt': l_pt, 'p_pt': p_pt,
                'dist': float(c.get('distance', np.linalg.norm(p_pt - l_pt))),
                'waters': waters, 'dE': res_dE.get(key, 0.0),
            }
            contacts.append(rec)
            res_contacts.setdefault(key, []).append(rec)

    res_summary = {}
    for key, clist in res_contacts.items():
        clist.sort(key=lambda r: (r['prio'], r['dist']))
        best = clist[0]
        mean_z = float(np.mean([r['p_pt'][2] for r in clist]))
        res_summary[key] = {
            'key': key, 'res': best['res'], 'label': best['label'],
            'best_type': best['type'], 'best_dist': best['dist'],
            'p_pt': best['p_pt'], 'l_pt': best['l_pt'],
            'mean_z': mean_z, 'stratum': 'roof' if mean_z >= 0.0 else 'floor',
            'dE': res_dE.get(key, 0.0), 'n_contacts': len(clist),
            'types': list(dict.fromkeys(r['type'] for r in clist)),
        }

    # Hemisphere 3D enclosure % via Fibonacci ray-casting
    n_rays = 420
    golden = (1.0 + math.sqrt(5.0)) / 2.0
    i_arr = np.arange(n_rays, dtype=float)
    z_r = 1.0 - 2.0 * (i_arr + 0.5) / n_rays
    r_xy = np.sqrt(np.maximum(0.0, 1.0 - z_r * z_r))
    th = 2.0 * math.pi * i_arr / golden
    dirs = np.column_stack([r_xy * np.cos(th), r_xy * np.sin(th), z_r])
    if len(prot_xyz):
        near_mask = np.linalg.norm(prot_xyz, axis=1) < 13.0
        near_p = prot_xyz[near_mask]
        near_r = prot_radii[near_mask] + 0.6
    else:
        near_p, near_r = np.zeros((0, 3)), np.zeros((0,))
    if len(near_p):
        proj = near_p @ dirs.T
        p_norm2 = np.sum(near_p * near_p, axis=1)[:, None]
        perp2 = p_norm2 - proj * proj
        hit = (proj > 0.5) & (perp2 <= (near_r[:, None] ** 2))
        blocked = np.any(hit, axis=0)
    else:
        blocked = np.zeros(n_rays, dtype=bool)
    enc_roof = 100.0 * float(np.mean(blocked[z_r >= 0]))
    enc_floor = 100.0 * float(np.mean(blocked[z_r < 0]))

    return {
        'mapper': mapper, 'energy': energy, 'res_dE': res_dE, 'atom_dE': atom_dE,
        'lig_atoms': lig_atoms, 'lig_xyz': lig_xyz, 'bonds': bonds,
        'prot_xyz': prot_xyz, 'prot_radii': prot_radii,
        'prot_res_idx': prot_res_idx, 'res_meta': res_meta,
        'contacts': contacts, 'res_contacts': res_contacts,
        'res_summary': res_summary, 'water_nodes': water_nodes,
        'enc_roof': enc_roof, 'enc_floor': enc_floor,
    }


def _render_roof_canopy(prot_xyz, prot_radii, prot_res_idx, res_meta, lig_xyz,
                        xlim, ylim, width=640, dark=False):
    """Render overhead Pocket Roof (z > 0) in top-down (x, y) registration (no mirror flip)."""
    sl = _render_bathymetric_slice(
        prot_xyz, prot_radii, prot_res_idx, res_meta, lig_xyz,
        xlim=xlim, ylim=ylim, width=width, z_sign=-1.0, dark=dark,
    )
    rgba = sl['rgba'].copy()
    cut_mask = sl['cut_mask']
    cav_mask = sl['valid_wall']
    z_wall = sl['z_wall']

    roof_cmap = _ROOF_DARK if dark else _ROOF_LIGHT
    has_roof = cut_mask | cav_mask
    depth = np.clip(-z_wall / 9.0, 0.0, 1.0)
    roof_rgb = roof_cmap(depth)[..., :3]

    lum_orig = np.clip(0.299 * rgba[..., 0] + 0.587 * rgba[..., 1] + 0.114 * rgba[..., 2], 0.08, 1.0)
    base_lum = 0.30 if dark else 0.72
    shade = np.clip(lum_orig / base_lum, 0.58, 1.22)[..., None]

    out = np.zeros_like(rgba)
    cut_col = np.array([0.23, 0.22, 0.30]) if dark else np.array([0.89, 0.88, 0.92])
    out[cut_mask, :3] = cut_col
    out[cut_mask, 3] = 0.76

    cav_only = cav_mask & (~cut_mask)
    out[cav_only, :3] = np.clip(roof_rgb[cav_only] * shade[cav_only], 0.0, 1.0)
    out[cav_only, 3] = np.clip(0.68 + 0.24 * (1.0 - depth[cav_only]), 0.65, 0.90)
    out[~has_roof, 3] = 0.0
    sl['rgba'] = out
    sl['has_roof'] = has_roof
    return sl


def _draw_slab_frame(ax, xlim, ylim, z_lift, cos_a, sin_a, sin_b,
                     edge_color, bevel_color, fill_color=None, alpha=1.0,
                     thickness=0.55, ls='-', lw=1.0, zorder=2, shadow=True):
    """Draw parallelogram slab outline + optional 3D front bevel & soft shadow."""
    x0, x1 = xlim
    y0, y1 = ylim
    corners_xy = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    pts = np.array([_iso_project(x, y, z_lift, cos_a, sin_a, sin_b) for x, y in corners_xy])

    if shadow:
        sh = pts.copy()
        sh[:, 1] -= thickness * 1.45
        sh[:, 0] += thickness * 0.25
        ax.add_patch(Polygon(sh, closed=True, facecolor='#000000', edgecolor='none',
                             alpha=0.07, zorder=zorder - 1))

    if fill_color is not None:
        ax.add_patch(Polygon(pts, closed=True, facecolor=fill_color, edgecolor='none',
                             alpha=alpha, zorder=zorder))

    if thickness > 0 and bevel_color is not None:
        edges = [(0, 1), (1, 2), (2, 3), (3, 0)]
        edges_sorted = sorted(edges, key=lambda e: 0.5 * (pts[e[0], 1] + pts[e[1], 1]))
        for idx_e, (a, b) in enumerate(edges_sorted[:2]):
            p1, p2 = pts[a], pts[b]
            quad = np.array([p1, p2, p2 - [0, thickness], p1 - [0, thickness]])
            shade = 0.88 if idx_e == 0 else 0.78
            bc = np.clip(np.array(to_rgb(bevel_color)) * shade, 0, 1)
            ax.add_patch(Polygon(quad, closed=True, facecolor=bc, edgecolor=edge_color,
                                 lw=0.45, alpha=0.92, zorder=zorder + 0.5))

    ax.add_patch(Polygon(pts, closed=True, facecolor='none', edgecolor=edge_color,
                         lw=lw, ls=ls, zorder=zorder + 2))
    return pts


def _place_side_labels(entries, v_min, v_max, u_left, u_right, min_gap=1.70):
    """Place residue callouts cleanly in left & right margin columns with zero overlap."""
    left_items = sorted([e for e in entries if e['u'] < 0.0], key=lambda e: e['v'])
    right_items = sorted([e for e in entries if e['u'] >= 0.0], key=lambda e: e['v'])

    while len(left_items) > len(right_items) + 2 and left_items:
        move = max(left_items, key=lambda e: e['u'])
        left_items.remove(move)
        right_items.append(move)
        right_items.sort(key=lambda e: e['v'])
    while len(right_items) > len(left_items) + 2 and right_items:
        move = min(right_items, key=lambda e: e['u'])
        right_items.remove(move)
        left_items.append(move)
        left_items.sort(key=lambda e: e['v'])

    placed = []
    for side, items, u_target in (('left', left_items, u_left), ('right', right_items, u_right)):
        if not items:
            continue
        ys = [e['v'] for e in items]
        for _ in range(30):
            changed = False
            for i in range(1, len(ys)):
                if ys[i] - ys[i - 1] < min_gap:
                    mid = 0.5 * (ys[i] + ys[i - 1])
                    ys[i - 1] = mid - 0.5 * min_gap
                    ys[i] = mid + 0.5 * min_gap
                    changed = True
            if ys[0] < v_min:
                shift = v_min - ys[0]
                ys = [y + shift for y in ys]
            if ys[-1] > v_max:
                shift = ys[-1] - v_max
                ys = [y - shift for y in ys]
            if not changed:
                break
        for e, ly in zip(items, ys):
            e_out = dict(e)
            e_out['lu'] = u_target
            e_out['lv'] = ly
            e_out['side'] = side
            placed.append(e_out)
    return placed


def _relax_angles(items, min_dtheta=0.25):
    """Circular angular relaxation so perimeter badges never overlap."""
    if not items:
        return []
    ordered = sorted(items, key=lambda e: e['theta'])
    thetas = [e['theta'] for e in ordered]
    n = len(thetas)
    if n > 1:
        gap = min(min_dtheta, (2.0 * math.pi * 0.90) / n)
        for _ in range(45):
            changed = False
            for i in range(n):
                j = (i + 1) % n
                diff = thetas[j] - thetas[i]
                if j == 0:
                    diff += 2.0 * math.pi
                if diff < gap:
                    push = 0.5 * (gap - diff)
                    thetas[i] -= push
                    thetas[j] += push
                    changed = True
            if not changed:
                break
    out = []
    for e, th in zip(ordered, thetas):
        d = dict(e)
        d['theta_placed'] = th
        out.append(d)
    return out


def _rgba_to_b64_png(rgba):
    """Encode an RGBA float [0..1] array to base64 PNG (flipped to image top-down)."""
    from PIL import Image
    arr = np.clip(np.flipud(rgba) * 255.0, 0, 255).astype(np.uint8)
    buf = io.BytesIO()
    Image.fromarray(arr, mode='RGBA').save(buf, format='PNG', optimize=True)
    return base64.b64encode(buf.getvalue()).decode('ascii')


# =============================================================================
# 1. OPTION 1: 3-LAYER EXPLODED POCKET STRATIGRAPHY (--diagrams strata)
# =============================================================================

def _write_strata_html(html_path, title_text, subtitle_text, floor_b64, roof_b64,
                       D, xlim, ylim, dark=False):
    """Write self-contained offline HTML explorer with a live Explode Slider (0% -> 100%)."""
    bg = '#0e1218' if dark else '#ffffff'
    panel = '#151b26' if dark else '#f8fafc'
    ink = '#e8eef5' if dark else '#1a202c'
    muted = '#94a3b8' if dark else '#526071'
    border = '#263042' if dark else '#e2e8f0'
    c_theme = colours('dark' if dark else None)

    lig_xyz = D['lig_xyz']
    lig_atoms = D['lig_atoms']
    bonds = D['bonds']
    res_summary = D['res_summary']

    payload = {
        'xlim': list(xlim),
        'ylim': list(ylim),
        'floor_png': 'data:image/png;base64,' + floor_b64,
        'roof_png': 'data:image/png;base64,' + roof_b64,
        'lig_atoms': [
            {'x': round(float(lig_xyz[i, 0]), 2), 'y': round(float(lig_xyz[i, 1]), 2),
             'z': round(float(lig_xyz[i, 2]), 2), 'el': _element(lig_atoms[i])}
            for i in range(len(lig_atoms))
        ],
        'bonds': [[int(i), int(j)] for i, j in bonds],
        'residues': [
            {
                'label': r['label'], 'stratum': r['stratum'],
                'lx': round(float(r['l_pt'][0]), 2), 'ly': round(float(r['l_pt'][1]), 2),
                'px': round(float(r['p_pt'][0]), 2), 'py': round(float(r['p_pt'][1]), 2),
                'z': round(float(r['mean_z']), 2), 'dist': round(float(r['best_dist']), 2),
                'dE': round(float(r['dE']), 2),
                'type': INTERACTION_STYLE.get(r['best_type'], (r['best_type'], '#64748b'))[0],
                'color': type_colour(c_theme, r['best_type']),
                'hb': r['best_type'] in ('hydrogen_bonds', 'water_bridges'),
            }
            for r in sorted(res_summary.values(), key=lambda x: x['mean_z'], reverse=True)
        ],
    }

    html_src = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><title>{_html.escape(title_text)} — Pocket Stratigraphy</title>
<style>
  *{{box-sizing:border-box;margin:0;padding:0}}
  body{{background:{bg};color:{ink};font-family:Arial,Helvetica,sans-serif;padding:20px}}
  .wrap{{max-width:1120px;margin:0 auto}}
  h1{{font-size:20px;font-weight:700}}
  .sub{{font-size:12px;color:{muted};margin:4px 0 14px}}
  .bar{{display:flex;gap:16px;align-items:center;flex-wrap:wrap;background:{panel};border:1px solid {border};border-radius:10px;padding:10px 14px;margin-bottom:14px;font-size:12px}}
  .bar label{{display:flex;align-items:center;gap:6px;cursor:pointer}}
  input[type=range]{{width:210px;accent-color:#5e5099;cursor:pointer}}
  .stage{{background:{panel};border:1px solid {border};border-radius:12px;overflow:hidden;position:relative}}
  canvas{{display:block;width:100%;height:auto}}
  .tip{{position:absolute;pointer-events:none;background:{bg};border:1px solid {border};border-radius:6px;padding:6px 9px;font-size:11px;display:none;box-shadow:0 6px 18px rgba(0,0,0,0.22)}}
</style></head>
<body><div class="wrap">
  <h1>{_html.escape(title_text)}</h1>
  <div class="sub">{_html.escape(subtitle_text)}</div>
  <div class="bar">
    <label><strong>Explode Separation:</strong>
      <input id="slExp" type="range" min="0" max="100" value="100">
      <span id="expVal">100%</span>
    </label>
    <label><input id="ckRoof" type="checkbox" checked> Roof Canopy (z &gt; 0)</label>
    <label><input id="ckLig" type="checkbox" checked> Ligand Core (z = 0)</label>
    <label><input id="ckFloor" type="checkbox" checked> Pocket Floor (z &lt; 0)</label>
    <label><input id="ckLabels" type="checkbox" checked> Residue Labels</label>
  </div>
  <div class="stage"><canvas id="cv" width="1080" height="720"></canvas><div id="tip" class="tip"></div></div>
</div>
<script>
const D = {json.dumps(payload, separators=(',', ':'))};
const cv = document.getElementById('cv'), ctx = cv.getContext('2d');
const imgF = new Image(), imgR = new Image();
imgF.src = D.floor_png; imgR.src = D.roof_png;
const x0 = D.xlim[0], x1 = D.xlim[1], y0 = D.ylim[0], y1 = D.ylim[1];
const yaw = -19 * Math.PI / 180, pitch = 25 * Math.PI / 180;
const ca = Math.cos(yaw), sa = Math.sin(yaw), sb = Math.sin(pitch);
function iso(x, y, lift) {{ return [x*ca - y*sa, (x*sa + y*ca)*sb + lift]; }}
const corners = [[x0,y0],[x1,y0],[x1,y1],[x0,y1]].map(([x,y])=>iso(x,y,0));
const uMin = Math.min(...corners.map(p=>p[0])), uMax = Math.max(...corners.map(p=>p[0]));
const vMin = Math.min(...corners.map(p=>p[1])), vMax = Math.max(...corners.map(p=>p[1]));
const vSpan = vMax - vMin, uSpan = uMax - uMin;
let explode = 1.0, showR = true, showL = true, showF = true, showLbl = true;

function toPx(u, v) {{
  const sc = Math.min(cv.width / (uSpan * 1.65), cv.height / (vSpan * 3.25));
  const cx = cv.width * 0.5 - 0.5 * (uMin + uMax) * sc;
  const cy = cv.height * 0.77 + vMin * sc;
  return [cx + u * sc, cy - v * sc, sc];
}}
function drawSlabImg(img, lift, edgeCol, dash) {{
  if (!img.complete) return;
  const sc = Math.min(cv.width / (uSpan * 1.65), cv.height / (vSpan * 3.25));
  const cx = cv.width * 0.5 - 0.5 * (uMin + uMax) * sc;
  const cy = cv.height * 0.77 + vMin * sc;
  ctx.save();
  // Map image pixel (ix, iy) -> (x, y) -> (u, v) -> canvas (px, py)
  const iw = img.width || 1, ih = img.height || 1;
  const sx = (x1 - x0) / iw, sy = (y0 - y1) / ih;
  const a = sc * ca * sx, b = -sc * sa * sb * sx;
  const c = -sc * sa * sy, d = -sc * ca * sb * sy;
  const e = cx + sc * (x0 * ca - y1 * sa);
  const f = cy - sc * ((x0 * sa + y1 * ca) * sb + lift);
  ctx.setTransform(a, b, c, d, e, f);
  ctx.drawImage(img, 0, 0);
  ctx.restore();
  const poly = [[x0,y0],[x1,y0],[x1,y1],[x0,y1]].map(([x,y])=>toPx(...iso(x,y,lift)));
  ctx.save(); ctx.beginPath();
  poly.forEach((p, i) => i ? ctx.lineTo(p[0], p[1]) : ctx.moveTo(p[0], p[1]));
  ctx.closePath(); ctx.strokeStyle = edgeCol; ctx.lineWidth = 1.4;
  if (dash) ctx.setLineDash([6, 4]);
  ctx.stroke(); ctx.restore();
}}
function render() {{
  ctx.clearRect(0, 0, cv.width, cv.height);
  const hF = 0, hL = 0.90 * vSpan * explode, hR = 1.80 * vSpan * explode;
  if (showF) drawSlabImg(imgF, hF, '#2a637c', false);
  // Floor beams
  if (showF && showL) {{
    for (const r of D.residues) if (r.stratum === 'floor') {{
      const p1 = toPx(...iso(r.lx, r.ly, hL)), p2 = toPx(...iso(r.px, r.py, hF));
      ctx.save(); ctx.strokeStyle = r.color; ctx.lineWidth = r.hb ? 2.2 : 1.3;
      if (!r.hb) ctx.setLineDash([4, 3]);
      ctx.beginPath(); ctx.moveTo(p1[0], p1[1]); ctx.lineTo(p2[0], p2[1]); ctx.stroke();
      ctx.fillStyle = r.color; ctx.beginPath(); ctx.arc(p2[0], p2[1], 4.2, 0, Math.PI*2); ctx.fill();
      ctx.restore();
    }}
  }}
  // Ligand core
  if (showL) {{
    const polyL = [[x0,y0],[x1,y0],[x1,y1],[x0,y1]].map(([x,y])=>toPx(...iso(x,y,hL)));
    ctx.save(); ctx.beginPath();
    polyL.forEach((p,i)=>i?ctx.lineTo(p[0],p[1]):ctx.moveTo(p[0],p[1]));
    ctx.closePath(); ctx.strokeStyle = '#94a3b8'; ctx.lineWidth = 1; ctx.setLineDash([5,4]); ctx.stroke(); ctx.restore();
    const pts = D.lig_atoms.map(a => toPx(...iso(a.x, a.y, hL + a.z * 0.2)));
    ctx.save(); ctx.lineCap = 'round';
    for (const [i, j] of D.bonds) {{
      ctx.strokeStyle = '{bg}'; ctx.lineWidth = 6; ctx.beginPath(); ctx.moveTo(pts[i][0], pts[i][1]); ctx.lineTo(pts[j][0], pts[j][1]); ctx.stroke();
      ctx.strokeStyle = '{ink}'; ctx.lineWidth = 3; ctx.beginPath(); ctx.moveTo(pts[i][0], pts[i][1]); ctx.lineTo(pts[j][0], pts[j][1]); ctx.stroke();
    }}
    const cpk = {{N:'#2563eb',O:'#dc2626',S:'#d97706',F:'#059669',CL:'#059669',P:'#ea580c'}};
    D.lig_atoms.forEach((a, i) => {{
      if (a.el !== 'C') {{
        ctx.fillStyle = cpk[a.el] || '#64748b'; ctx.beginPath(); ctx.arc(pts[i][0], pts[i][1], 6, 0, Math.PI*2); ctx.fill();
        ctx.fillStyle = '#fff'; ctx.font = '700 8px Arial'; ctx.textAlign = 'center'; ctx.textBaseline = 'middle'; ctx.fillText(a.el, pts[i][0], pts[i][1]);
      }}
    }});
    ctx.restore();
  }}
  // Roof canopy + Roof beams
  if (showR) drawSlabImg(imgR, hR, '#5e5099', true);
  if (showR && showL) {{
    for (const r of D.residues) if (r.stratum === 'roof') {{
      const p1 = toPx(...iso(r.lx, r.ly, hL)), p2 = toPx(...iso(r.px, r.py, hR));
      ctx.save(); ctx.strokeStyle = r.color; ctx.lineWidth = r.hb ? 2.2 : 1.3;
      if (!r.hb) ctx.setLineDash([4, 3]);
      ctx.beginPath(); ctx.moveTo(p1[0], p1[1]); ctx.lineTo(p2[0], p2[1]); ctx.stroke();
      ctx.fillStyle = r.color; ctx.beginPath(); ctx.arc(p2[0], p2[1], 4.2, 0, Math.PI*2); ctx.fill();
      ctx.restore();
    }}
  }}
  if (showLbl) {{
    ctx.font = '700 11px Arial'; ctx.textBaseline = 'middle';
    for (const r of D.residues) {{
      if ((r.stratum === 'roof' && !showR) || (r.stratum === 'floor' && !showF)) continue;
      const lift = r.stratum === 'roof' ? hR : hF;
      const p = toPx(...iso(r.px, r.py, lift));
      const left = p[0] < cv.width * 0.5;
      const tx = left ? Math.max(12, p[0] - 90) : Math.min(cv.width - 96, p[0] + 40);
      ctx.save();
      ctx.strokeStyle = r.color; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(p[0], p[1]); ctx.lineTo(tx + (left ? 72 : 0), p[1]); ctx.stroke();
      ctx.fillStyle = '{bg}'; ctx.strokeStyle = r.color; ctx.lineWidth = 1.2;
      if (r.stratum === 'roof') ctx.setLineDash([4, 2]);
      ctx.beginPath(); ctx.roundRect(tx, p[1] - 10, 76, 20, 5); ctx.fill(); ctx.stroke(); ctx.setLineDash([]);
      ctx.fillStyle = '{ink}'; ctx.textAlign = 'center'; ctx.fillText(r.label, tx + 38, p[1]);
      ctx.restore();
    }}
  }}
}}
imgF.onload = render; imgR.onload = render;
document.getElementById('slExp').oninput = e => {{ explode = e.target.value / 100; document.getElementById('expVal').textContent = e.target.value + '%'; render(); }};
document.getElementById('ckRoof').onchange = e => {{ showR = e.target.checked; render(); }};
document.getElementById('ckLig').onchange = e => {{ showL = e.target.checked; render(); }};
document.getElementById('ckFloor').onchange = e => {{ showF = e.target.checked; render(); }};
document.getElementById('ckLabels').onchange = e => {{ showLbl = e.target.checked; render(); }};
render();
</script></body></html>"""

    with open(html_path, 'w', encoding='utf-8') as fh:
        fh.write(html_src)
    return html_path


def _render_strata_figure(D, xlim, ylim, floor_sl, roof_sl, title=None,
                          theme=None, explode_frac=1.0):
    """Build the Matplotlib Figure for 3-Layer Exploded Pocket Stratigraphy."""
    dark = _is_dark_theme(theme)
    c_theme = colours(theme)
    lig_atoms = D['lig_atoms']
    lig_xyz = D['lig_xyz']
    bonds = D['bonds']
    res_summary = D['res_summary']
    res_contacts = D['res_contacts']
    contacts = D['contacts']
    energy = D['energy']
    atom_dE = D['atom_dE']
    enc_floor = D['enc_floor']
    enc_roof = D['enc_roof']

    yaw_deg = -19.0
    pitch_deg = 25.0
    cos_a = math.cos(math.radians(yaw_deg))
    sin_a = math.sin(math.radians(yaw_deg))
    sin_b = math.sin(math.radians(pitch_deg))
    cos_b = math.cos(math.radians(pitch_deg))

    corners = np.array([_iso_project(x, y, 0.0, cos_a, sin_a, sin_b)
                        for x in xlim for y in ylim])
    u_min, u_max = float(corners[:, 0].min()), float(corners[:, 0].max())
    v_span = float(corners[:, 1].max() - corners[:, 1].min())
    u_span = u_max - u_min

    # Scale explode height by explode_frac (1.0 = full exploded static plate; 0.0..1.0 for animation!)
    ef = float(np.clip(explode_frac, 0.0, 1.0))
    H_floor = 0.0
    H_lig = 0.92 * v_span * ef
    H_roof = 1.84 * v_span * ef
    H_roof_max = 1.84 * v_span

    bg = c_theme.get('paper', '#0E1218' if dark else '#FFFFFF')
    ink = c_theme.get('ink', '#E8EEF5' if dark else '#1A202C')
    sub_ink = '#9AA6B8' if dark else '#526071'
    grid_col = '#242C38' if dark else '#E6EBF0'
    floor_edge = '#3A7CA5' if dark else '#2A637C'
    floor_bevel = '#1D3342' if dark else '#9BB7C4'
    roof_edge = '#8B7EC8' if dark else '#5E5099'
    lig_frame_edge = '#5E6C80' if dark else '#94A3B8'
    bond_col = '#F1F5F9' if dark else '#1E2430'
    bond_casing = bg

    fig = plt.figure(figsize=(11.2, 7.2), facecolor=bg)
    gs = fig.add_gridspec(
        2, 2,
        width_ratios=[2.30, 1.0],
        height_ratios=[0.95, 1.45],
        left=0.02, right=0.975, top=0.885, bottom=0.115,
        wspace=0.14, hspace=0.30,
    )
    ax = fig.add_subplot(gs[:, 0])
    ax_bal = fig.add_subplot(gs[0, 1])
    ax_z = fig.add_subplot(gs[1, 1])
    for a in (ax, ax_bal, ax_z):
        a.set_facecolor(bg)

    # Panel a: 3-Layer Exploded Stratigraphy
    ax.set_aspect('equal', adjustable='box')
    ax.axis('off')

    # Stratum 1: Pocket Floor (z < 0)
    _draw_slab_frame(
        ax, xlim, ylim, H_floor, cos_a, sin_a, sin_b,
        edge_color=floor_edge, bevel_color=floor_bevel,
        fill_color='#101D26' if dark else '#EEF4F6', alpha=0.95,
        thickness=0.58, lw=1.05, zorder=2, shadow=True,
    )
    aff_floor = _slab_affine(cos_a, sin_a, sin_b, H_floor) + ax.transData
    ax.imshow(
        floor_sl['rgba'], origin='lower',
        extent=[xlim[0], xlim[1], ylim[0], ylim[1]],
        interpolation='bilinear', transform=aff_floor, zorder=3,
    )
    Xs, Ys = np.meshgrid(floor_sl['xs'], floor_sl['ys'])
    z_f = np.where(floor_sl['valid_wall'] & (~floor_sl['cut_mask']), -floor_sl['z_wall'], np.nan)
    if np.any(np.isfinite(z_f)):
        ax.contour(
            Xs, Ys, z_f, levels=[1.5, 3.0, 4.5, 6.0, 7.5],
            colors=['#8FD3E8' if dark else '#1B4965'], linewidths=0.45,
            alpha=0.40, transform=aff_floor, zorder=4,
        )
    for i, j in bonds:
        ax.plot(
            [lig_xyz[i, 0], lig_xyz[j, 0]], [lig_xyz[i, 1], lig_xyz[j, 1]],
            color='#CBD5E1' if dark else '#1E293B', lw=1.1, alpha=0.22,
            transform=aff_floor, zorder=4.5,
        )

    # Stratum 2: Suspended Ligand & Water Core (z = 0)
    if ef > 0.15:
        _draw_slab_frame(
            ax, xlim, ylim, H_lig, cos_a, sin_a, sin_b,
            edge_color=lig_frame_edge, bevel_color=None,
            fill_color='#94A3B8' if dark else '#CBD5E1', alpha=0.055 * ef,
            thickness=0.0, ls=(0, (4, 3)), lw=0.75, zorder=10, shadow=False,
        )

    z_scale = 0.22 * cos_b
    lig_uv = np.array([
        _iso_project(lig_xyz[i, 0], lig_xyz[i, 1], H_lig + lig_xyz[i, 2] * z_scale, cos_a, sin_a, sin_b)
        for i in range(len(lig_atoms))
    ])

    if len(lig_atoms) >= 3 and ef > 0.2:
        key_reg_idx = sorted(range(len(lig_atoms)), key=lambda i: lig_xyz[i, 0])
        reg_picks = [key_reg_idx[0], key_reg_idx[len(key_reg_idx) // 3],
                     key_reg_idx[2 * len(key_reg_idx) // 3], key_reg_idx[-1]]
        for i in dict.fromkeys(reg_picks):
            u0, vf = _iso_project(lig_xyz[i, 0], lig_xyz[i, 1], H_floor, cos_a, sin_a, sin_b)
            _, vr = _iso_project(lig_xyz[i, 0], lig_xyz[i, 1], H_roof, cos_a, sin_a, sin_b)
            ax.plot([u0, u0], [vf, vr], color=sub_ink, lw=0.45, ls=':', alpha=0.22 * ef, zorder=6)

    floor_label_entries = []
    roof_label_entries = []
    dist_pills = []

    for key, info in res_summary.items():
        col = type_colour(c_theme, info['best_type'])
        is_hb = info['best_type'] in ('hydrogen_bonds', 'water_bridges')
        is_hyd = info['best_type'] in _HYDROPHOBIC_SET
        lp, pp = info['l_pt'], info['p_pt']
        lu_l, lv_l = _iso_project(lp[0], lp[1], H_lig + lp[2] * z_scale, cos_a, sin_a, sin_b)

        if info['stratum'] == 'floor':
            pu_f, pv_f = _iso_project(pp[0], pp[1], H_floor, cos_a, sin_a, sin_b)
            ax.plot([lu_l, pu_f], [lv_l, pv_f],
                    color=col, lw=1.45 if is_hb else (0.95 if is_hyd else 1.25),
                    ls='-' if is_hb else ('--' if not is_hyd else ':'),
                    alpha=0.92 if not is_hyd else 0.65, zorder=9)
            ax.scatter([pu_f], [pv_f], s=32 if is_hb else 22, color=col,
                       edgecolors=bond_casing, linewidths=0.8, zorder=9.5)
            if is_hb and ef > 0.35:
                mx, my = 0.52 * lu_l + 0.48 * pu_f, 0.52 * lv_l + 0.48 * pv_f
                dist_pills.append([mx, my, f"{info['best_dist']:.1f} Å", col, 18])
            floor_label_entries.append({
                'u': pu_f, 'v': pv_f, 'label': info['label'],
                'color': col, 'dE': info['dE'], 'stratum': 'floor',
                'is_hb': is_hb, 'res': info['res'],
            })
        else:
            pu_r, pv_r = _iso_project(pp[0], pp[1], H_roof, cos_a, sin_a, sin_b)
            ax.plot([lu_l, pu_r], [lv_l, pv_r],
                    color=col, lw=1.45 if is_hb else (0.95 if is_hyd else 1.25),
                    ls='-' if is_hb else ('--' if not is_hyd else ':'),
                    alpha=0.92 if not is_hyd else 0.65, zorder=19)
            ax.scatter([pu_r], [pv_r], s=32 if is_hb else 22, color=col,
                       edgecolors=bond_casing, linewidths=0.8, zorder=23)
            if is_hb and ef > 0.35:
                mx, my = 0.50 * lu_l + 0.50 * pu_r, 0.50 * lv_l + 0.50 * pv_r
                dist_pills.append([mx, my, f"{info['best_dist']:.1f} Å", col, 25])
            roof_label_entries.append({
                'u': pu_r, 'v': pv_r, 'label': info['label'],
                'color': col, 'dE': info['dE'], 'stratum': 'roof',
                'is_hb': is_hb, 'res': info['res'],
            })

    # Collision push-apart for H-bond distance pills
    for _ in range(25):
        moved = False
        for i in range(len(dist_pills)):
            for j in range(i + 1, len(dist_pills)):
                dx = dist_pills[j][0] - dist_pills[i][0]
                dy = dist_pills[j][1] - dist_pills[i][1]
                if abs(dx) < 2.2 and abs(dy) < 1.35:
                    push_x = (2.2 - abs(dx)) * 0.35 * (1.0 if dx >= 0 else -1.0)
                    push_y = (1.35 - abs(dy)) * 0.45 * (1.0 if dy >= 0 else -1.0)
                    dist_pills[i][0] -= push_x
                    dist_pills[j][0] += push_x
                    dist_pills[i][1] -= push_y
                    dist_pills[j][1] += push_y
                    moved = True
        if not moved:
            break
    for px_p, py_p, txt_p, col_p, zo_p in dist_pills:
        ax.text(px_p, py_p, txt_p, fontsize=5.8, fontweight='bold',
                color=col_p, ha='center', va='center', zorder=zo_p,
                bbox=dict(boxstyle='round,pad=0.14', facecolor=bg, edgecolor=col_p, lw=0.55, alpha=0.95))

    # Ligand sticks & CPK spheres
    for i, j in bonds:
        ax.plot([lig_uv[i, 0], lig_uv[j, 0]], [lig_uv[i, 1], lig_uv[j, 1]],
                color=bond_casing, lw=3.8, solid_capstyle='round', zorder=14)
        ax.plot([lig_uv[i, 0], lig_uv[j, 0]], [lig_uv[i, 1], lig_uv[j, 1]],
                color=bond_col, lw=2.0, solid_capstyle='round', zorder=15)

    cpk = {'N': '#2563EB', 'O': '#DC2626', 'S': '#D97706', 'F': '#059669',
           'CL': '#059669', 'BR': '#991B1B', 'P': '#EA580C', 'C': bond_col}
    for i, a in enumerate(lig_atoms):
        el = _element(a)
        de_i = atom_dE.get(a.get_name().strip(), 0.0)
        if abs(de_i) >= 0.45:
            halo_c = '#00A087' if de_i < 0 else '#E64B35'
            ax.scatter([lig_uv[i, 0]], [lig_uv[i, 1]], s=110 + 90 * min(abs(de_i), 1.5),
                       color=halo_c, alpha=0.22, edgecolors='none', zorder=13.5)
        if el != 'C':
            ax.scatter([lig_uv[i, 0]], [lig_uv[i, 1]], s=54, color=cpk.get(el, '#64748B'),
                       edgecolors=bond_casing, linewidths=0.9, zorder=16)
            ax.text(lig_uv[i, 0], lig_uv[i, 1], el, fontsize=4.8, fontweight='bold',
                    color='#FFFFFF', ha='center', va='center', zorder=17)

    for wpt in D['water_nodes'].values():
        wu, wv = _iso_project(wpt[0], wpt[1], H_lig + wpt[2] * z_scale, cos_a, sin_a, sin_b)
        ax.scatter([wu], [wv], s=68, color='#0EA5E9', edgecolors=bond_casing, lw=1.0, zorder=16.5)
        ax.text(wu, wv, 'W', fontsize=5.2, fontweight='bold', color='#FFFFFF',
                ha='center', va='center', zorder=17.5)

    # Stratum 3: Overhead Pocket Roof Canopy (z > 0)
    _draw_slab_frame(
        ax, xlim, ylim, H_roof, cos_a, sin_a, sin_b,
        edge_color=roof_edge, bevel_color=None,
        fill_color=None, alpha=0.0,
        thickness=0.0, ls=(0, (5, 3)), lw=0.85, zorder=20, shadow=False,
    )
    aff_roof = _slab_affine(cos_a, sin_a, sin_b, H_roof) + ax.transData
    ax.imshow(
        roof_sl['rgba'], origin='lower',
        extent=[xlim[0], xlim[1], ylim[0], ylim[1]],
        interpolation='bilinear', transform=aff_roof, zorder=21,
    )
    z_r_map = np.where(roof_sl['valid_wall'] & (~roof_sl['cut_mask']), -roof_sl['z_wall'], np.nan)
    if np.any(np.isfinite(z_r_map)):
        ax.contour(
            Xs, Ys, z_r_map, levels=[1.5, 3.0, 4.5, 6.0],
            colors=['#C4B5FD' if dark else '#3B2F70'], linewidths=0.45,
            alpha=0.45, transform=aff_roof, zorder=22,
        )
    for i, j in bonds:
        ax.plot(
            [lig_xyz[i, 0], lig_xyz[j, 0]], [lig_xyz[i, 1], lig_xyz[j, 1]],
            color='#E2E8F0' if dark else '#1E1B4B', lw=1.0, ls='--', alpha=0.30,
            transform=aff_roof, zorder=22.5,
        )

    # Margin callouts (zero overlap)
    u_left = u_min - 0.10 * u_span
    u_right = u_max + 0.11 * u_span
    if ef >= 0.45:
        placed_floor = _place_side_labels(
            floor_label_entries,
            v_min=float(corners[:, 1].min()) + H_floor - 0.8,
            v_max=float(corners[:, 1].max()) + H_floor + 0.8,
            u_left=u_left, u_right=u_right, min_gap=1.75,
        )
        placed_roof = _place_side_labels(
            roof_label_entries,
            v_min=float(corners[:, 1].min()) + H_roof - 0.8,
            v_max=float(corners[:, 1].max()) + H_roof + 0.8,
            u_left=u_left, u_right=u_right, min_gap=1.75,
        )
        badge_alpha = min(1.0, (ef - 0.45) / 0.35)
        badge_bg = '#1A202C' if dark else '#FFFFFF'
        for grp, is_roof in ((placed_floor, False), (placed_roof, True)):
            for item in grp:
                ha = 'right' if item['side'] == 'left' else 'left'
                elbow_u = item['lu'] + (0.65 if item['side'] == 'left' else -0.65)
                ax.plot([item['u'], elbow_u, item['lu']], [item['v'], item['lv'], item['lv']],
                        color=item['color'], lw=0.75, alpha=0.80 * badge_alpha, zorder=24)
                ax.text(
                    item['lu'], item['lv'], f" {item['label']} ",
                    fontsize=6.8, fontweight='bold' if item['is_hb'] else 'normal',
                    color=ink, ha=ha, va='center', alpha=badge_alpha, zorder=26,
                    bbox=dict(
                        boxstyle='round,pad=0.20', facecolor=badge_bg,
                        edgecolor=item['color'], linewidth=0.95 if item['is_hb'] else 0.75,
                        linestyle='--' if is_roof else '-', alpha=badge_alpha,
                    ),
                )

    spine_u = u_left - 0.44 * u_span
    v_center_offset = 0.5 * (float(corners[:, 1].min()) + float(corners[:, 1].max()))
    if ef >= 0.35:
        for label_top, label_sub, H_val, col_tag in [
            ('ROOF CANOPY', 'z > 0 (lifted)', H_roof, roof_edge),
            ('LIGAND CORE', 'z = 0 (3D pose)', H_lig, ink),
            ('POCKET FLOOR', 'z < 0 (basin)', H_floor, floor_edge),
        ]:
            yc = H_val + v_center_offset
            ax.text(spine_u, yc + 0.65, label_top, fontsize=7.0, fontweight='bold',
                    color=col_tag, ha='left', va='center', zorder=28)
            ax.text(spine_u, yc - 0.70, label_sub, fontsize=5.8,
                    color=sub_ink, ha='left', va='center', zorder=28)
        ax.annotate(
            '', xy=(spine_u - 0.85, H_roof + v_center_offset + 1.5),
            xytext=(spine_u - 0.85, H_floor + v_center_offset - 1.5),
            arrowprops=dict(arrowstyle='<->', color=sub_ink, lw=0.85, alpha=0.65),
            zorder=27,
        )
        ax.text(spine_u - 1.55, H_lig + v_center_offset, 'z (exploded)', fontsize=6.0,
                color=sub_ink, rotation=90, ha='center', va='center')

    if enc_roof < 88.0:
        sky_u, sky_v = _iso_project(xlim[1] - 1.4, ylim[1] - 0.9, H_roof, cos_a, sin_a, sin_b)
        ax.text(sky_u, sky_v + 0.55, 'open solvent sky', fontsize=5.8, style='italic',
                color=sub_ink, ha='right', va='bottom', zorder=26)

    ax.set_xlim(spine_u - 2.2, u_right + 0.28 * u_span)
    ax.set_ylim(float(corners[:, 1].min()) + H_floor - 1.6,
                float(corners[:, 1].max()) + H_roof_max + 1.7)
    ax.text(0.0, 1.02, 'a', transform=ax.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    exp_tag = f" ({int(round(ef * 100))}% exploded)" if ef < 0.99 else " (zero mirror flip · vertical plumb-line registration)"
    ax.text(0.032, 1.02, f"3-layer exploded pocket stratigraphy{exp_tag}",
            transform=ax.transAxes, fontsize=8.2, fontweight='bold', color=ink, va='bottom')

    # Panel b: Floor vs. Roof Biophysical Asymmetry
    roof_res = [r for r in res_summary.values() if r['stratum'] == 'roof']
    floor_res = [r for r in res_summary.values() if r['stratum'] == 'floor']
    n_c_roof = sum(r['n_contacts'] for r in roof_res)
    n_c_floor = sum(r['n_contacts'] for r in floor_res)
    n_hb_roof = sum(sum(1 for c in res_contacts[r['key']] if c['type'] in ('hydrogen_bonds', 'water_bridges')) for r in roof_res)
    n_hb_floor = sum(sum(1 for c in res_contacts[r['key']] if c['type'] in ('hydrogen_bonds', 'water_bridges')) for r in floor_res)
    de_roof = sum(min(0.0, r['dE']) for r in roof_res)
    de_floor = sum(min(0.0, r['dE']) for r in floor_res)

    metrics = [
        ('Enclosure (%)', enc_floor, enc_roof, '{:.0f}%'),
        ('Stab. ΔE', abs(de_floor), abs(de_roof), '−{:.1f}'),
        ('Contacts', float(n_c_floor), float(n_c_roof), '{:.0f}'),
        ('Polar / H-bond', float(n_hb_floor), float(n_hb_roof), '{:.0f}'),
    ]
    ys_m = np.arange(len(metrics))
    for idx_m, (m_lbl, v_fl, v_rf, fmt) in enumerate(metrics):
        denom = max(v_fl, v_rf, 1.0)
        nf, nr = v_fl / denom, v_rf / denom
        ax_bal.barh(idx_m, -nf, height=0.52, color=floor_edge, alpha=0.88, edgecolor='none')
        ax_bal.barh(idx_m, nr, height=0.52, color=roof_edge, alpha=0.88, edgecolor='none')
        ax_bal.text(-nf - 0.06, idx_m, fmt.format(v_fl), ha='right', va='center', fontsize=6.5, fontweight='bold', color=floor_edge)
        ax_bal.text(nr + 0.06, idx_m, fmt.format(v_rf), ha='left', va='center', fontsize=6.5, fontweight='bold', color=roof_edge)
    ax_bal.axvline(0.0, color=ink, lw=0.8, alpha=0.7)
    ax_bal.set_yticks(ys_m)
    ax_bal.set_yticklabels([m[0] for m in metrics], fontsize=7.0, color=ink)
    ax_bal.set_xlim(-1.48, 1.48)
    ax_bal.set_xticks([-0.75, 0.75])
    ax_bal.set_xticklabels(['← Floor (z < 0)', 'Roof (z > 0) →'], fontsize=6.8, fontweight='bold', color=sub_ink)
    ax_bal.tick_params(axis='x', length=0)
    for sp in ('top', 'right', 'bottom'):
        ax_bal.spines[sp].set_visible(False)
    ax_bal.spines['left'].set_color(grid_col)
    ax_bal.text(-0.22, 1.07, 'b', transform=ax_bal.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax_bal.text(-0.12, 1.07, 'Floor vs. roof asymmetry', transform=ax_bal.transAxes,
                fontsize=8.2, fontweight='bold', color=ink, va='bottom')

    # Panel c: Signed Z-Elevation Contact Ladder
    ordered = sorted(res_summary.values(), key=lambda r: r['mean_z'], reverse=True)
    if len(ordered) > 16:
        ordered = sorted(ordered, key=lambda r: (abs(r['dE']), r['n_contacts']), reverse=True)[:16]
        ordered.sort(key=lambda r: r['mean_z'], reverse=True)

    y_pos = np.arange(len(ordered))
    zs_val = [r['mean_z'] for r in ordered]
    z_lim = max(5.5, max((abs(z) for z in zs_val), default=4.5) + 1.4)
    ax_z.axvspan(0, z_lim, color=roof_edge, alpha=0.055)
    ax_z.axvspan(-z_lim, 0, color=floor_edge, alpha=0.055)
    ax_z.axvline(0.0, color=ink, lw=0.85, ls='--', alpha=0.65)
    for yi, r in enumerate(ordered):
        zv = r['mean_z']
        col = type_colour(c_theme, r['best_type'])
        ax_z.plot([0.0, zv], [yi, yi], color=roof_edge if zv >= 0 else floor_edge, lw=1.25, alpha=0.72, zorder=2)
        ax_z.scatter([zv], [yi], s=28 + 26 * min(abs(r['dE']), 2.0), color=col,
                     edgecolors=bg, linewidths=0.7, zorder=4)
    ax_z.set_yticks(y_pos)
    ax_z.set_yticklabels([r['label'] for r in ordered], fontsize=6.6, color=ink)
    ax_z.invert_yaxis()
    ax_z.set_xlim(-z_lim, z_lim)
    ax_z.set_xlabel('Signed elevation z from ligand plane (Å)', fontsize=7.0, color=ink)
    ax_z.tick_params(axis='x', labelsize=6.5, colors=sub_ink)
    ax_z.tick_params(axis='y', length=2, colors=sub_ink)
    ax_z.grid(axis='x', color=grid_col, lw=0.5)
    ax_z.set_axisbelow(True)
    for sp in ('top', 'right'):
        ax_z.spines[sp].set_visible(False)
    ax_z.spines['left'].set_color(grid_col)
    ax_z.spines['bottom'].set_color(grid_col)
    ax_z.text(-0.22, 1.04, 'c', transform=ax_z.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax_z.text(-0.12, 1.04, 'Z-elevation contact ladder', transform=ax_z.transAxes,
              fontsize=8.2, fontweight='bold', color=ink, va='bottom')

    mapper = D['mapper']
    stem = os.path.splitext(os.path.basename(str(mapper.structure_file)))[0].upper()
    lig_rn = mapper.ligand_residue.resname.strip()
    tot_de = energy['totals']['total']
    title_str = title or f"Pocket stratigraphy: {stem} · {lig_rn}"
    sub_str = (
        f"{len(contacts)} contacts ({len(floor_res)} floor · {len(roof_res)} roof residues)  ·  "
        f"3D enclosure {0.5*(enc_floor+enc_roof):.0f}%  ·  "
        f"AtomicDockExplain ΔE = {tot_de:+.2f} kcal/mol  ·  markers sized by |ΔE|"
    )
    fig.text(0.02, 0.960, title_str, fontsize=12.5, fontweight='bold', color=ink, va='top')
    fig.text(0.02, 0.927, sub_str, fontsize=7.8, color=sub_ink, va='top')

    present_types = sorted(set(c['type'] for c in contacts), key=lambda t: _PRIORITY.get(t, 99))
    handles = [
        Patch(facecolor=floor_edge, alpha=0.85, label='Floor basin (z < 0)'),
        Patch(facecolor=roof_edge, alpha=0.80, label='Roof canopy (z > 0, dashed badge)'),
    ]
    for t in present_types:
        lbl = INTERACTION_STYLE.get(t, (t.replace('_', ' ').title(), '#64748B', '-'))[0]
        col = type_colour(c_theme, t)
        ls = '-' if t in ('hydrogen_bonds', 'water_bridges') else (':' if t in _HYDROPHOBIC_SET else '--')
        handles.append(Line2D([0], [0], color=col, lw=1.4, ls=ls, label=lbl))
    fig.legend(
        handles=handles, loc='lower center', bbox_to_anchor=(0.48, 0.008),
        ncol=min(len(handles), 6), frameon=False, fontsize=6.6,
        labelcolor=ink, handlelength=1.8, columnspacing=1.2,
    )
    return fig, title_str, sub_str


def draw_pocket_strata(mapper, output_file='pocket_strata.png', dpi=300,
                       title=None, theme=None, show_hydrophobic=True,
                       interactive=True):
    """
    Draw PandaMap's **3-Layer Exploded Pocket Stratigraphy** (``--diagrams strata``):
    vertical isometric cutaway of Roof Canopy (z > 0), Suspended Ligand Core (z = 0),
    and Extruded Floor Basin (z < 0) with Floor/Roof ΔE asymmetry and Z-contact ladder.
    """
    apply_nature_typography()
    dark = _is_dark_theme(theme)
    D = _prepare_pocket_data(mapper, show_hydrophobic=show_hydrophobic)
    lig_xyz = D['lig_xyz']
    contacts = D['contacts']
    all_pts = [lig_xyz] + ([np.array([r['p_pt'] for r in contacts])] if contacts else [])
    cat_pts = np.vstack(all_pts)
    xlim = (float(min(lig_xyz[:, 0].min() - 4.6, cat_pts[:, 0].min() - 1.8)),
            float(max(lig_xyz[:, 0].max() + 4.6, cat_pts[:, 0].max() + 1.8)))
    ylim = (float(min(lig_xyz[:, 1].min() - 4.2, cat_pts[:, 1].min() - 1.8)),
            float(max(lig_xyz[:, 1].max() + 4.2, cat_pts[:, 1].max() + 1.8)))

    floor_sl = _render_bathymetric_slice(
        D['prot_xyz'], D['prot_radii'], D['prot_res_idx'], D['res_meta'], lig_xyz,
        xlim=xlim, ylim=ylim, width=640, z_sign=1.0, dark=dark,
    )
    roof_sl = _render_roof_canopy(
        D['prot_xyz'], D['prot_radii'], D['prot_res_idx'], D['res_meta'], lig_xyz,
        xlim=xlim, ylim=ylim, width=640, dark=dark,
    )

    out_dir = os.path.dirname(os.path.abspath(output_file))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    wants_html_only = output_file.lower().endswith('.html')
    fig, title_str, sub_str = _render_strata_figure(
        D, xlim, ylim, floor_sl, roof_sl, title=title, theme=theme, explode_frac=1.0,
    )
    if not wants_html_only:
        fig.savefig(output_file, dpi=dpi, facecolor=fig.get_facecolor())
        logger.info("3-layer pocket stratigraphy saved to: %s", output_file)
    plt.close(fig)

    if interactive or wants_html_only:
        html_path = output_file if wants_html_only else os.path.splitext(output_file)[0] + '.html'
        _write_strata_html(
            html_path, title_str, sub_str,
            _rgba_to_b64_png(floor_sl['rgba']),
            _rgba_to_b64_png(roof_sl['rgba']),
            D, xlim, ylim, dark=dark,
        )
        logger.info("Interactive pocket stratigraphy HTML saved to: %s", html_path)
    return output_file


def render_strata_movie(mapper, output_file='pocket_strata_explode.gif', dpi=135,
                        title=None, theme=None, show_hydrophobic=True,
                        n_explode_frames=14, hold_frames=10, fps=12):
    """Render a smooth looping animated GIF exploding and closing the 3-Layer Pocket Stratigraphy."""
    from PIL import Image

    apply_nature_typography()
    dark = _is_dark_theme(theme)
    D = _prepare_pocket_data(mapper, show_hydrophobic=show_hydrophobic)
    lig_xyz = D['lig_xyz']
    contacts = D['contacts']
    all_pts = [lig_xyz] + ([np.array([r['p_pt'] for r in contacts])] if contacts else [])
    cat_pts = np.vstack(all_pts)
    xlim = (float(min(lig_xyz[:, 0].min() - 4.6, cat_pts[:, 0].min() - 1.8)),
            float(max(lig_xyz[:, 0].max() + 4.6, cat_pts[:, 0].max() + 1.8)))
    ylim = (float(min(lig_xyz[:, 1].min() - 4.2, cat_pts[:, 1].min() - 1.8)),
            float(max(lig_xyz[:, 1].max() + 4.2, cat_pts[:, 1].max() + 1.8)))

    floor_sl = _render_bathymetric_slice(
        D['prot_xyz'], D['prot_radii'], D['prot_res_idx'], D['res_meta'], lig_xyz,
        xlim=xlim, ylim=ylim, width=560, z_sign=1.0, dark=dark,
    )
    roof_sl = _render_roof_canopy(
        D['prot_xyz'], D['prot_radii'], D['prot_res_idx'], D['res_meta'], lig_xyz,
        xlim=xlim, ylim=ylim, width=560, dark=dark,
    )

    # Smooth cubic ease-in-out sequence: assembled hold -> explode -> full hold -> collapse
    ramp = [0.5 - 0.5 * math.cos(math.pi * i / float(n_explode_frames - 1))
            for i in range(n_explode_frames)]
    unique_fracs = [0.0] + ramp[1:-1] + [1.0]
    rendered = []
    for ef in unique_fracs:
        fig, _, _ = _render_strata_figure(
            D, xlim, ylim, floor_sl, roof_sl, title=title, theme=theme, explode_frac=ef,
        )
        buf = io.BytesIO()
        fig.savefig(buf, format='png', dpi=dpi, facecolor=fig.get_facecolor())
        plt.close(fig)
        buf.seek(0)
        im = Image.open(buf).convert('RGB')
        # Keep GitHub-friendly dimensions (~1080px wide)
        if im.width > 1080:
            nh = int(round(im.height * (1080.0 / im.width)))
            im = im.resize((1080, nh), Image.Resampling.LANCZOS)
        rendered.append(im)

    seq = (
        [rendered[0]] * max(4, hold_frames // 2)
        + rendered[1:-1]
        + [rendered[-1]] * hold_frames
        + list(reversed(rendered[1:-1]))
    )
    out_dir = os.path.dirname(os.path.abspath(output_file))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    dur_ms = max(40, int(round(1000.0 / max(1, fps))))
    seq[0].save(
        output_file, save_all=True, append_images=seq[1:],
        duration=dur_ms, loop=0, optimize=True,
    )
    logger.info("Pocket stratigraphy explode movie saved to: %s", output_file)
    return output_file


# =============================================================================
# 2. OPTION 2: AZIMUTHAL "PEEL-BACK" POCKET DOME (--diagrams peel)
# =============================================================================

def _sample_peel_grid(arr, sx, sy, R_in, H_sl):
    fx = np.clip((sx + R_in) / (2.0 * R_in) * (H_sl - 1), 0.0, H_sl - 1.001)
    fy = np.clip((sy + R_in) / (2.0 * R_in) * (H_sl - 1), 0.0, H_sl - 1.001)
    ix, iy = fx.astype(np.int32), fy.astype(np.int32)
    wx, wy = (fx - ix), (fy - iy)
    if arr.ndim == 3:
        wx, wy = wx[..., None], wy[..., None]
    return ((1 - wx) * (1 - wy) * arr[iy, ix]
            + wx * (1 - wy) * arr[iy, ix + 1]
            + (1 - wx) * wy * arr[iy + 1, ix]
            + wx * wy * arr[iy + 1, ix + 1])


def _render_peel_figure(D, floor_sl, roof_sl, R_in, R_gap, R_out, placed_angles,
                        title=None, theme=None, peel_frac=1.0, show_status=False):
    """Render the Azimuthal Peel-Back Pocket Dome at peel_frac in [0.0, 1.0]."""
    dark = _is_dark_theme(theme)
    c_theme = colours(theme)
    lig_xyz = D['lig_xyz']
    prot_xyz = D['prot_xyz']
    res_summary = D['res_summary']
    contacts = D['contacts']
    bonds = D['bonds']
    lig_atoms = D['lig_atoms']
    energy = D['energy']

    bg = c_theme.get('paper', '#0E1218' if dark else '#FFFFFF')
    ink = c_theme.get('ink', '#E8EEF5' if dark else '#1A202C')
    sub_ink = '#9AA6B8' if dark else '#526071'
    grid_col = '#242C38' if dark else '#E6EBF0'
    floor_col = '#3A7CA5' if dark else '#2A637C'
    roof_col = '#8B7EC8' if dark else '#5E5099'
    bond_col = '#F1F5F9' if dark else '#1E2430'
    bond_casing = bg

    pf = float(np.clip(peel_frac, 0.0, 1.0))
    R_cur_gap = R_in + (R_gap - R_in) * min(1.0, pf * 1.8)
    R_cur_out = R_cur_gap + (R_out - R_gap) * pf

    N = 640 if show_status else 720
    grid_1d = np.linspace(-R_out, R_out, N, dtype=np.float32)
    GX, GY = np.meshgrid(grid_1d, grid_1d)
    GR = np.sqrt(GX * GX + GY * GY)
    GTH = np.arctan2(GY, GX)
    canvas = np.zeros((N, N, 4), dtype=np.float32)
    H_sl = floor_sl['rgba'].shape[0]
    roof_cmap = _ROOF_DARK if dark else _ROOF_LIGHT
    sky_rgb = np.array([0.11, 0.13, 0.17] if dark else [0.975, 0.980, 0.990], dtype=np.float32)
    cut_rgb = np.array([0.21, 0.20, 0.28] if dark else [0.90, 0.89, 0.93], dtype=np.float32)

    m_in = GR <= R_in
    if np.any(m_in):
        canvas[m_in] = _sample_peel_grid(floor_sl['rgba'], GX[m_in], GY[m_in], R_in, H_sl)
        canvas[m_in, 3] = 1.0

        # When dome is partially or fully closed, draw the un-peeled violet roof dome over the center
        if pf < 0.995:
            r_unpeeled = R_in * (1.0 - pf)
            m_lid = m_in & (GR <= max(0.01, r_unpeeled))
            if np.any(m_lid):
                sx_l, sy_l = GX[m_lid], GY[m_lid]
                cut_l = _sample_peel_grid(roof_sl['cut_mask'].astype(np.float32), sx_l, sy_l, R_in, H_sl) > 0.5
                wall_l = _sample_peel_grid(roof_sl['valid_wall'].astype(np.float32), sx_l, sy_l, R_in, H_sl) > 0.5
                z_l = _sample_peel_grid(roof_sl['z_wall'], sx_l, sy_l, R_in, H_sl)
                rgba_l = _sample_peel_grid(roof_sl['rgba'], sx_l, sy_l, R_in, H_sl)
                depth_l = np.clip(-z_l / 9.0, 0.0, 1.0)
                rf_rgb = roof_cmap(depth_l)[..., :3]
                lum_l = np.clip(0.299 * rgba_l[..., 0] + 0.587 * rgba_l[..., 1] + 0.114 * rgba_l[..., 2], 0.08, 1.0)
                sh_l = np.clip(lum_l / (0.30 if dark else 0.72), 0.62, 1.18)[..., None]
                lid_rgb = np.where(cut_l[..., None], cut_rgb, np.clip(rf_rgb * sh_l, 0.0, 1.0))
                has_lid = wall_l | cut_l
                alpha_lid = 0.58 * (1.0 - pf) * has_lid.astype(np.float32)[..., None]
                canvas[m_lid, :3] = canvas[m_lid, :3] * (1.0 - alpha_lid) + lid_rgb * alpha_lid

    m_collar = (GR >= R_cur_gap) & (GR <= R_cur_out) & (pf > 0.02)
    if np.any(m_collar):
        frac = (GR[m_collar] - R_cur_gap) / max(1e-4, R_cur_out - R_cur_gap)
        r_src = R_in * (1.0 - frac * pf)
        sx = r_src * np.cos(GTH[m_collar])
        sy = r_src * np.sin(GTH[m_collar])

        cut_s = _sample_peel_grid(roof_sl['cut_mask'].astype(np.float32), sx, sy, R_in, H_sl) > 0.5
        wall_s = _sample_peel_grid(roof_sl['valid_wall'].astype(np.float32), sx, sy, R_in, H_sl) > 0.5
        z_s = _sample_peel_grid(roof_sl['z_wall'], sx, sy, R_in, H_sl)
        rgba_s = _sample_peel_grid(roof_sl['rgba'], sx, sy, R_in, H_sl)

        depth = np.clip(-z_s / 9.0, 0.0, 1.0)
        roof_rgb = roof_cmap(depth)[..., :3]
        lum = np.clip(0.299 * rgba_s[..., 0] + 0.587 * rgba_s[..., 1] + 0.114 * rgba_s[..., 2], 0.08, 1.0)
        shade = np.clip(lum / (0.30 if dark else 0.72), 0.62, 1.18)[..., None]

        col_out = np.zeros((np.sum(m_collar), 4), dtype=np.float32)
        col_out[:, :3] = sky_rgb
        col_out[:, 3] = 1.0
        cav_only = wall_s & (~cut_s)
        col_out[cav_only, :3] = np.clip(roof_rgb[cav_only] * shade[cav_only], 0.0, 1.0)
        col_out[cut_s, :3] = cut_rgb
        canvas[m_collar] = col_out

    fig = plt.figure(figsize=(11.2, 7.3), facecolor=bg)
    gs = fig.add_gridspec(
        2, 2,
        width_ratios=[1.85, 1.0],
        height_ratios=[1.15, 1.15],
        left=0.025, right=0.975, top=0.855, bottom=0.10,
        wspace=0.12, hspace=0.30,
    )
    ax = fig.add_subplot(gs[:, 0])
    ax_rose = fig.add_subplot(gs[0, 1], projection='polar')
    ax_de = fig.add_subplot(gs[1, 1])
    for a in (ax, ax_rose, ax_de):
        a.set_facecolor(bg)

    ax.set_aspect('equal', adjustable='box')
    ax.axis('off')
    ax.imshow(canvas, origin='lower', extent=[-R_out, R_out, -R_out, R_out],
              interpolation='bilinear', zorder=2)

    fx_g, fy_g = np.meshgrid(floor_sl['xs'], floor_sl['ys'])
    fr_g = np.sqrt(fx_g ** 2 + fy_g ** 2)
    z_fl = np.where((fr_g <= R_in - 0.15) & floor_sl['valid_wall'] & (~floor_sl['cut_mask']),
                    -floor_sl['z_wall'], np.nan)
    if np.any(np.isfinite(z_fl)):
        ax.contour(fx_g, fy_g, z_fl, levels=[1.5, 3.0, 4.5, 6.0, 7.5],
                   colors=['#8FD3E8' if dark else '#1B4965'], linewidths=0.45, alpha=0.42, zorder=3)

    ax.add_patch(Circle((0, 0), R_in, facecolor='none', edgecolor=floor_col, lw=1.5, zorder=6))
    if pf > 0.02:
        ax.add_patch(Circle((0, 0), R_cur_gap, facecolor='none', edgecolor=roof_col, lw=1.0, ls='--', zorder=6))
        ax.add_patch(Circle((0, 0), R_cur_out, facecolor='none', edgecolor=roof_col, lw=1.25, zorder=6))
        for deg in range(0, 360, 45):
            rad = math.radians(deg)
            ax.plot([R_cur_gap * math.cos(rad), R_cur_out * math.cos(rad)],
                    [R_cur_gap * math.sin(rad), R_cur_out * math.sin(rad)],
                    color=roof_col, lw=0.4, ls=':', alpha=0.35, zorder=5)
    if pf < 0.995:
        ax.add_patch(Circle((0, 0), max(0.05, R_in * (1.0 - pf)), facecolor='none',
                            edgecolor=roof_col, lw=1.1, ls=':', alpha=0.75 * (1.0 - pf), zorder=6.5))

    for i, j in bonds:
        ax.plot([lig_xyz[i, 0], lig_xyz[j, 0]], [lig_xyz[i, 1], lig_xyz[j, 1]],
                color=bond_casing, lw=4.0, solid_capstyle='round', zorder=12)
        ax.plot([lig_xyz[i, 0], lig_xyz[j, 0]], [lig_xyz[i, 1], lig_xyz[j, 1]],
                color=bond_col, lw=2.1, solid_capstyle='round', zorder=13)
    cpk = {'N': '#2563EB', 'O': '#DC2626', 'S': '#D97706', 'F': '#059669',
           'CL': '#059669', 'BR': '#991B1B', 'P': '#EA580C', 'C': bond_col}
    for i, a in enumerate(lig_atoms):
        el = _element(a)
        if el != 'C':
            ax.scatter([lig_xyz[i, 0]], [lig_xyz[i, 1]], s=54, color=cpk.get(el, '#64748B'),
                       edgecolors=bond_casing, lw=0.9, zorder=14)
            ax.text(lig_xyz[i, 0], lig_xyz[i, 1], el, fontsize=4.8, fontweight='bold',
                    color='#FFFFFF', ha='center', va='center', zorder=15)
    for wpt in D['water_nodes'].values():
        ax.scatter([wpt[0]], [wpt[1]], s=62, color='#0EA5E9', edgecolors=bond_casing, lw=0.9, zorder=14.5)
        ax.text(wpt[0], wpt[1], 'W', fontsize=5.0, fontweight='bold', color='#FFFFFF',
                ha='center', va='center', zorder=15.5)

    anchor_by_key = {}
    for key, info in res_summary.items():
        col = type_colour(c_theme, info['best_type'])
        is_hb = info['best_type'] in ('hydrogen_bonds', 'water_bridges')
        is_hyd = info['best_type'] in _HYDROPHOBIC_SET
        lp, pp = info['l_pt'], info['p_pt']
        r_p = math.hypot(pp[0], pp[1])
        th = math.atan2(pp[1], pp[0]) if r_p > 1e-3 else math.atan2(lp[1], lp[0])
        r_closed = min(r_p, R_in - 0.45)

        if info['stratum'] == 'floor':
            ax_x, ax_y = r_closed * math.cos(th), r_closed * math.sin(th)
            ax.plot([lp[0], ax_x], [lp[1], ax_y],
                    color=col, lw=1.45 if is_hb else (0.95 if is_hyd else 1.25),
                    ls='-' if is_hb else (':' if is_hyd else '--'),
                    alpha=0.90 if not is_hyd else 0.65, zorder=10)
            ax.scatter([ax_x], [ax_y], s=32 if is_hb else 22, color=col,
                       edgecolors=bond_casing, lw=0.8, zorder=11)
        else:
            frac_in = min(r_p / R_in, 0.92)
            r_peeled_full = float(np.clip(R_gap + (R_out - R_gap) * (1.0 - frac_in),
                                          R_gap + 0.45, R_out - 0.45))
            r_cur = (1.0 - pf) * r_closed + pf * r_peeled_full
            ax_x, ax_y = r_cur * math.cos(th), r_cur * math.sin(th)
            # Subtle radial azimuth glide rail during animation
            if show_status and pf > 0.04:
                ax.plot([r_closed * math.cos(th), ax_x], [r_closed * math.sin(th), ax_y],
                        color=roof_col, lw=0.55, ls=':', alpha=0.45, zorder=9.5)
            ax.plot([lp[0], ax_x], [lp[1], ax_y],
                    color=col, lw=1.45 if is_hb else (0.95 if is_hyd else 1.25),
                    ls='-' if is_hb else (':' if is_hyd else '--'),
                    alpha=0.88 if not is_hyd else 0.60, zorder=10.5)
            ax.scatter([ax_x], [ax_y], s=34 if is_hb else 24, color=col,
                       edgecolors=bond_casing, lw=0.85, zorder=16)

        if is_hb:
            mx, my = 0.55 * lp[0] + 0.45 * ax_x, 0.55 * lp[1] + 0.45 * ax_y
            ax.text(mx, my, f"{info['best_dist']:.1f} Å", fontsize=5.5, fontweight='bold',
                    color=col, ha='center', va='center', zorder=18,
                    bbox=dict(boxstyle='round,pad=0.12', facecolor=bg, edgecolor=col, lw=0.5, alpha=0.92))
        anchor_by_key[key] = (ax_x, ax_y)

    R_lbl = R_out + 1.45
    badge_bg = '#1A202C' if dark else '#FFFFFF'
    for item in placed_angles:
        thp = item['theta_placed']
        ax_x, ax_y = anchor_by_key[item['key']]
        lx, ly = R_lbl * math.cos(thp), R_lbl * math.sin(thp)
        elbow_r = max(R_cur_out, R_in) + 0.65
        ax.plot([ax_x, elbow_r * math.cos(thp), lx],
                [ax_y, elbow_r * math.sin(thp), ly],
                color=item['color'], lw=0.72, alpha=0.78, zorder=17)
        ha = 'left' if math.cos(thp) >= 0 else 'right'
        tag = f" {item['label']} ↑ " if item['is_roof'] else f" {item['label']} "
        ax.text(lx, ly, tag, fontsize=6.6, fontweight='bold' if item['is_hb'] else 'normal',
                color=ink, ha=ha, va='center', zorder=20,
                bbox=dict(boxstyle='round,pad=0.18', facecolor=badge_bg,
                          edgecolor=item['color'], lw=0.9 if item['is_hb'] else 0.7,
                          ls='--' if item['is_roof'] else '-'))

    ax.text(0, R_in - 0.65, 'FLOOR BASIN (z < 0)', fontsize=5.8, fontweight='bold',
            color=floor_col, ha='center', va='top', zorder=19,
            bbox=dict(boxstyle='round,pad=0.15', facecolor=bg, edgecolor='none', alpha=0.80))
    if pf >= 0.45:
        ax.text(0, R_cur_out - 0.55, 'PEELED ROOF COLLAR (z > 0, same azimuth)', fontsize=5.8,
                fontweight='bold', color=roof_col, ha='center', va='top', zorder=19,
                alpha=min(1.0, (pf - 0.40) / 0.35),
                bbox=dict(boxstyle='round,pad=0.15', facecolor=bg, edgecolor='none', alpha=0.82))
    if show_status:
        state_lbl = ('Closed Dome' if pf < 0.05 else ('Roof Collar Open' if pf > 0.95 else 'Peeling Roof'))
        ax.text(0.99, 0.99, f"Peel: {int(round(pf * 100)):3d}% · {state_lbl}",
                transform=ax.transAxes, fontsize=7.0, fontweight='bold', color=roof_col,
                ha='right', va='top', zorder=25,
                bbox=dict(boxstyle='round,pad=0.28', facecolor=bg, edgecolor=roof_col, lw=0.85, alpha=0.94))

    pad_r = R_lbl + 4.3
    ax.set_xlim(-pad_r, pad_r)
    ax.set_ylim(-pad_r + 0.8, pad_r - 0.8)
    ax.text(0.0, 1.015, 'a', transform=ax.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax.text(0.036, 1.015, 'Azimuthal peel-back pocket dome (floor center + radially peeled roof collar)',
            transform=ax.transAxes, fontsize=8.0, fontweight='bold', color=ink, va='bottom')

    # Panel b: Polar wall enclosure rose
    n_bins = 12
    edges = np.linspace(-math.pi, math.pi, n_bins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])
    width_rad = (2.0 * math.pi / n_bins) * 0.86
    near = prot_xyz[np.linalg.norm(prot_xyz, axis=1) < 8.0] if len(prot_xyz) else np.zeros((0, 3))
    th_p = np.arctan2(near[:, 1], near[:, 0]) if len(near) else np.zeros((0,))
    fl_hist, _ = np.histogram(th_p[near[:, 2] < 0], bins=edges) if len(near) else (np.zeros(n_bins), edges)
    rf_hist, _ = np.histogram(th_p[near[:, 2] >= 0], bins=edges) if len(near) else (np.zeros(n_bins), edges)
    mx_h = max(1, int(max(fl_hist.max(), rf_hist.max())))

    ax_rose.bar(centers, fl_hist / mx_h, width=width_rad, color=floor_col, alpha=0.65, label='Floor wall')
    ax_rose.bar(centers, rf_hist / mx_h, width=width_rad * 0.55, color=roof_col, alpha=0.82, label='Roof canopy')
    ax_rose.set_ylim(0, 1.15)
    ax_rose.set_yticks([0.5, 1.0])
    ax_rose.set_yticklabels(['', ''])
    ax_rose.set_xticks(np.deg2rad([0, 90, 180, 270]))
    ax_rose.set_xticklabels(['Solvent', '+Y', 'Deep', '−Y'], fontsize=6.5, color=sub_ink)
    ax_rose.grid(color=grid_col, lw=0.5)
    ax_rose.spines['polar'].set_color(grid_col)
    ax_rose.legend(loc='upper right', bbox_to_anchor=(1.30, 1.12), frameon=False, fontsize=6.2, labelcolor=ink)
    ax_rose.text(-0.22, 1.12, 'b', transform=ax_rose.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax_rose.text(-0.11, 1.12, 'Azimuthal wall enclosure', transform=ax_rose.transAxes,
                 fontsize=8.0, fontweight='bold', color=ink, va='bottom')

    # Panel c: Top ΔE anchors colored by Floor vs. Roof
    top_r = sorted(res_summary.values(), key=lambda r: r['dE'])[:10]
    y_i = np.arange(len(top_r))
    vals = [r['dE'] for r in top_r]
    cols = [roof_col if r['stratum'] == 'roof' else floor_col for r in top_r]
    ax_de.barh(y_i, vals, height=0.62, color=cols, alpha=0.88)
    ax_de.axvline(0.0, color=ink, lw=0.75, alpha=0.7)
    ax_de.set_yticks(y_i)
    ax_de.set_yticklabels([f"{r['label']} {'↑' if r['stratum']=='roof' else '↓'}" for r in top_r],
                          fontsize=6.5, color=ink)
    ax_de.invert_yaxis()
    ax_de.set_xlabel('AtomicDockExplain ΔE (kcal/mol)', fontsize=7.0, color=ink)
    ax_de.tick_params(axis='x', labelsize=6.4, colors=sub_ink)
    ax_de.grid(axis='x', color=grid_col, lw=0.5)
    ax_de.set_axisbelow(True)
    for sp in ('top', 'right'):
        ax_de.spines[sp].set_visible(False)
    ax_de.spines['left'].set_color(grid_col)
    ax_de.spines['bottom'].set_color(grid_col)
    ax_de.text(-0.26, 1.06, 'c', transform=ax_de.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax_de.text(-0.15, 1.06, 'Floor (↓) vs. roof (↑) ΔE anchors', transform=ax_de.transAxes,
               fontsize=8.0, fontweight='bold', color=ink, va='bottom')

    stem = os.path.splitext(os.path.basename(str(D['mapper'].structure_file)))[0].upper()
    lig_rn = D['mapper'].ligand_residue.resname.strip()
    n_fl = sum(1 for r in res_summary.values() if r['stratum'] == 'floor')
    n_rf = sum(1 for r in res_summary.values() if r['stratum'] == 'roof')
    fig.text(0.025, 0.960, title or f"Azimuthal peel-back pocket dome: {stem} · {lig_rn}",
             fontsize=12.5, fontweight='bold', color=ink, va='top')
    fig.text(0.025, 0.927,
             f"{len(contacts)} contacts ({n_fl} floor · {n_rf} roof residues)  ·  "
             f"AtomicDockExplain ΔE = {energy['totals']['total']:+.2f} kcal/mol  ·  "
             f"compass bearing preserved across peel crease",
             fontsize=7.8, color=sub_ink, va='top')

    present_types = sorted(set(c['type'] for c in contacts), key=lambda t: _PRIORITY.get(t, 99))
    handles = [
        Patch(facecolor=floor_col, alpha=0.85, label='Floor basin (inner disk)'),
        Patch(facecolor=roof_col, alpha=0.82, label='Peeled roof collar (↑ dashed badge)'),
    ]
    for t in present_types:
        lbl = INTERACTION_STYLE.get(t, (t.replace('_', ' ').title(), '#64748B', '-'))[0]
        col = type_colour(c_theme, t)
        ls = '-' if t in ('hydrogen_bonds', 'water_bridges') else (':' if t in _HYDROPHOBIC_SET else '--')
        handles.append(Line2D([0], [0], color=col, lw=1.4, ls=ls, label=lbl))
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.48, 0.008),
               ncol=min(len(handles), 6), frameon=False, fontsize=6.5, labelcolor=ink,
               handlelength=1.8, columnspacing=1.15)
    return fig


def _prepare_peel_assets(mapper, theme=None, show_hydrophobic=True, width=600):
    dark = _is_dark_theme(theme)
    c_theme = colours(theme)
    D = _prepare_pocket_data(mapper, show_hydrophobic=show_hydrophobic)
    D['mapper'] = mapper
    lig_xyz = D['lig_xyz']
    r_lig = float(np.max(np.linalg.norm(lig_xyz[:, :2], axis=1))) if len(lig_xyz) else 5.0
    R_in = max(7.2, r_lig + 3.2)
    R_gap = R_in + 0.55
    R_out = R_gap + 4.0
    lim_in = (-R_in, R_in)
    floor_sl = _render_bathymetric_slice(
        D['prot_xyz'], D['prot_radii'], D['prot_res_idx'], D['res_meta'], lig_xyz,
        xlim=lim_in, ylim=lim_in, width=width, z_sign=1.0, dark=dark,
    )
    roof_sl = _render_bathymetric_slice(
        D['prot_xyz'], D['prot_radii'], D['prot_res_idx'], D['res_meta'], lig_xyz,
        xlim=lim_in, ylim=lim_in, width=width, z_sign=-1.0, dark=dark,
    )
    perimeter_items = []
    for key, info in D['res_summary'].items():
        lp, pp = info['l_pt'], info['p_pt']
        r_p = math.hypot(pp[0], pp[1])
        th = math.atan2(pp[1], pp[0]) if r_p > 1e-3 else math.atan2(lp[1], lp[0])
        perimeter_items.append({
            'key': key, 'theta': th,
            'label': info['label'], 'color': type_colour(c_theme, info['best_type']),
            'is_hb': info['best_type'] in ('hydrogen_bonds', 'water_bridges'),
            'is_roof': info['stratum'] == 'roof',
        })
    placed_angles = _relax_angles(perimeter_items, min_dtheta=0.25)
    return D, floor_sl, roof_sl, R_in, R_gap, R_out, placed_angles


def draw_pocket_peel(mapper, output_file='pocket_peel.png', dpi=300,
                     title=None, theme=None, show_hydrophobic=True):
    """
    Draw PandaMap's **Azimuthal "Peel-Back" Pocket Dome** (``--diagrams peel``):
    inner Pocket Floor disk + radially peeled concentric Roof Collar preserving
    exact compass bearing, Azimuthal Enclosure Compass Rose, and Floor vs. Roof ΔE.
    """
    apply_nature_typography()
    D, floor_sl, roof_sl, R_in, R_gap, R_out, placed_angles = _prepare_peel_assets(
        mapper, theme=theme, show_hydrophobic=show_hydrophobic, width=600,
    )
    fig = _render_peel_figure(
        D, floor_sl, roof_sl, R_in, R_gap, R_out, placed_angles,
        title=title, theme=theme, peel_frac=1.0, show_status=False,
    )
    out_dir = os.path.dirname(os.path.abspath(output_file))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    fig.savefig(output_file, dpi=dpi, facecolor=fig.get_facecolor())
    plt.close(fig)
    logger.info("Azimuthal peel-back pocket dome saved to: %s", output_file)
    return output_file


def render_peel_movie(mapper, output_file='pocket_peel_movie.gif', dpi=125,
                      title=None, theme=None, show_hydrophobic=True,
                      n_peel_frames=14, hold_frames=10, fps=12):
    """
    Render a smooth looping animated GIF radially peeling open and folding shut
    the Azimuthal Peel-Back Pocket Dome while every roof residue glides along
    its exact locked compass bearing.
    """
    from PIL import Image

    apply_nature_typography()
    D, floor_sl, roof_sl, R_in, R_gap, R_out, placed_angles = _prepare_peel_assets(
        mapper, theme=theme, show_hydrophobic=show_hydrophobic, width=520,
    )
    ramp = [0.5 - 0.5 * math.cos(math.pi * i / float(max(2, n_peel_frames) - 1))
            for i in range(max(2, n_peel_frames))]
    unique_fracs = [0.0] + ramp[1:-1] + [1.0]
    rendered = []
    for pf in unique_fracs:
        fig = _render_peel_figure(
            D, floor_sl, roof_sl, R_in, R_gap, R_out, placed_angles,
            title=title, theme=theme, peel_frac=pf, show_status=True,
        )
        buf = io.BytesIO()
        fig.savefig(buf, format='png', dpi=dpi, facecolor=fig.get_facecolor())
        plt.close(fig)
        buf.seek(0)
        im = Image.open(buf).convert('RGB')
        if im.width > 960:
            nh = int(round(im.height * (960.0 / im.width)))
            im = im.resize((960, nh), Image.Resampling.LANCZOS)
        rendered.append(im)

    seq = (
        [rendered[0]] * max(4, hold_frames // 2)
        + rendered[1:-1]
        + [rendered[-1]] * hold_frames
        + list(reversed(rendered[1:-1]))
    )
    out_dir = os.path.dirname(os.path.abspath(output_file))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    dur_ms = max(40, int(round(1000.0 / max(1, fps))))
    seq[0].save(
        output_file, save_all=True, append_images=seq[1:],
        duration=dur_ms, loop=0, optimize=True,
    )
    logger.info("Azimuthal peel-back pocket dome movie saved to: %s", output_file)
    return output_file


# =============================================================================
# 3. OPTION 3: TRANSLUCENT X-RAY GLASS LID + CT TOMOGRAPHY (--diagrams xray)
# =============================================================================

def _compute_ct_slices(prot_xyz, prot_radii, xlim, ylim, ct_zs, ct_w=190):
    """Compute exact pure-NumPy Connolly SES binary slices at each Z height."""
    ct_aspect = (ylim[1] - ylim[0]) / max(1e-6, xlim[1] - xlim[0])
    ct_h = max(76, int(round(ct_w * ct_aspect)))
    cxs = np.linspace(xlim[0], xlim[1], ct_w, dtype=np.float32)
    cys = np.linspace(ylim[0], ylim[1], ct_h, dtype=np.float32)
    cpx = float((xlim[1] - xlim[0]) / (ct_w - 1))

    masks = []
    for z0 in ct_zs:
        sas = np.zeros((ct_h, ct_w), dtype=bool)
        for i in range(len(prot_xyz)):
            r_sas = float(prot_radii[i]) + _PROBE
            dz = abs(float(prot_xyz[i, 2]) - z0)
            if dz < r_sas:
                rad = math.sqrt(max(0.0, r_sas * r_sas - dz * dz))
                xi, yi = float(prot_xyz[i, 0]), float(prot_xyz[i, 1])
                ix0 = max(0, int(math.floor((xi - rad - xlim[0]) / cpx)))
                ix1 = min(ct_w, int(math.ceil((xi + rad - xlim[0]) / cpx)) + 1)
                iy0 = max(0, int(math.floor((yi - rad - ylim[0]) / cpx)))
                iy1 = min(ct_h, int(math.ceil((yi + rad - ylim[0]) / cpx)) + 1)
                if ix1 > ix0 and iy1 > iy0:
                    dx = cxs[ix0:ix1][None, :] - xi
                    dy = cys[iy0:iy1][:, None] - yi
                    sas[iy0:iy1, ix0:ix1] |= (dx * dx + dy * dy) <= rad * rad
        edt = _fast_edt_2d(~sas) * cpx
        masks.append(edt >= _PROBE)
    return masks, ct_h, ct_w


def _write_xray_html(html_path, title_text, subtitle_text, floor_b64, roof_b64,
                     ct_frames_b64, ct_zs, dark=False):
    """Write offline interactive CT/MRI Z-Plane Scrubber & X-Ray Ceiling Opacity HTML."""
    bg = '#0e1218' if dark else '#ffffff'
    panel = '#151b26' if dark else '#f8fafc'
    ink = '#e8eef5' if dark else '#1a202c'
    muted = '#94a3b8' if dark else '#526071'
    border = '#263042' if dark else '#e2e8f0'
    payload = {
        'floor': 'data:image/png;base64,' + floor_b64,
        'roof': 'data:image/png;base64,' + roof_b64,
        'zs': [round(float(z), 1) for z in ct_zs],
        'slices': ['data:image/png;base64,' + b for b in ct_frames_b64],
    }
    html_src = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><title>{_html.escape(title_text)} — X-Ray & CT Tomography</title>
<style>
  *{{box-sizing:border-box;margin:0;padding:0}}
  body{{background:{bg};color:{ink};font-family:Arial,Helvetica,sans-serif;padding:20px}}
  .wrap{{max-width:1080px;margin:0 auto}}
  h1{{font-size:20px;font-weight:700}} .sub{{font-size:12px;color:{muted};margin:4px 0 14px}}
  .grid{{display:grid;grid-template-columns:1.1fr 1fr;gap:16px}}
  .card{{background:{panel};border:1px solid {border};border-radius:12px;padding:14px}}
  .card h2{{font-size:13px;margin-bottom:8px}}
  .ctrl{{display:flex;align-items:center;gap:10px;font-size:12px;color:{muted};margin-bottom:10px}}
  input[type=range]{{flex:1;accent-color:#7c3aed;cursor:pointer}}
  .stack{{position:relative;width:100%;aspect-ratio:4/3;border-radius:8px;overflow:hidden;border:1px solid {border}}}
  .stack img{{position:absolute;inset:0;width:100%;height:100%;object-fit:contain}}
</style></head>
<body><div class="wrap">
  <h1>{_html.escape(title_text)}</h1>
  <div class="sub">{_html.escape(subtitle_text)}</div>
  <div class="grid">
    <div class="card">
      <h2>a · X-Ray Ceiling Opacity Overlay</h2>
      <div class="ctrl"><span>Roof Opacity</span><input id="slOp" type="range" min="0" max="100" value="45"><span id="opV">45%</span></div>
      <div class="stack"><img id="imgFl"><img id="imgRf" style="opacity:0.45"></div>
    </div>
    <div class="card">
      <h2>b · Live CT / MRI Z-Plane Scrubber</h2>
      <div class="ctrl"><span>Slice Plane</span><input id="slZ" type="range" min="0" max="{len(ct_zs)-1}" step="1" value="{len(ct_zs)//2}"><span id="zV">0.0 Å</span></div>
      <div class="stack"><img id="imgCt"></div>
    </div>
  </div>
</div>
<script>
const D = {json.dumps(payload, separators=(',', ':'))};
document.getElementById('imgFl').src = D.floor;
const rf = document.getElementById('imgRf'); rf.src = D.roof;
const ct = document.getElementById('imgCt');
function setZ(idx) {{ ct.src = D.slices[idx]; const z = D.zs[idx]; document.getElementById('zV').textContent = (z>=0?'+':'') + z.toFixed(1) + ' Å'; }}
setZ(Math.floor(D.zs.length / 2));
document.getElementById('slOp').oninput = e => {{ rf.style.opacity = e.target.value / 100; document.getElementById('opV').textContent = e.target.value + '%'; }};
document.getElementById('slZ').oninput = e => setZ(parseInt(e.target.value, 10));
</script></body></html>"""
    with open(html_path, 'w', encoding='utf-8') as fh:
        fh.write(html_src)
    return html_path


def _render_xray_figure(D, xlim, ylim, floor_sl, roof_sl, ct_zs_panel, ct_masks,
                        ct_h, ct_w, title=None, theme=None,
                        active_z=None, active_mask=None):
    """Render X-Ray Pocket Glass & Serial CT/MRI Tomography (static or live CT-scan frame)."""
    dark = _is_dark_theme(theme)
    c_theme = colours(theme)
    lig_xyz = D['lig_xyz']
    res_summary = D['res_summary']
    contacts = D['contacts']
    bonds = D['bonds']
    lig_atoms = D['lig_atoms']
    energy = D['energy']

    bg = c_theme.get('paper', '#0E1218' if dark else '#FFFFFF')
    ink = c_theme.get('ink', '#E8EEF5' if dark else '#1A202C')
    sub_ink = '#9AA6B8' if dark else '#526071'
    grid_col = '#242C38' if dark else '#E6EBF0'
    floor_col = '#3A7CA5' if dark else '#2A637C'
    glass_col = '#C084FC' if dark else '#7C3AED'
    scan_col = '#F59E0B'
    bond_col = '#F1F5F9' if dark else '#111827'
    bond_casing = bg

    fig = plt.figure(figsize=(11.2, 7.6), facecolor=bg)
    gs = fig.add_gridspec(
        2, 2,
        width_ratios=[1.95, 1.0],
        height_ratios=[2.35, 1.0],
        left=0.03, right=0.975, top=0.855, bottom=0.095,
        wspace=0.14, hspace=0.22,
    )
    ax = fig.add_subplot(gs[0, 0])
    ax_z = fig.add_subplot(gs[0, 1])
    gs_ct = gs[1, :].subgridspec(1, 4, wspace=0.12)
    ct_axes = [fig.add_subplot(gs_ct[0, k]) for k in range(4)]
    for a in [ax, ax_z] + ct_axes:
        a.set_facecolor(bg)

    # Panel a: Unified X-ray glass lid over solid mineral floor
    ax.set_aspect('equal', adjustable='box')
    ax.axis('off')
    ax.imshow(floor_sl['rgba'], origin='lower', extent=[xlim[0], xlim[1], ylim[0], ylim[1]],
              interpolation='bilinear', zorder=2)

    Xs, Ys = np.meshgrid(floor_sl['xs'], floor_sl['ys'])
    z_fl = np.where(floor_sl['valid_wall'] & (~floor_sl['cut_mask']), -floor_sl['z_wall'], np.nan)
    if np.any(np.isfinite(z_fl)):
        ax.contour(Xs, Ys, z_fl, levels=[1.5, 3.0, 4.5, 6.0, 7.5],
                   colors=['#8FD3E8' if dark else '#1B4965'], linewidths=0.45, alpha=0.42, zorder=3)

    roof_cav = roof_sl['valid_wall'] & (~roof_sl['cut_mask'])
    glass_rgba = np.zeros_like(roof_sl['rgba'])
    gc_rgb = np.array(to_rgb(glass_col), dtype=np.float32)
    if active_z is not None:
        z_norm = float(np.clip((active_z + 4.0) / 8.0, 0.0, 1.0))
        glass_alpha = (0.09 + 0.14 * z_norm) if dark else (0.07 + 0.13 * z_norm)
    else:
        glass_alpha = 0.16 if dark else 0.13
    glass_rgba[roof_cav, :3] = gc_rgb
    glass_rgba[roof_cav, 3] = glass_alpha
    ax.imshow(glass_rgba, origin='lower', extent=[xlim[0], xlim[1], ylim[0], ylim[1]],
              interpolation='bilinear', zorder=5)

    z_rf = np.where(roof_cav, -roof_sl['z_wall'], np.nan)
    if np.any(np.isfinite(z_rf)):
        ax.contour(Xs, Ys, z_rf, levels=[1.2, 2.5, 4.0, 5.5],
                   colors=[glass_col], linewidths=[1.1, 0.85, 0.65, 0.5],
                   linestyles=['-', '--', ':', ':'], alpha=0.72, zorder=6)
    has_roof = (roof_sl['valid_wall'] | roof_sl['cut_mask']).astype(np.float32)
    if np.any(has_roof > 0.5) and np.any(has_roof < 0.5):
        ax.contour(Xs, Ys, has_roof, levels=[0.5], colors=[glass_col], linewidths=1.35, alpha=0.82, zorder=6.5)

    # Active live CT contour overlay on Panel a when animating
    if active_z is not None and active_mask is not None:
        cxs = np.linspace(xlim[0], xlim[1], ct_w, dtype=np.float32)
        cys = np.linspace(ylim[0], ylim[1], ct_h, dtype=np.float32)
        CX, CY = np.meshgrid(cxs, cys)
        am_f = active_mask.astype(np.float32)
        if np.any(am_f > 0.5) and np.any(am_f < 0.5):
            ax.contour(CX, CY, am_f, levels=[0.5], colors=[scan_col],
                       linewidths=1.85, alpha=0.92, zorder=8.5)
        zone_txt = ('Floor' if active_z < -0.6 else ('Roof' if active_z > 0.6 else 'Ligand Core'))
        zone_col = (floor_col if active_z < -0.6 else (glass_col if active_z > 0.6 else '#D97706'))
        ax.text(xlim[0] + 0.45, ylim[1] - 0.45,
                f"CT scan: z = {active_z:+.1f} Å · {zone_txt}",
                fontsize=6.9, fontweight='bold', color=zone_col, ha='left', va='top', zorder=24,
                bbox=dict(boxstyle='round,pad=0.25', facecolor=bg, edgecolor=zone_col, lw=0.9, alpha=0.94))

    ax.add_patch(FancyBboxPatch((xlim[0], ylim[0]), xlim[1] - xlim[0], ylim[1] - ylim[0],
                                boxstyle='square,pad=0', facecolor='none', edgecolor=grid_col, lw=0.9, zorder=20))

    for i, j in bonds:
        ax.plot([lig_xyz[i, 0], lig_xyz[j, 0]], [lig_xyz[i, 1], lig_xyz[j, 1]],
                color=bond_casing, lw=4.2, solid_capstyle='round', zorder=12)
        ax.plot([lig_xyz[i, 0], lig_xyz[j, 0]], [lig_xyz[i, 1], lig_xyz[j, 1]],
                color=bond_col, lw=2.2, solid_capstyle='round', zorder=13)
    # Highlight ligand atoms intersecting the live CT plane
    if active_z is not None:
        in_lig = np.abs(lig_xyz[:, 2] - active_z) <= 1.15
        if np.any(in_lig):
            ax.scatter(lig_xyz[in_lig, 0], lig_xyz[in_lig, 1], s=115,
                       facecolors='none', edgecolors=scan_col, lw=1.45, alpha=0.92, zorder=13.6)

    cpk = {'N': '#2563EB', 'O': '#DC2626', 'S': '#D97706', 'F': '#059669',
           'CL': '#059669', 'BR': '#991B1B', 'P': '#EA580C', 'C': bond_col}
    for i, a in enumerate(lig_atoms):
        el = _element(a)
        if el != 'C':
            ax.scatter([lig_xyz[i, 0]], [lig_xyz[i, 1]], s=58, color=cpk.get(el, '#64748B'),
                       edgecolors=bond_casing, lw=0.9, zorder=14)
            ax.text(lig_xyz[i, 0], lig_xyz[i, 1], el, fontsize=5.0, fontweight='bold',
                    color='#FFFFFF', ha='center', va='center', zorder=15)
    for wpt in D['water_nodes'].values():
        ax.scatter([wpt[0]], [wpt[1]], s=64, color='#0EA5E9', edgecolors=bond_casing, lw=0.9, zorder=14.5)
        ax.text(wpt[0], wpt[1], 'W', fontsize=5.2, fontweight='bold', color='#FFFFFF',
                ha='center', va='center', zorder=15.5)

    cx_mid = 0.5 * (xlim[0] + xlim[1])
    label_items = []
    for key, info in res_summary.items():
        col = type_colour(c_theme, info['best_type'])
        is_hb = info['best_type'] in ('hydrogen_bonds', 'water_bridges')
        is_hyd = info['best_type'] in _HYDROPHOBIC_SET
        is_roof = info['stratum'] == 'roof'
        is_hit = (active_z is not None and abs(info['mean_z'] - active_z) <= 1.15)
        lp, pp = info['l_pt'], info['p_pt']
        ax.plot([lp[0], pp[0]], [lp[1], pp[1]],
                color=col, lw=(2.0 if is_hit else (1.5 if is_hb else (0.95 if is_hyd else 1.25))),
                ls='-' if is_hb else (':' if is_hyd else '--'),
                alpha=0.98 if is_hit else (0.90 if not is_hyd else 0.65), zorder=10)
        if is_hit:
            ax.scatter([pp[0]], [pp[1]], s=120, facecolors='none',
                       edgecolors=scan_col, lw=1.6, zorder=15.8)
        ax.scatter([pp[0]], [pp[1]], s=40 if is_hb else 28, color=col,
                   marker='^' if is_roof else 'o',
                   edgecolors=glass_col if is_roof else bond_casing, lw=0.95, zorder=16)
        if is_hb:
            mx, my = 0.55 * lp[0] + 0.45 * pp[0], 0.55 * lp[1] + 0.45 * pp[1]
            ax.text(mx, my, f"{info['best_dist']:.1f} Å", fontsize=5.6, fontweight='bold',
                    color=col, ha='center', va='center', zorder=18,
                    bbox=dict(boxstyle='round,pad=0.12', facecolor=bg, edgecolor=col, lw=0.5, alpha=0.93))
        label_items.append({
            'px': pp[0], 'py': pp[1], 'label': info['label'],
            'color': col, 'is_hb': is_hb, 'is_roof': is_roof, 'z': info['mean_z'],
            'is_hit': is_hit,
        })

    left_l = sorted([e for e in label_items if e['px'] < cx_mid], key=lambda e: e['py'])
    right_l = sorted([e for e in label_items if e['px'] >= cx_mid], key=lambda e: e['py'])
    while len(left_l) > len(right_l) + 2 and left_l:
        m = max(left_l, key=lambda e: e['px']); left_l.remove(m); right_l.append(m); right_l.sort(key=lambda e: e['py'])
    while len(right_l) > len(left_l) + 2 and right_l:
        m = min(right_l, key=lambda e: e['px']); right_l.remove(m); left_l.append(m); left_l.sort(key=lambda e: e['py'])

    badge_bg = '#1A202C' if dark else '#FFFFFF'
    roof_badge_bg = '#221B33' if dark else '#F6F2FC'
    hit_badge_bg = '#3B2A0C' if dark else '#FEF3C7'
    for side, grp, tx in (('left', left_l, xlim[0] - 1.15), ('right', right_l, xlim[1] + 1.15)):
        if not grp:
            continue
        ys = [e['py'] for e in grp]
        mg = max(1.55, (ylim[1] - ylim[0]) / max(len(grp) + 1.5, 6.0))
        for _ in range(30):
            for i in range(1, len(ys)):
                if ys[i] - ys[i - 1] < mg:
                    mid = 0.5 * (ys[i] + ys[i - 1])
                    ys[i - 1], ys[i] = mid - 0.5 * mg, mid + 0.5 * mg
            if ys[0] < ylim[0] + 0.3:
                sh = ylim[0] + 0.3 - ys[0]; ys = [y + sh for y in ys]
            if ys[-1] > ylim[1] - 0.3:
                sh = ys[-1] - (ylim[1] - 0.3); ys = [y - sh for y in ys]
        ha = 'right' if side == 'left' else 'left'
        elbow_x = xlim[0] - 0.35 if side == 'left' else xlim[1] + 0.35
        for e, ly in zip(grp, ys):
            ax.plot([e['px'], elbow_x, tx], [e['py'], ly, ly],
                    color=scan_col if e['is_hit'] else e['color'],
                    lw=1.15 if e['is_hit'] else 0.72, alpha=0.92 if e['is_hit'] else 0.80, zorder=19)
            b_face = hit_badge_bg if e['is_hit'] else (roof_badge_bg if e['is_roof'] else badge_bg)
            b_edge = scan_col if e['is_hit'] else (glass_col if e['is_roof'] else e['color'])
            ax.text(tx, ly, f" {e['label']} ({e['z']:+.1f}Å) ", fontsize=6.2,
                    fontweight='bold' if (e['is_hb'] or e['is_hit']) else 'normal', color=ink,
                    ha=ha, va='center', zorder=22,
                    bbox=dict(boxstyle='round,pad=0.18',
                              facecolor=b_face, edgecolor=b_edge,
                              lw=1.3 if e['is_hit'] else (0.9 if e['is_hb'] else 0.7),
                              ls='--' if e['is_roof'] else '-'))

    span_x = xlim[1] - xlim[0]
    ax.set_xlim(xlim[0] - 0.32 * span_x, xlim[1] + 0.32 * span_x)
    ax.set_ylim(ylim[0] - 0.8, ylim[1] + 0.8)
    ax.text(0.0, 1.02, 'a', transform=ax.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax.text(0.032, 1.02, 'Translucent X-ray glass ceiling contour mesh over solid mineral pocket floor',
            transform=ax.transAxes, fontsize=8.0, fontweight='bold', color=ink, va='bottom')

    # Panel b: Z-depth contact ladder
    ordered = sorted(res_summary.values(), key=lambda r: r['mean_z'], reverse=True)[:15]
    yp = np.arange(len(ordered))
    z_lim = max(5.5, max((abs(r['mean_z']) for r in ordered), default=4.5) + 1.2)
    ax_z.axvspan(0, z_lim, color=glass_col, alpha=0.06)
    ax_z.axvspan(-z_lim, 0, color=floor_col, alpha=0.06)
    for zc in ct_zs_panel:
        ax_z.axvline(zc, color=sub_ink, lw=0.55, ls=':', alpha=0.45)
    ax_z.axvline(0.0, color=ink, lw=0.85, ls='--', alpha=0.7)
    if active_z is not None:
        ax_z.axvspan(active_z - 0.85, active_z + 0.85, color=scan_col, alpha=0.18, zorder=1)
        ax_z.axvline(active_z, color=scan_col, lw=1.7, zorder=5)
    for yi, r in enumerate(ordered):
        zv = r['mean_z']
        col = type_colour(c_theme, r['best_type'])
        is_hit = (active_z is not None and abs(zv - active_z) <= 1.15)
        ax_z.plot([0.0, zv], [yi, yi],
                  color=scan_col if is_hit else (glass_col if zv >= 0 else floor_col),
                  lw=1.8 if is_hit else 1.2, alpha=0.95 if is_hit else 0.75)
        if is_hit:
            ax_z.scatter([zv], [yi], s=110, facecolors='none', edgecolors=scan_col, lw=1.4, zorder=4.5)
        ax_z.scatter([zv], [yi], s=30 + 26 * min(abs(r['dE']), 2.0), color=col,
                     marker='^' if zv >= 0 else 'o', edgecolors=bg, lw=0.65, zorder=4)
    ax_z.set_yticks(yp)
    ax_z.set_yticklabels([r['label'] for r in ordered], fontsize=6.5, color=ink)
    ax_z.invert_yaxis()
    ax_z.set_xlim(-z_lim, z_lim)
    ax_z.set_xlabel('Signed Z height (Å) · dotted = CT planes', fontsize=6.8, color=ink)
    ax_z.tick_params(axis='x', labelsize=6.3, colors=sub_ink)
    for sp in ('top', 'right'):
        ax_z.spines[sp].set_visible(False)
    ax_z.spines['left'].set_color(grid_col)
    ax_z.spines['bottom'].set_color(grid_col)
    ax_z.text(-0.24, 1.03, 'b', transform=ax_z.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax_z.text(-0.13, 1.03, 'Z-depth contact ladder', transform=ax_z.transAxes,
              fontsize=8.0, fontweight='bold', color=ink, va='bottom')

    # Panel c: 4 Serial CT Z-slices (or 3 landmark slices + 1 highlighted LIVE CT slice when animating)
    ct_rgba_b64 = []
    if active_z is not None and active_mask is not None:
        panel_specs = [
            (ct_zs_panel[0], ct_masks[0], False),
            (ct_zs_panel[1], ct_masks[1], False),
            (ct_zs_panel[2], ct_masks[2], False),
            (active_z, active_mask, True),
        ]
    else:
        panel_specs = [(z0, msk, False) for z0, msk in zip(ct_zs_panel, ct_masks)]

    for cax, (z0, mask, is_live) in zip(ct_axes, panel_specs):
        cax.set_aspect('equal', adjustable='box')
        cax.set_xticks([]); cax.set_yticks([])
        ct_img = np.zeros((ct_h, ct_w, 3), dtype=np.float32)
        void_col = np.array([0.08, 0.11, 0.14] if dark else [0.97, 0.985, 0.995], dtype=np.float32)
        mass_col = np.array(to_rgb(glass_col if z0 > 0 else floor_col), dtype=np.float32)
        mass_fill = mass_col * (0.42 if dark else 0.25) + np.array(to_rgb(bg), dtype=np.float32) * (0.58 if dark else 0.75)
        ct_img[~mask] = void_col
        ct_img[mask] = mass_fill
        edge_band = mask & (_fast_edt_2d(~mask) <= 1.6)
        ct_img[edge_band] = np.array(to_rgb(scan_col), dtype=np.float32) if is_live else mass_col
        cax.imshow(ct_img, origin='lower', extent=[xlim[0], xlim[1], ylim[0], ylim[1]],
                   interpolation='bilinear', zorder=1)
        for i, j in bonds:
            cax.plot([lig_xyz[i, 0], lig_xyz[j, 0]], [lig_xyz[i, 1], lig_xyz[j, 1]],
                     color=ink, lw=0.75, alpha=0.28, zorder=2)
        in_sl = np.abs(lig_xyz[:, 2] - z0) <= (1.25 if is_live else 1.6)
        if np.any(in_sl):
            cax.scatter(lig_xyz[in_sl, 0], lig_xyz[in_sl, 1], s=18 if is_live else 14,
                        color=scan_col, edgecolors=ink, lw=0.45, zorder=4)
        for r in res_summary.values():
            if abs(r['mean_z'] - z0) <= (1.25 if is_live else 1.6):
                cax.scatter([r['p_pt'][0]], [r['p_pt'][1]], s=22 if is_live else 18,
                            color=type_colour(c_theme, r['best_type']),
                            edgecolors=bg, lw=0.5, zorder=5)
        tag_side = 'Floor' if z0 < -0.5 else ('Roof' if z0 > 0.5 else 'Core')
        if is_live:
            z_txt = '0.0' if abs(z0) < 0.05 else f"{z0:+.1f}"
            cax.set_title(f"LIVE CT: z = {z_txt} Å ({tag_side})", fontsize=7.0,
                          fontweight='bold', color='#D97706', pad=4)
        else:
            z_txt = '0' if abs(z0) < 0.05 else f"{z0:+.0f}"
            cax.set_title(f"z = {z_txt} Å ({tag_side})", fontsize=7.0, fontweight='bold',
                          color=glass_col if z0 > 0 else floor_col, pad=4)
        for sp in cax.spines.values():
            sp.set_edgecolor(scan_col if is_live else (glass_col if z0 > 0 else floor_col))
            sp.set_linewidth(1.85 if is_live else 0.85)
        ct_rgba = np.dstack([ct_img, np.ones((ct_h, ct_w), dtype=np.float32)])
        ct_rgba_b64.append(_rgba_to_b64_png(ct_rgba))

    ct_axes[0].text(0.0, 1.15, 'c', transform=ct_axes[0].transAxes, fontsize=11, fontweight='bold', color=ink)
    ct_axes[0].text(0.11, 1.15, 'Serial Z-plane CT / MRI pocket tomography (amber = ligand atoms intersecting slice)',
                    transform=ct_axes[0].transAxes, fontsize=8.0, fontweight='bold', color=ink)

    stem = os.path.splitext(os.path.basename(str(D['mapper'].structure_file)))[0].upper()
    lig_rn = D['mapper'].ligand_residue.resname.strip()
    n_fl = sum(1 for r in res_summary.values() if r['stratum'] == 'floor')
    n_rf = sum(1 for r in res_summary.values() if r['stratum'] == 'roof')
    title_str = title or f"X-ray pocket glass & CT tomography: {stem} · {lig_rn}"
    sub_str = (
        f"{len(contacts)} contacts ({n_fl} floor · {n_rf} ceiling)  ·  "
        f"AtomicDockExplain ΔE = {energy['totals']['total']:+.2f} kcal/mol  ·  "
        f"mineral floor + X-ray ceiling mesh + 4 CT Z-slices"
    )
    fig.text(0.03, 0.962, title_str, fontsize=12.5, fontweight='bold', color=ink, va='top')
    fig.text(0.03, 0.929, sub_str, fontsize=7.6, color=sub_ink, va='top')

    present_types = sorted(set(c['type'] for c in contacts), key=lambda t: _PRIORITY.get(t, 99))
    handles = [
        Line2D([0], [0], marker='o', color='none', markerfacecolor=floor_col, markersize=6, label='Floor contact (z < 0)'),
        Line2D([0], [0], marker='^', color=glass_col, lw=1.0, ls='--', markerfacecolor=glass_col, markersize=6, label='X-ray glass ceiling (z > 0)'),
    ]
    for t in present_types:
        lbl = INTERACTION_STYLE.get(t, (t.replace('_', ' ').title(), '#64748B', '-'))[0]
        col = type_colour(c_theme, t)
        ls = '-' if t in ('hydrogen_bonds', 'water_bridges') else (':' if t in _HYDROPHOBIC_SET else '--')
        handles.append(Line2D([0], [0], color=col, lw=1.4, ls=ls, label=lbl))
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.48, 0.008),
               ncol=min(len(handles), 6), frameon=False, fontsize=6.5, labelcolor=ink,
               handlelength=1.8, columnspacing=1.15)
    return fig, title_str, sub_str, ct_rgba_b64


def draw_pocket_xray(mapper, output_file='pocket_xray.png', dpi=300,
                     title=None, theme=None, show_hydrophobic=True,
                     interactive=True):
    """
    Draw PandaMap's **Translucent X-Ray Glass Lid & Serial CT/MRI Z-Tomography**
    (``--diagrams xray``): solid mineral floor overlaid with translucent violet
    ceiling contours, signed Z-depth ladder, and 4 serial CT Z-slices (+ offline
    interactive Z-plane scrubber ``.html``).
    """
    apply_nature_typography()
    dark = _is_dark_theme(theme)
    D = _prepare_pocket_data(mapper, show_hydrophobic=show_hydrophobic)
    D['mapper'] = mapper
    lig_xyz = D['lig_xyz']
    contacts = D['contacts']
    all_pts = [lig_xyz] + ([np.array([r['p_pt'] for r in contacts])] if contacts else [])
    cat_pts = np.vstack(all_pts)
    xlim = (float(min(lig_xyz[:, 0].min() - 4.8, cat_pts[:, 0].min() - 2.0)),
            float(max(lig_xyz[:, 0].max() + 4.8, cat_pts[:, 0].max() + 2.0)))
    ylim = (float(min(lig_xyz[:, 1].min() - 4.4, cat_pts[:, 1].min() - 2.0)),
            float(max(lig_xyz[:, 1].max() + 4.4, cat_pts[:, 1].max() + 2.0)))

    floor_sl = _render_bathymetric_slice(
        D['prot_xyz'], D['prot_radii'], D['prot_res_idx'], D['res_meta'], lig_xyz,
        xlim=xlim, ylim=ylim, width=640, z_sign=1.0, dark=dark,
    )
    roof_sl = _render_bathymetric_slice(
        D['prot_xyz'], D['prot_radii'], D['prot_res_idx'], D['res_meta'], lig_xyz,
        xlim=xlim, ylim=ylim, width=640, z_sign=-1.0, dark=dark,
    )
    ct_zs_panel = [-3.0, -1.0, +1.0, +3.0]
    ct_masks, ct_h, ct_w = _compute_ct_slices(
        D['prot_xyz'], D['prot_radii'], xlim, ylim, ct_zs_panel, ct_w=190,
    )

    fig, title_str, sub_str, ct_rgba_b64 = _render_xray_figure(
        D, xlim, ylim, floor_sl, roof_sl, ct_zs_panel, ct_masks, ct_h, ct_w,
        title=title, theme=theme, active_z=None, active_mask=None,
    )
    out_dir = os.path.dirname(os.path.abspath(output_file))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    wants_html_only = output_file.lower().endswith('.html')
    if not wants_html_only:
        fig.savefig(output_file, dpi=dpi, facecolor=fig.get_facecolor())
        logger.info("X-ray pocket glass & CT tomography saved to: %s", output_file)
    plt.close(fig)

    if interactive or wants_html_only:
        html_path = output_file if wants_html_only else os.path.splitext(output_file)[0] + '.html'
        _write_xray_html(
            html_path, title_str, sub_str,
            _rgba_to_b64_png(floor_sl['rgba']),
            _rgba_to_b64_png(roof_sl['rgba']),
            ct_rgba_b64, ct_zs_panel, dark=dark,
        )
        logger.info("Interactive X-ray CT HTML saved to: %s", html_path)
    return output_file


def render_xray_movie(mapper, output_file='pocket_xray_scan.gif', dpi=125,
                      title=None, theme=None, show_hydrophobic=True,
                      n_scan_planes=17, hold_frames=6, fps=10):
    """
    Render a smooth looping animated GIF sweeping a live CT/MRI Z-tomography
    plane from the pocket floor (z = -4 Å) through the ligand core (z = 0 Å)
    up to the X-ray glass ceiling (z = +4 Å) and back.
    """
    from PIL import Image

    apply_nature_typography()
    dark = _is_dark_theme(theme)
    D = _prepare_pocket_data(mapper, show_hydrophobic=show_hydrophobic)
    D['mapper'] = mapper
    lig_xyz = D['lig_xyz']
    contacts = D['contacts']
    all_pts = [lig_xyz] + ([np.array([r['p_pt'] for r in contacts])] if contacts else [])
    cat_pts = np.vstack(all_pts)
    xlim = (float(min(lig_xyz[:, 0].min() - 4.8, cat_pts[:, 0].min() - 2.0)),
            float(max(lig_xyz[:, 0].max() + 4.8, cat_pts[:, 0].max() + 2.0)))
    ylim = (float(min(lig_xyz[:, 1].min() - 4.4, cat_pts[:, 1].min() - 2.0)),
            float(max(lig_xyz[:, 1].max() + 4.4, cat_pts[:, 1].max() + 2.0)))

    floor_sl = _render_bathymetric_slice(
        D['prot_xyz'], D['prot_radii'], D['prot_res_idx'], D['res_meta'], lig_xyz,
        xlim=xlim, ylim=ylim, width=540, z_sign=1.0, dark=dark,
    )
    roof_sl = _render_bathymetric_slice(
        D['prot_xyz'], D['prot_radii'], D['prot_res_idx'], D['res_meta'], lig_xyz,
        xlim=xlim, ylim=ylim, width=540, z_sign=-1.0, dark=dark,
    )
    ref_zs = [-3.0, 0.0, +3.0]
    scan_zs = [float(z) for z in np.linspace(-4.0, 4.0, max(5, int(n_scan_planes)))]
    all_zs = ref_zs + scan_zs
    all_masks, ct_h, ct_w = _compute_ct_slices(
        D['prot_xyz'], D['prot_radii'], xlim, ylim, all_zs, ct_w=176,
    )
    ref_masks = all_masks[:3]
    scan_masks = all_masks[3:]

    rendered = []
    for z0, msk in zip(scan_zs, scan_masks):
        fig, _, _, _ = _render_xray_figure(
            D, xlim, ylim, floor_sl, roof_sl, ref_zs, ref_masks, ct_h, ct_w,
            title=title, theme=theme, active_z=z0, active_mask=msk,
        )
        buf = io.BytesIO()
        fig.savefig(buf, format='png', dpi=dpi, facecolor=fig.get_facecolor())
        plt.close(fig)
        buf.seek(0)
        im = Image.open(buf).convert('RGB')
        if im.width > 960:
            nh = int(round(im.height * (960.0 / im.width)))
            im = im.resize((960, nh), Image.Resampling.LANCZOS)
        rendered.append(im)

    seq = (
        [rendered[0]] * max(2, hold_frames // 2)
        + rendered[1:-1]
        + [rendered[-1]] * max(3, hold_frames)
        + list(reversed(rendered[1:-1]))
    )
    out_dir = os.path.dirname(os.path.abspath(output_file))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    dur_ms = max(45, int(round(1000.0 / max(1, fps))))
    seq[0].save(
        output_file, save_all=True, append_images=seq[1:],
        duration=dur_ms, loop=0, optimize=True,
    )
    logger.info("X-ray CT Z-scan movie saved to: %s", output_file)
    return output_file
