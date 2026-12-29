"""
Pocket Origami — Curvilinear Unrolled Cylinder Blueprint (``--diagrams origami``,
``analyze_pocket_origami``, ``draw_pocket_origami``).

Zero extra dependencies (pure NumPy + Matplotlib + BioPython). Unrolls the
entire 360° cylindrical pocket wall around a smoothed 3D curvilinear ligand
spine from the deepest buried floor (``s = 0 Å``) to the solvent mouth
(``s = L Å``), pairing:

  a) 360° wall-clearance contour sheet ``r_wall(s, θ)`` with residue contact
     patches + a 1:1 aligned ligand skeleton rail directly beneath it.
  b) Radial pinch & channel corridor curve ``r_min(s)`` vs. ``r_med(s)``
     flagging the narrowest steric constriction along the binding axis.
  c) 360° polar cross-sections comparing Deep Floor, Mid-Pocket, and Solvent
     Mouth slot-vs.-tube geometry.
"""
import html as _html
import logging
import os

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.lines import Line2D

from .diagram import _PRIORITY, _element
from .figure_parts import (
    NATURE_FONT_RC,
    apply_nature_typography,
    colours,
    residue_label,
    type_colour,
)
from .ligand2d import find_bonds
from .ligand_charges import atom_display_label
from .validation import radius_of

logger = logging.getLogger("pandamap")

_NPG_TEAL = '#00A087'
_NPG_RED = '#E64B35'
_NPG_NAVY = '#3C5488'
_NPG_GOLD = '#D97706'


def _is_dark(theme):
    c = colours(theme)
    rgb = to_rgb(c.get('paper', '#ffffff'))
    return (0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]) < 0.45


def analyze_pocket_origami(mapper, n_spine=52, n_theta=72, wall_cutoff=11.5):
    """
    Compute the 360° curvilinear cylindrical wall-clearance sheet ``r_wall(s, θ)``,
    curvilinear spine coordinates of the ligand, radial pinch corridor, and
    projected residue contact patches.
    """
    if not getattr(mapper, 'interactions', None) or not any(mapper.interactions.values()):
        mapper.detect_interactions()

    lig_atoms = [a for a in mapper.ligand_atoms if _element(a) != 'H']
    prot_atoms = [a for a in mapper.protein_atoms if _element(a) != 'H']
    if not lig_atoms:
        raise ValueError("Pocket Origami requires at least one heavy ligand atom.")

    lig_xyz = np.array([a.coord for a in lig_atoms], dtype=float)
    prot_xyz = (
        np.array([a.coord for a in prot_atoms], dtype=float)
        if prot_atoms else np.zeros((0, 3), dtype=float)
    )
    prot_rad = np.array([radius_of(a) for a in prot_atoms], dtype=float)

    if len(prot_xyz):
        d_min_p = np.linalg.norm(
            prot_xyz[:, None, :] - lig_xyz[None, :, :], axis=2
        ).min(axis=1)
        pmask = d_min_p <= float(wall_cutoff)
        p_xyz = prot_xyz[pmask]
        p_rad = prot_rad[pmask]
    else:
        p_xyz = np.zeros((0, 3), dtype=float)
        p_rad = np.zeros(0, dtype=float)

    # Principal spine axis via SVD; orient s = 0 at deepest buried floor
    ctr = lig_xyz.mean(axis=0)
    if len(lig_xyz) >= 3:
        _, _, Vt = np.linalg.svd(lig_xyz - ctr, full_matrices=True)
        e_s, e_x, e_y = Vt[0], Vt[1], Vt[2]
    elif len(lig_xyz) == 2:
        v0 = lig_xyz[1] - lig_xyz[0]
        n0 = float(np.linalg.norm(v0)) or 1.0
        e_s = v0 / n0
        ref = np.array([0.0, 0.0, 1.0]) if abs(e_s[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
        e_x = np.cross(e_s, ref)
        e_x /= (float(np.linalg.norm(e_x)) or 1.0)
        e_y = np.cross(e_s, e_x)
    else:
        e_s, e_x, e_y = np.eye(3)

    if np.linalg.det(np.vstack([e_s, e_x, e_y])) < 0:
        e_y = -e_y

    s_raw = (lig_xyz - ctr) @ e_s
    if len(p_xyz) and len(lig_xyz) >= 2:
        lo_mask = s_raw <= np.percentile(s_raw, 30)
        hi_mask = s_raw >= np.percentile(s_raw, 70)
        lo_end = lig_xyz[lo_mask].mean(axis=0)
        hi_end = lig_xyz[hi_mask].mean(axis=0)
        n_lo = int(np.sum(np.linalg.norm(p_xyz - lo_end, axis=1) < 6.0))
        n_hi = int(np.sum(np.linalg.norm(p_xyz - hi_end, axis=1) < 6.0))
        if n_hi > n_lo:
            e_s = -e_s
            e_y = -e_y
            s_raw = -s_raw

    s0 = float(s_raw.min()) - 0.8
    s1 = float(s_raw.max()) + 0.8
    spine_len = max(2.0, s1 - s0)
    s_lig = s_raw - s0
    x_lig = (lig_xyz - ctr) @ e_x
    y_lig = (lig_xyz - ctr) @ e_y

    # Smooth curvilinear centerline C(s) = (cx(s), cy(s)) via Gaussian kernel regression
    def _centerline(s_vals):
        sv = np.atleast_1d(np.asarray(s_vals, dtype=float))
        w = np.exp(-0.5 * ((sv[:, None] - s_lig[None, :]) / 2.2) ** 2)
        w /= (w.sum(axis=1, keepdims=True) + 1e-9)
        return w @ x_lig, w @ y_lig

    s_grid = np.linspace(0.0, spine_len, int(n_spine))
    th_grid = np.linspace(-180.0, 180.0, int(n_theta))
    S_G, TH_G = np.meshgrid(s_grid, th_grid)
    R_wall = np.full_like(S_G, 9.2, dtype=float)

    if len(p_xyz):
        ps = ((p_xyz - ctr) @ e_s) - s0
        px_raw = (p_xyz - ctr) @ e_x
        py_raw = (p_xyz - ctr) @ e_y
        pcx, pcy = _centerline(ps)
        px = px_raw - pcx
        py = py_raw - pcy
        pr = np.maximum(0.5, np.sqrt(px ** 2 + py ** 2) - p_rad)
        ptheta = np.degrees(np.arctan2(py, px))

        for ii in range(int(n_theta)):
            th_val = th_grid[ii]
            dth = np.abs(((ptheta - th_val + 180.0) % 360.0) - 180.0)
            m_th = dth <= 22.0
            if not np.any(m_th):
                continue
            ps_m = ps[m_th]
            pr_m = pr[m_th]
            for jj in range(int(n_spine)):
                ds = np.abs(ps_m - s_grid[jj])
                m_s = ds <= 1.65
                if np.any(m_s):
                    eff = pr_m[m_s] + 0.35 * ds[m_s]
                    R_wall[ii, jj] = min(9.2, float(eff.min()))

    # Pure-NumPy periodic-theta / clamped-s smoothing
    R_sm = R_wall.copy()
    for _ in range(2):
        R_sm = 0.22 * np.roll(R_sm, -1, axis=0) + 0.56 * R_sm + 0.22 * np.roll(R_sm, 1, axis=0)
        tmp = R_sm.copy()
        if R_sm.shape[1] >= 3:
            tmp[:, 1:-1] = 0.22 * R_sm[:, :-2] + 0.56 * R_sm[:, 1:-1] + 0.22 * R_sm[:, 2:]
        R_sm = tmp

    # Multi-chain awareness for residue labels
    chains = {
        hit['protein_residue'].get_parent().id
        for hits in (mapper.interactions or {}).values()
        for hit in hits
        if hit.get('protein_residue') is not None and hit['protein_residue'].get_parent() is not None
    }
    show_chain = len(chains) > 1

    # Project contacting residues to exact (s, theta) wall footprints
    res_hits = {}
    for itype in _PRIORITY:
        for hit in (mapper.interactions or {}).get(itype, ()):
            res = hit.get('protein_residue')
            pa = hit.get('protein_atom')
            la = hit.get('ligand_atom')
            if res is None or pa is None:
                continue
            parent = res.get_parent()
            key = (parent.id if parent is not None else '', res.resname.strip(), int(res.id[1]))
            if key not in res_hits:
                p_c = np.asarray(pa.coord, dtype=float)
                rs = float(((p_c - ctr) @ e_s) - s0)
                rcx, rcy = _centerline(rs)
                rx = float((p_c - ctr) @ e_x) - float(rcx[0])
                ry = float((p_c - ctr) @ e_y) - float(rcy[0])
                rth = float(np.degrees(np.arctan2(ry, rx)))
                res_hits[key] = {
                    'label': residue_label(res, show_chain),
                    's': float(np.clip(rs, 0.3, spine_len - 0.3)),
                    'theta': rth,
                    'type': itype,
                    'distance': round(float(hit.get('distance', 3.5)), 2),
                    'ligand_s': (
                        float(((la.coord - ctr) @ e_s) - s0)
                        if la is not None else float(np.clip(rs, 0.3, spine_len - 0.3))
                    ),
                }

    r_min_curve = R_sm.min(axis=0)
    r_med_curve = np.median(R_sm, axis=0)
    r_max_curve = R_sm.max(axis=0)
    pinch_idx = int(np.argmin(r_min_curve))

    return {
        'lig_atoms': lig_atoms,
        's_lig': s_lig,
        'x_lig': x_lig,
        'y_lig': y_lig,
        'spine_length_A': round(spine_len, 2),
        's_grid': s_grid,
        'theta_grid': th_grid,
        'S_grid': S_G,
        'TH_grid': TH_G,
        'wall_clearance': R_sm,
        'r_min_curve': r_min_curve,
        'r_med_curve': r_med_curve,
        'r_max_curve': r_max_curve,
        'pinch_idx': pinch_idx,
        'pinch_s_A': round(float(s_grid[pinch_idx]), 2),
        'pinch_clearance_A': round(float(r_min_curve[pinch_idx]), 2),
        'residues': sorted(res_hits.values(), key=lambda r: (r['s'], r['theta'])),
    }


def _write_origami_html(path, data, mapper):
    lig = mapper.ligand_residue.resname.strip() if mapper.ligand_residue else 'LIG'
    stem = os.path.splitext(os.path.basename(mapper.structure_file))[0].upper()
    rows_html = ''.join(
        f"<tr><td><b>{_html.escape(r['label'])}</b></td>"
        f"<td>{_html.escape(r['type'].replace('_', ' '))}</td>"
        f"<td>{r['s']:.2f} Å</td>"
        f"<td>{r['theta']:+.1f}°</td>"
        f"<td>{r['distance']:.2f} Å</td></tr>"
        for r in data['residues']
    ) or "<tr><td colspan=5>No contacting wall residues detected.</td></tr>"
    doc = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<title>PandaMap Pocket Origami — {_html.escape(stem)} ({_html.escape(lig)})</title>
<style>body{{font-family:Arial,Helvetica,sans-serif;margin:28px auto;max-width:860px;color:#1A202C;line-height:1.45}}
h1{{font-size:19px;margin-bottom:4px}} p.sub{{color:#526071;font-size:13px;margin-top:0}}
h2{{font-size:14px;color:#3C5488;border-bottom:1px solid #E2E8F0;padding-bottom:4px;margin-top:22px}}
table{{width:100%;border-collapse:collapse;font-size:13px}}
th,td{{text-align:left;padding:6px 10px;border-bottom:1px solid #E2E8F0}}
th{{border-top:1.5px solid #1A202C;border-bottom:1.2px solid #526071;background:#F8FAFC}}</style></head><body>
<h1>Pocket Origami · Curvilinear Unrolled Cylinder Blueprint: {_html.escape(stem)} · {_html.escape(lig)}</h1>
<p class="sub">Spine length: <b>{data['spine_length_A']:.1f} Å</b> (Deep Floor → Solvent Mouth) ·
Tightest pinch: <b>{data['pinch_clearance_A']:.2f} Å</b> at <b>s = {data['pinch_s_A']:.1f} Å</b> ·
<b>{len(data['residues'])}</b> wall contact patches</p>
<h2>Projected 360° Pocket Wall Contact Patches</h2>
<table><thead><tr><th>Residue</th><th>Interaction</th><th>Spine Position s</th><th>Azimuth θ</th><th>Distance</th></tr></thead>
<tbody>{rows_html}</tbody></table></body></html>"""
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(doc)
    return path


def draw_pocket_origami(mapper, output_file='pocket_origami.png', dpi=300,
                        title=None, theme=None, interactive=True):
    """
    Render the Nature 183 mm Pocket Origami Curvilinear Unrolled Cylinder
    Blueprint and optional offline companion ``.html`` table.
    """
    apply_nature_typography()
    data = analyze_pocket_origami(mapper)
    dark = _is_dark(theme)
    c_theme = colours(theme)
    paper = '#11161D' if dark else '#FFFFFF'
    ink = '#E5E7EB' if dark else '#1A202C'
    sub = '#9CA3AF' if dark else '#526071'
    grid = '#2D3748' if dark else '#E2E8F0'
    card = '#1A202C' if dark else '#F8FAFC'
    navy = '#7CA0DC' if dark else _NPG_NAVY
    teal = '#22C7AA' if dark else _NPG_TEAL
    red = '#F06A57' if dark else _NPG_RED
    gold = '#F59E0B' if dark else _NPG_GOLD

    lig_name = mapper.ligand_residue.resname.strip() if mapper.ligand_residue else 'LIG'
    stem = os.path.splitext(os.path.basename(mapper.structure_file))[0].upper()
    L = float(data['spine_length_A'])
    S_G, TH_G, R_sm = data['S_grid'], data['TH_grid'], data['wall_clearance']
    s_grid, th_grid = data['s_grid'], data['theta_grid']
    r_min_curve, r_med_curve, r_max_curve = data['r_min_curve'], data['r_med_curve'], data['r_max_curve']
    pinch_idx = data['pinch_idx']

    with plt.rc_context(NATURE_FONT_RC):
        fig = plt.figure(figsize=(11.4, 6.9), facecolor=paper)
        gs_left = fig.add_gridspec(
            2, 1, height_ratios=[3.25, 1.15],
            left=0.064, right=0.608, top=0.842, bottom=0.105, hspace=0.09,
        )
        gs_right = fig.add_gridspec(
            2, 1, height_ratios=[1.12, 1.28],
            left=0.728, right=0.968, top=0.842, bottom=0.120, hspace=0.42,
        )
        ax_map = fig.add_subplot(gs_left[0])
        ax_lig = fig.add_subplot(gs_left[1], sharex=ax_map)
        ax_pinch = fig.add_subplot(gs_right[0])
        ax_polar = fig.add_subplot(gs_right[1], projection='polar')
        for ax in (ax_map, ax_pinch, ax_polar):
            ax.set_facecolor(paper)

        main_title = title or f"Pocket Origami · Curvilinear Unrolled Cylinder Blueprint: {stem} · {lig_name}"
        fig.text(0.032, 0.960, main_title, fontsize=11.5, fontweight='bold', color=ink, va='top')
        fig.text(
            0.032, 0.928,
            f"360° cylindrical wall unroll along {L:.1f} Å ligand spine (Deep Floor → Solvent Mouth)  ·  "
            f"tightest pinch {r_min_curve[pinch_idx]:.2f} Å at s = {s_grid[pinch_idx]:.1f} Å  ·  "
            f"{len(data['residues'])} contacting wall patches",
            fontsize=7.8, color=sub, va='top',
        )
        fig.add_artist(Line2D([0.032, 0.968], [0.900, 0.900], transform=fig.transFigure, color=grid, lw=0.75))

        # Panel a: 360° Unrolled Cylinder Wall Clearance Sheet
        cmap_colors = (
            ['#0F2942', '#1B4F72', '#00A087', '#5AD1BE', '#B8E8DF', '#1A202C']
            if dark else
            ['#1E3A5F', '#2B6CB0', '#00A087', '#99DDD0', '#E6F7F3', '#F8FAFC']
        )
        cmap_wall = LinearSegmentedColormap.from_list('origami_wall', cmap_colors)
        cf = ax_map.contourf(
            S_G, TH_G, R_sm, levels=np.linspace(1.8, 9.2, 19),
            cmap=cmap_wall, extend='both', zorder=1,
        )
        ax_map.contour(
            S_G, TH_G, R_sm, levels=[2.5, 3.5, 5.0, 7.0],
            colors=ink, linewidths=0.45, alpha=0.30, zorder=2,
        )
        for y_g in (-135, 0, 135):
            ax_map.axhline(y_g, color='#FFFFFF', lw=0.5, ls=':', alpha=0.45, zorder=2.2)

        placed = []
        for r in data['residues']:
            col = type_colour(c_theme, r['type'])
            ax_map.scatter([r['s']], [r['theta']], s=78, color=col, edgecolors='#FFFFFF', lw=1.2, zorder=6)
            tx, ty = r['s'], r['theta'] + (26.0 if r['theta'] < 135 else -28.0)
            for dx, dy in ((0, 26), (0, -26), (1.4, 22), (-1.4, 22), (1.4, -22), (-1.4, -22), (2.2, 0), (-2.2, 0)):
                cx = float(np.clip(r['s'] + dx, 0.9, max(1.1, L - 0.9)))
                cy = float(np.clip(r['theta'] + dy, -162, 162))
                if all(abs(cx - px0) > 1.75 or abs(cy - py0) > 25.0 for px0, py0 in placed):
                    tx, ty = cx, cy
                    break
            placed.append((tx, ty))
            ax_map.plot([r['s'], tx], [r['theta'], ty], color=ink, lw=0.6, alpha=0.55, zorder=5.5)
            ax_map.text(
                tx, ty, r['label'], fontsize=5.8, fontweight='bold', color=ink,
                ha='center', va='center', zorder=7,
                bbox=dict(boxstyle='round,pad=0.16', fc=paper, ec=col, lw=0.95, alpha=0.94),
            )

        ax_map.set_ylim(-180, 180)
        ax_map.set_yticks([-180, -90, 0, 90, 180])
        ax_map.set_yticklabels(['−180°', '−90°', '0°', '+90°', '+180°'], fontsize=6.6, color=sub)
        ax_map.set_ylabel('Pocket wall azimuth θ (deg)', fontsize=7.4, color=ink)
        ax_map.tick_params(axis='x', labelbottom=False)
        for sp in ax_map.spines.values():
            sp.set_color(grid)

        ax_cb = fig.add_axes([0.618, gs_left[0].get_position(fig).y0, 0.011, gs_left[0].get_position(fig).height])
        cb = fig.colorbar(cf, cax=ax_cb, ticks=[2.0, 3.5, 5.0, 6.5, 8.0, 9.2])
        cb.set_label('Wall clearance r (Å)', fontsize=6.5, color=sub, labelpad=4)
        cb.ax.tick_params(labelsize=6.0, colors=sub)
        cb.outline.set_edgecolor(grid)
        fig.text(0.032, 0.858, 'a', fontsize=10.5, fontweight='bold', color=ink)
        fig.text(
            0.052, 0.858,
            'Unrolled 360° cylindrical pocket wall clearance & residue contact patches',
            fontsize=8.0, fontweight='bold', color=ink,
        )

        dot_handles = [
            Line2D([0], [0], marker='o', color='none', markerfacecolor=type_colour(c_theme, 'hydrogen_bonds'), ms=5.5, label='H-bond'),
            Line2D([0], [0], marker='o', color='none', markerfacecolor=type_colour(c_theme, 'water_bridges'), ms=5.5, label='Water'),
            Line2D([0], [0], marker='o', color='none', markerfacecolor=type_colour(c_theme, 'hydrophobic'), ms=5.5, label='Hydrophobic / π'),
            Line2D([0], [0], marker='o', color='none', markerfacecolor=type_colour(c_theme, 'ionic'), ms=5.5, label='Ionic / polar'),
        ]
        ax_map.legend(
            handles=dot_handles, loc='upper right', ncol=2, fontsize=5.6,
            frameon=True, facecolor=paper, edgecolor=grid, framealpha=0.92,
            handletextpad=0.3, columnspacing=0.7, borderpad=0.35, labelcolor=ink,
        )

        # Synchronized 1:1 Ligand Spine Chemical Rail below Panel a
        ax_lig.set_facecolor(card)
        lig_atoms = data['lig_atoms']
        s_lig, x_lig = data['s_lig'], data['x_lig']
        bonds = find_bonds(lig_atoms)
        for i, j in bonds:
            ax_lig.plot(
                [s_lig[i], s_lig[j]], [x_lig[i], x_lig[j]],
                color=ink, lw=1.8, solid_capstyle='round', zorder=4,
            )
        ecols = {'N': '#2563EB', 'O': '#DC2626', 'S': '#B45309', 'F': '#00A087', 'CL': '#00A087', 'P': '#C2410C'}
        lig_charges = getattr(mapper, 'ligand_charges', None)
        for i, a in enumerate(lig_atoms):
            el = _element(a)
            lbl, is_chg = atom_display_label(a, ligand_charges=lig_charges, fmt='mpl')
            if el != 'C' or is_chg:
                ecol = ecols.get(el, ink)
                ax_lig.scatter([s_lig[i]], [x_lig[i]], s=62 if is_chg else 48, color=paper, ec=ecol, lw=1.0, zorder=5)
                ax_lig.text(
                    s_lig[i], x_lig[i], lbl, fontsize=5.2 if is_chg else 5.4,
                    fontweight='bold', color=ecol, ha='center', va='center', zorder=6,
                )
        ax_lig.set_xlim(0.0, L)
        y_pad = max(2.2, float(np.abs(x_lig).max()) + 0.9)
        ax_lig.set_ylim(-y_pad, y_pad)
        ax_lig.set_yticks([])
        ax_lig.set_xlabel('Curvilinear ligand spine position s (Å)   [Deep Floor 0 Å  →  Solvent Mouth]', fontsize=7.4, color=ink)
        ax_lig.tick_params(axis='x', labelsize=6.6, colors=sub)
        ax_lig.text(
            0.015, 0.82, '1:1 aligned ligand spine projection',
            transform=ax_lig.transAxes, fontsize=6.2, fontweight='bold', color=sub,
        )
        for sp in ax_lig.spines.values():
            sp.set_color(grid)

        # Panel b: Radial pinch & channel width profile
        ax_pinch.fill_between(s_grid, r_min_curve, r_max_curve, color=teal, alpha=0.14, label='Min–max radial span')
        ax_pinch.plot(s_grid, r_min_curve, color=navy, lw=1.8, label=r'Tightest wall $r_{\mathrm{min}}(s)$')
        ax_pinch.plot(s_grid, r_med_curve, color=teal, lw=1.3, ls='--', label=r'Median wall $r_{\mathrm{med}}(s)$')
        ax_pinch.scatter([s_grid[pinch_idx]], [r_min_curve[pinch_idx]], s=42, color=red, zorder=6)
        ax_pinch.annotate(
            f"Pinch {r_min_curve[pinch_idx]:.1f} Å",
            xy=(s_grid[pinch_idx], r_min_curve[pinch_idx]),
            xytext=(min(max(1.0, L - 3.6), s_grid[pinch_idx] + 1.6), min(8.6, r_min_curve[pinch_idx] + 1.85)),
            fontsize=6.2, fontweight='bold', color=red,
            arrowprops=dict(arrowstyle='->', color=red, lw=0.85),
        )
        ax_pinch.set_xlim(0, L)
        ax_pinch.set_ylim(1.2, 9.8)
        ax_pinch.set_xlabel('Spine position s (Å)', fontsize=7.0, color=sub)
        ax_pinch.set_ylabel('Clearance (Å)', fontsize=7.0, color=sub)
        ax_pinch.tick_params(labelsize=6.4, colors=sub)
        ax_pinch.grid(True, color=grid, lw=0.5)
        ax_pinch.spines['top'].set_visible(False)
        ax_pinch.spines['right'].set_visible(False)
        ax_pinch.spines['left'].set_color(grid)
        ax_pinch.spines['bottom'].set_color(grid)
        ax_pinch.legend(loc='upper left', fontsize=5.7, frameon=True, facecolor=paper, edgecolor=grid, labelcolor=ink)
        ax_pinch.text(-0.18, 1.07, 'b', transform=ax_pinch.transAxes, fontsize=10.5, fontweight='bold', color=ink)
        ax_pinch.text(-0.08, 1.07, 'Radial pinch & channel corridor', transform=ax_pinch.transAxes, fontsize=7.8, fontweight='bold', color=ink)

        # Panel c: 360° Polar cross-section at Deep / Mid / Mouth
        ns = len(s_grid)
        th_rad = np.radians(np.append(th_grid, th_grid[0]))
        for frac, lbl, col, ls in (
            (0.20, 'Deep floor', navy, '-'),
            (0.50, 'Mid-pocket', teal, '-'),
            (0.82, 'Solvent mouth', gold, '--'),
        ):
            j_sl = int(frac * (ns - 1))
            rv = np.append(R_sm[:, j_sl], R_sm[0, j_sl])
            ax_polar.plot(th_rad, rv, color=col, lw=1.6, ls=ls, label=lbl)
            ax_polar.fill(th_rad, rv, color=col, alpha=0.07)
        ax_polar.set_ylim(0, 9.6)
        ax_polar.set_yticks([3, 6, 9])
        ax_polar.set_yticklabels(
            ['3 Å', '6 Å', '9 Å'], fontsize=5.5, color=sub,
            bbox=dict(boxstyle='round,pad=0.08', fc=paper, ec='none', alpha=0.78),
        )
        ax_polar.set_rlabel_position(62)
        ax_polar.tick_params(axis='x', labelsize=5.8, colors=sub, pad=2)
        ax_polar.grid(color=grid, lw=0.6)
        ax_polar.spines['polar'].set_color(grid)
        ax_polar.legend(
            loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=3,
            fontsize=5.6, frameon=False, handlelength=1.4, columnspacing=0.9, labelcolor=ink,
        )
        fig.text(0.695, 0.482, 'c', fontsize=10.5, fontweight='bold', color=ink)
        fig.text(0.715, 0.482, 'Cross-section slot vs. tube profile', fontsize=7.8, fontweight='bold', color=ink)

        os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)
        fig.savefig(output_file, dpi=dpi, facecolor=paper)
        plt.close(fig)

    if interactive:
        html_path = os.path.splitext(output_file)[0] + '.html'
        _write_origami_html(html_path, data, mapper)

    logger.info(
        f"Pocket Origami saved to {output_file} "
        f"(spine {L:.1f} Å, pinch {data['pinch_clearance_A']:.2f} Å at s={data['pinch_s_A']:.1f} Å)"
    )
    return output_file
