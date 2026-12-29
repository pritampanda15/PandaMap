"""
Apo-to-Holo Induced-Fit & Cryptic Pocket Morph Map (``--compare apo.pdb --morph``,
``analyze_pocket_morph``, ``draw_pocket_morph``).

Zero extra dependencies (pure NumPy + Matplotlib + BioPython). Accepts either a
true ligand-free **apo** structure path (PDB / mmCIF / PDBQT), a BioPython
Structure/Model, or a second ``HybridProtLigMapper``, aligns the binding pocket
via Kabsch Cα SVD, and quantifies:
  a) 2D pocket displacement vector field around the holo ligand showing
     apo -> holo side-chain tip shifts and χ₁ rotamer flips (Δχ₁ >= 55°).
  b) Ranked backbone Cα vs. side-chain tip displacement lollipop chart.
  c) Nature booktabs induced-fit remodeling audit table.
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
from matplotlib.colors import to_rgb
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D

from .diagram import _element
from .figure_parts import NATURE_FONT_RC, apply_nature_typography, colours
from .ligand2d import find_bonds
from .structure_io import MultiFormatParser

logger = logging.getLogger("pandamap")

_NPG_RED = '#E64B35'
_NPG_BLUE = '#4DBBD5'
_NPG_TEAL = '#00A087'
_NPG_NAVY = '#3C5488'
_NPG_CHARCOAL = '#424242'

_NATURE_RC = {
    **NATURE_FONT_RC,
    'axes.linewidth': 0.65,
    'axes.edgecolor': _NPG_CHARCOAL,
    'xtick.major.width': 0.60,
    'ytick.major.width': 0.60,
    'xtick.major.size': 2.6,
    'ytick.major.size': 2.6,
    'xtick.labelsize': 5.7,
    'ytick.labelsize': 5.7,
}


def _is_dark(theme):
    c = colours(theme)
    rgb = to_rgb(c.get('paper', '#ffffff'))
    return (0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]) < 0.45


def _dihedral_deg(p0, p1, p2, p3):
    b0 = -(np.asarray(p1, float) - np.asarray(p0, float))
    b1 = np.asarray(p2, float) - np.asarray(p1, float)
    b2 = np.asarray(p3, float) - np.asarray(p2, float)
    n1 = float(np.linalg.norm(b1))
    if n1 < 1e-6:
        return 0.0
    b1 /= n1
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return math.degrees(math.atan2(float(np.dot(np.cross(b1, v), w)), float(np.dot(v, w))))


def _load_apo_model(apo_source):
    """Accept a HybridProtLigMapper, BioPython Structure/Model, or file path."""
    if hasattr(apo_source, 'model'):
        return apo_source.model
    if isinstance(apo_source, str):
        struct = MultiFormatParser().parse_structure(apo_source)
        return list(struct.get_models())[0]
    if hasattr(apo_source, 'get_models'):
        return list(apo_source.get_models())[0]
    return apo_source


def analyze_pocket_morph(holo_mapper, apo_source, pocket_radius=14.0, chi1_threshold=55.0):
    """
    Align ``apo_source`` onto ``holo_mapper`` using pocket Cα atoms via Kabsch
    SVD and compute per-residue backbone Cα shift, max side-chain tip shift,
    and Δχ₁ rotamer flips across contacting residues.
    """
    if not getattr(holo_mapper, 'interactions', None) or not any(holo_mapper.interactions.values()):
        holo_mapper.detect_interactions()

    apo_model = _load_apo_model(apo_source)

    # Index standard residues by (chain, resnum) and fallback (resnum,)
    apo_by_ch = {}
    apo_by_num = {}
    for ch in apo_model:
        for r in ch:
            if r.id[0] == ' ':
                apo_by_ch[(ch.id, int(r.id[1]))] = r
                apo_by_num.setdefault(int(r.id[1]), r)

    holo_by_ch = {}
    holo_by_num = {}
    for ch in holo_mapper.model:
        for r in ch:
            if r.id[0] == ' ':
                holo_by_ch[(ch.id, int(r.id[1]))] = r
                holo_by_num.setdefault(int(r.id[1]), r)

    lig_heavy = [a for a in holo_mapper.ligand_atoms if _element(a) != 'H']
    if not lig_heavy:
        raise ValueError("No ligand heavy atoms found in holo complex.")
    lig_xyz = np.array([a.coord for a in lig_heavy], dtype=float)
    lig_c = lig_xyz.mean(axis=0)

    def _find_apo_res(ch_id, rnum):
        return apo_by_ch.get((ch_id, rnum)) or apo_by_num.get(rnum)

    # Shared pocket Cα pairs within pocket_radius of holo ligand centroid
    pocket_pairs = []
    for (ch_id, rnum), hr in sorted(holo_by_ch.items()):
        ar = _find_apo_res(ch_id, rnum)
        if ar is not None and 'CA' in hr and 'CA' in ar:
            if float(np.linalg.norm(hr['CA'].coord - lig_c)) <= pocket_radius:
                pocket_pairs.append((ar, hr))
    # Fallback to all shared Cα atoms if pocket shell has < 3
    if len(pocket_pairs) < 3:
        pocket_pairs = [
            (ar, hr) for (ch_id, rnum), hr in sorted(holo_by_ch.items())
            for ar in (_find_apo_res(ch_id, rnum),)
            if ar is not None and 'CA' in hr and 'CA' in ar
        ]
    if len(pocket_pairs) < 3:
        raise ValueError("Fewer than 3 shared Cα residues between apo and holo structures.")

    P = np.array([ar['CA'].coord for ar, _ in pocket_pairs], dtype=float)
    Q = np.array([hr['CA'].coord for _, hr in pocket_pairs], dtype=float)
    Pm, Qm = P.mean(axis=0), Q.mean(axis=0)
    U, _, Vt = np.linalg.svd((P - Pm).T @ (Q - Qm))
    R = Vt.T @ np.diag([1.0, 1.0, -1.0 if np.linalg.det(Vt.T @ U.T) < 0 else 1.0]) @ U.T
    aligned_P = (P - Pm) @ R.T + Qm
    pocket_rmsd = float(np.sqrt(np.mean(np.sum((aligned_P - Q) ** 2, axis=1))))

    def _xform(xyz):
        return (np.asarray(xyz, dtype=float) - Pm) @ R.T + Qm

    # Measure displacements on all interacting holo residues plus any pocket
    # residue with a heavy atom within 5.5 A of the ligand (captures swinging
    # sidechains that move out of tight contact distance).
    target_pairs = []
    seen_t = set()
    for items in holo_mapper.interactions.values():
        for c in items:
            hr = c.get('protein_residue')
            if hr is None or hr.id[0] != ' ':
                continue
            ch_id = hr.get_parent().id if hr.get_parent() is not None else ''
            key = (ch_id, int(hr.id[1]))
            if key in seen_t:
                continue
            ar = _find_apo_res(ch_id, int(hr.id[1]))
            if ar is not None and 'CA' in hr and 'CA' in ar:
                seen_t.add(key)
                target_pairs.append((ar, hr))
    for ar, hr in pocket_pairs:
        ch_id = hr.get_parent().id if hr.get_parent() is not None else ''
        key = (ch_id, int(hr.id[1]))
        if key in seen_t:
            continue
        hr_xyz = np.array([a.coord for a in hr if _element(a) != 'H'], dtype=float)
        if len(hr_xyz) and float(np.min(np.linalg.norm(hr_xyz[:, None, :] - lig_xyz[None, :, :], axis=2))) <= 5.5:
            seen_t.add(key)
            target_pairs.append((ar, hr))
    if not target_pairs:
        target_pairs = pocket_pairs[:12]

    shifts = []
    for ar, hr in target_pairs:
        rn = int(hr.id[1])
        ca_apo = _xform(ar['CA'].coord)
        ca_holo = np.asarray(hr['CA'].coord, dtype=float)
        d_ca = float(np.linalg.norm(ca_holo - ca_apo))
        sc_names = [
            a.get_name().strip() for a in hr
            if a.get_name().strip() not in ('N', 'CA', 'C', 'O')
            and _element(a) != 'H' and a.get_name().strip() in ar
        ]
        if sc_names:
            d_sc, tip_nm = max(
                (float(np.linalg.norm(hr[nm].coord - _xform(ar[nm].coord))), nm)
                for nm in sc_names
            )
            tip_holo = np.asarray(hr[tip_nm].coord, dtype=float)
            v_disp = tip_holo - _xform(ar[tip_nm].coord)
        else:
            d_sc, tip_nm = d_ca, 'CA'
            tip_holo = ca_holo
            v_disp = ca_holo - ca_apo

        chi1_flip = False
        d_chi1 = 0.0
        g_atom = next((g for g in ('CG', 'CG1', 'OG', 'OG1', 'SG') if g in hr and g in ar), None)
        if g_atom and all(k in hr and k in ar for k in ('N', 'CA', 'CB')):
            c_a = _dihedral_deg(_xform(ar['N'].coord), _xform(ar['CA'].coord),
                                _xform(ar['CB'].coord), _xform(ar[g_atom].coord))
            c_h = _dihedral_deg(hr['N'].coord, hr['CA'].coord, hr['CB'].coord, hr[g_atom].coord)
            d_chi1 = abs((c_h - c_a + 180.0) % 360.0 - 180.0)
            chi1_flip = d_chi1 >= chi1_threshold

        shifts.append({
            'label': f"{hr.resname.strip().capitalize()}{rn}",
            'resnum': rn,
            'd_ca': round(d_ca, 2),
            'd_sc': round(d_sc, 2),
            'tip_atom': tip_nm,
            'd_chi1': round(d_chi1, 1),
            'flip': chi1_flip,
            'tip_holo': tip_holo,
            'v_disp': v_disp,
        })

    shifts.sort(key=lambda s: -s['d_sc'])
    _, _, vt_l = np.linalg.svd(lig_xyz - lig_c) if len(lig_heavy) >= 2 else (None, None, np.eye(3))
    basis = vt_l[:2]
    lig_2d = (lig_xyz - lig_c) @ basis.T

    return {
        'pocket_rmsd_A': round(pocket_rmsd, 2),
        'n_aligned_residues': len(pocket_pairs),
        'mean_ca_shift_A': round(float(np.mean([s['d_ca'] for s in shifts])), 2) if shifts else 0.0,
        'mean_sc_shift_A': round(float(np.mean([s['d_sc'] for s in shifts])), 2) if shifts else 0.0,
        'max_shift': shifts[0] if shifts else None,
        'n_rotamer_flips': sum(1 for s in shifts if s['flip']),
        'rotamer_flip_residues': [s['label'] for s in shifts if s['flip']],
        'shifts': shifts,
        '_lig_heavy': lig_heavy,
        '_lig_c': lig_c,
        '_basis': basis,
        '_lig_2d': lig_2d,
        '_bonds': find_bonds(lig_heavy),
    }


def _style_ax(ax, pal):
    ax.set_facecolor(pal['paper'])
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_color(pal['charcoal'])
    ax.spines['bottom'].set_color(pal['charcoal'])
    ax.spines['left'].set_linewidth(0.65)
    ax.spines['bottom'].set_linewidth(0.65)
    ax.tick_params(colors=pal['charcoal'], labelsize=5.7, width=0.60, length=2.6)


def _draw_booktabs(ax, rows, pal, header=('Induced-fit parameter', 'Measured')):
    ax.set_facecolor(pal['paper'])
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.axis('off')
    y_top, y_hdr, y_mid = 0.96, 0.87, 0.80
    n = max(1, len(rows))
    step = (y_mid - 0.08) / n
    y_bot = y_mid - n * step - 0.03
    ax.plot([0, 1], [y_top, y_top], color=pal['ink'], lw=0.85, clip_on=False)
    ax.text(0.01, y_hdr, header[0], ha='left', va='center', fontsize=5.8, fontweight='bold', color=pal['charcoal'])
    ax.text(0.99, y_hdr, header[1], ha='right', va='center', fontsize=5.8, fontweight='bold', color=pal['charcoal'])
    ax.plot([0, 1], [y_mid, y_mid], color=pal['rule_mid'], lw=0.55, clip_on=False)
    for idx, (k, v, col, bold) in enumerate(rows):
        yy = y_mid - (idx + 0.55) * step
        ax.text(0.01, yy, k, ha='left', va='center', fontsize=5.9, color=pal['charcoal'])
        ax.text(0.99, yy, v, ha='right', va='center', fontsize=5.9,
                color=col or pal['ink'], fontweight='bold' if bold else 'normal')
        if idx < n - 1:
            yr = y_mid - (idx + 1.04) * step
            ax.plot([0, 1], [yr, yr], color=pal['rule_faint'], lw=0.35)
    ax.plot([0, 1], [y_bot, y_bot], color=pal['ink'], lw=0.85, clip_on=False)


def _stamp_headers(fig, panels, pal):
    fig.canvas.draw()
    pos = [(ax, l, d, ax.get_position()) for ax, l, d in panels]
    top_y1 = max(bb.y1 for _, l, _, bb in pos if l in ('a', 'b'))
    for _, l, d, bb in pos:
        y_lbl = (top_y1 if l in ('a', 'b') else bb.y1) + 0.016
        fig.text(bb.x0, y_lbl, l, fontsize=8.0, fontweight='bold', color=pal['ink'], ha='left', va='bottom')
        fig.text(bb.x0 + 0.019, y_lbl, d, fontsize=6.5, color=pal['charcoal'], ha='left', va='bottom')


def _write_morph_html(path, info, labels):
    rows_h = ''.join(
        f"<tr><td><b>{_html.escape(s['label'])}</b></td><td>{s['d_ca']:.2f} Å</td>"
        f"<td>{s['d_sc']:.2f} Å ({_html.escape(s['tip_atom'])})</td>"
        f"<td>{s['d_chi1']:.1f}°{' (flip)' if s['flip'] else ''}</td></tr>"
        for s in info['shifts']
    )
    doc = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<title>PandaMap Pocket Morph — {_html.escape(labels[0])} → {_html.escape(labels[1])}</title>
<style>body{{font-family:Helvetica,Arial,sans-serif;margin:28px auto;max-width:840px;color:#222}}
h1{{font-size:18px}} table{{width:100%;border-collapse:collapse;font-size:13px;margin-top:12px}}
th,td{{text-align:left;padding:6px 8px;border-bottom:1px solid #e5e7eb}} th{{border-top:1.5px solid #222;border-bottom:1px solid #424242}}
</style></head><body>
<h1>Apo-to-Holo Induced-Fit Morph: {_html.escape(labels[0])} → {_html.escape(labels[1])}</h1>
<p><b>Pocket Cα RMSD:</b> {info['pocket_rmsd_A']:.2f} Å ({info['n_aligned_residues']} res) |
<b>Mean SC shift:</b> {info['mean_sc_shift_A']:.2f} Å | <b>χ1 flips:</b> {info['n_rotamer_flips']}</p>
<table><thead><tr><th>Residue</th><th>Backbone Cα Shift</th><th>Max Side-Chain Shift</th><th>Δχ1</th></tr></thead>
<tbody>{rows_h}</tbody></table></body></html>"""
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(doc)
    return path


def draw_pocket_morph(holo_mapper, apo_source, output_file='pocket_morph.png',
                      labels=None, dpi=300, title=None, theme=None, interactive=True):
    """Draw the Nature 183 mm Apo-to-Holo Induced-Fit Pocket Morph plate."""
    apply_nature_typography()
    dark = _is_dark(theme)
    paper = '#12151A' if dark else '#FFFFFF'
    pal = {
        'paper': paper,
        'ink': '#E5E7EB' if dark else '#222222',
        'charcoal': '#9CA3AF' if dark else _NPG_CHARCOAL,
        'rule_mid': '#374151' if dark else '#BFC5CE',
        'rule_faint': '#242B35' if dark else '#E6E9EE',
        'navy': '#7CA0DC' if dark else _NPG_NAVY,
        'teal': '#22C7AA' if dark else _NPG_TEAL,
        'red': '#F06A57' if dark else _NPG_RED,
    }

    info = analyze_pocket_morph(holo_mapper, apo_source)
    holo_name = os.path.splitext(os.path.basename(holo_mapper.structure_file))[0].upper()
    if labels is None:
        apo_name = (os.path.splitext(os.path.basename(apo_source))[0].upper()
                    if isinstance(apo_source, str)
                    else (os.path.splitext(os.path.basename(apo_source.structure_file))[0].upper()
                          if hasattr(apo_source, 'structure_file') else 'APO'))
        labels = (apo_name, holo_name)

    shifts = info['shifts']
    lig_heavy = info['_lig_heavy']
    lig_c = info['_lig_c']
    basis = info['_basis']
    lig_2d = info['_lig_2d']
    bonds = info['_bonds']
    max_s = info['max_shift']

    with plt.rc_context(_NATURE_RC):
        fig = plt.figure(figsize=(7.20, 4.35), facecolor=paper)
        gs = GridSpec(2, 2, figure=fig, width_ratios=[1.38, 1.0], height_ratios=[1.10, 1.0],
                      left=0.032, right=0.968, top=0.850, bottom=0.092, wspace=0.20, hspace=0.36)
        ax_a = fig.add_subplot(gs[:, 0])
        ax_b = fig.add_subplot(gs[0, 1])
        ax_c = fig.add_subplot(gs[1, 1])

        main_title = title or f"Apo-to-holo induced-fit pocket morph: {labels[0]} → {labels[1]}"
        max_txt = f"{max_s['label']} ({max_s['d_sc']:.2f} Å)" if max_s else 'N/A'
        sub = (f"Pocket Cα RMSD = {info['pocket_rmsd_A']:.2f} Å ({info['n_aligned_residues']} res)  ·  "
               f"Max side-chain shift: {max_txt}  ·  " + r"$\chi_1$" + f" flips: {info['n_rotamer_flips']}")
        fig.text(0.032, 0.955, main_title, fontsize=7.6, fontweight='bold', color=pal['ink'], va='center')
        fig.text(0.032, 0.924, sub, fontsize=5.8, color=pal['charcoal'], va='center')
        fig.add_artist(Line2D([0.032, 0.968], [0.903, 0.903], transform=fig.transFigure,
                              color=pal['rule_mid'], lw=0.55))

        # ---- Panel a: 2D Pocket Displacement Vector Field ----
        ax_a.set_facecolor(paper)
        ax_a.set_aspect('equal')
        ax_a.axis('off')
        for i, j in bonds:
            ax_a.plot([lig_2d[i, 0], lig_2d[j, 0]], [lig_2d[i, 1], lig_2d[j, 1]],
                      color=pal['ink'], lw=1.45, solid_capstyle='round', zorder=4)
        for i, a in enumerate(lig_heavy):
            el = _element(a)
            if el != 'C':
                ec = pal['navy'] if el == 'N' else pal['red']
                ax_a.scatter([lig_2d[i, 0]], [lig_2d[i, 1]], s=24, fc=paper, ec=ec, lw=0.95, zorder=5)

        shown = shifts[:10]
        pts_res = []
        for s in shown:
            p2 = (s['tip_holo'] - lig_c) @ basis.T
            d2 = s['v_disp'] @ basis.T
            rad = float(np.linalg.norm(p2)) or 1.0
            sc = max(1.0, 5.2 / rad) if rad < 5.2 else 1.0
            pts_res.append((p2[0] * sc, p2[1] * sc, d2, s))

        coords = np.array([[p[0], p[1]] for p in pts_res], dtype=float) if pts_res else np.zeros((0, 2))
        for _ in range(60):
            for i in range(len(coords)):
                for j in range(i + 1, len(coords)):
                    dx = coords[j, 0] - coords[i, 0]
                    dy = coords[j, 1] - coords[i, 1]
                    if abs(dx) < 3.4 and abs(dy) < 1.55:
                        py_push = 0.5 * (1.58 - abs(dy)) * (1.0 if dy >= 0 else -1.0)
                        px_push = 0.15 * (3.4 - abs(dx)) * (1.0 if dx >= 0 else -1.0)
                        coords[i, 1] -= py_push
                        coords[j, 1] += py_push
                        coords[i, 0] -= px_push
                        coords[j, 0] += px_push

        for (px, py), (_, _, d2, s) in zip(coords, pts_res):
            col = pal['red'] if (s['flip'] or s['d_sc'] >= 1.5) else (pal['teal'] if s['d_sc'] >= 0.7 else pal['navy'])
            dn = float(np.linalg.norm(d2))
            if dn > 0.08:
                vec = d2 / dn * min(1.85, max(0.55, s['d_sc'] * 0.95))
                ax_a.annotate('', xy=(px, py), xytext=(px - vec[0], py - vec[1]),
                              arrowprops=dict(arrowstyle='->', color=col, lw=1.35, mutation_scale=8), zorder=6)
                ax_a.scatter([px - vec[0]], [py - vec[1]], s=16, fc=paper, ec=col, lw=0.85, zorder=5)
            ax_a.scatter([px], [py], s=32, fc=col, ec=paper, lw=0.7, zorder=7)
            tag = f"{s['label']} ({s['d_sc']:.1f} Å)" + (" *" if s['flip'] else "")
            ax_a.text(px, py + 0.50, tag, ha='center', va='bottom', fontsize=5.3,
                      fontweight='bold' if (s['flip'] or s['d_sc'] >= 1.2) else 'normal',
                      color=col if s['flip'] else pal['ink'], zorder=8,
                      bbox=dict(boxstyle='round,pad=0.14', fc=paper, ec=col, lw=0.60, alpha=0.95))

        all_x = np.concatenate([lig_2d[:, 0], coords[:, 0]]) if len(coords) else lig_2d[:, 0]
        all_y = np.concatenate([lig_2d[:, 1], coords[:, 1]]) if len(coords) else lig_2d[:, 1]
        ax_a.set_xlim(all_x.min() - 2.6, all_x.max() + 2.6)
        ax_a.set_ylim(all_y.min() - 2.0, all_y.max() + 2.4)

        # ---- Panel b: Backbone vs Side-Chain Lollipop Chart ----
        _style_ax(ax_b, pal)
        top6 = shifts[:6]
        if top6:
            yp = np.arange(len(top6))
            for i, s in enumerate(top6):
                ax_b.plot([s['d_ca'], s['d_sc']], [i, i], color=pal['rule_mid'], lw=1.2, zorder=2)
            ax_b.scatter([s['d_ca'] for s in top6], yp, s=28, fc=pal['navy'], ec=paper, lw=0.6, zorder=4, label='Backbone Cα')
            ax_b.scatter([s['d_sc'] for s in top6], yp, s=36, fc=pal['red'], ec=paper, lw=0.6, zorder=5, label='Side-chain tip')
            ax_b.set_yticks(yp)
            ax_b.set_yticklabels([s['label'] for s in top6], fontsize=5.7, color=pal['ink'])
            ax_b.invert_yaxis()
            ax_b.set_xlim(0, max(1.0, max(s['d_sc'] for s in top6) * 1.42))
            ax_b.set_ylim(len(top6) - 0.35, -0.75)
            for i, s in enumerate(top6):
                sfx = r" ($\chi_1$)" if s['flip'] else ""
                ax_b.text(s['d_sc'] + 0.08, i, f"{s['d_sc']:.2f} Å{sfx}", ha='left', va='center',
                          fontsize=5.2, color=pal['red'] if s['flip'] else pal['charcoal'])
            ax_b.legend(loc='lower right', frameon=False, fontsize=5.2,
                        handletextpad=0.3, borderaxespad=0.3, labelcolor=pal['charcoal'])
        ax_b.set_xlabel('Apo → holo displacement Δr (Å)', fontsize=5.9, color=pal['charcoal'], labelpad=2.5)

        # ---- Panel c: Induced-Fit Booktabs Table ----
        flip_names = ', '.join(info['rotamer_flip_residues'][:3]) or 'None ≥ 55°'
        impl = 'Flexible SC needed' if (max_s and max_s['d_sc'] >= 1.2) else 'Rigid-compatible'
        rows = [
            ('Pocket Cα RMSD', f"{info['pocket_rmsd_A']:.2f} Å ({info['n_aligned_residues']} res)", pal['navy'], True),
            ('Mean backbone Cα shift', f"{info['mean_ca_shift_A']:.2f} Å", pal['ink'], False),
            ('Mean side-chain tip shift', f"{info['mean_sc_shift_A']:.2f} Å", pal['red'], True),
            ('Largest rearrangement', max_txt, pal['red'], True),
            (r'Rotamer flips ($\Delta\chi_1 \geq 55^\circ$)', f"{info['n_rotamer_flips']} ({flip_names})",
             pal['teal'] if info['n_rotamer_flips'] == 0 else pal['red'], True),
            ('Docking implication', impl, pal['navy'], False),
        ]
        _draw_booktabs(ax_c, rows, pal)

        _stamp_headers(fig, [
            (ax_a, 'a', 'Apo → holo pocket displacement vector field'),
            (ax_b, 'b', 'Backbone vs. side-chain shift'),
            (ax_c, 'c', 'Induced-fit remodeling audit'),
        ], pal)
        leg = [
            Line2D([0], [0], marker='o', ls='', ms=4.5, mfc=paper, mec=pal['charcoal'], label='Apo position'),
            Line2D([0], [0], marker='o', ls='', ms=5.0, mfc=pal['red'], mec='none', label=r'Holo shift ≥1.5 Å / $\chi_1$ flip (*)'),
            Line2D([0], [0], marker='o', ls='', ms=5.0, mfc=pal['teal'], mec='none', label='Moderate (0.7–1.5 Å)'),
            Line2D([0], [0], marker='o', ls='', ms=5.0, mfc=pal['navy'], mec='none', label='Rigid (<0.7 Å)'),
        ]
        fig.legend(handles=leg, loc='lower center', bbox_to_anchor=(0.33, 0.014),
                   ncol=4, frameon=False, fontsize=5.3, handlelength=1.2,
                   columnspacing=1.0, labelcolor=pal['charcoal'])

        out_dir = os.path.dirname(os.path.abspath(output_file))
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        fig.savefig(output_file, dpi=dpi, facecolor=paper)
        plt.close(fig)

    if interactive and not output_file.lower().endswith('.html'):
        _write_morph_html(os.path.splitext(output_file)[0] + '.html', info, labels)
    logger.info(f"Pocket morph map saved to {output_file}")
    return output_file
