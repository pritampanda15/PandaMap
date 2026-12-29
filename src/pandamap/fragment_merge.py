"""
FBDD Fragment Merging & Linker-Vector Blueprint (``--compare frag2.pdb --merge``,
``analyze_fragment_merge``, ``draw_fragment_merge``).

Zero extra dependencies (pure NumPy + Matplotlib + BioPython). Aligns two
co-crystal or docked fragment complexes via shared protein Cα Kabsch SVD and:
  a) Projects both fragments in their exact 3D relative pocket frame, flagging
     overlapping **merge core junctions** (<= 1.5 A) and computing steric-clear
     **synthetic linker vectors** (2.2–4.8 A, protein clearance >= 2.6 A).
  b) Compares fragment binding energies (|ΔE|) and Ligand Efficiencies (LE)
     against the estimated merged scaffold.
  c) Tabulates ranked merge / linker bridge atom pairs and contact synergy
     (unique Frag A vs. shared vs. unique Frag B) in a Nature booktabs table.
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
from matplotlib.patches import Circle

from .diagram import _element
from .energy_attribution import attribute_energies
from .figure_parts import NATURE_FONT_RC, apply_nature_typography, colours
from .ligand2d import find_bonds

logger = logging.getLogger("pandamap")

_NPG_RED = '#E64B35'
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


def analyze_fragment_merge(mapper_a, mapper_b, merge_cutoff=1.50,
                           linker_range=(2.20, 4.80), min_clearance=2.60):
    """
    Kabsch-align ``mapper_b`` onto ``mapper_a`` via shared protein Cα atoms and
    identify overlapping merge junctions, steric-clear synthetic linker vectors,
    residue contact synergy, and estimated merged Ligand Efficiency (LE).
    """
    for m in (mapper_a, mapper_b):
        if not getattr(m, 'interactions', None) or not any(m.interactions.values()):
            m.detect_interactions()

    lig_a = [a for a in mapper_a.ligand_atoms if _element(a) != 'H']
    lig_b = [a for a in mapper_b.ligand_atoms if _element(a) != 'H']
    if not lig_a or not lig_b:
        raise ValueError("Both complexes must contain heavy ligand atoms for fragment merge analysis.")

    # Align mapper_b onto mapper_a using shared protein Cα coordinates
    ca_a = {int(r.id[1]): r['CA'].coord for r in mapper_a.model.get_residues() if r.id[0] == ' ' and 'CA' in r}
    ca_b = {int(r.id[1]): r['CA'].coord for r in mapper_b.model.get_residues() if r.id[0] == ' ' and 'CA' in r}
    common = sorted(set(ca_a) & set(ca_b))

    xyz_a = np.array([a.coord for a in lig_a], dtype=float)
    raw_b = np.array([a.coord for a in lig_b], dtype=float)
    if len(common) >= 3:
        P = np.array([ca_b[k] for k in common], dtype=float)
        Q = np.array([ca_a[k] for k in common], dtype=float)
        Pm, Qm = P.mean(axis=0), Q.mean(axis=0)
        U, _, Vt = np.linalg.svd((P - Pm).T @ (Q - Qm))
        R = Vt.T @ np.diag([1.0, 1.0, -1.0 if np.linalg.det(Vt.T @ U.T) < 0 else 1.0]) @ U.T
        xyz_b = (raw_b - Pm) @ R.T + Qm
    else:
        xyz_b = raw_b

    prot_xyz = np.array([a.coord for a in mapper_a.protein_atoms if _element(a) != 'H'], dtype=float)
    dmat = np.linalg.norm(xyz_a[:, None, :] - xyz_b[None, :, :], axis=2)

    merge_pairs = []
    raw_links = []
    for i in range(len(lig_a)):
        for j in range(len(lig_b)):
            d = float(dmat[i, j])
            na, nb = lig_a[i].get_name().strip(), lig_b[j].get_name().strip()
            if d <= merge_cutoff:
                merge_pairs.append({
                    'atom_a': na, 'atom_b': nb, 'idx_a': i, 'idx_b': j, 'distance_A': round(d, 2),
                })
            elif linker_range[0] <= d <= linker_range[1]:
                mid = 0.5 * (xyz_a[i] + xyz_b[j])
                clr = float(np.min(np.linalg.norm(prot_xyz - mid, axis=1))) if len(prot_xyz) else 5.0
                if clr >= min_clearance:
                    n_lk = max(1, int(round((d - 1.4) / 1.35)))
                    raw_links.append({
                        'atom_a': na, 'atom_b': nb, 'idx_a': i, 'idx_b': j,
                        'distance_A': round(d, 2), 'clearance_A': round(clr, 2),
                        'suggested_linker_atoms': n_lk,
                    })

    merge_pairs.sort(key=lambda r: r['distance_A'])
    raw_links.sort(key=lambda r: (-r['clearance_A'], abs(r['distance_A'] - 3.2)))
    chosen_links, used_idx = [], set()
    for rec in raw_links:
        if rec['idx_a'] not in used_idx and (rec['idx_b'] + 10_000) not in used_idx:
            chosen_links.append(rec)
            used_idx.add(rec['idx_a'])
            used_idx.add(rec['idx_b'] + 10_000)
        if len(chosen_links) == 5:
            break

    # Residue contact synergy & Ligand Efficiency estimates
    res_a = {f"{r[0].strip().capitalize()}{r[1]}" for r in mapper_a.interacting_residues}
    res_b = {f"{r[0].strip().capitalize()}{r[1]}" for r in mapper_b.interacting_residues}
    only_a = sorted(res_a - res_b)
    shared = sorted(res_a & res_b)
    only_b = sorted(res_b - res_a)

    try:
        de_a = abs(float(attribute_energies(mapper_a)['totals']['total']))
    except Exception:
        de_a = float(len(res_a))
    try:
        de_b = abs(float(attribute_energies(mapper_b)['totals']['total']))
    except Exception:
        de_b = float(len(res_b))

    n_overlap = len({p['idx_a'] for p in merge_pairs})
    n_added_link = 0 if merge_pairs else (chosen_links[0]['suggested_linker_atoms'] if chosen_links else 2)
    est_merged_de = de_a + de_b - 0.35 * min(de_a, de_b) * (len(shared) / max(1, len(res_a | res_b)))
    n_merged_ha = max(1, len(lig_a) + len(lig_b) - n_overlap + n_added_link)
    le_a = de_a / len(lig_a)
    le_b = de_b / len(lig_b)
    le_merged = est_merged_de / n_merged_ha

    joint = np.vstack([xyz_a, xyz_b])
    jc = joint.mean(axis=0)
    _, _, vt = np.linalg.svd(joint - jc)
    basis = vt[:2]
    p2_a = (xyz_a - jc) @ basis.T
    p2_b = (xyz_b - jc) @ basis.T

    return {
        'frag_a_name': mapper_a.ligand_residue.resname.strip() if mapper_a.ligand_residue else 'FRGA',
        'frag_b_name': mapper_b.ligand_residue.resname.strip() if mapper_b.ligand_residue else 'FRGB',
        'n_heavy_a': len(lig_a),
        'n_heavy_b': len(lig_b),
        'n_heavy_merged_est': n_merged_ha,
        'de_a': round(de_a, 2),
        'de_b': round(de_b, 2),
        'de_merged_est': round(est_merged_de, 2),
        'le_a': round(le_a, 2),
        'le_b': round(le_b, 2),
        'le_merged_est': round(le_merged, 2),
        'min_fragment_distance_A': round(float(dmat.min()), 2),
        'merge_pairs': merge_pairs[:5],
        'linker_vectors': chosen_links,
        'only_a_residues': only_a,
        'shared_residues': shared,
        'only_b_residues': only_b,
        '_lig_a': lig_a,
        '_lig_b': lig_b,
        '_p2_a': p2_a,
        '_p2_b': p2_b,
        '_bonds_a': find_bonds(lig_a),
        '_bonds_b': find_bonds(lig_b),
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


def _draw_booktabs(ax, rows, pal, header=('FBDD merge / link vector', 'Geometry')):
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


def _write_merge_html(path, info, labels):
    l_rows = ''.join(
        f"<tr><td><b>{_html.escape(v['atom_a'])} – {_html.escape(v['atom_b'])}</b></td>"
        f"<td>{v['distance_A']:.2f} Å</td><td>{v['clearance_A']:.2f} Å</td>"
        f"<td>~{v['suggested_linker_atoms']}–{v['suggested_linker_atoms']+1} HA</td></tr>"
        for v in info['linker_vectors']
    ) or "<tr><td colspan=4>No steric-clear linker vectors in 2.2–4.8 Å window</td></tr>"
    doc = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<title>PandaMap Fragment Merge — {_html.escape(labels[0])} + {_html.escape(labels[1])}</title>
<style>body{{font-family:Helvetica,Arial,sans-serif;margin:28px auto;max-width:840px;color:#222}}
h1{{font-size:18px}} table{{width:100%;border-collapse:collapse;font-size:13px;margin-top:12px}}
th,td{{text-align:left;padding:6px 8px;border-bottom:1px solid #e5e7eb}} th{{border-top:1.5px solid #222;border-bottom:1px solid #424242}}
</style></head><body>
<h1>FBDD Fragment Merging &amp; Linker Blueprint: {_html.escape(labels[0])} + {_html.escape(labels[1])}</h1>
<p><b>Frag A:</b> {info['n_heavy_a']} HA (|ΔE| {info['de_a']:.1f}, LE {info['le_a']:.2f}) |
<b>Frag B:</b> {info['n_heavy_b']} HA (|ΔE| {info['de_b']:.1f}, LE {info['le_b']:.2f}) |
<b>Est. Merged:</b> {info['n_heavy_merged_est']} HA (LE {info['le_merged_est']:.2f})</p>
<table><thead><tr><th>Bridge Pair</th><th>Distance</th><th>Pocket Clearance</th><th>Suggested Linker</th></tr></thead>
<tbody>{l_rows}</tbody></table></body></html>"""
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(doc)
    return path


def draw_fragment_merge(mapper_a, mapper_b, output_file='fragment_merge.png',
                        labels=None, dpi=300, title=None, theme=None, interactive=True):
    """Draw the Nature 183 mm FBDD Fragment Merging & Linker-Vector Blueprint."""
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
        'red': '#F06A57' if dark else _NPG_RED,
        'teal': '#22C7AA' if dark else _NPG_TEAL,
        'merge_wash': '#F39B7F2E' if dark else '#F39B7F26',
    }

    info = analyze_fragment_merge(mapper_a, mapper_b)
    if labels is None:
        la = os.path.splitext(os.path.basename(mapper_a.structure_file))[0].upper()
        lb = os.path.splitext(os.path.basename(mapper_b.structure_file))[0].upper()
        labels = (la, lb)

    lig_a, lig_b = info['_lig_a'], info['_lig_b']
    p2_a, p2_b = info['_p2_a'], info['_p2_b']
    bonds_a, bonds_b = info['_bonds_a'], info['_bonds_b']

    with plt.rc_context(_NATURE_RC):
        fig = plt.figure(figsize=(7.20, 4.35), facecolor=paper)
        gs = GridSpec(2, 2, figure=fig, width_ratios=[1.38, 1.0], height_ratios=[1.06, 1.0],
                      left=0.032, right=0.968, top=0.850, bottom=0.095, wspace=0.18, hspace=0.36)
        ax_a = fig.add_subplot(gs[:, 0])
        ax_b = fig.add_subplot(gs[0, 1])
        ax_c = fig.add_subplot(gs[1, 1])

        main_title = title or (
            f"FBDD fragment merging & linker blueprint: "
            f"{labels[0]} ({info['frag_a_name']}) + {labels[1]} ({info['frag_b_name']})"
        )
        sub = (
            f"Frag A: {info['n_heavy_a']} HA (LE {info['le_a']:.2f})  ·  "
            f"Frag B: {info['n_heavy_b']} HA (LE {info['le_b']:.2f})  ·  "
            f"Shared pocket res: {len(info['shared_residues'])}  ·  "
            f"Est. merged LE = {info['le_merged_est']:.2f}"
        )
        fig.text(0.032, 0.955, main_title, fontsize=7.6, fontweight='bold', color=pal['ink'], va='center')
        fig.text(0.032, 0.924, sub, fontsize=5.8, color=pal['charcoal'], va='center')
        fig.add_artist(Line2D([0.032, 0.968], [0.903, 0.903], transform=fig.transFigure,
                              color=pal['rule_mid'], lw=0.55))

        # ---- Panel a: 3D-Aligned Dual-Fragment Overlay & Linker Vectors ----
        ax_a.set_facecolor(paper)
        ax_a.set_aspect('equal')
        ax_a.axis('off')

        for i, j in bonds_a:
            ax_a.plot([p2_a[i, 0], p2_a[j, 0]], [p2_a[i, 1], p2_a[j, 1]],
                      color=pal['navy'], lw=1.75, solid_capstyle='round', zorder=4)
        lbl_placed = []
        for i, a in enumerate(lig_a):
            el = _element(a)
            ax_a.scatter([p2_a[i, 0]], [p2_a[i, 1]], s=28 if el != 'C' else 14,
                         fc=paper if el != 'C' else pal['navy'], ec=pal['navy'], lw=0.9, zorder=5)
            if el != 'C':
                px, py = float(p2_a[i, 0]), float(p2_a[i, 1]) + 0.36
                if all(math.hypot(px - ox, py - oy) > 0.72 for ox, oy in lbl_placed):
                    lbl_placed.append((px, py))
                    ax_a.text(px, py, a.get_name().strip(), ha='center', va='bottom',
                              fontsize=4.9, fontweight='bold', color=pal['navy'], zorder=7)

        for i, j in bonds_b:
            ax_a.plot([p2_b[i, 0], p2_b[j, 0]], [p2_b[i, 1], p2_b[j, 1]],
                      color=pal['red'], lw=1.75, solid_capstyle='round', alpha=0.92, zorder=4.2)
        for i, a in enumerate(lig_b):
            el = _element(a)
            ax_a.scatter([p2_b[i, 0]], [p2_b[i, 1]], s=28 if el != 'C' else 14,
                         fc=paper if el != 'C' else pal['red'], ec=pal['red'], lw=0.9, zorder=5.2)
            if el != 'C':
                px, py = float(p2_b[i, 0]), float(p2_b[i, 1]) - 0.38
                if all(math.hypot(px - ox, py - oy) > 0.72 for ox, oy in lbl_placed):
                    lbl_placed.append((px, py))
                    ax_a.text(px, py, a.get_name().strip(), ha='center', va='top',
                              fontsize=4.9, fontweight='bold', color=pal['red'], zorder=7)

        if info['merge_pairs']:
            mp = info['merge_pairs'][0]
            mx, my = 0.5 * (p2_a[mp['idx_a']] + p2_b[mp['idx_b']])
            ax_a.add_patch(Circle((mx, my), 0.72, fc=pal['merge_wash'], ec=pal['red'], lw=1.0, ls='--', zorder=3))
            ax_a.annotate(f"Merge junction\n{mp['atom_a']}/{mp['atom_b']} ({mp['distance_A']:.2f} Å)",
                          xy=(mx, my + 0.65), xytext=(mx - 1.5, my + 2.65),
                          ha='center', va='center', fontsize=5.3, fontweight='bold', color=pal['red'],
                          bbox=dict(boxstyle='round,pad=0.18', fc=paper, ec=pal['red'], lw=0.7),
                          arrowprops=dict(arrowstyle='->', color=pal['red'], lw=0.85), zorder=9)

        if info['linker_vectors']:
            lv = info['linker_vectors'][0]
            pa, pb = p2_a[lv['idx_a']], p2_b[lv['idx_b']]
            ax_a.plot([pa[0], pb[0]], [pa[1], pb[1]], color=pal['teal'], lw=1.6, ls='--', zorder=6)
            ax_a.scatter([pa[0], pb[0]], [pa[1], pb[1]], s=46, fc=pal['teal'], ec=paper, lw=0.8, zorder=6.5)
            mid = 0.5 * (pa + pb)
            n_lk = lv['suggested_linker_atoms']
            ax_a.annotate(
                f"Linker #1: {lv['atom_a']}–{lv['atom_b']}\n"
                f"{lv['distance_A']:.2f} Å (~{n_lk}–{n_lk+1} HA, clr {lv['clearance_A']:.1f} Å)",
                xy=(mid[0], mid[1]), xytext=(mid[0] + 0.6, mid[1] - 2.65),
                ha='center', va='center', fontsize=5.2, fontweight='bold', color=pal['teal'],
                bbox=dict(boxstyle='round,pad=0.18', fc=paper, ec=pal['teal'], lw=0.7),
                arrowprops=dict(arrowstyle='->', color=pal['teal'], lw=0.85), zorder=9,
            )

        ca2, cb2 = p2_a.mean(axis=0), p2_b.mean(axis=0)
        sub_a = ', '.join(info['only_a_residues'][:2]) or 'Subsite A'
        sub_b = ', '.join(info['only_b_residues'][:2]) or 'Subsite B'
        ax_a.text(ca2[0] - 2.3, ca2[1] - 3.6, f"Frag A · {info['frag_a_name']} ({labels[0]})\n{sub_a}",
                  ha='center', va='center', fontsize=5.4, fontweight='bold', color=pal['navy'],
                  bbox=dict(boxstyle='round,pad=0.20', fc=paper, ec=pal['navy'], lw=0.7), zorder=8)
        ax_a.text(cb2[0] + 1.8, cb2[1] + 2.7, f"Frag B · {info['frag_b_name']} ({labels[1]})\n{sub_b}",
                  ha='center', va='center', fontsize=5.4, fontweight='bold', color=pal['red'],
                  bbox=dict(boxstyle='round,pad=0.20', fc=paper, ec=pal['red'], lw=0.7), zorder=8)

        all_2 = np.vstack([p2_a, p2_b])
        ax_a.set_xlim(all_2[:, 0].min() - 3.0, all_2[:, 0].max() + 2.8)
        ax_a.set_ylim(all_2[:, 1].min() - 3.8, all_2[:, 1].max() + 3.6)

        # ---- Panel b: Additive ΔE & Ligand Efficiency Bars ----
        _style_ax(ax_b, pal)
        cats = [f"Frag A\n({info['frag_a_name']})", f"Frag B\n({info['frag_b_name']})", "Merged\n(est.)"]
        vals = [info['de_a'], info['de_b'], info['de_merged_est']]
        les = [info['le_a'], info['le_b'], info['le_merged_est']]
        cols = [pal['navy'], pal['red'], pal['teal']]
        yp = np.arange(3)
        ax_b.barh(yp, vals, height=0.52, color=cols, alpha=0.92, zorder=3)
        ax_b.set_yticks(yp)
        ax_b.set_yticklabels(cats, fontsize=5.7, color=pal['ink'])
        ax_b.invert_yaxis()
        ax_b.set_xlim(0, max(1.0, max(vals) * 1.48))
        ax_b.set_xlabel('Binding energy |ΔE| (kcal/mol)', fontsize=5.9, color=pal['charcoal'], labelpad=2.5)
        for yi, v, le in zip(yp, vals, les):
            ax_b.text(v + max(0.1, max(vals) * 0.03), yi, f"−{v:.1f}  (LE {le:.2f})",
                      ha='left', va='center', fontsize=5.3, fontweight='bold', color=pal['charcoal'])

        # ---- Panel c: Merge & Linker Design Table ----
        rows = []
        if info['merge_pairs']:
            mp = info['merge_pairs'][0]
            rows.append(('Merge core overlap', f"{mp['atom_a']} / {mp['atom_b']} ({mp['distance_A']:.2f} Å)", pal['red'], True))
        for k_idx, lv in enumerate(info['linker_vectors'][:3], 1):
            rows.append((f"Linker vector #{k_idx}",
                         f"{lv['atom_a']}–{lv['atom_b']} · {lv['distance_A']:.2f} Å (clr {lv['clearance_A']:.1f} Å)",
                         pal['teal'] if k_idx == 1 else pal['ink'], k_idx == 1))
        rows.append(('Pocket contact split',
                     f"{len(info['only_a_residues'])} A · {len(info['shared_residues'])} shared · {len(info['only_b_residues'])} B",
                     pal['navy'], False))
        rows.append(('Merged size (est.)', f"{info['n_heavy_merged_est']} HA · LE {info['le_merged_est']:.2f}", pal['teal'], True))
        _draw_booktabs(ax_c, rows, pal)

        _stamp_headers(fig, [
            (ax_a, 'a', '3D-aligned fragment overlay & linker vectors'),
            (ax_b, 'b', 'Additive ΔE & ligand efficiency'),
            (ax_c, 'c', 'Merge / linker design table'),
        ], pal)
        leg = [
            Line2D([0], [0], color=pal['navy'], lw=1.6, label=f'Fragment A ({labels[0]})'),
            Line2D([0], [0], color=pal['red'], lw=1.6, label=f'Fragment B ({labels[1]})'),
            Line2D([0], [0], color=pal['teal'], lw=1.4, ls='--', label='Steric-clear linker vector'),
            Line2D([0], [0], marker='o', ls='', ms=5.0, mfc=pal['merge_wash'], mec=pal['red'], label='Merge overlap'),
        ]
        fig.legend(handles=leg, loc='lower center', bbox_to_anchor=(0.33, 0.014),
                   ncol=4, frameon=False, fontsize=5.4, handlelength=1.4,
                   columnspacing=1.0, labelcolor=pal['charcoal'])

        out_dir = os.path.dirname(os.path.abspath(output_file))
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        fig.savefig(output_file, dpi=dpi, facecolor=paper)
        plt.close(fig)

    if interactive and not output_file.lower().endswith('.html'):
        _write_merge_html(os.path.splitext(output_file)[0] + '.html', info, labels)
    logger.info(f"Fragment merge blueprint saved to {output_file}")
    return output_file
