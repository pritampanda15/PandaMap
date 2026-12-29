"""
Molecular Glue & PROTAC Ternary Interface Map (``--diagrams ternary``,
``analyze_ternary_interface``, ``draw_ternary_map``).

Zero extra dependencies (pure NumPy + Matplotlib + BioPython). Automatically
separates multi-chain ternary complexes (PROTACs such as Brd4–MZ1–VHL 5T35,
molecular glues such as CRBN–CC885–GSPT1, or dimeric interfaces) into:
  a) Split-hemisphere interface schematic (Chain 1 left in NPG Navy, Chain 2
     right in NPG Teal, ligand partitioned into Chain-1 binder / linker /
     Chain-2 binder, plus direct de novo induced PPI bridge arcs in NPG Red).
  b) Cooperativity energy decomposition (Chain 1–ligand ΔE, Chain 2–ligand ΔE,
     direct induced PPI ΔE).
  c) Nature booktabs ternary interface & cooperativity audit table.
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
from matplotlib.patches import Circle, FancyArrowPatch, Wedge
from Bio.PDB import NeighborSearch

from .diagram import _PRIORITY, _element
from .energy_attribution import attribute_energies
from .figure_parts import NATURE_FONT_RC, apply_nature_typography, colours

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
    'xtick.labelsize': 5.8,
    'ytick.labelsize': 5.8,
}


def _is_dark(theme):
    c = colours(theme)
    rgb = to_rgb(c.get('paper', '#ffffff'))
    return (0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]) < 0.45


def _fmt_res(res):
    return f"{res.resname.strip().capitalize()}{res.id[1]}"


def analyze_ternary_interface(mapper, ppi_cutoff=4.0):
    """
    Analyze a multi-chain ternary (PROTAC / molecular glue / dimer) interface
    around the ligand in ``mapper``.
    """
    if not getattr(mapper, 'interactions', None) or not any(mapper.interactions.values()):
        mapper.detect_interactions()

    res_by_chain = {}
    for itype, items in sorted(mapper.interactions.items(),
                               key=lambda kv: _PRIORITY.get(kv[0], 99)):
        for c in items:
            res = c.get('protein_residue')
            if res is None:
                continue
            ch = res.get_parent().id if res.get_parent() is not None else ''
            rk = (res.resname.strip().capitalize(), int(res.id[1]))
            bucket = res_by_chain.setdefault(ch, {})
            if rk not in bucket:
                bucket[rk] = {
                    'label': f"{rk[0]}{rk[1]}",
                    'resnum': rk[1],
                    'itype': itype,
                    'distance': round(float(c['distance']), 2),
                    'residue': res,
                }

    ranked_chains = sorted(res_by_chain.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    if len(ranked_chains) < 2:
        return {
            'is_ternary': False,
            'chains_found': [k for k, _ in ranked_chains],
        }

    ch1, map1 = ranked_chains[0]
    ch2, map2 = ranked_chains[1]
    # Keep deterministic alphabetical ordering (e.g. A on left, D on right)
    if ch1 > ch2:
        ch1, map1, ch2, map2 = ch2, map2, ch1, map1

    # Per-chain interaction energy from AtomicDockExplain
    de_chain = {ch1: 0.0, ch2: 0.0}
    try:
        attr = attribute_energies(mapper)
        # Match residue entries by chain + resnum (with fallback to resnum membership)
        rnums1 = {v['resnum'] for v in map1.values()}
        rnums2 = {v['resnum'] for v in map2.values()}
        for r in attr['residues']:
            val = float(r.get('total', 0.0))
            ch_r = r.get('chain', '')
            parts = str(r.get('label', '')).split()
            if not ch_r and len(parts) >= 3:
                ch_r = parts[-1]
            if ch_r in de_chain:
                de_chain[ch_r] += val
            else:
                rn = int(r.get('resnum', parts[1] if len(parts) >= 2 and parts[1].lstrip('-').isdigit() else -999))
                if rn in rnums1 and rn not in rnums2:
                    de_chain[ch1] += val
                elif rn in rnums2 and rn not in rnums1:
                    de_chain[ch2] += val
    except Exception:
        pass

    # Partition ligand heavy atoms by proximity to Chain 1 vs Chain 2
    heavy_lig = [a for a in mapper.ligand_atoms if _element(a) != 'H']
    ch1_atoms = [a for a in mapper.protein_atoms
                 if a.get_parent() is not None and a.get_parent().get_parent().id == ch1 and _element(a) != 'H']
    ch2_atoms = [a for a in mapper.protein_atoms
                 if a.get_parent() is not None and a.get_parent().get_parent().id == ch2 and _element(a) != 'H']
    c1_xyz = np.array([a.coord for a in ch1_atoms], dtype=float)
    c2_xyz = np.array([a.coord for a in ch2_atoms], dtype=float)
    n_part1 = n_linker = n_part2 = 0
    for la in heavy_lig:
        d1 = float(np.min(np.linalg.norm(c1_xyz - la.coord, axis=1)))
        d2 = float(np.min(np.linalg.norm(c2_xyz - la.coord, axis=1)))
        if d1 + 1.0 < d2:
            n_part1 += 1
        elif d2 + 1.0 < d1:
            n_part2 += 1
        else:
            n_linker += 1

    # Direct de novo induced PPI contacts between Chain 1 and Chain 2
    ns2 = NeighborSearch(ch2_atoms)
    ppi_pairs = {}
    for a1 in ch1_atoms:
        for a2 in ns2.search(a1.coord, ppi_cutoff):
            dist = float(a1 - a2)
            r1, r2 = a1.get_parent(), a2.get_parent()
            el1, el2 = _element(a1), _element(a2)
            kind = 'polar' if (el1 in ('N', 'O') and el2 in ('N', 'O') and dist <= 3.5) else 'vdw'
            if kind == 'vdw' and dist > 3.9:
                continue
            key = (_fmt_res(r1), _fmt_res(r2))
            prev = ppi_pairs.get(key)
            if prev is None or (kind == 'polar' and prev[1] != 'polar') or dist < prev[0]:
                ppi_pairs[key] = (round(dist, 2), kind)

    ppi_list = [
        {'res1': k[0], 'res2': k[1], 'distance': v[0], 'kind': v[1]}
        for k, v in sorted(ppi_pairs.items(), key=lambda kv: (0 if kv[1][1] == 'polar' else 1, kv[1][0]))
    ]
    n_ppi_polar = sum(1 for p in ppi_list if p['kind'] == 'polar')
    n_ppi_total = len(ppi_list)
    de_ppi = round(-(n_ppi_polar * 1.45 + (n_ppi_total - n_ppi_polar) * 0.42), 2)

    tot_mag = abs(de_chain[ch1]) + abs(de_chain[ch2]) + abs(de_ppi)
    coop_share = round(100.0 * abs(de_ppi) / max(0.1, tot_mag), 1)

    res1_top = sorted(map1.values(), key=lambda v: (_PRIORITY.get(v['itype'], 99), v['distance']))
    res2_top = sorted(map2.values(), key=lambda v: (_PRIORITY.get(v['itype'], 99), v['distance']))

    return {
        'is_ternary': True,
        'chain1': ch1,
        'chain2': ch2,
        'chain1_residues': res1_top,
        'chain2_residues': res2_top,
        'de_chain1': round(de_chain[ch1], 2),
        'de_chain2': round(de_chain[ch2], 2),
        'de_ppi': de_ppi,
        'cooperativity_share_pct': coop_share,
        'ligand_split': {'chain1_atoms': n_part1, 'linker_atoms': n_linker, 'chain2_atoms': n_part2},
        'ppi_pairs': ppi_list,
        'n_ppi_total': n_ppi_total,
        'n_ppi_polar': n_ppi_polar,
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


def _draw_booktabs(ax, rows, pal, header=('Parameter', 'Measured')):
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


def _write_ternary_html(path, info, mapper):
    lig = mapper.ligand_residue.resname.strip() if mapper.ligand_residue else 'LIG'
    stem = os.path.splitext(os.path.basename(mapper.structure_file))[0]
    ppi_rows = ''.join(
        f"<tr><td><b>{_html.escape(p['res1'])}</b></td><td><b>{_html.escape(p['res2'])}</b></td>"
        f"<td>{p['distance']:.2f} Å</td><td>{_html.escape(p['kind'])}</td></tr>"
        for p in info['ppi_pairs'][:20]
    ) or "<tr><td colspan=4>No direct PPI contacts ≤ 4.0 Å</td></tr>"
    doc = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<title>PandaMap Ternary Interface — {_html.escape(stem)} ({_html.escape(lig)})</title>
<style>body{{font-family:Helvetica,Arial,sans-serif;margin:28px auto;max-width:860px;color:#222}}
h1{{font-size:18px}} h2{{font-size:14px;color:#3C5488;border-bottom:1px solid #d9d9d9;padding-bottom:4px}}
table{{width:100%;border-collapse:collapse;font-size:13px;margin:8px 0}}
th,td{{text-align:left;padding:6px 8px;border-bottom:1px solid #e5e7eb}} th{{border-top:1.5px solid #222;border-bottom:1px solid #424242}}
</style></head><body>
<h1>Ternary PROTAC / Glue Interface Map: {_html.escape(stem)} · {_html.escape(lig)}</h1>
<p><b>Chain {_html.escape(info['chain1'])}</b> ({len(info['chain1_residues'])} res, ΔE {info['de_chain1']:+.1f}) ·
<b>Chain {_html.escape(info['chain2'])}</b> ({len(info['chain2_residues'])} res, ΔE {info['de_chain2']:+.1f}) ·
<b>Direct PPI:</b> {info['n_ppi_total']} pairs ({info['n_ppi_polar']} polar, {info['cooperativity_share_pct']:.0f}% share)</p>
<h2>Direct De Novo Induced PPI Contacts</h2>
<table><thead><tr><th>Chain {_html.escape(info['chain1'])}</th><th>Chain {_html.escape(info['chain2'])}</th><th>Distance</th><th>Type</th></tr></thead>
<tbody>{ppi_rows}</tbody></table></body></html>"""
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(doc)
    return path


def draw_ternary_map(mapper, output_file='ternary_map.png', dpi=300,
                     title=None, theme=None, interactive=True):
    """Draw the Nature 183 mm Molecular Glue / PROTAC Ternary Interface Map."""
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
        'navy_wash': '#3C548822' if dark else '#3C54880D',
        'teal_wash': '#00A08722' if dark else '#00A0870D',
        'navy_core': '#1B2438' if dark else '#F4F6FA',
        'teal_core': '#0D2A24' if dark else '#F2FBF9',
    }

    info = analyze_ternary_interface(mapper)
    lig_name = mapper.ligand_residue.resname.strip() if mapper.ligand_residue else 'LIG'
    stem = os.path.splitext(os.path.basename(mapper.structure_file))[0].upper()

    with plt.rc_context(_NATURE_RC):
        fig = plt.figure(figsize=(7.20, 4.35), facecolor=paper)
        if not info['is_ternary']:
            ax = fig.add_axes([0.05, 0.10, 0.90, 0.78])
            ax.set_facecolor(paper)
            ax.axis('off')
            fig.text(0.05, 0.94, title or f"Ternary interface map: {stem} · {lig_name}",
                     fontsize=7.6, fontweight='bold', color=pal['ink'], va='center')
            fig.add_artist(Line2D([0.05, 0.95], [0.90, 0.90], transform=fig.transFigure,
                                  color=pal['rule_mid'], lw=0.55))
            ax.text(0.5, 0.56, 'Single-chain binary complex detected (no ternary partner chain)',
                    ha='center', va='center', fontsize=8.0, fontweight='bold', color=pal['ink'])
            ax.text(0.5, 0.44,
                    'Ternary interface mapping activates automatically when a ligand bridges two distinct\n'
                    'protein chains (e.g., PROTAC POI–degrader–E3 or molecular glue complexes).',
                    ha='center', va='center', fontsize=6.2, color=pal['charcoal'])
        else:
            gs = GridSpec(2, 2, figure=fig, width_ratios=[1.38, 1.0], height_ratios=[1.05, 1.0],
                          left=0.032, right=0.968, top=0.850, bottom=0.092, wspace=0.18, hspace=0.36)
            ax_a = fig.add_subplot(gs[:, 0])
            ax_b = fig.add_subplot(gs[0, 1])
            ax_c = fig.add_subplot(gs[1, 1])

            ch1, ch2 = info['chain1'], info['chain2']
            main_title = title or f"Ternary PROTAC / glue interface map: {stem} · Chain {ch1} — {lig_name} — Chain {ch2}"
            subtitle = (
                f"Chain {ch1}: {len(info['chain1_residues'])} res · Chain {ch2}: {len(info['chain2_residues'])} res  ·  "
                f"Induced de novo PPI: {info['n_ppi_total']} pairs ({info['n_ppi_polar']} H-bond/salt bridge)"
            )
            fig.text(0.032, 0.955, main_title, fontsize=7.6, fontweight='bold', color=pal['ink'], va='center')
            fig.text(0.032, 0.924, subtitle, fontsize=5.8, color=pal['charcoal'], va='center')
            fig.add_artist(Line2D([0.032, 0.968], [0.903, 0.903], transform=fig.transFigure,
                                  color=pal['rule_mid'], lw=0.55))

            # ---- Panel a: Split-Hemisphere Ternary Interface Wheel ----
            ax_a.set_facecolor(paper)
            ax_a.set_xlim(-6.2, 6.2)
            ax_a.set_ylim(-4.5, 4.6)
            ax_a.set_aspect('equal')
            ax_a.axis('off')

            ax_a.add_patch(Wedge((0, 0), 3.65, 92, 268, fc=pal['navy_wash'], ec=pal['navy'], lw=0.7, ls='--', zorder=1))
            ax_a.add_patch(Wedge((0, 0), 3.65, -88, 88, fc=pal['teal_wash'], ec=pal['teal'], lw=0.7, ls='--', zorder=1))
            ax_a.text(-2.75, 3.85, f"Partner 1 (Chain {ch1})", ha='center', va='bottom',
                      fontsize=6.0, fontweight='bold', color=pal['navy'])
            ax_a.text(2.75, 3.85, f"Partner 2 (Chain {ch2})", ha='center', va='bottom',
                      fontsize=6.0, fontweight='bold', color=pal['teal'])

            sp = info['ligand_split']
            ax_a.plot([-1.45, 1.45], [0.0, 0.0], color=pal['charcoal'], lw=2.0, zorder=4)
            for cx, lbl, col, fc, rad in [
                (-1.55, f"Ch.{ch1} side\n({sp['chain1_atoms']} HA)", pal['navy'], pal['navy_core'], 0.72),
                (0.0,   f"Bridge\n({sp['linker_atoms']} HA)", pal['charcoal'], paper, 0.56),
                (1.55,  f"Ch.{ch2} side\n({sp['chain2_atoms']} HA)", pal['teal'], pal['teal_core'], 0.72),
            ]:
                ax_a.add_patch(Circle((cx, 0.0), rad, fc=fc, ec=col, lw=1.25, zorder=6))
                ax_a.text(cx, 0.0, lbl, ha='center', va='center', fontsize=5.1, fontweight='bold', color=col, zorder=7)

            top1 = info['chain1_residues'][:6]
            p_angles = np.linspace(132, 228, len(top1)) if len(top1) > 1 else [180.0]
            for rinfo, ang in zip(top1, p_angles):
                rad = math.radians(ang)
                rx, ry = 4.55 * math.cos(rad), 3.45 * math.sin(rad)
                is_hb = rinfo['itype'] in ('hydrogen_bonds', 'salt_bridge', 'ionic', 'water_bridges')
                ax_a.plot([-1.55, rx * 0.78], [0.0, ry * 0.90], color=pal['navy'],
                          lw=1.3 if is_hb else 0.75, ls='-' if is_hb else ':', alpha=0.85, zorder=3)
                ax_a.text(rx, ry, rinfo['label'], ha='center', va='center', fontsize=5.7,
                          fontweight='bold' if is_hb else 'normal', color=pal['ink'], zorder=8,
                          bbox=dict(boxstyle='round,pad=0.22', fc=paper, ec=pal['navy'], lw=0.75))

            top2 = info['chain2_residues'][:6]
            e_angles = np.linspace(48, -48, len(top2)) if len(top2) > 1 else [0.0]
            for rinfo, ang in zip(top2, e_angles):
                rad = math.radians(ang)
                rx, ry = 4.55 * math.cos(rad), 3.45 * math.sin(rad)
                is_hb = rinfo['itype'] in ('hydrogen_bonds', 'salt_bridge', 'ionic', 'water_bridges')
                ax_a.plot([1.55, rx * 0.78], [0.0, ry * 0.90], color=pal['teal'],
                          lw=1.3 if is_hb else 0.75, ls='-' if is_hb else ':', alpha=0.85, zorder=3)
                ax_a.text(rx, ry, rinfo['label'], ha='center', va='center', fontsize=5.7,
                          fontweight='bold' if is_hb else 'normal', color=pal['ink'], zorder=8,
                          bbox=dict(boxstyle='round,pad=0.22', fc=paper, ec=pal['teal'], lw=0.75))

            for idx, ppi in enumerate(info['ppi_pairs'][:2]):
                y_arc = 3.20 if idx == 0 else -3.35
                rad_c = -0.22 if idx == 0 else 0.22
                arr = FancyArrowPatch((-2.15, y_arc), (2.15, y_arc),
                                      connectionstyle=f"arc3,rad={rad_c}",
                                      arrowstyle='<->', mutation_scale=7,
                                      color=pal['red'], lw=1.45, zorder=7)
                ax_a.add_patch(arr)
                y_txt = (y_arc + 0.45) if idx == 0 else (y_arc - 0.48)
                ax_a.text(0.0, y_txt, f"de novo PPI: {ppi['res1']} ↔ {ppi['res2']} ({ppi['distance']:.2f} Å)",
                          ha='center', va='center', fontsize=5.3, fontweight='bold', color=pal['red'],
                          bbox=dict(boxstyle='round,pad=0.16', fc=paper, ec=pal['red'], lw=0.65), zorder=9)

            # ---- Panel b: Cooperativity Energy Split ----
            _style_ax(ax_b, pal)
            cats = [f"Chain {ch1}–{lig_name}", f"Chain {ch2}–{lig_name}", f"Induced PPI\n({ch1} ↔ {ch2})"]
            vals = [abs(info['de_chain1']), abs(info['de_chain2']), abs(info['de_ppi'])]
            cols = [pal['navy'], pal['teal'], pal['red']]
            yp = np.arange(3)
            ax_b.barh(yp, vals, height=0.52, color=cols, alpha=0.92, zorder=3)
            ax_b.set_yticks(yp)
            ax_b.set_yticklabels(cats, fontsize=5.7, color=pal['ink'])
            ax_b.invert_yaxis()
            ax_b.set_xlim(0, max(1.0, max(vals) * 1.38))
            ax_b.set_xlabel('Stabilizing interaction energy |ΔE| (kcal/mol)', fontsize=5.9,
                            color=pal['charcoal'], labelpad=2.5)
            for yi, v in zip(yp, vals):
                ax_b.text(v + max(0.1, max(vals) * 0.03), yi, f"−{v:.1f}", ha='left', va='center',
                          fontsize=5.6, fontweight='bold', color=pal['charcoal'])

            # ---- Panel c: Ternary Audit Booktabs Table ----
            p1_str = (f"{info['ppi_pairs'][0]['res1']}–{info['ppi_pairs'][0]['res2']} ({info['ppi_pairs'][0]['distance']:.2f} Å)"
                      if info['ppi_pairs'] else 'None ≤ 4.0 Å')
            p2_str = (f"{info['ppi_pairs'][1]['res1']}–{info['ppi_pairs'][1]['res2']} ({info['ppi_pairs'][1]['distance']:.2f} Å)"
                      if len(info['ppi_pairs']) > 1 else '—')
            rows = [
                (f"Partner 1 (Chain {ch1})", f"{len(info['chain1_residues'])} res (ΔE {info['de_chain1']:+.1f})", pal['navy'], True),
                (f"Partner 2 (Chain {ch2})", f"{len(info['chain2_residues'])} res (ΔE {info['de_chain2']:+.1f})", pal['teal'], True),
                ('Induced de novo PPI', f"{info['n_ppi_total']} pairs ({info['n_ppi_polar']} polar)", pal['red'], True),
                ('Top PPI anchor #1', p1_str, pal['red'] if info['ppi_pairs'] else pal['charcoal'], False),
                ('Top PPI anchor #2', p2_str, pal['ink'], False),
                ('Cooperativity share', f"{info['cooperativity_share_pct']:.0f}% direct PPI", pal['red'], True),
            ]
            _draw_booktabs(ax_c, rows, pal, header=('Ternary interface metric', 'Measured'))

            _stamp_headers(fig, [
                (ax_a, 'a', 'Split-hemisphere ternary interface & induced PPI'),
                (ax_b, 'b', 'Cooperativity energy split'),
                (ax_c, 'c', 'Ternary complex & PPI audit'),
            ], pal)
            leg = [
                Line2D([0], [0], color=pal['navy'], lw=1.4, label=f'Chain {ch1}–ligand'),
                Line2D([0], [0], color=pal['teal'], lw=1.4, label=f'Chain {ch2}–ligand'),
                Line2D([0], [0], color=pal['red'], lw=1.5, label=f'Induced {ch1}↔{ch2} PPI'),
                Line2D([0], [0], color=pal['charcoal'], lw=0.9, ls=':', label='Hydrophobic / vdW'),
            ]
            fig.legend(handles=leg, loc='lower center', bbox_to_anchor=(0.33, 0.014),
                       ncol=4, frameon=False, fontsize=5.4, handlelength=1.5,
                       columnspacing=1.1, labelcolor=pal['charcoal'])

        out_dir = os.path.dirname(os.path.abspath(output_file))
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        fig.savefig(output_file, dpi=dpi, facecolor=paper)
        plt.close(fig)

    if interactive and info['is_ternary'] and not output_file.lower().endswith('.html'):
        _write_ternary_html(os.path.splitext(output_file)[0] + '.html', info, mapper)
    logger.info(f"Ternary interface map saved to {output_file}")
    return output_file
