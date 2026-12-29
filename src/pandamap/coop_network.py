"""
Cooperative Anchor Clique & Coupling Network (``--diagrams coop``,
``analyze_cooperativity``, ``draw_coop_network``).

Zero extra dependencies (pure NumPy + Matplotlib + BioPython). Reveals
non-additive residue cooperativity in the binding pocket by scoring pairwise
residue × residue structural coupling ``C_ij ∈ [0, 1]`` across five mechanisms:

  * **R** — Shared rigid ligand ring,
  * **A** — Shared ligand contact atom,
  * **W** — Shared bridging crystallographic water molecule,
  * **2°** — Direct 2nd-shell residue–residue packing / H-bond (≤ 4.2 Å),
  * **P** — Opposing pincer geometry clamping the same ligand ring.

Extracts energy-ranked cooperative anchor cliques (``-ΣΔE`` descending) and
renders a 3-panel Nature figure:
  a) Clique-ordered upper-triangular cooperativity matrix with embedded
     coupling scale & mechanism key inside the lower-left triangle.
  b) Circular cooperative anchor clique chord ring.
  c) Ranked cooperative anchor clique stabilization bars.
"""
from collections import defaultdict, deque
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
from matplotlib.patches import FancyBboxPatch, Rectangle

from .diagram import _element
from .energy_attribution import attribute_energies
from .figure_parts import NATURE_FONT_RC, apply_nature_typography, colours, residue_label
from .ligand2d import find_bonds, find_rings

logger = logging.getLogger("pandamap")

_NPG_TEAL = '#00A087'
_NPG_RED = '#E64B35'
_NPG_NAVY = '#3C5488'
_NPG_GOLD = '#D97706'
_NPG_SKY = '#4DBBD5'


def _is_dark(theme):
    c = colours(theme)
    rgb = to_rgb(c.get('paper', '#ffffff'))
    return (0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]) < 0.45


def _unit3(v):
    n = float(np.linalg.norm(v))
    return v / n if n > 1e-9 else np.array([1.0, 0.0, 0.0], dtype=float)


def analyze_cooperativity(mapper, coupling_threshold=0.40, max_residues=13):
    """
    Compute the residue × residue cooperativity matrix ``C_ij``, primary
    coupling mechanisms, and energy-ranked cooperative anchor cliques.
    """
    if not getattr(mapper, 'interactions', None) or not any(mapper.interactions.values()):
        mapper.detect_interactions()

    lig_atoms = [a for a in mapper.ligand_atoms if _element(a) != 'H']
    if not lig_atoms:
        raise ValueError("Cooperativity Network requires at least one heavy ligand atom.")

    lig_xyz = np.array([a.coord for a in lig_atoms], dtype=float)
    bonds = find_bonds(lig_atoms)
    nb = defaultdict(list)
    for i, j in bonds:
        nb[i].append(j)
        nb[j].append(i)
    rings = find_rings(len(lig_atoms), nb)
    lig_id = {id(a): i for i, a in enumerate(lig_atoms)}
    atom_rings = defaultdict(set)
    for r_i, r in enumerate(rings):
        for k in r:
            atom_rings[k].add(r_i)

    attr = attribute_energies(mapper)
    res_de = {r['label']: float(r['total']) for r in attr['residues']}

    chains = {
        hit['protein_residue'].get_parent().id
        for hits in (mapper.interactions or {}).values()
        for hit in hits
        if hit.get('protein_residue') is not None and hit['protein_residue'].get_parent() is not None
    }
    show_chain = len(chains) > 1

    res_info = {}
    for itype, items in (mapper.interactions or {}).items():
        for hit in items:
            res = hit.get('protein_residue')
            la = hit.get('ligand_atom')
            pa = hit.get('protein_atom')
            if res is None or la is None:
                continue
            rlbl = residue_label(res, show_chain)
            plain_lbl = residue_label(res, False)
            slot = res_info.setdefault(rlbl, {
                'label': rlbl,
                'res': res,
                'types': set(),
                'lig_idx': set(),
                'rings': set(),
                'waters': set(),
                'p_coords': [],
                'de': res_de.get(rlbl, res_de.get(plain_lbl, 0.0)),
            })
            slot['types'].add(itype)
            li = lig_id.get(id(la))
            if li is not None:
                slot['lig_idx'].add(li)
                slot['rings'] |= atom_rings[li]
            if pa is not None:
                slot['p_coords'].append(np.asarray(pa.coord, dtype=float))
            if hit.get('water_atom') is not None:
                slot['waters'].add(id(hit['water_atom']))
            if hit.get('water_residue') is not None:
                w = hit['water_residue']
                slot['waters'].add((w.get_parent().id if w.get_parent() else '', int(w.id[1])))
            for w in hit.get('water_residues', ()) or ():
                slot['waters'].add((w.get_parent().id if w.get_parent() else '', int(w.id[1])))

    res_list = sorted(res_info.values(), key=lambda r: (r['de'], -len(r['types']), r['label']))[:int(max_residues)]
    nr = len(res_list)

    C = np.zeros((nr, nr), dtype=float)
    mech = [['' for _ in range(nr)] for _ in range(nr)]
    for i in range(nr):
        ai_xyz = np.array([a.coord for a in res_list[i]['res'] if _element(a) != 'H'], dtype=float)
        for j in range(i + 1, nr):
            aj_xyz = np.array([a.coord for a in res_list[j]['res'] if _element(a) != 'H'], dtype=float)
            score = 0.0
            tags = []
            if res_list[i]['rings'] & res_list[j]['rings']:
                score += 0.42
                tags.append('R')
            if res_list[i]['lig_idx'] & res_list[j]['lig_idx']:
                score += 0.25
                if 'R' not in tags:
                    tags.append('A')
            if res_list[i]['waters'] & res_list[j]['waters']:
                score += 0.45
                tags.append('W')
            if len(ai_xyz) and len(aj_xyz):
                rr_min = float(np.linalg.norm(ai_xyz[:, None, :] - aj_xyz[None, :, :], axis=2).min())
                if rr_min <= 4.2:
                    score += 0.38 if rr_min <= 3.4 else 0.24
                    tags.append('2°')
            if (res_list[i]['rings'] & res_list[j]['rings']) and res_list[i]['p_coords'] and res_list[j]['p_coords']:
                r_shared = next(iter(res_list[i]['rings'] & res_list[j]['rings']))
                r_ctr = lig_xyz[rings[r_shared]].mean(axis=0)
                vi = _unit3(np.mean(res_list[i]['p_coords'], axis=0) - r_ctr)
                vj = _unit3(np.mean(res_list[j]['p_coords'], axis=0) - r_ctr)
                if float(np.dot(vi, vj)) < -0.35:
                    score += 0.22
                    tags.append('P')
            score = min(1.0, score)
            C[i, j] = C[j, i] = score
            if tags:
                mech[i][j] = mech[j][i] = tags[0]

    # Connected-component cliques at coupling >= coupling_threshold, ranked by -sum(dE) descending
    vis = set()
    cliques = []
    for i in range(nr):
        if i in vis:
            continue
        comp = []
        q = deque([i])
        vis.add(i)
        while q:
            cur = q.popleft()
            comp.append(cur)
            for nxt in range(nr):
                if nxt not in vis and C[cur, nxt] >= coupling_threshold:
                    vis.add(nxt)
                    q.append(nxt)
        cliques.append(comp)
    cliques.sort(key=lambda c: (sum(res_list[k]['de'] for k in c), -len(c)))

    order = [k for cl in cliques for k in cl]
    res_ord = [res_list[k] for k in order]
    C_ord = C[np.ix_(order, order)] if nr else np.zeros((0, 0), dtype=float)
    mech_ord = [[mech[order[i]][order[j]] for j in range(nr)] for i in range(nr)]
    clique_of = {}
    for cid, cl in enumerate(cliques):
        for orig_k in cl:
            clique_of[orig_k] = cid
    clique_ord = [clique_of[k] for k in order]

    clique_summaries = []
    for cid, cl in enumerate(cliques, 1):
        clique_summaries.append({
            'id': f"C{cid}",
            'size': len(cl),
            'stabilization_kcal': round(-sum(res_list[k]['de'] for k in cl), 2),
            'residues': [res_list[k]['label'] for k in cl],
        })

    n_pairs = int(np.sum(np.triu(C, 1) >= coupling_threshold)) if nr >= 2 else 0
    return {
        'residues': res_ord,
        'coupling_matrix': C_ord,
        'mechanisms': mech_ord,
        'clique_indices': clique_ord,
        'cliques': clique_summaries,
        'n_residues': nr,
        'n_coupled_pairs': n_pairs,
        'n_multi_cliques': sum(1 for c in clique_summaries if c['size'] >= 2),
        'coupling_threshold': float(coupling_threshold),
    }


def _write_coop_html(path, data, mapper):
    lig = mapper.ligand_residue.resname.strip() if mapper.ligand_residue else 'LIG'
    stem = os.path.splitext(os.path.basename(mapper.structure_file))[0].upper()
    cl_rows = ''.join(
        f"<tr><td><b>{_html.escape(c['id'])}</b></td><td>{c['size']}</td>"
        f"<td><b>{c['stabilization_kcal']:.2f} kcal/mol</b></td>"
        f"<td>{_html.escape(', '.join(c['residues']))}</td></tr>"
        for c in data['cliques']
    ) or "<tr><td colspan=4>No cooperative cliques detected.</td></tr>"
    nr = data['n_residues']
    pair_rows = []
    for i in range(nr):
        for j in range(i + 1, nr):
            v = float(data['coupling_matrix'][i, j])
            if v >= 0.24:
                pair_rows.append((v, data['residues'][i]['label'], data['residues'][j]['label'], data['mechanisms'][i][j]))
    pair_rows.sort(reverse=True)
    p_html = ''.join(
        f"<tr><td><b>{_html.escape(r1)}</b> ↔ <b>{_html.escape(r2)}</b></td>"
        f"<td>{v:.2f}</td><td>{_html.escape(m or '—')}</td></tr>"
        for v, r1, r2, m in pair_rows
    ) or "<tr><td colspan=3>No coupled pairs ≥ 0.24.</td></tr>"
    doc = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<title>PandaMap Cooperativity Network — {_html.escape(stem)} ({_html.escape(lig)})</title>
<style>body{{font-family:Arial,Helvetica,sans-serif;margin:28px auto;max-width:880px;color:#1A202C;line-height:1.45}}
h1{{font-size:19px;margin-bottom:4px}} p.sub{{color:#526071;font-size:13px;margin-top:0}}
h2{{font-size:14px;color:#3C5488;border-bottom:1px solid #E2E8F0;padding-bottom:4px;margin-top:22px}}
table{{width:100%;border-collapse:collapse;font-size:13px}}
th,td{{text-align:left;padding:6px 10px;border-bottom:1px solid #E2E8F0}}
th{{border-top:1.5px solid #1A202C;border-bottom:1.2px solid #526071;background:#F8FAFC}}</style></head><body>
<h1>Cooperative Anchor Clique &amp; Coupling Network: {_html.escape(stem)} · {_html.escape(lig)}</h1>
<p class="sub">{data['n_residues']} pocket residues · <b>{data['n_coupled_pairs']}</b> strongly coupled pairs (C ≥ {data['coupling_threshold']:.2f}) ·
<b>{data['n_multi_cliques']}</b> multi-residue cooperative anchor clique(s)</p>
<h2>Ranked Cooperative Anchor Cliques</h2>
<table><thead><tr><th>Clique</th><th>Size</th><th>Combined Stabilization −ΣΔE</th><th>Members</th></tr></thead>
<tbody>{cl_rows}</tbody></table>
<h2>Coupled Residue Pairs</h2>
<table><thead><tr><th>Residue Pair</th><th>Coupling C_ij</th><th>Primary Mechanism</th></tr></thead>
<tbody>{p_html}</tbody></table></body></html>"""
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(doc)
    return path


def draw_coop_network(mapper, output_file='coop_network.png', dpi=300,
                      title=None, theme=None, interactive=True):
    """
    Render the Nature 183 mm Cooperative Anchor Clique & Coupling Network and
    optional offline companion ``.html`` report.
    """
    apply_nature_typography()
    data = analyze_cooperativity(mapper)
    dark = _is_dark(theme)
    paper = '#11161D' if dark else '#FFFFFF'
    ink = '#E5E7EB' if dark else '#1A202C'
    sub = '#9CA3AF' if dark else '#526071'
    grid = '#2D3748' if dark else '#E2E8F0'
    card = '#1A202C' if dark else '#F8FAFC'
    navy = '#7CA0DC' if dark else _NPG_NAVY
    teal = '#22C7AA' if dark else _NPG_TEAL
    gold = '#F59E0B' if dark else _NPG_GOLD
    red = '#F06A57' if dark else _NPG_RED
    sky = '#5CC9E2' if dark else _NPG_SKY
    cl_palette = [navy, teal, gold, red, '#8B5CF6', '#64748B']

    nr = data['n_residues']
    res_ord = data['residues']
    C_ord = data['coupling_matrix']
    mech_ord = data['mechanisms']
    clique_ord = data['clique_indices']

    lig_name = mapper.ligand_residue.resname.strip() if mapper.ligand_residue else 'LIG'
    stem = os.path.splitext(os.path.basename(mapper.structure_file))[0].upper()

    with plt.rc_context(NATURE_FONT_RC):
        fig = plt.figure(figsize=(11.2, 6.7), facecolor=paper)
        main_title = title or f"Cooperative Anchor Clique & Coupling Network: {stem} · {lig_name}"
        fig.text(0.032, 0.960, main_title, fontsize=11.5, fontweight='bold', color=ink, va='top')
        fig.text(
            0.032, 0.928,
            f"{nr} pocket residues  ·  {data['n_coupled_pairs']} strongly coupled pairs (C ≥ {data['coupling_threshold']:.2f})  ·  "
            f"{data['n_multi_cliques']} cooperative anchor clique(s) via shared rings (R), atoms (A), waters (W) & 2nd-shell packing (2°)",
            fontsize=7.6, color=sub, va='top',
        )
        fig.add_artist(Line2D([0.032, 0.968], [0.900, 0.900], transform=fig.transFigure, color=grid, lw=0.75))

        if nr < 2:
            ax = fig.add_axes([0.06, 0.12, 0.88, 0.72])
            ax.set_facecolor(paper)
            ax.axis('off')
            ax.text(
                0.5, 0.52,
                f"At least 2 contacting pocket residues are required to build a cooperativity matrix (found {nr}).",
                ha='center', va='center', fontsize=9.0, fontweight='bold', color=ink,
            )
        else:
            ax_m = fig.add_axes([0.095, 0.115, 0.445, 0.720])
            ax_arc = fig.add_axes([0.595, 0.445, 0.375, 0.415])
            ax_bar = fig.add_axes([0.625, 0.095, 0.340, 0.250])
            for ax in (ax_m, ax_arc, ax_bar):
                ax.set_facecolor(paper)

            # Panel a: Upper-triangular cooperativity matrix
            cmap_c = LinearSegmentedColormap.from_list(
                'coop_c',
                ['#1A202C', '#1D5E55', '#00A087', '#7CA0DC'] if dark else ['#F8FAFC', '#B2EBE0', '#00A087', '#1E3A5F'],
            )
            ax_m.set_xlim(-0.5, nr - 0.5)
            ax_m.set_ylim(nr - 0.5, -0.5)
            empty_rgba = (0.10, 0.13, 0.17, 1.0) if dark else (0.97, 0.98, 0.99, 1.0)
            for i in range(nr):
                ccol = cl_palette[clique_ord[i] % len(cl_palette)]
                ax_m.add_patch(Rectangle((i - 0.45, i - 0.45), 0.90, 0.90, fc=ccol, ec=paper, lw=0.8, alpha=0.88, zorder=3))
                ax_m.text(i, i, f"C{clique_ord[i] + 1}", fontsize=5.8, fontweight='bold', color='#FFFFFF', ha='center', va='center', zorder=5)
                for j in range(i + 1, nr):
                    v = float(C_ord[i, j])
                    rgba = cmap_c(v) if v > 0 else empty_rgba
                    ax_m.add_patch(FancyBboxPatch(
                        (j - 0.44, i - 0.44), 0.88, 0.88,
                        boxstyle='round,pad=0.01,rounding_size=0.10',
                        fc=rgba, ec=grid, lw=0.45, zorder=2,
                    ))
                    if v >= 0.24:
                        lum = 0.299 * rgba[0] + 0.587 * rgba[1] + 0.114 * rgba[2]
                        tc = '#FFFFFF' if lum < 0.55 else '#1A202C'
                        ax_m.text(
                            j, i, mech_ord[i][j] or f"{v:.1f}", fontsize=5.7, fontweight='bold',
                            color=tc, ha='center', va='center', zorder=5,
                        )

            # Embedded legend card inside empty lower-left triangle when nr >= 7
            if nr >= 7:
                card_w = min(5.65, nr * 0.46)
                card_h = min(4.35, nr * 0.36)
                y_top_c = nr - 0.80 - card_h
                ax_m.add_patch(FancyBboxPatch(
                    (0.05, y_top_c), card_w, card_h,
                    boxstyle='round,pad=0.15,rounding_size=0.22',
                    fc=card, ec=grid, lw=0.8, zorder=4,
                ))
                ax_m.text(0.42, y_top_c + 0.50, r'Coupling score $C_{ij}$ & mechanism key',
                          fontsize=6.1, fontweight='bold', color=ink, zorder=5)
                ramp_w = card_w - 0.95
                for k_b in range(28):
                    fv = k_b / 27.0
                    ax_m.add_patch(Rectangle(
                        (0.42 + fv * ramp_w, y_top_c + 1.05), ramp_w / 27.0 + 0.02, 0.42,
                        fc=cmap_c(fv), ec='none', zorder=5,
                    ))
                ax_m.add_patch(Rectangle((0.42, y_top_c + 1.05), ramp_w + 0.02, 0.42, fc='none', ec=grid, lw=0.6, zorder=6))
                for xv, lbl in ((0.42, '0.0'), (0.42 + 0.5 * ramp_w, '0.5'), (0.42 + ramp_w, '1.0')):
                    ax_m.text(xv, y_top_c + 1.80, lbl, fontsize=5.4, color=sub, ha='center', va='center', zorder=5)
                key_lines = [
                    ('R', 'Shared rigid ligand ring', navy),
                    ('A', 'Shared ligand contact atom', teal),
                    ('2°', '2nd-shell residue packing (≤4.2 Å)', gold),
                    ('W', 'Shared bridging water molecule', sky),
                ]
                for k_l, (sym, desc, kcol) in enumerate(key_lines):
                    yy = y_top_c + 2.50 + k_l * 0.48
                    if yy < nr - 0.65:
                        ax_m.text(0.55, yy, sym, fontsize=5.7, fontweight='bold', color=kcol, ha='center', va='center', zorder=5)
                        ax_m.text(1.05, yy, desc, fontsize=5.5, color=ink, ha='left', va='center', zorder=5)

            ax_m.set_xticks(np.arange(nr))
            ax_m.set_xticklabels([r['label'] for r in res_ord], rotation=45, ha='right', fontsize=6.4, color=ink)
            ax_m.set_yticks(np.arange(nr))
            ax_m.set_yticklabels([r['label'] for r in res_ord], fontsize=6.4, fontweight='bold', color=ink)
            ax_m.tick_params(length=0)
            for sp in ax_m.spines.values():
                sp.set_visible(False)
            ax_m.text(-0.18, 1.04, 'a', transform=ax_m.transAxes, fontsize=10.5, fontweight='bold', color=ink)
            ax_m.text(-0.10, 1.04, 'Upper-triangular cooperativity matrix (ordered by clique)', transform=ax_m.transAxes,
                      fontsize=7.9, fontweight='bold', color=ink)

            # Panel b: Circular Clique Arc Diagram
            angles = np.linspace(np.pi / 2, np.pi / 2 - 2 * np.pi, nr, endpoint=False)
            xs_n = np.cos(angles)
            ys_n = np.sin(angles)
            mech_cols = {'R': navy, 'W': sky, '2°': gold, 'P': teal, 'A': teal}
            for i in range(nr):
                for j in range(i + 1, nr):
                    v = float(C_ord[i, j])
                    if v < 0.35:
                        continue
                    p0, p1 = np.array([xs_n[i], ys_n[i]]), np.array([xs_n[j], ys_n[j]])
                    t = np.linspace(0, 1, 25)
                    ctrl = 0.22 * (p0 + p1)
                    curve = ((1 - t) ** 2)[:, None] * p0 + (2 * (1 - t) * t)[:, None] * ctrl + (t ** 2)[:, None] * p1
                    mc = mech_cols.get(mech_ord[i][j], sub)
                    ax_arc.plot(curve[:, 0], curve[:, 1], color=mc, lw=0.8 + 2.4 * v, alpha=0.58, zorder=2)

            deg = C_ord.sum(axis=1)
            for i in range(nr):
                ccol = cl_palette[clique_ord[i] % len(cl_palette)]
                ax_arc.scatter([xs_n[i]], [ys_n[i]], s=45 + 22 * deg[i], color=ccol, edgecolors=paper, lw=1.0, zorder=5)
                lx, ly = 1.24 * xs_n[i], 1.22 * ys_n[i]
                ha = 'left' if lx > 0.15 else ('right' if lx < -0.15 else 'center')
                ax_arc.text(lx, ly, res_ord[i]['label'], fontsize=5.8, fontweight='bold', color=ccol, ha=ha, va='center', zorder=6)

            ax_arc.set_xlim(-1.72, 1.72)
            ax_arc.set_ylim(-1.48, 1.38)
            ax_arc.set_aspect('equal')
            ax_arc.axis('off')
            ax_arc.text(-0.04, 1.03, 'b', transform=ax_arc.transAxes, fontsize=10.5, fontweight='bold', color=ink)
            ax_arc.text(0.03, 1.03, 'Cooperative anchor clique ring', transform=ax_arc.transAxes, fontsize=7.9, fontweight='bold', color=ink)
            ax_arc.legend(
                handles=[
                    Line2D([0], [0], color=col, lw=2.2, label=lbl)
                    for lbl, col in (
                        ('Shared ring (R)', navy),
                        ('2nd-shell pack (2°)', gold),
                        ('Water bridge (W)', sky),
                        ('Shared atom (A)', teal),
                    )
                ],
                loc='lower center', bbox_to_anchor=(0.5, -0.10), ncol=2, frameon=False, fontsize=5.8, labelcolor=ink,
            )

            # Panel c: Energy-Ranked Cooperative Anchor Cliques
            cl_show = data['cliques'][:5]
            ys_c = np.arange(len(cl_show))
            cl_des = [c['stabilization_kcal'] for c in cl_show]
            cl_cols = [cl_palette[i % len(cl_palette)] for i in range(len(cl_show))]
            ax_bar.barh(ys_c, cl_des, height=0.60, color=cl_cols, alpha=0.88)
            for y, cl in zip(ys_c, cl_show):
                val = cl['stabilization_kcal']
                members = ', '.join(cl['residues'][:3]) + (f" +{cl['size'] - 3}" if cl['size'] > 3 else '')
                ax_bar.text(
                    max(0.05, val) + 0.12, y, f"{val:.1f} kcal/mol  ({members})",
                    fontsize=5.8, fontweight='bold', color=ink, va='center',
                )
            ax_bar.set_yticks(ys_c)
            ax_bar.set_yticklabels(
                [f"Clique {c['id']} (n={c['size']})" for c in cl_show],
                fontsize=6.4, fontweight='bold', color=ink,
            )
            ax_bar.invert_yaxis()
            ax_bar.set_xlim(0, max(1.0, max(cl_des)) * 2.25 + 0.6)
            ax_bar.set_xlabel('Combined clique stabilization −ΣΔE (kcal/mol)', fontsize=6.9, color=sub)
            ax_bar.tick_params(axis='x', labelsize=6.2, colors=sub)
            ax_bar.grid(axis='x', color=grid, lw=0.5)
            ax_bar.spines['top'].set_visible(False)
            ax_bar.spines['right'].set_visible(False)
            ax_bar.spines['left'].set_color(grid)
            ax_bar.spines['bottom'].set_color(grid)
            ax_bar.text(-0.22, 1.08, 'c', transform=ax_bar.transAxes, fontsize=10.5, fontweight='bold', color=ink)
            ax_bar.text(-0.12, 1.08, 'Ranked cooperative anchor cliques', transform=ax_bar.transAxes, fontsize=7.8, fontweight='bold', color=ink)

        os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)
        fig.savefig(output_file, dpi=dpi, facecolor=paper)
        plt.close(fig)

    if interactive:
        html_path = os.path.splitext(output_file)[0] + '.html'
        _write_coop_html(html_path, data, mapper)

    logger.info(
        f"Cooperative Anchor Clique Network saved to {output_file} "
        f"({nr} residues, {data['n_coupled_pairs']} coupled pairs, {data['n_multi_cliques']} multi-residue cliques)"
    )
    return output_file
