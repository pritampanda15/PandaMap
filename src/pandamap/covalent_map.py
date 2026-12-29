"""
Covalent Warhead & Bürgi–Dunitz Geometry Audit (``--diagrams covalent``,
``analyze_covalent_warhead``, ``draw_covalent_map``).

Zero extra dependencies (pure NumPy + Matplotlib + BioPython). Works on both:
* **Post-covalent adducts** (nucleophile–electrophile bond <= 2.15 A, e.g.
  KRAS G12C + Sotorasib 6OIM, EGFR C797 + Osimertinib, Mpro C145 + Nirmatrelvir),
* **Pre-covalent docked poses** (warhead electrophile within 2.15–4.8 A of a
  protein Cys/Ser/Thr/Lys/Tyr/His nucleophile).

Renders a strict Nature 183 mm NPG 3-panel figure:
  a) Nucleophile–electrophile reaction trajectory, ideal Bürgi–Dunitz cone
     (95°–120°), oxyanion-hole H-bond stabilizers, pKa activators & scaffold ΔE.
  b) Quantitative Bürgi–Dunitz reactive feasibility map (d vs. α_BD).
  c) Nature booktabs covalent geometry & non-covalent scaffold (K_i) audit.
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
from matplotlib.patches import Arc, Circle, Rectangle, Wedge
from Bio.PDB import NeighborSearch

from .diagram import _element
from .energy_attribution import attribute_energies
from .figure_parts import NATURE_FONT_RC, apply_nature_typography, colours
from .ligand2d import find_bonds

logger = logging.getLogger("pandamap")

_NPG_RED = '#E64B35'
_NPG_BLUE = '#4DBBD5'
_NPG_TEAL = '#00A087'
_NPG_NAVY = '#3C5488'
_NPG_SALMON = '#F39B7F'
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

# Canonical protein covalent nucleophiles: (resname, reactive_atom, parent_atom, greek_label)
_NUCLEOPHILES = {
    ('CYS', 'SG'):  ('CB', 'Sγ'),
    ('SER', 'OG'):  ('CB', 'Oγ'),
    ('THR', 'OG1'): ('CB', 'Oγ1'),
    ('LYS', 'NZ'):  ('CE', 'Nζ'),
    ('TYR', 'OH'):  ('CZ', 'Oη'),
    ('HIS', 'NE2'): ('CE1', 'Nε2'),
    ('HIS', 'ND1'): ('CG', 'Nδ1'),
    ('ASP', 'OD1'): ('CG', 'Oδ1'),
    ('ASP', 'OD2'): ('CG', 'Oδ2'),
    ('GLU', 'OE1'): ('CD', 'Oε1'),
    ('GLU', 'OE2'): ('CD', 'Oε2'),
}
_ELECTROPHILE_ELS = frozenset({'C', 'S', 'P', 'B'})
_ACTIVATOR_RES = frozenset({'LYS', 'ARG', 'HIS', 'ASP', 'GLU', 'TYR'})


def _is_dark(theme):
    c = colours(theme)
    rgb = to_rgb(c.get('paper', '#ffffff'))
    return (0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]) < 0.45


def _angle_deg(a, b, c):
    u = np.asarray(a, dtype=float) - np.asarray(b, dtype=float)
    v = np.asarray(c, dtype=float) - np.asarray(b, dtype=float)
    nu, nv = float(np.linalg.norm(u)), float(np.linalg.norm(v))
    if nu < 1e-6 or nv < 1e-6:
        return 0.0
    return math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(u, v) / (nu * nv))))))


def _fmt_res(res):
    return f"{res.resname.strip().capitalize()}{res.id[1]}"


def analyze_covalent_warhead(mapper, pre_covalent_cutoff=4.8, adduct_cutoff=2.15):
    """
    Detect a covalent adduct or pre-covalent reactive warhead geometry in
    ``mapper`` and compute Bürgi–Dunitz / Flippin–Lodge metrics, oxyanion-hole
    H-bond stabilizers, pKa microenvironment activators, and scaffold ΔE.
    """
    if not getattr(mapper, 'interactions', None) or not any(mapper.interactions.values()):
        mapper.detect_interactions()

    heavy_lig = [a for a in mapper.ligand_atoms if _element(a) != 'H']
    if not heavy_lig:
        return {'has_warhead': False}

    bonds = find_bonds(heavy_lig)
    adj = {i: [] for i in range(len(heavy_lig))}
    for i, j in bonds:
        adj[i].append(j)
        adj[j].append(i)

    # Identify candidate nucleophilic protein atoms
    nuc_atoms = []
    for pa in mapper.protein_atoms:
        pres = pa.get_parent()
        if pres is None:
            continue
        key = (pres.resname.strip().upper(), pa.get_name().strip().upper())
        if key in _NUCLEOPHILES:
            nuc_atoms.append((pa, pres, _NUCLEOPHILES[key]))

    if not nuc_atoms:
        return {'has_warhead': False}

    # Score candidate (nucleophile, electrophile) pairs
    # Prefer true covalent adducts (<= adduct_cutoff), then Cys/Ser/Lys near
    # polarized electrophilic atoms (C/S/P/B attached to O/N/S/halogen or unsaturated)
    candidates = []
    for pa, pres, (parent_nm, greek) in nuc_atoms:
        r_prio = 0 if pres.resname.strip().upper() in ('CYS', 'SER', 'LYS') else 1
        for idx, la in enumerate(heavy_lig):
            el = _element(la)
            if el not in _ELECTROPHILE_ELS:
                continue
            d = float(pa - la)
            if d > pre_covalent_cutoff:
                continue
            nbs = adj[idx]
            nb_els = [_element(heavy_lig[nb]) for nb in nbs]
            # 1) Direct polarized electrophile (carbonyl C=O, nitrile C#N, sulfonyl S=O, boronic B-O)
            is_polar_center = any(e in ('O', 'N', 'S', 'F', 'CL', 'BR') for e in nb_els)
            # 2) Michael acceptor beta-carbon: terminal/sp2 C -> C_alpha -> C(=O)/SO2/CN
            is_michael_beta = False
            if el == 'C' and len(nbs) <= 2 and not is_polar_center:
                for nb in nbs:
                    if _element(heavy_lig[nb]) == 'C':
                        for g2 in adj[nb]:
                            if g2 != idx and _element(heavy_lig[g2]) in ('C', 'S'):
                                if any(_element(heavy_lig[g3]) in ('O', 'N') for g3 in adj[g2] if g3 != nb):
                                    is_michael_beta = True
                                    break
            is_adduct = d <= adduct_cutoff
            score_rank = (
                0 if is_adduct else 1,
                0 if (is_michael_beta or is_polar_center) else 1,
                r_prio,
                d,
            )
            candidates.append((score_rank, d, is_adduct, pa, pres, parent_nm, greek, idx, la))

    if not candidates:
        # Report closest nucleophile distance for informative empty state
        closest = min(
            (float(pa - la), _fmt_res(pres), greek, la.get_name().strip())
            for pa, pres, (_, greek) in nuc_atoms
            for la in heavy_lig
        )
        return {
            'has_warhead': False,
            'closest_nucleophile': {
                'distance': round(closest[0], 2),
                'residue': closest[1],
                'atom_greek': closest[2],
                'ligand_atom': closest[3],
            },
        }

    candidates.sort(key=lambda item: item[0])
    _, d_ne, is_adduct, nu_atom, nu_res, parent_nm, nu_greek, e_idx, e_atom = candidates[0]

    # Walk the warhead backbone: e_atom -> alpha_atom -> carbonyl/polar center -> oxyanion O/N + anchor
    nbs_e = adj[e_idx]
    # Pick primary reference neighbor along warhead (prefer neighbor with O/N attachment or C)
    def _nb_score(nb_i):
        el_n = _element(heavy_lig[nb_i])
        has_o = any(_element(heavy_lig[k]) in ('O', 'N') for k in adj[nb_i] if k != e_idx)
        return (0 if has_o else 1, 0 if el_n == 'C' else 1, -len(adj[nb_i]))

    alpha_idx = min(nbs_e, key=_nb_score) if nbs_e else None
    alpha_atom = heavy_lig[alpha_idx] if alpha_idx is not None else None

    # Locate warhead carbonyl / sulfonyl oxygen (either direct neighbor of e_atom,
    # of alpha_atom, or 2 hops away)
    oxy_atom = None
    carb_atom = None
    scaffold_atom = None
    if alpha_idx is not None:
        # Check direct O/N on e_atom first (carbonyl/nitrile/sulfonyl attack)
        direct_o = [k for k in nbs_e if _element(heavy_lig[k]) in ('O', 'N') and k != alpha_idx]
        if direct_o:
            carb_atom = e_atom
            oxy_atom = heavy_lig[direct_o[0]]
        else:
            # Michael acceptor walk: e_atom (C_beta) -> alpha_atom (C_alpha) -> carb_atom (C=O) -> oxy_atom (O)
            nbs_a = [k for k in adj[alpha_idx] if k != e_idx]
            for k in nbs_a:
                if _element(heavy_lig[k]) == 'O':
                    carb_atom = alpha_atom
                    oxy_atom = heavy_lig[k]
                    break
            if oxy_atom is None:
                for k in nbs_a:
                    o_kids = [m for m in adj[k] if m != alpha_idx and _element(heavy_lig[m]) in ('O', 'N')]
                    if o_kids:
                        carb_atom = heavy_lig[k]
                        # Prefer O over N for oxyanion hole
                        o_kids.sort(key=lambda m: (0 if _element(heavy_lig[m]) == 'O' else 1))
                        oxy_atom = heavy_lig[o_kids[0]]
                        other_kids = [m for m in adj[k] if m not in (alpha_idx, o_kids[0])]
                        if other_kids:
                            scaffold_atom = heavy_lig[other_kids[0]]
                        break

    # Compute attack angle (Nu - E - ref_atom)
    ref_atom = oxy_atom if (carb_atom is e_atom and oxy_atom is not None) else alpha_atom
    attack_angle = (round(_angle_deg(nu_atom.coord, e_atom.coord, ref_atom.coord), 1)
                    if ref_atom is not None else None)

    parent_atom = nu_res[parent_nm] if parent_nm in nu_res else None
    cb_nu_e_angle = (round(_angle_deg(parent_atom.coord, nu_atom.coord, e_atom.coord), 1)
                     if parent_atom is not None else None)

    # Flippin-Lodge out-of-plane offset relative to local warhead plane
    fl_offset = None
    if alpha_atom is not None and carb_atom is not None and oxy_atom is not None and carb_atom is not alpha_atom:
        v1 = np.asarray(carb_atom.coord, float) - np.asarray(alpha_atom.coord, float)
        v2 = np.asarray(oxy_atom.coord, float) - np.asarray(carb_atom.coord, float)
        n_pl = np.cross(v1, v2)
        nn = float(np.linalg.norm(n_pl))
        if nn > 1e-6:
            n_pl /= nn
            va = np.asarray(nu_atom.coord, float) - np.asarray(e_atom.coord, float)
            va /= (float(np.linalg.norm(va)) or 1.0)
            fl_offset = round(abs(math.degrees(math.asin(max(-1.0, min(1.0, float(np.dot(va, n_pl))))))), 1)

    # Oxyanion-hole H-bond stabilizers around oxy_atom (or e_atom if no oxy_atom)
    prot_polar = [a for a in mapper.protein_atoms if _element(a) in ('N', 'O', 'S')]
    ns = NeighborSearch(prot_polar) if prot_polar else None
    oxy_stabilizers = []
    if ns is not None and oxy_atom is not None:
        seen_o = set()
        raw_o = []
        for pa in ns.search(oxy_atom.coord, 3.8):
            pres = pa.get_parent()
            if pres is None or pres is nu_res:
                continue
            raw_o.append((float(oxy_atom - pa), _fmt_res(pres), pa.get_name().strip()))
        for d_o, rl, an in sorted(raw_o):
            if rl not in seen_o:
                seen_o.add(rl)
                oxy_stabilizers.append({'residue': rl, 'atom': an, 'distance': round(d_o, 2)})

    # pKa microenvironment activators near nucleophile (within 5.5 A)
    activators = []
    if ns is not None:
        seen_a = set()
        raw_a = []
        for pa in ns.search(nu_atom.coord, 5.5):
            pres = pa.get_parent()
            if pres is None or pres is nu_res:
                continue
            if pres.resname.strip().upper() in _ACTIVATOR_RES:
                raw_a.append((float(nu_atom - pa), _fmt_res(pres), pa.get_name().strip()))
        for d_a, rl, an in sorted(raw_a):
            if rl not in seen_a:
                seen_a.add(rl)
                activators.append({'residue': rl, 'atom': an, 'distance': round(d_a, 2)})

    # Non-covalent scaffold ΔE via AtomicDockExplain
    try:
        attr = attribute_energies(mapper)
        scaffold_de = round(float(attr['totals']['total']), 2)
    except Exception:
        scaffold_de = 0.0

    # Top non-covalent scaffold anchor residues
    scaffold_anchors = []
    for it in ('hydrogen_bonds', 'ionic', 'salt_bridge', 'pi_pi_stacking', 'halogen_bonds'):
        for c in mapper.interactions.get(it, ()):
            r = c.get('protein_residue')
            if r is not None and r is not nu_res:
                rl = _fmt_res(r)
                if rl not in scaffold_anchors:
                    scaffold_anchors.append(rl)

    # Feasibility status for pre-covalent poses
    if is_adduct:
        state_label = f"Covalent adduct ({_fmt_res(nu_res)})"
        readiness = 'Adduct formed'
    elif d_ne <= 3.8 and attack_angle is not None and 90.0 <= attack_angle <= 125.0:
        state_label = f"Pre-covalent poised ({_fmt_res(nu_res)})"
        readiness = 'Poised (BD sweet spot)'
    elif d_ne <= 4.2:
        state_label = f"Pre-covalent near ({_fmt_res(nu_res)})"
        readiness = 'Misaligned / marginal'
    else:
        state_label = f"Distal pre-covalent ({_fmt_res(nu_res)})"
        readiness = 'Too distant (>4.2 Å)'

    return {
        'has_warhead': True,
        'is_adduct': is_adduct,
        'state_label': state_label,
        'readiness': readiness,
        'nucleophile_residue': _fmt_res(nu_res),
        'nucleophile_atom': nu_atom.get_name().strip(),
        'nucleophile_greek': nu_greek,
        'electrophile_atom': e_atom.get_name().strip(),
        'electrophile_element': _element(e_atom),
        'alpha_atom': alpha_atom.get_name().strip() if alpha_atom is not None else None,
        'carbonyl_atom': carb_atom.get_name().strip() if (carb_atom is not None and carb_atom is not e_atom) else None,
        'oxyanion_atom': oxy_atom.get_name().strip() if oxy_atom is not None else None,
        'scaffold_atom': scaffold_atom.get_name().strip() if scaffold_atom is not None else None,
        'distance_A': round(d_ne, 2),
        'attack_angle': attack_angle,
        'cb_nu_e_angle': cb_nu_e_angle,
        'flippin_lodge_deg': fl_offset,
        'oxyanion_stabilizers': oxy_stabilizers[:3],
        'pka_activators': activators[:3],
        'scaffold_de_kcal': scaffold_de,
        'scaffold_anchors': scaffold_anchors[:4],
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


def _write_covalent_html(path, info, mapper):
    lig = mapper.ligand_residue.resname.strip() if mapper.ligand_residue else 'LIG'
    stem = os.path.splitext(os.path.basename(mapper.structure_file))[0]
    oxy_html = ''.join(
        f"<tr><td>{_html.escape(x['residue'])}</td><td>{_html.escape(x['atom'])}</td><td>{x['distance']:.2f} Å</td></tr>"
        for x in info['oxyanion_stabilizers']
    ) or "<tr><td colspan=3>None within 3.8 Å</td></tr>"
    act_html = ''.join(
        f"<tr><td>{_html.escape(x['residue'])}</td><td>{_html.escape(x['atom'])}</td><td>{x['distance']:.2f} Å</td></tr>"
        for x in info['pka_activators']
    ) or "<tr><td colspan=3>None within 5.5 Å</td></tr>"
    doc = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<title>PandaMap Covalent Audit — {_html.escape(stem)} ({_html.escape(lig)})</title>
<style>body{{font-family:Helvetica,Arial,sans-serif;margin:28px auto;max-width:840px;color:#222}}
h1{{font-size:18px}} h2{{font-size:14px;color:#3C5488;border-bottom:1px solid #d9d9d9;padding-bottom:4px}}
table{{width:100%;border-collapse:collapse;font-size:13px;margin:8px 0}}
th,td{{text-align:left;padding:6px 8px;border-bottom:1px solid #e5e7eb}} th{{border-top:1.5px solid #222;border-bottom:1px solid #424242}}
</style></head><body>
<h1>Covalent Warhead &amp; Bürgi–Dunitz Audit: {_html.escape(stem)} · {_html.escape(lig)}</h1>
<p><b>State:</b> {_html.escape(info['state_label'])} | <b>Nu–E:</b> {info['distance_A']:.2f} Å |
<b>Attack α:</b> {info['attack_angle']}° | <b>Scaffold ΔE:</b> {info['scaffold_de_kcal']:+.2f} kcal/mol</p>
<h2>Oxyanion-Hole Stabilizers</h2><table><thead><tr><th>Residue</th><th>Atom</th><th>Distance</th></tr></thead><tbody>{oxy_html}</tbody></table>
<h2>Nucleophile pKa Microenvironment</h2><table><thead><tr><th>Residue</th><th>Atom</th><th>Distance</th></tr></thead><tbody>{act_html}</tbody></table>
</body></html>"""
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(doc)
    return path


def draw_covalent_map(mapper, output_file='covalent_map.png', dpi=300,
                      title=None, theme=None, interactive=True):
    """Draw the Nature 183 mm Covalent Warhead & Bürgi–Dunitz Geometry Audit."""
    apply_nature_typography()
    dark = _is_dark(theme)
    paper = '#12151A' if dark else '#FFFFFF'
    pal = {
        'paper': paper,
        'ink': '#E5E7EB' if dark else '#222222',
        'charcoal': '#9CA3AF' if dark else _NPG_CHARCOAL,
        'muted': '#6B7280' if dark else '#6E7681',
        'rule_mid': '#374151' if dark else '#BFC5CE',
        'rule_faint': '#242B35' if dark else '#E6E9EE',
        'navy': '#7CA0DC' if dark else _NPG_NAVY,
        'red': '#F06A57' if dark else _NPG_RED,
        'teal': '#22C7AA' if dark else _NPG_TEAL,
        'blue': '#5CC9E2' if dark else _NPG_BLUE,
        'red_wash': '#E64B3522' if dark else '#E64B3516',
        'teal_wash': '#00A08722' if dark else '#00A0871A',
    }

    info = analyze_covalent_warhead(mapper)
    lig_name = mapper.ligand_residue.resname.strip() if mapper.ligand_residue else 'LIG'
    stem = os.path.splitext(os.path.basename(mapper.structure_file))[0].upper()

    with plt.rc_context(_NATURE_RC):
        fig = plt.figure(figsize=(7.20, 4.35), facecolor=paper)
        if not info['has_warhead']:
            ax = fig.add_axes([0.05, 0.10, 0.90, 0.78])
            ax.set_facecolor(paper)
            ax.axis('off')
            fig.text(0.05, 0.94, title or f"Covalent warhead audit: {stem} · {lig_name}",
                     fontsize=7.6, fontweight='bold', color=pal['ink'], va='center')
            fig.add_artist(Line2D([0.05, 0.95], [0.90, 0.90], transform=fig.transFigure,
                                  color=pal['rule_mid'], lw=0.55))
            ax.text(0.5, 0.56, 'No covalent adduct or pre-covalent warhead within 4.8 Å',
                    ha='center', va='center', fontsize=8.0, fontweight='bold', color=pal['ink'])
            cn = info.get('closest_nucleophile')
            sub = (f"Closest protein nucleophile: {cn['residue']} {cn['atom_greek']} is "
                   f"{cn['distance']:.2f} Å from ligand {cn['ligand_atom']}."
                   if cn else "No reactive Cys/Ser/Thr/Lys/Tyr nucleophile found in the pocket.")
            ax.text(0.5, 0.44, sub, ha='center', va='center', fontsize=6.2, color=pal['charcoal'])
        else:
            gs = GridSpec(2, 2, figure=fig, width_ratios=[1.38, 1.0], height_ratios=[1.08, 1.0],
                          left=0.032, right=0.968, top=0.850, bottom=0.092, wspace=0.18, hspace=0.36)
            ax_a = fig.add_subplot(gs[:, 0])
            ax_b = fig.add_subplot(gs[0, 1])
            ax_c = fig.add_subplot(gs[1, 1])

            ang_str = f"Attack α = {info['attack_angle']:.1f}°" if info['attack_angle'] is not None else "Attack α = N/A"
            main_title = title or f"Covalent warhead & Bürgi–Dunitz audit: {stem} · {lig_name}"
            subtitle = (
                f"{info['state_label']} ({info['nucleophile_greek']}–{info['electrophile_atom']} = "
                f"{info['distance_A']:.2f} Å)  ·  {ang_str}  ·  Scaffold ΔE = {info['scaffold_de_kcal']:+.1f} kcal/mol"
            )
            fig.text(0.032, 0.955, main_title, fontsize=7.6, fontweight='bold', color=pal['ink'], va='center')
            fig.text(0.032, 0.924, subtitle, fontsize=5.8, color=pal['charcoal'], va='center')
            fig.add_artist(Line2D([0.032, 0.968], [0.903, 0.903], transform=fig.transFigure,
                                  color=pal['rule_mid'], lw=0.55))

            # ---- Panel a: Reaction Trajectory & Microenvironment ----
            ax_a.set_facecolor(paper)
            ax_a.set_xlim(-5.2, 5.4)
            ax_a.set_ylim(-3.9, 4.2)
            ax_a.set_aspect('equal')
            ax_a.axis('off')

            p_cb = (-3.15, -1.55)
            p_nu = (-1.95, -0.55) if info['is_adduct'] else (-2.35, 0.85)
            p_e = (0.0, 0.0)
            p_a = (1.50, 0.40)
            p_c = (2.75, -0.35)
            p_o = (2.75, -1.70)
            p_n = (3.95, 0.35)

            ax_axis = math.degrees(math.atan2(p_a[1] - p_e[1], p_a[0] - p_e[0]))
            ax_a.add_patch(Wedge(p_e, 3.05, ax_axis + 95, ax_axis + 120,
                                 fc=pal['teal_wash'], ec=pal['teal'], lw=0.75, ls='--', zorder=1))
            ax_a.text(-0.85, 2.35, 'Ideal BD cone\n(95°–120°)', ha='center', va='center',
                      fontsize=5.4, color=pal['teal'], fontweight='bold')

            for rad in (1.90, 3.60):
                ax_a.add_patch(Arc(p_e, 2 * rad, 2 * rad, theta1=120, theta2=255,
                                   ec=pal['rule_mid'], lw=0.65, ls=':', zorder=1))
            ax_a.text(-2.75, 1.65, '3.6 Å\npre-cov.', ha='center', va='center', fontsize=5.1, color=pal['muted'])

            # Nucleophile sidechain + reactive trajectory
            ax_a.plot([p_cb[0], p_nu[0]], [p_cb[1], p_nu[1]], color=pal['navy'], lw=1.6, zorder=3)
            ax_a.plot([p_nu[0], p_e[0]], [p_nu[1], p_e[1]], color=pal['red'],
                      lw=2.1 if info['is_adduct'] else 1.6,
                      ls='-' if info['is_adduct'] else '--', zorder=4)
            mx, my = 0.52 * p_nu[0], 0.52 * p_nu[1] - 0.35
            ax_a.text(mx, my, f"{info['distance_A']:.2f} Å\n({'adduct' if info['is_adduct'] else 'pre-cov.'})",
                      ha='center', va='top', fontsize=5.5, fontweight='bold', color=pal['red'],
                      bbox=dict(boxstyle='round,pad=0.14', fc=paper, ec='none', alpha=0.92))

            if info['attack_angle'] is not None:
                a_nu = math.degrees(math.atan2(p_nu[1] - p_e[1], p_nu[0] - p_e[0])) % 360
                ax_a.add_patch(Arc(p_e, 1.35, 1.35, theta1=ax_axis, theta2=a_nu,
                                   ec=pal['red'], lw=1.05, zorder=5))
                ax_a.text(-0.18, 0.90, f"α = {info['attack_angle']:.1f}°", ha='center', va='center',
                          fontsize=5.7, fontweight='bold', color=pal['red'],
                          bbox=dict(boxstyle='round,pad=0.12', fc=paper, ec='none', alpha=0.92))

            # Warhead skeleton
            nodes = [
                (p_nu, info['nucleophile_greek'], pal['navy'], paper, 0.36),
                (p_e, info['electrophile_atom'], pal['red'], paper, 0.36),
            ]
            if info['alpha_atom']:
                ax_a.plot([p_e[0], p_a[0]], [p_e[1], p_a[1]], color=pal['ink'], lw=1.6, zorder=3)
                nodes.append((p_a, info['alpha_atom'], pal['ink'], paper, 0.30))
            if info['carbonyl_atom']:
                ax_a.plot([p_a[0], p_c[0]], [p_a[1], p_c[1]], color=pal['ink'], lw=1.6, zorder=3)
                nodes.append((p_c, info['carbonyl_atom'], pal['ink'], paper, 0.30))
                if info['oxyanion_atom']:
                    ax_a.plot([p_c[0] - 0.08, p_o[0] - 0.08], [p_c[1], p_o[1]], color=pal['ink'], lw=1.3, zorder=3)
                    ax_a.plot([p_c[0] + 0.08, p_o[0] + 0.08], [p_c[1], p_o[1]], color=pal['ink'], lw=1.3, zorder=3)
                    nodes.append((p_o, info['oxyanion_atom'], pal['red'], paper, 0.32))
                if info['scaffold_atom']:
                    ax_a.plot([p_c[0], p_n[0]], [p_c[1], p_n[1]], color=pal['ink'], lw=1.6, zorder=3)
                    nodes.append((p_n, info['scaffold_atom'], pal['navy'], paper, 0.30))
            elif info['oxyanion_atom']:
                # Direct C=O / nitrile / sulfonyl attached to electrophile
                p_o_dir = (0.0, -1.55)
                ax_a.plot([p_e[0] - 0.08, p_o_dir[0] - 0.08], [p_e[1], p_o_dir[1]], color=pal['ink'], lw=1.3, zorder=3)
                ax_a.plot([p_e[0] + 0.08, p_o_dir[0] + 0.08], [p_e[1], p_o_dir[1]], color=pal['ink'], lw=1.3, zorder=3)
                nodes.append((p_o_dir, info['oxyanion_atom'], pal['red'], paper, 0.32))
                p_o = p_o_dir

            for (nx, ny), lbl, ec, fc, r in nodes:
                ax_a.add_patch(Circle((nx, ny), r, fc=fc, ec=ec, lw=1.2, zorder=6))
                ax_a.text(nx, ny, lbl, ha='center', va='center', fontsize=5.4, fontweight='bold', color=ec, zorder=7)

            ang_nu_lbl = f"\nCβ–{info['nucleophile_greek']}–E = {info['cb_nu_e_angle']:.0f}°" if info['cb_nu_e_angle'] else ""
            ax_a.text(-3.70, -2.25, f"{info['nucleophile_residue']} (Nu){ang_nu_lbl}",
                      ha='center', va='center', fontsize=5.6, fontweight='bold', color=pal['ink'], zorder=8,
                      bbox=dict(boxstyle='round,pad=0.25', fc=paper, ec=pal['navy'], lw=0.80))

            if info['pka_activators']:
                ar = info['pka_activators'][0]
                tx, ty = -3.35, 2.85
                ax_a.plot([p_nu[0], tx], [p_nu[1] + 0.35, ty - 0.45], color=pal['blue'], lw=1.0, ls='--', zorder=3)
                ax_a.text(tx, ty, f"{ar['residue']} ({ar['atom']})\npKa env. · {ar['distance']:.1f} Å",
                          ha='center', va='center', fontsize=5.4, color=pal['ink'], zorder=8,
                          bbox=dict(boxstyle='round,pad=0.24', fc=paper, ec=pal['blue'], lw=0.75))

            if info['oxyanion_stabilizers'] and info['oxyanion_atom']:
                ox = info['oxyanion_stabilizers'][0]
                tx, ty = p_o[0], -3.15
                ax_a.plot([p_o[0], tx], [p_o[1] - 0.32, ty + 0.42], color=pal['teal'], lw=1.1, ls='--', zorder=3)
                ax_a.text(tx, ty, f"{ox['residue']} ({ox['atom']})\nOxyanion H-bond · {ox['distance']:.2f} Å",
                          ha='center', va='center', fontsize=5.4, color=pal['ink'], zorder=8,
                          bbox=dict(boxstyle='round,pad=0.24', fc=paper, ec=pal['teal'], lw=0.75))

            anc_txt = ', '.join(info['scaffold_anchors'][:3]) or 'Pocket scaffold'
            ax_a.text(3.65, 2.55, f"Non-covalent scaffold\n{anc_txt}\nΔE = {info['scaffold_de_kcal']:+.1f} kcal/mol",
                      ha='center', va='center', fontsize=5.3, color=pal['ink'], zorder=8,
                      bbox=dict(boxstyle='round,pad=0.24', fc=paper, ec=pal['charcoal'], lw=0.70))
            anchor_pt = p_n if info['scaffold_atom'] else (p_a if info['alpha_atom'] else p_e)
            ax_a.plot([anchor_pt[0], 3.65], [anchor_pt[1] + 0.32, 1.90], color=pal['charcoal'], lw=0.8, ls=':', zorder=2)

            # ---- Panel b: Bürgi–Dunitz Feasibility Plot ----
            _style_ax(ax_b, pal)
            ax_b.set_xlim(1.3, 5.2)
            ax_b.set_ylim(55, 160)
            ax_b.axvspan(1.6, 2.10, color=pal['red_wash'], zorder=0)
            ax_b.add_patch(Rectangle((2.8, 95), 1.0, 25, fc=pal['teal_wash'], ec=pal['teal'], lw=0.7, ls='--', zorder=1))
            ax_b.axvline(2.10, color=pal['red'], lw=0.65, ls=':', zorder=1)
            ax_b.axhline(107.0, color=pal['teal'], lw=0.60, ls=':', zorder=1)

            plot_ang = info['attack_angle'] if info['attack_angle'] is not None else 107.0
            pt_col = pal['red'] if info['is_adduct'] else (pal['teal'] if 2.8 <= info['distance_A'] <= 3.8 and 95 <= plot_ang <= 120 else pal['navy'])
            ax_b.scatter([info['distance_A']], [plot_ang], s=56, fc=pt_col, ec=paper, lw=0.9, zorder=6)
            tx_b = min(4.35, info['distance_A'] + 0.55) if info['distance_A'] < 3.6 else max(2.2, info['distance_A'] - 1.1)
            ty_b = 76 if plot_ang >= 95 else 138
            ax_b.annotate(f"{lig_name}\n({info['distance_A']:.2f} Å, {plot_ang:.0f}°)",
                          xy=(info['distance_A'], plot_ang), xytext=(tx_b, ty_b),
                          fontsize=5.4, fontweight='bold', color=pt_col,
                          arrowprops=dict(arrowstyle='->', color=pt_col, lw=0.8), zorder=7)
            ax_b.text(1.85, 151, 'Adduct', ha='center', va='center', fontsize=5.1, color=pal['red'], fontweight='bold')
            ax_b.text(3.30, 126, 'Pre-covalent\nBD sweet spot', ha='center', va='bottom',
                      fontsize=5.1, color=pal['teal'], fontweight='bold')
            ax_b.text(5.10, 108.5, '107° ideal', ha='right', va='bottom', fontsize=4.9, color=pal['muted'])
            ax_b.set_xlabel('Nucleophile–electrophile distance d (Å)', fontsize=6.0, color=pal['charcoal'], labelpad=2.4)
            ax_b.set_ylabel('Attack angle α (°)', fontsize=6.0, color=pal['charcoal'], labelpad=2.4)

            # ---- Panel c: Covalent Readiness Booktabs Table ----
            ox_str = (f"{info['oxyanion_stabilizers'][0]['residue']} {info['oxyanion_stabilizers'][0]['atom']} "
                      f"({info['oxyanion_stabilizers'][0]['distance']:.2f} Å)"
                      if info['oxyanion_stabilizers'] else 'None ≤ 3.8 Å')
            act_str = (f"{info['pka_activators'][0]['residue']} ({info['pka_activators'][0]['distance']:.1f} Å)"
                       if info['pka_activators'] else 'Neutral')
            rows = [
                ('Reaction state', info['readiness'], pal['red'] if info['is_adduct'] else pal['teal'], True),
                ('Nu–E distance', f"{info['distance_A']:.2f} Å ({info['nucleophile_greek']}–{info['electrophile_atom']})", pal['red'], True),
                ('Attack angle α', f"{info['attack_angle']:.1f}°" if info['attack_angle'] is not None else 'N/A', pal['navy'], True),
                ('Flippin–Lodge Δ', f"{info['flippin_lodge_deg']:.1f}°" if info['flippin_lodge_deg'] is not None else 'N/A', pal['ink'], False),
                ('Oxyanion stabilizer', ox_str, pal['teal'] if info['oxyanion_stabilizers'] else pal['muted'], bool(info['oxyanion_stabilizers'])),
                ('pKa microenvironment', act_str, pal['blue'], False),
                ('Scaffold ΔE (Ki)', f"{info['scaffold_de_kcal']:+.2f} kcal/mol", pal['ink'], True),
            ]
            _draw_booktabs(ax_c, rows, pal, header=('Covalent & scaffold metric', 'Measured'))

            _stamp_headers(fig, [
                (ax_a, 'a', 'Warhead trajectory, oxyanion hole & activator'),
                (ax_b, 'b', 'Bürgi–Dunitz reactive feasibility map'),
                (ax_c, 'c', 'Covalent geometry & scaffold audit'),
            ], pal)
            leg = [
                Line2D([0], [0], color=pal['red'], lw=1.7, ls='-' if info['is_adduct'] else '--',
                       label='Covalent Nu–E bond' if info['is_adduct'] else 'Pre-covalent attack vector'),
                Line2D([0], [0], color=pal['teal'], lw=1.1, ls='--', label='Oxyanion H-bond / BD zone'),
                Line2D([0], [0], color=pal['blue'], lw=1.1, ls='--', label='pKa activator'),
                Line2D([0], [0], color=pal['navy'], lw=1.5, label='Nucleophile sidechain'),
            ]
            fig.legend(handles=leg, loc='lower center', bbox_to_anchor=(0.33, 0.014),
                       ncol=4, frameon=False, fontsize=5.4, handlelength=1.5,
                       columnspacing=1.1, labelcolor=pal['charcoal'])

        out_dir = os.path.dirname(os.path.abspath(output_file))
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        fig.savefig(output_file, dpi=dpi, facecolor=paper)
        plt.close(fig)

    if interactive and info['has_warhead'] and not output_file.lower().endswith('.html'):
        _write_covalent_html(os.path.splitext(output_file)[0] + '.html', info, mapper)
    logger.info(f"Covalent warhead audit saved to {output_file}")
    return output_file
