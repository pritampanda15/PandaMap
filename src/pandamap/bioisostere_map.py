"""
MedChem Scaffold-Hop & Bioisostere Blueprint (``--diagrams bioisostere``,
``analyze_bioisostere_fragments``, ``draw_bioisostere_map``).

Zero extra dependencies (pure NumPy + Matplotlib + BioPython). Decomposes the
ligand purely from its 2D/3D covalent bond graph into fused ring systems,
inter-ring linkers, and terminal substituents, fusing:

  * Fragment Group Efficiency ``GE = -ΔE_frag / N_heavy`` (from ``attribute_energies``),
  * Direct strong H-bond / metal / salt-bridge anchors,
  * Exact Shrake–Rupley atomic burial & unpaid buried polar atoms,
  * Empirical CSD torsion strain (from ``compute_torsion_strain``), and
  * Open subpocket growth bays & solvent/PROTAC exit vectors (from ``analyze_growth_vectors``)

into four actionable medicinal-chemistry edit zones (``Anchor / Keep``,
``Grow / Optimize``, ``Scaffold-Hop Safe``, ``Fix / Replace``) with a Nature
3-panel figure and companion HTML prescription report.
"""
from collections import deque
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
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyBboxPatch, Patch

from .desolvation_map import compute_atomic_sasa_burial
from .diagram import _element
from .energy_attribution import attribute_energies
from .figure_parts import (
    NATURE_FONT_RC,
    apply_nature_typography,
    colours,
    ligand_drawing,
    residue_label,
)
from .force_clamp import _draw_2d_skeleton
from .growth_map import analyze_growth_vectors
from .torsion_strain import compute_torsion_strain

logger = logging.getLogger("pandamap")

_NPG_TEAL = '#00A087'
_NPG_RED = '#E64B35'
_NPG_NAVY = '#3C5488'
_NPG_CYAN = '#0E7490'


def _is_dark(theme):
    c = colours(theme)
    rgb = to_rgb(c.get('paper', '#ffffff'))
    return (0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]) < 0.45


def _unit(v):
    n = float(np.linalg.norm(v))
    return v / n if n > 1e-9 else np.array([1.0, 0.0], dtype=float)


def analyze_bioisostere_fragments(mapper):
    """
    Decompose the ligand in ``mapper`` into fused ring systems, inter-ring
    linkers, and terminal substituents, computing Group Efficiency (GE),
    burial, strain, growth/exit vectors, and MedChem edit prescriptions.
    """
    if not getattr(mapper, 'interactions', None) or not any(mapper.interactions.values()):
        mapper.detect_interactions()

    lig_atoms = [a for a in mapper.ligand_atoms if _element(a) != 'H']
    prot_atoms = [a for a in mapper.protein_atoms if _element(a) != 'H']
    if not lig_atoms:
        raise ValueError("Bioisostere Blueprint requires at least one heavy ligand atom.")

    drawing = ligand_drawing(mapper.ligand_atoms)
    layout = drawing['layout']
    nb = layout['neighbours']

    attr = attribute_energies(mapper)
    atom_e = np.array([a['total'] for a in attr['atoms']], dtype=float)
    strain_data = compute_torsion_strain(mapper)
    growth_data = analyze_growth_vectors(mapper)
    _, _, _, burial = compute_atomic_sasa_burial(lig_atoms, prot_atoms)

    # Pure-graph fragment decomposition: merge fused rings sharing >= 1 atom
    merged_rings = []
    for rs in (set(r) for r in layout['rings']):
        hits = [m for m in merged_rings if m & rs]
        if hits:
            union = set(rs)
            for h in hits:
                union |= h
                merged_rings.remove(h)
            merged_rings.append(union)
        else:
            merged_rings.append(set(rs))

    in_ring = set().union(*merged_rings) if merged_rings else set()
    non_ring = [i for i in range(len(lig_atoms)) if i not in in_ring]

    fragments = []
    for idx_r, rs in enumerate(sorted(merged_rings, key=lambda s: -len(s)), 1):
        fragments.append({'id': f"R{idx_r}", 'kind': 'Ring system', 'atoms': sorted(rs)})

    visited = set()
    l_cnt, s_cnt = 0, 0
    for u in non_ring:
        if u in visited:
            continue
        comp = []
        q = deque([u])
        visited.add(u)
        while q:
            cur = q.popleft()
            comp.append(cur)
            for nxt in nb[cur]:
                if nxt not in in_ring and nxt not in visited:
                    visited.add(nxt)
                    q.append(nxt)
        touched_rings = set()
        for a_i in comp:
            for nxt in nb[a_i]:
                for r_id, rs in enumerate(merged_rings):
                    if nxt in rs:
                        touched_rings.add(r_id)
        if len(touched_rings) >= 2:
            l_cnt += 1
            fragments.append({'id': f"L{l_cnt}", 'kind': 'Linker', 'atoms': sorted(comp)})
        else:
            s_cnt += 1
            fragments.append({'id': f"S{s_cnt}", 'kind': 'Substituent', 'atoms': sorted(comp)})

    if not fragments:
        fragments.append({'id': 'F1', 'kind': 'Core', 'atoms': list(range(len(lig_atoms)))})

    # Map per-atom torsion strain, growth bays, exits, & direct H-bonds
    atom_strain = np.zeros(len(lig_atoms), dtype=float)
    for rot in strain_data.get('rotors', ()):
        for k in rot.get('bond', ()):
            if 0 <= k < len(lig_atoms):
                atom_strain[k] = max(atom_strain[k], float(rot.get('strain_kcal', 0.0)))

    bay_map = {v['atom_idx']: v for v in growth_data.get('growth_vectors', ())}
    exit_map = {v['atom_idx']: v for v in growth_data.get('solvent_exits', ())}

    chains = {
        hit['protein_residue'].get_parent().id
        for hits in (mapper.interactions or {}).values()
        for hit in hits
        if hit.get('protein_residue') is not None and hit['protein_residue'].get_parent() is not None
    }
    show_chain = len(chains) > 1

    hb_all = {}
    hb_strong = {}
    for itype in ('hydrogen_bonds', 'metal_coordination', 'ionic'):
        for h in (mapper.interactions or {}).get(itype, ()):
            la = h.get('ligand_atom')
            res = h.get('protein_residue')
            dist = float(h.get('distance', 3.5))
            if la is None or res is None:
                continue
            rlbl = residue_label(res, show_chain)
            if itype in ('hydrogen_bonds', 'metal_coordination') or dist <= 4.0:
                hb_all[id(la)] = (rlbl, dist)
            if (
                (itype == 'hydrogen_bonds' and dist <= 3.05)
                or itype == 'metal_coordination'
                or (itype == 'ionic' and dist <= 3.6)
            ):
                hb_strong[id(la)] = (rlbl, dist)

    for f in fragments:
        idxs = f['atoms']
        f['n_heavy'] = len(idxs)
        f['atom_names'] = [lig_atoms[k].get_name().strip() for k in idxs]
        f['de'] = round(float(atom_e[idxs].sum()), 2)
        f['ge'] = round(-float(atom_e[idxs].sum()) / max(1, len(idxs)), 3)
        f['mean_burial'] = round(float(burial[idxs].mean()), 3)
        f['max_strain'] = round(float(atom_strain[idxs].max()), 2)
        strong_hits = [hb_strong[id(lig_atoms[k])] for k in idxs if id(lig_atoms[k]) in hb_strong]
        bays = [bay_map[k] for k in idxs if k in bay_map]
        exits = [exit_map[k] for k in idxs if k in exit_map]
        unpaid = [
            k for k in idxs
            if _element(lig_atoms[k]) in ('N', 'O') and burial[k] >= 0.70 and id(lig_atoms[k]) not in hb_all
        ]
        f['n_unpaid'] = len(unpaid)

        if strong_hits:
            res_p, dist_p = strong_hits[0]
            f['action'] = 'Anchor / Keep'
            f['note'] = f"Key {res_p} H-bond ({dist_p:.1f} Å) · preserve core"
        elif f['kind'] == 'Substituent' and f['max_strain'] >= 1.25 and unpaid and f['ge'] < 0.30:
            ua = lig_atoms[unpaid[0]].get_name().strip()
            f['action'] = 'Fix / Replace'
            f['note'] = f"Unpaid {ua} + {f['max_strain']:.1f} kcal/mol strain → replace O"
        elif f['de'] > 0.3 or (f['kind'] == 'Linker' and unpaid and f['ge'] < 0.08):
            f['action'] = 'Fix / Replace'
            ua = lig_atoms[unpaid[0]].get_name().strip() if unpaid else f['id']
            f['note'] = f"Buried unpaid {ua} (GE {f['ge']:.2f}) → bioisostere"
        elif (exits or (bays and f['kind'] == 'Substituent')) and f['mean_burial'] < 0.88:
            f['action'] = 'Grow / Optimize'
            if exits and bays:
                f['note'] = f"{exits[0]['depth_A']:.1f} Å exit + {bays[0]['volume_A3']} Å³ bay → grow / PROTAC"
            elif exits:
                f['note'] = f"{exits[0]['depth_A']:.1f} Å solvent exit → PROTAC / ADME tune"
            else:
                f['note'] = f"{bays[0]['depth_A']:.1f} Å ({bays[0]['volume_A3']} Å³) subpocket → grow vector"
        elif f['ge'] >= 0.30 and f['mean_burial'] >= 0.85:
            f['action'] = 'Anchor / Keep'
            f['note'] = f"Deep buried high-GE ({f['ge']:.2f}, {100 * f['mean_burial']:.0f}%) → keep"
        else:
            f['action'] = 'Scaffold-Hop Safe'
            if bays:
                f['note'] = f"Low GE ({f['ge']:.2f}) + {bays[0]['depth_A']:.1f} Å bay → core-hop / grow"
            else:
                f['note'] = f"Geometry spacer (GE {f['ge']:.2f}, no H-bond) → core-hop"

    fragments.sort(key=lambda f: -f['ge'])
    counts = {
        k: sum(1 for f in fragments if f['action'] == k)
        for k in ('Anchor / Keep', 'Grow / Optimize', 'Scaffold-Hop Safe', 'Fix / Replace')
    }
    return {
        'lig_atoms': lig_atoms,
        'drawing': drawing,
        'fragments': fragments,
        'counts_by_action': counts,
    }


def _write_bioisostere_html(path, data, mapper):
    lig = mapper.ligand_residue.resname.strip() if mapper.ligand_residue else 'LIG'
    stem = os.path.splitext(os.path.basename(mapper.structure_file))[0].upper()
    rows = ''.join(
        f"<tr><td><b>{_html.escape(f['id'])}</b></td><td>{_html.escape(f['kind'])}</td>"
        f"<td>{f['n_heavy']}</td><td>{f['ge']:.2f}</td><td>{f['de']:+.2f}</td>"
        f"<td>{100 * f['mean_burial']:.0f}%</td><td>{f['max_strain']:.2f}</td>"
        f"<td><b>{_html.escape(f['action'])}</b></td><td>{_html.escape(f['note'])}</td></tr>"
        for f in data['fragments']
    )
    doc = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<title>PandaMap Bioisostere Blueprint — {_html.escape(stem)} ({_html.escape(lig)})</title>
<style>body{{font-family:Arial,Helvetica,sans-serif;margin:28px auto;max-width:940px;color:#1A202C;line-height:1.45}}
h1{{font-size:19px;margin-bottom:4px}} p.sub{{color:#526071;font-size:13px;margin-top:0}}
h2{{font-size:14px;color:#3C5488;border-bottom:1px solid #E2E8F0;padding-bottom:4px;margin-top:22px}}
table{{width:100%;border-collapse:collapse;font-size:13px}}
th,td{{text-align:left;padding:6px 9px;border-bottom:1px solid #E2E8F0}}
th{{border-top:1.5px solid #1A202C;border-bottom:1.2px solid #526071;background:#F8FAFC}}</style></head><body>
<h1>MedChem Scaffold-Hop &amp; Bioisostere Blueprint: {_html.escape(stem)} · {_html.escape(lig)}</h1>
<p class="sub">{len(data['fragments'])} decomposed fragments ·
Keep: <b>{data['counts_by_action']['Anchor / Keep']}</b> ·
Grow: <b>{data['counts_by_action']['Grow / Optimize']}</b> ·
Core-Hop: <b>{data['counts_by_action']['Scaffold-Hop Safe']}</b> ·
Fix/Replace: <b>{data['counts_by_action']['Fix / Replace']}</b></p>
<h2>Fragment Group Efficiency &amp; Medicinal Chemistry Prescriptions</h2>
<table><thead><tr><th>ID</th><th>Type</th><th>N</th><th>GE</th><th>ΔE (kcal/mol)</th><th>Burial</th><th>Max Strain</th><th>Action</th><th>Prescription</th></tr></thead>
<tbody>{rows}</tbody></table></body></html>"""
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(doc)
    return path


def draw_bioisostere_map(mapper, output_file='bioisostere_map.png', dpi=300,
                         title=None, theme=None, interactive=True):
    """
    Render the Nature 183 mm MedChem Scaffold-Hop & Bioisostere Blueprint and
    optional offline companion ``.html`` prescription table.
    """
    apply_nature_typography()
    data = analyze_bioisostere_fragments(mapper)
    dark = _is_dark(theme)
    paper = '#11161D' if dark else '#FFFFFF'
    ink = '#E5E7EB' if dark else '#1A202C'
    sub = '#9CA3AF' if dark else '#526071'
    grid = '#2D3748' if dark else '#E2E8F0'
    card = '#1A202C' if dark else '#F8FAFC'
    edit_colors = {
        'Anchor / Keep': '#7CA0DC' if dark else _NPG_NAVY,
        'Scaffold-Hop Safe': '#22B8CF' if dark else _NPG_CYAN,
        'Grow / Optimize': '#22C7AA' if dark else _NPG_TEAL,
        'Fix / Replace': '#F06A57' if dark else _NPG_RED,
    }

    lig_atoms = data['lig_atoms']
    drawing = data['drawing']
    pts = drawing['pts']
    bonds = drawing['layout']['bonds']
    fragments = data['fragments']

    lig_name = mapper.ligand_residue.resname.strip() if mapper.ligand_residue else 'LIG'
    stem = os.path.splitext(os.path.basename(mapper.structure_file))[0].upper()

    with plt.rc_context(NATURE_FONT_RC):
        fig = plt.figure(figsize=(11.2, 6.7), facecolor=paper)
        ax_a = fig.add_axes([0.030, 0.105, 0.530, 0.755])
        ax_b = fig.add_axes([0.625, 0.495, 0.345, 0.360])
        ax_c = fig.add_axes([0.605, 0.085, 0.370, 0.335])
        ax_c.axis('off')
        for ax in (ax_a, ax_b):
            ax.set_facecolor(paper)

        main_title = title or f"MedChem Scaffold-Hop & Bioisostere Blueprint: {stem} · {lig_name}"
        fig.text(0.032, 0.960, main_title, fontsize=11.5, fontweight='bold', color=ink, va='top')
        fig.text(
            0.032, 0.928,
            f"{len(fragments)} decomposed fragments (rings, linkers, substituents)  ·  "
            f"fuses Group Efficiency (GE), H-bond anchors, burial, torsion strain & growth clearance",
            fontsize=7.8, color=sub, va='top',
        )
        fig.add_artist(Line2D([0.032, 0.968], [0.900, 0.900], transform=fig.transFigure, color=grid, lw=0.75))

        # Panel a: 2D Fragment Edit Zones
        for f in fragments:
            col = edit_colors[f['action']]
            for k in f['atoms']:
                ax_a.add_patch(Circle(pts[k], 0.52, fc=col, ec='none', alpha=0.20, zorder=2))
            for i, j in bonds:
                if i in f['atoms'] and j in f['atoms']:
                    ax_a.plot(
                        [pts[i, 0], pts[j, 0]], [pts[i, 1], pts[j, 1]],
                        color=col, lw=10.5, solid_capstyle='round', alpha=0.18, zorder=1.8,
                    )

        _draw_2d_skeleton(
            ax_a, drawing, getattr(mapper, 'ligand_charges', None),
            lw=2.1, col=ink, paper=paper, het_fs=6.6,
        )

        placed = []
        ctr_2d = pts.mean(axis=0)
        for f in fragments[:9]:
            col = edit_colors[f['action']]
            fc_xy = pts[f['atoms']].mean(axis=0)
            out_v = _unit(fc_xy - ctr_2d)
            tx, ty = fc_xy + out_v * 2.10
            for mult in (1.95, 2.35, 2.75):
                for ang in (0, 0.45, -0.45, 0.95, -0.95, 1.45, -1.45):
                    ca, sa = math.cos(ang), math.sin(ang)
                    v = np.array([out_v[0] * ca - out_v[1] * sa, out_v[0] * sa + out_v[1] * ca])
                    cand = fc_xy + v * mult
                    clear_mol = all(np.linalg.norm(cand - pts[k]) > 1.70 for k in range(len(lig_atoms)))
                    if clear_mol and all(abs(cand[0] - px0) > 2.6 or abs(cand[1] - py0) > 1.05 for px0, py0 in placed):
                        tx, ty = cand
                        break
                else:
                    continue
                break
            placed.append((tx, ty))
            ax_a.plot([fc_xy[0], tx], [fc_xy[1], ty], color=col, lw=0.85, ls=':', zorder=7)
            ax_a.text(
                tx, ty, f"{f['id']} ({f['kind'].split()[0]})\n{f['action']} · GE {f['ge']:.2f}",
                fontsize=5.8, fontweight='bold', color=col, ha='center', va='center', zorder=10,
                bbox=dict(boxstyle='round,pad=0.20', fc=paper, ec=col, lw=1.0, alpha=0.96),
            )

        lim = float(np.abs(pts).max()) + 3.0
        ax_a.set_xlim(-lim, lim)
        ax_a.set_ylim(-lim, lim)
        ax_a.set_aspect('equal')
        ax_a.axis('off')
        ax_a.text(0.0, 1.02, 'a', transform=ax_a.transAxes, fontsize=10.5, fontweight='bold', color=ink)
        ax_a.text(0.04, 1.02, '2D fragment edit blueprint (rings, linkers & substituents)', transform=ax_a.transAxes,
                  fontsize=7.9, fontweight='bold', color=ink)
        ax_a.legend(
            handles=[Patch(fc=col, alpha=0.82, label=lbl) for lbl, col in edit_colors.items()],
            loc='lower center', bbox_to_anchor=(0.5, -0.07), ncol=2, frameon=False, fontsize=6.4, labelcolor=ink,
        )

        # Panel b: Group Efficiency Ranking
        show_f = fragments[:8]
        ys = np.arange(len(show_f))
        ges = [f['ge'] for f in show_f]
        bcols = [edit_colors[f['action']] for f in show_f]
        ax_b.axvline(0.30, color=sub, lw=0.85, ls='--', alpha=0.55, zorder=1)
        ax_b.text(0.305, -0.58, 'LE ≥ 0.30', fontsize=5.6, color=sub, style='italic', ha='left', va='bottom')
        ax_b.barh(ys, ges, height=0.62, color=bcols, alpha=0.88, zorder=3)
        for y, f in zip(ys, show_f):
            ax_b.text(
                max(0.02, f['ge']) + 0.015, y, f"GE {f['ge']:.2f}  (ΔE {f['de']:+.1f})",
                fontsize=6.0, fontweight='bold', color=edit_colors[f['action']], va='center', zorder=5,
                bbox=dict(boxstyle='square,pad=0.06', fc=paper, ec='none', alpha=0.82),
            )
        ax_b.set_yticks(ys)
        ax_b.set_yticklabels(
            [f"{f['id']} · {f['kind']} (n={f['n_heavy']})" for f in show_f],
            fontsize=6.5, fontweight='bold', color=ink,
        )
        ax_b.invert_yaxis()
        ax_b.set_xlim(min(0.0, min(ges) - 0.05), max(0.68, max(ges) + 0.28))
        ax_b.set_xlabel(r'Group Efficiency  $\mathrm{GE} = -\Delta E_{\mathrm{frag}} / N_{\mathrm{heavy}}$  (kcal/mol)', fontsize=6.9, color=sub)
        ax_b.tick_params(axis='x', labelsize=6.3, colors=sub)
        ax_b.grid(axis='x', color=grid, lw=0.5)
        ax_b.spines['top'].set_visible(False)
        ax_b.spines['right'].set_visible(False)
        ax_b.spines['left'].set_color(grid)
        ax_b.spines['bottom'].set_color(grid)
        ax_b.text(-0.26, 1.06, 'b', transform=ax_b.transAxes, fontsize=10.5, fontweight='bold', color=ink)
        ax_b.text(-0.16, 1.06, 'Fragment Group Efficiency (GE) ranking', transform=ax_b.transAxes, fontsize=7.8, fontweight='bold', color=ink)

        # Panel c: Actionable MedChem Edit Prescription Card
        ax_c.text(0.0, 1.02, 'c', transform=ax_c.transAxes, fontsize=10.5, fontweight='bold', color=ink)
        ax_c.text(0.06, 1.02, 'Medicinal chemistry edit prescriptions', transform=ax_c.transAxes, fontsize=7.8, fontweight='bold', color=ink)
        ax_c.add_patch(FancyBboxPatch(
            (0.0, 0.0), 1.0, 0.94, boxstyle='round,pad=0.02,rounding_size=0.03',
            fc=card, ec=grid, lw=0.9, transform=ax_c.transAxes,
        ))
        card_f = show_f[:6]
        y_row = 0.84
        step_y = min(0.145, 0.78 / max(1, len(card_f)))
        for f in card_f:
            col = edit_colors[f['action']]
            ax_c.add_patch(FancyBboxPatch(
                (0.03, y_row - 0.035), 0.12, 0.078, boxstyle='round,pad=0.01,rounding_size=0.02',
                fc=col, ec='none', transform=ax_c.transAxes,
            ))
            ax_c.text(0.09, y_row + 0.004, f['id'], fontsize=6.3, fontweight='bold', color='#FFFFFF',
                      ha='center', va='center', transform=ax_c.transAxes)
            ax_c.text(0.18, y_row + 0.004, f"{f['action']}:", fontsize=6.2, fontweight='bold', color=col,
                      va='center', transform=ax_c.transAxes)
            ax_c.text(0.45, y_row + 0.004, f['note'], fontsize=5.9, color=ink,
                      va='center', transform=ax_c.transAxes)
            y_row -= step_y

        os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)
        fig.savefig(output_file, dpi=dpi, facecolor=paper)
        plt.close(fig)

    if interactive:
        html_path = os.path.splitext(output_file)[0] + '.html'
        _write_bioisostere_html(html_path, data, mapper)

    logger.info(
        f"Bioisostere Blueprint saved to {output_file} "
        f"({len(fragments)} fragments: {data['counts_by_action']})"
    )
    return output_file
