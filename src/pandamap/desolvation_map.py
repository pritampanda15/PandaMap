"""
Desolvation "Water-Tax" & Burial ROI Map (``--diagrams desolv``,
``compute_atomic_sasa_burial``, ``analyze_desolvation_roi``,
``draw_desolvation_map``).

Zero extra dependencies (pure NumPy + Matplotlib + BioPython). Runs an exact
92-point Fibonacci sphere Shrake–Rupley 1.4 Å water-probe burial calculation
on every ligand heavy atom and contrasts:

  * **Desolvation water tax (+kcal/mol)** paid when burying a polar atom out
    of bulk water (scaled up for formally charged ``NH2+`` / ``O-`` species),
  * **Polar interaction payback (−kcal/mol)** earned via distance-calibrated
    H-bonds, salt bridges, metal coordination, water bridges, and halogen bonds,
  * **Hydrophobic solvent-release gain (−kcal/mol)** proportional to buried
    apolar surface area ``ΔSASA``.

Renders a 3-panel Nature figure:
  a) 2D atomic split-ring solvation gauges (outer arc = % buried; fill = net ROI).
  b) Per-atom desolvation tax vs. payback budget waterfall.
  c) Atomic burial vs. net ROI phase portrait flagging unpaid polar traps.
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
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Patch, Wedge

from .diagram import _element
from .figure_parts import NATURE_FONT_RC, apply_nature_typography, colours, ligand_drawing
from .force_clamp import _draw_2d_skeleton
from .validation import radius_of

logger = logging.getLogger("pandamap")

_NPG_TEAL = '#00A087'
_NPG_RED = '#E64B35'
_NPG_SKY = '#4DBBD5'


def _is_dark(theme):
    c = colours(theme)
    rgb = to_rgb(c.get('paper', '#ffffff'))
    return (0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]) < 0.45


def _unit(v):
    n = float(np.linalg.norm(v))
    return v / n if n > 1e-9 else np.array([1.0, 0.0], dtype=float)


def _fibonacci_sphere(n=92):
    idx = np.arange(n, dtype=float) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n)
    theta = np.pi * (1.0 + 5.0 ** 0.5) * idx
    return np.column_stack([
        np.sin(phi) * np.cos(theta),
        np.sin(phi) * np.sin(theta),
        np.cos(phi),
    ])


def compute_atomic_sasa_burial(lig_atoms, prot_atoms, probe=1.4, n_pts=92):
    """
    Exact Shrake–Rupley isolated vs. protein-bound atomic SASA (Å²) and
    fractional burial ``[0, 1]`` per ligand heavy atom.
    """
    n_lig = len(lig_atoms)
    if n_lig == 0:
        empty = np.zeros(0, dtype=float)
        return empty, empty, empty, empty

    sph = _fibonacci_sphere(n_pts)
    lig_xyz = np.array([a.coord for a in lig_atoms], dtype=float)
    lig_r = np.array([radius_of(a) + probe for a in lig_atoms], dtype=float)

    if prot_atoms:
        prot_xyz = np.array([a.coord for a in prot_atoms], dtype=float)
        prot_r = np.array([radius_of(a) + probe for a in prot_atoms], dtype=float)
        near = np.linalg.norm(prot_xyz[:, None, :] - lig_xyz[None, :, :], axis=2).min(axis=1) < 8.5
        p_xyz = prot_xyz[near]
        p_r2 = (prot_r[near]) ** 2
    else:
        p_xyz = np.zeros((0, 3), dtype=float)
        p_r2 = np.zeros(0, dtype=float)

    sasa_free = np.zeros(n_lig, dtype=float)
    sasa_bound = np.zeros(n_lig, dtype=float)
    for i in range(n_lig):
        ri = lig_r[i]
        pts = lig_xyz[i] + ri * sph
        area_per = 4.0 * math.pi * (ri ** 2) / n_pts
        occ_self = np.zeros(n_pts, dtype=bool)
        for k in range(n_lig):
            if k == i:
                continue
            d2 = np.sum((pts - lig_xyz[k]) ** 2, axis=1)
            occ_self |= (d2 < lig_r[k] ** 2)
        free_mask = ~occ_self
        sasa_free[i] = float(free_mask.sum()) * area_per
        if len(p_xyz):
            p_close = np.sum((p_xyz - lig_xyz[i]) ** 2, axis=1) < (ri + 3.8) ** 2
            occ_prot = np.zeros(n_pts, dtype=bool)
            for px, r2 in zip(p_xyz[p_close], p_r2[p_close]):
                occ_prot |= (np.sum((pts - px) ** 2, axis=1) < r2)
            bound_mask = free_mask & (~occ_prot)
        else:
            bound_mask = free_mask
        sasa_bound[i] = float(bound_mask.sum()) * area_per

    delta_sasa = np.maximum(0.0, sasa_free - sasa_bound)
    burial_frac = np.where(sasa_free > 1e-3, delta_sasa / np.maximum(sasa_free, 1e-3), 1.0)
    return sasa_free, sasa_bound, delta_sasa, np.clip(burial_frac, 0.0, 1.0)


def analyze_desolvation_roi(mapper, probe=1.4, n_pts=92):
    """
    Compute per-atom Shrake–Rupley burial, polar desolvation tax, polar contact
    payback, hydrophobic release gain, and net desolvation ROI (kcal/mol).
    """
    if not getattr(mapper, 'interactions', None) or not any(mapper.interactions.values()):
        mapper.detect_interactions()

    lig_atoms = [a for a in mapper.ligand_atoms if _element(a) != 'H']
    prot_atoms = [a for a in mapper.protein_atoms if _element(a) != 'H']
    if not lig_atoms:
        raise ValueError("Desolvation Map requires at least one heavy ligand atom.")

    sasa_free, sasa_bound, delta_sasa, burial = compute_atomic_sasa_burial(
        lig_atoms, prot_atoms, probe=probe, n_pts=n_pts
    )
    lig_charges = getattr(mapper, 'ligand_charges', None) or {}
    lig_id = {id(a): i for i, a in enumerate(lig_atoms)}

    hb_pay = np.zeros(len(lig_atoms), dtype=float)
    for itype, credit in (
        ('hydrogen_bonds', -3.65),
        ('ionic', -4.20),
        ('metal_coordination', -4.40),
        ('water_bridges', -1.95),
        ('halogen_bonds', -1.55),
    ):
        for hit in (mapper.interactions or {}).get(itype, ()):
            li = lig_id.get(id(hit.get('ligand_atom')))
            if li is not None:
                dist = float(hit.get('distance', 3.0))
                if itype == 'ionic':
                    scale = float(np.clip(math.exp(-max(0.0, dist - 3.2) / 1.4), 0.18, 1.15))
                else:
                    scale = float(np.clip(1.22 - 0.55 * max(0.0, dist - 2.65), 0.52, 1.22))
                hb_pay[li] += credit * scale

    polar_tax_base = {'N': 3.3, 'O': 3.0, 'S': 1.1, 'P': 3.6}
    desolv_tax = np.zeros(len(lig_atoms), dtype=float)
    hydro_gain = np.zeros(len(lig_atoms), dtype=float)
    for i, a in enumerate(lig_atoms):
        el = _element(a)
        chg_info = lig_charges.get(id(a)) or getattr(a, '_pandamap_perceived', None)
        is_charged = bool(chg_info and chg_info.get('charge', 0) != 0)
        if el in polar_tax_base:
            tax_mult = 1.35 if is_charged else 1.0
            desolv_tax[i] = polar_tax_base[el] * tax_mult * burial[i]
        else:
            hydro_gain[i] = -0.028 * delta_sasa[i]

    net_roi = desolv_tax + hb_pay + hydro_gain

    atom_rows = []
    traps = []
    for i, a in enumerate(lig_atoms):
        el = _element(a)
        is_pol = el in ('N', 'O', 'S', 'P')
        if burial[i] < 0.35:
            status = 'SOLV'
        elif is_pol and net_roi[i] > 0.35 and burial[i] >= 0.50:
            status = 'TAX!'
            traps.append(i)
        elif net_roi[i] <= -0.15:
            status = 'PAID'
        else:
            status = 'EVEN'
        atom_rows.append({
            'index': i,
            'atom': a.get_name().strip(),
            'element': el,
            'sasa_free_A2': round(float(sasa_free[i]), 2),
            'sasa_bound_A2': round(float(sasa_bound[i]), 2),
            'delta_sasa_A2': round(float(delta_sasa[i]), 2),
            'burial_pct': round(100.0 * float(burial[i]), 1),
            'desolv_tax_kcal': round(float(desolv_tax[i]), 2),
            'polar_payback_kcal': round(float(hb_pay[i]), 2),
            'hydrophobic_gain_kcal': round(float(hydro_gain[i]), 2),
            'net_roi_kcal': round(float(net_roi[i]), 2),
            'status': status,
        })

    return {
        'lig_atoms': lig_atoms,
        'sasa_free': sasa_free,
        'sasa_bound': sasa_bound,
        'delta_sasa': delta_sasa,
        'burial': burial,
        'desolv_tax': desolv_tax,
        'polar_payback': hb_pay,
        'hydro_gain': hydro_gain,
        'net_roi': net_roi,
        'trap_indices': traps,
        'n_unpaid_traps': len(traps),
        'mean_burial_pct': round(100.0 * float(burial.mean()), 1),
        'total_polar_tax_kcal': round(float(desolv_tax.sum()), 2),
        'total_payback_kcal': round(float(hb_pay.sum()), 2),
        'total_hydro_gain_kcal': round(float(hydro_gain.sum()), 2),
        'total_net_roi_kcal': round(float(net_roi.sum()), 2),
        'atoms': atom_rows,
    }


def _write_desolv_html(path, data, mapper):
    lig = mapper.ligand_residue.resname.strip() if mapper.ligand_residue else 'LIG'
    stem = os.path.splitext(os.path.basename(mapper.structure_file))[0].upper()
    rows = sorted(data['atoms'], key=lambda r: -r['net_roi_kcal'])
    body_rows = ''.join(
        f"<tr><td><b>{_html.escape(r['atom'])}</b> ({_html.escape(r['element'])})</td>"
        f"<td>{r['burial_pct']:.0f}%</td><td>{r['desolv_tax_kcal']:+.2f}</td>"
        f"<td>{r['polar_payback_kcal']:+.2f}</td><td>{r['hydrophobic_gain_kcal']:+.2f}</td>"
        f"<td><b>{r['net_roi_kcal']:+.2f}</b></td><td>{_html.escape(r['status'])}</td></tr>"
        for r in rows
    )
    doc = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<title>PandaMap Desolvation ROI — {_html.escape(stem)} ({_html.escape(lig)})</title>
<style>body{{font-family:Arial,Helvetica,sans-serif;margin:28px auto;max-width:880px;color:#1A202C;line-height:1.45}}
h1{{font-size:19px;margin-bottom:4px}} p.sub{{color:#526071;font-size:13px;margin-top:0}}
h2{{font-size:14px;color:#3C5488;border-bottom:1px solid #E2E8F0;padding-bottom:4px;margin-top:22px}}
table{{width:100%;border-collapse:collapse;font-size:13px}}
th,td{{text-align:left;padding:6px 10px;border-bottom:1px solid #E2E8F0}}
th{{border-top:1.5px solid #1A202C;border-bottom:1.2px solid #526071;background:#F8FAFC}}</style></head><body>
<h1>Desolvation 'Water-Tax' &amp; Burial ROI Map: {_html.escape(stem)} · {_html.escape(lig)}</h1>
<p class="sub">Mean burial: <b>{data['mean_burial_pct']:.0f}%</b> ·
Polar water tax: <b>{data['total_polar_tax_kcal']:+.1f}</b> vs payback <b>{data['total_payback_kcal']:+.1f}</b>
+ hydrophobic gain <b>{data['total_hydro_gain_kcal']:+.1f} kcal/mol</b> ·
<b>{data['n_unpaid_traps']}</b> unpaid polar trap(s)</p>
<h2>Per-Atom Desolvation Budget Ledger (kcal/mol)</h2>
<table><thead><tr><th>Atom</th><th>Burial</th><th>Water Tax (+)</th><th>Polar Payback (−)</th><th>Hydrophobic (−)</th><th>Net ROI</th><th>Status</th></tr></thead>
<tbody>{body_rows}</tbody></table></body></html>"""
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(doc)
    return path


def draw_desolvation_map(mapper, output_file='desolvation_map.png', dpi=300,
                         title=None, theme=None, interactive=True):
    """
    Render the Nature 183 mm Desolvation 'Water-Tax' & Burial ROI Map and
    optional offline companion ``.html`` ledger.
    """
    apply_nature_typography()
    data = analyze_desolvation_roi(mapper)
    dark = _is_dark(theme)
    paper = '#11161D' if dark else '#FFFFFF'
    ink = '#E5E7EB' if dark else '#1A202C'
    sub = '#9CA3AF' if dark else '#526071'
    grid = '#2D3748' if dark else '#E2E8F0'
    teal = '#22C7AA' if dark else _NPG_TEAL
    red = '#F06A57' if dark else _NPG_RED
    sky = '#5CC9E2' if dark else _NPG_SKY
    slate = '#94A3B8' if dark else '#64748B'

    lig_atoms = data['lig_atoms']
    burial = data['burial']
    desolv_tax = data['desolv_tax']
    hb_pay = data['polar_payback']
    hydro_gain = data['hydro_gain']
    net_roi = data['net_roi']
    drawing = ligand_drawing(mapper.ligand_atoms)
    pts = drawing['pts']

    status_color = {'PAID': teal, 'TAX!': red, 'SOLV': sky, 'EVEN': slate}
    lig_name = mapper.ligand_residue.resname.strip() if mapper.ligand_residue else 'LIG'
    stem = os.path.splitext(os.path.basename(mapper.structure_file))[0].upper()

    with plt.rc_context(NATURE_FONT_RC):
        fig = plt.figure(figsize=(11.2, 6.7), facecolor=paper)
        ax_a = fig.add_axes([0.030, 0.100, 0.525, 0.760])
        ax_b = fig.add_axes([0.625, 0.510, 0.345, 0.345])
        ax_c = fig.add_axes([0.625, 0.100, 0.345, 0.320])
        for ax in (ax_a, ax_b, ax_c):
            ax.set_facecolor(paper)

        main_title = title or f"Desolvation 'Water-Tax' & Burial ROI Map: {stem} · {lig_name}"
        fig.text(0.032, 0.960, main_title, fontsize=11.5, fontweight='bold', color=ink, va='top')
        fig.text(
            0.032, 0.928,
            f"Shrake–Rupley 1.4 Å probe  ·  mean burial {data['mean_burial_pct']:.0f}%  ·  "
            f"polar water tax {data['total_polar_tax_kcal']:+.1f} vs payback {data['total_payback_kcal']:+.1f} "
            f"+ hydrophobic gain {data['total_hydro_gain_kcal']:+.1f} kcal/mol  ·  "
            f"{data['n_unpaid_traps']} unpaid polar trap(s)",
            fontsize=7.6, color=sub, va='top',
        )
        fig.add_artist(Line2D([0.032, 0.968], [0.900, 0.900], transform=fig.transFigure, color=grid, lw=0.75))

        # Panel a: 2D Split-Ring Solvation Gauge Map
        for i, a in enumerate(lig_atoms):
            el = _element(a)
            is_pol = el in ('N', 'O', 'S', 'P')
            core_col = status_color[data['atoms'][i]['status']]
            rad = 0.42 if is_pol else 0.31
            ax_a.add_patch(Circle(pts[i], rad, fc=core_col, ec='none', alpha=0.28 if is_pol else 0.18, zorder=2))
            if burial[i] > 0.05:
                ax_a.add_patch(Wedge(
                    pts[i], rad + 0.05, 90.0 - 360.0 * burial[i], 90.0, width=0.075,
                    fc=core_col, ec='none', alpha=0.90, zorder=3,
                ))

        _draw_2d_skeleton(
            ax_a, drawing, getattr(mapper, 'ligand_charges', None),
            lw=2.0, col=ink, paper=paper, het_fs=6.6,
        )

        pol_idx = [i for i, a in enumerate(lig_atoms) if _element(a) in ('N', 'O', 'S', 'P')]
        placed = []
        for i in sorted(pol_idx, key=lambda k: abs(net_roi[k]), reverse=True)[:10]:
            aname = lig_atoms[i].get_name().strip()
            status = data['atoms'][i]['status']
            col = status_color[status]
            txt = f"{aname}: {net_roi[i]:+.1f} ({100 * burial[i]:.0f}% · {status})"
            out_v = _unit(pts[i] - pts.mean(axis=0))
            tx, ty = pts[i] + out_v * 1.80
            for mult in (1.75, 2.15, 2.55):
                for ang in (0, 0.5, -0.5, 1.0, -1.0, 1.55, -1.55):
                    ca, sa = math.cos(ang), math.sin(ang)
                    v = np.array([out_v[0] * ca - out_v[1] * sa, out_v[0] * sa + out_v[1] * ca])
                    cand = pts[i] + v * mult
                    too_close_mol = any(np.linalg.norm(cand - pts[k]) < 1.15 for k in range(len(lig_atoms)))
                    if not too_close_mol and all(abs(cand[0] - px0) > 2.35 or abs(cand[1] - py0) > 0.78 for px0, py0 in placed):
                        tx, ty = cand
                        break
                else:
                    continue
                break
            placed.append((tx, ty))
            ax_a.plot([pts[i, 0], tx], [pts[i, 1], ty], color=col, lw=0.80, alpha=0.75, zorder=7)
            ax_a.text(
                tx, ty, txt, fontsize=5.8, fontweight='bold', color=col, ha='center', va='center', zorder=9,
                bbox=dict(boxstyle='round,pad=0.17', fc=paper, ec=col, lw=0.85, alpha=0.96),
            )

        lim = float(np.abs(pts).max()) + 2.55
        ax_a.set_xlim(-lim, lim)
        ax_a.set_ylim(-lim, lim)
        ax_a.set_aspect('equal')
        ax_a.axis('off')
        ax_a.text(0.0, 1.02, 'a', transform=ax_a.transAxes, fontsize=10.5, fontweight='bold', color=ink)
        ax_a.text(0.04, 1.02, '2D atomic solvation gauges (arc = % buried; fill = net ROI)', transform=ax_a.transAxes,
                  fontsize=7.9, fontweight='bold', color=ink)
        handles_d = [
            Patch(fc=teal, alpha=0.85, label='Compensated / hydrophobic gain (PAID)'),
            Patch(fc=red, alpha=0.85, label='Unpaid polar water-tax trap (TAX!)'),
            Patch(fc=sky, alpha=0.85, label='Solvent-exposed handle (<35% buried)'),
        ]
        ax_a.legend(
            handles=handles_d, loc='lower center', bbox_to_anchor=(0.5, -0.07),
            ncol=2, frameon=False, fontsize=6.1, labelcolor=ink,
        )

        # Panel b: Per-Atom Water-Tax vs Payback Waterfall
        key_idx = sorted(pol_idx, key=lambda k: -net_roi[k])[:8] + sorted(
            [i for i in range(len(lig_atoms)) if i not in pol_idx], key=lambda k: net_roi[k]
        )[:5]
        if not key_idx:
            key_idx = list(range(min(10, len(lig_atoms))))
        ys = np.arange(len(key_idx))
        tax_v = [desolv_tax[i] for i in key_idx]
        pay_v = [hb_pay[i] + hydro_gain[i] for i in key_idx]
        net_v = [net_roi[i] for i in key_idx]
        ax_b.axvline(0, color=ink, lw=0.8)
        ax_b.barh(ys, tax_v, height=0.62, color=red, alpha=0.85, label='Desolvation tax (+)')
        ax_b.barh(ys, pay_v, height=0.62, color=teal, alpha=0.85, label='Polar / hydrophobic payback (−)')
        ax_b.scatter(net_v, ys, s=26, color=ink, marker='D', zorder=6, label='Net ROI')
        ax_b.set_yticks(ys)
        ax_b.set_yticklabels(
            [f"{lig_atoms[i].get_name().strip()} ({_element(lig_atoms[i])})" for i in key_idx],
            fontsize=6.4, fontweight='bold', color=ink,
        )
        ax_b.invert_yaxis()
        ax_b.set_xlabel('Desolvation budget (kcal/mol)', fontsize=7.0, color=sub)
        ax_b.tick_params(axis='x', labelsize=6.3, colors=sub)
        ax_b.grid(axis='x', color=grid, lw=0.5)
        ax_b.spines['top'].set_visible(False)
        ax_b.spines['right'].set_visible(False)
        ax_b.spines['left'].set_color(grid)
        ax_b.spines['bottom'].set_color(grid)
        ax_b.legend(loc='lower right', fontsize=5.6, frameon=True, facecolor=paper, edgecolor=grid, labelcolor=ink)
        ax_b.text(-0.22, 1.06, 'b', transform=ax_b.transAxes, fontsize=10.5, fontweight='bold', color=ink)
        ax_b.text(-0.12, 1.06, 'Per-atom water-tax vs. payback budget', transform=ax_b.transAxes, fontsize=7.8, fontweight='bold', color=ink)

        # Panel c: Burial vs Net ROI Phase Portrait
        y_lo = min(-3.6, float(net_roi.min()) - 0.6)
        y_hi = max(3.6, float(net_roi.max()) + 0.85)
        frac_zero = (0.35 - y_lo) / max(1e-6, y_hi - y_lo)
        ax_c.axvspan(55, 105, ymin=max(0.0, min(1.0, frac_zero)), ymax=1.0, color=red, alpha=0.09, zorder=1)
        ax_c.axhline(0, color=ink, lw=0.75, ls='--')
        ax_c.axvline(55, color=grid, lw=0.8, ls=':')
        ax_c.text(
            57.5, y_hi - 0.20, 'DESOLVATION TRAP\n(replace w/ C or F)',
            fontsize=5.7, fontweight='bold', color=red, ha='left', va='top', style='italic', zorder=4,
        )
        placed_c = []
        for i, a in enumerate(lig_atoms):
            el = _element(a)
            is_pol = el in ('N', 'O', 'S', 'P')
            col = status_color[data['atoms'][i]['status']]
            px_c, py_c = 100.0 * float(burial[i]), float(net_roi[i])
            ax_c.scatter(
                [px_c], [py_c], s=54 if is_pol else 26, color=col,
                edgecolors=paper, lw=0.7, zorder=5 if is_pol else 3,
            )
            if is_pol:
                ox, oy = (-14, 4) if px_c > 88 else (5, 4)
                for cand_ox, cand_oy in ((ox, oy), (-16, -9), (6, -9), (-16, 8), (6, 8)):
                    if all(abs((px_c + cand_ox * 0.7) - qx) > 8.0 or abs((py_c + cand_oy * 0.08) - qy) > 0.55 for qx, qy in placed_c):
                        ox, oy = cand_ox, cand_oy
                        break
                placed_c.append((px_c + ox * 0.7, py_c + oy * 0.08))
                ax_c.annotate(
                    a.get_name().strip(), (px_c, py_c), xytext=(ox, oy),
                    textcoords='offset points', fontsize=5.9, fontweight='bold', color=col, zorder=7,
                )
        ax_c.set_xlim(-3, 105)
        ax_c.set_ylim(y_lo, y_hi)
        ax_c.set_xlabel('Atomic burial from bulk solvent (%)', fontsize=7.0, color=sub)
        ax_c.set_ylabel('Net desolvation ROI (kcal/mol)', fontsize=7.0, color=sub)
        ax_c.tick_params(labelsize=6.3, colors=sub)
        ax_c.grid(True, color=grid, lw=0.5)
        ax_c.spines['top'].set_visible(False)
        ax_c.spines['right'].set_visible(False)
        ax_c.spines['left'].set_color(grid)
        ax_c.spines['bottom'].set_color(grid)
        ax_c.text(-0.22, 1.06, 'c', transform=ax_c.transAxes, fontsize=10.5, fontweight='bold', color=ink)
        ax_c.text(-0.12, 1.06, 'Burial vs. polar payback phase portrait', transform=ax_c.transAxes, fontsize=7.8, fontweight='bold', color=ink)

        os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)
        fig.savefig(output_file, dpi=dpi, facecolor=paper)
        plt.close(fig)

    if interactive:
        html_path = os.path.splitext(output_file)[0] + '.html'
        _write_desolv_html(html_path, data, mapper)

    logger.info(
        f"Desolvation Map saved to {output_file} "
        f"(mean burial {data['mean_burial_pct']:.0f}%, {data['n_unpaid_traps']} unpaid polar trap(s))"
    )
    return output_file
