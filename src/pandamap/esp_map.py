"""
Electrostatic Complementarity & Field-Line Map (``--diagrams esp``,
``compute_electrostatic_complementarity``, ``draw_esp_map``).

Zero extra dependencies (pure NumPy + Matplotlib + BioPython):
* Reuses PandaMap's AMBER ff14SB united-atom/all-atom protein charges and
  Gasteiger ligand partial charges (preserving PDBQT charges when present) to
  evaluate a softened distance-dependent Coulomb potential ``phi_prot(r)`` and
  ligand potential ``phi_lig(r)``.
* Computes per-atom Electrostatic Complementarity ``EC_i in [-1, +1]`` and
  global magnitude-weighted ``EC`` score (Cresset-style opposite-sign match vs.
  same-sign clash alerts).
* Renders a Nature 183 mm multi-panel figure:
    a) Protein electrostatic potential contours + Maxwell E-field streamlines
       (``-grad phi_prot``) + ligand EC match/clash halo rings + charged pocket
       anchor badges.
    b) Quantitative ``phi_lig`` vs. ``phi_prot`` complementarity parity scatter.
    c) Ranked top complementary anchors vs. electrostatic mismatch redesign targets.
* Optionally writes an offline interactive ``*_esp.html`` table of per-atom
  charges, potentials, and EC scores.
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
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from .diagram import _PRIORITY, _element
from .energy_attribution import (
    COULOMB_CONSTANT,
    _gasteiger_ligand_charges,
    _protein_atom_charges,
)
from .figure_parts import apply_nature_typography, colours, residue_label
from .ligand2d import find_bonds
from .ligand_charges import atom_display_label
from .pocket_section import _pca_frame

logger = logging.getLogger("pandamap")

_NPG_TEAL = '#00A087'
_NPG_RED = '#E64B35'


def _is_dark_theme(theme):
    c = colours(theme)
    paper = to_rgb(c.get('paper', '#ffffff'))
    return (0.299 * paper[0] + 0.587 * paper[1] + 0.114 * paper[2]) < 0.45


def _eval_phi(pts_3d, src_xyz, src_q, soften=1.35):
    """Evaluate softened distance-dependent Coulomb potential (eps(r) = 4r)."""
    if len(src_xyz) == 0 or len(pts_3d) == 0:
        return np.zeros(len(pts_3d), dtype=float)
    diff = pts_3d[:, None, :] - src_xyz[None, :, :]
    r2 = np.sum(diff * diff, axis=2) + soften * soften
    return np.sum((COULOMB_CONSTANT / 4.0) * src_q[None, :] / r2, axis=1)


def compute_electrostatic_complementarity(mapper, cutoff=14.0):
    """
    Compute protein electrostatic potential at every ligand heavy atom, ligand
    potential, and signed per-atom Electrostatic Complementarity (``EC`` in [-1, +1]).

    Returns a plain dictionary suitable for plotting or programmatic SAR filtering.
    """
    lig_atoms = [a for a in mapper.ligand_atoms if _element(a) != 'H']
    if not lig_atoms:
        raise ValueError("No ligand heavy atoms found for electrostatic analysis.")
    lig_3d = np.array([a.coord for a in lig_atoms], dtype=float)
    bonds = find_bonds(lig_atoms)

    prot_atoms = []
    for chain in mapper.structure[0]:
        for res in chain:
            if res == mapper.ligand_residue:
                continue
            rn = res.resname.strip().upper()
            if rn in ('HOH', 'WAT', 'TIP3', 'SOL'):
                continue
            for a in res:
                if _element(a) != 'H':
                    prot_atoms.append(a)
    prot_3d = np.array([a.coord for a in prot_atoms], dtype=float) if prot_atoms else np.zeros((0, 3))
    origin, R = _pca_frame(lig_3d, prot_3d if len(prot_3d) else lig_3d)
    lig_local = (lig_3d - origin) @ R.T
    prot_local = (prot_3d - origin) @ R.T if len(prot_3d) else np.zeros((0, 3))

    if len(prot_local):
        dists_min = np.linalg.norm(prot_local[:, None, :] - lig_local[None, :, :], axis=2).min(axis=1)
        near_mask = dists_min <= cutoff
        p_near_atoms = [prot_atoms[i] for i in np.where(near_mask)[0]]
        p_near_xyz = prot_local[near_mask]
        q_prot = _protein_atom_charges(p_near_atoms)
    else:
        p_near_atoms, p_near_xyz, q_prot = [], np.zeros((0, 3)), np.zeros((0,))

    q_lig = _gasteiger_ligand_charges(
        lig_atoms, bonds, ligand_charges=getattr(mapper, 'ligand_charges', None)
    )
    phi_prot = _eval_phi(lig_local, p_near_xyz, q_prot, soften=1.35)
    phi_lig = _eval_phi(lig_local, lig_local, q_lig, soften=1.15)

    scale_p = max(1.0, float(np.percentile(np.abs(phi_prot), 90))) if len(phi_prot) else 1.0
    scale_l = max(1.0, float(np.percentile(np.abs(phi_lig), 90))) if len(phi_lig) else 1.0
    norm_p = np.clip(phi_prot / scale_p, -1.5, 1.5)
    norm_l = np.clip(phi_lig / scale_l, -1.5, 1.5)
    ec_signed = -np.tanh(norm_l * norm_p * 1.65)
    weights = np.abs(norm_l) + 0.15
    ec_global = float(np.sum(ec_signed * weights) / max(1e-9, float(np.sum(weights))))

    atoms_out = []
    for i, a in enumerate(lig_atoms):
        atoms_out.append({
            'index': i,
            'name': a.get_name().strip(),
            'element': _element(a),
            'charge': float(q_lig[i]),
            'phi_prot': float(phi_prot[i]),
            'phi_lig': float(phi_lig[i]),
            'ec': float(ec_signed[i]),
            'xy': (float(lig_local[i, 0]), float(lig_local[i, 1])),
        })

    return {
        'ec_global': ec_global,
        'n_matched': int(np.sum(ec_signed > 0.14)),
        'n_clash': int(np.sum(ec_signed < -0.14)),
        'atoms': atoms_out,
        '_lig_atoms': lig_atoms,
        '_lig_local': lig_local,
        '_bonds': bonds,
        '_origin': origin,
        '_R': R,
        '_p_near_xyz': p_near_xyz,
        '_q_prot': q_prot,
        '_phi_prot': phi_prot,
        '_phi_lig': phi_lig,
        '_ec_signed': ec_signed,
    }


def _write_esp_html(html_path, title_text, subtitle_text, res_data, dark=False):
    bg = '#0e1218' if dark else '#ffffff'
    panel = '#151b26' if dark else '#f8fafc'
    ink = '#e8eef5' if dark else '#1a202c'
    muted = '#94a3b8' if dark else '#526071'
    border = '#263042' if dark else '#e2e8f0'
    rows = []
    for a in sorted(res_data['atoms'], key=lambda x: x['ec'], reverse=True):
        col = '#10b981' if a['ec'] > 0.14 else ('#ef4444' if a['ec'] < -0.14 else muted)
        status = 'Matched' if a['ec'] > 0.14 else ('Clash alert' if a['ec'] < -0.14 else 'Neutral')
        rows.append(
            f"<tr><td><b>{_html.escape(a['name'])}</b> ({_html.escape(a['element'])})</td>"
            f"<td>{a['charge']:+.3f}</td><td>{a['phi_prot']:+.2f}</td><td>{a['phi_lig']:+.2f}</td>"
            f"<td style='color:{col};font-weight:700'>{a['ec']:+.2f}</td>"
            f"<td style='color:{col}'>{status}</td></tr>"
        )
    html_src = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>{_html.escape(title_text)} — Electrostatic Complementarity</title>
<style>
  *{{box-sizing:border-box;margin:0;padding:0}}
  body{{background:{bg};color:{ink};font-family:Arial,Helvetica,sans-serif;padding:24px}}
  .wrap{{max-width:920px;margin:0 auto}}
  h1{{font-size:20px;font-weight:700}} .sub{{font-size:12px;color:{muted};margin:4px 0 16px}}
  table{{width:100%;border-collapse:collapse;background:{panel};border:1px solid {border};border-radius:8px;overflow:hidden;font-size:12.5px}}
  th,td{{padding:8px 12px;border-bottom:1px solid {border};text-align:left}}
  th{{font-size:11px;text-transform:uppercase;color:{muted};letter-spacing:0.05em}}
</style></head>
<body><div class="wrap">
  <h1>{_html.escape(title_text)}</h1>
  <div class="sub">{_html.escape(subtitle_text)}</div>
  <table>
    <thead><tr><th>Ligand Atom</th><th>Gasteiger q</th><th>φ_prot</th><th>φ_lig</th><th>EC Score</th><th>Assessment</th></tr></thead>
    <tbody>{''.join(rows)}</tbody>
  </table>
</div></body></html>"""
    with open(html_path, 'w', encoding='utf-8') as fh:
        fh.write(html_src)
    return html_path


def draw_esp_map(mapper, output_file='esp_complementarity.png', dpi=300,
                 title=None, theme=None, interactive=True):
    """
    Draw PandaMap's **Electrostatic Complementarity & Field-Line Map** (``--diagrams esp``).
    """
    apply_nature_typography()
    dark = _is_dark_theme(theme)
    c_theme = colours(theme)
    bg = c_theme.get('paper', '#0E1218' if dark else '#FFFFFF')
    ink = c_theme.get('ink', '#E8EEF5' if dark else '#1A202C')
    sub_ink = '#9AA6B8' if dark else '#526071'
    grid_col = '#242C38' if dark else '#E5EAF0'
    bond_col = '#F1F5F9' if dark else '#1E2430'
    stream_col = '#94A3B8' if dark else '#475569'
    badge_bg = '#1A202C' if dark else '#FFFFFF'

    D = compute_electrostatic_complementarity(mapper)
    lig_atoms = D['_lig_atoms']
    lig_local = D['_lig_local']
    bonds = D['_bonds']
    p_near_xyz = D['_p_near_xyz']
    q_prot = D['_q_prot']
    phi_prot = D['_phi_prot']
    phi_lig = D['_phi_lig']
    ec_signed = D['_ec_signed']

    pad_x, pad_y = 4.6, 4.0
    xlim = (float(lig_local[:, 0].min() - pad_x), float(lig_local[:, 0].max() + pad_x))
    ylim = (float(lig_local[:, 1].min() - pad_y), float(lig_local[:, 1].max() + pad_y))
    nx, ny = 96, 76
    gx = np.linspace(xlim[0], xlim[1], nx)
    gy = np.linspace(ylim[0], ylim[1], ny)
    GX, GY = np.meshgrid(gx, gy)
    grid_pts = np.column_stack([GX.ravel(), GY.ravel(), np.zeros(GX.size)])
    phi_grid = _eval_phi(grid_pts, p_near_xyz, q_prot, soften=1.65).reshape(ny, nx)
    dphi_dy, dphi_dx = np.gradient(phi_grid, gy, gx)
    Ex, Ey = -dphi_dx, -dphi_dy
    E_mag = np.hypot(Ex, Ey)

    # Identify key electrostatic pocket residues
    chains_seen = {
        c['protein_residue'].get_parent().id
        for items in (mapper.interactions or {}).values()
        for c in items if c.get('protein_residue') is not None
    }
    multi_chain = len(chains_seen) > 1
    res_best = {}
    for itype, items in (mapper.interactions or {}).items():
        for c in items:
            res = c.get('protein_residue')
            pa = c.get('protein_atom')
            if res is None or pa is None:
                continue
            key = (res.get_parent().id, res.resname.strip(), int(res.id[1]))
            p_loc = (pa.coord - D['_origin']) @ D['_R'].T
            q_r = float(np.sum(_protein_atom_charges([a for a in res if _element(a) != 'H'])))
            if key not in res_best or _PRIORITY.get(itype, 99) < _PRIORITY.get(res_best[key]['type'], 99):
                res_best[key] = {
                    'label': residue_label(res, multi_chain),
                    'p_loc': p_loc, 'type': itype, 'net_q': q_r,
                }

    esp_cmap = LinearSegmentedColormap.from_list(
        'pandamap_esp_dark' if dark else 'pandamap_esp_light',
        ['#EF4444', '#7F1D1D', '#2A181A', '#121720', '#162436', '#1D4ED8', '#60A5FA'] if dark
        else ['#C0392B', '#E68A7E', '#F9E6E3', '#FFFFFF', '#E3EFF9', '#6BAED6', '#1D4ED8'],
    )

    fig = plt.figure(figsize=(11.2, 7.1), facecolor=bg)
    gs = fig.add_gridspec(
        2, 2, width_ratios=[1.82, 1.0], height_ratios=[1.12, 1.0],
        left=0.045, right=0.965, top=0.855, bottom=0.105, wspace=0.22, hspace=0.34,
    )
    ax = fig.add_subplot(gs[:, 0])
    ax_par = fig.add_subplot(gs[0, 1])
    ax_bar = fig.add_subplot(gs[1, 1])
    for a in (ax, ax_par, ax_bar):
        a.set_facecolor(bg)

    vlim = max(3.0, float(np.percentile(np.abs(phi_grid), 96))) if np.any(phi_grid) else 3.0
    norm = TwoSlopeNorm(vmin=-vlim, vcenter=0.0, vmax=vlim)
    cf = ax.contourf(GX, GY, phi_grid, levels=np.linspace(-vlim, vlim, 23),
                     cmap=esp_cmap, norm=norm, extend='both', alpha=0.52 if not dark else 0.58, zorder=1)
    ax.contour(GX, GY, phi_grid, levels=np.linspace(-vlim, vlim, 11),
               colors=stream_col, linewidths=0.38, alpha=0.35, zorder=2)

    if float(np.max(E_mag)) > 1e-5:
        lw_stream = 0.45 + 0.90 * np.clip(E_mag / (float(np.percentile(E_mag, 92)) + 1e-6), 0.0, 1.0)
        ax.streamplot(gx, gy, Ex, Ey, color=stream_col, linewidth=lw_stream,
                      density=1.12, arrowsize=0.65, arrowstyle='->', zorder=3)

    # Skeletal ligand + EC rings
    cpk = {'N': '#2563EB', 'O': '#DC2626', 'S': '#D97706', 'F': '#059669',
           'CL': '#059669', 'BR': '#991B1B', 'P': '#EA580C', 'C': bond_col}
    for i, j in bonds:
        ax.plot([lig_local[i, 0], lig_local[j, 0]], [lig_local[i, 1], lig_local[j, 1]],
                color=bg, lw=4.2, solid_capstyle='round', zorder=10)
        ax.plot([lig_local[i, 0], lig_local[j, 0]], [lig_local[i, 1], lig_local[j, 1]],
                color=bond_col, lw=2.0, solid_capstyle='round', zorder=11)
    for i in range(len(lig_atoms)):
        if abs(ec_signed[i]) >= 0.14:
            col = _NPG_TEAL if ec_signed[i] > 0 else _NPG_RED
            sz = 120 + 260 * abs(ec_signed[i])
            ax.scatter([lig_local[i, 0]], [lig_local[i, 1]], s=sz, facecolors=col, alpha=0.28,
                       edgecolors=col, lw=1.35, zorder=11.5)
    lig_chgs = getattr(mapper, 'ligand_charges', None)
    for i, a in enumerate(lig_atoms):
        el = _element(a)
        lbl, is_chg = atom_display_label(a, lig_chgs, fmt='mpl')
        if el != 'C' or is_chg:
            if is_chg:
                ax.text(
                    lig_local[i, 0], lig_local[i, 1], lbl,
                    fontsize=5.2, fontweight='bold', color='#FFFFFF',
                    ha='center', va='center', zorder=13,
                    bbox=dict(boxstyle='round,pad=0.18', fc=cpk.get(el, '#2563EB'), ec=bg, lw=0.95),
                )
            else:
                ax.scatter([lig_local[i, 0]], [lig_local[i, 1]], s=66, color=cpk.get(el, '#64748B'),
                           edgecolors=bg, lw=0.95, zorder=12)
                ax.text(lig_local[i, 0], lig_local[i, 1], el, fontsize=5.1, fontweight='bold',
                        color='#FFFFFF', ha='center', va='center', zorder=13)

    atom_order = sorted(range(len(lig_atoms)), key=lambda i: abs(ec_signed[i]), reverse=True)
    labeled_pos = []
    for i in atom_order:
        if len(labeled_pos) >= 6:
            break
        if _element(lig_atoms[i]) == 'C' and abs(ec_signed[i]) < 0.35:
            continue
        x0, y0 = float(lig_local[i, 0]), float(lig_local[i, 1])
        if any(math.hypot(x0 - px, y0 - py) < 1.9 for px, py in labeled_pos):
            continue
        labeled_pos.append((x0, y0))
        ecv = float(ec_signed[i])
        col = _NPG_TEAL if ecv >= 0 else _NPG_RED
        dy = 1.05 if y0 >= 0 else -1.05
        ax.annotate(
            f"{lig_atoms[i].get_name().strip()} ({ecv:+.2f})",
            xy=(x0, y0), xytext=(x0 + (0.6 if x0 >= 0 else -0.6), y0 + dy),
            fontsize=6.0, fontweight='bold', color=col, ha='center', va='center', zorder=22,
            arrowprops=dict(arrowstyle='-', color=col, lw=0.75, alpha=0.8),
            bbox=dict(boxstyle='round,pad=0.16', facecolor=badge_bg, edgecolor=col, lw=0.75, alpha=0.94),
        )

    key_res = [r for r in res_best.values()
               if r['type'] in ('hydrogen_bonds', 'water_bridges', 'ionic', 'pi_cation', 'donor_pi')
               or abs(r['net_q']) > 0.5]
    key_res.sort(key=lambda r: math.atan2(r['p_loc'][1], r['p_loc'][0]))
    placed_r = []
    for r in key_res[:8]:
        px, py = float(r['p_loc'][0]), float(r['p_loc'][1])
        px_c = float(np.clip(px, xlim[0] + 1.3, xlim[1] - 1.3))
        py_c = float(np.clip(py, ylim[0] + 1.0, ylim[1] - 1.0))
        for _ in range(12):
            for ox, oy in placed_r:
                if abs(px_c - ox) < 2.6 and abs(py_c - oy) < 1.2:
                    py_c += 1.25 if py_c >= oy else -1.25
        py_c = float(np.clip(py_c, ylim[0] + 0.7, ylim[1] - 0.7))
        placed_r.append((px_c, py_c))
        qtag = ' (+)' if r['net_q'] > 0.5 else (' (−)' if r['net_q'] < -0.5 else '')
        ec_edge = ('#60A5FA' if dark else '#1D4ED8') if r['net_q'] > 0.5 else (
            ('#F87171' if dark else '#C0392B') if r['net_q'] < -0.5 else sub_ink
        )
        ax.scatter([px], [py], s=26, color=ec_edge, edgecolors=bg, lw=0.7, zorder=15)
        ax.text(px_c, py_c, f"{r['label']}{qtag}", fontsize=6.0, fontweight='bold',
                color=ec_edge, ha='center', va='center', zorder=18,
                bbox=dict(boxstyle='round,pad=0.18', facecolor=badge_bg, edgecolor=ec_edge, lw=0.75, alpha=0.90))

    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect('equal', adjustable='box')
    ax.set_xlabel('Pocket X axis (Å)', fontsize=7.2, color=ink)
    ax.set_ylabel('Pocket Y axis (Å)', fontsize=7.2, color=ink)
    ax.tick_params(labelsize=6.4, colors=sub_ink)
    for sp in ax.spines.values():
        sp.set_color(grid_col)
        sp.set_linewidth(0.8)
    cbar = fig.colorbar(cf, ax=ax, orientation='horizontal', fraction=0.042, pad=0.10, aspect=34)
    cbar.set_label('Protein electrostatic potential φ_prot (kcal/(mol·e)) · arrows = E-field (−grad φ)',
                   fontsize=6.5, color=sub_ink)
    cbar.ax.tick_params(labelsize=6.0, colors=sub_ink)
    cbar.outline.set_edgecolor(grid_col)
    ax.text(0.0, 1.02, 'a', transform=ax.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax.text(0.036, 1.02, 'Protein electrostatic potential contours, E-field streamlines & ligand EC halos',
            transform=ax.transAxes, fontsize=7.9, fontweight='bold', color=ink, va='bottom')

    # Panel b: Parity scatter
    mx_x = max(2.5, float(np.max(np.abs(phi_prot))) * 1.18) if len(phi_prot) else 2.5
    mx_y = max(2.5, float(np.max(np.abs(phi_lig))) * 1.18) if len(phi_lig) else 2.5
    ax_par.fill_between([-mx_x, 0], 0, mx_y, color=_NPG_TEAL, alpha=0.08, zorder=0)
    ax_par.fill_between([0, mx_x], -mx_y * 1.12, 0, color=_NPG_TEAL, alpha=0.08, zorder=0)
    ax_par.fill_between([0, mx_x], 0, mx_y, color=_NPG_RED, alpha=0.08, zorder=0)
    ax_par.fill_between([-mx_x, 0], -mx_y * 1.12, 0, color=_NPG_RED, alpha=0.08, zorder=0)
    ax_par.axhline(0, color=sub_ink, lw=0.65, ls='--', alpha=0.6)
    ax_par.axvline(0, color=sub_ink, lw=0.65, ls='--', alpha=0.6)
    ax_par.plot([-mx_x, mx_x], [mx_y, -mx_y], color=_NPG_TEAL, lw=0.85, ls=':', alpha=0.7)

    sc_cols = [_NPG_TEAL if v >= 0 else _NPG_RED for v in ec_signed]
    sc_sizes = [24 + 56 * abs(v) for v in ec_signed]
    ax_par.scatter(phi_prot, phi_lig, s=sc_sizes, c=sc_cols,
                   edgecolors=bg, lw=0.65, alpha=0.90, zorder=4)
    for idx in atom_order[:5]:
        ax_par.annotate(
            lig_atoms[idx].get_name().strip(),
            xy=(phi_prot[idx], phi_lig[idx]),
            xytext=(4, 4), textcoords='offset points',
            fontsize=6.1, fontweight='bold',
            color=_NPG_TEAL if ec_signed[idx] >= 0 else _NPG_RED,
        )
    ax_par.text(0.03, 0.94, 'Matched (−φ_prot / +φ_lig)', transform=ax_par.transAxes,
                fontsize=5.8, color=_NPG_TEAL, fontweight='bold', va='top')
    ax_par.text(0.97, 0.94, 'Clash (+ / +)', transform=ax_par.transAxes,
                fontsize=5.8, color=_NPG_RED, fontweight='bold', ha='right', va='top')
    ax_par.text(0.97, 0.03, 'Matched (+φ_prot / −φ_lig)', transform=ax_par.transAxes,
                fontsize=5.8, color=_NPG_TEAL, fontweight='bold', ha='right', va='bottom',
                bbox=dict(boxstyle='round,pad=0.12', facecolor=bg, edgecolor='none', alpha=0.82))
    ax_par.set_xlim(-mx_x, mx_x)
    ax_par.set_ylim(-mx_y * 1.12, mx_y)
    ax_par.set_xlabel('Protein field φ_prot at atom', fontsize=6.9, color=ink)
    ax_par.set_ylabel('Ligand potential φ_lig', fontsize=6.9, color=ink)
    ax_par.tick_params(labelsize=6.2, colors=sub_ink)
    for sp in ('top', 'right'):
        ax_par.spines[sp].set_visible(False)
    ax_par.spines['left'].set_color(grid_col)
    ax_par.spines['bottom'].set_color(grid_col)
    ax_par.text(-0.18, 1.05, 'b', transform=ax_par.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax_par.text(-0.08, 1.05, 'Ligand–protein potential parity', transform=ax_par.transAxes,
                fontsize=7.9, fontweight='bold', color=ink, va='bottom')

    # Panel c: Ranked EC atoms
    ranked = sorted(range(len(lig_atoms)), key=lambda i: ec_signed[i])
    picks = list(dict.fromkeys(ranked[:4] + ranked[-5:][::-1]))
    picks.sort(key=lambda i: ec_signed[i], reverse=True)
    y_i = np.arange(len(picks))
    vals = [float(ec_signed[i]) for i in picks]
    bcols = [_NPG_TEAL if v >= 0 else _NPG_RED for v in vals]
    ax_bar.barh(y_i, vals, height=0.62, color=bcols, alpha=0.88)
    ax_bar.axvline(0.0, color=ink, lw=0.75)
    ax_bar.set_yticks(y_i)
    ax_bar.set_yticklabels([f"{lig_atoms[i].get_name().strip()} ({_element(lig_atoms[i])})" for i in picks],
                           fontsize=6.4, color=ink)
    ax_bar.invert_yaxis()
    ax_bar.set_xlim(-1.05, 1.05)
    ax_bar.set_xlabel('Electrostatic complementarity (EC)', fontsize=6.9, color=ink)
    ax_bar.tick_params(axis='x', labelsize=6.2, colors=sub_ink)
    ax_bar.grid(axis='x', color=grid_col, lw=0.5)
    ax_bar.set_axisbelow(True)
    for sp in ('top', 'right'):
        ax_bar.spines[sp].set_visible(False)
    ax_bar.spines['left'].set_color(grid_col)
    ax_bar.spines['bottom'].set_color(grid_col)
    ax_bar.text(-0.22, 1.06, 'c', transform=ax_bar.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax_bar.text(-0.11, 1.06, 'Top matched vs. clash atoms', transform=ax_bar.transAxes,
                fontsize=7.9, fontweight='bold', color=ink, va='bottom')

    stem = os.path.splitext(os.path.basename(str(mapper.structure_file)))[0].upper()
    lig_rn = mapper.ligand_residue.resname.strip()
    title_str = title or f"Electrostatic complementarity & field-line map: {stem} · {lig_rn}"
    sub_str = (
        f"Global EC score = {D['ec_global']:+.2f}  ·  {D['n_matched']} complementary anchors · "
        f"{D['n_clash']} electrostatic clash alerts  ·  AMBER ff14SB + Gasteiger charges"
    )
    fig.text(0.045, 0.960, title_str, fontsize=12.4, fontweight='bold', color=ink, va='top')
    fig.text(0.045, 0.927, sub_str, fontsize=7.8, color=sub_ink, va='top')

    handles = [
        Patch(facecolor=_NPG_TEAL, alpha=0.85, label='Complementary electrostatic match (EC > 0)'),
        Patch(facecolor=_NPG_RED, alpha=0.85, label='Electrostatic mismatch / redesign target (EC < 0)'),
        Line2D([0], [0], color=stream_col, lw=1.1, label='Electric field lines (−grad φ_prot)'),
    ]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.50, 0.008),
               ncol=3, frameon=False, fontsize=6.6, labelcolor=ink)

    out_dir = os.path.dirname(os.path.abspath(output_file))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    wants_html_only = output_file.lower().endswith('.html')
    if not wants_html_only:
        fig.savefig(output_file, dpi=dpi, facecolor=bg)
        logger.info("Electrostatic complementarity map saved to: %s", output_file)
    plt.close(fig)

    if interactive or wants_html_only:
        html_path = output_file if wants_html_only else os.path.splitext(output_file)[0] + '.html'
        _write_esp_html(html_path, title_str, sub_str, D, dark=dark)
        logger.info("Interactive electrostatic table saved to: %s", html_path)
    return output_file
