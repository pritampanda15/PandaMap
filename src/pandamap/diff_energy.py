"""
Dual-Complex ΔΔE & Steric Volume-Delta Autopsy (``compute_diff_energy``,
``draw_diff_energy``; CLI ``--compare OTHER --diff-energy``).

Compares two protein–ligand complexes in the same structural frame (e.g.,
wild-type vs. resistance mutant like EGFR WT vs. T790M, or two docked poses /
analogues) with zero extra dependencies:
* Computes exact ``AtomicDockExplain`` per-atom and per-residue energy shifts
  ``ΔΔE = ΔE(B) − ΔE(A)`` (matching mutated residues seamlessly by ``(chain, resnum)``,
  e.g. ``THR→MET 766``).
* Computes the 2D Connolly pocket steric volume delta across the ligand plane,
  separating **newly occluded steric wall/clash volume (hatched crimson)** from
  **newly opened cavity void (emerald)**.
* Renders a Nature 183 mm 3-panel structural autopsy plate:
    a) Pocket steric volume delta + per-atom ΔΔE rings on the 2D ligand.
    b) Per-residue ΔΔE waterfall (destabilizing vs. stabilizing shifts & preserved anchors).
    c) Force-field term comparison (`vdW`, `H-bond`, `Hydrophobic`, `Elec`, `Total`).
"""
import logging
import math
import os

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import Patch

from .diagram import _element
from .energy_attribution import attribute_energies
from .figure_parts import apply_nature_typography, colours
from .ligand2d import find_bonds
from .pocket_section import _PROBE, _fast_edt_2d, _pca_frame
from .validation import radius_of

logger = logging.getLogger("pandamap")

_NPG_TEAL = '#00A087'
_NPG_RED = '#E64B35'
_NPG_BLUE = '#3C5488'


def _is_dark_theme(theme):
    c = colours(theme)
    paper = to_rgb(c.get('paper', '#ffffff'))
    return (0.299 * paper[0] + 0.587 * paper[1] + 0.114 * paper[2]) < 0.45


def compute_diff_energy(mapper_a, mapper_b):
    """
    Compute per-atom, per-residue, and total ``AtomicDockExplain`` ΔΔE shifts
    (``B − A``) between two protein–ligand complexes.
    """
    if not getattr(mapper_a, 'interactions', None):
        mapper_a.detect_interactions()
    if not getattr(mapper_b, 'interactions', None):
        mapper_b.detect_interactions()
    e_a = attribute_energies(mapper_a)
    e_b = attribute_energies(mapper_b)

    lig_atoms = [a for a in mapper_a.ligand_atoms if _element(a) != 'H']
    map_a = {str(r['name']).strip(): float(r['total']) for r in e_a['atoms']}
    map_b = {str(r['name']).strip(): float(r['total']) for r in e_b['atoms']}
    atom_deltas = [
        {
            'name': a.get_name().strip(),
            'element': _element(a),
            'e_a': map_a.get(a.get_name().strip(), 0.0),
            'e_b': map_b.get(a.get_name().strip(), 0.0),
            'ddE': map_b.get(a.get_name().strip(), 0.0) - map_a.get(a.get_name().strip(), 0.0),
        }
        for a in lig_atoms
    ]

    ra = {(r['res'].get_parent().id, int(r['res'].id[1])): (r['res'].resname.strip(), float(r['total']))
          for r in e_a['residues']}
    rb = {(r['res'].get_parent().id, int(r['res'].id[1])): (r['res'].resname.strip(), float(r['total']))
          for r in e_b['residues']}
    all_keys = sorted(set(ra) | set(rb))
    res_deltas = []
    for k in all_keys:
        rn_a, ea = ra.get(k, ('', 0.0))
        rn_b, eb = rb.get(k, ('', 0.0))
        dde = eb - ea
        lbl = f"{rn_a}→{rn_b} {k[1]}" if (rn_a and rn_b and rn_a != rn_b) else f"{rn_b or rn_a} {k[1]}"
        res_deltas.append({'key': k, 'label': lbl, 'e_a': ea, 'e_b': eb, 'ddE': dde})
    res_deltas.sort(key=lambda r: (-abs(r['ddE']), r['e_a']))

    return {
        'energy_a': e_a,
        'energy_b': e_b,
        'total_a': float(e_a['totals']['total']),
        'total_b': float(e_b['totals']['total']),
        'total_ddE': float(e_b['totals']['total']) - float(e_a['totals']['total']),
        'atoms': atom_deltas,
        'residues': res_deltas,
    }


def _protein_slice_mask(mapper_obj, origin, R, xlim, ylim, gw=240):
    gh = max(80, int(round(gw * (ylim[1] - ylim[0]) / max(1e-5, xlim[1] - xlim[0]))))
    cxs = np.linspace(xlim[0], xlim[1], gw, dtype=np.float32)
    cys = np.linspace(ylim[0], ylim[1], gh, dtype=np.float32)
    cpx = (xlim[1] - xlim[0]) / max(1, gw - 1)
    sas = np.zeros((gh, gw), dtype=bool)
    for chain in mapper_obj.structure[0]:
        for res in chain:
            if res == mapper_obj.ligand_residue or res.resname.strip().upper() in ('HOH', 'WAT', 'TIP3', 'SOL'):
                continue
            for a in res:
                if _element(a) == 'H':
                    continue
                loc = (a.coord - origin) @ R.T
                rs = float(radius_of(a)) + _PROBE
                if abs(loc[2]) < rs:
                    rad = math.sqrt(max(0.0, rs * rs - loc[2] * loc[2]))
                    ix0 = max(0, int(math.floor((loc[0] - rad - xlim[0]) / cpx)))
                    ix1 = min(gw, int(math.ceil((loc[0] + rad - xlim[0]) / cpx)) + 1)
                    iy0 = max(0, int(math.floor((loc[1] - rad - ylim[0]) / cpx)))
                    iy1 = min(gh, int(math.ceil((loc[1] + rad - ylim[0]) / cpx)) + 1)
                    if ix1 > ix0 and iy1 > iy0:
                        dx = cxs[ix0:ix1][None, :] - loc[0]
                        dy = cys[iy0:iy1][:, None] - loc[1]
                        sas[iy0:iy1, ix0:ix1] |= (dx * dx + dy * dy) <= rad * rad
    return (_fast_edt_2d(~sas) * cpx) >= _PROBE, gh, gw


def draw_diff_energy(mapper_a, mapper_b, output_file='diff_energy.png',
                     labels=None, dpi=300, title=None, theme=None):
    """
    Draw PandaMap's **Dual-Complex ΔΔE & Steric Volume-Delta Autopsy Plate**.
    """
    apply_nature_typography()
    dark = _is_dark_theme(theme)
    c_theme = colours(theme)
    bg = c_theme.get('paper', '#0E1218' if dark else '#FFFFFF')
    ink = c_theme.get('ink', '#E8EEF5' if dark else '#1A202C')
    sub_ink = '#9AA6B8' if dark else '#526071'
    grid_col = '#242C38' if dark else '#E5EAF0'
    bond_col = '#F1F5F9' if dark else '#1E2430'
    badge_bg = '#1A202C' if dark else '#FFFFFF'

    if labels is None:
        la = os.path.splitext(os.path.basename(str(mapper_a.structure_file)))[0]
        lb = os.path.splitext(os.path.basename(str(mapper_b.structure_file)))[0]
        if lb == la and getattr(mapper_b, 'ligand_file', None):
            lb = os.path.splitext(os.path.basename(str(mapper_b.ligand_file)))[0]
        labels = (la, lb)
    lbl_a, lbl_b = labels

    diff = compute_diff_energy(mapper_a, mapper_b)
    e_a, e_b = diff['energy_a'], diff['energy_b']
    lig_atoms = [a for a in mapper_a.ligand_atoms if _element(a) != 'H']
    lig_3d = np.array([a.coord for a in lig_atoms], dtype=float)
    bonds = find_bonds(lig_atoms)
    prot_a_xyz = np.array([
        a.coord for ch in mapper_a.structure[0] for res in ch
        if res != mapper_a.ligand_residue and res.resname.strip().upper() not in ('HOH', 'WAT')
        for a in res if _element(a) != 'H'
    ], dtype=float)
    origin, R = _pca_frame(lig_3d, prot_a_xyz if len(prot_a_xyz) else lig_3d)
    lig_local = (lig_3d - origin) @ R.T

    xlim = (float(lig_local[:, 0].min() - 4.5), float(lig_local[:, 0].max() + 4.5))
    ylim = (float(lig_local[:, 1].min() - 4.0), float(lig_local[:, 1].max() + 4.0))
    m_a_sl, gh, gw = _protein_slice_mask(mapper_a, origin, R, xlim, ylim)
    m_b_sl, _, _ = _protein_slice_mask(mapper_b, origin, R, xlim, ylim)
    gained_wall = m_b_sl & (~m_a_sl)
    opened_void = m_a_sl & (~m_b_sl)
    shared_wall = m_a_sl & m_b_sl

    fig = plt.figure(figsize=(11.2, 7.1), facecolor=bg)
    gs = fig.add_gridspec(
        2, 2, width_ratios=[1.75, 1.0], height_ratios=[1.15, 1.0],
        left=0.045, right=0.965, top=0.855, bottom=0.105, wspace=0.25, hspace=0.38,
    )
    ax = fig.add_subplot(gs[:, 0])
    ax_wf = fig.add_subplot(gs[0, 1])
    ax_ff = fig.add_subplot(gs[1, 1])
    for a in (ax, ax_wf, ax_ff):
        a.set_facecolor(bg)

    img = np.ones((gh, gw, 3), dtype=np.float32)
    img[:, :] = [0.09, 0.12, 0.16] if dark else [0.975, 0.985, 0.992]
    img[shared_wall] = [0.18, 0.22, 0.28] if dark else [0.89, 0.91, 0.935]
    sh_edge = shared_wall & (_fast_edt_2d(~shared_wall) <= 1.5)
    img[sh_edge] = [0.40, 0.56, 0.68] if dark else [0.35, 0.48, 0.58]
    img[gained_wall] = [0.55, 0.20, 0.18] if dark else [0.97, 0.72, 0.68]
    gw_edge = gained_wall & (_fast_edt_2d(~gained_wall) <= 1.8)
    img[gw_edge] = [0.94, 0.34, 0.26] if dark else [0.88, 0.22, 0.16]
    img[opened_void] = [0.12, 0.44, 0.38] if dark else [0.68, 0.92, 0.85]
    ov_edge = opened_void & (_fast_edt_2d(~opened_void) <= 1.8)
    img[ov_edge] = [0.18, 0.82, 0.68] if dark else [0.00, 0.63, 0.53]

    ax.imshow(img, origin='lower', extent=[xlim[0], xlim[1], ylim[0], ylim[1]], interpolation='bilinear', zorder=1)
    cxs = np.linspace(xlim[0], xlim[1], gw)
    cys = np.linspace(ylim[0], ylim[1], gh)
    CX, CY = np.meshgrid(cxs, cys)
    if np.any(gained_wall):
        ax.contourf(CX, CY, gained_wall.astype(float), levels=[0.5, 1.5], colors='none', hatches=['////'], zorder=3)
        ax.contour(CX, CY, gained_wall.astype(float), levels=[0.5], colors=[_NPG_RED], linewidths=1.5, zorder=4)
        gy_c, gx_c = np.where(gained_wall)
        cx_g, cy_g = float(cxs[int(np.mean(gx_c))]), float(cys[int(np.mean(gy_c))])
        mut_lbl = next((r['label'] for r in diff['residues'] if '→' in r['label']), f'{lbl_b} steric gain')
        ax.annotate(
            f"{mut_lbl} steric occlusion",
            xy=(cx_g, cy_g), xytext=(xlim[0] + 0.9, ylim[1] - 0.95),
            fontsize=6.4, fontweight='bold', color=_NPG_RED, ha='left', va='top', zorder=22,
            arrowprops=dict(arrowstyle='->', color=_NPG_RED, lw=1.35, connectionstyle='arc3,rad=-0.15'),
            bbox=dict(boxstyle='round,pad=0.22', facecolor=badge_bg, edgecolor=_NPG_RED, lw=0.9, alpha=0.95),
        )

    # Ligand skeleton + ΔΔE halos
    dde_atoms = np.array([a['ddE'] for a in diff['atoms']], dtype=float)
    cpk = {'N': '#2563EB', 'O': '#DC2626', 'S': '#D97706', 'F': '#059669',
           'CL': '#059669', 'BR': '#991B1B', 'P': '#EA580C', 'C': bond_col}
    for i, j in bonds:
        ax.plot([lig_local[i, 0], lig_local[j, 0]], [lig_local[i, 1], lig_local[j, 1]],
                color=bg, lw=4.2, solid_capstyle='round', zorder=10)
        ax.plot([lig_local[i, 0], lig_local[j, 0]], [lig_local[i, 1], lig_local[j, 1]],
                color=bond_col, lw=2.0, solid_capstyle='round', zorder=11)
    for i, v in enumerate(dde_atoms):
        if abs(v) >= 0.08:
            col = _NPG_RED if v > 0 else _NPG_TEAL
            ax.scatter([lig_local[i, 0]], [lig_local[i, 1]], s=120 + 260 * min(abs(v), 2.5),
                       facecolors=col, alpha=0.30, edgecolors=col, lw=1.4, zorder=11.5)
    for i, a in enumerate(lig_atoms):
        el = _element(a)
        if el != 'C':
            ax.scatter([lig_local[i, 0]], [lig_local[i, 1]], s=64, color=cpk.get(el, '#64748B'),
                       edgecolors=bg, lw=0.9, zorder=12)
            ax.text(lig_local[i, 0], lig_local[i, 1], el, fontsize=5.1, fontweight='bold',
                    color='#FFFFFF', ha='center', va='center', zorder=13)

    top_a = sorted(range(len(lig_atoms)), key=lambda i: abs(dde_atoms[i]), reverse=True)[:4]
    used_a = []
    for i in top_a:
        if abs(dde_atoms[i]) < 0.12:
            continue
        x0, y0 = float(lig_local[i, 0]), float(lig_local[i, 1])
        if any(math.hypot(x0 - ux, y0 - uy) < 1.6 for ux, uy in used_a):
            continue
        used_a.append((x0, y0))
        col = _NPG_RED if dde_atoms[i] > 0 else _NPG_TEAL
        ax.annotate(
            f"{lig_atoms[i].get_name().strip()} ({dde_atoms[i]:+.2f})",
            xy=(x0, y0), xytext=(x0 + 0.5, y0 - 1.55 if y0 < 0 else y0 + 1.45),
            fontsize=6.1, fontweight='bold', color=col, ha='center', va='center', zorder=22,
            arrowprops=dict(arrowstyle='-', color=col, lw=0.8),
            bbox=dict(boxstyle='round,pad=0.16', facecolor=badge_bg, edgecolor=col, lw=0.75, alpha=0.94),
        )

    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect('equal', adjustable='box')
    ax.set_xlabel('Pocket X (Å)', fontsize=7.0, color=ink)
    ax.set_ylabel('Pocket Y (Å)', fontsize=7.0, color=ink)
    ax.tick_params(labelsize=6.2, colors=sub_ink)
    for sp in ax.spines.values():
        sp.set_color(grid_col)
    ax.text(0.0, 1.02, 'a', transform=ax.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax.text(0.038, 1.02, f"Steric pocket volume delta & per-atom ΔΔE ({lbl_b} − {lbl_a})",
            transform=ax.transAxes, fontsize=7.8, fontweight='bold', color=ink, va='bottom')

    # Panel b: Per-residue ΔΔE waterfall (top shifted + top preserved context anchors)
    shifted = [r for r in diff['residues'] if abs(r['ddE']) >= 0.05][:7]
    preserved = [r for r in diff['residues'] if abs(r['ddE']) < 0.05 and abs(r['e_a']) >= 0.30]
    preserved.sort(key=lambda r: r['e_a'])
    top_d = (shifted + preserved)[:7]
    if top_d:
        yi = np.arange(len(top_d))
        dv = [r['ddE'] for r in top_d]
        dc = [_NPG_RED if v > 0.05 else (_NPG_TEAL if v < -0.05 else '#94A3B8') for v in dv]
        ax_wf.barh(yi, dv, height=0.58, color=dc, alpha=0.88)
        ax_wf.axvline(0.0, color=ink, lw=0.75)
        for k, v in enumerate(dv):
            lbl_v = f"{v:+.2f}" if abs(v) >= 0.05 else '0.00 (preserved)'
            ax_wf.text(max(v, 0.0) + 0.12 if v >= -0.05 else v - 0.12, k, lbl_v,
                       fontsize=5.9, fontweight='bold' if abs(v) >= 0.05 else 'normal',
                       color=dc[k] if abs(v) >= 0.05 else sub_ink,
                       ha='left' if v >= -0.05 else 'right', va='center')
        ax_wf.set_yticks(yi)
        ax_wf.set_yticklabels([r['label'] for r in top_d], fontsize=6.5, color=ink)
        ax_wf.invert_yaxis()
        lim_w = max(1.5, max((abs(v) for v in dv), default=1.0) * 1.38)
        ax_wf.set_xlim(-lim_w * (0.95 if min(dv) < -0.3 else 0.28), lim_w)
    ax_wf.set_xlabel(f"ΔΔE = ΔE({lbl_b}) − ΔE({lbl_a}) (kcal/mol)", fontsize=6.7, color=ink)
    ax_wf.tick_params(axis='x', labelsize=6.2, colors=sub_ink)
    ax_wf.grid(axis='x', color=grid_col, lw=0.5)
    ax_wf.set_axisbelow(True)
    for sp in ('top', 'right'):
        ax_wf.spines[sp].set_visible(False)
    ax_wf.spines['left'].set_color(grid_col)
    ax_wf.spines['bottom'].set_color(grid_col)
    ax_wf.text(-0.26, 1.06, 'b', transform=ax_wf.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax_wf.text(-0.14, 1.06, 'Per-residue ΔΔE shift', transform=ax_wf.transAxes,
               fontsize=7.9, fontweight='bold', color=ink, va='bottom')

    # Panel c: Force-field shift
    terms = [('vdW', 'vdw'), ('H-bond', 'hbond'), ('Hydroph.', 'hydrophobic'), ('Elec', 'elec'), ('Total', 'total')]
    x_t = np.arange(len(terms))
    va = [float(e_a['totals'][k]) for _, k in terms]
    vb = [float(e_b['totals'][k]) for _, k in terms]
    w_b = 0.34
    ax_ff.bar(x_t - w_b / 2, va, width=w_b, color='#60A5FA' if dark else _NPG_BLUE, alpha=0.88, label=lbl_a)
    ax_ff.bar(x_t + w_b / 2, vb, width=w_b, color=_NPG_RED, alpha=0.84, label=lbl_b)
    ax_ff.axhline(0.0, color=ink, lw=0.75)
    ax_ff.set_xticks(x_t)
    ax_ff.set_xticklabels([n for n, _ in terms], fontsize=6.4, color=ink)
    ax_ff.set_ylabel('Energy (kcal/mol)', fontsize=6.8, color=ink)
    ax_ff.tick_params(axis='y', labelsize=6.2, colors=sub_ink)
    ax_ff.grid(axis='y', color=grid_col, lw=0.5)
    ax_ff.set_axisbelow(True)
    for sp in ('top', 'right'):
        ax_ff.spines[sp].set_visible(False)
    ax_ff.spines['left'].set_color(grid_col)
    ax_ff.spines['bottom'].set_color(grid_col)
    ax_ff.legend(loc='lower left', frameon=False, fontsize=6.0, labelcolor=ink)
    ax_ff.text(-0.26, 1.06, 'c', transform=ax_ff.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax_ff.text(-0.14, 1.06, f"Force-field shift ({lbl_a} vs. {lbl_b})", transform=ax_ff.transAxes,
               fontsize=7.9, fontweight='bold', color=ink, va='bottom')

    tot_a, tot_b, tot_d = diff['total_a'], diff['total_b'], diff['total_ddE']
    shift_word = 'destabilization' if tot_d > 0.05 else ('stabilization' if tot_d < -0.05 else 'neutral shift')
    fig.text(0.045, 0.960, title or f"Dual-complex ΔΔE & steric volume-delta autopsy: {lbl_a} vs. {lbl_b}",
             fontsize=12.2, fontweight='bold', color=ink, va='top')
    fig.text(0.045, 0.927,
             f"ΔE({lbl_a}) = {tot_a:+.2f} kcal/mol  →  ΔE({lbl_b}) = {tot_b:+.2f} kcal/mol  "
             f"(ΔΔE = {tot_d:+.2f} kcal/mol {shift_word})  ·  exact AtomicDockExplain + Connolly cavity delta",
             fontsize=7.6, color=sub_ink, va='top')

    handles = [
        Patch(facecolor='#F7B8AE', edgecolor=_NPG_RED, hatch='////', label=f'{lbl_b} steric occlusion (+wall)'),
        Patch(facecolor='#ADEAD8', edgecolor=_NPG_TEAL, label=f'{lbl_b} opened void (−wall)'),
        Patch(facecolor=_NPG_RED, alpha=0.80, label='Destabilized ligand atom (ΔΔE > 0)'),
        Patch(facecolor=_NPG_TEAL, alpha=0.80, label='Stabilized ligand atom (ΔΔE < 0)'),
    ]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.50, 0.008),
               ncol=4, frameon=False, fontsize=6.4, labelcolor=ink)

    out_dir = os.path.dirname(os.path.abspath(output_file))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    fig.savefig(output_file, dpi=dpi, facecolor=bg)
    plt.close(fig)
    logger.info("Dual-complex ΔΔE & steric volume-delta plate saved to: %s", output_file)
    return output_file
