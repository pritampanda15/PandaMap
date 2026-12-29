"""
Multi-Pose / Docking-Campaign SAR Landscape (``draw_campaign_sar``).

Zero extra dependencies (pure NumPy hierarchical average-linkage clustering —
no SciPy required):
* Takes any list of analysed complexes / docked poses (automatically invoked by
  ``analyze_batch()`` and CLI batch / ``--all-poses`` runs when ≥2 entries
  succeed, or directly from Python on a list of ``HybridProtLigMapper`` objects
  or summary records).
* Renders a Nature 183 mm 3-panel docking-campaign plate:
    a) Left-aligned pure-NumPy dendrogram + clustered ``Pose × Pocket Residue``
       interaction glyph matrix (`HB`, `W`, `±`, `π`, `π+`, `dπ`, `aπ`, `Aπ`, `H`)
       shaded by contact closeness.
    b) Aligned docking affinity (Vina / SDF score when present) vs.
       ``AtomicDockExplain`` ΔE bars flagging steric clashes in crimson.
    c) Consensus core anchor conservation (%) separating universal pocket
       anchors (≥75%) from pose-selective subpocket contacts, plus a campaign
       telemetry card.
"""
import logging
import os

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import FancyBboxPatch, Patch, Rectangle

from .diagram import _PRIORITY
from .energy_attribution import attribute_energies
from .figure_parts import apply_nature_typography, colours, residue_label, type_colour

logger = logging.getLogger("pandamap")

_NPG_TEAL = '#00A087'
_NPG_RED = '#E64B35'
_NPG_BLUE = '#3C5488'
_NPG_GOLD = '#D97706'

_SHORT_SYM = {
    'hydrogen_bonds': 'HB', 'water_bridges': 'W', 'ionic': '±', 'salt_bridge': '±',
    'halogen_bonds': 'X', 'metal_coordination': 'M', 'covalent': 'Cv',
    'pi_pi_stacking': 'π', 'pi_cation': 'π+', 'cation_pi': 'cπ',
    'donor_pi': 'dπ', 'amide_pi': 'aπ', 'carbon_pi': 'Cπ',
    'alkyl_pi': 'Aπ', 'hydrophobic': 'H',
}


def _is_dark_theme(theme):
    c = colours(theme)
    paper = to_rgb(c.get('paper', '#ffffff'))
    return (0.299 * paper[0] + 0.587 * paper[1] + 0.114 * paper[2]) < 0.45


def _average_linkage_order(X):
    """Pure-NumPy agglomerative average-linkage clustering returning leaf order & merges."""
    n = X.shape[0]
    if n <= 1:
        return list(range(n)), []
    D = np.linalg.norm(X[:, None, :] - X[None, :, :], axis=2)
    clusters = {i: [i] for i in range(n)}
    active = list(range(n))
    next_id = n
    merges = []
    while len(active) > 1:
        best_pair = (active[0], active[1])
        best_d = float('inf')
        for ia in range(len(active)):
            for ib in range(ia + 1, len(active)):
                c1, c2 = active[ia], active[ib]
                d = float(D[np.ix_(clusters[c1], clusters[c2])].mean())
                if d < best_d:
                    best_d = d
                    best_pair = (c1, c2)
        c1, c2 = best_pair
        merges.append((c1, c2, best_d, next_id))
        clusters[next_id] = clusters[c1] + clusters[c2]
        active.remove(c1)
        active.remove(c2)
        active.append(next_id)
        next_id += 1
    return clusters[active[0]], merges


def _normalize_entries(entries):
    """Accept dicts (from batch.py) or (name, mapper[, score]) tuples or mappers."""
    records = []
    for idx, item in enumerate(entries, 1):
        if isinstance(item, dict) and 'rmap' in item:
            records.append(item)
            continue
        if isinstance(item, (tuple, list)):
            name = str(item[0])
            mp = item[1]
            dock_sc = item[2] if len(item) > 2 else getattr(mp, 'docking_score', None)
        else:
            mp = item
            name = os.path.splitext(os.path.basename(str(mp.structure_file)))[0]
            if getattr(mp, 'ligand_pose', 1) and getattr(mp, 'ligand_file', None):
                name = f"{os.path.splitext(os.path.basename(str(mp.ligand_file)))[0]}_p{mp.ligand_pose}"
            dock_sc = getattr(mp, 'docking_score', None)

        if not getattr(mp, 'interactions', None):
            mp.detect_interactions()
        try:
            de_val = float(attribute_energies(mp)['totals']['total'])
        except Exception:
            de_val = float(mp.interaction_score()['score'])
        rmap = {}
        for itype, contacts in (mp.interactions or {}).items():
            for c in contacts:
                res = c.get('protein_residue')
                if res is None:
                    continue
                lbl = residue_label(res, False)
                dist = float(c.get('distance', 3.5))
                if lbl not in rmap or _PRIORITY.get(itype, 99) < _PRIORITY.get(rmap[lbl][0], 99):
                    rmap[lbl] = (itype, dist)
        records.append({
            'name': name,
            'docking_score': float(dock_sc) if dock_sc is not None else None,
            'de': de_val,
            'interaction_score': float(mp.interaction_score()['score']),
            'rmap': rmap,
        })
    return records


def draw_campaign_sar(entries, output_file='campaign_sar_landscape.png', dpi=220,
                      title=None, theme=None, max_poses=24, max_residues=16):
    """
    Draw PandaMap's **Multi-Pose / Docking-Campaign SAR Landscape** from a list
    of analysed complexes, docked poses, or ``analyze_batch`` campaign records.
    """
    apply_nature_typography()
    records = _normalize_entries(entries)
    if len(records) < 2:
        logger.warning("Campaign SAR landscape needs at least 2 poses/structures; skipping.")
        return None

    # Cap huge screens cleanly by top docking score / ΔE
    if len(records) > max_poses:
        records = sorted(
            records,
            key=lambda r: (r['docking_score'] if r['docking_score'] is not None else r['de']),
        )[:max_poses]

    dark = _is_dark_theme(theme)
    c_theme = colours(theme)
    bg = c_theme.get('paper', '#0E1218' if dark else '#FFFFFF')
    ink = c_theme.get('ink', '#E8EEF5' if dark else '#1A202C')
    sub_ink = '#9AA6B8' if dark else '#526071'
    grid_col = '#242C38' if dark else '#E5EAF0'
    empty_cell = '#151B26' if dark else '#F8FAFC'
    card_bg = '#151B26' if dark else '#F8FAFC'

    res_counts = {}
    for rec in records:
        for rlbl in rec['rmap']:
            res_counts[rlbl] = res_counts.get(rlbl, 0) + 1
    if not res_counts:
        logger.warning("No contacts across campaign entries; skipping SAR landscape.")
        return None

    top_res = [k for k, _ in sorted(res_counts.items(), key=lambda kv: (-kv[1], kv[0]))[:max_residues]]
    n_p, n_r = len(records), len(top_res)
    fp_mat = np.zeros((n_p, n_r), dtype=float)
    for i, rec in enumerate(records):
        for j, rlbl in enumerate(top_res):
            if rlbl in rec['rmap']:
                itype = rec['rmap'][rlbl][0]
                fp_mat[i, j] = 2.0 if itype in ('hydrogen_bonds', 'water_bridges', 'ionic') else 1.0

    order, merges = _average_linkage_order(fp_mat)
    ordered_recs = [records[i] for i in order]

    row_of_orig = {orig_idx: row for row, orig_idx in enumerate(order)}
    node_y = {orig: float(row) for orig, row in row_of_orig.items()}
    node_x = {orig: 0.0 for orig in row_of_orig}

    fig_h = max(6.8, min(9.8, 5.2 + 0.19 * n_p))
    fig = plt.figure(figsize=(11.2, fig_h), facecolor=bg)
    ax_den = fig.add_axes([0.025, 0.37, 0.085, 0.475])
    ax_mat = fig.add_axes([0.220, 0.37, 0.540, 0.475])
    ax_sc = fig.add_axes([0.780, 0.37, 0.190, 0.475])
    ax_cons = fig.add_axes([0.220, 0.11, 0.540, 0.175])
    ax_card = fig.add_axes([0.780, 0.11, 0.190, 0.175])
    ax_card.axis('off')
    for a in (ax_den, ax_mat, ax_sc, ax_cons):
        a.set_facecolor(bg)

    # Dendrogram
    max_d = max((m[2] for m in merges), default=1.0)
    if max_d < 1e-6:
        max_d = 1.0
    for c1, c2, dist, nid in merges:
        y1, y2 = node_y[c1], node_y[c2]
        x1, x2 = node_x[c1], node_x[c2]
        xn = dist if dist > 1e-6 else max_d * 0.15
        ax_den.plot([x1, xn, xn, x2], [y1, y1, y2, y2], color=sub_ink, lw=1.0)
        node_y[nid] = 0.5 * (y1 + y2)
        node_x[nid] = xn
    ax_den.set_xlim(max_d * 1.12, -0.05)
    ax_den.set_ylim(n_p - 0.5, -0.5)
    ax_den.axis('off')

    # Clustered glyph matrix
    ax_mat.set_xlim(-0.5, n_r - 0.5)
    ax_mat.set_ylim(n_p - 0.5, -0.5)
    for r_i, rec in enumerate(ordered_recs):
        for c_j, rlbl in enumerate(top_res):
            ax_mat.add_patch(Rectangle((c_j - 0.46, r_i - 0.44), 0.92, 0.88,
                                       facecolor=empty_cell, edgecolor=grid_col, lw=0.45, zorder=1))
            if rlbl in rec['rmap']:
                itype, dist = rec['rmap'][rlbl]
                col = type_colour(c_theme, itype)
                alp = float(np.clip(1.05 - (dist - 2.4) / 4.2, 0.50, 0.95))
                ax_mat.add_patch(FancyBboxPatch((c_j - 0.40, r_i - 0.36), 0.80, 0.72,
                                                boxstyle='round,pad=0.02,rounding_size=0.14',
                                                facecolor=col, edgecolor=bg, lw=0.55, alpha=alp, zorder=3))
                sym = _SHORT_SYM.get(itype, '•')
                ax_mat.text(c_j, r_i, sym, fontsize=5.7, fontweight='bold', color='#FFFFFF',
                            ha='center', va='center', zorder=5)

    ax_mat.set_xticks(np.arange(n_r))
    ax_mat.set_xticklabels(top_res, rotation=42, ha='right', fontsize=6.3, color=ink)
    ax_mat.set_yticks(np.arange(n_p))
    ax_mat.set_yticklabels([r['name'][:20] for r in ordered_recs], fontsize=6.4, color=ink)
    ax_mat.tick_params(length=0)
    for sp in ax_mat.spines.values():
        sp.set_color(grid_col)
    ax_mat.text(-0.15, 1.04, 'a', transform=ax_mat.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax_mat.text(-0.08, 1.04, f"Hierarchically clustered interaction matrix ({n_p} entries × {n_r} pocket residues)",
                transform=ax_mat.transAxes, fontsize=7.9, fontweight='bold', color=ink, va='bottom')

    # Right panel: Docking affinity (if present) + AtomicDockExplain ΔE
    ys = np.arange(n_p)
    has_dock = any(r['docking_score'] is not None for r in ordered_recs)
    des = [float(r['de']) for r in ordered_recs]
    des_clip = [float(np.clip(v, -14.0, 11.5)) for v in des]
    de_cols = [_NPG_RED if v > 0 else _NPG_TEAL for v in des]
    if has_dock:
        docks = [float(r['docking_score']) if r['docking_score'] is not None else 0.0 for r in ordered_recs]
        ax_sc.barh(ys - 0.17, docks, height=0.32, color='#60A5FA' if dark else _NPG_BLUE, alpha=0.88, label='Docking score')
        ax_sc.barh(ys + 0.17, des_clip, height=0.32, color=de_cols, alpha=0.85, label='ΔE (teal / red clash)')
        min_x = min(min(docks), min(des_clip), -4.0) - 1.5
    else:
        ax_sc.barh(ys, des_clip, height=0.58, color=de_cols, alpha=0.88, label='AtomicDock ΔE')
        min_x = min(min(des_clip), -4.0) - 1.5
    for k, v in enumerate(des):
        if v > 11.5:
            ax_sc.text(11.8, k + (0.17 if has_dock else 0.0), f"+{v:.0f}",
                       fontsize=5.5, fontweight='bold', color=_NPG_RED, va='center', ha='left')
    ax_sc.axvline(0.0, color=ink, lw=0.7)
    max_x = 15.2 if any(v > 11.5 for v in des) else max(2.0, max(des_clip) + 2.0)
    ax_sc.set_xlim(min_x, max_x)
    ax_sc.set_ylim(n_p - 0.5, -0.5)
    ax_sc.set_yticks([])
    ax_sc.set_xlabel('Score / ΔE (kcal/mol)', fontsize=6.6, color=ink)
    ax_sc.tick_params(axis='x', labelsize=6.0, colors=sub_ink)
    ax_sc.grid(axis='x', color=grid_col, lw=0.5)
    ax_sc.set_axisbelow(True)
    for sp in ('top', 'right', 'left'):
        ax_sc.spines[sp].set_visible(False)
    ax_sc.spines['bottom'].set_color(grid_col)
    ax_sc.legend(loc='upper right', bbox_to_anchor=(1.02, 1.02), frameon=True,
                 facecolor=bg, edgecolor='none', framealpha=0.88, fontsize=5.5, labelcolor=ink)
    ax_sc.text(0.0, 1.04, 'b', transform=ax_sc.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax_sc.text(0.11, 1.04, 'Affinity & ΔE', transform=ax_sc.transAxes, fontsize=7.9, fontweight='bold', color=ink, va='bottom')

    # Bottom conservation panel
    cons_pct = [100.0 * res_counts[rlbl] / n_p for rlbl in top_res]
    ccols = [_NPG_TEAL if v >= 75 else (('#60A5FA' if dark else _NPG_BLUE) if v >= 45 else _NPG_GOLD) for v in cons_pct]
    ax_cons.bar(np.arange(n_r), cons_pct, width=0.68, color=ccols, alpha=0.88)
    ax_cons.axhline(75, color=_NPG_TEAL, lw=0.8, ls='--', alpha=0.65)
    ax_cons.set_xlim(-0.5, n_r - 0.5)
    ax_cons.set_ylim(0, 112)
    ax_cons.set_xticks(np.arange(n_r))
    ax_cons.set_xticklabels(top_res, rotation=38, ha='right', fontsize=6.2, color=ink)
    ax_cons.set_ylabel('Conservation (%)', fontsize=6.6, color=ink)
    ax_cons.tick_params(axis='y', labelsize=6.0, colors=sub_ink)
    ax_cons.grid(axis='y', color=grid_col, lw=0.5)
    ax_cons.set_axisbelow(True)
    for sp in ('top', 'right'):
        ax_cons.spines[sp].set_visible(False)
    ax_cons.spines['left'].set_color(grid_col)
    ax_cons.spines['bottom'].set_color(grid_col)
    ax_cons.text(-0.15, 1.06, 'c', transform=ax_cons.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax_cons.text(-0.08, 1.06, 'Consensus core anchors (≥75%) vs. pose-selective subpocket residues',
                 transform=ax_cons.transAxes, fontsize=7.8, fontweight='bold', color=ink, va='bottom')

    # Summary telemetry card
    n_core = sum(1 for v in cons_pct if v >= 75)
    best_de = min(des)
    ax_card.add_patch(FancyBboxPatch((0.02, 0.04), 0.96, 0.92, boxstyle='round,pad=0.04',
                                     facecolor=card_bg, edgecolor=grid_col, lw=0.9))
    ax_card.text(0.08, 0.86, 'Campaign Summary', fontsize=7.5, fontweight='bold', color=ink, va='top')
    ax_card.text(0.08, 0.69, f"• {n_p} complexes / poses", fontsize=6.4, color=sub_ink, va='top')
    ax_card.text(0.08, 0.54, f"• {n_core} conserved core anchors", fontsize=6.4, color=_NPG_TEAL, fontweight='bold', va='top')
    if has_dock:
        best_dk = min(r['docking_score'] for r in ordered_recs if r['docking_score'] is not None)
        ax_card.text(0.08, 0.39, f"• Best score: {best_dk:.1f} kcal/mol", fontsize=6.4,
                     color='#60A5FA' if dark else _NPG_BLUE, va='top')
    else:
        ax_card.text(0.08, 0.39, f"• Best ΔE: {best_de:+.1f} kcal/mol", fontsize=6.4,
                     color='#60A5FA' if dark else _NPG_BLUE, va='top')
    ax_card.text(0.08, 0.24, '• Pure-NumPy linkage tree', fontsize=6.4, color=sub_ink, va='top')

    fig.text(0.025, 0.960, title or f"Multi-pose docking campaign SAR landscape ({n_p} complexes)",
             fontsize=12.3, fontweight='bold', color=ink, va='top')
    fig.text(0.025, 0.927,
             "Hierarchical interaction-fingerprint clustering (zero SciPy) · paired docking score & AtomicDockExplain ΔE · "
             "consensus vs. divergent subpocket anchors",
             fontsize=7.6, color=sub_ink, va='top')

    handles = [
        Patch(facecolor=type_colour(c_theme, 'hydrogen_bonds'), label='HB · H-bond'),
        Patch(facecolor=type_colour(c_theme, 'water_bridges'), label='W · Water bridge'),
        Patch(facecolor=type_colour(c_theme, 'ionic'), label='± · Ionic'),
        Patch(facecolor=type_colour(c_theme, 'pi_cation'), label='π+ / dπ · Pi-polar'),
        Patch(facecolor=type_colour(c_theme, 'alkyl_pi'), label='Aπ · Alkyl-pi'),
        Patch(facecolor=type_colour(c_theme, 'hydrophobic'), label='H · Hydrophobic'),
    ]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.50, 0.008),
               ncol=6, frameon=False, fontsize=6.3, labelcolor=ink)

    out_dir = os.path.dirname(os.path.abspath(output_file))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    fig.savefig(output_file, dpi=dpi, facecolor=bg)
    plt.close(fig)
    logger.info("Docking campaign SAR landscape saved to: %s", output_file)
    return output_file
