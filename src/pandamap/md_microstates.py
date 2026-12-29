"""
MD Binding-Mode Microstate & Cooperative Contact Network
(``analyze_md_microstates``, ``draw_md_microstates``).

Zero extra dependencies (pure NumPy PCA + deterministic k-means++ + Pearson
phi-coefficient correlation directly on ``trajectory_fingerprints.csv``):
* Discovers distinct ligand binding-mode microstates across an MD trajectory
  (or multi-pose ensemble), computing state populations (%), Markov transition
  probabilities ``T_ij``, mean state dwell times ``tau`` (ns), and each state's
  most enriched signature contacts.
* Computes the pairwise contact co-occurrence / anti-correlation matrix
  (``phi`` coefficient) cleanly separating cooperative contact locks (``+``)
  from mutually exclusive toggle contacts (``−``).
* Renders a Nature 183 mm 3-panel MD dynamics plate:
    a) Directed Markov binding-mode microstate transition graph + signature cards.
    b) Cooperative vs. mutually exclusive contact correlation matrix.
    c) Time-resolved microstate switching barcode across the full trajectory.
"""
import csv
import logging
import os

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.patches import Circle, FancyArrowPatch, Patch

from .figure_parts import apply_nature_typography, colours

logger = logging.getLogger("pandamap")

_NPG_TEAL = '#00A087'
_NPG_RED = '#E64B35'
_NPG_BLUE = '#3C5488'
_NPG_GOLD = '#D97706'

_SHORT_TYPE = {
    'hydrogen_bonds': 'HB', 'water_bridges': 'W', 'ionic': 'Ion',
    'halogen_bonds': 'X', 'metal_coordination': 'M', 'covalent': 'Cv',
    'pi_pi_stacking': 'ππ', 'pi_cation': 'π+', 'cation_pi': 'cπ',
    'donor_pi': 'dπ', 'amide_pi': 'aπ', 'carbon_pi': 'Cπ',
    'alkyl_pi': 'Aπ', 'hydrophobic': 'Hyd',
}


def _is_dark_theme(theme):
    c = colours(theme)
    paper = to_rgb(c.get('paper', '#ffffff'))
    return (0.299 * paper[0] + 0.587 * paper[1] + 0.114 * paper[2]) < 0.45


def _fmt_contact_col(col):
    parts = col.split(':')
    rn = parts[0]
    tp = _SHORT_TYPE.get(parts[-1], parts[-1][:3])
    return f"{rn} ({tp})"


def _kmeans_numpy(X, k=3, n_init=12, max_iter=60, seed=11):
    """Deterministic pure-NumPy k-means++ clustering."""
    rng = np.random.default_rng(seed)
    n = X.shape[0]
    if n <= k:
        return np.arange(n, dtype=int) % max(1, k)
    best_inertia = float('inf')
    best_labels = np.zeros(n, dtype=int)
    for _ in range(n_init):
        cents = [X[int(rng.integers(0, n))].copy()]
        for _c in range(1, k):
            d2 = np.min([np.sum((X - c) ** 2, axis=1) for c in cents], axis=0)
            tot = float(d2.sum())
            if tot <= 1e-12:
                cents.append(X[int(rng.integers(0, n))].copy())
            else:
                cents.append(X[int(rng.choice(n, p=d2 / tot))].copy())
        cents = np.array(cents)
        for _it in range(max_iter):
            d2 = np.sum((X[:, None, :] - cents[None, :, :]) ** 2, axis=2)
            lbls = np.argmin(d2, axis=1)
            new_c = np.array([
                X[lbls == c].mean(axis=0) if np.any(lbls == c) else cents[c]
                for c in range(k)
            ])
            if np.allclose(new_c, cents, atol=1e-5):
                break
            cents = new_c
        inertia = float(np.sum((X - cents[lbls]) ** 2))
        if inertia < best_inertia:
            best_inertia = inertia
            best_labels = lbls.copy()
    return best_labels


def analyze_md_microstates(fingerprints_csv, n_states=3, max_corr_contacts=14):
    """
    Cluster ``trajectory_fingerprints.csv`` into binding-mode microstates and
    compute Markov transition probabilities, dwell times, and pairwise contact
    correlations (phi coefficient).
    """
    with open(fingerprints_csv, 'r', encoding='utf-8') as fh:
        rdr = csv.reader(fh)
        header = next(rdr, None)
        rows = list(rdr)

    if not header or len(header) < 3 or len(rows) < 4:
        return None

    times = np.array([float(r[1]) for r in rows], dtype=float)
    raw_cols = header[2:]
    M_raw = np.array([[int(float(x)) for x in r[2:]] for r in rows], dtype=float)
    n_frames, n_cols = M_raw.shape

    occ = M_raw.mean(axis=0)
    dyn_idx = np.where((occ >= 0.05) & (occ <= 0.97))[0]
    if len(dyn_idx) < 2:
        dyn_idx = np.where(occ > 0.0)[0]
    if len(dyn_idx) == 0:
        return None

    k_eff = max(2, min(int(n_states), 3, max(2, n_frames // 2)))
    X_dyn = M_raw[:, dyn_idx]
    Xc = X_dyn - X_dyn.mean(axis=0)
    if float(np.max(np.abs(Xc))) > 1e-8:
        U, S, _ = np.linalg.svd(Xc, full_matrices=False)
        n_pc = min(6, U.shape[1])
        Z = U[:, :n_pc] * S[:n_pc]
        labels_raw = _kmeans_numpy(Z, k=k_eff, n_init=15, seed=11)
    else:
        labels_raw = np.zeros(n_frames, dtype=int)

    # Collapse empty clusters cleanly and order by descending population
    present = sorted(set(int(x) for x in labels_raw))
    counts = sorted([(int(np.sum(labels_raw == s)), s) for s in present], reverse=True)
    k_real = len(counts)
    remap = {old: new for new, (_, old) in enumerate(counts)}
    states = np.array([remap[int(s)] for s in labels_raw], dtype=int)

    dt_ns = float(np.median(np.diff(times))) if len(times) > 1 and float(np.ptp(times)) > 1e-6 else 1.0
    use_frame_axis = float(np.ptp(times)) <= 1e-6

    T_cnt = np.zeros((k_real, k_real), dtype=int)
    for t in range(n_frames - 1):
        T_cnt[states[t], states[t + 1]] += 1
    T_prob = T_cnt / np.maximum(1, T_cnt.sum(axis=1, keepdims=True))
    pops = [100.0 * float(np.mean(states == s)) for s in range(k_real)]
    dwells = [dt_ns / max(1e-3, 1.0 - min(0.995, float(T_prob[s, s]))) for s in range(k_real)]

    state_sigs = []
    for s in range(k_real):
        s_occ = M_raw[states == s].mean(axis=0)
        enrich = s_occ - occ
        top_s = np.argsort(enrich)[::-1][:3]
        state_sigs.append([(_fmt_contact_col(raw_cols[i]), 100.0 * float(s_occ[i]), 100.0 * float(enrich[i]))
                           for i in top_s])

    # Pairwise correlation matrix across most dynamic contacts ordered by PC1 loading
    var_order = dyn_idx[np.argsort(occ[dyn_idx] * (1.0 - occ[dyn_idx]))[::-1][:max_corr_contacts]]
    X_top = M_raw[:, var_order]
    if len(var_order) >= 2:
        Xt_c = X_top - X_top.mean(axis=0)
        if float(np.max(np.abs(Xt_c))) > 1e-8:
            _, _, Vt_c = np.linalg.svd(Xt_c, full_matrices=False)
            var_order = var_order[np.argsort(Vt_c[0])]
            X_top = M_raw[:, var_order]
        with np.errstate(divide='ignore', invalid='ignore'):
            corr = np.corrcoef(X_top.T)
        corr = np.nan_to_num(corr, nan=0.0)
        if corr.ndim == 0:
            corr = np.array([[1.0]])
    else:
        corr = np.ones((len(var_order), len(var_order)), dtype=float)
    top_names = [_fmt_contact_col(raw_cols[i]) for i in var_order]

    return {
        'n_frames': n_frames,
        'n_contacts': n_cols,
        'n_states': k_real,
        'times': times,
        'use_frame_axis': use_frame_axis,
        'states': states,
        'populations': pops,
        'dwell_times': dwells,
        'transition_counts': T_cnt,
        'transition_probs': T_prob,
        'n_transitions': int(np.sum(np.diff(states) != 0)),
        'state_signatures': state_sigs,
        'corr_matrix': corr,
        'corr_labels': top_names,
    }


def draw_md_microstates(fingerprints_csv, output_file='trajectory_microstates.png',
                        dpi=220, title=None, theme=None, n_states=3):
    """
    Draw PandaMap's **MD Binding-Mode Microstate & Cooperative Contact Network**
    from ``trajectory_fingerprints.csv``.
    """
    apply_nature_typography()
    res = analyze_md_microstates(fingerprints_csv, n_states=n_states)
    if res is None:
        logger.warning("Not enough trajectory frames/contacts for microstate graph; skipping.")
        return None

    dark = _is_dark_theme(theme)
    c_theme = colours(theme)
    bg = c_theme.get('paper', '#0E1218' if dark else '#FFFFFF')
    ink = c_theme.get('ink', '#E8EEF5' if dark else '#1A202C')
    sub_ink = '#9AA6B8' if dark else '#526071'
    grid_col = '#242C38' if dark else '#E5EAF0'
    card_bg = '#151B26' if dark else '#F8FAFC'
    badge_bg = '#1A202C' if dark else '#FFFFFF'

    k_real = res['n_states']
    pops = res['populations']
    dwells = res['dwell_times']
    T_cnt = res['transition_counts']
    T_prob = res['transition_probs']
    states = res['states']
    times = res['times']
    use_frame = res['use_frame_axis']
    unit_t = 'fr' if use_frame else 'ns'
    x_t = np.arange(res['n_frames'], dtype=float) if use_frame else times

    st_cols = [_NPG_TEAL, '#60A5FA' if dark else _NPG_BLUE, '#F59E0B' if dark else _NPG_GOLD]

    fig = plt.figure(figsize=(11.2, 7.3), facecolor=bg)
    gs = fig.add_gridspec(
        2, 2, width_ratios=[1.12, 1.0], height_ratios=[2.05, 0.72],
        left=0.04, right=0.955, top=0.855, bottom=0.105, wspace=0.26, hspace=0.34,
    )
    ax_g = fig.add_subplot(gs[0, 0])
    ax_c = fig.add_subplot(gs[0, 1])
    ax_t = fig.add_subplot(gs[1, :])
    for a in (ax_g, ax_c, ax_t):
        a.set_facecolor(bg)

    # Panel a: Markov transition network
    if k_real == 3:
        node_pos = [(-0.02, 0.56), (-0.72, -0.48), (0.72, -0.48)]
        card_offsets = [(0.62, 0.56), (-0.72, -1.03), (0.72, -1.03)]
        card_ha = ['left', 'center', 'center']
    elif k_real == 2:
        node_pos = [(-0.62, 0.10), (0.62, 0.10)]
        card_offsets = [(-0.62, -0.68), (0.62, -0.68)]
        card_ha = ['center', 'center']
    else:
        node_pos = [(0.0, 0.15)]
        card_offsets = [(0.0, -0.68)]
        card_ha = ['center']
    node_r = [0.24 + 0.14 * (p / 100.0) for p in pops]

    for i in range(k_real):
        for j in range(k_real):
            if i == j or T_cnt[i, j] == 0:
                continue
            p_ij = float(T_prob[i, j])
            p1, p2 = np.array(node_pos[i]), np.array(node_pos[j])
            vec = p2 - p1
            L = float(np.linalg.norm(vec))
            u = vec / max(L, 1e-9)
            start = p1 + u * (node_r[i] + 0.04)
            end = p2 - u * (node_r[j] + 0.04)
            rad = 0.22
            lw_a = 1.1 + 5.5 * min(p_ij, 0.35)
            ax_g.add_patch(FancyArrowPatch(
                tuple(start), tuple(end),
                connectionstyle=f'arc3,rad={rad}',
                arrowstyle='-|>,head_width=4.5,head_length=6.0',
                color=st_cols[i], lw=lw_a, ls='--' if p_ij < 0.01 else '-', alpha=0.82, zorder=4,
            ))
            mid = 0.5 * (start + end)
            perp = np.array([-u[1], u[0]])
            lpos = mid - perp * 0.14
            plbl = f"{p_ij * 100:.1f}%" if p_ij >= 0.01 else f"{p_ij * 100:.1f}% (switch)"
            ax_g.text(lpos[0], lpos[1], plbl, fontsize=5.9, fontweight='bold',
                      color=st_cols[i], ha='center', va='center', zorder=12,
                      bbox=dict(boxstyle='round,pad=0.12', facecolor=badge_bg, edgecolor=st_cols[i], lw=0.55, alpha=0.92))

    for s in range(k_real):
        x, y = node_pos[s]
        r = node_r[s]
        ax_g.add_patch(Circle((x, y), r, facecolor=st_cols[s], edgecolor=bg, lw=2.2, alpha=0.92, zorder=8))
        ax_g.add_patch(Circle((x, y), r + 0.035, facecolor='none', edgecolor=st_cols[s], lw=1.0, alpha=0.38, zorder=7))
        ax_g.text(x, y + 0.06, f"State {s + 1}", fontsize=8.4, fontweight='bold', color='#FFFFFF', ha='center', va='center', zorder=10)
        ax_g.text(x, y - 0.07, f"{pops[s]:.1f}% · τ={dwells[s]:.1f} {unit_t}", fontsize=6.4, color='#FFFFFF',
                  ha='center', va='center', zorder=10)
        sig_lines = [f"+ {nm} ({oc:.0f}%)" for nm, oc, _ in res['state_signatures'][s]]
        cx, cy = card_offsets[s]
        ax_g.text(cx, cy, f"State {s + 1} signature:\n" + '\n'.join(sig_lines),
                  fontsize=5.9, color=ink, ha=card_ha[s], va='center', zorder=14,
                  bbox=dict(boxstyle='round,pad=0.25', facecolor=card_bg, edgecolor=st_cols[s], lw=0.85, alpha=0.95))

    ax_g.set_xlim(-1.35, 1.55)
    ax_g.set_ylim(-1.30, 1.05)
    ax_g.set_aspect('equal', adjustable='box')
    ax_g.axis('off')
    ax_g.text(0.0, 1.03, 'a', transform=ax_g.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax_g.text(0.045, 1.03, 'Binding-mode microstates & Markov transition probabilities',
              transform=ax_g.transAxes, fontsize=7.9, fontweight='bold', color=ink, va='bottom')

    # Panel b: Contact correlation matrix
    corr = res['corr_matrix']
    top_names = res['corr_labels']
    corr_cmap = LinearSegmentedColormap.from_list(
        'pandamap_corr_dark' if dark else 'pandamap_corr_light',
        [_NPG_RED, '#5A231E', '#141923', '#103D36', _NPG_TEAL] if dark
        else [_NPG_RED, '#F9D6D0', '#FFFFFF', '#B8E5DD', _NPG_TEAL],
    )
    im_c = ax_c.imshow(corr, cmap=corr_cmap, vmin=-0.75, vmax=0.75, aspect='equal')
    for i in range(len(top_names)):
        for j in range(len(top_names)):
            if i != j and abs(corr[i, j]) >= 0.30:
                ax_c.text(j, i, f"{corr[i, j]:+.1f}", fontsize=5.1, fontweight='bold',
                          color='#FFFFFF' if (dark or abs(corr[i, j]) >= 0.50) else '#1A202C',
                          ha='center', va='center')
    ax_c.set_xticks(np.arange(len(top_names)))
    ax_c.set_xticklabels(top_names, rotation=48, ha='right', fontsize=5.8, color=ink)
    ax_c.set_yticks(np.arange(len(top_names)))
    ax_c.set_yticklabels(top_names, fontsize=5.8, color=ink)
    ax_c.tick_params(length=0)
    for sp in ax_c.spines.values():
        sp.set_color(grid_col)
    cb = fig.colorbar(im_c, ax=ax_c, fraction=0.046, pad=0.04)
    cb.set_label('Contact correlation φ (+coop / −toggle)', fontsize=6.3, color=sub_ink)
    cb.ax.tick_params(labelsize=5.8, colors=sub_ink)
    cb.outline.set_edgecolor(grid_col)
    ax_c.text(-0.26, 1.04, 'b', transform=ax_c.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax_c.text(-0.14, 1.04, 'Cooperative vs. mutually exclusive contacts',
              transform=ax_c.transAxes, fontsize=7.9, fontweight='bold', color=ink, va='bottom')

    # Panel c: Microstate barcode
    for t_i in range(len(x_t) - 1):
        ax_t.axvspan(x_t[t_i], x_t[t_i + 1], color=st_cols[states[t_i]], alpha=0.90, lw=0)
    ax_t.set_xlim(float(x_t[0]), float(x_t[-1]) if len(x_t) > 1 else 1.0)
    ax_t.set_ylim(0, 1)
    ax_t.set_yticks([])
    xlabel = (f"Frame index — {res['n_frames']} frames · colored by active binding-mode microstate"
              if use_frame else
              f"Simulation time (ns) — {res['n_frames']} frames · colored by active binding-mode microstate")
    ax_t.set_xlabel(xlabel, fontsize=7.0, color=ink)
    ax_t.tick_params(axis='x', labelsize=6.3, colors=sub_ink)
    for sp in ('top', 'right', 'left'):
        ax_t.spines[sp].set_visible(False)
    ax_t.spines['bottom'].set_color(grid_col)
    span_str = f"0 – {x_t[-1]:.0f} frames" if use_frame else f"0 – {x_t[-1]:.1f} ns"
    ax_t.text(0.0, 1.08, 'c', transform=ax_t.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
    ax_t.text(0.025, 1.08, f"Time-resolved microstate switching barcode ({span_str} · {res['n_transitions']} transitions)",
              transform=ax_t.transAxes, fontsize=7.9, fontweight='bold', color=ink, va='bottom')

    pop_summary = ', '.join(f"State {s + 1} ({pops[s]:.1f}%)" for s in range(k_real))
    fig.text(0.04, 0.960, title or 'MD binding-mode microstates & cooperative contact network',
             fontsize=12.3, fontweight='bold', color=ink, va='top')
    fig.text(0.04, 0.927,
             f"{res['n_frames']} frames × {res['n_contacts']} tracked contacts  ·  "
             f"pure-NumPy PCA + k-means (k={k_real})  ·  {pop_summary}",
             fontsize=7.6, color=sub_ink, va='top')

    handles = [Patch(facecolor=st_cols[s], label=f"State {s + 1} ({pops[s]:.1f}%)") for s in range(k_real)]
    handles += [
        Patch(facecolor=_NPG_TEAL, alpha=0.55, label='Positive φ: cooperative contact lock'),
        Patch(facecolor=_NPG_RED, alpha=0.55, label='Negative φ: mutually exclusive toggle'),
    ]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.50, 0.008),
               ncol=min(len(handles), 5), frameon=False, fontsize=6.4, labelcolor=ink)

    out_dir = os.path.dirname(os.path.abspath(output_file))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    fig.savefig(output_file, dpi=dpi, facecolor=bg)
    plt.close(fig)
    logger.info("MD binding-mode microstate network saved to: %s", output_file)
    return output_file
