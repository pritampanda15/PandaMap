"""
PandaMap SAR Biophysical Spectrum (``draw_sar_spectrum``).

A multi-track atom-resolved biophysical inference figure formatted to
Nature Portfolio publication standards (183 mm double-column width,
Arial/Helvetica 5–8 pt typography, approved NPG flat palette, thin
charcoal axes, zero decorative boxes or drop shadows):

Every heavy atom of the ligand is mapped onto a synchronized horizontal
locus axis, automatically partitioned into chemical fragments (fused ring
systems, central scaffolds, and substituent chains) ordered from most
buried to most solvent-exposed:

* **a — Ligand fragment topology & atomic contact leverage**: Crisp flat
  skeletal 2D ligand with NPG fragment territories and leverage-scaled halos
  linked cleanly to the fragment columns below.
* **b — 3D pocket burial vs. outward radial clearance**: Mirrored area
  horizon plotting solid-angle burial (↑ %) against probe-cleared outward
  growth clearance (↓ Å), marking growable sub-pocket bays (◆) and open
  solvent exits (■).
* **c — Atomic contact leverage & geometric optimality**: Stacked flat bars
  weighted by canonical distance optimality per interaction class, with
  peak partnering residues annotated cleanly above.
* **d — Crystallographic rigidity (relative B-factor or pLDDT) & polar
  burial check**: Thermal B-factor normalized against the pocket median
  (or per-atom AF3/Boltz pLDDT when confidence data is loaded) with
  NPG Red markers for unsatisfied buried polar atoms.
* **e — Quantitative fragment summary**: Austere tabular summary beneath
  each fragment reporting leverage share (%), mean burial (%), max radial
  clearance (Å), mean relative B-factor, and structural role.

Optionally writes a minimalist zero-CDN offline HTML table
(``*_spectrum.html``).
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
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

from .diagram import INTERACTION_STYLE, _PRIORITY, _element
from .energy_attribution import NATURE_RC
from .figure_parts import colours, default_title, residue_label
from .ligand2d import find_bonds, smallest_ring
from .pocket_section import _pca_frame
from .validation import radius_of

logger = logging.getLogger("pandamap")

# Ideal canonical contact distances & window widths for geometric optimality scoring (0..1)
_IDEAL_RANGE = {
    'hydrogen_bonds':     (2.85, 0.70, 2.6),
    'water_bridges':      (3.00, 0.75, 2.0),
    'ionic':              (3.40, 1.90, 2.4),
    'metal_coordination': (2.15, 0.65, 3.0),
    'halogen_bonds':      (3.05, 0.60, 2.0),
    'pi_stacking':        (3.90, 1.50, 2.1),
    'pi_cation':          (4.10, 1.60, 2.1),
    'cation_pi':          (4.10, 1.60, 2.1),
    'donor_pi':           (3.60, 1.10, 1.6),
    'amide_pi':           (3.80, 1.10, 1.6),
    'sulfur_pi':          (4.00, 1.20, 1.6),
    'alkyl_pi':           (3.85, 1.00, 1.2),
    'carbon_pi':          (3.85, 1.00, 1.1),
    'hydrophobic':        (3.75, 0.85, 1.0),
    'covalent':           (1.65, 0.50, 3.2),
}

# Approved Nature Portfolio (NPG) flat categorical accents
_NPG_ACCENTS_LIGHT = ['#3C5488', '#00A087', '#4DBBD5', '#E64B35', '#F39B7F', '#424242']
_NPG_ACCENTS_DARK  = ['#6FA8DC', '#2EC4B6', '#4DBBD5', '#F36C5B', '#F39B7F', '#CBD5E1']

# Subtle alternating monochrome track bands (zero rainbow pastel box clutter)
_BANDS_LIGHT = ['#F7F8FA', '#FFFFFF']
_BANDS_DARK  = ['#171B22', '#12151A']

# NPG-harmonized flat interaction family colors for Track c
_NPG_ITYPE_COLOR = {
    'hydrogen_bonds':     '#00A087',   # NPG Teal
    'water_bridges':      '#4DBBD5',   # NPG Blue
    'ionic':              '#E64B35',   # NPG Red
    'salt_bridge':        '#E64B35',   # NPG Red
    'attractive_charge':  '#DC0000',   # NPG Crimson
    'repulsion':          '#DC0000',   # NPG Crimson
    'metal_coordination': '#D97706',   # amber-ochre
    'halogen_bonds':      '#0E7490',
    'pi_pi_stacking':     '#3C5488',   # NPG Navy
    'pi_stacking':        '#3C5488',   # NPG Navy
    'pi_cation':          '#C0392B',
    'cation_pi':          '#C0392B',
    'donor_pi':           '#F39B7F',   # NPG Coral
    'amide_pi':           '#7E6148',   # NPG Umber
    'sulfur_pi':          '#B45309',
    'alkyl_pi':           '#8491B4',   # NPG Periwinkle
    'carbon_pi':          '#B09C85',   # NPG Taupe
    'hydrophobic':        '#9BA3AF',   # neutral slate
    'covalent':           '#424242',
}


# ---------------------------------------------------------------------------
# Zero-Dependency Chemical Fragment Decomposition & Atom Ordering
# ---------------------------------------------------------------------------

def _decompose_fragments(lig_atoms, lig_pca):
    """
    Partition ligand heavy atoms into medicinal-chemistry fragments (fused ring
    systems + multi-atom chains) strictly from the 3D bond graph (zero RDKit).
    """
    n = len(lig_atoms)
    bonds = find_bonds(lig_atoms)
    adj = [set() for _ in range(n)]
    for i, j in bonds:
        adj[i].add(j)
        adj[j].add(i)

    rings, seen = [], set()
    for i in range(n):
        r = smallest_ring(i, [list(a) for a in adj])
        if r and 3 <= len(r) <= 7:
            key = tuple(sorted(r))
            if key not in seen:
                seen.add(key)
                rings.append(set(r))

    ring_systems = []
    for rset in rings:
        merged = [rs for rs in ring_systems if rs & rset]
        if merged:
            comb = set(rset)
            for m in merged:
                comb |= m
                ring_systems.remove(m)
            ring_systems.append(comb)
        else:
            ring_systems.append(set(rset))

    atom_rs = [-1] * n
    for rsi, rs in enumerate(ring_systems):
        for a in rs:
            atom_rs[a] = rsi

    non_ring = [i for i in range(n) if atom_rs[i] == -1]
    visited = set()
    raw_chains = []
    for start in non_ring:
        if start in visited:
            continue
        comp = []
        stack = [start]
        visited.add(start)
        while stack:
            cur = stack.pop()
            comp.append(cur)
            for nb in adj[cur]:
                if atom_rs[nb] == -1 and nb not in visited:
                    visited.add(nb)
                    stack.append(nb)
        raw_chains.append(set(comp))

    frags = [{'atoms': set(rs), 'is_ring': True} for rs in ring_systems]
    for ch in raw_chains:
        touching_rs = sorted({atom_rs[nb] for a in ch for nb in adj[a] if atom_rs[nb] >= 0})
        if len(ch) <= 2 and touching_rs:
            target_rs = max(touching_rs, key=lambda ri: len(frags[ri]['atoms']))
            frags[target_rs]['atoms'] |= ch
        else:
            frags.append({'atoms': set(ch), 'is_ring': False})

    # Acyclic small molecule -> split into two functional halves along principal axis
    if len(frags) == 1 and not frags[0]['is_ring'] and n >= 6:
        xs = lig_pca[:, 0]
        med_x = float(np.median(xs))
        left_a = {i for i in range(n) if xs[i] <= med_x}
        right_a = {i for i in range(n) if xs[i] > med_x}
        if len(left_a) >= 2 and len(right_a) >= 2:
            frags = [{'atoms': left_a, 'is_ring': False}, {'atoms': right_a, 'is_ring': False}]

    frags.sort(key=lambda f: float(np.mean([lig_pca[i, 0] for i in f['atoms']])))

    named = []
    chain_count = 0
    for idx, f in enumerate(frags):
        a_list = sorted(f['atoms'], key=lambda i: (float(lig_pca[i, 0]), float(lig_pca[i, 1])))
        els = [_element(lig_atoms[i]) for i in a_list]
        n_n, n_o, n_p, n_s = els.count('N'), els.count('O'), els.count('P'), els.count('S')
        n_het = sum(1 for e in els if e != 'C')
        if f['is_ring']:
            ring_atoms = [i for i in a_list if atom_rs[i] >= 0]
            exo_atoms = [i for i in a_list if atom_rs[i] < 0]
            ring_het = sum(1 for i in ring_atoms if _element(lig_atoms[i]) in ('N', 'O', 'S'))
            exo_els = {_element(lig_atoms[i]) for i in exo_atoms}
            n_ra = len(ring_atoms)
            if n_ra >= 9:
                label = 'Fused heterocycle' if ring_het > 0 else 'Bicyclic core'
            elif ring_het >= 1:
                label = 'Heteroaromatic ring'
            elif 'O' in exo_els and len(exo_atoms) == 1:
                label = 'Phenol ring'
            else:
                label = 'Aryl ring' if len(a_list) <= 6 else 'Substituted aryl'
        else:
            chain_count += 1
            if n_p >= 1:
                label = 'Phosphonate head'
            elif n_o >= 2 and n_n >= 1:
                label = 'Hydroxamate head' if len(a_list) <= 6 else 'Polar chain'
            elif n_o >= 2:
                label = f'Ether tail {chain_count}'
            elif n_het == 0:
                label = f'Alkyl group {chain_count}'
            else:
                label = f'Substituent {chain_count}'
        named.append({'id': idx, 'name': label, 'atoms': a_list, 'is_ring': f['is_ring']})
    return named


# ---------------------------------------------------------------------------
# Per-Atom Quantitative Biophysical Inference Engine
# ---------------------------------------------------------------------------

def _compute_atom_biophysics(mapper, lig_atoms, lig_pca, lig_radii, prot_atoms, prot_pca, prot_radii):
    n = len(lig_atoms)
    bonds = find_bonds(lig_atoms)
    adj = [[] for _ in range(n)]
    for i, j in bonds:
        adj[i].append(j)
        adj[j].append(i)

    n_dirs = 42
    golden = (1.0 + math.sqrt(5.0)) / 2.0
    idxs = np.arange(n_dirs, dtype=np.float32)
    phi = np.arccos(1.0 - 2.0 * (idxs + 0.5) / n_dirs)
    lam = 2.0 * math.pi * idxs / golden
    dirs = np.column_stack([np.sin(phi) * np.cos(lam), np.sin(phi) * np.sin(lam), np.cos(phi)]).astype(np.float32)

    lo = lig_pca.min(axis=0) - 12.0
    hi = lig_pca.max(axis=0) + 12.0
    near_mask = np.all((prot_pca >= lo) & (prot_pca <= hi), axis=1)
    p_xyz = prot_pca[near_mask].astype(np.float32)
    p_rad = prot_radii[near_mask].astype(np.float32)
    p_atoms_near = [prot_atoms[k] for k in np.where(near_mask)[0]]

    pocket_bf = []
    for k, pa in enumerate(p_atoms_near):
        if np.min(np.linalg.norm(lig_pca - p_xyz[k][None, :], axis=1)) < 6.0:
            bf = float(pa.get_bfactor())
            if bf > 0.0:
                pocket_bf.append(bf)
    med_pocket_bf = float(np.median(pocket_bf)) if pocket_bf else 20.0

    lig_bfs = np.array([float(a.get_bfactor()) for a in lig_atoms], dtype=float)
    bf_is_uniform = (float(np.std(lig_bfs)) < 0.05) if len(lig_bfs) > 1 else True
    conf = getattr(mapper, 'confidence_data', None)
    use_plddt = bool(conf and conf.get('ligand_plddt'))

    burial_pct = np.zeros(n, dtype=float)
    clearance_A = np.zeros(n, dtype=float)
    is_solvent_exit = np.zeros(n, dtype=bool)
    min_prot_dist = np.full(n, 9.9, dtype=float)

    for i in range(n):
        orig = lig_pca[i].astype(np.float32)
        if not len(p_xyz):
            continue
        rel = p_xyz - orig[None, :]
        d2 = np.sum(rel * rel, axis=1)
        min_prot_dist[i] = float(math.sqrt(max(0.0, float(d2.min()))))

        loc = d2 < 8.5 ** 2
        if np.any(loc):
            rl = rel[loc]
            rr = p_rad[loc] + 1.0
            proj = rl @ dirs.T
            perp2 = d2[loc, None] - proj * proj
            hit = (proj > 0.0) & (proj < 7.5) & (perp2 <= (rr[:, None] ** 2))
            burial_pct[i] = 100.0 * float(np.any(hit, axis=0).mean())

        if adj[i]:
            nb_v = (lig_pca[adj[i]] - orig[None, :]).mean(axis=0).astype(np.float32)
            nn = float(np.linalg.norm(nb_v))
            out_v = -nb_v / nn if nn > 1e-4 else np.zeros(3, dtype=np.float32)
            cdirs = dirs[(dirs @ out_v) >= 0.15] if nn > 1e-4 else dirs
        else:
            cdirs = dirs

        other_l = np.delete(lig_pca, i, axis=0).astype(np.float32)
        other_r = np.delete(lig_radii, i) + 0.65
        if len(other_l) and len(cdirs):
            rl_o = other_l - orig[None, :]
            pl_o = rl_o @ cdirs.T
            p2_o = np.sum(rl_o * rl_o, axis=1)[:, None] - pl_o * pl_o
            cdirs = cdirs[~np.any((pl_o > 0.2) & (p2_o < other_r[:, None] ** 2), axis=0)]

        if len(cdirs):
            proj_p = rel @ cdirs.T
            perp2_p = d2[:, None] - proj_p * proj_p
            eff_r = (p_rad + 1.10)[:, None]
            disc = eff_r * eff_r - perp2_p
            hit_p = (proj_p > 0.0) & (disc >= 0.0)
            t_mat = np.where(hit_p, np.maximum(0.0, proj_p - np.sqrt(np.maximum(disc, 0.0))), np.inf)
            best_t = t_mat.min(axis=0)
            if int(np.sum(best_t >= 9.0)) >= 3:
                is_solvent_exit[i] = True
                clearance_A[i] = 7.5
            else:
                fin = best_t[np.isfinite(best_t)]
                clearance_A[i] = float(np.clip(fin.max(), 0.0, 7.2)) if len(fin) else 7.2

    lig_id_to_i = {id(a): i for i, a in enumerate(lig_atoms)}
    lig_xyz_raw = np.array([a.coord for a in lig_atoms], dtype=float)
    multi_chain = len({
        cnt['protein_residue'].get_parent().id
        for items in mapper.interactions.values() for cnt in items
        if cnt.get('protein_residue') is not None
    }) > 1

    contacts_by_atom = [[] for _ in range(n)]
    polar_satisfied = np.zeros(n, dtype=bool)
    for itype, items in mapper.interactions.items():
        ideal_d, half_w, base_w = _IDEAL_RANGE.get(itype, (3.8, 1.2, 1.0))
        for cnt in items:
            res = cnt.get('protein_residue')
            la = cnt.get('ligand_atom')
            if res is None or la is None:
                continue
            li = lig_id_to_i.get(id(la))
            if li is None:
                li = int(np.argmin(np.linalg.norm(lig_xyz_raw - la.coord, axis=1)))
            dist = float(cnt['distance'])
            opt = float(np.clip(math.exp(-0.5 * ((dist - ideal_d) / max(0.3, half_w)) ** 2), 0.35, 1.0))
            contacts_by_atom[li].append({
                'type': itype,
                'res_label': residue_label(res, multi_chain),
                'dist': dist,
                'optimality': opt,
                'leverage': base_w * opt,
            })
            if itype in ('hydrogen_bonds', 'water_bridges', 'ionic', 'metal_coordination'):
                polar_satisfied[li] = True

    atom_leverage = np.array([sum(r['leverage'] for r in contacts_by_atom[i]) for i in range(n)], dtype=float)

    polar_penalty = np.zeros(n, dtype=bool)
    for i, a in enumerate(lig_atoms):
        if _element(a) in ('N', 'O') and not polar_satisfied[i] and burial_pct[i] >= 58.0:
            polar_penalty[i] = True

    if use_plddt:
        order_vals = np.array([float(conf['ligand_plddt'].get(a.get_name().strip(), 80.0)) for a in lig_atoms])
        order_mode = 'plddt'
    elif not bf_is_uniform:
        order_vals = lig_bfs / max(1.0, med_pocket_bf)
        order_mode = 'bfactor'
    else:
        order_vals = np.clip(4.0 / np.maximum(min_prot_dist, 1.5), 0.3, 2.2)
        order_mode = 'tightness'

    return {
        'burial_pct': burial_pct,
        'clearance_A': clearance_A,
        'is_solvent_exit': is_solvent_exit,
        'contacts_by_atom': contacts_by_atom,
        'atom_leverage': atom_leverage,
        'polar_penalty': polar_penalty,
        'order_vals': order_vals,
        'order_mode': order_mode,
        'med_pocket_bf': med_pocket_bf,
    }


def _classify_fragment_role(frag, bio, total_leverage, lig_atoms):
    idxs = frag['atoms']
    mean_burial = float(np.mean(bio['burial_pct'][idxs]))
    max_clear = float(np.max(bio['clearance_A'][idxs]))
    has_exit = bool(np.any(bio['is_solvent_exit'][idxs]))
    frag_lev = float(np.sum(bio['atom_leverage'][idxs]))
    lev_share = 100.0 * frag_lev / max(1e-6, total_leverage)
    mean_order = float(np.mean(bio['order_vals'][idxs]))
    n_polar = sum(
        1 for i in idxs for r in bio['contacts_by_atom'][i]
        if r['type'] in ('hydrogen_bonds', 'water_bridges', 'ionic', 'metal_coordination')
    )
    pen_atoms = [lig_atoms[i].get_name().strip() for i in idxs if bio['polar_penalty'][i]]

    if has_exit and mean_burial < 62.0 and lev_share < 22.0:
        role = 'Solvent-exposed handle'
    elif lev_share >= 32.0 or (n_polar >= 2 and mean_burial >= 65.0):
        role = 'Primary binding anchor'
    elif mean_burial >= 75.0 and max_clear >= 3.2:
        role = 'Buried selectivity core'
    elif mean_burial >= 70.0:
        role = 'Sterically clamped core'
    else:
        role = 'Peripheral substituent'

    return {
        'role': role,
        'lev_share': lev_share,
        'mean_burial': mean_burial,
        'max_clear': max_clear,
        'mean_order': mean_order,
        'pen_atoms': pen_atoms,
    }


# ---------------------------------------------------------------------------
# Main Public Renderer: draw_sar_spectrum (Nature 183 mm Double-Column)
# ---------------------------------------------------------------------------

def draw_sar_spectrum(
    mapper,
    output_file='sar_spectrum.png',
    figsize=(7.20, 6.20),
    dpi=300,
    title=None,
    theme=None,
    interactive=True,
):
    """
    Render PandaMap's Nature-grade (183 mm double-column, Arial/Helvetica
    5–8 pt, NPG flat palette) 5-track Atom-Resolved SAR Biophysical Spectrum.
    """
    c = colours(theme)
    paper = c['paper']
    dark = paper.lower() in ('#16181b', '#111111', '#000000', 'black')
    if dark:
        paper = '#12151A'
    ink = '#E5E7EB' if dark else '#222222'
    charcoal = '#94A3B8' if dark else '#424242'
    grid = '#242B35' if dark else '#EAEAEA'
    rule = '#2B3240' if dark else '#D9D9D9'

    lig_atoms = [a for a in mapper.ligand_atoms if _element(a) != 'H'] or list(mapper.ligand_atoms)
    prot_atoms = [a for a in mapper.protein_atoms if _element(a) != 'H']
    if not lig_atoms or not prot_atoms:
        raise ValueError("SAR Spectrum requires both ligand and protein heavy atoms.")

    lig_xyz_raw = np.array([a.coord for a in lig_atoms], dtype=float)
    prot_xyz_raw = np.array([a.coord for a in prot_atoms], dtype=float)
    lig_radii = np.array([radius_of(a) for a in lig_atoms], dtype=float)
    prot_radii = np.array([radius_of(a) for a in prot_atoms], dtype=float)

    origin, R = _pca_frame(lig_xyz_raw, prot_xyz_raw)
    to_pca = lambda pts: (np.asarray(pts, dtype=float) - origin) @ R.T
    lig_pca = to_pca(lig_xyz_raw)
    prot_pca = to_pca(prot_xyz_raw)

    frags = _decompose_fragments(lig_atoms, lig_pca)
    bio = _compute_atom_biophysics(mapper, lig_atoms, lig_pca, lig_radii, prot_atoms, prot_pca, prot_radii)
    total_lev = float(bio['atom_leverage'].sum())

    atom_order = []
    frag_spans = []
    cur_x = 0.0
    gap_between = 1.15
    for fi, f in enumerate(frags):
        x_start = cur_x - 0.45
        for ai in f['atoms']:
            atom_order.append((ai, cur_x, fi))
            cur_x += 1.0
        x_end = cur_x - 0.55
        frag_spans.append((x_start, x_end, f, _classify_fragment_role(f, bio, total_lev, lig_atoms)))
        cur_x += gap_between

    x_min_t = -0.85
    x_max_t = cur_x - gap_between - 0.15
    track_w = x_max_t - x_min_t
    x_slots = {ai: xs for ai, xs, _ in atom_order}
    atom_frag = {ai: fi for ai, _, fi in atom_order}
    bands = _BANDS_DARK if dark else _BANDS_LIGHT
    accents = _NPG_ACCENTS_DARK if dark else _NPG_ACCENTS_LIGHT

    with plt.rc_context(NATURE_RC):
        fig = plt.figure(figsize=figsize, facecolor=paper)
        gs = fig.add_gridspec(
            5, 1,
            height_ratios=[1.52, 1.25, 1.38, 1.02, 0.85],
            hspace=0.38,
            left=0.088, right=0.968, top=0.878, bottom=0.068,
        )
        ax_a = fig.add_subplot(gs[0])
        ax_b = fig.add_subplot(gs[1])
        ax_c = fig.add_subplot(gs[2])
        ax_d = fig.add_subplot(gs[3])
        ax_e = fig.add_subplot(gs[4])

        def _paint_bands(ax, y0, y1):
            for fi, (xs0, xs1, _, _) in enumerate(frag_spans):
                ax.add_patch(Rectangle((xs0, y0), xs1 - xs0, y1 - y0,
                                       fc=bands[fi % 2], ec='none', zorder=0))
                if fi > 0:
                    sep_x = 0.5 * (frag_spans[fi - 1][1] + xs0)
                    ax.axvline(sep_x, color=rule, lw=0.45, zorder=0.5)

        # ---- Track a: Fragment Topology & Atomic Leverage ----
        ax_a.set_facecolor(paper)
        lx_r, ly_r = lig_pca[:, 0], lig_pca[:, 1]
        span_xr = max(2.5, float(np.ptp(lx_r)))
        span_yr = max(2.0, float(np.ptp(ly_r)))
        box_w_in = figsize[0] * (0.968 - 0.088)
        box_h_in = figsize[1] * (0.878 - 0.068) * (1.52 / 6.02) * 0.80
        s_in = min((box_w_in * 0.68) / span_xr, (box_h_in * 0.54) / span_yr)
        dpi_x = track_w / box_w_in
        dpi_y = 2.0 / box_h_in
        mol_x = 0.5 * (x_min_t + x_max_t) + (lx_r - 0.5 * (lx_r.min() + lx_r.max())) * s_in * dpi_x
        mol_y = -0.06 + (ly_r - 0.5 * (ly_r.min() + ly_r.max())) * s_in * dpi_y

        max_lev = max(1.0, float(bio['atom_leverage'].max()))
        for ai in range(len(lig_atoms)):
            fi = atom_frag[ai]
            acol = accents[fi % len(accents)]
            lev = bio['atom_leverage'][ai]
            ax_a.scatter([mol_x[ai]], [mol_y[ai]], s=110, color=acol, alpha=0.12 if not dark else 0.20,
                         edgecolors='none', zorder=1)
            if lev > 0.15:
                sz = 28 + 135 * (lev / max_lev)
                ax_a.scatter([mol_x[ai]], [mol_y[ai]], s=sz, facecolors=acol,
                             alpha=0.22 + 0.22 * (lev / max_lev), edgecolors=acol, lw=0.65, zorder=2)
            if bio['polar_penalty'][ai]:
                ax_a.scatter([mol_x[ai]], [mol_y[ai]], s=95, facecolors='none',
                             edgecolors='#E64B35', lw=0.95, ls='--', zorder=6)

        bonds = find_bonds(lig_atoms)
        for i, j in bonds:
            ax_a.plot([mol_x[i], mol_x[j]], [mol_y[i], mol_y[j]],
                      color=ink, lw=1.20, solid_capstyle='round', zorder=4)
        for i, a in enumerate(lig_atoms):
            el = _element(a)
            if el != 'C':
                ecol = {'O': '#E64B35', 'N': '#3C5488' if not dark else '#4DBBD5',
                        'P': '#C2410C', 'S': '#B45309'}.get(el, ink)
                ax_a.scatter([mol_x[i]], [mol_y[i]], s=46, fc=paper, ec='none', alpha=0.92, zorder=5)
                ax_a.text(mol_x[i], mol_y[i], el.capitalize(), ha='center', va='center',
                          fontsize=5.8, fontweight='bold', color=ecol, zorder=6)

        for fi, (xs0, xs1, f, _) in enumerate(frag_spans):
            acol = accents[fi % len(accents)]
            fx_m = float(np.mean([mol_x[i] for i in f['atoms']]))
            fy_m = float(np.min([mol_y[i] for i in f['atoms']]))
            fx_c = 0.5 * (xs0 + xs1)
            ax_a.plot([fx_m, fx_c], [fy_m - 0.16, -0.94], color=acol, lw=0.60, ls=':', alpha=0.72, zorder=2.5)
            ax_a.scatter([fx_c], [-0.93], s=11, color=acol, marker='v', zorder=6)
            # Clean top fragment bar + quiet bold text (zero pill boxes!)
            ax_a.plot([xs0 + 0.15, xs1 - 0.15], [0.96, 0.96], color=acol, lw=1.35, solid_capstyle='butt', zorder=5)
            ax_a.text(fx_c, 0.80, f"F{fi + 1} · {f['name']}", ha='center', va='center',
                      fontsize=5.8, fontweight='bold', color=acol, zorder=7)

        ax_a.set_xlim(x_min_t, x_max_t)
        ax_a.set_ylim(-1.02, 1.06)
        ax_a.set_xticks([])
        ax_a.set_yticks([])
        for sp in ax_a.spines.values():
            sp.set_visible(False)

        # ---- Track b: 3D Burial (↑ %) vs Outward Growth Clearance (↓ Å) ----
        ax_b.set_facecolor(paper)
        _paint_bands(ax_b, -108.0, 112.0)
        bur_col = '#3C5488' if not dark else '#4DBBD5'
        clr_col = '#E64B35' if not dark else '#F39B7F'
        sol_col = '#4DBBD5'

        for fi, (xs0, xs1, f, _) in enumerate(frag_spans):
            f_xs = np.array([x_slots[i] for i in f['atoms']], dtype=float)
            f_bu = np.array([bio['burial_pct'][i] for i in f['atoms']], dtype=float)
            f_cl = np.array([-(bio['clearance_A'][i] / 7.5) * 95.0 for i in f['atoms']], dtype=float)
            if len(f_xs) >= 2:
                ax_b.fill_between(f_xs, 0.0, f_bu, color=bur_col, alpha=0.18, zorder=2)
                ax_b.plot(f_xs, f_bu, color=bur_col, lw=1.05, zorder=3)
                ax_b.fill_between(f_xs, 0.0, f_cl, color=clr_col, alpha=0.18, zorder=2)
                ax_b.plot(f_xs, f_cl, color=clr_col, lw=1.00, zorder=3)
            else:
                ax_b.bar(f_xs, f_bu, width=0.50, color=bur_col, alpha=0.30, zorder=2)
                ax_b.bar(f_xs, f_cl, width=0.50, color=clr_col, alpha=0.30, zorder=2)

        for ai, xs_i, _ in atom_order:
            ax_b.scatter([xs_i], [bio['burial_pct'][ai]], s=7, color=bur_col, edgecolors=paper, lw=0.3, zorder=4)
            c_y = -(bio['clearance_A'][ai] / 7.5) * 95.0
            if bio['is_solvent_exit'][ai]:
                ax_b.scatter([xs_i], [c_y], s=13, color=sol_col, marker='s', edgecolors=paper, lw=0.35, zorder=5)
            elif bio['clearance_A'][ai] >= 3.2:
                ax_b.scatter([xs_i], [c_y], s=13, color=clr_col, marker='D', edgecolors=paper, lw=0.35, zorder=5)
            else:
                ax_b.scatter([xs_i], [c_y], s=6, color=clr_col, alpha=0.75, zorder=4)

        ax_b.axhline(0.0, color=charcoal, lw=0.60, zorder=3.5)
        ax_b.set_xlim(x_min_t, x_max_t)
        ax_b.set_ylim(-106.0, 112.0)
        ax_b.set_yticks([-95.0, -(3.75 / 7.5) * 95.0, 0.0, 50.0, 100.0])
        ax_b.set_yticklabels(['7.5 Å', '3.8 Å', '0', '50%', '100%'], fontsize=5.4, color=charcoal)
        ax_b.set_ylabel('Gap ↓ | Burial ↑', fontsize=6.2, color=charcoal)
        ax_b.set_xticks([])
        for sp in ('top', 'right'):
            ax_b.spines[sp].set_visible(False)
        for sp in ('left', 'bottom'):
            ax_b.spines[sp].set_color(charcoal)

        # ---- Track c: Contact Leverage & Geometric Optimality ----
        ax_c.set_facecolor(paper)
        y_lev_max = max(3.6, float(bio['atom_leverage'].max()) * 1.40)
        _paint_bands(ax_c, 0.0, y_lev_max)

        used_types = set()
        peak_ann = []
        for ai, xs_i, _ in atom_order:
            recs = sorted(bio['contacts_by_atom'][ai], key=lambda r: _PRIORITY.get(r['type'], 99))
            if not recs:
                ax_c.scatter([xs_i], [y_lev_max * 0.015], s=3.5, color=rule, zorder=2)
                continue
            bot = 0.0
            for r in recs:
                used_types.add(r['type'])
                col = _NPG_ITYPE_COLOR.get(r['type'], '#424242')
                ax_c.bar(xs_i, r['leverage'], bottom=bot, width=0.58,
                         color=col, edgecolor=paper, linewidth=0.35, zorder=3)
                bot += r['leverage']
            peak_ann.append((bot, xs_i, recs[0]['res_label'], _NPG_ITYPE_COLOR.get(recs[0]['type'], charcoal)))

        peak_ann.sort(key=lambda t: -t[0])
        placed = []
        min_dx = max(1.9, track_w * 0.092)
        for y_top, xs_i, rlbl, rcol in peak_ann:
            if y_top < 0.75:
                continue
            if any(abs(xs_i - px) < min_dx and abs(y_top - py) < y_lev_max * 0.16 for px, py in placed):
                continue
            placed.append((xs_i, y_top))
            ax_c.text(xs_i, y_top + y_lev_max * 0.04, rlbl, ha='center', va='bottom',
                      fontsize=5.3, fontweight='bold', color=ink, zorder=6)
            if len(placed) >= 9:
                break

        ax_c.set_xlim(x_min_t, x_max_t)
        ax_c.set_ylim(0.0, y_lev_max)
        ax_c.set_ylabel('Leverage', fontsize=6.2, color=charcoal)
        ax_c.set_xticks([])
        ax_c.tick_params(axis='y', colors=charcoal, labelsize=5.4)
        for sp in ('top', 'right'):
            ax_c.spines[sp].set_visible(False)
        for sp in ('left', 'bottom'):
            ax_c.spines[sp].set_color(charcoal)
        ax_c.grid(axis='y', color=grid, lw=0.40)

        # ---- Track d: Crystallographic Rigidity (B-factor / pLDDT) & Buried Polar Check ----
        ax_d.set_facecolor(paper)
        ov_all = np.array([bio['order_vals'][ai] for ai, _, _ in atom_order], dtype=float)
        if bio['order_mode'] == 'plddt':
            yd0, yd1, ref_y = 30.0, 105.0, 70.0
            d_desc = 'Model confidence (pLDDT) & unsatisfied buried polar atoms'
            d_ylbl = 'pLDDT'
        elif bio['order_mode'] == 'bfactor':
            max_ov = float(ov_all.max())
            yd0, yd1, ref_y = 0.35, max(2.35, max_ov * 1.28), 1.0
            d_desc = f"Relative B-factor (vs pocket median {bio['med_pocket_bf']:.0f} Å²) & polar burial check"
            d_ylbl = 'Rel. B-factor'
        else:
            yd0, yd1, ref_y = 0.3, 2.3, 1.0
            d_desc = 'Steric contact tightness (uniform B-factors) & polar burial check'
            d_ylbl = 'Tightness'

        _paint_bands(ax_d, yd0, yd1)
        ax_d.axhline(ref_y, color=charcoal, lw=0.55, ls='--', alpha=0.65, zorder=2)
        ord_col = '#3C5488' if not dark else '#4DBBD5'
        for fi, (xs0, xs1, f, _) in enumerate(frag_spans):
            f_xs = np.array([x_slots[i] for i in f['atoms']], dtype=float)
            f_ov = np.array([bio['order_vals'][i] for i in f['atoms']], dtype=float)
            ax_d.plot(f_xs, f_ov, color=ord_col, lw=1.05, zorder=3)
            ax_d.scatter(f_xs, f_ov, s=9, color=ord_col, edgecolors=paper, lw=0.35, zorder=4)

        for ai, xs_i, _ in atom_order:
            if bio['polar_penalty'][ai]:
                yv = bio['order_vals'][ai]
                ax_d.scatter([xs_i], [yv], s=26, color='#E64B35', marker='^', edgecolors=paper, lw=0.4, zorder=6)
                ax_d.text(xs_i, yv + (yd1 - yd0) * 0.17, f"{lig_atoms[ai].get_name().strip()} (buried)",
                          ha='center', va='bottom', fontsize=5.2, fontweight='bold', color='#E64B35',
                          bbox=dict(fc=paper, ec='none', pad=0.45, alpha=0.88), zorder=7)

        ax_d.set_xlim(x_min_t, x_max_t)
        ax_d.set_ylim(yd0, yd1)
        ax_d.set_ylabel(d_ylbl, fontsize=6.2, color=charcoal)
        ax_d.set_xticks([xs for _, xs, _ in atom_order])
        ax_d.set_xticklabels(
            [lig_atoms[ai].get_name().strip() for ai, _, _ in atom_order],
            fontsize=5.1 if len(atom_order) > 22 else 5.6,
            rotation=45 if len(atom_order) > 16 else 0,
            ha='right' if len(atom_order) > 16 else 'center',
            color=charcoal,
        )
        for tlbl, (ai, _, _) in zip(ax_d.get_xticklabels(), atom_order):
            el = _element(lig_atoms[ai])
            if el == 'O':
                tlbl.set_color('#E64B35')
                tlbl.set_fontweight('bold')
            elif el == 'N':
                tlbl.set_color('#3C5488' if not dark else '#4DBBD5')
                tlbl.set_fontweight('bold')
        ax_d.tick_params(axis='y', colors=charcoal, labelsize=5.4)
        for sp in ('top', 'right'):
            ax_d.spines[sp].set_visible(False)
        for sp in ('left', 'bottom'):
            ax_d.spines[sp].set_color(charcoal)
        ax_d.grid(axis='y', color=grid, lw=0.40)

        # ---- Track e: Austere Quantitative Fragment Summary Table Strip (Zero Slop!) ----
        ax_e.set_facecolor(paper)
        ax_e.set_xlim(x_min_t, x_max_t)
        ax_e.set_ylim(0.0, 10.0)
        ax_e.set_xticks([])
        ax_e.set_yticks([])
        for sp in ax_e.spines.values():
            sp.set_visible(False)

        for fi, (xs0, xs1, f, info) in enumerate(frag_spans):
            acol = accents[fi % len(accents)]
            w_c = xs1 - xs0
            w_frac = w_c / max(1e-6, track_w)
            cx_c = 0.5 * (xs0 + xs1)
            # Clean top hairline rule + quiet subtle tinted strip (NO rounded cartoon boxes!)
            ax_e.add_patch(Rectangle((xs0, 0.8), w_c, 8.6, fc=bands[fi % 2], ec='none', zorder=1))
            ax_e.plot([xs0, xs1], [9.4, 9.4], color=acol, lw=1.4, solid_capstyle='butt', zorder=3)
            ax_e.plot([xs0, xs1], [0.8, 0.8], color=rule, lw=0.5, solid_capstyle='butt', zorder=3)

            ax_e.text(cx_c, 7.45, info['role'], ha='center', va='center',
                      fontsize=5.8 if w_frac >= 0.20 else 5.2, fontweight='bold', color=ink, zorder=4)
            if w_frac >= 0.22:
                m_line = f"Leverage {info['lev_share']:.0f}%  ·  Burial {info['mean_burial']:.0f}%  ·  Max gap {info['max_clear']:.1f} Å"
            else:
                m_line = f"Lev {info['lev_share']:.0f}% · Bur {info['mean_burial']:.0f}% · Gap {info['max_clear']:.1f} Å"
            ax_e.text(cx_c, 4.70, m_line, ha='center', va='center',
                      fontsize=5.3 if w_frac >= 0.18 else 4.9, color=charcoal, zorder=4)
            if info['pen_atoms']:
                note_txt = f"Unsatisfied buried polar: {', '.join(info['pen_atoms'])}"
                note_col = '#E64B35'
            elif bio['order_mode'] == 'bfactor':
                note_txt = f"Mean rel. B-factor: {info['mean_order']:.2f}× pocket"
                note_col = charcoal
            elif bio['order_mode'] == 'plddt':
                note_txt = f"Mean pLDDT: {info['mean_order']:.1f}"
                note_col = charcoal
            else:
                note_txt = f"{len(f['atoms'])} heavy atoms"
                note_col = charcoal
            ax_e.text(cx_c, 2.25, note_txt, ha='center', va='center',
                      fontsize=5.2 if w_frac >= 0.18 else 4.9,
                      fontweight='bold' if info['pen_atoms'] else 'normal',
                      color=note_col, zorder=4)

        # Add clean breathing gap between Track d atom ticks and Track e header
        fig.canvas.draw()
        bd, be = ax_d.get_position(), ax_e.get_position()
        ax_e.set_position([be.x0, be.y0 - 0.022, be.width, be.height * 0.94])
        fig.canvas.draw()

        # Uniform Nature 8 pt bold lowercase panel labels (a, b, c, d, e)
        for ax_p, letter, desc in (
            (ax_a, 'a', 'Ligand fragment topology & atomic binding leverage'),
            (ax_b, 'b', '3D pocket burial (↑ %) vs. outward radial clearance (↓ Å)'),
            (ax_c, 'c', 'Atomic contact leverage & geometric optimality'),
            (ax_d, 'd', d_desc),
            (ax_e, 'e', 'Fragment-level quantitative summary'),
        ):
            bb = ax_p.get_position()
            y_l = bb.y1 + 0.010
            fig.text(bb.x0, y_l, letter, fontsize=8.0, fontweight='bold', color=ink, ha='left', va='bottom')
            fig.text(bb.x0 + 0.017, y_l, desc, fontsize=6.4, fontweight='normal', color=charcoal, ha='left', va='bottom')

        # Color-matched vector marker key for Track b (zero missing Unicode glyphs)
        bb_b = ax_b.get_position()
        b_handles = [
            Line2D([0], [0], marker='D', color='none', markerfacecolor=clr_col, markeredgecolor=paper,
                   markeredgewidth=0.35, markersize=3.8, label='Growth bay (≥3.2 Å)'),
            Line2D([0], [0], marker='s', color='none', markerfacecolor=sol_col, markeredgecolor=paper,
                   markeredgewidth=0.35, markersize=3.8, label='Solvent exit'),
        ]
        fig.legend(
            handles=b_handles, loc='lower right',
            bbox_to_anchor=(bb_b.x1 + 0.004, bb_b.y1 + 0.004),
            ncol=2, frameon=False, fontsize=5.4, handletextpad=0.3, columnspacing=0.9,
            labelcolor=charcoal,
        )

        # Quiet Nature metadata masthead
        main_title = title or default_title(mapper, 'SAR biophysical spectrum')
        n_contacts = sum(len(v) for v in bio['contacts_by_atom'])
        n_pen = int(bio['polar_penalty'].sum())
        fig.text(0.088, 0.958, main_title, fontsize=7.5, fontweight='bold', color=ink, va='center')
        fig.text(
            0.088, 0.933,
            f"{len(lig_atoms)} heavy atoms  ·  {len(frags)} chemical fragments  ·  {n_contacts} contacts  ·  "
            f"{'0 buried polar flags' if n_pen == 0 else f'{n_pen} unsatisfied buried polar atom' + ('s' if n_pen != 1 else '')}",
            fontsize=5.8, color=charcoal, va='center',
        )
        fig.add_artist(Line2D([0.088, 0.968], [0.916, 0.916], transform=fig.transFigure, color=rule, lw=0.55))

        # Compact bottom interaction legend (5.3 pt Arial/Helvetica)
        handles = [
            Patch(fc=_NPG_ITYPE_COLOR.get(t, '#424242'), ec='none', label=INTERACTION_STYLE[t][0])
            for t in INTERACTION_STYLE if t in used_types
        ]
        if handles:
            fig.legend(
                handles=handles, loc='lower center', bbox_to_anchor=(0.52, 0.008),
                ncol=min(8, len(handles)), frameon=False, fontsize=5.3,
                handlelength=0.95, columnspacing=0.85, labelcolor=charcoal,
            )

        os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)
        is_html_only = os.path.splitext(output_file)[1].lower() == '.html'
        if not is_html_only:
            fig.savefig(output_file, dpi=dpi, facecolor=paper)
            logger.info(f"Nature-style SAR Biophysical Spectrum saved to {output_file}")
        plt.close(fig)

    if interactive or is_html_only:
        html_path = output_file if is_html_only else os.path.splitext(output_file)[0] + '.html'
        _write_spectrum_html(html_path, main_title, lig_atoms, atom_order, frag_spans, bio, dark)
    return output_file


# ---------------------------------------------------------------------------
# Offline Minimalist Interactive HTML Companion (*_spectrum.html)
# ---------------------------------------------------------------------------

def _write_spectrum_html(path, title, lig_atoms, atom_order, frag_spans, bio, dark):
    esc = lambda s: _html.escape(str(s), quote=True)
    paper = '#12151A' if dark else '#FFFFFF'
    card = '#171C24' if dark else '#F8FAFC'
    ink = '#E5E7EB' if dark else '#222222'
    muted = '#94A3B8' if dark else '#424242'
    bdr = '#242B35' if dark else '#E2E8F0'

    rows_html = []
    for ai, _, fi in atom_order:
        aname = lig_atoms[ai].get_name().strip()
        el = _element(lig_atoms[ai])
        f_name = frag_spans[fi][2]['name']
        role = frag_spans[fi][3]['role']
        bur = bio['burial_pct'][ai]
        clr = bio['clearance_A'][ai]
        lev = bio['atom_leverage'][ai]
        ord_v = bio['order_vals'][ai]
        partners = ', '.join(f"{r['res_label']} ({r['dist']:.2f} Å)" for r in bio['contacts_by_atom'][ai]) or '—'
        flag = 'Buried polar (no H-bond)' if bio['polar_penalty'][ai] else ('Solvent exit' if bio['is_solvent_exit'][ai] else 'OK')
        rows_html.append(
            f"<tr><td><b>{esc(aname)}</b> ({esc(el)})</td><td>F{fi+1} · {esc(f_name)}</td>"
            f"<td>{esc(role)}</td><td>{bur:.0f}%</td><td>{clr:.1f} Å</td>"
            f"<td>{lev:.2f}</td><td>{ord_v:.2f}</td><td>{esc(partners)}</td><td>{esc(flag)}</td></tr>"
        )

    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{esc(title)}</title>
<style>
  body{{margin:0;background:{paper};color:{ink};font:13px/1.5 "Helvetica Neue",Helvetica,Arial,sans-serif}}
  main{{max-width:1100px;margin:0 auto;padding:24px 18px}}
  h1{{font-size:19px;margin:0 0 4px}}
  p{{color:{muted};margin:0 0 14px;font-size:12.5px}}
  table{{width:100%;border-collapse:collapse;background:{card};border:1px solid {bdr};font-variant-numeric:tabular-nums}}
  th,td{{padding:6px 9px;border-bottom:1px solid {bdr};text-align:left;font-size:12px}}
  th{{color:{muted};font-weight:600}}
</style></head><body><main>
<h1>{esc(title)}</h1>
<p>Atom-resolved biophysical &amp; fragment inference table (ordered buried → solvent).</p>
<table>
  <thead><tr><th>Atom</th><th>Fragment</th><th>Role</th><th>3D Burial</th><th>Clearance</th><th>Leverage</th><th>Order ({esc(bio['order_mode'])})</th><th>Contacting Residues</th><th>Status</th></tr></thead>
  <tbody>{''.join(rows_html)}</tbody>
</table>
</main></body></html>"""
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(page)
    logger.info(f"Interactive SAR Spectrum table saved to {path}")
    return path
