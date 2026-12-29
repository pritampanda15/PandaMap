"""
Dynamic 2D Interaction Occupancy Map for MD trajectories and docking ensembles.

Summarizes an entire trajectory (thousands of frames) in a single publication-grade
2D diagram (open-source Maestro SID style):

* The ligand is drawn as a clean 2D skeletal formula in the centre.
* Every persistent contacting residue sits beside the ligand atom or aromatic
  ring it contacts most often, showing both the residue identity and its total
  trajectory occupancy (%).
* Interaction lines scale in thickness and opacity with contact persistence
  across all frames, carrying rounded pill badges with interaction type and
  exact occupancy percentage (e.g. ``π 80%``, ``Aπ 88%``, ``W 20%``).
* Supports all PandaMap colour schemes (``--color-scheme``) and vector outputs
  (``.png``, ``.svg``, ``.pdf``).
"""
import csv
import logging
import math
import os
from collections import defaultdict

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyBboxPatch

from .colorschemes import load_color_scheme
from .diagram import (
    ATOM_COLOURS,
    INTERACTION_STYLE,
    _OTHER_RESIDUE,
    _PRIORITY,
    _RESIDUE_CLASS,
    _RING_TYPES,
    _spread_angles,
)
from .ligand2d import element_of, layout_ligand, smallest_ring
from .ligand_charges import atom_display_label
from .structure_io import MultiFormatParser

logger = logging.getLogger("pandamap")

_BOX_W, _BOX_H = 2.48, 1.08          # two-line residue box (name + total %)
_R_LIGAND = 3.4                      # half-extent of the ligand drawing
_R_RESIDUES = 9.0                    # minimum radius of the residue ring
_MERGE_DISTANCE = 2.3                # targets closer than this share one line
_MERGE_ANGLE = 14                    # ... or lines closer than this many degrees


def _box_edge(centre, target, pad=0.08):
    """Point where the segment centre->target leaves the two-line residue box."""
    d = np.asarray(target, dtype=float) - centre
    norm = np.linalg.norm(d)
    if norm == 0:
        return np.array(centre, dtype=float)
    d /= norm
    tx = (_BOX_W / 2 + pad) / abs(d[0]) if abs(d[0]) > 1e-9 else float('inf')
    ty = (_BOX_H / 2 + pad) / abs(d[1]) if abs(d[1]) > 1e-9 else float('inf')
    return centre + d * min(tx, ty)


def _load_ligand_heavy_atoms(ligand_pdb):
    """Parse ``ligand_reference.pdb`` (or any PDB containing the ligand) into heavy atoms."""
    structure = MultiFormatParser().parse_structure(ligand_pdb)
    models = list(structure.get_models())
    if not models:
        raise ValueError(f"No atoms found in ligand reference file: {ligand_pdb}")
    all_atoms = list(models[0].get_atoms())
    # Prefer HETATM atoms if mixed with protein
    het_atoms = [a for a in all_atoms if a.get_parent().id[0] != ' ']
    atoms = het_atoms or all_atoms
    heavy = [a for a in atoms if element_of(a) != 'H'] or atoms
    return heavy


def _load_contact_occupancy(contact_occupancy_csv):
    """Read rows from ``contact_occupancy.csv``."""
    rows = []
    with open(contact_occupancy_csv, encoding='utf-8') as fh:
        for row in csv.DictReader(fh):
            rows.append({
                'chain': (row.get('chain') or '').strip(),
                'residue': (row.get('residue') or '').strip(),
                'resnum': int(row['resnum']),
                'label': (row.get('label') or '').strip(),
                'interaction_type': (row.get('interaction_type') or '').strip(),
                'ligand_atom': (row.get('ligand_atom') or '').strip(),
                'ligand_element': (row.get('ligand_element') or '').strip().upper(),
                'protein_atom': (row.get('protein_atom') or '').strip(),
                'n_frames': int(row.get('n_frames', 0)),
                'occupancy_pct': float(row.get('occupancy_pct', 0.0)),
                'residue_occupancy_pct': float(row.get('residue_occupancy_pct', 0.0)),
                'mean_dist_A': float(row.get('mean_dist_A', 0.0)),
            })
    return rows


def draw_occupancy_map(
    contact_occupancy_csv,
    ligand_pdb,
    output_file='trajectory_occupancy_map.png',
    min_occupancy=10.0,
    max_residues=24,
    figsize=(11.5, 12.2),
    dpi=300,
    title=None,
    ligand_name=None,
    n_frames=None,
    time_span_ns=None,
    color_scheme=None,
    ax=None,
):
    """
    Render a Dynamic 2D Interaction Occupancy Map summarizing an entire MD
    trajectory or docking ensemble.

    Parameters
    ----------
    contact_occupancy_csv : str
        Path to ``contact_occupancy.csv`` produced by the Rust engine.
    ligand_pdb : str
        Path to ``ligand_reference.pdb`` (or a complex PDB containing the ligand).
    output_file : str
        Output image path (``.png``, ``.svg``, or ``.pdf``).
    min_occupancy : float
        Minimum contact persistence (%) to draw (default: 10.0).  If no contact
        meets the cutoff, falls back to the top 10 contacts automatically.
    max_residues : int
        Maximum number of residues to display (highest overall occupancy first).
    color_scheme : str or dict, optional
        Built-in PandaMap colour scheme or custom theme JSON/dict.
    ax : matplotlib.axes.Axes, optional
        Embed into an existing axes instead of creating/saving a figure.

    Returns
    -------
    str or dict
        Path written (or metadata dict when ``ax`` is supplied).
    """
    heavy = _load_ligand_heavy_atoms(ligand_pdb)
    layout = layout_ligand(heavy)
    pts = np.array(layout['coords'], dtype=float)
    extent = np.abs(pts).max()
    unit = _R_LIGAND / extent if extent > 0 else 1.0
    unit = min(unit, 1.15)
    pts *= unit

    bonds, neighbours = layout['bonds'], layout['neighbours']
    name_to_idx = {}
    for i, atom in enumerate(heavy):
        nm = atom.get_name().strip().upper()
        name_to_idx.setdefault(nm, i)

    raw_rows = _load_contact_occupancy(contact_occupancy_csv)
    filtered = [r for r in raw_rows if r['occupancy_pct'] >= float(min_occupancy)]
    used_fallback = False
    if not filtered and raw_rows:
        fallback_ranked = sorted(
            raw_rows,
            key=lambda r: (
                -r['occupancy_pct'],
                _PRIORITY.get(r['interaction_type'], 99),
                -r['residue_occupancy_pct'],
                r['resnum'],
            ),
        )
        filtered = fallback_ranked[:10]
        used_fallback = True

    # Rank residues by overall residue_occupancy_pct, breaking ties by interaction specificity
    res_total_occ = {}
    res_best_prio = {}
    for r in filtered:
        rkey = (r['residue'], r['resnum'], r['chain'])
        res_total_occ[rkey] = max(res_total_occ.get(rkey, 0.0), r['residue_occupancy_pct'])
        prio = _PRIORITY.get(r['interaction_type'], 99)
        res_best_prio[rkey] = min(res_best_prio.get(rkey, 99), prio)

    ranked_res = sorted(
        res_total_occ,
        key=lambda k: (-res_total_occ[k], res_best_prio[k], k[2], k[1], k[0]),
    )
    if len(ranked_res) > max_residues:
        keep_set = set(ranked_res[:max_residues])
        filtered = [r for r in filtered if (r['residue'], r['resnum'], r['chain']) in keep_set]
        ranked_res = ranked_res[:max_residues]

    partners = {}  # non-ligand bridging atoms (e.g. metal ions)

    def target_point(row):
        itype = row['interaction_type']
        aname = row['ligand_atom'].strip().upper()
        idx = name_to_idx.get(aname)
        if idx is None:
            # Bridging metal ion or unmapped partner atom: draw outside ligand
            sym = (row['ligand_element'] or aname[:2] or 'M').capitalize()
            key = ('partner', aname)
            if key not in partners:
                angle = len(partners) * 1.1 + 0.6
                xy = np.array([math.cos(angle), math.sin(angle)]) * (_R_LIGAND + 1.2)
                partners[key] = (sym, xy)
            return key, partners[key][1]
        if itype in _RING_TYPES:
            ring = smallest_ring(idx, neighbours)
            if ring:
                return ('ring', tuple(sorted(ring))), pts[ring].mean(axis=0)
        return ('atom', idx), pts[idx]

    contacts = defaultdict(lambda: defaultdict(list))  # rkey -> tkey -> [row]
    targets = {}
    for row in filtered:
        rkey = (row['residue'], row['resnum'], row['chain'])
        tkey, xy = target_point(row)
        targets[tkey] = xy
        contacts[rkey][tkey].append(row)

    residues = [k for k in ranked_res if k in contacts]
    preferred = []
    for rkey in residues:
        # Weight preferred radial angle by occupancy so dominant contacts stay straight
        ws = [max(r['occupancy_pct'] for r in rows) for rows in contacts[rkey].values()]
        vecs = [targets[t] for t in contacts[rkey]]
        v = np.average(vecs, axis=0, weights=ws)
        preferred.append(math.atan2(v[1], v[0]))

    # Place residues around the ligand without overlapping
    n = len(residues)
    radius = max(_R_RESIDUES, n * (_BOX_W + 0.55) / (2 * math.pi))
    limit = radius + 2.0
    font = (_R_RESIDUES + 2.0) / limit

    theme = load_color_scheme(color_scheme) if not isinstance(color_scheme, dict) else dict(color_scheme)
    theme = dict(theme or {})
    font *= theme.get('scale', 1.0)
    fs = lambda size: max(theme.get('min_font', 0), size * font)
    weight = theme.get('weight', 'bold')
    ink = theme.get('ink', '#212529')
    atom_colours = {**ATOM_COLOURS, **theme.get('atom_colours', {})}
    paper = theme.get('paper', 'white')
    fills = theme.get('residue_fills', {})

    def colour_of(itype):
        default = INTERACTION_STYLE.get(itype, (itype, '#495057', '-', '?'))[1]
        return (theme.get('colours') or {}).get(itype, default)

    order, angles = _spread_angles(preferred, math.radians(20))
    centre = {residues[i]: np.array([math.cos(a), math.sin(a)]) * radius
              for i, a in zip(order, angles)}

    # Merge nearly-collinear targets from the same residue onto one clean line
    def _overlapping(c, a, b):
        if np.linalg.norm(targets[a] - targets[b]) < _MERGE_DISTANCE:
            return True
        u, v = targets[a] - c, targets[b] - c
        cos = np.dot(u, v) / ((np.linalg.norm(u) * np.linalg.norm(v)) or 1.0)
        return cos > math.cos(math.radians(_MERGE_ANGLE))

    for rkey, by_target in contacts.items():
        ranked_t = sorted(
            by_target,
            key=lambda t: (-max(r['occupancy_pct'] for r in by_target[t]),
                           min(_PRIORITY.get(r['interaction_type'], 99) for r in by_target[t])),
        )
        merged = {}
        for tkey in ranked_t:
            home = next(
                (m for m in merged
                 if m[0] != 'partner' and tkey[0] != 'partner'
                 and _overlapping(centre[rkey], m, tkey)),
                None,
            )
            merged.setdefault(home or tkey, []).extend(by_target[tkey])
        contacts[rkey] = merged

    own_figure = ax is None
    if own_figure:
        fig, ax = plt.subplots(figsize=figsize, facecolor=paper)
        ax.set_facecolor(paper)
    ax.set_aspect('equal')
    ax.axis('off')

    # ---- ligand skeletal formula -------------------------------------------
    ring_centres = [pts[ring].mean(axis=0) for ring in layout['rings']]
    for i, j in bonds:
        ax.plot([pts[i][0], pts[j][0]], [pts[i][1], pts[j][1]], color=ink,
                lw=2.6 * font, solid_capstyle='round', zorder=3)
        if (i, j) in layout['double'] or (j, i) in layout['double']:
            d = pts[j] - pts[i]
            normal = np.array([-d[1], d[0]]) / (np.linalg.norm(d) or 1.0)
            mid = (pts[i] + pts[j]) / 2
            inside = [c for ring, c in zip(layout['rings'], ring_centres)
                      if i in ring and j in ring]
            towards = (inside[0] if inside else pts.mean(axis=0)) - mid
            if np.dot(normal, towards) < 0:
                normal = -normal
            p = pts[i] + d * 0.14 + normal * 0.17 * unit
            q = pts[j] - d * 0.14 + normal * 0.17 * unit
            ax.plot([p[0], q[0]], [p[1], q[1]], color=ink, lw=1.9 * font,
                    solid_capstyle='round', zorder=3)
    for ring in layout['aromatic']:
        c_xy = pts[ring].mean(axis=0)
        r_ring = np.linalg.norm(pts[ring] - c_xy, axis=1).mean()
        ax.add_patch(Circle(c_xy, r_ring * 0.58, fill=False, ec=ink,
                            lw=1.5 * font, zorder=3))
    for i, atom in enumerate(heavy):
        el = element_of(atom)
        lbl, is_chg = atom_display_label(atom, fmt='mpl')
        if el != 'C' or is_chg or not neighbours[i]:
            ax.text(pts[i][0], pts[i][1], lbl, ha='center', va='center',
                    fontsize=fs(11.0 if is_chg else 13), fontweight='bold', zorder=5,
                    color=atom_colours.get(el, ink),
                    bbox=dict(boxstyle='round,pad=0.14' if is_chg else 'circle,pad=0.12',
                              fc=paper, ec='none'))

    for symbol, xy in partners.values():
        ax.text(xy[0], xy[1], symbol, ha='center', va='center', fontsize=fs(11),
                fontweight='bold', color='#7a5c00', zorder=9,
                bbox=dict(boxstyle='circle,pad=0.25', fc='#fff3bf', ec='#b8860b',
                          lw=1.5 * font))

    # ---- residues and persistence-scaled interaction lines ------------------
    multi_chain = len({k[2] for k in residues if k[2]}) > 1
    used_types, used_classes = set(), []
    box_edge = theme.get('box_edge', '#495057')
    high_occ_edge = theme.get('solvent_edge', '#009E73')

    for rkey in residues:
        resname, resnum, chain = rkey
        c = centre[rkey]
        total_occ = res_total_occ.get(rkey, 0.0)
        label, fill = _RESIDUE_CLASS.get(resname, _OTHER_RESIDUE)
        fill = fills.get(label, fill)
        if (label, fill) not in used_classes:
            used_classes.append((label, fill))

        is_persistent = total_occ >= 70.0
        edge_lw = (2.6 if is_persistent else 1.4) * font
        edge_col = high_occ_edge if is_persistent else box_edge

        ax.add_patch(FancyBboxPatch(
            (c[0] - _BOX_W / 2, c[1] - _BOX_H / 2), _BOX_W, _BOX_H,
            boxstyle='round,pad=0.02,rounding_size=0.25', zorder=6,
            fc=theme.get('box_fill', fill), ec=edge_col, lw=edge_lw, ls='-'))

        res_txt = f"{resname} {resnum}" + (f" {chain}" if (multi_chain and chain) else "")
        ax.text(c[0], c[1] + _BOX_H * 0.16, res_txt, ha='center', va='center',
                fontsize=fs(10.8 if multi_chain else 11.8),
                fontweight=weight, color=ink, zorder=7)
        occ_txt = f"{total_occ:.0f}%" if total_occ >= 10.0 else f"{total_occ:.1f}%"
        ax.text(c[0], c[1] - _BOX_H * 0.24, occ_txt, ha='center', va='center',
                fontsize=fs(9.3), fontweight='bold' if is_persistent else 'normal',
                color=high_occ_edge if is_persistent else box_edge, zorder=7)

        groups = sorted(
            contacts[rkey].items(),
            key=lambda kv: (-max(r['occupancy_pct'] for r in kv[1]),
                            min(_PRIORITY.get(r['interaction_type'], 99) for r in kv[1])),
        )

        # Keep top 3 interaction types per residue-target line so badges stay legible
        group_entries = []
        total_badges = 0
        for tkey, members in groups:
            by_type = {}
            for m in members:
                it = m['interaction_type']
                if it not in by_type or m['occupancy_pct'] > by_type[it]['occupancy_pct']:
                    by_type[it] = m
            ordered = sorted(
                by_type.values(),
                key=lambda r: (-r['occupancy_pct'], _PRIORITY.get(r['interaction_type'], 99)),
            )[:3]
            group_entries.append((tkey, ordered))
            total_badges += len(ordered)

        slot = 0
        for g, (tkey, ordered) in enumerate(group_entries):
            dom = ordered[0]
            dom_type = dom['interaction_type']
            dom_occ = dom['occupancy_pct']
            used_types.update(r['interaction_type'] for r in ordered)

            linestyle = INTERACTION_STYLE.get(dom_type, (dom_type, '#495057', '-', '?'))[2]
            colour = colour_of(dom_type)
            lw = (1.1 + 2.7 * min(1.0, dom_occ / 100.0)) * font
            alpha = 0.42 + 0.58 * min(1.0, dom_occ / 100.0)

            end = np.asarray(targets[tkey], dtype=float)
            start = _box_edge(c, end)
            direction = end - start
            length = np.linalg.norm(direction)
            if length < 1e-6:
                continue
            direction /= length
            start = start + np.array([-direction[1], direction[0]]) * 0.24 * (
                g - (len(group_entries) - 1) / 2
            )
            end = end - direction * {'atom': 0.30, 'partner': 0.42}.get(tkey[0], 0.0)
            seg_len = float(np.linalg.norm(end - start))
            ax.plot([start[0], end[0]], [start[1], end[1]], color=colour,
                    ls=linestyle, lw=lw, alpha=alpha, solid_capstyle='round', zorder=2)
            if tkey[0] == 'ring':
                ax.plot(end[0], end[1], 'o', ms=(4.2 + 2.2 * dom_occ / 100.0) * font,
                        color=colour, alpha=alpha, zorder=4)

            # Orientation-aware pill spacing so axis-aligned pills never overlap
            # on horizontal or shallow-angle rays (pills are wider than tall).
            adx, ady = abs(float(direction[0])), abs(float(direction[1]))
            pill_w, pill_h = 1.62 * font, 0.74 * font
            sep_x = pill_w / adx if adx > 1e-4 else float('inf')
            sep_y = pill_h / ady if ady > 1e-4 else float('inf')
            ideal_step = min(sep_x, sep_y)
            first_g = min(1.25, max(0.72, 0.55 * ideal_step + 0.22))
            avail = max(0.5, seg_len - first_g - 0.75)
            n_here = max(1, total_badges - 1)
            step_g = min(max(ideal_step, 1.02), avail / n_here) if total_badges > 1 else 0.0

            for rec in ordered:
                it = rec['interaction_type']
                occ = rec['occupancy_pct']
                badge = INTERACTION_STYLE.get(it, (it, '#495057', '-', '?'))[3]
                bcolour = colour_of(it)
                p = start + direction * (first_g + step_g * slot)
                slot += 1
                pct_str = f"{occ:.0f}%" if occ >= 10.0 else f"{occ:.1f}%"
                pill_text = f"{badge} {pct_str}"
                ax.text(
                    p[0], p[1], pill_text, ha='center', va='center',
                    fontsize=fs(8.4), fontweight='bold', color=bcolour, zorder=8,
                    bbox=dict(boxstyle='round,pad=0.22,rounding_size=0.45',
                              fc=paper, ec=bcolour, lw=1.35 * font, alpha=0.96),
                )

    if not residues:
        ax.text(0, -_R_LIGAND - 1.2, 'No persistent contacts detected', ha='center',
                fontsize=fs(12), color='#868e96')

    if not own_figure:
        ax.set_xlim(-limit, limit)
        ax.set_ylim(-limit, limit)
        return {'used_types': used_types, 'residue_classes': used_classes,
                'n_residues': len(residues), 'limit': limit}

    # ---- legend: interaction types, residue classes, persistence key --------
    handles = [
        Line2D([0], [0], color=colour_of(t), ls=INTERACTION_STYLE[t][2],
               lw=2.4, label=INTERACTION_STYLE[t][0])
        for t in INTERACTION_STYLE if t in used_types
    ]
    for label, fill in used_classes:
        handles.append(Line2D([0], [0], marker='s', ls='', ms=12, mfc=fill,
                              mec=box_edge, label=label))
    handles.append(Line2D([0], [0], marker='s', ls='', ms=12, mfc=paper,
                          mec=high_occ_edge, mew=2.6, label='Persistent residue (≥70%)'))
    handles.append(Line2D([0], [0], color=ink, lw=1.3, alpha=0.55, label='25% occupancy'))
    handles.append(Line2D([0], [0], color=ink, lw=3.6, alpha=1.0, label='100% occupancy'))

    ax.set_xlim(-limit, limit)
    ax.set_ylim(-limit, limit)

    if not title:
        lig_lbl = ligand_name or (heavy[0].get_parent().resname.strip() if heavy else '')
        title = "Dynamic 2D Interaction Map" + (f": {lig_lbl}" if lig_lbl else "")
    ax.set_title(title, fontsize=16.5, fontweight='bold', pad=22, color=theme.get('ink', 'black'))

    # Subtitle with trajectory context & occupancy filter
    sub_parts = []
    if n_frames is not None:
        sub_parts.append(f"{int(n_frames):,} frames")
    if time_span_ns is not None and time_span_ns > 0:
        sub_parts.append(f"{time_span_ns:.1f} ns")
    if used_fallback:
        sub_parts.append(f"top {len(filtered)} contacts (all < {min_occupancy:.0f}%)")
    else:
        sub_parts.append(f"contacts ≥ {min_occupancy:.0f}% occupancy")
    sub_parts.append("line thickness & pill = persistence")
    ax.text(0.5, 1.008, "  ·  ".join(sub_parts), transform=ax.transAxes,
            ha='center', va='bottom', fontsize=10.5, color=box_edge)

    rows_n = math.ceil(len(handles) / 4) if handles else 0
    if handles:
        fig.legend(
            handles=handles, loc='lower center', ncol=4, frameon=False,
            fontsize=10.5, bbox_to_anchor=(0.5, 0.008), handlelength=2.4,
            columnspacing=1.5, labelcolor=theme.get('ink', 'black'),
        )
    fig.subplots_adjust(left=0.01, right=0.99, top=0.92, bottom=0.04 + 0.025 * rows_n)
    fig.savefig(output_file, dpi=dpi, facecolor=paper)
    plt.close(fig)

    logger.info("Dynamic 2D occupancy map saved to: %s", output_file)
    return output_file
