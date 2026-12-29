"""
Difference diagram: two complexes on one layout.

Typical uses are wild type vs mutant, apo-derived vs holo, docked pose vs
crystal pose, or two frames of a simulation.  Ligand A is drawn in the
centre; every residue that contacts either ligand is placed around it and
each contact is coloured by where it occurs:

* grey  - present in both complexes (H-bonds show both distances),
* blue  - only in complex A,
* orange - only in complex B.

Residues are matched by chain and number, so a mutated residue shows both
names ("LEU/PHE 100").  If the two structures use different chain IDs (and
share none), chains are ignored.  Contacts of ligand B are drawn to the atom
of ligand A nearest in space, so the two structures should share a frame
(as docked poses and simulation frames do; superpose other pairs first).
"""
import math
import os

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from .diagram import (INTERACTION_STYLE, _BOX_W, _MERGE_ANGLE, _MERGE_DISTANCE, _PRIORITY,
                      _R_RESIDUES, _RING_TYPES,
                      _box_edge, _smallest_ring, _spread_angles)
from .figure_parts import colours, draw_ligand, ligand_drawing, residue_box, residue_fill, save

STATUS_COLOURS = {'a': '#1c7ed6', 'b': '#e8590c'}     # 'both' uses the theme's ink


def _contacts(mapper, drop_chain):
    """(chain, resnum, type) -> closest contact of that type."""
    out = {}
    for itype, items in mapper.interactions.items():
        for contact in items:
            res, atom = contact.get('protein_residue'), contact.get('ligand_atom')
            if res is None or atom is None:
                continue
            key = ('' if drop_chain else res.get_parent().id, res.id[1], itype)
            if key not in out or contact['distance'] < out[key]['distance']:
                out[key] = {'name': res.resname.strip(), 'distance': contact['distance'],
                            'ligand_atom': atom}
    return out


def _chains(mapper):
    return {c['protein_residue'].get_parent().id for items in mapper.interactions.values()
            for c in items if c.get('protein_residue') is not None}


def difference_table(mapper_a, mapper_b):
    """
    Contacts of two analysed mappers, matched by residue and type.

    Returns a list of dicts with keys ``chain``, ``resnum``, ``type``,
    ``name_a``, ``name_b``, ``status`` ('both', 'a' or 'b'), ``distance_a``,
    ``distance_b``, ``ligand_atom_a`` and ``ligand_atom_b`` (None where absent).
    """
    drop_chain = not (_chains(mapper_a) & _chains(mapper_b))
    a, b = _contacts(mapper_a, drop_chain), _contacts(mapper_b, drop_chain)
    rows = []
    for key in sorted(set(a) | set(b), key=lambda k: (k[0], k[1], _PRIORITY.get(k[2], 99))):
        ca, cb = a.get(key, {}), b.get(key, {})
        rows.append({'chain': key[0], 'resnum': key[1], 'type': key[2],
                     'name_a': ca.get('name'), 'name_b': cb.get('name'),
                     'status': 'both' if ca and cb else 'a' if ca else 'b',
                     'distance_a': ca.get('distance'), 'distance_b': cb.get('distance'),
                     'ligand_atom_a': ca.get('ligand_atom'), 'ligand_atom_b': cb.get('ligand_atom')})
    return rows


def _style(itype):
    return INTERACTION_STYLE.get(itype, (itype, '#495057', '-', '?'))


def _close(origin, p, q):
    """Would lines from ``origin`` to p and to q run on top of each other?"""
    if np.linalg.norm(p - q) < _MERGE_DISTANCE:
        return True
    u, v = p - origin, q - origin
    cos = np.dot(u, v) / ((np.linalg.norm(u) * np.linalg.norm(v)) or 1.0)
    return cos > math.cos(math.radians(_MERGE_ANGLE))


def _stem(mapper):
    return os.path.splitext(os.path.basename(str(mapper.structure_file)))[0]


def draw_difference_diagram(mapper_a, mapper_b, output_file='difference_diagram.png',
                            labels=None, figsize=(11, 11.6), dpi=300, title=None,
                            show_distances=True, theme=None):
    """
    Draw the difference diagram of two analysed mappers (see module docstring).

    Parameters
    ----------
    labels : (str, str), optional
        Names of the two complexes in the legend; default: file names.
    theme : dict, optional
        Colour scheme (see ``pandamap.colorschemes``).

    Returns the path written.
    """
    c = colours(theme)
    labels = labels or (_stem(mapper_a), _stem(mapper_b))
    status_colour = {'both': c['ink'], **STATUS_COLOURS}
    status_label = {'both': f"In both ({labels[0]} and {labels[1]})",
                    'a': f"Only in {labels[0]}", 'b': f"Only in {labels[1]}"}
    rows = difference_table(mapper_a, mapper_b)

    drawing = ligand_drawing(mapper_a.ligand_atoms)
    pts, neighbours = drawing['pts'], drawing['layout']['neighbours']

    def target(row):
        i = drawing['index_of'](row['ligand_atom_a'] or row['ligand_atom_b'])
        if row['type'] in _RING_TYPES:
            ring = _smallest_ring(i, neighbours)
            if ring:
                return pts[ring].mean(axis=0), True
        return pts[i], False

    residues = {}
    for row in rows:
        residues.setdefault((row['chain'], row['resnum']), []).append(row)
    keys = list(residues)
    preferred = []
    for key in keys:
        v = np.mean([target(r)[0] for r in residues[key]], axis=0)
        preferred.append(math.atan2(v[1], v[0]))
    radius = max(_R_RESIDUES, len(keys) * (_BOX_W + 0.45) / (2 * math.pi))
    limit = radius + 1.7
    font = (_R_RESIDUES + 1.7) / limit
    order, angles = _spread_angles(preferred, math.radians(18))
    centre = {keys[i]: np.array([math.cos(t), math.sin(t)]) * radius
              for i, t in zip(order, angles)}

    fig, ax = plt.subplots(figsize=figsize, facecolor=c['paper'])
    ax.set_facecolor(c['paper'])
    ax.set_aspect('equal')
    ax.axis('off')
    draw_ligand(ax, drawing, c, font)

    multi_chain = len({k[0] for k in keys}) > 1
    counts = {'both': 0, 'a': 0, 'b': 0}
    used_types, used_classes = [], []
    for key in keys:
        group = residues[key]
        names = [n for n in dict.fromkeys(r[f] for r in group for f in ('name_a', 'name_b')) if n]
        text = '/'.join(names) + f" {key[1]}" + (f" {key[0]}" if multi_chain else "")
        cls, fill = residue_fill(c, names[0])
        if (cls, fill) not in used_classes:
            used_classes.append((cls, fill))
        statuses = {r['status'] for r in group}
        one_side = len(statuses) == 1 and 'both' not in statuses
        xy = centre[key]
        residue_box(ax, xy, text, fill,
                    status_colour[statuses.pop()] if one_side else c['edge'], c,
                    size=(10.8 if multi_chain or len(names) > 1 else 12.5) * font,
                    lw=(2.6 if one_side else 1.3) * font)

        # contacts of one status whose lines would run on top of each other
        # (targets close together, or seen under a small angle) share a line
        lines = []                                   # [status, end, ring, rows]
        for row in sorted(group, key=lambda r: _PRIORITY.get(r['type'], 99)):
            counts[row['status']] += 1
            if row['type'] not in used_types:
                used_types.append(row['type'])
            end, ring = target(row)
            home = next((ln for ln in lines if ln[0] == row['status'] and _close(xy, ln[1], end)), None)
            if home:
                home[3].append(row)
            else:
                lines.append([row['status'], end, ring, [row]])
        shortest = min(np.linalg.norm(ln[1] - xy) for ln in lines) - _BOX_W / 2
        step = min(0.62, max(0.0, shortest - 1.2) / len(group))
        slot = 0
        for n, (status, end, ring, members) in enumerate(lines):
            colour = status_colour[status]
            start = _box_edge(xy, end)
            direction = end - start
            length = np.linalg.norm(direction)
            if length < 1e-6:
                continue
            direction /= length
            # several lines from one residue leave the box side by side
            start = start + np.array([-direction[1], direction[0]]) * 0.22 * (n - (len(lines) - 1) / 2)
            end = end - direction * (0.0 if ring else 0.30)
            ax.plot(*zip(start, end), color=colour, ls=_style(members[0]['type'])[2], alpha=0.9,
                    zorder=2, lw=(2.4 if status != 'both' else 1.8) * font)
            if ring:
                ax.plot(*end, 'o', ms=5 * font, color=colour, zorder=4)
            for row in members:
                p = start + direction * (0.55 + step * slot)
                slot += 1
                ax.text(*p, _style(row['type'])[3], ha='center', va='center', fontsize=9.5 * font,
                        fontweight=c['weight'], color=colour, zorder=8,
                        bbox=dict(boxstyle='circle,pad=0.28', fc=c['paper'], ec=colour, lw=1.5 * font))
            hbond = next((r for r in members if r['type'] == 'hydrogen_bonds'), None)
            if show_distances and hbond and length > 2.2:
                d = dict.fromkeys(f"{x:.1f}" for x in (hbond['distance_a'], hbond['distance_b'])
                                  if x is not None)
                p = start + direction * max(0.55 + step * slot + 0.35, length * 0.6)
                ax.text(*p, '→'.join(d) + ' Å', ha='center', va='center', fontsize=8.5 * font,
                        color=colour, zorder=8,
                        bbox=dict(boxstyle='round,pad=0.15', fc=c['paper'], ec='none', alpha=0.9))

    if not rows:
        ax.text(0, -4.6, 'No interactions in either complex', ha='center',
                fontsize=12, color=c['muted'])
    ax.set_xlim(-limit, limit)
    ax.set_ylim(-limit, limit)

    handles = [Line2D([0], [0], color=status_colour[s], lw=2.4, label=status_label[s])
               for s in ('both', 'a', 'b') if counts[s]]
    handles += [Line2D([0], [0], color=c['muted'], ls=INTERACTION_STYLE[t][2], lw=1.8,
                       label=f"{INTERACTION_STYLE[t][3]}  {INTERACTION_STYLE[t][0]}")
                for t in INTERACTION_STYLE if t in used_types]
    handles += [Line2D([0], [0], marker='s', ls='', ms=13, mfc=fill, mec=c['edge'], label=cls)
                for cls, fill in used_classes]
    note = (f"Contacts in both: {counts['both']} · only in {labels[0]}: {counts['a']} · "
            f"only in {labels[1]}: {counts['b']}.  Ligand drawn from {labels[0]}.")
    return save(fig, ax, output_file, dpi,
                title or f"Interaction difference: {labels[0]} vs {labels[1]}",
                handles, c, note=note, ncol=3)
