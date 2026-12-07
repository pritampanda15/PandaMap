"""
Hydration network map: the waters around the ligand drawn as a hydrogen-bond
graph between the ligand, the waters and the protein.

* The ligand sits in the centre as a skeletal formula.
* Waters hydrogen-bonded to the ligand form the first shell; waters that link
  a first-shell water to the protein form the second shell.  Each water is
  placed on the side of the ligand it binds and shaded by how buried it is
  (or by its B-factor, e.g. a 3D-RISM / Placevent density).
* Bold lines are the water bridges PandaMap reports (distance and angle
  rules); thin dashed lines are the other links within hydrogen-bond distance.
"""
import math
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
from Bio.PDB import NeighborSearch

from .diagram import _BOX_W, _R_RESIDUES, _box_edge, _element, _spread_angles
from .figure_parts import (colours, default_title, draw_ligand, ligand_drawing,
                           residue_box, residue_fill, residue_label, save, type_colour)

_BURIAL_RADIUS = 6.0      # protein heavy atoms within this many A of a water


def _polar(atom):
    return _element(atom) in ('N', 'O')


def _circular_mean(angles):
    return math.atan2(np.mean(np.sin(angles)), np.mean(np.cos(angles)))


def hydration_network(mapper):
    """
    The waters around the ligand and their hydrogen-bond links.

    Returns a dict with ``shell1`` and ``shell2`` (lists of water oxygens),
    ``edges`` (list of (atom_a, atom_b, distance, kind) with kind one of
    'ligand', 'water', 'protein') and ``bridge_pairs`` (set of frozensets of
    atom ids on the water bridges in ``mapper.interactions``).
    """
    from .core import WATER_BRIDGE_MAX, WATER_BRIDGE_MIN
    waters = list(getattr(mapper, 'water_atoms', []) or [])
    out = {'shell1': [], 'shell2': [], 'edges': [], 'bridge_pairs': set()}
    if not waters:
        return out

    def hbond(a, b):
        return WATER_BRIDGE_MIN <= a - b <= WATER_BRIDGE_MAX

    water_ns = NeighborSearch(waters)
    protein_polar = [a for a in mapper.protein_atoms if _polar(a)]
    protein_ns = NeighborSearch(protein_polar) if protein_polar else None

    def protein_partners(water):
        if protein_ns is None:
            return []
        return [p for p in protein_ns.search(water.coord, WATER_BRIDGE_MAX) if hbond(p, water)]

    shell1 = {}
    for lig in (a for a in mapper.ligand_atoms if _polar(a)):
        for w in water_ns.search(lig.coord, WATER_BRIDGE_MAX):
            if hbond(lig, w):
                shell1[id(w)] = w
                out['edges'].append((lig, w, lig - w, 'ligand'))

    # second shell: waters that join a first-shell water to the protein,
    # plus every water on a bridge PandaMap reports
    shell2 = {}
    for w in shell1.values():
        for w2 in water_ns.search(w.coord, WATER_BRIDGE_MAX):
            if id(w2) not in shell1 and hbond(w, w2) and protein_partners(w2):
                shell2[id(w2)] = w2
    water_ids = {id(w): w for w in waters}
    for bridge in mapper.interactions.get('water_bridges', []):
        path_waters = []
        for wres in bridge.get('water_residues') or [bridge.get('water_residue')]:
            oxygen = next((a for a in wres if id(a) in water_ids), None) if wres else None
            if oxygen is not None:
                path_waters.append(oxygen)
                if id(oxygen) not in shell1:
                    shell2[id(oxygen)] = oxygen
        path = [bridge['ligand_atom'], *path_waters, bridge['protein_atom']]
        out['bridge_pairs'].update(frozenset((id(a), id(b))) for a, b in zip(path, path[1:]))

    nodes = list(shell1.values()) + list(shell2.values())
    for i, a in enumerate(nodes):
        for b in nodes[i + 1:]:
            if hbond(a, b):
                out['edges'].append((a, b, a - b, 'water'))
        for p in protein_partners(a):
            out['edges'].append((a, p, a - p, 'protein'))
    out['shell1'], out['shell2'] = list(shell1.values()), list(shell2.values())
    return out


def draw_hydration_map(mapper, output_file='hydration_map.png', figsize=(11, 11.6),
                       dpi=300, title=None, shade_by='burial', show_distances=True,
                       theme=None):
    """
    Draw the hydration network map (see module docstring).

    Parameters
    ----------
    mapper : HybridProtLigMapper
        A mapper on which ``detect_interactions()`` has been run.
    shade_by : {'burial', 'bfactor'}
        Water colour: number of protein heavy atoms within 6 A, or the
        water's B-factor column (crystallographic B, or a 3D-RISM density).
    theme : dict, optional
        Colour scheme (see ``pandamap.colorschemes``).

    Returns the path written.
    """
    if shade_by not in ('burial', 'bfactor'):
        raise ValueError("shade_by must be 'burial' or 'bfactor'")
    c = colours(theme)
    net = hydration_network(mapper)
    drawing = ligand_drawing(mapper.ligand_atoms)
    pts = drawing['pts']
    angle_of = lambda xy: math.atan2(xy[1], xy[0])

    # ---- layout: shells that follow the ligand's outline ---------------------
    # Each shell is the ligand outline pushed outwards by a fixed margin: at
    # angle t its radius is the ligand's extent in that direction plus the margin.
    def outline(t, margin):
        return float((pts @ np.array([math.cos(t), math.sin(t)])).max()) + margin

    shell2 = net['shell2']
    m1, m2 = 1.9, 4.2
    anchors = defaultdict(list)               # water id -> ligand points it binds
    neighbours = defaultdict(list)            # atom id -> linked atoms
    for a, b, _, kind in net['edges']:
        neighbours[id(a)].append(b)
        neighbours[id(b)].append(a)
        if kind == 'ligand':
            anchors[id(b)].append(pts[drawing['index_of'](a)])

    pos = {}

    def place(nodes, preferred, margin, gap):
        mean_r = np.mean([outline(t, margin) for t in np.linspace(0, 2 * math.pi, 24)])
        order, angles = _spread_angles(preferred, gap / mean_r)
        for i, a in zip(order, angles):
            pos[id(nodes[i])] = np.array([math.cos(a), math.sin(a)]) * outline(a, margin)

    shell1 = net['shell1']
    place(shell1, [angle_of(np.mean(anchors[id(w)], axis=0)) for w in shell1], m1, 1.15)

    def preferred_from_placed(atom):
        placed = [angle_of(pos[id(n)]) for n in neighbours[id(atom)] if id(n) in pos]
        return _circular_mean(placed) if placed else 0.0

    place(shell2, [preferred_from_placed(w) for w in shell2], m2, 1.15)

    residues = {}                              # residue key -> (residue, [protein atoms])
    for a, b, _, kind in net['edges']:
        if kind == 'protein':
            res = b.get_parent()
            key = (res.get_parent().id, res.id[1], res.resname)
            residues.setdefault(key, (res, []))[1].append(b)
    keys = list(residues)
    m3 = (m2 if shell2 else m1) + 2.9
    # enough room around the ring for every residue box
    m3 = max(m3, len(keys) * (_BOX_W + 0.4) / (2 * math.pi)
             - float(np.linalg.norm(pts, axis=1).max()))
    res_pref = []
    for key in keys:
        linked = [(w, p) for p in residues[key][1] for w in neighbours[id(p)] if id(w) in pos]
        # a residue sits next to the waters it bridges through, if any
        bridged = [w for w, p in linked if frozenset((id(w), id(p))) in net['bridge_pairs']]
        res_pref.append(_circular_mean([angle_of(pos[id(w)]) for w in bridged
                                        or [w for w, _ in linked]]))
    mean_r3 = np.mean([outline(t, m3) for t in np.linspace(0, 2 * math.pi, 24)])
    order, angles = _spread_angles(res_pref, (_BOX_W + 0.3) / mean_r3)
    res_pos = {keys[i]: np.array([math.cos(a), math.sin(a)]) * outline(a, m3)
               for i, a in zip(order, angles)}
    for key in keys:
        for p in residues[key][1]:
            pos[id(p)] = res_pos[key]

    # crop to what is drawn; the figure takes the content's aspect ratio
    extent = np.vstack([pts - 0.6, pts + 0.6]
                       + [[p - (1.4, 0.6), p + (1.4, 0.6)] for p in res_pos.values()]
                       + [[pos[id(w)] - 0.6, pos[id(w)] + 0.6] for w in net['shell1'] + shell2])
    lo, hi = extent.min(axis=0) - 0.4, extent.max(axis=0) + 0.4
    if net['shell1']:
        hi[1] += 1.6                               # band for the colour bar
    width, height = hi - lo
    font = min(1.0, 2 * (_R_RESIDUES + 1.7) / max(width, height))
    figsize = (figsize[0], max(6.0, figsize[0] * height / width + 1.6))

    # ---- water colours ------------------------------------------------------
    waters = shell1 + shell2
    if shade_by == 'burial':
        heavy = [a for a in mapper.protein_atoms if _element(a) != 'H']
        protein_ns = NeighborSearch(heavy) if heavy else None
        values = [len(protein_ns.search(w.coord, _BURIAL_RADIUS)) if protein_ns else 0
                  for w in waters]
        cmap, label = plt.get_cmap('Blues'), f'Protein atoms within {_BURIAL_RADIUS:.0f} Å'
        norm = plt.Normalize(0, max([60] + values))
    else:
        values = [float(w.get_bfactor()) for w in waters]
        cmap, label = plt.get_cmap('Oranges'), 'B-factor column'
        lo_b = min(values, default=0.0)
        hi_b = max(values, default=1.0)
        if hi_b <= lo_b:
            hi_b = lo_b + 1.0
        norm = plt.Normalize(lo_b, hi_b)
    value_of = {id(w): v for w, v in zip(waters, values)}

    # ---- draw ----------------------------------------------------------------
    fig, ax = plt.subplots(figsize=figsize, facecolor=c['paper'])
    ax.set_facecolor(c['paper'])
    ax.set_aspect('equal')
    ax.axis('off')
    draw_ligand(ax, drawing, c, font)

    bridge_colour = type_colour(c, 'water_bridges')
    lig_ids = {id(a) for a in drawing['heavy']}
    node_r = 0.42
    for a, b, d, kind in net['edges']:
        p = pts[drawing['index_of'](a)] if kind == 'ligand' else pos[id(a)]
        q = pos[id(b)]
        if kind == 'protein':
            q = _box_edge(q, p)
        u = q - p
        length = np.linalg.norm(u)
        if length < 1e-6:
            continue
        u /= length
        start = p + u * (0.3 if kind == 'ligand' and id(a) in lig_ids else node_r)
        end = q - u * (0 if kind == 'protein' else node_r)
        bold = frozenset((id(a), id(b))) in net['bridge_pairs']
        ax.plot(*zip(start, end), color=bridge_colour if bold else c['muted'],
                lw=(2.6 if bold else 1.1) * font, ls='-' if bold else (0, (3, 2)),
                alpha=1.0 if bold else 0.8, zorder=2)
        if show_distances and bold:
            mid = start + (end - start) * 0.5
            ax.text(*mid, f"{d:.1f}", ha='center', va='center', fontsize=8.5 * font,
                    color=bridge_colour if bold else c['muted'], zorder=4,
                    bbox=dict(boxstyle='round,pad=0.12', fc=c['paper'], ec='none', alpha=0.9))

    first = {id(w) for w in shell1}
    for w in waters:
        xy = pos[id(w)]
        fill = cmap(norm(value_of[id(w)]))
        dark = sum(fill[:3]) < 1.5
        ax.add_patch(Circle(xy, node_r if id(w) in first else node_r * 0.82, fc=fill,
                            ec=c['ink'], lw=(1.8 if id(w) in first else 1.0) * font, zorder=5))
        ax.text(*xy, str(w.get_parent().id[1]), ha='center', va='center',
                fontsize=8 * font, fontweight='bold', zorder=6,
                color='white' if dark else '#212529')       # follows the fill, not the theme

    multi_chain = len({k[0] for k in keys}) > 1
    classes = []
    for key in keys:
        res = residues[key][0]
        cls, fill = residue_fill(c, res.resname.strip())
        if (cls, fill) not in classes:
            classes.append((cls, fill))
        residue_box(ax, res_pos[key], residue_label(res, multi_chain), fill, c['edge'], c,
                    size=(10.8 if multi_chain else 12) * font, lw=1.3 * font)

    if not waters:
        ax.text(0, lo[1] + 0.2, 'No waters within hydrogen-bond distance of the ligand',
                ha='center', fontsize=12, color=c['muted'])
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[1], hi[1])

    # ---- legend and colour bar ---------------------------------------------
    handles = [Line2D([0], [0], color=bridge_colour, lw=2.6, label='Water bridge (reported)'),
               Line2D([0], [0], color=c['muted'], lw=1.1, ls=(0, (3, 2)),
                      label='Other link within H-bond distance')]
    handles += [Line2D([0], [0], marker='o', ls='', ms=12, mfc=cmap(0.55), mec=c['ink'],
                       mew=1.8, label='Water, first shell')] if shell1 else []
    handles += [Line2D([0], [0], marker='o', ls='', ms=12, mfc=cmap(0.55), mec=c['ink'],
                       mew=1.0, label='Water, second shell')] if shell2 else []
    handles += [Line2D([0], [0], marker='s', ls='', ms=13, mfc=fill, mec=c['edge'], label=cls)
                for cls, fill in classes]
    if waters:
        cax = fig.add_axes([0.74, 1 - 1.0 / figsize[1], 0.2, 0.14 / figsize[1]])
        bar = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax,
                           orientation='horizontal')
        bar.set_label(label, fontsize=9, color=c['title'])
        bar.ax.tick_params(labelsize=8, colors=c['title'])
        bar.outline.set_edgecolor(c['muted'])
    note = ('Numbers are water residue numbers; distances (Å) are shown on the '
            'bridges.') if waters else None
    return save(fig, ax, output_file, dpi, title or default_title(mapper, 'Hydration network'),
                handles, c, note=note)
