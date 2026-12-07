"""
Chord (circos-style) diagram of the protein-ligand contacts.

The circle is split between the ligand (left: its contacting atoms and
rings, in atom order) and the residues it contacts (right: in sequence
order, chains apart).  Every contact is a ribbon from the ligand atom or
ring to the residue, coloured by interaction type, and each arc is as long
as its number of contacts - so the ligand atoms that anchor the binding and
the residues that touch it in several ways stand out at a glance.

One layout, two outputs: a static figure (PNG, SVG or PDF) for papers, and
a self-contained interactive HTML page - hover an arc to trace its
contacts, hover a ribbon for the atoms and distance, click the legend to
hide interaction types, and export the view as SVG or PNG.
"""
import html
import logging
import math
import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Polygon

from .diagram import INTERACTION_STYLE, _PRIORITY, _RING_TYPES, _element
from .figure_parts import colours, default_title, residue_fill, save, type_colour
from .ligand2d import find_bonds, smallest_ring
from .render_3d import _STICK_COLOURS

logger = logging.getLogger("pandamap")

_R, _BAND = 1.0, 0.07                 # chord radius and arc thickness (data units)
_GAP, _CHAIN_GAP, _SIDE_GAP = 1.2, 5.0, 12.0          # degrees
_CHAIN_COLOURS = ('#4c6ef5', '#f59f00', '#12b886', '#e64980', '#7950f2', '#fd7e14')


class _Builder:
    """Collects nodes and links; contacts with one ligand ring share a node."""

    def __init__(self, heavy, lig_name):
        self.heavy, self.lig_name = heavy, lig_name
        self.neighbours = [[] for _ in heavy]
        for i, j in find_bonds(heavy):
            self.neighbours[i].append(j)
            self.neighbours[j].append(i)
        self.nodes, self.links, self.where = [], [], {}

    def _node(self, key, weight, **info):
        if key not in self.where:
            self.where[key] = len(self.nodes)
            self.nodes.append(dict(info, n=0.0, count=0))
        node = self.nodes[self.where[key]]
        node['n'] += weight
        node['count'] += 1
        return self.where[key]

    def ligand(self, i, itype, weight):
        """Node of ligand heavy atom ``i`` (of its ring, for ring interactions)."""
        name = self.lig_name
        ring = smallest_ring(i, self.neighbours) if itype in _RING_TYPES else []
        if ring:
            names = '·'.join(self.heavy[k].get_name() for k in sorted(ring))
            return self._node(('ring', tuple(sorted(ring))), weight, side='ligand', label='ring',
                              group=name, order=(min(ring), ''), element='C',
                              detail=f"{name} ring {names}"), f"{name} ring"
        atom = self.heavy[i].get_name()
        return self._node(('atom', i), weight, side='ligand', label=atom, group=name,
                          order=(i, ''), element=_element(self.heavy[i]),
                          detail=f"{name} {atom}"), f"{name} {atom}"

    def partner(self, label, element, weight):
        """A metal ion (or other partner) between protein and ligand."""
        return self._node(('partner', label), weight, side='ligand', label=label,
                          group=self.lig_name, order=(len(self.heavy), label),
                          element=element, detail=label), label

    def residue(self, chain, resnum, resname, weight, suffix='', detail=None):
        label = f"{resname} {resnum}"
        return self._node(('res', chain, resnum), weight, side='protein', label=label,
                          group=chain, order=(chain, resnum), resname=resname, suffix=suffix,
                          detail=detail or f"{label} {chain}")

    def link(self, lig, res, itype, weight, distance, text, alpha=0.62):
        self.links.append({'ligand': lig, 'residue': res, 'type': itype, 'weight': weight,
                           'distance': distance, 'text': text, 'alpha': alpha})

    def finish(self):
        rings = sorted((n for n in self.nodes if n['label'] == 'ring'), key=lambda n: n['order'])
        for k, n in enumerate(rings, 1):
            n['label'] = f"Ring {k}"
        multi_chain = len({n['group'] for n in self.nodes if n['side'] == 'protein'}) > 1
        for n in self.nodes:
            if n['side'] == 'protein':
                n['label'] += (f" {n['group']}" if multi_chain else '') + n['suffix']
        self.links.sort(key=lambda ln: -_PRIORITY.get(ln['type'], 99))   # strongest drawn last
        return self.nodes, self.links


def chord_data(mapper):
    """
    Nodes and links of the chord diagram of one analysed mapper.

    Returns ``(nodes, links)``.  Each node is a dict with ``side`` ('ligand'
    or 'protein'), ``label``, ``group`` (ligand name or chain), ``order``,
    ``n`` (arc size: sum of its link weights), ``count`` (number of links)
    and ``detail``; ligand nodes also carry ``element``, residue nodes
    ``resname``.  Each link is a dict with ``ligand`` and ``residue`` (node
    indices), ``type``, ``weight`` (1 per contact), ``distance``, ``alpha``
    and ``text`` (a one-line description).
    """
    ligand_atoms = list(mapper.ligand_atoms)
    heavy = [a for a in ligand_atoms if _element(a) != 'H'] or ligand_atoms
    index = {id(a): i for i, a in enumerate(heavy)}
    xyz = np.array([a.coord for a in heavy], dtype=float)
    ligand_ids = {id(a) for a in ligand_atoms}
    build = _Builder(heavy, getattr(mapper.ligand_residue, 'resname', 'LIG').strip())

    for itype, items in mapper.interactions.items():
        for contact in items:
            res, atom = contact.get('protein_residue'), contact.get('ligand_atom')
            if res is None or atom is None:
                continue
            if id(atom) not in ligand_ids:
                parent = atom.get_parent()
                lig, lig_text = build.partner(f"{parent.resname.strip()} {parent.id[1]}",
                                              _element(atom), 1)
            else:
                i = index.get(id(atom))
                if i is None:                   # a hydrogen: its heavy atom
                    i = int(np.argmin(np.linalg.norm(xyz - atom.coord, axis=1)))
                lig, lig_text = build.ligand(i, itype, 1)
            resname = res.resname.strip()
            dst = build.residue(res.get_parent().id, res.id[1], resname, 1)
            partner = contact.get('protein_atom')
            build.link(lig, dst, itype, 1, contact['distance'],
                       f"{lig_text} – {resname} {res.id[1]} "
                       f"{partner.get_name() if partner is not None else ''} · "
                       f"{_style(itype)[0]} · {contact['distance']:.2f} Å")
    return build.finish()


def occupancy_chord_data(contact_occupancy_csv, ligand_pdb, min_occupancy=10.0,
                         max_residues=24, ligand_name=None):
    """
    Nodes and links of a trajectory's chord diagram, from the
    ``contact_occupancy.csv`` and ``ligand_reference.pdb`` the trajectory
    analysis writes.  Same format as ``chord_data``, with each link weighted
    by its occupancy (fraction of frames).  Contacts under ``min_occupancy``
    percent are dropped, and only the ``max_residues`` most persistent
    residues are kept.
    """
    from .occupancy_map import _load_contact_occupancy, _load_ligand_heavy_atoms
    heavy = _load_ligand_heavy_atoms(ligand_pdb)
    by_name = {a.get_name(): i for i, a in enumerate(heavy)}
    rows = [r for r in _load_contact_occupancy(contact_occupancy_csv)
            if r['occupancy_pct'] >= float(min_occupancy)]
    persistence = {}
    for r in rows:
        key = (r['chain'], r['resnum'])
        persistence[key] = max(persistence.get(key, 0.0), r['residue_occupancy_pct'])
    keep = set(sorted(persistence, key=lambda k: -persistence[k])[:max_residues])
    build = _Builder(heavy, ligand_name or heavy[0].get_parent().resname.strip())

    for r in rows:
        key = (r['chain'], r['resnum'])
        if key not in keep:
            continue
        weight = r['occupancy_pct'] / 100
        i = by_name.get(r['ligand_atom'])
        if i is None:
            lig, lig_text = build.partner(r['ligand_atom'] or '?', r['ligand_element'], weight)
        else:
            lig, lig_text = build.ligand(i, r['interaction_type'], weight)
        label = f"{r['residue']} {r['resnum']}"
        dst = build.residue(r['chain'], r['resnum'], r['residue'], weight,
                            suffix=f" · {persistence[key]:.0f}%",
                            detail=f"{label} {r['chain']} · in contact {persistence[key]:.1f}% of frames")
        build.link(lig, dst, r['interaction_type'], weight, r['mean_dist_A'],
                   f"{lig_text} – {label} {r['protein_atom']} · {_style(r['interaction_type'])[0]}"
                   f" · {r['occupancy_pct']:.1f}% of frames · mean {r['mean_dist_A']:.2f} Å",
                   alpha=0.3 + 0.55 * weight)
    return build.finish()


def _style(itype):
    return INTERACTION_STYLE.get(itype, (itype, '#495057', '-', '?'))


def _polar(angle, r):
    return np.array([r * math.cos(angle), r * math.sin(angle)])


def _arc(a1, a2, r, n=24):
    return [_polar(a, r) for a in np.linspace(a1, a2, n)]


def _bezier(p, q, n=30):
    """Quadratic curve from p to q pulled through the centre."""
    t = np.linspace(0, 1, n)[:, None]
    return list((1 - t) ** 2 * p + t ** 2 * q)


def _layout(nodes, links):
    """Angles (radians, clockwise) of every node and of each link's two ends."""
    sides = {s: sorted((i for i, n in enumerate(nodes) if n['side'] == s),
                       key=lambda i: nodes[i]['order']) for s in ('ligand', 'protein')}
    free = 360 - 2 * _SIDE_GAP
    share = min(0.72, max(0.5, len(sides['protein']) / max(1, len(nodes))))
    span = {'protein': free * share, 'ligand': free * (1 - share)}
    start = {'protein': span['protein'] / 2, 'ligand': 180 + span['ligand'] / 2}
    arcs = {}
    for side, members in sides.items():
        gaps = [0.0] + [_CHAIN_GAP if nodes[a]['group'] != nodes[b]['group'] else _GAP
                        for a, b in zip(members, members[1:])]
        unit = (span[side] - sum(gaps)) / max(1, sum(nodes[i]['n'] for i in members))
        angle = start[side]
        for i, gap in zip(members, gaps):
            angle -= gap
            arcs[i] = (math.radians(angle), math.radians(angle - unit * nodes[i]['n']))
            angle -= unit * nodes[i]['n']

    # Slots inside an arc follow the other ends clockwise, so ribbons do not cross
    mid = {i: sum(a) / 2 for i, a in arcs.items()}
    ends = {}
    for i, (a1, a2) in arcs.items():
        mine = [k for k, ln in enumerate(links) if i in (ln['ligand'], ln['residue'])]
        other = lambda k: links[k]['residue'] if links[k]['ligand'] == i else links[k]['ligand']
        mine.sort(key=lambda k: -((mid[i] - mid[other(k)]) % (2 * math.pi)))
        total = sum(links[k]['weight'] for k in mine) or 1.0
        edge = a1
        for k in mine:                  # slot width follows the link's weight
            nxt = edge + (a2 - a1) * links[k]['weight'] / total
            ends[(k, i)] = (edge, nxt)
            edge = nxt
    return arcs, ends


def _geometry(nodes, links):
    """Polygons (lists of xy points) of the arcs and ribbons, and label anchors."""
    arcs, ends = _layout(nodes, links)
    arc_shapes = {i: _arc(a1, a2, _R) + _arc(a2, a1, _R + _BAND) for i, (a1, a2) in arcs.items()}
    ribbons = []
    for k, ln in enumerate(links):
        a1, a2 = ends[(k, ln['ligand'])]
        b1, b2 = ends[(k, ln['residue'])]
        ribbons.append(_arc(a1, a2, _R) + _bezier(_polar(a2, _R), _polar(b1, _R))
                       + _arc(b1, b2, _R) + _bezier(_polar(b2, _R), _polar(a1, _R)))
    groups = {}
    for i, (a1, a2) in arcs.items():
        g = (nodes[i]['side'], nodes[i]['group'])
        lo, hi = groups.get(g, (a2, a1))
        groups[g] = (min(lo, a2), max(hi, a1))
    return arcs, arc_shapes, ribbons, groups


def _extent(nodes):
    """Half-width of the plot: room for the longest label."""
    longest = max((len(n['label']) for n in nodes), default=0)
    return 1.6 + 0.03 * _font_scale(nodes) * max(0, longest - 9)


def _font_scale(nodes):
    return min(1.0, (36 / max(1, len(nodes))) ** 0.5)


def _label_angle(angle):
    """Text rotation (degrees) and alignment for a radial label at ``angle``."""
    deg = math.degrees(angle) % 360
    return (deg + 180, 'right') if 90 < deg < 270 else (deg, 'left')


def _colours(c, theme, nodes):
    sticks = {**_STICK_COLOURS, **(theme or {}).get('stick_colours', {})}
    out = []
    for n in nodes:
        if n['side'] == 'protein':
            out.append(sticks[residue_fill(c, n['resname'])[0]])
        else:
            out.append(c['atoms'].get(n['element'], c['muted']))
    return out


def _group_colours(c, groups):
    chains = sorted(g for side, g in groups if side == 'protein')
    out = {g: (c['ink'] if g[0] == 'ligand' else _CHAIN_COLOURS[chains.index(g[1]) % 6])
           for g in groups}
    return out


def draw_chord_diagram(mapper, output_file='chord_diagram.png', figsize=(11, 11.6), dpi=300,
                       title=None, theme=None, interactive=True):
    """
    Draw the chord diagram of one analysed mapper (see module docstring).

    ``output_file`` ending in .html writes only the interactive page; any
    other extension writes the static figure and, with ``interactive``
    (default), the interactive page next to it (same name, .html).

    Returns the path of the figure (or of the page, for .html).
    """
    nodes, links = chord_data(mapper)
    n_lig = sum(n['side'] == 'ligand' for n in nodes)
    note = (f"{len(links)} contacts between {n_lig} ligand atoms or rings and "
            f"{len(nodes) - n_lig} residues; arc length = number of contacts.")
    return _render(nodes, links, output_file, theme,
                   title or default_title(mapper, 'Contact chord diagram'), note,
                   figsize, dpi, interactive)


def draw_occupancy_chord(contact_occupancy_csv, ligand_pdb, output_file='trajectory_chord.png',
                         min_occupancy=10.0, max_residues=24, ligand_name=None, n_frames=None,
                         time_span_ns=None, color_scheme=None, figsize=(11, 11.6), dpi=300,
                         title=None, interactive=True):
    """
    Chord diagram of a trajectory: ribbon width and opacity are the
    occupancy of each contact (% of frames), and each residue label carries
    the share of frames in which it touches the ligand.  Inputs are the
    ``contact_occupancy.csv`` and ``ligand_reference.pdb`` written by
    ``analyze_md_trajectory``; outputs as for ``draw_chord_diagram``.
    """
    from .colorschemes import load_color_scheme
    nodes, links = occupancy_chord_data(contact_occupancy_csv, ligand_pdb, min_occupancy,
                                        max_residues, ligand_name)
    name = ligand_name or (nodes[0]['group'] if nodes else '')
    run = ' · '.join(x for x in (f"{n_frames} frames" if n_frames else '',
                                 f"{time_span_ns:.1f} ns" if time_span_ns else '') if x)
    note = (f"{run + '. ' if run else ''}Ribbon width and opacity = occupancy (% of frames); "
            f"contacts under {min_occupancy:g}% are not shown.")
    return _render(nodes, links, output_file, load_color_scheme(color_scheme),
                   title or f"Contact occupancy chord diagram: {name}", note, figsize, dpi,
                   interactive)


def _render(nodes, links, output_file, theme, title, note, figsize, dpi, interactive):
    """Static figure and/or interactive page of one chord layout."""
    c = colours(theme)
    stem, ext = os.path.splitext(output_file)
    if interactive or ext.lower() == '.html':
        page = output_file if ext.lower() == '.html' else stem + '.html'
        _write_html(page, nodes, links, c, theme, title, note)
        logger.info(f"Interactive chord diagram saved to {page}")
        if ext.lower() == '.html':
            return page

    arcs, arc_shapes, ribbons, groups = _geometry(nodes, links)
    node_colours = _colours(c, theme, nodes)
    group_colours = _group_colours(c, groups)
    fig, ax = plt.subplots(figsize=figsize, facecolor=c['paper'])
    ax.set_facecolor(c['paper'])
    ax.set_aspect('equal')
    ax.axis('off')
    for ln, points in zip(links, ribbons):
        colour = type_colour(c, ln['type'])
        ax.add_patch(Polygon(points, closed=True, fc=colour, ec=colour, lw=0.4,
                             alpha=ln['alpha'], zorder=2))
    for i, points in arc_shapes.items():
        ax.add_patch(Polygon(points, closed=True, fc=node_colours[i], ec=c['paper'], lw=0.6,
                             zorder=3))
        rotation, ha = _label_angle(sum(arcs[i]) / 2)
        n = nodes[i]
        colour = c['atoms'].get(n['element'], c['text']) if n['side'] == 'ligand' else c['text']
        ax.text(*_polar(sum(arcs[i]) / 2, _R + _BAND + 0.12), n['label'], rotation=rotation,
                rotation_mode='anchor', ha=ha, va='center', fontsize=10.5 * _font_scale(nodes),
                fontweight=c['weight'], color=colour, zorder=4)
    for g, (lo, hi) in groups.items():
        band = _arc(hi, lo, _R + _BAND + 0.03) + _arc(lo, hi, _R + _BAND + 0.065)
        ax.add_patch(Polygon(band, closed=True, fc=group_colours[g], ec='none', zorder=3))
    if not links:
        ax.text(0, 0, 'No interactions detected', ha='center', fontsize=12, color=c['muted'])
    ax.set_xlim(-_extent(nodes), _extent(nodes))
    ax.set_ylim(-_extent(nodes), _extent(nodes))

    used = {ln['type'] for ln in links}
    handles = [Patch(fc=type_colour(c, t), alpha=0.75, label=INTERACTION_STYLE[t][0])
               for t in INTERACTION_STYLE if t in used]
    sticks = {**_STICK_COLOURS, **(theme or {}).get('stick_colours', {})}
    classes = {residue_fill(c, n['resname'])[0] for n in nodes if n['side'] == 'protein'}
    handles += [Patch(fc=sticks[k], label=k) for k in sticks if k in classes]
    handles += [Patch(fc=group_colours[g], label=f"Ligand {g[1]}" if g[0] == 'ligand'
                      else f"Chain {g[1]}") for g in sorted(groups)]
    return save(fig, ax, output_file, dpi, title, handles, c, note=note)


def _svg_points(points):
    return 'M' + 'L'.join(f"{x:.4f},{-y:.4f}" for x, y in points) + 'Z'


def _write_html(path, nodes, links, c, theme, title, note):
    """Self-contained interactive page (inline SVG and script, no downloads)."""
    arcs, arc_shapes, ribbons, groups = _geometry(nodes, links)
    node_colours = _colours(c, theme, nodes)
    group_colours = _group_colours(c, groups)
    esc = lambda s: html.escape(str(s), quote=True)
    parts = []
    for k, (ln, points) in enumerate(zip(links, ribbons)):
        colour = type_colour(c, ln['type'])
        parts.append(f'<path id="c{k}" class="chord t-{ln["type"]} n{ln["ligand"]} n{ln["residue"]}" '
                     f'd="{_svg_points(points)}" fill="{colour}" stroke="{colour}" '
                     f'stroke-width="0.002" fill-opacity="{ln["alpha"]:.2f}" data-tip="{esc(ln["text"])}" '
                     f'data-focus="#c{k},.n{ln["ligand"]}.node,.n{ln["residue"]}.node,'
                     f'.n{ln["ligand"]}.label,.n{ln["residue"]}.label"/>')
    for g, (lo, hi) in groups.items():
        band = _arc(hi, lo, _R + _BAND + 0.03) + _arc(lo, hi, _R + _BAND + 0.065)
        name = f"Ligand {g[1]}" if g[0] == 'ligand' else f"Chain {g[1]}"
        parts.append(f'<path d="{_svg_points(band)}" fill="{group_colours[g]}">'
                     f'<title>{esc(name)}</title></path>')
    for i, points in arc_shapes.items():
        n = nodes[i]
        types = sorted({INTERACTION_STYLE.get(ln['type'], (ln['type'],))[0] for ln in links
                        if i in (ln['ligand'], ln['residue'])})
        tip = f"{n['detail']}: {n['count']} contact{'s' if n['count'] > 1 else ''} ({', '.join(types)})"
        partners = {ln['ligand'] + ln['residue'] - i for ln in links if i in (ln['ligand'], ln['residue'])}
        focus = ','.join([f'.n{i}'] + [f'.n{j}.node,.n{j}.label' for j in sorted(partners)])
        parts.append(f'<path class="node n{i}" d="{_svg_points(points)}" fill="{node_colours[i]}" '
                     f'stroke="{c["paper"]}" stroke-width="0.004" data-tip="{esc(tip)}" '
                     f'data-focus="{focus}"/>')
        rotation, ha = _label_angle(sum(arcs[i]) / 2)
        x, y = _polar(sum(arcs[i]) / 2, _R + _BAND + 0.12)
        colour = c['atoms'].get(n['element'], c['text']) if n['side'] == 'ligand' else c['text']
        parts.append(f'<text class="label n{i}" x="{x:.4f}" y="{-y:.4f}" '
                     f'transform="rotate({-rotation:.2f} {x:.4f} {-y:.4f})" '
                     f'text-anchor="{"end" if ha == "right" else "start"}" '
                     f'dominant-baseline="central" fill="{colour}" data-tip="{esc(tip)}" '
                     f'data-focus="{focus}">{esc(n["label"])}</text>')
    counts = {}
    for ln in links:
        counts[ln['type']] = counts.get(ln['type'], 0) + 1
    legend = ''.join(
        f'<button data-type="{t}"><span style="background:{type_colour(c, t)}"></span>'
        f'{esc(INTERACTION_STYLE[t][0])} <small>{counts[t]}</small></button>'
        for t in INTERACTION_STYLE if t in counts)
    page = _PAGE.format(
        title=esc(title), paper=c['paper'], ink=c['title'], muted=c['muted'],
        weight=c['weight'], font=f"{0.052 * _font_scale(nodes):.4f}",
        lim=f"{_extent(nodes):.3f}", size=f"{2 * _extent(nodes):.3f}", svg=''.join(parts), legend=legend,
        note=esc(f"{note} Hover an arc or a ribbon; click a legend entry to hide that type."),
        filename=esc(os.path.splitext(os.path.basename(path))[0]))
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(page)
    return path


_PAGE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<style>
  body {{ margin: 0; background: {paper}; color: {ink};
         font: 15px/1.4 -apple-system, "Segoe UI", Helvetica, Arial, sans-serif; }}
  main {{ max-width: 900px; margin: 0 auto; padding: 24px 16px; text-align: center; }}
  h1 {{ font-size: 22px; font-weight: 500; margin: 0 0 4px; }}
  svg {{ width: 100%; max-width: 820px; height: auto; display: block; margin: 0 auto; }}
  svg text {{ font-size: {font}px; font-weight: {weight}; cursor: default; }}
  .chord, .node {{ transition: opacity .15s; cursor: pointer; }}
  svg.focus .chord {{ opacity: .07; }}
  svg.focus .node, svg.focus .label {{ opacity: .3; }}
  svg.focus .on {{ opacity: 1 !important; }}
  svg.focus .chord.on {{ fill-opacity: .9; }}
  .chord.off {{ display: none; }}
  #legend {{ display: flex; flex-wrap: wrap; gap: 6px; justify-content: center; margin: 8px 0; }}
  #legend button, #tools button {{ font: inherit; font-size: 13px; color: {ink};
      background: transparent; border: 1px solid {muted}; border-radius: 14px;
      padding: 3px 10px; cursor: pointer; }}
  #legend button span {{ display: inline-block; width: 10px; height: 10px;
      border-radius: 50%; margin-right: 6px; }}
  #legend button.hidden {{ opacity: .35; text-decoration: line-through; }}
  #legend small {{ color: {muted}; }}
  #tools {{ margin-top: 10px; display: flex; gap: 8px; justify-content: center; }}
  p {{ color: {muted}; font-size: 13px; margin: 6px 0; }}
  #tip {{ position: fixed; display: none; pointer-events: none; max-width: 360px;
         background: {ink}; color: {paper}; padding: 6px 9px; border-radius: 6px;
         font-size: 13px; text-align: left; }}
</style></head>
<body><main>
<h1>{title}</h1>
<svg id="chord" xmlns="http://www.w3.org/2000/svg" viewBox="-{lim} -{lim} {size} {size}"
     role="img" aria-label="{title}"><rect x="-{lim}" y="-{lim}" width="{size}" height="{size}"
     fill="{paper}"/>{svg}</svg>
<div id="legend">{legend}</div>
<p>{note}</p>
<div id="tools"><button id="svg-out">Download SVG</button>
<button id="png-out">Download PNG</button></div>
</main>
<div id="tip"></div>
<script>
const svg = document.getElementById('chord'), tip = document.getElementById('tip');
function clear() {{
  svg.classList.remove('focus');
  svg.querySelectorAll('.on').forEach(e => e.classList.remove('on'));
  tip.style.display = 'none';
}}
svg.querySelectorAll('[data-tip]').forEach(el => {{
  el.addEventListener('mouseenter', () => {{
    svg.classList.add('focus');
    svg.querySelectorAll(el.dataset.focus).forEach(e => e.classList.add('on'));
  }});
  el.addEventListener('mousemove', ev => {{
    tip.textContent = el.dataset.tip;
    tip.style.display = 'block';
    tip.style.left = Math.min(ev.clientX + 14, innerWidth - tip.offsetWidth - 8) + 'px';
    tip.style.top = (ev.clientY + 14) + 'px';
  }});
  el.addEventListener('mouseleave', clear);
}});
document.querySelectorAll('#legend button').forEach(b => b.addEventListener('click', () => {{
  b.classList.toggle('hidden');
  svg.querySelectorAll('.t-' + b.dataset.type).forEach(e => e.classList.toggle('off'));
}}));
function source() {{
  clear();
  const copy = svg.cloneNode(true);
  copy.querySelectorAll('.off').forEach(e => e.remove());
  copy.setAttribute('width', 2000); copy.setAttribute('height', 2000);
  copy.insertAdjacentHTML('afterbegin', '<style>text{{font:{weight} {font}px Helvetica,Arial,sans-serif}}</style>');
  return new XMLSerializer().serializeToString(copy);
}}
function save(blob, ext) {{
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob); a.download = '{filename}.' + ext; a.click();
}}
document.getElementById('svg-out').onclick = () =>
  save(new Blob([source()], {{type: 'image/svg+xml'}}), 'svg');
document.getElementById('png-out').onclick = () => {{
  const img = new Image();
  img.onload = () => {{
    const canvas = document.createElement('canvas');
    canvas.width = canvas.height = 2000;
    canvas.getContext('2d').drawImage(img, 0, 0, 2000, 2000);
    canvas.toBlob(b => save(b, 'png'));
  }};
  img.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(source());
}};
</script>
</body></html>
"""
