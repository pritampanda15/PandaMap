"""
Chord (circos-style) diagram of protein-ligand contacts — static, interactive,
and animated for MD trajectories.

The circle is split between the ligand (left: its contacting atoms and
rings, in atom order) and the residues it contacts (right: in sequence
order, chains apart).  Every contact is a ribbon from the ligand atom or
ring to the residue, coloured by interaction type, and each arc is sized by
its contact count or MD occupancy.

Outputs
-------
* **Single structure** (``draw_chord_diagram``): static PNG/SVG/PDF plus a
  self-contained interactive HTML page (hover highlighting, tooltips,
  click-to-filter legend, SVG/PNG export).
* **MD trajectory** (``draw_occupancy_chord``): occupancy-weighted static
  figure plus a self-contained **animated** interactive HTML player (Play/Pause,
  timeline sparkline scrubber, speed control, live Occupancy ↔ Frame-by-Frame
  toggle, and snapshot SVG/PNG export when ``fingerprints_csv`` is supplied).
* **MD chord movie** (``create_chord_movie``): exportable ``.gif`` (Pillow,
  zero external binaries) or ``.mp4`` (``ffmpeg``) animation with a locked
  chord layout, smooth contact trails, and a synced contact timeline sparkline.
"""
import html
import json
import logging
import math
import os

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon

from .diagram import INTERACTION_STYLE, _PRIORITY, _RING_TYPES, _element
from .figure_parts import colours, default_title, residue_fill, save, type_colour
from .ligand2d import find_bonds, smallest_ring
from .render_3d import _STICK_COLOURS

logger = logging.getLogger("pandamap")

_R, _BAND = 1.0, 0.07                 # chord radius and arc thickness (data units)
_GAP, _CHAIN_GAP, _SIDE_GAP = 1.2, 5.0, 12.0          # degrees
_SVG_SCALE = 100.0                    # keeps SVG font-size > 1px for Illustrator/Inkscape
_CHAIN_COLOURS = ('#4c6ef5', '#f59f00', '#12b886', '#e64980', '#7950f2', '#fd7e14')
_POLAR_TYPES = frozenset({'hydrogen_bonds', 'water_bridges', 'ionic', 'salt_bridges'})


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

    def link(self, lig, res, itype, weight, distance, text, alpha=0.62, feature_key=None):
        entry = {'ligand': lig, 'residue': res, 'type': itype, 'weight': weight,
                 'distance': distance, 'text': text, 'alpha': alpha}
        if feature_key is not None:
            entry['feature_key'] = feature_key
        self.links.append(entry)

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
    percent are dropped (with an adaptive top-10 fallback if none clear the
    cutoff), and only the ``max_residues`` most persistent residues are kept.
    """
    from .occupancy_map import _load_contact_occupancy, _load_ligand_heavy_atoms
    heavy = _load_ligand_heavy_atoms(ligand_pdb)
    by_name = {}
    for i, a in enumerate(heavy):
        by_name.setdefault(a.get_name().strip().upper(), i)
    raw_rows = _load_contact_occupancy(contact_occupancy_csv)
    rows = [r for r in raw_rows if r['occupancy_pct'] >= float(min_occupancy)]
    if not rows and raw_rows:
        rows = sorted(
            raw_rows,
            key=lambda r: (-r['occupancy_pct'], _PRIORITY.get(r['interaction_type'], 99)),
        )[:10]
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
        weight = r['occupancy_pct'] / 100.0
        aname = (r['ligand_atom'] or '').strip().upper()
        i = by_name.get(aname)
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
                   alpha=0.3 + 0.55 * weight,
                   feature_key=(r['label'], r['interaction_type']))
    return build.finish()


def _build_chord_timeline(links, fingerprints_csv, summary_csv=None, max_frames=None):
    """Align per-frame contact fingerprints with chord links for animation."""
    if not fingerprints_csv or not os.path.isfile(fingerprints_csv) or not links:
        return None
    from .movie import _load_fingerprints, _load_summary

    frame_idxs, times_ns, feature_keys, mat = _load_fingerprints(fingerprints_csv)
    if not frame_idxs:
        return None

    summary_map = _load_summary(summary_csv)
    total_traj_frames = len(frame_idxs)
    if max_frames and total_traj_frames > max_frames:
        sample_pos = np.unique(
            np.round(np.linspace(0, total_traj_frames - 1, int(max_frames))).astype(int)
        )
    else:
        sample_pos = np.arange(total_traj_frames, dtype=int)

    feat_to_col = {fk: idx for idx, fk in enumerate(feature_keys)}
    col_of = [feat_to_col.get(ln.get('feature_key')) for ln in links]

    n_samp = len(sample_pos)
    n_links = len(links)
    active = np.zeros((n_samp, n_links), dtype=bool)
    for k, col in enumerate(col_of):
        if col is not None and col < mat.shape[1]:
            active[:, k] = mat[sample_pos, col]

    times_all = np.array(times_ns, dtype=float)
    use_frame_axis = float(np.ptp(times_all)) < 1e-6 if len(times_all) else True
    x_all = np.arange(total_traj_frames, dtype=float) if use_frame_axis else times_all

    # Full-resolution arrays for the timeline sparkline
    total_all = []
    polar_all = []
    hbond_all = []
    score_all = []
    has_scores = bool(summary_map)
    for pos, fidx in enumerate(frame_idxs):
        s = summary_map.get(fidx)
        if s is not None:
            total_all.append(int(s['n_interactions']))
            hb = int(s['hydrogen_bonds'])
            wb = int(s['water_bridges'])
            hbond_all.append(hb)
            polar_all.append(hb + wb)
            score_all.append(round(float(s['score']), 2))
        else:
            row = mat[pos] if mat.shape[1] else np.zeros(0, dtype=bool)
            total_all.append(int(row.sum()))
            hb = sum(1 for c_idx, (_, itype) in enumerate(feature_keys)
                     if c_idx < len(row) and row[c_idx] and itype == 'hydrogen_bonds')
            pol = sum(1 for c_idx, (_, itype) in enumerate(feature_keys)
                      if c_idx < len(row) and row[c_idx] and itype in _POLAR_TYPES)
            hbond_all.append(hb)
            polar_all.append(pol)
            score_all.append(None)

    return {
        'sample_pos': sample_pos,
        'frame_idxs': [int(frame_idxs[p]) for p in sample_pos],
        'times': [round(float(x_all[p]), 3) for p in sample_pos],
        'use_frame_axis': use_frame_axis,
        'active': active,
        'total_traj_frames': total_traj_frames,
        'x_all': x_all,
        'total_all': np.array(total_all, dtype=int),
        'polar_all': np.array(polar_all, dtype=int),
        'hbond_all': np.array(hbond_all, dtype=int),
        'score_all': score_all if has_scores else None,
        'total_sampled': [int(total_all[p]) for p in sample_pos],
        'polar_sampled': [int(polar_all[p]) for p in sample_pos],
        'hbond_sampled': [int(hbond_all[p]) for p in sample_pos],
        'score_sampled': [score_all[p] for p in sample_pos] if has_scores else None,
    }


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
        if not members:
            continue
        gaps = [0.0] + [_CHAIN_GAP if nodes[a]['group'] != nodes[b]['group'] else _GAP
                        for a, b in zip(members, members[1:])]
        avail = max(1.0, span[side] - sum(gaps))
        # Subtle floor keeps low-occupancy MD arcs legible without distorting weights
        min_deg = min(3.4, 0.42 * avail / len(members))
        rem = max(0.0, avail - min_deg * len(members))
        total_n = sum(nodes[i]['n'] for i in members) or 1.0
        angle = start[side]
        for i, gap in zip(members, gaps):
            angle -= gap
            deg = min_deg + rem * (nodes[i]['n'] / total_n)
            arcs[i] = (math.radians(angle), math.radians(angle - deg))
            angle -= deg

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
                         title=None, interactive=True, fingerprints_csv=None, summary_csv=None,
                         max_html_frames=800):
    """
    Chord diagram of a trajectory: ribbon width and opacity are the
    occupancy of each contact (% of frames), and each residue label carries
    the share of frames in which it touches the ligand.  Inputs are the
    ``contact_occupancy.csv`` and ``ligand_reference.pdb`` written by
    ``analyze_md_trajectory``; outputs as for ``draw_chord_diagram``.

    When ``fingerprints_csv`` is supplied, the companion ``.html`` page
    includes live trajectory playback (Play/Pause, timeline sparkline scrubber,
    speed controls, and instant Occupancy ↔ Animate switching).
    """
    from .colorschemes import load_color_scheme
    nodes, links = occupancy_chord_data(contact_occupancy_csv, ligand_pdb, min_occupancy,
                                        max_residues, ligand_name)
    timeline = _build_chord_timeline(
        links, fingerprints_csv, summary_csv=summary_csv, max_frames=max_html_frames
    ) if fingerprints_csv else None
    name = ligand_name or (nodes[0]['group'] if nodes else '')
    run = ' · '.join(x for x in (f"{n_frames} frames" if n_frames else '',
                                 f"{time_span_ns:.1f} ns" if time_span_ns else '') if x)
    note = (f"{run + '. ' if run else ''}Ribbon width and opacity = occupancy (% of frames); "
            f"contacts under {min_occupancy:g}% are not shown.")
    return _render(nodes, links, output_file, load_color_scheme(color_scheme),
                   title or f"Contact occupancy chord diagram: {name}", note, figsize, dpi,
                   interactive, timeline=timeline)


def create_chord_movie(
    fingerprints_csv,
    contact_occupancy_csv,
    ligand_pdb,
    summary_csv=None,
    output_file='trajectory_chord_movie.gif',
    fps=10,
    max_frames=80,
    min_occupancy=10.0,
    max_residues=24,
    ligand_name=None,
    title=None,
    color_scheme=None,
    dpi=105,
    trail_frames=2,
):
    """
    Render an animated Circos-style MD chord movie (``.gif`` or ``.mp4``).

    The outer ring of ligand atoms/rings and protein residues stays locked
    across the entire simulation while contact ribbons smoothly light up,
    fade with a gentle decay trail, and sync with a live contact timeline
    sparkline underneath.
    """
    from .colorschemes import load_color_scheme
    from .movie import _canvas_rgb, _save_gif, _save_mp4

    ext = os.path.splitext(output_file)[1].lower()
    if ext not in ('.gif', '.mp4'):
        raise ValueError(f"Unsupported chord movie format '{ext}'. Use '.gif' or '.mp4'.")

    nodes, links = occupancy_chord_data(
        contact_occupancy_csv, ligand_pdb, min_occupancy=min_occupancy,
        max_residues=max_residues, ligand_name=ligand_name,
    )
    if not links:
        raise ValueError("No contacts available to animate in chord movie.")

    tl = _build_chord_timeline(links, fingerprints_csv, summary_csv=summary_csv, max_frames=max_frames)
    if tl is None:
        raise ValueError(f"No trajectory frames found in {fingerprints_csv}")

    theme = load_color_scheme(color_scheme) if not isinstance(color_scheme, dict) else dict(color_scheme)
    c = colours(theme)
    paper = c['paper']
    is_dark = paper.lower() in ('#16181b', '#111111', '#000000', 'black')
    grid_col = '#2a2f36' if is_dark else '#eaecef'
    hud_bg = '#22272e' if is_dark else '#f1f3f5'
    hud_edge = '#38bdf8' if is_dark else '#3c5488'
    accent_polar = '#2dd4bf' if is_dark else '#00A087'
    accent_total = '#60a5fa' if is_dark else '#3C5488'
    playhead_col = '#f87171' if is_dark else '#E64B35'

    arcs, arc_shapes, ribbons, groups = _geometry(nodes, links)
    node_colours = _colours(c, theme, nodes)
    group_colours = _group_colours(c, groups)
    lim = _extent(nodes)

    lig_label = ligand_name or (nodes[0]['group'] if nodes else 'LIG')
    movie_title = title or f"Animated MD Contact Chord · {lig_label}"

    # ---- build persistent Matplotlib canvas (updated in-place per frame) ----
    fig = plt.figure(figsize=(9.6, 11.2), facecolor=paper)
    gs = fig.add_gridspec(2, 1, height_ratios=[5.35, 1.05], hspace=0.06,
                          left=0.075, right=0.965, top=0.905, bottom=0.115)
    ax = fig.add_subplot(gs[0])
    ax_t = fig.add_subplot(gs[1])

    ax.set_facecolor(paper)
    ax.set_aspect('equal')
    ax.axis('off')
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)

    # Static outer group bands (Ligand + Protein chains)
    for g, (lo, hi) in groups.items():
        band = _arc(hi, lo, _R + _BAND + 0.03) + _arc(lo, hi, _R + _BAND + 0.065)
        ax.add_patch(Polygon(band, closed=True, fc=group_colours[g], ec='none', alpha=0.92, zorder=3))

    # Persistent ribbon patches
    ribbon_patches = []
    for ln, points in zip(links, ribbons):
        colour = type_colour(c, ln['type'])
        patch = Polygon(points, closed=True, fc=colour, ec=colour, lw=0.25, alpha=0.045, zorder=2)
        ax.add_patch(patch)
        ribbon_patches.append(patch)

    # Persistent node arcs & radial labels
    node_patches = {}
    node_texts = {}
    for i, points in arc_shapes.items():
        patch = Polygon(points, closed=True, fc=node_colours[i], ec=paper, lw=0.6, alpha=0.35, zorder=4)
        ax.add_patch(patch)
        node_patches[i] = patch
        rotation, ha = _label_angle(sum(arcs[i]) / 2)
        n = nodes[i]
        colour = c['atoms'].get(n['element'], c['text']) if n['side'] == 'ligand' else c['text']
        txt = ax.text(
            *_polar(sum(arcs[i]) / 2, _R + _BAND + 0.12), n['label'], rotation=rotation,
            rotation_mode='anchor', ha=ha, va='center', fontsize=9.8 * _font_scale(nodes),
            fontweight=c['weight'], color=colour, alpha=0.38, zorder=5,
        )
        node_texts[i] = txt

    # Header: clean two-row layout so title and live telemetry pill never collide
    fig.text(0.055, 0.962, movie_title, ha='left', va='center',
             fontsize=13.2, fontweight='bold', color=c['title'])
    fig.text(
        0.055, 0.930,
        f"Locked occupancy scaffold ({tl['total_traj_frames']} frames · contacts ≥ {min_occupancy:g}%)",
        ha='left', va='center', fontsize=8.5, color=c['muted'],
    )
    time_pill = fig.text(
        0.955, 0.961, '', ha='right', va='center', fontsize=9.4, fontweight='bold',
        color=c['title'],
        bbox=dict(boxstyle='round,pad=0.34', fc=hud_bg, ec=hud_edge, lw=1.1),
    )
    metrics_text = fig.text(
        0.955, 0.928, '', ha='right', va='center', fontsize=8.6, fontweight='bold',
        color=c['muted'],
    )

    # Bottom panel: synced contact timeline sparkline
    x_all = tl['x_all']
    total_all = tl['total_all']
    polar_all = tl['polar_all']
    ax_t.set_facecolor(paper)
    ax_t.fill_between(x_all, 0, total_all, color=accent_total, alpha=0.14, zorder=1)
    ax_t.plot(x_all, total_all, color=accent_total, lw=1.35, alpha=0.9, label='Total contacts', zorder=2)
    ax_t.plot(x_all, polar_all, color=accent_polar, lw=1.35, alpha=0.95, label='H-bonds + Water', zorder=3)
    y_max = max(4, int(round(float(total_all.max()) * 1.28)) + 2) if len(total_all) else 5
    ax_t.set_xlim(float(x_all[0]), float(x_all[-1]) if len(x_all) > 1 else float(x_all[0]) + 1.0)
    ax_t.set_ylim(0, y_max)
    ax_t.set_ylabel('Contacts', fontsize=8.5, color=c['text'])
    ax_t.set_xlabel('Frame / Pose' if tl['use_frame_axis'] else 'Simulation Time (ns)',
                    fontsize=8.5, color=c['text'], labelpad=3)
    ax_t.tick_params(colors=c['muted'], labelsize=7.8)
    ax_t.spines['top'].set_visible(False)
    ax_t.spines['right'].set_visible(False)
    ax_t.spines['left'].set_color(grid_col)
    ax_t.spines['bottom'].set_color(grid_col)
    ax_t.grid(axis='y', color=grid_col, lw=0.6)
    ax_t.legend(loc='upper right', frameon=False, fontsize=7.8, ncol=2, labelcolor=c['text'])

    playhead_line = ax_t.axvline(float(x_all[0]), color=playhead_col, lw=1.8, alpha=0.95, zorder=5)
    playhead_dot, = ax_t.plot([float(x_all[0])], [float(total_all[0])], 'o',
                              color=playhead_col, ms=6.2, mec=paper, mew=1.1, zorder=6)

    # Bottom interaction-type legend strip
    used = {ln['type'] for ln in links}
    legend_handles = [
        Patch(fc=type_colour(c, t), alpha=0.85, label=INTERACTION_STYLE[t][0])
        for t in INTERACTION_STYLE if t in used
    ]
    if legend_handles:
        fig.legend(
            handles=legend_handles, loc='lower center', bbox_to_anchor=(0.52, 0.012),
            ncol=min(len(legend_handles), 6), frameon=False, fontsize=8.2,
            handlelength=1.2, columnspacing=1.1, labelcolor=c['text'],
        )

    # ---- render each sampled frame with smooth contact trails ----
    active = tl['active']
    n_samp, n_links = active.shape
    last_seen = np.full(n_links, -999, dtype=int)
    trail_alphas = {0: (0.86, 0.75), 1: (0.28, 0.35), 2: (0.14, 0.22)}
    max_trail = max(0, int(trail_frames))

    frames_rgb = []
    fig.set_dpi(dpi)
    for t in range(n_samp):
        row = active[t]
        active_nodes = set()
        for k in range(n_links):
            if row[k]:
                last_seen[k] = t
                active_nodes.add(links[k]['ligand'])
                active_nodes.add(links[k]['residue'])
            age = t - last_seen[k]
            if age == 0:
                alpha, lw = trail_alphas[0]
            elif 0 < age <= max_trail:
                alpha, lw = trail_alphas.get(age, (max(0.08, 0.28 / age), 0.22))
            else:
                alpha, lw = 0.045, 0.15
            patch = ribbon_patches[k]
            patch.set_alpha(alpha)
            patch.set_linewidth(lw)
            patch.set_zorder(3 if age == 0 else 2)

        for i in node_patches:
            on = i in active_nodes
            node_patches[i].set_alpha(1.0 if on else 0.26)
            node_texts[i].set_alpha(1.0 if on else 0.34)

        x_now = float(tl['times'][t])
        tot_now = tl['total_sampled'][t]
        hb_now = tl['hbond_sampled'][t]
        fidx = tl['frame_idxs'][t]
        t_str = f"Frame {fidx} / {tl['total_traj_frames'] - 1}" if tl['use_frame_axis'] else (
            f"t = {x_now:.2f} ns  ·  Frame {fidx} / {tl['total_traj_frames'] - 1}"
        )
        score_str = (f"  ·  score {tl['score_sampled'][t]:+.1f}"
                     if tl['score_sampled'] and tl['score_sampled'][t] is not None else "")
        time_pill.set_text(t_str)
        metrics_text.set_text(f"{int(row.sum())} active ribbons  ·  {hb_now} H-bonds{score_str}")
        playhead_line.set_xdata([x_now, x_now])
        playhead_dot.set_data([x_now], [float(tot_now)])
        frames_rgb.append(_canvas_rgb(fig))

    plt.close(fig)
    os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)
    if ext == '.gif':
        _save_gif(frames_rgb, output_file, fps=fps)
    else:
        _save_mp4(frames_rgb, output_file, fps=fps)
    logger.info(f"Animated chord movie saved to {output_file} ({len(frames_rgb)} frames @ {fps} fps)")
    return output_file


def _render(nodes, links, output_file, theme, title, note, figsize, dpi, interactive, timeline=None):
    """Static figure and/or interactive page of one chord layout."""
    c = colours(theme)
    stem, ext = os.path.splitext(output_file)
    if interactive or ext.lower() == '.html':
        page = output_file if ext.lower() == '.html' else stem + '.html'
        _write_html(page, nodes, links, c, theme, title, note, timeline=timeline)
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
    s = _SVG_SCALE
    return 'M' + 'L'.join(f"{x * s:.2f},{-y * s:.2f}" for x, y in points) + 'Z'


def _write_html(path, nodes, links, c, theme, title, note, timeline=None):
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
                     f'stroke-width="0.2" fill-opacity="{ln["alpha"]:.2f}" data-base="{ln["alpha"]:.2f}" '
                     f'data-tip="{esc(ln["text"])}" '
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
                     f'stroke="{c["paper"]}" stroke-width="0.4" data-tip="{esc(tip)}" '
                     f'data-focus="{focus}"/>')
        rotation, ha = _label_angle(sum(arcs[i]) / 2)
        x, y = _polar(sum(arcs[i]) / 2, _R + _BAND + 0.12)
        sx, sy = x * _SVG_SCALE, -y * _SVG_SCALE
        colour = c['atoms'].get(n['element'], c['text']) if n['side'] == 'ligand' else c['text']
        parts.append(f'<text class="label n{i}" x="{sx:.2f}" y="{sy:.2f}" '
                     f'transform="rotate({-rotation:.2f} {sx:.2f} {sy:.2f})" '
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

    is_dark = c['paper'].lower() in ('#16181b', '#111111', '#000000', 'black')
    panel_bg = '#1f242b' if is_dark else '#f6f8fa'
    panel_border = '#343b45' if is_dark else '#dee2e6'
    accent = '#38bdf8' if is_dark else '#00A087'
    accent2 = '#60a5fa' if is_dark else '#3C5488'

    if timeline is not None:
        active = timeline['active']
        md_payload = {
            'frames': [''.join('1' if v else '0' for v in row) for row in active],
            'frameIds': timeline['frame_idxs'],
            'times': timeline['times'],
            'useFrameAxis': timeline['use_frame_axis'],
            'totalTrajFrames': timeline['total_traj_frames'],
            'total': timeline['total_sampled'],
            'polar': timeline['polar_sampled'],
            'hbonds': timeline['hbond_sampled'],
            'scores': timeline['score_sampled'],
            'links': [[ln['ligand'], ln['residue']] for ln in links],
            'nNodes': len(nodes),
        }
        md_json = json.dumps(md_payload, separators=(',', ':')).replace('</', '<\\/')
        player_html = _PLAYER_HTML.format(
            max_idx=max(0, len(md_payload['frames']) - 1),
            md_json=md_json,
        )
        extra_note = (f"{note} Use Play / Spacebar or drag the timeline sparkline to animate "
                      f"contacts frame-by-frame; hover any arc or ribbon; click legend chips to filter.")
    else:
        player_html = ''
        extra_note = f"{note} Hover an arc or a ribbon; click a legend entry to hide that type."

    lim_s = _extent(nodes) * _SVG_SCALE
    font_s = 0.052 * _font_scale(nodes) * _SVG_SCALE
    page = _PAGE.format(
        title=esc(title), paper=c['paper'], ink=c['title'], muted=c['muted'],
        panel_bg=panel_bg, panel_border=panel_border, accent=accent, accent2=accent2,
        weight=c['weight'], font=f"{font_s:.2f}",
        lim=f"{lim_s:.1f}", size=f"{2 * lim_s:.1f}", svg=''.join(parts),
        player_html=player_html, legend=legend, note=esc(extra_note),
        filename=esc(os.path.splitext(os.path.basename(path))[0]),
    )
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(page)
    return path


_PLAYER_HTML = """
<section id="player" aria-label="MD trajectory playback controls">
  <div class="player-top">
    <div class="mode-group">
      <button id="mode-anim" class="active" title="Watch contacts form and break across frames">Animate MD</button>
      <button id="mode-occ" title="Show overall trajectory occupancy summary">Occupancy</button>
    </div>
    <div class="transport">
      <button id="btn-prev" title="Previous frame (Left arrow)">&#9664;</button>
      <button id="btn-play" class="primary" title="Play / Pause (Space)">&#9208; Pause</button>
      <button id="btn-next" title="Next frame (Right arrow)">&#9654;</button>
      <select id="speed" title="Playback speed">
        <option value="0.5">0.5&times;</option>
        <option value="1" selected>1&times;</option>
        <option value="2">2&times;</option>
        <option value="4">4&times;</option>
      </select>
      <label class="toggle"><input id="ghost" type="checkbox" checked> Ghost</label>
    </div>
    <div id="hud"></div>
  </div>
  <div id="spark-wrap" title="Click or drag to scrub trajectory">
    <svg id="spark" viewBox="0 0 600 54" preserveAspectRatio="none"></svg>
  </div>
  <input id="scrubber" type="range" min="0" max="{max_idx}" value="0" step="1" aria-label="Frame scrubber">
</section>
<script id="md-data" type="application/json">{md_json}</script>
"""


_PAGE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<style>
  body {{ margin: 0; background: {paper}; color: {ink};
         font: 15px/1.4 "Helvetica Neue", Helvetica, Arial, sans-serif; }}
  main {{ max-width: 920px; margin: 0 auto; padding: 22px 16px 28px; text-align: center; }}
  h1 {{ font-size: 21px; font-weight: 600; margin: 0 0 6px; }}
  #chord {{ width: 100%; max-width: 780px; height: auto; display: block; margin: 0 auto; }}
  #chord text {{ font-size: {font}px; font-weight: {weight}; cursor: default; transition: opacity .16s ease; }}
  .chord, .node {{ transition: opacity .16s ease, fill-opacity .16s ease; cursor: pointer; }}
  #chord.anim .chord.live {{ fill-opacity: .88 !important; stroke-width: .45; }}
  #chord.anim .chord.trail {{ fill-opacity: .24 !important; stroke-width: .2; }}
  #chord.anim .chord.idle {{ fill-opacity: .045 !important; stroke-opacity: .08; }}
  #chord.anim.no-ghost .chord.idle {{ fill-opacity: 0 !important; stroke-opacity: 0; pointer-events: none; }}
  #chord.anim .node.dim {{ opacity: .24; }}
  #chord.anim .label.dim {{ opacity: .34; }}
  #chord.focus .chord {{ opacity: .07; }}
  #chord.focus .node, #chord.focus .label {{ opacity: .28; }}
  #chord.focus .on {{ opacity: 1 !important; }}
  #chord.focus .chord.on {{ fill-opacity: .92 !important; }}
  .chord.off {{ display: none !important; }}
  #player {{ max-width: 780px; margin: 8px auto 12px; padding: 10px 14px 12px;
             background: {panel_bg}; border: 1px solid {panel_border}; border-radius: 12px; }}
  .player-top {{ display: flex; flex-wrap: wrap; align-items: center; justify-content: space-between;
                 gap: 8px; margin-bottom: 8px; }}
  .mode-group, .transport {{ display: flex; align-items: center; gap: 5px; }}
  #player button, #player select {{ font: inherit; font-size: 12.5px; color: {ink};
      background: transparent; border: 1px solid {panel_border}; border-radius: 8px;
      padding: 4px 10px; cursor: pointer; }}
  #player button.active, #player button.primary {{ background: {accent}; color: #fff;
      border-color: {accent}; font-weight: 600; }}
  #player .toggle {{ font-size: 12.5px; color: {muted}; display: flex; align-items: center;
      gap: 4px; margin-left: 4px; cursor: pointer; user-select: none; }}
  #hud {{ font-size: 12.5px; font-weight: 600; color: {ink}; font-variant-numeric: tabular-nums; }}
  #spark-wrap {{ position: relative; width: 100%; height: 54px; cursor: ew-resize; user-select: none; }}
  #spark {{ width: 100%; height: 100%; display: block; }}
  #scrubber {{ width: 100%; margin: 4px 0 0; accent-color: {accent}; cursor: pointer; }}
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
         font-size: 13px; text-align: left; z-index: 20; }}
</style></head>
<body><main>
<h1>{title}</h1>
<svg id="chord" xmlns="http://www.w3.org/2000/svg" viewBox="-{lim} -{lim} {size} {size}"
     role="img" aria-label="{title}"><rect x="-{lim}" y="-{lim}" width="{size}" height="{size}"
     fill="{paper}"/>{svg}</svg>
{player_html}
<div id="legend">{legend}</div>
<p>{note}</p>
<div id="tools"><button id="svg-out">Download SVG</button>
<button id="png-out">Download PNG</button></div>
</main>
<div id="tip"></div>
<script>
const svg = document.getElementById('chord'), tip = document.getElementById('tip');
function clearHover() {{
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
    let text = el.dataset.tip;
    if (svg.classList.contains('anim') && el.classList.contains('chord')) {{
      text += el.classList.contains('live') ? ' · [ACTIVE]' : ' · [inactive]';
    }}
    tip.textContent = text;
    tip.style.display = 'block';
    tip.style.left = Math.min(ev.clientX + 14, innerWidth - tip.offsetWidth - 8) + 'px';
    tip.style.top = Math.min(ev.clientY + 14, innerHeight - tip.offsetHeight - 8) + 'px';
  }});
  el.addEventListener('mouseleave', clearHover);
}});
document.querySelectorAll('#legend button').forEach(b => b.addEventListener('click', () => {{
  b.classList.toggle('hidden');
  svg.querySelectorAll('.t-' + b.dataset.type).forEach(e => e.classList.toggle('off'));
}}));

const mdEl = document.getElementById('md-data');
let mdMode = 'occ', mdIdx = 0, mdData = null;
if (mdEl) {{
  mdData = JSON.parse(mdEl.textContent);
  const N = mdData.frames.length;
  const chords = mdData.links.map((_, k) => document.getElementById('c' + k));
  const nodes = Array.from({{length: mdData.nNodes}}, (_, i) => svg.querySelector('.node.n' + i));
  const labels = Array.from({{length: mdData.nNodes}}, (_, i) => svg.querySelector('.label.n' + i));
  const scrubber = document.getElementById('scrubber');
  const hud = document.getElementById('hud');
  const btnPlay = document.getElementById('btn-play');
  const btnAnim = document.getElementById('mode-anim');
  const btnOcc = document.getElementById('mode-occ');
  const speedSel = document.getElementById('speed');
  const ghostChk = document.getElementById('ghost');
  const spark = document.getElementById('spark');
  let playing = N > 1, lastTick = 0, rafId = 0;

  // Build inline SVG sparkline of total + polar contacts
  const W = 600, H = 54, pad = 4;
  const yMax = Math.max(3, ...mdData.total) + 1;
  const xAt = i => N > 1 ? (i / (N - 1)) * W : W / 2;
  const yAt = v => H - pad - (v / yMax) * (H - 2 * pad);
  const ptsTot = mdData.total.map((v, i) => `${{xAt(i).toFixed(1)}},${{yAt(v).toFixed(1)}}`).join(' ');
  const ptsPol = mdData.polar.map((v, i) => `${{xAt(i).toFixed(1)}},${{yAt(v).toFixed(1)}}`).join(' ');
  const area = `0,${{H - pad}} ${{ptsTot}} ${{W}},${{H - pad}}`;
  spark.innerHTML =
    `<polygon points="${{area}}" fill="{accent2}" fill-opacity="0.14"/>` +
    `<polyline points="${{ptsTot}}" fill="none" stroke="{accent2}" stroke-width="1.6"/>` +
    `<polyline points="${{ptsPol}}" fill="none" stroke="{accent}" stroke-width="1.6"/>` +
    `<line id="playhead" x1="0" y1="0" x2="0" y2="${{H}}" stroke="#E64B35" stroke-width="2"/>` +
    `<circle id="playdot" cx="0" cy="${{yAt(mdData.total[0]).toFixed(1)}}" r="3.6" fill="#E64B35"/>`;
  const playhead = document.getElementById('playhead');
  const playdot = document.getElementById('playdot');

  function applyFrame(idx) {{
    mdIdx = ((idx % N) + N) % N;
    scrubber.value = mdIdx;
    const bits = mdData.frames[mdIdx];
    const prev = mdIdx > 0 ? mdData.frames[mdIdx - 1] : null;
    const activeNodes = new Uint8Array(mdData.nNodes);
    let activeCount = 0;
    for (let k = 0; k < chords.length; k++) {{
      const ch = chords[k];
      if (!ch) continue;
      const on = bits[k] === '1';
      const trail = !on && prev && prev[k] === '1';
      ch.classList.toggle('live', on);
      ch.classList.toggle('trail', trail);
      ch.classList.toggle('idle', !on && !trail);
      if (on) {{
        activeCount++;
        activeNodes[mdData.links[k][0]] = 1;
        activeNodes[mdData.links[k][1]] = 1;
      }}
    }}
    for (let i = 0; i < mdData.nNodes; i++) {{
      const dim = !activeNodes[i];
      if (nodes[i]) nodes[i].classList.toggle('dim', dim);
      if (labels[i]) labels[i].classList.toggle('dim', dim);
    }}
    const px = xAt(mdIdx).toFixed(1);
    playhead.setAttribute('x1', px); playhead.setAttribute('x2', px);
    playdot.setAttribute('cx', px);
    playdot.setAttribute('cy', yAt(mdData.total[mdIdx]).toFixed(1));
    const fId = mdData.frameIds[mdIdx];
    const tLabel = mdData.useFrameAxis
      ? `Frame ${{fId}}/${{mdData.totalTrajFrames - 1}}`
      : `t = ${{mdData.times[mdIdx].toFixed(2)}} ns · Frame ${{fId}}/${{mdData.totalTrajFrames - 1}}`;
    const sc = mdData.scores && mdData.scores[mdIdx] !== null
      ? ` · score ${{mdData.scores[mdIdx] >= 0 ? '+' : ''}}${{mdData.scores[mdIdx].toFixed(1)}}` : '';
    hud.textContent = `${{tLabel}} · ${{activeCount}} ribbons · ${{mdData.hbonds[mdIdx]}} H-bonds${{sc}}`;
  }}

  function setMode(mode) {{
    mdMode = mode;
    const isAnim = mode === 'anim';
    svg.classList.toggle('anim', isAnim);
    btnAnim.classList.toggle('active', isAnim);
    btnOcc.classList.toggle('active', !isAnim);
    if (isAnim) {{
      applyFrame(mdIdx);
    }} else {{
      playing = false; updatePlayBtn();
      chords.forEach(c => c && c.classList.remove('live', 'trail', 'idle'));
      nodes.forEach(n => n && n.classList.remove('dim'));
      labels.forEach(l => l && l.classList.remove('dim'));
      hud.textContent = `Aggregate occupancy across ${{mdData.totalTrajFrames}} frames`;
    }}
  }}
  function updatePlayBtn() {{ btnPlay.innerHTML = playing ? '&#9208; Pause' : '&#9654; Play'; }}
  function tick(ts) {{
    rafId = requestAnimationFrame(tick);
    if (!playing || mdMode !== 'anim') return;
    const msPerFrame = 100 / parseFloat(speedSel.value || '1');
    if (ts - lastTick >= msPerFrame) {{
      lastTick = ts;
      applyFrame(mdIdx + 1);
    }}
  }}

  btnAnim.onclick = () => setMode('anim');
  btnOcc.onclick = () => setMode('occ');
  btnPlay.onclick = () => {{
    if (mdMode !== 'anim') setMode('anim');
    playing = !playing; updatePlayBtn();
  }};
  document.getElementById('btn-prev').onclick = () => {{
    if (mdMode !== 'anim') setMode('anim');
    playing = false; updatePlayBtn(); applyFrame(mdIdx - 1);
  }};
  document.getElementById('btn-next').onclick = () => {{
    if (mdMode !== 'anim') setMode('anim');
    playing = false; updatePlayBtn(); applyFrame(mdIdx + 1);
  }};
  ghostChk.onchange = () => svg.classList.toggle('no-ghost', !ghostChk.checked);
  scrubber.oninput = () => {{
    if (mdMode !== 'anim') setMode('anim');
    playing = false; updatePlayBtn(); applyFrame(parseInt(scrubber.value, 10));
  }};
  const scrubAt = ev => {{
    const r = spark.getBoundingClientRect();
    const frac = Math.max(0, Math.min(1, (ev.clientX - r.left) / Math.max(1, r.width)));
    if (mdMode !== 'anim') setMode('anim');
    playing = false; updatePlayBtn();
    applyFrame(Math.round(frac * Math.max(0, N - 1)));
  }};
  let dragging = false;
  spark.addEventListener('pointerdown', ev => {{ dragging = true; spark.setPointerCapture(ev.pointerId); scrubAt(ev); }});
  spark.addEventListener('pointermove', ev => {{ if (dragging) scrubAt(ev); }});
  spark.addEventListener('pointerup', () => {{ dragging = false; }});
  document.addEventListener('keydown', ev => {{
    if (ev.target.tagName === 'INPUT' || ev.target.tagName === 'SELECT') return;
    if (ev.code === 'Space') {{ ev.preventDefault(); btnPlay.click(); }}
    else if (ev.code === 'ArrowLeft') document.getElementById('btn-prev').click();
    else if (ev.code === 'ArrowRight') document.getElementById('btn-next').click();
  }});

  setMode('anim');
  updatePlayBtn();
  rafId = requestAnimationFrame(tick);
}}

function source() {{
  clearHover();
  const copy = svg.cloneNode(true);
  copy.querySelectorAll('.off').forEach(e => e.remove());
  if (svg.classList.contains('anim')) {{
    const noGhost = svg.classList.contains('no-ghost');
    copy.querySelectorAll('.chord').forEach(ch => {{
      if (ch.classList.contains('live')) {{ ch.setAttribute('fill-opacity', '0.88'); ch.setAttribute('stroke-width', '0.45'); }}
      else if (ch.classList.contains('trail')) {{ ch.setAttribute('fill-opacity', '0.24'); }}
      else if (noGhost) {{ ch.remove(); }}
      else {{ ch.setAttribute('fill-opacity', '0.045'); ch.setAttribute('stroke-opacity', '0.08'); }}
    }});
    copy.querySelectorAll('.node.dim').forEach(n => n.setAttribute('opacity', '0.24'));
    copy.querySelectorAll('.label.dim').forEach(l => l.setAttribute('opacity', '0.34'));
  }}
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
