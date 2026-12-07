"""
Pocket globe: the whole binding pocket as one equal-area map.

Stand at the centre of the ligand and look out in every direction.  Each
direction is drawn on a Hammer (equal-area) projection, so the whole pocket
- including the side hidden behind the ligand in any 2D or 3D view - is on
one page:

* the background shows how far away the pocket wall is in that direction,
  and directions with no protein in the way are open to solvent;
* every protein atom lining the pocket is a dot, coloured by residue type;
* the ligand's atoms are drawn where they point, and each interaction is an
  arc from the ligand atom to the protein atom it contacts.

Longitude 0 is the ligand's long axis; latitude +90 is the normal of the
ligand's best plane.
"""
import math

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import matplotlib.patheffects as path_effects
from Bio.PDB import NeighborSearch

from .diagram import INTERACTION_STYLE, _PRIORITY, _RESIDUE_CLASS, _OTHER_RESIDUE, _element
from .figure_parts import colours, default_title, save, type_colour
from .render_3d import _STICK_COLOURS

_RAY_RADIUS = 1.8          # A: an atom within this distance of a ray blocks it
_REACH = 16.0              # A: rays are followed this far from the ligand centre


def _frame(xyz):
    """Rows: ligand long axis, short axis, normal of its best plane."""
    if len(xyz) < 3:
        return np.eye(3)
    _, vectors = np.linalg.eigh(np.cov((xyz - xyz.mean(axis=0)).T))
    frame = vectors[:, ::-1].T
    if np.linalg.det(frame) < 0:
        frame[2] *= -1
    return frame


def _lonlat(local):
    """Unit vectors (n, 3) in the ligand frame -> (lon, lat) in radians."""
    local = local / np.linalg.norm(local, axis=1, keepdims=True)
    return np.arctan2(local[:, 1], local[:, 0]), np.arcsin(np.clip(local[:, 2], -1, 1))


def _arc(u, v, n=40):
    """Points along the great circle from unit vector u to v."""
    omega = math.acos(float(np.clip(np.dot(u, v), -1, 1)))
    if omega < 1e-6:
        return np.array([u, v])
    t = np.linspace(0, 1, n)[:, None]
    return (np.sin((1 - t) * omega) * u + np.sin(t * omega) * v) / math.sin(omega)


def _plot_lonlat(ax, local_points, **style):
    """Plot a path given in the ligand frame, split where it crosses the
    edge of the map so no line runs across the whole figure."""
    lon, lat = _lonlat(local_points)
    breaks = np.where(np.abs(np.diff(lon)) > math.pi)[0] + 1
    for seg_lon, seg_lat in zip(np.split(lon, breaks), np.split(lat, breaks)):
        if len(seg_lon) > 1:
            ax.plot(seg_lon, seg_lat, **style)


def wall_distance_map(mapper, n_lon=240, n_lat=120):
    """
    Distance from the ligand centre to the pocket wall in every direction.

    Returns (lon_edges, lat_edges, distance, frame, centre) where distance is
    an (n_lat, n_lon) array in A and NaN where the direction is open to
    solvent (no protein atom within ``_REACH``).
    """
    heavy = [a for a in mapper.ligand_atoms if _element(a) != 'H'] or list(mapper.ligand_atoms)
    xyz = np.array([a.coord for a in heavy], dtype=float)
    centre, frame = xyz.mean(axis=0), _frame(xyz)
    protein = np.array([a.coord for a in mapper.protein_atoms if _element(a) != 'H'], dtype=float)
    protein = protein[np.linalg.norm(protein - centre, axis=1) < _REACH + _RAY_RADIUS] - centre

    lon_edges = np.linspace(-math.pi, math.pi, n_lon + 1)
    lat_edges = np.linspace(-math.pi / 2, math.pi / 2, n_lat + 1)
    lon_c, lat_c = np.meshgrid((lon_edges[:-1] + lon_edges[1:]) / 2,
                               (lat_edges[:-1] + lat_edges[1:]) / 2)
    local = np.stack([np.cos(lat_c) * np.cos(lon_c), np.cos(lat_c) * np.sin(lon_c),
                      np.sin(lat_c)], axis=-1).reshape(-1, 3)
    directions = local @ frame                                  # back to world axes
    distance = np.full(len(directions), np.nan)
    for start in range(0, len(directions), 2000):
        d = directions[start:start + 2000]
        along = d @ protein.T                                   # (rays, atoms)
        perp2 = (protein ** 2).sum(axis=1)[None, :] - along ** 2
        hit = (along > 0) & (perp2 < _RAY_RADIUS ** 2) & (along < _REACH)
        first = np.where(hit, along, np.inf).min(axis=1)
        distance[start:start + 2000] = np.where(np.isfinite(first), first, np.nan)
    return lon_edges, lat_edges, distance.reshape(lat_c.shape), frame, centre


def draw_pocket_globe(mapper, output_file='pocket_globe.png', figsize=(12, 9.3), dpi=300,
                      title=None, pocket_radius=4.5, label_residues=True, theme=None):
    """
    Draw the pocket globe (see module docstring).

    Parameters
    ----------
    mapper : HybridProtLigMapper
        A mapper on which ``detect_interactions()`` has been run.
    pocket_radius : float
        Protein atoms within this distance (A) of a ligand atom line the
        pocket and are drawn as dots.
    theme : dict, optional
        Colour scheme (see ``pandamap.colorschemes``).

    Returns the path written.
    """
    theme = theme or {}
    c = colours(theme)
    sticks = {**_STICK_COLOURS, **theme.get('stick_colours', {})}
    lon_edges, lat_edges, distance, frame, centre = wall_distance_map(mapper)
    to_local = lambda xyz: (np.atleast_2d(xyz) - centre) @ frame.T

    paper, ink = np.array(to_rgb(c['paper'])), np.array(to_rgb(c['ink']))
    wall_cmap = LinearSegmentedColormap.from_list(
        'wall', [tuple(0.55 * ink + 0.45 * paper), tuple(0.08 * ink + 0.92 * paper)])
    sea = tuple(0.35 * np.array(to_rgb(theme.get('solvent_edge', '#3b9ad9'))) + 0.65 * paper)

    fig = plt.figure(figsize=figsize, facecolor=c['paper'])
    ax = fig.add_subplot(projection='hammer')
    ax.set_anchor('N')                       # spare height goes below the map, for the colour bar
    ax.set_facecolor(c['paper'])
    reach = np.nanmax(distance) if np.isfinite(distance).any() else _REACH
    mesh = ax.pcolormesh(lon_edges, lat_edges, np.ma.masked_invalid(distance), cmap=wall_cmap,
                         vmin=0, vmax=max(6.0, reach), shading='flat', zorder=0,
                         rasterized=True)
    ax.pcolormesh(lon_edges, lat_edges, np.ma.masked_where(~np.isnan(distance), np.ones_like(distance)),
                  cmap=ListedColormap([sea]), shading='flat', zorder=0, rasterized=True)
    ax.grid(True, color=c['muted'], alpha=0.35, lw=0.5)
    ax.set_xticklabels([])
    ax.set_yticklabels([])
    for spine in ax.spines.values():
        spine.set_edgecolor(c['muted'])

    # ---- pocket-lining atoms ----------------------------------------------------
    lig_heavy = [a for a in mapper.ligand_atoms if _element(a) != 'H'] or list(mapper.ligand_atoms)
    protein_heavy = [a for a in mapper.protein_atoms if _element(a) != 'H']
    ns = NeighborSearch(protein_heavy) if protein_heavy else None
    lining = {}
    for la in lig_heavy:
        for pa in (ns.search(la.coord, pocket_radius) if ns else []):
            d = la - pa
            if id(pa) not in lining or d < lining[id(pa)][1]:
                lining[id(pa)] = (pa, d)
    classes = []
    if lining:
        atoms, dists = zip(*lining.values())
        lon, lat = _lonlat(to_local(np.array([a.coord for a in atoms])))
        cols = []
        for a in atoms:
            label, _ = _RESIDUE_CLASS.get(a.get_parent().resname.strip(), _OTHER_RESIDUE)
            cols.append(sticks[label])
            if label not in classes:
                classes.append(label)
        sizes = 14 + 46 * np.clip((pocket_radius - np.array(dists)) / (pocket_radius - 2.5), 0, 1)
        ax.scatter(lon, lat, s=sizes, c=cols, alpha=0.75, linewidths=0.4,
                   edgecolors=c['paper'], zorder=3)

    # ---- ligand atoms where they point -------------------------------------------
    lig_local = to_local(np.array([a.coord for a in lig_heavy]))
    away = np.linalg.norm(lig_local, axis=1) > 1.0         # atoms at the centre point nowhere
    halo = [path_effects.withStroke(linewidth=2.4, foreground=c['paper'])]
    for a, v, ok in zip(lig_heavy, lig_local, away):
        if not ok:
            continue
        lo, la_ = _lonlat(v[None])
        element = _element(a)
        colour = c['atoms'].get(element, c['ink'])
        ax.scatter(lo, la_, s=22, marker='D', color=colour, edgecolors=c['paper'],
                   linewidths=0.6, zorder=5)
        if element != 'C':
            ax.text(lo[0], la_[0] + 0.07, element.capitalize(), ha='center', va='bottom',
                    fontsize=8, fontweight='bold', color=colour, zorder=6, path_effects=halo)

    # ---- interactions as arcs ---------------------------------------------------
    used, residue_dirs = [], {}
    for itype in sorted(mapper.interactions, key=lambda t: -_PRIORITY.get(t, 99)):
        for contact in mapper.interactions[itype]:
            pa, la = contact.get('protein_atom'), contact.get('ligand_atom')
            if pa is None or la is None:
                continue
            u, v = to_local(la.coord)[0], to_local(pa.coord)[0]
            if np.linalg.norm(u) < 1.0:
                u = v                                   # central ligand atom: dot only
            u, v = u / np.linalg.norm(u), v / np.linalg.norm(v)
            colour = type_colour(c, itype)
            style = INTERACTION_STYLE.get(itype, (itype, colour, '-', '?'))
            _plot_lonlat(ax, _arc(u, v), color=colour, ls=style[2], lw=1.8, zorder=4)
            lo, la_ = _lonlat(v[None])
            ax.scatter(lo, la_, s=70, facecolors='none', edgecolors=colour, linewidths=1.8,
                       zorder=6)
            res = contact['protein_residue']
            residue_dirs.setdefault((res.get_parent().id, res.id[1], res.resname.strip()),
                                    []).append(v)
            if itype not in used:
                used.append(itype)

    if label_residues:
        multi_chain = len({k[0] for k in residue_dirs}) > 1
        for (chain, num, name), dirs in residue_dirs.items():
            lo, la_ = _lonlat(np.mean(dirs, axis=0)[None])
            text = f"{name} {num}" + (f" {chain}" if multi_chain else "")
            ha = 'left' if lo[0] < -2.5 else 'right' if lo[0] > 2.5 else 'center'
            ax.text(lo[0], la_[0] - 0.09, text, ha=ha, va='top', fontsize=9,
                    fontweight=c['weight'], color=c['text'], zorder=7, path_effects=halo)

    # ---- legend, colour bar and note --------------------------------------------
    handles = [Line2D([0], [0], color=type_colour(c, t), ls=INTERACTION_STYLE[t][2], lw=2,
                      label=INTERACTION_STYLE[t][0])
               for t in INTERACTION_STYLE if t in used]
    handles += [Line2D([0], [0], marker='o', ls='', ms=8, mfc=sticks[label], mec=c['paper'],
                       alpha=0.8, label=label.replace('residue', 'atom'))
                for label in sticks if label in classes]
    handles += [Line2D([0], [0], marker='D', ls='', ms=6, mfc=c['ink'], mec=c['paper'],
                       label='Ligand atom (direction)'),
                Patch(fc=sea, ec=c['muted'], lw=0.5, label='Open to solvent')]
    weights = np.cos((lat_edges[:-1] + lat_edges[1:]) / 2)[:, None] * np.ones_like(distance)
    open_share = float((weights * np.isnan(distance)).sum() / weights.sum())
    def colour_bar(fig, ax):
        ax.apply_aspect()
        inch = 1 / fig.get_figheight()
        cax = fig.add_axes([0.38, ax.get_position().y0 - 0.32 * inch, 0.24, 0.13 * inch])
        bar = fig.colorbar(mesh, cax=cax, orientation='horizontal')
        bar.set_label('Distance from ligand centre to pocket wall (Å)', fontsize=9,
                      color=c['title'])
        bar.ax.tick_params(labelsize=8, colors=c['title'])
        bar.outline.set_edgecolor(c['muted'])

    note = (f"Equal-area (Hammer) view of the pocket from the ligand centre; 0° longitude is "
            f"the ligand's long axis. Open to solvent: {open_share:.0%} of directions.")
    out = save(fig, ax, output_file, dpi, title or default_title(mapper, 'Pocket globe'),
               handles, c, note=note, on_layout=colour_bar)
    return out
