"""
Two ligand-centred maps of the contacts.

* Pocket contour map (``draw_contour_map``): in the style of MOE's ligand
  interaction diagram.  A dotted contour traces the ligand's outline, blue
  halos show how exposed each ligand atom is to solvent, residues are discs
  (acidic red rim, basic blue rim) and hydrogen bonds are arrows from donor
  to acceptor (blue: backbone, green: side chain).
* Pharmacophore feature map (``draw_pharmacophore_map``): what each part of
  the ligand does, in the style of LigandScout.  H-bond donor and acceptor
  arrows, hydrophobic spheres, aromatic rings, charge centres, water, halogen
  and metal sites, each labelled with the residues involved.
"""

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch, Patch

from Bio.PDB import NeighborSearch

from .diagram import INTERACTION_STYLE, _element
from .figure_parts import (colours, contact_list, default_title, draw_ligand, ligand_drawing,
                           place_residues, protein_donates, residue_fill, residue_label, save,
                           type_colour)

BACKBONE = {'N', 'O', 'C', 'CA', 'OXT'}
HBOND_TYPES = ('hydrogen_bonds', 'water_bridges')
_RIM = {'Negative residue': ('#e03131', 2.6), 'Positive residue': ('#1c7ed6', 2.6)}


def _multi_chain(contacts):
    return len({c['residue'].get_parent().id for c in contacts}) > 1


def _figure(c, figsize):
    fig, ax = plt.subplots(figsize=figsize, facecolor=c['paper'])
    ax.set_facecolor(c['paper'])
    ax.set_aspect('equal')
    ax.axis('off')
    return fig, ax


def draw_contour_map(mapper, output_file='contour_map.png', figsize=(11, 11.6), dpi=300,
                     title=None, theme=None):
    """
    Pocket contour map of an analysed mapper (see module docstring).
    Returns the path written.
    """
    c = colours(theme)
    drawing = ligand_drawing(mapper.ligand_atoms)
    pts, heavy = drawing['pts'], drawing['heavy']
    contacts = contact_list(mapper, drawing)
    fig, ax = _figure(c, figsize)

    # ligand outline: an iso-line of a smooth field around the drawn atoms
    lo, hi = pts.min(axis=0) - 2.5, pts.max(axis=0) + 2.5
    X, Y = np.meshgrid(np.linspace(lo[0], hi[0], 300), np.linspace(lo[1], hi[1], 300))
    field = sum(np.exp(-((X - x) ** 2 + (Y - y) ** 2) / (2 * 1.1 ** 2)) for x, y in pts)
    ax.contour(X, Y, field, levels=[0.16], colors=c['muted'], linestyles=[(0, (1, 2.5))],
               linewidths=1.6)
    # solvent exposure: few protein heavy atoms within 4.5 A = exposed
    protein = [a for a in mapper.protein_atoms if _element(a) != 'H']
    if protein:
        ns = NeighborSearch(protein)
        for p, atom in zip(pts, heavy):
            exposure = max(0.0, 1 - len(ns.search(atom.coord, 4.5)) / 14)
            if exposure > 0.05:
                ax.add_patch(Circle(p, 0.35 + exposure, fc='#74c0fc', ec='none', alpha=0.4,
                                    zorder=0))
    draw_ligand(ax, drawing, c, 0.95)

    # residue discs, pushed outward from the ligand along their contacts' direction
    multi = _multi_chain(contacts)
    by_id = {id(x['residue']): x['residue'] for x in contacts}
    centre = place_residues(contacts, pts)
    for r, xy in centre.items():
        res = by_id[r]
        cls, fill = residue_fill(c, res.resname.strip())
        rim, lw = _RIM.get(cls, (c['edge'], 1.2))
        ax.add_patch(Circle(xy, 0.85, fc=fill, ec=rim, lw=lw, zorder=6))
        ax.text(*xy, residue_label(res, multi).title().replace(' ', '\n', 1), ha='center',
                va='center', fontsize=9.5 if not multi else 8, fontweight=c['weight'],
                color=c['text'], zorder=7, linespacing=0.95)

    used = []
    for x in contacts:
        xy = centre[id(x['residue'])]
        d = x['target'] - xy
        d = d / (np.linalg.norm(d) or 1.0)
        start, end = xy + d * 0.88, x['target'] - d * 0.3
        if x['type'] in HBOND_TYPES:
            backbone = x['protein_atom'] is not None and x['protein_atom'].get_name() in BACKBONE
            colour = '#1c7ed6' if backbone else '#2b8a3e'
            a, b = (start, end) if protein_donates(mapper, x['residue'], x['protein_atom']) \
                else (end, start)
            ax.add_patch(FancyArrowPatch(a, b, arrowstyle='-|>', mutation_scale=14, color=colour,
                                         lw=1.6, ls=(0, (4, 2)), zorder=4))
            if x['type'] == 'water_bridges':
                mid = (start + end) / 2
                ax.add_patch(Circle(mid, 0.4, fc=c['paper'], ec='#1c7ed6', lw=1.2, zorder=5))
                ax.text(*mid, r'H$_2$O', ha='center', va='center', fontsize=7.5,
                        fontweight='bold', color=c['text'], zorder=6)
            key = ('backbone' if backbone else 'side chain', colour)
        else:
            colour = type_colour(c, x['type'])
            ax.plot(*zip(start, end), color=colour, ls=(0, (1, 2)), lw=1.8, zorder=4)
            if x['ring']:
                ax.plot(*x['target'], marker='o', ms=6, color=colour, zorder=4)
            key = (x['type'], colour)
        if key not in used:
            used.append(key)

    if not contacts:
        ax.text(0, -4.6, 'No interactions detected', ha='center', fontsize=12, color=c['muted'])
    lim = max([9.0] + [float(np.abs(v).max()) + 1.3 for v in centre.values()])
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)

    handles = []
    for key, colour in used:
        if key in ('backbone', 'side chain'):
            handles.append(Line2D([], [], color=colour, ls='--', marker='>', ms=6,
                                  label=f'{key} H-bond'))
        else:
            handles.append(Line2D([], [], color=colour, ls=':', lw=2,
                                  label=INTERACTION_STYLE.get(key, (key,))[0]))
    classes = list(dict.fromkeys(residue_fill(c, x['residue'].resname.strip()) for x in contacts))
    handles += [Patch(fc=fill, ec=_RIM.get(cls, (c['edge'], 1.2))[0],
                      lw=_RIM.get(cls, (c['edge'], 1.2))[1], label=cls) for cls, fill in classes]
    handles += [Patch(fc='#74c0fc', alpha=0.4, label='ligand exposed to solvent'),
                Line2D([], [], color=c['muted'], ls=':', lw=2, label='ligand outline')]
    return save(fig, ax, output_file, dpi, title or default_title(mapper, 'Pocket contour map'),
                handles, c, ncol=4)


# pharmacophore feature of each interaction type: (feature, colour)
_FEATURE = {
    'hydrophobic': ('hydrophobic', '#f08c00'), 'alkyl_pi': ('hydrophobic', '#f08c00'),
    'carbon_pi': ('hydrophobic', '#f08c00'),
    'pi_pi_stacking': ('aromatic', '#7048e8'), 'pi_cation': ('aromatic', '#7048e8'),
    'cation_pi': ('aromatic', '#7048e8'), 'donor_pi': ('aromatic', '#7048e8'),
    'amide_pi': ('aromatic', '#7048e8'),
    'halogen_bonds': ('halogen bond', '#0c8599'), 'metal_coordination': ('metal', '#b8860b'),
    'covalent': ('covalent', '#212529'), 'repulsion': ('repulsion', '#e03131'),
}


def _repel(labels, steps=300):
    """Push label boxes apart; the side is decided with the anchors too, so
    labels keep the order of the features they belong to."""
    size = [np.array([1.45, 0.42 * text.count('\n') + 0.5]) for _, _, text in labels]
    for _ in range(steps):
        moved = False
        for i in range(len(labels)):
            for j in range(i + 1, len(labels)):
                d = labels[i][1] - labels[j][1]
                need = (size[i] + size[j]) / 2 - np.abs(d)
                if (need > 0).all():
                    axis = int(np.argmin(need / (size[i] + size[j]))) if d.any() else 1
                    side = d[axis] + 0.3 * (labels[i][0][axis] - labels[j][0][axis])
                    push = np.zeros(2)
                    push[axis] = (need[axis] / 2 + 0.02) * (1 if side >= 0 else -1)
                    labels[i][1] += push
                    labels[j][1] -= push
                    moved = True
        if not moved:
            break


def draw_pharmacophore_map(mapper, output_file='pharmacophore_map.png', figsize=(11, 10.4),
                           dpi=300, title=None, theme=None):
    """
    Pharmacophore feature map of an analysed mapper (see module docstring).
    Returns the path written.
    """
    c = colours(theme)
    drawing = ligand_drawing(mapper.ligand_atoms)
    pts, neighbours = drawing['pts'], drawing['layout']['neighbours']
    contacts = contact_list(mapper, drawing)
    multi = _multi_chain(contacts)
    fig, ax = _figure(c, figsize)
    draw_ligand(ax, drawing, dict(c, ink=c['muted']), 0.95)
    centroid = pts.mean(axis=0)

    groups = {}                                   # (site, type) -> contacts
    for x in contacts:
        groups.setdefault((x['ring'] or x['i'], x['type']), []).append(x)
    sites, used = {}, []                          # site -> [anchor, label point, residues]
    for (where, itype), group in groups.items():
        if isinstance(where, tuple):
            xy = pts[list(where)].mean(axis=0)
            out = xy - centroid
        else:
            xy = pts[where]
            out = xy - (pts[neighbours[where]].mean(axis=0) if neighbours[where] else centroid)
        out = out / (np.linalg.norm(out) or 1.0)
        if itype in HBOND_TYPES:
            lig_atom = drawing['heavy'][group[0]['i']]
            chg_info = getattr(mapper, 'ligand_charges', {}).get(id(lig_atom))
            if chg_info and chg_info.get('charge', 0) > 0 and chg_info.get('h_count', 0) > 0:
                donor = False  # Protonated amine (NH2+/NH3+/NH+) is strictly an H-bond donor
            else:
                donor = any(protein_donates(mapper, x['residue'], x['protein_atom']) for x in group)
            colour = '#e03131' if donor else '#2f9e44'          # ligand acceptor red, donor green
            feature = 'H-bond acceptor' if donor else 'H-bond donor'
            tip, tail = xy + out * 0.45, xy + out * 2.1
            a, b = (tail, tip) if donor else (tip, tail)
            ax.add_patch(FancyArrowPatch(a, b, arrowstyle='simple,head_width=0.9,head_length=0.9',
                                         mutation_scale=14, color=colour, alpha=0.85, zorder=4))
            if itype == 'water_bridges':
                ax.add_patch(Circle(tail + out * 0.45, 0.38, fc='#d0ebff', ec='#1971c2', zorder=5))
                ax.text(*(tail + out * 0.45), 'W', ha='center', va='center', fontsize=8,
                        color='#1971c2', fontweight='bold', zorder=6)
                used.append(('water-mediated', '#1971c2'))
            label_at = tail + out * (1.3 if itype == 'water_bridges' else 0.8)
        elif itype in ('ionic', 'salt_bridge', 'attractive_charge', 'cation_pi'):
            lig_atom = drawing['heavy'][group[0]['i']]
            chg_info = getattr(mapper, 'ligand_charges', {}).get(id(lig_atom))
            if itype == 'cation_pi':
                positive = True
            elif chg_info and chg_info.get('charge', 0) != 0:
                positive = chg_info['charge'] > 0
            else:
                positive = _element(lig_atom) == 'N'
            colour = '#1c7ed6' if positive else '#e03131'
            feature = 'positive ionisable' if positive else 'negative ionisable'
            ax.add_patch(Circle(xy, 0.62, fc=colour, ec=colour, alpha=0.32, zorder=1))
            has_hbond_here = any(
                (where, hb) in groups for hb in HBOND_TYPES
            )
            if has_hbond_here:
                perp = np.array([-out[1], out[0]])
                sign_pos = xy + out * 0.48 - perp * 0.52
            else:
                sign_pos = xy + out * 0.85
            ax.text(*sign_pos, '+' if positive else '−', ha='center', va='center',
                    color=colour, fontweight='bold', fontsize=14, zorder=6)
            label_at = xy + out * 1.8
        else:
            feature, colour = _FEATURE.get(itype, (INTERACTION_STYLE.get(itype, (itype,))[0],
                                                   '#868e96'))
            if feature == 'hydrophobic':
                ax.add_patch(Circle(xy, 0.95, fc='#ffe066', ec=colour, lw=0.8, alpha=0.45,
                                    zorder=1))
                label_at = xy + out * 1.9
            elif feature == 'aromatic':
                ax.add_patch(Circle(xy, 1.05, fc='#e5dbff', ec=colour, lw=1.4, ls='--',
                                    alpha=0.6, zorder=1))
                label_at = xy + out * 2.0
            else:                                 # halogen, metal, covalent, repulsion: a ring
                ax.add_patch(Circle(xy, 0.5, fc='none', ec=colour, lw=2.2, zorder=4))
                label_at = xy + out * 1.5
        if (feature, colour) not in used:
            used.append((feature, colour))
        site = sites.setdefault(where, [xy, np.array(label_at, float), []])
        if np.linalg.norm(label_at - xy) > np.linalg.norm(site[1] - xy):
            site[1] = np.array(label_at, float)
        site[2] += [residue_label(x['residue'], multi).title() for x in group]

    labels = [[a, p, '\n'.join(dict.fromkeys(names))] for a, p, names in sites.values()]
    _repel(labels)
    for anchor, p, text in labels:
        ax.plot(*zip(anchor, p), color=c['muted'], lw=0.8, alpha=0.6, zorder=0)
        ax.text(*p, text, ha='center', va='center', fontsize=9, color=c['text'], zorder=7,
                linespacing=1.05, bbox=dict(boxstyle='round,pad=0.22', fc=c['paper'],
                                             ec=c['muted'], lw=0.6, alpha=0.95))
    if not contacts:
        ax.text(0, -4.6, 'No interactions detected', ha='center', fontsize=12, color=c['muted'])
    every = np.vstack([pts] + [p for _, p, _ in labels])
    lo, hi = every.min(axis=0) - 1.2, every.max(axis=0) + 1.2
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[1], hi[1])

    glyph = {'H-bond acceptor': Line2D([], [], color='#e03131', marker='>', label='H-bond acceptor'),
             'H-bond donor': Line2D([], [], color='#2f9e44', marker='>', label='H-bond donor'),
             'hydrophobic': Patch(fc='#ffe066', ec='#f08c00', alpha=0.6, label='hydrophobic'),
             'aromatic': Patch(fc='#e5dbff', ec='#7048e8', ls='--', label='aromatic'),
             'water-mediated': Line2D([], [], marker='o', mfc='#d0ebff', mec='#1971c2', ls='',
                                      ms=10, label='water-mediated')}
    handles = [glyph.get(f) or Line2D([], [], marker='o', mfc=col if 'ionisable' in f else 'none',
                                      mec=col, alpha=0.7, ls='', ms=11, mew=2, label=f)
               for f, col in used]
    return save(fig, ax, output_file, dpi,
                title or default_title(mapper, 'Pharmacophore feature map'), handles, c, ncol=4)
