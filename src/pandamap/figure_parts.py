"""
Pieces shared by the chord diagram, hydration map, difference diagram and the
ligand maps / contact plots: the 2D ligand sketch, residue colours, contact
records and the legend/save step.
"""
import math
import os

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch

from Bio.Data.IUPACData import protein_letters_3to1

from .diagram import (ATOM_COLOURS, INTERACTION_STYLE, _BOX_H, _BOX_W, _OTHER_RESIDUE,
                      _PRIORITY, _R_LIGAND, _RESIDUE_CLASS, _RING_TYPES, _element,
                      _smallest_ring, _spread_angles)
from .ligand2d import layout_ligand
from .ligand_charges import atom_display_label

# Nature Portfolio publication typography applied globally across all PandaMap figures:
# Arial / Helvetica (complete Unicode Greek/arrow/Angstrom coverage, editable PDF/SVG text).
NATURE_FONT_RC = {
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'Liberation Sans', 'Nimbus Sans', 'DejaVu Sans'],
    'mathtext.fontset': 'custom',
    'mathtext.rm': 'Arial',
    'mathtext.it': 'Arial:italic',
    'mathtext.bf': 'Arial:bold',
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
    'svg.fonttype': 'none',
}


def apply_nature_typography():
    """Apply Nature Portfolio sans-serif (Arial/Helvetica) defaults to Matplotlib."""
    matplotlib.rcParams.update(NATURE_FONT_RC)


apply_nature_typography()


def colours(theme):
    """Resolved colours of a theme (see ``pandamap.colorschemes``)."""
    theme = theme or {}
    return {
        'ink': theme.get('ink', '#343a40'),
        'text': theme.get('ink', '#212529'),
        'title': theme.get('ink', 'black'),
        'paper': theme.get('paper', 'white'),
        'muted': theme.get('box_edge', '#868e96'),
        'edge': theme.get('box_edge', '#495057'),
        'atoms': {**ATOM_COLOURS, **theme.get('atom_colours', {})},
        'fills': theme.get('residue_fills', {}),
        'types': theme.get('colours', {}),
        'weight': theme.get('weight', 'bold'),
    }


def type_colour(c, itype):
    return c['types'].get(itype, INTERACTION_STYLE.get(itype, (itype, '#495057'))[1])


def residue_fill(c, resname):
    label, fill = _RESIDUE_CLASS.get(resname, _OTHER_RESIDUE)
    return label, c['fills'].get(label, fill)


def ligand_drawing(atoms, half_extent=_R_LIGAND):
    """2D layout of the ligand's heavy atoms, scaled to ``half_extent``."""
    atoms = list(atoms)
    heavy = [a for a in atoms if _element(a) != 'H'] or atoms
    layout = layout_ligand(heavy)
    pts = np.array(layout['coords'], dtype=float)
    pts -= pts.mean(axis=0)
    extent = np.abs(pts).max()
    unit = min(half_extent / extent if extent > 0 else 1.0, 1.15)
    pts *= unit
    xyz = np.array([a.coord for a in heavy], dtype=float)
    index = {id(a): i for i, a in enumerate(heavy)}

    def index_of(atom):
        """Drawn atom for a ligand atom (hydrogens map to their heavy atom;
        an atom of another structure maps to the nearest one in space)."""
        i = index.get(id(atom))
        if i is None:
            i = int(np.argmin(np.linalg.norm(xyz - atom.coord, axis=1)))
        return i

    return {'heavy': heavy, 'pts': pts, 'layout': layout, 'unit': unit,
            'xyz': xyz, 'index_of': index_of}


def draw_ligand(ax, drawing, c, font=1.0):
    """Skeletal formula: bonds, double bonds, aromatic circles, heteroatoms.
    shortcut: mirrors the ligand block of diagram.draw_interaction_diagram;
    fold the two together when that function is next refactored."""
    pts, layout, unit = drawing['pts'], drawing['layout'], drawing['unit']
    ink = c['ink']
    ring_centres = [pts[ring].mean(axis=0) for ring in layout['rings']]
    for i, j in layout['bonds']:
        ax.plot(*zip(pts[i], pts[j]), color=ink, lw=2.6 * font,
                solid_capstyle='round', zorder=3)
        if (i, j) in layout['double'] or (j, i) in layout['double']:
            d = pts[j] - pts[i]
            normal = np.array([-d[1], d[0]]) / (np.linalg.norm(d) or 1.0)
            mid = (pts[i] + pts[j]) / 2
            inside = [rc for ring, rc in zip(layout['rings'], ring_centres)
                      if i in ring and j in ring]
            if np.dot(normal, (inside[0] if inside else pts.mean(axis=0)) - mid) < 0:
                normal = -normal
            p = pts[i] + d * 0.14 + normal * 0.17 * unit
            q = pts[j] - d * 0.14 + normal * 0.17 * unit
            ax.plot(*zip(p, q), color=ink, lw=1.9 * font, solid_capstyle='round', zorder=3)
    for ring in layout['aromatic']:
        centre = pts[ring].mean(axis=0)
        r = np.linalg.norm(pts[ring] - centre, axis=1).mean()
        ax.add_patch(Circle(centre, r * 0.58, fill=False, ec=ink, lw=1.5 * font, zorder=3))
    for i, atom in enumerate(drawing['heavy']):
        element = _element(atom)
        lbl, is_chg = atom_display_label(atom, fmt='mpl')
        if element != 'C' or is_chg or not layout['neighbours'][i]:
            ax.text(*pts[i], lbl, ha='center', va='center',
                    fontsize=(11.0 if is_chg else 13) * font, fontweight='bold', zorder=5,
                    color=c['atoms'].get(element, ink),
                    bbox=dict(boxstyle='round,pad=0.14' if is_chg else 'circle,pad=0.12',
                              fc=c['paper'], ec='none'))


def contact_list(mapper, drawing):
    """
    One dict per contact, strongest types first: ``type``, ``distance``,
    ``residue``, ``protein_atom``, ``ligand_atom`` (heavy atom drawn), ``i``
    (its index in the drawing), ``ring`` (atom indices for ring types, else
    ()) and ``target`` (2D point the contact attaches to).
    """
    pts, neighbours = drawing['pts'], drawing['layout']['neighbours']
    out = []
    for itype, items in mapper.interactions.items():
        for contact in items:
            res, atom = contact.get('protein_residue'), contact.get('ligand_atom')
            if res is None or atom is None:
                continue
            i = drawing['index_of'](atom)
            ring = tuple(sorted(_smallest_ring(i, neighbours) or ())) if itype in _RING_TYPES else ()
            out.append({'type': itype, 'distance': contact['distance'], 'residue': res,
                        'protein_atom': contact.get('protein_atom'),
                        'ligand_atom': drawing['heavy'][i], 'i': i, 'ring': ring,
                        'target': pts[list(ring)].mean(axis=0) if ring else pts[i]})
    out.sort(key=lambda r: _PRIORITY.get(r['type'], 99))
    return out


def place_residues(contacts, pts, margin=3.3, min_gap=math.radians(21), spacing=0.95):
    """
    2D centre of each contacting residue (keyed by ``id(residue)``): outside the
    ligand's outline along the mean direction of its contacts, spread so that
    neighbours stay at least ``2 * spacing`` apart.
    """
    keys = list(dict.fromkeys(id(x['residue']) for x in contacts))
    preferred = []
    for k in keys:
        v = np.mean([x['target'] for x in contacts if id(x['residue']) == k], axis=0)
        preferred.append(math.atan2(v[1], v[0]))
    order, angles = _spread_angles(preferred, min_gap)
    gap = (angles[1:] - angles[:-1]).min() if len(angles) > 1 else math.pi
    crowd = spacing / max(math.sin(gap / 2), 0.05)
    centre = {}
    for k, a in zip(order, angles):
        d = np.array([math.cos(a), math.sin(a)])
        centre[keys[k]] = d * max(float(np.max(pts @ d)) + margin, crowd)
    return centre


def protein_donates(mapper, residue, protein_atom):
    """Is the protein the hydrogen-bond donor?  Uses the direction found by
    detect_interactions; bidirectional or unknown falls back to 'protein N donates'."""
    found = getattr(mapper, 'interaction_direction', {}).get(
        ((residue.resname, residue.id[1]), 'hydrogen_bonds'))
    if found in ('protein_to_ligand', 'ligand_to_protein'):
        return found == 'protein_to_ligand'
    return protein_atom is not None and _element(protein_atom) == 'N'


def one_letter(resname):
    return protein_letters_3to1.get(resname.strip().capitalize(), 'X')


def residue_box(ax, xy, text, fill, edge, c, size=12, lw=1.3, ls='-'):
    ax.add_patch(FancyBboxPatch((xy[0] - _BOX_W / 2, xy[1] - _BOX_H / 2), _BOX_W, _BOX_H,
                                boxstyle='round,pad=0.02,rounding_size=0.22', zorder=6,
                                fc=fill, ec=edge, lw=lw, ls=ls))
    ax.text(*xy, text, ha='center', va='center', fontsize=size,
            fontweight=c['weight'], color=c['text'], zorder=7)


def residue_label(res, multi_chain):
    return f"{res.resname.strip()} {res.id[1]}" + (f" {res.get_parent().id}" if multi_chain else "")


def default_title(mapper, kind):
    base = os.path.splitext(os.path.basename(str(mapper.structure_file)))[0]
    ligand = getattr(mapper.ligand_residue, 'resname', '').strip()
    return f"{kind}: {base}" + (f" · {ligand}" if ligand else "")


def save(fig, ax, output_file, dpi, title, handles, c, note=None, ncol=4):
    """Title, legend below the plot, optional note, then write the file."""
    ax.set_title(title, fontsize=17, pad=6, color=c['title'])
    inch = 1 / fig.get_figheight()                    # spacing below is in inches
    rows = math.ceil(len(handles) / ncol) if handles else 0
    bottom = (0.35 + 0.28 * rows) * inch
    if handles:
        fig.legend(handles=handles, loc='lower center', ncol=ncol, frameon=False,
                   fontsize=11, bbox_to_anchor=(0.5, 0.06 * inch), handlelength=2.6,
                   columnspacing=1.6, labelcolor=c['title'])
    if note:
        fig.text(0.5, bottom + 0.14 * inch, note, ha='center', fontsize=9.5, color=c['muted'])
        bottom += 0.25 * inch
    fig.subplots_adjust(left=0.01, right=0.99, top=1 - 0.55 * inch, bottom=bottom + 0.2 * inch)
    fig.savefig(output_file, dpi=dpi, facecolor=c['paper'])
    plt.close(fig)
    return output_file
