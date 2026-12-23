"""
TikZ export: the 2D interaction map as editable LaTeX/TikZ code, so the
figure is typeset in the paper's own fonts and can be restyled in the source.

The file holds one ``tikzpicture``: put ``\\usepackage{tikz}`` in the
paper's preamble and ``\\input{site.tex}`` where the figure goes (inside a
``figure`` environment, scaled with ``\\resizebox`` if needed).
Colours are named (``pmhydrogenbonds``, ``pmfillPolarresidue``, ...) and
styles are set once at the top of the picture, so a journal palette is a
few lines to change.
"""
import os
import re

import numpy as np

from .diagram import INTERACTION_STYLE, _element
from .figure_parts import (colours, contact_list, default_title, ligand_drawing, place_residues,
                           residue_fill, residue_label, type_colour)
from .ligand_charges import atom_display_label

_TEX = {'π': r'$\pi$', 'Å': r'\AA{}', '–': '--', '→': r'$\rightarrow$', '·': r'$\cdot$',
        '₂': r'$_2$', '&': r'\&', '%': r'\%', '_': r'\_', '#': r'\#', '$': r'\$',
        '{': r'\{', '}': r'\}', '~': r'\textasciitilde{}', '^': r'\textasciicircum{}',
        '\\': r'\textbackslash{}'}
_DASH = {'-': 'solid', '--': 'dashed', ':': 'dotted'}


def tex(text):
    """Text escaped for LaTeX (also the Greek letters and symbols PandaMap uses)."""
    return ''.join(_TEX.get(ch, ch) for ch in str(text))


def _name(prefix, key):
    return prefix + re.sub('[^A-Za-z0-9]', '', key)


def _hex(colour):
    from matplotlib.colors import to_hex
    return to_hex(colour)[1:].upper()


def _xy(p):
    return f"({p[0]:.2f},{p[1]:.2f})"


def write_tikz(mapper, output_file='contacts.tex', title=None, theme=None):
    """
    Write the TikZ interaction map of an analysed mapper (see module
    docstring).  A non-.tex extension is replaced by .tex.  Returns the path.
    """
    path = os.path.splitext(output_file)[0] + '.tex'
    c = colours(theme)
    drawing = ligand_drawing(mapper.ligand_atoms)
    drawing['pts'] = drawing['pts'] * 1.6         # roomier ligand: labels are fixed-size in TikZ
    drawing['unit'] *= 1.6
    pts, layout, unit = drawing['pts'], drawing['layout'], drawing['unit']
    contacts = contact_list(mapper, drawing)
    centre = place_residues(contacts, pts, margin=3.4, spacing=1.3)
    multi = len({x['residue'].get_parent().id for x in contacts}) > 1
    keys = list(centre)
    residues = {id(x['residue']): x['residue'] for x in contacts}
    types = [t for t in INTERACTION_STYLE if any(x['type'] == t for x in contacts)]
    classes = list(dict.fromkeys(residue_fill(c, residues[k].resname.strip()) for k in keys))
    elements = sorted({_element(a) for a in drawing['heavy']} - {'C'})

    lines = [f"% PandaMap TikZ export: {title or default_title(mapper, 'Interaction map')}",
             "% Needs \\usepackage{tikz}; include it with \\input{this file}.",
             r"\begin{tikzpicture}[x=0.5cm, y=0.5cm, font=\sffamily\scriptsize,",
             r"  bond/.style={line width=0.9pt, line cap=round},",
             r"  contact/.style={line width=1.1pt, line cap=round},",
             r"  residue/.style={draw, rounded corners=2pt, line width=0.5pt, minimum width=1.15cm,",
             r"    minimum height=0.42cm, inner sep=1.5pt, font=\sffamily\scriptsize\bfseries},",
             r"  atom/.style={fill=pmpaper, inner sep=0.6pt, font=\sffamily\small\bfseries}]"]
    lines += [f"\\definecolor{{pmpaper}}{{HTML}}{{{_hex(c['paper'])}}}",
              f"\\definecolor{{pmink}}{{HTML}}{{{_hex(c['ink'])}}}",
              f"\\definecolor{{pmedge}}{{HTML}}{{{_hex(c['edge'])}}}"]
    lines += [f"\\definecolor{{{_name('pm', t)}}}{{HTML}}{{{_hex(type_colour(c, t))}}}" for t in types]
    lines += [f"\\definecolor{{{_name('pmfill', cls)}}}{{HTML}}{{{_hex(fill)}}}" for cls, fill in classes]
    lines += [f"\\definecolor{{{_name('pmatom', e)}}}{{HTML}}{{{_hex(c['atoms'].get(e, c['ink']))}}}"
              for e in elements]

    lines.append("% contacts (drawn first, under the ligand and the residues)")
    for n, k in enumerate(keys):
        lines.append(f"\\coordinate (r{n}) at {_xy(centre[k])};")
    for x in contacts:
        n = keys.index(id(x['residue']))
        style = _DASH.get(INTERACTION_STYLE.get(x['type'], ('', '', '-'))[2], 'solid')
        lines.append(f"\\draw[contact, {style}, {_name('pm', x['type'])}] (r{n}) -- "
                     f"{_xy(x['target'])};  % {tex(residue_label(x['residue'], multi))}, "
                     f"{x['distance']:.2f} A")
        if x['ring']:
            lines.append(f"\\fill[{_name('pm', x['type'])}] {_xy(x['target'])} circle (2pt);")

    lines.append("% ligand")
    for i, j in layout['bonds']:
        lines.append(f"\\draw[bond, pmink] {_xy(pts[i])} -- {_xy(pts[j])};")
        if (i, j) in layout['double'] or (j, i) in layout['double']:
            d = pts[j] - pts[i]
            normal = np.array([-d[1], d[0]]) / (np.linalg.norm(d) or 1.0)
            inside = [pts[r].mean(axis=0) for r in layout['rings'] if i in r and j in r]
            if np.dot(normal, (inside[0] if inside else pts.mean(axis=0)) - (pts[i] + pts[j]) / 2) < 0:
                normal = -normal
            lines.append(f"\\draw[bond, pmink, line width=0.7pt] "
                         f"{_xy(pts[i] + d * 0.14 + normal * 0.17 * unit)} -- "
                         f"{_xy(pts[j] - d * 0.14 + normal * 0.17 * unit)};")
    for ring in layout['aromatic']:
        mid = pts[ring].mean(axis=0)
        r = np.linalg.norm(pts[ring] - mid, axis=1).mean() * 0.58
        lines.append(f"\\draw[pmink, line width=0.6pt] {_xy(mid)} circle ({r:.2f});")
    for i, atom in enumerate(drawing['heavy']):
        element = _element(atom)
        tikz_lbl, is_chg = atom_display_label(atom, fmt='tikz')
        if element != 'C' or is_chg or not layout['neighbours'][i]:
            rendered = tikz_lbl if is_chg else tex(tikz_lbl)
            lines.append(f"\\node[atom, text={_name('pmatom', element) if element != 'C' else 'pmink'}]"
                         f" at {_xy(pts[i])} {{{rendered}}};")

    lines.append("% residues")
    for n, k in enumerate(keys):
        cls, _ = residue_fill(c, residues[k].resname.strip())
        lines.append(f"\\node[residue, fill={_name('pmfill', cls)}, draw=pmedge] at (r{n}) "
                     f"{{{tex(residue_label(residues[k], multi))}}};")

    every = np.vstack([pts] + [centre[k] for k in keys]) if keys else pts
    lo, hi = every.min(axis=0), every.max(axis=0)
    cx = (lo[0] + hi[0]) / 2
    lines.append(f"\\node[font=\\sffamily\\normalsize] at ({cx:.2f},{hi[1] + 1.6:.2f}) "
                 f"{{{tex(title or default_title(mapper, 'Interaction map'))}}};")
    lines.append("% legend")
    entries = [(f"\\draw[contact, {_DASH.get(INTERACTION_STYLE[t][2], 'solid')}, {_name('pm', t)}] "
                "(0,0) -- (1.4,0);", INTERACTION_STYLE[t][0]) for t in types]
    entries += [(f"\\node[residue, fill={_name('pmfill', cls)}, draw=pmedge, minimum width=0.5cm] "
                 "at (0.7,0) {};", cls) for cls, _ in classes]
    if not contacts:
        entries = [('', 'No interactions detected')]
    columns, width = 3, (hi[0] - lo[0] + 2) / 3
    for k, (glyph, label) in enumerate(entries):
        x0 = lo[0] - 1 + (k % columns) * width
        y0 = lo[1] - 2.2 - (k // columns) * 0.95
        lines.append(f"\\begin{{scope}}[shift={{({x0:.2f},{y0:.2f})}}] {glyph} "
                     f"\\node[right] at (1.6,0) {{{tex(label)}}}; \\end{{scope}}")
    lines += [r"\end{tikzpicture}", ""]
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(lines))
    return path
