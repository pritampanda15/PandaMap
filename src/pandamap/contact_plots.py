"""
Four chart views of the contacts, for analysis rather than as a picture of
the binding site.

* Contact matrix (``draw_contact_matrix``): residues x ligand atoms/rings,
  one bubble per contact (colour: type, size: closeness), with per-row and
  per-column counts.  Readable at 50+ contacts and easy to compare.
* Sequence track (``draw_sequence_track``): the binding residues on the
  protein sequence, one row per chain.  Long stretches without contacts are
  collapsed ("// 17 aa") so the binding segments get the room.
* Contact flow (``draw_contact_flow``): alluvial (Sankey) diagram from
  ligand part to interaction type to residue.
* Geometry check (``draw_geometry_check``): every contact's distance against
  the typical range for its type (shaded) and the cutoff PandaMap detected it
  with (black tick).  Contacts outside the typical range get a red ring.
"""
import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from .chord_diagram import chord_data
from .diagram import INTERACTION_STYLE, _PRIORITY
from .figure_parts import colours, default_title, one_letter, residue_fill, type_colour

# Typical distance range (Angstrom) per type, drawn as the band of the geometry
# check: PLIP's thresholds where it has one (Salentin et al. 2015), the 4 A
# salt-bridge definition of Barlow & Thornton (1983), common values otherwise.
TYPICAL_RANGE = {
    'hydrogen_bonds': (2.5, 3.5), 'water_bridges': (2.5, 4.1), 'ionic': (2.5, 4.0),
    'salt_bridge': (2.5, 4.0), 'attractive_charge': (2.5, 4.0), 'halogen_bonds': (2.75, 4.0),
    'metal_coordination': (1.9, 3.0), 'covalent': (1.3, 2.0), 'hydrophobic': (3.3, 4.0),
    'pi_pi_stacking': (3.4, 5.5), 'pi_cation': (3.4, 6.0), 'cation_pi': (3.4, 6.0),
    'donor_pi': (3.0, 4.5), 'amide_pi': (3.0, 4.5), 'carbon_pi': (3.0, 4.5),
    'alkyl_pi': (3.5, 5.5),
}


def _themed(c):
    return plt.rc_context({'text.color': c['text'], 'axes.labelcolor': c['text'],
                           'xtick.color': c['text'], 'ytick.color': c['text'],
                           'axes.edgecolor': c['muted'], 'axes.facecolor': c['paper'],
                           'figure.facecolor': c['paper']})


def _finish(fig, output_file, dpi, title, c, handles=(), ncol=6):
    fig.suptitle(title, fontsize=16, color=c['title'], y=1 - 0.3 / fig.get_figheight())
    if handles:
        fig.legend(handles=handles, loc='lower center', ncol=ncol, frameon=False, fontsize=10,
                   labelcolor=c['title'], bbox_to_anchor=(0.5, 0.05 / fig.get_figheight()))
    fig.savefig(output_file, dpi=dpi, facecolor=c['paper'])
    plt.close(fig)
    return output_file


def _type_handles(c, types, marker='o'):
    return [Line2D([], [], marker=marker, ls='', ms=9, color=type_colour(c, t),
                   label=INTERACTION_STYLE[t][0]) for t in INTERACTION_STYLE if t in types]


def _contacts(mapper):
    """(type, contact) for every contact with a protein residue, strongest types first."""
    rows = [(t, x) for t, items in mapper.interactions.items() for x in items
            if x.get('protein_residue') is not None and x.get('ligand_atom') is not None]
    return sorted(rows, key=lambda r: (_PRIORITY.get(r[0], 99), r[1]['distance']))


def _empty(ax, c):
    ax.text(0.5, 0.5, 'No interactions detected', ha='center', va='center', fontsize=12,
            color=c['muted'], transform=ax.transAxes)
    ax.axis('off')


def draw_contact_matrix(mapper, output_file='contact_matrix.png', dpi=300, title=None,
                        theme=None):
    """Residue x ligand-part bubble matrix of an analysed mapper.  Returns the path."""
    c = colours(theme)
    nodes, links = chord_data(mapper)
    lig = sorted({ln['ligand'] for ln in links}, key=lambda i: nodes[i]['order'])
    res = sorted({ln['residue'] for ln in links}, key=lambda i: nodes[i]['order'])
    col, row = {n: k for k, n in enumerate(lig)}, {n: k for k, n in enumerate(res)}
    with _themed(c):
        fig = plt.figure(figsize=(max(7.0, 0.55 * len(lig) + 4.5), max(6.0, 0.42 * len(res) + 3.6)))
        gs = fig.add_gridspec(2, 2, width_ratios=(5, 1), height_ratios=(1, 5), hspace=0.04,
                              wspace=0.03)
        ax = fig.add_subplot(gs[1, 0])
        top, side = fig.add_subplot(gs[0, 0], sharex=ax), fig.add_subplot(gs[1, 1], sharey=ax)
        top.axis('off')
        side.axis('off')
        if not links:
            _empty(ax, c)
        cells = {}
        for ln in links:
            cells.setdefault((col[ln['ligand']], row[ln['residue']]), []).append(ln)
        for (x, y), group in cells.items():
            for k, ln in enumerate(group):
                ax.scatter(x + (k - (len(group) - 1) / 2) * 0.28, y,
                           s=60 + 420 * max(0.0, 5.0 - ln['distance']) / 2.5,
                           color=type_colour(c, ln['type']), alpha=0.85, edgecolors=c['paper'],
                           linewidths=0.8, zorder=3)
        if links:
            ax.set_xticks(range(len(lig)), [nodes[i]['label'] for i in lig], rotation=45,
                          ha='right')
            ax.set_yticks(range(len(res)), [nodes[i]['label'] for i in res])
            ax.set_xlim(-0.6, len(lig) - 0.4)
            ax.set_ylim(len(res) - 0.4, -0.6)
            ax.grid(color=c['muted'], alpha=0.2, lw=0.8)
            ax.set_axisbelow(True)
            for s in ax.spines.values():
                s.set_visible(False)
            ax.set_xlabel('Ligand atom or ring')
            ax.set_ylabel('Residue (sequence order)')
            top.bar(range(len(lig)), [nodes[i]['n'] for i in lig], color=c['muted'], width=0.6,
                    alpha=0.6)
            side.barh(range(len(res)), [nodes[i]['n'] for i in res], color=c['muted'],
                      height=0.6, alpha=0.6)
        handles = _type_handles(c, {ln['type'] for ln in links})
        handles += [Line2D([], [], marker='o', ls='', ms=s, color=c['muted'], label=f'{d} Å')
                    for d, s in ((3.0, 15), (4.0, 10), (4.8, 6))] if links else []
        inch = 1 / fig.get_figheight()
        fig.subplots_adjust(bottom=1.6 * inch, top=1 - 0.6 * inch, left=1.3 / fig.get_figwidth(),
                            right=0.98)
        return _finish(fig, output_file, dpi, title or default_title(mapper, 'Contact matrix'),
                       c, handles, ncol=6)


def collapse_sequence(numbers, merge=6):
    """Residue numbers with contacts -> [(first, last)] binding segments; hits
    at most ``merge`` residues apart share a segment."""
    runs = []
    for n in sorted(set(numbers)):
        if runs and n - runs[-1][1] <= merge:
            runs[-1][1] = n
        else:
            runs.append([n, n])
    return [tuple(r) for r in runs]


def draw_sequence_track(mapper, output_file='sequence_track.png', dpi=300, title=None,
                        theme=None, pad=2):
    """Binding residues on the sequence, one row per chain.  Returns the path."""
    c = colours(theme)
    contacts = _contacts(mapper)
    seq, hits = {}, {}
    for atom in mapper.protein_atoms:
        res = atom.get_parent()
        seq.setdefault(res.get_parent().id, {})[res.id[1]] = res.resname.strip()
    for itype, x in contacts:
        res = x['protein_residue']
        hits.setdefault(res.get_parent().id, {}).setdefault(res.id[1], []).append(itype)
    chains = sorted(hits)
    gap = 3
    rows = []                                      # per chain: (x of residue, collapsed gaps)
    for chain in chains:
        runs = collapse_sequence(hits[chain])
        xpos, gaps, x = {}, [], 0
        for k, (a, b) in enumerate(runs):
            if k:
                gaps.append((x + gap / 2 - 0.5, (a - pad) - (runs[k - 1][1] + pad) - 1))
                x += gap
            for n in range(a - pad, b + pad + 1):
                xpos[n] = x
                x += 1
        rows.append((chain, runs, xpos, gaps, x))
    width = max([20] + [r[4] for r in rows])
    stack = max([1] + [len(v) for h in hits.values() for v in h.values()])
    height = 3.2 + 0.55 * stack                    # one chain row, in data units
    with _themed(c):
        fig, ax = plt.subplots(figsize=(min(24.0, max(9.0, 0.24 * width + 1)),
                                        1.6 + len(rows) * (1.4 + 0.3 * stack)))
        if not rows:
            _empty(ax, c)
        for r, (chain, runs, xpos, gaps, _) in enumerate(rows):
            y0 = -r * height
            if len(rows) > 1:
                ax.text(-1.5, y0, f'Chain {chain}', ha='right', va='center', fontsize=11,
                        fontweight='bold')
            for n, px in xpos.items():
                if n in seq[chain]:
                    hit = n in hits[chain]
                    ax.text(px, y0, one_letter(seq[chain][n]), ha='center', va='center',
                            fontsize=10, family='monospace',
                            color=c['text'] if hit else c['muted'],
                            alpha=1 if hit else 0.6, fontweight='bold' if hit else 'normal')
            for px, hidden in gaps:
                ax.text(px, y0, '//', ha='center', va='center', fontsize=11, color=c['muted'])
                ax.text(px, y0 - 0.5, f'{hidden} aa', ha='center', va='center', fontsize=7.5,
                        color=c['muted'])
            for n, types in hits[chain].items():
                px = xpos[n]
                ax.plot([px, px], [y0 + 0.35, y0 + 0.6 + 0.55 * len(types)], color=c['muted'],
                        lw=1, alpha=0.5, zorder=1)
                for k, itype in enumerate(types):
                    ax.scatter(px, y0 + 0.95 + 0.55 * k, s=80, color=type_colour(c, itype),
                               zorder=3, edgecolors=c['paper'], linewidths=0.6)
                ax.text(px, y0 + 1.0 + 0.55 * stack, f"{one_letter(seq[chain].get(n, 'X'))}{n}",
                        rotation=90, ha='center', va='bottom', fontsize=9.5)
            for a, b in runs:
                ax.add_patch(Rectangle((xpos[a] - 0.45, y0 - 1.0), xpos[b] - xpos[a] + 0.9, 0.18,
                                       color=c['edge'], zorder=2))
                ax.text((xpos[a] + xpos[b]) / 2, y0 - 1.25, f"{a}–{b}" if b > a else f"{a}",
                        ha='center', va='top', fontsize=9.5)
        if rows:
            ax.set_xlim(-1 if len(rows) == 1 else -6, width)
            ax.set_ylim(-(len(rows) - 1) * height - 1.9, 2.2 + 0.55 * stack)
            ax.axis('off')
        types = {t for h in hits.values() for v in h.values() for t in v}
        inch = 1 / fig.get_figheight()
        fig.subplots_adjust(top=1 - 0.6 * inch, bottom=0.55 * inch, left=0.01, right=0.99)
        return _finish(fig, output_file, dpi, title or default_title(mapper, 'Sequence track'),
                       c, _type_handles(c, types), ncol=8)


def draw_contact_flow(mapper, output_file='contact_flow.png', dpi=300, title=None, theme=None):
    """Alluvial flow ligand part -> interaction type -> residue.  Returns the path."""
    c = colours(theme)
    nodes, links = chord_data(mapper)
    lig = sorted({ln['ligand'] for ln in links}, key=lambda i: nodes[i]['order'])
    types = [t for t in INTERACTION_STYLE if any(ln['type'] == t for ln in links)]
    types += sorted({ln['type'] for ln in links} - set(types))
    res = sorted({ln['residue'] for ln in links}, key=lambda i: nodes[i]['order'])
    keys = [lig, types, res]
    names = [[nodes[i]['label'] for i in lig],
             [INTERACTION_STYLE.get(t, (t,))[0] for t in types],
             [nodes[i]['label'] for i in res]]
    fills = [[c['ink']] * len(lig), [type_colour(c, t) for t in types],
             [residue_fill(c, nodes[i].get('resname', ''))[1] for i in res]]
    gap, x, w = 0.6, (0, 1, 2), 0.05
    pos = []
    for column, field in zip(keys, ('ligand', 'type', 'residue')):
        counts = [sum(1 for ln in links if ln[field] == k) for k in column]
        y, p = (len(links) + gap * (len(counts) - 1)) / 2, []
        for n in counts:
            p.append([y, y - n])
            y -= n + gap
        pos.append(p)
    tall = max(len(lig), len(res), 1)
    with _themed(c):
        fig, ax = plt.subplots(figsize=(12, max(6.5, 0.3 * tall + 3)))
        ax.axis('off')
        if not links:
            _empty(ax, c)
        for col in range(3):
            for k, (top, bot) in enumerate(pos[col]):
                ax.add_patch(Rectangle((x[col] - w / 2, bot), w, top - bot, fc=fills[col][k],
                                       ec=c['edge'] if col == 2 else 'none', lw=0.6, zorder=3))
                ax.text(x[col] + (-0.04 if col == 0 else 0.04), (top + bot) / 2, names[col][k],
                        ha='right' if col == 0 else 'left', va='center', fontsize=10,
                        fontweight='bold' if col == 1 else 'normal', zorder=5,
                        bbox=dict(boxstyle='round,pad=0.1', fc=c['paper'], ec='none', alpha=0.8)
                        if col == 1 else None)
        leave = [[p[0] for p in pos[col]] for col in range(3)]   # bands leave a node here
        arrive = [[p[0] for p in pos[col]] for col in range(3)]  # and arrive here

        def band(c0, k0, c1, k1, colour):
            y0, y1 = leave[c0][k0], arrive[c1][k1]
            t = np.linspace(0, 1, 60)
            s = 3 * t ** 2 - 2 * t ** 3
            xs = x[c0] + w / 2 + (x[c1] - x[c0] - w) * t
            ax.fill_between(xs, y0 + (y1 - y0) * s, y0 - 1 + (y1 - y0) * s, color=colour,
                            alpha=0.5, lw=0)
            leave[c0][k0] -= 1
            arrive[c1][k1] -= 1

        for ln in sorted(links, key=lambda ln: (lig.index(ln['ligand']), types.index(ln['type']))):
            band(0, lig.index(ln['ligand']), 1, types.index(ln['type']), type_colour(c, ln['type']))
        for ln in sorted(links, key=lambda ln: (types.index(ln['type']), res.index(ln['residue']))):
            band(1, types.index(ln['type']), 2, res.index(ln['residue']), type_colour(c, ln['type']))
        if links:
            ax.set_xlim(-0.35, 2.35)
            span = max(p[0][0] for p in pos)
            ax.set_ylim(-span - 0.5, span + 1.8)
            for col, head in enumerate(('Ligand part', 'Interaction', 'Residue')):
                ax.text(x[col], span + 0.9, head, ha='center', fontsize=12, color=c['muted'])
        inch = 1 / fig.get_figheight()
        fig.subplots_adjust(top=1 - 0.55 * inch, bottom=0.2 * inch, left=0.01, right=0.99)
        return _finish(fig, output_file, dpi, title or default_title(mapper, 'Contact flow'), c)


def draw_geometry_check(mapper, output_file='geometry_check.png', dpi=300, title=None,
                        theme=None):
    """Distance of every contact against its type's typical range.  Returns the path."""
    c = colours(theme)
    contacts = _contacts(mapper)
    cutoffs = getattr(mapper, 'detection_cutoffs', {})
    multi = len({x['protein_residue'].get_parent().id for _, x in contacts}) > 1
    distances = [x['distance'] for _, x in contacts] or [3.0]
    lo_x, hi_x = min(2.0, min(distances) - 0.2), max(6.2, max(distances) + 0.3)
    outside = 0
    with _themed(c):
        fig, ax = plt.subplots(figsize=(10, 0.42 * max(len(contacts), 3) + 1.9))
        if not contacts:
            _empty(ax, c)
        for y, (itype, x) in enumerate(contacts):
            colour = type_colour(c, itype)
            band = TYPICAL_RANGE.get(itype)
            if band:
                ax.add_patch(Rectangle((band[0], y - 0.32), band[1] - band[0], 0.64, color=colour,
                                       alpha=0.14, lw=0))
            if itype in cutoffs:
                ax.plot([cutoffs[itype]] * 2, [y - 0.36, y + 0.36], color=c['ink'], lw=1.6,
                        zorder=2)
            ok = band is None or band[0] <= x['distance'] <= band[1]
            outside += not ok
            ax.plot([lo_x, x['distance']], [y, y], color=c['muted'], alpha=0.3, lw=1.2, zorder=1)
            ax.scatter(x['distance'], y, s=80, color=colour, zorder=3,
                       edgecolors=c['paper'] if ok else '#e03131', linewidths=0.8 if ok else 2.2)
            res, patom = x['protein_residue'], x.get('protein_atom')
            name = f"{res.resname.strip()} {res.id[1]}" + (f" {res.get_parent().id}" if multi else '')
            ax.text(-0.01, y, f"{name} {patom.get_name() if patom is not None else ''} · "
                    f"{x['ligand_atom'].get_name()}", ha='right', va='center', fontsize=9.5,
                    transform=ax.get_yaxis_transform())
            ax.text(1.01, y, INTERACTION_STYLE.get(itype, (itype,))[0], ha='left', va='center',
                    fontsize=9, color=colour, transform=ax.get_yaxis_transform())
        if contacts:
            ax.set_xlim(lo_x, hi_x)
            ax.set_ylim(len(contacts) - 0.4, -0.6)
            ax.set_yticks([])
            ax.set_xlabel('Distance (Å)')
            for s in ('left', 'right', 'top'):
                ax.spines[s].set_visible(False)
            ax.grid(axis='x', color=c['muted'], alpha=0.15)
        handles = [Rectangle((0, 0), 1, 1, color=c['muted'], alpha=0.3, label='typical range'),
                   Line2D([], [], color=c['ink'], lw=1.6, marker='|', ms=12, ls='',
                          label='PandaMap cutoff'),
                   Line2D([], [], marker='o', ls='', ms=9, mfc=c['muted'], mec='#e03131', mew=2,
                          label=f'outside the typical range ({outside})')] if contacts else []
        inch = 1 / fig.get_figheight()
        fig.subplots_adjust(left=0.3, right=0.83, top=1 - 0.6 * inch, bottom=1.05 * inch)
        return _finish(fig, output_file, dpi,
                       title or default_title(mapper, 'Contact geometry check'), c, handles, ncol=3)
