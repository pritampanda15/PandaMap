"""
Graphical interaction report (``--plots``): one publication-style figure that
explains a binding site at a glance.

Panels
------
a  Interaction map      the 2D diagram: which residue touches which part of
                        the ligand, and how
b  Contacts by type     how many contacts of each kind
c  Contact distances    every contact against the typical distance for its kind
d  Residue profile      residue x interaction-type matrix, with solvent exposure
e  Estimated dG         contribution of each interaction type to the estimate

Supports both the full 5-panel figure (:func:`draw_report_figure`, with
optional ``save_panels=True``) and standalone single-panel plotting
(:func:`draw_report_panel`, including ``ax=`` embedding and ``return_fig=True``
/ ``output_file=None`` for Jupyter notebooks).
"""
import logging
import os

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

from .diagram import INTERACTION_STYLE, draw_interaction_diagram

logger = logging.getLogger("pandamap")

INK = '#424242'
GRID = '#E6E6E6'
EXPOSED = '#4DBBD5'

REPORT_PANELS = ('a', 'b', 'c', 'd', 'e')
_REPORT_ALIASES = {
    'a': 'a', 'map': 'a', '2d': 'a',
    'b': 'b', 'counts': 'b', 'types': 'b',
    'c': 'c', 'distances': 'c', 'geometry': 'c',
    'd': 'd', 'profile': 'd', 'residues': 'd', 'matrix': 'd',
    'e': 'e', 'score': 'e', 'energy': 'e', 'dg': 'e',
}

# interaction family -> (label, colour, member types); one colour per family
FAMILIES = (
    ('Hydrogen / halogen bond', '#00A087', ('hydrogen_bonds', 'halogen_bonds', 'water_bridges')),
    ('Electrostatic', '#E64B35', ('salt_bridge', 'ionic', 'attractive_charge', 'repulsion')),
    ('π interaction', '#3C5488', ('pi_pi_stacking', 'pi_cation', 'cation_pi', 'donor_pi',
                                  'amide_pi', 'carbon_pi', 'alkyl_pi')),
    ('Hydrophobic', '#F39B7F', ('hydrophobic',)),
    ('Metal / covalent', '#3D1B24', ('metal_coordination', 'covalent')),
)
FAMILY_COLOUR = {t: colour for _, colour, members in FAMILIES for t in members}
_TYPE_ORDER = [t for _, _, members in FAMILIES for t in members]

# typical contact distance per interaction type (A), marked in panel c
TYPICAL_DISTANCE = {
    'hydrogen_bonds': 2.9, 'water_bridges': 2.9, 'covalent': 1.8, 'metal_coordination': 2.2,
    'ionic': 3.5, 'salt_bridge': 3.5, 'halogen_bonds': 3.0, 'pi_pi_stacking': 3.8,
    'cation_pi': 4.0, 'pi_cation': 4.0, 'hydrophobic': 3.5, 'carbon_pi': 4.0,
    'donor_pi': 3.5, 'amide_pi': 3.5, 'alkyl_pi': 4.0, 'attractive_charge': 3.5,
    'repulsion': 3.0,
}

_RC = {
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'Liberation Sans', 'Nimbus Sans', 'DejaVu Sans'],
    'font.size': 6, 'axes.labelsize': 7, 'axes.titlesize': 7,
    'xtick.labelsize': 5.5, 'ytick.labelsize': 6, 'legend.fontsize': 5.5,
    'text.color': INK, 'axes.labelcolor': INK, 'axes.edgecolor': INK,
    'xtick.color': INK, 'ytick.color': INK,
    'axes.linewidth': 0.5, 'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
    'xtick.major.size': 2, 'ytick.major.size': 2, 'xtick.major.pad': 2, 'ytick.major.pad': 2,
    'axes.spines.top': False, 'axes.spines.right': False,
    'svg.fonttype': 'none', 'pdf.fonttype': 42,
}


def _resolve_report_panel(panel):
    key = str(panel or '').strip().lower()
    if key in _REPORT_ALIASES:
        return _REPORT_ALIASES[key]
    raise ValueError(
        f"Unknown report panel {panel!r}. "
        "Use one of: 'a' ('map'), 'b' ('counts'), 'c' ('distances'), 'd' ('profile'), 'e' ('score')."
    )


def _resolve_report_panels(panels):
    if panels is None:
        return list(REPORT_PANELS)
    if isinstance(panels, str):
        panels = [panels]
    out = []
    for p in panels:
        k = _resolve_report_panel(p)
        if k not in out:
            out.append(k)
    return out


def _label(itype):
    return INTERACTION_STYLE[itype][0] if itype in INTERACTION_STYLE \
        else itype.replace('_', ' ').capitalize()


def _colour(itype):
    return FAMILY_COLOUR.get(itype, INK)


def _panel(fig, ax, letter, heading, dx=0.0):
    """Panel letter (8 pt bold) and a compact heading, at a fixed offset."""
    box = ax.get_position()
    x, y = box.x0 - dx, box.y1 + 0.012
    fig.text(x, y, letter, fontsize=8, fontweight='bold', ha='left', va='bottom')
    fig.text(x + 0.022, y + 0.0015, heading, fontsize=7, ha='left', va='bottom')


def _prepare_report_context(mapper):
    if not getattr(mapper, 'interactions', None) or not any(mapper.interactions.values()):
        mapper.detect_interactions()
    present = {t: v for t, v in mapper.interactions.items() if v}
    if not present:
        return None
    order = [t for t in _TYPE_ORDER if t in present] + \
            [t for t in present if t not in _TYPE_ORDER]
    solvent = set(getattr(mapper, 'solvent_accessible', ()) or ())
    residues = {}
    for itype in order:
        for c in present[itype]:
            res = c.get('protein_residue')
            if res is None:
                continue
            key = (res.get_parent().id, res.id[1], res.resname.strip())
            best = residues.setdefault(key, {})
            best[itype] = min(best.get(itype, 99.0), float(c['distance']))
    res_keys = sorted(residues)
    truncated = len(res_keys) > 32
    if truncated:
        keep = sorted(res_keys, key=lambda k: (-len(residues[k]), min(residues[k].values())))[:32]
        res_keys = sorted(keep)
    multi_chain = len({k[0] for k in residues}) > 1
    try:
        affinity = mapper.estimate_binding_affinity()
    except Exception:
        affinity = None

    return {
        'present': present,
        'order': order,
        'n_types': len(order),
        'rows': np.arange(len(order)),
        'labels': [_label(t) for t in order],
        'solvent': solvent,
        'residues': residues,
        'res_keys': res_keys,
        'truncated': truncated,
        'multi_chain': multi_chain,
        'n_contacts': sum(len(v) for v in present.values()),
        'affinity': affinity,
    }


def _draw_rep_panel_a(mapper, ax, ctx, fig, standalone=False):
    width_in = min(ax.get_position().width * fig.get_figwidth(),
                   ax.get_position().height * fig.get_figheight())
    info = draw_interaction_diagram(mapper, ax=ax, theme={
        'scale': width_in / (9.2 if standalone else 10.6),
        'min_font': 6 if standalone else 5,
        'badge_step': 0.9, 'badge_start': 0.75, 'weight': 'normal', 'ink': INK,
        'colours': {t: _colour(t) for t in INTERACTION_STYLE},
        'box_fill': '#F6F6F6', 'box_edge': '#9A9A9A', 'solvent_edge': EXPOSED,
        'atom_colours': {'N': '#3C5488', 'O': '#E64B35', 'S': '#F39B7F', 'P': '#F39B7F',
                         'F': '#00A087', 'CL': '#00A087', 'BR': '#00A087', 'I': '#00A087'},
    })
    return 'Interaction map', info


def _draw_rep_panel_b(mapper, ax, ctx, standalone=False):
    present, order, rows, labels = ctx['present'], ctx['order'], ctx['rows'], ctx['labels']
    counts = [len(present[t]) for t in order]
    ax.barh(rows, counts, height=0.62, color=[_colour(t) for t in order], linewidth=0)
    for y, n in zip(rows, counts):
        ax.text(n + max(counts) * 0.03, y, str(n), va='center', fontsize=7.5 if standalone else 5.5)
    ax.set_yticks(rows)
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlim(0, max(counts) * 1.15)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
    ax.set_xlabel('Contacts (n)')
    ax.tick_params(axis='y', length=0)
    return 'Contacts by type', {}


def _draw_rep_panel_c(mapper, ax, ctx, standalone=False):
    present, order, rows, labels = ctx['present'], ctx['order'], ctx['rows'], ctx['labels']
    n_types = ctx['n_types']
    for y, t in zip(rows, order):
        d = sorted(float(c['distance']) for c in present[t])
        offsets = (np.arange(len(d)) - (len(d) - 1) / 2) * min(0.14, 0.6 / max(len(d), 1))
        if t in TYPICAL_DISTANCE:
            ax.plot([TYPICAL_DISTANCE[t]] * 2, [y - 0.36, y + 0.36], color=INK, lw=0.8 if standalone else 0.6, zorder=2)
        ax.scatter(d, y + offsets, s=22 if standalone else 9, color=_colour(t), edgecolors='white',
                   linewidths=0.4 if standalone else 0.3, zorder=3)
    ax.set_yticks(rows)
    ax.set_yticklabels(labels)
    ax.set_ylim(n_types - 0.4, -0.6)
    ax.set_xlabel('Distance (Å)')
    ax.tick_params(axis='y', length=0)
    ax.grid(axis='x', color=GRID, lw=0.4, zorder=0)
    ax.set_axisbelow(True)
    ax.text(1.0, 1.02, '│ typical distance', transform=ax.transAxes, ha='right',
            va='bottom', fontsize=6.5 if standalone else 5, color='#6b6b6b')
    return 'Contact distances', {}


def _draw_rep_panel_d(mapper, ax, ctx, standalone=False):
    order, labels, n_types = ctx['order'], ctx['labels'], ctx['n_types']
    residues, res_keys, solvent = ctx['residues'], ctx['res_keys'], ctx['solvent']
    multi_chain = ctx['multi_chain']
    res_label = lambda k: f"{k[2]} {k[1]}" + (f" {k[0]}" if multi_chain else "")
    cols = np.arange(len(res_keys))
    for y in range(n_types + 1):
        ax.axhline(y, color=GRID, lw=0.4, zorder=0)
    for x, key in zip(cols, res_keys):
        for y, t in enumerate(order):
            if t in residues[key]:
                ax.scatter(x, y, s=34 if standalone else 20, color=_colour(t), linewidths=0, zorder=3)
        is_exp = (mapper.is_residue_solvent_accessible((key[0], key[2], key[1]))
                  if hasattr(mapper, 'is_residue_solvent_accessible')
                  else (key[2], key[1]) in solvent)
        if is_exp:
            ax.scatter(x, n_types, s=28 if standalone else 16, facecolors='white', edgecolors=EXPOSED,
                       linewidths=1.0 if standalone else 0.9, zorder=3)
    ax.set_yticks(np.arange(n_types + 1))
    ax.set_yticklabels(labels + ['Solvent exposed'])
    ax.set_ylim(n_types + 0.6, -0.6)
    ax.set_xticks(cols)
    ax.set_xticklabels([res_label(k) for k in res_keys], rotation=90)
    ax.set_xlim(-0.7, len(res_keys) - 0.3)
    ax.tick_params(length=0)
    for side in ('left', 'bottom'):
        ax.spines[side].set_visible(False)
    heading = 'Residue profile' + (' (32 residues with most contacts)' if ctx['truncated'] else '')
    return heading, {}


def _draw_rep_panel_e(mapper, ax, ctx, standalone=False):
    affinity, present = ctx['affinity'], ctx['present']
    if affinity:
        items = [(k, v['contribution_kcal_mol']) for k, v in affinity['breakdown'].items()
                 if isinstance(v, dict) and 'contribution_kcal_mol' in v]
        items.sort(key=lambda kv: (_TYPE_ORDER.index(kv[0]) if kv[0] in _TYPE_ORDER else 99))
        ys = np.arange(len(items))
        for y, (k, v) in zip(ys, items):
            penalty = k not in present
            ax.barh(y, v, height=0.62, linewidth=0.5 if penalty else 0,
                    color='white' if penalty else _colour(k),
                    edgecolor=INK, hatch='////' if penalty else None)
        ax.axvline(0, color=INK, lw=0.6)
        ax.set_yticks(ys)
        ax.set_yticklabels([_label(k) if k in present else
                            k.replace('_', ' ').capitalize() for k, _ in items])
        ax.invert_yaxis()
        ax.tick_params(axis='y', length=0)
        ax.set_xlabel('Score contribution (kcal/mol scale)')
        total = f"{affinity['score']:.2f}".replace('-', '−')
        ax.text(1.0, 1.02, f"total {total}", transform=ax.transAxes, ha='right',
                va='bottom', fontsize=7.0 if standalone else 5.5)
    else:
        ax.axis('off')
        ax.text(0.5, 0.5, 'Interaction score unavailable', ha='center', va='center',
                transform=ax.transAxes, fontsize=7.5 if standalone else 6)
    return 'Interaction score', {}


def draw_report_panel(
    mapper,
    panel='a',
    output_file=None,
    dpi=300,
    title=None,
    figsize=None,
    ax=None,
    return_fig=False,
):
    """
    Draw a single standalone panel (``'a'``..``'e'``) from the 5-panel graphical
    interaction report.

    Pass ``ax=`` to draw into your own Matplotlib axes, ``output_file=`` to save
    to disk, or omit ``output_file`` (or set ``return_fig=True``) to receive a
    live Matplotlib ``Figure`` for inline Jupyter Notebook display.
    """
    pkey = _resolve_report_panel(panel)
    ctx = _prepare_report_context(mapper)
    if ctx is None:
        logger.warning("No interactions detected; skipping report panel '%s'.", pkey)
        return None

    rc_single = {
        **_RC,
        'font.size': 8.0, 'axes.labelsize': 9.0, 'axes.titlesize': 9.5,
        'xtick.labelsize': 7.5, 'ytick.labelsize': 8.0, 'legend.fontsize': 7.5,
    }
    default_sizes = {
        'a': (6.8, 6.8),
        'b': (5.8, 4.0),
        'c': (6.0, 4.0),
        'd': (7.2, 4.2),
        'e': (5.8, 4.2),
    }

    with plt.rc_context(rc_single):
        if ax is not None:
            if pkey == 'a':
                heading, _ = _draw_rep_panel_a(mapper, ax, ctx, ax.figure, standalone=True)
            else:
                fn = {'b': _draw_rep_panel_b, 'c': _draw_rep_panel_c,
                      'd': _draw_rep_panel_d, 'e': _draw_rep_panel_e}[pkey]
                heading, _ = fn(mapper, ax, ctx, standalone=True)
            ax.set_title(title or heading, loc='left', fontsize=9.5, fontweight='bold', pad=8)
            return ax.figure if return_fig else ax

        fig = plt.figure(figsize=figsize or default_sizes[pkey], facecolor='white')
        if pkey == 'a':
            ax_p = fig.add_axes([0.03, 0.10, 0.94, 0.80])
            heading, info = _draw_rep_panel_a(mapper, ax_p, ctx, fig, standalone=True)
            fams = [(lab, col) for lab, col, members in FAMILIES if any(t in ctx['present'] for t in members)]
            handles = [Line2D([0], [0], color=col, lw=1.8, label=lab) for lab, col in fams]
            if info.get('any_solvent'):
                handles.append(Line2D([0], [0], marker='s', ls='', ms=5.5, mfc='#F6F6F6', mec=EXPOSED,
                                      mew=1.2, label='Solvent-exposed residue'))
            if handles:
                fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.5, 0.015),
                           ncol=min(3, len(handles)), frameon=False, handlelength=1.6, columnspacing=1.2)
        else:
            rect = {'b': [0.26, 0.16, 0.68, 0.72],
                    'c': [0.26, 0.16, 0.68, 0.72],
                    'd': [0.22, 0.24, 0.74, 0.64],
                    'e': [0.30, 0.18, 0.64, 0.68]}[pkey]
            ax_p = fig.add_axes(rect)
            fn = {'b': _draw_rep_panel_b, 'c': _draw_rep_panel_c,
                  'd': _draw_rep_panel_d, 'e': _draw_rep_panel_e}[pkey]
            heading, _ = fn(mapper, ax_p, ctx, standalone=True)

        base = os.path.splitext(os.path.basename(str(mapper.structure_file)))[0]
        lig = getattr(mapper.ligand_residue, 'resname', '').strip()
        head = title or (f"{base} · {lig} — {heading}" if lig else f"{base} — {heading}")
        fig.text(0.035, 0.96, head, fontsize=10.0, fontweight='bold', ha='left', va='top')

        if output_file is not None:
            out_dir = os.path.dirname(os.path.abspath(output_file))
            if out_dir:
                os.makedirs(out_dir, exist_ok=True)
            fig.savefig(output_file, dpi=dpi, facecolor='white')
            if return_fig:
                return fig
            plt.close(fig)
            logger.info("Report panel '%s' saved to %s", pkey, output_file)
            return output_file

        return fig


def draw_report_figure(
    mapper,
    output_file='interaction_report.png',
    dpi=300,
    save_panels=False,
    panels=None,
    return_fig=False,
):
    """
    Draw the five-panel graphical report for an analysed mapper.

    ``output_file`` may end in .png, .pdf or .svg (text stays editable in the
    vector formats).  Set ``save_panels=True`` (or pass ``panels=('a', 'c')``)
    to also save each panel individually as ``<stem>_panel_a<ext>``, etc.
    Set ``return_fig=True`` (or ``output_file=None``) to return the Matplotlib
    ``Figure`` for inline Jupyter Notebook display.
    """
    ctx = _prepare_report_context(mapper)
    if ctx is None:
        logger.warning("No interactions detected; skipping plots.")
        return None

    present = ctx['present']
    order = ctx['order']
    residues = ctx['residues']
    solvent = ctx['solvent']
    affinity = ctx['affinity']

    with plt.rc_context(_RC):
        fig = plt.figure(figsize=(7.2, 7.7), facecolor='white')

        lig = mapper.ligand_residue
        base = os.path.splitext(os.path.basename(str(mapper.structure_file)))[0]
        fig.text(0.02, 0.987, f"{base} · ligand {lig.resname.strip()} "
                 f"(chain {lig.get_parent().id}, residue {lig.id[1]})",
                 fontsize=7, fontweight='bold', va='top')
        facts = [f"{ctx['n_contacts']} contact{'s' if ctx['n_contacts'] != 1 else ''} with "
                 f"{len(residues)} residue{'s' if len(residues) != 1 else ''}"]
        if 'hydrogen_bonds' in present:
            hb = min(present['hydrogen_bonds'], key=lambda c: c['distance'])
            r = hb['protein_residue']
            facts.append(f"{len(present['hydrogen_bonds'])} hydrogen bond"
                         f"{'s' if len(present['hydrogen_bonds']) != 1 else ''}, closest "
                         f"{r.resname.strip()} {r.id[1]} {hb['protein_atom'].get_name().strip()}"
                         f"–{hb['ligand_atom'].get_name().strip()} at {hb['distance']:.2f} Å")
        exposed = sum(
            1 for k in residues
            if (mapper.is_residue_solvent_accessible((k[0], k[2], k[1]))
                if hasattr(mapper, 'is_residue_solvent_accessible')
                else (k[2], k[1]) in solvent)
        )
        if solvent:
            facts.append(f"{exposed} of {len(residues)} contact residues solvent exposed")
        if affinity:
            facts.append(f"interaction score {affinity['score']:.1f}".replace('-', '−'))
        fig.text(0.02, 0.968, "  ·  ".join(facts), fontsize=6, va='top')

        # a: interaction map
        ax_a = fig.add_axes([0.015, 0.385, 0.585, 0.535])
        _, info = _draw_rep_panel_a(mapper, ax_a, ctx, fig, standalone=False)
        _panel(fig, ax_a, 'a', 'Interaction map', dx=-0.005)

        fams = [(lab, col) for lab, col, members in FAMILIES if any(t in present for t in members)]
        handles = [Line2D([0], [0], color=col, lw=1.6, label=lab) for lab, col in fams]
        if info.get('any_solvent'):
            handles.append(Line2D([0], [0], marker='s', ls='', ms=5, mfc='#F6F6F6', mec=EXPOSED,
                                  mew=1.2, label='Solvent-exposed residue'))
        fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(0.02, 0.378), ncol=3,
                   frameon=False, handlelength=1.6, columnspacing=1.4, handletextpad=0.5,
                   borderaxespad=0, labelspacing=0.35)
        badges = "   ".join(f"{INTERACTION_STYLE[t][3]} {_label(t).lower()}"
                            for t in order if t in INTERACTION_STYLE)
        fig.text(0.02, 0.338, "Badges:  " + badges, fontsize=5, va='top', color='#6b6b6b', wrap=True)

        # b: contacts by type
        ax_b = fig.add_axes([0.735, 0.70, 0.245, 0.22])
        _draw_rep_panel_b(mapper, ax_b, ctx, standalone=False)
        _panel(fig, ax_b, 'b', 'Contacts by type', dx=0.115)

        # c: contact distances
        ax_c = fig.add_axes([0.735, 0.39, 0.245, 0.22])
        _draw_rep_panel_c(mapper, ax_c, ctx, standalone=False)
        _panel(fig, ax_c, 'c', 'Contact distances', dx=0.115)

        # d: residue profile
        ax_d = fig.add_axes([0.135, 0.08, 0.50, 0.185])
        heading_d, _ = _draw_rep_panel_d(mapper, ax_d, ctx, standalone=False)
        _panel(fig, ax_d, 'd', heading_d, dx=0.115)

        # e: estimated free energy
        ax_e = fig.add_axes([0.795, 0.08, 0.185, 0.185])
        _draw_rep_panel_e(mapper, ax_e, ctx, standalone=False)
        if affinity:
            fig.text(0.98, 0.012, 'Empirical, uncalibrated; not a binding free energy. Hatched = penalty',
                     fontsize=5, ha='right', va='bottom', color='#6b6b6b')
        _panel(fig, ax_e, 'e', 'Interaction score', dx=0.135)

        if output_file is not None:
            out_dir = os.path.dirname(os.path.abspath(output_file))
            if out_dir:
                os.makedirs(out_dir, exist_ok=True)
            fig.savefig(output_file, dpi=dpi, facecolor='white')
            if not return_fig:
                plt.close(fig)

    if (save_panels or panels is not None) and output_file is not None:
        stem, ext = os.path.splitext(output_file)
        ext = ext or '.png'
        for pkey in _resolve_report_panels(panels):
            draw_report_panel(
                mapper,
                panel=pkey,
                output_file=f"{stem}_panel_{pkey}{ext}",
                dpi=dpi,
            )

    if output_file is not None:
        logger.info(f"Graphical interaction report saved to {output_file}")
    if return_fig or output_file is None:
        return fig
    return output_file
