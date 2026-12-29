"""
Secondary-Structure Coupling & Second-Shell Wiring Diagram (``--diagrams wiring``,
``analyze_wiring``, ``draw_wiring_diagram``).

Zero extra dependencies (pure NumPy + Matplotlib + BioPython):
* Parses PDB ``HELIX`` / ``SHEET`` records (with an automatic Cα local-geometry
  secondary-structure fallback for mmCIF/PDBQT files without header records).
* Partitions the bound ligand into 3 spatial chemical zones along its principal
  PCA axis (Deep Pocket End, Core Anchor, Solvent Rim) and maps every first-shell
  contacting residue onto its secondary-structure motif.
* Auto-discovers direct **second-shell intra-protein salt bridges & H-bond
  relays** (such as kinase ``LYS 721 – GLU 738`` and ``LYS 721 – ASP 831``)
  stabilizing the binding pocket.
* Renders a Nature 183 mm 3-panel mechanism-of-action figure:
    a) Architectural protein backbone rail (α-helices, β-strand chevrons, loops)
       with upper second-shell relay arcs and lower Bezier ligand-coupling ribbons.
    b) Mechanical clamping ``AtomicDockExplain`` ΔE per structural motif.
    c) ``Structural Motif × Ligand Zone`` bridge matrix.
"""
import logging
import os

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Patch, PathPatch, Polygon
from matplotlib.path import Path as MplPath

from .diagram import _PRIORITY, _element
from .energy_attribution import attribute_energies
from .figure_parts import apply_nature_typography, colours, residue_label, type_colour
from .pocket_section import _HYDROPHOBIC_SET, _pca_frame

logger = logging.getLogger("pandamap")

_NPG_TEAL = '#00A087'
_NPG_RED = '#E64B35'
_NPG_BLUE = '#3C5488'
_NPG_GOLD = '#D97706'
_NPG_VIOLET = '#6D599E'

_CHARGED_POS = {'LYS': frozenset({'NZ'}), 'ARG': frozenset({'NH1', 'NH2', 'NE'}), 'HIS': frozenset({'ND1', 'NE2'})}
_CHARGED_NEG = {'ASP': frozenset({'OD1', 'OD2'}), 'GLU': frozenset({'OE1', 'OE2'})}


def _is_dark_theme(theme):
    c = colours(theme)
    paper = to_rgb(c.get('paper', '#ffffff'))
    return (0.299 * paper[0] + 0.587 * paper[1] + 0.114 * paper[2]) < 0.45


def _parse_sse_segments(mapper):
    """Parse PDB HELIX/SHEET records, falling back to Cα distance geometry when absent."""
    segs = []
    struct_path = str(getattr(mapper, 'structure_file', '') or '')
    if struct_path and os.path.isfile(struct_path):
        try:
            with open(struct_path, 'r', encoding='utf-8', errors='replace') as fh:
                for ln in fh:
                    if ln.startswith('HELIX ') and len(ln) >= 38:
                        ch = ln[19:20].strip() or 'A'
                        try:
                            s, e = int(ln[21:25].strip()), int(ln[33:37].strip())
                            hid = ln[11:14].strip() or 'H'
                            segs.append(('H', ch, s, e, f'α{hid}'))
                        except ValueError:
                            pass
                    elif ln.startswith('SHEET ') and len(ln) >= 38:
                        ch = ln[21:22].strip() or 'A'
                        try:
                            s, e = int(ln[22:26].strip()), int(ln[33:37].strip())
                            sid = ln[7:10].strip() or 'E'
                            segs.append(('E', ch, s, e, f'β{sid}'))
                        except ValueError:
                            pass
        except OSError:
            pass
    if segs:
        segs.sort(key=lambda t: (t[1], t[2]))
        return segs

    # Cα i->i+3 geometry fallback for mmCIF/PDBQT files without header SSE records
    h_idx, e_idx = 0, 0
    for chain in mapper.structure[0]:
        ca_list = [(int(r.id[1]), r['CA'].coord) for r in chain if 'CA' in r and r.id[0] == ' ']
        if len(ca_list) < 5:
            continue
        kinds = ['L'] * len(ca_list)
        for i in range(len(ca_list) - 3):
            d3 = float(np.linalg.norm(ca_list[i + 3][1] - ca_list[i][1]))
            if 4.7 <= d3 <= 5.9:
                kinds[i] = kinds[i + 1] = kinds[i + 2] = 'H'
            elif 8.5 <= d3 <= 11.2:
                if kinds[i] == 'L':
                    kinds[i] = 'E'
                if kinds[i + 1] == 'L':
                    kinds[i + 1] = 'E'
        i = 0
        while i < len(kinds):
            k = kinds[i]
            j = i
            while j + 1 < len(kinds) and kinds[j + 1] == k:
                j += 1
            if k == 'H' and (j - i + 1) >= 4:
                h_idx += 1
                segs.append(('H', chain.id, ca_list[i][0], ca_list[j][0], f'α{h_idx}'))
            elif k == 'E' and (j - i + 1) >= 3:
                e_idx += 1
                segs.append(('E', chain.id, ca_list[i][0], ca_list[j][0], f'β{e_idx}'))
            i = j + 1
    segs.sort(key=lambda t: (t[1], t[2]))
    return segs


def _motif_label(rnum, kind, sse_name):
    if kind == 'H':
        return f"Helix {sse_name}"
    if kind == 'E':
        return f"Strand {sse_name}"
    return f"Loop {rnum}"


def analyze_wiring(mapper):
    """
    Build the secondary-structure coupling & second-shell intra-protein relay
    data structure for ``mapper``.
    """
    lig_atoms = [a for a in mapper.ligand_atoms if _element(a) != 'H']
    lig_3d = np.array([a.coord for a in lig_atoms], dtype=float)
    prot_3d = np.array([
        a.coord for ch in mapper.structure[0] for res in ch
        if res != mapper.ligand_residue and res.resname.strip().upper() not in ('HOH', 'WAT')
        for a in res if _element(a) != 'H'
    ], dtype=float)
    origin, R = _pca_frame(lig_3d, prot_3d if len(prot_3d) else lig_3d)
    lig_local = (lig_3d - origin) @ R.T

    segs = _parse_sse_segments(mapper)
    energy = attribute_energies(mapper)
    de_map = {}
    for row in energy['residues']:
        ro = row['res']
        de_map[(ro.get_parent().id, int(ro.id[1]))] = float(row['total'])

    x_lo, x_hi = float(lig_local[:, 0].min()), float(lig_local[:, 0].max())
    span = max(1e-4, x_hi - x_lo)
    x_t1 = x_lo + span * 0.34
    x_t2 = x_lo + span * 0.66

    def lig_frag_idx(la):
        loc = (la.coord - origin) @ R.T
        if loc[0] < x_t1:
            return 0
        if loc[0] < x_t2:
            return 1
        return 2

    chains_seen = {
        c['protein_residue'].get_parent().id
        for items in (mapper.interactions or {}).values()
        for c in items if c.get('protein_residue') is not None
    }
    multi_chain = len(chains_seen) > 1

    contact_res = {}
    for itype, items in (mapper.interactions or {}).items():
        for c in items:
            res = c.get('protein_residue')
            la = c.get('ligand_atom')
            if res is None or la is None:
                continue
            ch = res.get_parent().id
            rnum = int(res.id[1])
            key = (ch, rnum)
            fi = lig_frag_idx(la)
            if key not in contact_res:
                contact_res[key] = {
                    'res': res, 'ch': ch, 'rnum': rnum,
                    'label': residue_label(res, multi_chain),
                    'best_type': itype, 'best_dist': float(c['distance']),
                    'frags': {fi}, 'types': {itype},
                    'dE': de_map.get(key, 0.0),
                }
            else:
                contact_res[key]['frags'].add(fi)
                contact_res[key]['types'].add(itype)
                if _PRIORITY.get(itype, 99) < _PRIORITY.get(contact_res[key]['best_type'], 99):
                    contact_res[key]['best_type'] = itype
                    contact_res[key]['best_dist'] = float(c['distance'])

    ordered_res = sorted(contact_res.values(), key=lambda r: (r['ch'], r['rnum']))

    def sse_of(ch, rnum):
        for kind, sch, s, e, name in segs:
            if sch == ch and s <= rnum <= e:
                return (kind, s, e, name)
        return ('L', rnum - 2, rnum + 2, f'Loop {rnum}')

    for r in ordered_res:
        r['sse'] = sse_of(r['ch'], r['rnum'])

    # Second-shell intra-protein salt bridges & sidechain H-bond relays
    relays = []
    for i in range(len(ordered_res)):
        for j in range(i + 1, len(ordered_res)):
            r1, r2 = ordered_res[i], ordered_res[j]
            if r1['ch'] == r2['ch'] and abs(r1['rnum'] - r2['rnum']) <= 2:
                continue
            rn1, rn2 = r1['res'].resname.strip().upper(), r2['res'].resname.strip().upper()
            pa1 = [a for a in r1['res'] if _element(a) in ('N', 'O')]
            pa2 = [a for a in r2['res'] if _element(a) in ('N', 'O')]
            best_rel = None
            for a1 in pa1:
                for a2 in pa2:
                    d = float(np.linalg.norm(a1.coord - a2.coord))
                    n1, n2 = a1.get_name().strip(), a2.get_name().strip()
                    is_sb = (
                        (rn1 in _CHARGED_POS and n1 in _CHARGED_POS[rn1] and rn2 in _CHARGED_NEG and n2 in _CHARGED_NEG[rn2])
                        or (rn2 in _CHARGED_POS and n2 in _CHARGED_POS[rn2] and rn1 in _CHARGED_NEG and n1 in _CHARGED_NEG[rn1])
                    )
                    if is_sb and d <= 4.2:
                        cand = ('Salt bridge', d, n1, n2)
                    elif d <= 3.45 and not (n1 in ('N', 'O') and n2 in ('N', 'O')):
                        cand = ('H-bond relay', d, n1, n2)
                    else:
                        cand = None
                    if cand and (best_rel is None or cand[1] < best_rel[1]):
                        best_rel = cand
            if best_rel:
                relays.append((i, j, best_rel[0], best_rel[1], best_rel[2], best_rel[3]))

    # Group contacting residues into contiguous structural motif blocks
    domain_groups = []
    cur_grp = None
    for idx, r in enumerate(ordered_res):
        if cur_grp is None or r['ch'] != cur_grp['ch'] or (r['rnum'] - cur_grp['end_num'] > 10):
            kind = r['sse'][0]
            cur_grp = {
                'ch': r['ch'], 'start_idx': idx, 'end_idx': idx,
                'start_num': r['rnum'], 'end_num': r['rnum'],
                'kind': kind, 'name': _motif_label(r['rnum'], kind, r['sse'][3]),
                'dE': r['dE'], 'n': 1,
            }
            domain_groups.append(cur_grp)
        else:
            cur_grp['end_idx'] = idx
            cur_grp['end_num'] = r['rnum']
            cur_grp['dE'] += r['dE']
            cur_grp['n'] += 1
            if cur_grp['kind'] == 'L' and r['sse'][0] != 'L':
                cur_grp['kind'] = r['sse'][0]
                cur_grp['name'] = _motif_label(cur_grp['start_num'], r['sse'][0], r['sse'][3])

    return {
        'residues': ordered_res,
        'domains': domain_groups,
        'relays': relays,
        'energy': energy,
    }


def draw_wiring_diagram(mapper, output_file='wiring_diagram.png', dpi=300,
                        title=None, theme=None):
    """
    Draw PandaMap's **Secondary-Structure Coupling & Second-Shell Wiring Diagram**
    (``--diagrams wiring``).
    """
    apply_nature_typography()
    dark = _is_dark_theme(theme)
    c_theme = colours(theme)
    bg = c_theme.get('paper', '#0E1218' if dark else '#FFFFFF')
    ink = c_theme.get('ink', '#E8EEF5' if dark else '#1A202C')
    sub_ink = '#9AA6B8' if dark else '#526071'
    grid_col = '#242C38' if dark else '#E5EAF0'
    badge_bg = '#1A202C' if dark else '#FFFFFF'
    rail_col = '#334155' if dark else '#CBD5E1'

    W = analyze_wiring(mapper)
    ordered_res = W['residues']
    domain_groups = W['domains']
    relays = W['relays']
    energy = W['energy']

    fig = plt.figure(figsize=(11.2, 7.4), facecolor=bg)
    gs_top = fig.add_gridspec(1, 1, left=0.035, right=0.965, top=0.845, bottom=0.43)
    gs_bot = fig.add_gridspec(1, 2, width_ratios=[1.25, 1.0], left=0.14, right=0.965, top=0.355, bottom=0.10, wspace=0.28)
    ax_w = fig.add_subplot(gs_top[0, 0])
    ax_mod = fig.add_subplot(gs_bot[0, 0])
    ax_rel = fig.add_subplot(gs_bot[0, 1])
    for a in (ax_w, ax_mod, ax_rel):
        a.set_facecolor(bg)

    if not ordered_res:
        ax_w.text(0.5, 0.5, 'No contacting residues detected for wiring diagram.',
                  ha='center', va='center', fontsize=10, color=sub_ink, transform=ax_w.transAxes)
        ax_w.axis('off')
        ax_mod.axis('off')
        ax_rel.axis('off')
    else:
        xs_rail = []
        cur_x = 1.0
        for idx, r in enumerate(ordered_res):
            if idx > 0:
                prev = ordered_res[idx - 1]
                gap = (r['rnum'] - prev['rnum']) if r['ch'] == prev['ch'] else 30
                cur_x += 1.65 if gap > 14 else (1.15 if gap > 4 else 0.92)
            xs_rail.append(cur_x)
        x_min_r = xs_rail[0] - 1.1
        x_max_r = max(xs_rail[-1] + 1.1, xs_rail[0] + 5.5)

        y_rail = 0.0
        y_lig = -2.45
        ax_w.plot([x_min_r + 0.2, x_max_r - 0.2], [y_rail, y_rail], color=rail_col, lw=2.2, zorder=1)

        mod_colors = {
            'H': '#A78BFA' if dark else _NPG_VIOLET,
            'E': '#60A5FA' if dark else _NPG_BLUE,
            'L': '#94A3B8' if dark else '#64748B',
        }
        for g in domain_groups:
            x0 = xs_rail[g['start_idx']] - 0.42
            x1 = xs_rail[g['end_idx']] + 0.42
            mcol = mod_colors.get(g['kind'], '#64748B')
            if g['kind'] == 'H':
                ax_w.add_patch(FancyBboxPatch((x0, y_rail - 0.24), x1 - x0, 0.48,
                                              boxstyle='round,pad=0.05,rounding_size=0.18',
                                              facecolor=mcol, edgecolor=bg, lw=1.0, alpha=0.24, zorder=2))
                tx = np.linspace(x0 + 0.08, x1 - 0.08, 40)
                ty = y_rail + 0.14 * np.sin((tx - x0) * 6.5)
                ax_w.plot(tx, ty, color=mcol, lw=1.1, alpha=0.60, zorder=2.5)
            elif g['kind'] == 'E':
                tip = min(0.32, (x1 - x0) * 0.28)
                poly = Polygon([
                    (x0, y_rail - 0.22), (x1 - tip, y_rail - 0.22), (x1, y_rail),
                    (x1 - tip, y_rail + 0.22), (x0, y_rail + 0.22),
                ], closed=True, facecolor=mcol, edgecolor=mcol, lw=0.9, alpha=0.22, zorder=2)
                ax_w.add_patch(poly)
            else:
                ax_w.add_patch(FancyBboxPatch((x0, y_rail - 0.16), x1 - x0, 0.32,
                                              boxstyle='round,pad=0.03,rounding_size=0.10',
                                              facecolor='#94A3B8', edgecolor=mcol, lw=0.7, alpha=0.20, zorder=2))
            tag_rng = f"{g['start_num']}–{g['end_num']}" if g['start_num'] != g['end_num'] else f"{g['start_num']}"
            ax_w.text(0.5 * (x0 + x1), y_rail + 0.44, f"{g['name']}\n({tag_rng})",
                      fontsize=6.1, fontweight='bold', color=mcol, ha='center', va='bottom', zorder=12)

        # Upper intra-protein second-shell relay arcs (cap top 6 for visual clarity)
        for idx_r, (i, j, kind, dist, _, _) in enumerate(relays[:6]):
            x1, x2 = xs_rail[i], xs_rail[j]
            span_x = abs(x2 - x1)
            h_arc = min(2.38, 1.12 + 0.14 * span_x + 0.24 * (idx_r % 2))
            rc = _NPG_RED if kind == 'Salt bridge' else ('#60A5FA' if dark else _NPG_BLUE)
            verts = [(x1, y_rail + 0.24), (x1, y_rail + h_arc), (x2, y_rail + h_arc), (x2, y_rail + 0.24)]
            path = MplPath(verts, [MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4])
            ax_w.add_patch(PathPatch(path, facecolor='none', edgecolor=rc,
                                     lw=1.7 if kind == 'Salt bridge' else 1.2,
                                     ls='-' if kind == 'Salt bridge' else '--', alpha=0.88, zorder=8))
            y_peak = y_rail + 0.24 * 0.25 + (y_rail + h_arc) * 0.75
            ax_w.text(0.5 * (x1 + x2), y_peak + 0.08,
                      f"{kind}: {ordered_res[i]['label']}–{ordered_res[j]['label']} ({dist:.1f} Å)",
                      fontsize=5.8, fontweight='bold', color=rc, ha='center', va='bottom', zorder=15,
                      bbox=dict(boxstyle='round,pad=0.14', facecolor=badge_bg, edgecolor=rc, lw=0.65, alpha=0.94))

        frag_names = ['Deep Pocket End\n(PCA −X Zone)', 'Ligand Core\n(Central Anchor)', 'Solvent-Rim End\n(PCA +X Zone)']
        frag_cols = ['#F59E0B' if dark else _NPG_GOLD, _NPG_TEAL, '#60A5FA' if dark else _NPG_BLUE]
        fx_centers = np.linspace(x_min_r + (x_max_r - x_min_r) * 0.17, x_max_r - (x_max_r - x_min_r) * 0.17, 3)
        fw = (x_max_r - x_min_r) * 0.24
        for fx, fname, fcol in zip(fx_centers, frag_names, frag_cols):
            ax_w.add_patch(FancyBboxPatch((fx - fw * 0.5, y_lig - 0.36), fw, 0.72,
                                          boxstyle='round,pad=0.05,rounding_size=0.14',
                                          facecolor=fcol, edgecolor=fcol, lw=1.2, alpha=0.16, zorder=5))
            ax_w.add_patch(FancyBboxPatch((fx - fw * 0.5, y_lig - 0.36), fw, 0.72,
                                          boxstyle='round,pad=0.05,rounding_size=0.14',
                                          facecolor='none', edgecolor=fcol, lw=1.2, zorder=6))
            ax_w.text(fx, y_lig, fname, fontsize=6.5, fontweight='bold', color=fcol,
                      ha='center', va='center', zorder=12)

        for idx, r in enumerate(ordered_res):
            xr = xs_rail[idx]
            col = type_colour(c_theme, r['best_type'])
            is_hb = r['best_type'] in ('hydrogen_bonds', 'water_bridges', 'ionic')
            lw_c = 1.9 if is_hb else (0.95 if r['best_type'] in _HYDROPHOBIC_SET else 1.35)
            for fi in sorted(r['frags']):
                fx = fx_centers[fi]
                verts = [(xr, y_rail - 0.22), (xr, -1.15), (fx, -1.30), (fx, y_lig + 0.38)]
                path = MplPath(verts, [MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4])
                ax_w.add_patch(PathPatch(path, facecolor='none', edgecolor=col, lw=lw_c,
                                         ls='-' if is_hb else (':' if r['best_type'] in _HYDROPHOBIC_SET else '--'),
                                         alpha=0.84 if is_hb else 0.54, zorder=4))
            sz = 42 + 42 * min(abs(r['dE']), 2.0)
            ax_w.scatter([xr], [y_rail], s=sz, color=col, edgecolors=bg, lw=0.95, zorder=10)
            y_off = -0.34 if idx % 2 == 0 else -0.66
            ax_w.text(xr, y_off, r['label'], fontsize=5.8, fontweight='bold' if is_hb else 'normal',
                      color=ink, ha='center', va='top', zorder=14,
                      bbox=dict(boxstyle='round,pad=0.11', facecolor=badge_bg, edgecolor=col, lw=0.55, alpha=0.92))

        ax_w.set_xlim(x_min_r, x_max_r)
        ax_w.set_ylim(y_lig - 0.55, 2.55)
        ax_w.axis('off')
        ax_w.text(0.0, 1.02, 'a', transform=ax_w.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
        ax_w.text(0.025, 1.02, 'Secondary-structure coupling rail, ligand domain clamp & second-shell intra-protein relays',
                  transform=ax_w.transAxes, fontsize=7.9, fontweight='bold', color=ink, va='bottom')

        # Panel b: Clamping ΔE per motif
        g_sorted = sorted(domain_groups, key=lambda g: g['dE'])
        ym = np.arange(len(g_sorted))
        m_vals = [g['dE'] for g in g_sorted]
        m_cols = [mod_colors.get(g['kind'], '#64748B') for g in g_sorted]
        ax_mod.barh(ym, m_vals, height=0.60, color=m_cols, alpha=0.86)
        ax_mod.axvline(0.0, color=ink, lw=0.75)
        ax_mod.set_yticks(ym)
        ax_mod.set_yticklabels([f"{g['name']} ({g['n']} res)" for g in g_sorted], fontsize=6.5, color=ink)
        ax_mod.invert_yaxis()
        ax_mod.set_xlabel('Summed AtomicDockExplain ΔE (kcal/mol)', fontsize=6.9, color=ink)
        ax_mod.tick_params(axis='x', labelsize=6.2, colors=sub_ink)
        ax_mod.grid(axis='x', color=grid_col, lw=0.5)
        ax_mod.set_axisbelow(True)
        for sp in ('top', 'right'):
            ax_mod.spines[sp].set_visible(False)
        ax_mod.spines['left'].set_color(grid_col)
        ax_mod.spines['bottom'].set_color(grid_col)
        ax_mod.text(-0.22, 1.06, 'b', transform=ax_mod.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
        ax_mod.text(-0.14, 1.06, 'Mechanical clamping ΔE by structural motif',
                    transform=ax_mod.transAxes, fontsize=7.9, fontweight='bold', color=ink, va='bottom')

        # Panel c: Motif × Ligand zone bridge |ΔE|
        mat = np.zeros((len(domain_groups), 3), dtype=float)
        for gi, g in enumerate(domain_groups):
            for r in ordered_res[g['start_idx']:g['end_idx'] + 1]:
                for fi in r['frags']:
                    mat[gi, fi] += max(0.2, abs(r['dE']))
        ax_rel.imshow(mat, aspect='auto', cmap='YlGnBu', vmin=0.0, vmax=max(1.0, float(mat.max())))
        for gi in range(mat.shape[0]):
            for fi in range(3):
                if mat[gi, fi] > 0.05:
                    tc = '#FFFFFF' if mat[gi, fi] > 0.55 * mat.max() else '#1A202C'
                    ax_rel.text(fi, gi, f"{mat[gi, fi]:.1f}", ha='center', va='center',
                                fontsize=6.4, fontweight='bold', color=tc)
        ax_rel.set_xticks([0, 1, 2])
        ax_rel.set_xticklabels(['Deep (−X)', 'Core', 'Rim (+X)'], fontsize=6.5, color=ink)
        ax_rel.set_yticks(np.arange(len(domain_groups)))
        ax_rel.set_yticklabels([g['name'] for g in domain_groups], fontsize=6.3, color=ink)
        ax_rel.tick_params(length=0)
        for sp in ax_rel.spines.values():
            sp.set_color(grid_col)
        ax_rel.text(-0.26, 1.06, 'c', transform=ax_rel.transAxes, fontsize=11, fontweight='bold', color=ink, va='bottom')
        ax_rel.text(-0.14, 1.06, 'Motif × ligand bridge |ΔE|', transform=ax_rel.transAxes,
                    fontsize=7.9, fontweight='bold', color=ink, va='bottom')

    stem = os.path.splitext(os.path.basename(str(mapper.structure_file)))[0].upper()
    lig_rn = mapper.ligand_residue.resname.strip()
    fig.text(0.035, 0.960, title or f"Secondary-structure coupling & second-shell wiring: {stem} · {lig_rn}",
             fontsize=12.4, fontweight='bold', color=ink, va='top')
    fig.text(0.035, 0.927,
             f"{len(ordered_res)} contacting residues spanning {len(domain_groups)} structural motifs  ·  "
             f"{len(relays)} direct intra-protein second-shell relays  ·  "
             f"AtomicDockExplain ΔE = {energy['totals']['total']:+.2f} kcal/mol",
             fontsize=7.7, color=sub_ink, va='top')

    handles = [
        Patch(facecolor='#A78BFA' if dark else _NPG_VIOLET, alpha=0.55, label='α-Helix segment'),
        Patch(facecolor='#60A5FA' if dark else _NPG_BLUE, alpha=0.55, label='β-Strand segment'),
        Patch(facecolor='#94A3B8', alpha=0.55, label='Loop / Hinge'),
        Line2D([0], [0], color=_NPG_RED, lw=1.7, label='2nd-shell salt bridge'),
        Line2D([0], [0], color='#60A5FA' if dark else _NPG_BLUE, lw=1.3, ls='--', label='2nd-shell H-bond relay'),
    ]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.50, 0.008),
               ncol=5, frameon=False, fontsize=6.4, labelcolor=ink)

    out_dir = os.path.dirname(os.path.abspath(output_file))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    fig.savefig(output_file, dpi=dpi, facecolor=bg)
    plt.close(fig)
    logger.info("Secondary-structure wiring diagram saved to: %s", output_file)
    return output_file
