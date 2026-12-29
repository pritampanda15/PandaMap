"""
Modern 2D interaction diagram for PandaMap.

Layout rules
------------
* The ligand is drawn as a skeletal formula in the centre.
* Every residue is placed on the side of the ligand it actually contacts, so
  interaction lines are short and rarely cross.
* Residue boxes are coloured by residue type; a blue outline marks solvent
  accessible residues.
* Contacts from one residue to the same ligand atom/ring share one line that
  carries one badge per interaction type.
* The legend sits below the plot and lists only what is present.
"""
import logging
import math
import os
from collections import defaultdict, deque

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyBboxPatch

from .ligand2d import element_of, find_bonds, layout_ligand, smallest_ring
from .ligand_charges import atom_display_label

logger = logging.getLogger("pandamap")

# interaction type -> (legend label, colour, line style, badge text), in priority order
INTERACTION_STYLE = {
    'covalent': ('Covalent', '#212529', '-', 'cov'),
    'metal_coordination': ('Metal coordination', '#b8860b', '-', 'M'),
    'hydrogen_bonds': ('Hydrogen bond', '#1a8f3c', '-', 'H'),
    'water_bridges': ('Water bridge', '#0b7285', '-', 'W'),
    'salt_bridge': ('Salt bridge', '#d9480f', '-', 'S'),
    'ionic': ('Ionic', '#e8590c', '-', 'I'),
    'attractive_charge': ('Attractive charge', '#1c7ed6', '-', '+'),
    'halogen_bonds': ('Halogen bond', '#0c8599', '-', 'X'),
    'pi_pi_stacking': ('π–π stacking', '#7048e8', '--', 'π'),
    'pi_cation': ('π–cation', '#c2255c', '--', 'π+'),
    'cation_pi': ('Cation–π', '#c2255c', '--', 'π+'),
    'donor_pi': ('Donor–π', '#e64980', '--', 'D'),
    'amide_pi': ('Amide–π', '#a0522d', '--', 'A'),
    'carbon_pi': ('Carbon–π', '#868e96', '--', 'C'),
    'alkyl_pi': ('Alkyl–π', '#4c7fb0', '--', 'Aπ'),
    'hydrophobic': ('Hydrophobic', '#868e96', ':', 'h'),
    'repulsion': ('Repulsion', '#e03131', ':', '!'),
}
_PRIORITY = {t: i for i, t in enumerate(INTERACTION_STYLE)}
# interactions that involve a ligand ring: their line points at the ring centre
_RING_TYPES = {'pi_pi_stacking', 'pi_cation', 'donor_pi', 'amide_pi', 'carbon_pi', 'alkyl_pi'}

RESIDUE_CLASSES = (
    ('Hydrophobic residue', '#e6f4d7', 'ALA VAL LEU ILE MET PHE TRP PRO'),
    ('Polar residue', '#e3eefb', 'SER THR ASN GLN TYR CYS GLY'),
    ('Positive residue', '#dcdcff', 'LYS ARG HIS'),
    ('Negative residue', '#ffdede', 'ASP GLU'),
)
_RESIDUE_CLASS = {name: (label, colour)
                  for label, colour, names in RESIDUE_CLASSES for name in names.split()}
_OTHER_RESIDUE = ('Other residue', '#f1f3f5')

ATOM_COLOURS = {'N': '#2845c7', 'O': '#d62828', 'S': '#b8930a', 'P': '#e8590c',
                'F': '#2b8a3e', 'CL': '#2b8a3e', 'BR': '#8b3a3a', 'I': '#7b2cbf'}
_SOLVENT_EDGE = '#3b9ad9'
_BOX_W, _BOX_H = 2.25, 0.86          # residue box, data units
_R_LIGAND = 3.4                      # half-extent of the ligand drawing
_R_RESIDUES = 8.6                    # minimum radius of the residue ring
_MERGE_DISTANCE = 2.3                # targets closer than this share one line
_MERGE_ANGLE = 13                    # ... or lines closer than this many degrees

# shared with the 3D contact view
_element, _ligand_bonds, _smallest_ring = element_of, find_bonds, smallest_ring


def _spread_angles(preferred, min_gap):
    """Move angles apart until neighbours are at least ``min_gap`` apart,
    staying as close as possible to the preferred directions.
    Returns (order, angles) with ``order`` indexing into ``preferred``."""
    n = len(preferred)
    order = sorted(range(n), key=lambda i: preferred[i])
    angles = np.array([preferred[i] for i in order], dtype=float)
    if n < 2:
        return order, angles
    min_gap = min(min_gap, 2 * math.pi / n * 0.97)
    for _ in range(1000):
        moved = False
        for i in range(n):
            j = (i + 1) % n
            gap = angles[j] - angles[i] + (2 * math.pi if j == 0 else 0.0)
            if gap < min_gap - 1e-9:
                shift = (min_gap - gap) / 2
                angles[i] -= shift
                angles[j] += shift
                moved = True
        if not moved:
            break
    return order, angles


def _box_edge(centre, target, pad=0.08, box_w=_BOX_W, box_h=_BOX_H):
    """Point where the segment centre->target leaves the residue box."""
    d = np.asarray(target, dtype=float) - centre
    norm = np.linalg.norm(d)
    if norm == 0:
        return np.array(centre, dtype=float)
    d /= norm
    tx = (box_w / 2 + pad) / abs(d[0]) if abs(d[0]) > 1e-9 else float('inf')
    ty = (box_h / 2 + pad) / abs(d[1]) if abs(d[1]) > 1e-9 else float('inf')
    return centre + d * min(tx, ty)


def draw_interaction_diagram(mapper, output_file='protein_ligand_interactions.png',
                             figsize=(11, 11.6), dpi=300, title=None,
                             show_distances=True, show_nearby_residues=False,
                             ax=None, theme=None, confidence=None,
                             show_pocket_contour=False):
    """
    Draw the 2D protein-ligand interaction diagram for an analysed mapper.

    Parameters
    ----------
    mapper : HybridProtLigMapper
        A mapper on which ``detect_interactions()`` has been run.
    output_file : str
        Image path; the extension selects the format (.png, .svg, .pdf, ...).
    figsize, dpi, title :
        Figure size in inches, resolution, and an optional custom title.
    show_distances : bool
        Print the donor-acceptor distance on hydrogen bonds.
    show_nearby_residues : bool
        Also show binding-site residues that have no specific interaction
        (drawn with a dashed outline and no line).
    confidence : bool, str, or dict, optional
        Overlay AlphaFold 3 / Boltz / Chai-1 confidence metrics (pLDDT & PAE)
        onto the 2D diagram:
        - ``True``: read per-atom/per-residue pLDDT from structure B-factors.
        - ``str``: path to an AF3 JSON, Boltz NPZ/JSON/dir, Chai-1 scores NPZ,
          or generic PAE JSON/NPZ.
        - ``dict``: pre-loaded confidence dict from ``load_confidence_data()``.

    ax, theme :
        For embedding the diagram in a larger figure: draw on ``ax`` instead
        of creating and saving a figure (no title or legend is added), with
        optional ``theme`` overrides - ``scale`` and ``min_font`` for text,
        ``colours`` (interaction type -> colour), ``ink``, ``box_fill``,
        ``box_edge``, ``solvent_edge``, ``weight`` and ``atom_colours``.
        A dict describing what was drawn is returned instead of a path.
        ``theme`` also applies to a saved figure; ``paper`` (background) and
        ``residue_fills`` (residue class label -> fill) complete a colour
        scheme - see ``pandamap.colorschemes``.

    Returns the path written.
    """
    conf = None
    if confidence is not None and confidence is not False:
        from .confidence import load_confidence_data, pae_colour, plddt_style, PLDDT_BANDS
        conf = load_confidence_data(mapper, None if confidence is True else confidence)
    has_pae = bool(conf and conf.get('has_pae'))
    box_w = 3.10 if has_pae else (2.52 if conf else _BOX_W)
    box_h = 1.16 if conf else _BOX_H
    # ---- ligand layout ---------------------------------------------------
    all_atoms = list(mapper.ligand_atoms)
    heavy = [a for a in all_atoms if _element(a) != 'H'] or all_atoms
    layout = layout_ligand(heavy)
    pts = np.array(layout['coords'], dtype=float)
    extent = np.abs(pts).max()
    unit = _R_LIGAND / extent if extent > 0 else 1.0     # drawing units per bond length
    unit = min(unit, 1.15)                               # small ligands are not blown up
    pts *= unit
    index = {id(a): i for i, a in enumerate(heavy)}
    heavy_xyz = np.array([a.coord for a in heavy])

    def atom_index(atom):
        """Index of the drawn atom for a ligand atom (hydrogens map to the
        heavy atom they are attached to)."""
        i = index.get(id(atom))
        if i is None:
            i = int(np.argmin(np.linalg.norm(heavy_xyz - atom.coord, axis=1)))
        return i

    bonds, neighbours = layout['bonds'], layout['neighbours']

    ligand_ids = {id(a) for a in all_atoms}
    partners = {}                     # id(metal) -> (symbol, xy, [donor_idx, ...], [dist, ...])

    def target_point(itype, contact):
        """(key, xy) of the point on the ligand a contact line should reach."""
        atom = contact['ligand_atom']
        i = atom_index(atom)
        if id(atom) not in ligand_ids:
            # e.g. a metal ion bridging protein and ligand: draw it as its
            # own node outside its coordinating ligand donor atom(s), joined
            # to every coordinating ligand donor by a gold coordination bond.
            if id(atom) not in partners:
                donors = contact.get('ligand_donor_atoms') or []
                donor_indices = []
                donor_dists = []
                for da in donors:
                    di = atom_index(da)
                    if di not in donor_indices:
                        donor_indices.append(di)
                        donor_dists.append(float(atom - da))
                if not donor_indices:
                    donor_indices = [i]
                    donor_dists = [float(atom - heavy[i])]
                anchor = pts[donor_indices].mean(axis=0)
                direction = anchor / (np.linalg.norm(anchor) or 1.0)
                if not direction.any():
                    direction = np.array([0.0, 1.0])
                xy = anchor + direction * 1.55
                partners[id(atom)] = (_element(atom).capitalize(), xy,
                                      donor_indices, donor_dists)
            return ('partner', id(atom)), partners[id(atom)][1]
        if itype in _RING_TYPES:
            ring = _smallest_ring(i, neighbours)
            if ring:
                return ('ring', tuple(sorted(ring))), pts[ring].mean(axis=0)
        return ('atom', i), pts[i]

    # ---- collect contacts per residue ------------------------------------
    contacts = defaultdict(lambda: defaultdict(list))   # residue -> target -> [(type, contact)]
    targets = {}
    for itype, items in mapper.interactions.items():
        for contact in items:
            res = contact.get('protein_residue')
            if res is None or contact.get('ligand_atom') is None:
                continue
            key = (res.resname.strip(), res.id[1], res.get_parent().id)
            tkey, xy = target_point(itype, contact)
            targets[tkey] = xy
            contacts[key][tkey].append((itype, contact))

    residues = list(contacts)
    preferred = []
    for key in residues:
        v = np.mean([targets[t] for t in contacts[key]], axis=0)
        preferred.append(math.atan2(v[1], v[0]))

    nearby = []
    if show_nearby_residues:
        shown = set(residues)
        by_chain = getattr(mapper, '_protein_residues_by_chain', None)
        if by_chain:
            nearby_candidates = [
                (chain_id, rname, rnum, res)
                for (chain_id, rname, rnum), res in sorted(by_chain.items())
                if ((rname, rnum) in mapper.interacting_residues
                    or (res.resname, rnum) in mapper.interacting_residues)
                and (rname, rnum, chain_id) not in shown
            ]
        else:
            shown_2 = {(k[0], k[1]) for k in residues}
            nearby_candidates = []
            for res_id in sorted(mapper.interacting_residues):
                residue = mapper.protein_residues.get(res_id)
                if res_id in shown_2 or residue is None:
                    continue
                nearby_candidates.append(
                    (residue.get_parent().id, res_id[0].strip(), res_id[1], residue)
                )
        for chain_id, rname, rnum, residue in nearby_candidates:
            xyz = np.array([a.coord for a in residue])
            dist = np.linalg.norm(xyz[:, None, :] - heavy_xyz[None, :, :], axis=2)
            v = pts[int(np.unravel_index(dist.argmin(), dist.shape)[1])]
            nearby.append((rname, rnum, chain_id))
            preferred.append(math.atan2(v[1], v[0]))
    everyone = residues + nearby

    # ---- place residues on a ring, near the atoms they touch --------------
    n = len(everyone)
    min_ring = (_R_RESIDUES + 0.9) if has_pae else ((_R_RESIDUES + 0.5) if conf else _R_RESIDUES)
    radius = max(min_ring, n * (box_w + 0.65) / (2 * math.pi))
    limit = radius + (2.2 if conf else 1.7)
    font = (min_ring + (2.2 if conf else 1.7)) / limit  # keep text in step with the boxes
    theme = dict(theme or {})
    font *= theme.get('scale', 1.0)
    fs = lambda size: max(theme.get('min_font', 0), size * font)
    weight = theme.get('weight', 'bold')
    ink = theme.get('ink', '#343a40')
    atom_colours = {**ATOM_COLOURS, **theme.get('atom_colours', {})}
    paper = theme.get('paper', 'white')
    is_dark = paper.lower() in ('#16181b', '#111111', '#000000', 'black')
    fills = theme.get('residue_fills', {})

    def colour_of(itype):
        default = INTERACTION_STYLE.get(itype, (itype, '#495057', '-', '?'))[1]
        return (theme.get('colours') or {}).get(itype, default)
    min_gap = max(math.radians(18), (box_w + 0.55) / radius) if conf else math.radians(18)
    order, angles = _spread_angles(preferred, min_gap)
    centre = {everyone[i]: np.array([math.cos(a), math.sin(a)]) * radius
              for i, a in zip(order, angles)}

    # Contacts of one residue whose lines would run on top of each other -
    # targets close together on the ligand, or seen from the residue under a
    # small angle - share a single line to the highest-priority target.
    def _overlapping(c, a, b):
        if np.linalg.norm(targets[a] - targets[b]) < _MERGE_DISTANCE:
            return True
        u, v = targets[a] - c, targets[b] - c
        cos = np.dot(u, v) / ((np.linalg.norm(u) * np.linalg.norm(v)) or 1.0)
        return cos > math.cos(math.radians(_MERGE_ANGLE))

    for key, by_target in contacts.items():
        ranked = sorted(by_target, key=lambda t: min(_PRIORITY.get(i, 99)
                                                     for i, _ in by_target[t]))
        merged = {}
        for tkey in ranked:
            home = next((m for m in merged
                         if m[0] != 'partner' and tkey[0] != 'partner'
                         and _overlapping(centre[key], m, tkey)), None)
            merged.setdefault(home or tkey, []).extend(by_target[tkey])
        contacts[key] = merged

    own_figure = ax is None
    if own_figure:
        fig, ax = plt.subplots(figsize=figsize, facecolor=paper)
        ax.set_facecolor(paper)
    ax.set_aspect('equal')
    ax.axis('off')

    # ---- optional smooth binding-pocket pharmacophore contour --------------
    if show_pocket_contour and len(pts) >= 2 and residues:
        _CONTOUR_COLOURS = {
            'Hydrophobic residue': '#74B816',
            'Polar residue': '#228BE6',
            'Positive residue': '#7048E8',
            'Negative residue': '#FA5252',
            'Other residue': '#868E96',
        }
        n_ang = 180
        thetas = np.linspace(0.0, 2.0 * math.pi, n_ang, endpoint=False)
        dirs = np.column_stack([np.cos(thetas), np.sin(thetas)])
        # Smooth silhouette radius hugging ligand heavy atoms
        proj = dirs @ pts.T  # (n_ang, n_atoms)
        raw_r = np.maximum(1.35, proj.max(axis=1)) + 1.05
        # Circular Gaussian smoothing (~26 deg window) for an organic pocket contour
        ang_diff = np.angle(np.exp(1j * (thetas[:, None] - thetas[None, :])))
        kern = np.exp(-0.5 * (ang_diff / math.radians(24.0)) ** 2)
        kern /= kern.sum(axis=1, keepdims=True)
        smooth_r = np.minimum(radius - box_w * 0.65, kern @ raw_r)
        cx = smooth_r * np.cos(thetas)
        cy = smooth_r * np.sin(thetas)

        # Map each angular sample to its nearest contacting residue (open gap on solvent side)
        res_info = []
        for rkey in residues:
            rc = centre[rkey]
            rang = math.atan2(rc[1], rc[0])
            cls_lbl, _ = _RESIDUE_CLASS.get(rkey[0], _OTHER_RESIDUE)
            col = _CONTOUR_COLOURS.get(cls_lbl, '#868E96')
            if conf is not None:
                rp = (conf.get('residue_plddt') or {}).get(rkey)
                if rp is not None:
                    col = plddt_style(rp, dark=is_dark)['edge']
            is_solv = (
                mapper.is_residue_solvent_accessible((rkey[2], rkey[0], rkey[1]))
                if hasattr(mapper, 'is_residue_solvent_accessible')
                else (rkey[0], rkey[1]) in set(getattr(mapper, 'solvent_accessible', ()) or ())
            )
            res_info.append((rang, col, is_solv))

        seg_cols = []
        for th in thetas:
            best_d = 999.0
            best_col = None
            best_solv = False
            for rang, col, is_solv in res_info:
                d = abs(math.atan2(math.sin(th - rang), math.cos(th - rang)))
                if d < best_d:
                    best_d, best_col, best_solv = d, col, is_solv
            if best_d <= math.radians(26.0):
                seg_cols.append((best_col, best_solv))
            else:
                seg_cols.append((None, True))

        for k in range(n_ang):
            kn = (k + 1) % n_ang
            col, is_solv = seg_cols[k]
            if col is None:
                # Open solvent-facing channel: subtle cyan dashed guide
                ax.plot([cx[k], cx[kn]], [cy[k], cy[kn]],
                        color='#4DBBD5', ls=(0, (2, 3)), lw=0.9 * font,
                        alpha=0.40, zorder=1.3)
            else:
                ax.plot([cx[k], cx[kn]], [cy[k], cy[kn]],
                        color=col, lw=4.8 * font, alpha=0.18 if not is_solv else 0.11,
                        solid_capstyle='round', zorder=1.2)
                ax.plot([cx[k], cx[kn]], [cy[k], cy[kn]],
                        color=col, ls='--' if is_solv else '-',
                        lw=1.25 * font, alpha=0.62 if not is_solv else 0.48,
                        solid_capstyle='round', zorder=1.4)

    # ---- ligand ------------------------------------------------------------
    if conf is not None:
        lig_plddts = conf.get('ligand_atom_plddt') or {}
        halo_r = 0.34 * min(1.0, max(0.75, unit))
        for i, atom in enumerate(heavy):
            sc = lig_plddts.get(id(atom))
            if sc is not None:
                st = plddt_style(sc, dark=is_dark)
                ax.add_patch(Circle(
                    pts[i], halo_r, fc=st['halo'], ec=st['edge'],
                    lw=0.85 * font, alpha=0.42, zorder=2.4,
                ))

    ring_centres = [pts[ring].mean(axis=0) for ring in layout['rings']]
    for i, j in bonds:
        ax.plot([pts[i][0], pts[j][0]], [pts[i][1], pts[j][1]], color=ink,
                lw=2.6 * font, solid_capstyle='round', zorder=3)
        if (i, j) in layout['double'] or (j, i) in layout['double']:
            # second line of a double bond: shorter, on the side of the ring
            # the bond belongs to (or of the rest of the molecule)
            d = pts[j] - pts[i]
            normal = np.array([-d[1], d[0]]) / (np.linalg.norm(d) or 1.0)
            mid = (pts[i] + pts[j]) / 2
            inside = [c for ring, c in zip(layout['rings'], ring_centres)
                      if i in ring and j in ring]
            towards = (inside[0] if inside else pts.mean(axis=0)) - mid
            if np.dot(normal, towards) < 0:
                normal = -normal
            p, q = pts[i] + d * 0.14 + normal * 0.17 * unit, pts[j] - d * 0.14 + normal * 0.17 * unit
            ax.plot([p[0], q[0]], [p[1], q[1]], color=ink, lw=1.9 * font,
                    solid_capstyle='round', zorder=3)
    for ring in layout['aromatic']:
        centre_xy = pts[ring].mean(axis=0)
        radius = np.linalg.norm(pts[ring] - centre_xy, axis=1).mean()
        ax.add_patch(Circle(centre_xy, radius * 0.58, fill=False, ec=ink,
                            lw=1.5 * font, zorder=3))
    lig_charges = getattr(mapper, 'ligand_charges', None)
    for i, atom in enumerate(heavy):
        element = _element(atom)
        lbl, is_chg = atom_display_label(atom, lig_charges, fmt='mpl')
        if element != 'C' or is_chg or not neighbours[i]:
            ax.text(pts[i][0], pts[i][1], lbl, ha='center', va='center',
                    fontsize=fs(11.0 if is_chg else 13), fontweight='bold', zorder=5,
                    color=atom_colours.get(element, ink),
                    bbox=dict(boxstyle='round,pad=0.14' if is_chg else 'circle,pad=0.12',
                              fc=paper, ec='none',
                              alpha=0.82 if conf is not None else 1.0))

    metal_col = colour_of('metal_coordination')
    for symbol, xy, donor_indices, donor_dists in partners.values():
        n_don = len(donor_indices)
        center_don = pts[donor_indices].mean(axis=0)
        for di, dist_lm in zip(donor_indices, donor_dists):
            p_lig = pts[di]
            v = xy - p_lig
            vlen = float(np.linalg.norm(v))
            if vlen > 1e-6:
                u = v / vlen
                a_pt = p_lig + u * 0.28
                b_pt = xy - u * 0.42
                ax.plot([a_pt[0], b_pt[0]], [a_pt[1], b_pt[1]],
                        color=metal_col, ls='-', lw=2.0 * font, alpha=0.92,
                        zorder=4)
                if show_distances and vlen >= 1.15:
                    mid = (a_pt + b_pt) * 0.5
                    if n_don >= 2:
                        # Push bidentate/tridentate distance labels cleanly outward
                        nvec = np.array([-u[1], u[0]])
                        out_dir = p_lig - center_don
                        if float(np.dot(nvec, out_dir)) < 0:
                            nvec = -nvec
                        mid = mid + nvec * 0.30
                    ax.text(mid[0], mid[1], f"{dist_lm:.1f} Å",
                            ha='center', va='center', fontsize=fs(7.6),
                            color=metal_col, zorder=8,
                            bbox=dict(boxstyle='round,pad=0.10', fc=paper,
                                      ec='none', alpha=0.90))
        ax.text(xy[0], xy[1], symbol, ha='center', va='center', fontsize=fs(11),
                fontweight='bold', color='#7a5c00', zorder=9,   # above lines and labels
                bbox=dict(boxstyle='circle,pad=0.25', fc='#fff3bf', ec=metal_col,
                          lw=1.5 * font))

    # ---- residues and interaction lines ------------------------------------
    multi_chain = len({k[2] for k in everyone}) > 1
    solvent = set(getattr(mapper, 'solvent_accessible', ()) or ())
    used_types, used_classes, any_solvent = set(), [], False

    for key in everyone:
        resname, resnum, chain = key
        c = centre[key]
        res_plddt = (conf.get('residue_plddt') or {}).get(key) if conf else None
        res_pae = (conf.get('residue_pae') or {}).get(key) if conf else None

        if conf is not None and res_plddt is not None:
            st = plddt_style(res_plddt, dark=is_dark)
            box_fc = st['fill']
            box_ec = st['edge']
            box_lw = 2.2 * font
        else:
            label, fill = _RESIDUE_CLASS.get(resname, _OTHER_RESIDUE)
            fill = fills.get(label, fill)
            if (label, fill) not in used_classes:
                used_classes.append((label, fill))
            if hasattr(mapper, 'is_residue_solvent_accessible'):
                accessible = mapper.is_residue_solvent_accessible((chain, resname, resnum))
            else:
                accessible = (resname, resnum) in solvent
            any_solvent = any_solvent or accessible
            box_fc = theme.get('box_fill', fill)
            box_ec = (theme.get('solvent_edge', _SOLVENT_EDGE) if accessible
                      else theme.get('box_edge', '#495057'))
            box_lw = (3.2 if accessible else 1.3) * font

        ax.add_patch(FancyBboxPatch(
            (c[0] - box_w / 2, c[1] - box_h / 2), box_w, box_h,
            boxstyle='round,pad=0.02,rounding_size=0.22', zorder=6,
            fc=box_fc, ec=box_ec, lw=box_lw,
            ls='-' if key in contacts else (0, (3, 2))))
        text = f"{resname} {resnum}" + (f" {chain}" if multi_chain else "")

        if conf is not None and (res_plddt is not None or res_pae is not None):
            ax.text(c[0], c[1] + box_h * 0.17, text, ha='center', va='center',
                    fontsize=fs(10.4 if multi_chain else 11.4),
                    fontweight=weight, color=theme.get('ink', '#212529'), zorder=7)
            if res_plddt is not None and res_pae is not None:
                sub_txt = (
                    f"{res_plddt:.0f} · {res_pae:.1f} Å"
                    if font < 0.65 else f"pLDDT {res_plddt:.0f} · PAE {res_pae:.1f} Å"
                )
                sub_col = pae_colour(res_pae, dark=is_dark)
                sub_fs = fs(7.6 if font < 0.65 else 6.8)
            elif res_plddt is not None:
                sub_txt = f"pLDDT {res_plddt:.0f}"
                sub_col = plddt_style(res_plddt, dark=is_dark)['text']
                sub_fs = fs(8.6)
            else:
                sub_txt = f"PAE {res_pae:.1f} Å"
                sub_col = pae_colour(res_pae, dark=is_dark)
                sub_fs = fs(8.4)
            ax.text(c[0], c[1] - box_h * 0.24, sub_txt, ha='center', va='center',
                    fontsize=sub_fs, fontweight='bold', color=sub_col, zorder=7)
        else:
            ax.text(c[0], c[1], text, ha='center', va='center',
                    fontsize=fs(10.8 if multi_chain else 12.5),
                    fontweight=weight, color=theme.get('ink', '#212529'), zorder=7)

        groups = sorted(contacts.get(key, {}).items(),
                        key=lambda kv: min(_PRIORITY.get(t, 99) for t, _ in kv[1]))
        # badges of one residue step inward one after another, across all of
        # its lines, so they never sit on top of each other
        n_badges = sum(len({t for t, _ in members}) for _, members in groups)
        shortest = min((np.linalg.norm(np.asarray(targets[t]) - c) for t, _ in groups),
                       default=0.0) - box_w / 2
        step = min(theme.get('badge_step', 0.62), max(0.0, shortest - 1.2) / max(1, n_badges))
        first = theme.get('badge_start', 0.55)
        slot = 0
        # Modulate interaction line opacity subtly by interface PAE when present
        line_alpha = 0.90
        if res_pae is not None:
            line_alpha = 0.96 if res_pae < 5.0 else (0.72 if res_pae <= 10.0 else 0.46)

        for g, (tkey, members) in enumerate(groups):
            by_type = defaultdict(list)
            for itype, contact in members:
                by_type[itype].append(contact)
            types = sorted(by_type, key=lambda t: _PRIORITY.get(t, 99))
            used_types.update(types)
            _, _, linestyle, _ = INTERACTION_STYLE.get(
                types[0], (types[0], '#495057', '-', '?'))
            colour = colour_of(types[0])

            end = np.asarray(targets[tkey], dtype=float)
            start = _box_edge(c, end, box_w=box_w, box_h=box_h)
            direction = end - start
            length = np.linalg.norm(direction)
            if length < 1e-6:
                continue
            direction /= length
            # several lines from one residue leave the box side by side
            start = start + np.array([-direction[1], direction[0]]) * 0.22 * (
                g - (len(groups) - 1) / 2)
            end = end - direction * {'atom': 0.30, 'partner': 0.42}.get(tkey[0], 0.0)
            length = np.linalg.norm(end - start)
            ax.plot([start[0], end[0]], [start[1], end[1]], color=colour, ls=linestyle,
                    lw=(2.0 if linestyle == '-' else 1.6) * font, alpha=line_alpha, zorder=2)
            if tkey[0] == 'ring':
                ax.plot(end[0], end[1], 'o', ms=5 * font, color=colour, alpha=line_alpha, zorder=4)

            for itype in types:
                badge = INTERACTION_STYLE.get(itype, (itype, '#495057', '-', '?'))[3]
                bcolour = colour_of(itype)
                p = start + direction * (first + step * slot)
                slot += 1
                ax.text(p[0], p[1], badge, ha='center', va='center',
                        fontsize=fs(9.5), fontweight=weight, color=bcolour, zorder=8,
                        bbox=dict(boxstyle='circle,pad=0.28', fc=paper, ec=bcolour,
                                  lw=1.5 * font))
            if show_distances and 'hydrogen_bonds' in by_type:
                best = min(c_['distance'] for c_ in by_type['hydrogen_bonds'])
                p = start + direction * max(first + step * slot + 0.35, length * 0.6)
                if np.linalg.norm(p - start) < length - 0.3:
                    ax.text(p[0], p[1], f"{best:.1f} Å", ha='center', va='center',
                            fontsize=fs(8.5), color=colour_of('hydrogen_bonds'),
                            zorder=8, bbox=dict(boxstyle='round,pad=0.15', fc=paper,
                                                ec='none', alpha=0.9))

    if not residues:
        ax.text(0, -_R_LIGAND - 1.2, 'No interactions detected', ha='center',
                fontsize=fs(12), color='#868e96')

    if not own_figure:
        ax.set_xlim(-limit, limit)
        ax.set_ylim(-limit, limit)
        return {'used_types': used_types, 'residue_classes': used_classes,
                'any_solvent': any_solvent, 'nearby': bool(nearby), 'limit': limit}

    # ---- legend: only what is on the plot ----------------------------------
    box_edge = theme.get('box_edge', '#495057')
    handles = [Line2D([0], [0], color=colour_of(t), ls=INTERACTION_STYLE[t][2],
                      lw=2, label=INTERACTION_STYLE[t][0])
               for t in INTERACTION_STYLE if t in used_types]
    if conf is not None:
        for _, blabel, bhalo, bedge, lfill, dfill, _, _ in PLDDT_BANDS:
            handles.append(Line2D([0], [0], marker='s', ls='', ms=12,
                                  mfc=dfill if is_dark else lfill,
                                  mec=bedge, mew=2.0, label=blabel))
        handles.append(Line2D([0], [0], marker='o', ls='', ms=11,
                              mfc='#65CBF3', mec='#0053D6', mew=1.2, alpha=0.65,
                              label='Ligand atom halo = pLDDT'))
        if has_pae:
            handles.append(Line2D([0], [0], color=pae_colour(2.0, dark=is_dark), lw=2.2,
                                  label='PAE <5 Å (high)'))
            handles.append(Line2D([0], [0], color=pae_colour(7.5, dark=is_dark), lw=2.0, alpha=0.75,
                                  label='PAE 5–10 Å (mod.)'))
            handles.append(Line2D([0], [0], color=pae_colour(14.0, dark=is_dark), lw=1.8, alpha=0.50,
                                  label='PAE >10 Å (low)'))
    else:
        for label, fill in used_classes:
            handles.append(Line2D([0], [0], marker='s', ls='', ms=13, mfc=fill,
                                  mec=box_edge, label=label))
        if any_solvent:
            handles.append(Line2D([0], [0], marker='s', ls='', ms=13, mfc=paper,
                                  mec=theme.get('solvent_edge', _SOLVENT_EDGE), mew=3,
                                  label='Solvent accessible'))
    if nearby:
        handles.append(Line2D([0], [0], marker='s', ls='', ms=13, mfc=paper,
                              mec=box_edge, label='Nearby, no specific contact'))

    ax.set_xlim(-limit, limit)
    ax.set_ylim(-limit, limit)
    if not title:
        base = os.path.splitext(os.path.basename(str(mapper.structure_file)))[0]
        ligand = getattr(mapper.ligand_residue, 'resname', '').strip()
        title = f"Protein–ligand interactions: {base}" + (f" · {ligand}" if ligand else "")
    ax.set_title(title, fontsize=16.5 if conf else 17,
                 fontweight='bold' if conf else 'normal',
                 pad=22 if conf else 6, color=theme.get('ink', 'black'))

    if conf is not None:
        sub_parts = [conf.get('source') or 'Model confidence']
        if conf.get('mean_ligand_plddt') is not None:
            sub_parts.append(f"Ligand pLDDT {conf['mean_ligand_plddt']:.1f}")
        if conf.get('mean_pocket_plddt') is not None:
            sub_parts.append(f"Pocket pLDDT {conf['mean_pocket_plddt']:.1f}")
        if conf.get('mean_interface_pae') is not None:
            sub_parts.append(f"Interface PAE {conf['mean_interface_pae']:.1f} Å")
        if conf.get('iptm') is not None:
            sub_parts.append(f"ipTM {conf['iptm']:.2f}")
        if conf.get('ptm') is not None:
            sub_parts.append(f"pTM {conf['ptm']:.2f}")
        ax.text(0.5, 1.008, "  ·  ".join(sub_parts), transform=ax.transAxes,
                ha='center', va='bottom', fontsize=10.2,
                color='#9aa5b1' if is_dark else '#495057')

    ncol = 4
    rows = math.ceil(len(handles) / ncol) if handles else 0
    if handles:
        fig.legend(handles=handles, loc='lower center', ncol=ncol, frameon=False,
                   fontsize=10.2 if conf else 11, bbox_to_anchor=(0.5, 0.006),
                   handlelength=2.4, columnspacing=1.4,
                   labelcolor=theme.get('ink', 'black'))
    top_margin = 0.92 if conf else 0.95
    fig.subplots_adjust(left=0.01, right=0.99, top=top_margin, bottom=0.035 + 0.025 * rows)
    fig.savefig(output_file, dpi=dpi, facecolor=paper)
    plt.close(fig)

    logger.info(f"Interaction diagram saved to {output_file}")
    return output_file
