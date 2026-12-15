"""
Publication-grade multi-panel binding-site figure ("Publication Plate") for
X-ray crystal structures, docked complexes (Vina/GNINA PDBQT), and co-folded
models (AlphaFold 3 / Boltz / Chai-1).

Panels (journal-exact column width, vector-editable SVG/PDF text):
  a  Hero PandaMap 2D Interaction Map with smooth Binding-Pocket Pharmacophore
     Contour envelope (+ AF3/Boltz/Chai pLDDT/PAE or X-ray B-factor halos)
  b  Synced 3D Binding-Site Contact View (exact contacting protein atoms)
  c  Contact Geometry Validation Strip (observed distance vs ideal range in Å)
  d  Context-Adaptive Binding-Site Profile:
       * AF3 / Boltz / Chai confidence mode: per-residue pLDDT & interface PAE
       * X-ray crystal mode: pocket vs ligand crystallographic B-factors (Å²)
       * Docked pose mode: per-residue contact breakdown + Vina affinity

Also returns / writes a ready-to-paste manuscript figure caption.
"""
import logging
import os
import re

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from .colorschemes import load_color_scheme
from .diagram import INTERACTION_STYLE, draw_interaction_diagram
from .ligand2d import element_of

logger = logging.getLogger("pandamap")

# Exact double-column journal widths in millimeters (width_mm, height_mm)
JOURNAL_PRESETS = {
    'nature': (183.0, 146.0),
    'jmc': (178.0, 142.0),
    'acs': (178.0, 142.0),
    'science': (175.0, 140.0),
    'cell': (174.0, 139.0),
}

# Crystallographic / PLIP ideal contact distance windows (min_A, max_A)
IDEAL_RANGES = {
    'covalent': (1.3, 2.0),
    'metal_coordination': (1.9, 2.6),
    'hydrogen_bonds': (2.5, 3.2),
    'water_bridges': (2.5, 3.4),
    'halogen_bonds': (2.6, 3.4),
    'salt_bridge': (2.7, 4.0),
    'ionic': (2.7, 4.2),
    'pi_pi_stacking': (3.4, 4.5),
    'pi_cation': (3.4, 4.6),
    'cation_pi': (3.4, 4.6),
    'donor_pi': (3.1, 4.2),
    'amide_pi': (3.2, 4.3),
    'alkyl_pi': (3.5, 4.5),
    'carbon_pi': (3.4, 4.5),
    'hydrophobic': (3.3, 4.0),
    'repulsion': (2.5, 4.0),
}


def _parse_vina_score(structure_file):
    """Extract top Vina / GNINA docking score (kcal/mol) from PDBQT remarks if present."""
    if not structure_file or not os.path.isfile(structure_file):
        return None
    try:
        with open(structure_file, encoding='utf-8', errors='replace') as fh:
            for idx, line in enumerate(fh):
                if idx > 80:
                    break
                m = re.search(r"REMARK\s+VINA\s+RESULT:\s*([-+]?\d+(?:\.\d+)?)", line, re.IGNORECASE)
                if m:
                    return float(m.group(1))
                m2 = re.search(r"REMARK\s+minimizedAffinity\s+([-+]?\d+(?:\.\d+)?)", line, re.IGNORECASE)
                if m2:
                    return float(m2.group(1))
    except OSError:
        pass
    return None


def _extract_xray_bfactors(mapper, contacting_keys):
    """Return (mean_lig_b, res_b_dict) when structure has real varying X-ray B-factors."""
    lig_b = [float(a.get_bfactor()) for a in mapper.ligand_atoms if element_of(a) != 'H']
    res_b = {}
    all_b = list(lig_b)
    for chain in mapper.model:
        for res in chain:
            if res.id[0] != ' ':
                continue
            key = (res.resname.strip(), int(res.id[1]), chain.id)
            if key in contacting_keys:
                vals = [float(a.get_bfactor()) for a in res if element_of(a) != 'H']
                if vals:
                    m = float(np.mean(vals))
                    res_b[key] = m
                    all_b.extend(vals)
    if len(all_b) < 3 or float(np.std(all_b)) < 0.25 or float(np.max(all_b)) <= 1.05:
        return None, {}
    return (float(np.mean(lig_b)) if lig_b else None), res_b


def build_publication_caption(mapper, conf=None, vina_score=None, mean_lig_b=None, journal='nature'):
    """Generate a concise, accurate, manuscript-ready figure caption."""
    base = os.path.splitext(os.path.basename(str(mapper.structure_file)))[0]
    lig = getattr(mapper.ligand_residue, 'resname', 'LIG').strip()
    total_contacts = sum(len(v) for v in mapper.interactions.values())
    contacting = set()
    for items in mapper.interactions.values():
        for c in items:
            r = c.get('protein_residue')
            if r is not None:
                contacting.add((r.resname.strip(), int(r.id[1]), r.get_parent().id))

    parts = [
        f"Protein–ligand interaction analysis of {base} bound to {lig} ({total_contacts} "
        f"non-covalent contacts across {len(contacting)} binding-site residues, formatted to "
        f"{journal.upper()} double-column width)."
    ]

    # Highlight shortest hydrogen bonds
    hbs = sorted(mapper.interactions.get('hydrogen_bonds', []), key=lambda c: c['distance'])
    if hbs:
        hb_str = ", ".join(
            f"{c['protein_residue'].resname.strip()}{c['protein_residue'].id[1]} ({c['distance']:.2f} Å)"
            for c in hbs[:4]
        )
        parts.append(f"Direct hydrogen bonds are formed with {hb_str}.")

    wbs = mapper.interactions.get('water_bridges', [])
    if wbs:
        wb_res = sorted({f"{c['protein_residue'].resname.strip()}{c['protein_residue'].id[1]}" for c in wbs})
        parts.append(f"Water-mediated bridges link {lig} to {', '.join(wb_res[:4])}.")

    pis = mapper.interactions.get('pi_pi_stacking', [])
    if pis:
        pi_res = sorted({f"{c['protein_residue'].resname.strip()}{c['protein_residue'].id[1]}" for c in pis})
        parts.append(f"Aromatic π–π stacking involves {', '.join(pi_res[:4])}.")

    if conf is not None:
        cparts = []
        if conf.get('mean_ligand_plddt') is not None:
            cparts.append(f"mean ligand pLDDT = {conf['mean_ligand_plddt']:.1f}")
        if conf.get('mean_pocket_plddt') is not None:
            cparts.append(f"pocket pLDDT = {conf['mean_pocket_plddt']:.1f}")
        if conf.get('mean_interface_pae') is not None:
            cparts.append(f"interface PAE = {conf['mean_interface_pae']:.2f} Å")
        if conf.get('iptm') is not None:
            cparts.append(f"ipTM = {conf['iptm']:.2f}")
        if conf.get('ptm') is not None:
            cparts.append(f"pTM = {conf['ptm']:.2f}")
        if cparts:
            parts.append(f"({conf.get('source', 'Model')} confidence: {'; '.join(cparts)}.)")
    elif vina_score is not None:
        parts.append(f"Top docked pose Vina affinity: {vina_score:.2f} kcal/mol.")
    elif mean_lig_b is not None:
        parts.append(f"Mean ligand crystallographic B-factor: {mean_lig_b:.1f} Å².")

    parts.append(
        "(a) 2D PandaMap interaction diagram with binding-pocket pharmacophore contour "
        "(dashed cyan denotes solvent-exposed channel). "
        "(b) Residue × interaction-type contact matrix showing the shortest contact distance (Å) per pair. "
        "(c) Observed contact distances (Å) compared against ideal geometric ranges (shaded bands). "
        "(d) Binding-site "
        + ("model confidence (pLDDT / PAE) profile." if conf
           else ("thermal B-factor rigidity profile (Å²)." if mean_lig_b is not None
                 else "per-residue contact breakdown."))
    )
    return " ".join(parts)


def draw_publication_plate(
    mapper,
    output_file='publication_plate.png',
    journal='nature',
    dpi=300,
    title=None,
    color_scheme=None,
    confidence=None,
    write_caption=True,
):
    """
    Draw a journal-ready 4-panel PandaMap Publication Plate (``.png``, ``.svg``,
    or ``.pdf``) sized to exact journal column widths with editable vector text.

    Returns a dict with ``image_path``, ``caption``, ``caption_path``, and ``mode``.
    """
    jkey = (journal or 'nature').lower()
    if jkey not in JOURNAL_PRESETS:
        raise ValueError(
            f"Unknown journal preset '{journal}'. Use one of: {', '.join(JOURNAL_PRESETS)}."
        )
    w_mm, h_mm = JOURNAL_PRESETS[jkey]
    figsize = (w_mm / 25.4, h_mm / 25.4)

    theme = dict(load_color_scheme(color_scheme) or {})
    paper = theme.get('paper', 'white')
    is_dark = paper.lower() in ('#16181b', '#111111', '#000000', 'black')
    ink = theme.get('ink', '#212529')
    muted = '#9aa5b1' if is_dark else '#5c6670'
    grid_col = '#2a2f36' if is_dark else '#e9ecef'
    band_col = '#1e293b' if is_dark else '#eef5f2'

    conf_dict = None
    if confidence is not None and confidence is not False:
        from .confidence import load_confidence_data, pae_colour, plddt_style
        conf_dict = load_confidence_data(mapper, None if confidence is True else confidence)

    contacting_keys = set()
    for items in mapper.interactions.values():
        for c in items:
            r = c.get('protein_residue')
            if r is not None:
                contacting_keys.add((r.resname.strip(), int(r.id[1]), r.get_parent().id))

    vina_score = getattr(mapper, 'docking_score', None)
    if vina_score is None:
        vina_score = _parse_vina_score(getattr(mapper, 'structure_file', None))
    mean_lig_b, res_b = (None, {}) if conf_dict else _extract_xray_bfactors(mapper, contacting_keys)

    mode = 'confidence' if conf_dict else ('docked' if vina_score is not None else ('xray' if mean_lig_b is not None else 'complex'))

    rc = {
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'Helvetica', 'Liberation Sans', 'DejaVu Sans'],
        'svg.fonttype': 'none',
        'pdf.fonttype': 42,
        'text.color': ink,
        'axes.labelcolor': ink,
        'axes.edgecolor': muted,
        'xtick.color': muted,
        'ytick.color': muted,
    }

    with plt.rc_context(rc):
        fig = plt.figure(figsize=figsize, facecolor=paper)
        bottom_pad = 0.155 if conf_dict else 0.135
        gs = fig.add_gridspec(
            3, 2,
            width_ratios=[1.24, 1.0],
            height_ratios=[1.42, 0.85, 0.85],
            left=0.02, right=0.975, top=0.875, bottom=bottom_pad,
            wspace=0.29, hspace=0.52,
        )
        ax_2d = fig.add_subplot(gs[:, 0])
        ax_3d = fig.add_subplot(gs[0, 1])
        ax_dist = fig.add_subplot(gs[1, 1])
        ax_diag = fig.add_subplot(gs[2, 1])

        # ---- Panel a: Hero 2D diagram with smooth pocket contour ------------
        embed_2d_theme = dict(theme)
        embed_2d_theme['scale'] = 0.43 if conf_dict else 0.47
        embed_2d_theme['min_font'] = 3.2
        embed_2d_theme['badge_start'] = 0.58
        embed_2d_theme['badge_step'] = 0.65
        info_2d = draw_interaction_diagram(
            mapper,
            ax=ax_2d,
            theme=embed_2d_theme,
            confidence=conf_dict,
            show_pocket_contour=True,
            show_distances=True,
        )

        # ---- Panel b: Crisp Residue x Interaction-Type Distance Matrix ------
        ax_mat = ax_3d
        ax_mat.set_facecolor(paper)
        present_types = [t for t in INTERACTION_STYLE if mapper.interactions.get(t)]
        # Map residue -> {itype: min_distance}
        res_matrix = {}
        for itype in present_types:
            for c in mapper.interactions.get(itype) or []:
                r = c.get('protein_residue')
                if r is None:
                    continue
                rkey = (r.resname.strip(), int(r.id[1]), r.get_parent().id)
                d = float(c.get('distance', 0.0))
                prev = res_matrix.setdefault(rkey, {}).get(itype)
                if prev is None or d < prev:
                    res_matrix[rkey][itype] = d

        # Sort residues by best interaction specificity, then count, then residue number
        type_prio = {t: i for i, t in enumerate(INTERACTION_STYLE)}
        ranked_mat_res = sorted(
            res_matrix.keys(),
            key=lambda k: (
                min(type_prio.get(t, 99) for t in res_matrix[k]),
                -len(res_matrix[k]),
                k[2], k[1], k[0],
            ),
        )[:12]

        if ranked_mat_res and present_types:
            from matplotlib.patches import FancyBboxPatch
            n_r = len(ranked_mat_res)
            n_t = len(present_types)
            # Subtle alternating row stripes for effortless horizontal reading
            stripe_col = '#1e2228' if is_dark else '#f8f9fa'
            for r_i in range(n_r):
                if r_i % 2 == 1:
                    ax_mat.axhspan(r_i - 0.5, r_i + 0.5, color=stripe_col, zorder=0)
            for r_i, rkey in enumerate(ranked_mat_res):
                for t_i, itype in enumerate(present_types):
                    dist_val = res_matrix[rkey].get(itype)
                    if dist_val is None:
                        continue
                    col = (theme.get('colours') or {}).get(itype, INTERACTION_STYLE[itype][1])
                    ax_mat.add_patch(FancyBboxPatch(
                        (t_i - 0.40, r_i - 0.36), 0.80, 0.72,
                        boxstyle='round,pad=0.02,rounding_size=0.14',
                        fc=col, ec='none', alpha=0.88, zorder=2,
                    ))
                    ax_mat.text(
                        t_i, r_i, f"{dist_val:.1f}",
                        ha='center', va='center', fontsize=4.8, fontweight='bold',
                        color='white', zorder=3,
                    )
            ax_mat.set_xlim(-0.55, n_t - 0.45)
            ax_mat.set_ylim(n_r - 0.5, -0.5)
            ax_mat.set_xticks(range(n_t))
            short_cols = [INTERACTION_STYLE[t][3] for t in present_types]
            ax_mat.set_xticklabels(short_cols, fontsize=5.6, fontweight='bold', color=ink)
            ax_mat.xaxis.tick_top()
            ax_mat.set_yticks(range(n_r))
            multi_ch = len({k[2] for k in ranked_mat_res if k[2]}) > 1
            ax_mat.set_yticklabels(
                [f"{k[0]} {k[1]}" + (f" {k[2]}" if multi_ch else "") for k in ranked_mat_res],
                fontsize=5.4, color=ink,
            )
            ax_mat.tick_params(axis='both', length=0, pad=3)
            for sp in ax_mat.spines.values():
                sp.set_visible(False)
            for t_i in range(n_t):
                ax_mat.axvline(t_i - 0.5, color=grid_col, lw=0.45, zorder=1)
        else:
            ax_mat.text(0.5, 0.5, 'No contacts detected', ha='center', va='center',
                        fontsize=6.5, color=muted, transform=ax_mat.transAxes)
            ax_mat.axis('off')

        # ---- Panel c: Contact Geometry Validation Strip ---------------------
        ax_dist.set_facecolor(paper)
        type_dists = []
        for itype, style in INTERACTION_STYLE.items():
            items = mapper.interactions.get(itype) or []
            if not items:
                continue
            ds = sorted(float(c['distance']) for c in items if 'distance' in c)
            if ds:
                col = (theme.get('colours') or {}).get(itype, style[1])
                type_dists.append((itype, style[0], col, ds))

        if type_dists:
            ys = np.arange(len(type_dists))
            for y, (itype, lbl, col, ds) in enumerate(type_dists):
                lo, hi = IDEAL_RANGES.get(itype, (2.5, 4.5))
                ax_dist.barh(y, hi - lo, left=lo, height=0.56, color=band_col,
                             edgecolor='none', zorder=1)
                ax_dist.scatter(ds, np.full(len(ds), y), s=18, color=col,
                                edgecolors=paper, linewidths=0.45, zorder=3)
            ax_dist.set_yticks(ys)
            ax_dist.set_yticklabels([t[1] for t in type_dists], fontsize=5.8, color=ink)
            ax_dist.invert_yaxis()
            ax_dist.set_xlim(1.8, 5.8)
            ax_dist.set_xlabel('Distance (Å) · shaded = ideal range', fontsize=6.0, color=ink)
            ax_dist.tick_params(axis='x', labelsize=5.5)
            ax_dist.spines['top'].set_visible(False)
            ax_dist.spines['right'].set_visible(False)
            ax_dist.grid(axis='x', color=grid_col, lw=0.5)
            ax_dist.set_axisbelow(True)
        else:
            ax_dist.text(0.5, 0.5, 'No contacts detected', ha='center', va='center',
                         fontsize=6.5, color=muted, transform=ax_dist.transAxes)
            ax_dist.axis('off')

        # ---- Panel d: Context-adaptive diagnostic ---------------------------
        ax_diag.set_facecolor(paper)
        if conf_dict is not None:
            panel_d_title = f"{conf_dict.get('source', 'Model')} pocket confidence"
            rows_c = []
            for rkey in sorted(contacting_keys, key=lambda k: -(conf_dict['residue_plddt'].get(k, 0.0))):
                p_val = conf_dict['residue_plddt'].get(rkey)
                if p_val is not None:
                    rows_c.append((f"{rkey[0]} {rkey[1]}", p_val, conf_dict['residue_pae'].get(rkey)))
            rows_c = rows_c[:10]
            if rows_c:
                ys = np.arange(len(rows_c))
                vals = [r[1] for r in rows_c]
                cols = [plddt_style(v, dark=is_dark)['edge'] for v in vals]
                ax_diag.barh(ys, vals, height=0.64, color=cols, alpha=0.88, edgecolor='none')
                for y, (_, v, pae_v) in enumerate(rows_c):
                    txt = f"{v:.0f}" + (f" ({pae_v:.1f}Å)" if pae_v is not None else "")
                    ax_diag.text(min(v + 1.5, 101), y, txt, va='center', fontsize=5.0,
                                 color=pae_colour(pae_v, dark=is_dark) if pae_v is not None else ink,
                                 fontweight='bold')
                ax_diag.set_yticks(ys)
                ax_diag.set_yticklabels([r[0] for r in rows_c], fontsize=5.4, color=ink)
                ax_diag.invert_yaxis()
                ax_diag.set_xlim(0, 128)
                ax_diag.set_xlabel('pLDDT (0–100) · (PAE in Å)', fontsize=6.0, color=ink)
                ax_diag.tick_params(axis='x', labelsize=5.4)
                ax_diag.spines['top'].set_visible(False)
                ax_diag.spines['right'].set_visible(False)
                ax_diag.grid(axis='x', color=grid_col, lw=0.5)
                ax_diag.set_axisbelow(True)
        elif mean_lig_b is not None and res_b:
            panel_d_title = 'Crystallographic B-factor rigidity (Å²)'
            rows_b = sorted(res_b.items(), key=lambda kv: kv[1])[:10]
            ys = np.arange(len(rows_b))
            vals = [kv[1] for kv in rows_b]
            cols = ['#228BE6' if v <= mean_lig_b else '#F59F00' for v in vals]
            ax_diag.barh(ys, vals, height=0.64, color=cols, alpha=0.85, edgecolor='none')
            ax_diag.axvline(mean_lig_b, color='#E64B35', ls='--', lw=1.0,
                            label=f'Ligand mean ({mean_lig_b:.1f} Å²)')
            ax_diag.set_yticks(ys)
            ax_diag.set_yticklabels([f"{k[0]} {k[1]}" for k, _ in rows_b], fontsize=5.4, color=ink)
            ax_diag.invert_yaxis()
            ax_diag.set_xlabel('Mean heavy-atom B-factor (Å²)', fontsize=6.0, color=ink)
            ax_diag.tick_params(axis='x', labelsize=5.4)
            ax_diag.legend(frameon=False, fontsize=5.2, loc='lower right', labelcolor=ink)
            ax_diag.spines['top'].set_visible(False)
            ax_diag.spines['right'].set_visible(False)
            ax_diag.grid(axis='x', color=grid_col, lw=0.5)
            ax_diag.set_axisbelow(True)
        else:
            panel_d_title = (
                f"Anchor residues (Vina {vina_score:.1f} kcal/mol)"
                if vina_score is not None else "Binding-site anchor residues"
            )
            counts = {}
            for items in mapper.interactions.values():
                for c in items:
                    r = c.get('protein_residue')
                    if r is not None:
                        lbl = f"{r.resname.strip()} {r.id[1]}"
                        counts[lbl] = counts.get(lbl, 0) + 1
            rows_k = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[:10]
            if rows_k:
                ys = np.arange(len(rows_k))
                ax_diag.barh(ys, [v for _, v in rows_k], height=0.64, color='#3C5488', alpha=0.88)
                ax_diag.set_yticks(ys)
                ax_diag.set_yticklabels([k for k, _ in rows_k], fontsize=5.5, color=ink)
                ax_diag.invert_yaxis()
                ax_diag.set_xlabel('Contacts (n)', fontsize=6.0, color=ink)
                ax_diag.tick_params(axis='x', labelsize=5.4)
                ax_diag.spines['top'].set_visible(False)
                ax_diag.spines['right'].set_visible(False)
                ax_diag.grid(axis='x', color=grid_col, lw=0.5)
                ax_diag.set_axisbelow(True)
            else:
                ax_diag.axis('off')

        # ---- Panel letters & clean journal headings -------------------------
        top_y = ax_3d.get_position().y1 + 0.030

        def _tag(ax, letter, heading, y_override=None):
            bb = ax.get_position()
            y = y_override if y_override is not None else (bb.y1 + 0.012)
            fig.text(bb.x0, y, letter, fontsize=8.5, fontweight='bold',
                     ha='left', va='bottom', color=ink)
            fig.text(bb.x0 + 0.020, y + 0.001, heading, fontsize=6.6, fontweight='bold',
                     ha='left', va='bottom', color=muted)

        _tag(ax_2d, 'a', '2D interaction map & pocket contour', y_override=top_y)
        _tag(ax_3d, 'b', 'Contact distance matrix (Å)', y_override=top_y)
        _tag(ax_dist, 'c', 'Contact distance validation')
        _tag(ax_diag, 'd', panel_d_title)

        # ---- Top title + context subtitle -----------------------------------
        base = os.path.splitext(os.path.basename(str(mapper.structure_file)))[0]
        lig = getattr(mapper.ligand_residue, 'resname', '').strip()
        head = title or (f"{base} · {lig}" if lig else base)
        fig.text(0.025, 0.968, head, fontsize=9.8, fontweight='bold', ha='left', va='top', color=ink)

        sub = []
        n_int = sum(len(v) for v in mapper.interactions.values())
        sub.append(f"{n_int} contacts · {len(contacting_keys)} residues")
        if conf_dict is not None:
            if conf_dict.get('mean_ligand_plddt') is not None:
                sub.append(f"Ligand pLDDT {conf_dict['mean_ligand_plddt']:.1f}")
            if conf_dict.get('mean_interface_pae') is not None:
                sub.append(f"PAE {conf_dict['mean_interface_pae']:.1f} Å")
            if conf_dict.get('iptm') is not None:
                sub.append(f"ipTM {conf_dict['iptm']:.2f}")
        elif vina_score is not None:
            sub.append(f"Vina {vina_score:.2f} kcal/mol")
        elif mean_lig_b is not None:
            sub.append(f"X-ray ligand B = {mean_lig_b:.1f} Å²")
        else:
            sc = mapper.interaction_score()['score']
            sub.append(f"PandaMap score {sc:+.1f}")
        fig.text(0.975, 0.965, "  |  ".join(sub), fontsize=6.6, ha='right', va='top', color=muted)

        # ---- Shared compact bottom legend -----------------------------------
        used = info_2d.get('used_types', set())
        handles = [
            Line2D([0], [0], color=(theme.get('colours') or {}).get(t, INTERACTION_STYLE[t][1]),
                   ls=INTERACTION_STYLE[t][2], lw=1.6, label=INTERACTION_STYLE[t][0])
            for t in INTERACTION_STYLE if t in used
        ]
        handles.append(Line2D([0], [0], color='#74B816', lw=2.2, alpha=0.65, label='Pocket contour'))
        handles.append(Line2D([0], [0], color='#4DBBD5', ls='--', lw=1.1, label='Solvent channel'))
        if conf_dict is not None:
            handles.append(Patch(fc='#DCEBFF', ec='#0053D6', lw=1.0, label='pLDDT ≥90'))
            handles.append(Patch(fc='#E3F6FD', ec='#1F9BCF', lw=1.0, label='70–90'))
            handles.append(Patch(fc='#FFF8D4', ec='#C79200', lw=1.0, label='50–70'))
            handles.append(Patch(fc='#FFE6DB', ec='#D9531E', lw=1.0, label='<50'))

        if handles:
            fig.legend(
                handles=handles, loc='lower center', ncol=min(6, len(handles)),
                frameon=False, fontsize=5.6, bbox_to_anchor=(0.5, 0.008),
                handlelength=1.8, columnspacing=1.0, labelcolor=ink,
            )

        out_dir = os.path.dirname(os.path.abspath(output_file))
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        fig.savefig(output_file, dpi=dpi, facecolor=paper)
        plt.close(fig)

    caption = build_publication_caption(
        mapper, conf=conf_dict, vina_score=vina_score, mean_lig_b=mean_lig_b, journal=jkey
    )
    caption_path = None
    if write_caption:
        caption_path = os.path.splitext(output_file)[0] + '_caption.txt'
        with open(caption_path, 'w', encoding='utf-8') as fh:
            fh.write(caption + '\n')

    logger.info("Publication plate (%s) saved to: %s", jkey, output_file)
    return {
        'image_path': output_file,
        'caption': caption,
        'caption_path': caption_path,
        'mode': mode,
        'journal': jkey,
    }
