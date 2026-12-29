"""
Mechanical Force-Clamp & Torque Seismograph (``--diagrams torque``,
``analyze_force_clamp``, ``draw_force_clamp``).

Zero extra dependencies (pure NumPy + Matplotlib + BioPython). Evaluates
pairwise 3D soft-core AMBER Lennard-Jones + formal-charge-aware Coulomb +
directional H-bond/ionic/metal-tether forces ``F_i = -∇E_i`` per ligand atom
and maps:

  a) 2D atomic mechanical clamping vectors (teal attractive tethers vs.
     vermilion steric wall pushbacks) + grip halos & locked/floppy callouts.
  b) Core-to-tail cantilever restraint profile measuring clamp grip ``|ΣF|``
     vs. 3D lever arm from the primary anchor, flagging floppy solvent tails.
  c) 6-axis 3D pocket cage restraint radar highlighting the weakest escape axis.
"""
import html as _html
import logging
import math
import os

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Patch

from .diagram import _element
from .energy_attribution import (
    COULOMB_CONSTANT,
    DIELECTRIC_SCALE,
    LJ_PARAMS,
    _gasteiger_ligand_charges,
    _protein_atom_charges,
)
from .figure_parts import (
    NATURE_FONT_RC,
    apply_nature_typography,
    colours,
    ligand_drawing,
    residue_label,
)
from .ligand2d import find_bonds
from .ligand_charges import atom_display_label

logger = logging.getLogger("pandamap")

_NPG_TEAL = '#00A087'
_NPG_RED = '#E64B35'
_NPG_NAVY = '#3C5488'
_NPG_GOLD = '#D97706'


def _is_dark(theme):
    c = colours(theme)
    rgb = to_rgb(c.get('paper', '#ffffff'))
    return (0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]) < 0.45


def _unit(v):
    n = float(np.linalg.norm(v))
    return v / n if n > 1e-9 else np.array([1.0, 0.0], dtype=float)


def analyze_force_clamp(mapper):
    """
    Compute pairwise 3D mechanical clamping forces, net force balance,
    rotational torque, cantilever lever-arm decay, and 6-axis 3D cage restraint
    for the bound ligand in ``mapper``.
    """
    if not getattr(mapper, 'interactions', None) or not any(mapper.interactions.values()):
        mapper.detect_interactions()

    lig_atoms = [a for a in mapper.ligand_atoms if _element(a) != 'H']
    prot_atoms = [a for a in mapper.protein_atoms if _element(a) != 'H']
    if not lig_atoms:
        raise ValueError("Force-Clamp Seismograph requires at least one heavy ligand atom.")

    lig_xyz = np.array([a.coord for a in lig_atoms], dtype=float)
    prot_xyz = (
        np.array([a.coord for a in prot_atoms], dtype=float)
        if prot_atoms else np.zeros((0, 3), dtype=float)
    )
    bonds = find_bonds(lig_atoms)
    lig_q = _gasteiger_ligand_charges(
        lig_atoms, bonds, ligand_charges=getattr(mapper, 'ligand_charges', None)
    )
    prot_q = _protein_atom_charges(prot_atoms) if prot_atoms else np.zeros(0, dtype=float)

    chains = {
        hit['protein_residue'].get_parent().id
        for hits in (mapper.interactions or {}).values()
        for hit in hits
        if hit.get('protein_residue') is not None and hit['protein_residue'].get_parent() is not None
    }
    show_chain = len(chains) > 1

    lig_id = {id(a): i for i, a in enumerate(lig_atoms)}
    prot_id = {id(a): j for j, a in enumerate(prot_atoms)}
    hb_set = set()
    atom_partner = {}
    for itype in ('hydrogen_bonds', 'metal_coordination', 'ionic'):
        for hb in (mapper.interactions or {}).get(itype, ()):
            li = lig_id.get(id(hb.get('ligand_atom')))
            pj = prot_id.get(id(hb.get('protein_atom')))
            dist = float(hb.get('distance', 3.5))
            if li is not None and pj is not None and (itype != 'ionic' or dist <= 4.0):
                hb_set.add((li, pj))
                res = hb.get('protein_residue')
                if res is not None and li not in atom_partner:
                    atom_partner[li] = residue_label(res, show_chain)

    n = len(lig_atoms)
    F_att = np.zeros((n, 3), dtype=float)
    F_rep = np.zeros((n, 3), dtype=float)
    clamp_mag = np.zeros(n, dtype=float)

    com = lig_xyz.mean(axis=0)
    if n >= 3:
        _, _, Vt = np.linalg.svd(lig_xyz - com, full_matrices=True)
        e0, e1, e2 = Vt[0], Vt[1], Vt[2]
    else:
        e0, e1, e2 = np.eye(3)
    cage_axes = [e0, -e0, e1, -e1, e2, -e2]
    cage_grip = np.zeros(6, dtype=float)

    if len(prot_xyz):
        for i, la in enumerate(lig_atoms):
            r_li, eps_li = LJ_PARAMS.get(_element(la), LJ_PARAMS['C'])
            dists = np.linalg.norm(prot_xyz - lig_xyz[i], axis=1)
            for j in np.where((dists > 1.2) & (dists < 6.2))[0]:
                vec = prot_xyz[j] - lig_xyz[i]
                r = float(dists[j])
                u = vec / r
                r_pj, eps_pj = LJ_PARAMS.get(_element(prot_atoms[j]), LJ_PARAMS['C'])
                is_hb = (i, j) in hb_set
                rm = 2.72 if is_hb else (r_li + r_pj)
                eps = math.sqrt(eps_li * eps_pj)
                sr = rm / r
                f_lj = 0.28 * (12.0 * eps / r) * (sr ** 6 - sr ** 12)
                f_lj = float(np.clip(f_lj, -2.8, 1.8))
                f_el = -0.16 * 2.0 * COULOMB_CONSTANT * lig_q[i] * prot_q[j] / (DIELECTRIC_SCALE * (r ** 3))
                f_el = float(np.clip(f_el, -2.2, 2.2))
                f_hb = 3.8 * math.exp(-0.5 * ((r - 2.75) / 0.42) ** 2) if is_hb else 0.0
                f_tot = f_lj + f_el + f_hb
                if f_tot >= 0.0:
                    F_att[i] += f_tot * u
                else:
                    F_rep[i] += f_tot * u
                clamp_mag[i] += abs(f_tot)
                for ax_k, ax_v in enumerate(cage_axes):
                    proj = float(np.dot(u, ax_v))
                    if proj > 0.25:
                        cage_grip[ax_k] += abs(f_tot) * proj

    F_net_atoms = F_att + F_rep
    F_net_total = F_net_atoms.sum(axis=0)
    torques = np.cross(lig_xyz - com, F_net_atoms)
    tau_total = torques.sum(axis=0)
    sum_abs_f = float(np.sum(np.linalg.norm(F_att, axis=1) + np.linalg.norm(F_rep, axis=1))) + 1e-6
    balance_pct = 100.0 * max(0.0, 1.0 - float(np.linalg.norm(F_net_total)) / sum_abs_f)

    # 3D -> 2D orthonormalized projection aligned to the ligand drawing
    drawing = ligand_drawing(mapper.ligand_atoms)
    pts = drawing['pts']
    if n >= 3:
        X3 = lig_xyz - com
        P2 = pts - pts.mean(axis=0)
        M32, _, _, _ = np.linalg.lstsq(X3, P2, rcond=None)
        Q_orth, _ = np.linalg.qr(M32)
        if Q_orth.shape == (3, 2):
            F_att_2d = F_att @ Q_orth
            F_rep_2d = F_rep @ Q_orth
        else:
            F_att_2d = F_att[:, :2]
            F_rep_2d = F_rep[:, :2]
    else:
        F_att_2d = F_att[:, :2]
        F_rep_2d = F_rep[:, :2]

    top_locked = int(np.argmax(clamp_mag))
    arm_dist = np.linalg.norm(lig_xyz - lig_xyz[top_locked], axis=1)

    axis_names = ['+X (Mouth)', '+Y (Roof)', '+Z (Right)', '−X (Deep)', '−Y (Floor)', '−Z (Left)']
    vals_hex = [cage_grip[0], cage_grip[2], cage_grip[4], cage_grip[1], cage_grip[3], cage_grip[5]]
    max_g = max(vals_hex) or 1.0
    cage_pct = [round(100.0 * v / max_g, 1) for v in vals_hex]
    weak_i = int(np.argmin(cage_pct))

    atom_rows = []
    for i, a in enumerate(lig_atoms):
        atom_rows.append({
            'index': i,
            'atom': a.get_name().strip(),
            'element': _element(a),
            'clamp_grip': round(float(clamp_mag[i]), 3),
            'attractive_mag': round(float(np.linalg.norm(F_att[i])), 3),
            'pushback_mag': round(float(np.linalg.norm(F_rep[i])), 3),
            'lever_arm_A': round(float(arm_dist[i]), 2),
            'partner': atom_partner.get(i, ''),
        })

    return {
        'lig_atoms': lig_atoms,
        'drawing': drawing,
        'F_att': F_att,
        'F_rep': F_rep,
        'F_att_2d': F_att_2d,
        'F_rep_2d': F_rep_2d,
        'clamp_mag': clamp_mag,
        'arm_dist': arm_dist,
        'atom_partner': atom_partner,
        'balance_pct': round(balance_pct, 1),
        'net_force_mag': round(float(np.linalg.norm(F_net_total)), 3),
        'net_torque_mag': round(float(np.linalg.norm(tau_total)), 2),
        'cage_axis_labels': axis_names,
        'cage_pct': cage_pct,
        'weakest_axis': axis_names[weak_i],
        'primary_anchor': lig_atoms[top_locked].get_name().strip(),
        'atoms': atom_rows,
    }


def _draw_2d_skeleton(ax, drawing, lig_charges, lw=2.0, col='#1A202C', paper='#FFFFFF', het_fs=6.8):
    pts = drawing['pts']
    layout = drawing['layout']
    unit = drawing['unit']
    ring_centres = [pts[r].mean(axis=0) for r in layout['rings']]
    for i, j in layout['bonds']:
        ax.plot([pts[i, 0], pts[j, 0]], [pts[i, 1], pts[j, 1]], color=col, lw=lw, solid_capstyle='round', zorder=5)
        if (i, j) in layout['double'] or (j, i) in layout['double']:
            d = pts[j] - pts[i]
            normal = np.array([-d[1], d[0]]) / (np.linalg.norm(d) or 1.0)
            mid = 0.5 * (pts[i] + pts[j])
            inside = [rc for ring, rc in zip(layout['rings'], ring_centres) if i in ring and j in ring]
            if np.dot(normal, (inside[0] if inside else pts.mean(axis=0)) - mid) < 0:
                normal = -normal
            p = pts[i] + d * 0.14 + normal * 0.16 * unit
            q = pts[j] - d * 0.14 + normal * 0.16 * unit
            ax.plot([p[0], q[0]], [p[1], q[1]], color=col, lw=lw * 0.72, solid_capstyle='round', zorder=5)
    for r in layout['aromatic']:
        c_xy = pts[r].mean(axis=0)
        rad = np.linalg.norm(pts[r] - c_xy, axis=1).mean()
        ax.add_patch(Circle(c_xy, rad * 0.56, fill=False, ec=col, lw=lw * 0.6, alpha=0.85, zorder=5))
    ecols = {'N': '#2563EB', 'O': '#DC2626', 'S': '#B45309', 'F': '#00A087', 'CL': '#00A087', 'P': '#C2410C'}
    for i, a in enumerate(drawing['heavy']):
        el = _element(a)
        lbl, is_chg = atom_display_label(a, ligand_charges=lig_charges, fmt='mpl')
        if el != 'C' or is_chg:
            ax.text(
                pts[i, 0], pts[i, 1], lbl, ha='center', va='center',
                fontsize=het_fs * (0.94 if is_chg else 1.0), fontweight='bold',
                color=ecols.get(el, col), zorder=8,
                bbox=dict(boxstyle='round,pad=0.09' if is_chg else 'circle,pad=0.10', fc=paper, ec='none', alpha=0.92),
            )


def _write_force_clamp_html(path, data, mapper):
    lig = mapper.ligand_residue.resname.strip() if mapper.ligand_residue else 'LIG'
    stem = os.path.splitext(os.path.basename(mapper.structure_file))[0].upper()
    rows = sorted(data['atoms'], key=lambda r: -r['clamp_grip'])
    body_rows = ''.join(
        f"<tr><td><b>{_html.escape(r['atom'])}</b> ({_html.escape(r['element'])})</td>"
        f"<td>{r['clamp_grip']:.2f}</td><td>{r['attractive_mag']:.2f}</td>"
        f"<td>{r['pushback_mag']:.2f}</td><td>{r['lever_arm_A']:.2f} Å</td>"
        f"<td>{_html.escape(r['partner'] or '—')}</td></tr>"
        for r in rows
    )
    cage_rows = ''.join(
        f"<tr><td>{_html.escape(lbl)}</td><td><b>{pct:.1f}%</b></td></tr>"
        for lbl, pct in zip(data['cage_axis_labels'], data['cage_pct'])
    )
    doc = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<title>PandaMap Force-Clamp Seismograph — {_html.escape(stem)} ({_html.escape(lig)})</title>
<style>body{{font-family:Arial,Helvetica,sans-serif;margin:28px auto;max-width:880px;color:#1A202C;line-height:1.45}}
h1{{font-size:19px;margin-bottom:4px}} p.sub{{color:#526071;font-size:13px;margin-top:0}}
h2{{font-size:14px;color:#3C5488;border-bottom:1px solid #E2E8F0;padding-bottom:4px;margin-top:22px}}
table{{width:100%;border-collapse:collapse;font-size:13px}}
th,td{{text-align:left;padding:6px 10px;border-bottom:1px solid #E2E8F0}}
th{{border-top:1.5px solid #1A202C;border-bottom:1.2px solid #526071;background:#F8FAFC}}</style></head><body>
<h1>Mechanical Force-Clamp &amp; Torque Seismograph: {_html.escape(stem)} · {_html.escape(lig)}</h1>
<p class="sub">3D force balance: <b>{data['balance_pct']:.0f}%</b> · Net |ΣF|: <b>{data['net_force_mag']:.2f} kcal/(mol·Å)</b> ·
Net torque |Στ|: <b>{data['net_torque_mag']:.1f} kcal/mol</b> · Weakest cage axis: <b>{_html.escape(data['weakest_axis'])}</b></p>
<h2>Atomic Mechanical Clamping Table</h2>
<table><thead><tr><th>Atom</th><th>Total Grip |ΣF|</th><th>Attractive Tether</th><th>Wall Pushback</th><th>Lever Arm</th><th>Anchor Partner</th></tr></thead>
<tbody>{body_rows}</tbody></table>
<h2>6-Axis 3D Cage Restraint</h2>
<table><thead><tr><th>Pocket Axis</th><th>Relative Restraint</th></tr></thead><tbody>{cage_rows}</tbody></table>
</body></html>"""
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(doc)
    return path


def draw_force_clamp(mapper, output_file='force_clamp.png', dpi=300,
                     title=None, theme=None, interactive=True):
    """
    Render the Nature 183 mm Mechanical Force-Clamp & Torque Seismograph and
    optional offline companion ``.html`` table.
    """
    apply_nature_typography()
    data = analyze_force_clamp(mapper)
    dark = _is_dark(theme)
    paper = '#11161D' if dark else '#FFFFFF'
    ink = '#E5E7EB' if dark else '#1A202C'
    sub = '#9CA3AF' if dark else '#526071'
    grid = '#2D3748' if dark else '#E2E8F0'
    navy = '#7CA0DC' if dark else _NPG_NAVY
    teal = '#22C7AA' if dark else _NPG_TEAL
    red = '#F06A57' if dark else _NPG_RED
    gold = '#F59E0B' if dark else _NPG_GOLD

    lig_atoms = data['lig_atoms']
    drawing = data['drawing']
    pts = drawing['pts']
    F_att_2d = data['F_att_2d']
    F_rep_2d = data['F_rep_2d']
    clamp_mag = data['clamp_mag']
    arm_dist = data['arm_dist']
    atom_partner = data['atom_partner']
    n = len(lig_atoms)

    lig_name = mapper.ligand_residue.resname.strip() if mapper.ligand_residue else 'LIG'
    stem = os.path.splitext(os.path.basename(mapper.structure_file))[0].upper()

    with plt.rc_context(NATURE_FONT_RC):
        fig = plt.figure(figsize=(11.2, 6.7), facecolor=paper)
        ax_a = fig.add_axes([0.032, 0.095, 0.545, 0.765])
        ax_b = fig.add_axes([0.640, 0.515, 0.330, 0.340])
        ax_c = fig.add_axes([0.665, 0.090, 0.280, 0.320], projection='polar')
        for ax in (ax_a, ax_b, ax_c):
            ax.set_facecolor(paper)

        main_title = title or f"Mechanical Force-Clamp & Torque Seismograph: {stem} · {lig_name}"
        fig.text(0.032, 0.960, main_title, fontsize=11.5, fontweight='bold', color=ink, va='top')
        fig.text(
            0.032, 0.928,
            f"3D pairwise force balance = {data['balance_pct']:.0f}%  ·  "
            f"net |ΣF| = {data['net_force_mag']:.2f} kcal/(mol·Å)  ·  "
            f"net torque |Στ| = {data['net_torque_mag']:.1f} kcal/mol  ·  soft-core AMBER + H-bond clamp",
            fontsize=7.8, color=sub, va='top',
        )
        fig.add_artist(Line2D([0.032, 0.968], [0.900, 0.900], transform=fig.transFigure, color=grid, lw=0.75))

        # Panel a: 2D Force-Clamp Map
        c_max = float(clamp_mag.max()) or 1.0
        for i in range(n):
            frac = clamp_mag[i] / c_max
            col_h = navy if frac > 0.52 else (teal if frac > 0.24 else gold)
            ax_a.add_patch(Circle(pts[i], 0.20 + 0.44 * math.sqrt(max(0.0, frac)), fc=col_h, ec='none', alpha=0.18, zorder=2))

        com_2d = pts.mean(axis=0)
        ax_a.scatter([com_2d[0]], [com_2d[1]], s=36, marker='+', color=sub, lw=1.1, zorder=5.5)

        _draw_2d_skeleton(
            ax_a, drawing, getattr(mapper, 'ligand_charges', None),
            lw=2.1, col=ink, paper=paper, het_fs=6.8,
        )

        att_mags = np.linalg.norm(F_att_2d, axis=1)
        rep_mags = np.linalg.norm(F_rep_2d, axis=1)
        f_ref = max(float(att_mags.max()), float(rep_mags.max()), 1.0)
        for i in range(n):
            for vec2, mag, col, z, thresh in (
                (F_att_2d[i], float(att_mags[i]), teal, 6.2, 0.26),
                (F_rep_2d[i], float(rep_mags[i]), red, 6.4, 0.28),
            ):
                if mag < thresh:
                    continue
                u2 = vec2 / mag
                draw_len = 0.42 + 1.05 * math.sqrt(min(1.0, mag / f_ref))
                lw_v = 1.15 + 1.15 * math.sqrt(min(1.0, mag / f_ref))
                ax_a.annotate(
                    '', xy=pts[i] + u2 * draw_len, xytext=pts[i] + u2 * 0.14,
                    arrowprops=dict(arrowstyle='-|>,head_length=0.42,head_width=0.24', color=col, lw=lw_v, alpha=0.88),
                    zorder=z,
                )

        ranked_grip = np.argsort(-clamp_mag)
        top_locked = int(ranked_grip[0])
        second_locked = (
            next((int(k) for k in ranked_grip[1:] if np.linalg.norm(pts[k] - pts[top_locked]) > 2.0), int(ranked_grip[1]))
            if n >= 2 else top_locked
        )
        top_push = int(np.argmax(rep_mags))
        far_idx = [i for i in range(n) if arm_dist[i] > 4.0 and i not in (top_locked, second_locked, top_push)]
        top_floppy = min(far_idx, key=lambda k: clamp_mag[k]) if far_idx else int(np.argmin(clamp_mag))

        callouts = []
        seen_c = set()
        for idx, role, col in (
            (top_locked, 'Primary clamp', navy),
            (second_locked, '2nd clamp', teal),
            (top_floppy, 'Floppy tail', gold),
        ):
            if idx in seen_c:
                continue
            seen_c.add(idx)
            an = lig_atoms[idx].get_name().strip()
            partner = f" ← {atom_partner[idx]}" if idx in atom_partner else ""
            callouts.append((idx, f"{an}{partner}\n{role} ({clamp_mag[idx]:.1f})", col))
        if rep_mags[top_push] >= 0.35 and top_push not in seen_c:
            an = lig_atoms[top_push].get_name().strip()
            callouts.append((top_push, f"{an} · Wall pushback ({rep_mags[top_push]:.1f})", red))

        placed_t = []
        for idx, tag, col in callouts:
            out_v = _unit(pts[idx] - com_2d)
            tx, ty = pts[idx] + out_v * 2.15
            for mult in (2.05, 2.45, 2.85):
                for ang in (0, 0.55, -0.55, 1.15, -1.15, 1.8, -1.8):
                    ca, sa = math.cos(ang), math.sin(ang)
                    v = np.array([out_v[0] * ca - out_v[1] * sa, out_v[0] * sa + out_v[1] * ca])
                    cand = pts[idx] + v * mult
                    clear_mol = all(np.linalg.norm(cand - pts[k]) > 1.38 for k in range(n))
                    if clear_mol and all(abs(cand[0] - px0) > 2.4 or abs(cand[1] - py0) > 1.00 for px0, py0 in placed_t):
                        tx, ty = cand
                        break
                else:
                    continue
                break
            placed_t.append((tx, ty))
            ax_a.annotate(
                tag, xy=pts[idx], xytext=(tx, ty),
                fontsize=5.9, fontweight='bold', color=col, ha='center', va='center', zorder=10,
                arrowprops=dict(arrowstyle='-', color=col, lw=0.8),
                bbox=dict(boxstyle='round,pad=0.18', fc=paper, ec=col, lw=0.9, alpha=0.95),
            )

        lim = float(np.abs(pts).max()) + 2.85
        ax_a.set_xlim(-lim, lim)
        ax_a.set_ylim(-lim, lim)
        ax_a.set_aspect('equal')
        ax_a.axis('off')
        ax_a.text(0.0, 1.02, 'a', transform=ax_a.transAxes, fontsize=10.5, fontweight='bold', color=ink)
        ax_a.text(0.04, 1.02, 'Atomic mechanical clamping vectors & steric pushback', transform=ax_a.transAxes,
                  fontsize=8.0, fontweight='bold', color=ink)
        handles_a = [
            Line2D([0], [0], color=teal, lw=2.0, marker='>', ms=5, label='Attractive tether force'),
            Line2D([0], [0], color=red, lw=2.0, marker='>', ms=5, label='Steric pushback force'),
            Patch(fc=navy, alpha=0.25, label='High clamp grip'),
            Patch(fc=gold, alpha=0.25, label='Low restraint (floppy)'),
        ]
        ax_a.legend(
            handles=handles_a, loc='lower center', bbox_to_anchor=(0.5, -0.08),
            ncol=2, frameon=False, fontsize=6.4, labelcolor=ink,
        )

        # Panel b: Core-to-Tail Cantilever Restraint Profile
        arm_cols = [navy if c > 0.52 * c_max else (teal if c > 0.24 * c_max else gold) for c in clamp_mag]
        ax_b.scatter(arm_dist, clamp_mag, s=46, c=arm_cols, edgecolors=paper, lw=0.8, zorder=5)
        if float(arm_dist.max()) > 0.5:
            bins = np.linspace(0, float(arm_dist.max()) + 0.1, 7)
            bx, by = [], []
            for k in range(len(bins) - 1):
                m = (arm_dist >= bins[k]) & (arm_dist < bins[k + 1])
                if np.any(m):
                    bx.append(float(arm_dist[m].mean()))
                    by.append(float(np.median(clamp_mag[m])))
            if len(bx) >= 2:
                ax_b.plot(bx, by, color=ink, lw=1.3, ls='--', alpha=0.68, zorder=4)
        ax_b.axhspan(0, 0.24 * c_max, color=gold, alpha=0.09, zorder=1)
        ax_b.text(
            max(1.0, float(arm_dist.max())) * 0.98, 0.22 * c_max, 'Floppy cantilever tail zone',
            fontsize=5.9, color=gold, ha='right', va='top', style='italic', fontweight='bold', zorder=6,
            bbox=dict(boxstyle='round,pad=0.12', fc=paper, ec='none', alpha=0.82),
        )
        for idx, oxy in ((top_locked, (6, -2)), (second_locked, (5, 4)), (top_floppy, (-4, 7))):
            ax_b.annotate(
                lig_atoms[idx].get_name().strip(), (arm_dist[idx], clamp_mag[idx]),
                xytext=oxy, textcoords='offset points', fontsize=6.0, fontweight='bold', color=ink,
            )
        ax_b.set_xlabel(f'Lever arm from primary anchor {lig_atoms[top_locked].get_name().strip()} (Å)', fontsize=7.0, color=sub)
        ax_b.set_ylabel('Total clamp grip |ΣF|', fontsize=7.0, color=sub)
        ax_b.set_ylim(-0.15, c_max * 1.14)
        ax_b.tick_params(labelsize=6.4, colors=sub)
        ax_b.grid(True, color=grid, lw=0.5)
        ax_b.spines['top'].set_visible(False)
        ax_b.spines['right'].set_visible(False)
        ax_b.spines['left'].set_color(grid)
        ax_b.spines['bottom'].set_color(grid)
        ax_b.text(-0.18, 1.06, 'b', transform=ax_b.transAxes, fontsize=10.5, fontweight='bold', color=ink)
        ax_b.text(-0.08, 1.06, 'Core-to-tail cantilever restraint', transform=ax_b.transAxes, fontsize=7.8, fontweight='bold', color=ink)

        # Panel c: 6-Axis 3D Cage Radar
        axis_labels = ['+X\n(Mouth)', '+Y\n(Roof)', '+Z\n(Right)', '−X\n(Deep)', '−Y\n(Floor)', '−Z\n(Left)']
        norm_hex = data['cage_pct']
        ang_hex = np.linspace(0, 2 * np.pi, 6, endpoint=False)
        ax_c.plot(np.append(ang_hex, ang_hex[0]), np.append(norm_hex, norm_hex[0]), color=navy, lw=1.8)
        ax_c.fill(np.append(ang_hex, ang_hex[0]), np.append(norm_hex, norm_hex[0]), color=teal, alpha=0.22)
        weak_i = int(np.argmin(norm_hex))
        ax_c.scatter([ang_hex[weak_i]], [norm_hex[weak_i]], s=55, color=red, zorder=6)
        ax_c.set_xticks(ang_hex)
        ax_c.set_xticklabels(axis_labels, fontsize=6.0, color=ink, fontweight='bold')
        ax_c.set_ylim(0, 114)
        ax_c.set_yticks([33, 66, 100])
        ax_c.set_yticklabels(
            ['33%', '66%', '100%'], fontsize=5.3, color=sub,
            bbox=dict(boxstyle='round,pad=0.06', fc=paper, ec='none', alpha=0.75),
        )
        ax_c.set_rlabel_position(30)
        ax_c.grid(color=grid, lw=0.6)
        ax_c.spines['polar'].set_color(grid)
        fig.text(0.618, 0.435, 'c', fontsize=10.5, fontweight='bold', color=ink)
        fig.text(
            0.640, 0.435,
            f"6-axis 3D cage restraint (weakest: {axis_labels[weak_i].splitlines()[0]})",
            fontsize=7.6, fontweight='bold', color=ink,
        )

        os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)
        fig.savefig(output_file, dpi=dpi, facecolor=paper)
        plt.close(fig)

    if interactive:
        html_path = os.path.splitext(output_file)[0] + '.html'
        _write_force_clamp_html(html_path, data, mapper)

    logger.info(
        f"Force-Clamp Seismograph saved to {output_file} "
        f"(balance {data['balance_pct']:.0f}%, weakest cage axis {data['weakest_axis']})"
    )
    return output_file
