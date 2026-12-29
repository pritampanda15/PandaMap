"""
Animated 2D MD Contact Movie generator (.gif / .mp4).

Turns a full MD trajectory (or docking ensemble) into a smooth, rock-steady
2D animation where:

* The ligand 2D skeletal formula and binding-site residue seats stay **locked**
  in place across the entire movie (computed once from trajectory occupancy so
  nothing flips or jumps between frames).
* Active contacts light up with vibrant interaction lines and pill badges as
  H-bonds, water bridges, salt bridges, halogen bonds, and π-stacking form and
  break frame by frame, while inactive residue seats softly dim.
* A synced live timeline sparkline underneath tracks total contacts and
  polar/water interactions with a moving playhead cursor, timestamp, and score.

Supports ``.gif`` with zero external binaries (via Pillow) and ``.mp4`` when
``ffmpeg`` is available on ``PATH``.
"""
import csv
import logging
import math
import os
import shutil
import subprocess
from collections import defaultdict

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyBboxPatch

from .colorschemes import load_color_scheme
from .diagram import (
    ATOM_COLOURS,
    INTERACTION_STYLE,
    _OTHER_RESIDUE,
    _PRIORITY,
    _RESIDUE_CLASS,
    _RING_TYPES,
    _spread_angles,
)
from .ligand2d import element_of, layout_ligand, smallest_ring
from .ligand_charges import atom_display_label
from .occupancy_map import _load_contact_occupancy, _load_ligand_heavy_atoms

logger = logging.getLogger("pandamap")

_BOX_W, _BOX_H = 2.48, 1.06
_R_LIGAND = 3.35
_R_RESIDUES = 8.9


def _box_edge(centre, target, pad=0.08):
    d = np.asarray(target, dtype=float) - centre
    norm = np.linalg.norm(d)
    if norm == 0:
        return np.array(centre, dtype=float)
    d /= norm
    tx = (_BOX_W / 2 + pad) / abs(d[0]) if abs(d[0]) > 1e-9 else float('inf')
    ty = (_BOX_H / 2 + pad) / abs(d[1]) if abs(d[1]) > 1e-9 else float('inf')
    return centre + d * min(tx, ty)


def _load_fingerprints(fingerprints_csv):
    """Return (frame_indices, times_ns, feature_keys, matrix_bool)."""
    with open(fingerprints_csv, encoding='utf-8') as fh:
        reader = csv.reader(fh)
        header = next(reader, None)
        if not header or len(header) < 2:
            return [], [], [], np.zeros((0, 0), dtype=bool)
        feat_cols = header[2:]
        feature_keys = []
        for col in feat_cols:
            if ':' in col:
                lbl, itype = col.rsplit(':', 1)
                feature_keys.append((lbl.strip(), itype.strip()))
            else:
                feature_keys.append((col.strip(), ''))

        frame_idxs = []
        times_ns = []
        rows = []
        for row in reader:
            if not row:
                continue
            frame_idxs.append(int(row[0]))
            times_ns.append(float(row[1]))
            rows.append([c == '1' for c in row[2:2 + len(feat_cols)]])

    mat = np.array(rows, dtype=bool) if rows else np.zeros((0, len(feat_cols)), dtype=bool)
    return frame_idxs, times_ns, feature_keys, mat


def _load_summary(summary_csv):
    """Return dict frame_idx -> (time_ns, n_interactions, hbonds, water_bridges, score)."""
    out = {}
    if not summary_csv or not os.path.isfile(summary_csv):
        return out
    with open(summary_csv, encoding='utf-8') as fh:
        for row in csv.DictReader(fh):
            fidx = int(row['frame_idx'])
            out[fidx] = {
                'time_ns': float(row['time_ns']),
                'n_interactions': int(row.get('n_interactions', 0)),
                'hydrogen_bonds': int(row.get('hydrogen_bonds', 0)),
                'water_bridges': int(row.get('water_bridges', 0)),
                'score': float(row.get('score', 0.0)),
            }
    return out


def _canvas_rgb(fig):
    """Grab the rendered Agg canvas as an HxWx3 uint8 array (even dimensions)."""
    fig.canvas.draw()
    buf = np.asarray(fig.canvas.buffer_rgba(), dtype=np.uint8)
    rgb = buf[:, :, :3]
    h, w = rgb.shape[:2]
    # Ensure even width/height for H.264 / yuv420p compatibility
    if h % 2 == 1:
        rgb = rgb[:-1, :, :]
    if w % 2 == 1:
        rgb = rgb[:, :-1, :]
    return np.ascontiguousarray(rgb)


def _save_gif(frames_rgb, output_file, fps):
    from PIL import Image

    if not frames_rgb:
        raise RuntimeError("No frames rendered for trajectory movie.")
    pil_frames = [
        Image.fromarray(arr, mode='RGB').quantize(colors=256, method=Image.Quantize.MEDIANCUT)
        for arr in frames_rgb
    ]
    duration_ms = max(20, int(round(1000.0 / max(1, fps))))
    pil_frames[0].save(
        output_file,
        format='GIF',
        save_all=True,
        append_images=pil_frames[1:],
        duration=duration_ms,
        loop=0,
        optimize=True,
    )


def _save_mp4(frames_rgb, output_file, fps):
    ffmpeg = shutil.which('ffmpeg')
    if not ffmpeg:
        raise RuntimeError(
            "Writing .mp4 movies requires 'ffmpeg' on PATH. "
            "Install ffmpeg or use a .gif output path (no external tools required)."
        )
    if not frames_rgb:
        raise RuntimeError("No frames rendered for trajectory movie.")
    h, w = frames_rgb[0].shape[:2]
    cmd = [
        ffmpeg,
        '-y',
        '-f', 'rawvideo',
        '-vcodec', 'rawvideo',
        '-pix_fmt', 'rgb24',
        '-s', f'{w}x{h}',
        '-r', str(max(1, int(round(fps)))),
        '-i', '-',
        '-an',
        '-vcodec', 'libx264',
        '-pix_fmt', 'yuv420p',
        '-crf', '20',
        '-movflags', '+faststart',
        output_file,
    ]
    proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    try:
        for arr in frames_rgb:
            proc.stdin.write(arr.tobytes())
        proc.stdin.close()
        err = proc.stderr.read()
        proc.wait(timeout=180)
    except Exception:
        proc.kill()
        proc.wait()
        raise
    if proc.returncode != 0:
        raise RuntimeError(f"ffmpeg failed (exit {proc.returncode}): {err.decode('utf-8', 'replace')[:400]}")


def create_trajectory_movie(
    fingerprints_csv,
    contact_occupancy_csv,
    ligand_pdb,
    summary_csv=None,
    output_file='trajectory_movie.gif',
    fps=8,
    max_frames=80,
    min_occupancy=10.0,
    max_residues=20,
    ligand_name=None,
    title=None,
    color_scheme=None,
    dpi=115,
):
    """
    Render an animated 2D contact movie (``.gif`` or ``.mp4``) of an MD
    trajectory or docking ensemble.

    Parameters
    ----------
    fingerprints_csv : str
        Path to ``trajectory_fingerprints.csv`` written by the Rust MD engine.
    contact_occupancy_csv : str
        Path to ``contact_occupancy.csv`` written by the Rust MD engine.
    ligand_pdb : str
        Path to ``ligand_reference.pdb`` (heavy-atom ligand geometry).
    summary_csv : str, optional
        Path to ``trajectory_summary.csv`` for live interaction scores and counts.
    output_file : str
        Output path ending in ``.gif`` (default, uses Pillow) or ``.mp4`` (uses ``ffmpeg``).
    fps : int
        Playback frames per second (default: 8).
    max_frames : int
        Maximum frames to render (evenly sampled across the full trajectory; default: 80).
    min_occupancy : float
        Minimum contact occupancy (%) for a residue seat to be included (default: 10.0).
    max_residues : int
        Maximum residue boxes placed around the ligand (default: 20).
    ligand_name : str, optional
        Display name of the ligand.
    title : str, optional
        Custom movie title.
    color_scheme : str or dict, optional
        Any PandaMap colour scheme (``default``, ``dark``, ``colorblind``, etc.).
    dpi : int
        Frame resolution (default: 115 -> ~1060x1200 px).

    Returns
    -------
    str
        Path to the written movie file.
    """
    ext = os.path.splitext(output_file)[1].lower()
    if ext not in ('.gif', '.mp4'):
        raise ValueError(f"Unsupported movie format '{ext}'. Use '.gif' or '.mp4'.")

    frame_idxs, times_ns, feature_keys, mat = _load_fingerprints(fingerprints_csv)
    if not frame_idxs:
        raise ValueError(f"No trajectory frames found in {fingerprints_csv}")

    summary_map = _load_summary(summary_csv)
    heavy = _load_ligand_heavy_atoms(ligand_pdb)
    layout = layout_ligand(heavy)
    pts = np.array(layout['coords'], dtype=float)
    extent = np.abs(pts).max()
    unit = min(_R_LIGAND / extent if extent > 0 else 1.0, 1.15)
    pts *= unit
    bonds, neighbours = layout['bonds'], layout['neighbours']

    name_to_idx = {}
    for i, atom in enumerate(heavy):
        name_to_idx.setdefault(atom.get_name().strip().upper(), i)

    raw_rows = _load_contact_occupancy(contact_occupancy_csv)
    filtered = [r for r in raw_rows if r['occupancy_pct'] >= float(min_occupancy)]
    if not filtered and raw_rows:
        filtered = sorted(
            raw_rows,
            key=lambda r: (
                -r['occupancy_pct'],
                _PRIORITY.get(r['interaction_type'], 99),
                -r['residue_occupancy_pct'],
                r['resnum'],
            ),
        )[:10]

    # Select top max_residues seats (locked for the entire movie)
    res_total_occ = {}
    res_best_prio = {}
    for r in filtered:
        rkey = (r['residue'], r['resnum'], r['chain'], r['label'])
        res_total_occ[rkey] = max(res_total_occ.get(rkey, 0.0), r['residue_occupancy_pct'])
        res_best_prio[rkey] = min(res_best_prio.get(rkey, 99), _PRIORITY.get(r['interaction_type'], 99))

    ranked_res = sorted(
        res_total_occ,
        key=lambda k: (-res_total_occ[k], res_best_prio[k], k[2], k[1], k[0]),
    )[:max_residues]
    keep_set = set(ranked_res)
    filtered = [r for r in filtered if (r['residue'], r['resnum'], r['chain'], r['label']) in keep_set]

    # Map (label, interaction_type) -> fingerprint column index
    feat_to_col = {fk: idx for idx, fk in enumerate(feature_keys)}

    partners = {}

    def target_point(row):
        itype = row['interaction_type']
        aname = row['ligand_atom'].strip().upper()
        idx = name_to_idx.get(aname)
        if idx is None:
            sym = (row['ligand_element'] or aname[:2] or 'M').capitalize()
            key = ('partner', aname)
            if key not in partners:
                angle = len(partners) * 1.1 + 0.6
                xy = np.array([math.cos(angle), math.sin(angle)]) * (_R_LIGAND + 1.15)
                partners[key] = (sym, xy)
            return key, partners[key][1]
        if itype in _RING_TYPES:
            ring = smallest_ring(idx, neighbours)
            if ring:
                return ('ring', tuple(sorted(ring))), pts[ring].mean(axis=0)
        return ('atom', idx), pts[idx]

    contacts = defaultdict(lambda: defaultdict(list))
    targets = {}
    for row in filtered:
        rkey = (row['residue'], row['resnum'], row['chain'], row['label'])
        tkey, xy = target_point(row)
        targets[tkey] = xy
        contacts[rkey][tkey].append(row)

    residues = [k for k in ranked_res if k in contacts]
    preferred = []
    for rkey in residues:
        ws = [max(r['occupancy_pct'] for r in rows) for rows in contacts[rkey].values()]
        vecs = [targets[t] for t in contacts[rkey]]
        v = np.average(vecs, axis=0, weights=ws)
        preferred.append(math.atan2(v[1], v[0]))

    n_res = len(residues)
    radius = max(_R_RESIDUES, n_res * (_BOX_W + 0.52) / (2 * math.pi))
    limit = radius + 1.9
    font = (_R_RESIDUES + 1.9) / limit

    theme = load_color_scheme(color_scheme) if not isinstance(color_scheme, dict) else dict(color_scheme)
    theme = dict(theme or {})
    font *= theme.get('scale', 1.0)
    fs = lambda size: max(theme.get('min_font', 0), size * font)
    weight = theme.get('weight', 'bold')
    ink = theme.get('ink', '#212529')
    atom_colours = {**ATOM_COLOURS, **theme.get('atom_colours', {})}
    paper = theme.get('paper', 'white')
    fills = theme.get('residue_fills', {})
    is_dark = paper.lower() in ('#16181b', '#111111', '#000000', 'black')
    box_edge = theme.get('box_edge', '#adb5bd' if is_dark else '#495057')
    muted_text = '#8b949e' if is_dark else '#6c757d'
    active_edge = '#38BDF8' if is_dark else '#00A087'
    grid_col = '#2a2f36' if is_dark else '#eaecef'

    def colour_of(itype):
        default = INTERACTION_STYLE.get(itype, (itype, '#495057', '-', '?'))[1]
        return (theme.get('colours') or {}).get(itype, default)

    order, angles = _spread_angles(preferred, math.radians(20))
    centre = {residues[i]: np.array([math.cos(a), math.sin(a)]) * radius
              for i, a in zip(order, angles)}

    # Merge nearby targets per residue so each residue draws clean rays
    def _overlapping(c, a, b):
        if np.linalg.norm(targets[a] - targets[b]) < 2.3:
            return True
        va, vb = targets[a] - c, targets[b] - c
        na, nb = np.linalg.norm(va), np.linalg.norm(vb)
        if na < 1e-6 or nb < 1e-6:
            return True
        cos = np.clip(np.dot(va, vb) / (na * nb), -1.0, 1.0)
        return math.degrees(math.acos(cos)) < 14.0

    for rkey in residues:
        c = centre[rkey]
        groups = sorted(
            contacts[rkey].items(),
            key=lambda kv: (-max(r['occupancy_pct'] for r in kv[1]),
                            min(_PRIORITY.get(r['interaction_type'], 99) for r in kv[1])),
        )
        merged = {}
        for tkey, rows in groups:
            host = next((h for h in merged if _overlapping(c, h, tkey)), None)
            merged.setdefault(host or tkey, []).extend(rows)
        contacts[rkey] = merged

    # Sample frame indices cleanly across the entire trajectory
    total_traj_frames = len(frame_idxs)
    if max_frames and total_traj_frames > max_frames:
        sample_positions = np.unique(np.round(np.linspace(0, total_traj_frames - 1, int(max_frames))).astype(int))
    else:
        sample_positions = np.arange(total_traj_frames, dtype=int)

    # ---- build persistent Matplotlib canvas (drawn once, updated in-place) ----
    fig = plt.figure(figsize=(9.4, 10.8), facecolor=paper)
    gs = fig.add_gridspec(2, 1, height_ratios=[5.35, 1.05], hspace=0.05,
                          left=0.075, right=0.965, top=0.91, bottom=0.105)
    ax = fig.add_subplot(gs[0])
    ax_t = fig.add_subplot(gs[1])

    ax.set_facecolor(paper)
    ax.set_aspect('equal')
    ax.axis('off')
    ax.set_xlim(-limit, limit)
    ax.set_ylim(-limit, limit)

    # Draw static 2D ligand once (matching occupancy_map.py)
    ring_centres = [pts[ring].mean(axis=0) for ring in layout['rings']]
    for i, j in bonds:
        ax.plot([pts[i][0], pts[j][0]], [pts[i][1], pts[j][1]], color=ink,
                lw=2.5 * font, solid_capstyle='round', zorder=3)
        if (i, j) in layout['double'] or (j, i) in layout['double']:
            d = pts[j] - pts[i]
            normal = np.array([-d[1], d[0]]) / (np.linalg.norm(d) or 1.0)
            mid = (pts[i] + pts[j]) / 2
            inside = [c for ring, c in zip(layout['rings'], ring_centres)
                      if i in ring and j in ring]
            towards = (inside[0] if inside else pts.mean(axis=0)) - mid
            if np.dot(normal, towards) < 0:
                normal = -normal
            p = pts[i] + d * 0.14 + normal * 0.17 * unit
            q = pts[j] - d * 0.14 + normal * 0.17 * unit
            ax.plot([p[0], q[0]], [p[1], q[1]], color=ink, lw=1.8 * font,
                    solid_capstyle='round', zorder=3)
    for ring in layout['aromatic']:
        c_xy = pts[ring].mean(axis=0)
        r_ring = np.linalg.norm(pts[ring] - c_xy, axis=1).mean()
        ax.add_patch(Circle(c_xy, r_ring * 0.58, fill=False, ec=ink,
                            lw=1.45 * font, zorder=3))

    for i, atom in enumerate(heavy):
        el = element_of(atom)
        lbl, is_chg = atom_display_label(atom, fmt='mpl')
        if el != 'C' or is_chg or not neighbours[i]:
            ax.text(pts[i, 0], pts[i, 1], lbl, ha='center', va='center',
                    fontsize=fs(10.6 if is_chg else 12.2), fontweight=weight,
                    color=atom_colours.get(el, ink), zorder=5,
                    bbox=dict(boxstyle='round,pad=0.14' if is_chg else 'circle,pad=0.12',
                              fc=paper, ec='none'))

    for sym, xy in partners.values():
        ax.add_patch(Circle(xy, 0.36, fc='#fff3bf', ec='#d9480f', lw=1.5 * font, zorder=5))
        ax.text(xy[0], xy[1], sym, ha='center', va='center',
                fontsize=fs(9.8), fontweight=weight, color='#d9480f', zorder=6)

    # Create residue box artists + per-ray dynamic interaction artists
    multi_chain = len({r[2] for r in residues if r[2]}) > 1
    used_types = set()
    res_artists = {}       # rkey -> (patch, txt_name, txt_occ, fill_col, is_persistent)
    ray_artists = []       # list of dicts with col_indices, line, ghost_line, dot, pills

    for rkey in residues:
        resname, resnum, chain, label = rkey
        c = centre[rkey]
        total_occ = res_total_occ.get(rkey, 0.0)
        cls_label, fill = _RESIDUE_CLASS.get(resname, _OTHER_RESIDUE)
        fill = fills.get(cls_label, fill)
        box_fc = theme.get('box_fill', fill)

        patch = FancyBboxPatch(
            (c[0] - _BOX_W / 2, c[1] - _BOX_H / 2), _BOX_W, _BOX_H,
            boxstyle='round,pad=0.02,rounding_size=0.25', zorder=6,
            fc=box_fc, ec=box_edge, lw=1.4 * font, ls='-',
        )
        ax.add_patch(patch)

        res_txt = f"{resname} {resnum}" + (f" {chain}" if (multi_chain and chain) else "")
        t_name = ax.text(c[0], c[1] + _BOX_H * 0.16, res_txt, ha='center', va='center',
                         fontsize=fs(10.6 if multi_chain else 11.4),
                         fontweight=weight, color=ink, zorder=7)
        occ_txt = f"{total_occ:.0f}%" if total_occ >= 10.0 else f"{total_occ:.1f}%"
        t_occ = ax.text(c[0], c[1] - _BOX_H * 0.24, occ_txt, ha='center', va='center',
                        fontsize=fs(8.8), color=muted_text, zorder=7)
        res_artists[rkey] = (patch, t_name, t_occ, total_occ >= 70.0)

        groups = sorted(
            contacts[rkey].items(),
            key=lambda kv: (-max(r['occupancy_pct'] for r in kv[1]),
                            min(_PRIORITY.get(r['interaction_type'], 99) for r in kv[1])),
        )
        group_entries = []
        total_badges = 0
        for tkey, members in groups:
            by_type = {}
            for m in members:
                it = m['interaction_type']
                if it not in by_type or m['occupancy_pct'] > by_type[it]['occupancy_pct']:
                    by_type[it] = m
            ordered = sorted(
                by_type.values(),
                key=lambda r: (-r['occupancy_pct'], _PRIORITY.get(r['interaction_type'], 99)),
            )[:3]
            group_entries.append((tkey, ordered))
            total_badges += len(ordered)

        slot = 0
        for g, (tkey, ordered) in enumerate(group_entries):
            dom = ordered[0]
            dom_type = dom['interaction_type']
            used_types.update(r['interaction_type'] for r in ordered)

            end = np.asarray(targets[tkey], dtype=float)
            start = _box_edge(c, end)
            direction = end - start
            length = np.linalg.norm(direction)
            if length < 1e-6:
                continue
            direction /= length
            start = start + np.array([-direction[1], direction[0]]) * 0.24 * (
                g - (len(group_entries) - 1) / 2
            )
            end = end - direction * {'atom': 0.30, 'partner': 0.42}.get(tkey[0], 0.0)
            seg_len = float(np.linalg.norm(end - start))

            # Subtle persistent ghost line (shown softly when contact is momentarily off)
            ghost_alpha = 0.14 if dom['occupancy_pct'] >= 30.0 else 0.0
            ghost_line = None
            if ghost_alpha > 0:
                ghost_line, = ax.plot(
                    [start[0], end[0]], [start[1], end[1]],
                    color=muted_text, ls=':', lw=0.9 * font, alpha=ghost_alpha, zorder=1,
                )

            linestyle = INTERACTION_STYLE.get(dom_type, (dom_type, '#495057', '-', '?'))[2]
            colour = colour_of(dom_type)
            active_line, = ax.plot(
                [start[0], end[0]], [start[1], end[1]],
                color=colour, ls=linestyle, lw=2.9 * font, alpha=0.95,
                solid_capstyle='round', zorder=2, visible=False,
            )
            dot = None
            if tkey[0] == 'ring':
                dot, = ax.plot(
                    end[0], end[1], 'o', ms=5.8 * font,
                    color=colour, alpha=0.95, zorder=4, visible=False,
                )

            adx, ady = abs(float(direction[0])), abs(float(direction[1]))
            pill_w, pill_h = 1.25 * font, 0.70 * font
            sep_x = pill_w / adx if adx > 1e-4 else float('inf')
            sep_y = pill_h / ady if ady > 1e-4 else float('inf')
            ideal_step = min(sep_x, sep_y)
            first_g = min(1.20, max(0.72, 0.55 * ideal_step + 0.20))
            avail = max(0.5, seg_len - first_g - 0.70)
            n_here = max(1, total_badges - 1)
            step_g = min(max(ideal_step, 0.92), avail / n_here) if total_badges > 1 else 0.0

            pills = []
            for rec in ordered:
                it = rec['interaction_type']
                col_idx = feat_to_col.get((label, it))
                badge = INTERACTION_STYLE.get(it, (it, '#495057', '-', '?'))[3]
                bcolour = colour_of(it)
                p = start + direction * (first_g + step_g * slot)
                slot += 1
                txt_artist = ax.text(
                    p[0], p[1], badge, ha='center', va='center',
                    fontsize=fs(8.6), fontweight='bold', color=bcolour, zorder=8,
                    bbox=dict(boxstyle='round,pad=0.22,rounding_size=0.45',
                              fc=paper, ec=bcolour, lw=1.45 * font, alpha=0.97),
                    visible=False,
                )
                pills.append((col_idx, it, bcolour, INTERACTION_STYLE.get(it, (it, bcolour, '-', badge))[2], txt_artist))

            ray_artists.append({
                'rkey': rkey,
                'ghost_line': ghost_line,
                'active_line': active_line,
                'dot': dot,
                'pills': pills,
            })

    # ---- live timeline sparkline underneath ---------------------------------
    t_arr = np.array(times_ns, dtype=float)
    use_frame_axis = float(np.ptp(t_arr)) < 1e-6 if len(t_arr) else True
    x_all = np.arange(len(t_arr), dtype=float) if use_frame_axis else t_arr
    y_tot = np.array(
        [summary_map[f]['n_interactions'] if f in summary_map else int(mat[i].sum())
         for i, f in enumerate(frame_idxs)],
        dtype=float,
    )
    y_polar = np.array(
        [summary_map[f]['hydrogen_bonds'] + summary_map[f]['water_bridges']
         if f in summary_map else 0
         for f in frame_idxs],
        dtype=float,
    )

    ax_t.set_facecolor(paper)
    tot_col = '#60A5FA' if is_dark else '#3C5488'
    pol_col = '#2DD4BF' if is_dark else '#00A087'
    play_col = '#F87171' if is_dark else '#E64B35'
    ax_t.fill_between(x_all, 0, y_tot, color=tot_col, alpha=0.14)
    ax_t.plot(x_all, y_tot, color=tot_col, lw=1.4, label='Total contacts')
    if np.any(y_polar > 0):
        ax_t.plot(x_all, y_polar, color=pol_col, lw=1.2, alpha=0.9, label='H-bonds + Water')
    playhead = ax_t.axvline(x_all[0], color=play_col, lw=1.8, zorder=5)
    playdot, = ax_t.plot([x_all[0]], [y_tot[0]], 'o', color=play_col, ms=5.5, zorder=6)

    ax_t.set_xlim(float(x_all[0]), float(x_all[-1]) if len(x_all) > 1 else float(x_all[0]) + 1.0)
    ax_t.set_ylim(0, max(3.0, float(y_tot.max()) * 1.18))
    ax_t.set_xlabel('Frame / Pose' if use_frame_axis else 'Simulation Time (ns)', fontsize=9.2, color=ink)
    ax_t.set_ylabel('Contacts', fontsize=9.0, color=ink)
    ax_t.tick_params(colors=muted_text, labelsize=8.2)
    ax_t.spines['top'].set_visible(False)
    ax_t.spines['right'].set_visible(False)
    ax_t.spines['left'].set_color(grid_col)
    ax_t.spines['bottom'].set_color(grid_col)
    ax_t.grid(color=grid_col, lw=0.6)
    ax_t.legend(frameon=False, fontsize=8.0, loc='upper right', labelcolor=ink)

    # Header + legend
    lig_lbl = ligand_name or (heavy[0].get_parent().resname.strip() if heavy else '')
    main_title = title or ("PandaMap MD Contact Movie" + (f": {lig_lbl}" if lig_lbl else ""))
    fig.text(0.5, 0.962, main_title, ha='center', va='top',
             fontsize=15.0, fontweight='bold', color=ink)
    status_txt = fig.text(0.5, 0.928, "", ha='center', va='top',
                          fontsize=10.2, color=muted_text, family='monospace')

    handles = [
        Line2D([0], [0], color=colour_of(t), ls=INTERACTION_STYLE[t][2],
               lw=2.4, label=INTERACTION_STYLE[t][0])
        for t in INTERACTION_STYLE if t in used_types
    ]
    if handles:
        fig.legend(
            handles=handles, loc='lower center', ncol=min(6, len(handles)),
            frameon=False, fontsize=8.8, bbox_to_anchor=(0.5, 0.012),
            handlelength=2.0, columnspacing=1.15, labelcolor=ink,
        )

    # ---- render each sampled frame by updating artists in-place -------------
    total_span_ns = float(t_arr[-1]) if len(t_arr) else 0.0
    frames_rgb = []

    for pos in sample_positions:
        row_bits = mat[pos]
        fidx = frame_idxs[pos]
        t_ns = times_ns[pos]
        sinfo = summary_map.get(fidx)
        n_contacts = sinfo['n_interactions'] if sinfo else int(row_bits.sum())
        score_str = f"  ·  score {sinfo['score']:+.1f}" if sinfo else ""

        if use_frame_axis:
            status_txt.set_text(
                f"frame {fidx + 1:>4d} / {total_traj_frames:<4d}  ·  {n_contacts:>2d} contacts{score_str}"
            )
        else:
            status_txt.set_text(
                f"t = {t_ns:5.1f} / {total_span_ns:.1f} ns  ·  frame {fidx + 1:>4d}/{total_traj_frames}  ·  {n_contacts:>2d} contacts{score_str}"
            )

        active_residues = set()
        for ray in ray_artists:
            active_pills = []
            for col_idx, it, bcol, bls, pill_artist in ray['pills']:
                is_on = bool(col_idx is not None and row_bits[col_idx])
                pill_artist.set_visible(is_on)
                if is_on:
                    active_pills.append((it, bcol, bls))

            if active_pills:
                active_residues.add(ray['rkey'])
                # Style line using the highest-priority active interaction on this ray
                active_pills.sort(key=lambda x: _PRIORITY.get(x[0], 99))
                _, top_col, top_ls = active_pills[0]
                ray['active_line'].set_color(top_col)
                ray['active_line'].set_linestyle(top_ls)
                ray['active_line'].set_visible(True)
                if ray['dot'] is not None:
                    ray['dot'].set_color(top_col)
                    ray['dot'].set_visible(True)
                if ray['ghost_line'] is not None:
                    ray['ghost_line'].set_visible(False)
            else:
                ray['active_line'].set_visible(False)
                if ray['dot'] is not None:
                    ray['dot'].set_visible(False)
                if ray['ghost_line'] is not None:
                    ray['ghost_line'].set_visible(True)

        for rkey, (patch, t_name, t_occ, is_pers) in res_artists.items():
            if rkey in active_residues:
                patch.set_alpha(1.0)
                patch.set_edgecolor(active_edge if is_pers else box_edge)
                patch.set_linewidth((2.5 if is_pers else 1.8) * font)
                t_name.set_alpha(1.0)
                t_occ.set_alpha(0.95)
            else:
                patch.set_alpha(0.22)
                patch.set_edgecolor(box_edge)
                patch.set_linewidth(1.0 * font)
                t_name.set_alpha(0.32)
                t_occ.set_alpha(0.25)

        cur_x = x_all[pos]
        playhead.set_xdata([cur_x, cur_x])
        playdot.set_data([cur_x], [y_tot[pos]])
        frames_rgb.append(_canvas_rgb(fig))

    plt.close(fig)

    out_dir = os.path.dirname(os.path.abspath(output_file))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    if ext == '.gif':
        _save_gif(frames_rgb, output_file, fps=fps)
    else:
        _save_mp4(frames_rgb, output_file, fps=fps)

    logger.info("Animated MD contact movie saved to: %s (%d frames @ %d fps)",
                output_file, len(frames_rgb), fps)
    return output_file
