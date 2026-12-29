"""
Multi-model analysis: run PandaMap on every model of an NMR ensemble or a
trajectory saved as a multi-MODEL PDB file, and aggregate the results.
"""
import logging
import os
import tempfile
from collections import defaultdict

from .structure_io import MultiFormatParser

logger = logging.getLogger("pandamap")


def analyze_trajectory(structure_file, ligand_resname=None,
                       output_dir='.', dpi=300,
                       generate_reports=False,
                       frame_step=1,
                       ligand_chain=None,
                       ligand_resnum=None,
                       diagrams=('modern',),
                       color_scheme=None,
                       strict_halogens=False,
                       strict_hbond_geometry=False,
                       water_angle_check=True):
    """
    Analyse every structural model (frame) in a multi-model PDB/mmCIF file and
    aggregate interaction statistics across the ensemble.

    Multi-model PDB files are produced by NMR refinement, conformational
    sampling, or converted from MD trajectories (e.g., via MDAnalysis or
    GROMACS trjconv).  For true MD trajectories in DCD/XTC format, convert
    to multi-model PDB first:
        ``gmx trjconv -f traj.xtc -s topol.tpr -o traj_frames.pdb``
        ``mdconvert traj.dcd -o traj_frames.pdb``

    Parameters
    ----------
    structure_file : str
        Path to a multi-model PDB or mmCIF file.
    ligand_resname : str, optional
        Three-letter residue name of the ligand (auto-detected if None).
    output_dir : str
        Directory for per-frame PNGs and an aggregated summary CSV.
    dpi : int
        Resolution for per-frame PNG images.
    generate_reports : bool
        If True, generate a text report for each frame.
    frame_step : int
        Analyse every Nth frame (1 = every frame, 2 = every other, etc.).

    Returns
    -------
    dict
        'per_frame'   : list of per-frame result dicts (frame_idx, interactions, dG)
        'mean_counts' : dict of interaction_type → mean count across frames
        'occupancy'   : dict of residue_id → fraction of frames it appears
        'summary_csv' : path to the written CSV file
    """
    import csv
    from .core import HybridProtLigMapper

    os.makedirs(output_dir, exist_ok=True)

    # Count models in the file
    parser = MultiFormatParser()
    structure = parser.parse_structure(structure_file)
    models = list(structure.get_models())

    if len(models) == 0:
        raise ValueError(f"No structural models found in {structure_file}")

    if len(models) == 1:
        logger.warning("Warning: Only one model found. "
              "For trajectory analysis supply a multi-model PDB file.")

    # Per-frame results
    per_frame = []
    residue_frame_counts = defaultdict(int)
    interaction_sums = defaultdict(int)
    n_analysed = 0

    # Write a single-model PDB from each model for HybridProtLigMapper
    tmp_pdb = tempfile.NamedTemporaryFile(suffix='.pdb', delete=False)
    tmp_path = tmp_pdb.name
    tmp_pdb.close()

    for model_idx, model in enumerate(models):
        if model_idx % frame_step != 0:
            continue

        # Write this model to a temporary single-model PDB
        from Bio.PDB import PDBIO, Select

        class SingleModelSelect(Select):
            def __init__(self, target_model_id):
                self._mid = target_model_id
            def accept_model(self, m):
                return 1 if m.id == self._mid else 0

        io = PDBIO()
        io.set_structure(structure)
        io.save(tmp_path, select=SingleModelSelect(model.id))

        # Run PandaMap on this frame
        try:
            mapper = HybridProtLigMapper(
                tmp_path, ligand_resname=ligand_resname,
                ligand_chain=ligand_chain, ligand_resnum=ligand_resnum,
                strict_halogens=strict_halogens,
                strict_hbond_geometry=strict_hbond_geometry,
                water_angle_check=water_angle_check,
            )
            mapper.detect_interactions()
            affinity = mapper.estimate_binding_affinity()

            frame_counts = {k: len(v) for k, v in mapper.interactions.items()}
            for itype, cnt in frame_counts.items():
                interaction_sums[itype] += cnt

            # Count actual contacting residues (not mere proximity neighbors)
            contacting = set()
            for hits in mapper.interactions.values():
                for hit in hits:
                    res = hit.get('protein_residue')
                    if res is not None:
                        contacting.add((res.resname, res.id[1]))
            for res_id in contacting:
                residue_frame_counts[res_id] += 1

            frame_result = {
                'frame_idx': model_idx,
                'model_id': model.id,
                'interaction_counts': frame_counts,
                'dG_estimated': affinity['dG_estimated'],
                'interacting_residues': sorted(contacting),
            }

            # Optionally generate visualisation
            if diagrams:
                png_path = os.path.join(
                    output_dir,
                    f"{os.path.splitext(os.path.basename(structure_file))[0]}_frame{model_idx:04d}.png"
                )
                try:
                    mapper.calculate_realistic_solvent_accessibility()
                    mapper.run_analysis(
                        output_file=png_path, dpi=dpi, use_dssp=False,
                        title=f"Frame {model_idx}", diagrams=diagrams,
                        color_scheme=color_scheme,
                    )
                    frame_result['png'] = png_path
                except Exception as viz_err:
                    frame_result['png'] = None
                    logger.info(f"  Frame {model_idx} visualisation skipped: {viz_err}")
            else:
                frame_result['png'] = None

            if generate_reports:
                rpt_path = os.path.join(
                    output_dir,
                    f"{os.path.splitext(os.path.basename(structure_file))[0]}_frame{model_idx:04d}.txt"
                )
                try:
                    if hasattr(mapper, 'generate_interaction_report'):
                        mapper.generate_interaction_report(output_file=rpt_path)
                        frame_result['report'] = rpt_path
                except Exception:
                    pass

            per_frame.append(frame_result)
            n_analysed += 1
            logger.info(f"Frame {model_idx:4d}/{len(models)-1}  "
                  f"score {affinity['dG_estimated']:+.1f}  "
                  f"residues={len(mapper.interacting_residues)}")

        except Exception as frame_err:
            logger.info(f"Frame {model_idx} failed: {frame_err}")

    # Clean up temporary PDB
    try:
        os.unlink(tmp_path)
    except Exception:
        pass

    if n_analysed == 0:
        raise RuntimeError("No frames could be analysed successfully.")

    # Compute aggregate statistics
    mean_counts = {k: round(v / n_analysed, 2)
                   for k, v in interaction_sums.items()}
    total_frames = n_analysed
    occupancy = {res_id: round(cnt / total_frames, 3)
                 for res_id, cnt in residue_frame_counts.items()}

    # Write summary CSV
    csv_path = os.path.join(
        output_dir,
        f"{os.path.splitext(os.path.basename(structure_file))[0]}_trajectory_summary.csv"
    )
    fieldnames = ['frame_idx', 'model_id', 'dG_estimated'] + \
                 list(interaction_sums.keys())
    with open(csv_path, 'w', newline='', encoding='utf-8') as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames,
                                extrasaction='ignore')
        writer.writeheader()
        for fr in per_frame:
            row = {
                'frame_idx': fr['frame_idx'],
                'model_id': fr['model_id'],
                'dG_estimated': fr['dG_estimated'],
            }
            row.update(fr['interaction_counts'])
            writer.writerow(row)

    logger.info(f"\nTrajectory analysis complete: {n_analysed} frames analysed.")
    logger.info(f"Summary CSV written to: {csv_path}")

    return {
        'per_frame': per_frame,
        'mean_counts': mean_counts,
        'occupancy': occupancy,
        'summary_csv': csv_path,
        'n_frames_analysed': n_analysed,
    }


TRAJECTORY_PANELS = ('a', 'b', 'c')
_TRAJ_PANEL_ALIASES = {
    'a': 'a', 'occupancy': 'a', 'residues': 'a',
    'b': 'b', 'contacts': 'b', 'counts': 'b', 'hbonds': 'b',
    'c': 'c', 'score': 'c', 'energy': 'c',
}


def _resolve_traj_panel(panel):
    key = str(panel or '').strip().lower()
    if key in _TRAJ_PANEL_ALIASES:
        return _TRAJ_PANEL_ALIASES[key]
    raise ValueError(
        f"Unknown trajectory panel {panel!r}. "
        "Use one of: 'a' ('occupancy'), 'b' ('contacts'), 'c' ('score')."
    )


def _resolve_traj_panels(panels):
    if panels is None:
        return list(TRAJECTORY_PANELS)
    if isinstance(panels, str):
        panels = [panels]
    out = []
    for p in panels:
        k = _resolve_traj_panel(p)
        if k not in out:
            out.append(k)
    return out


def _resolve_trajectory_inputs(summary_csv, occupancy_csv=None, snapshots=None):
    """Accept either explicit CSV paths or a PandaMap trajectory output directory."""
    import json as _json
    if os.path.isdir(summary_csv):
        base_dir = summary_csv
        summary_csv = os.path.join(base_dir, 'trajectory_summary.csv')
        if occupancy_csv is None:
            cand_occ = os.path.join(base_dir, 'residue_occupancy.csv')
            occupancy_csv = cand_occ if os.path.isfile(cand_occ) else None
        if snapshots is None:
            cand_man = os.path.join(base_dir, 'manifest.json')
            if os.path.isfile(cand_man):
                try:
                    with open(cand_man, encoding='utf-8') as fh:
                        snapshots = _json.load(fh).get('snapshots', [])
                except Exception:
                    snapshots = []
    elif occupancy_csv is None:
        sib = os.path.join(os.path.dirname(os.path.abspath(summary_csv)), 'residue_occupancy.csv')
        if os.path.isfile(sib):
            occupancy_csv = sib
    return summary_csv, occupancy_csv, list(snapshots or ())


def _load_trajectory_timeline_data(summary_csv, occupancy_csv=None, snapshots=None):
    import csv
    import numpy as np

    summary_csv, occupancy_csv, snapshots = _resolve_trajectory_inputs(
        summary_csv, occupancy_csv=occupancy_csv, snapshots=snapshots
    )
    times_ns, total_ints, hbonds, water_b, scores = [], [], [], [], []
    with open(summary_csv, encoding='utf-8') as fh:
        for row in csv.DictReader(fh):
            times_ns.append(float(row['time_ns']))
            total_ints.append(int(row['n_interactions']))
            hbonds.append(int(row.get('hydrogen_bonds', 0)))
            water_b.append(int(row.get('water_bridges', 0)))
            scores.append(float(row['score']))

    if not times_ns:
        return None

    occ_rows = []
    if occupancy_csv and os.path.isfile(occupancy_csv):
        with open(occupancy_csv, encoding='utf-8') as fh:
            for row in csv.DictReader(fh):
                occ_rows.append((row['label'], float(row['occupancy_pct']), row.get('dominant_types', '')))
    occ_rows = occ_rows[:18]

    t = np.array(times_ns, dtype=float)
    use_frame_axis = float(np.ptp(t)) < 1e-6
    x = np.arange(len(t), dtype=float) if use_frame_axis else t
    xlabel = 'Frame / Pose Index' if use_frame_axis else 'Simulation Time (ns)'
    snap_xs = [float(s['frame_idx']) if use_frame_axis else float(s['time_ns']) for s in snapshots]

    return {
        'times_ns': times_ns,
        'total_ints': total_ints,
        'hbonds': hbonds,
        'water_b': water_b,
        'scores': scores,
        'occ_rows': occ_rows,
        'x': x,
        'xlabel': xlabel,
        'snap_xs': snap_xs,
    }


def _draw_traj_panel_a(ax, data, show_letter=True):
    import numpy as np
    occ_rows = data['occ_rows']
    if occ_rows:
        labels = [r[0] for r in occ_rows]
        vals = [r[1] for r in occ_rows]
        ys = np.arange(len(labels))
        colors = ['#00A087' if v >= 70 else ('#3C5488' if v >= 35 else '#8491B4') for v in vals]
        ax.barh(ys, vals, height=0.68, color=colors, edgecolor='none')
        for y, v in zip(ys, vals):
            ax.text(min(v + 1.5, 102), y, f"{v:.1f}%", va='center', fontsize=8, color='#333333')
        ax.set_yticks(ys)
        ax.set_yticklabels(labels, fontsize=8.5)
        ax.invert_yaxis()
        ax.set_xlim(0, 114)
        ax.set_xlabel('Contact Occupancy (%)', fontsize=9.5)
    else:
        ax.text(0.5, 0.5, 'No contacts detected', ha='center', va='center', transform=ax.transAxes)
    heading = 'a  Top Residue Occupancy (All Frames)' if show_letter else 'Top Residue Occupancy (All Frames)'
    ax.set_title(heading, loc='left', fontsize=10.5, fontweight='bold')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.grid(axis='x', color='#EAEAEA', lw=0.6)
    ax.set_axisbelow(True)
    return heading


def _draw_traj_panel_b(ax, data, show_letter=True, show_xlabel=False):
    x = data['x']
    ax.plot(x, data['total_ints'], color='#3C5488', lw=1.2, alpha=0.85, label='Total contacts')
    ax.plot(x, data['hbonds'], color='#00A087', lw=1.4, label='Hydrogen bonds')
    if any(data['water_b']):
        ax.plot(x, data['water_b'], color='#4DBBD5', lw=1.2, ls='--', label='Water bridges')
    for sx in data['snap_xs']:
        ax.axvline(sx, color='#E64B35', lw=0.7, ls=':', alpha=0.55)
    ax.set_ylabel('Contacts (n)', fontsize=9.5)
    if show_xlabel:
        ax.set_xlabel(data['xlabel'], fontsize=9.5)
    heading = 'b  Contacts Along Trajectory' if show_letter else 'Contacts Along Trajectory'
    ax.set_title(heading, loc='left', fontsize=10.5, fontweight='bold')
    ax.legend(frameon=False, fontsize=8.5, loc='upper right')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.grid(color='#EFEFEF', lw=0.6)
    return heading


def _draw_traj_panel_c(ax, data, show_letter=True):
    import numpy as np
    x = data['x']
    sc = np.array(data['scores'], dtype=float)
    ax.plot(x, sc, color='#B09C85', lw=0.9, alpha=0.75, label='Per-frame score')
    if len(sc) >= 15:
        win = max(5, len(sc) // 25)
        kernel = np.ones(win) / win
        smooth = np.convolve(sc, kernel, mode='valid')
        offset = win // 2
        ax.plot(x[offset:offset + len(smooth)], smooth, color='#E64B35', lw=1.8,
                label=f'Rolling mean ({win} frames)')
    for sx in data['snap_xs']:
        ax.axvline(sx, color='#E64B35', lw=0.7, ls=':', alpha=0.55)
    ax.set_xlabel(data['xlabel'], fontsize=9.5)
    ax.set_ylabel('Interaction Score\n(kcal/mol scale)', fontsize=9.5)
    heading = 'c  Empirical Interaction Score' if show_letter else 'Empirical Interaction Score'
    ax.set_title(heading, loc='left', fontsize=10.5, fontweight='bold')
    ax.legend(frameon=False, fontsize=8.5, loc='upper right')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.grid(color='#EFEFEF', lw=0.6)
    return heading


def draw_trajectory_panel(
    summary_csv,
    occupancy_csv=None,
    panel='a',
    snapshots=None,
    output_file=None,
    title=None,
    dpi=200,
    figsize=None,
    ax=None,
    return_fig=False,
):
    """
    Draw a single standalone panel from the MD / AMBER Trajectory Timeline:
      * ``'a'`` / ``'occupancy'``: Top residue contact occupancy (%)
      * ``'b'`` / ``'contacts'``: Total contacts, H-bonds & water bridges vs. time
      * ``'c'`` / ``'score'``: Empirical interaction score & rolling mean vs. time

    ``summary_csv`` may be either ``trajectory_summary.csv`` OR a PandaMap
    trajectory output directory containing ``trajectory_summary.csv`` and
    ``residue_occupancy.csv``.

    Pass ``ax=`` to draw into your own Matplotlib axes, ``output_file=`` to
    save directly (``.png``, ``.svg``, ``.pdf``), or omit ``output_file`` (or
    set ``return_fig=True``) to return a live Matplotlib ``Figure`` for inline
    Jupyter Notebook display.
    """
    import matplotlib
    from .utils.mpl_backend import use_agg_unless_notebook
    use_agg_unless_notebook()
    import matplotlib.pyplot as plt
    from .figure_parts import apply_nature_typography

    apply_nature_typography()
    pkey = _resolve_traj_panel(panel)
    data = _load_trajectory_timeline_data(summary_csv, occupancy_csv=occupancy_csv, snapshots=snapshots)
    if data is None:
        return None

    default_sizes = {'a': (6.2, 6.2), 'b': (7.2, 3.8), 'c': (7.2, 3.8)}

    if ax is not None:
        if pkey == 'a':
            _draw_traj_panel_a(ax, data, show_letter=False)
        elif pkey == 'b':
            _draw_traj_panel_b(ax, data, show_letter=False, show_xlabel=True)
        else:
            _draw_traj_panel_c(ax, data, show_letter=False)
        if title:
            ax.set_title(title, loc='left', fontsize=10.5, fontweight='bold')
        return ax.figure if return_fig else ax

    fig, ax_p = plt.subplots(figsize=figsize or default_sizes[pkey], facecolor='white')
    if pkey == 'a':
        _draw_traj_panel_a(ax_p, data, show_letter=False)
    elif pkey == 'b':
        _draw_traj_panel_b(ax_p, data, show_letter=False, show_xlabel=True)
    else:
        _draw_traj_panel_c(ax_p, data, show_letter=False)
    if title:
        ax_p.set_title(title, loc='left', fontsize=10.5, fontweight='bold')
    fig.tight_layout()

    if output_file is not None:
        out_dir = os.path.dirname(os.path.abspath(output_file))
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        fig.savefig(output_file, dpi=dpi, facecolor='white')
        if return_fig:
            return fig
        plt.close(fig)
        logger.info("Trajectory timeline panel '%s' saved to: %s", pkey, output_file)
        return output_file

    return fig


def draw_trajectory_timeline(
    summary_csv,
    occupancy_csv=None,
    snapshots=None,
    output_file='trajectory_timeline.png',
    title=None,
    dpi=200,
    save_panels=False,
    panels=None,
    return_fig=False,
):
    """
    Render the publication-style three-panel MD trajectory overview figure:
      a) Top residue contact occupancy (%) across all frames
      b) Total interactions & hydrogen bonds vs simulation time (ns)
         (vertical markers indicate rendered snapshot timestamps)
      c) Empirical interaction score vs simulation time (ns)

    ``summary_csv`` may be either ``trajectory_summary.csv`` OR a PandaMap
    trajectory output folder.  Set ``save_panels=True`` (or pass
    ``panels=('a', 'b')``) to also save each sub-panel individually as
    ``<stem>_panel_a<ext>``, ``<stem>_panel_b<ext>``, ``<stem>_panel_c<ext>``.
    Set ``return_fig=True`` (or ``output_file=None``) to return a live
    Matplotlib ``Figure`` for inline Jupyter Notebook display.
    """
    import matplotlib
    from .utils.mpl_backend import use_agg_unless_notebook
    use_agg_unless_notebook()
    import matplotlib.pyplot as plt
    from .figure_parts import apply_nature_typography

    apply_nature_typography()
    data = _load_trajectory_timeline_data(summary_csv, occupancy_csv=occupancy_csv, snapshots=snapshots)
    if data is None:
        return None

    fig = plt.figure(figsize=(11.5, 7.6), facecolor='white')
    gs = fig.add_gridspec(2, 2, width_ratios=[1.05, 1.35], height_ratios=[1.0, 1.0],
                          wspace=0.30, hspace=0.32, left=0.11, right=0.97, top=0.90, bottom=0.09)

    ax_occ = fig.add_subplot(gs[:, 0])
    ax_cnt = fig.add_subplot(gs[0, 1])
    ax_scr = fig.add_subplot(gs[1, 1], sharex=ax_cnt)

    _draw_traj_panel_a(ax_occ, data, show_letter=True)
    _draw_traj_panel_b(ax_cnt, data, show_letter=True, show_xlabel=False)
    _draw_traj_panel_c(ax_scr, data, show_letter=True)

    suptitle = title or f"PandaMap Trajectory Analysis ({len(data['times_ns']):,} frames)"
    if data['snap_xs']:
        suptitle += f" · {len(data['snap_xs'])} rendered snapshots (dotted red)"
    fig.suptitle(suptitle, fontsize=12.5, fontweight='bold', y=0.97)

    if output_file is not None:
        out_dir = os.path.dirname(os.path.abspath(output_file))
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        fig.savefig(output_file, dpi=dpi, facecolor='white')
        if not return_fig:
            plt.close(fig)
        logger.info("Trajectory timeline saved to: %s", output_file)

    if (save_panels or panels is not None) and output_file is not None:
        stem, ext = os.path.splitext(output_file)
        ext = ext or '.png'
        for pkey in _resolve_traj_panels(panels):
            draw_trajectory_panel(
                summary_csv,
                occupancy_csv=occupancy_csv,
                panel=pkey,
                snapshots=snapshots,
                output_file=f"{stem}_panel_{pkey}{ext}",
                dpi=dpi,
            )

    if return_fig or output_file is None:
        return fig
    return output_file


# Backwards-compatible internal alias
_draw_trajectory_timeline = draw_trajectory_timeline


def analyze_md_trajectory(
    topology_file,
    traj_file=None,
    output_dir='pandamap_traj',
    ligand_resname=None,
    ligand_chain=None,
    ligand_resnum=None,
    every=None,
    stride=None,
    start=None,
    end=None,
    dt_ps=0.0,
    diagrams=('modern',),
    report=False,
    plots=False,
    csv_export=False,
    json_export=False,
    use_3d=False,
    offline_3d=False,
    dpi=150,
    color_scheme=None,
    show_nearby=False,
    show_3d_cues=True,
    strict_halogens=False,
    strict_hbond_geometry=False,
    water_angle_check=True,
    write_fingerprints=True,
    write_timeline=True,
    write_occupancy_map=True,
    write_chord=True,
    write_microstates=True,
    min_occupancy=10.0,
    max_occupancy_residues=24,
    movie=False,
    chord_movie=False,
    movie_fps=8,
    movie_frames=80,
    threads=0,
    water_shell_a=10.0,
    ligand_file=None,
    save_panels=False,
):
    """
    Fast Rust-accelerated MD trajectory (OpenMM ``.dcd``/``.h5``, GROMACS
    ``.xtc``, AMBER NetCDF ``.nc`` / ``.mdcrd`` / ``.rst7``) or multi-pose
    ensemble (multi-MODEL PDB / multi-pose PDBQT, or separate ``topology_file``
    + multi-pose ``ligand_file``) analysis.

    Stage 1 (Rust engine):
        Uses 3D spatial hashing + multi-core frame parallelism to fingerprint
        every frame in the trajectory and write:
          - ``trajectory_summary.csv``
          - ``residue_occupancy.csv``
          - ``contact_occupancy.csv`` (per-residue, per-interaction occupancy & atom anchors)
          - ``ligand_reference.pdb``
          - ``trajectory_fingerprints.csv`` (ML-ready feature matrix)
          - ``snapshots/<label>/<label>.pdb`` at the requested interval
            (e.g. ``every="10ns"`` or ``every="1ns"``)

    Stage 2 (PandaMap Python renderers):
        Runs full PandaMap visualization/reporting on each selected snapshot
        inside ``<output_dir>/snapshots/<label>/``, draws
        ``<output_dir>/trajectory_timeline.png``, and draws the Maestro SID-style
        ``<output_dir>/trajectory_occupancy_map.png``.
    """
    from .core import HybridProtLigMapper
    from .chord_diagram import create_chord_movie, draw_occupancy_chord
    from .create_3d_view import create_pandamap_3d_viz
    from .movie import create_trajectory_movie
    from .occupancy_map import draw_occupancy_map
    from .rust_engine import run_rust_trajectory

    os.makedirs(output_dir, exist_ok=True)
    diagrams = tuple(diagrams or ())
    wants_snapshot_outputs = bool(
        diagrams or report or plots or csv_export or json_export or use_3d or offline_3d
    )
    need_fingerprints = bool(write_fingerprints or movie or chord_movie)

    _tmp_cleanup = []
    effective_topology = topology_file
    effective_traj = traj_file

    # Support separate receptor + multi-pose ligand docking ensemble
    if ligand_file is not None and traj_file is None:
        from .structure_io import merge_protein_ligand_ensemble
        ens_pdb = os.path.join(output_dir, '_docking_ensemble.pdb')
        _, ens_info = merge_protein_ligand_ensemble(
            topology_file, ligand_file, ens_pdb, ligand_resname=ligand_resname
        )
        effective_topology = ens_pdb
        ligand_resname = ens_info['resname']
        ligand_chain = ens_info['chain']
        ligand_resnum = ens_info['resnum']
        _tmp_cleanup.append(ens_pdb)

    # Support OpenMM / MDTraj HDF5Reporter (.h5 / .hdf5) transparently via DCD bridge
    if effective_traj and os.path.splitext(effective_traj)[1].lower() in ('.h5', '.hdf5'):
        from .openmm_bridge import _convert_h5_to_dcd
        dcd_tmp = os.path.join(output_dir, '_openmm_h5.dcd')
        effective_traj, inferred_dt = _convert_h5_to_dcd(effective_traj, dcd_tmp, dt_ps=dt_ps)
        if inferred_dt > 0.0 and not dt_ps:
            dt_ps = inferred_dt
        _tmp_cleanup.append(dcd_tmp)

    try:
        manifest = run_rust_trajectory(
            topology_file=effective_topology,
            traj_file=effective_traj,
            output_dir=output_dir,
            ligand_resname=ligand_resname,
            ligand_chain=ligand_chain,
            ligand_resnum=ligand_resnum,
            every=every,
            stride=stride,
            start=start,
            end=end,
            dt_ps=dt_ps,
            water_shell_a=water_shell_a,
            threads=threads,
            strict_halogens=strict_halogens,
            strict_hbond_geometry=strict_hbond_geometry,
            water_angle_check=water_angle_check,
            write_fingerprints=need_fingerprints,
            export_snapshots=wants_snapshot_outputs,
        )
    finally:
        for tmp_p in _tmp_cleanup:
            try:
                os.unlink(tmp_p)
            except OSError:
                pass

    lig_name = manifest['ligand']['name']
    lig_chain = manifest['ligand']['chain'] or None
    lig_resnum = manifest['ligand']['resnum']
    rendered_snapshots = []

    if wants_snapshot_outputs and manifest.get('snapshots'):
        total_snaps = len(manifest['snapshots'])
        for idx, snap in enumerate(manifest['snapshots'], 1):
            label = snap['label']
            pdb_path = snap['pdb_path']
            snap_dir = os.path.dirname(pdb_path)
            base = os.path.join(snap_dir, f"{label}_interactions")
            time_ns = float(snap['time_ns'])
            frame_idx = int(snap['frame_idx'])
            snap_title = (
                f"{os.path.splitext(os.path.basename(topology_file))[0]} · {lig_name} · "
                f"t = {time_ns:.2f} ns (frame {frame_idx})"
                if traj_file or dt_ps > 0
                else f"{os.path.splitext(os.path.basename(topology_file))[0]} · {lig_name} · frame {frame_idx}"
            )
            logger.info("[%d/%d] Rendering snapshot %s (t=%.2f ns)...", idx, total_snaps, label, time_ns)
            snap_out = dict(snap)
            snap_out['outputs'] = {}
            try:
                mapper = HybridProtLigMapper(
                    pdb_path,
                    ligand_resname=lig_name,
                    ligand_chain=lig_chain,
                    ligand_resnum=lig_resnum,
                    strict_halogens=strict_halogens,
                    strict_hbond_geometry=strict_hbond_geometry,
                    water_angle_check=water_angle_check,
                )
                mapper.run_analysis(
                    output_file=base + ".png",
                    use_dssp=False,
                    generate_report=report,
                    report_file=base + "_report.txt",
                    dpi=dpi,
                    title=snap_title,
                    show_3d_cues=show_3d_cues,
                    diagrams=diagrams,
                    show_nearby_residues=show_nearby,
                    color_scheme=color_scheme,
                )
                snap_out['outputs']['diagrams'] = dict(mapper.diagram_files)
                if report:
                    snap_out['outputs']['report'] = base + "_report.txt"
                if csv_export:
                    snap_out['outputs']['csv'] = mapper.export_interactions_csv(base + ".csv")
                if json_export:
                    snap_out['outputs']['json'] = mapper.export_interactions_json(
                        base + ".json", include_score=True
                    )
                if plots:
                    p = mapper.generate_interaction_plots(
                        base + "_report.png", dpi=dpi, save_panels=save_panels
                    )
                    if p:
                        snap_out['outputs']['plots'] = p
                if use_3d or offline_3d:
                    html_out = os.path.join(snap_dir, f"{label}_3d_visualization.html")
                    snap_out['outputs']['html_3d'] = create_pandamap_3d_viz(
                        mapper=mapper,
                        output_file=html_out,
                        self_contained=offline_3d,
                    )
                snap_out['status'] = 'ok'
            except Exception as exc:
                snap_out['status'] = 'failed'
                snap_out['error'] = str(exc)
                logger.warning("  Snapshot %s failed: %s", label, exc)
            rendered_snapshots.append(snap_out)

    timeline_png = None
    timeline_panels = {}
    if write_timeline:
        try:
            tl_path = os.path.join(output_dir, 'trajectory_timeline.png')
            timeline_png = draw_trajectory_timeline(
                manifest['summary_csv'],
                manifest['occupancy_csv'],
                manifest.get('snapshots', []),
                tl_path,
                title=f"PandaMap MD Analysis: {os.path.basename(topology_file)} · {lig_name}",
                dpi=max(150, min(dpi, 300)),
                save_panels=save_panels,
            )
            if save_panels and timeline_png:
                tl_stem, tl_ext = os.path.splitext(tl_path)
                for pkey in TRAJECTORY_PANELS:
                    cand = f"{tl_stem}_panel_{pkey}{tl_ext}"
                    if os.path.isfile(cand):
                        timeline_panels[pkey] = cand
        except Exception as exc:
            logger.warning("Could not draw trajectory timeline: %s", exc)

    occupancy_map_png = None
    contact_occ_csv = manifest.get('contact_occupancy_csv')
    ligand_ref_pdb = manifest.get('ligand_reference_pdb')
    if (
        write_occupancy_map
        and contact_occ_csv
        and ligand_ref_pdb
        and os.path.isfile(contact_occ_csv)
        and os.path.isfile(ligand_ref_pdb)
    ):
        try:
            t0 = float(manifest.get('time_start_ns', 0.0))
            t1 = float(manifest.get('time_end_ns', 0.0))
            span = max(0.0, t1 - t0)
            occupancy_map_png = draw_occupancy_map(
                contact_occupancy_csv=contact_occ_csv,
                ligand_pdb=ligand_ref_pdb,
                output_file=os.path.join(output_dir, 'trajectory_occupancy_map.png'),
                min_occupancy=min_occupancy,
                max_residues=max_occupancy_residues,
                ligand_name=lig_name,
                n_frames=manifest['n_frames'],
                time_span_ns=span if span > 1e-6 else None,
                color_scheme=color_scheme,
                dpi=max(150, min(dpi, 300)),
            )
        except Exception as exc:
            logger.warning("Could not draw trajectory occupancy map: %s", exc)

    fp_csv = manifest.get('fingerprints_csv')
    chord_png = None
    chord_html = None
    if (
        write_chord
        and contact_occ_csv
        and ligand_ref_pdb
        and os.path.isfile(contact_occ_csv)
        and os.path.isfile(ligand_ref_pdb)
    ):
        try:
            span = float(manifest.get('time_end_ns', 0.0)) - float(manifest.get('time_start_ns', 0.0))
            chord_png = draw_occupancy_chord(
                contact_occ_csv,
                ligand_ref_pdb,
                output_file=os.path.join(output_dir, 'trajectory_chord.png'),
                min_occupancy=min_occupancy,
                max_residues=max_occupancy_residues,
                ligand_name=lig_name,
                n_frames=manifest['n_frames'],
                time_span_ns=span if span > 1e-6 else None,
                color_scheme=color_scheme,
                dpi=max(150, min(dpi, 300)),
                fingerprints_csv=fp_csv if (fp_csv and os.path.isfile(fp_csv)) else None,
                summary_csv=manifest.get('summary_csv'),
            )
            html_candidate = os.path.splitext(chord_png)[0] + '.html'
            if os.path.isfile(html_candidate):
                chord_html = html_candidate
        except Exception as exc:
            logger.warning("Could not draw trajectory chord diagram: %s", exc)

    movie_file = None
    if (
        movie
        and fp_csv
        and contact_occ_csv
        and ligand_ref_pdb
        and os.path.isfile(fp_csv)
        and os.path.isfile(contact_occ_csv)
        and os.path.isfile(ligand_ref_pdb)
    ):
        movie_out = (
            movie if isinstance(movie, str)
            else os.path.join(output_dir, 'trajectory_movie.gif')
        )
        movie_file = create_trajectory_movie(
            fingerprints_csv=fp_csv,
            contact_occupancy_csv=contact_occ_csv,
            ligand_pdb=ligand_ref_pdb,
            summary_csv=manifest['summary_csv'],
            output_file=movie_out,
            fps=movie_fps,
            max_frames=movie_frames,
            min_occupancy=min_occupancy,
            max_residues=min(max_occupancy_residues, 20),
            ligand_name=lig_name,
            color_scheme=color_scheme,
        )

    chord_movie_file = None
    if (
        chord_movie
        and fp_csv
        and contact_occ_csv
        and ligand_ref_pdb
        and os.path.isfile(fp_csv)
        and os.path.isfile(contact_occ_csv)
        and os.path.isfile(ligand_ref_pdb)
    ):
        chord_movie_out = (
            chord_movie if isinstance(chord_movie, str)
            else os.path.join(output_dir, 'trajectory_chord_movie.gif')
        )
        chord_movie_file = create_chord_movie(
            fingerprints_csv=fp_csv,
            contact_occupancy_csv=contact_occ_csv,
            ligand_pdb=ligand_ref_pdb,
            summary_csv=manifest['summary_csv'],
            output_file=chord_movie_out,
            fps=movie_fps,
            max_frames=movie_frames,
            min_occupancy=min_occupancy,
            max_residues=max_occupancy_residues,
            ligand_name=lig_name,
            color_scheme=color_scheme,
        )

    microstates_png = None
    if write_microstates and fp_csv and os.path.isfile(fp_csv) and manifest['n_frames'] >= 6:
        try:
            from .colorschemes import load_color_scheme
            from .md_microstates import draw_md_microstates
            microstates_png = draw_md_microstates(
                fp_csv,
                output_file=os.path.join(output_dir, 'trajectory_microstates.png'),
                dpi=max(150, min(dpi, 300)),
                theme=load_color_scheme(color_scheme),
            )
        except Exception as exc:
            logger.warning("Could not draw MD binding-mode microstates: %s", exc)

    return {
        'engine': manifest['engine'],
        'n_frames': manifest['n_frames'],
        'elapsed_sec': manifest['elapsed_sec'],
        'frames_per_sec': manifest['frames_per_sec'],
        'ligand': manifest['ligand'],
        'summary_csv': manifest['summary_csv'],
        'occupancy_csv': manifest['occupancy_csv'],
        'contact_occupancy_csv': contact_occ_csv,
        'ligand_reference_pdb': ligand_ref_pdb,
        'fingerprints_csv': fp_csv,
        'manifest_json': manifest['manifest_json'],
        'timeline_png': timeline_png,
        'timeline_panels': timeline_panels,
        'occupancy_map_png': occupancy_map_png,
        'chord_png': chord_png,
        'chord_html': chord_html,
        'microstates_png': microstates_png,
        'movie_file': movie_file,
        'chord_movie_file': chord_movie_file,
        'snapshots': rendered_snapshots,
        'output_dir': output_dir,
    }
