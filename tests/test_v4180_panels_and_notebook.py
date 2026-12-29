"""Tests for PandaMap v4.18.0 (Issue #30):
  1. Standalone panel export & individual panel functions for:
       - Publication Plate (`draw_publication_plate(..., save_panels=True)`, `draw_publication_panel`)
       - MD / AMBER Trajectory Timeline (`draw_trajectory_timeline(..., save_panels=True)`, `draw_trajectory_panel`)
       - Graphical Interaction Report (`draw_report_figure(..., save_panels=True)`, `draw_report_panel`)
  2. Jupyter Notebook rich inline display (`PandaMapDisplay`, `show_diagram`,
     `show_publication_panel`, `show_trajectory_panel`, `show_report_panel`)
     and Matplotlib inline backend preservation (`use_agg_unless_notebook`).
  3. CLI `--split-panels` flag with `--pub-figure` and `--plots`.
"""
import csv
import os
import sys

import matplotlib
import matplotlib.pyplot as plt
import pytest

import pandamap as pm
from pandamap import (
    HybridProtLigMapper,
    PUBLICATION_PANELS,
    PandaMapDisplay,
    REPORT_PANELS,
    TRAJECTORY_PANELS,
    draw_publication_panel,
    draw_publication_plate,
    draw_report_figure,
    draw_report_panel,
    draw_trajectory_panel,
    draw_trajectory_timeline,
    show_diagram,
    show_publication_panel,
    show_publication_plate,
    show_report_panel,
    show_trajectory_panel,
    show_trajectory_timeline,
)
from pandamap.cli import main as cli_main
from pandamap.utils.mpl_backend import use_agg_unless_notebook

PDB_1M17 = os.path.join(os.path.dirname(__file__), "..", "example", "1m17.pdb")


@pytest.fixture(scope="module")
def mapper_1m17():
    m = HybridProtLigMapper(PDB_1M17, ligand_resname="AQ4")
    m.detect_interactions()
    m.calculate_realistic_solvent_accessibility()
    return m


@pytest.fixture
def sample_traj_dir(tmp_path):
    """Create a realistic PandaMap trajectory output directory with CSVs."""
    tdir = tmp_path / "amber_traj"
    tdir.mkdir()
    summary = tdir / "trajectory_summary.csv"
    with open(summary, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["frame_idx", "time_ns", "n_interactions", "hydrogen_bonds", "water_bridges", "score"])
        for i in range(25):
            w.writerow([i, round(i * 0.4, 2), 14 + (i % 4), 2 + (i % 2), 1 if i % 3 == 0 else 0, round(-6.5 + 0.1 * (i % 5), 2)])

    occ = tdir / "residue_occupancy.csv"
    with open(occ, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["label", "occupancy_pct", "dominant_types"])
        w.writerow(["MET 769", 96.0, "hydrogen_bonds"])
        w.writerow(["LEU 820", 88.0, "alkyl_pi"])
        w.writerow(["ALA 719", 72.0, "hydrophobic"])
        w.writerow(["THR 766", 44.0, "water_bridges"])
        w.writerow(["VAL 702", 28.0, "hydrophobic"])
    return tdir


def test_publication_plate_split_panels_and_aliases(mapper_1m17, tmp_path):
    out = tmp_path / "plate.png"
    res = draw_publication_plate(mapper_1m17, str(out), dpi=80, save_panels=True)
    assert out.is_file() and out.stat().st_size > 10_000
    assert set(res["panel_paths"].keys()) == set(PUBLICATION_PANELS)
    for pkey, ppath in res["panel_paths"].items():
        assert os.path.isfile(ppath) and os.path.getsize(ppath) > 4_000

    # Individual panel by friendly alias + live Figure return (output_file=None)
    fig = draw_publication_panel(mapper_1m17, panel="distances", output_file=None)
    assert isinstance(fig, matplotlib.figure.Figure)
    plt.close(fig)

    # Embedding into a user-supplied Matplotlib Axes
    custom_fig, axes = plt.subplots(1, 2, figsize=(9, 4))
    ax_ret = draw_publication_panel(mapper_1m17, panel="matrix", ax=axes[0])
    assert ax_ret is axes[0]
    fig_ret = draw_publication_panel(mapper_1m17, panel="diagnostics", ax=axes[1], return_fig=True)
    assert fig_ret is custom_fig
    plt.close(custom_fig)

    with pytest.raises(ValueError):
        draw_publication_panel(mapper_1m17, panel="nonexistent")


def test_trajectory_timeline_split_panels_and_dir_shortcut(sample_traj_dir, tmp_path):
    out = tmp_path / "timeline.png"
    # Directory path shortcut (auto-discovers trajectory_summary.csv & residue_occupancy.csv)
    ret = draw_trajectory_timeline(str(sample_traj_dir), output_file=str(out), dpi=80, save_panels=True)
    assert ret == str(out)
    assert out.is_file() and out.stat().st_size > 8_000
    for pkey in TRAJECTORY_PANELS:
        pp = tmp_path / f"timeline_panel_{pkey}.png"
        assert pp.is_file() and pp.stat().st_size > 4_000

    # Individual panels by friendly alias + return_fig + ax embedding
    fig_b = draw_trajectory_panel(str(sample_traj_dir), panel="contacts", output_file=None)
    assert isinstance(fig_b, matplotlib.figure.Figure)
    plt.close(fig_b)

    fig_c, ax_c = plt.subplots(figsize=(6, 3))
    draw_trajectory_panel(str(sample_traj_dir), panel="score", ax=ax_c)
    assert len(ax_c.lines) >= 1
    plt.close(fig_c)

    with pytest.raises(ValueError):
        draw_trajectory_panel(str(sample_traj_dir), panel="bad")


def test_report_figure_split_panels(mapper_1m17, tmp_path):
    out = tmp_path / "report.png"
    ret = draw_report_figure(mapper_1m17, str(out), dpi=80, save_panels=True)
    assert ret == str(out)
    assert out.is_file()
    for pkey in REPORT_PANELS:
        pp = tmp_path / f"report_panel_{pkey}.png"
        assert pp.is_file() and pp.stat().st_size > 3_000

    fig = draw_report_panel(mapper_1m17, panel="counts", output_file=None)
    assert isinstance(fig, matplotlib.figure.Figure)
    plt.close(fig)


def test_jupyter_notebook_display_helpers(mapper_1m17, sample_traj_dir, tmp_path):
    # 1. One-line show_diagram from a PDB path (no manual HybridProtLigMapper needed)
    disp_png = show_diagram(PDB_1M17, ligand="AQ4", style="pharmacophore", dpi=72)
    assert isinstance(disp_png, PandaMapDisplay)
    png_bytes = disp_png._repr_png_()
    assert png_bytes is not None and png_bytes.startswith(b"\x89PNG")
    assert disp_png._repr_svg_() is None

    saved = tmp_path / "saved_from_nb.png"
    disp_png.save(str(saved))
    assert saved.is_file() and saved.stat().st_size == len(png_bytes)

    # 2. Vector SVG inline display on a v4.17.5 style using existing mapper
    disp_svg = show_diagram(mapper_1m17, style="coop", format="svg", dpi=72)
    svg_txt = disp_svg._repr_svg_()
    assert svg_txt is not None and "<svg" in svg_txt
    assert disp_svg._repr_png_() is None

    # 3. Publication plate & individual panel in notebook
    disp_plate = show_publication_plate(mapper_1m17, dpi=72)
    assert disp_plate._repr_png_().startswith(b"\x89PNG")
    assert disp_plate.caption and "AQ4" in disp_plate.caption

    disp_panel = show_publication_panel(mapper_1m17, panel="b", dpi=72)
    assert disp_panel._repr_png_().startswith(b"\x89PNG")

    # 4. Trajectory timeline & individual panel in notebook
    disp_tl = show_trajectory_timeline(str(sample_traj_dir), dpi=72)
    assert disp_tl._repr_png_().startswith(b"\x89PNG")

    disp_tp = show_trajectory_panel(str(sample_traj_dir), panel="occupancy", dpi=72)
    assert disp_tp._repr_png_().startswith(b"\x89PNG")

    # 5. Report panel in notebook
    disp_rp = show_report_panel(mapper_1m17, panel="distances", dpi=72)
    assert disp_rp._repr_png_().startswith(b"\x89PNG")


def test_use_agg_unless_notebook_preserves_inline_backend(monkeypatch):
    called = []
    monkeypatch.setattr(matplotlib, "get_backend", lambda: "module://matplotlib_inline.backend_inline")
    monkeypatch.setattr(matplotlib, "use", lambda b: called.append(b))
    res = use_agg_unless_notebook()
    assert "inline" in res
    assert called == []


def test_cli_split_panels_flag(tmp_path, monkeypatch):
    out_img = tmp_path / "aq4.png"
    pub_img = tmp_path / "aq4_pub.png"
    rep_img = tmp_path / "aq4_rep.png"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "pandamap",
            PDB_1M17,
            "--ligand", "AQ4",
            "--diagrams", "none",
            "--pub-figure", str(pub_img),
            "--plots", str(rep_img),
            "--split-panels",
            "--output", str(out_img),
            "--dpi", "72",
            "--quiet",
        ],
    )
    rc = cli_main()
    assert rc == 0
    assert pub_img.is_file()
    for p in ("a", "b", "c", "d"):
        assert (tmp_path / f"aq4_pub_panel_{p}.png").is_file()
    assert rep_img.is_file()
    for p in ("a", "b", "c", "d", "e"):
        assert (tmp_path / f"aq4_rep_panel_{p}.png").is_file()
