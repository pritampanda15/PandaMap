"""
Tests for PandaMap v4.13.0 3D Pocket Cutaway Suite & Three.js PBR Cinema Viewer:
  - 3-Layer Exploded Pocket Stratigraphy (`--diagrams strata`, `draw_pocket_strata`, `render_strata_movie`)
  - Azimuthal Peel-Back Pocket Dome (`--diagrams peel`, `draw_pocket_peel`)
  - Translucent X-Ray Glass Lid & Serial CT Tomography (`--diagrams xray`, `draw_pocket_xray`)
  - Three.js PBR Cinema Viewer (`--cinema`, `--export cinema`, `build_cinema_scene`, `write_cinema_html`)
"""
import os
import sys
import warnings

import pytest
from PIL import Image

import pandamap
from pandamap import (
    HybridProtLigMapper,
    build_cinema_scene,
    draw_pocket_peel,
    draw_pocket_strata,
    draw_pocket_xray,
    render_peel_movie,
    render_strata_movie,
    render_xray_movie,
    write_cinema_html,
)
from pandamap.cli import main as cli_main
from pandamap.colorschemes import load_color_scheme


EXAMPLE_DIR = os.path.join(os.path.dirname(os.path.dirname(__file__)), "example")
PDB_1M17 = os.path.join(EXAMPLE_DIR, "1m17.pdb")
PDB_1ELS = os.path.join(EXAMPLE_DIR, "1els.pdb")


@pytest.fixture(scope="module")
def mapper_1m17():
    m = HybridProtLigMapper(PDB_1M17, ligand_resname="AQ4")
    m.run_analysis(diagrams=())
    return m


@pytest.fixture(scope="module")
def mapper_1els():
    m = HybridProtLigMapper(PDB_1ELS)
    m.run_analysis(diagrams=())
    return m


def _write_separate_multipose_pdbqt(src_pdb, receptor_pdb, poses_pdbqt):
    """Split 1M17 into an apo receptor PDB and a 3-pose Vina-style PDBQT."""
    lig_lines = []
    with open(src_pdb, "r", encoding="utf-8") as src, open(receptor_pdb, "w", encoding="utf-8") as rec:
        for ln in src:
            if ln.startswith("HETATM") and ln[17:20].strip() == "AQ4":
                lig_lines.append(ln)
            else:
                rec.write(ln)

    assert len(lig_lines) > 10
    shifts = [(0.0, 0.0, 0.0, -9.4), (0.6, -0.4, 0.3, -8.7), (-0.5, 0.5, -0.4, -8.1)]
    with open(poses_pdbqt, "w", encoding="utf-8") as out:
        for idx, (dx, dy, dz, score) in enumerate(shifts, start=1):
            out.write(f"MODEL {idx}\n")
            out.write(f"REMARK VINA RESULT:   {score:6.1f}      0.000      0.000\n")
            out.write("ROOT\n")
            for ln in lig_lines:
                x = float(ln[30:38]) + dx
                y = float(ln[38:46]) + dy
                z = float(ln[46:54]) + dz
                el = (ln[76:78].strip() or ln[12:16].strip()[0]).upper()
                ad_type = "OA" if el == "O" else ("NA" if el == "N" else "C")
                out.write(
                    f"HETATM{ln[6:30]}{x:8.3f}{y:8.3f}{z:8.3f}"
                    f"  1.00  0.00     0.000 {ad_type:<2s}\n"
                )
            out.write("ENDROOT\n")
            out.write("TORSDOF 4\n")
            out.write("ENDMDL\n")


def test_pocket_strata_light_dark_pdf_and_html(mapper_1m17, mapper_1els, tmp_path):
    png_light = str(tmp_path / "1m17_strata.png")
    html_light = str(tmp_path / "1m17_strata.html")
    png_dark = str(tmp_path / "1m17_strata_dark.png")
    pdf_vec = str(tmp_path / "1m17_strata.pdf")
    png_1els = str(tmp_path / "1els_strata.png")

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        draw_pocket_strata(mapper_1m17, output_file=png_light, dpi=90, interactive=True)
        draw_pocket_strata(
            mapper_1m17, output_file=png_dark, dpi=90,
            theme=load_color_scheme("dark"), interactive=False,
        )
        draw_pocket_strata(mapper_1m17, output_file=pdf_vec, dpi=90, interactive=False)
        draw_pocket_strata(mapper_1els, output_file=png_1els, dpi=90, interactive=False)

    glyph_warns = [str(w.message) for w in caught if "missing from font" in str(w.message)]
    assert not glyph_warns, f"Unexpected missing-glyph warnings: {glyph_warns}"

    for p in (png_light, png_dark, pdf_vec, png_1els):
        assert os.path.isfile(p) and os.path.getsize(p) > 4000
    assert os.path.isfile(html_light)
    html_text = open(html_light, encoding="utf-8").read()
    assert "explode" in html_text.lower()
    assert "data:image/png;base64," in html_text


def test_render_strata_peel_and_xray_movies(mapper_1m17, tmp_path):
    strata_gif = str(tmp_path / "1m17_explode.gif")
    peel_gif = str(tmp_path / "1m17_peel.gif")
    xray_gif = str(tmp_path / "1m17_xray.gif")

    assert render_strata_movie(
        mapper_1m17, output_file=strata_gif, dpi=72,
        n_explode_frames=4, hold_frames=2, fps=8,
    ) == strata_gif
    assert render_peel_movie(
        mapper_1m17, output_file=peel_gif, dpi=72,
        n_peel_frames=4, hold_frames=2, fps=8,
    ) == peel_gif
    assert render_xray_movie(
        mapper_1m17, output_file=xray_gif, dpi=72,
        n_scan_planes=5, hold_frames=2, fps=8,
    ) == xray_gif

    for p in (strata_gif, peel_gif, xray_gif):
        assert os.path.isfile(p) and os.path.getsize(p) > 3000
        with Image.open(p) as im:
            assert getattr(im, "is_animated", False)
            assert getattr(im, "n_frames", 1) >= 6


def test_pocket_peel_light_and_dark(mapper_1m17, tmp_path):
    png_light = str(tmp_path / "1m17_peel.png")
    png_dark = str(tmp_path / "1m17_peel_dark.png")
    png_polar = str(tmp_path / "1m17_peel_polar.png")

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        draw_pocket_peel(mapper_1m17, output_file=png_light, dpi=90)
        draw_pocket_peel(mapper_1m17, output_file=png_dark, dpi=90, theme=load_color_scheme("dark"))
        draw_pocket_peel(mapper_1m17, output_file=png_polar, dpi=90, show_hydrophobic=False)

    glyph_warns = [str(w.message) for w in caught if "missing from font" in str(w.message)]
    assert not glyph_warns, f"Unexpected missing-glyph warnings: {glyph_warns}"
    for p in (png_light, png_dark, png_polar):
        assert os.path.isfile(p) and os.path.getsize(p) > 4000


def test_pocket_xray_light_dark_and_html(mapper_1m17, tmp_path):
    png_light = str(tmp_path / "1m17_xray.png")
    html_light = str(tmp_path / "1m17_xray.html")
    png_dark = str(tmp_path / "1m17_xray_dark.png")

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        draw_pocket_xray(mapper_1m17, output_file=png_light, dpi=90, interactive=True)
        draw_pocket_xray(
            mapper_1m17, output_file=png_dark, dpi=90,
            theme=load_color_scheme("dark"), interactive=False,
        )

    glyph_warns = [str(w.message) for w in caught if "missing from font" in str(w.message)]
    assert not glyph_warns, f"Unexpected missing-glyph warnings: {glyph_warns}"
    assert os.path.isfile(png_light) and os.path.getsize(png_light) > 4000
    assert os.path.isfile(png_dark) and os.path.getsize(png_dark) > 4000
    assert os.path.isfile(html_light)
    html_text = open(html_light, encoding="utf-8").read()
    assert "data:image/png;base64," in html_text
    assert "range" in html_text.lower()


def test_cinema_scene_single_complex_and_labels(mapper_1m17, tmp_path):
    scene = build_cinema_scene(mapper_1m17, title="EGFR · Erlotinib")
    assert scene["version"] == 2
    assert scene["n_frames"] == 36
    assert len(scene["chains"]) >= 1
    assert len(scene["roof_axis"]) == 3
    assert len(scene["contacts"][-1]) > 0
    labels = scene["residue_labels"]
    assert len(labels) >= 8
    assert any(lb["is_roof"] for lb in labels)
    assert any(not lb["is_roof"] for lb in labels)
    assert all("label" in lb and "pos" in lb and len(lb["pos"]) == 3 for lb in labels)

    html_path = str(tmp_path / "1m17_cinema.html")
    out = write_cinema_html(mapper_1m17, output_file=html_path, title="EGFR <AQ4> & Test")
    assert out == html_path
    assert os.path.isfile(html_path) and os.path.getsize(html_path) > 15000
    txt = open(html_path, encoding="utf-8").read()
    assert "SCENE_DATA" in txt
    assert "residue_labels" in txt
    assert "explodeSlider" in txt
    assert "btnLabels" in txt
    assert "labelsLayer" in txt
    assert "EGFR &lt;AQ4&gt; &amp; Test" in txt


def test_cinema_scene_separate_multipose_docking(tmp_path):
    rec_pdb = str(tmp_path / "receptor.pdb")
    poses_pdbqt = str(tmp_path / "vina_poses.pdbqt")
    _write_separate_multipose_pdbqt(PDB_1M17, rec_pdb, poses_pdbqt)

    m = HybridProtLigMapper(rec_pdb, ligand_file=poses_pdbqt, ligand_pose=1)
    m.run_analysis(diagrams=())
    scene = build_cinema_scene(m, include_multipose=True)
    assert scene["n_frames"] >= 3
    assert len(scene["ligand"]["xyz"]) == scene["n_frames"]
    assert scene["score_label"] == "Docking Affinity"
    assert scene["best_dg"] == pytest.approx(-9.4, abs=0.05)
    assert scene["residue_labels"]

    cinema_html = str(tmp_path / "docking_cinema.html")
    m.generate_cinema_view(output_file=cinema_html)
    assert os.path.isfile(cinema_html) and os.path.getsize(cinema_html) > 15000


def test_mapper_visualize_and_cli_integration(tmp_path, monkeypatch):
    # 1. Convenience methods & visualize() dispatch
    m = HybridProtLigMapper(PDB_1M17, ligand_resname="AQ4")
    m.run_analysis(
        output_file=str(tmp_path / "api_out.png"),
        diagrams=("strata", "peel", "xray"),
        dpi=72,
    )
    assert os.path.isfile(m.diagram_files["strata"])
    assert os.path.isfile(m.diagram_files["peel"])
    assert os.path.isfile(m.diagram_files["xray"])
    assert os.path.isfile(os.path.splitext(m.diagram_files["strata"])[0] + ".html")
    assert os.path.isfile(os.path.splitext(m.diagram_files["xray"])[0] + ".html")

    gif_out = m.render_strata_movie(
        output_file=str(tmp_path / "api_movie.gif"),
        dpi=72, n_explode_frames=3, hold_frames=1, fps=8,
    )
    assert os.path.isfile(gif_out)

    # 2. Full CLI integration: --diagrams strata peel xray --cinema --export cinema
    cli_dir = tmp_path / "cli_out"
    monkeypatch.setattr(
        sys, "argv",
        [
            "pandamap", PDB_1M17, "--ligand", "AQ4",
            "--diagrams", "strata", "peel", "xray",
            "--cinema",
            "--export", "cinema",
            "--outdir", str(cli_dir),
            "--dpi", "72",
            "--quiet",
        ],
    )
    rc = cli_main()
    assert rc == 0
    assert (cli_dir / "1m17_interactions.png").is_file()
    assert (cli_dir / "1m17_interactions.html").is_file()
    assert (cli_dir / "1m17_interactions_peel.png").is_file()
    assert (cli_dir / "1m17_interactions_xray.png").is_file()
    assert (cli_dir / "1m17_interactions_xray.html").is_file()
    assert (cli_dir / "1m17_interactions_cinema.html").is_file()

    # 3. CLI --cinema-output + --strata-movie + --peel-movie + --xray-movie + --diagrams none
    custom_cinema = tmp_path / "custom_cinema.html"
    custom_gif = tmp_path / "custom_explode.gif"
    custom_peel = tmp_path / "custom_peel.gif"
    custom_xray = tmp_path / "custom_xray.gif"
    monkeypatch.setattr(
        sys, "argv",
        [
            "pandamap", PDB_1M17, "--ligand", "AQ4",
            "--diagrams", "none",
            "--cinema-output", str(custom_cinema),
            "--strata-movie", str(custom_gif),
            "--peel-movie", str(custom_peel),
            "--xray-movie", str(custom_xray),
            "--quiet",
        ],
    )
    rc2 = cli_main()
    assert rc2 == 0
    assert custom_cinema.is_file() and custom_cinema.stat().st_size > 15000
    assert custom_gif.is_file() and custom_gif.stat().st_size > 3000
    assert custom_peel.is_file() and custom_peel.stat().st_size > 3000
    assert custom_xray.is_file() and custom_xray.stat().st_size > 3000
    from pathlib import Path as _Path
    import re as _re
    pyproject_ver = _re.search(
        r'^version\s*=\s*"([^"]+)"',
        (_Path(__file__).resolve().parent.parent / "pyproject.toml").read_text(encoding="utf-8"),
        _re.MULTILINE,
    ).group(1)
    assert pandamap.__version__ == pyproject_ver
