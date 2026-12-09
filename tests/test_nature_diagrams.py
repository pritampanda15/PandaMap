"""Tests for PandaMap's Nature-styled diagrams (--diagrams energy, lattice,
spectrum), AtomicDockExplain additive energy attribution, and global Nature
Portfolio sans-serif typography.
"""
import os
import sys
import warnings

import matplotlib
import pytest

import pandamap
from pandamap import (
    NATURE_FONT_RC,
    HybridProtLigMapper,
    apply_nature_typography,
    attribute_energies,
    draw_energy_attribution,
    draw_pocket_lattice,
    draw_sar_spectrum,
)
from pandamap.cli import _selected_diagrams, main
from pandamap.colorschemes import load_color_scheme


EXAMPLE_1M17 = os.path.join(os.path.dirname(__file__), "..", "example", "1m17.pdb")
EXAMPLE_1ELS = os.path.join(os.path.dirname(__file__), "..", "example", "1els.pdb")


@pytest.fixture(scope="module")
def mapper_1m17():
    m = HybridProtLigMapper(EXAMPLE_1M17, ligand_resname="AQ4")
    m.detect_interactions()
    return m


@pytest.fixture(scope="module")
def mapper_1els():
    m = HybridProtLigMapper(EXAMPLE_1ELS, ligand_resname="PAH")
    m.detect_interactions()
    return m


def test_global_nature_typography_active():
    apply_nature_typography()
    assert matplotlib.rcParams["font.family"] == ["sans-serif"]
    assert matplotlib.rcParams["font.sans-serif"][:2] == ["Arial", "Helvetica"]
    assert matplotlib.rcParams["pdf.fonttype"] == 42
    assert matplotlib.rcParams["svg.fonttype"] == "none"
    assert NATURE_FONT_RC["font.sans-serif"][0] == "Arial"


def test_new_styles_registered_in_all():
    all_styles = set(_selected_diagrams(["all"], []))
    assert {"energy", "lattice", "spectrum"}.issubset(all_styles)


def test_attribute_energies_exact_additivity(mapper_1m17, mapper_1els):
    for mapper in (mapper_1m17, mapper_1els):
        attr = attribute_energies(mapper)
        e_tot = attr["totals"]["total"]
        e_atoms = sum(a["total"] for a in attr["atoms"])
        e_res = sum(r["total"] for r in attr["residues"])
        e_pairs = sum(v["total"] for v in attr["pair_matrix"].values())
        assert abs(e_tot - e_atoms) < 1e-8
        assert abs(e_tot - e_res) < 1e-8
        assert abs(e_tot - e_pairs) < 1e-8
        assert e_tot < 0.0  # physically favorable crystal complex

    # 1els has a steric clash on LYS 345 that should surface as positive pair energy
    attr_els = attribute_energies(mapper_1els)
    assert max(v["total"] for v in attr_els["pair_matrix"].values()) > 0.5


def test_draw_energy_attribution_light_dark_and_html(tmp_path, mapper_1m17):
    out_png = str(tmp_path / "energy_light.png")
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        res = draw_energy_attribution(mapper_1m17, output_file=out_png, dpi=90, interactive=True)
        glyph_w = [x for x in w if "Glyph" in str(x.message)]
        assert not glyph_w
    assert res == out_png
    assert os.path.getsize(out_png) > 15_000

    html_path = tmp_path / "energy_light.html"
    assert html_path.exists()
    html = html_path.read_text(encoding="utf-8")
    assert "Helvetica" in html and "kcal/mol" in html
    assert "<script src" not in html and "https://" not in html

    out_dark = str(tmp_path / "energy_dark.png")
    draw_energy_attribution(
        mapper_1m17, output_file=out_dark, dpi=90,
        theme=load_color_scheme("dark"), interactive=False,
    )
    assert os.path.getsize(out_dark) > 15_000
    assert not (tmp_path / "energy_dark.html").exists()

    # Direct HTML-only output
    only_html = str(tmp_path / "only_energy.html")
    assert draw_energy_attribution(mapper_1m17, output_file=only_html, dpi=72) == only_html
    assert os.path.getsize(only_html) > 2_000


def test_draw_pocket_lattice_light_dark_and_1els(tmp_path, mapper_1m17, mapper_1els):
    out_png = str(tmp_path / "lattice_1m17.png")
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        res = draw_pocket_lattice(mapper_1m17, output_file=out_png, dpi=90)
        glyph_w = [x for x in w if "Glyph" in str(x.message)]
        assert not glyph_w
    assert res == out_png
    assert os.path.getsize(out_png) > 20_000

    out_els = str(tmp_path / "lattice_1els.png")
    draw_pocket_lattice(mapper_1els, output_file=out_els, dpi=90)
    assert os.path.getsize(out_els) > 20_000

    out_dark = str(tmp_path / "lattice_dark.png")
    draw_pocket_lattice(
        mapper_1m17, output_file=out_dark, dpi=90,
        theme=load_color_scheme("dark"),
    )
    assert os.path.getsize(out_dark) > 20_000


def test_draw_sar_spectrum_light_dark_and_html(tmp_path, mapper_1m17, mapper_1els):
    out_png = str(tmp_path / "spectrum_1m17.png")
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        res = draw_sar_spectrum(mapper_1m17, output_file=out_png, dpi=90, interactive=True)
        glyph_w = [x for x in w if "Glyph" in str(x.message)]
        assert not glyph_w
    assert res == out_png
    assert os.path.getsize(out_png) > 20_000

    html_path = tmp_path / "spectrum_1m17.html"
    assert html_path.exists()
    html = html_path.read_text(encoding="utf-8")
    assert "Helvetica" in html and "<table" in html
    assert "<script src" not in html and "https://" not in html

    out_els = str(tmp_path / "spectrum_1els.png")
    draw_sar_spectrum(mapper_1els, output_file=out_els, dpi=90, interactive=False)
    assert os.path.getsize(out_els) > 20_000
    assert not (tmp_path / "spectrum_1els.html").exists()

    out_dark = str(tmp_path / "spectrum_dark.png")
    draw_sar_spectrum(
        mapper_1m17, output_file=out_dark, dpi=90,
        theme=load_color_scheme("dark"), interactive=False,
    )
    assert os.path.getsize(out_dark) > 20_000

    only_html = str(tmp_path / "only_spectrum.html")
    assert draw_sar_spectrum(mapper_1m17, output_file=only_html, dpi=72) == only_html
    assert os.path.getsize(only_html) > 2_000


def test_cli_energy_lattice_spectrum(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", [
        "pandamap", EXAMPLE_1M17, "--ligand", "AQ4",
        "--diagrams", "energy", "lattice", "spectrum",
        "--dpi", "72",
        "-O", str(tmp_path),
    ])
    assert main() == 0
    out = capsys.readouterr().out
    assert "energy" in out and "lattice" in out and "spectrum" in out
    assert (tmp_path / "1m17_interactions.png").stat().st_size > 15_000
    assert (tmp_path / "1m17_interactions.html").stat().st_size > 2_000
    assert (tmp_path / "1m17_interactions_lattice.png").stat().st_size > 15_000
    assert (tmp_path / "1m17_interactions_spectrum.png").stat().st_size > 15_000
    assert (tmp_path / "1m17_interactions_spectrum.html").stat().st_size > 2_000


def test_cli_no_interactive_skips_energy_and_spectrum_html(tmp_path, monkeypatch):
    monkeypatch.setattr(sys, "argv", [
        "pandamap", EXAMPLE_1M17, "--ligand", "AQ4",
        "--diagrams", "energy", "spectrum",
        "--no-interactive",
        "--dpi", "72",
        "-O", str(tmp_path),
    ])
    assert main() == 0
    assert (tmp_path / "1m17_interactions.png").exists()
    assert not (tmp_path / "1m17_interactions.html").exists()
    assert (tmp_path / "1m17_interactions_spectrum.png").exists()
    assert not (tmp_path / "1m17_interactions_spectrum.html").exists()
