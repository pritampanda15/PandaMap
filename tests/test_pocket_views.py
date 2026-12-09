"""Tests for PandaMap's pocket cross-section (--diagrams section) and
3-view orthographic pocket atlas (--diagrams atlas) renderers & CLI options.
"""
import os
import sys

import pytest

from pandamap import (
    HybridProtLigMapper,
    draw_pocket_atlas,
    draw_pocket_section,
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


def test_styles_registered_in_all():
    all_styles = set(_selected_diagrams(["all"], []))
    assert "section" in all_styles
    assert "atlas" in all_styles


def test_draw_pocket_section_light_dark_and_html(tmp_path, mapper_1m17):
    out_png = str(tmp_path / "sec_light.png")
    res = draw_pocket_section(mapper_1m17, output_file=out_png, dpi=90, interactive=True)
    assert res == out_png
    assert os.path.getsize(out_png) > 20_000

    html_path = tmp_path / "sec_light.html"
    assert html_path.exists()
    html = html_path.read_text(encoding="utf-8")
    assert "<svg" in html and "data-res=" in html
    assert "<script src" not in html and "https://" not in html

    # Dark theme + monochrome mineral wall + no interactive HTML
    out_dark = str(tmp_path / "sec_dark.png")
    draw_pocket_section(
        mapper_1m17, output_file=out_dark, dpi=90,
        theme=load_color_scheme("dark"), color_by="mineral",
        show_hydrophobic=False, interactive=False,
    )
    assert os.path.getsize(out_dark) > 20_000
    assert not (tmp_path / "sec_dark.html").exists()


def test_draw_pocket_atlas_light_dark_and_sync_html(tmp_path, mapper_1m17, mapper_1els):
    out_png = str(tmp_path / "atlas_1m17.png")
    res = draw_pocket_atlas(mapper_1m17, output_file=out_png, dpi=90, interactive=True)
    assert res == out_png
    assert os.path.getsize(out_png) > 20_000

    html_path = tmp_path / "atlas_1m17.html"
    assert html_path.exists()
    html = html_path.read_text(encoding="utf-8")
    assert 'id="pane-xy"' in html and 'id="pane-yz"' in html and 'id="pane-xz"' in html
    assert 'id="xh-v"' in html and 'id="xh-h"' in html
    assert "<script src" not in html and "https://" not in html

    # Compact buried metalloenzyme with water bridges
    out_els = str(tmp_path / "atlas_1els.png")
    draw_pocket_atlas(mapper_1els, output_file=out_els, dpi=90, interactive=False)
    assert os.path.getsize(out_els) > 20_000
    assert not (tmp_path / "atlas_1els.html").exists()

    # Dark theme
    out_dark = str(tmp_path / "atlas_dark.png")
    draw_pocket_atlas(
        mapper_1m17, output_file=out_dark, dpi=90,
        theme=load_color_scheme("dark"), interactive=False,
    )
    assert os.path.getsize(out_dark) > 20_000


def test_html_only_output_supported(tmp_path, mapper_1m17):
    sec_html = str(tmp_path / "only_sec.html")
    assert draw_pocket_section(mapper_1m17, output_file=sec_html, dpi=72) == sec_html
    assert os.path.getsize(sec_html) > 10_000

    atl_html = str(tmp_path / "only_atlas.html")
    assert draw_pocket_atlas(mapper_1m17, output_file=atl_html, dpi=72) == atl_html
    assert os.path.getsize(atl_html) > 10_000


def test_cli_section_and_atlas_options(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", [
        "pandamap", EXAMPLE_1M17, "--ligand", "AQ4",
        "--diagrams", "section", "atlas",
        "--section-color", "mineral",
        "--no-pocket-hydrophobic",
        "--color-scheme", "dark",
        "--dpi", "72",
        "-O", str(tmp_path),
    ])
    assert main() == 0
    out = capsys.readouterr().out
    assert "section" in out and "atlas" in out
    assert (tmp_path / "1m17_interactions.png").stat().st_size > 15_000
    assert (tmp_path / "1m17_interactions.html").stat().st_size > 10_000
    assert (tmp_path / "1m17_interactions_atlas.png").stat().st_size > 15_000
    assert (tmp_path / "1m17_interactions_atlas.html").stat().st_size > 10_000


def test_cli_no_interactive_flag(tmp_path, monkeypatch):
    monkeypatch.setattr(sys, "argv", [
        "pandamap", EXAMPLE_1M17, "--ligand", "AQ4",
        "--diagrams", "atlas",
        "--no-interactive",
        "--dpi", "72",
        "-o", str(tmp_path / "no_html_atlas.png"),
    ])
    assert main() == 0
    assert (tmp_path / "no_html_atlas.png").stat().st_size > 15_000
    assert not (tmp_path / "no_html_atlas.html").exists()
