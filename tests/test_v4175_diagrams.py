"""Tests for PandaMap v4.17.5 five innovative Nature 183 mm diagrams:
  1. Pocket Origami — Curvilinear Unrolled Cylinder Blueprint (`--diagrams origami`)
  2. Mechanical Force-Clamp & Torque Seismograph (`--diagrams torque`)
  3. Desolvation 'Water-Tax' & Burial ROI Map (`--diagrams desolv`)
  4. MedChem Scaffold-Hop & Bioisostere Blueprint (`--diagrams bioisostere`)
  5. Cooperative Anchor Clique & Coupling Network (`--diagrams coop`)
"""
import os
import sys
import warnings

import pytest

from pandamap import (
    HybridProtLigMapper,
    analyze_bioisostere_fragments,
    analyze_cooperativity,
    analyze_desolvation_roi,
    analyze_force_clamp,
    analyze_pocket_origami,
    draw_bioisostere_map,
    draw_coop_network,
    draw_desolvation_map,
    draw_force_clamp,
    draw_pocket_origami,
)
from pandamap.cli import main as cli_main
from pandamap.colorschemes import load_color_scheme

PDB_1M17 = os.path.join(os.path.dirname(__file__), "..", "example", "1m17.pdb")

# Minimal single-contact synthetic complex for edge-case hardening (tiny acyclic ligand, 1 residue)
TINY_PDB = """\
ATOM      1  N   ASP A  10      -2.000   0.000   0.000  1.00 20.00           N
ATOM      2  CA  ASP A  10      -1.000   1.000   0.000  1.00 20.00           C
ATOM      3  OD1 ASP A  10       0.000   0.000   0.000  1.00 20.00           O
HETATM   10  N1  TIN B   1       2.800   0.000   0.000  1.00 18.00           N
HETATM   11  C1  TIN B   1       4.250   0.000   0.000  1.00 18.00           C
END
"""


@pytest.fixture(scope="module")
def mapper_1m17():
    m = HybridProtLigMapper(PDB_1M17, ligand_resname="AQ4")
    m.detect_interactions()
    m.calculate_realistic_solvent_accessibility()
    return m


def test_pocket_origami_analysis_and_render(mapper_1m17, tmp_path):
    data = analyze_pocket_origami(mapper_1m17)
    assert data["spine_length_A"] > 10.0
    assert 1.0 < data["pinch_clearance_A"] < 4.0
    assert len(data["residues"]) >= 10
    assert data["wall_clearance"].shape == (72, 52)

    out = tmp_path / "origami.png"
    with warnings.catch_warnings(record=True) as wlist:
        warnings.simplefilter("always")
        draw_pocket_origami(mapper_1m17, str(out), dpi=90, interactive=True)
    glyph_w = [str(w.message) for w in wlist if "glyph" in str(w.message).lower() or "missing from" in str(w.message).lower()]
    assert not glyph_w, f"Missing Arial glyphs in origami: {glyph_w}"
    assert out.is_file() and out.stat().st_size > 15_000
    assert (tmp_path / "origami.html").is_file()


def test_force_clamp_analysis_and_render(mapper_1m17, tmp_path):
    data = analyze_force_clamp(mapper_1m17)
    assert 0.0 <= data["balance_pct"] <= 100.0
    assert data["net_force_mag"] >= 0.0
    assert len(data["cage_pct"]) == 6
    assert max(data["cage_pct"]) == pytest.approx(100.0, abs=0.2)
    assert len(data["atoms"]) == len(data["lig_atoms"])

    out = tmp_path / "torque.png"
    with warnings.catch_warnings(record=True) as wlist:
        warnings.simplefilter("always")
        draw_force_clamp(mapper_1m17, str(out), dpi=90, interactive=True)
    glyph_w = [str(w.message) for w in wlist if "glyph" in str(w.message).lower() or "missing from" in str(w.message).lower()]
    assert not glyph_w, f"Missing Arial glyphs in torque: {glyph_w}"
    assert out.is_file() and out.stat().st_size > 12_000
    assert (tmp_path / "torque.html").is_file()


def test_desolvation_map_analysis_and_render(mapper_1m17, tmp_path):
    data = analyze_desolvation_roi(mapper_1m17)
    assert 50.0 <= data["mean_burial_pct"] <= 100.0
    assert data["n_unpaid_traps"] >= 2
    by_name = {a["atom"]: a for a in data["atoms"]}
    # Canonical EGFR hinge H-bond N2 <-> MET 769 must be compensated (PAID, negative net ROI)
    assert by_name["N2"]["status"] == "PAID"
    assert by_name["N2"]["net_roi_kcal"] < 0.0
    # Buried aryl-ether O1 without H-bond must be flagged as an unpaid desolvation trap
    assert by_name["O1"]["status"] == "TAX!"
    assert by_name["O1"]["net_roi_kcal"] > 1.0

    out = tmp_path / "desolv.png"
    with warnings.catch_warnings(record=True) as wlist:
        warnings.simplefilter("always")
        draw_desolvation_map(mapper_1m17, str(out), dpi=90, interactive=True)
    glyph_w = [str(w.message) for w in wlist if "glyph" in str(w.message).lower() or "missing from" in str(w.message).lower()]
    assert not glyph_w, f"Missing Arial glyphs in desolv: {glyph_w}"
    assert out.is_file() and out.stat().st_size > 12_000
    assert (tmp_path / "desolv.html").is_file()


def test_bioisostere_blueprint_analysis_and_render(mapper_1m17, tmp_path):
    data = analyze_bioisostere_fragments(mapper_1m17)
    assert len(data["fragments"]) == 6
    # Erlotinib should exhibit all 4 actionable MedChem edit classes
    actions = {f["action"] for f in data["fragments"]}
    assert actions == {"Anchor / Keep", "Grow / Optimize", "Scaffold-Hop Safe", "Fix / Replace"}

    out = tmp_path / "bioisostere.png"
    with warnings.catch_warnings(record=True) as wlist:
        warnings.simplefilter("always")
        draw_bioisostere_map(mapper_1m17, str(out), dpi=90, interactive=True)
    glyph_w = [str(w.message) for w in wlist if "glyph" in str(w.message).lower() or "missing from" in str(w.message).lower()]
    assert not glyph_w, f"Missing Arial glyphs in bioisostere: {glyph_w}"
    assert out.is_file() and out.stat().st_size > 12_000
    assert (tmp_path / "bioisostere.html").is_file()


def test_coop_network_analysis_and_render(mapper_1m17, tmp_path):
    data = analyze_cooperativity(mapper_1m17)
    assert data["n_residues"] >= 10
    assert data["n_coupled_pairs"] >= 10
    assert data["n_multi_cliques"] >= 2
    # Cliques must be strictly ranked by combined stabilization (-sum dE descending)
    stabs = [c["stabilization_kcal"] for c in data["cliques"]]
    assert stabs == sorted(stabs, reverse=True)

    out = tmp_path / "coop.png"
    with warnings.catch_warnings(record=True) as wlist:
        warnings.simplefilter("always")
        draw_coop_network(mapper_1m17, str(out), dpi=90, interactive=True)
    glyph_w = [str(w.message) for w in wlist if "glyph" in str(w.message).lower() or "missing from" in str(w.message).lower()]
    assert not glyph_w, f"Missing Arial glyphs in coop: {glyph_w}"
    assert out.is_file() and out.stat().st_size > 12_000
    assert (tmp_path / "coop.html").is_file()


def test_dark_theme_and_tiny_ligand_edge_cases(mapper_1m17, tmp_path):
    dark = load_color_scheme("dark")
    for fn, name in (
        (draw_pocket_origami, "dark_origami.png"),
        (draw_force_clamp, "dark_torque.png"),
        (draw_desolvation_map, "dark_desolv.png"),
        (draw_bioisostere_map, "dark_bioisostere.png"),
        (draw_coop_network, "dark_coop.png"),
    ):
        out = tmp_path / name
        fn(mapper_1m17, str(out), dpi=72, theme=dark, interactive=False)
        assert out.is_file() and out.stat().st_size > 6_000

    # Tiny 2-atom acyclic ligand with 1 residue + protonated formal charge
    p_tiny = tmp_path / "tiny.pdb"
    p_tiny.write_text(TINY_PDB)
    m_tiny = HybridProtLigMapper(str(p_tiny), ligand_resname="TIN", charge_overrides=["N1:+1"])
    m_tiny.detect_interactions()
    for fn, name in (
        (draw_pocket_origami, "tiny_origami.png"),
        (draw_force_clamp, "tiny_torque.png"),
        (draw_desolvation_map, "tiny_desolv.png"),
        (draw_bioisostere_map, "tiny_bioisostere.png"),
        (draw_coop_network, "tiny_coop.png"),
    ):
        out = tmp_path / name
        fn(m_tiny, str(out), dpi=72, interactive=False)
        assert out.is_file() and out.stat().st_size > 4_000


def test_cli_v4175_all_five_diagrams(tmp_path, monkeypatch):
    out_main = tmp_path / "aq4.png"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "pandamap",
            PDB_1M17,
            "--ligand", "AQ4",
            "--diagrams", "origami", "torque", "desolv", "bioisostere", "coop",
            "--output", str(out_main),
            "--dpi", "72",
            "--no-interactive",
            "--quiet",
        ],
    )
    rc = cli_main()
    assert rc == 0
    assert out_main.is_file()
    for suf in ("_torque", "_desolv", "_bioisostere", "_coop"):
        assert (tmp_path / f"aq4{suf}.png").is_file()
