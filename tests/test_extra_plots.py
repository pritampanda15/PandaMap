"""Tests for PandaMap's 5 extra biophysical plots and upgrades:
  1. --diagrams growth       (2D Growth-Vector & Steric Exclusion Map)
  2. --diagrams strain       (2D Torsion Strain & MD Conformational Entropy Map)
  3. --diagrams selectivity  (2D Selectivity & Clinical Resistance Map)
  4. --gist FILE             (RustWater / GIST thermodynamics hook on hydration_map)
  5. --atlas-projection mollweide / --diagrams mollweide (360° equal-area cavity map)
"""
import json
import os
import sys
import warnings

import numpy as np
import pytest

from pandamap import (
    HybridProtLigMapper,
    analyze_growth_vectors,
    analyze_selectivity,
    compute_torsion_strain,
    draw_growth_map,
    draw_hydration_map,
    draw_pocket_atlas,
    draw_pocket_mollweide,
    draw_selectivity_map,
    draw_torsion_strain,
    load_gist_data,
    load_selectivity_data,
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


def test_new_styles_registered_in_all():
    all_styles = set(_selected_diagrams(["all"], []))
    assert {"growth", "strain", "selectivity", "mollweide"}.issubset(all_styles)


def test_growth_map_analysis_and_render(tmp_path, mapper_1m17):
    res = analyze_growth_vectors(mapper_1m17)
    assert len(res["growth_vectors"]) >= 1
    assert len(res["solvent_exits"]) >= 1
    assert len(res["steric_walls"]) >= 1
    assert all(g["depth_A"] >= 3.2 and g["volume_A3"] > 0 for g in res["growth_vectors"])
    assert all(w["distance"] < 3.6 for w in res["steric_walls"])

    out_png = str(tmp_path / "growth.png")
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        assert draw_growth_map(mapper_1m17, output_file=out_png, dpi=90, interactive=True) == out_png
        assert not [x for x in w if "Glyph" in str(x.message)]
    assert os.path.getsize(out_png) > 15_000
    assert (tmp_path / "growth.html").exists()

    out_dark = str(tmp_path / "growth_dark.png")
    draw_growth_map(mapper_1m17, output_file=out_dark, dpi=90,
                    theme=load_color_scheme("dark"), interactive=False)
    assert os.path.getsize(out_dark) > 15_000
    assert not (tmp_path / "growth_dark.html").exists()


def test_torsion_strain_single_pose_and_md_entropy(tmp_path, mapper_1m17):
    res = compute_torsion_strain(mapper_1m17)
    assert len(res["rotors"]) >= 6  # erlotinib has flexible methoxyethoxy + aniline rotors
    assert res["total_strain_kcal"] >= 0.0
    assert res["has_md_entropy"] is False

    # MD trajectory coordinate array triggers conformational rotor entropy (-TdS)
    heavy = [a for a in mapper_1m17.ligand_atoms if a.element != "H"]
    base = np.array([a.coord for a in heavy], dtype=float)
    rng = np.random.default_rng(7)
    traj = np.array([base + rng.normal(0.0, 0.12, size=base.shape) for _ in range(16)])
    res_md = compute_torsion_strain(mapper_1m17, traj_coords=traj)
    assert res_md["has_md_entropy"] is True
    assert res_md["total_entropy_tdS"] > 0.0
    assert all(r["entropy_tdS"] is not None and r["entropy_tdS"] >= 0.0 for r in res_md["rotors"])

    out_png = str(tmp_path / "strain.png")
    out_md = str(tmp_path / "strain_md.png")
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        draw_torsion_strain(mapper_1m17, output_file=out_png, dpi=90, interactive=True)
        draw_torsion_strain(mapper_1m17, output_file=out_md, dpi=90, traj_coords=traj, interactive=False)
        assert not [x for x in w if "Glyph" in str(x.message)]
    assert os.path.getsize(out_png) > 15_000
    assert os.path.getsize(out_md) > 15_000
    assert (tmp_path / "strain.html").exists()


def test_selectivity_curated_custom_and_proxy(tmp_path, mapper_1m17, mapper_1els):
    # Curated EGFR panel automatically detects T790M resistance on THR 766
    sel17 = analyze_selectivity(mapper_1m17)
    assert sel17["is_estimated"] is False
    assert sel17["n_resistance"] >= 1
    assert any(
        any(m["label"] == "T790M" for m in r["mutations"])
        for r in sel17["records"]
    )

    # Custom JSON selectivity table works seamlessly
    custom_path = tmp_path / "custom_sel.json"
    custom_path.write_text(json.dumps({
        "source": "Custom test panel",
        "residues": {
            "MET 769": {"conservation": 95, "role": "Hinge"},
            "PRO 770": {"conservation": 12, "role": "Isoform selective",
                        "mutations": [{"label": "P794L", "fold_shift": "15x"}]},
        },
    }), encoding="utf-8")
    loaded = load_selectivity_data(str(custom_path))
    assert loaded["source"] == "Custom test panel"
    sel_custom = analyze_selectivity(mapper_1m17, selectivity_data=str(custom_path))
    assert sel_custom["source"] == "Custom test panel"

    # Uncurated target falls back transparently to structural proxy
    sel_els = analyze_selectivity(mapper_1els)
    assert sel_els["is_estimated"] is True
    assert len(sel_els["records"]) > 0

    out_png = str(tmp_path / "selectivity.png")
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        draw_selectivity_map(mapper_1m17, output_file=out_png, dpi=90, interactive=True)
        assert not [x for x in w if "Glyph" in str(x.message)]
    assert os.path.getsize(out_png) > 15_000
    assert (tmp_path / "selectivity.html").exists()


def test_hydration_map_gist_formats_and_render(tmp_path, mapper_1m17):
    lig_heavy = [a for a in mapper_1m17.ligand_atoms if a.element != "H"]
    c0, c1 = lig_heavy[0].coord, lig_heavy[10].coord

    # 1. JSON format
    jpath = tmp_path / "rustwater.json"
    jpath.write_text(json.dumps({
        "waters": [
            {"id": "W_a1", "x": float(c0[0]), "y": float(c0[1]), "z": float(c0[2]), "dG": 2.9},
            {"id": "W_a2", "x": float(c1[0]), "y": float(c1[1]), "z": float(c1[2]), "dG": -1.4},
        ]
    }), encoding="utf-8")
    assert len(load_gist_data(str(jpath))) == 2

    # 2. CSV format
    cpath = tmp_path / "rustwater.csv"
    cpath.write_text(
        f"id,x,y,z,dG\nW1,{c0[0]:.3f},{c0[1]:.3f},{c0[2]:.3f},2.4\n",
        encoding="utf-8",
    )
    assert len(load_gist_data(str(cpath))) == 1

    # 3. PDB apo-water format (dG in B-factor)
    ppath = tmp_path / "apo_waters.pdb"
    ppath.write_text(
        f"HETATM    1  O   HOH A   1    {c0[0]:8.3f}{c0[1]:8.3f}{c0[2]:8.3f}  1.00  2.60           O\nEND\n",
        encoding="utf-8",
    )
    pdb_sites = load_gist_data(str(ppath))
    assert len(pdb_sites) == 1 and abs(pdb_sites[0]["dG"] - 2.60) < 1e-6

    # 4. OpenDX (.dx) volumetric grid format
    dxpath = tmp_path / "gist_dg.dx"
    dxpath.write_text(
        "object 1 class gridpositions counts 2 2 2\n"
        f"origin {c0[0]:.2f} {c0[1]:.2f} {c0[2]:.2f}\n"
        "delta 1.0 0.0 0.0\ndelta 0.0 1.0 0.0\ndelta 0.0 0.0 1.0\n"
        "object 3 class array type double rank 0 items 8 data follows\n"
        "2.5 0.0 0.0 0.0 0.0 0.0 0.0 -1.8\n",
        encoding="utf-8",
    )
    assert len(load_gist_data(str(dxpath))) >= 1

    # Render hydration_map with GIST JSON hook
    out_png = str(tmp_path / "hyd_gist.png")
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        draw_hydration_map(mapper_1m17, output_file=out_png, dpi=90, gist_data=str(jpath))
        assert not [x for x in w if "Glyph" in str(x.message)]
    assert os.path.getsize(out_png) > 15_000


def test_mollweide_projection_standalone_and_atlas_mode(tmp_path, mapper_1m17, mapper_1els):
    out_m1 = str(tmp_path / "moll_1m17.png")
    out_m2 = str(tmp_path / "moll_1els.png")
    out_dark = str(tmp_path / "moll_dark.png")
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        assert draw_pocket_mollweide(mapper_1m17, output_file=out_m1, dpi=90) == out_m1
        assert draw_pocket_atlas(mapper_1els, output_file=out_m2, dpi=90, projection="mollweide") == out_m2
        draw_pocket_mollweide(mapper_1m17, output_file=out_dark, dpi=90, theme=load_color_scheme("dark"))
        assert not [x for x in w if "Glyph" in str(x.message)]
    assert os.path.getsize(out_m1) > 20_000
    assert os.path.getsize(out_m2) > 20_000
    assert os.path.getsize(out_dark) > 20_000


def test_cli_extra_plots_and_flags(tmp_path, monkeypatch, capsys):
    # Create a tiny GIST JSON file for --gist flag
    m = HybridProtLigMapper(EXAMPLE_1M17, ligand_resname="AQ4")
    c0 = [a for a in m.ligand_atoms if a.element != "H"][0].coord
    gist_file = tmp_path / "gist.json"
    gist_file.write_text(json.dumps([
        {"id": "W_a1", "x": float(c0[0]), "y": float(c0[1]), "z": float(c0[2]), "dG": 2.5},
    ]), encoding="utf-8")

    monkeypatch.setattr(sys, "argv", [
        "pandamap", EXAMPLE_1M17, "--ligand", "AQ4",
        "--diagrams", "growth", "strain", "selectivity", "mollweide", "hydration",
        "--gist", str(gist_file),
        "--dpi", "72",
        "-O", str(tmp_path),
    ])
    assert main() == 0
    out = capsys.readouterr().out
    for style in ("growth", "strain", "selectivity", "mollweide", "hydration"):
        assert style in out
    assert (tmp_path / "1m17_interactions.png").stat().st_size > 10_000
    assert (tmp_path / "1m17_interactions.html").stat().st_size > 1_000
    assert (tmp_path / "1m17_interactions_strain.png").stat().st_size > 10_000
    assert (tmp_path / "1m17_interactions_selectivity.png").stat().st_size > 10_000
    assert (tmp_path / "1m17_interactions_mollweide.png").stat().st_size > 10_000
    assert (tmp_path / "1m17_interactions_hydration.png").stat().st_size > 10_000

    # Also test --diagrams atlas --atlas-projection mollweide
    out_m = tmp_path / "atlas_moll.png"
    monkeypatch.setattr(sys, "argv", [
        "pandamap", EXAMPLE_1M17, "--ligand", "AQ4",
        "--diagrams", "atlas", "--atlas-projection", "mollweide",
        "--dpi", "72", "-o", str(out_m),
    ])
    assert main() == 0
    assert out_m.stat().st_size > 15_000
