"""
Tests for Multi-Ligand Comparative Interaction & Occupancy Analysis
(``pandamap.comparative_occupancy`` & CLI ``--compare-ligands``).
"""
import csv
import json
import os
import subprocess
import sys
import warnings

import pytest

from pandamap import (
    HybridProtLigMapper,
    analyze_comparative_occupancy,
    compare_ligands,
    draw_comparative_occupancy,
)
from pandamap.comparative_occupancy import _split_top_traj_spec


def _mock_md_profiles():
    """Four ligands binding EGFR with conserved core, differential, and specific contacts."""
    return [
        {
            "label": "Erlotinib",
            "mode": "md",
            "n_frames": 500,
            "residues": {
                ("MET", 769): {"occupancy_pct": 96.4, "types": {"hydrogen_bonds": 96.4}, "mean_dist": 2.86},
                ("LEU", 694): {"occupancy_pct": 91.0, "types": {"hydrophobic": 91.0}, "mean_dist": 3.62},
                ("ALA", 719): {"occupancy_pct": 88.2, "types": {"hydrophobic": 88.2}, "mean_dist": 3.74},
                ("LEU", 820): {"occupancy_pct": 86.0, "types": {"hydrophobic": 86.0}, "mean_dist": 3.68},
                ("THR", 766): {"occupancy_pct": 78.5, "types": {"water_bridges": 78.5}, "mean_dist": 3.12},
                ("LYS", 721): {"occupancy_pct": 72.0, "types": {"hydrogen_bonds": 54.0, "pi_cation": 60.0}, "mean_dist": 3.45},
                ("ASP", 831): {"occupancy_pct": 38.0, "types": {"hydrogen_bonds": 38.0}, "mean_dist": 3.21},
                ("GLY", 772): {"occupancy_pct": 82.0, "types": {"hydrophobic": 82.0}, "mean_dist": 3.55},
            },
        },
        {
            "label": "Gefitinib",
            "mode": "md",
            "n_frames": 500,
            "residues": {
                ("MET", 769): {"occupancy_pct": 94.8, "types": {"hydrogen_bonds": 94.8}, "mean_dist": 2.90},
                ("LEU", 694): {"occupancy_pct": 89.5, "types": {"hydrophobic": 89.5}, "mean_dist": 3.65},
                ("ALA", 719): {"occupancy_pct": 85.0, "types": {"hydrophobic": 85.0}, "mean_dist": 3.78},
                ("LEU", 820): {"occupancy_pct": 83.0, "types": {"hydrophobic": 83.0}, "mean_dist": 3.71},
                ("THR", 766): {"occupancy_pct": 34.0, "types": {"water_bridges": 34.0}, "mean_dist": 3.25},
                ("LYS", 721): {"occupancy_pct": 58.0, "types": {"halogen_bonds": 58.0}, "mean_dist": 3.18},
                ("ASP", 831): {"occupancy_pct": 76.0, "types": {"ionic": 76.0}, "mean_dist": 3.08},
                ("PRO", 770): {"occupancy_pct": 64.0, "types": {"hydrophobic": 64.0}, "mean_dist": 3.60},
            },
        },
        {
            "label": "Osimertinib",
            "mode": "md",
            "n_frames": 500,
            "residues": {
                ("MET", 769): {"occupancy_pct": 98.2, "types": {"hydrogen_bonds": 98.2}, "mean_dist": 2.81},
                ("LEU", 694): {"occupancy_pct": 92.4, "types": {"hydrophobic": 92.4}, "mean_dist": 3.58},
                ("ALA", 719): {"occupancy_pct": 84.0, "types": {"hydrophobic": 84.0}, "mean_dist": 3.76},
                ("LEU", 820): {"occupancy_pct": 89.0, "types": {"hydrophobic": 89.0}, "mean_dist": 3.64},
                ("THR", 766): {"occupancy_pct": 12.0, "types": {"hydrophobic": 12.0}, "mean_dist": 3.85},
                ("LYS", 721): {"occupancy_pct": 25.0, "types": {"hydrophobic": 25.0}, "mean_dist": 3.82},
                ("CYS", 773): {"occupancy_pct": 95.6, "types": {"covalent": 95.6}, "mean_dist": 1.82},
                ("ASP", 776): {"occupancy_pct": 74.0, "types": {"ionic": 74.0}, "mean_dist": 2.95},
            },
        },
        {
            "label": "Lapatinib",
            "mode": "md",
            "n_frames": 500,
            "residues": {
                ("MET", 769): {"occupancy_pct": 91.5, "types": {"hydrogen_bonds": 91.5}, "mean_dist": 2.92},
                ("LEU", 694): {"occupancy_pct": 87.0, "types": {"hydrophobic": 87.0}, "mean_dist": 3.67},
                ("ALA", 719): {"occupancy_pct": 86.5, "types": {"hydrophobic": 86.5}, "mean_dist": 3.75},
                ("LEU", 820): {"occupancy_pct": 84.0, "types": {"hydrophobic": 84.0}, "mean_dist": 3.70},
                ("THR", 766): {"occupancy_pct": 62.0, "types": {"hydrogen_bonds": 62.0}, "mean_dist": 2.98},
                ("MET", 742): {"occupancy_pct": 88.0, "types": {"pi_pi_stacking": 88.0}, "mean_dist": 3.92},
                ("GLU", 738): {"occupancy_pct": 81.0, "types": {"ionic": 81.0}, "mean_dist": 3.04},
                ("ASP", 831): {"occupancy_pct": 84.5, "types": {"hydrogen_bonds": 84.5}, "mean_dist": 2.88},
            },
        },
    ]


def test_split_top_traj_spec():
    assert _split_top_traj_spec("ligA.pdb:simA.xtc") == ("ligA.pdb", "simA.xtc")
    assert _split_top_traj_spec("/tmp/a.prmtop:/tmp/b.nc") == ("/tmp/a.prmtop", "/tmp/b.nc")
    # Windows drive letters on single path and on BOTH topology + trajectory paths
    assert _split_top_traj_spec(r"C:\data\complex.pdb") == (r"C:\data\complex.pdb", None)
    assert _split_top_traj_spec(r"D:\a\PandaMap\1m17.pdb:C:\Users\tmp\sim_tight.xtc") == (
        r"D:\a\PandaMap\1m17.pdb",
        r"C:\Users\tmp\sim_tight.xtc",
    )


def test_comparative_statistics_and_classification(tmp_path):
    profiles = _mock_md_profiles()
    data = analyze_comparative_occupancy(profiles, min_occupancy=5.0)
    by_res = {r["residue"]: r for r in data["residues"]}

    # Universal hinge H-bond anchor: Conserved Core, highest importance, near-zero selectivity
    met = by_res["MET 769"]
    assert met["specificity_class"] == "Conserved Core"
    assert met["n_ligands_present"] == 4
    assert met["prevalence_pct"] == 100.0
    assert met["selectivity_index"] < 0.05
    assert met["importance_score"] > by_res["LEU 694"]["importance_score"]  # H-bond > hydrophobic

    # Exclusive covalent warhead residue: Ligand-Specific, selectivity == 1.0
    cys = by_res["CYS 773"]
    assert cys["specificity_class"] == "Ligand-Specific"
    assert cys["n_ligands_present"] == 1
    assert cys["selectivity_index"] == pytest.approx(1.0, abs=1e-3)
    assert cys["dominant_ligand"] == "Osimertinib"

    # Modulated gatekeeper/DFG contacts: Differential
    assert by_res["THR 766"]["specificity_class"] == "Differential"
    assert by_res["ASP 831"]["specificity_class"] == "Differential"

    # Pairwise cosine matrix is symmetric with 1.0 diagonal
    cos = data["pairwise_cosine"]
    assert len(cos) == 4
    for i in range(4):
        assert cos[i][i] == pytest.approx(1.0)
        for j in range(4):
            assert cos[i][j] == pytest.approx(cos[j][i])

    # Render heatmap + interactive HTML with zero missing-glyph warnings
    png_path = tmp_path / "comp_md.png"
    with warnings.catch_warnings(record=True) as wlist:
        warnings.simplefilter("always")
        draw_comparative_occupancy(data, output_file=str(png_path), dpi=140, interactive=True)
    glyph_warns = [
        str(w.message) for w in wlist
        if "missing from" in str(w.message).lower() or "glyph" in str(w.message).lower()
    ]
    assert glyph_warns == [], f"Unexpected glyph warnings: {glyph_warns}"
    assert png_path.exists() and png_path.stat().st_size > 15_000
    html_path = tmp_path / "comp_md.html"
    assert html_path.exists() and "MET 769" in html_path.read_text(encoding="utf-8")


def test_compare_ligands_precomputed_trajectory_folders(tmp_path):
    """Compare two precomputed PandaMap trajectory output folders in < 1 second."""
    for idx, (folder_name, rows, contact_rows) in enumerate([
        (
            "traj_ligA",
            [
                ("A", "ASP", "46", "ASP 46", "92", "92.0", "2.95", "ionic"),
                ("A", "PHE", "43", "PHE 43", "85", "85.0", "3.60", "pi_pi_stacking"),
                ("A", "SER", "10", "SER 10", "70", "70.0", "2.88", "hydrogen_bonds"),
            ],
            [
                ("A", "ASP", "46", "ASP 46", "ionic", "N1", "N", "OD2", "92", "92.0", "92.0", "2.95"),
                ("A", "PHE", "43", "PHE 43", "pi_pi_stacking", "C6", "C", "CE1", "85", "85.0", "85.0", "3.60"),
                ("A", "SER", "10", "SER 10", "hydrogen_bonds", "O1", "O", "OG", "70", "70.0", "70.0", "2.88"),
            ],
        ),
        (
            "traj_ligB",
            [
                ("A", "ASP", "46", "ASP 46", "94", "94.0", "2.91", "ionic"),
                ("A", "PHE", "43", "PHE 43", "30", "30.0", "4.10", "hydrophobic"),
                ("A", "TYR", "99", "TYR 99", "88", "88.0", "2.75", "hydrogen_bonds"),
            ],
            [
                ("A", "ASP", "46", "ASP 46", "ionic", "N1", "N", "OD1", "94", "94.0", "94.0", "2.91"),
                ("A", "PHE", "43", "PHE 43", "hydrophobic", "C3", "C", "CD1", "30", "30.0", "30.0", "4.10"),
                ("A", "TYR", "99", "TYR 99", "hydrogen_bonds", "O2", "O", "OH", "88", "88.0", "88.0", "2.75"),
            ],
        ),
    ]):
        d = tmp_path / folder_name
        d.mkdir()
        with open(d / "trajectory_occupancy.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["chain", "residue", "resnum", "label", "n_frames", "occupancy_pct", "mean_min_dist_A", "dominant_types"])
            w.writerows(rows)
        with open(d / "contact_occupancy.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["chain", "residue", "resnum", "label", "interaction_type", "ligand_atom", "ligand_element", "protein_atom", "n_frames", "occupancy_pct", "residue_occupancy_pct", "mean_dist_A"])
            w.writerows(contact_rows)

    outdir = tmp_path / "comp_out"
    res = compare_ligands(
        [str(tmp_path / "traj_ligA"), str(tmp_path / "traj_ligB")],
        output_dir=str(outdir),
        labels=["Drug A", "Drug B"],
        dpi=120,
    )
    assert os.path.isfile(res["heatmap_png"])
    assert os.path.isfile(res["heatmap_html"])
    assert os.path.isfile(res["occupancy_table_csv"])
    assert os.path.isfile(res["contact_types_csv"])
    assert os.path.isfile(res["json_path"])
    assert os.path.isfile(res["report_txt"])

    by_res = {r["residue"]: r for r in res["data"]["residues"]}
    assert by_res["ASP 46"]["specificity_class"] == "Conserved Core"
    assert by_res["SER 10"]["specificity_class"] == "Ligand-Specific"
    assert by_res["TYR 99"]["specificity_class"] == "Ligand-Specific"
    assert by_res["PHE 43"]["specificity_class"] == "Differential"

    # Verify wide CSV columns
    with open(res["occupancy_table_csv"], encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        assert "Drug A_occ_pct" in reader.fieldnames
        assert "Drug B_occ_pct" in reader.fieldnames
        csv_rows = list(reader)
        assert len(csv_rows) == 4


def test_compare_ligands_static_complexes_and_cli(tmp_path):
    """Test static multi-complex comparison & CLI --compare-ligands end-to-end."""
    sample_1m17 = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "example", "1m17.pdb"))
    if not os.path.exists(sample_1m17):
        pytest.skip("example/1m17.pdb not present")

    # Build a perturbed second pose (translated 1.1 A) so some contacts stay conserved and others shift
    pdb_b = tmp_path / "1m17_shifted.pdb"
    out_lines = []
    with open(sample_1m17, encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith("HETATM") and ln[17:20].strip() == "AQ4":
                x = float(ln[30:38]) + 1.15
                y = float(ln[38:46]) - 0.65
                z = float(ln[46:54]) + 0.40
                ln = f"{ln[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{ln[54:]}"
            out_lines.append(ln)
    pdb_b.write_text("".join(out_lines), encoding="utf-8")

    outdir = tmp_path / "cli_comp"
    env = dict(os.environ, PANDAMAP_NO_UPDATE_CHECK="1", MPLCONFIGDIR="/tmp/pandamap_mpl")
    proc = subprocess.run(
        [
            sys.executable, "-m", "pandamap.cli",
            "--compare-ligands", sample_1m17, str(pdb_b),
            "--labels", "Erlotinib_WT", "Erlotinib_Shift",
            "--ligand", "AQ4",
            "--outdir", str(outdir),
            "--dpi", "110",
        ],
        capture_output=True, text=True, env=env, check=False,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    assert (outdir / "comparative_occupancy_heatmap.png").is_file()
    assert (outdir / "comparative_occupancy_heatmap.html").is_file()
    assert (outdir / "comparative_occupancy_table.csv").is_file()
    payload = json.loads((outdir / "comparative_occupancy.json").read_text(encoding="utf-8"))
    assert payload["all_static"] is True
    assert len(payload["ligands"]) == 2
    assert len(payload["residues"]) >= 5


def test_compare_ligands_live_rust_md_trajectories(tmp_path):
    """Compare two live XTC MD trajectories via PandaMap's Rust engine."""
    from pandamap.rust_engine import find_rust_engine

    exe = find_rust_engine(auto_build=False)
    sample_1m17 = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "example", "1m17.pdb"))
    if not exe or not os.path.exists(sample_1m17):
        pytest.skip("Rust engine or example/1m17.pdb unavailable")

    xtc_a = tmp_path / "sim_tight.xtc"
    xtc_b = tmp_path / "sim_flex.xtc"
    subprocess.run(
        [exe, "make-xtc", "--topology", sample_1m17, "--output", str(xtc_a),
         "--frames", "8", "--dt-ps", "100", "--jitter", "0.10"],
        check=True,
    )
    subprocess.run(
        [exe, "make-xtc", "--topology", sample_1m17, "--output", str(xtc_b),
         "--frames", "8", "--dt-ps", "100", "--jitter", "0.45"],
        check=True,
    )
    res = compare_ligands(
        [f"{sample_1m17}:{xtc_a}", f"{sample_1m17}:{xtc_b}"],
        output_dir=str(tmp_path / "md_comp"),
        labels=["AQ4_Tight", "AQ4_Flex"],
        ligand_resname="AQ4",
        dpi=110,
    )
    assert os.path.isfile(res["heatmap_png"])
    assert os.path.isfile(res["occupancy_table_csv"])
    assert res["data"]["all_static"] is False
    assert res["data"]["ligands"][0]["n_frames"] == 8
    assert len(res["data"]["residues"]) >= 5

