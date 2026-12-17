"""
Tests for PandaMap v4.13.5 next-generation diagrams:
  1. Electrostatic Complementarity & Field-Line Map (`--diagrams esp`)
  2. Escape Tunnel & Bottleneck Channel Map (`--diagrams tunnel`)
  3. Secondary-Structure Coupling & Second-Shell Wiring (`--diagrams wiring`)
  4. Dual-Complex ΔΔE & Steric Volume-Delta Autopsy (`--compare ... --diff-energy`)
  5. Multi-Pose / Docking-Campaign SAR Landscape (batch / `--all-poses`)
  6. MD Binding-Mode Microstates & Cooperative Contact Network (`--traj`)
"""
import os
import sys
import warnings

import numpy as np
import pytest

import pandamap
from pandamap import (
    HybridProtLigMapper,
    analyze_batch,
    analyze_escape_tunnels,
    analyze_md_microstates,
    analyze_wiring,
    compute_diff_energy,
    compute_electrostatic_complementarity,
    draw_campaign_sar,
    draw_diff_energy,
    draw_esp_map,
    draw_escape_tunnel,
    draw_md_microstates,
    draw_wiring_diagram,
)
from pandamap.cli import main as cli_main
from pandamap.colorschemes import load_color_scheme


EXAMPLE_DIR = os.path.join(os.path.dirname(os.path.dirname(__file__)), "example")
PDB_1M17 = os.path.join(EXAMPLE_DIR, "1m17.pdb")
PDB_1ELS = os.path.join(EXAMPLE_DIR, "1els.pdb")
REAL_FP_CSV = os.path.join(EXAMPLE_DIR, "outputs", "md_trajectory", "trajectory_fingerprints.csv")


@pytest.fixture(scope="module")
def mapper_1m17():
    m = HybridProtLigMapper(PDB_1M17, ligand_resname="AQ4")
    m.run_analysis(diagrams=())
    return m


def _write_shifted_pdbqt(src_pdb, receptor_pdb, poses_pdbqt):
    lig_lines = []
    with open(src_pdb, "r", encoding="utf-8") as src, open(receptor_pdb, "w", encoding="utf-8") as rec:
        for ln in src:
            if ln.startswith("HETATM") and ln[17:20].strip() == "AQ4":
                lig_lines.append(ln)
            else:
                rec.write(ln)
    shifts = [(0.0, 0.0, 0.0, -9.5), (0.6, -0.4, 0.2, -8.7), (-0.7, 0.5, -0.3, -7.9)]
    with open(poses_pdbqt, "w", encoding="utf-8") as out:
        for idx, (dx, dy, dz, sc) in enumerate(shifts, start=1):
            out.write(f"MODEL {idx}\nREMARK VINA RESULT:   {sc:6.1f}      0.000      0.000\nROOT\n")
            for ln in lig_lines:
                x = float(ln[30:38]) + dx
                y = float(ln[38:46]) + dy
                z = float(ln[46:54]) + dz
                el = (ln[76:78].strip() or ln[12:16].strip()[0]).upper()
                ad = "OA" if el == "O" else ("NA" if el == "N" else "C")
                out.write(f"HETATM{ln[6:30]}{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00     0.000 {ad:<2s}\n")
            out.write("ENDROOT\nTORSDOF 4\nENDMDL\n")


def test_esp_map_light_dark_and_html(mapper_1m17, tmp_path):
    res = compute_electrostatic_complementarity(mapper_1m17)
    assert -1.0 <= res["ec_global"] <= 1.0
    assert len(res["atoms"]) > 10

    png_l = str(tmp_path / "esp_light.png")
    html_l = str(tmp_path / "esp_light.html")
    png_d = str(tmp_path / "esp_dark.png")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        draw_esp_map(mapper_1m17, output_file=png_l, dpi=80, interactive=True)
        draw_esp_map(mapper_1m17, output_file=png_d, dpi=80, theme=load_color_scheme("dark"), interactive=False)
    glyph_w = [str(w.message) for w in caught if "missing from font" in str(w.message)]
    assert not glyph_w, glyph_w
    assert os.path.isfile(png_l) and os.path.getsize(png_l) > 4000
    assert os.path.isfile(html_l) and "EC Score" in open(html_l, encoding="utf-8").read()
    assert os.path.isfile(png_d) and os.path.getsize(png_d) > 4000


def test_escape_tunnel_light_and_dark(mapper_1m17, tmp_path):
    tinfo = analyze_escape_tunnels(mapper_1m17)
    assert tinfo["primary"] is not None
    assert tinfo["primary"]["bottleneck_radius"] > 0.4
    assert tinfo["primary"]["length"] > 3.0

    png_l = str(tmp_path / "tunnel.png")
    png_d = str(tmp_path / "tunnel_dark.png")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        draw_escape_tunnel(mapper_1m17, output_file=png_l, dpi=80)
        draw_escape_tunnel(mapper_1m17, output_file=png_d, dpi=80, theme=load_color_scheme("dark"))
    assert not [str(w.message) for w in caught if "missing from font" in str(w.message)]
    assert os.path.isfile(png_l) and os.path.getsize(png_l) > 4000
    assert os.path.isfile(png_d) and os.path.getsize(png_d) > 4000


def test_wiring_diagram_light_and_dark(mapper_1m17, tmp_path):
    winfo = analyze_wiring(mapper_1m17)
    assert len(winfo["residues"]) >= 8
    assert len(winfo["domains"]) >= 3
    assert len(winfo["relays"]) >= 1  # EGFR LYS 721 - GLU 738 / ASP 831 salt bridges

    png_l = str(tmp_path / "wiring.png")
    png_d = str(tmp_path / "wiring_dark.png")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        draw_wiring_diagram(mapper_1m17, output_file=png_l, dpi=80)
        draw_wiring_diagram(mapper_1m17, output_file=png_d, dpi=80, theme=load_color_scheme("dark"))
    assert not [str(w.message) for w in caught if "missing from font" in str(w.message)]
    assert os.path.isfile(png_l) and os.path.getsize(png_l) > 4000
    assert os.path.isfile(png_d) and os.path.getsize(png_d) > 4000


def test_diff_energy_and_campaign_sar(mapper_1m17, tmp_path):
    rec_pdb = str(tmp_path / "rec.pdb")
    poses_pdbqt = str(tmp_path / "poses.pdbqt")
    _write_shifted_pdbqt(PDB_1M17, rec_pdb, poses_pdbqt)

    m_p1 = HybridProtLigMapper(rec_pdb, ligand_file=poses_pdbqt, ligand_pose=1)
    m_p2 = HybridProtLigMapper(rec_pdb, ligand_file=poses_pdbqt, ligand_pose=2)
    m_p1.detect_interactions()
    m_p2.detect_interactions()

    diff = compute_diff_energy(m_p1, m_p2)
    assert "total_ddE" in diff and len(diff["atoms"]) > 10
    de_png = str(tmp_path / "diff_e.png")
    de_dark = str(tmp_path / "diff_e_dark.png")
    draw_diff_energy(m_p1, m_p2, output_file=de_png, labels=("Pose 1", "Pose 2"), dpi=80)
    draw_diff_energy(m_p1, m_p2, output_file=de_dark, labels=("Pose 1", "Pose 2"), dpi=80,
                     theme=load_color_scheme("dark"))
    assert os.path.isfile(de_png) and os.path.getsize(de_png) > 4000
    assert os.path.isfile(de_dark) and os.path.getsize(de_dark) > 4000

    # Batch --all-poses auto-generates campaign_sar_landscape.png
    batch_dir = str(tmp_path / "campaign_batch")
    bres = analyze_batch([poses_pdbqt], output_dir=batch_dir, protein_file=rec_pdb,
                         all_poses=True, diagrams=(), dpi=80)
    assert bres["campaign_sar_png"] and os.path.isfile(bres["campaign_sar_png"])
    assert os.path.getsize(bres["campaign_sar_png"]) > 4000

    # Direct draw_campaign_sar API in dark mode
    cmp_d = str(tmp_path / "campaign_dark.png")
    draw_campaign_sar([("Pose 1", m_p1, -9.5), ("Pose 2", m_p2, -8.7)],
                      output_file=cmp_d, dpi=80, theme=load_color_scheme("dark"))
    assert os.path.isfile(cmp_d) and os.path.getsize(cmp_d) > 4000


def test_md_microstates_real_and_synthetic(tmp_path):
    if os.path.isfile(REAL_FP_CSV):
        ms = analyze_md_microstates(REAL_FP_CSV, n_states=3)
        assert ms["n_frames"] >= 100
        assert ms["n_states"] == 3
        assert abs(sum(ms["populations"]) - 100.0) < 0.1
        out_png = str(tmp_path / "md_ms.png")
        out_dark = str(tmp_path / "md_ms_dark.png")
        draw_md_microstates(REAL_FP_CSV, output_file=out_png, dpi=80)
        draw_md_microstates(REAL_FP_CSV, output_file=out_dark, dpi=80, theme=load_color_scheme("dark"))
        assert os.path.isfile(out_png) and os.path.getsize(out_png) > 4000
        assert os.path.isfile(out_dark) and os.path.getsize(out_dark) > 4000

    # Synthetic 12-frame fingerprint CSV
    syn_csv = str(tmp_path / "syn_fp.csv")
    with open(syn_csv, "w", encoding="utf-8") as fh:
        fh.write("frame_idx,time_ns,MET769:A:hydrogen_bonds,LEU694:A:hydrophobic,ASP831:A:ionic\n")
        for i in range(12):
            a, b, c = (1, 1, 0) if i < 6 else (0, 1, 1)
            fh.write(f"{i},{i * 0.5:.2f},{a},{b},{c}\n")
    syn_png = str(tmp_path / "syn_ms.png")
    draw_md_microstates(syn_csv, output_file=syn_png, dpi=80)
    assert os.path.isfile(syn_png) and os.path.getsize(syn_png) > 3000


def test_cli_esp_tunnel_wiring_and_diff_energy(tmp_path, monkeypatch):
    out_dir = tmp_path / "cli_v4135"
    monkeypatch.setattr(
        sys, "argv",
        [
            "pandamap", PDB_1M17, "--ligand", "AQ4",
            "--diagrams", "esp", "tunnel", "wiring",
            "--compare", PDB_1M17, "--diff-energy",
            "--outdir", str(out_dir),
            "--dpi", "72",
            "--quiet",
        ],
    )
    assert cli_main() == 0
    assert (out_dir / "1m17_interactions.png").is_file()
    assert (out_dir / "1m17_interactions.html").is_file()
    assert (out_dir / "1m17_interactions_tunnel.png").is_file()
    assert (out_dir / "1m17_interactions_wiring.png").is_file()
    assert (out_dir / "1m17_vs_1m17_difference.png").is_file()
    assert (out_dir / "1m17_vs_1m17_diff_energy.png").is_file()

    # --diff-energy without --compare fails cleanly with code 1
    monkeypatch.setattr(sys, "argv", ["pandamap", PDB_1M17, "--diff-energy", "--diagrams", "none"])
    assert cli_main() == 1
    from pathlib import Path as _Path
    import re as _re
    pyproject_ver = _re.search(
        r'^version\s*=\s*"([^"]+)"',
        (_Path(__file__).resolve().parent.parent / "pyproject.toml").read_text(encoding="utf-8"),
        _re.MULTILINE,
    ).group(1)
    assert pandamap.__version__ == pyproject_ver


def test_calculate_sasa_maxasa_rsa_threshold(mapper_1m17):
    """PR #22: normalized Tien et al. (2013) MaxASA RSA > 0.25 marks buried gatekeeper THR 766 buried."""
    sasa = mapper_1m17.calculate_sasa()
    assert len(sasa) > 10
    assert ("PRO", 770) in mapper_1m17.solvent_accessible
    assert ("THR", 766) not in mapper_1m17.solvent_accessible
