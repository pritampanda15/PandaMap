"""Tests for PandaMap v4.15.0 modality-specific Nature 183 mm diagrams:
  1. Covalent Warhead & Bürgi–Dunitz Geometry Audit (`--diagrams covalent`)
  2. PROTAC / Molecular Glue Ternary Interface Map (`--diagrams ternary`)
  3. AI-Folding Confidence & Hallucination Autopsy (`--diagrams confidence`)
  4. Apo-to-Holo Induced-Fit Pocket Morph (`--compare apo.pdb --morph`)
  5. FBDD Fragment Merging & Linker-Vector Blueprint (`--compare frag2.pdb --merge`)
"""
import os
import sys

import pytest

import pandamap
from pandamap import (
    HybridProtLigMapper,
    analyze_confidence_audit,
    analyze_covalent_warhead,
    analyze_fragment_merge,
    analyze_pocket_morph,
    analyze_ternary_interface,
    draw_confidence_map,
    draw_covalent_map,
    draw_fragment_merge,
    draw_pocket_morph,
    draw_ternary_map,
)
from pandamap.cli import main as cli_main

PDB_1M17 = os.path.join(os.path.dirname(__file__), "..", "example", "1m17.pdb")

# Synthetic covalent Cys12 acrylamide adduct + Lys16 oxyanion H-bond
COVALENT_ADDUCT_PDB = """\
ATOM      1  N   CYS A  12      -3.500  -1.500   0.000  1.00 20.00           N
ATOM      2  CA  CYS A  12      -2.700  -0.500   0.000  1.00 20.00           C
ATOM      3  CB  CYS A  12      -2.200  -1.400   0.800  1.00 20.00           C
ATOM      4  SG  CYS A  12      -1.650  -0.450   0.400  1.00 20.00           S
ATOM      5  NZ  LYS A  16       2.750  -4.400   0.000  1.00 20.00           N
HETATM   10  C1  COV B   1       0.000   0.000   0.000  1.00 18.00           C
HETATM   11  C2  COV B   1       1.450   0.350   0.000  1.00 18.00           C
HETATM   12  C3  COV B   1       2.650  -0.400   0.000  1.00 18.00           C
HETATM   13  O1  COV B   1       2.680  -1.620   0.000  1.00 18.00           O
HETATM   14  N1  COV B   1       3.820   0.250   0.000  1.00 18.00           N
END
"""

# Synthetic pre-covalent docked warhead (Cys SG 3.34 A from Michael beta-C at 107 deg)
PRECOVALENT_PDB = COVALENT_ADDUCT_PDB.replace(
    "ATOM      4  SG  CYS A  12      -1.650  -0.450   0.400",
    "ATOM      4  SG  CYS A  12      -1.700   2.880   0.000",
)

# Synthetic multi-chain PROTAC ternary complex: Chain A (POI) + Chain D (E3) + bridging ligand + direct A<->D PPI
TERNARY_PDB = """\
ATOM      1  N   GLU A 383      -1.500   3.500   0.000  1.00 20.00           N
ATOM      2  CA  GLU A 383      -1.200   2.500   0.000  1.00 20.00           C
ATOM      3  OE1 GLU A 383      -1.000   1.900   0.000  1.00 20.00           O
ATOM      4  N   ASN A 433      -5.500   0.000   0.000  1.00 20.00           N
ATOM      5  CA  ASN A 433      -4.800   0.000   0.000  1.00 20.00           C
ATOM      6  OD1 ASN A 433      -3.800   0.000   0.000  1.00 20.00           O
ATOM      7  N   ARG D 107       1.500   3.500   0.000  1.00 20.00           N
ATOM      8  CA  ARG D 107       1.400   2.500   0.000  1.00 20.00           C
ATOM      9  NH1 ARG D 107       1.800   1.900   0.000  1.00 20.00           N
ATOM     10  N   HIS D 110       5.500   0.000   0.000  1.00 20.00           N
ATOM     11  CA  HIS D 110       4.800   0.000   0.000  1.00 20.00           C
ATOM     12  NE2 HIS D 110       3.800   0.000   0.000  1.00 20.00           N
HETATM   20  N1  MZ1 D 301      -1.000   0.000   0.000  1.00 18.00           N
HETATM   21  C1  MZ1 D 301       0.000   0.000   0.000  1.00 18.00           C
HETATM   22  O1  MZ1 D 301       1.000   0.000   0.000  1.00 18.00           O
END
"""

# Synthetic Apo vs Holo structures (with a clear Asp10 side-chain flip & shift)
APO_PDB = """\
ATOM      1  N   ASP A  10       0.000   0.000   0.000  1.00 20.00           N
ATOM      2  CA  ASP A  10       1.450   0.000   0.000  1.00 20.00           C
ATOM      3  CB  ASP A  10       2.000   1.400   0.000  1.00 20.00           C
ATOM      4  CG  ASP A  10       3.500   1.400   0.000  1.00 20.00           C
ATOM      5  OD1 ASP A  10       4.100   2.450   0.000  1.00 20.00           O
ATOM      6  N   ALA A  11       6.000   0.000   0.000  1.00 20.00           N
ATOM      7  CA  ALA A  11       7.450   0.000   0.000  1.00 20.00           C
ATOM      8  N   GLY A  12       0.000   6.000   0.000  1.00 20.00           N
ATOM      9  CA  GLY A  12       1.450   6.000   0.000  1.00 20.00           C
ATOM     10  N   VAL A  13       6.000   6.000   0.000  1.00 20.00           N
ATOM     11  CA  VAL A  13       7.450   6.000   0.000  1.00 20.00           C
END
"""

HOLO_PDB = """\
ATOM      1  N   ASP A  10       0.000   0.000   0.000  1.00 20.00           N
ATOM      2  CA  ASP A  10       1.450   0.000   0.000  1.00 20.00           C
ATOM      3  CB  ASP A  10       2.000   1.400   0.000  1.00 20.00           C
ATOM      4  CG  ASP A  10       2.000   2.000   1.400  1.00 20.00           C
ATOM      5  OD1 ASP A  10       2.000   3.200   1.550  1.00 20.00           O
ATOM      6  N   ALA A  11       6.000   0.000   0.000  1.00 20.00           N
ATOM      7  CA  ALA A  11       7.450   0.000   0.000  1.00 20.00           C
ATOM      8  N   GLY A  12       0.000   6.000   0.000  1.00 20.00           N
ATOM      9  CA  GLY A  12       1.450   6.000   0.000  1.00 20.00           C
ATOM     10  N   VAL A  13       6.000   6.000   0.000  1.00 20.00           N
ATOM     11  CA  VAL A  13       7.450   6.000   0.000  1.00 20.00           C
HETATM   20  N1  LIG B   1       4.200   3.200   1.550  1.00 18.00           N
HETATM   21  C1  LIG B   1       5.500   3.200   1.550  1.00 18.00           C
HETATM   22  C2  LIG B   1       6.100   4.400   1.550  1.00 18.00           C
END
"""

# Synthetic fragment pair for FBDD merge & linker vector test (shifted by 10 A in Frag B to verify Kabsch alignment!)
FRAG_A_PDB = HOLO_PDB
FRAG_B_PDB = """\
ATOM      1  N   ASP A  10      10.000   0.000   0.000  1.00 20.00           N
ATOM      2  CA  ASP A  10      11.450   0.000   0.000  1.00 20.00           C
ATOM      3  CB  ASP A  10      12.000   1.400   0.000  1.00 20.00           C
ATOM      4  CG  ASP A  10      12.000   2.000   1.400  1.00 20.00           C
ATOM      5  OD1 ASP A  10      12.000   3.200   1.550  1.00 20.00           O
ATOM      6  N   ALA A  11      16.000   0.000   0.000  1.00 20.00           N
ATOM      7  CA  ALA A  11      17.450   0.000   0.000  1.00 20.00           C
ATOM      8  N   GLY A  12      10.000   6.000   0.000  1.00 20.00           N
ATOM      9  CA  GLY A  12      11.450   6.000   0.000  1.00 20.00           C
ATOM     10  N   VAL A  13      16.000   6.000   0.000  1.00 20.00           N
ATOM     11  CA  VAL A  13      17.450   6.000   0.000  1.00 20.00           C
HETATM   20  C1  FRB B   1      16.100   4.900   1.550  1.00 18.00           C
HETATM   21  C2  FRB B   1      17.300   5.600   1.550  1.00 18.00           C
HETATM   22  O1  FRB B   1      18.500   5.000   1.550  1.00 18.00           O
END
"""


def test_covalent_adduct_and_precovalent_warhead(tmp_path):
    p_add = tmp_path / "adduct.pdb"
    p_add.write_text(COVALENT_ADDUCT_PDB)
    m_add = HybridProtLigMapper(str(p_add), ligand_resname="COV")
    info = analyze_covalent_warhead(m_add)
    assert info["has_warhead"] is True
    assert info["is_adduct"] is True
    assert info["nucleophile_residue"] == "Cys12"
    assert info["electrophile_atom"] == "C1"
    assert info["distance_A"] < 2.0
    assert info["oxyanion_stabilizers"] and info["oxyanion_stabilizers"][0]["residue"] == "Lys16"

    out = tmp_path / "cov_adduct.png"
    draw_covalent_map(m_add, str(out), dpi=90, interactive=True)
    assert out.is_file() and out.stat().st_size > 8_000
    assert (tmp_path / "cov_adduct.html").is_file()

    p_pre = tmp_path / "precov.pdb"
    p_pre.write_text(PRECOVALENT_PDB)
    m_pre = HybridProtLigMapper(str(p_pre), ligand_resname="COV")
    info_pre = analyze_covalent_warhead(m_pre)
    assert info_pre["has_warhead"] is True
    assert info_pre["is_adduct"] is False
    assert info_pre["electrophile_atom"] == "C1"
    assert 3.0 <= info_pre["distance_A"] <= 3.8
    assert 100.0 <= info_pre["attack_angle"] <= 115.0


def test_ternary_interface_and_single_chain_fallback(tmp_path):
    p_ter = tmp_path / "ternary.pdb"
    p_ter.write_text(TERNARY_PDB)
    m_ter = HybridProtLigMapper(str(p_ter), ligand_resname="MZ1")
    info = analyze_ternary_interface(m_ter)
    assert info["is_ternary"] is True
    assert {info["chain1"], info["chain2"]} == {"A", "D"}
    assert info["n_ppi_total"] >= 1
    assert info["n_ppi_polar"] >= 1
    assert any(p["res1"] == "Glu383" and p["res2"] == "Arg107" for p in info["ppi_pairs"])

    out = tmp_path / "ternary.png"
    draw_ternary_map(m_ter, str(out), dpi=90, interactive=True)
    assert out.is_file() and out.stat().st_size > 8_000
    assert (tmp_path / "ternary.html").is_file()

    # Single-chain complex renders clean diagnostic notice without raising
    m_single = HybridProtLigMapper(PDB_1M17, ligand_resname="AQ4")
    out_s = tmp_path / "single_ternary.png"
    draw_ternary_map(m_single, str(out_s), dpi=72, interactive=False)
    assert out_s.is_file() and out_s.stat().st_size > 4_000


def test_confidence_autopsy_ai_and_bfactor_fallback(tmp_path):
    m = HybridProtLigMapper(PDB_1M17, ligand_resname="AQ4")
    m.detect_interactions()

    # 1. Crystallographic B-factor fallback (no AF3 JSON supplied)
    info_b = analyze_confidence_audit(m)
    assert info_b["has_ai_confidence"] is False
    assert len(info_b["residues"]) > 0
    assert info_b["pae_matrix"].shape[0] == len(info_b["residues"])

    # 2. Explicit AF3 / Boltz confidence payload
    conf = {
        "source": "AlphaFold 3",
        "iptm": 0.88,
        "ptm": 0.91,
        "residue_plddt": {("MET", 769, "A"): 95.0, ("LEU", 694, "A"): 72.0},
        "residue_pae": {("MET", 769, "A"): 3.4, ("LEU", 694, "A"): 9.8},
    }
    info_ai = analyze_confidence_audit(m, confidence=conf)
    assert info_ai["has_ai_confidence"] is True
    assert info_ai["iptm"] == 0.88

    out = tmp_path / "conf_af3.png"
    draw_confidence_map(m, str(out), dpi=90, confidence=conf, interactive=True)
    assert out.is_file() and out.stat().st_size > 8_000
    assert (tmp_path / "conf_af3.html").is_file()


def test_pocket_morph_accepts_ligand_free_apo_pdb(tmp_path):
    p_apo = tmp_path / "apo.pdb"
    p_holo = tmp_path / "holo.pdb"
    p_apo.write_text(APO_PDB)
    p_holo.write_text(HOLO_PDB)

    m_holo = HybridProtLigMapper(str(p_holo), ligand_resname="LIG")
    info = analyze_pocket_morph(m_holo, str(p_apo))
    assert info["pocket_rmsd_A"] == pytest.approx(0.0, abs=0.05)
    assert info["max_shift"]["label"] == "Asp10"
    assert info["max_shift"]["d_sc"] > 2.0
    assert info["n_rotamer_flips"] >= 1

    out = tmp_path / "morph.png"
    draw_pocket_morph(m_holo, str(p_apo), str(out), dpi=90, interactive=True)
    assert out.is_file() and out.stat().st_size > 8_000
    assert (tmp_path / "morph.html").is_file()


def test_fragment_merge_aligns_and_finds_merge_and_linkers(tmp_path):
    p_a = tmp_path / "fragA.pdb"
    p_b = tmp_path / "fragB.pdb"
    p_a.write_text(FRAG_A_PDB)
    p_b.write_text(FRAG_B_PDB)

    m_a = HybridProtLigMapper(str(p_a), ligand_resname="LIG")
    m_b = HybridProtLigMapper(str(p_b), ligand_resname="FRB")
    info = analyze_fragment_merge(m_a, m_b)
    # After 10 A Kabsch translation, C2(6.1,4.4) and C1(6.1,4.9) are 0.50 A apart!
    assert info["min_fragment_distance_A"] == pytest.approx(0.50, abs=0.05)
    assert len(info["merge_pairs"]) >= 1
    assert len(info["linker_vectors"]) >= 1

    out = tmp_path / "merge.png"
    draw_fragment_merge(m_a, m_b, str(out), dpi=90, interactive=True)
    assert out.is_file() and out.stat().st_size > 8_000
    assert (tmp_path / "merge.html").is_file()


def test_cli_v4150_flags_and_errors(tmp_path, monkeypatch):
    p_apo = tmp_path / "apo.pdb"
    p_holo = tmp_path / "holo.pdb"
    p_frb = tmp_path / "frb.pdb"
    p_apo.write_text(APO_PDB)
    p_holo.write_text(HOLO_PDB)
    p_frb.write_text(FRAG_B_PDB)

    out_dir = tmp_path / "cli_out"
    # 1. --diagrams covalent ternary confidence + --compare apo.pdb --morph
    monkeypatch.setattr(
        sys, "argv",
        [
            "pandamap", str(p_holo), "--ligand", "LIG",
            "--diagrams", "covalent", "ternary", "confidence",
            "--compare", str(p_apo), "--morph",
            "--outdir", str(out_dir), "--dpi", "72", "--quiet",
        ],
    )
    assert cli_main() == 0
    assert (out_dir / "holo_interactions.png").is_file()
    assert (out_dir / "holo_interactions_ternary.png").is_file()
    assert (out_dir / "holo_interactions_confidence.png").is_file()
    assert (out_dir / "holo_vs_apo_morph.png").is_file()

    # 2. --compare fragB.pdb --merge (auto-detects FRB without failing on --ligand LIG)
    monkeypatch.setattr(
        sys, "argv",
        [
            "pandamap", str(p_holo), "--ligand", "LIG",
            "--diagrams", "none",
            "--compare", str(p_frb), "--merge",
            "--outdir", str(out_dir), "--dpi", "72", "--quiet",
        ],
    )
    assert cli_main() == 0
    assert (out_dir / "holo_vs_frb_merge.png").is_file()

    # 3. --morph and --merge without --compare fail cleanly with code 1
    monkeypatch.setattr(sys, "argv", ["pandamap", str(p_holo), "--morph", "--diagrams", "none"])
    assert cli_main() == 1
    monkeypatch.setattr(sys, "argv", ["pandamap", str(p_holo), "--merge", "--diagrams", "none"])
    assert cli_main() == 1
