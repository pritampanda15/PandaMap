"""Tests for metalloprotein docking upgrades and MetalloMap (v4.14.0)."""
import os
import subprocess
import sys

import pytest

from pandamap import (
    HybridProtLigMapper,
    analyze_metal_coordination,
    draw_metallo_map,
    validate,
)
from pandamap.structure_io import _pdbqt_line_to_pdb, parse_pdbqt


# ---------------------------------------------------------------------------
# Fixtures: AutoDock4Zn PDBQT receptor (ATOM-record ZN + TZ pseudo-atoms +
# Na+ vs H-bond acceptor NA) and bidentate hydroxamate docked ligand PDBQT
# ---------------------------------------------------------------------------
RECEPTOR_PDBQT_AD4ZN = """\
ATOM      1  N   HIS A 180       8.000  10.000  10.000  1.00 20.00     0.000 N
ATOM      2  CA  HIS A 180       8.800  10.000  10.000  1.00 20.00     0.000 C
ATOM      3  ND1 HIS A 180      10.000  10.000  10.000  1.00 20.00    -0.300 NA
ATOM      4  N   ASP A 178      12.000  14.000  10.000  1.00 20.00     0.000 N
ATOM      5  OD2 ASP A 178      12.000  12.050  10.000  1.00 20.00    -0.600 OA
ATOM      6  OD1 ASP A 178      12.000  12.780  10.200  1.00 20.00    -0.600 OA
ATOM      7  N   ASP A 267      12.000   6.000  10.000  1.00 20.00     0.000 N
ATOM      8  OD2 ASP A 267      12.000   7.950  10.000  1.00 20.00    -0.600 OA
ATOM      9  OH  TYR A 306      15.500  12.700  10.000  1.00 20.00    -0.400 OA
ATOM     10  ZN  ZN  A 378      12.000  10.000  10.000  1.00 20.00     2.000 Zn
ATOM     11  TZ  ZN  A 378      13.400  10.000  10.000  1.00 20.00     0.000 TZ
HETATM   12  NA  NA  A 401      30.000  30.000  30.000  1.00 20.00     1.000 NA
END
"""

# Bidentate hydroxamate docked pose: O1 (1.96 A) and O2 (1.98 A) coordinate Zn,
# while covalently bonded bridge N1 sits at 2.48 A (< 50 deg from O1) and must
# NOT be double-counted as a 3rd tridentate donor.
LIGAND_PDBQT_HYDROXAMATE = """\
MODEL 1
REMARK VINA RESULT:     -8.7      0.000      0.000
ROOT
HETATM    1  O1  SHH L   1      13.600  11.150  10.000  1.00  0.00    -0.500 OA
HETATM    2  O2  SHH L   1      13.600   8.850  10.000  1.00  0.00    -0.500 OA
HETATM    3  N1  SHH L   1      14.350  10.550  10.000  1.00  0.00    -0.100 N
HETATM    4  C1  SHH L   1      14.400   9.350  10.000  1.00  0.00     0.300 C
HETATM    5  C2  SHH L   1      15.700   8.700  10.000  1.00  0.00     0.000 C
ENDROOT
TORSDOF 1
ENDMDL
"""

# CYP450 Heme + Type-II Imidazole Inhibitor complex (proximal Cys442 SG + HEM + KLN)
HEME_TYPE2_PDB = """\
ATOM      1  N   CYS A 442       0.000   0.000  -5.500  1.00 20.00           N
ATOM      2  CA  CYS A 442       0.000   0.000  -4.200  1.00 20.00           C
ATOM      3  CB  CYS A 442       0.000   0.000  -3.200  1.00 20.00           C
ATOM      4  SG  CYS A 442       0.000   0.000  -2.320  1.00 20.00           S
ATOM      5  NE  ARG A 212       3.200   0.000   6.000  1.00 20.00           N
ATOM      6  CZ  PHE A 304      -3.800   0.000   4.800  1.00 20.00           C
HETATM   10 FE   HEM A 500       0.000   0.000   0.000  1.00 15.00          FE
HETATM   11  NA  HEM A 500       2.000   0.000   0.000  1.00 15.00           N
HETATM   12  NB  HEM A 500       0.000   2.000   0.000  1.00 15.00           N
HETATM   13  NC  HEM A 500      -2.000   0.000   0.000  1.00 15.00           N
HETATM   14  ND  HEM A 500       0.000  -2.000   0.000  1.00 15.00           N
HETATM   15  C1A HEM A 500       2.800   1.100   0.000  1.00 15.00           C
HETATM   16  C2A HEM A 500       4.100   0.700   0.000  1.00 15.00           C
HETATM   17  C3A HEM A 500       4.100  -0.700   0.000  1.00 15.00           C
HETATM   18  C4A HEM A 500       2.800  -1.100   0.000  1.00 15.00           C
HETATM   19  C1B HEM A 500       1.100   2.800   0.000  1.00 15.00           C
HETATM   20  C4B HEM A 500      -1.100   2.800   0.000  1.00 15.00           C
HETATM   21  C1C HEM A 500      -2.800   1.100   0.000  1.00 15.00           C
HETATM   22  C4C HEM A 500      -2.800  -1.100   0.000  1.00 15.00           C
HETATM   23  C1D HEM A 500      -1.100  -2.800   0.000  1.00 15.00           C
HETATM   24  C4D HEM A 500       1.100  -2.800   0.000  1.00 15.00           C
HETATM   30  N2  KLN B   1       0.000   0.000   2.120  1.00 18.00           N
HETATM   31  C1  KLN B   1       1.080   0.000   2.920  1.00 18.00           C
HETATM   32  C2  KLN B   1      -1.080   0.000   2.920  1.00 18.00           C
HETATM   33  C3  KLN B   1       0.680   0.000   4.250  1.00 18.00           C
HETATM   34  C4  KLN B   1      -0.680   0.000   4.250  1.00 18.00           C
HETATM   35  O1  KLN B   1       1.600   0.000   5.300  1.00 18.00           O
END
"""

# CYP450 Heme + Type-I Substrate (no direct Fe donor, C-H at 4.1 A above Fe)
HEME_TYPE1_PDB = HEME_TYPE2_PDB.replace(
    "HETATM   30  N2  KLN B   1       0.000   0.000   2.120  1.00 18.00           N\n"
    "HETATM   31  C1  KLN B   1       1.080   0.000   2.920  1.00 18.00           C\n"
    "HETATM   32  C2  KLN B   1      -1.080   0.000   2.920  1.00 18.00           C\n"
    "HETATM   33  C3  KLN B   1       0.680   0.000   4.250  1.00 18.00           C\n"
    "HETATM   34  C4  KLN B   1      -0.680   0.000   4.250  1.00 18.00           C\n"
    "HETATM   35  O1  KLN B   1       1.600   0.000   5.300  1.00 18.00           O",
    "HETATM   30  C1  SUB B   1       0.400   0.000   4.100  1.00 18.00           C\n"
    "HETATM   31  C2  SUB B   1       1.800   0.000   4.500  1.00 18.00           C\n"
    "HETATM   32  C3  SUB B   1      -1.000   0.000   4.600  1.00 18.00           C\n"
    "HETATM   33  O1  SUB B   1       2.200   0.000   5.800  1.00 18.00           O",
)

NON_METALLO_PDB = """\
ATOM      1  N   ALA A  10       0.000   0.000   0.000  1.00 20.00           N
ATOM      2  CA  ALA A  10       1.450   0.000   0.000  1.00 20.00           C
ATOM      3  O   ALA A  10       2.000   1.200   0.000  1.00 20.00           O
HETATM    4  O1  LIG B   1       4.800   1.200   0.000  1.00 20.00           O
HETATM    5  C1  LIG B   1       6.000   1.200   0.000  1.00 20.00           C
END
"""


def test_pdbqt_strips_tz_and_disambiguates_na_ion(tmp_path):
    rec = tmp_path / "rec.pdbqt"
    rec.write_text(RECEPTOR_PDBQT_AD4ZN)
    converted = parse_pdbqt(str(rec))
    try:
        text = open(converted).read()
    finally:
        os.unlink(converted)

    assert " TZ " not in text
    # HIS ND1 (AD4 type NA) -> element N
    his_line = [ln for ln in text.splitlines() if "ND1 HIS" in ln][0]
    assert his_line[76:78].strip() == "N"
    # Sodium ion (resname NA, AD4 type NA) -> element NA
    na_line = [ln for ln in text.splitlines() if " NA  NA " in ln][0]
    assert na_line[76:78].strip() == "NA"
    # Direct helper check
    assert _pdbqt_line_to_pdb(
        "ATOM     11  TZ  ZN  A 378      13.400  10.000  10.000  1.00 20.00     0.000 TZ\n"
    ) is None


def test_separate_pdbqt_docking_detects_atom_record_zinc_and_bidentate_chelation(tmp_path):
    rec = tmp_path / "rec.pdbqt"
    lig = tmp_path / "lig.pdbqt"
    rec.write_text(RECEPTOR_PDBQT_AD4ZN)
    lig.write_text(LIGAND_PDBQT_HYDROXAMATE)

    mapper = HybridProtLigMapper(str(rec), ligand_file=str(lig))
    mapper.detect_interactions()

    # Both ATOM-record ZN and HETATM NA are discovered as metals; TZ was stripped
    metal_els = sorted(a.element.strip().upper() for a in mapper.metal_atoms)
    assert metal_els == ["NA", "ZN"]

    # Explicit ligand-metal bonds: O1 and O2 only (bridge N1 excluded!)
    lig_bond_names = sorted(b["ligand_atom"].get_name().strip() for b in mapper.ligand_metal_bonds)
    assert lig_bond_names == ["O1", "O2"]

    # Protein coordination: HIS180 ND1, ASP178 OD2, ASP267 OD2 (distant ASP178 OD1 excluded!)
    prot_coord = sorted(
        (c["protein_residue"].resname.strip(), c["protein_residue"].id[1],
         c["protein_atom"].get_name().strip())
        for c in mapper.interactions["metal_coordination"]
    )
    assert prot_coord == [("ASP", 178, "OD2"), ("ASP", 267, "OD2"), ("HIS", 180, "ND1")]

    # MetalloMap quantitative analysis
    analysis = analyze_metal_coordination(mapper)
    assert analysis["has_metal"] is True
    c = analysis["primary"]
    assert c["is_heme"] is False
    assert c["metal_element"] == "ZN"
    assert c["denticity"] == "Bidentate"
    assert c["geometry"]["cn"] == 5
    assert c["geometry"]["index_label"] == "Addison tau_5"
    assert 0.0 <= c["geometry"]["index_value"] <= 1.0
    assert c["geometry"]["rmsd_A"] is not None
    assert 60.0 < c["bite_angle"] < 90.0
    assert 1.5 < c["bvs"] < 2.8
    assert any(s["res_label"] == "Tyr306" for s in c["second_shell"])

    # Metal-chelating ligand O1/O2 must be recognized as satisfied in validation
    val = validate(mapper)
    unsat = {u["atom"] for u in val["unsatisfied_polar"]}
    assert "O1" not in unsat and "O2" not in unsat

    # Render metallo + modern + 3d without warnings/errors
    out_m = tmp_path / "zn_metallo.png"
    draw_metallo_map(mapper, output_file=str(out_m), dpi=120, interactive=True)
    assert out_m.exists() and out_m.stat().st_size > 10_000
    assert (tmp_path / "zn_metallo.html").exists()

    out_2d = tmp_path / "zn_modern.png"
    mapper.visualize(output_file=str(out_2d), style="modern", dpi=100)
    assert out_2d.exists() and out_2d.stat().st_size > 5_000

    out_3d = tmp_path / "zn_3d.png"
    mapper.visualize(output_file=str(out_3d), style="3d", dpi=100)
    assert out_3d.exists() and out_3d.stat().st_size > 5_000


def test_heme_auto_ligand_selection_and_type2_som_audit(tmp_path):
    pdb = tmp_path / "cyp_t2.pdb"
    pdb.write_text(HEME_TYPE2_PDB)

    # Without --ligand, HEM (15 atoms) must be deprioritized behind drug KLN (6 atoms)!
    mapper = HybridProtLigMapper(str(pdb))
    assert mapper.ligand_residue.resname.strip() == "KLN"
    mapper.detect_interactions()

    assert len(mapper.ligand_metal_bonds) == 1
    assert mapper.ligand_metal_bonds[0]["is_heme"] is True
    assert mapper.ligand_metal_bonds[0]["ligand_atom"].get_name().strip() == "N2"

    analysis = analyze_metal_coordination(mapper)
    assert analysis["has_metal"] is True
    c = analysis["primary"]
    assert c["is_heme"] is True
    assert c["geometry"]["cn"] == 6
    assert c["geometry"]["short_geom"] == "Octahedral"
    assert c["heme"]["cyp_mode"] == "TYPE-II INHIBITOR"
    assert c["heme"]["proximal"]["res_label"] == "Cys442"
    assert c["heme"]["axial_angle"] == pytest.approx(180.0, abs=1.0)
    # Closest distal C-H SoM excludes C1/C2 directly bonded to N2 -> picks C3/C4 (~4.30 A)
    assert c["heme"]["closest_ch_som"]["name"] in ("C3", "C4")

    out = tmp_path / "cyp_t2_metallo.png"
    draw_metallo_map(mapper, output_file=str(out), dpi=120, interactive=True)
    assert out.exists() and out.stat().st_size > 10_000
    assert (tmp_path / "cyp_t2_metallo.html").exists()


def test_heme_type1_substrate_classification(tmp_path):
    pdb = tmp_path / "cyp_t1.pdb"
    pdb.write_text(HEME_TYPE1_PDB)

    mapper = HybridProtLigMapper(str(pdb))
    assert mapper.ligand_residue.resname.strip() == "SUB"
    mapper.detect_interactions()

    analysis = analyze_metal_coordination(mapper)
    assert analysis["has_metal"] is True
    c = analysis["primary"]
    assert c["is_heme"] is True
    assert c["heme"]["cyp_mode"] == "TYPE-I SUBSTRATE"
    assert c["heme"]["closest_ch_som"]["name"] == "C1"
    assert c["heme"]["closest_ch_som"]["distance_fe"] == pytest.approx(4.12, abs=0.05)

    out = tmp_path / "cyp_t1_metallo.png"
    draw_metallo_map(mapper, output_file=str(out), dpi=120, interactive=False)
    assert out.exists() and out.stat().st_size > 8_000


def test_metallo_map_graceful_empty_state_and_cli(tmp_path):
    pdb = tmp_path / "apo.pdb"
    pdb.write_text(NON_METALLO_PDB)
    out = tmp_path / "apo_metallo.png"

    proc = subprocess.run(
        [sys.executable, "-m", "pandamap.cli", str(pdb),
         "--diagrams", "metallo", "-o", str(out), "--dpi", "90"],
        env={**os.environ, "PANDAMAP_NO_UPDATE_CHECK": "1", "MPLCONFIGDIR": "/tmp/pandamap_mpl"},
        capture_output=True, text=True, check=False,
    )
    assert proc.returncode == 0, proc.stderr
    assert out.exists() and out.stat().st_size > 5_000
