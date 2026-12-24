"""
Tests for ligand formal charge & protonation perception, multi-format parsing
(PDB cols 79-80, mmCIF pdbx_formal_charge, SDF V2000/V3000, MOL2 Sybyl N.4 /
O.co2), explicit-hydrogen perception, physiological pH --protonate / --ph,
--charge overrides, --smiles formal charge transfer, ionic / cation-pi
interaction detection, and charged label rendering across diagrams.
"""
import json
import os
import subprocess
import sys
import warnings

import numpy as np
import pytest

from pandamap import (
    HybridProtLigMapper,
    atom_display_label,
    format_atom_charge_label,
    parse_charge_overrides,
)


# ---------------------------------------------------------------------------
# Minimal realistic synthetic Maprotiline-like secondary aliphatic amine +
# ASP carboxylate + PHE aromatic ring binding pocket fixture builders
# ---------------------------------------------------------------------------

def _receptor_lines():
    """Minimal ASP 46 carboxylate + PHE 43 aromatic ring pocket."""
    return [
        # ASP 46 (carboxylate OD1/OD2 ~ 3.2 A from ligand N1 at (0, 0, 0))
        "ATOM      1  N   ASP A  46       0.000   5.800   0.000  1.00 20.00           N  \n",
        "ATOM      2  CA  ASP A  46       0.000   4.800   1.050  1.00 20.00           C  \n",
        "ATOM      3  CB  ASP A  46       0.000   3.800   0.000  1.00 20.00           C  \n",
        "ATOM      4  CG  ASP A  46       0.000   3.100  -0.400  1.00 20.00           C  \n",
        "ATOM      5  OD1 ASP A  46       1.050   2.800  -0.300  1.00 20.00           O  \n",
        "ATOM      6  OD2 ASP A  46      -1.050   2.800  -0.300  1.00 20.00           O  \n",
        # PHE 43 aromatic ring ~ 3.8 A below ligand N1 at (0, 0, 0)
        "ATOM      7  CG  PHE A  43       0.000   0.000  -3.800  1.00 20.00           C  \n",
        "ATOM      8  CD1 PHE A  43       1.200   0.000  -4.500  1.00 20.00           C  \n",
        "ATOM      9  CE1 PHE A  43       1.200   0.000  -5.900  1.00 20.00           C  \n",
        "ATOM     10  CZ  PHE A  43       0.000   0.000  -6.600  1.00 20.00           C  \n",
        "ATOM     11  CE2 PHE A  43      -1.200   0.000  -5.900  1.00 20.00           C  \n",
        "ATOM     12  CD2 PHE A  43      -1.200   0.000  -4.500  1.00 20.00           C  \n",
        # LYS 99 (positive NZ near (8.5, 3.0, 0.0) for testing carboxylate O-)
        "ATOM     13  CE  LYS A  99       8.500   4.400   0.000  1.00 20.00           C  \n",
        "ATOM     14  NZ  LYS A  99       8.500   3.000   0.000  1.00 20.00           N  \n",
        "TER\n",
    ]


def _secondary_amine_coords():
    """
    N-methylpropylamine tail representing Maprotiline's basic secondary amine:
      C1(methyl) - N1 - C2 - C3 - C4
    N1 is at (0, 0, 0); C1 at (-1.47, 0, 0); C2 at (1.47, 0, 0).
    """
    return [
        ("C1", "C", (-1.47,  0.00, 0.00)),
        ("N1", "N", ( 0.00,  0.00, 0.00)),
        ("C2", "C", ( 1.47,  0.00, 0.00)),
        ("C3", "C", ( 2.20, -1.25, 0.00)),
        ("C4", "C", ( 3.70, -1.25, 0.00)),
    ]


def _write_pdb(path, lig_atoms, charges=None, explicit_h=None):
    charges = charges or {}
    lines = _receptor_lines()
    serial = 100
    for name, el, (x, y, z) in lig_atoms:
        chg_tok = charges.get(name, "  ")
        lines.append(
            f"HETATM{serial:5d} {name:>4s} MAP L 900    {x:8.3f}{y:8.3f}{z:8.3f}"
            f"  1.00 20.00          {el:>2s}{chg_tok:>2s}\n"
        )
        serial += 1
    for name, (x, y, z) in (explicit_h or ()):
        lines.append(
            f"HETATM{serial:5d} {name:>4s} MAP L 900    {x:8.3f}{y:8.3f}{z:8.3f}"
            f"  1.00 20.00           H  \n"
        )
        serial += 1
    lines.append("END\n")
    path.write_text("".join(lines), encoding="utf-8")
    return str(path)


# ---------------------------------------------------------------------------
# 1. Unit tests for label formatting & override parsing
# ---------------------------------------------------------------------------

def test_format_atom_charge_labels():
    assert format_atom_charge_label("N", 0, 0) == ("N", "N", "N")
    plain, mpl, html = format_atom_charge_label("N", 1, 2)
    assert plain == "NH2+"
    assert mpl == r"$\mathbf{NH_{2}^{+}}$"
    assert html == "NH<sub>2</sub><sup>+</sup>"

    plain3, mpl3, _ = format_atom_charge_label("N", 1, 3)
    assert plain3 == "NH3+"
    assert mpl3 == r"$\mathbf{NH_{3}^{+}}$"

    plain1, mpl1, _ = format_atom_charge_label("N", 1, 1)
    assert plain1 == "NH+"
    assert mpl1 == r"$\mathbf{NH^{+}}$"

    plain0, mpl0, _ = format_atom_charge_label("N", 1, 0)
    assert plain0 == "N+"
    assert mpl0 == r"$\mathbf{N^{+}}$"

    plain_o, mpl_o, html_o = format_atom_charge_label("O", -1, 0)
    assert plain_o == "O-"
    assert mpl_o == r"$\mathbf{O^{-}}$"
    assert html_o == "O<sup>&minus;</sup>"


def test_parse_charge_overrides():
    assert parse_charge_overrides(["N1:+1", "O2:-1"]) == [("N1", 1), ("O2", -1)]
    assert parse_charge_overrides("N:1+,O3=-,C4:0") == [("N", 1), ("O3", -1), ("C4", 0)]
    assert parse_charge_overrides({"n1": "+1"}) == [("N1", 1)]
    with pytest.raises(ValueError):
        parse_charge_overrides(["bad_spec"])


# ---------------------------------------------------------------------------
# 2. Explicit formal charge parsing across PDB, mmCIF, SDF (V2000/V3000), MOL2
# ---------------------------------------------------------------------------

def test_pdb_explicit_formal_charge_cols_79_80(tmp_path):
    pdb = _write_pdb(tmp_path / "map_pdb_chg.pdb", _secondary_amine_coords(), charges={"N1": "1+"})
    mapper = HybridProtLigMapper(pdb, ligand_resname="MAP")
    mapper.detect_interactions()
    n1 = [a for a in mapper.ligand_atoms if a.get_name().strip() == "N1"][0]
    info = mapper.ligand_charges[id(n1)]
    assert info["charge"] == 1
    assert info["h_count"] == 2
    assert info["plain_label"] == "NH2+"
    assert info["source"] == "file_charge"
    assert mapper._is_ligand_cation(n1)
    assert len(mapper.interactions["ionic"]) >= 1
    assert len(mapper.interactions["cation_pi"]) >= 1


def test_mmcif_explicit_formal_charge(tmp_path):
    cif_path = tmp_path / "map_chg.cif"
    cif_text = """data_MAPTEST
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 1 C CG . ASP A 1 46 ? 0.000 3.100 -0.400 1.00 20.00 ? 46 ASP A CG 1
ATOM 2 O OD1 . ASP A 1 46 ? 1.050 2.800 -0.300 1.00 20.00 ? 46 ASP A OD1 1
ATOM 3 O OD2 . ASP A 1 46 ? -1.050 2.800 -0.300 1.00 20.00 -1 46 ASP A OD2 1
HETATM 4 C C1 . MAP L 2 . ? -1.470 0.000 0.000 1.00 20.00 0 900 MAP L C1 1
HETATM 5 N N1 . MAP L 2 . ? 0.000 0.000 0.000 1.00 20.00 1 900 MAP L N1 1
HETATM 6 C C2 . MAP L 2 . ? 1.470 0.000 0.000 1.00 20.00 0 900 MAP L C2 1
"""
    cif_path.write_text(cif_text, encoding="utf-8")
    mapper = HybridProtLigMapper(str(cif_path), ligand_resname="MAP")
    mapper.detect_interactions()
    n1 = [a for a in mapper.ligand_atoms if a.get_name().strip() == "N1"][0]
    assert mapper.ligand_charges[id(n1)]["plain_label"] == "NH2+"
    assert mapper.ligand_charges[id(n1)]["source"] == "file_charge"
    assert len(mapper.interactions["ionic"]) >= 1


def test_sdf_v2000_m_chg_and_v3000_chg(tmp_path):
    rec = tmp_path / "rec.pdb"
    rec.write_text("".join(_receptor_lines()) + "END\n", encoding="utf-8")

    # V2000 SDF with M  CHG  1   2   1
    sdf_v2000 = tmp_path / "map_v2000.sdf"
    sdf_v2000.write_text(
        "MAP\n  PandaMap\n\n"
        "  3  2  0  0  0  0  0  0  0  0999 V2000\n"
        "   -1.4700    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    0.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    1.4700    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "  1  2  1  0\n"
        "  2  3  1  0\n"
        "M  CHG  1   2   1\n"
        "M  END\n$$$$\n",
        encoding="utf-8",
    )
    m2 = HybridProtLigMapper(str(rec), ligand_file=str(sdf_v2000))
    m2.detect_interactions()
    n_atom = [a for a in m2.ligand_atoms if a.element.strip().upper() == "N"][0]
    assert m2.ligand_charges[id(n_atom)]["plain_label"] == "NH2+"
    assert m2.ligand_charges[id(n_atom)]["source"] == "file_charge"
    assert len(m2.interactions["ionic"]) >= 1

    # V3000 SDF with CHG=1
    sdf_v3000 = tmp_path / "map_v3000.sdf"
    sdf_v3000.write_text(
        "MAP\n  PandaMap\n\n"
        "  0  0  0     0  0            999 V3000\n"
        "M  V30 BEGIN CTAB\n"
        "M  V30 COUNTS 3 2 0 0 0\n"
        "M  V30 BEGIN ATOM\n"
        "M  V30 1 C -1.47 0.00 0.00 0\n"
        "M  V30 2 N 0.00 0.00 0.00 0 CHG=1\n"
        "M  V30 3 C 1.47 0.00 0.00 0\n"
        "M  V30 END ATOM\n"
        "M  V30 BEGIN BOND\n"
        "M  V30 1 1 1 2\n"
        "M  V30 2 1 2 3\n"
        "M  V30 END BOND\n"
        "M  V30 END CTAB\n"
        "M  END\n$$$$\n",
        encoding="utf-8",
    )
    m3 = HybridProtLigMapper(str(rec), ligand_file=str(sdf_v3000))
    n_atom3 = [a for a in m3.ligand_atoms if a.element.strip().upper() == "N"][0]
    assert m3.ligand_charges[id(n_atom3)]["plain_label"] == "NH2+"
    assert m3.ligand_charges[id(n_atom3)]["source"] == "file_charge"


def test_mol2_sybyl_n4_and_oco2(tmp_path):
    rec = tmp_path / "rec.pdb"
    rec.write_text("".join(_receptor_lines()) + "END\n", encoding="utf-8")

    mol2 = tmp_path / "zwitter.mol2"
    mol2.write_text(
        "@<TRIPOS>MOLECULE\nMAP\n 6 5 1 0 0\nSMALL\nUSER_CHARGES\n\n"
        "@<TRIPOS>ATOM\n"
        "  1 C1 -1.4700 0.0000 0.0000 C.3 1 MAP 0.000\n"
        "  2 N1  0.0000 0.0000 0.0000 N.4 1 MAP 1.000\n"
        "  3 C2  1.4700 0.0000 0.0000 C.3 1 MAP 0.000\n"
        "  4 C3  2.9500 0.0000 0.0000 C.2 1 MAP 0.000\n"
        "  5 O1  3.5800 1.0600 0.0000 O.co2 1 MAP -0.500\n"
        "  6 O2  3.6200 -1.0900 0.0000 O.co2 1 MAP -0.500\n"
        "@<TRIPOS>BOND\n"
        "  1 1 2 1\n  2 2 3 1\n  3 3 4 1\n  4 4 5 ar\n  5 4 6 ar\n",
        encoding="utf-8",
    )
    m = HybridProtLigMapper(str(rec), ligand_file=str(mol2))
    labels = {v["atom_name"]: v["plain_label"] for v in m.ligand_charges.values()}
    assert labels["N1"] == "NH2+"
    assert "O-" in labels.values()


# ---------------------------------------------------------------------------
# 3. Explicit-H protonation detection (no --protonate needed!)
# ---------------------------------------------------------------------------

def test_explicit_hydrogens_detect_nh2_plus(tmp_path):
    # Two hydrogens bonded to N1 -> 2 C + 2 H = 4-coordinate NH2+
    pdb = _write_pdb(
        tmp_path / "map_explicit_h.pdb",
        _secondary_amine_coords(),
        explicit_h=[
            ("HN1", (0.00,  0.82,  0.58)),
            ("HN2", (0.00, -0.82,  0.58)),
        ],
    )
    mapper = HybridProtLigMapper(pdb, ligand_resname="MAP")
    mapper.detect_interactions()
    n1 = [a for a in mapper.ligand_atoms if a.get_name().strip() == "N1"][0]
    info = mapper.ligand_charges[id(n1)]
    assert info["charge"] == 1
    assert info["h_count"] == 2
    assert info["plain_label"] == "NH2+"
    assert info["source"] == "explicit_h"
    assert len(mapper.interactions["ionic"]) >= 1
    assert len(mapper.interactions["cation_pi"]) >= 1


# ---------------------------------------------------------------------------
# 4. Physiological pH --protonate / --ph & --charge overrides & --smiles
# ---------------------------------------------------------------------------

def test_protonate_flag_on_heavy_only_maprotiline_and_neutral_default(tmp_path):
    pdb = _write_pdb(tmp_path / "map_heavy.pdb", _secondary_amine_coords())

    # Default (backwards-compatible): no inferred charge on heavy-atom-only PDB
    m_def = HybridProtLigMapper(pdb, ligand_resname="MAP")
    m_def.detect_interactions()
    assert m_def.ligand_charges == {}
    assert len(m_def.interactions["ionic"]) == 0

    # With protonate=True (pH 7.4): Maprotiline secondary aliphatic amine -> NH2+
    m_p = HybridProtLigMapper(pdb, ligand_resname="MAP", protonate=True, ph=7.4)
    m_p.detect_interactions()
    n1 = [a for a in m_p.ligand_atoms if a.get_name().strip() == "N1"][0]
    assert m_p.ligand_charges[id(n1)]["plain_label"] == "NH2+"
    assert m_p.ligand_charges[id(n1)]["source"] == "ph_protonation"
    assert len(m_p.interactions["ionic"]) >= 1
    assert len(m_p.interactions["cation_pi"]) >= 1

    # High pH (11.0): aliphatic amine stays neutral
    m_hi = HybridProtLigMapper(pdb, ligand_resname="MAP", protonate=True, ph=11.0)
    assert m_hi.ligand_charges == {}

    # Explicit --charge override: force +1 without --protonate, or force 0 over --protonate
    m_ov = HybridProtLigMapper(pdb, ligand_resname="MAP", charge_overrides=["N1:+1"])
    n1_ov = [a for a in m_ov.ligand_atoms if a.get_name().strip() == "N1"][0]
    assert m_ov.ligand_charges[id(n1_ov)]["plain_label"] == "NH2+"
    assert m_ov.ligand_charges[id(n1_ov)]["source"] == "override"

    m_zero = HybridProtLigMapper(pdb, ligand_resname="MAP", protonate=True, charge_overrides=["N1:0"])
    m_zero.detect_interactions()
    assert m_zero.ligand_charges == {}
    assert len(m_zero.interactions["ionic"]) == 0


def test_protonate_does_not_protonate_amide_or_erlotinib(tmp_path):
    # Amide N bonded to C=O (1.23 A) must stay neutral under --protonate
    amide_atoms = [
        ("C1", "C", (-1.47, 0.00, 0.00)),
        ("N1", "N", ( 0.00, 0.00, 0.00)),
        ("C2", "C", ( 1.33, 0.00, 0.00)),
        ("O1", "O", ( 1.95, 1.07, 0.00)),  # C2-O1 = 1.236 A (double bond)
        ("C3", "C", ( 2.05,-1.30, 0.00)),
    ]
    pdb = _write_pdb(tmp_path / "amide.pdb", amide_atoms)
    m = HybridProtLigMapper(pdb, ligand_resname="MAP", protonate=True, ph=7.4)
    assert m.ligand_charges == {}

    # Real crystal structure 1M17 (Erlotinib AQ4: quinazoline + diarylamine) stays neutral!
    sample_1m17 = os.path.join(os.path.dirname(__file__), "..", "examples", "1m17.pdb")
    if os.path.exists(sample_1m17):
        m_erl = HybridProtLigMapper(sample_1m17, ligand_resname="AQ4", protonate=True, ph=7.4)
        assert m_erl.ligand_charges == {}


def test_smiles_transfers_formal_charge_to_all_diagrams(tmp_path):
    pytest.importorskip("rdkit")
    pdb = _write_pdb(tmp_path / "map_smi.pdb", _secondary_amine_coords())
    mapper = HybridProtLigMapper(pdb, ligand_resname="MAP", smiles="C[NH2+]CCC")
    mapper.detect_interactions()
    n1 = [a for a in mapper.ligand_atoms if a.get_name().strip() == "N1"][0]
    assert mapper.ligand_charges[id(n1)]["plain_label"] == "NH2+"
    assert mapper.ligand_charges[id(n1)]["source"] == "smiles"
    assert atom_display_label(n1, mapper.ligand_charges, fmt="mpl") == (r"$\mathbf{NH_{2}^{+}}$", True)
    assert len(mapper.interactions["ionic"]) >= 1


# ---------------------------------------------------------------------------
# 5. End-to-end rendering (zero missing-glyph warnings) + JSON + Report + CLI
# ---------------------------------------------------------------------------

def test_render_all_core_diagrams_and_cli_protonate(tmp_path):
    pdb = _write_pdb(tmp_path / "map_cli.pdb", _secondary_amine_coords())
    out_png = tmp_path / "map_out.png"
    out_json = tmp_path / "map_out.json"
    out_rep = tmp_path / "map_out_report.txt"

    with warnings.catch_warnings(record=True) as wlist:
        warnings.simplefilter("always")
        mapper = HybridProtLigMapper(pdb, ligand_resname="MAP", protonate=True, ph=7.4)
        diagrams = ["modern", "pharmacophore", "classic", "3d", "contour"]
        try:
            import rdkit  # noqa: F401
            diagrams.append("rdkit")
        except ImportError:
            pass
        mapper.run_analysis(
            output_file=str(out_png),
            diagrams=diagrams,
            generate_report=True,
            report_file=str(out_rep),
            dpi=120,
            interactive=False,
        )
        mapper.export_interactions_json(str(out_json))

    glyph_warnings = [
        str(w.message) for w in wlist
        if "missing from" in str(w.message).lower() or "glyph" in str(w.message).lower()
    ]
    assert glyph_warnings == [], f"Unexpected missing-glyph warnings: {glyph_warnings}"

    for style, path in mapper.diagram_files.items():
        assert os.path.exists(path) and os.path.getsize(path) > 1000, f"Failed {style}"

    data = json.loads(out_json.read_text(encoding="utf-8"))
    assert data["ligand"]["net_charge"] == 1
    assert data["ligand"]["formal_charges"][0]["label"] == "NH2+"
    assert "NH2+" in out_rep.read_text(encoding="utf-8")

    # CLI smoke test with --protonate and --charge
    cli_dir = tmp_path / "cli_out"
    env = dict(os.environ, PANDAMAP_NO_UPDATE_CHECK="1", MPLCONFIGDIR="/tmp/pandamap_mpl")
    proc = subprocess.run(
        [
            sys.executable, "-m", "pandamap.cli",
            pdb, "--ligand", "MAP", "--protonate",
            "--diagrams", "modern", "pharmacophore",
            "--outdir", str(cli_dir), "--json", "--dpi", "100",
        ],
        capture_output=True, text=True, env=env, check=False,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    cli_json = json.loads((cli_dir / "map_cli_interactions.json").read_text(encoding="utf-8"))
    assert cli_json["ligand"]["net_charge"] == 1
    assert cli_json["ligand"]["formal_charges"][0]["label"] == "NH2+"


def test_formal_charge_aware_electrostatics_in_energy_and_esp(tmp_path):
    """Protonated NH2+ next to ASP carboxylate must gain favorable electrostatics and positive charge."""
    from pandamap import attribute_energies, compute_electrostatic_complementarity

    pdb = _write_pdb(tmp_path / "map_elec.pdb", _secondary_amine_coords())

    m_neu = HybridProtLigMapper(pdb, ligand_resname="MAP", protonate=False)
    m_neu.detect_interactions()
    e_neu = attribute_energies(m_neu)
    esp_neu = compute_electrostatic_complementarity(m_neu)

    m_prot = HybridProtLigMapper(pdb, ligand_resname="MAP", protonate=True, ph=7.4)
    m_prot.detect_interactions()
    e_prot = attribute_energies(m_prot)
    esp_prot = compute_electrostatic_complementarity(m_prot)

    # Exact charge conservation: neutral sums to 0, protonated sums to +1.0
    assert sum(a["charge"] for a in e_neu["atoms"]) == pytest.approx(0.0, abs=1e-5)
    assert sum(a["charge"] for a in e_prot["atoms"]) == pytest.approx(1.0, abs=1e-5)

    # N1 partial charge flips from negative (neutral amine) to positive (protonated NH2+)
    n_neu = [a for a in e_neu["atoms"] if a["name"] == "N1"][0]
    n_prot = [a for a in e_prot["atoms"] if a["name"] == "N1"][0]
    assert n_neu["charge"] < 0.0
    assert n_prot["charge"] > 0.20

    # Electrostatic attraction to ASP 46 becomes significantly more favorable when protonated
    asp_neu = [r for r in e_neu["residues"] if r["label"].startswith("ASP")][0]
    asp_prot = [r for r in e_prot["residues"] if r["label"].startswith("ASP")][0]
    assert asp_prot["elec"] < asp_neu["elec"] - 0.3

    # ESP map reflects positive charge on N1 and improved complementarity with ASP 46
    n_esp_neu = [a for a in esp_neu["atoms"] if a["name"] == "N1"][0]
    n_esp_prot = [a for a in esp_prot["atoms"] if a["name"] == "N1"][0]
    assert n_esp_prot["charge"] > 0.20
    assert n_esp_prot["ec"] > n_esp_neu["ec"]

