"""Validity checks on a detected interaction pattern (``pandamap.validation``)."""
import textwrap

import pytest

from pandamap import HybridProtLigMapper
from pandamap.validation import (HBOND_FLOOR, METAL_FLOOR, burial, clashes, contact_limit,
                                 ligand_order, radius_of, unsatisfied_polar, validate)


def _pdb(tmp_path, name, body, header=""):
    path = tmp_path / name
    path.write_text(header + textwrap.dedent(body).strip() + "\nEND\n")
    return str(path)


def _mapper(tmp_path, name, body, header="", ligand="LIG"):
    mapper = HybridProtLigMapper(_pdb(tmp_path, name, body, header), ligand_resname=ligand)
    mapper.detect_interactions()
    return mapper


# A threonine hydroxyl 2.93 A from a ligand oxygen: a hydrogen bond, nothing else.
HBOND = """
ATOM      1  N   THR A 113      10.000  10.000  10.000  1.00 20.00           N
ATOM      2  CA  THR A 113      11.000  10.000  10.000  1.00 20.00           C
ATOM      3  CB  THR A 113      11.500  11.000  10.000  1.00 20.00           C
ATOM      4  OG1 THR A 113      12.000  12.000  10.000  1.00 20.00           O
HETATM    5  O1  LIG B   1      14.900  12.400  10.000  1.00 20.00           O
HETATM    6  C1  LIG B   1      16.320  12.600  10.000  1.00 20.00           C
HETATM    7  C2  LIG B   1      17.800  12.800  10.000  1.00 20.00           C
"""


def test_hydrogen_bond_is_not_reported_as_a_clash(tmp_path):
    """A hydrogen bond sits well inside the van der Waals sum - that is what it
    is - so polar pairs are judged against a floor no real one reaches."""
    mapper = _mapper(tmp_path, "hb.pdb", HBOND)
    assert mapper.interactions["hydrogen_bonds"]
    hits, closest = clashes(mapper)
    assert hits == []
    assert closest == pytest.approx(2.93, abs=0.01)
    check = next(c for c in validate(mapper)["checks"] if c["name"] == "Clashes")
    assert check["status"] == "ok" and "2.93 Å" in check["detail"]


def test_real_clash_between_carbons_is_caught(tmp_path):
    """A leucine CD1 2.40 A from a ligand carbon: 1.0 A inside the van der
    Waals sum, which is a modelling error rather than a contact."""
    mapper = _mapper(tmp_path, "clash.pdb", """
    ATOM      1  N   LEU A  10      10.000  10.000  10.000  1.00 20.00           N
    ATOM      2  CA  LEU A  10      11.000  10.000  10.000  1.00 20.00           C
    ATOM      3  CD1 LEU A  10      13.100  10.000  10.000  1.00 20.00           C
    HETATM    4  C1  LIG B   1      15.500  10.000  10.000  1.00 20.00           C
    HETATM    5  C2  LIG B   1      16.700  10.000  10.000  1.00 20.00           C
    """)
    hits, _ = clashes(mapper)
    assert [(h["ligand_atom"], h["protein_atom"], h["severe"]) for h in hits] \
        == [("C1", "CD1", True)]
    assert hits[0]["overlap"] == pytest.approx(1.0, abs=0.01)
    report = validate(mapper)
    assert report["n_failed"] >= 1
    clash_check = next(c for c in report["checks"] if c["name"] == "Clashes")
    assert clash_check["status"] == "fail"
    assert "LEU 10 A" in clash_check["detail"]


def test_metal_coordination_is_not_a_clash(tmp_path):
    """Zinc 2.05 A from a histidine nitrogen is a coordination bond; a metal's
    van der Waals radius would call it a severe clash."""
    mapper = _mapper(tmp_path, "zn.pdb", """
    ATOM      1  N   HIS A  94      10.000  10.000  10.000  1.00 20.00           N
    ATOM      2  CA  HIS A  94      11.000  10.000  10.000  1.00 20.00           C
    ATOM      3  NE2 HIS A  94      12.000  10.000  10.000  1.00 20.00           N
    HETATM    4 ZN   LIG B   1      14.050  10.000  10.000  1.00 20.00          ZN
    HETATM    5  O1  LIG B   1      16.100  10.000  10.000  1.00 20.00           O
    """)
    assert clashes(mapper)[0] == []
    assert contact_limit(mapper.ligand_atoms[0], mapper.protein_atoms[2]) == METAL_FLOOR


def test_contact_limit_picks_the_right_rule(tmp_path):
    mapper = _mapper(tmp_path, "limits.pdb", HBOND)
    carbon = next(a for a in mapper.ligand_atoms if a.element == "C")
    oxygen = next(a for a in mapper.ligand_atoms if a.element == "O")
    protein_o = next(a for a in mapper.protein_atoms if a.get_name().strip() == "OG1")
    protein_c = next(a for a in mapper.protein_atoms if a.get_name().strip() == "CA")
    assert contact_limit(oxygen, protein_o) == HBOND_FLOOR          # both can hydrogen bond
    assert contact_limit(carbon, protein_c) == pytest.approx(2 * radius_of(carbon))
    assert contact_limit(carbon, protein_o) == pytest.approx(radius_of(carbon)
                                                             + radius_of(protein_o))


def test_burial_separates_an_enclosed_ligand_from_an_exposed_one(tmp_path):
    """The fraction of ligand surface the protein buries: a ligand in a cage of
    atoms against the same ligand with the protein far away."""
    cage = []
    for n, (x, y, z) in enumerate(((5.2, 0, 0), (-5.2, 0, 0), (0, 5.2, 0), (0, -5.2, 0),
                                   (0, 0, 5.2), (0, 0, -5.2), (3.7, 3.7, 0), (-3.7, -3.7, 0),
                                   (3.7, -3.7, 0), (-3.7, 3.7, 0), (0, 3.7, 3.7),
                                   (0, -3.7, -3.7)), 1):
        cage.append(f"ATOM  {n:5d}  CB  ALA A {n:3d}    {x:8.3f}{y:8.3f}{z:8.3f}"
                    f"  1.00 20.00           C")
    ligand = ("HETATM  900  C1  LIG B   1       0.000   0.000   0.000  1.00 20.00           C\n"
              "HETATM  901  C2  LIG B   1       1.500   0.000   0.000  1.00 20.00           C")
    away = ligand.replace("   0.000   0.000   0.000", "  60.000  60.000  60.000") \
                 .replace("   1.500   0.000   0.000", "  61.500  60.000  60.000")
    enclosed = _mapper(tmp_path, "caged.pdb", "\n".join(cage) + "\n" + ligand)
    far = _mapper(tmp_path, "open.pdb", "\n".join(cage) + "\n" + away)

    enclosed_fraction, free, bound = burial(enclosed)
    open_fraction, open_free, _ = burial(far)
    assert free == pytest.approx(open_free, rel=0.01)       # same ligand, same free surface
    assert bound < free
    assert 0.0 <= open_fraction < enclosed_fraction <= 1.0
    assert enclosed_fraction > 0.5 and open_fraction < 0.1
    check = next(c for c in validate(far)["checks"] if c["name"] == "Burial")
    assert check["status"] == "fail" and "shallow site" in check["detail"]


def test_unsatisfied_buried_polar_atom_is_listed(tmp_path):
    """A ligand oxygen walled in by carbons, with nothing to hydrogen bond to."""
    cage = []
    for n, (x, y, z) in enumerate(((4.0, 0, 0), (-4.0, 0, 0), (0, 4.0, 0), (0, -4.0, 0),
                                   (0, 0, 4.0), (0, 0, -4.0), (3.0, 3.0, 0), (-3.0, -3.0, 0),
                                   (3.0, -3.0, 0), (-3.0, 3.0, 0), (0, 3.0, 3.0),
                                   (0, -3.0, -3.0)), 1):
        cage.append(f"ATOM  {n:5d}  CB  ALA A {n:3d}    {x:8.3f}{y:8.3f}{z:8.3f}"
                    f"  1.00 20.00           C")
    mapper = _mapper(tmp_path, "dry.pdb", "\n".join(cage) + "\n"
        "HETATM  900  O1  LIG B   1       0.000   0.000   0.000  1.00 20.00           O\n"
        "HETATM  901  C1  LIG B   1       1.400   0.000   0.000  1.00 20.00           C")
    assert not mapper.interactions.get("hydrogen_bonds")
    listed = unsatisfied_polar(mapper)
    assert [u["atom"] for u in listed] == ["O1"]
    assert listed[0]["neighbours"] >= 10
    check = next(c for c in validate(mapper)["checks"] if c["name"] == "Unsatisfied polar")
    assert check["status"] == "warn" and "O1" in check["detail"]


def test_a_satisfied_polar_atom_is_not_listed(tmp_path):
    mapper = _mapper(tmp_path, "wet.pdb", HBOND)
    assert unsatisfied_polar(mapper) == []


def test_partial_occupancy_is_flagged_and_placeholders_are_not(tmp_path):
    """Occupancy under 1.0 on a ligand whose B-factors vary is real partial
    occupancy; one value repeated over every atom is a docking placeholder."""
    partial = _mapper(tmp_path, "partial.pdb", """
    ATOM      1  N   THR A 113      10.000  10.000  10.000  1.00 20.00           N
    ATOM      2  OG1 THR A 113      12.000  12.000  10.000  1.00 25.00           O
    HETATM    3  C1  LIG B   1      14.000  13.500  10.000  0.40 30.00           C
    HETATM    4  O1  LIG B   1      14.900  12.400  10.000  0.40 44.00           O
    """)
    order = ligand_order(partial)
    assert order["occupancy_min"] == 0.4 and order["uniform"] is False
    check = next(c for c in validate(partial)["checks"] if c["name"] == "Ligand order")
    assert check["status"] == "fail" and "half occupancy" in check["detail"]

    placeholder = _mapper(tmp_path, "docked.pdb", """
    ATOM      1  N   THR A 113      10.000  10.000  10.000  1.00 20.00           N
    ATOM      2  OG1 THR A 113      12.000  12.000  10.000  1.00 25.00           O
    HETATM    3  C1  LIG B   1      14.000  13.500  10.000  1.00  0.00           C
    HETATM    4  O1  LIG B   1      14.900  12.400  10.000  1.00  0.00           O
    """)
    assert ligand_order(placeholder)["uniform"] is True
    check = next(c for c in validate(placeholder)["checks"] if c["name"] == "Ligand order")
    assert check["status"] == "na" and "placeholder" in check["detail"]


def test_high_ligand_bfactor_against_the_pocket_is_flagged(tmp_path):
    mapper = _mapper(tmp_path, "loose.pdb", """
    ATOM      1  N   THR A 113      10.000  10.000  10.000  1.00 10.00           N
    ATOM      2  OG1 THR A 113      12.000  12.000  10.000  1.00 12.00           O
    HETATM    3  C1  LIG B   1      14.000  13.500  10.000  1.00 60.00           C
    HETATM    4  O1  LIG B   1      14.900  12.400  10.000  1.00 70.00           O
    """)
    order = ligand_order(mapper)
    assert order["bfactor_ratio"] > 1.5
    check = next(c for c in validate(mapper)["checks"] if c["name"] == "Ligand order")
    assert check["status"] == "warn" and "less ordered than its own pocket" in check["detail"]


def test_predicted_model_reads_no_bfactors(tmp_path):
    """A predicted model keeps pLDDT in the B-factor column, so there is no
    crystallographic order to report.  Loaded confidence data is what marks
    one: pLDDT values and real B-factors overlap too much to guess from."""
    mapper = _mapper(tmp_path, "pred.pdb", HBOND)
    assert ligand_order(mapper) is not None          # nothing says it is predicted
    mapper.confidence_data = {"source": "alphafold3", "mean_ligand_plddt": 88.0,
                              "mean_pocket_plddt": 93.0, "mean_interface_pae": 1.2}
    assert ligand_order(mapper) is None
    checks = validate(mapper)["checks"]
    assert next(c for c in checks if c["name"] == "Ligand order")["status"] == "na"
    confidence = next(c for c in checks if c["name"] == "Model confidence")
    assert confidence["status"] == "ok"
    assert "ligand pLDDT 88" in confidence["detail"]
    assert "interface PAE 1.2 Å" in confidence["detail"]


def test_hbond_geometry_reports_the_angle_source(tmp_path):
    """Without hydrogens the angle is a heavy-atom proxy; with them the real
    D-H···A angle is measured."""
    heavy = validate(_mapper(tmp_path, "noh.pdb", HBOND))
    check = next(c for c in heavy["checks"] if c["name"] == "H-bond geometry")
    assert check["status"] == "warn" and "heavy-atom proxy" in check["detail"]
    assert heavy["hbond_geometry"] == {"n": 1, "n_explicit": 0, "angles": []}

    with_h = validate(_mapper(tmp_path, "withh.pdb", """
    ATOM      1  N   THR A 113      10.000  10.000  10.000  1.00 20.00           N
    ATOM      2  CB  THR A 113      11.500  11.000  10.000  1.00 20.00           C
    ATOM      3  OG1 THR A 113      12.000  12.000  10.000  1.00 20.00           O
    ATOM      4  HG1 THR A 113      12.700  12.700  10.000  1.00 20.00           H
    HETATM    5  C1  LIG B   1      14.000  13.500  10.000  1.00 20.00           C
    HETATM    6  O1  LIG B   1      14.900  12.400  10.000  1.00 20.00           O
    """))
    assert with_h["hbond_geometry"]["n_explicit"] == 1
    check = next(c for c in with_h["checks"] if c["name"] == "H-bond geometry")
    assert check["status"] == "ok" and "explicit" in check["detail"]


def test_resolution_is_read_from_the_header(tmp_path):
    header = ("EXPDTA    X-RAY DIFFRACTION\n"
              "REMARK   2 RESOLUTION.    3.20 ANGSTROMS.\n")
    report = validate(_mapper(tmp_path, "lowres.pdb", HBOND, header=header))
    assert report["experiment"]["resolution"] == 3.2
    assert report["experiment"]["predicted"] is False
    check = next(c for c in report["checks"] if c["name"] == "Experimental data")
    assert check["status"] == "warn" and "3.20 Å" in check["detail"]


def test_verdict_grades_the_evidence_not_the_compound(tmp_path):
    """The checks must never be read as an activity or affinity prediction."""
    report = validate(_mapper(tmp_path, "verdict.pdb", HBOND))
    assert "not the potency of the compound" in report["verdict"]
    text = " ".join([report["verdict"]] + [c["detail"] for c in report["checks"]]).lower()
    for claim in ("active", "inactive", "potent", "affinity", "binding free energy", "kcal"):
        assert claim not in text, claim
    assert not {"activity", "affinity", "score", "potency"} & set(report)


def test_no_contacts_still_validates(tmp_path):
    mapper = _mapper(tmp_path, "far.pdb", """
    ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00 20.00           N
    ATOM      2  CA  GLY A   1       1.450   0.000   0.000  1.00 20.00           C
    HETATM    3  C1  LIG B   1      40.000  40.000  40.000  1.00 20.00           C
    HETATM    4  O1  LIG B   1      41.200  40.000  40.000  1.00 20.00           O
    """)
    report = validate(mapper)
    assert report["contacts"] == 0
    assert report["verdict"].startswith("No contacts to validate.")
    assert next(c for c in report["checks"] if c["name"] == "Clashes")["status"] == "ok"


def test_report_section_and_cli(tmp_path):
    """``--validate`` turns the report on by itself and adds the section; the
    JSON export carries the same numbers."""
    import json
    import sys
    from pandamap.cli import main
    structure = _pdb(tmp_path, "cli.pdb", HBOND)
    out = tmp_path / "out.png"
    report, data = tmp_path / "cli_report.txt", tmp_path / "cli.json"
    argv, sys.argv = sys.argv, ["pandamap", structure, "--ligand", "LIG", "--diagrams", "none",
                               "--validate", "--quiet", "--output", str(out),
                               "--report-file", str(report), "--json", str(data)]
    try:
        assert main() == 0
    finally:
        sys.argv = argv
    text = report.read_text(encoding="utf-8")
    assert " VALIDATION " in text
    assert "[ ok ] Clashes" in text and "[warn] H-bond geometry" in text
    assert "not the potency of the compound" in text
    assert max(len(line) for line in text.splitlines()) <= 80
    block = json.loads(data.read_text(encoding="utf-8"))["validation"]
    assert block["clashes"] == [] and block["burial"]["fraction"] is not None
    assert block["hbond_geometry"]["n"] == 1


def test_report_without_validate_has_no_section(tmp_path):
    mapper = _mapper(tmp_path, "plain.pdb", HBOND)
    assert " VALIDATION " not in mapper.generate_interaction_report()
    assert " VALIDATION " in mapper.generate_interaction_report(validate=True)


def test_sulfur_tight_contact_not_clipped_by_carbon_reach(tmp_path):
    """C (1.70 A) + S (1.80 A) = 3.50 A; a 3.25 A pair has 0.25 A overlap
    (> 0.20 A tight threshold) and must be found even though 3.25 > 3.20."""
    mapper = _mapper(tmp_path, "met_s.pdb", """
    ATOM      1  N   MET A  50      10.000  10.000  10.000  1.00 20.00           N
    ATOM      2  CA  MET A  50      11.000  10.000  10.000  1.00 20.00           C
    ATOM      3  SD  MET A  50      13.000  10.000  10.000  1.00 20.00           S
    HETATM    4  C1  LIG B   1      16.250  10.000  10.000  1.00 20.00           C
    HETATM    5  C2  LIG B   1      17.650  10.000  10.000  1.00 20.00           C
    """)
    hits, _ = clashes(mapper)
    assert [(h["ligand_atom"], h["protein_atom"], h["severe"]) for h in hits] \
        == [("C1", "SD", False)]
    assert hits[0]["overlap"] == pytest.approx(0.25, abs=0.01)
