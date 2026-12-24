"""
Regression tests for GitHub Issue #29: PDB and PDBQT files emitted by
Avogadro, OpenBabel, Meeko, and AutoDockTools with unnumbered / duplicate
atom names (e.g. 'C', 'C', 'N', 'O', 'F', 'A', 'OA') inside a residue.
"""
import os

from pandamap import HybridProtLigMapper, parse_ligand_poses
from pandamap.structure_io import MultiFormatParser, _deduplicate_pdb_lines


def _mini_pocket_lines():
    return [
        "ATOM      1  CA  PHE A  50     -26.000  74.000  34.500  1.00 20.00           C  \n",
        "ATOM      2  CG  PHE A  50     -26.000  74.000  33.000  1.00 20.00           C  \n",
        "ATOM      3  CD1 PHE A  50     -24.800  74.000  32.300  1.00 20.00           C  \n",
        "ATOM      4  CE1 PHE A  50     -24.800  74.000  30.900  1.00 20.00           C  \n",
        "ATOM      5  CZ  PHE A  50     -26.000  74.000  30.200  1.00 20.00           C  \n",
        "ATOM      6  CE2 PHE A  50     -27.200  74.000  30.900  1.00 20.00           C  \n",
        "ATOM      7  CD2 PHE A  50     -27.200  74.000  32.300  1.00 20.00           C  \n",
        "ATOM      8  OD1 ASP A  51     -29.800  75.200  33.600  1.00 20.00           O  \n",
        "TER\n",
    ]


def _avogadro_xct_fragment_lines():
    """Subset of Avogadro/OpenBabel XCT790_1_g.pdb with duplicate element-only names."""
    return [
        "HETATM    1  C   UNL d   1     -27.446  71.773  31.276  0.00  0.00      .113 C\n",
        "HETATM    2  C   UNL d   1     -28.084  70.808  30.462  0.00  0.00      .105 C\n",
        "HETATM    3  C   UNL d   1     -26.269  71.554  31.899  0.00  0.00      .040 C\n",
        "HETATM    4  N   UNL d   1     -28.635  70.040  29.795  0.00  0.00      .191 N\n",
        "HETATM    5  C   UNL d   1     -28.028  73.133  31.473  0.00  0.00      .268 C\n",
        "HETATM    6  N   UNL d   1     -27.811  74.089  30.498  0.00  0.00      .299 N\n",
        "HETATM    7  H   UNL d   1     -27.309  73.875  29.678  0.00  0.00      .171 H\n",
        "HETATM    8  O   UNL d   1     -28.662  73.335  32.508  0.00  0.00      .266 O\n",
        "HETATM    9  C   UNL d   1     -28.322  75.352  30.714  0.00  0.00      .197 C\n",
        "HETATM   10  S   UNL d   1     -28.317  76.459  29.412  0.00  0.00      .024 S\n",
        "HETATM   11  C   UNL d   1     -29.048  77.604  30.495  0.00  0.00      .206 C\n",
        "HETATM   12  N   UNL d   1     -29.242  77.126  31.707  0.00  0.00      .135 N\n",
        "HETATM   13  N   UNL d   1     -28.823  75.832  31.824  0.00  0.00      .123 N\n",
        "HETATM   14  C   UNL d   1     -29.415  78.985  30.074  0.00  0.00      .443 C\n",
        "HETATM   15  F   UNL d   1     -28.461  79.556  29.288  0.00  0.00      .164 F\n",
        "HETATM   16  F   UNL d   1     -30.570  79.021  29.358  0.00  0.00      .164 F\n",
        "HETATM   17  F   UNL d   1     -29.585  79.818  31.136  0.00  0.00      .164 F\n",
    ]


def test_monolithic_pdb_preserves_all_duplicate_named_ligand_atoms(tmp_path):
    pdb = tmp_path / "avogadro_complex.pdb"
    pdb.write_text(
        "".join(_mini_pocket_lines() + _avogadro_xct_fragment_lines()) + "END\n",
        encoding="utf-8",
    )
    mapper = HybridProtLigMapper(str(pdb), ligand_resname="UNL")
    heavy = [a for a in mapper.ligand_atoms if (a.element or "").strip().upper() != "H"]
    assert len(mapper.ligand_atoms) == 17
    assert len(heavy) == 16
    assert len({a.get_name().strip() for a in mapper.ligand_atoms}) == 17

    out_png = tmp_path / "xct_modern.png"
    mapper.run_analysis(output_file=str(out_png), diagrams=("modern", "classic", "3d"), dpi=100)
    assert out_png.is_file() and out_png.stat().st_size > 10_000


def test_separate_pdb_and_pdbqt_duplicate_atom_names_preserved(tmp_path):
    rec = tmp_path / "rec.pdb"
    rec.write_text("".join(_mini_pocket_lines()) + "END\n", encoding="utf-8")

    # Separate Avogadro PDB ligand
    lig_pdb = tmp_path / "lig_avogadro.pdb"
    lig_pdb.write_text("".join(_avogadro_xct_fragment_lines()) + "END\n", encoding="utf-8")
    poses_pdb = parse_ligand_poses(str(lig_pdb))
    assert len(poses_pdb[0]["atoms"]) == 17

    m_sep = HybridProtLigMapper(str(rec), ligand_file=str(lig_pdb))
    assert len(m_sep.ligand_atoms) == 17

    # Separate multi-pose PDBQT ligand with duplicate AutoDock atom names ('A', 'OA', 'NA', 'F')
    lig_pdbqt = tmp_path / "lig_dup.pdbqt"
    pdbqt_pose = (
        "ROOT\n"
        "HETATM    1  A   UNL d   1     -27.446  71.773  31.276  0.00  0.00     0.113 A \n"
        "HETATM    2  A   UNL d   1     -28.084  70.808  30.462  0.00  0.00     0.105 A \n"
        "HETATM    3  A   UNL d   1     -26.269  71.554  31.899  0.00  0.00     0.040 A \n"
        "HETATM    4  NA  UNL d   1     -28.635  70.040  29.795  0.00  0.00    -0.191 NA\n"
        "HETATM    5  NA  UNL d   1     -27.811  74.089  30.498  0.00  0.00    -0.299 NA\n"
        "HETATM    6  OA  UNL d   1     -28.662  73.335  32.508  0.00  0.00    -0.266 OA\n"
        "HETATM    7  OA  UNL d   1     -28.322  75.352  30.714  0.00  0.00    -0.197 OA\n"
        "ENDROOT\n"
    )
    lig_pdbqt.write_text(
        f"MODEL 1\nREMARK VINA RESULT: -8.5 0.0 0.0\n{pdbqt_pose}ENDMDL\n"
        f"MODEL 2\nREMARK VINA RESULT: -7.9 1.2 2.0\n{pdbqt_pose}ENDMDL\n",
        encoding="utf-8",
    )
    poses_qt = parse_ligand_poses(str(lig_pdbqt))
    assert len(poses_qt) == 2
    assert len(poses_qt[0]["atoms"]) == 7
    assert len(poses_qt[1]["atoms"]) == 7
    els = [a["element"] for a in poses_qt[0]["atoms"]]
    assert els == ["C", "C", "C", "N", "N", "O", "O"]

    m_qt = HybridProtLigMapper(str(rec), ligand_file=str(lig_pdbqt), ligand_pose=2)
    assert len(m_qt.ligand_atoms) == 7


def test_legitimate_altlocs_are_never_renamed_and_formal_charges_preserved(tmp_path):
    # Legitimate crystal altlocs A / B must return None (unmodified fast path)
    altloc_lines = [
        "HETATM    1  C1 ALIG A 500       0.000   0.000   0.000  0.50 20.00           C  \n",
        "HETATM    2  C1 BLIG A 500       0.200   0.000   0.000  0.50 20.00           C  \n",
        "END\n",
    ]
    assert _deduplicate_pdb_lines(altloc_lines) is None

    # Duplicate atom names WITH a formal charge in cols 79-80 must preserve the charge on the right atom
    pdb_chg = tmp_path / "dup_with_charge.pdb"
    pdb_chg.write_text(
        "".join(_mini_pocket_lines())
        + "HETATM    1  C   UNL d   1     -27.470  71.773  31.276  1.00 20.00           C  \n"
        + "HETATM    2  N   UNL d   1     -26.000  71.773  31.276  1.00 20.00           N1+\n"
        + "HETATM    3  C   UNL d   1     -24.530  71.773  31.276  1.00 20.00           C  \n"
        + "HETATM    4  N   UNL d   1     -23.060  71.773  31.276  1.00 20.00           N  \n"
        + "END\n",
        encoding="utf-8",
    )
    m = HybridProtLigMapper(str(pdb_chg), ligand_resname="UNL")
    assert len(m.ligand_atoms) == 4
    charged = list(m.ligand_charges.values())
    assert len(charged) == 1
    assert charged[0]["plain_label"] == "NH2+"
    assert charged[0]["atom_name"] == "N1"
