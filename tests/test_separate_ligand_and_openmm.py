"""
Tests for:
1. Separate protein + ligand loading (--protein / --ligand / --ligand-file,
   .pdbqt, .sdf V2000 & V3000, .mol2, ATOM-record .pdb, multi-pose --pose /
   --all-poses, docking campaign folders, and Rust multi-pose ensembles).
2. OpenMM trajectory & live-simulation integration (native pure-Rust .dcd
   engine, DcdWriter, analyze_openmm_trajectory, from_openmm, PandaMapReporter,
   and CLI --traj *.dcd).
"""
import csv
import os
import subprocess
import sys

import numpy as np
import pytest
from Bio.PDB import PDBIO, PDBParser, Select

import pandamap
from pandamap import (
    DcdWriter,
    HybridProtLigMapper,
    PandaMapReporter,
    analyze_openmm_trajectory,
    from_openmm,
    merge_protein_ligand,
    merge_protein_ligand_ensemble,
    parse_ligand_poses,
)
from pandamap.cli import main as cli_main
from pandamap.create_3d_view import create_pandamap_3d_viz
from pandamap.growth_map import draw_growth_map
from pandamap.rust_engine import find_rust_engine
from pandamap.scene_scripts import write_chimerax_script, write_pymol_script
from pandamap.structure_io import is_ligand_file
from pandamap.text_report import write_text_report

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PDB_1M17 = os.path.join(REPO_ROOT, 'example', '1m17.pdb')


# ---------------------------------------------------------------------------
# Helpers to split real 1m17.pdb into separate receptor + ligand test fixtures
# ---------------------------------------------------------------------------

def _split_1m17(tmp_path):
    """Split example/1m17.pdb into apo receptor PDB (keeping waters) + AQ4 atom list."""
    struct = PDBParser(QUIET=True).get_structure('1m17', PDB_1M17)
    model = next(struct.get_models())

    class NoAQ4Select(Select):
        def accept_residue(self, residue):
            return 0 if residue.resname.strip() == 'AQ4' else 1

    receptor_pdb = str(tmp_path / '1m17_receptor.pdb')
    io_obj = PDBIO()
    io_obj.set_structure(struct)
    io_obj.save(receptor_pdb, select=NoAQ4Select())

    lig_atoms = []
    for res in model.get_residues():
        if res.resname.strip() == 'AQ4':
            for atom in res:
                el = (atom.element or atom.get_name()[0]).strip().upper()
                lig_atoms.append((atom.get_name().strip(), el, np.asarray(atom.coord, dtype=float)))
            break
    assert len(lig_atoms) >= 20
    return receptor_pdb, lig_atoms


def _write_pdbqt(path, lig_atoms, shifts=((0.0, 0.0, 0.0),), scores=(-9.4,), record_type='ATOM  '):
    """Write a realistic AutoDock Vina PDBQT (single or multi-pose) with AD4 atom types."""
    ad_map = {'C': 'A', 'N': 'NA', 'O': 'OA', 'H': 'HD', 'S': 'SA', 'F': 'F', 'CL': 'Cl'}
    multi = len(shifts) > 1
    with open(path, 'w', encoding='utf-8') as fh:
        for pidx, shift in enumerate(shifts, 1):
            if multi:
                fh.write(f"MODEL {pidx}\n")
            if pidx - 1 < len(scores) and scores[pidx - 1] is not None:
                fh.write(f"REMARK VINA RESULT:   {scores[pidx - 1]:6.1f}      0.000      0.000\n")
            fh.write("ROOT\n")
            for idx, (aname, el, xyz) in enumerate(lig_atoms, 1):
                x, y, z = xyz + np.asarray(shift, dtype=float)
                ad = ad_map.get(el, el)
                fh.write(
                    f"{record_type}{idx:5d} {aname:<4} UNL A   1    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00     0.000 {ad:<2}\n"
                )
            fh.write("ENDROOT\n")
            fh.write("TORSDOF 6\n")
            if multi:
                fh.write("ENDMDL\n")
    return str(path)


def _write_sdf_v2000(path, lig_atoms, shifts=((0.0, 0.0, 0.0),), scores=(-9.4,), titles=('AQ4',)):
    """Write a V2000 SDF file (single or multi-pose) with optional SD affinity tag."""
    with open(path, 'w', encoding='utf-8') as fh:
        for pidx, shift in enumerate(shifts):
            title = titles[pidx] if pidx < len(titles) else f"pose_{pidx + 1}"
            fh.write(f"{title}\n  PandaMapTest\n\n")
            fh.write(f"{len(lig_atoms):3d}  0  0  0  0  0  0  0  0  0999 V2000\n")
            for _, el, xyz in lig_atoms:
                x, y, z = xyz + np.asarray(shift, dtype=float)
                sym = el[0] + el[1:].lower() if len(el) > 1 else el
                fh.write(f"{x:10.4f}{y:10.4f}{z:10.4f} {sym:<3} 0  0  0  0  0  0  0  0  0  0  0  0\n")
            fh.write("M  END\n")
            if pidx < len(scores) and scores[pidx] is not None:
                fh.write("> <Vina_Affinity>\n")
                fh.write(f"{scores[pidx]:.2f}\n\n")
            fh.write("$$$$\n")
    return str(path)


def _write_sdf_v3000(path, lig_atoms, title='AQ4'):
    """Write a V3000 SDF file."""
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(f"{title}\n  PandaMapTest\n\n")
        fh.write("  0  0  0     0  0            999 V3000\n")
        fh.write("M  V30 BEGIN CTAB\n")
        fh.write(f"M  V30 COUNTS {len(lig_atoms)} 0 0 0 0\n")
        fh.write("M  V30 BEGIN ATOM\n")
        for idx, (_, el, xyz) in enumerate(lig_atoms, 1):
            sym = el[0] + el[1:].lower() if len(el) > 1 else el
            fh.write(f"M  V30 {idx} {sym} {xyz[0]:.4f} {xyz[1]:.4f} {xyz[2]:.4f} 0\n")
        fh.write("M  V30 END ATOM\n")
        fh.write("M  V30 END CTAB\n")
        fh.write("M  END\n$$$$\n")
    return str(path)


def _write_mol2(path, lig_atoms, include_dummy=True):
    """Write a Tripos MOL2 file with Sybyl atom types and an optional LP dummy atom."""
    sybyl = {'C': 'C.ar', 'N': 'N.ar', 'O': 'O.3', 'S': 'S.3', 'H': 'H', 'F': 'F', 'CL': 'Cl'}
    n_atoms = len(lig_atoms) + (1 if include_dummy else 0)
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write("@<TRIPOS>MOLECULE\nAQ4_docked\n")
        fh.write(f" {n_atoms} 0 1 0 0\nSMALL\nNO_CHARGES\n\n")
        fh.write("@<TRIPOS>ATOM\n")
        for idx, (aname, el, xyz) in enumerate(lig_atoms, 1):
            st = sybyl.get(el, el)
            fh.write(
                f"{idx:7d} {aname:<6} {xyz[0]:10.4f} {xyz[1]:10.4f} {xyz[2]:10.4f} "
                f"{st:<6} 1 AQ4 0.0000\n"
            )
        if include_dummy:
            xyz0 = lig_atoms[0][2]
            fh.write(
                f"{n_atoms:7d} LP1    {xyz0[0]:10.4f} {xyz0[1]:10.4f} {xyz0[2]:10.4f} "
                "LP     1 AQ4 0.0000\n"
            )
    return str(path)


def _write_atom_only_pdb(path, lig_atoms):
    """Write a standalone ligand PDB that uses ATOM (not HETATM) records."""
    with open(path, 'w', encoding='utf-8') as fh:
        for idx, (aname, el, xyz) in enumerate(lig_atoms, 1):
            fh.write(
                f"ATOM  {idx:5d} {aname:<4} LIG A   1    "
                f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00          {el:>2}\n"
            )
        fh.write("END\n")
    return str(path)


def _contact_residue_set(mapper):
    out = set()
    for hits in mapper.interactions.values():
        for h in hits:
            res = h.get('protein_residue')
            if res is not None:
                out.add((res.resname.strip(), int(res.id[1])))
    return out


def _run_cli(monkeypatch, argv):
    monkeypatch.setattr(sys, 'argv', ['pandamap'] + list(argv))
    return cli_main()


# ===========================================================================
# 1. Separate Protein + Ligand Loading Tests
# ===========================================================================

class TestSeparateProteinLigand:
    def test_scientific_equivalence_across_all_formats(self, tmp_path):
        """Splitting 1m17.pdb into receptor + PDBQT/SDF(V2000 & V3000)/MOL2/ATOM-PDB
        must reproduce the exact same binding-site contact residues and H-bonds."""
        ref = HybridProtLigMapper(PDB_1M17, ligand_resname='AQ4')
        ref.detect_interactions()
        ref_residues = _contact_residue_set(ref)
        ref_hb_res = {(h['protein_residue'].resname.strip(), int(h['protein_residue'].id[1]))
                      for h in ref.interactions.get('hydrogen_bonds', [])}
        assert ('MET', 769) in ref_hb_res

        receptor_pdb, lig_atoms = _split_1m17(tmp_path)
        files = {
            'pdbqt': _write_pdbqt(tmp_path / 'aq4.pdbqt', lig_atoms, scores=(-9.4,)),
            'sdf_v2000': _write_sdf_v2000(tmp_path / 'aq4_v2.sdf', lig_atoms, scores=(-9.1,)),
            'sdf_v3000': _write_sdf_v3000(tmp_path / 'aq4_v3.sdf', lig_atoms),
            'mol2': _write_mol2(tmp_path / 'aq4.mol2', lig_atoms, include_dummy=True),
            'atom_pdb': _write_atom_only_pdb(tmp_path / 'aq4_atom.pdb', lig_atoms),
        }

        for fmt, lig_path in files.items():
            mapper = HybridProtLigMapper(receptor_pdb, ligand_file=lig_path)
            mapper.detect_interactions()
            assert _contact_residue_set(mapper) == ref_residues, f"Mismatch for {fmt}"
            hb_res = {(h['protein_residue'].resname.strip(), int(h['protein_residue'].id[1]))
                      for h in mapper.interactions.get('hydrogen_bonds', [])}
            assert hb_res == ref_hb_res, f"H-bond mismatch for {fmt}"
            assert len(mapper.ligand_atoms) == len(lig_atoms), f"Atom count mismatch for {fmt}"

            if fmt == 'pdbqt':
                assert mapper.docking_score == pytest.approx(-9.4)
            elif fmt == 'sdf_v2000':
                assert mapper.docking_score == pytest.approx(-9.1)

    def test_sodium_not_misread_as_nitrogen_in_sdf(self, tmp_path):
        """Ensure 'Na' in SDF/MOL2 stays Sodium ('NA'), never mapped via AutoDock4 'NA'->'N'."""
        sdf_path = tmp_path / 'na_salt.sdf'
        sdf_path.write_text(
            "SALT\n  test\n\n"
            "  2  0  0  0  0  0  0  0  0  0999 V2000\n"
            "    1.0000    2.0000    3.0000 Na  0  0  0  0  0  0  0  0  0  0  0  0\n"
            "    3.0000    2.0000    3.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0\n"
            "M  END\n$$$$\n",
            encoding='utf-8',
        )
        poses = parse_ligand_poses(str(sdf_path))
        elems = [a['element'] for a in poses[0]['atoms']]
        assert elems == ['NA', 'CL']

    def test_transparent_ligand_resname_path_and_occupied_receptor(self, tmp_path):
        """Passing a ligand path via ligand_resname= works even when receptor already has a ligand."""
        _, lig_atoms = _split_1m17(tmp_path)
        lig_pdbqt = _write_pdbqt(tmp_path / 'redocked.pdbqt', lig_atoms, scores=(-8.8,))

        # Merge against full 1m17.pdb (which ALREADY has chain A AQ4!)
        mapper = HybridProtLigMapper(PDB_1M17, ligand_resname=lig_pdbqt)
        mapper.detect_interactions()
        assert mapper.ligand_file == lig_pdbqt
        assert mapper.ligand_residue.get_parent().id == 'L'
        assert mapper.ligand_residue.id[1] == 999
        assert mapper.docking_score == pytest.approx(-8.8)

        # JSON dict & text report record separate ligand provenance
        data = mapper.interactions_as_dict()
        assert data['ligand']['file'] == 'redocked.pdbqt'
        assert data['ligand']['pose'] == 1
        assert data['ligand']['docking_score'] == pytest.approx(-8.8)

        rpt = write_text_report(mapper)
        assert 'redocked.pdbqt' in rpt
        assert '-8.80 kcal/mol' in rpt

    def test_multipose_selection_and_visual_outputs(self, tmp_path):
        """Multi-pose PDBQT selection, 3D viewer, pub figure, growth map, and ChimeraX/PyMOL scripts."""
        receptor_pdb, lig_atoms = _split_1m17(tmp_path)
        multi_pdbqt = _write_pdbqt(
            tmp_path / 'vina_multi.pdbqt',
            lig_atoms,
            shifts=[(0.0, 0.0, 0.0), (0.35, -0.25, 0.15), (1.2, 0.8, -0.5)],
            scores=[-9.4, -8.1, -6.8],
        )

        # Pose 2
        mapper = HybridProtLigMapper(receptor_pdb, ligand_file=multi_pdbqt, ligand_pose=2)
        mapper.detect_interactions()
        assert mapper.ligand_pose == 2
        assert mapper.docking_score == pytest.approx(-8.1)

        # Out-of-range pose fails cleanly
        with pytest.raises(ValueError, match="contains 3 pose"):
            HybridProtLigMapper(receptor_pdb, ligand_file=multi_pdbqt, ligand_pose=5)

        # Also verify multi-pose V2000 SDF parses ALL poses (pose 1, 2, 3) with exact titles & scores
        multi_sdf = _write_sdf_v2000(
            tmp_path / 'multi_poses.sdf',
            lig_atoms,
            shifts=[(0.0, 0.0, 0.0), (0.3, -0.2, 0.1), (0.7, 0.4, -0.3)],
            scores=[-9.4, -8.2, -7.1],
            titles=['AQ4', 'P02', 'P03'],
        )
        sdf_poses = parse_ligand_poses(multi_sdf)
        assert len(sdf_poses) == 3
        assert [p['resname'] for p in sdf_poses] == ['AQ4', 'P02', 'P03']
        assert [p['docking_score'] for p in sdf_poses] == pytest.approx([-9.4, -8.2, -7.1])
        assert all(len(p['atoms']) == len(lig_atoms) for p in sdf_poses)

        # Publication plate, 3D HTML, growth map, and ChimeraX/PyMOL scene scripts
        pub = mapper.generate_publication_figure(
            str(tmp_path / 'pub.png'), journal='nature', dpi=100
        )
        assert os.path.isfile(pub['image_path']) and os.path.getsize(pub['image_path']) > 1000

        html_3d = str(tmp_path / 'view3d.html')
        create_pandamap_3d_viz(mapper, html_3d)
        assert os.path.isfile(html_3d) and os.path.getsize(html_3d) > 1000

        growth_png = draw_growth_map(
            mapper, output_file=str(tmp_path / 'growth.png'), dpi=100, interactive=False
        )
        assert os.path.isfile(growth_png)

        cxc = write_chimerax_script(mapper, str(tmp_path / 'scene.cxc'))
        pml = write_pymol_script(mapper, str(tmp_path / 'scene.pml'))
        assert os.path.isfile(cxc) and '_complex.pdb' in open(cxc, encoding='utf-8').read()
        assert os.path.isfile(pml) and '_complex.pdb' in open(pml, encoding='utf-8').read()
        assert os.path.isfile(str(tmp_path / 'scene_complex.pdb'))

    def test_is_ligand_file_does_not_shadow_residue_name_with_folder(self, tmp_path, monkeypatch):
        """A local folder named 'aq4' must NOT make is_ligand_file('AQ4') return True."""
        (tmp_path / 'aq4').mkdir()
        monkeypatch.chdir(tmp_path)
        assert is_ligand_file('AQ4') is False
        assert is_ligand_file('aq4') is False

    def test_cli_separate_single_list_batch_all_poses_and_ensemble(self, tmp_path, monkeypatch, capsys):
        """End-to-end CLI tests covering the GitHub user's exact request & campaign modes."""
        receptor_pdb, lig_atoms = _split_1m17(tmp_path)
        multi_pdbqt = _write_pdbqt(
            tmp_path / 'vina_out.pdbqt',
            lig_atoms,
            shifts=[(0.0, 0.0, 0.0), (0.25, -0.15, 0.10), (0.60, 0.25, -0.20)],
            scores=[-9.4, -8.5, -7.2],
        )
        lig_sdf = _write_sdf_v2000(tmp_path / 'docked.sdf', lig_atoms, scores=(-8.9,))
        lig_mol2 = _write_mol2(tmp_path / 'docked.mol2', lig_atoms)

        # 1) Exact user-requested syntax: --protein xyz.pdb --ligand lig.pdbqt
        out1 = tmp_path / 'out_single'
        rc = _run_cli(monkeypatch, [
            '--protein', receptor_pdb, '--ligand', multi_pdbqt,
            '--pose', '2', '--diagrams', 'modern', '--dpi', '90',
            '--json', '--report', '-O', str(out1),
        ])
        assert rc == 0
        assert (out1 / '1m17_receptor_vina_out_pose2_interactions.png').is_file()
        assert (out1 / '1m17_receptor_vina_out_pose2_interactions.json').is_file()
        assert (out1 / '1m17_receptor_vina_out_pose2_interactions_report.txt').is_file()

        # 2) Positional protein + --ligand file.sdf
        out2 = tmp_path / 'out_pos_sdf'
        rc = _run_cli(monkeypatch, [
            receptor_pdb, '--ligand', lig_sdf,
            '--diagrams', 'modern', '--dpi', '90', '-O', str(out2),
        ])
        assert rc == 0
        assert (out2 / '1m17_receptor_docked_interactions.png').is_file()

        # 3) --list-ligands on multi-pose PDBQT lists poses + Vina scores
        capsys.readouterr()
        rc = _run_cli(monkeypatch, ['--protein', receptor_pdb, '--ligand', multi_pdbqt, '--list-ligands'])
        assert rc == 0
        txt = capsys.readouterr().out
        assert '-9.40 kcal/mol' in txt and '-8.50 kcal/mol' in txt and '-7.20 kcal/mol' in txt

        # 4) --all-poses batch campaign screening
        out_all = tmp_path / 'out_all_poses'
        rc = _run_cli(monkeypatch, [
            '--protein', receptor_pdb, '--ligand', multi_pdbqt,
            '--all-poses', '--diagrams', 'none', '-O', str(out_all),
        ])
        assert rc == 0
        with open(out_all / 'batch_summary.csv', encoding='utf-8') as fh:
            rows = list(csv.DictReader(fh))
        assert len(rows) == 3
        assert [r['pose'] for r in rows] == ['1', '2', '3']
        assert [float(r['docking_score']) for r in rows] == pytest.approx([-9.4, -8.5, -7.2])
        assert all(r['status'] == 'ok' for r in rows)

        # 5) Folder of mixed docking ligands (.pdbqt, .sdf, .mol2)
        poses_dir = tmp_path / 'campaign_poses'
        poses_dir.mkdir()
        _write_pdbqt(poses_dir / 'cmpd1.pdbqt', lig_atoms, scores=(-9.2,))
        _write_sdf_v2000(poses_dir / 'cmpd2.sdf', lig_atoms, scores=(-8.4,))
        _write_mol2(poses_dir / 'cmpd3.mol2', lig_atoms)
        out_dir = tmp_path / 'out_folder'
        rc = _run_cli(monkeypatch, [
            '--protein', receptor_pdb, '--ligand', str(poses_dir),
            '--diagrams', 'none', '-O', str(out_dir),
        ])
        assert rc == 0
        with open(out_dir / 'batch_summary.csv', encoding='utf-8') as fh:
            frows = list(csv.DictReader(fh))
        assert len(frows) == 3
        assert all(r['status'] == 'ok' for r in frows)

        # 6) Rust multi-pose docking ensemble occupancy mode (--stride 1)
        out_ens = tmp_path / 'out_ensemble'
        rc = _run_cli(monkeypatch, [
            '--protein', receptor_pdb, '--ligand', multi_pdbqt,
            '--stride', '1', '--diagrams', 'none',
            '--no-occupancy-map', '--no-chord', '-O', str(out_ens),
        ])
        assert rc == 0
        assert (out_ens / 'trajectory_summary.csv').is_file()
        assert (out_ens / 'residue_occupancy.csv').is_file()
        with open(out_ens / 'trajectory_summary.csv', encoding='utf-8') as fh:
            trows = list(csv.DictReader(fh))
        assert len(trows) == 3

        # 7) Non-existent ligand file produces clean error (not "Ligand missing.pdbqt not found")
        capsys.readouterr()
        rc = _run_cli(monkeypatch, ['--protein', receptor_pdb, '--ligand', 'missing_pose.pdbqt'])
        assert rc == 1
        err_out = capsys.readouterr().out
        assert 'Ligand file not found' in err_out

    def test_merge_ensemble_rejects_mismatched_atom_counts(self, tmp_path):
        """Multi-compound SDF with varying atom counts fails cleanly in ensemble mode."""
        receptor_pdb, lig_atoms = _split_1m17(tmp_path)
        sdf = tmp_path / 'mixed_library.sdf'
        with open(sdf, 'w', encoding='utf-8') as fh:
            for sub in (lig_atoms[:10], lig_atoms[:15]):
                fh.write("CMP\n  test\n\n")
                fh.write(f"{len(sub):3d}  0  0  0  0  0  0  0  0  0999 V2000\n")
                for _, el, xyz in sub:
                    fh.write(f"{xyz[0]:10.4f}{xyz[1]:10.4f}{xyz[2]:10.4f} {el:<3} 0  0  0  0  0  0  0  0  0  0  0  0\n")
                fh.write("M  END\n$$$$\n")
        with pytest.raises(ValueError, match="--all-poses"):
            merge_protein_ligand_ensemble(receptor_pdb, str(sdf), str(tmp_path / 'ens.pdb'))


# ===========================================================================
# 2. OpenMM Trajectory & Live-Simulation Integration Tests
# ===========================================================================

class _MockUnit:
    def __init__(self, name):
        self._name = name
    def __str__(self):
        return self._name


class _MockQuantity:
    def __init__(self, value, unit_name):
        self._value = value
        self.unit = _MockUnit(unit_name)


class _MockVec3:
    def __init__(self, x, y, z):
        self.x, self.y, self.z = float(x), float(y), float(z)


class _MockElement:
    def __init__(self, symbol):
        self.symbol = symbol


class _MockAtom:
    def __init__(self, index, name, element_symbol):
        self.index = index
        self.name = name
        self.element = _MockElement(element_symbol)


class _MockResidue:
    def __init__(self, index, name, rid, atoms):
        self.index = index
        self.name = name
        self.id = str(rid)
        self._atoms = atoms
    def atoms(self):
        return iter(self._atoms)


class _MockChain:
    def __init__(self, cid, residues):
        self.id = cid
        self._residues = residues
    def residues(self):
        return iter(self._residues)


class _MockTopology:
    def __init__(self, chains):
        self._chains = chains
    def chains(self):
        return iter(self._chains)
    def atoms(self):
        for ch in self._chains:
            for r in ch.residues():
                for a in r.atoms():
                    yield a


def _build_mock_openmm_from_1m17():
    """Construct duck-typed OpenMM Topology + nm positions from real example/1m17.pdb."""
    struct = PDBParser(QUIET=True).get_structure('1m17', PDB_1M17)
    model = next(struct.get_models())
    chains = []
    coords_a = []
    atom_idx = 0
    res_idx = 0
    for ch in model.get_chains():
        m_residues = []
        for res in ch.get_residues():
            m_atoms = []
            for a in res:
                el = (a.element or a.get_name()[0]).strip().upper()
                el_sym = el[0] + el[1:].lower() if len(el) > 1 else el
                m_atoms.append(_MockAtom(atom_idx, a.get_name().strip(), el_sym))
                coords_a.append(np.asarray(a.coord, dtype=float))
                atom_idx += 1
            m_residues.append(_MockResidue(res_idx, res.resname.strip(), res.id[1], m_atoms))
            res_idx += 1
        chains.append(_MockChain(ch.id, m_residues))
    topo = _MockTopology(chains)
    coords_nm = np.asarray(coords_a, dtype=float) / 10.0
    return topo, coords_nm


class TestOpenMMIntegration:
    def test_rust_make_dcd_and_cli_openmm_trajectory(self, tmp_path, monkeypatch):
        """Generate an OpenMM CHARMM-24 .dcd via Rust engine and analyze it end-to-end via CLI."""
        engine = find_rust_engine()
        assert engine is not None, "Rust pandamap-engine binary must be built"

        dcd_path = str(tmp_path / 'openmm_md.dcd')
        proc = subprocess.run(
            [engine, 'make-dcd', '--topology', PDB_1M17, '--output', dcd_path,
             '--frames', '12', '--dt-ps', '250', '--jitter', '0.12'],
            capture_output=True, text=True, check=True,
        )
        assert os.path.isfile(dcd_path) and os.path.getsize(dcd_path) > 1000

        out_dir = tmp_path / 'openmm_cli_out'
        rc = _run_cli(monkeypatch, [
            PDB_1M17, '--traj', dcd_path, '--ligand', 'AQ4',
            '--every', '1ns', '--movie', '--movie-frames', '6', '--movie-fps', '4',
            '--dpi', '80', '-O', str(out_dir),
        ])
        assert rc == 0
        assert (out_dir / 'trajectory_summary.csv').is_file()
        assert (out_dir / 'residue_occupancy.csv').is_file()
        assert (out_dir / 'contact_occupancy.csv').is_file()
        assert (out_dir / 'trajectory_timeline.png').is_file()
        assert (out_dir / 'trajectory_occupancy_map.png').is_file()
        assert (out_dir / 'trajectory_chord.html').is_file()
        assert (out_dir / 'trajectory_movie.gif').is_file()

        with open(out_dir / 'trajectory_summary.csv', encoding='utf-8') as fh:
            rows = list(csv.DictReader(fh))
        assert len(rows) == 12
        # Verify AKMA timestep decoding: frame 4 at dt=250ps -> 1.0 ns
        assert float(rows[4]['time_ns']) == pytest.approx(1.0, abs=1e-3)
        with open(out_dir / 'residue_occupancy.csv', encoding='utf-8') as fh:
            occ_labels = {r['label'] for r in csv.DictReader(fh)}
        assert any('MET' in lbl and '769' in lbl for lbl in occ_labels)

    def test_pure_python_dcd_writer_and_analyze_openmm_trajectory(self, tmp_path):
        """Write a binary DCD with pure-Python DcdWriter and decode it in the Rust engine."""
        topo, coords_nm = _build_mock_openmm_from_1m17()
        coords_a = coords_nm * 10.0
        dcd_path = str(tmp_path / 'py_openmm.dcd')
        rng = np.random.default_rng(42)

        with DcdWriter(dcd_path, natoms=len(coords_a), dt_ps=500.0, box_lengths_a=(90.0, 90.0, 90.0)) as dw:
            for _ in range(8):
                dw.write_frame(coords_a + rng.normal(0.0, 0.08, size=coords_a.shape))
        assert dw.n_frames == 8

        # Analyze directly with an in-memory OpenMM Topology object!
        res = analyze_openmm_trajectory(
            topology_file=topo,
            traj_file=dcd_path,
            positions=coords_nm,
            output_dir=str(tmp_path / 'mem_topo_out'),
            ligand_resname='AQ4',
            stride=4,
            diagrams=('modern',),
            dpi=80,
            write_chord=False,
            write_occupancy_map=False,
        )
        assert res['n_frames'] == 8
        assert len(res['snapshots']) == 2
        with open(res['summary_csv'], encoding='utf-8') as fh:
            rows = list(csv.DictReader(fh))
        assert float(rows[2]['time_ns']) == pytest.approx(1.0, abs=1e-3)

    def test_from_openmm_simulation_and_topology(self, tmp_path):
        """from_openmm() accepts both (Topology, Quantity[nm]) and Simulation without openmm installed."""
        ref = HybridProtLigMapper(PDB_1M17, ligand_resname='AQ4')
        ref.detect_interactions()
        ref_res = _contact_residue_set(ref)

        topo, coords_nm = _build_mock_openmm_from_1m17()
        pos_qty = _MockQuantity([_MockVec3(*xyz) for xyz in coords_nm], 'nanometer')

        # 1) Topology + Quantity
        m1 = from_openmm(topo, positions=pos_qty, ligand_resname='AQ4', name='egfr_openmm.pdb')
        assert m1.structure_file == 'egfr_openmm.pdb'
        assert _contact_residue_set(m1) == ref_res

        # PyMOL export works seamlessly even though temp PDB was unlinked
        pml = write_pymol_script(m1, str(tmp_path / 'openmm_scene.pml'))
        assert os.path.isfile(pml) and os.path.isfile(str(tmp_path / 'openmm_scene_complex.pdb'))

        # 2) Mock Simulation
        class _MockState:
            def getPositions(self):
                return pos_qty

        class _MockContext:
            def getState(self, getPositions=True):
                return _MockState()

        class _MockSim:
            def __init__(self):
                self.topology = topo
                self.context = _MockContext()

        m2 = from_openmm(_MockSim(), ligand_resname='AQ4')
        assert _contact_residue_set(m2) == ref_res

    def test_pandamap_reporter_live_simulation_with_femtosecond_integrator(self, tmp_path):
        """PandaMapReporter streams OpenMM frames to DCD, converts fs step size cleanly, and runs Rust analysis."""
        topo, coords_nm = _build_mock_openmm_from_1m17()
        rng = np.random.default_rng(7)

        class _MockIntegrator:
            def getStepSize(self):
                # Standard OpenMM 2 fs timestep -> 5000 steps = 10 ps per frame
                return _MockQuantity(2.0, 'femtosecond')

        class _MockSim:
            def __init__(self):
                self.topology = topo
                self.integrator = _MockIntegrator()
                self.currentStep = 0

        class _MockState:
            def __init__(self, pos_nm, time_ps):
                self._pos = _MockQuantity(pos_nm, 'nanometer')
                self._t = _MockQuantity(time_ps, 'picosecond')
            def getPositions(self):
                return self._pos
            def getTime(self):
                return self._t
            def getPeriodicBoxVectors(self):
                return _MockQuantity(np.diag([8.5, 8.5, 8.5]), 'nanometer')

        out_dir = str(tmp_path / 'reporter_out')
        rep = PandaMapReporter(
            output_dir=out_dir,
            report_interval=5000,
            ligand_resname='AQ4',
            stride=3,
            diagrams=('modern',),
            dpi=80,
            write_chord=False,
        )
        sim = _MockSim()

        # Verify OpenMM 6-tuple Reporter contract: default enforcePeriodicBox=None
        # (auto-wraps PBC systems and never wraps vacuum/GBSA into 2 nm dummy boxes)
        nxt = rep.describeNextReport(sim)
        assert nxt == (5000, True, False, False, False, None)

        for i in range(6):
            sim.currentStep = (i + 1) * 5000
            jitter_nm = rng.normal(0.0, 0.008, size=coords_nm.shape)
            rep.report(sim, _MockState(coords_nm + jitter_nm, time_ps=(i + 1) * 10.0))

        assert rep.frames_recorded == 6
        assert rep._inferred_dt_ps == pytest.approx(10.0)

        result = rep.finalize()
        assert result['n_frames'] == 6
        assert os.path.isfile(result['summary_csv'])
        assert os.path.isfile(result['occupancy_csv'])
        assert os.path.isfile(result['occupancy_map_png'])
        assert len(result['snapshots']) == 2
        with open(result['summary_csv'], encoding='utf-8') as fh:
            rows = list(csv.DictReader(fh))
        # OpenMM DCDReporter convention: firstStep=5000 (10 ps), dt=10 ps -> frame 0 = 0.010 ns, frame 5 = 0.060 ns
        assert float(rows[0]['time_ns']) == pytest.approx(0.010, abs=1e-4)
        assert float(rows[5]['time_ns']) == pytest.approx(0.060, abs=1e-4)

    def test_vacuum_dcd_and_xray_altloc_reconciliation(self, tmp_path):
        """Non-periodic vacuum DCD (has_unit_cell=False) and X-ray PDB altloc 'B' reconciliation."""
        _, coords_nm = _build_mock_openmm_from_1m17()
        coords_a = coords_nm * 10.0  # BioPython primary conformers: 2546 atoms vs 2560 lines in raw 1m17.pdb!
        dcd_vac = str(tmp_path / 'vacuum_primary.dcd')
        with DcdWriter(dcd_vac, natoms=len(coords_a), dt_ps=100.0, has_unit_cell=False) as dw:
            for i in range(4):
                dw.write_frame(coords_a + 0.01 * i)

        # Pair raw X-ray example/1m17.pdb (2560 atom lines incl. 14 altloc 'B') with 2546-atom OpenMM DCD!
        res = analyze_openmm_trajectory(
            PDB_1M17,
            dcd_vac,
            output_dir=str(tmp_path / 'altloc_out'),
            ligand_resname='AQ4',
            diagrams=(),
            write_chord=False,
            write_occupancy_map=False,
        )
        assert res['n_frames'] == 4

    def test_h5_bridge_optional_dependency_or_roundtrip(self, tmp_path):
        """Test .h5 conversion if h5py is installed, otherwise verify clean helpful ImportError."""
        h5_path = str(tmp_path / 'openmm.h5')
        try:
            import h5py
        except ImportError:
            with open(h5_path, 'wb') as fh:
                fh.write(b'stub')
            with pytest.raises(ImportError, match="h5py"):
                analyze_openmm_trajectory(PDB_1M17, h5_path, output_dir=str(tmp_path / 'h5_err'))
            return

        _, coords_nm = _build_mock_openmm_from_1m17()
        with h5py.File(h5_path, 'w') as h5:
            h5.create_dataset('coordinates', data=np.stack([coords_nm, coords_nm + 0.005], axis=0))
            h5.create_dataset('time', data=np.array([0.0, 100.0]))
            h5.create_dataset('cell_lengths', data=np.array([[8.0, 8.0, 8.0], [8.0, 8.0, 8.0]]))
        res = analyze_openmm_trajectory(
            PDB_1M17, h5_path, output_dir=str(tmp_path / 'h5_ok'),
            ligand_resname='AQ4', diagrams=(), write_chord=False, write_occupancy_map=False,
        )
        assert res['n_frames'] == 2
