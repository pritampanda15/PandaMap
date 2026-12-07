"""
Tests for:
1. Native Rust AMBER MD support: NetCDF-3 (.nc/.ncdf), .prmtop/.parm7 topology,
   ASCII .mdcrd, and .rst7/.inpcrd coordinate files.
2. AlphaFold 3 / Boltz-1/2 / Chai-1 confidence overlays (pLDDT, interface PAE,
   ipTM, pTM) on the modern 2D interaction diagram and JSON export.
"""
import csv
import json
import os
import subprocess
import sys

import numpy as np
import pytest

from pandamap import (
    HybridProtLigMapper,
    analyze_md_trajectory,
    load_confidence_data,
)
from pandamap.rust_engine import find_rust_engine


EXAMPLE_1M17 = os.path.join(os.path.dirname(__file__), "..", "example", "1m17.pdb")
needs_1m17 = pytest.mark.skipif(
    not os.path.exists(EXAMPLE_1M17), reason="example/1m17.pdb not available"
)


def _write_minimal_prmtop(path, residues):
    """
    Write a valid AMBER prmtop from a list of (resname, [(atom_name, atomic_num, mass), ...]).
    """
    atom_names = []
    atomic_nums = []
    masses = []
    res_labels = []
    res_ptrs = []
    ptr = 1
    for rname, atoms in residues:
        res_labels.append(rname)
        res_ptrs.append(ptr)
        for aname, z, mass in atoms:
            atom_names.append(aname)
            atomic_nums.append(z)
            masses.append(mass)
        ptr += len(atoms)

    natoms = len(atom_names)
    nres = len(res_labels)
    pointers = [0] * 31
    pointers[0] = natoms
    pointers[11] = nres

    lines = [
        "%VERSION  VERSION_STAMP = V0001.000  DATE = 12/07/26  09:00:00",
        "%FLAG TITLE",
        "%FORMAT(20a4)",
        "PandaMap AMBER test topology",
        "%FLAG POINTERS",
        "%FORMAT(10I8)",
    ]
    for i in range(0, len(pointers), 10):
        lines.append("".join(f"{v:8d}" for v in pointers[i:i + 10]))

    lines += ["%FLAG ATOM_NAME", "%FORMAT(20a4)"]
    for i in range(0, natoms, 20):
        lines.append("".join(f"{s:<4.4}" for s in atom_names[i:i + 20]))

    lines += ["%FLAG MASS", "%FORMAT(5E16.8)"]
    for i in range(0, natoms, 5):
        lines.append("".join(f"{m:16.8E}" for m in masses[i:i + 5]))

    lines += ["%FLAG RESIDUE_LABEL", "%FORMAT(20a4)"]
    for i in range(0, nres, 20):
        lines.append("".join(f"{s:<4.4}" for s in res_labels[i:i + 20]))

    lines += ["%FLAG RESIDUE_POINTER", "%FORMAT(10I8)"]
    for i in range(0, nres, 10):
        lines.append("".join(f"{p:8d}" for p in res_ptrs[i:i + 10]))

    lines += ["%FLAG ATOMIC_NUMBER", "%FORMAT(10I8)"]
    for i in range(0, natoms, 10):
        lines.append("".join(f"{z:8d}" for z in atomic_nums[i:i + 10]))

    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


# ---------------------------------------------------------------------------
# 1. AMBER MD support (NetCDF-3, PRMTOP, MDCRD, RST7)
# ---------------------------------------------------------------------------

@needs_1m17
def test_amber_netcdf_matches_xtc_and_generates_occupancy_and_movie(tmp_path, monkeypatch):
    """AMBER NetCDF (.nc) matches XTC counts on 1M17 and works with --every + --movie."""
    exe = find_rust_engine(auto_build=False)
    assert exe is not None, "pandamap-engine binary must be built"

    nc_path = tmp_path / "prod_2ns.nc"
    subprocess.run(
        [
            exe, "make-nc",
            "--topology", EXAMPLE_1M17,
            "--output", str(nc_path),
            "--frames", "21",
            "--dt-ps", "100.0",
            "--jitter", "0.20",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    assert nc_path.read_bytes()[:4] == b"CDF\x02"

    outdir = tmp_path / "amber_out"
    from pandamap.cli import main

    monkeypatch.setattr(
        sys,
        "argv",
        [
            "pandamap",
            EXAMPLE_1M17,
            "--traj", str(nc_path),
            "--ligand", "AQ4",
            "--every", "1ns",
            "--outdir", str(outdir),
            "--diagrams", "modern",
            "--movie",
            "--movie-frames", "8",
            "--dpi", "70",
            "--quiet",
        ],
    )
    assert main() == 0

    with open(outdir / "trajectory_summary.csv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 21
    assert float(rows[0]["time_ns"]) == pytest.approx(0.0)
    assert float(rows[-1]["time_ns"]) == pytest.approx(2.0)

    # Frame 0 (zero jitter? phase=0, small sin offsets) has EGFR MET769 H-bond in occupancy
    with open(outdir / "contact_occupancy.csv", encoding="utf-8") as fh:
        crows = list(csv.DictReader(fh))
    assert any(r["residue"] == "MET" and int(r["resnum"]) == 769 for r in crows)

    assert (outdir / "trajectory_occupancy_map.png").stat().st_size > 5000
    assert (outdir / "trajectory_movie.gif").stat().st_size > 10000
    snap_dirs = sorted(p.name for p in (outdir / "snapshots").iterdir() if p.is_dir())
    assert snap_dirs == ["t_00000ns", "t_00001ns", "t_00002ns"]


def test_amber_prmtop_with_mdcrd_rst7_and_netcdf(tmp_path):
    """Coordinate-free AMBER .prmtop hydrates Frame 0 coords from .mdcrd, .rst7, and .nc."""
    # Residue 1: THR (OG1 H-bond partner), Residue 2: NA+ (ion, must be ignored),
    # Residue 3: WAT (bridging water), Residue 4: LIG (O1, C1, C2)
    residues = [
        ("THR", [("N", 7, 14.01), ("CA", 6, 12.01), ("OG1", 8, 16.00)]),
        ("NA+", [("NA+", 11, 22.99)]),
        ("WAT", [("O", 8, 16.00), ("H1", 1, 1.008), ("H2", 1, 1.008)]),
        ("LIG", [("O1", 8, 16.00), ("C1", 6, 12.01), ("C2", 6, 12.01)]),
    ]
    prmtop = tmp_path / "complex.prmtop"
    _write_minimal_prmtop(prmtop, residues)

    # 10 atoms: THR OG1 at (12.0, 12.0, 10.0), LIG O1 at (14.85, 12.0, 10.0) -> 2.85 A H-bond
    f0 = [
        (10.0, 10.0, 10.0), (11.0, 11.0, 10.0), (12.0, 12.0, 10.0),
        (35.0, 35.0, 35.0),
        (25.0, 25.0, 25.0), (25.9, 25.0, 25.0), (25.0, 25.9, 25.0),
        (14.85, 12.0, 10.0), (15.85, 12.8, 10.0), (16.85, 12.0, 10.0),
    ]
    f1 = list(f0)
    f1[7] = (15.05, 12.0, 10.0)  # 3.05 A H-bond in frame 1

    # 1) ASCII .mdcrd with periodic box line
    mdcrd = tmp_path / "prod.mdcrd"
    with open(mdcrd, "w", encoding="utf-8") as fh:
        fh.write("PandaMap AMBER mdcrd test\n")
        for frame in (f0, f1):
            flat = [c for xyz in frame for c in xyz]
            for i in range(0, len(flat), 10):
                fh.write("".join(f"{v:8.3f}" for v in flat[i:i + 10]) + "\n")
            fh.write(f"{50.0:8.3f}{50.0:8.3f}{50.0:8.3f}\n")

    res_mdcrd = analyze_md_trajectory(
        topology_file=str(prmtop),
        traj_file=str(mdcrd),
        output_dir=str(tmp_path / "out_mdcrd"),
        dt_ps=50.0,
        diagrams=(),
        write_timeline=False,
        write_occupancy_map=True,
        dpi=72,
    )
    assert res_mdcrd["n_frames"] == 2
    assert res_mdcrd["ligand"]["name"] == "LIG"
    with open(res_mdcrd["summary_csv"], encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 2
    assert int(rows[0]["hydrogen_bonds"]) == 1
    assert int(rows[1]["hydrogen_bonds"]) == 1
    assert float(rows[1]["time_ps"]) == pytest.approx(50.0)
    assert os.path.isfile(res_mdcrd["occupancy_map_png"])

    # 2) ASCII .rst7 restart file
    rst7 = tmp_path / "complex.rst7"
    flat0 = [c for xyz in f0 for c in xyz]
    with open(rst7, "w", encoding="utf-8") as fh:
        fh.write("PandaMap AMBER rst7 test\n")
        fh.write(f"{len(f0):6d}  125.0000000\n")
        for i in range(0, len(flat0), 6):
            fh.write("".join(f"{v:12.7f}" for v in flat0[i:i + 6]) + "\n")

    res_rst = analyze_md_trajectory(
        topology_file=str(prmtop),
        traj_file=str(rst7),
        output_dir=str(tmp_path / "out_rst7"),
        diagrams=(),
        write_timeline=False,
        write_occupancy_map=False,
    )
    assert res_rst["n_frames"] == 1
    with open(res_rst["summary_csv"], encoding="utf-8") as fh:
        r0 = next(csv.DictReader(fh))
    assert int(r0["hydrogen_bonds"]) == 1
    assert float(r0["time_ps"]) == pytest.approx(125.0)

    # 3) NetCDF-4/HDF5 header produces a clear actionable message
    hdf_nc = tmp_path / "hdf5_not_nc3.nc"
    hdf_nc.write_bytes(b"\x89HDF\r\n\x1a\n" + b"\x00" * 64)
    with pytest.raises(RuntimeError, match="NetCDF-4/HDF5"):
        analyze_md_trajectory(
            topology_file=str(prmtop),
            traj_file=str(hdf_nc),
            output_dir=str(tmp_path / "out_hdf"),
            diagrams=(),
        )


# ---------------------------------------------------------------------------
# 2. AlphaFold 3 / Boltz / Chai-1 confidence overlays (pLDDT & PAE)
# ---------------------------------------------------------------------------

def _make_plddt_pdb(src_pdb, dst_pdb, scale=1.0):
    """Copy a PDB and write synthetic AlphaFold-like pLDDT values into the B-factor column."""
    out_lines = []
    for line in open(src_pdb, encoding="utf-8"):
        if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 66:
            resnum = int(line[22:26].strip() or "0")
            if line.startswith("HETATM"):
                # Vary ligand atom pLDDT from high (93) to moderate (64) across atoms
                serial = int(line[6:11].strip() or "0")
                bval = (94.0 if serial % 3 != 0 else 66.0) * scale
            else:
                # High pLDDT on hinge MET769 (96), confident (82), low (58), very low (44)
                if resnum == 769:
                    bval = 96.0 * scale
                elif resnum % 4 == 0:
                    bval = 82.0 * scale
                elif resnum % 4 == 1:
                    bval = 58.0 * scale
                else:
                    bval = 91.0 * scale
            line = f"{line[:60]}{bval:6.2f}{line[66:]}"
        out_lines.append(line)
    dst_pdb.write_text("".join(out_lines), encoding="utf-8")


@needs_1m17
def test_confidence_bfactor_plddt_and_af3_pae_overlay(tmp_path, monkeypatch):
    """--plddt (B-factors) and --confidence (AF3 full_data + summary JSON) render cleanly."""
    import matplotlib.pyplot as plt

    pdb_100 = tmp_path / "af3_1m17.pdb"
    _make_plddt_pdb(EXAMPLE_1M17, pdb_100, scale=1.0)

    mapper = HybridProtLigMapper(str(pdb_100), ligand_resname="AQ4")
    mapper.detect_interactions()

    # Build a matching AF3 full_data_0.json + sibling summary_confidences_0.json
    token_chains = []
    token_resids = []
    prot_res_order = []
    lig_heavy = [a for a in mapper.ligand_atoms if a.element.strip().upper() != "H"]

    for chain in mapper.model:
        for res in chain:
            if res.id[0] == " ":
                token_chains.append(chain.id)
                token_resids.append(int(res.id[1]))
                prot_res_order.append((res.resname.strip(), int(res.id[1]), chain.id))
    lig_chain = mapper.ligand_residue.get_parent().id
    lig_resnum = int(mapper.ligand_residue.id[1])
    lig_start_tok = len(token_chains)
    for _ in lig_heavy:
        token_chains.append(lig_chain)
        token_resids.append(lig_resnum)

    n_tok = len(token_chains)
    pae = np.full((n_tok, n_tok), 3.2, dtype=float)
    # Give MET769 crisp 1.6 A PAE to ligand and LEU694 moderate 8.4 A PAE
    for idx, (rname, rnum, _) in enumerate(prot_res_order):
        if rname == "MET" and rnum == 769:
            pae[idx, lig_start_tok:] = 1.6
            pae[lig_start_tok:, idx] = 1.6
        elif rname == "LEU" and rnum == 694:
            pae[idx, lig_start_tok:] = 8.4
            pae[lig_start_tok:, idx] = 8.4

    af3_full = tmp_path / "egfr_full_data_0.json"
    af3_sum = tmp_path / "egfr_summary_confidences_0.json"
    af3_full.write_text(
        json.dumps({
            "token_chain_ids": token_chains,
            "token_res_ids": token_resids,
            "pae": pae.tolist(),
        }),
        encoding="utf-8",
    )
    af3_sum.write_text(
        json.dumps({
            "iptm": 0.89,
            "ptm": 0.93,
            "ranking_score": 0.90,
            "fraction_disordered": 0.02,
        }),
        encoding="utf-8",
    )

    conf = load_confidence_data(mapper, str(af3_full))
    assert conf["source"] == "AlphaFold 3"
    assert conf["has_pae"] is True
    assert conf["iptm"] == pytest.approx(0.89)
    assert conf["ptm"] == pytest.approx(0.93)
    assert conf["residue_plddt"][("MET", 769, "A")] == pytest.approx(96.0, abs=0.1)
    assert conf["residue_pae"][("MET", 769, "A")] == pytest.approx(1.6, abs=0.05)
    assert conf["residue_pae"][("LEU", 694, "A")] == pytest.approx(8.4, abs=0.05)

    # Render SVG (light & dark) and verify text nodes + JSON export
    svg_light = tmp_path / "af3_light.svg"
    svg_dark = tmp_path / "af3_dark.svg"
    with plt.rc_context({"svg.fonttype": "none"}):
        mapper.visualize(output_file=str(svg_light), style="modern", confidence=str(af3_full))
        mapper.visualize(
            output_file=str(svg_dark), style="modern", color_scheme="dark", confidence=str(af3_full)
        )

    light_txt = svg_light.read_text(encoding="utf-8")
    assert "AlphaFold 3" in light_txt
    assert "ipTM 0.89" in light_txt
    assert "pTM 0.93" in light_txt
    assert "pLDDT 96" in light_txt
    assert "PAE 1.6 Å" in light_txt
    assert "#16181b" in svg_dark.read_text(encoding="utf-8").lower()

    # CLI end-to-end with --confidence and --json
    from pandamap.cli import main

    cli_out = tmp_path / "cli_af3"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "pandamap",
            str(pdb_100),
            "--ligand", "AQ4",
            "--diagrams", "modern",
            "--confidence", str(af3_full),
            "--json",
            "--outdir", str(cli_out),
            "--dpi", "90",
            "--quiet",
        ],
    )
    assert main() == 0
    assert (cli_out / "af3_1m17_interactions.png").stat().st_size > 10_000
    jdata = json.loads((cli_out / "af3_1m17_interactions.json").read_text(encoding="utf-8"))
    assert jdata["confidence"]["source"] == "AlphaFold 3"
    assert jdata["confidence"]["iptm"] == pytest.approx(0.89)
    assert jdata["confidence"]["residues"]["MET769:A"]["plddt"] == pytest.approx(96.0, abs=0.1)
    assert jdata["confidence"]["residues"]["MET769:A"]["interface_pae_A"] == pytest.approx(1.6, abs=0.05)


@needs_1m17
def test_confidence_boltz_and_chai_npz_formats(tmp_path):
    """Boltz directory (0-1 pLDDT + PAE npz + confidence json) and Chai-1 scores.npz load cleanly."""
    pdb_01 = tmp_path / "boltz_1m17.pdb"
    _make_plddt_pdb(EXAMPLE_1M17, pdb_01, scale=0.01)  # 0-1 B-factor scale!

    mapper = HybridProtLigMapper(str(pdb_01), ligand_resname="AQ4")
    mapper.detect_interactions()

    # Auto-normalized B-factor pLDDT (0-1 -> 0-100)
    bf_conf = load_confidence_data(mapper, None)
    assert bf_conf["residue_plddt"][("MET", 769, "A")] == pytest.approx(96.0, abs=0.5)

    # Boltz output directory
    boltz_dir = tmp_path / "boltz_preds"
    boltz_dir.mkdir()
    n_prot = sum(1 for ch in mapper.model for r in ch if r.id[0] == " ")
    n_het = sum(
        1
        for ch in mapper.model
        for r in ch
        if r.id[0] != " " and r.id[0] != "W" and r.resname.strip().upper() not in ("HOH", "WAT")
        for a in r
        if a.element.strip().upper() != "H"
    )
    n_tok = n_prot + n_het
    np.savez(boltz_dir / "pae_egfr_model_0.npz", pae=np.full((n_tok, n_tok), 2.4, dtype=np.float32))
    np.savez(boltz_dir / "plddt_egfr_model_0.npz", plddt=np.full((n_tok,), 0.88, dtype=np.float32))
    (boltz_dir / "confidence_egfr_model_0.json").write_text(
        json.dumps({"confidence_score": 0.91, "ptm": 0.90, "iptm": 0.85, "ligand_iptm": 0.87}),
        encoding="utf-8",
    )
    bconf = load_confidence_data(mapper, str(boltz_dir / "pae_egfr_model_0.npz"))
    assert bconf["source"] == "Boltz"
    assert bconf["iptm"] == pytest.approx(0.87)
    assert bconf["mean_ligand_plddt"] == pytest.approx(88.0, abs=0.2)
    assert bconf["mean_interface_pae"] == pytest.approx(2.4, abs=0.05)

    # Chai-1 scores.model_idx_0.npz
    chai_npz = tmp_path / "scores.model_idx_0.npz"
    np.savez(
        chai_npz,
        pae=np.full((1, n_tok, n_tok), 4.1, dtype=np.float32),
        iptm=np.array([0.81], dtype=np.float32),
        ptm=np.array([0.86], dtype=np.float32),
        aggregate_score=np.array([0.82], dtype=np.float32),
    )
    cconf = load_confidence_data(mapper, str(chai_npz))
    assert cconf["source"] == "Chai-1"
    assert cconf["iptm"] == pytest.approx(0.81, abs=1e-3)
    assert cconf["ptm"] == pytest.approx(0.86, abs=1e-3)
    assert cconf["mean_interface_pae"] == pytest.approx(4.1, abs=0.05)


@needs_1m17
def test_publication_plate_xray_and_cli_and_notebook_valid(tmp_path, monkeypatch):
    """Publication plate writes vector SVG, caption, and the Jupyter Studio notebook is valid."""
    import ast
    from pathlib import Path
    from pandamap.cli import main

    outdir = tmp_path / "pub_out"
    pub_svg = outdir / "fig1_nature.svg"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "pandamap",
            EXAMPLE_1M17,
            "--ligand", "AQ4",
            "--diagrams", "modern",
            "--pocket-contour",
            "--pub-figure", str(pub_svg),
            "--journal", "nature",
            "--outdir", str(outdir),
            "--dpi", "90",
            "--quiet",
        ],
    )
    assert main() == 0
    assert pub_svg.is_file() and pub_svg.stat().st_size > 15_000
    svg_txt = pub_svg.read_text(encoding="utf-8")
    assert "Contact distance validation" in svg_txt
    assert "MET 769" in svg_txt

    cap_path = outdir / "fig1_nature_caption.txt"
    assert cap_path.is_file()
    cap_txt = cap_path.read_text(encoding="utf-8")
    assert "MET769" in cap_txt and "NATURE" in cap_txt

    # Validate the Interactive Studio Jupyter Notebook JSON & Python syntax
    nb_path = Path(__file__).resolve().parent.parent / "notebooks" / "PandaMap_Interactive_Studio.ipynb"
    assert nb_path.is_file()
    nb = json.loads(nb_path.read_text(encoding="utf-8"))
    assert nb["nbformat"] == 4
    code_cells = [c for c in nb["cells"] if c.get("cell_type") == "code"]
    assert len(code_cells) >= 5
    for idx, cell in enumerate(code_cells):
        src = "".join(cell["source"])
        ast.parse(src, filename=f"notebook_cell_{idx}.py")
