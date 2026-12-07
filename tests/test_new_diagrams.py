"""Chord diagram, hydration network map and difference diagram."""
import sys

import pytest

from pandamap import (HybridProtLigMapper, chord_data, difference_table, draw_chord_diagram,
                      draw_difference_diagram, draw_hydration_map, hydration_network)
from test_interaction_regressions import BAD_HBOND, GOOD_HBOND, TWO_WATER_BRIDGE, _write


def _mapper(tmp_path, name, body):
    mapper = HybridProtLigMapper(_write(tmp_path, name, body), ligand_resname="LIG")
    mapper.detect_interactions()
    return mapper


def test_hydration_network_follows_the_two_water_bridge(tmp_path):
    net = hydration_network(_mapper(tmp_path, "w2.pdb", TWO_WATER_BRIDGE))
    assert [w.get_parent().id[1] for w in net["shell1"]] == [2]
    assert [w.get_parent().id[1] for w in net["shell2"]] == [1]
    assert sorted(kind for *_, kind in net["edges"]) == ["ligand", "protein", "water"]
    assert all(d == pytest.approx(2.8, abs=0.01) for _, _, d, _ in net["edges"])
    assert len(net["bridge_pairs"]) == 3          # ligand-W2, W2-W1, W1-protein


def test_difference_table_statuses(tmp_path):
    good, bad = _mapper(tmp_path, "g.pdb", GOOD_HBOND), _mapper(tmp_path, "b.pdb", BAD_HBOND)
    status = lambda a, b: {(r["resnum"], r["type"]): r["status"] for r in difference_table(a, b)}
    assert status(good, bad)[(39, "hydrogen_bonds")] == "a"
    assert status(bad, good)[(39, "hydrogen_bonds")] == "b"
    assert set(status(good, good).values()) == {"both"}


def test_difference_table_matches_renamed_chain_and_mutated_residue(tmp_path):
    good = _mapper(tmp_path, "g.pdb", GOOD_HBOND)
    other = _mapper(tmp_path, "m.pdb", GOOD_HBOND.replace("SER A", "THR C"))
    (row,) = [r for r in difference_table(good, other) if r["type"] == "hydrogen_bonds"]
    assert (row["status"], row["chain"], row["name_a"], row["name_b"]) == ("both", "", "SER", "THR")


def test_chord_data_one_link_per_contact(tmp_path):
    mapper = _mapper(tmp_path, "w2.pdb", TWO_WATER_BRIDGE)
    nodes, links = chord_data(mapper)
    n_contacts = sum(len(v) for v in mapper.interactions.values())
    assert len(links) == n_contacts
    assert sum(n["n"] for n in nodes if n["side"] == "ligand") == n_contacts
    (bridge,) = [ln for ln in links if ln["type"] == "water_bridges"]
    assert (nodes[bridge["ligand"]]["label"], nodes[bridge["residue"]]["label"]) == ("N1", "GLY 10")
    assert "2.80 Å" in bridge["text"]


def test_chord_html_is_self_contained_and_interactive(tmp_path):
    mapper = _mapper(tmp_path, "w2.pdb", TWO_WATER_BRIDGE)
    png = draw_chord_diagram(mapper, str(tmp_path / "chord.png"), dpi=40)
    page = (tmp_path / "chord.html").read_text(encoding="utf-8")
    assert png.endswith("chord.png") and (tmp_path / "chord.png").stat().st_size > 1000
    assert page.count('class="chord ') == len(chord_data(mapper)[1])
    assert 'data-type="water_bridges"' in page and "Download SVG" in page
    assert "<script src" not in page and "https://" not in page     # works offline
    only = draw_chord_diagram(mapper, str(tmp_path / "only.html"))
    assert only.endswith("only.html") and not (tmp_path / "only.png").exists()


BENZENE_PHENOL = """
HETATM    1  C1  LIG A   1       1.390   0.000   0.000  1.00 20.00           C
HETATM    2  C2  LIG A   1       0.695   1.204   0.000  1.00 20.00           C
HETATM    3  C3  LIG A   1      -0.695   1.204   0.000  1.00 20.00           C
HETATM    4  C4  LIG A   1      -1.390   0.000   0.000  1.00 20.00           C
HETATM    5  C5  LIG A   1      -0.695  -1.204   0.000  1.00 20.00           C
HETATM    6  C6  LIG A   1       0.695  -1.204   0.000  1.00 20.00           C
HETATM    7  O1  LIG A   1       2.750   0.000   0.000  1.00 20.00           O
END
"""

OCCUPANCY_CSV = """chain,residue,resnum,label,interaction_type,ligand_atom,ligand_element,protein_atom,n_frames,occupancy_pct,residue_occupancy_pct,mean_dist_A
A,PHE,10,PHE10:A,pi_pi_stacking,C2,C,CG,80,80.0,85.0,3.90
A,LEU,20,LEU20:A,alkyl_pi,C5,C,CD1,40,40.0,40.0,4.10
A,SER,30,SER30:A,hydrogen_bonds,O1,O,OG,90,90.0,90.0,2.80
A,GLY,40,GLY40:A,hydrophobic,C4,C,CA,5,5.0,5.0,4.40
"""


def test_occupancy_chord_weights_and_rings(tmp_path):
    from pandamap import draw_occupancy_chord, occupancy_chord_data
    lig = _write(tmp_path, "lig.pdb", BENZENE_PHENOL)
    occ = tmp_path / "contact_occupancy.csv"
    occ.write_text(OCCUPANCY_CSV)
    nodes, links = occupancy_chord_data(str(occ), lig, min_occupancy=10)
    assert sorted(ln["weight"] for ln in links) == [0.4, 0.8, 0.9]     # GLY 40 (5%) dropped
    ring = [n for n in nodes if n["label"] == "Ring 1"]
    assert len(ring) == 1 and ring[0]["n"] == pytest.approx(1.2)        # C2 and C5: one ring
    labels = {n["label"] for n in nodes if n["side"] == "protein"}
    assert labels == {"PHE 10 · 85%", "LEU 20 · 40%", "SER 30 · 90%"}
    out = draw_occupancy_chord(str(occ), lig, str(tmp_path / "traj_chord.png"), dpi=40,
                               n_frames=100, time_span_ns=10)
    page = (tmp_path / "traj_chord.html").read_text(encoding="utf-8")
    assert (tmp_path / out).stat().st_size > 1000 and "90.0% of frames" in page


def test_new_diagrams_render(tmp_path):
    waters = _mapper(tmp_path, "w2.pdb", TWO_WATER_BRIDGE)
    good, bad = _mapper(tmp_path, "g.pdb", GOOD_HBOND), _mapper(tmp_path, "b.pdb", BAD_HBOND)
    outputs = [
        draw_hydration_map(waters, str(tmp_path / "hyd.png"), dpi=40),
        draw_hydration_map(good, str(tmp_path / "dry.png"), dpi=40, shade_by="bfactor"),
        draw_difference_diagram(good, bad, str(tmp_path / "diff.png"), dpi=40),
        waters.visualize(str(tmp_path / "v_chord.svg"), style="chord"),
        waters.visualize(str(tmp_path / "v_hyd.png"), dpi=40, style="hydration",
                         color_scheme="dark"),
    ]
    for path in outputs:
        assert (tmp_path / path).stat().st_size > 1000
    with pytest.raises(ValueError, match="chord"):
        waters.visualize(str(tmp_path / "x.png"), style="bogus")


def test_cli_compare_writes_difference_diagram(tmp_path, monkeypatch):
    from pandamap.cli import main
    good, bad = _write(tmp_path, "good.pdb", GOOD_HBOND), _write(tmp_path, "bad.pdb", BAD_HBOND)
    monkeypatch.setattr(sys, "argv", ["pandamap", good, "--ligand", "LIG", "--diagrams", "none",
                                      "--compare", bad, "--dpi", "40", "-O", str(tmp_path)])
    assert main() == 0
    assert (tmp_path / "good_vs_bad_difference.png").stat().st_size > 1000


FINGERPRINTS_CSV = """frame_idx,time_ns,PHE10:A:pi_pi_stacking,LEU20:A:alkyl_pi,SER30:A:hydrogen_bonds,GLY40:A:hydrophobic
0,0.0,1,0,1,0
1,0.5,1,1,1,0
2,1.0,0,1,1,0
3,1.5,1,0,0,1
4,2.0,1,1,1,0
"""


def test_animated_occupancy_chord_html_and_gif(tmp_path):
    import json, re
    from PIL import Image
    from pandamap import create_chord_movie, draw_occupancy_chord

    lig = _write(tmp_path, "lig.pdb", BENZENE_PHENOL)
    occ = tmp_path / "contact_occupancy.csv"
    occ.write_text(OCCUPANCY_CSV)
    fp = tmp_path / "trajectory_fingerprints.csv"
    fp.write_text(FINGERPRINTS_CSV)

    out = draw_occupancy_chord(
        str(occ), lig, str(tmp_path / "anim_chord.png"), dpi=40,
        n_frames=5, time_span_ns=2.0, fingerprints_csv=str(fp),
    )
    assert (tmp_path / out).stat().st_size > 1000
    page = (tmp_path / "anim_chord.html").read_text(encoding="utf-8")
    assert 'id="player"' in page and 'id="md-data"' in page and 'id="spark"' in page
    assert "Animate MD" in page and "<script src" not in page and "https://" not in page
    # Illustrator-safe scaled SVG font size (> 1px)
    m_font = re.search(r"#chord text \{\s*font-size:\s*([0-9.]+)px", page)
    assert m_font and float(m_font.group(1)) >= 2.0
    # Verify embedded timeline JSON matches 5 frames x 3 kept links
    m_json = re.search(r'<script id="md-data" type="application/json">(.*?)</script>', page)
    assert m_json
    payload = json.loads(m_json.group(1))
    assert len(payload["frames"]) == 5
    assert all(len(bits) == 3 for bits in payload["frames"])
    assert any("0" in bits and "1" in bits for bits in payload["frames"])

    # Animated GIF export (light + dark) + unsupported format guard
    gif = tmp_path / "chord_movie.gif"
    create_chord_movie(
        fingerprints_csv=str(fp), contact_occupancy_csv=str(occ), ligand_pdb=lig,
        output_file=str(gif), fps=5, max_frames=5, dpi=60,
    )
    assert gif.is_file() and gif.stat().st_size > 5000
    with Image.open(gif) as im:
        assert im.format == "GIF" and getattr(im, "n_frames", 1) == 5

    dark_gif = tmp_path / "chord_movie_dark.gif"
    create_chord_movie(
        fingerprints_csv=str(fp), contact_occupancy_csv=str(occ), ligand_pdb=lig,
        output_file=str(dark_gif), fps=5, max_frames=4, dpi=60, color_scheme="dark",
    )
    with Image.open(dark_gif) as im:
        assert getattr(im, "n_frames", 1) == 4

    with pytest.raises(ValueError, match="Unsupported chord movie format"):
        create_chord_movie(
            fingerprints_csv=str(fp), contact_occupancy_csv=str(occ), ligand_pdb=lig,
            output_file=str(tmp_path / "bad.avi"),
        )


NEW_STYLES = ("contour", "pharmacophore", "rdkit", "matrix", "sequence", "flow", "geometry")


@pytest.mark.parametrize("style", NEW_STYLES)
def test_new_styles_render(tmp_path, style):
    if style == "rdkit":
        pytest.importorskip("rdkit")
    mapper = _mapper(tmp_path, "w2.pdb", TWO_WATER_BRIDGE)
    out = mapper.visualize(str(tmp_path / f"{style}.png"), style=style, dpi=40,
                           color_scheme="dark" if style in ("pharmacophore", "geometry") else None)
    assert (tmp_path / out).stat().st_size > 1000


def test_collapse_sequence_merges_close_hits():
    from pandamap.contact_plots import collapse_sequence
    assert collapse_sequence([764, 694, 766, 772, 820, 702]) == [(694, 694), (702, 702),
                                                                  (764, 772), (820, 820)]


def test_detection_cutoffs_are_recorded(tmp_path):
    mapper = HybridProtLigMapper(_write(tmp_path, "g.pdb", GOOD_HBOND), ligand_resname="LIG")
    mapper.detect_interactions(ionic_cutoff=4.0)
    assert mapper.detection_cutoffs["ionic"] == 4.0
    assert mapper.detection_cutoffs["hydrogen_bonds"] == 3.5


def test_rdkit_bond_orders_from_structure_and_smiles(tmp_path):
    pytest.importorskip("rdkit")
    from Bio.PDB import PDBParser
    from pandamap.figure_parts import ligand_drawing
    from pandamap.rdkit_view import _molecule
    atoms = list(PDBParser(QUIET=True).get_structure("l", _write(tmp_path, "p.pdb", BENZENE_PHENOL))
                 .get_atoms())
    drawing = ligand_drawing(atoms)
    mol = _molecule(drawing, None)
    assert sum(b.GetIsAromatic() for b in mol.GetBonds()) == 6
    assert _molecule(drawing, "Oc1ccccc1").GetNumAtoms() == 7
    assert _molecule(drawing, "CCCC").GetNumAtoms() == 7         # bad template: warn, keep going


def test_cli_new_styles_and_all(tmp_path, monkeypatch):
    from pandamap.cli import _selected_diagrams, main
    assert {"pharmacophore", "geometry", "flow"} <= set(_selected_diagrams(["all"], []))
    path = _write(tmp_path, "w2.pdb", TWO_WATER_BRIDGE)
    monkeypatch.setattr(sys, "argv", ["pandamap", path, "--ligand", "LIG", "--diagrams", "contour",
                                      "flow", "--dpi", "40", "-O", str(tmp_path)])
    assert main() == 0
    assert (tmp_path / "w2_interactions.png").exists()
    assert (tmp_path / "w2_interactions_flow.png").exists()


def test_network_page_is_offline_and_has_every_contact(tmp_path):
    from pandamap import write_network_html
    mapper = _mapper(tmp_path, "w2.pdb", TWO_WATER_BRIDGE)
    page = open(write_network_html(mapper, str(tmp_path / "net.png")), encoding="utf-8").read()
    n_contacts = sum(len(v) for v in mapper.interactions.values())
    assert page.count('<line class="edge') == n_contacts and 'class="res r0"' in page
    assert "<script src" not in page and "https://" not in page


def test_vega_lite_and_plotly_specs(tmp_path):
    import json
    from pandamap import plotly_figure, write_plotly_html, write_vega_lite
    mapper = _mapper(tmp_path, "w2.pdb", TWO_WATER_BRIDGE)
    n_contacts = sum(len(v) for v in mapper.interactions.values())
    page = write_vega_lite(mapper, str(tmp_path / "c_vega.vl.json"))
    spec = json.load(open(tmp_path / "c_vega.vl.json", encoding="utf-8"))
    assert page.endswith("c_vega.html") and len(spec["data"]["values"]) == n_contacts
    assert spec["$schema"].endswith("vega-lite/v5.json") and len(spec["hconcat"]) == 2
    write_plotly_html(mapper, str(tmp_path / "c_plotly.html"))
    figure = json.load(open(tmp_path / "c_plotly.json", encoding="utf-8"))
    assert sum(len(t["x"]) for t in figure["data"]) == 2 * n_contacts      # matrix + distance
    go = pytest.importorskip("plotly.graph_objects")
    go.Figure(plotly_figure(mapper))                                       # a valid figure


def test_tikz_export_compiles(tmp_path):
    import shutil
    import subprocess
    from pandamap import write_tikz
    mapper = _mapper(tmp_path, "w2.pdb", TWO_WATER_BRIDGE)
    tex = open(write_tikz(mapper, str(tmp_path / "map.png")), encoding="utf-8").read()
    assert tex.count("\n\\draw[contact") == sum(len(v) for v in mapper.interactions.values())
    assert r"\begin{tikzpicture}" in tex and "π" not in tex and "Å" not in tex
    if shutil.which("pdflatex") is None:
        pytest.skip("no LaTeX")
    (tmp_path / "doc.tex").write_text("\\documentclass{article}\\usepackage{tikz}\\begin{document}"
                                      "\\input{map.tex}\\end{document}")
    run = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "doc.tex"],
                         cwd=tmp_path, capture_output=True, text=True, timeout=120)
    assert run.returncode == 0, run.stdout[-2000:]


def test_scene_scripts(tmp_path):
    from pandamap import write_chimerax_script, write_pymol_script
    mapper = _mapper(tmp_path, "w2.pdb", TWO_WATER_BRIDGE)
    cxc = open(write_chimerax_script(mapper, str(tmp_path / "s.png")), encoding="utf-8").read()
    assert cxc.startswith("# PandaMap") and 'open "' in cxc and cxc.rstrip().endswith("supersample 3")
    commands = [ln for ln in cxc.splitlines() if ln and not ln.startswith("#")]
    assert not any("  #" in ln for ln in commands)          # '#' would start a model spec
    distances = [ln for ln in commands if ln.startswith("distance /") or ln.startswith("distance #")]
    assert len(distances) == len(set(distances)) >= 3        # bridge via water: two legs
    pml = open(write_pymol_script(mapper, str(tmp_path / "s.png")), encoding="utf-8").read()
    assert "load " in pml and pml.count("\ndistance ") >= 3 and "ray=1" in pml


def test_cli_export(tmp_path, monkeypatch):
    from pandamap.cli import main
    path = _write(tmp_path, "w2.pdb", TWO_WATER_BRIDGE)
    monkeypatch.setattr(sys, "argv", ["pandamap", path, "--ligand", "LIG", "--diagrams", "none",
                                      "--export", "network", "vega", "plotly", "tikz", "chimerax",
                                      "pymol", "-O", str(tmp_path)])
    assert main() == 0
    for name in ("network.html", "vega.vl.json", "vega.html", "plotly.json", "plotly.html",
                 "tikz.tex", "chimerax.cxc", "pymol.pml"):
        assert (tmp_path / f"w2_interactions_{name}").stat().st_size > 200, name
