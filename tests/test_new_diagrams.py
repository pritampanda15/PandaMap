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
