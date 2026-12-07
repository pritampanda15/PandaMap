"""Pocket globe, hydration network map and difference diagram."""
import math
import sys

import numpy as np
import pytest

from pandamap import (HybridProtLigMapper, difference_table, draw_difference_diagram,
                      draw_hydration_map, draw_pocket_globe, hydration_network)
from pandamap.pocket_globe import _lonlat, wall_distance_map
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


def test_wall_distance_points_at_the_protein(tmp_path):
    mapper = _mapper(tmp_path, "g.pdb", GOOD_HBOND)
    lon_edges, lat_edges, distance, frame, centre = wall_distance_map(mapper)

    def cell(xyz):
        lon, lat = _lonlat(((np.asarray(xyz) - centre) @ frame.T)[None])
        i = min(np.searchsorted(lat_edges, lat[0]) - 1, len(lat_edges) - 2)
        j = min(np.searchsorted(lon_edges, lon[0]) - 1, len(lon_edges) - 2)
        return distance[i, j]

    n_atom = np.array([10.0, 10.0, 10.0])           # SER 39 N, 3.4 A from the ligand centre
    assert cell(n_atom) == pytest.approx(np.linalg.norm(n_atom - centre), abs=0.2)
    assert math.isnan(cell(2 * centre - n_atom))    # the opposite side is open


def test_new_diagrams_render(tmp_path):
    waters = _mapper(tmp_path, "w2.pdb", TWO_WATER_BRIDGE)
    good, bad = _mapper(tmp_path, "g.pdb", GOOD_HBOND), _mapper(tmp_path, "b.pdb", BAD_HBOND)
    outputs = [
        draw_pocket_globe(waters, str(tmp_path / "globe.png"), dpi=40),
        draw_hydration_map(waters, str(tmp_path / "hyd.png"), dpi=40),
        draw_hydration_map(good, str(tmp_path / "dry.png"), dpi=40, shade_by="bfactor"),
        draw_difference_diagram(good, bad, str(tmp_path / "diff.png"), dpi=40),
        waters.visualize(str(tmp_path / "v_globe.png"), dpi=40, style="globe"),
        waters.visualize(str(tmp_path / "v_hyd.png"), dpi=40, style="hydration",
                         color_scheme="dark"),
    ]
    for path in outputs:
        assert (tmp_path / path).stat().st_size > 1000
    with pytest.raises(ValueError, match="globe"):
        waters.visualize(str(tmp_path / "x.png"), style="bogus")


def test_cli_compare_writes_difference_diagram(tmp_path, monkeypatch):
    from pandamap.cli import main
    good, bad = _write(tmp_path, "good.pdb", GOOD_HBOND), _write(tmp_path, "bad.pdb", BAD_HBOND)
    monkeypatch.setattr(sys, "argv", ["pandamap", good, "--ligand", "LIG", "--diagrams", "none",
                                      "--compare", bad, "--dpi", "40", "-O", str(tmp_path)])
    assert main() == 0
    assert (tmp_path / "good_vs_bad_difference.png").stat().st_size > 1000
