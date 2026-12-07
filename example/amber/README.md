# AMBER MD Trajectory Example (`.prmtop` + NetCDF-3 `.nc`)

Self-contained AMBER example built from EGFR kinase bound to erlotinib (PDB `1M17`, 2,560 atoms, 333 residues including `WAT` waters and `AQ4` ligand):

- `egfr_erlotinib.prmtop` (75 KB) — coordinate-free AMBER topology (`%FLAG POINTERS`, `ATOM_NAME`, `MASS`, `RESIDUE_LABEL`, `RESIDUE_POINTER`, `ATOMIC_NUMBER`).
- `prod_2ns.nc` (630 KB) — 21-frame, 2.0 ns AMBER NetCDF-3 64-bit Offset (`CDF\x02`) trajectory (`dt = 100 ps`).

## Run in One Command (No AMBER, `libnetcdf`, or MDAnalysis Needed)

```bash
pandamap example/amber/egfr_erlotinib.prmtop \
    --traj example/amber/prod_2ns.nc \
    --every 1ns \
    --movie --movie-frames 21 --movie-fps 5 \
    --diagrams modern \
    --outdir example/amber/outputs
```

## Outputs Generated

| File | Description |
|---|---|
| `outputs/trajectory_occupancy_map.png` | Dynamic 2D Occupancy Map showing persistent H-bonds, water bridges, ionic, and π-interactions across all 21 frames |
| `outputs/trajectory_movie.gif` | Animated 2D contact movie with locked ligand/residue seats & live timeline cursor |
| `outputs/trajectory_timeline.png` | Top residue occupancy (%), contact counts, and empirical interaction score over 0–2.0 ns |
| `outputs/trajectory_summary.csv` | Per-frame timestamps (`time_ps`, `time_ns`), scores, and interaction counts |
| `outputs/contact_occupancy.csv` | Per-`(residue, interaction_type)` occupancy (%) with dominant `ligand_atom` & `protein_atom` |
| `outputs/residue_occupancy.csv` | Ranked per-residue trajectory occupancy (%) |
| `outputs/trajectory_fingerprints.csv` | ML-ready binary `frame × (residue:interaction_type)` fingerprint matrix |
| `outputs/snapshots/t_00000ns/`, `t_00001ns/`, `t_00002ns/` | Extracted snapshot PDBs + PandaMap 2D interaction diagrams at 0, 1, and 2 ns |

<p align="center">
  <img src="outputs/trajectory_occupancy_map.png" alt="AMBER EGFR-erlotinib Dynamic 2D Occupancy Map" width="600">
</p>

<p align="center">
  <img src="outputs/trajectory_movie.gif" alt="AMBER EGFR-erlotinib Animated 2D Contact Movie" width="560">
</p>

<p align="center">
  <img src="outputs/trajectory_timeline.png" alt="AMBER EGFR-erlotinib Trajectory Timeline" width="760">
</p>
