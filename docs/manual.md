# PandaMap Illustrated Manual

One task at a time — each paired with the exact figure it draws, the CLI one-liner, and the Python API call.

> **Interactive Studio (zero local install):** Launch the drag-and-drop [PandaMap Interactive Studio Notebook](../notebooks/PandaMap_Interactive_Studio.ipynb) in Jupyter or [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/pritampanda15/PandaMap/blob/main/notebooks/PandaMap_Interactive_Studio.ipynb).

---

## Visual Gallery

| 1. [Publication Plates (X-ray & Docked)](#1-journal-ready-publication-plates) | 2. [AlphaFold 3 / Boltz / Chai Confidence](#2-alphafold-3--boltz--chai-1-confidence-overlays) | 3. [Dynamic 2D MD Occupancy Map](#3-dynamic-2d-md-occupancy-map) |
|:---:|:---:|:---:|
| [<img src="images/pub_plate_1m17.png" width="250">](#1-journal-ready-publication-plates) | [<img src="images/af3_confidence_1m17.png" width="250">](#2-alphafold-3--boltz--chai-1-confidence-overlays) | [<img src="images/md_trajectory_occupancy_map.png" width="250">](#3-dynamic-2d-md-occupancy-map) |
| **4. [Animated 2D Contact Movie](#4-animated-2d-contact-movie-gif--mp4)** | **5. [AMBER & GROMACS MD Timelines](#5-gromacs--amber-md-trajectories)** | **6. [3D Contacts & Interactive Viewer](#6-3d-contact-view--interactive-3dmoljs)** |
| [<img src="images/md_trajectory_movie.gif" width="250">](#4-animated-2d-contact-movie-gif--mp4) | [<img src="images/md_trajectory_timeline.png" width="250">](#5-gromacs--amber-md-trajectories) | [<img src="images/contacts_3d_1m17.png" width="250">](#6-3d-contact-view--interactive-3dmoljs) |

---

## 1. Journal-Ready Publication Plates

Generate a double-column publication plate formatted to exact journal widths (`nature`: 183 mm, `jmc` / `acs`: 178 mm, `science`: 175 mm, `cell`: 174 mm) with vector-editable SVG/PDF text and an auto-generated manuscript caption:

- **Panel a**: Modern 2D PandaMap diagram framed by a smooth **binding-pocket pharmacophore contour** (hydrophobic, polar, charged sub-pockets, with a dashed cyan solvent channel).
- **Panel b**: Zero-overlap **Residue × Interaction-Type Distance Matrix** showing the shortest contact distance (Å) in color-matched tiles.
- **Panel c**: Observed contact distances (Å) plotted over ideal crystallographic geometry bands.
- **Panel d**: Context-adaptive diagnostic — X-ray crystallographic B-factor rigidity, AF3/Boltz/Chai pocket pLDDT & PAE, or Vina docking anchor breakdown.

<p align="center">
  <img src="images/pub_plate_1m17.png" alt="PandaMap Nature double-column Publication Plate for EGFR-erlotinib (1M17)" width="820">
</p>

```bash
# X-ray or docked PDB / mmCIF / PDBQT -> Nature double-column plate + manuscript caption
pandamap example/1m17.pdb --ligand AQ4 --pub-figure fig1_nature.svg --journal nature

# J. Med. Chem. plate with pocket contour on standalone modern 2D map too
pandamap docked.pdbqt --pub-figure fig2_jmc.pdf --journal jmc --pocket-contour
```

```python
from pandamap import HybridProtLigMapper

mapper = HybridProtLigMapper("example/1m17.pdb", ligand_resname="AQ4")
mapper.detect_interactions()
mapper.calculate_realistic_solvent_accessibility()

pub = mapper.generate_publication_figure("fig1_nature.svg", journal="nature")
print(pub["caption"])  # ready-to-paste manuscript caption
```

---

## 2. AlphaFold 3 / Boltz / Chai-1 Confidence Overlays

Overlay model confidence directly onto PandaMap's 2D diagram, Publication Plate, and `--json` export:

- **Per-atom ligand pLDDT halos** (standard AlphaFold 4-band palette: ≥90 royal blue, 70–90 cyan, 50–70 gold, <50 coral).
- **Per-residue pLDDT-banded cards** with exact **interface PAE (Å)** (`<5 Å` emerald, `5–10 Å` amber, `>10 Å` coral) and PAE-modulated line opacity.
- **Summary header** displaying `Ligand pLDDT`, `Pocket pLDDT`, `Interface PAE`, `ipTM`, and `pTM`.

Supported inputs:
- **Zero extra files (`--plddt`)**: reads per-atom B-factors from any AF3, Boltz, Chai-1, or ColabFold `.cif`/`.pdb` (auto-normalizes `0–1` and `0–100` scales).
- **AlphaFold 3**: `*_full_data_0.json` (auto-discovers sibling `*_summary_confidences_0.json`).
- **Boltz-1 / Boltz-2**: `pae_*_model_0.npz`, `plddt_*_model_0.npz`, `confidence_*_model_0.json`, or the output directory.
- **Chai-1**: `scores.model_idx_0.npz`.

<p align="center">
  <img src="images/af3_confidence_1m17.png" alt="AlphaFold 3 pLDDT and interface PAE overlay on 2D interaction diagram" width="660">
</p>

```bash
# Quick pLDDT from mmCIF/PDB B-factors (works for AF3, Boltz, Chai-1, ColabFold)
pandamap model_0.cif --plddt --diagrams modern

# Full AF3 / Boltz / Chai-1 pLDDT + interface PAE + ipTM/pTM overlay + Publication Plate
pandamap model_0.cif --confidence fold_full_data_0.json --pub-figure af3_plate.svg --json
```

```python
from pandamap import HybridProtLigMapper

mapper = HybridProtLigMapper("model_0.cif")
mapper.run_analysis(
    output_file="af3_map.svg",
    diagrams=("modern",),
    confidence="fold_full_data_0.json",  # or True for B-factor pLDDT
)
mapper.export_interactions_json("af3_contacts.json", include_score=True)
```

---

## 3. Dynamic 2D MD Occupancy Map

Summarize thousands of MD frames (or docked poses) in a single open-source Maestro SID–style 2D diagram. Line thickness, opacity, and rounded pill badges (`π 80%`, `Aπ 88%`, `W 20%`) show exact contact persistence across all frames, with persistent residues (≥70%) highlighted automatically.

<p align="center">
  <img src="images/md_trajectory_occupancy_map.png" alt="Dynamic 2D MD Interaction Occupancy Map" width="660">
</p>

```bash
# GROMACS or AMBER trajectory -> Dynamic 2D Occupancy Map (contacts >= 10%)
pandamap complex.prmtop --traj prod.nc --min-occupancy 10 --outdir md_out

# Dark theme + vector SVG via Python API
```

```python
from pandamap import draw_occupancy_map

draw_occupancy_map(
    "md_out/contact_occupancy.csv",
    "md_out/ligand_reference.pdb",
    output_file="md_out/occupancy_dark.svg",
    min_occupancy=15.0,
    color_scheme="dark",
)
```

---

## 4. Animated 2D Contact Movie (`.gif` & `.mp4`)

Watch H-bonds, water bridges, and π-interactions smoothly form and break over time without ligand flipping or residue jumping. The 2D ligand and pocket residue seats remain locked while active contacts light up beside a live timestamp, score, and moving timeline playhead.

<p align="center">
  <img src="images/md_trajectory_movie.gif" alt="Animated 2D MD Contact Movie" width="600">
</p>

```bash
# Animated GIF (built-in via Pillow, zero external binaries)
pandamap topol.gro --traj prod.xtc --movie --outdir md_out

# High-res dark-mode MP4 (uses ffmpeg on PATH)
pandamap complex.prmtop --traj prod.nc \
    --movie md_out/contacts.mp4 --movie-fps 12 --movie-frames 100 \
    --color-scheme dark --outdir md_out
```

---

## 5. GROMACS & AMBER MD Trajectories

PandaMap's prebuilt PyPI wheels bundle a zero-dependency multi-core Rust spatial-hash engine supporting:

| MD Engine | Topologies | Trajectories / Coordinates | External Deps |
|---|---|---|---|
| **GROMACS** | `.gro`, `.pdb` | `.xtc` (native compressed decoder) | None |
| **AMBER** | `.prmtop`, `.parm7`, `.pdb` | NetCDF-3 `.nc` / `.ncdf` / `.ncrst` (O(1) random seek), ASCII `.mdcrd` / `.crd`, `.rst7` / `.inpcrd` | None |
| **Docking / NMR** | multi-pose `.pdbqt`, multi-`MODEL` `.pdb` | Built-in | None |

<p align="center">
  <img src="images/md_trajectory_timeline.png" alt="3-panel MD trajectory timeline" width="820">
</p>

<p align="center">
  <img src="images/amber_trajectory_movie.gif" alt="AMBER NetCDF Animated 2D Contact Movie (EGFR + erlotinib)" width="560">
</p>

```bash
# AMBER NetCDF (.nc) with coordinate-free .prmtop + snapshots every 1 ns + animated GIF
pandamap example/amber/egfr_erlotinib.prmtop --traj example/amber/prod_2ns.nc \
    --every 1ns --movie --outdir example/amber/outputs

# AMBER ASCII .mdcrd (supply --dt-ps for timestamps)
pandamap complex.prmtop --traj prod.mdcrd --dt-ps 10 --stride 50 --outdir amber_mdcrd

# GROMACS .gro + .xtc time window (20 ns to 50 ns, every 1 ns)
pandamap topol.gro --traj prod.xtc --every 1ns --start 20ns --end 50ns --outdir gmx_window
```

---

## 6. 3D Contact View & Interactive 3Dmol.js

Pair the 2D interaction map with PandaMap's exploded 3D atomic contact figure (`--diagrams 3d`) and self-contained interactive 3Dmol.js HTML viewer (`--3d` / `--3d-offline`).

<p align="center">
  <img src="images/contacts_3d_1m17.png" alt="PandaMap 3D atomic contact view" width="560">
</p>

```bash
pandamap example/1m17.pdb --ligand AQ4 --diagrams modern 3d --3d-offline --outdir out_1m17
```

---

## 7. Colour Schemes (`--color-scheme`)

Every 2D diagram, 3D contact view, Publication Plate, Dynamic Occupancy Map, and Contact Movie supports all five built-in schemes (`default`, `colorblind`, `monochrome`, `dark`, `publication`) plus custom JSON palettes:

```bash
pandamap example/1m17.pdb --color-scheme dark --pub-figure fig_dark.png
pandamap example/1m17.pdb --color-scheme colorblind --diagrams all
```

---

## 8. Interactive Jupyter & Google Colab Studio

Open [notebooks/PandaMap_Interactive_Studio.ipynb](../notebooks/PandaMap_Interactive_Studio.ipynb) locally in JupyterLab/Notebook or click **Open in Colab** to upload any structure, confidence file, or MD trajectory and inspect every figure, 3D viewer, movie, and caption inline.
