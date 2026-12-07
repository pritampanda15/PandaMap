# PandaMap examples

Five structures (plus a water bridge example) and everything PandaMap 4.5 writes for each of them. Use this
page to see what the outputs look like before running anything, or to check
that your installation gives the same results.

Each structure was run with one command:

```bash
pandamap example/1m17.pdb --ligand AQ4 --outdir example/outputs/1m17 \
    --report --validate --plots --csv --json --score --3d
```

To regenerate every file here with your installed version, run
`bash example/regenerate.sh` from the repository root.

| Structure | Ligand | What it is | Contacts | Residues |
|---|---|---|---:|---:|
| [`1m17.pdb`](#1m17) | AQ4 | EGFR kinase with erlotinib | 19 | 15 |
| [`1els.pdb`](#1els) | PAH | Enolase with a phosphonate inhibitor | 30 | 15 |
| [`4jmz.pdb`](#4jmz) | HEM | Heme in a peroxidase | 57 | 28 |
| [`complex.pdb`](#complex) | PFL | Propofol at a subunit interface | 13 | 10 |
| [`A0152a.pdb`](#a0152a) | LIG | Ligand in a protein with a structural zinc site | 6 | 4 |

## What is in each folder

| File | Contents |
|---|---|
| `<name>_interactions.png` | Modern 2D diagram |
| `<name>_interactions_classic.png` | Classic diagram |
| `<name>_interactions_3d.png` | 3D contact view |
| `<name>_interactions_report.png` | Five-panel summary figure |
| `<name>_interactions_report.txt` | Text report, including the `--validate` checks on the contact pattern |
| `<name>_interactions.csv` | One row per contact |
| `<name>_interactions.json` | The whole analysis, including the interaction score |
| `<name>_interaction_score.txt` | What `--score` prints |
| `<name>_3d_visualization.html` | Interactive 3D viewer; download it and open it in a browser |

## 1m17

**EGFR kinase with erlotinib** (ligand `AQ4`, chain A, residue 999). A drug-like ligand in a kinase pocket: hinge hydrogen bond to MET 769 and a water bridge to THR 766.

Detected: 8 alkyl pi, 1 amide pi, 2 donor pi, 4 hydrogen bonds, 1 hydrophobic, 1 ionic, 1 pi cation, 1 water bridges.

| Modern 2D | Classic | 3D contacts |
|:---:|:---:|:---:|
| [<img src="outputs/1m17/1m17_interactions.png" width="260">](outputs/1m17/1m17_interactions.png) | [<img src="outputs/1m17/1m17_interactions_classic.png" width="260">](outputs/1m17/1m17_interactions_classic.png) | [<img src="outputs/1m17/1m17_interactions_3d.png" width="260">](outputs/1m17/1m17_interactions_3d.png) |

[<img src="outputs/1m17/1m17_interactions_report.png" width="640">](outputs/1m17/1m17_interactions_report.png)

Data: [text report](outputs/1m17/1m17_interactions_report.txt) · [CSV](outputs/1m17/1m17_interactions.csv) · [JSON](outputs/1m17/1m17_interactions.json) · [interaction score](outputs/1m17/1m17_interaction_score.txt) · [3D viewer (HTML)](outputs/1m17/1m17_3d_visualization.html)

## 1els

**Enolase with a phosphonate inhibitor** (ligand `PAH`, chain A, residue 439). A small, highly charged ligand held by two metal ions, many hydrogen bonds and water bridges.

Detected: 1 alkyl pi, 13 hydrogen bonds, 2 ionic, 4 metal coordination, 10 water bridges.

| Modern 2D | Classic | 3D contacts |
|:---:|:---:|:---:|
| [<img src="outputs/1els/1els_interactions.png" width="260">](outputs/1els/1els_interactions.png) | [<img src="outputs/1els/1els_interactions_classic.png" width="260">](outputs/1els/1els_interactions_classic.png) | [<img src="outputs/1els/1els_interactions_3d.png" width="260">](outputs/1els/1els_interactions_3d.png) |

[<img src="outputs/1els/1els_interactions_report.png" width="640">](outputs/1els/1els_interactions_report.png)

Data: [text report](outputs/1els/1els_interactions_report.txt) · [CSV](outputs/1els/1els_interactions.csv) · [JSON](outputs/1els/1els_interactions.json) · [interaction score](outputs/1els/1els_interaction_score.txt) · [3D viewer (HTML)](outputs/1els/1els_3d_visualization.html)

## 4jmz

**Heme in a peroxidase** (ligand `HEM`, chain A, residue 301). A large cofactor with 28 contacting residues; shows how the diagrams scale and how a metal complex is drawn.

Detected: 16 alkyl pi, 2 carbon pi, 1 donor pi, 13 hydrogen bonds, 5 hydrophobic, 3 ionic, 3 pi cation, 4 pi pi stacking, 11 water bridges.

| Modern 2D | Classic | 3D contacts |
|:---:|:---:|:---:|
| [<img src="outputs/4jmz/4jmz_interactions.png" width="260">](outputs/4jmz/4jmz_interactions.png) | [<img src="outputs/4jmz/4jmz_interactions_classic.png" width="260">](outputs/4jmz/4jmz_interactions_classic.png) | [<img src="outputs/4jmz/4jmz_interactions_3d.png" width="260">](outputs/4jmz/4jmz_interactions_3d.png) |

[<img src="outputs/4jmz/4jmz_interactions_report.png" width="640">](outputs/4jmz/4jmz_interactions_report.png)

Data: [text report](outputs/4jmz/4jmz_interactions_report.txt) · [CSV](outputs/4jmz/4jmz_interactions.csv) · [JSON](outputs/4jmz/4jmz_interactions.json) · [interaction score](outputs/4jmz/4jmz_interaction_score.txt) · [3D viewer (HTML)](outputs/4jmz/4jmz_3d_visualization.html)

## complex

**Propofol at a subunit interface** (ligand `PFL`, chain D, residue 601). A binding site made by two chains (C and D); residue labels carry the chain.

Detected: 7 alkyl pi, 1 amide pi, 1 donor pi, 1 hydrogen bonds, 2 hydrophobic, 1 pi pi stacking.

| Modern 2D | Classic | 3D contacts |
|:---:|:---:|:---:|
| [<img src="outputs/complex/complex_interactions.png" width="260">](outputs/complex/complex_interactions.png) | [<img src="outputs/complex/complex_interactions_classic.png" width="260">](outputs/complex/complex_interactions_classic.png) | [<img src="outputs/complex/complex_interactions_3d.png" width="260">](outputs/complex/complex_interactions_3d.png) |

[<img src="outputs/complex/complex_interactions_report.png" width="640">](outputs/complex/complex_interactions_report.png)

Data: [text report](outputs/complex/complex_interactions_report.txt) · [CSV](outputs/complex/complex_interactions.csv) · [JSON](outputs/complex/complex_interactions.json) · [interaction score](outputs/complex/complex_interaction_score.txt) · [3D viewer (HTML)](outputs/complex/complex_3d_visualization.html)

## A0152a

**Ligand in a protein with a structural zinc site** (ligand `LIG`, chain A, residue 147). A small, mostly hydrophobic site. The zinc is 32 Å from the ligand and is correctly left out.

Detected: 2 alkyl pi, 1 donor pi, 2 hydrophobic, 1 ionic.

| Modern 2D | Classic | 3D contacts |
|:---:|:---:|:---:|
| [<img src="outputs/A0152a/A0152a_interactions.png" width="260">](outputs/A0152a/A0152a_interactions.png) | [<img src="outputs/A0152a/A0152a_interactions_classic.png" width="260">](outputs/A0152a/A0152a_interactions_classic.png) | [<img src="outputs/A0152a/A0152a_interactions_3d.png" width="260">](outputs/A0152a/A0152a_interactions_3d.png) |

[<img src="outputs/A0152a/A0152a_interactions_report.png" width="640">](outputs/A0152a/A0152a_interactions_report.png)

Data: [text report](outputs/A0152a/A0152a_interactions_report.txt) · [CSV](outputs/A0152a/A0152a_interactions.csv) · [JSON](outputs/A0152a/A0152a_interactions.json) · [interaction score](outputs/A0152a/A0152a_interaction_score.txt) · [3D viewer (HTML)](outputs/A0152a/A0152a_3d_visualization.html)

## Water bridges

[`water_bridge/complex_rism_waters.pdb`](water_bridge/complex_rism_waters.pdb): a ligand (`UNK`, chain Z) with waters placed by 3D-RISM. The ligand's O3 hydrogen-bonds two waters (HOH 6 and HOH 88), and three more residues are reached only through a second water.

### With the angle test (default)

```bash
pandamap example/water_bridge/complex_rism_waters.pdb --ligand UNK --report
```

Two bridges: LEU 284 via HOH 6, and THR 287 via HOH 6 + HOH 88. The paths to THR 288 (via HOH 88 + HOH 59) and SER 290 (via HOH 88 + HOH 43) bend 167° and 153° at a water, outside the 71–140° PLIP window, so they are left out.

| Modern 2D | Classic | 3D contacts |
|:---:|:---:|:---:|
| [<img src="water_bridge/angle_test/complex_rism_waters_interactions.png" width="260">](water_bridge/angle_test/complex_rism_waters_interactions.png) | [<img src="water_bridge/angle_test/complex_rism_waters_interactions_classic.png" width="260">](water_bridge/angle_test/complex_rism_waters_interactions_classic.png) | [<img src="water_bridge/angle_test/complex_rism_waters_interactions_3d.png" width="260">](water_bridge/angle_test/complex_rism_waters_interactions_3d.png) |

Data: [text report](water_bridge/angle_test/complex_rism_waters_interactions_report.txt) · [summary figure](water_bridge/angle_test/complex_rism_waters_interactions_report.png) · [CSV](water_bridge/angle_test/complex_rism_waters_interactions.csv) · [JSON](water_bridge/angle_test/complex_rism_waters_interactions.json) · [interaction score](water_bridge/angle_test/complex_rism_waters_interaction_score.txt) · [3D viewer (HTML)](water_bridge/angle_test/complex_rism_waters_3d_visualization.html)

### Distances only

```bash
pandamap example/water_bridge/complex_rism_waters.pdb --ligand UNK --report --water-distance-only
```

Four bridges: the two above plus THR 288 and SER 290. Each hydrogen bond is 2.5–3.5 Å; the angle at the water is not checked.

| Modern 2D | Classic | 3D contacts |
|:---:|:---:|:---:|
| [<img src="water_bridge/distance_only/complex_rism_waters_interactions.png" width="260">](water_bridge/distance_only/complex_rism_waters_interactions.png) | [<img src="water_bridge/distance_only/complex_rism_waters_interactions_classic.png" width="260">](water_bridge/distance_only/complex_rism_waters_interactions_classic.png) | [<img src="water_bridge/distance_only/complex_rism_waters_interactions_3d.png" width="260">](water_bridge/distance_only/complex_rism_waters_interactions_3d.png) |

Data: [text report](water_bridge/distance_only/complex_rism_waters_interactions_report.txt) · [summary figure](water_bridge/distance_only/complex_rism_waters_interactions_report.png) · [CSV](water_bridge/distance_only/complex_rism_waters_interactions.csv) · [JSON](water_bridge/distance_only/complex_rism_waters_interactions.json) · [interaction score](water_bridge/distance_only/complex_rism_waters_interaction_score.txt) · [3D viewer (HTML)](water_bridge/distance_only/complex_rism_waters_3d_visualization.html)

## Colour schemes

The three 1M17 diagrams in each built-in colour scheme:

```bash
pandamap example/1m17.pdb --ligand AQ4 --color-scheme dark
```

| | Default | Colorblind | Monochrome | Dark | Publication |
|---|:---:|:---:|:---:|:---:|:---:|
| **Modern 2D** | [<img src="color_schemes/1m17_default.png" width="130">](color_schemes/1m17_default.png) | [<img src="color_schemes/1m17_colorblind.png" width="130">](color_schemes/1m17_colorblind.png) | [<img src="color_schemes/1m17_monochrome.png" width="130">](color_schemes/1m17_monochrome.png) | [<img src="color_schemes/1m17_dark.png" width="130">](color_schemes/1m17_dark.png) | [<img src="color_schemes/1m17_publication.png" width="130">](color_schemes/1m17_publication.png) |
| **Classic** | [<img src="color_schemes/1m17_default_classic.png" width="130">](color_schemes/1m17_default_classic.png) | [<img src="color_schemes/1m17_colorblind_classic.png" width="130">](color_schemes/1m17_colorblind_classic.png) | [<img src="color_schemes/1m17_monochrome_classic.png" width="130">](color_schemes/1m17_monochrome_classic.png) | [<img src="color_schemes/1m17_dark_classic.png" width="130">](color_schemes/1m17_dark_classic.png) | [<img src="color_schemes/1m17_publication_classic.png" width="130">](color_schemes/1m17_publication_classic.png) |
| **3D contacts** | [<img src="color_schemes/1m17_default_3d.png" width="130">](color_schemes/1m17_default_3d.png) | [<img src="color_schemes/1m17_colorblind_3d.png" width="130">](color_schemes/1m17_colorblind_3d.png) | [<img src="color_schemes/1m17_monochrome_3d.png" width="130">](color_schemes/1m17_monochrome_3d.png) | [<img src="color_schemes/1m17_dark_3d.png" width="130">](color_schemes/1m17_dark_3d.png) | [<img src="color_schemes/1m17_publication_3d.png" width="130">](color_schemes/1m17_publication_3d.png) |

## Chord diagram, hydration map and difference diagram

In `new_diagrams/`. The commands are in `regenerate.sh`. Open
`new_diagrams/1m17_chord.html` in a browser for the interactive chord diagram.

```bash
pandamap example/1m17.pdb --ligand AQ4 --diagrams chord
pandamap example/1els.pdb --ligand PAH --diagrams hydration
pandamap with_waters.pdb --ligand UNK --compare no_waters.pdb --diagrams none
```

| Chord diagram (1M17) | Hydration map (1ELS) | Hydration map (3D-RISM waters) | With vs without waters |
|:---:|:---:|:---:|:---:|
| [<img src="new_diagrams/1m17_chord.png" width="200">](new_diagrams/1m17_chord.png) | [<img src="new_diagrams/1els_hydration.png" width="200">](new_diagrams/1els_hydration.png) | [<img src="new_diagrams/complex_rism_waters_hydration.png" width="200">](new_diagrams/complex_rism_waters_hydration.png) | [<img src="new_diagrams/with_waters_vs_no_waters_difference.png" width="200">](new_diagrams/with_waters_vs_no_waters_difference.png) |

## More views of the contacts

Also in `new_diagrams/`, all from 1M17 (erlotinib), one run per style:

```bash
pandamap example/1m17.pdb --ligand AQ4 --diagrams contour pharmacophore rdkit \
    matrix sequence flow geometry --smiles 'COCCOc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOC'
```

| Pocket contour | Pharmacophore | RDKit depiction | Contact matrix |
|:---:|:---:|:---:|:---:|
| [<img src="new_diagrams/1m17_contour.png" width="200">](new_diagrams/1m17_contour.png) | [<img src="new_diagrams/1m17_pharmacophore.png" width="200">](new_diagrams/1m17_pharmacophore.png) | [<img src="new_diagrams/1m17_rdkit.png" width="200">](new_diagrams/1m17_rdkit.png) | [<img src="new_diagrams/1m17_matrix.png" width="200">](new_diagrams/1m17_matrix.png) |

| Sequence track | Contact flow | Geometry check |
|:---:|:---:|:---:|
| [<img src="new_diagrams/1m17_sequence.png" width="260">](new_diagrams/1m17_sequence.png) | [<img src="new_diagrams/1m17_flow.png" width="200">](new_diagrams/1m17_flow.png) | [<img src="new_diagrams/1m17_geometry.png" width="200">](new_diagrams/1m17_geometry.png) |

`--export network tikz` adds `new_diagrams/1m17_network.html` (interactive network:
download it and open it in a browser) and `new_diagrams/1m17_tikz.tex` (TikZ picture
for LaTeX).

## Batch mode

All five structures in one run, without images:

```bash
pandamap example/ --outdir example/outputs/batch --diagrams none
```

- [`batch_summary.csv`](outputs/batch/batch_summary.csv): one row per structure.
- [`batch_interactions.csv`](outputs/batch/batch_interactions.csv): one row per contact, with a `structure` column.

Without `--ligand`, batch mode picks the ligand in each file automatically.

## MD trajectory (Rust XTC engine)

Generated from a 67.4 ns explicit-solvent membrane simulation (`step5_input.gro` + `step7_1.xtc`, 686,591 atoms, 675 frames; fingerprinted in ~1.0 s by `pandamap-engine`) with full PandaMap maps rendered every `10ns`:

```bash
pandamap example/step5_input.gro --traj example/step7_1.xtc \
    --every 10ns --outdir example/outputs/md_trajectory \
    --diagrams modern 3d --report --csv --json
```

[<img src="outputs/md_trajectory/trajectory_timeline.png" width="760">](outputs/md_trajectory/trajectory_timeline.png)

The occupancy chord diagram (`trajectory_chord.png`; open `trajectory_chord.html`
for the interactive version): ribbon width and opacity are how often each contact
is present.

[<img src="outputs/md_trajectory/trajectory_chord.png" width="480">](outputs/md_trajectory/trajectory_chord.png)

| `t = 0 ns` (Modern 2D) | `t = 30 ns` (Modern 2D) | `t = 60 ns` (Modern 2D) | `t = 0 ns` (3D contacts) |
|:---:|:---:|:---:|:---:|
| [<img src="outputs/md_trajectory/snapshots/t_00000ns/t_00000ns_interactions.png" width="200">](outputs/md_trajectory/snapshots/t_00000ns/t_00000ns_interactions.png) | [<img src="outputs/md_trajectory/snapshots/t_00030ns/t_00030ns_interactions.png" width="200">](outputs/md_trajectory/snapshots/t_00030ns/t_00030ns_interactions.png) | [<img src="outputs/md_trajectory/snapshots/t_00060ns/t_00060ns_interactions.png" width="200">](outputs/md_trajectory/snapshots/t_00060ns/t_00060ns_interactions.png) | [<img src="outputs/md_trajectory/snapshots/t_00000ns/t_00000ns_interactions_3d.png" width="200">](outputs/md_trajectory/snapshots/t_00000ns/t_00000ns_interactions_3d.png) |

Data: [trajectory summary CSV](outputs/md_trajectory/trajectory_summary.csv) · [residue occupancy CSV](outputs/md_trajectory/residue_occupancy.csv) · [ML fingerprints CSV](outputs/md_trajectory/trajectory_fingerprints.csv) · [all 10 ns snapshots](outputs/md_trajectory/snapshots)
