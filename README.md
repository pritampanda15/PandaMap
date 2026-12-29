<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/logo/pandamap-logo-dark.svg?v=4.8.0">
    <source media="(prefers-color-scheme: light)" srcset="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/logo/pandamap-logo.svg?v=4.8.0">
    <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/logo/pandamap-logo.svg?v=4.8.0" alt="PandaMap" width="260">
  </picture>
</p>

<p align="center">
  <b>P</b>rotein <b>AND</b> lig<b>A</b>nd interaction <b>MAP</b>per:
  from a structure file to interaction diagrams, reports and data, in one command.
</p>

<p align="center">
  <a href="https://pypi.org/project/pandamap/">
    <img src="https://img.shields.io/pypi/v/pandamap.svg" alt="PyPI Version">
  </a>
  <a href="https://github.com/pritampanda15/PandaMap/blob/main/LICENSE">
    <img src="https://img.shields.io/github/license/pritampanda15/PandaMap" alt="License">
  </a>
  <a href="https://github.com/pritampanda15/PandaMap/stargazers">
    <img src="https://img.shields.io/github/stars/pritampanda15/PandaMap?style=social" alt="GitHub Stars">
  </a>
  <a href="https://github.com/pritampanda15/PandaMap/issues">
    <img src="https://img.shields.io/github/issues/pritampanda15/PandaMap" alt="GitHub Issues">
  </a>
  <a href="https://github.com/pritampanda15/PandaMap/network/members">
    <img src="https://img.shields.io/github/forks/pritampanda15/PandaMap?style=social" alt="GitHub Forks">
  </a>
  <a href="https://pepy.tech/project/PandaMap">
    <img src="https://static.pepy.tech/badge/PandaMap" alt="Downloads">
  </a>
</p>

PandaMap reads a protein–ligand complex (PDB, mmCIF or PDBQT) — or a **separate
protein receptor and docked ligand file** (`.pdbqt`, `.sdf`/`.mol` V2000 & V3000,
`.mol2`, `.pdb`, `.cif`) — finds the contacts between the ligand and the protein,
and writes figures and tables you can put straight into a paper or a pipeline. It
needs only NumPy, Matplotlib, BioPython and Requests, and runs from the command
line or from Python.

```bash
pip install pandamap
pandamap complex.pdb
```

> **Already have PandaMap installed?** Upgrade with `pip install --upgrade pandamap`.
> Now featuring **36 single-structure diagram styles + 7 exporters + multi-ligand comparative / dual-complex / batch / MD intelligence plates** with **global Nature Portfolio typography** (Arial / Helvetica, editable PDF/SVG vector text) and zero new dependencies — led by **Pocket Origami Curvilinear Unrolled Cylinder Blueprints** (`--diagrams origami`), **Mechanical Force-Clamp & Torque Seismographs** (`--diagrams torque`), **Desolvation 'Water-Tax' & Burial ROI Maps** (`--diagrams desolv`), **MedChem Scaffold-Hop & Bioisostere Blueprints** (`--diagrams bioisostere`), **Cooperative Anchor Clique & Coupling Networks** (`--diagrams coop`), **Multi-Ligand Comparative Occupancy Heatmaps** (`--compare-ligands`), **Formal-Charge & pH Protonation Perception** (`--protonate` / `--charge` / `--smiles`), **Covalent Warhead & Bürgi–Dunitz Geometry Audits** (`--diagrams covalent`), **PROTAC / Molecular Glue Ternary Interface Maps** (`--diagrams ternary`), **AI-Folding Confidence & Hallucination Autopsies** (`--diagrams confidence`), **Apo-to-Holo Induced-Fit Pocket Morphs** (`--compare apo.pdb --morph`), **FBDD Fragment Merging & Linker-Vector Blueprints** (`--compare frag2.pdb --merge`), **MetalloMap Coordination Wheels & CYP450/Heme Site-of-Metabolism Audits** (`--diagrams metallo`, with full metalloprotein docking support for `ATOM`-record PDBQT metals, AutoDock4Zn `TZ` stripping, heme `FE` cofactors, explicit `ligand ↔ metal` chelation bonds, Bond Valence Sum, and Yang $\tau_4$ / Addison $\tau_5$ geometry validation), **Electrostatic Complementarity & Field-Line Maps** (`--diagrams esp`), **3D Escape Tunnel & Bottleneck Channel Maps** (`--diagrams tunnel`), **Secondary-Structure Coupling & Second-Shell Wiring** (`--diagrams wiring`), **Dual-Complex ΔΔE & Steric Volume-Delta Autopsies** (`--compare mut.pdb --diff-energy`), **Hierarchically Clustered Docking-Campaign SAR Landscapes** (auto-generated in batch / `--all-poses`), and **MD Binding-Mode Microstates & Cooperative Contact Networks** (auto-generated in `--traj`), alongside **3-Layer Exploded Pocket Stratigraphy** (`strata` + `--strata-movie`), **Azimuthal Peel-Back Dome** (`peel` + `--peel-movie`), **X-Ray Glass & CT Tomography** (`xray` + `--xray-movie`), **Three.js PBR Cinema Viewer** (`--cinema`), **separate protein + ligand loading** (`--protein` / `--ligand`), **OpenMM `.dcd` + AMBER NetCDF + GROMACS `.xtc`** Rust MD engine, **Growth-Vector / Torsion-Strain / Selectivity / Mollweide / RustWater GIST**, **AtomicDockExplain Energy / LIGSITE Lattice / SAR Spectrum**, **Tomographic Section & Atlas**, **Pharmacophore / Contour / Circos Chord / RDKit / Matrix / Sequence / Flow / Geometry / Hydration / Difference**, **AlphaFold 3 / Boltz / Chai-1** confidence overlays, pose validation (`--validate`), and **Publication Plates**.

That one command writes three diagrams of the same binding site:

| Modern 2D | Classic | 3D contacts |
|:---:|:---:|:---:|
| <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/diagram_modern_1m17.png" width="270"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/diagram_classic_1m17.png" width="270"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/contacts_3d_1m17.png" width="270"> |
| Residues sit next to the ligand atoms they contact | The original PandaMap layout | Which atom of each residue touches the ligand |

Add `--diagrams` for **Pharmacophore Feature Maps**, **MOE-style Pocket Contours**, **Circos Chord** diagrams (static & interactive HTML), **Contact Matrices**, **Sequence Tracks**, **Sankey Flows**, **Geometry Checks**, **Hydration Networks**, and **Difference Maps**:

| Pharmacophore features (`pharmacophore`) | Pocket contour (`contour`) | Circos chord (`chord`) | Contact flow (`flow`) |
|:---:|:---:|:---:|:---:|
| <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/pharmacophore_1m17.png" width="210"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/contour_1m17.png" width="210"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/chord_diagram_1m17.png" width="210"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/flow_1m17.png" width="210"> |
| LigandScout-style pharmacophore map | MOE-style pocket & solvent exposure | Static + offline interactive HTML | Ligand part → type → residue |

Slice straight through the 3D binding pocket in ~1 second (pure NumPy + Matplotlib — no PyMOL, Blender, or external ray-tracer) with `--diagrams section` and `--diagrams atlas`:

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/pocket_section_1m17.png" alt="PandaMap Tomographic Binding-Pocket Cross-Section for EGFR-erlotinib (1M17)" width="880">
  <br>
  <sub><b>Tomographic pocket cross-section</b> (<code>--diagrams section</code>): PCA ligand-plane Connolly SES slice, lifted front lid, 2 Å depth contours, back-wall vs. front-lid contact badges, and a 1:1 Å-locked longitudinal canyon depth profile (+ offline interactive <code>.html</code>).</sub>
</p>

Open up the 3D binding pocket without mirror-flipping or losing spatial orientation using **3-Layer Exploded Pocket Stratigraphy** (`--diagrams strata`, `--strata-movie`), **Azimuthal Peel-Back Pocket Dome** (`--diagrams peel`, `--peel-movie`), **Translucent X-Ray Glass Lid & Serial CT Tomography** (`--diagrams xray`, `--xray-movie`), and the standalone **Three.js PBR Cinema Viewer** (`--cinema`):

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/cinema_1m17.gif" alt="PandaMap Three.js PBR Cinema Viewer animated movie for EGFR-erlotinib (1M17) with live Pocket Roof Explode and Retina residue labels" width="760">
  <br>
  <sub><b>Three.js PBR Cinema Viewer</b> (<code>--cinema</code> / <code>--export cinema</code>): Floor/Roof split Cα PBR ribbons, live <b>Pocket Roof Explode</b> (<code>0 → 8.5 Å</code>), pulsing luminous contact trails, collision-free Retina residue labels (<code>↑</code> Roof / <code>↓</code> Floor + distance &amp; ΔE), high-res PNG capture, and automatic multi-pose docking animation.</sub>
</p>

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/pocket_strata_explode_1m17.gif" alt="PandaMap 3-Layer Exploded Pocket Stratigraphy animated movie for EGFR-erlotinib (1M17)" width="880">
  <br>
  <sub><b>Animated 3-layer pocket stratigraphy explode movie</b> (<code>--strata-movie</code>): smoothly separates Roof Canopy (<code>z &gt; 0</code>), Suspended Ligand Core (<code>z = 0</code>), and Extruded Floor Basin (<code>z &lt; 0</code>) with vertical plumb-line contact rays, Floor vs. Roof <code>AtomicDockExplain</code> ΔE asymmetry, and Z-elevation contact ladder.</sub>
</p>

| Azimuthal Peel-Back Dome Movie (`--peel-movie`) | X-Ray Glass & Live CT Z-Scan Movie (`--xray-movie`) |
|:---:|:---:|
| <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/pocket_peel_1m17.gif" width="440"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/pocket_xray_1m17.gif" width="440"> |
| Radially peels the Roof Dome open into the concentric Roof Collar along exact locked azimuth rays | Sweeps a live CT/MRI Z-plane (`−4 → +4 Å`) across the glass floor/roof, Z-depth ladder, and live CT slice |

Decompose per-atom binding energetics, trace 1 Å LIGSITE cavity lattices, and profile atom-resolved SAR burial vs. growth vectors on exact 183 mm Nature Portfolio plates with `--diagrams energy lattice spectrum`:

| Atomic energy attribution (`energy`) | Pocket-grid cavity lattice (`lattice`) | SAR biophysical spectrum (`spectrum`) |
|:---:|:---:|:---:|
| <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/energy_attribution_1m17.png" width="285"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/pocket_lattice_1els.png" width="285"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/sar_spectrum_1m17.png" width="285"> |
| Additive per-atom & residue ΔE (`AtomicDockExplain`) | Flat 3-zone protein + 1 Å LIGSITE PSP lattice | 5-track burial, growth bay, leverage & B-factor |

Map medicinal-chemistry **growth vectors & steric walls**, **empirical CSD torsion strain & MD rotor entropy**, **family selectivity & clinical resistance hotspots**, and **360° equal-area Mollweide pockets** in one command with `--diagrams growth strain selectivity mollweide`:

| Growth vectors & steric walls (`growth`) | Torsion strain & entropy (`strain`) | Selectivity & resistance (`selectivity`) | 360° Mollweide pocket (`mollweide`) |
|:---:|:---:|:---:|:---:|
| <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/growth_map_1m17.png" width="215"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/torsion_strain_1m17.png" width="215"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/selectivity_map_1m17.png" width="215"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/mollweide_1m17.png" width="215"> |
| Emerald cones (Å / Å³), exits & bumpers | Circular CSD dihedral gauges + MD −TΔS | Kinome conservation & `T790M` alert | Zero-occlusion 4π sr spherical globe |

Go beyond static contact lists with **Electrostatic Complementarity & Field-Line Maps** (`esp`), **3D Escape Tunnel Bottleneck Rivers** (`tunnel`), **Secondary-Structure & Second-Shell Wiring** (`wiring`), **WT vs. Mutant ΔΔE & Steric Volume-Delta Autopsies** (`--compare mut.pdb --diff-energy`), **Hierarchically Clustered Docking-Campaign SAR Landscapes** (automatic in batch / `--all-poses`), and **MD Binding-Mode Microstates & Cooperative Contact Networks** (automatic in `--traj`):

| Electrostatic field & EC (`esp`) | Escape tunnel & bottleneck (`tunnel`) | Secondary-structure wiring (`wiring`) |
|:---:|:---:|:---:|
| <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/esp_1m17.png" width="285"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/escape_tunnel_1m17.png" width="285"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/wiring_1m17.png" width="285"> |
| Protein ESP + E-field lines & EC halos | 3D widest-path egress & PROTAC caliper | Motif clamp + 2nd-shell salt bridges |

| WT vs. Mutant ΔΔE autopsy (`--diff-energy`) | Docking-campaign SAR (`--all-poses`) | MD microstates & correlation (`--traj`) |
|:---:|:---:|:---:|
| <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/diff_energy_1m17_t766m.png" width="285"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/campaign_sar_1m17.png" width="285"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/md_microstates_67ns.png" width="285"> |
| `T766M` (`T790M`) clash delta + ΔΔE shift | Pure-NumPy dendrogram + Vina vs. ΔE | Markov state graph + φ correlation + barcode |

Inspect metalloprotein & CYP450 docking poses on exact 183 mm Nature Portfolio plates with **MetalloMap** (`--diagrams metallo`) — automatically rendering **1st/2nd-shell coordination wheels** (Brown–Altermatt Bond Valence Sum, Yang τ₄ / Addison τ₅ geometry validation, chelate bite angle & ideal-polyhedron RMSD) for catalytic metal ions (`Zn²⁺`, `Mg²⁺`, `Fe²⁺`, `Mn²⁺`, `Ca²⁺`, `Cu²⁺`, …), or switching automatically to **Heme / CYP450 Cross-Section & Site-of-Metabolism (SoM) Audits** (Type-II DDI ligation vs. 5.0 Å Compound-I SoM profiling) for heme cofactors (`HEM`/`HEC`):

| MetalloMap Zn²⁺ coordination wheel (`1T69 · HDAC8 + SAHA`) | MetalloMap CYP450 heme & SoM audit (`2V0M · CYP3A4 + Ketoconazole`) |
|:---:|:---:|
| <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/metallo_1t69_zn.png" width="435"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/metallo_2v0m_heme.png" width="435"> |
| 1st/2nd-shell wheel, bond valence bar chart & Addison τ₅ / BVS booktabs audit | Protoporphyrin IX cross-section, Type-II Fe lock, 5.0 Å SoM profile & DDI audit |

Dedicated **modality-specific Nature 183 mm plates** for **covalent inhibitors** (`--diagrams covalent`), **PROTACs & molecular glues** (`--diagrams ternary`), **apo-to-holo induced-fit remodeling** (`--compare apo.pdb --morph`), **AlphaFold 3 / Boltz-2 / Chai-1 confidence & hallucination audits** (`--diagrams confidence`), and **FBDD fragment merging & linker design** (`--compare frag2.pdb --merge`):

| Covalent warhead & Bürgi–Dunitz (`6OIM · KRAS G12C`) | PROTAC / glue ternary interface (`5T35 · Brd4–MZ1–VHL`) | Apo-to-holo induced-fit morph (`1M14 → 1M17`) |
|:---:|:---:|:---:|
| <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/covalent_6oim.png" width="285"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/ternary_5t35.png" width="285"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/morph_1m14_1m17.png" width="285"> |
| `Cys12` adduct / pre-cov. BD cone & oxyanion hole | Split POI/E3 hemispheres + de novo PPI cooperativity | Kabsch pocket Cα shift, SC vectors & χ₁ flips |

| AF3 / Boltz-2 confidence & hallucination audit (`confidence`) | FBDD fragment merging & linker blueprint (`5R80 + 5R7Y`) |
|:---:|:---:|
| <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/confidence_1m17.png" width="435"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/fragment_merge_mpro.png" width="435"> |
| Atom pLDDT, zoomed Pocket×Ligand PAE submatrix & \|ΔE\| vs. PAE trust quadrant | 3D-aligned fragment overlay, merge core, steric-clear linker vectors & merged LE |

Five **biophysical & medicinal-chemistry diagnostic blueprints** (`--diagrams origami torque desolv bioisostere coop`, zero extra dependencies + offline `.html` ledgers):

| Pocket Origami unrolled cylinder (`origami`) | Mechanical Force-Clamp & Torque (`torque`) | Desolvation Water-Tax & ROI (`desolv`) |
|:---:|:---:|:---:|
| <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/origami_1m17.png?v=4.17.5" alt="PandaMap Pocket Origami Curvilinear Unrolled Cylinder Blueprint" width="285"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/torque_1m17.png?v=4.17.5" alt="PandaMap Mechanical Force-Clamp and Torque Seismograph" width="285"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/desolv_1m17.png?v=4.17.5" alt="PandaMap Desolvation Water-Tax and Burial ROI Map" width="285"> |
| 360° wall unroll along ligand spine + pinch corridor | Soft-core AMBER force tethers, cantilever & 6-axis cage | Shrake–Rupley burial rings & unpaid polar traps |

| MedChem Scaffold-Hop & Bioisostere (`bioisostere`) | Cooperative Anchor Clique Network (`coop`) |
|:---:|:---:|
| <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/bioisostere_1m17.png?v=4.17.5" alt="PandaMap MedChem Scaffold-Hop and Bioisostere Blueprint" width="435"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/coop_1m17.png?v=4.17.5" alt="PandaMap Cooperative Anchor Clique and Coupling Network" width="435"> |
| Pure-graph fragment GE, Keep/Grow/Core-Hop/Replace zones & edit card | Upper-triangular clique matrix (`R`/`A`/`2°`/`W`), chord ring & clique synergy |

<sub>EGFR kinase with erlotinib (PDB 1M17, ligand AQ4). The file is in `example/`, and the
[example gallery](https://github.com/pritampanda15/PandaMap/tree/main/example) shows every output for five structures.</sub>

Each diagram comes in five colour schemes, from print-ready to presentation
dark mode, or in your own colours (`--color-scheme`, see
[Colour schemes](#colour-schemes---color-scheme)):

<p align="center">
  <a href="https://github.com/pritampanda15/PandaMap/tree/main/example#colour-schemes">
    <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/color_schemes_1m17.png" alt="The 1M17 modern, classic and 3D diagrams (rows) in the five colour schemes (columns): default, colorblind, monochrome, dark, publication" width="900">
  </a>
  <br>
  <sub>Rows: modern 2D, classic, 3D contacts. Columns: <code>default</code>, <code>colorblind</code>, <code>monochrome</code>, <code>dark</code>, <code>publication</code>.</sub>
</p>

## Contents

- [Installation](#installation)
- [Quick start](#quick-start)
- [What you get](#what-you-get)
- [MD trajectory analysis (Rust engine: OpenMM, GROMACS & AMBER)](#md-trajectory-analysis-rust-engine-openmm-gromacs--amber)
- [Choosing the ligand & separate docking files](#choosing-the-ligand--separate-docking-files)
- [Command-line reference](#command-line-reference)
- [Python API](#python-api)
- [How interactions are detected](#how-interactions-are-detected)
- [Interaction score](#interaction-score)
- [Troubleshooting](#troubleshooting)
- [Citation](#citation)

## Installation

```bash
pip install pandamap
```

Python 3.8 or newer. Optional tools improve the output; PandaMap works
without them:

| Optional | What it adds | Install |
|---|---|---|
| RDKit | Chemically accurate 2D ligand layout (otherwise a projection of the 3D pose); needed for `--diagrams rdkit` | `conda install -c conda-forge rdkit` or `pip install rdkit` |
| DSSP | More accurate solvent accessibility (auto-detected first when `--sasa-method auto`) | `brew install dssp` (macOS), `sudo apt-get install dssp` (Linux) |
| FreeSASA | Alternative external solvent accessibility (`--sasa-method freesasa` or fallback in `auto`) | `brew install freesasa` / `pip install freesasa` |

## Quick start

Try it on the example structure in this repository:

```bash
# Three diagrams (modern 2D, classic, 3D contacts)
pandamap example/1m17.pdb --ligand AQ4

# Add a text report and a summary figure
pandamap example/1m17.pdb --ligand AQ4 --report --plots

# Add an interactive 3D viewer you can open in a browser
pandamap example/1m17.pdb --ligand AQ4 --3d

# Export the contacts as data, with the interaction score
pandamap example/1m17.pdb --ligand AQ4 --csv --json --score

# Put everything in one folder, and keep the terminal quiet
pandamap example/1m17.pdb --ligand AQ4 --report --outdir results --quiet

# The same diagrams in another colour scheme
pandamap example/1m17.pdb --ligand AQ4 --color-scheme dark

# Separate protein + docked ligand files (PDBQT, SDF V2000/V3000, MOL2, PDB, CIF)
pandamap --protein receptor.pdb --ligand docked.pdbqt --pose 1
pandamap --protein receptor.pdb --ligand vina_poses.pdbqt --all-poses --outdir docking_screen

# Batch mode: a folder (or several files) in, two combined tables out
pandamap example/ --outdir screen --diagrams none

# MD trajectory mode (Rust engine: OpenMM .dcd, GROMACS .xtc, AMBER .nc/.mdcrd)
pandamap system.pdb --traj openmm_prod.dcd --every 1ns --movie --outdir openmm_results
pandamap topol.gro --traj prod.xtc --every 10ns --outdir md_results
```

To see the results without running anything, open the
[example gallery](https://github.com/pritampanda15/PandaMap/tree/main/example).

Not sure what the ligand is called? `pandamap complex.pdb --list-ligands`.
Leave `--ligand` out and PandaMap picks the largest ligand for you.

## What you get

For an input called `1m17.pdb`, files are written to the current directory, or
to the folder given with `--outdir`:

| Option | File | Contents |
|---|---|---|
| *(default)* | `1m17_interactions.png` | Modern 2D diagram |
| *(default)* | `1m17_interactions_classic.png` | Classic diagram |
| *(default)* | `1m17_interactions_3d.png` | 3D contact view |
| `--report` | `1m17_interactions_report.txt` | Text report |
| `--validate` | *(section in the text report)* | Validity checks on the contact pattern: clashes, H-bond geometry, ligand order, burial, unsatisfied polar atoms, model confidence |
| `--plots` | `1m17_interactions_report.png` | Five-panel summary figure, including the 2D map |
| `--pub-figure` | `1m17_interactions_pub_nature.png` | Journal-ready 4-panel Publication Plate (2D + pocket contour, contact distance matrix, geometry validation, B-factor/pLDDT/Vina) + manuscript caption |
| `--plddt` / `--confidence` | *(overlay)* | AlphaFold 3 / Boltz / Chai-1 per-atom ligand pLDDT halos, residue pLDDT/PAE cards & ipTM/pTM header |
| `--csv` | `1m17_interactions.csv` | One row per contact |
| `--json` | `1m17_interactions.json` | The whole analysis as JSON |
| `--3d` | `1m17_3d_visualization.html` | Interactive 3D viewer |
| `--3d-offline` | `1m17_3d_visualization.html` | The same viewer with 3Dmol.js embedded, for use without internet |
| `--cinema` | `1m17_interactions_cinema.html` | Standalone Three.js PBR Cinema Viewer with Floor/Roof split ribbons, live Pocket Roof Explode slider, collision-free Retina residue labels & multi-pose docking animation |
| `--strata-movie` | `1m17_interactions_strata_explode.gif` | Smooth looping animated GIF exploding and closing the 3-Layer Pocket Stratigraphy |
| `--peel-movie` | `1m17_interactions_peel_movie.gif` | Smooth looping animated GIF radially peeling open and folding shut the Azimuthal Peel-Back Pocket Dome |
| `--xray-movie` | `1m17_interactions_xray_scan.gif` | Smooth looping animated GIF sweeping a live CT/MRI Z-tomography plane from `-4 Å` to `+4 Å` |
| `--score` | *(printed)* | Empirical interaction score and its breakdown |
| `--diagrams ... strata` | `1m17_interactions_strata.png` + `.html` | 3-Layer Exploded Pocket Stratigraphy: vertical isometric Roof Canopy (`z>0`), Suspended Ligand Core (`z=0`), Extruded Floor Basin (`z<0`), Floor vs. Roof `AtomicDockExplain` ΔE asymmetry & Z-ladder (+ interactive Explode Slider `.html`) |
| `--diagrams ... peel` | `1m17_interactions_peel.png` | Azimuthal "Peel-Back" Pocket Dome: inner Floor Basin + radially peeled concentric Roof Collar preserving exact compass bearing + Azimuthal Enclosure Compass Rose & Floor/Roof ΔE anchors |
| `--diagrams ... xray` | `1m17_interactions_xray.png` + `.html` | Translucent X-Ray Glass Lid over solid mineral floor + Z-depth contact ladder + 4 serial CT/MRI Z-slices (`z = −3, −1, +1, +3 Å`) (+ interactive CT Z-Plane Scrubber & Ceiling Opacity `.html`) |
| `--diagrams ... esp` | `1m17_interactions_esp.png` + `.html` | Nature 183 mm Electrostatic Complementarity & Maxwell E-field streamline map (`−grad φ_prot`), ligand EC match/clash halos, parity scatter & sortable HTML table |
| `--diagrams ... tunnel` | `1m17_interactions_tunnel.png` | Nature 183 mm 3D widest-path Escape Tunnel & Bottleneck River profile (`T1` primary egress + `T2` back channel, wall polarity strip, PROTAC `2.2 Å` clearance & gatekeeper residues) |
| `--diagrams ... wiring` | `1m17_interactions_wiring.png` | Nature 183 mm Secondary-Structure Coupling & Second-Shell Wiring rail (α-helices, β-strands, ligand domain clamp, auto-discovered intra-protein salt-bridge/H-bond relays & motif ΔE) |
| `--diagrams ... metallo` | `complex_interactions_metallo.png` + `.html` | Nature 183 mm MetalloMap: 1st/2nd-shell coordination wheel, bond-length & Brown–Altermatt BVS bar chart, Yang τ₄ / Addison τ₅ / ideal-polyhedron RMSD & pocket stratigraphy — or automatic CYP450 heme cross-section & Type-II / 5.0 Å Site-of-Metabolism (SoM) audit (+ `.html`) |
| `--diagrams ... covalent` | `complex_interactions_covalent.png` + `.html` | Nature 183 mm Covalent Warhead & Bürgi–Dunitz Geometry Audit (adduct & pre-covalent trajectory, 95°–120° BD feasibility map, Flippin–Lodge offset, oxyanion hole, pKa activators & scaffold ΔE) (+ `.html`) |
| `--diagrams ... ternary` | `complex_interactions_ternary.png` + `.html` | Nature 183 mm PROTAC / Molecular Glue Ternary Interface Map (split POI/E3 hemispheres, ligand partitioning, direct de novo induced PPI arcs & cooperativity energy split) (+ `.html`) |
| `--diagrams ... confidence` | `complex_interactions_confidence.png` + `.html` | Nature 183 mm AF3 / Boltz-2 / Chai-1 Confidence & Hallucination Autopsy (atom pLDDT/PAE map, zoomed Pocket×Ligand PAE submatrix & \|ΔE\| vs. PAE trust quadrant; B-factor disorder fallback on X-ray PDBs) (+ `.html`) |
| `--diagrams ... origami` | `1m17_interactions_origami.png` + `.html` | Nature 183 mm Pocket Origami: 360° curvilinear unrolled cylinder pocket wall clearance sheet aligned 1:1 with the ligand skeleton rail, radial pinch corridor & polar Deep/Mid/Mouth cross-sections (+ `.html`) |
| `--diagrams ... torque` | `1m17_interactions_torque.png` + `.html` | Nature 183 mm Mechanical Force-Clamp & Torque Seismograph: pairwise soft-core AMBER + H-bond 3D force tethers vs. steric pushbacks, core-to-tail cantilever decay & 6-axis 3D cage restraint radar (+ `.html`) |
| `--diagrams ... desolv` | `1m17_interactions_desolv.png` + `.html` | Nature 183 mm Desolvation 'Water-Tax' & Burial ROI Map: 92-point Shrake–Rupley atomic burial rings, tax-vs-payback budget waterfall & burial vs. ROI phase portrait exposing unpaid polar traps (+ `.html`) |
| `--diagrams ... bioisostere` | `1m17_interactions_bioisostere.png` + `.html` | Nature 183 mm MedChem Scaffold-Hop & Bioisostere Blueprint: pure-graph ring/linker/substituent decomposition fusing Group Efficiency (`GE`), H-bonds, burial, strain & exits into `Keep`/`Grow`/`Core-Hop`/`Replace` prescriptions (+ `.html`) |
| `--diagrams ... coop` | `1m17_interactions_coop.png` + `.html` | Nature 183 mm Cooperative Anchor Clique & Coupling Network: upper-triangular residue cooperativity matrix (`R`/`A`/`2°`/`W`/`P`), circular clique chord ring & energy-ranked cooperative anchor clique bars (+ `.html`) |
| `--diagrams ... growth` | `1m17_interactions_growth.png` + `.html` | Nature 183 mm 2D Growth-Vector & Steric Exclusion Map (emerald subpocket cones Å / Å³, blue solvent/PROTAC exits & hatched steric bumpers `<3.6 Å`) + `.html` |
| `--diagrams ... strain` | `1m17_interactions_strain.png` + `.html` | Nature 183 mm 2D Torsion Strain & Conformational Entropy Map (empirical CSD dihedral gauges, flexible-tail entropy ribbons & MD `−TΔS`) + `.html` |
| `--diagrams ... selectivity` | `1m17_interactions_selectivity.png` + `.html` | Nature 183 mm 2D Selectivity & Clinical Resistance Map (family conservation % anchors vs. selectivity pockets + clinical resistance mutations via built-in panels, `--selectivity-data`, or `--uniprot`) + `.html` |
| `--diagrams ... mollweide` | `1m17_interactions_mollweide.png` | Nature 183 mm 360° equal-area Mollweide spherical cavity projection (also via `--diagrams atlas --atlas-projection mollweide`) |
| `--diagrams ... energy` | `1m17_interactions_energy.png` + `.html` | Nature 183 mm AtomicDockExplain additive per-atom & per-residue force-field energy decomposition (`vdW`, `H-bond`, `Hydrophobic`, `Elec`) + offline `.html` table |
| `--diagrams ... lattice` | `1m17_interactions_lattice.png` | Nature 183 mm flat-vector 3-zone protein + 1 Å / 5 Å Cartesian grid + connected LIGSITE PSP cavity lattice graph + atomic energy overlay |
| `--diagrams ... spectrum` | `1m17_interactions_spectrum.png` + `.html` | Nature 183 mm 5-track atom-resolved SAR biophysical spectrum (fragment topology, burial vs. radial growth clearance, contact leverage, relative B-factor/pLDDT & buried polar check) + `.html` |
| `--diagrams ... section` | `1m17_interactions_section.png` + `.html` | Tomographic 3D Connolly SES pocket cross-section, lifted front lid & 1:1 canyon depth profile (+ interactive HTML) |
| `--diagrams ... atlas` | `1m17_interactions_atlas.png` + `.html` | 3-view orthographic blueprint: bathymetric XY plan + 1:1 YZ & XZ elevations + 3D enclosure telemetry (+ crosshair HTML), or 360° Mollweide via `--atlas-projection mollweide` |
| `--diagrams ... pharmacophore` | `1m17_interactions_pharmacophore.png` | LigandScout-style pharmacophore feature map |
| `--diagrams ... contour` | `1m17_interactions_contour.png` | MOE-style pocket contour & solvent exposure map |
| `--diagrams ... chord` | `1m17_interactions_chord.png` + `.html` | Circos chord diagram (static + offline interactive HTML) |
| `--diagrams ... hydration` | `1m17_interactions_hydration.png` | First- and second-shell water hydration network map; add `--gist FILE` (RustWater / GIST `.json`/`.csv`/`.pdb`/`.dx`) for displaced apo-water ghosts & ΔG coloring |
| `--diagrams ... rdkit` | `1m17_interactions_rdkit.png` | RDKit 2D depiction with highlighted contacts (`--smiles` optional) |
| `--diagrams ... matrix` | `1m17_interactions_matrix.png` | Residue × ligand-atom distance bubble matrix with marginal counts |
| `--diagrams ... sequence` | `1m17_interactions_sequence.png` | Collapsed protein sequence track highlighting binding motifs |
| `--diagrams ... flow` | `1m17_interactions_flow.png` | Alluvial (Sankey) flow: ligand part → interaction type → residue |
| `--diagrams ... geometry` | `1m17_interactions_geometry.png` | Contact distances vs. typical ranges & detection cutoffs |
| `--compare other.pdb` | `1m17_vs_other_difference.png` | Complex-vs-complex interaction difference diagram; add `--diff-energy` for Dual-Complex ΔΔE & Steric Volume-Delta (`_diff_energy.png`), `--morph` for Apo-to-Holo Induced-Fit Pocket Morph (`_morph.png`, accepts ligand-free apo PDBs), or `--merge` for FBDD Fragment Merging & Linker Blueprint (`_merge.png`) |
| `--export network` | `1m17_interactions_network.html` | Offline interactive draggable 2D contact network |
| `--export cinema` | `1m17_interactions_cinema.html` | Standalone Three.js PBR Cinema Viewer with live Roof Explode & Retina residue labels |
| `--export tikz` | `1m17_interactions_tikz.tex` | Editable LaTeX/TikZ figure with named colours |
| `--export chimerax` / `pymol` | `_chimerax.cxc` / `_pymol.pml` | Ready-to-render 3D scene scripts for ChimeraX and PyMOL |
| `--export vega` / `plotly` | `_vega.vl.json` / `_plotly.json` + `.html` | Declarative Vega-Lite & Plotly specs for web/notebooks |

Use `-o` to name the main image; its extension sets the format (`.png`,
`.svg`, `.pdf`). Use `--diagrams` to pick any combination of the thirty-one styles,
for example `--diagrams esp tunnel wiring strata peel xray`. Passing `all` draws
every style (`rdkit` automatically skipped when RDKit is not installed).

### The three diagrams

**Modern 2D.** Each residue is placed beside the part of the ligand it
contacts, so lines stay short. Boxes are coloured by residue type
(hydrophobic, polar, positive, negative), a blue outline marks
solvent-accessible residues, and hydrogen-bond distances are printed. Add
`--show-nearby` to include binding-site residues that make no specific contact.

![Modern 2D diagram](https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/diagram_modern_1m17.png)

**Classic.** The original PandaMap diagram: residues evenly spaced on a circle,
with haloes for solvent accessibility.

![Classic diagram](https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/diagram_classic_1m17.png)

**3D contacts.** The ligand is drawn as 3D sticks with each contacting residue
as a transparent stick model around it. The residue atom that makes each
contact is a solid sphere labelled with its atom name, for example `CD1` of
LEU 694. Residues are moved outwards so nothing overlaps, so line lengths are
not to scale; the printed distances are the real ones.

![3D contact view](https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/contacts_3d_1m17.png)

### Colour schemes (`--color-scheme`)

All three diagrams (modern, classic and 3D contacts) come in five colour
schemes, carried over from the retired PandaMap-Color package: `default`, `colorblind` (Okabe–Ito),
`monochrome`, `dark` and `publication` (Nature palette, as in the summary
figure).

```bash
pandamap complex.pdb --color-scheme colorblind
```

The grid at the [top of this page](#readme) shows all three diagrams in
every scheme; full-size images are in the
[example gallery](https://github.com/pritampanda15/PandaMap/tree/main/example#colour-schemes).

For your own colours, pass a JSON file. Any key you leave out keeps the
default:

```json
{
  "colours": {"hydrogen_bonds": "#1b7837", "water_bridges": "#2166ac"},
  "atom_colours": {"N": "#2166ac", "O": "#b2182b"},
  "residue_fills": {"Hydrophobic residue": "#fff7bc", "Polar residue": "#deebf7"},
  "ink": "#222222",
  "paper": "#ffffff"
}
```

```bash
pandamap complex.pdb --color-scheme my_colours.json
```

Further keys: `box_edge` and `solvent_edge` (residue outlines; the classic
diagram tints its discs with `solvent_edge`) and `stick_colours` (residue
sticks in the 3D view, by residue class). Scheme files written for
PandaMap-Color (`interaction_styles`, `element_colors`, `residue_colors`,
`background_color`) work unchanged. In Python, pass `color_scheme=` to
`run_analysis()` or `visualize()`. The summary figure (`--plots`) keeps its
journal palette, and the HTML viewer its own colours.

### Biophysics, Mechanism & Campaign Suite (`esp`, `tunnel`, `wiring`, `--diff-energy`, Campaign SAR & MD Microstates)

Six zero-dependency plates covering electrostatics, unbinding kinetics, structural mechanism of action, mutant resistance autopsies, docking screens, and MD state-switching:

- **Electrostatic Complementarity & Field-Line Map (`--diagrams esp`, `draw_esp_map()`, `compute_electrostatic_complementarity()`)**: Evaluates softened distance-dependent Coulomb potential from AMBER ff14SB protein charges and Gasteiger ligand charges to draw protein electrostatic contours, Maxwell electric field streamlines (`−grad φ_prot`), emerald match vs. crimson clash ligand halos, a `φ_lig` vs. `φ_prot` parity scatter, and an offline sortable `.html` table.
- **Escape Tunnel & Bottleneck Channel Map (`--diagrams tunnel`, `draw_escape_tunnel()`, `analyze_escape_tunnels()`)**: Pure-NumPy 3D widest-path Dijkstra on the protein clearance grid locates the **Primary Solvent Egress (`T1`)** and an independent **Secondary Back Channel (`T2`)**, plotting the projected 3D channels, straightened **"Bottleneck River"** radius profile `±r(s)` with polar/hydrophobic wall striping and PROTAC linker clearance (`2.2 Å`), plus ranked gatekeeper residues.
- **Secondary-Structure Coupling & Second-Shell Wiring (`--diagrams wiring`, `draw_wiring_diagram()`, `analyze_wiring()`)**: Reads PDB `HELIX`/`SHEET` records (with Cα geometry fallback for mmCIF/PDBQT) to draw an architectural protein rail linking α-helices, β-strands, and loops down to ligand functional zones, while auto-discovering **second-shell intra-protein salt bridges & H-bond relays** (e.g. EGFR `LYS 721–GLU 738` and `LYS 721–ASP 831`) and mechanical clamping ΔE per motif.
- **Dual-Complex ΔΔE & Steric Volume-Delta Autopsy (`--compare mut.pdb --diff-energy`, `draw_diff_energy()`, `compute_diff_energy()`)**: Compares wild-type vs. resistance mutant (or pose A vs. pose B), combining hatched crimson steric wall encroachment / emerald opened void with per-atom & per-residue `AtomicDockExplain` ΔΔE waterfalls and force-field component shifts.
- **Multi-Pose / Docking-Campaign SAR Landscape (automatic in batch / `--all-poses`, `draw_campaign_sar()`, disable via `--no-campaign-plot`)**: Pure-NumPy average-linkage hierarchical clustering (zero SciPy) over interaction fingerprints writes `campaign_sar_landscape.png` pairing the clustered glyph matrix with aligned docking score vs. `AtomicDockExplain` ΔE bars (exposing steric-clashing decoys in red) and consensus anchor conservation (`≥75%`).
- **MD Binding-Mode Microstates & Cooperative Contact Network (automatic in `--traj`, `draw_md_microstates()`, `analyze_md_microstates()`, disable via `--no-microstates`)**: Pure-NumPy PCA + k-means++ on `trajectory_fingerprints.csv` writes `trajectory_microstates.png` revealing Markov binding-mode state populations, dwell times `τ`, transition probabilities, pairwise contact `φ`-correlation (cooperative lock vs. mutually exclusive toggle), and a time-resolved microstate switching barcode.

```bash
# Electrostatic field-line EC, 3D escape tunnel & secondary-structure wiring in one run
pandamap example/1m17.pdb --ligand AQ4 --diagrams esp tunnel wiring

# WT vs. mutant structural autopsy (contact difference + ΔΔE & steric volume delta)
pandamap egfr_wt.pdb --compare egfr_t790m.pdb --diff-energy

# Docking campaign SAR landscape (writes batch_summary.csv + campaign_sar_landscape.png)
pandamap --protein receptor.pdb --ligand vina_poses.pdbqt --all-poses --outdir screen
```

### Tomographic Pocket Cross-Section (`--diagrams section`) & 3-View Pocket Atlas (`--diagrams atlas`)

Two zero-dependency 3D Connolly Solvent-Excluded Surface (SES) cross-section blueprints rendered directly in pure NumPy + Matplotlib in ~1 second — each automatically accompanied by a self-contained offline interactive `.html` explorer:

- **Tomographic Pocket Cross-Section (`--diagrams section`)**: Slices the protein cleanly along the ligand's principal plane (PCA) into four locked panels — **a** full-protein side-view orientation, **b** zoomed **lifted front lid** showing ceiling contacts, **c** architectural cross-section with multi-scale ambient occlusion, 2 Å topographic depth contours, mineral physicochemical wall tinting (`--section-color mineral_chemistry|mineral`), real 3D water nodes, solid back-wall vs. dashed front-lid (`↑`) badges, and **d** a pixel-exact **1:1 Å-locked longitudinal canyon depth profile** (`x` vs. `z`).
- **3-View Orthographic Pocket Atlas (`--diagrams atlas`)**: A CAD-style 2×2 engineering blueprint pairing a bathymetric **XY Plan View** (1.5 Å depth terraces on a warm limestone or dark obsidian slab with charcoal/CPK ligand sticks) with **1:1 pixel-locked YZ Transverse** and **XZ Longitudinal** elevations plus a **Pocket Telemetry Card** (3D solid-angle enclosure %, back floor, roof arch, floor/roof balance, and contact mix). The companion `.html` adds live synchronized **3-axis crosshairs** across all three views.

| Tomographic Cross-Section — Dark (`--diagrams section -c dark`) | 3-View Orthographic Pocket Atlas (`--diagrams atlas`) |
|:---:|:---:|
| <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/pocket_section_1m17_dark.png" width="440"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/pocket_atlas_1m17.png" width="440"> |
| Dark keynote plate with lifted ceiling & 1:1 canyon profile | XY bathymetry + 1:1 YZ & XZ elevations + 3D enclosure telemetry |

```bash
# Tomographic pocket cross-section (+ offline interactive .html)
pandamap example/1m17.pdb --ligand AQ4 --diagrams section

# Both styles together in dark mode (or monochrome mineral wall / polar-only anchors)
pandamap example/1m17.pdb --ligand AQ4 --diagrams section atlas --color-scheme dark
pandamap example/1m17.pdb --ligand AQ4 --diagrams section --section-color mineral --no-pocket-hydrophobic

# Interactive HTML explorer only (or static PNG without .html via --no-interactive)
pandamap example/1m17.pdb --ligand AQ4 --diagrams section -o erlotinib_section.html
```

### 3D Pocket Cutaway Suite (`strata`, `peel`, `xray`), Animated Movies & Three.js PBR Cinema Viewer (`--cinema`)

Four original non-book ways to inspect both sides of a buried 3D binding pocket (Roof `z > 0` and Floor `z < 0`) with **zero mirror-flipping** and **zero extra Python dependencies** (pure BioPython + NumPy + Matplotlib + Pillow):

- **3-Layer Exploded Pocket Stratigraphy (`--diagrams strata`, `draw_pocket_strata()`, `--strata-movie`, `render_strata_movie()`)**: Vertically separates the binding site along its principal ligand normal into three aligned isometric strata — **Roof Canopy (`z > 0`)**, **Suspended Ligand Core (`z = 0`)**, and **Extruded Floor Basin (`z < 0`)** — linked by exact vertical plumb-line contact rays. Paired with Floor vs. Roof `AtomicDockExplain` ΔE asymmetry bars, a signed Z-elevation contact ladder, an offline interactive **Explode Slider (`0% → 100%`) `.html`** companion, and an exportable looping **explode `.gif` movie (`--strata-movie`)**.
- **Azimuthal "Peel-Back" Pocket Dome (`--diagrams peel`, `draw_pocket_peel()`, `--peel-movie`, `render_peel_movie()`)**: One circular architecture uniting the inner **Pocket Floor Basin** with a radially peeled concentric **Roof Collar** that preserves every roof residue's exact compass bearing across the crease (no left/right reflection), alongside an **Azimuthal Wall Enclosure Compass Rose**, ranked Floor (`↓`) vs. Roof (`↑`) ΔE anchors, and a looping **radial peel-open `.gif` movie (`--peel-movie`)**.
- **Translucent X-Ray Glass Lid & Serial CT/MRI Tomography (`--diagrams xray`, `draw_pocket_xray()`, `--xray-movie`, `render_xray_movie()`)**: Overlays a frosted violet X-ray glass ceiling contour mesh directly over the solid mineral pocket floor in a single 3D frame, coupled with a signed Z-depth ladder, **4 serial CT/MRI Z-slices (`z = −3, −1, +1, +3 Å`)**, an offline interactive **CT Z-Plane Scrubber & Ceiling Opacity `.html`**, and a looping **live CT Z-plane scan `.gif` movie (`--xray-movie`)**.
- **Three.js PBR Cinema Viewer (`--cinema`, `--export cinema`, `write_cinema_html()`, `build_cinema_scene()`)**: Generates a standalone Three.js PBR studio HTML viewer with Floor (teal) vs. Roof (violet) split smooth Cα cartoon ribbons, ceramic-gloss PBR ligand and pocket sidechains, bridging water beads, pulsing luminous contact trails, **live Retina collision-free residue labels** (`Labels: All / Polar / Off`), a live **Pocket Roof Explode (`0 → 14 Å`)** slider, composited **`Save High-Res PNG`**, and automatic multi-pose docking animation when given a multi-pose `--ligand` file.

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/pocket_strata_1m17.png" alt="PandaMap 3-Layer Exploded Pocket Stratigraphy (1M17 AQ4)" width="880">
  <br>
  <sub><b>3-layer exploded pocket stratigraphy</b> (<code>--diagrams strata</code>): aligned Roof Canopy, Suspended Ligand Core, and Floor Basin with vertical plumb-line contacts, Floor vs. Roof ΔE asymmetry, Z-elevation ladder, and interactive Explode Slider <code>.html</code>.</sub>
</p>

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/pocket_peel_1m17.png" alt="PandaMap Azimuthal Peel-Back Pocket Dome (1M17 AQ4)" width="880">
  <br>
  <sub><b>Azimuthal peel-back pocket dome</b> (<code>--diagrams peel</code>): inner Floor Basin + radially peeled Roof Collar keeping every residue at its true compass bearing, paired with the Azimuthal Enclosure Rose and Floor vs. Roof ΔE anchors.</sub>
</p>

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/pocket_xray_1m17.png" alt="PandaMap Translucent X-Ray Glass Lid and Serial CT Tomography (1M17 AQ4)" width="880">
  <br>
  <sub><b>X-ray pocket glass &amp; serial CT tomography</b> (<code>--diagrams xray</code>): solid mineral floor under frosted violet ceiling contours, signed Z-depth ladder, 4 serial Z-slices (<code>z = −3, −1, +1, +3 Å</code>), and interactive Z-Plane Scrubber <code>.html</code>.</sub>
</p>

```bash
# All three 3D pocket cutaway figures (+ interactive strata & xray HTML)
pandamap example/1m17.pdb --ligand AQ4 --diagrams strata peel xray

# Animated looping GIFs (strata explode, peel-back dome, X-ray CT scan) + Cinema Viewer
pandamap example/1m17.pdb --ligand AQ4 --strata-movie --peel-movie --xray-movie --cinema

# Multi-pose docking Cinema Viewer (auto-animates ranked Vina/SDF poses into Mode #1 lock)
pandamap --protein receptor.pdb --ligand vina_poses.pdbqt --diagrams none --cinema-output docking_cinema.html
```

### Nature-Style Inference Suite: Atomic Energy (`--diagrams energy`), Pocket-Grid Lattice (`--diagrams lattice`) & SAR Spectrum (`--diagrams spectrum`)

Three zero-dependency biophysical inference plates sized to exact **Nature Portfolio double-column width (`183 mm = 7.20 in`)**, set in **global Nature Arial/Helvetica typography** (`pdf.fonttype = 42`, `svg.fonttype = 'none'`), and rendered with the approved flat NPG palette:

- **Atomic Energy Attribution (`--diagrams energy`, `draw_energy_attribution()`, `attribute_energies()`)**: Integrates the additive physics-based decomposition engine from [AtomicDockExplain](https://github.com/pritampanda15/AtomicDockExplain) (united-atom AMBER ff14SB protein charges, Gasteiger ligand equilibration, AMBER Lennard-Jones 12-6 with covalent exclusion, distance-dependent Coulomb `4r`, PandaMap-coupled Gaussian H-bonds, and linear hydrophobic contact energy) satisfying the exact additivity invariant `ΔE_total = Σ ΔE_atoms = Σ ΔE_residues = Σ ΔE_pairs`. Renders **a** 2D atomic ΔE map with clash/hotspot callouts, **b** stacked residue energy decomposition, and **c** top stabilizing & clashing atom–residue pairs (+ offline `.html` table).
- **Pocket-Grid Cavity Lattice (`--diagrams lattice`, `draw_pocket_lattice()`)**: Flat-vector 4-panel geometric blueprint inspired by classic LIGSITE / Cartesian pocket-lattice schematics — **a** 3-zone protein cross-section (solvent / 1.4 Å SAS rim / core) over a 1 Å fine / 5 Å coarse grid, **b** connected LIGSITE Protein–Solvent–Protein (`PSP`) cavity lattice graph (`•—•—•`) isolating both the bound active site and secondary sub-pockets, **c** zoomed 1 Å active-site grid with per-atom ΔE circles and sparse directional contacts, and **d** NPG residue decomposition bars.
- **SAR Biophysical Spectrum (`--diagrams spectrum`, `draw_sar_spectrum()`)**: Five synchronized tracks aligning every ligand heavy atom across chemically partitioned fragments (ordered from buried core to solvent-exposed handle) — **a** fragment topology & leverage halos, **b** mirrored 3D solid-angle burial (`↑ %`) vs. outward radial growth clearance (`↓ Å`) flagging growable sub-pocket bays (`≥3.2 Å`) and solvent exits, **c** geometric-optimality contact leverage bars, **d** normalized crystallographic B-factor (or AF3/Boltz pLDDT) with unsatisfied buried polar alerts, and **e** quantitative fragment summary table (+ offline `.html`).

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/energy_attribution_1m17.png" alt="PandaMap Atomic Energy Attribution (1M17 AQ4) — Nature 183 mm plate" width="880">
  <br>
  <sub><b>Atomic energy attribution</b> (<code>--diagrams energy</code>): exact additive force-field decomposition (<code>ΔE = −8.29 kcal/mol</code> for EGFR–erlotinib) across ligand atoms, stacked residue components, and top stabilizing/destabilizing pairs.</sub>
</p>

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/pocket_lattice_1els.png" alt="PandaMap Pocket-Grid Cavity Lattice (1ELS PAH) — Nature 183 mm plate" width="880">
  <br>
  <sub><b>Pocket-grid cavity lattice</b> (<code>--diagrams lattice</code>): flat-vector 3-zone protein + 1 Å / 5 Å Cartesian grid + connected LIGSITE PSP cavity graph isolating the buried enolase active site and secondary cavities alongside atomic ΔE and the <code>LYS 345 · C1</code> steric clash.</sub>
</p>

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/sar_spectrum_1m17.png" alt="PandaMap SAR Biophysical Spectrum (1M17 AQ4) — Nature 183 mm plate" width="880">
  <br>
  <sub><b>SAR biophysical spectrum</b> (<code>--diagrams spectrum</code>): 5-track synchronized atom-resolved map of erlotinib fragments (<code>F1</code>–<code>F4</code>), pairing 3D pocket burial against outward growth clearance, contact leverage, relative B-factor rigidity, and the unsatisfied buried polar flag on <code>O3</code>.</sub>
</p>

```bash
# Render all three Nature 183 mm biophysical inference plates in one run
pandamap example/1m17.pdb --ligand AQ4 --diagrams energy lattice spectrum

# Editable publication vector PDF/SVG or dark keynote mode
pandamap example/1m17.pdb --ligand AQ4 --diagrams energy -o fig_energy.pdf
pandamap example/1m17.pdb --ligand AQ4 --diagrams spectrum --color-scheme dark
```

### Medicinal Chemistry 2D Overlay Suite (`growth`, `strain`, `selectivity`), RustWater/GIST Hydration & 360° Mollweide Pockets

Five additional zero-dependency Nature 183 mm visualizations designed specifically for hit-to-lead SAR, conformational pose QC, resistance profiling, hydration thermodynamics, and zero-occlusion cavity comparison:

- **2D Growth-Vector & Steric Exclusion Map (`--diagrams growth`, `draw_growth_map()`, `analyze_growth_vectors()`)**: Projects **directional emerald growth cones** (exact outward probe depth in Å + 1 Å LIGSITE connected subpocket volume in Å³), **blue solvent/PROTAC linker exit vectors**, and **hatched steric exclusion bumpers (`< 3.6 Å`)** straight onto the 2D skeletal ligand alongside ranked growth-bay and steric-wall bar panels (+ offline `.html`).
- **2D Torsion Strain & Conformational Entropy Map (`--diagrams strain`, `draw_torsion_strain()`, `compute_torsion_strain()`)**: Bundles a lightweight empirical CSD torsion-energy library (aryl-ether, aryl-amine, glycol `O–C–C–O` gauche effect, aryl-amide, biaryl, aryl-alkyl, ester, sulfonamide, phosphonate, alkane) to render **mini 24-sector circular dihedral strain gauges** for every rotatable bond, flexible-chain entropy ribbons, and CSD potential curves. When multi-frame coordinates (`traj_coords` or multi-MODEL PDB) are supplied, automatically overlays **MD conformational rotor entropy (`−TΔS`)** clouds.
- **2D Selectivity & Clinical Resistance Map (`--diagrams selectivity`, `draw_selectivity_map()`, `analyze_selectivity()`)**: Color-codes ligand contact halos and residue badges by **target-family conservation %** (conserved pan-family potency anchors `≥80%` vs. variable selectivity pockets `<45%`) and flags **clinical resistance mutation sites** (e.g., EGFR `T790M`, `C797S`, ABL1 `T315I`) directly on the contacting ligand atoms. Supports built-in curated target panels, custom `--selectivity-data JSON`, and optional live UniProt REST queries (`--uniprot ID`).
- **RustWater / GIST Hydration Upgrade (`--diagrams hydration --gist FILE`, `load_gist_data()`)**: Parses `.json`, `.csv`/`.tsv`, apo-water `.pdb`, or OpenDX `.dx` GIST grids to draw **dashed amber displaced apo-water ghosts underneath the ligand**, buried polar desolvation-cost halos, and **$\Delta G$-colored happy (teal) vs. unhappy (red) retained water beads**.
- **360° Equal-Area Mollweide Pocket Projection (`--diagrams mollweide` or `--diagrams atlas --atlas-projection mollweide`, `draw_pocket_mollweide()`)**: Projects the entire 4π steradian binding cavity around the ligand centroid onto a single zero-occlusion equal-area Mollweide globe with radial wall bathymetry, dashed cyan solvent-exit portals, projected ligand scaffold, contacting residue markers, solid-angle radius histogram, and hemisphere enclosure balance.

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/growth_map_1m17.png" alt="PandaMap 2D Growth-Vector & Steric Exclusion Map (1M17 AQ4)" width="880">
  <br>
  <sub><b>Growth-vector &amp; steric exclusion map</b> (<code>--diagrams growth</code>): emerald subpocket growth cones (depth Å &amp; LIGSITE volume Å³), blue solvent/PROTAC exits, hatched red steric bumpers (&lt;3.6 Å), and ranked growth/wall panels.</sub>
</p>

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/torsion_strain_1m17.png" alt="PandaMap 2D Torsion Strain & Conformational Entropy Map (1M17 AQ4)" width="880">
  <br>
  <sub><b>Torsion strain &amp; conformational entropy map</b> (<code>--diagrams strain</code>): empirical CSD dihedral strain gauges on every rotatable bond, flexible-chain rotor entropy ribbons, per-rotor breakdown, and CSD potential profiles.</sub>
</p>

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/selectivity_map_1m17.png" alt="PandaMap 2D Selectivity & Clinical Resistance Map (1M17 AQ4)" width="880">
  <br>
  <sub><b>Selectivity &amp; clinical resistance map</b> (<code>--diagrams selectivity</code>): kinome conservation % separating conserved potency anchors (navy, ≥80%) from variable selectivity pockets (teal, &lt;45%), with the clinical EGFR gatekeeper resistance hotspot (<code>THR 766 → T790M, &gt;100×</code>) flagged directly on the contacting quinazoline nitrogen.</sub>
</p>

| 360° Equal-Area Mollweide Pocket (`--diagrams mollweide`) | RustWater / GIST Hydration Upgrade (`--diagrams hydration --gist`) |
|:---:|:---:|
| <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/mollweide_1m17.png" width="490"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/hydration_gist_1m17.png" width="370"> |
| Zero-occlusion 4π sr spherical cavity bathymetry, solvent portal & hemisphere balance | Dashed amber displaced apo-water ghosts underneath ligand + ΔG-colored waters |

```bash
# Growth vectors, CSD torsion strain, selectivity/resistance, and 360° Mollweide pocket
pandamap example/1m17.pdb --ligand AQ4 --diagrams growth strain selectivity mollweide

# Custom selectivity JSON or live UniProt clinical variant lookup
pandamap complex.pdb --diagrams selectivity --selectivity-data kinome_panel.json
pandamap complex.pdb --diagrams selectivity --uniprot P00533

# RustWater / GIST hydration thermodynamics overlay (.json, .csv, .tsv, .pdb, or .dx)
pandamap example/1m17.pdb --ligand AQ4 --diagrams hydration --gist rustwater_sites.json

# Switch Pocket Atlas directly to 360° equal-area Mollweide projection
pandamap example/1m17.pdb --ligand AQ4 --diagrams atlas --atlas-projection mollweide
```

### Pharmacophore Feature Map (`--diagrams pharmacophore`)

A LigandScout-style 2D pharmacophore map showing **what each chemical group of
the ligand actually does** inside the binding site: directional hydrogen-bond
donor (green) and acceptor (red) arrows, hydrophobic spheres (amber), aromatic
rings (dashed violet), positive/negative ionisable charge centres, water-mediated
bridges (`W`), and halogen/metal sites — each tied cleanly to its contacting
residues. Supports all colour schemes (including dark mode) and vector `.svg`/`.pdf`
output.

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/pharmacophore_1m17.png" alt="PandaMap Pharmacophore Feature Map for EGFR bound to erlotinib (1M17)" width="660">
</p>

```bash
pandamap example/1m17.pdb --ligand AQ4 --diagrams pharmacophore -o erlotinib_pharmacophore.svg
```

### Pocket Contour, RDKit, Matrix, Sequence, Flow & Geometry Views

Six additional publication views selectable via `--diagrams` — covering MOE-style
pocket inspection, native RDKit chemical depictions, and crisp analytical charts
that stay uncluttered even for dense binding sites:

| Pocket contour (`contour`) | RDKit depiction (`rdkit`) | Contact matrix (`matrix`) |
|:---:|:---:|:---:|
| <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/contour_1m17.png" width="270"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/rdkit_1m17.png" width="270"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/matrix_1m17.png" width="270"> |
| MOE-style outline, solvent halos & directional H-bonds | Native RDKit 2D layout with residue annotations | Residue × ligand-atom bubble matrix + marginal counts |

| Contact flow (`flow`) | Geometry check (`geometry`) |
|:---:|:---:|
| <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/flow_1m17.png" width="420"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/geometry_1m17.png" width="420"> |
| Alluvial (Sankey): ligand part → interaction → residue | Contact distances vs. typical ranges & hard cutoffs |

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/sequence_1m17.png" alt="PandaMap collapsed protein sequence track highlighting binding motifs" width="860">
  <br>
  <sub><b>Sequence track</b> (<code>--diagrams sequence</code>): binding residues mapped onto the protein primary sequence with non-contacting stretches collapsed (<code>// 17 aa</code>) so motifs like the EGFR kinase hinge (764–772) stand out immediately.</sub>
</p>

```bash
# Combine any styles in one command
pandamap example/1m17.pdb --ligand AQ4 --diagrams pharmacophore contour matrix sequence flow geometry

# RDKit depiction with an explicit CCD SMILES bond-order template
pandamap example/1m17.pdb --ligand AQ4 --diagrams rdkit \
    --smiles 'COCCOc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOC'
```

### Chord Diagram, Hydration Network & Difference Map

Three specialized views for network-level analysis, structural waters, and
complex-vs-complex comparisons (WT vs. mutant, docked vs. crystal, wet vs. dry):

| Circos chord (`--diagrams chord`) | Hydration network (`--diagrams hydration`) | Difference map (`--compare FILE`) |
|:---:|:---:|:---:|
| <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/chord_diagram_1m17.png" width="270"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/hydration_map_1els.png" width="270"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/difference_rism_waters.png" width="270"> |
| Static figure + offline interactive `_chord.html` | 1st/2nd-shell waters shaded by burial or B-factor | Shared (dark), A-only (blue), B-only (orange) + mutations |

```bash
# Chord diagram (+ interactive HTML) and hydration network map
pandamap example/1m17.pdb --ligand AQ4 --diagrams chord hydration

# Compare WT vs mutant (or with vs without waters) on one shared 2D layout
pandamap wildtype.pdb --compare mutant.pdb --diagrams none
```

### Multi-Ligand Comparative Interaction & Occupancy Analysis (`--compare-ligands`)

Compare **2 or more ligands** bound to the same target protein across static
PDB/mmCIF/docked complexes, live MD trajectories (`topology:trajectory`),
already-completed PandaMap trajectory output folders, or a mix of both.
Automatically quantifies **Conserved Core**, **Differential**, and
**Ligand-Specific** binding-site residues, computes normalized **Selectivity
Indices (`0–1`)**, **Relative Residue Importance Scores**, and pairwise ligand
cosine/Jaccard similarity, and outputs a Nature 183 mm 3-panel comparative
occupancy heatmap (`.png`/`.svg`/`.pdf`), an offline filterable & sortable
interactive explorer (`.html`), wide/long CSV tables, JSON, and a text summary:

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/comparative_occupancy_egfr.png?v=4.17.2" alt="PandaMap Multi-Ligand Comparative Interaction and Occupancy Heatmap" width="860">
</p>

```bash
# Compare multiple static PDB/mmCIF complexes
pandamap --compare-ligands complex_A.pdb complex_B.pdb complex_C.pdb \
    --labels "Ligand A" "Ligand B" "Ligand C" --outdir comp_out

# Compare multiple docked ligands against one shared receptor
pandamap --protein receptor.pdb --compare-ligands ligA.sdf ligB.pdbqt ligC.mol2 \
    --protonate --outdir comp_docking

# Compare multiple MD trajectories directly (Rust engine: .xtc, .dcd, .nc, .h5)
pandamap --compare-ligands ligA.pdb:simA.xtc ligB.pdb:simB.dcd ligC.prmtop:simC.nc \
    --labels "Erlotinib" "Gefitinib" "Osimertinib" --outdir comp_md

# Compare already-completed PandaMap trajectory output folders instantaneously (<1 s)
pandamap --compare-ligands traj_out_A/ traj_out_B/ traj_out_C/ --outdir comp_fast
```

### Web, LaTeX/TikZ & 3D Molecular-Viewer Exports (`--export`)

Export detected contacts directly into editable publication formats, interactive
dashboards, or ray-traced 3D molecular viewers:

```bash
pandamap example/1m17.pdb --ligand AQ4 --diagrams modern --export network tikz chimerax pymol vega plotly
```

| Format | Files | What it writes |
|---|---|---|
| `network` | `_network.html` | Self-contained **offline** interactive 2D network: **drag residue cards** to tidy the layout, hover to highlight contacts, click legend chips to filter, and download SVG/PNG |
| `tikz` | `_tikz.tex` | Editable **LaTeX/TikZ** `tikzpicture` with named `\definecolor` styles (`\usepackage{tikz}` + `\input{...}`) typeset in your manuscript's exact fonts |
| `chimerax` | `_chimerax.cxc` | Ready-to-run **ChimeraX** scene script (transparent cartoon, labelled sticks, ring centroid markers, water spheres, coloured dashed contacts, supersampled PNG render) |
| `pymol` | `_pymol.pml` | Ready-to-run **PyMOL** scene script (`pymol <file>.pml`) with ring pseudoatoms, coloured dashes, and `ray=1` PNG export |
| `vega` | `_vega.vl.json`, `_vega.html` | Declarative **Vega-Lite v5** spec (bubble matrix + distance strip with linked legend) for Observable, JupyterLab, or Altair |
| `plotly` | `_plotly.json`, `_plotly.html` | Interactive **Plotly** figure JSON + standalone viewer page |

### Text report (`--report`)

An 80-column UTF-8 report that reads well in a terminal or an editor: a header
card and overview (ligand composition, binding site), **key findings** written
out as sentences (hydrogen bonds, contact mix, hot-spot residues, water
bridges, ligand N/O atoms with no polar partner, distances outside the
typical range), an interaction profile with bars per type and per class, one
table per interaction type (backbone or side chain; for hydrogen bonds the
donor side and a Jeffrey distance grade), the ligand's N and O atoms with
their burial and polar partners, a per-residue table, and the detection
cutoffs. Shortened here:

```
╭──────────────────────────────────────────────────────────────────────────────╮
│ PandaMap · Protein–ligand interaction report                                 │
│ 1m17.pdb · AQ4 A:999                             PandaMap 4.8.0 · 2026-12-07 │
╰──────────────────────────────────────────────────────────────────────────────╯

  Structure      1m17.pdb
  Ligand         AQ4 · chain A · residue 999
  Composition    29 heavy atoms (C22 N3 O4) · 3 rings (3 aromatic)
  Binding site   15 residues in chain A · 8 solvent-exposed
  Contacts       19 across 8 interaction types

 KEY FINDINGS ──────────────────────────────────────────────────────────────────
  • 4 hydrogen bonds, all to backbone atoms; the shortest is MET 769 A N···N2 at
    2.70 Å (moderate).
  • Largest share: hydrophobic contacts, 9 of 19 (47 %); then polar (5), π (4)
    and charged (1).
  • Most contacts: MET 769, PRO 770, LEU 694 and ASP 831 (2 each).
  • 1 water bridge: THR 766 A OG1···HOH 10···N3.
  • 2 ligand N/O atoms with no polar partner: O1 (exposed), O3 (partly buried).
  • 2 contacts outside the typical distance range: ionic ASP 831 A OD2···N1
    5.43 Å; alkyl-π ALA 719 A CB···C19 3.31 Å.

 INTERACTION PROFILE ───────────────────────────────────────────────────────────
  Type                      n   Share                      Closest     Mean
  Hydrogen bonds            4   ███▊                 21%    2.70 Å  3.10 Å
  Water bridges             1   █                     5%    3.10 Å  3.10 Å
  Ionic interactions        1   █                     5%    5.43 Å  5.43 Å
  ...
  ────────────────────────
  Polar                     5   ████▊                26%
  Charged                   1   █                     5%
  π                         4   ███▊                 21%
  Hydrophobic               9   ████████▌            47%

 HYDROGEN BONDS · 4 ────────────────────────────────────────────────────────────
   #  Residue      Atom     Ligand  Distance  Donor    Grade     Note
   1  MET 769 A    N    bb  N2        2.70 Å  protein  moderate
   2  PRO 770 A    O    bb  O4        3.21 Å  ligand   weak
   3  GLY 772 A    N    bb  O4        3.24 Å  protein  weak
   4  LEU 694 A    O    bb  O2        3.27 Å  ligand   weak

  ...

 LIGAND N AND O ATOMS · 7 ──────────────────────────────────────────────────────
  Atom   Environment         Polar partners
  N1     exposed (2)         ionic ASP 831 A OD2 5.43 Å
  O1     exposed (1)         none
  O2     exposed (2)         H-bond LEU 694 A O 3.27 Å
  O3     partly buried (7)   none
  ...

 RESIDUES · 15 ─────────────────────────────────────────────────────────────────
  Residue      Class         n   Closest  Exposed  Contacts
  MET 769 A    hydrophobic   2    2.70 Å  ·        H-bond (bb), alkyl-π
  ASP 831 A    negative      2    3.11 Å  yes      ionic, donor-π
  PRO 770 A    hydrophobic   2    3.21 Å  ·        H-bond (bb), alkyl-π
  ...
```

The report is for reading. To load results into another program, use `--csv`
or `--json`.

### Validity checks (`--validate`)

Every small molecule makes contacts with something; the question is whether
*these* contacts are trustworthy. `--validate` adds a section that checks the
pose and the data behind it, and says so in plain words:

| Check | What it asks |
|---|---|
| **Clashes** | Do ligand and protein heavy atoms come closer than they physically can? Over 0.4 Å of van der Waals overlap is a modelling error, not an interaction. Pairs that can hydrogen bond are measured against a 2.4 Å floor instead, and metals against 1.8 Å, because those bonds are *meant* to be short |
| **H-bond geometry** | How many hydrogen bonds were tested against a true D-H···A angle, and how many rest on the heavy-atom proxy because the donor carries no hydrogen |
| **Ligand order** | Occupancy, and the ligand's B-factors against those of the pocket it sits in. A ligand far less ordered than its own pocket is weak evidence. One value repeated over every atom is reported as a docking placeholder, not as order |
| **Burial** | How much of the ligand's surface the protein encloses (Shrake-Rupley, waters excluded). A molecule lying on a flat patch is usually a crystallisation artefact or a secondary site |
| **Unsatisfied polar** | Buried ligand N/O atoms with no polar partner. Each is a desolvation cost left unpaid |
| **Model confidence** | For predicted structures, ligand and pocket pLDDT and interface PAE from `--confidence` |
| **Experimental data** | Method and resolution, so you know how much to read into side-chain positions |

```
 VALIDATION ────────────────────────────────────────────────────────────────────
  [FAIL] Clashes            1 over 0.4 Å overlap; worst C1···LYS 345 A NZ at
                            2.28 Å (0.97 Å overlap)
  [warn] H-bond geometry    13 of 13 rest on the heavy-atom proxy (no hydrogens
                            on the donor)
  [warn] Ligand order       occupancy 1.00 · B-factor 44 Å² vs 20 Å² in the
                            pocket · less ordered than its own pocket
  [ ok ] Burial             98% of the ligand surface enclosed (282 of 287 Å²)
  [ ok ] Unsatisfied polar  every buried N/O has a polar partner
  [ ok ] Experimental data  x-ray diffraction at 2.40 Å

  → 1 check failed (clashes): check the pose against the density or rebuild it
    before reading anything into these contacts. This grades the evidence for
    the pose, not the potency of the compound.
```

**These checks grade the evidence for the pose, not the potency of the
compound.** Nothing here predicts activity or affinity, and no addition to
PandaMap will: a contact map carries almost none of what sets binding free
energy (desolvation, conformational entropy, ligand strain, protonation,
water displacement), and whether a compound is *active* depends further on
selectivity, exposure and permeability. Two complexes with near-identical
contact patterns routinely differ a thousandfold in affinity. What the
geometry can tell you is whether the pose is physically sound and whether the
atoms it rests on were actually resolved — which is what this section reports.

To go further towards activity, compare rather than score: run `--compare`
against a known active for the same target, or use occupancy over an MD
trajectory (`--traj`) to separate persistent contacts from transient ones.
Both say "this resembles things that work", which is a claim the data
supports.

### Graphical summary (`--plots`)

One figure that explains the binding site at a glance, built around the 2D
interaction map and laid out for publication (183 mm wide, 5–7 pt Arial,
one colour per interaction family in every panel).

![Graphical interaction report](https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/report_1m17.png)

| Panel | Shows |
|---|---|
| **a** Interaction map | Which residue touches which part of the ligand, and how |
| **b** Contacts by type | How many contacts of each kind |
| **c** Contact distances | Every contact against the typical distance for its kind |
| **d** Residue profile | Which residue makes which kinds of contact, and which are solvent exposed |
| **e** Interaction score | Contribution of each interaction type to the score; the hatched bar is a penalty |

The line above the panels states the key facts: number of contacts and
residues, the closest hydrogen bond, solvent exposure and the interaction score.
Give `--plots` a `.pdf` or `.svg` path for a vector figure with editable text:

```bash
pandamap example/1m17.pdb --ligand AQ4 --plots figure.pdf
```

### CSV (`--csv`) and JSON (`--json`)

CSV has one row per contact:

```csv
interaction_type,protein_residue,protein_resnum,protein_chain,protein_atom,ligand_atom,ligand_element,distance_A,solvent_accessible,halogen_element
alkyl_pi,ALA,719,A,CB,C19,C,3.31,False,
alkyl_pi,LEU,820,A,CD1,C6,C,3.52,False,
```

JSON holds the whole analysis: the ligand, a summary, every interaction and a
per-residue roll-up. With `--score` it also contains the interaction score
under `interaction_score`.

```json
{
  "pandamap_version": "4.5.0",
  "structure": "1m17.pdb",
  "ligand": {"name": "AQ4", "chain": "A", "number": 999, "n_heavy_atoms": 29},
  "summary": {
    "n_interactions": 19,
    "n_residues": 15,
    "by_type": {"alkyl_pi": 8, "hydrogen_bonds": 4, "water_bridges": 1, "...": "..."}
  },
  "interactions": [
    {
      "type": "alkyl_pi",
      "residue": {"name": "ALA", "number": 719, "chain": "A"},
      "protein_atom": "CB",
      "ligand_atom": "C19",
      "ligand_element": "C",
      "distance": 3.307,
      "solvent_accessible": false
    }
  ],
  "residues": [
    {
      "name": "MET", "number": 769, "chain": "A",
      "solvent_accessible": false,
      "n_contacts": 2,
      "closest_distance": 2.699,
      "types": ["alkyl_pi", "hydrogen_bonds"]
    }
  ]
}
```

### Interactive 3D viewer (`--3d`)

A single HTML file (3Dmol.js) that opens on the binding site. Contacting
residues are pale sticks, contacting atoms are solid labelled spheres (click
one for the residue, atom, interaction type and distance), and the legend lists
only the interaction types present.

By default the page loads 3Dmol.js from the internet when opened. Use
`--3d-offline` to embed the library in the file, so it works without a
connection; PandaMap downloads the library once and caches it.

![Interactive 3D viewer](https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/viewer_3d_1m17.png)

## Publication Plates, AF3/Boltz/Chai Confidence & Interactive Studio

> **Illustrated Manual & Interactive Notebook:** See [docs/manual.md](docs/manual.md) for the full visual gallery, or launch the upload-and-run [PandaMap Interactive Studio Notebook](notebooks/PandaMap_Interactive_Studio.ipynb) [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/pritampanda15/PandaMap/blob/main/notebooks/PandaMap_Interactive_Studio.ipynb).

- **Journal-ready Publication Plates (`--pub-figure`, `--journal nature|jmc|acs|science|cell`)**: Four-panel figure sized to exact journal double-column width with vector-editable SVG/PDF text, a smooth **binding-pocket pharmacophore contour** (`--pocket-contour`), a crisp residue × interaction-type distance matrix, contact-distance geometry validation, context-adaptive X-ray B-factor / AF3 pLDDT-PAE / Vina diagnostics, and an auto-generated manuscript caption (`*_caption.txt`).
- **AlphaFold 3 / Boltz / Chai-1 confidence overlays (`--plddt`, `--confidence PATH`)**: Reads pLDDT directly from structure B-factors (`--plddt`) or full pLDDT + interface PAE + ipTM/pTM from AF3 `full_data_*.json`, Boltz `.npz`/JSON directories, or Chai-1 `scores.*.npz` files.

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/pub_plate_1m17.png" alt="PandaMap Nature double-column Publication Plate for EGFR-erlotinib (1M17)" width="820">
</p>

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/af3_confidence_1m17.png" alt="AlphaFold 3 pLDDT and interface PAE overlay on 2D interaction diagram" width="640">
</p>

```bash
# X-ray / docked complex -> Nature double-column Publication Plate + caption
pandamap example/1m17.pdb --ligand AQ4 --pub-figure fig1_nature.svg --journal nature

# AlphaFold 3 / Boltz / Chai-1 pLDDT + interface PAE overlay
pandamap model_0.cif --plddt --diagrams modern
pandamap model_0.cif --confidence fold_full_data_0.json --pub-figure af3_plate.svg --json
```

## MD trajectory analysis (Rust engine: OpenMM, GROMACS & AMBER)

PandaMap includes a zero-dependency Rust spatial-hash + parallel trajectory engine (`rust/pandamap-engine`) with native pure-Rust decoders for **OpenMM / CHARMM / NAMD `.dcd`** (plus OpenMM 8.1+ `.xtc`, multi-MODEL `.pdb`, and optional `HDF5Reporter` `.h5`/`.hdf5`), **GROMACS `.xtc`**, and **AMBER NetCDF-3 (`.nc`/`.ncdf`/`.ncrst`), `.prmtop`/`.parm7`, `.mdcrd`/`.crd`, and `.rst7`/`.inpcrd`** (no OpenMM, GROMACS, AMBER, `libnetcdf`, C libraries, or MDAnalysis required). It fingerprints **every frame** across all CPU cores (10,000 frames of 1M17 in ~0.14 s; a 1.6 GB, 686k-atom explicit-solvent membrane trajectory in ~1.0 s) and automatically generates the Dynamic 2D Occupancy Map, optional animated `.gif`/`.mp4` movie, timeline, ML fingerprints, and interval snapshots (`--every 10ns`, `--every 1ns`, `--every 500ps`, or `--stride N`).

```bash
# OpenMM: native pure-Rust binary .dcd (CHARMM-24 / NAMD) or .h5/.xtc -> occupancy map, chord & movie
pandamap system.pdb --traj openmm_prod.dcd --every 1ns --movie --chord-movie --outdir openmm_out

# GROMACS: fingerprint every frame + occupancy map, animated chord HTML, movies & 10 ns snapshots
pandamap topol.gro --traj prod.xtc --every 10ns --movie --chord-movie --outdir md_out \
    --diagrams modern 3d --report --csv --json

# AMBER: coordinate-free .prmtop + NetCDF (.nc/.ncdf) with O(1) snapshot seek & chord movie
pandamap complex.prmtop --traj prod.nc --every 10ns --chord-movie --outdir amber_out

# AMBER legacy ASCII .mdcrd (with explicit timestep)
pandamap complex.prmtop --traj prod.mdcrd --dt-ps 10 --stride 50 --outdir amber_mdcrd

# High-resolution window: every 1 ns between 20 ns and 50 ns, dark theme + MP4 movie
pandamap topol.pdb -x prod.xtc --ligand LIG --every 1ns \
    --start 20ns --end 50ns --color-scheme dark --movie md_out/contacts.mp4 --outdir md_window

# Pure ML fingerprinting across 100k frames or docking ensembles (combined or separate files)
pandamap topol.pdb -x prod.xtc --ligand LIG --diagrams none --outdir md_fp
pandamap --protein receptor.pdb --ligand vina_poses.pdbqt --stride 1 --movie --outdir docking_ensemble
```

**Live OpenMM Simulation Integration (`PandaMapReporter` & `from_openmm`):** Attach `PandaMapReporter` directly to any OpenMM `Simulation` to stream frames to a compact binary `.dcd` in O(1) RAM (automatically enforcing periodic boxes and reading `fs`/`ps`/`ns` integrator timesteps) and run the full Rust interaction pipeline on `finalize()`:

```python
from pandamap import PandaMapReporter, from_openmm, analyze_openmm_trajectory

# 1) Stream frames live during an OpenMM simulation
pm = PandaMapReporter("openmm_out", report_interval=5000, ligand_resname="LIG",
                      every="1ns", movie=True)
simulation.reporters.append(pm)
simulation.step(500_000)
result = pm.finalize()

# 2) Analyze an existing OpenMM trajectory (.dcd, .xtc, .pdb, or .h5)
result = analyze_openmm_trajectory("system.pdb", "traj.dcd", every="1ns", movie=True)

# 3) Instant single-frame analysis directly from a live OpenMM Simulation or (Topology, positions)
mapper = from_openmm(simulation, ligand_resname="LIG")
mapper.run_analysis(output_file="openmm_frame.png")
```

Outputs written to `--outdir`:

| File / folder | Contents |
|---|---|
| `trajectory_occupancy_map.png` | **Dynamic 2D Interaction Occupancy Map** (open-source Maestro SID style): 2D ligand with persistence-scaled line thickness, occupancy pill badges (`π 80%`, `Aπ 88%`, `W 20%`), and highlighted persistent residues (≥70%) |
| `trajectory_chord.png` + `.html` | **Occupancy-Weighted & Animated MD Chord Diagram** (auto-generated; disable with `--no-chord`): static occupancy chord plus an offline interactive HTML player with Play/Pause, timeline sparkline scrubber, speed control, and instant `Animate MD` ↔ `Occupancy` switching |
| `trajectory_chord_movie.gif` / `.mp4` | **Animated MD Chord Movie** (`--chord-movie`): locked Circos occupancy scaffold with active ribbons, 2-frame smooth decay trails, and a live contact timeline sparkline |
| `trajectory_microstates.png` | **MD Binding-Mode Microstates & Cooperative Contact Network** (auto-generated for ≥6 frames; disable with `--no-microstates`): directed Markov microstate transition graph, dwell times `τ`, pairwise contact `φ`-correlation (cooperative vs. toggle), and time-resolved switching barcode |
| `trajectory_movie.gif` / `.mp4` | **Animated 2D Contact Movie** (`--movie`): fixed ligand & residue seats showing contacts forming/breaking live with a synced timeline cursor (`.gif` built-in, `.mp4` via `ffmpeg`) |
| `trajectory_timeline.png` | Three-panel summary: top residue occupancy (%), contacts vs time (ns) with snapshot markers, and interaction score vs time |
| `trajectory_summary.csv` | Every frame: `frame_idx`, `step`, `time_ps`, `time_ns`, `score`, total contacts, and per-type counts |
| `residue_occupancy.csv` | Ranked per-residue and per-interaction-type occupancy (%) across the entire trajectory |
| `contact_occupancy.csv` | Per-`(residue, interaction_type)` occupancy (%) with dominant `ligand_atom`, `protein_atom`, and mean distance (Å) |
| `trajectory_fingerprints.csv` | ML-ready binary `frame × (residue:interaction_type)` fingerprint matrix |
| `snapshots/t_00000ns/`, `t_00010ns/`, … | Extracted binding-site snapshot PDB + full PandaMap 2D/3D diagrams, reports, CSV, JSON, and optional `--3d` HTML |

Example run on a 67.4 ns, 686,591-atom CHARMM-GUI membrane MD trajectory (`step5_input.gro` + `step7_1.xtc`, 675 frames fingerprinted in 1.0 s with snapshots every `10ns`):

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/md_trajectory_occupancy_map.png" alt="PandaMap Dynamic 2D Interaction Occupancy Map summarizing 675 frames (67.4 ns) with persistence-scaled lines and occupancy pills" width="680">
</p>

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/md_trajectory_movie.gif" alt="PandaMap Animated 2D Contact Movie showing interactions forming and breaking over 67.4 ns with a live timeline playhead" width="640">
</p>

| Occupancy-weighted MD chord (`trajectory_chord.png`) | Animated MD chord movie (`--chord-movie`) |
|:---:|:---:|
| <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/md_trajectory_chord.png" width="420"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/md_trajectory_chord_movie.gif" width="420"> |
| Ribbon width & opacity scale with occupancy; companion `.html` animates all frames | Exportable `.gif`/`.mp4` with locked scaffold, smooth trails & live playhead |

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/md_trajectory_timeline.png" alt="PandaMap MD trajectory timeline showing residue occupancy, contact counts and score over 67.4 ns" width="860">
</p>

<p align="center">
  <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/md_microstates_67ns.png" alt="PandaMap MD Binding-Mode Microstates and Cooperative Contact Network over 67.4 ns" width="860">
</p>

| `t = 0 ns` (Modern 2D) | `t = 30 ns` (Modern 2D) | `t = 60 ns` (Modern 2D) | `t = 0 ns` (3D contacts) |
|:---:|:---:|:---:|:---:|
| <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/md_snapshot_0ns.png" width="210"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/md_snapshot_30ns.png" width="210"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/md_snapshot_60ns.png" width="210"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/md_snapshot_0ns_3d.png" width="210"> |

Prebuilt PyPI wheels (`pip install -U pandamap`) bundle the compiled `pandamap-engine` binary for **Linux (`x86_64`, `aarch64`), macOS (Apple Silicon & Intel), and Windows (`x86_64`)** — no Rust toolchain needed. From a source checkout, you can also compile it manually (or let PandaMap build it automatically on first `--traj` run):

```bash
cargo build --release --manifest-path rust/pandamap-engine/Cargo.toml
```

## Choosing the ligand & separate docking files

- **Automatic.** Without `--ligand`, PandaMap analyses the largest HETATM group
  that is not water, an ion or a common crystallisation additive, and prints
  what it chose and what else is in the file.
- **By name.** `--ligand AQ4` (case-insensitive).
- **Several copies.** If the ligand occurs more than once, the first copy is
  used. Pick another with `--chain B` and/or `--resnum 501`.
- **See the candidates.** `--list-ligands` prints them and exits:

```
Ligand  Chain  Residue  Atoms
HEM     A      301      43
1M2     A      302      11
```

### Separate protein and ligand files (docking campaigns)

For AutoDock Vina, Smina, GNINA, Glide, GOLD, or rDock campaigns where receptor and ligand live in separate files, pass the protein and ligand directly — PandaMap merges them cleanly on a collision-free chain while preserving receptor waters, metals, AutoDock4/Sybyl element types, and Vina/SDF docking scores (zero extra dependencies; supports **`.pdbqt`**, **`.sdf`/`.mol` V2000 & V3000**, **`.mol2`**, **`.pdb`/`.ent`** even with `ATOM` records, and **`.cif`/`.mmcif`**):

```bash
# Single pose (works with all 27 diagrams, --3d, --cinema, --strata-movie, --peel-movie, --xray-movie, --pub-figure, --validate, --export)
pandamap --protein receptor.pdb --ligand lig.pdbqt

# Multi-pose Three.js PBR Cinema Viewer (animates ranked poses converging into Mode #1 lock)
pandamap --protein receptor.pdb --ligand vina_out.pdbqt --cinema

# Select a pose from a multi-pose Vina PDBQT / SDF / MOL2, or list all poses + Vina scores
pandamap --protein receptor.pdb --ligand vina_out.pdbqt --pose 2
pandamap --protein receptor.pdb --ligand vina_out.pdbqt --list-ligands

# Screen every pose in a multi-pose file -> batch_summary.csv (with pose & docking_score columns)
pandamap --protein receptor.pdb --ligand vina_out.pdbqt --all-poses --outdir campaign_out

# Screen an entire folder of docked ligands (.pdbqt, .sdf, .mol2, .pdb) against one receptor
pandamap --protein receptor.pdb --ligand docked_poses/ --outdir campaign_out --diagrams none

# Rust multi-pose docking ensemble occupancy map & contact movie
pandamap --protein receptor.pdb --ligand vina_out.pdbqt --stride 1 --movie --outdir ensemble_out
```

## Command-line reference

```
pandamap [<structure_file> ...] [options]

Positional arguments:
  structure_file          PDB, mmCIF/CIF or PDBQT file. Several files, or a
                          folder, run in batch mode (optional when using --protein)

Receptor & ligand:
  -p, --protein FILE      Protein/receptor structure file (PDB, mmCIF/CIF, PDBQT)
                          when loading receptor and ligand from separate files
  -l, --ligand NAME|PATH  Ligand residue name (case-insensitive; default: auto-detect
                          largest non-solvent HETATM), OR path to a separate ligand
                          file/folder (.pdbqt, .sdf, .mol, .mol2, .pdb, .cif)
  --ligand-file FILE      Explicit separate ligand file or folder to merge with the
                          receptor (keeps --ligand free to override residue name)
  --pose N                1-based pose index for multi-pose separate ligand files
                          (.pdbqt, .sdf, .mol2, multi-MODEL .pdb; default: 1)
  --all-poses             Screen every pose in a multi-pose separate ligand file
                          in batch mode
  --chain ID              Chain of the ligand, when it occurs more than once
  --resnum N              Residue number of the ligand, when it occurs more than once
  --list-ligands          List candidate ligands (or docked poses + scores) and exit

Output location:
  -o, --output FILE       Main image path; the extension selects the format
                          (.png, .svg, .pdf)
  -O, --outdir DIR        Folder for all outputs (created if needed)
  -q, --quiet             Print only warnings and errors

Diagrams:
  -d, --diagrams STYLE [STYLE ...]
                          modern, classic, 3d, chord, hydration, contour,
                          pharmacophore, rdkit, matrix, sequence, flow,
                          geometry, section, atlas, mollweide, strata, peel,
                          xray, energy, lattice, spectrum, growth, strain,
                          selectivity, esp, tunnel, wiring, metallo, covalent,
                          ternary, confidence, origami, torque, desolv,
                          bioisostere, coop, all or none
                          (default: modern, classic and 3d for one structure,
                          modern in batch mode). The first is written to
                          --output; the others get a _<style> suffix
  --strata-movie [FILE]   Render a smooth looping animated GIF exploding and
                          closing the 3-Layer Pocket Stratigraphy
  --peel-movie [FILE]     Render a smooth looping animated GIF radially peeling
                          open and closing the Azimuthal Peel-Back Pocket Dome
  --xray-movie [FILE]     Render a smooth looping animated GIF sweeping a live
                          CT/MRI Z-plane from -4 Å through 0 Å to +4 Å
  --section-color MODE    Pocket-wall colouring for --diagrams section:
                          mineral_chemistry (default) or mineral
  --atlas-projection MODE Projection for --diagrams atlas: ortho (default) or
                          mollweide (360° equal-area spherical cavity map)
  --gist FILE             RustWater / GIST hydration-site thermodynamics file
                          (.json, .csv, .tsv, .pdb, or .dx) for hydration map
  --selectivity-data FILE Custom JSON of family conservation % and clinical
                          resistance mutations for --diagrams selectivity
  --uniprot ID            Optional UniProt accession for live resistance-variant
                          enrichment in --diagrams selectivity
  --no-pocket-hydrophobic Hide hydrophobic / alkyl-pi lines on section, atlas,
                          mollweide, strata, peel & xray
  --no-interactive        Skip companion interactive .html pages for chord,
                          section, atlas, strata, xray, energy, spectrum,
                          growth, strain, selectivity, and esp
  --smiles SMILES         Ligand SMILES template: transfers formal charges
                          (e.g. [NH2+], [O-]) across all diagrams when RDKit
                          is installed, and supplies bond orders for --diagrams rdkit
  --protonate             Perceive physiological pH protonation states on
                          heavy-atom-only ligands (e.g. basic aliphatic amines
                          -> NH2+, amidines/guanidines, carboxylates -> O-)
  --ph PH                 Target pH for ligand protonation perception (implies
                          --protonate; default: 7.4)
  --charge ATOM:CHG [...] Explicit formal charge override(s) for ligand atoms
                          (e.g. --charge N1:+1 O2:-1 or --charge N:+1; :0 forces
                          neutral)
  -e, --export FORMAT [...]
                          network (offline draggable HTML), cinema (Three.js
                          PBR Cinema Viewer HTML), tikz (LaTeX), chimerax
                          (.cxc), pymol (.pml), vega, plotly
  --compare FILE          Difference diagram against a second complex
  --diff-energy           Also draw Dual-Complex ΔΔE & Steric Volume-Delta
                          Autopsy plate when paired with --compare FILE
  --morph                 Draw Apo-to-Holo Induced-Fit Pocket Morph map when
                          paired with --compare APO_FILE (ligand-free apo ok)
  --merge                 Draw FBDD Fragment Merging & Linker-Vector Blueprint
                          when paired with --compare FRAG2_FILE
  --compare-ligand NAME   Optional ligand residue name inside --compare FILE
  --compare-ligands ENTRY [...]
                          Multi-ligand comparative occupancy profiler across 2+
                          complexes, docked ligand files (with --protein), live
                          MD topology:traj pairs, or trajectory output folders
                          (outputs heatmap .png/.html, wide/long .csv, .json, .txt)
  --labels NAME [...]     Custom display labels for each --compare-ligands entry
  --no-campaign-plot      Skip campaign_sar_landscape.png in batch / --all-poses
  --show-nearby           Also show binding-site residues that have no specific
                          interaction (modern diagram)
  --pocket-contour        Draw the smooth binding-pocket pharmacophore contour
                          envelope on the modern 2D diagram
  --plddt                 Overlay AlphaFold 3 / Boltz / Chai-1 pLDDT confidence
                          from structure B-factors onto the modern 2D diagram
  --confidence PATH       Overlay pLDDT, interface PAE, ipTM & pTM from an AF3
                          JSON, Boltz NPZ/JSON/dir, or Chai-1 scores NPZ
  -c, --color-scheme NAME Colours of the diagrams: default, colorblind,
                          monochrome, dark, publication, or a JSON file
  --no-3d-cues            Disable depth cues in the classic diagram
  --dpi DPI               Image resolution (default: 300)
  -t, --title TEXT        Custom diagram title

Reports and data:
  -r, --report            Plain-text interaction report
  --report-file FILE      Path for the text report
  --validate              Add the VALIDATION section to the text report
                          (implies --report; also lands in --json)
  --plots [FILE]          Five-panel summary figure built around the 2D map
                          (.png, .pdf or .svg)
  --pub-figure [FILE]     Journal-ready 4-panel Publication Plate + caption
  --journal PRESET        Column-width preset: nature, jmc, acs, science, cell
  --split-panels          Also save each sub-panel of --pub-figure, --plots, and
                          --traj timeline as standalone *_panel_a/b/c... images
  --csv [FILE]            Every interaction as a CSV row
  --json [FILE]           The whole analysis as JSON (adds the interaction
                          score when --score is given)
  --score                 Print the empirical interaction score and its
                          breakdown (--deltaG is the older name)

Interactive 3D viewers:
  --3d                    Write the interactive 3Dmol.js HTML viewer
  --3d-offline            The same, with 3Dmol.js embedded for offline use
  --3d-output FILE        Path for the 3Dmol.js HTML file
  --cinema                Write the standalone Three.js PBR Cinema Viewer HTML
                          (Floor/Roof split ribbons, live Roof Explode slider,
                          Retina residue labels, multi-pose animation)
  --cinema-output FILE    Path for the Cinema Viewer HTML file (implies --cinema)
  --width PX, --height PX Viewer size in pixels (default: 800 x 600)
  --no-surface            Hide the protein surface

Detection:
  --strict-halogens       Restrict halogen bonds to Cl/Br/I (see below)
  --strict-hbond-geometry Also apply the heavy-atom angular proxy to
                          structures without explicit hydrogens
  --water-distance-only   Accept water bridges on distances alone (no angle
                          test at the water)
  --sasa-method METHOD    Solvent-accessibility backend: auto (DSSP -> FreeSASA
                          -> built-in; default), dssp, freesasa, shrake-rupley,
                          or realistic

MD trajectory / docking ensemble (Rust engine):
  -x, --traj FILE         MD trajectory file (OpenMM/CHARMM/NAMD .dcd, OpenMM
                          .h5/.hdf5, GROMACS .xtc, AMBER NetCDF .nc/.ncdf/.ncrst,
                          AMBER .mdcrd/.rst7) analysed with PDB, GRO, AMBER
                          PRMTOP/PARM7, or PDBQT topology
  --every INTERVAL        Render snapshot maps at a simulation time interval
                          (e.g. 1ns, 10ns, 500ps)
  --stride N              Render snapshots every Nth frame/pose (also runs
                          Rust analysis on multi-MODEL PDB / multi-pose PDBQT)
  --start TIME            Start of time window (e.g. 10ns, 5000ps)
  --end TIME              End of time window (e.g. 100ns, 50000ps)
  --dt-ps PS              Frame timestep in ps for multi-MODEL PDB/PDBQT
  --threads N             Worker threads for the Rust engine (0 = auto)
  --no-fingerprints       Skip writing trajectory_fingerprints.csv
  --no-timeline           Skip drawing trajectory_timeline.png
  --min-occupancy PCT     Minimum contact occupancy (%) shown on
                          trajectory_occupancy_map.png & trajectory_chord.png
                          (default: 10.0)
  --no-occupancy-map      Skip drawing trajectory_occupancy_map.png
  --no-chord              Skip drawing trajectory_chord.png / animated .html
  --no-microstates        Skip drawing trajectory_microstates.png (Markov
                          binding-mode microstates & φ contact correlation)
  --movie [FILE]          Render an animated 2D contact movie (.gif or .mp4;
                          default: <outdir>/trajectory_movie.gif)
  --chord-movie [FILE]    Render an animated MD chord movie (.gif or .mp4;
                          default: <outdir>/trajectory_chord_movie.gif)
  --movie-fps FPS         Frames per second for --movie / --chord-movie (default: 8)
  --movie-frames N        Maximum frames sampled for --movie / --chord-movie (default: 80)

Other:
  --debug                 Print the full traceback when an error occurs
  -v, --version           Show version
  -h, --help              Show help
```

### Batch mode

Give several files or a folder and PandaMap analyses each one, then writes two
combined tables to the output folder (`pandamap_batch` unless `--outdir` is
given):

| File | Contents |
|---|---|
| `batch_summary.csv` | One row per structure: ligand, number of contacts and residues, interaction score, and the count of each interaction type |
| `batch_interactions.csv` | One row per contact, with a `structure` column |
| `campaign_sar_landscape.png` | Hierarchically clustered pose × pocket-residue glyph matrix, docking score vs. `AtomicDockExplain` ΔE, and consensus anchor conservation (disable with `--no-campaign-plot`) |

```bash
pandamap docking_poses/ --ligand LIG --outdir screen --diagrams none
```

`--diagrams none` skips the images, which is much faster for screening. Each
structure's own outputs (diagrams, `--report`, `--plots`, `--json`) go into a
sub-folder named after it. A structure that fails is recorded in the summary
with its error, and the run continues.

## Python API

```python
from pandamap import HybridProtLigMapper, list_ligands

print(list_ligands("complex.pdb"))          # what ligands are in the file?

mapper = HybridProtLigMapper("complex.pdb", ligand_resname="LIG")
# separate receptor + docked ligand (.pdbqt, .sdf, .mol2, .pdb, .cif):
# mapper = HybridProtLigMapper("receptor.pdb", ligand_file="vina_out.pdbqt", ligand_pose=2)
# one of several copies: HybridProtLigMapper(..., ligand_chain="B", ligand_resnum=501)

# Everything in one call: all three diagrams and the text report
mapper.run_analysis(output_file="site.png", generate_report=True,
                    report_file="site_report.txt")
print(mapper.diagram_files)   # {'modern': 'site.png', 'classic': 'site_classic.png', '3d': 'site_3d.png'}
```

Or step by step:

```python
mapper.detect_interactions()

# One diagram at a time; use a .svg or .pdf path for vector output
mapper.visualize("site.png")                              # modern (default)
mapper.visualize("site_classic.png", style="classic")
mapper.visualize("site_3d.png", style="3d")
mapper.visualize("site_pharm.svg", style="pharmacophore") # LigandScout-style pharmacophore
mapper.visualize("site_contour.png", style="contour")     # MOE-style pocket contour
mapper.visualize("site_chord.png", style="chord")         # Circos chord (+ site_chord.html)
mapper.visualize("site_water.png", style="hydration")     # hydration network map
mapper.visualize("site_rdkit.png", style="rdkit", smiles="Oc1ccccc1")
mapper.visualize("site_matrix.png", style="matrix")       # contact bubble matrix
mapper.visualize("site_seq.svg", style="sequence")        # collapsed sequence track
mapper.visualize("site_flow.png", style="flow")           # alluvial contact flow
mapper.visualize("site_qc.png", style="geometry")         # distance geometry check
mapper.visualize("site_section.png", style="section")     # tomographic 3D pocket cross-section (+ .html)
mapper.visualize("site_atlas.png", style="atlas")         # 3-view orthographic pocket atlas (+ .html)
mapper.visualize("site_strata.png", style="strata")       # 3-layer exploded pocket stratigraphy (+ Explode .html)
mapper.visualize("site_peel.png", style="peel")           # azimuthal peel-back pocket dome
mapper.visualize("site_xray.png", style="xray")           # translucent X-ray glass lid + 4 CT Z-slices (+ .html)
mapper.render_strata_movie("site_strata_explode.gif")     # looping animated 3-layer explode GIF
mapper.render_peel_movie("site_peel_movie.gif")           # looping animated azimuthal peel-back GIF
mapper.render_xray_movie("site_xray_scan.gif")            # looping animated live CT/MRI Z-scan GIF
mapper.generate_cinema_view("site_cinema.html")           # standalone Three.js PBR Cinema Viewer
mapper.visualize("site_energy.pdf", style="energy")       # Nature 183 mm atomic energy attribution (+ .html)
mapper.visualize("site_lattice.pdf", style="lattice")     # Nature 183 mm pocket-grid cavity lattice
mapper.visualize("site_spectrum.pdf", style="spectrum")   # Nature 183 mm SAR biophysical spectrum (+ .html)
mapper.visualize("site_growth.pdf", style="growth")       # 2D growth cones, solvent exits & steric bumpers (+ .html)
mapper.visualize("site_strain.pdf", style="strain")       # 2D CSD torsion strain gauges & MD -TdS (+ .html)
mapper.visualize("site_sel.pdf", style="selectivity")     # 2D family selectivity & clinical resistance (+ .html)
mapper.visualize("site_esp.pdf", style="esp")             # Electrostatic complementarity & E-field streamlines (+ .html)
mapper.visualize("site_tunnel.pdf", style="tunnel")       # 3D widest-path escape tunnel & Bottleneck River
mapper.visualize("site_wiring.pdf", style="wiring")       # Secondary-structure coupling & 2nd-shell relays
mapper.visualize("site_metallo.pdf", style="metallo")     # MetalloMap coordination wheel / CYP450 heme SoM (+ .html)
mapper.visualize("site_cov.pdf", style="covalent")        # Covalent warhead & Bürgi–Dunitz geometry audit (+ .html)
mapper.visualize("site_ternary.pdf", style="ternary")     # PROTAC / molecular glue ternary PPI cooperativity (+ .html)
mapper.visualize("site_conf.pdf", style="confidence")     # AF3 / Boltz-2 / Chai-1 confidence & PAE autopsy (+ .html)
mapper.visualize("site_origami.pdf", style="origami")     # Pocket Origami 360° unrolled cylinder blueprint (+ .html)
mapper.visualize("site_torque.pdf", style="torque")       # Mechanical Force-Clamp & Torque Seismograph (+ .html)
mapper.visualize("site_desolv.pdf", style="desolv")       # Desolvation 'Water-Tax' & Burial ROI Map (+ .html)
mapper.visualize("site_bio.pdf", style="bioisostere")     # MedChem Scaffold-Hop & Bioisostere Blueprint (+ .html)
mapper.visualize("site_coop.pdf", style="coop")           # Cooperative Anchor Clique & Coupling Network (+ .html)
mapper.visualize("site_moll.pdf", style="mollweide")      # 360° equal-area Mollweide cavity globe
mapper.visualize("site_gist.png", style="hydration", gist_data="rustwater_sites.json")

# Dual-complex ΔΔE autopsy, campaign SAR, MD microstates & v4.17.5 analyzers
from pandamap import (draw_diff_energy, draw_campaign_sar, draw_md_microstates,
                      compute_electrostatic_complementarity, analyze_escape_tunnels,
                      analyze_wiring, compute_diff_energy, analyze_md_microstates,
                      analyze_metal_coordination, draw_metallo_map,
                      analyze_covalent_warhead, draw_covalent_map,
                      analyze_ternary_interface, draw_ternary_map,
                      analyze_confidence_audit, draw_confidence_map,
                      analyze_pocket_morph, draw_pocket_morph,
                      analyze_fragment_merge, draw_fragment_merge,
                      analyze_pocket_origami, draw_pocket_origami,
                      analyze_force_clamp, draw_force_clamp,
                      analyze_desolvation_roi, draw_desolvation_map,
                      analyze_bioisostere_fragments, draw_bioisostere_map,
                      analyze_cooperativity, draw_coop_network)
draw_diff_energy(mapper_wt, mapper_mut, "wt_vs_mut_diff_energy.png")
draw_md_microstates("md_results/trajectory_fingerprints.csv", "md_microstates.png")

# Programmatic inference engines (AtomicDockExplain, growth vectors, CSD strain, selectivity)
from pandamap import (attribute_energies, analyze_growth_vectors,
                      compute_torsion_strain, analyze_selectivity)
attr = attribute_energies(mapper)
print(f"Total ΔE = {attr['totals']['total']:+.2f} kcal/mol")
print("Torsion strain:", compute_torsion_strain(mapper)["total_strain_kcal"], "kcal/mol")

# Exporters (network HTML, cinema HTML, LaTeX/TikZ, PyMOL, ChimeraX, Vega-Lite, Plotly)
from pandamap import (write_network_html, write_cinema_html, write_tikz,
                      write_pymol_script, write_chimerax_script,
                      write_vega_lite, write_plotly_html)
write_network_html(mapper, "site_network.html")
write_cinema_html(mapper, "site_cinema.html")
write_tikz(mapper, "site_map.tex")
write_chimerax_script(mapper, "site.cxc")
write_pymol_script(mapper, "site.pml")

# Data
mapper.export_interactions_csv("site.csv")
mapper.export_interactions_json("site.json")
data = mapper.interactions_as_dict()
print(data["summary"]["by_type"])

# Summary figure and interaction score
mapper.generate_interaction_plots("site_report.png", save_panels=True)
result = mapper.interaction_score()
print(f"score {result['score']:.2f}: {result['interpretation']}")

# Individual panels & Jupyter Notebook inline display
import pandamap as pm

# Render any of PandaMap's 36 diagram styles inline in one line (PNG or SVG)
pm.show_diagram("example/1m17.pdb", ligand="AQ4", style="pharmacophore")
pm.show_diagram("example/1m17.pdb", ligand="AQ4", style="origami", format="svg")

# Save Publication Plate panels individually (a/2d, b/matrix, c/distances, d/diagnostics)
pub = pm.draw_publication_plate(mapper, "plate.png", save_panels=True)
print(pub["panel_paths"])           # {'a': 'plate_panel_a.png', 'b': ..., 'c': ..., 'd': ...}
pm.show_publication_panel(mapper, panel="distances")        # inline in Jupyter
fig = pm.draw_publication_panel(mapper, panel="matrix")     # returns live Matplotlib Figure

# Save or display individual MD / AMBER Trajectory Timeline panels (a/occupancy, b/contacts, c/score)
pm.draw_trajectory_timeline("pandamap_traj/", output_file="timeline.png", save_panels=True)
pm.show_trajectory_panel("pandamap_traj/", panel="contacts")  # inline in Jupyter
fig_occ = pm.draw_trajectory_panel("pandamap_traj/", panel="occupancy")  # live Figure (or pass ax=)

# Raw contacts: BioPython atoms and residues
for itype, contacts in mapper.interactions.items():
    for c in contacts:
        print(itype, c["protein_residue"].resname, c["protein_atom"].get_name(),
              c["ligand_atom"].get_name(), round(c["distance"], 2))
```

Interactive 3D viewer:

```python
from pandamap.create_3d_view import create_pandamap_3d_viz

create_pandamap_3d_viz(mapper=mapper, output_file="site_3d.html",
                       width=1024, height=768, show_surface=True)
```

Multi-model files (NMR ensembles, MD frames saved as a multi-MODEL PDB):

```python
from pandamap import analyze_trajectory

summary = analyze_trajectory("frames.pdb", ligand_resname="LIG",
                             output_dir="trajectory_output", frame_step=1)

print(summary["n_frames_analysed"])
print(summary["mean_counts"])      # mean number of contacts per interaction type
print(summary["occupancy"])        # fraction of frames each residue is in contact
print(summary["summary_csv"])      # per-frame table
```

For OpenMM `.dcd`/`.h5`, GROMACS `.xtc`, AMBER `.nc`/`.mdcrd`, or multi-pose docking ensembles, use the Rust-accelerated trajectory APIs directly—no conversion to multi-MODEL PDB required:

```python
from pandamap import (analyze_md_trajectory, analyze_openmm_trajectory,
                      from_openmm, PandaMapReporter)

# OpenMM DCD (or GROMACS XTC / AMBER NetCDF)
result = analyze_openmm_trajectory(
    topology_file="system.pdb",    # path OR in-memory OpenMM Topology
    traj_file="openmm_prod.dcd",   # .dcd, .xtc, .pdb, or .h5
    every="1ns",                   # or "10ns", "500ps"
    output_dir="openmm_results",
    diagrams=("modern", "3d"),
    movie=True,
    report=True,
    json_export=True,
)
print(result["n_frames"], f"{result['frames_per_sec']:.0f} frames/s")
print(result["occupancy_csv"], result["fingerprints_csv"], result["timeline_png"])
```

Many structures at once (the Python form of [batch mode](#batch-mode)):

```python
from pandamap import analyze_batch

result = analyze_batch(["poses/"], output_dir="screen", ligand_resname="LIG",
                       diagrams=())           # no images: fastest
print(result["summary_csv"], result["interactions_csv"])
```

PandaMap prints nothing when used from Python. Its progress messages go to the
`pandamap` logger; to see them:

```python
import logging
logging.basicConfig(level=logging.INFO, format="%(message)s")
```

## How interactions are detected

PandaMap detects 15 interaction classes from distances and, where the
structure allows, angles:

| Interaction | Criterion | Reference |
|---|---|---|
| Hydrogen bond | 2.5–3.5 Å, D–H···A ≥ 100° | PLIP; Auffinger 2004 |
| Water bridge | ligand N/O ··· water ··· protein N/O, or through two waters (ligand ··· water ··· water ··· protein); every leg 2.5–3.5 Å, angle at each water 71–140° (`--water-distance-only` drops the angle test) | PLIP |
| π–π stacking | 5.5 Å (atom–atom) | McGaughey 1998 |
| Hydrophobic | 4.0 Å | Bissantz 2010 |
| Ionic / salt bridge | 5.5 Å | Kumar & Nussinov 1999 |
| Halogen bond | 2.5–3.5 Å | Auffinger 2004 |
| Metal coordination | 2.8 Å | CSD surveys |
| Covalent | 1.2–2.1 Å, non-metal ligand atom | — |
| Repulsion | 4.0 Å | — |

Also detected: cation–π, π–cation, carbon–π, donor–π, amide–π and alkyl–π
contacts.

**Which contacts are reported.**

- *Hydrogen bonds, halogen bonds, metal coordination and covalent bonds* are
  reported per atom pair, so a residue can make more than one: a bidentate
  arginine gives two hydrogen bonds. A pair is dropped only when both of its
  atoms already take part in a shorter contact of the same kind with that
  residue.
- *All other types* describe a group-level contact and are reported once per
  residue, at the closest atom pair.
- *No contact is listed twice.* A charge–charge contact is reported as ionic
  only (it used to appear again as "attractive charge"), and a carbon–carbon
  pair is reported under the most specific class that fits: π–π stacking, then
  alkyl–π, then carbon–π, then hydrophobic.

**Metal ions.** A metal counts as a ligand interaction only when it is within
3 Å of a ligand atom, that is, when it bridges ligand and protein. A
structural metal elsewhere in the protein is ignored.

**Solvent accessibility.** By default (`--sasa-method auto`), PandaMap tries
DSSP (`mkdssp`/`dssp`), then FreeSASA (`freesasa`) if installed, and otherwise
falls back to its built-in geometric estimator. You can also select a backend
explicitly (`dssp`, `freesasa`, `shrake-rupley` for pure-Python Shrake–Rupley
SASA with MaxASA `RSA > 0.25`, or `realistic`). The result is the same on
every run of the same file.

**Ligand formal charges & protonation states.** PandaMap preserves explicit
formal charges stored in PDB (columns 79–80), mmCIF (`pdbx_formal_charge`),
SDF/MOL (V2000 atom-block charges & `M  CHG`, V3000 `CHG=`), and MOL2 (Sybyl
`N.4` / `O.co2`), and automatically infers protonation from explicit hydrogens
(e.g. 4-coordinate `NH3+`, `NH2+`, `NH+` in PDB/mmCIF/PDBQT/SDF/MOL2) and
permanent quaternary ammonium (`N+`). For heavy-atom-only structures lacking
hydrogens or formal charges, pass `--protonate` (default pH 7.4, or `--ph PH`),
`--charge ATOM:+1` (e.g. `--charge N1:+1` or `--charge N:+1`), or `--smiles`
(e.g. protonated Maprotiline `C[NH2+]CCCC12c3ccccc3C(CC1)c1ccccc21`). Charged
groups render cleanly as `NH₂⁺`, `NH₃⁺`, `NH⁺`, `N⁺`, and `O⁻` across all 2D,
3D, pharmacophore, contour, RDKit, growth, and energy diagrams and feed directly
into ionic / salt-bridge and cation–π detection.

**Ligand drawing.** Structure files do not store bond orders, so double bonds
and aromatic rings in the diagrams are inferred from the 3D geometry (bond
lengths and ring planarity). The rules are conservative, but treat the drawing
as a readable depiction, not an authoritative assignment. With RDKit installed
the 2D layout comes from RDKit; without it, and for metal complexes such as
heme, the 3D pose is projected and tidied so atoms do not overlap.

### Hydrogen-bond geometry

The angular criterion is applied in two tiers:

- **Explicit hydrogens present** (neutron, ultrahigh-resolution, NMR, or
  protonated models) — the true D–H···A angle is measured in both donor
  directions and must exceed **100°**, matching PLIP's `HBOND_DON_ANGLE_MIN`.
- **No hydrogens** (most X-ray structures) — distance only, as before. A
  heavy-atom angular proxy is available via `--strict-hbond-geometry`, but it
  is opt-in because without explicit hydrogens it is only an approximation of
  the donor's H-direction.

Each detected bond records `angle` and `angle_source` (`explicit_H` or
`heavy_atom`) so you can tell which rule applied.

### Halogen bonds and fluorine

All four halogens — **F, Cl, Br and I** — are reported by default, matching
PLIP, which also lists C–F···O contacts.

Note for interpretation: organic fluorine has a negligible σ-hole and is not a
halogen-bond donor in the strict sense of Auffinger et al. (2004), which
defines the interaction for Cl, Br and I. Every halogen contact therefore
carries a `halogen_element` field so fluorine can be separated during
analysis, and `--strict-halogens` restricts detection to Cl/Br/I if you want
the conservative definition.

## Interaction score

`--score` (or `mapper.interaction_score()`) sums empirical per-interaction
weights, with one contribution per residue and type, a distance decay, and a
penalty for rotatable bonds:

```
--- Empirical interaction score ---
  Score: 0.29 (kcal/mol scale, not calibrated)
  Breakdown:
    hydrogen_bonds (n=4): -2.77
    alkyl_pi (n=8): -1.26
    ...
    rotatable_bond_penalty (n=6): +3.00
----------------------------------
```

> **This is not a predicted binding free energy.** The weights are literature
> values that have not been fitted to measured affinities, and the sum does
> not track them: the example above is erlotinib bound to EGFR, a nanomolar
> complex, and it scores about zero. Earlier versions called this number ΔG
> and attached Kd labels such as "very weak / no binding expected"; those
> labels are gone. Use the score to compare poses or close analogues of the
> same ligand, and FEP, MM-GBSA or experiment for affinities.

`--deltaG` and `mapper.estimate_binding_affinity()` still work and return the
same number (also under the old key `dG_estimated`).

## Troubleshooting

- **"Ligand 'XXX' not found"**: the message lists the ligands that are in the
  file; or run `--list-ligands`.
- **"No ligand (HETATM) found"**: the ligand must be stored as HETATM records.
  Peptide ligands stored as ATOM records are not supported.
- **Odd characters in a Windows console**: files are always correct UTF-8; the
  console may show `?` for `Å`, `π` or `Δ`. Setting `PYTHONUTF8=1` fixes the
  display.
- **Update notice**: at most once a day PandaMap asks PyPI whether a newer
  version exists and, if so, asks you to upgrade. Set
  `PANDAMAP_NO_UPDATE_CHECK=1` to turn this off.
- **Anything else**: run again with `--debug` for the full traceback and open
  an [issue](https://github.com/pritampanda15/PandaMap/issues).

## Citation

If you use PandaMap in your research, please cite:

```bibtex
@article{Panda2026PandaMap,
  author    = {Panda, Pritam Kumar},
  title     = {PandaMap: A Python Package for Comprehensive Visualization of
               Protein--Ligand Interaction Networks},
  journal   = {bioRxiv},
  year      = {2026},
  doi       = {10.64898/2026.08.06.743421},
  url       = {https://www.biorxiv.org/content/early/2026/08/09/2026.08.06.743421},
  publisher = {Cold Spring Harbor Laboratory}
}
```

## License

MIT. See [LICENSE](LICENSE).
