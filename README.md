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

PandaMap reads a protein–ligand complex (PDB, mmCIF or PDBQT), finds the
contacts between the ligand and the protein, and writes figures and tables you
can put straight into a paper or a pipeline. It needs only NumPy, Matplotlib,
BioPython and Requests, and runs from the command line or from Python.

```bash
pip install pandamap
pandamap complex.pdb
```

> **Already have PandaMap installed?** Upgrade with `pip install --upgrade pandamap`.
> Now featuring **14 diagram styles** — led by zero-dependency **Tomographic 3D Pocket Cross-Sections** (`--diagrams section`) and **3-View Orthographic Pocket Atlases** (`--diagrams atlas`), alongside LigandScout-style **Pharmacophore Feature Maps**, MOE-style **Pocket Contours**, **Circos Chord** diagrams, **Animated MD Chord** movies, **RDKit** depictions, **Contact Matrix / Sequence Track / Sankey Flow / Geometry Check**, **Hydration Networks**, and **Difference Maps** — plus **6 exporters** (draggable offline **Network HTML**, **LaTeX/TikZ**, **PyMOL**, **ChimeraX**, **Vega-Lite**, **Plotly**), **AMBER NetCDF/`prmtop`** + **GROMACS `.xtc`** Rust MD engine, **AlphaFold 3 / Boltz / Chai-1** confidence overlays, pose validation (`--validate`), and journal-ready **Publication Plates**.
> See [What's new](#whats-new).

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
- [MD trajectory analysis (Rust engine)](#md-trajectory-analysis-rust-engine)
- [Choosing the ligand](#choosing-the-ligand)
- [Command-line reference](#command-line-reference)
- [Python API](#python-api)
- [How interactions are detected](#how-interactions-are-detected)
- [Interaction score](#interaction-score)
- [What's new](#whats-new)
- [Troubleshooting](#troubleshooting)
- [Citation](#citation)

## Installation

```bash
pip install pandamap
```

Python 3.8 or newer. Two optional tools improve the output; PandaMap works
without either:

| Optional | What it adds | Install |
|---|---|---|
| RDKit | Chemically accurate 2D ligand layout (otherwise a projection of the 3D pose); needed for `--diagrams rdkit` | `conda install -c conda-forge rdkit` or `pip install rdkit` |
| DSSP | More accurate solvent accessibility (otherwise a built-in estimate) | `brew install dssp` (macOS), `sudo apt-get install dssp` (Linux) |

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

# Batch mode: a folder (or several files) in, two combined tables out
pandamap example/ --outdir screen --diagrams none

# MD trajectory mode (Rust spatial-hash + XTC engine): fingerprint all frames
# and render full PandaMap interaction maps every 10 ns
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
| `--score` | *(printed)* | Empirical interaction score and its breakdown |
| `--diagrams ... section` | `1m17_interactions_section.png` + `.html` | Tomographic 3D Connolly SES pocket cross-section, lifted front lid & 1:1 canyon depth profile (+ interactive HTML) |
| `--diagrams ... atlas` | `1m17_interactions_atlas.png` + `.html` | 3-view orthographic blueprint: bathymetric XY plan + 1:1 YZ & XZ elevations + 3D enclosure telemetry (+ crosshair HTML) |
| `--diagrams ... pharmacophore` | `1m17_interactions_pharmacophore.png` | LigandScout-style pharmacophore feature map |
| `--diagrams ... contour` | `1m17_interactions_contour.png` | MOE-style pocket contour & solvent exposure map |
| `--diagrams ... chord` | `1m17_interactions_chord.png` + `.html` | Circos chord diagram (static + offline interactive HTML) |
| `--diagrams ... hydration` | `1m17_interactions_hydration.png` | First- and second-shell water hydration network map |
| `--diagrams ... rdkit` | `1m17_interactions_rdkit.png` | RDKit 2D depiction with highlighted contacts (`--smiles` optional) |
| `--diagrams ... matrix` | `1m17_interactions_matrix.png` | Residue × ligand-atom distance bubble matrix with marginal counts |
| `--diagrams ... sequence` | `1m17_interactions_sequence.png` | Collapsed protein sequence track highlighting binding motifs |
| `--diagrams ... flow` | `1m17_interactions_flow.png` | Alluvial (Sankey) flow: ligand part → interaction type → residue |
| `--diagrams ... geometry` | `1m17_interactions_geometry.png` | Contact distances vs. typical ranges & detection cutoffs |
| `--compare other.pdb` | `1m17_vs_other_difference.png` | Complex-vs-complex interaction difference diagram |
| `--export network` | `1m17_interactions_network.html` | Offline interactive draggable 2D contact network |
| `--export tikz` | `1m17_interactions_tikz.tex` | Editable LaTeX/TikZ figure with named colours |
| `--export chimerax` / `pymol` | `_chimerax.cxc` / `_pymol.pml` | Ready-to-render 3D scene scripts for ChimeraX and PyMOL |
| `--export vega` / `plotly` | `_vega.vl.json` / `_plotly.json` + `.html` | Declarative Vega-Lite & Plotly specs for web/notebooks |

Use `-o` to name the main image; its extension sets the format (`.png`,
`.svg`, `.pdf`). Use `--diagrams` to pick any combination of the fourteen styles,
for example `--diagrams section atlas pharmacophore chord`. Passing `all` draws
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

## MD trajectory analysis (Rust engine: GROMACS & AMBER)

PandaMap includes a zero-dependency Rust spatial-hash + parallel trajectory engine (`rust/pandamap-engine`) with native pure-Rust decoders for **GROMACS `.xtc`** and **AMBER NetCDF-3 (`.nc`/`.ncdf`/`.ncrst`), `.prmtop`/`.parm7`, `.mdcrd`/`.crd`, and `.rst7`/`.inpcrd`** (no GROMACS, AMBER, `libnetcdf`, C libraries, or MDAnalysis required). It fingerprints **every frame** across all CPU cores (10,000 frames of 1M17 in ~0.14 s; a 1.6 GB, 686k-atom explicit-solvent membrane trajectory in ~1.0 s) and automatically generates the Dynamic 2D Occupancy Map, optional animated `.gif`/`.mp4` movie, timeline, ML fingerprints, and interval snapshots (`--every 10ns`, `--every 1ns`, `--every 500ps`, or `--stride N`).

```bash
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

# Pure ML fingerprinting across 100k frames or docking poses (no images)
pandamap topol.pdb -x prod.xtc --ligand LIG --diagrams none --outdir md_fp
pandamap docked_poses.pdbqt --stride 1 --diagrams none --outdir docking_fp
```

Outputs written to `--outdir`:

| File / folder | Contents |
|---|---|
| `trajectory_occupancy_map.png` | **Dynamic 2D Interaction Occupancy Map** (open-source Maestro SID style): 2D ligand with persistence-scaled line thickness, occupancy pill badges (`π 80%`, `Aπ 88%`, `W 20%`), and highlighted persistent residues (≥70%) |
| `trajectory_chord.png` + `.html` | **Occupancy-Weighted & Animated MD Chord Diagram** (auto-generated; disable with `--no-chord`): static occupancy chord plus an offline interactive HTML player with Play/Pause, timeline sparkline scrubber, speed control, and instant `Animate MD` ↔ `Occupancy` switching |
| `trajectory_chord_movie.gif` / `.mp4` | **Animated MD Chord Movie** (`--chord-movie`): locked Circos occupancy scaffold with active ribbons, 2-frame smooth decay trails, and a live contact timeline sparkline |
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

| `t = 0 ns` (Modern 2D) | `t = 30 ns` (Modern 2D) | `t = 60 ns` (Modern 2D) | `t = 0 ns` (3D contacts) |
|:---:|:---:|:---:|:---:|
| <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/md_snapshot_0ns.png" width="210"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/md_snapshot_30ns.png" width="210"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/md_snapshot_60ns.png" width="210"> | <img src="https://raw.githubusercontent.com/pritampanda15/PandaMap/main/docs/images/md_snapshot_0ns_3d.png" width="210"> |

Prebuilt PyPI wheels (`pip install -U pandamap`) bundle the compiled `pandamap-engine` binary for **Linux (`x86_64`, `aarch64`), macOS (Apple Silicon & Intel), and Windows (`x86_64`)** — no Rust toolchain needed. From a source checkout, you can also compile it manually (or let PandaMap build it automatically on first `--traj` run):

```bash
cargo build --release --manifest-path rust/pandamap-engine/Cargo.toml
```

## Choosing the ligand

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

## Command-line reference

```
pandamap <structure_file> [<structure_file> ...] [options]

Positional arguments:
  structure_file          PDB, mmCIF/CIF or PDBQT file. Several files, or a
                          folder, run in batch mode

Ligand:
  -l, --ligand NAME       Residue name of the ligand, case-insensitive (default:
                          auto-detect the largest HETATM group that is not
                          water, an ion or a crystallisation additive)
  --chain ID              Chain of the ligand, when it occurs more than once
  --resnum N              Residue number of the ligand, when it occurs more than once
  --list-ligands          List the candidate ligands in the file and exit

Output location:
  -o, --output FILE       Main image path; the extension selects the format
                          (.png, .svg, .pdf)
  -O, --outdir DIR        Folder for all outputs (created if needed)
  -q, --quiet             Print only warnings and errors

Diagrams:
  -d, --diagrams STYLE [STYLE ...]
                          modern, classic, 3d, chord, hydration, contour,
                          pharmacophore, rdkit, matrix, sequence, flow,
                          geometry, section, atlas, all or none (default:
                          modern, classic and 3d for one structure, modern in
                          batch mode). The first is written to --output; the
                          others get a _<style> suffix
  --section-color MODE    Pocket-wall colouring for --diagrams section:
                          mineral_chemistry (default) or mineral
  --no-pocket-hydrophobic Hide hydrophobic / alkyl-pi lines on section & atlas
  --no-interactive        Skip companion interactive .html pages for chord,
                          section, and atlas
  --smiles SMILES         Ligand SMILES bond-order template for --diagrams rdkit
  -e, --export FORMAT [...]
                          network (offline draggable HTML), tikz (LaTeX),
                          chimerax (.cxc), pymol (.pml), vega, plotly
  --compare FILE          Difference diagram against a second complex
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
  --csv [FILE]            Every interaction as a CSV row
  --json [FILE]           The whole analysis as JSON (adds the interaction
                          score when --score is given)
  --score                 Print the empirical interaction score and its
                          breakdown (--deltaG is the older name)

Interactive 3D viewer:
  --3d                    Write the interactive HTML viewer
  --3d-offline            The same, with 3Dmol.js embedded for offline use
  --3d-output FILE        Path for the HTML file
  --width PX, --height PX Viewer size in pixels (default: 800 x 600)
  --no-surface            Hide the protein surface

Detection:
  --strict-halogens       Restrict halogen bonds to Cl/Br/I (see below)
  --strict-hbond-geometry Also apply the heavy-atom angular proxy to
                          structures without explicit hydrogens
  --water-distance-only   Accept water bridges on distances alone (no angle
                          test at the water)

MD trajectory / docking ensemble (Rust engine):
  -x, --traj FILE         MD trajectory file (GROMACS .xtc, AMBER NetCDF
                          .nc/.ncdf/.ncrst, AMBER .mdcrd/.rst7) analysed with
                          PDB, GRO, AMBER PRMTOP/PARM7, or PDBQT topology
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

# Exporters (network HTML, LaTeX/TikZ, PyMOL, ChimeraX, Vega-Lite, Plotly)
from pandamap import (write_network_html, write_tikz, write_pymol_script,
                      write_chimerax_script, write_vega_lite, write_plotly_html)
write_network_html(mapper, "site_network.html")
write_tikz(mapper, "site_map.tex")
write_chimerax_script(mapper, "site.cxc")
write_pymol_script(mapper, "site.pml")

# Data
mapper.export_interactions_csv("site.csv")
mapper.export_interactions_json("site.json")
data = mapper.interactions_as_dict()
print(data["summary"]["by_type"])

# Summary figure and interaction score
mapper.generate_interaction_plots("site_report.png")
result = mapper.interaction_score()
print(f"score {result['score']:.2f}: {result['interpretation']}")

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

For GROMACS `.xtc` trajectories (or large multi-pose PDBQT / multi-MODEL PDB ensembles), use the Rust-accelerated trajectory API directly—no conversion to multi-MODEL PDB required:

```python
from pandamap import analyze_md_trajectory

result = analyze_md_trajectory(
    topology_file="topol.gro",
    traj_file="prod.xtc",
    every="10ns",                  # or "1ns", "500ps"
    output_dir="md_results",
    diagrams=("modern", "3d"),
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

**Solvent accessibility.** DSSP is used when installed; otherwise a built-in
geometric estimate. The result is the same on every run of the same file.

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
  is off by default: without hydrogens it cannot tell donor from acceptor and
  rejects many genuine bonds.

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

## What's new

### 4.9.0

- **Tomographic 3D Binding-Pocket Cross-Section (`--diagrams section`, `draw_pocket_section()`)**: Pure-NumPy Connolly Solvent-Excluded Surface (SES) slice along the ligand's principal plane (~1 s, zero PyMOL/Blender/SciPy dependencies) combining four pixel-aligned panels: full-protein side-view orientation, zoomed **lifted front lid** with ceiling contacts, architectural cross-section with multi-scale ambient occlusion / 2 Å topographic depth contours / mineral physicochemical wall tinting (`--section-color mineral_chemistry|mineral`) / collision-free H-bond pills & 3D water nodes, and a **1:1 Å-locked longitudinal canyon depth profile** (`x` vs. `z`) plus a self-contained offline interactive `.html` explorer.
- **3-View Orthographic Pocket Atlas (`--diagrams atlas`, `draw_pocket_atlas()`)**: Original CAD-style 2×2 orthographic engineering blueprint pairing a bathymetric **XY Plan View** (1.5 Å terraces on warm limestone / obsidian slate with charcoal CPK ligand sticks) with pixel-locked **YZ Transverse** and **XZ Longitudinal** elevations, a **Pocket Telemetry Card** (3D solid-angle enclosure %, back floor, roof arch, floor/roof balance, contact mix), and an offline interactive `.html` featuring live synchronized **3-axis crosshairs**.
- **New CLI options**: `--diagrams section`, `--diagrams atlas`, `--section-color {mineral_chemistry,mineral}`, `--no-pocket-hydrophobic`, `--no-interactive`, direct `-o *.html` output for interactive-only explorers, and companion `.html` summary paths in CLI output.

### 4.8.0

- **Pose & Contact Evidence Validation (`--validate`, `validate()`)**: Six structural-evidence checks (MolProbity steric clashes, explicit `D–H···A` vs. proxy H-bond geometry, ligand occupancy/B-factor order vs. pocket, Shrake–Rupley SASA ligand burial, unsatisfied buried polar atoms, and AF3/Boltz/Chai confidence or X-ray resolution) printed in the report and exported in `--json`.
- **Redesigned 80-Column Text Report (`--report`, `write_text_report()`)**: UTF-8 header card, plain-English Key Findings, eighth-block Interaction Profile bars, `bb`/`sc` + donor side + Jeffrey H-bond strength grades, Ligand N/O atom burial & polar partners table, ranked Residues, and exact Method cutoffs.
- **9 New Diagram Styles (`--diagrams`)**: LigandScout-style **Pharmacophore Feature Map** (`pharmacophore`), MOE-style **Pocket Contour Map** (`contour`), **Circos Chord Diagram** (`chord`, static + offline interactive HTML), **Hydration Network Map** (`hydration`), **Interaction Difference Diagram** (`--compare FILE`), **RDKit 2D Contact Depiction** (`rdkit`, optional `--smiles`), **Contact Bubble Matrix** (`matrix`), **Collapsed Protein Sequence Track** (`sequence`), **Alluvial Contact Flow** (`flow`), and **Contact Geometry Check** (`geometry`).
- **Animated MD Chord Diagrams (`trajectory_chord.html` + `--chord-movie`)**: Every MD run automatically writes an interactive animated Circos chord player (Play/Pause, sparkline scrubber, speed selector, `Animate MD` ↔ `Occupancy` toggle) alongside static `trajectory_chord.png`; `--chord-movie` / `create_chord_movie()` exports `.gif`/`.mp4` animations with smooth contact trails and a live timeline playhead.
- **6 New Exporters (`--export`)**: Offline draggable **Interactive Network** (`network`), editable **LaTeX/TikZ** (`tikz`), **ChimeraX** (`.cxc`) & **PyMOL** (`.pml`) ray-traced scene scripts, plus **Vega-Lite** (`vega`) and **Plotly** (`plotly`) specs.
- **Native AMBER MD support (pure Rust, zero external C libraries)**: Zero-dependency Rust decoders for **AMBER NetCDF-3 Classic & 64-bit Offset (`.nc`/`.ncdf`/`.ncrst`)** with O(1) random-access snapshot seeking, **AMBER `.prmtop`/`.parm7`** coordinate-free topologies, plus legacy **`.mdcrd`/`.crd`** and **`.rst7`/`.inpcrd`** files.
- **AlphaFold 3 / Boltz / Chai-1 confidence overlays (`--plddt`, `--confidence PATH`, `load_confidence_data()`)**: Maps per-atom ligand pLDDT halos, AlphaFold 4-band residue cards, symmetric interface PAE (Å) with PAE-weighted line opacity, and summary `ipTM`/`pTM` headers onto the modern 2D diagram and `--json` output.
- **Journal-Ready Publication Plates (`--pub-figure`, `--journal nature|jmc|acs|science|cell`, `--pocket-contour`, `draw_publication_plate()`)**: Four-panel figure sized to exact journal column widths with vector-editable SVG/PDF text, smooth binding-pocket pharmacophore contour, contact distance matrix, crystallographic validation, X-ray B-factor / AF3 pLDDT-PAE / Vina diagnostics, and auto-generated manuscript caption.
- **New Stacked Vector Brand Identity, Interactive Colab Studio & Illustrated Manual**: Updated pure-vector light/dark stacked logo (`logo/pandamap-logo*.svg`), upload-and-run [notebooks/PandaMap_Interactive_Studio.ipynb](notebooks/PandaMap_Interactive_Studio.ipynb), and visual manual [docs/manual.md](docs/manual.md).

### 4.7.1

- **Prebuilt cross-platform PyPI wheels with bundled Rust `pandamap-engine`**: `pip install -U pandamap` now ships the compiled zero-dependency Rust MD engine directly inside wheels for Linux (`x86_64`, `aarch64` static musl), macOS (`arm64`, `x86_64`), and Windows (`win_amd64`) — enabling instant `--traj`, Dynamic 2D Occupancy Maps, and `--movie` out of the box with no Rust compiler required.
- Added `pillow>=8.0.0` explicitly to core dependencies for `--movie` `.gif` output and hardened POSIX executable permissions when invoking the bundled engine binary.

### 4.7.0

- **Dynamic 2D Interaction Occupancy Map** (`trajectory_occupancy_map.png`, `draw_occupancy_map()`): open-source Maestro SID–style trajectory contact diagram showing the 2D skeletal ligand, radial two-line residue boxes with total occupancy (%), highlighted persistent residues (≥70%), persistence-scaled line thickness/opacity, and orientation-aware rounded pill badges (`π 80%`, `Aπ 88%`, `W 20%`). Supports all PandaMap colour schemes (`--color-scheme`) and vector `.svg`/`.pdf` output.
- **Animated 2D Contact Movie** (`--movie [FILE]`, `--movie-fps`, `--movie-frames`, `create_trajectory_movie()`): smooth `.gif` (zero external binaries) or `.mp4` (via `ffmpeg`) animation with locked ligand & residue positions so contacts visibly form and break over time beside a live timestamp, score, and synced timeline playhead.
- **Per-contact atom-anchored occupancy export**: Rust MD engine now exports `contact_occupancy.csv` (dominant `ligand_atom` / `protein_atom`, occupancy %, mean distance) and `ligand_reference.pdb` for PDB, GRO, and PDBQT topologies.
- **New CLI flags**: `--min-occupancy PCT` (default `10.0`, with adaptive fallback), `--no-occupancy-map`, `--movie`, `--movie-fps`, and `--movie-frames`.

### 4.6.0

- **Rust MD trajectory & docking engine (`rust/pandamap-engine`)**: zero-dependency 3D spatial-hash + multi-core frame engine with a native pure-Rust GROMACS `.xtc` decoder (plus `.gro`, multi-`MODEL` `.pdb`, and multi-pose `.pdbqt`). Fingerprints 10,000 frames in ~0.14 s and real 686k-atom explicit-solvent trajectories in ~1 s.
- **Interval snapshot rendering & ML outputs**: `--traj/-x`, `--every 1ns`/`10ns`/`500ps`, `--start`/`--end`, and `--stride` write `trajectory_summary.csv`, `residue_occupancy.csv`, ML-ready `trajectory_fingerprints.csv`, a 3-panel `trajectory_timeline.png`, and per-interval PandaMap snapshot directories (`snapshots/t_00000ns/`, …).
- **Core accuracy & rendering fixes**: chain-aware homodimer scoring/solvent accessibility/diagrams, water bridges in the classic diagram and 3D HTML viewer, planar aromaticity perception (excluding saturated sp³ rings), multi-pose PDBQT `MODEL`/`ENDMDL` + AutoDock4 element preservation, `NeighborSearch`-accelerated solvent accessibility/metal coordination, and FreeSASA RSA parsing.

### 4.5.0

- **Colour schemes** for the modern, classic and 3D diagrams (`--color-scheme`), merged in from
  PandaMap-Color: `default`, `colorblind`, `monochrome`, `dark`,
  `publication`, or your own JSON file (PandaMap-Color files are accepted).

### 4.4.1

- **Two-water bridges**: a ligand linked to a residue through two waters
  (ligand ··· water ··· water ··· protein) is now reported as a water bridge,
  with both waters named, for example `via HOH 6 + HOH 88`.
- **`--water-distance-only`** (`water_angle_check=False` in Python) accepts
  water bridges on hydrogen-bond distances alone, which suits placed or
  3D-RISM waters. The default keeps the PLIP angle test.
- New example: [`example/water_bridge`](example/water_bridge), a complex with
  3D-RISM waters, analysed with and without the angle test.

### 4.4

New:

- **Three diagrams from one run**: a new modern 2D layout, the classic
  diagram, and a new 3D contact view. Choose with `--diagrams`.
- **Summary figure** (`--plots`): five publication-style panels built around
  the 2D interaction map; `.pdf` and `.svg` output keeps the text editable.
- **Redesigned text report** that names the atoms in each contact and adds a
  per-residue table.
- **Water bridges** are detected and shown in every output.
- **Ligand drawing** shows double bonds and aromatic rings, and no longer
  overlaps atoms (heme is drawn as a porphyrin with the iron in the centre).
- **JSON export** (`--json`), **batch mode** (several files or a folder),
  `--outdir` and `--quiet`.
- **Interactive viewer** opens on the binding site, labels contacting atoms,
  lists only the interactions present, and can be made self-contained with
  `--3d-offline`.

Changed results (re-run rather than mixing versions):

- **No contact is counted twice.** "Attractive charge" duplicated every ionic
  contact, and many atom pairs were listed as both alkyl–π and hydrophobic.
  Contact counts drop accordingly (1M17: 24 → 19 including one new water
  bridge).
- **More than one hydrogen bond per residue** is reported when the atoms
  differ (1ELS: 10 → 13).
- **The ΔG estimate is now an "interaction score"** without Kd labels; see
  [Interaction score](#interaction-score).
- **Fixes**: solvent accessibility no longer changes between runs of the same
  file; a metal far from the ligand is no longer reported as a ligand
  interaction; residues with the same number in different chains are no longer
  merged.

Upgrading from 4.3:

- A plain run writes three images instead of one, and the image at the default
  path is the modern diagram. `--diagrams classic` gives the old single output.
- The text report format changed. Scripts that parsed lines such as
  `LEU694A -- 3.27Å -- AQ4` should read the CSV or JSON instead.
- From Python, PandaMap no longer prints progress messages; they go to the
  `pandamap` logger.
- The `attractive_charge` key still exists in `mapper.interactions` but is
  always empty.

### 4.3.1

- Windows: reports, CSV and the 3D page are written as UTF-8, and non-UTF-8
  consoles no longer crash the run.
- Without `--ligand`, one ligand is selected instead of merging every HETATM
  group, waters included.
- `--list-ligands`, `--chain`, `--resnum`, `--debug`; `pandamap --version`
  works on its own; clearer errors for unknown ligands and unreadable files.

<details>
<summary><b>4.3</b>: correctness release (changes detected interactions and ΔG)</summary>

| Change | Description |
|---|---|
| **Halogen bonds now detect Cl, Br and I** | The donor test was case-sensitive against BioPython's upper-cased element symbols (`'BR'`), so only fluorine was ever matched. Bromine, chlorine and iodine halogen bonds were undetectable |
| **No more ΔG double-counting** | Each ionic contact was scored as both `ionic` (−1.80) and `salt_bridge` (−1.50); `cation_pi` and `pi_cation` overlapped and scored one contact twice |
| **Carboxylate salt bridges detected** | Ligand anion perception excluded every carboxylate — the commonest anionic group in drug-like ligands |
| **D–H···A angular criterion** | With explicit hydrogens the true donor angle is measured and must exceed 100° (PLIP's threshold) |
| **Metal coordination no longer scored as covalent** | A Zn–His contact at 2.0 Å was being weighted −8.0 kcal/mol |
| **Readable ligand depiction** | Larger ligands collapsed into an unreadable blob; marker size now tracks bond length |
| **`--csv` and `--plots` outputs** | Machine-readable interaction table and a four-panel graphical report |
| **3D HTML no longer crashes** | `object of type 'Atom' has no len()` on some ligands |
| **Python API report fixed** | `generate_report()` rendered every residue as `UNK??` when passed `mapper.interactions` |
| **Regression test suite** | 18 tests, no external downloads |
| **`--dpi`, `--title`, `--no-3d-cues` now take effect** | All three were accepted by the CLI but never reached the renderer |

Upgrading from 4.2, numbers will change:

- **Ligands containing Cl, Br or I** gain halogen bonds that were previously
  undetectable. On PDB 1US0 this recovers the Br···O(Thr113) bond at 2.97 Å.
- **Ligands with carboxylate, phosphate or sulfonate groups** gain ionic
  contacts that ligand anion perception previously missed.
- **ΔG becomes less negative** for anything with charged groups, because
  ionic contacts are no longer counted twice (−1.80 *and* −1.50). Benchmark
  shifts: 1ELS −21.97 → −18.10, 1M17 −1.43 → −0.86, 1US0 −10.52 → −13.92
  (1US0 becomes *more* negative, since it gains the bromine bond and two
  carboxylate contacts).

If you have published numbers from 4.2, re-run rather than mixing versions.

</details>

<details>
<summary><b>4.2</b></summary>

| Feature | Description |
|---|---|
| **Scientifically validated cutoffs** | H-bond lower bound 2.5 Å, ionic/salt bridge 5.5 Å, halogen lower bound 2.5 Å — aligned with PLIP and crystallographic surveys |
| **RDKit 2D coordinates** | Chemically accurate 2D ligand layout when RDKit is available; PCA projection fallback requires no extra dependencies |
| **Topology-based ring detection** | Iterative leaf-node pruning on the bond graph — identifies rings of any size without SMILES |
| **Exact aromatic atom filtering** | Per-residue ring-atom name sets (PHE/TYR/TRP/HIS) eliminate false π-system contacts from β-carbons |
| **Improved ΔG estimation** | Per-residue deduplication + distance decay + rotatable bond entropy penalty; thermodynamically calibrated Kd labels at 298 K |
| **Trajectory analysis** | Multi-frame PDB/NMR ensemble analysis with per-interaction occupancy statistics and CSV export |
| **Arc stagger in 2D diagram** | Multiple interactions to the same residue fan out with alternating curvature — no marker overlap |
| **`--deltaG` CLI flag** | Estimate binding free energy directly from the command line |

</details>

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
