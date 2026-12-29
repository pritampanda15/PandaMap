#!/usr/bin/env python
"""
Command-line interface for PandaMap.
"""
import argparse
import logging
import os
import sys

from pandamap.core import (DIAGRAM_STYLES, EXTRA_STYLES, HybridProtLigMapper,
                           LIGAND_FILE_EXTENSIONS, is_ligand_file, list_ligands,
                           parse_ligand_poses)
from pandamap.create_3d_view import create_pandamap_3d_viz
from pandamap.batch import DOCKING_LIGAND_EXTENSIONS, analyze_batch, expand_structure_paths
from pandamap.colorschemes import load_color_scheme
from pandamap.comparative_occupancy import compare_ligands
from pandamap.diff_energy import draw_diff_energy
from pandamap.difference_diagram import draw_difference_diagram
from pandamap.fragment_merge import draw_fragment_merge
from pandamap.pocket_morph import draw_pocket_morph
from pandamap.trajectory import analyze_md_trajectory
from pandamap.interactive_network import write_network_html
from pandamap.cinema_view import write_cinema_html
from pandamap.pocket_strata import render_peel_movie, render_strata_movie, render_xray_movie
from pandamap.scene_scripts import write_chimerax_script, write_pymol_script
from pandamap.tikz_export import write_tikz
from pandamap.web_specs import write_plotly_html, write_vega_lite

# --export format -> (writer, file suffix after the output stem)
EXPORTS = {'network': (write_network_html, '_network.html'),
           'cinema': (write_cinema_html, '_cinema.html'),
           'vega': (write_vega_lite, '_vega.vl.json'),
           'plotly': (write_plotly_html, '_plotly.html'),
           'tikz': (write_tikz, '_tikz.tex'),
           'chimerax': (write_chimerax_script, '_chimerax.cxc'),
           'pymol': (write_pymol_script, '_pymol.pml')}


def _make_console_safe():
    """Never let a non-UTF-8 console (e.g. Windows cp1252, or redirected
    output) crash the run on characters such as the Greek letters in the
    interaction names: unencodable characters are replaced instead."""
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(errors='replace')
        except (AttributeError, ValueError):
            pass


def _configure_logging(quiet):
    """Send the library's progress messages to the terminal (or, with
    --quiet, only its warnings).  Used from Python, PandaMap stays silent
    unless the caller configures the 'pandamap' logger."""
    logger = logging.getLogger("pandamap")
    for handler in [h for h in logger.handlers if getattr(h, '_pandamap_cli', False)]:
        logger.removeHandler(handler)
    handler = logging.StreamHandler(sys.stdout)
    handler.setFormatter(logging.Formatter("%(message)s"))
    handler._pandamap_cli = True
    logger.addHandler(handler)
    logger.setLevel(logging.WARNING if quiet else logging.INFO)
    logger.propagate = False


def build_parser(version):
    parser = argparse.ArgumentParser(
        description='PandaMap: visualize protein-ligand interactions from structure files')
    parser.add_argument('structures', nargs='*', metavar='structure_file',
        help='Structure file (PDB, mmCIF/CIF or PDBQT). Give several files or a '
             'folder to analyse them all in batch mode, or use --protein FILE '
             '--ligand FILE to load receptor and ligand separately')
    parser.add_argument('--protein', '-p', metavar='FILE', default=None,
        help='Protein/receptor structure file (PDB, mmCIF/CIF or PDBQT) when '
             'loading receptor and ligand from separate files (e.g. '
             '--protein receptor.pdb --ligand docked.pdbqt)')
    parser.add_argument('--output', '-o',
        help='Output image file path; the extension selects the format '
             '(.png, .svg, .pdf)')
    parser.add_argument('--outdir', '-O', metavar='DIR',
        help='Folder for all output files (created if needed; default: the '
             'current folder, or pandamap_batch in batch mode)')
    parser.add_argument('--ligand', '-l',
        help='Ligand residue name to analyze (default: auto-detect the largest '
             'non-solvent HETATM group), OR path to a separate ligand file/folder '
             '(.pdbqt, .sdf, .mol, .mol2, .pdb, .cif) for docking campaigns')
    parser.add_argument('--ligand-file', metavar='FILE', default=None,
        help='Separate ligand file or folder of ligand files (.pdbqt, .sdf, '
             '.mol, .mol2, .pdb, .cif) to merge with the protein receptor')
    parser.add_argument('--pose', type=int, default=1, metavar='N',
        help='1-based pose index when loading a multi-pose separate ligand file '
             '(.pdbqt, .sdf, .mol2, or multi-MODEL .pdb; default: 1)')
    parser.add_argument('--all-poses', action='store_true',
        help='Analyze every pose in a multi-pose separate ligand file in batch mode')
    parser.add_argument('--chain', help='Chain ID of the ligand, when it occurs more than once')
    parser.add_argument('--resnum', type=int,
        help='Residue number of the ligand, when it occurs more than once')
    parser.add_argument('--list-ligands', action='store_true',
        help='List the candidate ligands in the structure file and exit')
    parser.add_argument('--quiet', '-q', action='store_true',
        help='Print only warnings and errors')
    parser.add_argument('--debug', action='store_true',
        help='Show the full Python traceback when an error occurs')
    parser.add_argument('--dpi', type=int, default=300, help='Image resolution (default: 300 dpi)')
    parser.add_argument('--title', '-t', help='Custom title for the visualization')
    parser.add_argument('--version', '-v', action='version',
        version=f'PandaMap version {version}', help='Show version information')
    parser.add_argument('--report', '-r', action='store_true',
        help='Generate text report')
    parser.add_argument('--report-file',
        help='Output file for the text report (default: based on structure filename)')
    parser.add_argument('--validate', action='store_true',
        help='Check that the contact pattern is trustworthy and add a VALIDATION section '
             'to the text report (implies --report): steric clashes, hydrogen-bond '
             'geometry, ligand occupancy and B-factors against the pocket, how much of '
             'the ligand the protein buries, buried polar atoms left without a partner, '
             'and model confidence. It grades the evidence for the pose, not the potency '
             'of the compound')

    # 3D visualization options
    parser.add_argument('--3d', dest='use_3d', action='store_true',
        help='Generate an interactive 3D visualization of protein-ligand interactions')
    parser.add_argument('--3d-output', dest='output_3d',
        help='Output file path for 3D visualization (default: based on input filename)')
    parser.add_argument('--3d-offline', dest='offline_3d', action='store_true',
        help='Embed the 3Dmol.js library in the 3D page so it works without an '
             'internet connection (implies --3d; the library is downloaded once '
             'and cached)')
    parser.add_argument('--cinema', action='store_true',
        help='Generate a standalone Three.js PBR Cinema Viewer HTML page with '
             'Floor/Roof split ribbons, live Pocket Roof Explode slider, '
             'pulsing contact trails, collision-free Retina residue labels, '
             'and automatic multi-pose docking animation')
    parser.add_argument('--cinema-output', dest='cinema_output', metavar='FILE',
        help='Output HTML path for --cinema (default: <name>_cinema.html; implies --cinema)')
    parser.add_argument('--strata-movie', dest='strata_movie', nargs='?',
        const=True, default=False, metavar='FILE',
        help='Render a smooth looping animated GIF exploding and closing the '
             '3-Layer Pocket Stratigraphy (default: <name>_strata_explode.gif)')
    parser.add_argument('--peel-movie', dest='peel_movie', nargs='?',
        const=True, default=False, metavar='FILE',
        help='Render a smooth looping animated GIF radially peeling open and '
             'closing the Azimuthal Peel-Back Pocket Dome (default: <name>_peel_movie.gif)')
    parser.add_argument('--xray-movie', dest='xray_movie', nargs='?',
        const=True, default=False, metavar='FILE',
        help='Render a smooth looping animated GIF sweeping a live CT/MRI Z-plane '
             'from the pocket floor through the ligand core to the X-ray ceiling '
             '(default: <name>_xray_scan.gif)')
    parser.add_argument('--no-surface', action='store_true',
        help='Do not show protein surface in 3D visualization')
    parser.add_argument('--width', type=int, default=800,
        help='Width of 3D visualization in pixels (default: 800)')
    parser.add_argument('--height', type=int, default=600,
        help='Height of 3D visualization in pixels (default: 600)')
    parser.add_argument('--no-3d-cues', action='store_true',
        help='Disable depth cues in the classic diagram')
    parser.add_argument('--diagrams', '-d', nargs='+', default=None,
        choices=list(DIAGRAM_STYLES + EXTRA_STYLES) + ['all', 'none'],
        metavar='STYLE',
        help="Which diagrams to draw: 'modern' (2D, residues placed next to the "
             "ligand atoms they contact), 'classic' (the original circular "
             "PandaMap diagram), '3d' (transparent residues around the ligand "
             "with each contacting atom highlighted), 'chord' (circos-style chord "
             "diagram of the contacts, with an interactive .html page), "
             "'hydration' (the water network around the ligand), 'contour' "
             "(MOE-style pocket contour map), 'pharmacophore' (LigandScout-style "
             "feature map), 'rdkit' (RDKit depiction with highlighted contacts; "
             "needs RDKit, see --smiles), 'matrix' (residue x ligand-atom bubble "
             "matrix), 'sequence' (binding residues along the sequence), 'flow' "
             "(alluvial ligand part -> type -> residue), 'geometry' (contact "
             "distances against typical ranges), 'section' (tomographic 3D "
             "Connolly SES pocket cross-section with lifted front lid, 1:1 canyon "
             "depth profile, and interactive .html explorer), 'atlas' (3-view "
             "orthographic blueprint: bathymetric XY plan + 1:1 YZ & XZ elevations "
             "+ 3D enclosure telemetry + synchronized crosshair .html; or 360° "
             "equal-area Mollweide globe via --atlas-projection mollweide), "
             "'mollweide' (360° equal-area Mollweide spherical cavity projection), "
             "'strata' (3-Layer Exploded Pocket Stratigraphy: isometric Roof Canopy, "
             "Suspended Ligand Core, and Extruded Floor Basin + Floor/Roof ΔE asymmetry "
             "+ interactive Explode Slider .html), 'peel' (Azimuthal Peel-Back Pocket "
             "Dome: inner floor basin + radially peeled concentric roof collar preserving "
             "exact compass bearing + Polar Enclosure Rose), 'xray' (Translucent X-Ray "
             "Glass Lid over solid mineral floor + Z-depth contact ladder + 4 serial CT "
             "Z-slices + interactive Z-Plane Scrubber .html), "
             "'energy' (Nature 183 mm AtomicDockExplain additive per-atom & "
             "per-residue force-field energy decomposition + .html table), "
             "'lattice' (Nature 183 mm flat-vector 3-zone pocket-grid LIGSITE "
             "cavity lattice & atomic energy overlay), 'spectrum' (Nature 183 mm "
             "5-track atom-resolved SAR biophysical spectrum + .html), 'growth' "
             "(Nature 183 mm 2D growth-vector & steric exclusion map with emerald "
             "subpocket cones, solvent/PROTAC exits & hatched steric bumpers + .html), "
             "'strain' (Nature 183 mm 2D empirical CSD torsion strain gauges & MD "
             "conformational rotor entropy -TdS + .html), 'selectivity' (Nature "
             "183 mm 2D family conservation & clinical resistance mutation map + .html), "
             "'esp' (Nature 183 mm Electrostatic Complementarity & Maxwell E-field "
             "streamline map + parity plot + .html), 'tunnel' (Nature 183 mm 3D "
             "widest-path escape tunnel & Bottleneck River channel profile + PROTAC "
             "linker clearance), 'wiring' (Nature 183 mm secondary-structure coupling "
             "rail, ligand domain clamp & auto-discovered 2nd-shell relays), "
             "'metallo' (Nature 183 mm MetalloMap 1st/2nd-shell coordination wheel "
             "with Bond Valence Sum, tau4/tau5 geometry validation & chelate bite "
             "angle — or automatic CYP450/heme cross-section & Site-of-Metabolism "
             "audit + .html), 'covalent' (Nature 183 mm covalent warhead & "
             "Bürgi–Dunitz attack geometry, oxyanion hole & scaffold ΔE audit + .html), "
             "'ternary' (Nature 183 mm PROTAC / molecular glue split-hemisphere "
             "interface & direct de novo PPI cooperativity map + .html), "
             "'confidence' (Nature 183 mm AlphaFold 3 / Boltz-2 / Chai-1 pLDDT & "
             "zoomed Pocket×Ligand PAE hallucination-risk autopsy + .html), "
             "'origami' (Nature 183 mm Pocket Origami 360° curvilinear unrolled "
             "cylinder wall clearance sheet aligned 1:1 with the ligand spine, "
             "radial pinch corridor & polar slot-vs-tube cross-sections + .html), "
             "'torque' (Nature 183 mm Mechanical Force-Clamp & Torque Seismograph: "
             "soft-core AMBER + H-bond 3D force clamping vectors, cantilever lever-arm "
             "restraint profile & 6-axis 3D cage radar + .html), "
             "'desolv' (Nature 183 mm Desolvation 'Water-Tax' & Burial ROI Map: "
             "92-point Shrake-Rupley atomic burial rings, per-atom tax-vs-payback "
             "waterfall & unpaid polar trap phase portrait + .html), "
             "'bioisostere' (Nature 183 mm MedChem Scaffold-Hop & Bioisostere "
             "Blueprint: pure-graph fragment decomposition fusing Group Efficiency GE, "
             "H-bond anchors, burial, strain & exits into Keep/Grow/Core-Hop/Replace "
             "edit prescriptions + .html), "
             "'coop' (Nature 183 mm Cooperative Anchor Clique & Coupling Network: "
             "clique-ordered upper-triangular residue cooperativity matrix via shared "
             "rings, atoms, waters & 2nd-shell packing, circular clique ring & ranked "
             "clique synergy bars + .html), "
             "'all' or 'none'. Default: modern, classic and 3d for one structure, "
             "modern in batch mode. Several can be given, e.g. --diagrams growth "
             "strain selectivity. The first is written to --output; the others get "
             "a _<style> suffix")
    parser.add_argument('--section-color', default='mineral_chemistry',
        choices=['mineral_chemistry', 'mineral'],
        help="Pocket-wall surface colouring for --diagrams section: "
             "'mineral_chemistry' (default; mineral-teal with subtle residue "
             "chemistry tints) or 'mineral' (monochrome mineral-teal)")
    parser.add_argument('--atlas-projection', default='ortho',
        choices=['ortho', 'mollweide'],
        help="Projection mode for --diagrams atlas: 'ortho' (default 3-view "
             "orthographic blueprint) or 'mollweide' (360° equal-area spherical cavity map)")
    parser.add_argument('--gist', metavar='FILE', default=None,
        help="RustWater / GIST hydration-site thermodynamics file (.json, .csv, "
             ".tsv, .pdb, or .dx) for --diagrams hydration: overlays dashed amber "
             "displaced apo-water ghosts underneath the ligand and colours retained "
             "waters by free energy ΔG (kcal/mol)")
    parser.add_argument('--selectivity-data', metavar='FILE', default=None,
        help="Custom JSON table of residue family conservation %% and clinical "
             "resistance mutations for --diagrams selectivity")
    parser.add_argument('--uniprot', metavar='ID', default=None,
        help="Optional UniProt accession (e.g. P00533) to enrich --diagrams "
             "selectivity with live resistance variant annotations via UniProt REST")
    parser.add_argument('--no-pocket-hydrophobic', action='store_true',
        help="Hide hydrophobic / alkyl-pi contact lines on --diagrams section, "
             "atlas, mollweide, strata, peel, and xray to highlight polar, water, "
             "ionic, and pi anchors")
    parser.add_argument('--no-interactive', action='store_true',
        help="Skip writing companion interactive .html pages for 'chord', "
             "'section', 'atlas', 'strata', 'xray', 'energy', 'spectrum', "
             "'growth', 'strain', 'selectivity', 'esp', 'metallo', 'covalent', "
             "'ternary', 'confidence', 'origami', 'torque', 'desolv', 'bioisostere', "
             "'coop', '--morph', and '--merge' diagrams")
    parser.add_argument('--smiles', metavar='SMILES',
        help="SMILES of the ligand: transfers formal charges (e.g. [NH2+], [O-]) "
             "across all diagrams when RDKit is installed, and provides exact bond "
             "orders for the 'rdkit' diagram")
    parser.add_argument('--protonate', action='store_true',
        help="Perceive physiological pH protonation states on heavy-atom-only "
             "ligands lacking explicit hydrogens or formal charges (e.g. basic "
             "aliphatic amines such as Maprotiline -> NH2+, amidines/guanidines, "
             "carboxylates -> O-)")
    parser.add_argument('--ph', type=float, default=None, metavar='PH',
        help="Target pH for ligand protonation perception (implies --protonate; "
             "default when --protonate is used: 7.4)")
    parser.add_argument('--charge', nargs='+', default=None, metavar='ATOM:CHG',
        help="Explicit formal charge override(s) for ligand atoms, e.g. "
             "--charge N1:+1 O2:-1 or --charge N:+1 (use :0 to force neutral)")
    parser.add_argument('--export', '-e', nargs='+', choices=list(EXPORTS), metavar='FORMAT',
        help="Also write the contacts in other formats: 'network' (interactive network "
             "page, offline HTML: drag residues, hover, filter, download SVG/PNG), "
             "'cinema' (Three.js PBR Cinema Viewer with live Pocket Roof Explode slider, "
             "Retina residue labels, and multi-pose animation), 'vega' "
             "(Vega-Lite spec .vl.json + page), 'plotly' (Plotly figure .json + page), "
             "'tikz' (editable TikZ picture for LaTeX), 'chimerax' (.cxc scene script) "
             "and 'pymol' (.pml scene script); the scripts save a ray-traced PNG when "
             "run. Files are named <output>_<format>.<ext>")
    parser.add_argument('--color-scheme', '-c', default=None, metavar='SCHEME',
        help="Colours of the diagrams: default, colorblind, monochrome, "
             "dark, publication, or a JSON file of colours")
    parser.add_argument('--compare', metavar='FILE',
        help='Also draw a difference diagram against a second complex in the same '
             'frame (mutant, other pose, MD frame): contacts in both, only in this '
             'structure, only in FILE. Written to <name>_vs_<other>_difference.<ext>')
    parser.add_argument('--diff-energy', action='store_true',
        help='When used with --compare FILE, also draw the Dual-Complex ΔΔE & '
             'Steric Volume-Delta Autopsy plate (<name>_vs_<other>_diff_energy.<ext>)')
    parser.add_argument('--morph', action='store_true',
        help='When used with --compare APO_FILE, draw the Apo-to-Holo Induced-Fit '
             'Pocket Morph map (Kabsch Cα alignment, side-chain tip shifts & χ1 '
             'rotamer flips; accepts ligand-free apo PDB/mmCIF files)')
    parser.add_argument('--merge', action='store_true',
        help='When used with --compare FRAG2_FILE, draw the FBDD Fragment Merging & '
             'Linker-Vector Blueprint (3D-aligned overlay, merge junctions, steric-'
             'clear synthetic bridges & merged Ligand Efficiency)')
    parser.add_argument('--compare-ligand', metavar='NAME', default=None,
        help='Optional 3-letter ligand residue name inside --compare FILE '
             '(useful with --merge when two fragments have different residue names)')
    parser.add_argument('--compare-ligands', nargs='+', default=None, metavar='ENTRY',
        help='Multi-ligand comparative interaction & occupancy profiler across 2+ '
             'ligands bound to the same protein: accepts complex files (.pdb/.cif/'
             '.pdbqt), docked ligand files (with --protein), live MD topology:traj '
             'pairs (e.g. a.pdb:a.xtc b.pdb:b.dcd), completed PandaMap trajectory '
             'output folders, or a mix. Generates comparative_occupancy_heatmap.png/'
             '.html, comparative_occupancy_table.csv, comparative_contact_types.csv, '
             '.json, and a summary report')
    parser.add_argument('--labels', nargs='+', default=None, metavar='NAME',
        help='Custom display labels (in order) for each entry passed to '
             '--compare-ligands')
    parser.add_argument('--no-campaign-plot', action='store_true',
        help='Skip drawing campaign_sar_landscape.png in batch / --all-poses mode')
    parser.add_argument('--show-nearby', action='store_true',
        help='Also show binding-site residues without a specific interaction '
             '(modern diagram)')
    parser.add_argument('--plddt', action='store_true',
        help='Overlay AlphaFold 3 / Boltz / Chai-1 pLDDT confidence (from '
             'structure B-factors) onto the modern 2D diagram and JSON export')
    parser.add_argument('--confidence', metavar='PATH', default=None,
        help='Overlay pLDDT, interface PAE, ipTM & pTM from an AlphaFold 3 '
             'full_data_*.json, Boltz .npz/JSON/directory, Chai-1 scores .npz, '
             'or generic PAE JSON/NPZ onto the modern 2D diagram and JSON export')
    parser.add_argument('--score', '--deltaG', dest='deltaG', action='store_true',
        help='Print the empirical interaction score and its breakdown. It is on a '
             'kcal/mol scale but is not calibrated against measured affinities '
             '(--deltaG is the older name for this option)')
    parser.add_argument('--csv', nargs='?', const=True, default=False,
        metavar='FILE',
        help='Export all detected interactions as a machine-readable CSV')
    parser.add_argument('--json', nargs='?', const=True, default=False,
        metavar='FILE',
        help='Export the analysis as JSON: ligand, summary, every interaction '
             'with its atoms and distance, and a per-residue roll-up '
             '(includes the interaction score when --score is given)')
    parser.add_argument('--plots', nargs='?', const=True, default=False,
        metavar='FILE',
        help='Draw the five-panel summary figure, built around the 2D interaction '
             'map (.png, .pdf or .svg)')
    parser.add_argument('--pub-figure', nargs='?', const=True, default=False,
        metavar='FILE',
        help='Draw a journal-ready 4-panel PandaMap Publication Plate (2D map '
             'with pocket contour, 3D contacts, distance validation, and '
             'B-factor/pLDDT/Vina diagnostics) plus a manuscript caption')
    parser.add_argument('--journal', default='nature',
        choices=['nature', 'jmc', 'acs', 'science', 'cell'],
        help='Journal column-width preset for --pub-figure (default: nature)')
    parser.add_argument('--split-panels', action='store_true',
        help='Also save each sub-panel of multi-panel figures (--pub-figure, '
             '--plots, and --traj timeline) as its own standalone image '
             '(*_panel_a.png, *_panel_b.png, ...)')
    parser.add_argument('--pocket-contour', action='store_true',
        help='Draw the smooth binding-pocket pharmacophore contour envelope on '
             'the modern 2D diagram')
    parser.add_argument('--strict-hbond-geometry', action='store_true',
        dest='strict_hbond_geometry',
        help='Also apply the heavy-atom angular proxy when the structure has '
             'no explicit hydrogens (the exact D-H...A test always applies '
             'when hydrogens are present)')
    parser.add_argument('--sasa-method', default='auto',
        choices=['auto', 'dssp', 'freesasa', 'shrake-rupley', 'realistic'],
        help="Solvent-accessibility backend: 'auto' tries DSSP (mkdssp/dssp), "
             "then FreeSASA (freesasa), then the built-in geometric estimator "
             "(default: auto); 'shrake-rupley' uses PandaMap's pure-Python "
             "Shrake-Rupley SASA with MaxASA RSA > 0.25")
    parser.add_argument('--strict-halogens', action='store_true',
        dest='strict_halogens',
        help='Restrict halogen bonds to Cl/Br/I (Auffinger 2004); '
             'by default C-F...O contacts are also reported, as in PLIP')
    parser.add_argument('--water-distance-only', action='store_false',
        dest='water_angle_check',
        help='Accept water bridges on hydrogen-bond distances alone (2.5-3.5 A '
             'per leg), without the 71-140 degree angle test at each water')

    # MD trajectory / docking ensemble options (Rust engine)
    parser.add_argument('--traj', '-x', metavar='FILE',
        help='MD trajectory file (OpenMM/CHARMM/NAMD .dcd, OpenMM .h5/.hdf5, '
             'GROMACS .xtc, AMBER NetCDF .nc/.ncdf/.ncrst, or AMBER .mdcrd/.rst7) '
             'analysed with the input topology (PDB, GRO, AMBER PRMTOP/PARM7, or '
             'PDBQT) via PandaMap\'s parallel Rust engine')
    parser.add_argument('--every', metavar='INTERVAL',
        help='Generate full PandaMap interaction maps at this simulation time '
             'interval, e.g. 1ns, 10ns, 500ps (requires --traj or --dt-ps)')
    parser.add_argument('--stride', type=int, default=None, metavar='N',
        help='Generate snapshot maps every Nth frame/pose (also activates '
             'Rust multi-model analysis on multi-MODEL PDB or multi-pose PDBQT)')
    parser.add_argument('--start', metavar='TIME',
        help='Start of trajectory time window (e.g. 10ns, 5000ps)')
    parser.add_argument('--end', metavar='TIME',
        help='End of trajectory time window (e.g. 100ns, 50000ps)')
    parser.add_argument('--dt-ps', type=float, default=0.0, metavar='PS',
        help='Frame timestep in ps for multi-MODEL PDB/PDBQT without timestamps')
    parser.add_argument('--threads', type=int, default=0, metavar='N',
        help='Worker threads for the Rust trajectory engine (default: 0 = auto)')
    parser.add_argument('--no-fingerprints', action='store_true',
        help='Skip writing trajectory_fingerprints.csv in trajectory mode')
    parser.add_argument('--no-timeline', action='store_true',
        help='Skip drawing trajectory_timeline.png in trajectory mode')
    parser.add_argument('--min-occupancy', type=float, default=10.0, metavar='PCT',
        help='Minimum contact occupancy (%%) shown on trajectory_occupancy_map.png '
             'and trajectory_chord.png (default: 10.0)')
    parser.add_argument('--no-occupancy-map', action='store_true',
        help='Skip drawing the 2D trajectory_occupancy_map.png summary diagram')
    parser.add_argument('--no-chord', action='store_true',
        help='Skip drawing trajectory_chord.png/.html (animated occupancy chord diagram)')
    parser.add_argument('--no-microstates', action='store_true',
        help='Skip drawing trajectory_microstates.png (MD binding-mode microstates & '
             'cooperative contact correlation network)')
    parser.add_argument('--movie', nargs='?', const=True, default=False, metavar='FILE',
        help='Render an animated 2D contact movie (.gif or .mp4; default: '
             '<outdir>/trajectory_movie.gif)')
    parser.add_argument('--chord-movie', nargs='?', const=True, default=False, metavar='FILE',
        help='Render an animated MD chord movie (.gif or .mp4; default: '
             '<outdir>/trajectory_chord_movie.gif)')
    parser.add_argument('--movie-fps', type=int, default=8, metavar='FPS',
        help='Frames per second for --movie and --chord-movie (default: 8)')
    parser.add_argument('--movie-frames', type=int, default=80, metavar='N',
        help='Maximum frames sampled across the trajectory for --movie and '
             '--chord-movie (default: 80)')
    return parser


def _selected_diagrams(choice, default):
    if choice is None:
        return list(default)
    if 'none' in choice:
        return []
    if 'all' in choice:
        import importlib.util
        has_rdkit = importlib.util.find_spec('rdkit') is not None
        return [s for s in DIAGRAM_STYLES + EXTRA_STYLES if s != 'rdkit' or has_rdkit]
    return list(dict.fromkeys(choice))


def _run_trajectory(args, topology_file, say, ligand_file=None, ligand_resname=None):
    if args.traj and not os.path.exists(args.traj):
        print(f"Error: Trajectory file not found: {args.traj}")
        return 1
    outdir = args.outdir or 'pandamap_traj'
    diagrams = _selected_diagrams(args.diagrams, ['modern'])
    result = analyze_md_trajectory(
        topology_file=topology_file,
        traj_file=args.traj,
        output_dir=outdir,
        ligand_resname=ligand_resname,
        ligand_chain=args.chain,
        ligand_resnum=args.resnum,
        ligand_file=ligand_file,
        every=args.every,
        stride=args.stride,
        start=args.start,
        end=args.end,
        dt_ps=args.dt_ps,
        diagrams=diagrams,
        report=args.report,
        plots=bool(args.plots),
        csv_export=bool(args.csv),
        json_export=bool(args.json),
        use_3d=args.use_3d,
        offline_3d=args.offline_3d,
        dpi=args.dpi,
        color_scheme=args.color_scheme,
        show_nearby=args.show_nearby,
        show_3d_cues=not args.no_3d_cues,
        strict_halogens=args.strict_halogens,
        strict_hbond_geometry=args.strict_hbond_geometry,
        water_angle_check=args.water_angle_check,
        write_fingerprints=not args.no_fingerprints,
        write_timeline=not args.no_timeline,
        write_occupancy_map=not args.no_occupancy_map,
        write_chord=not args.no_chord,
        write_microstates=not args.no_microstates,
        min_occupancy=args.min_occupancy,
        movie=args.movie,
        chord_movie=args.chord_movie,
        movie_fps=args.movie_fps,
        movie_frames=args.movie_frames,
        threads=args.threads,
        save_panels=args.split_panels,
    )
    say(f"Trajectory analysis complete: {result['n_frames']} frames in "
        f"{result['elapsed_sec']:.3f}s ({result['frames_per_sec']:.0f} frames/s)")
    say(f"  Summary CSV:      {result['summary_csv']}")
    say(f"  Occupancy CSV:    {result['occupancy_csv']}")
    if result.get('contact_occupancy_csv'):
        say(f"  Contacts CSV:     {result['contact_occupancy_csv']}")
    if result['fingerprints_csv']:
        say(f"  Fingerprints CSV: {result['fingerprints_csv']}")
    if result['timeline_png']:
        say(f"  Timeline figure:  {result['timeline_png']}")
    if result.get('timeline_panels'):
        for pkey, ppath in sorted(result['timeline_panels'].items()):
            say(f"  Timeline panel {pkey}: {ppath}")
    if result.get('occupancy_map_png'):
        say(f"  Occupancy map:    {result['occupancy_map_png']}")
    if result.get('chord_png'):
        say(f"  Chord diagram:    {result['chord_png']}")
    if result.get('chord_html'):
        say(f"  Animated chord:   {result['chord_html']}")
    if result.get('microstates_png'):
        say(f"  MD microstates:   {result['microstates_png']}")
    if result.get('movie_file'):
        say(f"  Contact movie:    {result['movie_file']}")
    if result.get('chord_movie_file'):
        say(f"  Chord movie:      {result['chord_movie_file']}")
    if result['snapshots']:
        ok = sum(1 for s in result['snapshots'] if s.get('status') == 'ok')
        say(f"  Snapshots:        {ok}/{len(result['snapshots'])} rendered under "
            f"{os.path.join(outdir, 'snapshots')}")
    return 0


def _run_batch(args, files, say, protein_file=None, ligand_resname=None):
    outdir = args.outdir or 'pandamap_batch'
    confidence = args.confidence if args.confidence else (True if args.plddt else None)
    result = analyze_batch(
        files, output_dir=outdir, ligand_resname=ligand_resname,
        ligand_chain=args.chain, ligand_resnum=args.resnum,
        diagrams=_selected_diagrams(args.diagrams, ['modern']),
        report=args.report, plots=bool(args.plots), json_export=bool(args.json),
        dpi=args.dpi, color_scheme=args.color_scheme, confidence=confidence,
        protein_file=protein_file, all_poses=args.all_poses,
        ligand_pose=args.pose,
        campaign_plot=not args.no_campaign_plot,
        strict_halogens=args.strict_halogens,
        strict_hbond_geometry=args.strict_hbond_geometry,
        water_angle_check=args.water_angle_check,
        protonate=bool(args.protonate or args.ph is not None),
        ph=7.4 if args.ph is None else args.ph,
        charge_overrides=args.charge,
        smiles=args.smiles)
    failed = [r for r in result['results'] if r['status'] != 'ok']
    say(f"Batch summary saved to: {result['summary_csv']}")
    say(f"All contacts saved to: {result['interactions_csv']}")
    if result.get('campaign_sar_png'):
        say(f"Campaign SAR landscape saved to: {result['campaign_sar_png']}")
    for row in failed:
        print(f"Failed: {row['file']}: {row['error']}")
    return 1 if len(failed) == len(result['results']) else 0


def _run_single(args, structure_file, say, ligand_file=None, ligand_resname=None):
    stem = os.path.splitext(os.path.basename(structure_file))[0]
    if ligand_file is not None:
        lig_stem = os.path.splitext(os.path.basename(ligand_file))[0]
        stem = f"{stem}_{lig_stem}"
        if args.pose and args.pose != 1:
            stem += f"_pose{args.pose}"
    if args.outdir:
        os.makedirs(args.outdir, exist_ok=True)
    base = os.path.join(args.outdir or '', stem)

    file_ext = os.path.splitext(structure_file)[1].lower()
    if file_ext not in ['.pdb', '.cif', '.mmcif', '.pdbqt']:
        say(f"Note: unrecognized file extension '{file_ext}'; "
            "detecting the format from the file content.")

    if args.list_ligands:
        if ligand_file is not None:
            poses = parse_ligand_poses(ligand_file, resname_override=ligand_resname)
            print(f"{'Pose':<6}{'Ligand':<8}{'Atoms':<8}Docking score")
            for p in poses:
                sc = f"{p['docking_score']:.2f} kcal/mol" if p.get('docking_score') is not None else '-'
                print(f"{p['pose']:<6}{p['resname']:<8}{len(p['atoms']):<8}{sc}")
            return 0
        ligands = list_ligands(structure_file)
        if not ligands:
            print("No ligand (HETATM) found.")
            return 1
        print(f"{'Ligand':<8}{'Chain':<7}{'Residue':<9}Atoms")
        for lig in ligands:
            print(f"{lig['resname']:<8}{lig['chain']:<7}{lig['resnum']:<9}{lig['n_atoms']}")
        return 0

    diagrams = _selected_diagrams(args.diagrams, ['modern', 'classic', '3d'])
    output_file = args.output or f"{base}_interactions.png"
    report_file = args.report_file or f"{base}_interactions_report.txt"
    out_stem = os.path.splitext(output_file)[0]

    confidence = args.confidence if args.confidence else (True if args.plddt else None)
    use_protonate = bool(args.protonate or args.ph is not None)
    target_ph = 7.4 if args.ph is None else args.ph
    mapper = HybridProtLigMapper(structure_file, ligand_resname=ligand_resname,
                                 ligand_chain=args.chain,
                                 ligand_resnum=args.resnum,
                                 ligand_file=ligand_file,
                                 ligand_pose=args.pose,
                                 strict_halogens=args.strict_halogens,
                                 strict_hbond_geometry=args.strict_hbond_geometry,
                                 water_angle_check=args.water_angle_check,
                                 protonate=use_protonate,
                                 ph=target_ph,
                                 charge_overrides=args.charge,
                                 smiles=args.smiles)
    mapper.run_analysis(
        output_file=output_file,
        generate_report=args.report or args.validate,
        report_file=report_file,
        dpi=args.dpi,
        title=args.title,
        show_3d_cues=not args.no_3d_cues,
        diagrams=diagrams,
        show_nearby_residues=args.show_nearby,
        color_scheme=args.color_scheme,
        confidence=confidence,
        show_pocket_contour=args.pocket_contour,
        smiles=args.smiles,
        validate=args.validate,
        section_color=args.section_color,
        pocket_hydrophobic=not args.no_pocket_hydrophobic,
        interactive=not args.no_interactive,
        gist_data=args.gist,
        selectivity_data=args.selectivity_data,
        uniprot_id=args.uniprot,
        fetch_uniprot=bool(args.uniprot),
        atlas_projection=args.atlas_projection,
        sasa_method=args.sasa_method,
    )

    if args.compare:
        cmp_ext = os.path.splitext(args.compare)[1].lower()
        other_stem = os.path.splitext(os.path.basename(args.compare))[0]
        diff_ext = os.path.splitext(output_file)[1] or '.png'
        cmp_theme = load_color_scheme(args.color_scheme)

        # Apo-to-holo pocket morph accepts ligand-free apo files directly
        if args.morph:
            mapper.diagram_files['morph'] = draw_pocket_morph(
                mapper, args.compare,
                output_file=f"{base}_vs_{other_stem}_morph{diff_ext}",
                labels=(other_stem.upper(), stem.upper()),
                dpi=args.dpi, title=args.title, theme=cmp_theme,
                interactive=not args.no_interactive,
            )

        # Load second holo complex for difference / diff_energy / fragment merge
        need_other_mapper = (not args.morph) or args.diff_energy or args.merge
        other = None
        if need_other_mapper:
            cmp_lig = args.compare_ligand if args.compare_ligand is not None else (
                None if args.merge else ligand_resname
            )
            try:
                if ligand_file is not None and cmp_ext in ('.sdf', '.mol', '.mol2'):
                    other = HybridProtLigMapper(
                        structure_file, ligand_resname=cmp_lig,
                        ligand_file=args.compare, ligand_pose=1,
                        strict_halogens=args.strict_halogens,
                        strict_hbond_geometry=args.strict_hbond_geometry,
                        water_angle_check=args.water_angle_check,
                        protonate=use_protonate,
                        ph=target_ph,
                    )
                else:
                    other = HybridProtLigMapper(
                        args.compare, ligand_resname=cmp_lig,
                        ligand_chain=None if args.merge else args.chain,
                        ligand_resnum=None if args.merge else args.resnum,
                        strict_halogens=args.strict_halogens,
                        strict_hbond_geometry=args.strict_hbond_geometry,
                        water_angle_check=args.water_angle_check,
                        protonate=use_protonate,
                        ph=target_ph,
                    )
                other.detect_interactions()
            except ValueError:
                if args.morph and not args.diff_energy and not args.merge:
                    other = None
                else:
                    raise

        if other is not None:
            if not (args.morph or args.merge) or args.diff_energy:
                mapper.diagram_files['difference'] = draw_difference_diagram(
                    mapper, other, output_file=f"{base}_vs_{other_stem}_difference{diff_ext}",
                    labels=(stem, other_stem), dpi=args.dpi, title=args.title,
                    theme=cmp_theme)
            if args.diff_energy:
                mapper.diagram_files['diff_energy'] = draw_diff_energy(
                    mapper, other, output_file=f"{base}_vs_{other_stem}_diff_energy{diff_ext}",
                    labels=(stem, other_stem), dpi=args.dpi, title=args.title,
                    theme=cmp_theme)
            if args.merge:
                mapper.diagram_files['merge'] = draw_fragment_merge(
                    mapper, other, output_file=f"{base}_vs_{other_stem}_merge{diff_ext}",
                    labels=(stem.upper(), other_stem.upper()),
                    dpi=args.dpi, title=args.title, theme=cmp_theme,
                    interactive=not args.no_interactive,
                )

    theme = load_color_scheme(args.color_scheme)
    for fmt in dict.fromkeys(args.export or ()):
        write, suffix = EXPORTS[fmt]
        mapper.diagram_files[fmt] = write(mapper, f"{out_stem}{suffix}", theme=theme)

    if mapper.diagram_files:
        say("Analysis complete. Diagrams saved:")
        for style, path in mapper.diagram_files.items():
            say(f"  {style:<15}{path}")
            if style in ('chord', 'section', 'atlas', 'strata', 'xray',
                         'energy', 'spectrum', 'growth', 'strain', 'selectivity',
                         'esp', 'metallo', 'covalent', 'ternary', 'confidence',
                         'morph', 'merge') and not path.lower().endswith('.html'):
                html_companion = os.path.splitext(path)[0] + '.html'
                if os.path.exists(html_companion):
                    say(f"  {style + ' (html)':<15}{html_companion}")
    else:
        say("Analysis complete (no diagrams requested).")

    if args.deltaG:
        result = mapper.interaction_score()
        print("\n--- Empirical interaction score ---")
        print(f"  Score: {result['score']:.2f} (kcal/mol scale, not calibrated)")
        print(f"  {result['interpretation']}")
        print(f"  {result['note']}")
        print("  Breakdown:")
        for itype, info in result['breakdown'].items():
            n = info.get('unique_residues', info.get('count', '?'))
            print(f"    {itype} (n={n}): {info['contribution_kcal_mol']:+.2f}")
        print("----------------------------------")

    if args.csv:
        mapper.export_interactions_csv(
            args.csv if isinstance(args.csv, str) else f"{out_stem}.csv")
    if args.json:
        mapper.export_interactions_json(
            args.json if isinstance(args.json, str) else f"{out_stem}.json",
            include_score=args.deltaG, include_validation=args.validate)
    if args.plots:
        mapper.generate_interaction_plots(
            args.plots if isinstance(args.plots, str) else f"{out_stem}_report.png",
            dpi=args.dpi,
            save_panels=args.split_panels)
    if args.pub_figure:
        pub = mapper.generate_publication_figure(
            args.pub_figure if isinstance(args.pub_figure, str) else f"{out_stem}_pub_{args.journal}.png",
            journal=args.journal,
            dpi=args.dpi,
            title=args.title,
            color_scheme=args.color_scheme,
            confidence=mapper.confidence_data,
            save_panels=args.split_panels,
        )
        say(f"Publication plate ({args.journal}) saved to: {pub['image_path']}")
        if pub.get('caption_path'):
            say(f"Figure caption saved to: {pub['caption_path']}")
        for pkey, ppath in sorted((pub.get('panel_paths') or {}).items()):
            say(f"Publication panel {pkey} saved to: {ppath}")

    if args.report or args.validate:
        if os.path.exists(report_file):
            say(f"Interaction report saved to: {report_file}")
        else:
            print(f"Warning: the interaction report could not be written to {report_file}")

    if args.strata_movie:
        movie_path = (args.strata_movie if isinstance(args.strata_movie, str)
                      else f"{out_stem}_strata_explode.gif")
        render_strata_movie(
            mapper, output_file=movie_path, title=args.title,
            theme=theme, show_hydrophobic=not args.no_pocket_hydrophobic,
        )
        say(f"3-Layer Pocket Stratigraphy explode GIF saved to: {movie_path}")

    if args.peel_movie:
        movie_path = (args.peel_movie if isinstance(args.peel_movie, str)
                      else f"{out_stem}_peel_movie.gif")
        render_peel_movie(
            mapper, output_file=movie_path, title=args.title,
            theme=theme, show_hydrophobic=not args.no_pocket_hydrophobic,
        )
        say(f"Azimuthal Peel-Back Pocket Dome GIF saved to: {movie_path}")

    if args.xray_movie:
        movie_path = (args.xray_movie if isinstance(args.xray_movie, str)
                      else f"{out_stem}_xray_scan.gif")
        render_xray_movie(
            mapper, output_file=movie_path, title=args.title,
            theme=theme, show_hydrophobic=not args.no_pocket_hydrophobic,
        )
        say(f"X-Ray CT Z-Scan GIF saved to: {movie_path}")

    if args.cinema or args.cinema_output:
        cinema_path = args.cinema_output or f"{out_stem}_cinema.html"
        write_cinema_html(mapper, output_file=cinema_path, title=args.title, theme=theme)
        say(f"Three.js PBR Cinema Viewer saved to: {cinema_path}")

    if args.use_3d or args.offline_3d:
        create_pandamap_3d_viz(
            mapper=mapper,
            output_file=args.output_3d or f"{base}_3d_visualization.html",
            width=args.width,
            height=args.height,
            show_surface=not args.no_surface,
            self_contained=args.offline_3d
        )
    return 0


def _looks_like_ligand_path(value):
    """True if ``value`` looks like a ligand file/folder path rather than a 3-letter resname."""
    if not value or not isinstance(value, str):
        return False
    ext = os.path.splitext(value)[1].lower()
    return (ext in LIGAND_FILE_EXTENSIONS
            or os.path.sep in value
            or '/' in value
            or value.startswith('.'))


def _resolve_inputs(args):
    """
    Resolve CLI positional structures, ``--protein``, ``--ligand``, and
    ``--ligand-file`` into ``(mode, receptor_or_structures, ligand_sources, ligand_resname)``.
    Raises ``FileNotFoundError`` or ``ValueError`` with a user-friendly message on invalid input.
    """
    ligand_resname = args.ligand
    ligand_sources = []

    if args.ligand_file:
        if not os.path.exists(args.ligand_file):
            raise FileNotFoundError(f"Ligand file not found: {args.ligand_file}")
        ligand_sources = [args.ligand_file]
    elif args.ligand:
        lig_val = args.ligand
        is_dir_lig = os.path.isdir(lig_val) and (
            bool(args.protein) or _looks_like_ligand_path(lig_val) or len(lig_val) > 3
        )
        if is_ligand_file(lig_val) or is_dir_lig:
            ligand_sources = [lig_val]
            ligand_resname = None
        elif not os.path.exists(lig_val) and _looks_like_ligand_path(lig_val):
            raise FileNotFoundError(f"Ligand file not found: {lig_val}")

    # Separate protein + ligand docking workflow
    if ligand_sources:
        if args.protein:
            if args.structures:
                raise ValueError(
                    "Do not pass positional structure files together with both --protein and a ligand file."
                )
            receptor = args.protein
        elif len(args.structures) == 1:
            receptor = args.structures[0]
        elif len(args.structures) > 1:
            raise ValueError(
                "Separate ligand mode expects a single protein structure file (positional or --protein)."
            )
        else:
            raise ValueError(
                "Please supply a protein structure file (positional or via --protein)."
            )
        if not os.path.exists(receptor):
            raise FileNotFoundError(f"Protein file not found: {receptor}")
        if os.path.isdir(receptor):
            raise ValueError(f"Protein structure must be a file, not a directory: {receptor}")
        return ('separate', receptor, ligand_sources, ligand_resname)

    # --protein FILE combined with positional ligand files/folders
    if args.protein:
        if not os.path.exists(args.protein):
            raise FileNotFoundError(f"Protein file not found: {args.protein}")
        if os.path.isdir(args.protein):
            raise ValueError(f"Protein structure must be a file, not a directory: {args.protein}")
        if args.structures:
            missing = [p for p in args.structures if not os.path.exists(p)]
            if missing:
                raise FileNotFoundError(f"Ligand file not found: {', '.join(missing)}")
            return ('separate', args.protein, list(args.structures), ligand_resname)
        return ('standard', [args.protein], [], ligand_resname)

    # Classic monolithic complex / batch / trajectory mode
    if not args.structures:
        raise ValueError(
            "Please supply a structure file (or use --protein receptor.pdb --ligand ligand.pdbqt)."
        )
    missing = [p for p in args.structures if not os.path.exists(p)]
    if missing:
        raise FileNotFoundError(f"File not found: {', '.join(missing)}")
    return ('standard', list(args.structures), [], ligand_resname)


def main():
    """Command-line interface for PandaMap."""
    _make_console_safe()
    from pandamap import __version__
    args = build_parser(__version__).parse_args()
    _configure_logging(args.quiet)
    say = (lambda *a, **k: None) if args.quiet else print

    # Tell people on an old release that a newer one exists.  Importing
    # pandamap has already started this check; here we only make sure a
    # short command still gets to print the notice before it exits.
    from pandamap.utils.versioning import check_for_updates_in_background
    checker = check_for_updates_in_background()

    if args.diff_energy and not args.compare:
        print("Error: --diff-energy requires --compare FILE.")
        return 1
    if args.morph and not args.compare:
        print("Error: --morph requires --compare APO_FILE.")
        return 1
    if args.merge and not args.compare:
        print("Error: --merge requires --compare FRAG2_FILE.")
        return 1

    if args.compare and not os.path.exists(args.compare):
        print(f"Error: File not found: {args.compare}")
        return 1

    try:
        if args.compare_ligands:
            load_color_scheme(args.color_scheme)
            raw_entries = list(args.compare_ligands)
            expanded_entries = []
            for item in raw_entries:
                if (os.path.isdir(item)
                        and not os.path.isfile(os.path.join(item, 'trajectory_occupancy.csv'))
                        and not os.path.isfile(os.path.join(item, 'contact_occupancy.csv'))):
                    exts = DOCKING_LIGAND_EXTENSIONS if args.protein else None
                    expanded_entries.extend(
                        expand_structure_paths([item], extensions=exts)
                        if exts else expand_structure_paths([item])
                    )
                else:
                    expanded_entries.append(item)
            if len(expanded_entries) < 2:
                print("Error: --compare-ligands requires at least 2 complexes, ligand files, "
                      "topology:trajectory pairs, or trajectory output folders.")
                return 1
            out_ext = os.path.splitext(args.output)[1] if args.output else '.png'
            outdir = args.outdir or (
                os.path.dirname(os.path.abspath(args.output))
                if args.output and os.path.dirname(args.output)
                else 'pandamap_comparative'
            )
            lig_rn = args.ligand if (args.ligand and not is_ligand_file(args.ligand)) else None
            comp = compare_ligands(
                expanded_entries,
                output_dir=outdir,
                labels=args.labels,
                protein_file=args.protein,
                ligand_resname=lig_rn,
                min_occupancy=args.min_occupancy,
                dpi=args.dpi,
                title=args.title,
                color_scheme=args.color_scheme,
                interactive=not args.no_interactive,
                output_format=out_ext or '.png',
                strict_halogens=args.strict_halogens,
                strict_hbond_geometry=args.strict_hbond_geometry,
                water_angle_check=args.water_angle_check,
                protonate=bool(args.protonate or args.ph is not None),
                ph=7.4 if args.ph is None else args.ph,
                charge_overrides=args.charge,
                smiles=args.smiles,
                start=args.start,
                end=args.end,
                threads=args.threads,
            )
            if args.output and os.path.abspath(args.output) != os.path.abspath(comp['heatmap_png']):
                import shutil
                os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
                shutil.copy2(comp['heatmap_png'], args.output)
                comp['heatmap_png'] = args.output
            cnts = comp['data']['counts_by_class']
            say(f"Comparative ligand occupancy analysis complete ({len(comp['data']['ligands'])} ligands, "
                f"{len(comp['data']['residues'])} pocket residues: "
                f"{cnts['Conserved Core']} conserved core, {cnts['Differential']} differential, "
                f"{cnts['Ligand-Specific']} ligand-specific):")
            say(f"  Heatmap plate:    {comp['heatmap_png']}")
            if comp.get('heatmap_html'):
                say(f"  Interactive HTML: {comp['heatmap_html']}")
            say(f"  Occupancy table:  {comp['occupancy_table_csv']}")
            say(f"  Contact types:    {comp['contact_types_csv']}")
            say(f"  JSON summary:     {comp['json_path']}")
            say(f"  Text report:      {comp['report_txt']}")
            code = 0
            if checker is not None:
                checker.join(timeout=1.5)
            return code

        mode, target, ligand_sources, ligand_resname = _resolve_inputs(args)
        load_color_scheme(args.color_scheme)        # a bad name fails before the analysis
        is_traj = bool(
            args.traj or args.every is not None or args.stride is not None
            or args.movie or args.chord_movie
        )

        if mode == 'separate':
            receptor = target
            lig_files = expand_structure_paths(ligand_sources, extensions=DOCKING_LIGAND_EXTENSIONS)
            if not lig_files:
                print("Error: no ligand files (.pdbqt, .sdf, .mol, .mol2, .pdb, .cif) found in: "
                      + ", ".join(ligand_sources))
                return 1
            batch = (len(lig_files) > 1 or os.path.isdir(ligand_sources[0]) or args.all_poses)
            if args.compare and (batch or is_traj):
                print("Error: --compare works on a single structure/ligand pair.")
                return 1
            if args.export and (batch or is_traj):
                print("Error: --export works on a single structure/ligand pair.")
                return 1
            if is_traj:
                if len(lig_files) != 1 or os.path.isdir(ligand_sources[0]):
                    print("Error: Trajectory/ensemble mode expects a single multi-pose ligand file.")
                    return 1
                code = _run_trajectory(args, receptor, say,
                                       ligand_file=lig_files[0],
                                       ligand_resname=ligand_resname)
            elif batch and args.list_ligands:
                for path in lig_files:
                    print(f"\n{path}")
                    _run_single(args, receptor, say, ligand_file=path,
                                ligand_resname=ligand_resname)
                code = 0
            elif batch:
                code = _run_batch(args, lig_files, say, protein_file=receptor,
                                  ligand_resname=ligand_resname)
            else:
                code = _run_single(args, receptor, say, ligand_file=lig_files[0],
                                   ligand_resname=ligand_resname)
        else:
            structures = target
            files = expand_structure_paths(structures)
            batch = len(structures) > 1 or os.path.isdir(structures[0])
            if batch and not files:
                print("Error: no structure files (.pdb, .cif, .mmcif, .pdbqt) found in: "
                      + ", ".join(structures))
                return 1
            if args.compare and (batch or is_traj):
                print("Error: --compare works on a single structure file.")
                return 1
            if args.export and (batch or is_traj):
                print("Error: --export works on a single structure file.")
                return 1
            if is_traj:
                if len(structures) != 1 or os.path.isdir(structures[0]):
                    print("Error: Trajectory mode expects a single topology file (PDB, GRO, PRMTOP/PARM7, or PDBQT).")
                    return 1
                code = _run_trajectory(args, structures[0], say, ligand_resname=ligand_resname)
            elif batch and args.list_ligands:
                for path in files:
                    print(f"\n{path}")
                    _run_single(args, path, say, ligand_resname=ligand_resname)
                code = 0
            elif batch:
                code = _run_batch(args, files, say, ligand_resname=ligand_resname)
            else:
                code = _run_single(args, structures[0], say, ligand_resname=ligand_resname)
    except Exception as e:
        print(f"Error: {e}")
        if args.debug:
            import traceback
            traceback.print_exc()
        elif not isinstance(e, (ValueError, OSError)):
            print("Run again with --debug for the full traceback.")
        return 1

    if checker is not None:
        checker.join(timeout=0.3)
    return code


if __name__ == "__main__":
    sys.exit(main())
