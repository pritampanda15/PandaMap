"""
PandaMap: Protein AND ligAnd interaction MAPper

A Python package for visualizing protein-ligand interactions
with 2D ligand structure representation and minimal external dependencies.

Importing the package prints nothing.  Progress messages go to the
``pandamap`` logger; to see them from Python:

    import logging
    logging.basicConfig(level=logging.INFO, format="%(message)s")

At most once a day a background thread asks PyPI whether a newer PandaMap
exists and, if so, prints a one-line notice asking you to upgrade.  Set
``PANDAMAP_NO_UPDATE_CHECK=1`` to turn that off.
"""

import logging
import warnings
from importlib.metadata import version

from .core import (SimpleLigandStructure, HybridProtLigMapper,
                   analyze_trajectory, list_ligands,
                   merge_protein_ligand, merge_protein_ligand_ensemble,
                   parse_ligand_poses)
from .trajectory import (TRAJECTORY_PANELS, analyze_md_trajectory,
                         draw_trajectory_panel, draw_trajectory_timeline)
from .openmm_bridge import (analyze_openmm_trajectory, from_openmm,
                            PandaMapReporter, DcdWriter)
from .occupancy_map import draw_occupancy_map
from .movie import create_trajectory_movie
from .confidence import load_confidence_data
from .pub_figure import (PUBLICATION_PANELS, draw_publication_panel,
                         draw_publication_plate)
from .report_figure import REPORT_PANELS, draw_report_figure, draw_report_panel
from .notebook import (PandaMapDisplay, show_diagram, show_publication_panel,
                       show_publication_plate, show_report_figure,
                       show_report_panel, show_trajectory_panel,
                       show_trajectory_timeline)
from .render_3d import render_contacts_3d
from .batch import analyze_batch
from .chord_diagram import (chord_data, draw_chord_diagram, draw_occupancy_chord,
                            occupancy_chord_data, create_chord_movie)
from .hydration_map import draw_hydration_map, hydration_network, load_gist_data
from .ligand_maps import draw_contour_map, draw_pharmacophore_map
from .rdkit_view import draw_rdkit_depiction
from .contact_plots import (draw_contact_flow, draw_contact_matrix, draw_geometry_check,
                            draw_sequence_track)
from .interactive_network import write_network_html
from .web_specs import plotly_figure, vega_lite_spec, write_plotly_html, write_vega_lite
from .tikz_export import write_tikz
from .scene_scripts import write_chimerax_script, write_pymol_script
from .difference_diagram import draw_difference_diagram, difference_table
from .text_report import write_text_report
from .validation import validate, clashes, burial, unsatisfied_polar
from .pocket_section import draw_pocket_section
from .pocket_atlas import draw_pocket_atlas, draw_pocket_mollweide
from .pocket_strata import (draw_pocket_strata, render_strata_movie,
                            draw_pocket_peel, render_peel_movie,
                            draw_pocket_xray, render_xray_movie)
from .cinema_view import build_cinema_scene, write_cinema_html
from .energy_attribution import attribute_energies, draw_energy_attribution
from .pocket_lattice import draw_pocket_lattice
from .sar_spectrum import draw_sar_spectrum
from .growth_map import analyze_growth_vectors, draw_growth_map
from .torsion_strain import compute_torsion_strain, draw_torsion_strain
from .selectivity_map import (analyze_selectivity, draw_selectivity_map,
                              load_selectivity_data)
from .esp_map import compute_electrostatic_complementarity, draw_esp_map
from .escape_tunnel import analyze_escape_tunnels, draw_escape_tunnel
from .wiring_diagram import analyze_wiring, draw_wiring_diagram
from .diff_energy import compute_diff_energy, draw_diff_energy
from .campaign_sar import draw_campaign_sar
from .md_microstates import analyze_md_microstates, draw_md_microstates
from .metallo_map import analyze_metal_coordination, draw_metallo_map
from .covalent_map import analyze_covalent_warhead, draw_covalent_map
from .ternary_map import analyze_ternary_interface, draw_ternary_map
from .confidence_map import analyze_confidence_audit, draw_confidence_map
from .pocket_morph import analyze_pocket_morph, draw_pocket_morph
from .fragment_merge import analyze_fragment_merge, draw_fragment_merge
from .comparative_occupancy import (analyze_comparative_occupancy, compare_ligands,
                                    draw_comparative_occupancy)
from .pocket_origami import analyze_pocket_origami, draw_pocket_origami
from .force_clamp import analyze_force_clamp, draw_force_clamp
from .desolvation_map import (analyze_desolvation_roi, compute_atomic_sasa_burial,
                              draw_desolvation_map)
from .bioisostere_map import analyze_bioisostere_fragments, draw_bioisostere_map
from .coop_network import analyze_cooperativity, draw_coop_network
from .figure_parts import NATURE_FONT_RC, apply_nature_typography
from .ligand_charges import (atom_display_label, format_atom_charge_label,
                             parse_charge_overrides, perceive_ligand_protonation)

from .utils.versioning import check_for_updates_in_background

logging.getLogger("pandamap").addHandler(logging.NullHandler())

# Tell people on an old release that a newer one exists (non-blocking)
check_for_updates_in_background()

__all__ = ["SimpleLigandStructure", "HybridProtLigMapper", "analyze_trajectory",
           "analyze_md_trajectory", "analyze_openmm_trajectory", "from_openmm",
           "PandaMapReporter", "DcdWriter",
           "merge_protein_ligand", "merge_protein_ligand_ensemble",
           "parse_ligand_poses",
           "draw_occupancy_map", "create_trajectory_movie",
           "create_chord_movie", "load_confidence_data",
           "PUBLICATION_PANELS", "draw_publication_plate", "draw_publication_panel",
           "TRAJECTORY_PANELS", "draw_trajectory_timeline", "draw_trajectory_panel",
           "REPORT_PANELS", "draw_report_figure", "draw_report_panel",
           "PandaMapDisplay", "show_diagram", "show_publication_plate",
           "show_publication_panel", "show_trajectory_timeline",
           "show_trajectory_panel", "show_report_figure", "show_report_panel",
           "analyze_batch", "list_ligands", "render_contacts_3d",
           "draw_chord_diagram", "chord_data", "draw_occupancy_chord",
           "occupancy_chord_data", "draw_hydration_map", "hydration_network",
           "load_gist_data", "draw_difference_diagram", "difference_table",
           "draw_contour_map", "draw_pharmacophore_map", "draw_rdkit_depiction",
           "draw_contact_matrix", "draw_sequence_track", "draw_contact_flow",
           "draw_geometry_check", "write_network_html", "vega_lite_spec", "write_vega_lite",
           "plotly_figure", "write_plotly_html", "write_tikz", "write_chimerax_script",
           "write_pymol_script", "write_text_report", "validate", "clashes", "burial",
           "unsatisfied_polar", "draw_pocket_section", "draw_pocket_atlas",
           "draw_pocket_mollweide", "draw_pocket_strata", "render_strata_movie",
           "draw_pocket_peel", "render_peel_movie",
           "draw_pocket_xray", "render_xray_movie",
           "build_cinema_scene", "write_cinema_html",
           "attribute_energies", "draw_energy_attribution",
           "draw_pocket_lattice", "draw_sar_spectrum",
           "analyze_growth_vectors", "draw_growth_map",
           "compute_torsion_strain", "draw_torsion_strain",
           "analyze_selectivity", "draw_selectivity_map", "load_selectivity_data",
           "compute_electrostatic_complementarity", "draw_esp_map",
           "analyze_escape_tunnels", "draw_escape_tunnel",
           "analyze_wiring", "draw_wiring_diagram",
           "compute_diff_energy", "draw_diff_energy",
           "draw_campaign_sar",
           "analyze_md_microstates", "draw_md_microstates",
           "analyze_metal_coordination", "draw_metallo_map",
           "analyze_covalent_warhead", "draw_covalent_map",
           "analyze_ternary_interface", "draw_ternary_map",
           "analyze_confidence_audit", "draw_confidence_map",
           "analyze_pocket_morph", "draw_pocket_morph",
           "analyze_fragment_merge", "draw_fragment_merge",
           "compare_ligands", "analyze_comparative_occupancy",
           "draw_comparative_occupancy",
           "analyze_pocket_origami", "draw_pocket_origami",
           "analyze_force_clamp", "draw_force_clamp",
           "compute_atomic_sasa_burial", "analyze_desolvation_roi",
           "draw_desolvation_map",
           "analyze_bioisostere_fragments", "draw_bioisostere_map",
           "analyze_cooperativity", "draw_coop_network",
           "perceive_ligand_protonation", "parse_charge_overrides",
           "format_atom_charge_label", "atom_display_label",
           "NATURE_FONT_RC", "apply_nature_typography"]
__version__ = "4.18.0"  # fallback when the package metadata is unavailable
try:
    __version__ = version("pandamap")
except Exception:
    warnings.warn(
        "Failed to retrieve version from importlib.metadata. "
        "Using fallback version: {}".format(__version__),
        UserWarning,
        stacklevel=2
    )
