"""
Atomic Energy Attribution (``attribute_energies``, ``draw_energy_attribution``).

Integrates AtomDockExplain's additive physics-based force-field attribution
into PandaMap with zero extra dependencies (pure NumPy + Matplotlib):

* **AMBER ff14SB protein partial charges** (with automatic united-atom
  neutralization when explicit hydrogens are absent from an X-ray PDB) and
  **Gasteiger electronegativity equilibration** for ligands (preserving PDBQT
  charges whenever present).
* **AMBER Lennard-Jones 12-6 van der Waals** (true ``R_min = R_i + R_j``
  Lorentz–Berthelot mixing, capturing both dispersion wells and steric clashes).
* **Distance-dependent Coulomb electrostatics** (``k_e = 332.0637``,
  ``ε(r) = 4r``).
* **Gaussian directional hydrogen-bond energy** coupled directly to PandaMap's
  detected hydrogen bonds (using explicit ``D–H···A`` angles when present).
* **Linear hydrophobic contact energy** (``C–C <= 4.5 Å``).
* **Exact additive decomposition**:
  ``E_total == sum(E_atoms) == sum(E_residues) == sum(E_pairs)`` in kcal/mol.

Renders an austere, print-ready 3-panel journal figure (``--diagrams energy``):
  * **a** — Continuous 2D Gaussian atomic energy attribution contour map beneath
    a crisp skeletal chemical structure (zero cartoon bubbles).
  * **b** — Diverging stacked force-field residue decomposition (``vdW``,
    ``H-bond``, ``Hydrophobic``, ``Electrostatic`` in kcal/mol).
  * **c** — Exact additive pairwise ``Atom × Residue`` energy matrix (``E_ij``)
    with marginal atomic energy profile.

Optionally writes a minimalist, zero-CDN offline interactive HTML explorer
(``*_energy.html``).
"""
import html as _html
import logging
import math
import os

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Patch, Rectangle

from .diagram import _element
from .figure_parts import NATURE_FONT_RC, colours, default_title, ligand_drawing, residue_label
from .ligand2d import find_bonds
from .ligand_charges import atom_display_label

logger = logging.getLogger("pandamap")

# ---------------------------------------------------------------------------
# Force-Field Parameters (AtomDockExplain / AMBER ff14SB)
# ---------------------------------------------------------------------------

COULOMB_CONSTANT = 332.0637   # kcal·Å / (mol·e²)
DIELECTRIC_SCALE = 4.0        # distance-dependent ε(r) = 4r

# AMBER half-equilibrium radii R_min/2 (Å) and well depths ε (kcal/mol)
# Lorentz-Berthelot combining: R_min_ij = R_i + R_j, ε_ij = sqrt(ε_i * ε_j)
LJ_PARAMS = {
    'C':  (1.908, 0.086),
    'N':  (1.824, 0.170),
    'O':  (1.661, 0.210),
    'S':  (2.000, 0.250),
    'P':  (2.100, 0.200),
    'H':  (1.187, 0.016),
    'F':  (1.750, 0.061),
    'CL': (1.948, 0.265),
    'BR': (2.020, 0.320),
    'I':  (2.150, 0.400),
    'ZN': (1.100, 0.012),
    'FE': (1.200, 0.013),
    'MG': (1.185, 0.012),
    'CA': (1.367, 0.449),
}
DEFAULT_LJ = (1.800, 0.100)

# Gasteiger electronegativity χ = a + b*q + c*q²
GASTEIGER_PARAMS = {
    'H':  (7.17,  6.24, -0.56),
    'C':  (7.98,  9.18,  1.88),
    'N':  (11.54, 10.82, 1.36),
    'O':  (14.18, 12.92, 1.39),
    'S':  (10.14,  9.13, 1.38),
    'P':  (8.90,   8.24, 0.96),
    'F':  (14.66, 13.85, 2.31),
    'CL': (11.00,  9.69, 1.35),
    'BR': (10.08,  8.47, 1.16),
    'I':  (9.90,   7.96, 0.96),
}

# AMBER ff14SB all-atom partial charges (from AtomDockExplain)
AMINO_ACID_CHARGES = {
    'ALA': {'N': -0.4157, 'H': 0.2719, 'CA': 0.0337, 'HA': 0.0823, 'CB': -0.1825, 'HB1': 0.0603, 'HB2': 0.0603, 'HB3': 0.0603, 'C': 0.5973, 'O': -0.5679},
    'ARG': {'N': -0.3479, 'H': 0.2747, 'CA': -0.2637, 'HA': 0.1560, 'CB': -0.0007, 'HB2': 0.0327, 'HB3': 0.0327, 'CG': 0.0390, 'HG2': 0.0285, 'HG3': 0.0285, 'CD': 0.0486, 'HD2': 0.0687, 'HD3': 0.0687, 'NE': -0.5295, 'HE': 0.3456, 'CZ': 0.8076, 'NH1': -0.8627, 'HH11': 0.4478, 'HH12': 0.4478, 'NH2': -0.8627, 'HH21': 0.4478, 'HH22': 0.4478, 'C': 0.7341, 'O': -0.5894},
    'ASN': {'N': -0.4157, 'H': 0.2719, 'CA': 0.0143, 'HA': 0.1048, 'CB': -0.2041, 'HB2': 0.0797, 'HB3': 0.0797, 'CG': 0.7130, 'OD1': -0.5931, 'ND2': -0.9191, 'HD21': 0.4196, 'HD22': 0.4196, 'C': 0.5973, 'O': -0.5679},
    'ASP': {'N': -0.5163, 'H': 0.2936, 'CA': 0.0381, 'HA': 0.0880, 'CB': -0.0303, 'HB2': -0.0122, 'HB3': -0.0122, 'CG': 0.7994, 'OD1': -0.8014, 'OD2': -0.8014, 'C': 0.5366, 'O': -0.5819},
    'CYS': {'N': -0.4157, 'H': 0.2719, 'CA': 0.0213, 'HA': 0.1124, 'CB': -0.1231, 'HB2': 0.1112, 'HB3': 0.1112, 'SG': -0.3119, 'HG': 0.1933, 'C': 0.5973, 'O': -0.5679},
    'GLN': {'N': -0.4157, 'H': 0.2719, 'CA': -0.0031, 'HA': 0.0850, 'CB': -0.0036, 'HB2': 0.0171, 'HB3': 0.0171, 'CG': -0.0645, 'HG2': 0.0352, 'HG3': 0.0352, 'CD': 0.6951, 'OE1': -0.6086, 'NE2': -0.9407, 'HE21': 0.4251, 'HE22': 0.4251, 'C': 0.5973, 'O': -0.5679},
    'GLU': {'N': -0.5163, 'H': 0.2936, 'CA': 0.0397, 'HA': 0.1105, 'CB': 0.0560, 'HB2': -0.0173, 'HB3': -0.0173, 'CG': 0.0136, 'HG2': -0.0425, 'HG3': -0.0425, 'CD': 0.8054, 'OE1': -0.8188, 'OE2': -0.8188, 'C': 0.5366, 'O': -0.5819},
    'GLY': {'N': -0.4157, 'H': 0.2719, 'CA': -0.0252, 'HA2': 0.0698, 'HA3': 0.0698, 'C': 0.5973, 'O': -0.5679},
    'HIS': {'N': -0.4157, 'H': 0.2719, 'CA': 0.0188, 'HA': 0.0881, 'CB': -0.0462, 'HB2': 0.0402, 'HB3': 0.0402, 'CG': -0.0266, 'ND1': -0.3811, 'HD1': 0.3649, 'CE1': 0.2057, 'HE1': 0.1392, 'NE2': -0.5727, 'CD2': 0.1292, 'HD2': 0.1147, 'C': 0.5973, 'O': -0.5679},
    'ILE': {'N': -0.4157, 'H': 0.2719, 'CA': -0.0597, 'HA': 0.0869, 'CB': 0.1303, 'HB': 0.0187, 'CG2': -0.3204, 'HG21': 0.0882, 'HG22': 0.0882, 'HG23': 0.0882, 'CG1': -0.0430, 'HG12': 0.0236, 'HG13': 0.0236, 'CD1': -0.0660, 'HD11': 0.0186, 'HD12': 0.0186, 'HD13': 0.0186, 'C': 0.5973, 'O': -0.5679},
    'LEU': {'N': -0.4157, 'H': 0.2719, 'CA': -0.0518, 'HA': 0.0922, 'CB': -0.1102, 'HB2': 0.0457, 'HB3': 0.0457, 'CG': 0.3531, 'HG': -0.0361, 'CD1': -0.4121, 'HD11': 0.1000, 'HD12': 0.1000, 'HD13': 0.1000, 'CD2': -0.4121, 'HD21': 0.1000, 'HD22': 0.1000, 'HD23': 0.1000, 'C': 0.5973, 'O': -0.5679},
    'LYS': {'N': -0.3479, 'H': 0.2747, 'CA': -0.2400, 'HA': 0.1426, 'CB': -0.0094, 'HB2': 0.0362, 'HB3': 0.0362, 'CG': 0.0187, 'HG2': 0.0103, 'HG3': 0.0103, 'CD': -0.0479, 'HD2': 0.0621, 'HD3': 0.0621, 'CE': -0.0143, 'HE2': 0.1135, 'HE3': 0.1135, 'NZ': -0.3854, 'HZ1': 0.3400, 'HZ2': 0.3400, 'HZ3': 0.3400, 'C': 0.7341, 'O': -0.5894},
    'MET': {'N': -0.4157, 'H': 0.2719, 'CA': -0.0237, 'HA': 0.0880, 'CB': 0.0342, 'HB2': 0.0241, 'HB3': 0.0241, 'CG': 0.0018, 'HG2': 0.0440, 'HG3': 0.0440, 'SD': -0.2737, 'CE': -0.0536, 'HE1': 0.0684, 'HE2': 0.0684, 'HE3': 0.0684, 'C': 0.5973, 'O': -0.5679},
    'PHE': {'N': -0.4157, 'H': 0.2719, 'CA': -0.0024, 'HA': 0.0978, 'CB': -0.0343, 'HB2': 0.0295, 'HB3': 0.0295, 'CG': 0.0118, 'CD1': -0.1256, 'HD1': 0.1330, 'CE1': -0.1704, 'HE1': 0.1430, 'CZ': -0.1072, 'HZ': 0.1297, 'CE2': -0.1704, 'HE2': 0.1430, 'CD2': -0.1256, 'HD2': 0.1330, 'C': 0.5973, 'O': -0.5679},
    'PRO': {'N': -0.2548, 'CD': 0.0192, 'HD2': 0.0391, 'HD3': 0.0391, 'CG': 0.0189, 'HG2': 0.0213, 'HG3': 0.0213, 'CB': -0.0070, 'HB2': 0.0253, 'HB3': 0.0253, 'CA': -0.0266, 'HA': 0.0641, 'C': 0.5896, 'O': -0.5748},
    'SER': {'N': -0.4157, 'H': 0.2719, 'CA': -0.0249, 'HA': 0.0843, 'CB': 0.2117, 'HB2': 0.0352, 'HB3': 0.0352, 'OG': -0.6546, 'HG': 0.4275, 'C': 0.5973, 'O': -0.5679},
    'THR': {'N': -0.4157, 'H': 0.2719, 'CA': -0.0389, 'HA': 0.1007, 'CB': 0.3654, 'HB': 0.0043, 'CG2': -0.2438, 'HG21': 0.0642, 'HG22': 0.0642, 'HG23': 0.0642, 'OG1': -0.6761, 'HG1': 0.4102, 'C': 0.5973, 'O': -0.5679},
    'TRP': {'N': -0.4157, 'H': 0.2719, 'CA': -0.0275, 'HA': 0.1123, 'CB': -0.0050, 'HB2': 0.0339, 'HB3': 0.0339, 'CG': -0.1415, 'CD1': -0.1638, 'HD1': 0.2062, 'NE1': -0.3418, 'HE1': 0.3412, 'CE2': 0.1380, 'CZ2': -0.2601, 'HZ2': 0.1572, 'CH2': -0.1134, 'HH2': 0.1417, 'CZ3': -0.1972, 'HZ3': 0.1447, 'CE3': -0.2387, 'HE3': 0.1700, 'CD2': 0.1243, 'C': 0.5973, 'O': -0.5679},
    'TYR': {'N': -0.4157, 'H': 0.2719, 'CA': -0.0014, 'HA': 0.0876, 'CB': -0.0152, 'HB2': 0.0295, 'HB3': 0.0295, 'CG': -0.0011, 'CD1': -0.1906, 'HD1': 0.1699, 'CE1': -0.2341, 'HE1': 0.1656, 'CZ': 0.3226, 'OH': -0.5579, 'HH': 0.3992, 'CE2': -0.2341, 'HE2': 0.1656, 'CD2': -0.1906, 'HD2': 0.1699, 'C': 0.5973, 'O': -0.5679},
    'VAL': {'N': -0.4157, 'H': 0.2719, 'CA': -0.0875, 'HA': 0.0969, 'CB': 0.2985, 'HB': -0.0297, 'CG1': -0.3192, 'HG11': 0.0791, 'HG12': 0.0791, 'HG13': 0.0791, 'CG2': -0.3192, 'HG21': 0.0791, 'HG22': 0.0791, 'HG23': 0.0791, 'C': 0.5973, 'O': -0.5679},
}

# Build united-atom charges (fold implicit H charges cleanly onto parent heavy atom for heavy-atom PDBs)
def _build_united_atom_charges():
    united = {}
    for rname, tbl in AMINO_ACID_CHARGES.items():
        heavy = {k: v for k, v in tbl.items() if not k.startswith('H')}
        # Map each H atom name to its parent heavy atom in standard IUPAC PDB naming
        for k, v in tbl.items():
            if not k.startswith('H'):
                continue
            if k == 'H':
                parent = 'N'
            elif k in ('HA', 'HA2', 'HA3'):
                parent = 'CA'
            elif k.startswith('HB'):
                parent = 'CB'
            elif k == 'HG' and 'SG' in heavy:
                parent = 'SG'
            elif k == 'HG' and 'OG' in heavy:
                parent = 'OG'
            elif k == 'HG1' and 'OG1' in heavy:
                parent = 'OG1'
            elif k.startswith('HG1') and 'CG1' in heavy:
                parent = 'CG1'
            elif k.startswith('HG2') and 'CG2' in heavy:
                parent = 'CG2'
            elif k.startswith('HG') and 'CG' in heavy:
                parent = 'CG'
            elif k.startswith('HD1') and 'ND1' in heavy:
                parent = 'ND1'
            elif k.startswith('HD1') and 'CD1' in heavy:
                parent = 'CD1'
            elif k.startswith('HD2') and 'ND2' in heavy:
                parent = 'ND2'
            elif k.startswith('HD2') and 'CD2' in heavy:
                parent = 'CD2'
            elif k.startswith('HD') and 'CD' in heavy:
                parent = 'CD'
            elif k == 'HE' and 'NE' in heavy:
                parent = 'NE'
            elif k == 'HE1' and 'NE1' in heavy:
                parent = 'NE1'
            elif k.startswith('HE1') and 'CE1' in heavy:
                parent = 'CE1'
            elif k.startswith('HE2') and 'NE2' in heavy:
                parent = 'NE2'
            elif k.startswith('HE2') and 'CE2' in heavy:
                parent = 'CE2'
            elif k.startswith('HE3') and 'CE3' in heavy:
                parent = 'CE3'
            elif k.startswith('HE') and 'CE' in heavy:
                parent = 'CE'
            elif k.startswith('HZ') and 'NZ' in heavy:
                parent = 'NZ'
            elif k.startswith('HZ2') and 'CZ2' in heavy:
                parent = 'CZ2'
            elif k.startswith('HZ3') and 'CZ3' in heavy:
                parent = 'CZ3'
            elif k.startswith('HZ') and 'CZ' in heavy:
                parent = 'CZ'
            elif k.startswith('HH1') and 'NH1' in heavy:
                parent = 'NH1'
            elif k.startswith('HH2') and 'NH2' in heavy:
                parent = 'NH2'
            elif k == 'HH2' and 'CH2' in heavy:
                parent = 'CH2'
            elif k == 'HH' and 'OH' in heavy:
                parent = 'OH'
            else:
                parent = None
            if parent and parent in heavy:
                heavy[parent] += v
        united[rname] = heavy
    return united

UNITED_ATOM_CHARGES = _build_united_atom_charges()

# Nature / NPG-harmonious diverging energy colormap (NPG Teal <-> Pure Paper <-> NPG Red)
_ENERGY_CMAP_LIGHT = LinearSegmentedColormap.from_list(
    'pandamap_npg_energy_light',
    [
        (0.00, '#007360'),
        (0.22, '#00A087'),
        (0.38, '#B8E5DD'),
        (0.46, '#FFFFFF'),
        (0.54, '#FFFFFF'),
        (0.62, '#F9C7BF'),
        (0.78, '#E64B35'),
        (1.00, '#B02A18'),
    ],
)
_ENERGY_CMAP_DARK = LinearSegmentedColormap.from_list(
    'pandamap_npg_energy_dark',
    [
        (0.00, '#2DD4BF'),
        (0.22, '#00A087'),
        (0.38, '#103B36'),
        (0.46, '#12151A'),
        (0.54, '#12151A'),
        (0.62, '#421E1A'),
        (0.78, '#E64B35'),
        (1.00, '#F87171'),
    ],
)

# Exact Nature Portfolio (NPG) approved palette from Nature Figure Skill
_TERM_COLORS_LIGHT = {
    'hbond':       '#00A087',   # NPG Teal
    'vdw':         '#3C5488',   # NPG Navy
    'hydrophobic': '#4DBBD5',   # NPG Blue
    'elec':        '#F39B7F',   # NPG Orange / Coral
    'repulsive':   '#E64B35',   # NPG Red
}
_TERM_COLORS_DARK = {
    'hbond':       '#00C4A5',
    'vdw':         '#5C78B8',
    'hydrophobic': '#4DBBD5',
    'elec':        '#F39B7F',
    'repulsive':   '#E64B35',
}

# Nature journal rcParams (global Arial/Helvetica + crisp thin axes)
NATURE_RC = {
    **NATURE_FONT_RC,
    'axes.linewidth': 0.6,
    'xtick.major.width': 0.55,
    'ytick.major.width': 0.55,
    'xtick.major.size': 2.5,
    'ytick.major.size': 2.5,
}


# ---------------------------------------------------------------------------
# Gasteiger Ligand Charge Equilibration & AMBER Protein Charges
# ---------------------------------------------------------------------------

def _gasteiger_ligand_charges(lig_atoms, bonds, n_iter=6, damping=0.5, ligand_charges=None):
    """
    Iterative Gasteiger-Marsili partial charges.

    Preserves explicit PDBQT partial charges if present.  Otherwise seeds
    equilibration from perceived formal charges (``ligand_charges`` or
    ``atom._pandamap_perceived`` / ``atom._pandamap_charge``, e.g. ``+1`` on
    protonated amines ``NH2+`` and ``-1`` on carboxylate ``O-``) so total net
    formal charge is conserved and salt-bridge electrostatics are accurate.
    Neutral ligands produce identical charges to zero-seeded Gasteiger.
    """
    n = len(lig_atoms)
    # Check if atoms already carry PDBQT partial charges (e.g. stored by structure_io)
    pre = np.array([float(getattr(a, 'partial_charge', 0.0) or 0.0) for a in lig_atoms], dtype=float)
    if np.any(np.abs(pre) > 1e-4):
        return pre

    els = [_element(a) for a in lig_atoms]
    charges = np.zeros(n, dtype=float)
    for i, a in enumerate(lig_atoms):
        info = (ligand_charges.get(id(a)) if ligand_charges else None) or getattr(a, '_pandamap_perceived', None)
        if info and info.get('charge', 0) != 0:
            charges[i] = float(info['charge'])
        else:
            fchg = int(getattr(a, '_pandamap_charge', 0) or 0)
            if fchg != 0:
                charges[i] = float(fchg)
    has_formal = bool(np.any(np.abs(charges) > 1e-6))

    for it in range(n_iter):
        chi = np.empty(n, dtype=float)
        for i, el in enumerate(els):
            a_p, b_p, c_p = GASTEIGER_PARAMS.get(el, GASTEIGER_PARAMS['C'])
            q = charges[i]
            val = a_p + b_p * q + c_p * q * q
            chi[i] = max(0.5, val) if has_formal else val
        dq = np.zeros(n, dtype=float)
        f = damping ** (it + 1)
        for i, j in bonds:
            diff = chi[j] - chi[i]
            step = f * diff / (abs(chi[i]) + abs(chi[j]) + 1e-10)
            # Electrons (negative charge) flow toward higher electronegativity
            dq[i] += step
            dq[j] -= step
        charges += dq
    return charges


def _protein_atom_charges(prot_atoms):
    """Assign AMBER ff14SB charges (united-atom neutralized if structure lacks H)."""
    has_h = any(_element(a) == 'H' for a in prot_atoms)
    table = AMINO_ACID_CHARGES if has_h else UNITED_ATOM_CHARGES
    default_q = {'H': 0.1, 'C': 0.0, 'N': -0.25, 'O': -0.35, 'S': -0.15, 'P': 0.3,
                 'ZN': 1.2, 'MG': 1.2, 'CA': 1.2, 'FE': 1.2}
    qs = np.empty(len(prot_atoms), dtype=float)
    for i, a in enumerate(prot_atoms):
        rname = a.get_parent().resname.strip().upper()
        aname = a.get_name().strip().upper()
        rtbl = table.get(rname)
        if rtbl and aname in rtbl:
            qs[i] = rtbl[aname]
        else:
            qs[i] = default_q.get(_element(a), 0.0)
    return qs


# ---------------------------------------------------------------------------
# Exact Additive Physics-Based Energy Attribution Engine
# ---------------------------------------------------------------------------

def attribute_energies(
    mapper,
    cutoff=6.0,
    w_vdw=0.18,
    w_elec=0.14,
    w_hbond=1.50,
    w_hydro=1.80,
):
    """
    Compute exact additive atom- and residue-level energy attribution (kcal/mol)
    integrating AtomDockExplain's force-field decomposition with PandaMap's
    hydrogen-bond & interaction detection.

    Guarantees exact additivity:
      ``total_energy == sum(atom['total']) == sum(res['total']) == sum(pair['total'])``
    """
    if not getattr(mapper, 'interactions', None):
        mapper.detect_interactions()

    lig_atoms = [a for a in mapper.ligand_atoms if _element(a) != 'H'] or list(mapper.ligand_atoms)
    prot_atoms = [a for a in mapper.protein_atoms if _element(a) != 'H']
    if not lig_atoms or not prot_atoms:
        raise ValueError("Energy attribution requires both ligand and protein heavy atoms.")

    n_lig = len(lig_atoms)
    n_prot = len(prot_atoms)
    lig_xyz = np.array([a.coord for a in lig_atoms], dtype=float)
    prot_xyz = np.array([a.coord for a in prot_atoms], dtype=float)
    lig_els = [_element(a) for a in lig_atoms]
    prot_els = [_element(a) for a in prot_atoms]

    bonds = find_bonds(lig_atoms)
    lig_chgs = getattr(mapper, 'ligand_charges', None)
    lig_q = _gasteiger_ligand_charges(lig_atoms, bonds, ligand_charges=lig_chgs)
    prot_q = _protein_atom_charges(prot_atoms)

    # Index PandaMap's detected H-bonds and covalent bonds
    lig_id_map = {id(a): i for i, a in enumerate(lig_atoms)}
    prot_id_map = {id(a): j for j, a in enumerate(prot_atoms)}
    hbond_pairs = {}
    for hb in mapper.interactions.get('hydrogen_bonds', ()):
        la, pa = hb.get('ligand_atom'), hb.get('protein_atom')
        if la is None or pa is None:
            continue
        li = lig_id_map.get(id(la))
        pj = prot_id_map.get(id(pa))
        if li is not None and pj is not None:
            ang = hb.get('angle') if hb.get('angle_source') == 'explicit_H' else None
            hbond_pairs[(li, pj)] = ang

    covalent_pairs = set()
    for cv in mapper.interactions.get('covalent', ()):
        la, pa = cv.get('ligand_atom'), cv.get('protein_atom')
        if la is not None and pa is not None:
            li, pj = lig_id_map.get(id(la)), prot_id_map.get(id(pa))
            if li is not None and pj is not None:
                covalent_pairs.add((li, pj))

    # Fast spatial pre-filter to protein atoms within cutoff of ligand bounding box
    lo = lig_xyz.min(axis=0) - cutoff
    hi = lig_xyz.max(axis=0) + cutoff
    near_p = np.where(np.all((prot_xyz >= lo) & (prot_xyz <= hi), axis=1))[0]

    multi_chain = len({prot_atoms[j].get_parent().get_parent().id for j in near_p}) > 1

    # Accumulators (exact additive accounting!)
    atom_terms = [{'vdw': 0.0, 'elec': 0.0, 'hbond': 0.0, 'hydrophobic': 0.0, 'total': 0.0, 'n_contacts': 0}
                  for _ in range(n_lig)]
    res_terms = {}
    pair_matrix = {}   # (li, res_key) -> {vdw, elec, hbond, hydrophobic, total, min_dist}

    # Pre-unpack LJ params for fast inner loop
    lig_lj = [LJ_PARAMS.get(el, DEFAULT_LJ) for el in lig_els]
    prot_lj = [LJ_PARAMS.get(el, DEFAULT_LJ) for el in prot_els]

    for li in range(n_lig):
        r_i, eps_i = lig_lj[li]
        q_i = lig_q[li]
        el_i = lig_els[li]
        diffs = prot_xyz[near_p] - lig_xyz[li][None, :]
        dists = np.linalg.norm(diffs, axis=1)
        hits = np.where(dists <= cutoff)[0]
        for h in hits:
            pj = int(near_p[h])
            r = max(float(dists[h]), 0.5)
            r_j, eps_j = prot_lj[pj]
            q_j = prot_q[pj]
            el_j = prot_els[pj]

            # 1. AMBER Lennard-Jones 12-6 with true R_min = R_i + R_j
            #    V(r) = eps_ij * [(R_min/r)^12 - 2*(R_min/r)^6]
            #    Polar H-bond pairs naturally approach 2.6-3.0 Å -> soften their R_min slightly;
            #    covalently bonded pairs are excluded from non-bonded steric clash penalties.
            is_hb = (li, pj) in hbond_pairs
            if (li, pj) in covalent_pairs:
                e_vdw = 0.0
            else:
                r_min = r_i + r_j
                if is_hb or (el_i in ('N', 'O') and el_j in ('N', 'O') and r < 3.2):
                    r_min *= 0.84
                eps_ij = math.sqrt(eps_i * eps_j)
                sr = r_min / r
                sr6 = sr ** 6
                v_lj = eps_ij * (sr6 * sr6 - 2.0 * sr6)
                v_lj = max(-2.5, min(14.0, v_lj))
                e_vdw = w_vdw * v_lj

            # 2. Distance-dependent Coulomb electrostatics: k_e * q_i * q_j / (4 * r^2)
            v_el = COULOMB_CONSTANT * q_i * q_j / (DIELECTRIC_SCALE * r * r)
            v_el = max(-8.0, min(8.0, v_el))
            e_elec = w_elec * v_el

            # 3. Gaussian directional H-bond potential (AtomDockExplain formula)
            e_hb = 0.0
            if is_hb:
                ang = hbond_pairs[(li, pj)]
                r_term = math.exp(-((r - 2.85) ** 2) / (2.0 * 0.50 ** 2))
                if ang is not None and ang > 0:
                    a_term = max(0.0, math.cos(math.pi - math.radians(ang))) ** 2
                else:
                    a_term = 1.0
                e_hb = w_hbond * (-0.70) * r_term * a_term

            # 4. Linear hydrophobic contact energy (AtomDockExplain formula: C-C <= 4.5 Å)
            e_hyd = 0.0
            if el_i == 'C' and el_j == 'C' and r <= 4.5:
                e_hyd = w_hydro * (-0.07) * (1.0 - r / 4.5)

            e_tot = e_vdw + e_elec + e_hb + e_hyd

            # Accumulate atom
            at = atom_terms[li]
            at['vdw'] += e_vdw
            at['elec'] += e_elec
            at['hbond'] += e_hb
            at['hydrophobic'] += e_hyd
            at['total'] += e_tot
            at['n_contacts'] += 1

            # Accumulate residue
            res = prot_atoms[pj].get_parent()
            rkey = residue_label(res, multi_chain)
            if rkey not in res_terms:
                res_terms[rkey] = {
                    'label': rkey, 'res': res,
                    'vdw': 0.0, 'elec': 0.0, 'hbond': 0.0, 'hydrophobic': 0.0,
                    'total': 0.0, 'n_contacts': 0, 'min_dist': r,
                }
            rt = res_terms[rkey]
            rt['vdw'] += e_vdw
            rt['elec'] += e_elec
            rt['hbond'] += e_hb
            rt['hydrophobic'] += e_hyd
            rt['total'] += e_tot
            rt['n_contacts'] += 1
            if r < rt['min_dist']:
                rt['min_dist'] = r

            # Accumulate (ligand atom, protein residue) exact pairwise cell
            pkey = (li, rkey)
            if pkey not in pair_matrix:
                pair_matrix[pkey] = {
                    'vdw': 0.0, 'elec': 0.0, 'hbond': 0.0, 'hydrophobic': 0.0,
                    'total': 0.0, 'min_dist': r,
                }
            pm = pair_matrix[pkey]
            pm['vdw'] += e_vdw
            pm['elec'] += e_elec
            pm['hbond'] += e_hb
            pm['hydrophobic'] += e_hyd
            pm['total'] += e_tot
            if r < pm['min_dist']:
                pm['min_dist'] = r

    atoms_out = []
    for i, a in enumerate(lig_atoms):
        rec = dict(atom_terms[i])
        rec['index'] = i
        rec['name'] = a.get_name().strip()
        rec['element'] = lig_els[i]
        rec['charge'] = float(lig_q[i])
        atoms_out.append(rec)

    residues_out = sorted(res_terms.values(), key=lambda r: r['total'])
    totals = {
        'vdw':         sum(a['vdw'] for a in atoms_out),
        'elec':        sum(a['elec'] for a in atoms_out),
        'hbond':       sum(a['hbond'] for a in atoms_out),
        'hydrophobic': sum(a['hydrophobic'] for a in atoms_out),
        'total':       sum(a['total'] for a in atoms_out),
    }
    return {
        'totals': totals,
        'atoms': atoms_out,
        'residues': residues_out,
        'pair_matrix': pair_matrix,
        'lig_atoms': lig_atoms,
        'bonds': bonds,
    }


# ---------------------------------------------------------------------------
# Panel a: Continuous 2D Quantum-Style Atomic Energy Attribution Field
# ---------------------------------------------------------------------------

def _draw_2d_energy_field(ax, mapper, attr, c, dark=False):
    """
    Draw crisp skeletal 2D ligand over a smooth continuous Gaussian atomic-energy
    contour field using Nature Helvetica typography and NPG colors.
    """
    paper = '#12151A' if dark else '#FFFFFF'
    ink = '#E5E7EB' if dark else '#222222'
    charcoal = '#B0B8C4' if dark else '#424242'
    cmap = _ENERGY_CMAP_DARK if dark else _ENERGY_CMAP_LIGHT
    neg_ink = '#2DD4BF' if dark else '#007360'
    pos_ink = '#F87171' if dark else '#C93320'

    ax.set_facecolor(paper)
    lig_atoms = attr['lig_atoms']
    drawing = ligand_drawing(lig_atoms)
    layout = drawing['layout']
    xy = np.asarray(drawing['pts'], dtype=float)
    bonds = layout['bonds']
    if len(xy) >= 2:
        ctr = xy.mean(axis=0)
        rel = xy - ctr
        _, _, vt = np.linalg.svd(rel, full_matrices=False)
        xy = rel @ vt.T
        if np.ptp(xy[:, 0]) < np.ptp(xy[:, 1]):
            xy = xy[:, ::-1]

    draw_map = {id(a): idx for idx, a in enumerate(drawing['heavy'])}
    atom_xy = np.zeros((len(lig_atoms), 2), dtype=float)
    for i, a in enumerate(lig_atoms):
        di = draw_map.get(id(a))
        atom_xy[i] = xy[di] if di is not None else xy[min(i, len(xy) - 1)]

    energies = np.array([a['total'] for a in attr['atoms']], dtype=float)
    bl = float(np.median([np.linalg.norm(xy[i] - xy[j]) for i, j in bonds])) if bonds else 1.45
    bl = max(0.4, bl)

    pad_x = max(bl * 2.1, 0.22 * float(np.ptp(atom_xy[:, 0])))
    pad_y = max(bl * 2.0, 0.28 * float(np.ptp(atom_xy[:, 1])))
    x0, x1 = float(atom_xy[:, 0].min()) - pad_x, float(atom_xy[:, 0].max()) + pad_x
    y0, y1 = float(atom_xy[:, 1].min()) - pad_y * 1.18, float(atom_xy[:, 1].max()) + pad_y
    xs_span, ys_span = x1 - x0, y1 - y0
    if xs_span / max(1e-6, ys_span) < 1.32:
        add = 0.5 * (ys_span * 1.32 - xs_span)
        x0 -= add
        x1 += add
    elif xs_span / max(1e-6, ys_span) > 1.65:
        add = 0.5 * (xs_span / 1.65 - ys_span)
        y0 -= add
        y1 += add

    nx, ny = 240, 180
    gx = np.linspace(x0, x1, nx)
    gy = np.linspace(y0, y1, ny)
    XX, YY = np.meshgrid(gx, gy)
    sigma = bl * 0.70
    field = np.zeros_like(XX)
    inv_2s2 = 1.0 / (2.0 * sigma * sigma)
    for i in range(len(lig_atoms)):
        d2 = (XX - atom_xy[i, 0]) ** 2 + (YY - atom_xy[i, 1]) ** 2
        field += energies[i] * np.exp(-d2 * inv_2s2)

    v_abs = max(0.45, float(np.percentile(np.abs(field), 99.5)))
    norm = TwoSlopeNorm(vmin=-v_abs, vcenter=0.0, vmax=v_abs)
    dead = v_abs * 0.085
    neg_fill = np.linspace(-v_abs, -dead, 14)
    pos_fill = np.linspace(dead, v_abs, 14)
    ax.contourf(XX, YY, field, levels=neg_fill, cmap=cmap, norm=norm, extend='min', alpha=0.84, zorder=1)
    ax.contourf(XX, YY, field, levels=pos_fill, cmap=cmap, norm=norm, extend='max', alpha=0.84, zorder=1)

    step = max(0.15, round(v_abs / 4.2, 2))
    pos_lvls = np.arange(max(dead * 1.15, step), v_abs * 1.01, step)
    neg_lvls = -pos_lvls[::-1]
    if len(neg_lvls) and float(field.min()) < neg_lvls[-1]:
        ax.contour(XX, YY, field, levels=neg_lvls, colors=neg_ink, linewidths=0.40, alpha=0.50, zorder=2)
    if len(pos_lvls) and float(field.max()) > pos_lvls[0]:
        ax.contour(XX, YY, field, levels=pos_lvls, colors=pos_ink, linewidths=0.45, linestyles='--', alpha=0.65, zorder=2)

    doubles = layout.get('double', set())
    rings = layout.get('rings', [])
    halo_col = paper

    for i, j in bonds:
        p, q = xy[i], xy[j]
        is_dbl = (i, j) in doubles or (j, i) in doubles
        seg = q - p
        slen = float(np.linalg.norm(seg)) + 1e-6
        perp = np.array([-seg[1], seg[0]]) / slen
        if is_dbl:
            off = bl * 0.095 * perp
            for sgn in (-1.0, 1.0):
                ax.plot([p[0] + sgn * off[0], q[0] + sgn * off[0]],
                        [p[1] + sgn * off[1], q[1] + sgn * off[1]],
                        color=halo_col, lw=2.0, solid_capstyle='round', alpha=0.75, zorder=4)
                ax.plot([p[0] + sgn * off[0], q[0] + sgn * off[0]],
                        [p[1] + sgn * off[1], q[1] + sgn * off[1]],
                        color=ink, lw=0.95, solid_capstyle='round', zorder=5)
        else:
            ax.plot([p[0], q[0]], [p[1], q[1]], color=halo_col, lw=2.4,
                    solid_capstyle='round', alpha=0.75, zorder=4)
            ax.plot([p[0], q[0]], [p[1], q[1]], color=ink, lw=1.20,
                    solid_capstyle='round', zorder=5)

    for r in rings:
        pts_r = xy[list(r)]
        mid = pts_r.mean(axis=0)
        rad = float(np.linalg.norm(pts_r - mid, axis=1).mean()) * 0.52
        if rad > bl * 0.2:
            ax.add_patch(Circle(mid, rad, fill=False, ec=ink, lw=0.60, ls=':', alpha=0.52, zorder=5))

    for i, a in enumerate(drawing['heavy']):
        el = _element(a)
        lbl, is_chg = atom_display_label(a, fmt='mpl')
        if el != 'C' or is_chg:
            col = {'O': '#E64B35', 'N': '#3C5488' if not dark else '#4DBBD5',
                   'S': '#B45309', 'P': '#C2410C'}.get(el, ink)
            if is_chg:
                ax.text(xy[i, 0], xy[i, 1], lbl, ha='center', va='center',
                        fontsize=5.6, fontweight='bold', color=col, zorder=7,
                        bbox=dict(boxstyle='round,pad=0.12', fc=paper, ec='none', alpha=0.92))
            else:
                ax.scatter([xy[i, 0]], [xy[i, 1]], s=52, fc=paper, ec='none', alpha=0.92, zorder=6)
                ax.text(xy[i, 0], xy[i, 1], lbl, ha='center', va='center',
                        fontsize=6.2, fontweight='bold', color=col, zorder=7)

    ranked = sorted(range(len(lig_atoms)), key=lambda idx: -abs(energies[idx]))
    picks = []
    for idx in ranked:
        if abs(energies[idx]) < 0.26 and len(picks) >= 4:
            break
        picks.append(idx)
        if len(picks) >= 6:
            break

    ctr_xy = atom_xy.mean(axis=0)
    placed_lbl = []
    span_x_cur = x1 - x0
    span_y_cur = y1 - y0
    lbl_w = span_x_cur * 0.165
    lbl_h = span_y_cur * 0.078
    cb_top_y = y0 + span_y_cur * 0.125

    for idx in picks:
        e_val = energies[idx]
        p = atom_xy[idx]
        v = p - ctr_xy
        vn = float(np.linalg.norm(v))
        v = v / vn if vn > 1e-4 else np.array([0.0, 1.0])
        chosen = None
        for rad_m in (1.00, 1.35, 1.72, 2.15, 2.55):
            for ang_off in (0.0, 0.42, -0.42, 0.85, -0.85, 1.30, -1.30, 1.85, -1.85, 2.45, -2.45, math.pi):
                ca, sa = math.cos(ang_off), math.sin(ang_off)
                rv = np.array([v[0] * ca - v[1] * sa, v[0] * sa + v[1] * ca])
                cand = p + rv * (bl * rad_m)
                if (cand[0] < x0 + lbl_w * 0.50 or cand[0] > x1 - lbl_w * 0.50
                        or cand[1] < cb_top_y + lbl_h * 0.50 or cand[1] > y1 - lbl_h * 0.55):
                    continue
                if np.any((np.abs(atom_xy[:, 0] - cand[0]) < lbl_w * 0.62)
                          & (np.abs(atom_xy[:, 1] - cand[1]) < lbl_h * 0.78)):
                    continue
                if any(abs(cand[0] - q[0]) < lbl_w * 1.05 and abs(cand[1] - q[1]) < lbl_h * 1.18
                       for q in placed_lbl):
                    continue
                chosen = cand
                break
            if chosen is not None:
                break
        if chosen is not None:
            placed_lbl.append(chosen)
            col_txt = neg_ink if e_val < 0 else pos_ink
            ax.plot([p[0], chosen[0]], [p[1], chosen[1]], color=col_txt, lw=0.45, alpha=0.55, zorder=6.5)
            aname = attr['atoms'][idx]['name']
            ax.text(
                chosen[0], chosen[1], f"{aname} {e_val:+.2f}",
                ha='center', va='center', fontsize=5.6, fontweight='bold', color=col_txt,
                bbox=dict(boxstyle='square,pad=0.10', fc=paper, ec='none', alpha=0.84),
                zorder=8,
            )

    # Compact Nature-scale colorbar (5.5 pt Helvetica)
    cb_w = (x1 - x0) * 0.44
    cb_x0 = 0.5 * (x0 + x1) - 0.5 * cb_w
    cb_y = y0 + (y1 - y0) * 0.070
    cb_h = (y1 - y0) * 0.028
    n_sw = 48
    sw_w = cb_w / n_sw
    for k in range(n_sw):
        ax.add_patch(Rectangle((cb_x0 + k * sw_w, cb_y), sw_w + 1e-4, cb_h,
                               fc=cmap(k / (n_sw - 1)), ec='none', zorder=8))
    ax.add_patch(Rectangle((cb_x0, cb_y), cb_w, cb_h, fill=False,
                           ec='#BDBDBD' if not dark else '#374151', lw=0.45, zorder=9))
    ax.text(cb_x0 - (x1 - x0) * 0.015, cb_y + 0.5 * cb_h, f"−{v_abs:.1f}", ha='right', va='center',
            fontsize=5.5, fontweight='bold', color=neg_ink, zorder=9)
    ax.text(cb_x0 + cb_w + (x1 - x0) * 0.015, cb_y + 0.5 * cb_h, f"+{v_abs:.1f}", ha='left', va='center',
            fontsize=5.5, fontweight='bold', color=pos_ink, zorder=9)
    ax.text(cb_x0 + 0.5 * cb_w, cb_y - (y1 - y0) * 0.018, 'Atomic energy density (kcal/mol)',
            ha='center', va='top', fontsize=5.5, color=charcoal, zorder=9)

    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect('equal')
    ax.set_anchor('W')
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    return v_abs


# ---------------------------------------------------------------------------
# Panel b: Nature-Grade Diverging Stacked Force-Field Residue Decomposition
# ---------------------------------------------------------------------------

def _draw_residue_waterfall(ax, attr, dark=False, max_res=13):
    paper = '#12151A' if dark else '#FFFFFF'
    ink = '#E5E7EB' if dark else '#424242'
    grid = '#242B35' if dark else '#EBEBEB'
    tcols = _TERM_COLORS_DARK if dark else _TERM_COLORS_LIGHT
    neg_ink = '#2DD4BF' if dark else '#007360'
    pos_ink = '#F87171' if dark else '#C93320'

    ax.set_facecolor(paper)
    all_res = attr['residues']
    neg_res = [r for r in all_res if r['total'] < -0.04]
    pos_res = [r for r in all_res if r['total'] > 0.06]
    pos_res.sort(key=lambda r: -r['total'])
    n_pos = min(3, len(pos_res))
    shown = neg_res[:max_res - n_pos] + pos_res[:n_pos][::-1]
    if not shown:
        shown = all_res[:max_res]

    n = len(shown)
    ys = np.arange(n)[::-1]
    bar_h = 0.62

    min_x, max_x = -0.3, 0.25
    for idx, r in enumerate(shown):
        y = ys[idx]
        neg_left = 0.0
        pos_right = 0.0
        for key in ('hbond', 'vdw', 'hydrophobic', 'elec'):
            val = r[key]
            if abs(val) < 1e-4:
                continue
            if val < 0:
                ax.barh(y, val, left=neg_left, height=bar_h,
                        color=tcols[key], edgecolor=paper, linewidth=0.35, zorder=3)
                neg_left += val
            else:
                ax.barh(y, val, left=pos_right, height=bar_h,
                        color=tcols['repulsive'] if key == 'vdw' else tcols[key],
                        edgecolor=paper, linewidth=0.35, zorder=3)
                pos_right += val
        min_x = min(min_x, neg_left)
        max_x = max(max_x, pos_right)

    span = max(1.0, max_x - min_x)
    x_lo = min_x - span * 0.08
    x_hi = max_x + span * 0.26
    ax.axvline(0.0, color=ink, lw=0.65, zorder=4)

    for idx, r in enumerate(shown):
        y = ys[idx]
        tot = r['total']
        txt_col = neg_ink if tot < 0 else pos_ink
        if r['vdw'] > 0.1 or r['elec'] > 0.1:
            ax.scatter([tot], [y], s=9, color='#111111' if not dark else '#FFFFFF', zorder=5)
        ax.text(x_hi - span * 0.02, y, f"{tot:+.2f}", ha='right', va='center',
                fontsize=5.8, fontweight='bold', color=txt_col, zorder=5)

    ax.set_xlim(x_lo, x_hi)
    y_bot = min(-0.7, n - 5.5) if n < 5 else -0.7
    ax.set_ylim(y_bot, n - 0.3)
    ax.set_yticks(ys)
    ax.set_yticklabels([r['label'] for r in shown], fontsize=5.8, color=ink)
    ax.set_xlabel('Interaction energy ΔE (kcal/mol)', fontsize=6.5, color=ink, labelpad=3)
    ax.tick_params(axis='x', colors=ink, labelsize=5.6)
    ax.tick_params(axis='y', length=0, pad=4)
    for sp in ('top', 'right', 'left'):
        ax.spines[sp].set_visible(False)
    ax.spines['bottom'].set_color(ink)
    ax.grid(axis='x', color=grid, lw=0.45)

    handles = [
        Patch(fc=tcols['hbond'], label='H-bond'),
        Patch(fc=tcols['vdw'], label='vdW (−)'),
        Patch(fc=tcols['hydrophobic'], label='Hydrophobic'),
        Patch(fc=tcols['elec'], label='Electrostatic'),
        Patch(fc=tcols['repulsive'], label='Steric (+)'),
    ]
    ax.legend(handles=handles, loc='lower left', bbox_to_anchor=(-0.02, -0.25),
              ncol=5, frameon=False, fontsize=5.4, handlelength=0.9, columnspacing=0.75, labelcolor=ink)
    return shown


# ---------------------------------------------------------------------------
# Panel c: Exact Additive Pairwise Atom × Residue Energy Matrix (E_ij)
# ---------------------------------------------------------------------------

def _draw_pairwise_matrix(ax, attr, shown_res, dark=False, max_atoms=16, max_rows=8):
    paper = '#12151A' if dark else '#FFFFFF'
    ink = '#E5E7EB' if dark else '#424242'
    grid = '#242B35' if dark else '#E6E6E6'
    cmap = _ENERGY_CMAP_DARK if dark else _ENERGY_CMAP_LIGHT
    neg_ink = '#2DD4BF' if dark else '#007360'
    pos_ink = '#F87171' if dark else '#C93320'

    ax.set_facecolor(paper)
    res_rows = sorted(attr['residues'], key=lambda r: -abs(r['total']))[:max_rows]
    res_rows.sort(key=lambda r: r['total'])
    atom_cols = sorted(attr['atoms'], key=lambda a: -abs(a['total']))[:max_atoms]
    atom_cols.sort(key=lambda a: a['total'])

    nr, nc = len(res_rows), len(atom_cols)
    mat = np.zeros((nr, nc), dtype=float)
    pm = attr['pair_matrix']
    for r_i, r in enumerate(res_rows):
        rk = r['label']
        for c_i, a in enumerate(atom_cols):
            cell = pm.get((a['index'], rk))
            if cell is not None:
                mat[r_i, c_i] = cell['total']

    v_abs = max(0.35, float(np.percentile(np.abs(mat), 99.0))) if mat.size else 1.0
    norm = TwoSlopeNorm(vmin=-v_abs, vcenter=0.0, vmax=v_abs)

    for r_i in range(nr):
        y = nr - 1 - r_i
        for c_i in range(nc):
            val = mat[r_i, c_i]
            if abs(val) < 0.03:
                ax.scatter([c_i], [y], s=2.2, color=grid, zorder=1)
                continue
            fc = cmap(norm(val))
            ax.add_patch(Rectangle((c_i - 0.44, y - 0.42), 0.88, 0.84,
                                   fc=fc, ec=paper, lw=0.5, zorder=2))
            if abs(val) >= max(0.08, v_abs * 0.14):
                strong = abs(val) >= v_abs * 0.56
                tcol = ('#FFFFFF' if not dark else '#090D12') if strong else ink
                ax.text(c_i, y, f"{val:+.2f}", ha='center', va='center',
                        fontsize=5.2, fontweight='bold' if strong else 'normal',
                        color=tcol, zorder=3)

    ax.axvline(nc - 0.35, color=grid, lw=0.6, zorder=3)
    for r_i, r in enumerate(res_rows):
        y = nr - 1 - r_i
        tot = r['total']
        col = neg_ink if tot < 0 else pos_ink
        ax.text(nc + 0.15, y, f"{tot:+.2f}", ha='left', va='center',
                fontsize=5.8, fontweight='bold', color=col, zorder=4)
    ax.text(nc + 0.15, nr - 0.25, 'Σ res', ha='left', va='bottom',
            fontsize=5.5, fontweight='bold', color=ink)

    ax.set_xlim(-0.6, nc + 1.05)
    ax.set_ylim(-0.55, nr - 0.35)
    ax.set_yticks(np.arange(nr)[::-1])
    ax.set_yticklabels([r['label'] for r in res_rows], fontsize=5.8, color=ink)
    ax.set_xticks(np.arange(nc))
    ax.set_xticklabels([f"{a['name']}\n({a['total']:+.2f})" for a in atom_cols],
                       fontsize=5.4, color=ink)
    c_map_el = {'O': '#E64B35', 'N': '#3C5488' if not dark else '#4DBBD5',
                'S': '#B45309', 'P': '#C2410C'}
    for lbl_obj, a in zip(ax.get_xticklabels(), atom_cols):
        if a['element'] in c_map_el:
            lbl_obj.set_color(c_map_el[a['element']])
            lbl_obj.set_fontweight('bold')
    ax.tick_params(length=0, pad=3)
    for sp in ('top', 'right', 'left', 'bottom'):
        ax.spines[sp].set_visible(False)
    ax.set_xlabel('Top contributing ligand atoms (total atomic ΔE, kcal/mol)',
                  fontsize=6.5, color=ink, labelpad=3)


# ---------------------------------------------------------------------------
# Main Public Renderer: draw_energy_attribution (Nature 183 mm Double-Column)
# ---------------------------------------------------------------------------

def draw_energy_attribution(
    mapper,
    output_file='energy_attribution.png',
    figsize=(7.20, 4.95),
    dpi=300,
    title=None,
    theme=None,
    interactive=True,
):
    """
    Render PandaMap's Nature-grade (183 mm double-column, Helvetica 5–8 pt,
    NPG palette) 3-panel Atomic Energy Attribution figure powered by
    AtomDockExplain's additive force-field engine.
    """
    c = colours(theme)
    paper = c['paper']
    dark = paper.lower() in ('#16181b', '#111111', '#000000', 'black')
    if dark:
        paper = '#12151A'
    ink = '#E5E7EB' if dark else '#222222'
    charcoal = '#94A3B8' if dark else '#424242'
    rule = '#242B35' if dark else '#D9D9D9'

    attr = attribute_energies(mapper)
    tot = attr['totals']

    with plt.rc_context(NATURE_RC):
        fig = plt.figure(figsize=figsize, facecolor=paper)
        gs = fig.add_gridspec(
            2, 2,
            width_ratios=[1.15, 1.0],
            height_ratios=[1.26, 1.0],
            wspace=0.22, hspace=0.40,
            left=0.092, right=0.955, top=0.858, bottom=0.105,
        )
        ax_a = fig.add_subplot(gs[0, 0])
        ax_b = fig.add_subplot(gs[0, 1])
        ax_c = fig.add_subplot(gs[1, :])

        _draw_2d_energy_field(ax_a, mapper, attr, c, dark=dark)
        _draw_residue_waterfall(ax_b, attr, dark=dark, max_res=13)
        _draw_pairwise_matrix(ax_c, attr, [], dark=dark, max_atoms=16, max_rows=8)

        # Nature panel labels: 8 pt bold lowercase upright + subordinate 6.8 pt regular subtitle!
        fig.canvas.draw()
        for ax_p, letter, desc in (
            (ax_a, 'a', '2D atomic energy attribution field'),
            (ax_b, 'b', 'Residue force-field decomposition'),
            (ax_c, 'c', 'Pairwise atom × residue energy matrix (kcal/mol)'),
        ):
            bb = ax_p.get_position()
            y_lbl = bb.y1 + 0.014
            fig.text(bb.x0, y_lbl, letter, fontsize=8.0, fontweight='bold',
                     color=ink, ha='left', va='bottom')
            fig.text(bb.x0 + 0.018, y_lbl, desc, fontsize=6.8, fontweight='normal',
                     color=charcoal, ha='left', va='bottom')

        # Compact Nature-grade metadata line (7 pt bold title + 6 pt quantitative summary, no giant banner)
        main_title = title or default_title(mapper, 'Atomic energy attribution')
        fig.text(0.092, 0.955, main_title, fontsize=7.5, fontweight='bold', color=ink, va='center')
        net_q = sum(info['charge'] for info in (getattr(mapper, 'ligand_charges', None) or {}).values())
        q_tag = f" (net {net_q:+d})" if net_q != 0 else ""
        fig.text(
            0.092, 0.928,
            f"ΔE = {tot['total']:+.2f} kcal/mol  (vdW {tot['vdw']:+.2f}, H-bond {tot['hbond']:+.2f}, "
            f"hydrophobic {tot['hydrophobic']:+.2f}, electrostatic {tot['elec']:+.2f})  ·  "
            f"AMBER ff14SB + Gasteiger{q_tag}",
            fontsize=5.8, color=charcoal, va='center',
        )
        fig.add_artist(Line2D([0.092, 0.955], [0.910, 0.910], transform=fig.transFigure, color=rule, lw=0.55))

        os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)
        is_html_only = os.path.splitext(output_file)[1].lower() == '.html'
        if not is_html_only:
            fig.savefig(output_file, dpi=dpi, facecolor=paper)
            logger.info(f"Atomic energy attribution figure saved to {output_file}")
        plt.close(fig)

    if interactive or is_html_only:
        html_path = output_file if is_html_only else os.path.splitext(output_file)[0] + '.html'
        _write_energy_html(html_path, main_title, attr, dark)
    return output_file


def _write_energy_html(path, title, attr, dark):
    """Minimalist, zero-CDN offline HTML atomic & residue energy attribution report."""
    esc = lambda s: _html.escape(str(s), quote=True)
    paper = '#12151A' if dark else '#FFFFFF'
    card = '#171C24' if dark else '#F8FAFC'
    ink = '#F1F5F9' if dark else '#111827'
    muted = '#94A3B8' if dark else '#52606D'
    bdr = '#242B35' if dark else '#E2E8F0'
    neg_c = '#2DD4BF' if dark else '#0B5D63'
    pos_c = '#F87171' if dark else '#A82619'
    tot = attr['totals']

    def _fmt(v):
        col = neg_c if v < -0.005 else (pos_c if v > 0.005 else muted)
        return f'<span style="color:{col};font-weight:600">{v:+.3f}</span>'

    res_rows = ''.join(
        f"<tr><td><b>{esc(r['label'])}</b></td><td>{_fmt(r['total'])}</td>"
        f"<td>{r['vdw']:+.3f}</td><td>{r['hbond']:+.3f}</td>"
        f"<td>{r['hydrophobic']:+.3f}</td><td>{r['elec']:+.3f}</td><td>{r['min_dist']:.2f} Å</td></tr>"
        for r in attr['residues'][:25]
    )
    atom_rows = ''.join(
        f"<tr><td><b>{esc(a['name'])}</b> ({esc(a['element'])})</td><td>{a['charge']:+.2f}</td>"
        f"<td>{_fmt(a['total'])}</td><td>{a['vdw']:+.3f}</td><td>{a['hbond']:+.3f}</td>"
        f"<td>{a['hydrophobic']:+.3f}</td><td>{a['elec']:+.3f}</td></tr>"
        for a in sorted(attr['atoms'], key=lambda x: x['total'])
    )

    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{esc(title)}</title>
<style>
  body{{margin:0;background:{paper};color:{ink};font:13.5px/1.5 "Helvetica Neue",Helvetica,Arial,sans-serif}}
  main{{max-width:1080px;margin:0 auto;padding:28px 20px}}
  h1{{font-size:21px;margin:0 0 4px}}
  .sub{{color:{muted};font-size:13px;margin:0 0 20px}}
  .kpis{{display:grid;grid-template-columns:repeat(5,1fr);gap:10px;margin-bottom:24px}}
  .kpi{{background:{card};border:1px solid {bdr};border-radius:6px;padding:10px 12px}}
  .kpi span{{display:block;font-size:11px;color:{muted};text-transform:uppercase;letter-spacing:.04em}}
  .kpi b{{font-size:18px;font-variant-numeric:tabular-nums}}
  h2{{font-size:14px;margin:22px 0 8px;color:{ink};border-bottom:1px solid {bdr};padding-bottom:4px}}
  table{{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums}}
  th,td{{padding:6px 10px;border-bottom:1px solid {bdr};text-align:right;font-size:12.5px}}
  th:first-child,td:first-child{{text-align:left}}
  th{{color:{muted};font-weight:600}}
</style></head><body><main>
<h1>{esc(title)}</h1>
<p class="sub">Additive force-field attribution (AMBER ff14SB + Gasteiger · AtomDockExplain engine inside PandaMap). All energies in kcal/mol.</p>
<div class="kpis">
  <div class="kpi"><span>Total ΔE</span><b>{_fmt(tot['total'])}</b></div>
  <div class="kpi"><span>van der Waals</span><b>{tot['vdw']:+.2f}</b></div>
  <div class="kpi"><span>Hydrogen Bond</span><b>{tot['hbond']:+.2f}</b></div>
  <div class="kpi"><span>Hydrophobic</span><b>{tot['hydrophobic']:+.2f}</b></div>
  <div class="kpi"><span>Electrostatic</span><b>{tot['elec']:+.2f}</b></div>
</div>
<h2>Residue Energy Attribution (top 25)</h2>
<table><thead><tr><th>Residue</th><th>Total</th><th>vdW</th><th>H-bond</th><th>Hydrophobic</th><th>Electrostatic</th><th>Min dist</th></tr></thead>
<tbody>{res_rows}</tbody></table>
<h2>Ligand Atom Energy Attribution</h2>
<table><thead><tr><th>Atom</th><th>Charge</th><th>Total</th><th>vdW</th><th>H-bond</th><th>Hydrophobic</th><th>Electrostatic</th></tr></thead>
<tbody>{atom_rows}</tbody></table>
</main></body></html>"""
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(page)
    logger.info(f"Interactive atomic energy report saved to {path}")
    return path
