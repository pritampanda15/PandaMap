"""
RDKit depiction: the ligand drawn by RDKit, each contacting atom highlighted
in the colour of its strongest interaction and annotated with the residues
(one-letter code + number) it touches.  Ring contacts spread their residue
notes over the ring's atoms so they do not pile up.

Bond orders come from PandaMap's own perception of the 3D structure; pass
``smiles`` (for example from the PDB Chemical Component Dictionary) to take
them from a template instead.  Needs RDKit (``pip install rdkit``).
"""
import logging
from io import BytesIO

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb, to_rgba
from matplotlib.patches import Patch

from .diagram import INTERACTION_STYLE, _element
from .figure_parts import (colours, contact_list, default_title, ligand_drawing, one_letter,
                           save, type_colour)

logger = logging.getLogger(__name__)


def _molecule(drawing, smiles, charges=None):
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem
    RDLogger.DisableLog('rdApp.*')
    layout, xyz = drawing['layout'], drawing['xyz']
    aromatic = {frozenset((r[k], r[(k + 1) % len(r)])) for r in layout['aromatic']
                for k in range(len(r))}
    mol = Chem.RWMol()
    for atom in drawing['heavy']:
        try:
            mol.AddAtom(Chem.Atom(_element(atom).capitalize()))
        except Exception:
            mol.AddAtom(Chem.Atom('C'))
    for r in layout['aromatic']:
        for k in r:
            mol.GetAtomWithIdx(k).SetIsAromatic(True)
    for i, j in layout['bonds']:
        if frozenset((i, j)) in aromatic:
            order = Chem.BondType.AROMATIC
        elif np.linalg.norm(xyz[i] - xyz[j]) < 1.24:      # C#C 1.20 A, C#N 1.16 A
            order = Chem.BondType.TRIPLE                   # (ligand2d only knows double)
        elif (i, j) in layout['double'] or (j, i) in layout['double']:
            order = Chem.BondType.DOUBLE
        else:
            order = Chem.BondType.SINGLE
        mol.AddBond(i, j, order)
    mol = mol.GetMol()

    smiles_applied = False
    if smiles:
        try:
            mol = AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(smiles), mol)
            smiles_applied = True
        except Exception as error:            # template does not match the structure
            logger.warning("SMILES template not applied (%s); using perceived bond orders", error)

    # Apply perceived formal charges & explicit H counts (from PDB/mmCIF/SDF/MOL2,
    # explicit hydrogens, --protonate, or --charge) so RDKit renders e.g. H2N+ / O-
    # accurately even without --smiles.
    for idx, atom in enumerate(drawing['heavy']):
        info = (charges.get(id(atom)) if charges else None) or getattr(atom, '_pandamap_perceived', None)
        if not info or info.get('charge', 0) == 0:
            if smiles_applied and getattr(atom, '_pandamap_neutral_override', False):
                rd_atom = mol.GetAtomWithIdx(idx)
                rd_atom.SetFormalCharge(0)
            continue
        if smiles_applied and info.get('source') != 'override':
            continue
        rd_atom = mol.GetAtomWithIdx(idx)
        rd_atom.SetFormalCharge(int(info['charge']))
        rd_atom.SetNumExplicitHs(int(info.get('h_count', 0)))
        rd_atom.SetNoImplicit(True)

    try:
        Chem.SanitizeMol(mol)
    except Exception:                         # e.g. a charged atom PandaMap cannot see
        mol.UpdatePropertyCache(strict=False)
    AllChem.Compute2DCoords(mol)
    return mol


def draw_rdkit_depiction(mapper, output_file='rdkit_depiction.png', smiles=None, dpi=300,
                         title=None, theme=None):
    """
    RDKit depiction of an analysed mapper's ligand (see module docstring).
    Returns the path written.
    """
    try:
        from rdkit.Chem import Draw
        from rdkit.Chem.Draw import rdMolDraw2D
    except ImportError as error:
        raise ImportError("The RDKit depiction needs RDKit: pip install rdkit") from error
    c = colours(theme)
    drawing = ligand_drawing(mapper.ligand_atoms)
    contacts = contact_list(mapper, drawing)
    mol = _molecule(drawing, smiles or getattr(mapper, 'smiles', None),
                    charges=getattr(mapper, 'ligand_charges', None))

    highlight, notes = {}, {}
    for x in contacts:                        # strongest type first, so it wins the colour
        for k in x['ring'] or (x['i'],):
            highlight.setdefault(k, to_rgb(type_colour(c, x['type'])) + (0.55,))
    for x in contacts:
        res = x['residue']
        label = f"{one_letter(res.resname)}{res.id[1]}"
        if any(label in v for v in notes.values()):
            continue
        pool = list(x['ring']) or [x['i']]
        free = [k for k in pool if k not in notes] or pool
        notes.setdefault(free[0], []).append(label)
    for k, labels in notes.items():
        mol.GetAtomWithIdx(k).SetProp('atomNote', ' '.join(labels))

    width = int(min(3200, max(1200, 10.6 * dpi)))
    canvas = rdMolDraw2D.MolDraw2DCairo(width, int(width * 0.68))
    opts = canvas.drawOptions()
    paper = to_rgb(c['paper'])
    if np.dot(paper, (0.299, 0.587, 0.114)) < 0.5:
        rdMolDraw2D.SetDarkMode(opts)
    opts.setBackgroundColour(to_rgba(c['paper']))
    opts.setAnnotationColour(to_rgba(c['text']))
    opts.annotationFontScale = 0.6
    opts.bondLineWidth = max(2, width // 650)
    opts.padding = 0.08
    try:
        prepared = Draw.PrepareMolForDrawing(mol)
    except Exception:                         # unsanitised molecule: draw it as it is
        prepared = Draw.PrepareMolForDrawing(mol, kekulize=False)
    canvas.DrawMolecule(prepared, highlightAtoms=list(highlight), highlightAtomColors=highlight,
                        highlightBonds=[], highlightAtomRadii={k: 0.42 for k in highlight})
    canvas.FinishDrawing()
    img = plt.imread(BytesIO(canvas.GetDrawingText()), format='png')
    # crop the empty margin RDKit leaves around wide or tall molecules
    ink = np.where(np.abs(img[..., :3] - img[0, 0, :3]).max(axis=2) > 0.03)
    if ink[0].size:
        pad = width // 60
        img = img[max(ink[0].min() - pad, 0):ink[0].max() + pad,
                  max(ink[1].min() - pad, 0):ink[1].max() + pad]
    h, w = img.shape[:2]
    fig, ax = plt.subplots(figsize=(11, 11 * h / w + 1.5), facecolor=c['paper'])
    ax.imshow(img)
    ax.axis('off')
    used = [t for t in INTERACTION_STYLE if any(x['type'] == t for x in contacts)]
    handles = [Patch(fc=type_colour(c, t), alpha=0.55, label=INTERACTION_STYLE[t][0]) for t in used]
    note = None if contacts else 'No interactions detected'
    return save(fig, ax, output_file, dpi, title or default_title(mapper, 'Ligand contacts'),
                handles, c, note=note, ncol=5)
