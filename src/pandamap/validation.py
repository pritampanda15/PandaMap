"""
Validity checks for a detected interaction pattern (``--validate``).

These checks ask **"is this contact pattern trustworthy?"**, not "is this
molecule potent".  Nothing here predicts activity or affinity: a contact map
carries almost none of the terms that set binding free energy (desolvation,
conformational entropy, ligand strain, protonation, water displacement), and
activity depends further on selectivity, exposure and permeability.  What the
geometry and the experimental data *can* say is whether the pose is physically
sound and whether the atoms it rests on were actually resolved.

The checks:

* **Steric clashes** - ligand/protein heavy-atom pairs whose van der Waals
  spheres overlap.  An overlap over 0.4 Å is a clash (a modelling error, not an
  interaction); 0.2-0.4 Å is tight but seen in real structures.
* **Hydrogen-bond geometry** - how many hydrogen bonds were tested against a
  true D-H···A angle (explicit hydrogens) rather than a heavy-atom proxy.
* **Ligand order** (X-ray only) - occupancy, and the ligand's B-factors
  against those of the residues it contacts.  A ligand far less ordered than
  its own pocket is weak evidence.
* **Burial** - the fraction of the ligand's surface the protein buries.  A
  molecule lying on a flat patch is usually a crystallisation artefact or a
  secondary site.
* **Unsatisfied buried polar atoms** - buried ligand N/O with no polar
  partner.  Each one is a real desolvation cost left unpaid.
* **Model confidence** (predicted structures) - pLDDT of the ligand and of the
  pocket, and interface PAE, from ``--confidence``.

``validate(mapper)`` returns the numbers plus one row per check with a status
of ``ok``, ``warn``, ``fail`` or ``na``.  The verdict grades the *evidence*,
never the compound.
"""
import math

import numpy as np
from Bio.PDB import NeighborSearch

from .diagram import _element

# Bondi (1964) van der Waals radii / A; Rowland & Taylor (1996) for H.
VDW_RADII = {'H': 1.10, 'C': 1.70, 'N': 1.55, 'O': 1.52, 'F': 1.47, 'P': 1.80,
             'S': 1.80, 'CL': 1.75, 'BR': 1.85, 'I': 1.98, 'SE': 1.90, 'B': 1.92,
             'SI': 2.10, 'AS': 1.85}
_DEFAULT_RADIUS = 1.70
CLASH_OVERLAP = 0.4          # MolProbity's clash definition
TIGHT_OVERLAP = 0.2
HBOND_FLOOR = 2.4            # shorter than any real hydrogen bond
METAL_FLOOR = 1.8            # shorter than any real coordination bond
_HBOND_ELEMENTS = {'N', 'O', 'S', 'F'}
_METAL_ELEMENTS = {'MG', 'ZN', 'CA', 'FE', 'MN', 'CU', 'NA', 'K', 'LI', 'CO', 'NI',
                   'CD', 'HG', 'MO', 'W', 'V', 'PT', 'PD', 'AU', 'AG', 'SR', 'BA'}
BURIAL_LOW = 0.45            # below this the ligand is barely enclosed
BURIAL_GOOD = 0.65
BFACTOR_RATIO_HIGH = 1.5     # ligand this much less ordered than its pocket
_POLAR_TYPES = {'hydrogen_bonds', 'water_bridges', 'halogen_bonds', 'salt_bridge',
                'ionic', 'attractive_charge', 'metal_coordination', 'covalent'}
_BURIED_NEIGHBOURS = 10      # protein heavy atoms within 4.5 A = buried


def radius_of(atom):
    return VDW_RADII.get(_element(atom).upper(), _DEFAULT_RADIUS)


def contact_limit(a, b):
    """The distance below which a pair is too close.  Two atoms that can
    hydrogen bond are allowed inside their van der Waals sum - that is what a
    hydrogen bond is - so they are measured against a floor no real hydrogen
    bond reaches instead (MolProbity likewise keeps hydrogen bonds out of its
    clash analysis).  A metal gets a coordination floor for the same reason,
    and because its van der Waals radius means little."""
    first, second = _element(a).upper(), _element(b).upper()
    if first in _METAL_ELEMENTS or second in _METAL_ELEMENTS:
        return METAL_FLOOR
    if first in _HBOND_ELEMENTS and second in _HBOND_ELEMENTS:
        return HBOND_FLOOR
    return radius_of(a) + radius_of(b)


def _heavy(atoms):
    return [a for a in atoms if _element(a) != 'H']


def _altloc_conflict(a, b):
    """Two alternate conformations that never coexist: not a real clash."""
    x, y = (a.get_altloc() or ' ').strip(), (b.get_altloc() or ' ').strip()
    return bool(x) and bool(y) and x != y


def _bonded_pairs(mapper):
    """Atom pairs that are genuinely bonded, so their short distance is correct."""
    pairs = set()
    for itype in ('covalent', 'metal_coordination'):
        for c in mapper.interactions.get(itype) or ():
            if c.get('ligand_atom') is not None and c.get('protein_atom') is not None:
                pairs.add((id(c['ligand_atom']), id(c['protein_atom'])))
    return pairs


def clashes(mapper):
    """
    Ligand/protein heavy-atom pairs that come closer than ``contact_limit``,
    worst first, plus the closest approach seen.  Bonded pairs and incompatible
    alternate conformations are skipped.
    """
    ligand, protein = _heavy(mapper.ligand_atoms), _heavy(mapper.protein_atoms)
    if not ligand or not protein:
        return [], None
    bonded = _bonded_pairs(mapper)
    max_prot_r = max(radius_of(a) for a in protein)
    search = NeighborSearch(protein)
    found, closest = [], None
    for lig_atom in ligand:
        reach = radius_of(lig_atom) + max_prot_r - TIGHT_OVERLAP
        for prot_atom in search.search(lig_atom.coord, reach):
            if (id(lig_atom), id(prot_atom)) in bonded or _altloc_conflict(lig_atom, prot_atom):
                continue
            distance = float(np.linalg.norm(lig_atom.coord - prot_atom.coord))
            closest = distance if closest is None else min(closest, distance)
            overlap = contact_limit(lig_atom, prot_atom) - distance
            if overlap > TIGHT_OVERLAP:
                res = prot_atom.get_parent()
                parent = res.get_parent()
                found.append({
                    'ligand_atom': lig_atom.get_name().strip(),
                    'protein_atom': prot_atom.get_name().strip(),
                    'residue': f"{res.resname.strip()} {res.id[1]} "
                               f"{parent.id.strip() if parent is not None else ''}".strip(),
                    'distance': round(distance, 2),
                    'overlap': round(overlap, 2),
                    'severe': overlap > CLASH_OVERLAP,
                })
    found.sort(key=lambda c: -c['overlap'])
    return found, closest


def _sphere(n=200):
    """n roughly even points on the unit sphere (Fibonacci spiral)."""
    i = np.arange(n)
    y = 1 - 2 * i / (n - 1)
    r = np.sqrt(np.maximum(0.0, 1 - y * y))
    theta = 2 * math.pi * i / ((1 + math.sqrt(5)) / 2)
    return np.stack([np.cos(theta) * r, y, np.sin(theta) * r], axis=1)


def _sasa(atoms, others, probe=1.4, n=200):
    """Shrake-Rupley SASA of ``atoms``, occluded by ``atoms + others``."""
    unit = _sphere(n)
    everything = list(atoms) + list(others)
    coords = np.array([a.coord for a in everything], dtype=float)
    radii = np.array([radius_of(a) + probe for a in everything])
    total = 0.0
    for i, atom in enumerate(atoms):
        points = atom.coord + unit * radii[i]
        near = np.where((np.linalg.norm(coords - atom.coord, axis=1) < radii[i] + radii.max())
                        & (np.arange(len(everything)) != i))[0]
        if len(near):
            inside = (np.linalg.norm(points[:, None, :] - coords[near][None, :, :], axis=2)
                      < radii[near][None, :]).any(axis=1)
            free = int((~inside).sum())
        else:
            free = n
        total += 4 * math.pi * radii[i] ** 2 * free / n
    return total


def burial(mapper):
    """
    How much of the ligand's surface the protein buries: ``(fraction, free
    SASA, bound SASA)`` in Å².  Waters are left out, since they are displaceable.
    """
    ligand, protein = _heavy(mapper.ligand_atoms), _heavy(mapper.protein_atoms)
    if not ligand:
        return None, None, None
    free = _sasa(ligand, ())
    bound = _sasa(ligand, protein) if protein else free
    fraction = (free - bound) / free if free else None
    return fraction, free, bound


def hbond_geometry(mapper):
    """How the hydrogen bonds were tested: explicit D-H···A angles or the
    heavy-atom proxy."""
    hbonds = mapper.interactions.get('hydrogen_bonds') or ()
    explicit = [c for c in hbonds if c.get('angle_source') == 'explicit_H']
    return {'n': len(hbonds), 'n_explicit': len(explicit),
            'angles': [round(float(c['angle']), 1) for c in explicit
                       if c.get('angle') is not None]}


def _is_predicted(mapper):
    """
    Is this a predicted model, whose B-factor column holds pLDDT rather than
    crystallographic order?  Only positive evidence counts: loaded confidence
    data, or a method the file names as computational.  A bare file with no
    method is left alone - pLDDT values and real B-factors overlap (a ligand
    at B = 65 looks exactly like pLDDT 65), so guessing from the column would
    misread one as the other.  The experiment row says the method is unstated.
    """
    if getattr(mapper, 'confidence_data', None):
        return True
    header = getattr(getattr(mapper, 'structure', None), 'header', None) or {}
    method = str(header.get('structure_method') or '').lower()
    return any(word in method for word in ('predict', 'computational', 'model'))


def ligand_order(mapper):
    """Occupancy and B-factors of the ligand against the residues it contacts
    (``None`` for a predicted model, where the column holds pLDDT)."""
    if _is_predicted(mapper):
        return None
    atoms = _heavy(mapper.ligand_atoms)
    if not atoms:
        return None
    occupancies = [float(a.get_occupancy() or 1.0) for a in atoms]
    ligand_b = [float(a.get_bfactor()) for a in atoms]
    site = {id(c['protein_residue']): c['protein_residue']
            for items in mapper.interactions.values() for c in items
            if c.get('protein_residue') is not None}
    site_b = [float(a.get_bfactor()) for res in site.values() for a in res
              if _element(a) != 'H']
    mean_ligand = float(np.mean(ligand_b))
    mean_site = float(np.mean(site_b)) if site_b else None
    return {'occupancy_min': round(min(occupancies), 2),
            'occupancy_mean': round(float(np.mean(occupancies)), 2),
            'bfactor_mean': round(mean_ligand, 1),
            'bfactor_max': round(max(ligand_b), 1),
            # one value repeated over every atom is a placeholder, not a measurement
            'uniform': len(set(ligand_b)) == 1 and len(atoms) > 1,
            'site_bfactor_mean': round(mean_site, 1) if mean_site else None,
            'bfactor_ratio': round(mean_ligand / mean_site, 2)
                             if mean_site and mean_site > 0 else None,
            'n_partial': sum(1 for v in occupancies if v < 0.99)}


def unsatisfied_polar(mapper):
    """Buried ligand N/O atoms with no polar partner: name, element and how
    many protein heavy atoms sit within 4.5 Å."""
    polar = [a for a in _heavy(mapper.ligand_atoms) if _element(a) in ('N', 'O')]
    if not polar:
        return []
    paired = {id(c['ligand_atom']) for itype in _POLAR_TYPES
              for c in mapper.interactions.get(itype) or ()
              if c.get('ligand_atom') is not None}
    for bond in getattr(mapper, 'ligand_metal_bonds', None) or ():
        if bond.get('ligand_atom') is not None:
            paired.add(id(bond['ligand_atom']))
    protein = _heavy(mapper.protein_atoms)
    search = NeighborSearch(protein) if protein else None
    out = []
    for atom in polar:
        if id(atom) in paired:
            continue
        neighbours = len(search.search(atom.coord, 4.5)) if search else 0
        if neighbours >= _BURIED_NEIGHBOURS:
            out.append({'atom': atom.get_name().strip(), 'element': _element(atom),
                        'neighbours': neighbours})
    return out


def _experiment(mapper):
    header = getattr(getattr(mapper, 'structure', None), 'header', None) or {}
    resolution = header.get('resolution')
    return {'method': (header.get('structure_method') or '').strip() or None,
            'resolution': float(resolution) if resolution else None,
            'predicted': _is_predicted(mapper)}


def _confidence(mapper):
    conf = getattr(mapper, 'confidence_data', None)
    if not conf:
        return None
    return {k: (round(float(conf[k]), 2) if isinstance(conf.get(k), (int, float)) else conf.get(k))
            for k in ('source', 'mean_ligand_plddt', 'mean_pocket_plddt',
                      'mean_interface_pae', 'iptm', 'ptm')}


def _check(name, status, detail):
    return {'name': name, 'status': status, 'detail': detail}


def validate(mapper):
    """
    Run every check on an analysed mapper and return the numbers, one row per
    check (``ok`` / ``warn`` / ``fail`` / ``na``) and a verdict on the
    evidence.  See the module docstring: this never scores activity.
    """
    contacts = sum(len(v or ()) for v in mapper.interactions.values())
    hits, closest = clashes(mapper)
    severe = [c for c in hits if c['severe']]
    fraction, free, bound = burial(mapper)
    hbonds = hbond_geometry(mapper)
    order = ligand_order(mapper)
    unsatisfied = unsatisfied_polar(mapper)
    experiment = _experiment(mapper)
    confidence = _confidence(mapper)
    checks = []

    if not _heavy(mapper.protein_atoms):
        checks.append(_check('Clashes', 'na', 'no protein atoms to compare against'))
    elif severe:
        worst = severe[0]
        checks.append(_check('Clashes', 'fail',
                             f"{len(severe)} over {CLASH_OVERLAP} Å overlap; worst "
                             f"{worst['ligand_atom']}···{worst['residue']} "
                             f"{worst['protein_atom']} at {worst['distance']} Å "
                             f"({worst['overlap']} Å overlap)"))
    elif hits:
        worst = hits[0]
        checks.append(_check('Clashes', 'warn',
                             f"none severe; {len(hits)} tight contact"
                             f"{'s' if len(hits) > 1 else ''}, closest "
                             f"{worst['ligand_atom']}···{worst['residue']} "
                             f"{worst['protein_atom']} at {worst['distance']} Å"))
    else:
        detail = 'none' + (f"; closest approach {closest:.2f} Å" if closest else '')
        checks.append(_check('Clashes', 'ok', detail))

    if not hbonds['n']:
        checks.append(_check('H-bond geometry', 'na', 'no hydrogen bonds detected'))
    elif hbonds['n_explicit'] == hbonds['n']:
        checks.append(_check('H-bond geometry', 'ok',
                             f"all {hbonds['n']} tested against explicit D-H···A angles"))
    else:
        proxy = hbonds['n'] - hbonds['n_explicit']
        checks.append(_check('H-bond geometry', 'warn',
                             f"{proxy} of {hbonds['n']} rest on the heavy-atom proxy "
                             f"(no hydrogens on the donor)"))

    if order is None:
        checks.append(_check('Ligand order', 'na', 'predicted model: no B-factors to read'))
    elif order['uniform']:
        checks.append(_check('Ligand order', 'na',
                             f"every ligand atom carries occupancy "
                             f"{order['occupancy_mean']:.2f} and B-factor "
                             f"{order['bfactor_mean']:.0f} Å²: placeholder values from a "
                             f"docked or modelled pose, not a measurement of order"))
    else:
        detail = (f"occupancy {order['occupancy_min']:.2f}" if order['occupancy_min'] < 0.99
                  else 'occupancy 1.00')
        detail += f" · B-factor {order['bfactor_mean']:.0f} Å²"
        if order['site_bfactor_mean']:
            detail += f" vs {order['site_bfactor_mean']:.0f} Å² in the pocket"
        if order['occupancy_min'] < 0.5:
            checks.append(_check('Ligand order', 'fail',
                                 detail + ' · modelled at under half occupancy'))
        elif order['occupancy_min'] < 0.99:
            checks.append(_check('Ligand order', 'warn',
                                 detail + ' · modelled at partial occupancy'))
        elif (order['bfactor_ratio'] or 0) > BFACTOR_RATIO_HIGH:
            checks.append(_check('Ligand order', 'warn',
                                 detail + ' · less ordered than its own pocket'))
        else:
            checks.append(_check('Ligand order', 'ok', detail))

    if fraction is None:
        checks.append(_check('Burial', 'na', 'no ligand surface to measure'))
    else:
        detail = (f"{fraction:.0%} of the ligand surface enclosed "
                  f"({free - bound:.0f} of {free:.0f} Å²)")
        status = ('fail' if fraction < BURIAL_LOW else
                  'warn' if fraction < BURIAL_GOOD else 'ok')
        if status != 'ok':
            detail += ' · shallow site, check this is the real pocket'
        checks.append(_check('Burial', status, detail))

    if unsatisfied:
        listed = ', '.join(f"{u['atom']} ({u['neighbours']} neighbours)" for u in unsatisfied)
        checks.append(_check('Unsatisfied polar', 'warn',
                             f"{len(unsatisfied)} buried N/O with no polar partner: {listed}"))
    else:
        checks.append(_check('Unsatisfied polar', 'ok', 'every buried N/O has a polar partner'))

    if confidence:
        plddt, pae = confidence.get('mean_ligand_plddt'), confidence.get('mean_interface_pae')
        bits = [f"ligand pLDDT {plddt:.0f}" if plddt is not None else None,
                f"pocket pLDDT {confidence['mean_pocket_plddt']:.0f}"
                if confidence.get('mean_pocket_plddt') is not None else None,
                f"interface PAE {pae:.1f} Å" if pae is not None else None]
        detail = ' · '.join(b for b in bits if b) or str(confidence.get('source') or 'loaded')
        status = 'ok' if (plddt or 0) >= 70 else 'warn' if plddt is not None else 'na'
        if status == 'warn':
            detail += ' · the ligand is placed with low confidence'
        checks.append(_check('Model confidence', status, detail))
    elif experiment['predicted']:
        checks.append(_check('Model confidence', 'na',
                             'predicted model; pass --confidence for pLDDT and PAE'))
    elif experiment['resolution']:
        resolution = experiment['resolution']
        status = 'ok' if resolution <= 2.5 else 'warn'
        detail = f"{experiment['method'] or 'experimental'} at {resolution:.2f} Å"
        if status == 'warn':
            detail += ' · side-chain positions are uncertain at this resolution'
        checks.append(_check('Experimental data', status, detail))
    else:
        checks.append(_check('Experimental data', 'na',
                             'the file records no method or resolution'))

    failures = [c for c in checks if c['status'] == 'fail']
    warnings = [c for c in checks if c['status'] == 'warn']
    if not contacts:
        verdict = 'No contacts to validate.'
    elif failures:
        verdict = (f"{_count(failures, 'check')} failed ("
                   + ', '.join(c['name'].lower() for c in failures)
                   + '): check the pose against the density or rebuild it before reading '
                     'anything into these contacts.')
    elif warnings:
        verdict = ('The geometry holds up, with '
                   + ', '.join(c['name'].lower() for c in warnings)
                   + ' worth a look.')
    else:
        verdict = 'Every check passed: the contacts are well supported by the structure.'
    verdict += ' This grades the evidence for the pose, not the potency of the compound.'

    return {'contacts': contacts, 'clashes': hits, 'closest_approach': round(closest, 2)
            if closest else None, 'hbond_geometry': hbonds, 'ligand_order': order,
            'burial': {'fraction': round(fraction, 3) if fraction is not None else None,
                       'sasa_free': round(free, 1) if free else None,
                       'sasa_bound': round(bound, 1) if bound else None},
            'unsatisfied_polar': unsatisfied, 'experiment': experiment,
            'confidence': confidence, 'checks': checks,
            'n_failed': len(failures), 'n_warned': len(warnings), 'verdict': verdict}


def _count(items, word):
    return f"{len(items)} {word}{'s' if len(items) != 1 else ''}"
