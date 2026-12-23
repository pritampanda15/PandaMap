"""
Ligand formal charge & protonation perception and publication-grade label
formatting for PandaMap.

Hierarchy of perception (highest priority wins per heavy atom):

1. **Explicit user overrides** (``--charge N1:+1``, ``--charge N:+1``,
   ``--charge N1:0``).
2. **SMILES template formal charges** (``--smiles ...``, when RDKit is
   installed — applied to all diagrams, not only ``--diagrams rdkit``).
3. **Explicit formal charges stored in the structure file**:
   - PDB columns 79-80 (``1+``, ``+1``, ``1-``, ``-1``, ``2+``, ...)
   - mmCIF ``_atom_site.pdbx_formal_charge``
   - SDF/MOL V2000 atom-block charge column & ``M  CHG`` lines, V3000 ``CHG=``
   - Tripos MOL2 Sybyl ``N.4`` (``+1``) and ``O.co2`` carboxylate oxygen (``-1``)
4. **Explicit hydrogens present in the structure** (PDB, mmCIF, PDBQT ``HD``,
   SDF, MOL2): e.g. 4-coordinate protonated amines (``R-NH3+``, ``R2NH2+``,
   ``R3NH+``), pyridinium / imidazolium, protonated amidinium / guanidinium,
   and deprotonated carboxylates / phosphates / sulfonates.
5. **Permanent quaternary ammonium (``R4N+``)** (always active) plus optional
   **physiological pH ionization** (``--protonate`` / ``--ph 7.4``) for
   heavy-atom-only structures lacking explicit hydrogens or formal charges
   (basic 1°/2°/3° aliphatic amines such as Maprotiline ``NH2+``, amidines /
   guanidines, carboxylates, phosphates, sulfonates).

All Matplotlib labels use Arial-safe mathtext (``r'$\\mathbf{NH_{2}^{+}}$'``)
so there are zero missing-glyph warnings across PNG, SVG, and PDF exports.
"""
from collections import defaultdict, deque
import logging
import re

import numpy as np

from .ligand2d import (
    _METALS,
    _is_aromatic,
    element_of,
    find_bonds,
    find_rings,
    perceive_bond_orders,
)

logger = logging.getLogger("pandamap")

_HALOGENS = frozenset({'F', 'CL', 'BR', 'I'})
_ELECTRONEGATIVE = frozenset({'O', 'S', 'N', 'F', 'CL', 'BR', 'I'})

# Target total covalent valence for common formally charged organic atoms.
_CHARGED_VALENCE = {
    ('N', 1): 4,
    ('N', -1): 2,
    ('O', -1): 1,
    ('O', 1): 3,
    ('S', -1): 1,
    ('S', 1): 3,
    ('P', 1): 4,
    ('B', -1): 4,
    ('C', -1): 3,
    ('C', 1): 3,
}


def parse_formal_charge_token(raw):
    """
    Parse a PDB/mmCIF/CLI formal charge string into a signed integer.

    Examples: ``'1+' -> +1``, ``'+1' -> +1``, ``'+' -> +1``, ``'2-' -> -2``,
    ``'-1' -> -1``, ``'1' -> +1``, ``'' / '.' / '?' -> 0``.
    """
    if raw is None:
        return 0
    if isinstance(raw, (int, np.integer)):
        return int(raw)
    s = str(raw).strip()
    if not s or s in ('.', '?', '0'):
        return 0
    if s == '+':
        return 1
    if s == '-':
        return -1
    # PDB style: '1+', '2-', '1-'
    m = re.fullmatch(r'(\d+)([+-])', s)
    if m:
        val = int(m.group(1))
        return val if m.group(2) == '+' else -val
    # Standard signed integer: '+1', '-1', '1', '-2'
    m = re.fullmatch(r'([+-]?)(\d+)', s)
    if m:
        val = int(m.group(2))
        return -val if m.group(1) == '-' else val
    return 0


def parse_charge_overrides(specs):
    """
    Normalise CLI or Python formal-charge override specifications.

    Accepts:
    - ``None`` -> ``[]``
    - ``dict`` mapping atom selector (e.g. ``'N1'``, ``'N'``, ``'#5'``) to int/str
    - sequence of strings or single comma-separated string such as
      ``['N1:+1', 'O2:-1']``, ``['N:+']``, ``['N1=0']``.

    Returns a list of ``(selector_upper, charge_int)`` pairs.
    """
    if not specs:
        return []
    out = []
    if isinstance(specs, dict):
        for k, v in specs.items():
            sel = str(k).strip().upper()
            if sel:
                out.append((sel, parse_formal_charge_token(v)))
        return out

    items = [specs] if isinstance(specs, str) else list(specs)
    for raw_item in items:
        for token in str(raw_item).split(','):
            tok = token.strip()
            if not tok:
                continue
            m = re.fullmatch(r'([^:=]+)\s*[:=]\s*([+-]?\d*[+-]?)', tok)
            if not m:
                raise ValueError(
                    f"Invalid --charge specification {tok!r}. "
                    "Use ATOM:+1, ATOM:-1, ATOM:0, or ELEMENT:+1 (e.g. N1:+1 or N:+1)."
                )
            sel = m.group(1).strip().upper()
            chg_tok = m.group(2).strip()
            if not chg_tok:
                raise ValueError(
                    f"Missing formal charge in --charge specification {tok!r}."
                )
            chg = parse_formal_charge_token(chg_tok)
            if chg == 0 and chg_tok not in ('0', '+0', '-0'):
                raise ValueError(
                    f"Could not parse formal charge {chg_tok!r} in {tok!r}."
                )
            out.append((sel, chg))
    return out


def format_atom_charge_label(element, charge=0, h_count=0):
    """
    Format an atom's display label for plain text, Matplotlib mathtext, and HTML.

    Returns ``(plain_label, mpl_label, html_label)``.

    Matplotlib labels use Arial-safe mathtext (e.g. ``r'$\\mathbf{NH_{2}^{+}}$'``)
    to avoid missing-glyph warnings for Unicode superscripts/subscripts.
    """
    el_disp = (element or 'C').strip().capitalize()
    chg = int(charge or 0)
    nh = max(0, int(h_count or 0))
    if chg == 0:
        return el_disp, el_disp, el_disp

    mag = abs(chg)
    mag_str = str(mag) if mag > 1 else ''
    sign_plain = f"{mag_str}{'+' if chg > 0 else '-'}"
    sign_mpl = f"{mag_str}{'+' if chg > 0 else '-'}"
    sign_html = f"{mag_str}{'+' if chg > 0 else '&minus;'}"

    if nh <= 0:
        plain = f"{el_disp}{sign_plain}"
        mpl = rf"$\mathbf{{{el_disp}^{{{sign_mpl}}}}}$"
        html = f"{el_disp}<sup>{sign_html}</sup>"
    elif nh == 1:
        plain = f"{el_disp}H{sign_plain}"
        mpl = rf"$\mathbf{{{el_disp}H^{{{sign_mpl}}}}}$"
        html = f"{el_disp}H<sup>{sign_html}</sup>"
    else:
        plain = f"{el_disp}H{nh}{sign_plain}"
        mpl = rf"$\mathbf{{{el_disp}H_{{{nh}}}^{{{sign_mpl}}}}}$"
        html = f"{el_disp}H<sub>{nh}</sub><sup>{sign_html}</sup>"
    return plain, mpl, html


def atom_display_label(atom, ligand_charges=None, fmt='mpl'):
    """
    Return ``(label_text, is_charged)`` for a ligand heavy atom.

    Looks up ``ligand_charges`` (keyed by ``id(atom)``) first, then falls back
    to the perceived charge attached directly on ``atom._pandamap_perceived``.
    ``fmt`` may be ``'mpl'`` (Matplotlib mathtext), ``'plain'``, ``'html'``,
    or ``'tikz'``.
    """
    info = None
    if ligand_charges:
        info = ligand_charges.get(id(atom))
    if info is None:
        info = getattr(atom, '_pandamap_perceived', None)

    if info and info.get('charge', 0) != 0:
        if fmt == 'plain':
            return info['plain_label'], True
        if fmt == 'html':
            return info['html_label'], True
        if fmt == 'tikz':
            el_disp = info['element'].capitalize()
            chg = info['charge']
            nh = info['h_count']
            mag = abs(chg)
            sgn = f"{mag if mag > 1 else ''}{'+' if chg > 0 else '-'}"
            if nh <= 0:
                return rf"{el_disp}$^{{{sgn}}}$", True
            if nh == 1:
                return rf"{el_disp}H$^{{{sgn}}}$", True
            return rf"{el_disp}H$_{{{nh}}}^{{{sgn}}}$", True
        return info['mpl_label'], True

    el = element_of(atom)
    return el.capitalize(), False


def _implied_h_count(element, charge, bo_sum, explicit_h=0, has_explicit_h=False):
    """Determine hydrogens displayed on a formally charged heteroatom."""
    el = element.upper()
    chg = int(charge)
    target = _CHARGED_VALENCE.get((el, chg))
    if target is None:
        return int(explicit_h) if has_explicit_h else 0
    needed = max(0, target - int(bo_sum))
    if has_explicit_h:
        if chg > 0:
            return max(int(explicit_h), needed)
        if chg < 0:
            return min(int(explicit_h), needed)
    return needed


def _charges_from_smiles(heavy, bonds, double_bonds, triple_bonds, aromatic_rings, smiles):
    """
    Transfer formal charges and total H counts from a SMILES template via RDKit.

    Returns ``{heavy_idx: (charge, total_hs)}`` or ``{}`` if RDKit is
    unavailable or the template does not match the 3D connectivity.
    """
    if not smiles:
        return {}
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import AllChem
    except ImportError:
        return {}

    RDLogger.DisableLog('rdApp.*')
    try:
        template = Chem.MolFromSmiles(smiles)
        if template is None:
            return {}
        aromatic_bonds = {
            frozenset((r[k], r[(k + 1) % len(r)]))
            for r in aromatic_rings
            for k in range(len(r))
        }
        rw = Chem.RWMol()
        for atom in heavy:
            try:
                rw.AddAtom(Chem.Atom(element_of(atom).capitalize()))
            except Exception:
                rw.AddAtom(Chem.Atom('C'))
        for r in aromatic_rings:
            for k in r:
                rw.GetAtomWithIdx(k).SetIsAromatic(True)
        for i, j in bonds:
            key = frozenset((i, j))
            if key in aromatic_bonds:
                order = Chem.BondType.AROMATIC
            elif key in triple_bonds:
                order = Chem.BondType.TRIPLE
            elif (i, j) in double_bonds or (j, i) in double_bonds:
                order = Chem.BondType.DOUBLE
            else:
                order = Chem.BondType.SINGLE
            rw.AddBond(i, j, order)
        mol = rw.GetMol()
        assigned = AllChem.AssignBondOrdersFromTemplate(template, mol)
        try:
            Chem.SanitizeMol(assigned)
        except Exception:
            assigned.UpdatePropertyCache(strict=False)
        out = {}
        for idx in range(assigned.GetNumAtoms()):
            rd_atom = assigned.GetAtomWithIdx(idx)
            chg = int(rd_atom.GetFormalCharge())
            if chg != 0:
                out[idx] = (chg, int(rd_atom.GetTotalNumHs()))
        return out
    except Exception as exc:
        logger.debug("SMILES charge perception skipped (%s)", exc)
        return {}


def _graph_distance_le(start, target, neighbours, max_dist=3):
    """True when graph distance between ``start`` and ``target`` is <= max_dist."""
    if start == target:
        return True
    visited = {start}
    queue = deque([(start, 0)])
    while queue:
        node, d = queue.popleft()
        if d >= max_dist:
            continue
        for nxt in neighbours[node]:
            if nxt == target:
                return True
            if nxt not in visited:
                visited.add(nxt)
                queue.append((nxt, d + 1))
    return False


def perceive_ligand_protonation(
    ligand_atoms,
    protonate=False,
    ph=7.4,
    charge_overrides=None,
    smiles=None,
):
    """
    Perceive formal charges and protonation states for all heavy atoms of a
    ligand residue.

    Parameters
    ----------
    ligand_atoms : sequence of Bio.PDB.Atom.Atom
        All atoms belonging to the ligand residue (heavy atoms and any explicit
        hydrogens).
    protonate : bool, optional
        When ``True``, apply physiological pH ionization rules (at ``ph``) to
        heavy-atom-only structures lacking explicit hydrogens or formal charges
        (e.g. protonating basic aliphatic amines like Maprotiline to ``NH2+``
        and deprotonating carboxylates to ``O-``).  Default ``False`` preserves
        strictly explicit/observed protonation states.
    ph : float, optional
        Target pH when ``protonate=True`` (default ``7.4``).
    charge_overrides : str, sequence of str, or dict, optional
        Explicit per-atom or per-element charge overrides such as
        ``['N1:+1']``, ``['N:+1']``, or ``{'N1': 1, 'O2': -1}``.
    smiles : str, optional
        Optional SMILES string; if RDKit is installed, formal charges encoded
        in the SMILES (e.g. ``[NH2+]``, ``[O-]``) are transferred onto the 3D
        ligand atoms for all diagrams.

    Returns
    -------
    dict
        Mapping ``id(atom) -> info_dict`` for every formally charged ligand
        heavy atom.  Each ``info_dict`` contains ``atom_name``, ``element``,
        ``charge``, ``h_count``, ``plain_label``, ``mpl_label``, ``html_label``,
        and ``source``.  The same dict is also cached on
        ``atom._pandamap_perceived`` (and cleared to ``None`` for neutral atoms).
    """
    atoms = list(ligand_atoms or ())
    for a in atoms:
        a._pandamap_perceived = None
        a._pandamap_neutral_override = False
    if not atoms:
        return {}

    heavy = [a for a in atoms if element_of(a) != 'H']
    h_atoms = [a for a in atoms if element_of(a) == 'H']
    if not heavy:
        return {}

    n = len(heavy)
    xyz = np.array([a.get_coord() for a in heavy], dtype=float)
    els = [element_of(a) for a in heavy]
    bonds = find_bonds(heavy)
    neighbours = defaultdict(list)
    for i, j in bonds:
        neighbours[i].append(j)
        neighbours[j].append(i)

    rings = find_rings(n, neighbours)
    aromatic_rings = [r for r in rings if _is_aromatic(r, heavy, xyz, neighbours)]
    aromatic_atoms = {idx for r in aromatic_rings for idx in r}
    aromatic_bonds = {
        frozenset((r[k], r[(k + 1) % len(r)]))
        for r in aromatic_rings
        for k in range(len(r))
    }

    double_bonds = perceive_bond_orders(heavy, bonds, neighbours, aromatic_rings)
    double_set = {frozenset(b) for b in double_bonds}
    triple_bonds = set()
    for i, j in bonds:
        key = frozenset((i, j))
        if key in aromatic_bonds:
            continue
        if els[i] in ('C', 'N') and els[j] in ('C', 'N'):
            if float(np.linalg.norm(xyz[i] - xyz[j])) < 1.24:
                triple_bonds.add(key)

    # Heavy-atom bond-order sum per heavy atom
    bo_sum = [0] * n
    for i in range(n):
        if i in aromatic_atoms:
            # Aromatic ring atom contributes 3 across its two ring bonds + 1 per exocyclic bond
            exo = sum(
                3 if frozenset((i, j)) in triple_bonds else
                2 if frozenset((i, j)) in double_set else 1
                for j in neighbours[i]
                if frozenset((i, j)) not in aromatic_bonds
            )
            bo_sum[i] = 3 + exo
        else:
            s = 0
            for j in neighbours[i]:
                key = frozenset((i, j))
                if key in triple_bonds:
                    s += 3
                elif key in double_set:
                    s += 2
                else:
                    s += 1
            bo_sum[i] = s

    # Count explicit attached hydrogens per heavy atom (each H -> nearest heavy atom <= 1.28 A)
    explicit_h = [0] * n
    has_explicit_h = len(h_atoms) > 0
    if has_explicit_h:
        for h in h_atoms:
            dists = np.linalg.norm(xyz - np.asarray(h.get_coord(), dtype=float), axis=1)
            nearest = int(np.argmin(dists))
            if float(dists[nearest]) <= 1.28:
                explicit_h[nearest] += 1

    # Result slots: idx -> (charge, h_count, source)
    assigned = {}
    locked = set()

    def _assign(idx, chg, h_cnt, source):
        if chg == 0:
            assigned.pop(idx, None)
        else:
            assigned[idx] = (int(chg), max(0, int(h_cnt)), source)

    # ── Tier 1: Explicit user --charge overrides ─────────────────────────────
    overrides = parse_charge_overrides(charge_overrides)
    if overrides:
        exact_map = {}
        elem_map = {}
        idx_map = {}
        for sel, chg in overrides:
            if sel.startswith('#') and sel[1:].isdigit():
                idx_map[int(sel[1:]) - 1] = chg
            elif sel in ('C', 'N', 'O', 'S', 'P', 'B', 'F', 'CL', 'BR', 'I'):
                # Could be an exact 1-letter atom name (e.g. 'N') OR an element
                # selector — both match cleanly via elem_map unless an exact
                # multi-char name overrides it.
                elem_map[sel] = chg
            else:
                exact_map[sel] = chg

        for i, atom in enumerate(heavy):
            aname = atom.get_name().strip().upper()
            el = els[i]
            hit = None
            if i in idx_map:
                hit = idx_map[i]
            elif aname in exact_map:
                hit = exact_map[aname]
            elif aname in elem_map:
                hit = elem_map[aname]
            elif el in elem_map:
                hit = elem_map[el]
            if hit is not None:
                locked.add(i)
                if hit == 0:
                    atom._pandamap_neutral_override = True
                nh = _implied_h_count(el, hit, bo_sum[i], explicit_h[i], has_explicit_h)
                _assign(i, hit, nh, 'override')

    # ── Tier 2: --smiles formal charges (RDKit when available) ───────────────
    if smiles:
        smi_charges = _charges_from_smiles(
            heavy, bonds, double_bonds, triple_bonds, aromatic_rings, smiles
        )
        for i, (chg, total_h) in smi_charges.items():
            if i not in locked:
                _assign(i, chg, total_h, 'smiles')
                locked.add(i)

    # ── Tier 3: Explicit file formal charges (PDB / mmCIF / SDF / MOL2) ──────
    for i, atom in enumerate(heavy):
        if i in locked:
            continue
        file_chg = int(getattr(atom, '_pandamap_charge', 0) or 0)
        if file_chg != 0:
            nh = _implied_h_count(els[i], file_chg, bo_sum[i], explicit_h[i], has_explicit_h)
            _assign(i, file_chg, nh, 'file_charge')
            locked.add(i)

    # MOL2 O.co2 carboxylate oxygens: assign -1 to ONE oxygen per carboxylate
    for i in range(n):
        if els[i] != 'C' or i in aromatic_atoms:
            continue
        oco2 = [
            j for j in neighbours[i]
            if els[j] == 'O' and len(neighbours[j]) == 1
            and str(getattr(heavy[j], '_pandamap_sybyl', '') or '').lower() == 'o.co2'
        ]
        if len(oco2) >= 2 and not any(j in locked for j in oco2):
            # Prefer non-double / longest C-O bond
            non_dbl = [j for j in oco2 if frozenset((i, j)) not in double_set]
            pool = non_dbl or oco2
            chosen = max(pool, key=lambda j: (float(np.linalg.norm(xyz[i] - xyz[j])), j))
            _assign(chosen, -1, 0, 'file_charge')
            locked.update(oco2)

    # ── Tier 4: Explicit hydrogens in the structure (always active) ──────────
    if has_explicit_h:
        # 4a. Protonated 4-coordinate aliphatic / sp3 nitrogens (NH3+, NH2+, NH+, N+)
        for i in range(n):
            if i in locked or els[i] != 'N':
                continue
            non_metal_nb = [j for j in neighbours[i] if els[j] not in _METALS]
            if len(non_metal_nb) + explicit_h[i] >= 4 and explicit_h[i] > 0:
                _assign(i, 1, explicit_h[i], 'explicit_h')
                locked.add(i)

        # 4b. Protonated 6-membered pyridinium (1 explicit H on 2-coord ring N)
        #     and 5-membered imidazolium (both N's in 5-ring carry 1 H)
        for ring in aromatic_rings:
            if len(ring) == 6:
                for i in ring:
                    if i in locked or els[i] != 'N':
                        continue
                    if len(neighbours[i]) == 2 and explicit_h[i] >= 1:
                        _assign(i, 1, explicit_h[i], 'explicit_h')
                        locked.add(i)
            elif len(ring) == 5:
                ring_ns = [i for i in ring if els[i] == 'N']
                if (len(ring_ns) == 2
                        and all(len(neighbours[k]) == 2 and explicit_h[k] >= 1 for k in ring_ns)
                        and not any(k in locked for k in ring_ns)):
                    chosen = ring_ns[-1]
                    _assign(chosen, 1, explicit_h[chosen], 'explicit_h')
                    locked.update(ring_ns)

        # 4c. Protonated amidinium / guanidinium with explicit H
        for i in range(n):
            if els[i] != 'C' or i in aromatic_atoms:
                continue
            if any(els[j] in ('O', 'S') for j in neighbours[i]):
                continue
            n_nbs = [j for j in neighbours[i] if els[j] == 'N']
            if len(n_nbs) >= 2 and not any(j in locked for j in n_nbs):
                total_val = sum(len(neighbours[j]) + explicit_h[j] for j in n_nbs)
                if total_val >= 3 * len(n_nbs) + 1:
                    dbl_ns = [j for j in n_nbs if frozenset((i, j)) in double_set]
                    pool = dbl_ns or [j for j in n_nbs if len(neighbours[j]) == 1] or n_nbs
                    chosen = max(pool, key=lambda j: (explicit_h[j], -float(np.linalg.norm(xyz[i] - xyz[j]))))
                    _assign(chosen, 1, max(explicit_h[chosen], 1), 'explicit_h')
                    locked.update(n_nbs)

        # 4d. Deprotonated carboxylate / phosphate / sulfonate O- when polar H present
        for i in range(n):
            if els[i] == 'C' and i not in aromatic_atoms:
                term_o = [j for j in neighbours[i] if els[j] == 'O' and len(neighbours[j]) == 1]
                if (len(term_o) >= 2
                        and all(explicit_h[j] == 0 for j in term_o)
                        and not any(j in locked for j in term_o)):
                    non_dbl = [j for j in term_o if frozenset((i, j)) not in double_set]
                    pool = non_dbl or term_o
                    chosen = max(pool, key=lambda j: (float(np.linalg.norm(xyz[i] - xyz[j])), j))
                    _assign(chosen, -1, 0, 'explicit_h')
                    locked.update(term_o)
            elif els[i] in ('P', 'S'):
                all_o = [j for j in neighbours[i] if els[j] == 'O']
                term_o = [j for j in all_o if len(neighbours[j]) == 1]
                if (len(all_o) >= 3 and len(term_o) >= 2
                        and all(explicit_h[j] == 0 for j in term_o)
                        and not any(j in locked for j in term_o)):
                    non_dbl = [j for j in term_o if frozenset((i, j)) not in double_set]
                    pool = non_dbl or term_o
                    n_neg = 2 if (els[i] == 'P' and len(term_o) >= 3) else 1
                    ranked = sorted(pool, key=lambda j: (-float(np.linalg.norm(xyz[i] - xyz[j])), j))
                    for chosen in ranked[:n_neg]:
                        _assign(chosen, -1, 0, 'explicit_h')
                    locked.update(term_o)

    # ── Tier 5a: Permanent quaternary ammonium (R4N+, always active) ─────────
    for i in range(n):
        if i in locked or els[i] != 'N':
            continue
        non_metal_nb = [j for j in neighbours[i] if els[j] not in _METALS]
        if len(non_metal_nb) >= 4:
            _assign(i, 1, 0, 'quaternary')
            locked.add(i)

    # ── Tier 5b: Opt-in physiological pH ionization (--protonate / --ph) ─────
    if protonate:
        ph_val = float(ph)

        # 1. Basic 1°/2°/3° aliphatic amines (pKa ~ 9.0-10.8)
        if ph_val <= 9.5:
            basic_candidates = []
            for i in range(n):
                if i in locked or els[i] != 'N' or i in aromatic_atoms:
                    continue
                nb = neighbours[i]
                if not (1 <= len(nb) <= 3):
                    continue
                # Must be single-bonded sp3 N (excludes imines, nitriles, nitro, azides)
                if bo_sum[i] != len(nb):
                    continue
                is_basic = True
                for j in nb:
                    if els[j] != 'C' or j in aromatic_atoms:
                        is_basic = False
                        break
                    # Exclude carbonyl/thiocarbonyl/imine/alkene/alkyne/amidine C
                    c_nbs = neighbours[j]
                    if any(
                        frozenset((j, k)) in double_set or frozenset((j, k)) in triple_bonds
                        for k in c_nbs
                    ):
                        is_basic = False
                        break
                    # Exclude C bonded to another O/S/N (hemiaminal, amidine, carbamate)
                    other_het = [k for k in c_nbs if k != i and els[k] in ('O', 'S', 'N')]
                    if other_het:
                        is_basic = False
                        break
                    # Exclude strongly electron-withdrawing polyhalogenated C (e.g. -CF3)
                    n_hal = sum(1 for k in c_nbs if els[k] in _HALOGENS)
                    if n_hal >= 2:
                        is_basic = False
                        break
                if is_basic:
                    basic_candidates.append(i)

            # Group 1,2-diamines / piperazines (graph dist <= 3): at pH 5.5-9.5,
            # only the primary site in each diamine cluster is protonated.
            visited_b = set()
            clusters = []
            for c_idx in basic_candidates:
                if c_idx in visited_b:
                    continue
                comp = [c_idx]
                visited_b.add(c_idx)
                q = deque([c_idx])
                while q:
                    cur = q.popleft()
                    for other in basic_candidates:
                        if other not in visited_b and _graph_distance_le(cur, other, neighbours, max_dist=3):
                            visited_b.add(other)
                            comp.append(other)
                            q.append(other)
                clusters.append(comp)

            for comp in clusters:
                targets = comp if ph_val <= 5.5 else [
                    max(comp, key=lambda idx: (len(neighbours[idx]), -idx))
                ]
                for i in targets:
                    nh = _implied_h_count('N', 1, bo_sum[i], explicit_h[i], has_explicit_h)
                    _assign(i, 1, nh, 'ph_protonation')
                    locked.add(i)

        # 2. Amidines & guanidines (pKa ~ 11.5-13.5)
        if ph_val <= 11.5:
            for i in range(n):
                if els[i] != 'C' or i in aromatic_atoms:
                    continue
                if any(els[j] in ('O', 'S') for j in neighbours[i]):
                    continue
                n_nbs = [j for j in neighbours[i] if els[j] == 'N' and j not in aromatic_atoms]
                if len(n_nbs) >= 2 and not any(j in locked for j in n_nbs):
                    has_term_or_dbl = any(
                        len(neighbours[j]) == 1 or frozenset((i, j)) in double_set
                        for j in n_nbs
                    )
                    if has_term_or_dbl:
                        dbl_ns = [j for j in n_nbs if frozenset((i, j)) in double_set]
                        pool = dbl_ns or [j for j in n_nbs if len(neighbours[j]) == 1] or n_nbs
                        chosen = min(pool, key=lambda j: (float(np.linalg.norm(xyz[i] - xyz[j])), j))
                        nh = _implied_h_count('N', 1, bo_sum[chosen], explicit_h[chosen], has_explicit_h)
                        _assign(chosen, 1, nh, 'ph_protonation')
                        locked.update(n_nbs)

        # 3. Carboxylic acids (pKa ~ 4.0-4.8) -> O-
        if ph_val >= 5.0:
            for i in range(n):
                if els[i] != 'C' or i in aromatic_atoms:
                    continue
                term_o = [j for j in neighbours[i] if els[j] == 'O' and len(neighbours[j]) == 1]
                if len(term_o) >= 2 and not any(j in locked for j in term_o):
                    non_dbl = [j for j in term_o if frozenset((i, j)) not in double_set]
                    pool = non_dbl or term_o
                    chosen = max(pool, key=lambda j: (float(np.linalg.norm(xyz[i] - xyz[j])), j))
                    _assign(chosen, -1, 0, 'ph_protonation')
                    locked.update(term_o)

        # 4. Phosphates / phosphonates / sulfates / sulfonates (pKa < 2.2) -> O-
        if ph_val >= 3.0:
            for i in range(n):
                if els[i] not in ('P', 'S'):
                    continue
                all_o = [j for j in neighbours[i] if els[j] == 'O']
                term_o = [j for j in all_o if len(neighbours[j]) == 1]
                if len(all_o) >= 3 and len(term_o) >= 2 and not any(j in locked for j in term_o):
                    non_dbl = [j for j in term_o if frozenset((i, j)) not in double_set]
                    pool = non_dbl or term_o
                    n_neg = 2 if (els[i] == 'P' and len(term_o) >= 3 and ph_val >= 7.2) else 1
                    ranked = sorted(pool, key=lambda j: (-float(np.linalg.norm(xyz[i] - xyz[j])), j))
                    for chosen in ranked[:n_neg]:
                        _assign(chosen, -1, 0, 'ph_protonation')
                    locked.update(term_o)

        # 5. Imidazole ring (pKa ~ 6.5) -> NH+ under acidic pH only
        if ph_val <= 6.5:
            for ring in aromatic_rings:
                if len(ring) != 5:
                    continue
                ring_ns = [i for i in ring if els[i] == 'N' and len(neighbours[i]) == 2]
                if len(ring_ns) == 2 and not any(k in locked for k in ring_ns):
                    chosen = ring_ns[-1]
                    _assign(chosen, 1, 1, 'ph_protonation')
                    locked.update(ring_ns)

    # Build final map & attach cached perception on each charged Atom object
    result = {}
    for i, (chg, nh, src) in sorted(assigned.items()):
        atom = heavy[i]
        el = els[i]
        plain, mpl, html = format_atom_charge_label(el, chg, nh)
        info = {
            'atom_name': atom.get_name().strip(),
            'element': el,
            'charge': chg,
            'h_count': nh,
            'plain_label': plain,
            'mpl_label': mpl,
            'html_label': html,
            'source': src,
        }
        result[id(atom)] = info
        atom._pandamap_perceived = info

    return result
