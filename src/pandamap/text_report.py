"""
The text report (``--report``): a UTF-8 file at most 80 characters wide, so
it reads well in a terminal, an editor or an e-mail.

Sections: a header card; an overview of the ligand and the site; key
findings written out as sentences; the interaction profile (a bar per type
and per class); one table per interaction type (hydrogen bonds also get the
donor side and a distance grade); the ligand's N and O atoms with their burial
and polar partners; one row per residue; and the detection settings.
"""
import datetime
import os
import re
import textwrap

from Bio.PDB import NeighborSearch

from .contact_plots import TYPICAL_RANGE
from .diagram import _PRIORITY, _RESIDUE_CLASS, _element
from .improved_interaction_detection import REPORT_SECTIONS

WIDTH = 80
_BACKBONE = {'N', 'CA', 'C', 'O', 'OXT', 'H', 'HN', 'H1', 'H2', 'H3', 'HA', 'HA2', 'HA3'}
_HYDROXYL = {('SER', 'OG'), ('THR', 'OG1'), ('TYR', 'OH')}
_CLASSES = (
    ('Polar', ('hydrogen_bonds', 'water_bridges', 'halogen_bonds')),
    ('Charged', ('salt_bridge', 'ionic', 'attractive_charge', 'metal_coordination')),
    ('π', ('pi_pi_stacking', 'pi_cation', 'cation_pi', 'donor_pi', 'amide_pi')),
    ('Hydrophobic', ('hydrophobic', 'alkyl_pi', 'carbon_pi')),
    ('Covalent', ('covalent',)),
    ('Repulsive', ('repulsion',)),
)
_POLAR_TYPES = set(_CLASSES[0][1] + _CLASSES[1][1]) | {'covalent'}
_CUTOFF_LABELS = (('H-bond', 'hydrogen_bonds'), ('water bridge', 'water_bridges'),
                  ('halogen', 'halogen_bonds'), ('ionic', 'ionic'), ('π', 'pi_pi_stacking'),
                  ('hydrophobic', 'hydrophobic'), ('metal', 'metal_coordination'),
                  ('covalent', 'covalent'))
_EIGHTHS = ('', '▏', '▎', '▍', '▌', '▋', '▊', '▉')


def _title(itype):
    return REPORT_SECTIONS.get(itype, (itype.replace('_', ' ').capitalize(),))[0]


def _short(itype):
    return 'H-bond' if itype == 'hydrogen_bonds' else \
        REPORT_SECTIONS.get(itype, (None, itype.replace('_', ' ')))[1]


def _residue_label(res):
    parent = res.get_parent()
    chain = parent.id.strip() if parent is not None else ''
    return f"{res.resname.strip()} {res.id[1]}{str(res.id[2]).strip()} {chain}".strip()


def _contacts(interactions):
    """One row per contact that names its residue and both atoms, strongest
    type first and closest first within a type."""
    rows = []
    for itype, items in interactions.items():
        for c in items or ():
            res, pa, la = c.get('protein_residue'), c.get('protein_atom'), c.get('ligand_atom')
            if res is None or pa is None or la is None:
                continue
            rows.append({'type': itype, 'res': res, 'label': _residue_label(res), 'pa': pa,
                         'patom': pa.get_name().strip(), 'la': la, 'latom': la.get_name().strip(),
                         'backbone': pa.get_name().strip() in _BACKBONE,
                         'distance': float(c['distance']), 'raw': c})
    rows.sort(key=lambda r: (_PRIORITY.get(r['type'], 99), r['distance']))
    return rows


def _outside(row):
    """'long (typical <= 4.0 A)' when the distance is outside the usual range."""
    lo, hi = TYPICAL_RANGE.get(row['type'], (0.0, float('inf')))
    if row['distance'] > hi:
        return f"long (typical ≤ {hi:.1f} Å)"
    if row['distance'] < lo:
        return f"short (typical ≥ {lo:.1f} Å)"
    return ''


def _note(row):
    c, parts = row['raw'], []
    if c.get('type'):
        parts.append(str(c['type']).replace('_', ' '))
    elif row['type'] == 'pi_pi_stacking' and c.get('angle') is not None:
        parts.append('parallel' if float(c['angle']) < 30 else 'T-shaped')
    if c.get('halogen_element'):
        parts.append(str(c['halogen_element']))
    if row['type'] == 'hydrogen_bonds' and c.get('angle') is not None:
        parts.append(f"angle {float(c['angle']):.0f}°")
    parts.append(_outside(row))
    return ', '.join(p for p in parts if p)


def _donor(row):
    """Which side donates the hydrogen bond, from the protein atom: 'protein',
    'ligand' or 'either' (hydroxyls, histidine ring N, sulfur)."""
    name, resname = row['patom'], row['res'].resname.strip()
    if name == 'N' or (_element(row['pa']) == 'N' and resname != 'HIS'):
        return 'protein'
    if name in ('O', 'OXT') or (_element(row['pa']) == 'O' and (resname, name) not in _HYDROXYL
                                and resname not in ('HOH', 'WAT')):
        return 'ligand'
    return 'either'


def _grade(distance):
    """Hydrogen-bond strength by donor-acceptor distance (Jeffrey 1997)."""
    return 'strong' if distance < 2.5 else 'moderate' if distance <= 3.2 else 'weak'


def _burial(mapper):
    """Ligand atom -> protein heavy atoms within 4.5 A."""
    protein = [a for a in getattr(mapper, 'protein_atoms', []) if _element(a) != 'H']
    if not protein:
        return {}
    ns = NeighborSearch(protein)
    return {a: len(ns.search(a.coord, 4.5)) for a in mapper.ligand_atoms}


def _environment(n):
    return 'buried' if n >= 10 else 'partly buried' if n >= 5 else 'exposed'


def _bar(fraction, width):
    eighths = max(1, round(max(0.0, min(1.0, fraction)) * width * 8))
    return '█' * (eighths // 8) + _EIGHTHS[eighths % 8]


def _heading(text):
    return ['', f" {text} " + '─' * max(3, WIDTH - len(text) - 2)]


_NB = '\x00'      # a space that _wrap never breaks at
_STATUS = {'ok': '[ ok ]', 'warn': '[warn]', 'fail': '[FAIL]', 'na': '[ -- ]'}


def _nb(text):
    return str(text).replace(' ', _NB)


def _nb_pairs(text):
    """Keep 'MET 769 A', '2.70 Å' and '0.4 Å overlap' from splitting over lines."""
    text = re.sub(r'\b([A-Z]{2,3}) (\d+) ([A-Z])\b', r'\1' + _NB + r'\2' + _NB + r'\3', text)
    return re.sub(r'([\d.]+) (Å²?)', r'\1' + _NB + r'\2', text)


def _wrap(text, first='  • ', rest='    '):
    text = text.replace(' Å', _NB + 'Å')
    lines = textwrap.wrap(text, WIDTH, initial_indent=first, subsequent_indent=rest,
                          break_on_hyphens=False) or [first.rstrip()]
    return [line.replace(_NB, ' ') for line in lines]


def _boxed(left, right=''):
    inner = WIDTH - 4
    room = inner - len(right) - (2 if right else 0)
    if len(left) > room:
        left = left[:max(0, room - 1)] + '…'
    return f"│ {left}{right.rjust(inner - len(left))} │"


def _join(names):
    names = list(names)
    return names[0] if len(names) == 1 else ', '.join(names[:-1]) + ' and ' + names[-1]


def _plural(n, word, many=None):
    return f"{n} {word if n == 1 else many or word + 's'}"


def _formula(heavy):
    counts = {}
    for atom in heavy:
        element = _element(atom).capitalize()
        counts[element] = counts.get(element, 0) + 1
    order = (['C'] if 'C' in counts else []) + sorted(e for e in counts if e != 'C')
    return ' '.join(f"{e}{counts[e] if counts[e] > 1 else ''}" for e in order)


def _version():
    try:
        from . import __version__
        return __version__
    except Exception:
        return ''


def _findings(rows, by_residue, unpaired, burial):
    out = []
    hbonds = [r for r in rows if r['type'] == 'hydrogen_bonds']
    if hbonds:
        bb, best = sum(r['backbone'] for r in hbonds), hbonds[0]
        pair = (f"{_nb(best['label'] + ' ' + best['patom'])}···{best['latom']} at "
                f"{best['distance']:.2f} Å ({_grade(best['distance'])}")
        if len(hbonds) == 1:
            out.append(f"1 hydrogen bond: {pair}, {'backbone' if bb else 'side chain'}).")
        else:
            where = (', all to backbone atoms' if bb == len(hbonds) else
                     ', all to side chains' if bb == 0 else
                     f" ({bb} backbone, {len(hbonds) - bb} side chain)")
            out.append(f"{len(hbonds)} hydrogen bonds{where}; the shortest is {pair}).")
    else:
        out.append("No hydrogen bonds.")
    counts = [(name, sum(r['type'] in types for r in rows)) for name, types in _CLASSES]
    counts = sorted([kv for kv in counts if kv[1]], key=lambda kv: -kv[1])
    if counts:
        name, n = counts[0]
        mix = _join([f"{k.lower()} ({v})" for k, v in counts[1:]]) if counts[1:] else ''
        out.append(f"Largest share: {name.lower()} contacts, {n} of {len(rows)} "
                   f"({100 * n / len(rows):.0f} %)" + (f"; then {mix}." if mix else "."))
    most = max((len(v) for v in by_residue.values()), default=0)
    if most > 1:
        top = [k for k, v in by_residue.items() if len(v) == most]
        names = [_nb(k.rsplit(' ', 1)[0] if len({r['res'].get_parent().id for r in rows}) == 1
                     else k) for k in top[:5]]
        out.append(f"Most contacts: {_join(names)} ({most} each)." if len(top) > 1 else
                   f"Most contacts: {names[0]} ({most}).")
    waters = [r for r in rows if r['type'] == 'water_bridges']
    if waters:
        via = [_nb(f"{r['label']} {r['patom']}···{_water_names(r)}···{r['latom']}")
               for r in waters[:3]]
        out.append(f"{_plural(len(waters), 'water bridge')}: {'; '.join(via)}{_more(waters, 3)}.")
    repulsive = [r for r in rows if r['type'] == 'repulsion']
    if repulsive:
        out.append(f"{_plural(len(repulsive), 'repulsive contact')} (like charges close "
                   f"together): " + ', '.join(_nb(f"{r['label']} {r['patom']}···{r['latom']}")
                                              for r in repulsive) + '.')
    if unpaired:
        listed = [f"{a.get_name().strip()} ({_environment(burial[a])})" if a in burial
                  else a.get_name().strip() for a in unpaired]
        out.append(f"{_plural(len(unpaired), 'ligand N/O atom')} with no polar partner: "
                   f"{', '.join(listed)}.")
    odd = [r for r in rows if _outside(r)]
    if odd:
        text = '; '.join(f"{_short(r['type'])} {_nb(r['label'] + ' ' + r['patom'])}···{r['latom']} "
                         f"{r['distance']:.2f} Å" for r in odd[:4])
        out.append(f"{_plural(len(odd), 'contact')} outside the typical distance range: "
                   f"{text}{_more(odd, 4)}.")
    return out


def _more(items, shown):
    return f"; and {len(items) - shown}{_NB}more" if len(items) > shown else ''


def _water_names(row):
    waters = row['raw'].get('water_residues') or [row['raw'].get('water_residue')]
    return '···'.join(f"{w.resname.strip()} {w.id[1]}" for w in waters
                      if hasattr(w, 'resname')) or 'water'


def write_text_report(mapper, output_file=None, interactions=None, validate=False):
    """
    Write the text report of an analysed mapper and return its text.
    ``interactions`` defaults to ``mapper.interactions``; ``validate`` adds the
    validation section (see ``pandamap.validation``).
    """
    rows = _contacts(mapper.interactions if interactions is None else interactions)
    lig = mapper.ligand_residue
    hetid = lig.resname.strip()
    lig_chain = lig.get_parent().id.strip()
    structure = os.path.basename(str(mapper.structure_file))
    heavy = [a for a in mapper.ligand_atoms if _element(a) != 'H']
    burial = _burial(mapper)

    by_residue = {}
    for r in rows:
        by_residue.setdefault(r['label'], []).append(r)
    exposed = {k for k, v in by_residue.items() if mapper.is_residue_solvent_accessible(v[0]['res'])}
    chains = sorted({r['res'].get_parent().id.strip() for r in rows} - {''})
    order = list(dict.fromkeys(r['type'] for r in rows))
    polar_atoms = [a for a in heavy if _element(a) in ('N', 'O')]
    partners = {a: [r for r in rows if r['la'] is a and r['type'] in _POLAR_TYPES]
                for a in polar_atoms}
    unpaired = [a for a in polar_atoms if not partners[a]]

    # ---- header and overview ------------------------------------------------
    out = ['╭' + '─' * (WIDTH - 2) + '╮',
           _boxed('PandaMap · Protein–ligand interaction report'),
           _boxed(f"{structure} · {hetid} {lig_chain}:{lig.id[1]}".replace(' :', ' '),
                  f"PandaMap {_version()} · {datetime.date.today().isoformat()}"),
           '╰' + '─' * (WIDTH - 2) + '╯', '']
    composition = f"{len(heavy)} heavy atoms ({_formula(heavy)})"
    try:
        from .figure_parts import ligand_drawing
        layout = ligand_drawing(mapper.ligand_atoms)['layout']
        if layout['rings']:
            composition += (f" · {_plural(len(layout['rings']), 'ring')}"
                            f" ({len(layout['aromatic'])} aromatic)")
    except Exception:
        pass
    site = _plural(len(by_residue), 'residue')
    if chains:
        site += f" in chain{'s' if len(chains) > 1 else ''} {', '.join(chains)}"
    site += f" · {len(exposed)} solvent-exposed"
    overview = [('Structure', structure)]
    if getattr(mapper, 'ligand_file', None):
        lf = os.path.basename(str(mapper.ligand_file))
        p_txt = f"pose {getattr(mapper, 'ligand_pose', 1)}"
        if getattr(mapper, 'docking_score', None) is not None:
            p_txt += f", {mapper.docking_score:.2f} kcal/mol"
        overview.append(('Ligand file', f"{lf} ({p_txt})"))
    overview += [('Ligand', f"{hetid} · chain {lig_chain or '-'} · residue {lig.id[1]}"),
                 ('Composition', composition)]
    lig_chgs = getattr(mapper, 'ligand_charges', None)
    if lig_chgs:
        net = sum(info['charge'] for info in lig_chgs.values())
        net_s = f"{net:+d}" if net != 0 else "0"
        chg_parts = [f"{info['atom_name']} ({info['plain_label']})" for info in lig_chgs.values()]
        overview.append(('Protonation', f"{', '.join(chg_parts)} · net charge {net_s}"))
    overview += [('Binding site', site),
                 ('Contacts', f"{len(rows)} across {_plural(len(order), 'interaction type')}")]
    out += [f"  {k:<15}{v}" for k, v in overview]

    # ---- findings -------------------------------------------------------------
    out += _heading('KEY FINDINGS')
    if rows:
        for sentence in _findings(rows, by_residue, unpaired, burial):
            out += _wrap(sentence)
    else:
        out += _wrap("No interactions detected between the ligand and the protein.")

    # ---- profile ---------------------------------------------------------------
    if rows:
        out += _heading('INTERACTION PROFILE')
        out.append(f"  {'Type':<24}{'n':>3}   {'Share':<26}{'Closest':>8}{'Mean':>9}")
        for itype in order:
            ds = [r['distance'] for r in rows if r['type'] == itype]
            share = len(ds) / len(rows)
            out.append(f"  {_title(itype):<24}{len(ds):>3}   {_bar(share, 18):<20}{share:>4.0%}  "
                       f"{min(ds):>6.2f} Å{sum(ds) / len(ds):>6.2f} Å")
        out.append(f"  {'─' * 24}")
        for name, types in _CLASSES:
            n = sum(r['type'] in types for r in rows)
            if n:
                out.append(f"  {name:<24}{n:>3}   {_bar(n / len(rows), 18):<20}{n / len(rows):>4.0%}")

    # ---- one table per interaction type ---------------------------------------
    width = max([11] + [len(r['label']) for r in rows])
    for itype in order:
        group = [r for r in rows if r['type'] == itype]
        out += _heading(f"{_title(itype).upper().replace('Π', 'π')} · {len(group)}")
        hb = itype == 'hydrogen_bonds'
        extra = f"{'Donor':<9}{'Grade':<10}" if hb else ''
        out.append(f"  {'#':>2}  {'Residue':<{width}}  {'Atom':<9}{'Ligand':<8}{'Distance':>8}  "
                   f"{extra}Note".rstrip())
        for n, r in enumerate(group, 1):
            part = 'bb' if r['backbone'] else 'sc'
            extra = f"{_donor(r):<9}{_grade(r['distance']):<10}" if hb else ''
            lead = (f"  {n:>2}  {r['label']:<{width}}  {r['patom']:<5}{part:<4}{r['latom']:<8}"
                    f"{r['distance']:>6.2f} Å  {extra}")
            note = re.sub(r'\b([A-Z0-9]{2,3}) (\d+)', r'\1' + _NB + r'\2', _note(r))
            note = re.sub(r'(\d) \+ (?=\d)', r'\1' + _NB + '+' + _NB, note)   # keep legs together
            out += [line.rstrip() for line in _wrap(note, lead, ' ' * len(lead))]

    # ---- ligand N and O atoms ------------------------------------------------------
    if polar_atoms:
        out += _heading(f"LIGAND N AND O ATOMS · {len(polar_atoms)}")
        out.append(f"  {'Atom':<7}{'Environment':<20}Polar partners")
        for atom in polar_atoms:
            env = (f"{_environment(burial[atom])} ({burial[atom]})" if atom in burial else '-')
            text = '; '.join(_nb(f"{_short(r['type'])} {r['label']} {r['patom']} "
                                 f"{r['distance']:.2f} Å") for r in partners[atom]) or 'none'
            out += _wrap(text, f"  {atom.get_name().strip():<7}{env:<20}", ' ' * 29)

    # ---- per residue ----------------------------------------------------------------
    if by_residue:
        out += _heading(f"RESIDUES · {len(by_residue)}")
        out.append(f"  {'Residue':<{width}}  {'Class':<13}{'n':>2}  {'Closest':>8}  "
                   f"{'Exposed':<9}Contacts")
        ranked = sorted(by_residue.items(),
                        key=lambda kv: (-len(kv[1]), min(r['distance'] for r in kv[1])))
        for key, items in ranked:
            resname = items[0]['res'].resname.strip()
            cls = _RESIDUE_CLASS.get(resname, ('other',))[0].replace(' residue', '').lower()
            kinds = ', '.join(dict.fromkeys(
                _short(r['type']) + (' (bb)' if r['type'] == 'hydrogen_bonds' and r['backbone']
                                     else '') for r in items))
            closest = min(r['distance'] for r in items)
            lead = (f"  {key:<{width}}  {cls:<13}{len(items):>2}  {closest:>6.2f} Å  "
                    f"{'yes' if key in exposed else '·':<9}")
            out += _wrap(kinds, lead, ' ' * len(lead))

    # ---- validation -----------------------------------------------------------------
    if validate:
        from .validation import validate as run_checks
        report = run_checks(mapper)
        out += _heading('VALIDATION')
        for check in report['checks']:
            lead = f"  {_STATUS[check['status']]:<7}{check['name']:<19}"
            out += _wrap(_nb_pairs(check['detail']), lead, ' ' * len(lead))
        out += [''] + _wrap(report['verdict'], '  → ', '    ')

    # ---- settings and notes -------------------------------------------------------------
    out += _heading('METHOD')
    cutoffs = getattr(mapper, 'detection_cutoffs', {}) or {}
    shown = (_NB + '· ').join(f"{_nb(label)}{_NB}{cutoffs[t]:.1f}"
                              for label, t in _CUTOFF_LABELS if t in cutoffs)
    if shown:
        out += _wrap(shown + ' Å', f"  {'Cutoffs':<15}", ' ' * 17)
    notes = ["Distances are between the named atoms. Atom: bb = backbone, sc = side "
             "chain. Residue names read NAME NUMBER CHAIN.",
             "H-bond grade by donor–acceptor distance (Jeffrey 1997): strong < 2.5 Å, "
             "moderate 2.5–3.2 Å, weak > 3.2 Å. Donor 'either' = a hydroxyl or histidine "
             "that can donate or accept.",
             "Environment = protein heavy atoms within 4.5 Å of the ligand atom "
             "(≤ 4 exposed, 5–9 partly buried, ≥ 10 buried). Exposed residue = solvent "
             "accessible.",
             "Typical distance ranges follow PLIP and the geometry diagram (--diagrams "
             "geometry). For machine-readable tables use --csv or --json."]
    for note in notes:
        out += _wrap(note, '  · ', '    ')
    out += ['', '─' * WIDTH, '']
    text = '\n'.join(out)

    if output_file:
        with open(output_file, 'w', encoding='utf-8') as fh:
            fh.write(text)
    return text
