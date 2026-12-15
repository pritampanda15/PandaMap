"""
Scene scripts for ChimeraX and PyMOL: PandaMap writes the commands, you run
them, and the molecular viewer renders the picture (ray-traced, with your own
lighting and view).

The scene shows the protein as a transparent cartoon, the ligand and the
residues it contacts as sticks with labels, and every contact as a dashed
line coloured by interaction type (ring contacts go to the ring centre;
water bridges run through the water).  The last line saves a PNG next to
the script (same name, .png); edit the view first if you like.

    chimerax site_chimerax.cxc       (or: open site_chimerax.cxc in ChimeraX)
    pymol site_pymol.pml             (or: File > Run Script in PyMOL)
"""
import os

from matplotlib.colors import to_rgb

from .diagram import INTERACTION_STYLE, _PRIORITY, _RING_TYPES, _smallest_ring
from .figure_parts import colours, default_title, ligand_drawing, type_colour

_LIGAND_CARBON = '#f08c00'


def _scene(mapper, theme):
    """Contacts as (type, [points]) chains, strongest types first: each point is
    ('atom', atom) or ('centroid', xyz)."""
    c = colours(theme)
    drawing = ligand_drawing(mapper.ligand_atoms)
    neighbours = drawing['layout']['neighbours']
    chains, residues = [], []
    for itype, items in mapper.interactions.items():
        for contact in items:
            res, latom, patom = (contact.get('protein_residue'), contact.get('ligand_atom'),
                                 contact.get('protein_atom'))
            if res is None or latom is None or patom is None:
                continue
            if res not in residues:
                residues.append(res)
            ring = _smallest_ring(drawing['index_of'](latom), neighbours) if itype in _RING_TYPES else None
            start = ('centroid', drawing['xyz'][ring].mean(axis=0)) if ring else ('atom', latom)
            waters = [w['O'] for w in contact.get('water_residues') or [] if 'O' in w]
            chains.append((itype, [start] + [('atom', w) for w in waters] + [('atom', patom)]))
    residues.sort(key=lambda r: (r.get_parent().id, r.id[1], r.id[2]))
    chains.sort(key=lambda ch: _PRIORITY.get(ch[0], 99))
    return c, chains, residues


def _residue_ids(residues):
    """chain -> 'resnum[icode]' list, in input order."""
    out = {}
    for res in residues:
        out.setdefault(res.get_parent().id, []).append(f"{res.id[1]}{res.id[2].strip()}")
    return out


def _image(path):
    return os.path.abspath(os.path.splitext(path)[0] + '.png')


def _scene_structure_path(mapper, script_path):
    """Return a PDB/CIF path containing both protein and ligand for 3D viewers."""
    if getattr(mapper, 'ligand_file', None) or not os.path.isfile(str(mapper.structure_file)):
        from Bio.PDB import PDBIO
        merged = os.path.splitext(script_path)[0] + '_complex.pdb'
        io_obj = PDBIO()
        io_obj.set_structure(mapper.structure)
        io_obj.save(merged)
        return os.path.abspath(merged)
    return os.path.abspath(str(mapper.structure_file))


def write_chimerax_script(mapper, output_file='scene_chimerax.cxc', theme=None, image=None):
    """
    Write a ChimeraX command script (.cxc) of the contacts.  ``image`` is the
    PNG the script saves (default: next to the script).  Returns the path.
    """
    path = os.path.splitext(output_file)[0] + '.cxc'
    c, chains, residues = _scene(mapper, theme)
    lig = mapper.ligand_residue

    def spec(atom):
        res = atom.get_parent()
        chain = res.get_parent().id.strip()
        return f"{'/' + chain if chain else ''}:{res.id[1]}{res.id[2].strip()}@{atom.get_name()}"

    lig_chain = lig.get_parent().id.strip()
    lig_spec = f"{'/' + lig_chain if lig_chain else ''}:{lig.id[1]}{lig.id[2].strip()}"
    site = ' '.join(f"{'/' + ch.strip() if ch.strip() else ''}:{','.join(ids)}"
                    for ch, ids in _residue_ids(residues).items())
    lines = [f"# PandaMap scene: {default_title(mapper, 'Contacts')}",
             "# Run in ChimeraX: open this file (or: chimerax <this file>)",
             f'open "{_scene_structure_path(mapper, path)}"',
             "hide atoms", "show cartoons", "color lightgray target c",
             "transparency 70 target c",
             f"show {lig_spec} atoms", f"style {lig_spec} stick",
             f"color {lig_spec} {_LIGAND_CARBON} target a", f"color {lig_spec} byhetero"]
    if site:
        lines += [f"show {site} atoms", f"style {site} stick", f"color {site} gray target a",
                  f"color {site} byhetero", f"label {site} residues height 0.7 color black"]
    lines.append("distance style radius 0.06 dashes 9 decimalPlaces 1")
    markers, measured = {}, set()                 # ring centre -> marker model id; pairs drawn
    for itype, points in chains:
        names = []
        for kind, value in points:
            if kind == 'centroid':
                key = tuple(round(float(v), 2) for v in value)
                if key not in markers:
                    markers[key] = f"#{51 + len(markers)}"      # one marker per model: '#51' is one atom
                    lines.append(f"marker {markers[key]} position {key[0]},{key[1]},{key[2]} "
                                 f"color gray radius 0.25")
                names.append(markers[key])
            else:
                if value.get_parent().id[0] == 'W':
                    lines.append(f"show {spec(value)} atoms; style {spec(value)} sphere")
                names.append(spec(value))
        # a marker first ('#51 /A:738@OE2') would read as one hierarchical spec, so it goes last
        pairs = [' '.join(sorted((a, b), key=lambda n: n.startswith('#')))
                 for a, b in zip(names, names[1:])]
        pairs = [p for p in pairs if p not in measured]   # ChimeraX refuses a second one
        if pairs:
            lines.append(f"# {INTERACTION_STYLE.get(itype, (itype,))[0]}")   # own line: '#' is a model
            lines += [f"distance {p} color {type_colour(c, itype)}" for p in pairs]
            measured.update(pairs)
    lines += [f"view {lig_spec} {site}".rstrip(), "lighting soft", "graphics silhouettes true",
              f"set bgColor {c['paper']}",
              f'save "{image or _image(path)}" width 2000 supersample 3', ""]
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(lines))
    return path


def write_pymol_script(mapper, output_file='scene_pymol.pml', theme=None, image=None):
    """
    Write a PyMOL script (.pml) of the contacts.  ``image`` is the PNG the
    script saves (default: next to the script).  Returns the path.
    """
    path = os.path.splitext(output_file)[0] + '.pml'
    c, chains, residues = _scene(mapper, theme)
    lig = mapper.ligand_residue

    def sel(res, atom=None):
        # shortcut: atom names with quotes or spaces are not escaped (rare in PDB files)
        chain = res.get_parent().id.strip() or '""'
        text = f"complex and chain {chain} and resi {res.id[1]}{res.id[2].strip()}"
        return f"({text} and name {atom.get_name()})" if atom is not None else f"({text})"

    rgb = lambda colour: '[' + ', '.join(f"{v:.3f}" for v in to_rgb(colour)) + ']'
    used = list(dict.fromkeys(t for t, _ in chains))
    lines = [f"# PandaMap scene: {default_title(mapper, 'Contacts')}",
             "# Run in PyMOL: File > Run Script (or: pymol <this file>)",
             f'load "{_scene_structure_path(mapper, path)}", complex',
             "hide everything", "show cartoon, complex", "color grey80, complex",
             "set cartoon_transparency, 0.7",
             f"select pm_ligand, {sel(lig)}", "show sticks, pm_ligand",
             f"set_color pm_ligand_c, {rgb(_LIGAND_CARBON)}",
             "color pm_ligand_c, pm_ligand and elem C", "color atomic, pm_ligand and not elem C"]
    if residues:
        lines += [f"select pm_site, {' or '.join(sel(r) for r in residues)}",
                  "show sticks, pm_site", "color grey60, pm_site and elem C",
                  "color atomic, pm_site and not elem C",
                  'label pm_site and name CA, "%s %s" % (resn, resi)', "set label_size, 18"]
    lines += [f"set_color pm_{t}, {rgb(type_colour(c, t))}" for t in used]
    lines += ["set dash_gap, 0.35", "set dash_radius, 0.06", "set dash_round_ends, 1",
              "set label_color, black"]
    centroids = {}                                 # ring centre -> pseudoatom
    for n, (itype, points) in enumerate(chains, 1):
        names = []
        for kind, value in points:
            if kind == 'centroid':
                key = tuple(round(float(v), 2) for v in value)
                if key not in centroids:
                    name = centroids[key] = f"pm_ring{len(centroids) + 1}"
                    lines += [f"pseudoatom {name}, pos=[{key[0]}, {key[1]}, {key[2]}]",
                              f"show spheres, {name}", f"set sphere_scale, 0.25, {name}",
                              f"color grey50, {name}"]
                names.append(centroids[key])
            else:
                res = value.get_parent()
                if res.id[0] == 'W':
                    lines.append(f"show spheres, {sel(res, value)}")
                    lines.append(f"set sphere_scale, 0.3, {sel(res, value)}")
                names.append(sel(res, value))
        for k, (a, b) in enumerate(zip(names, names[1:])):
            obj = f"pm_{itype}_{n}{'_' + str(k) if len(names) > 2 else ''}"
            lines += [f"distance {obj}, {a}, {b}", f"set dash_color, pm_{itype}, {obj}",
                      f"hide labels, {obj}"]
    lines += ["group pm_contacts, pm_*_*", "orient pm_ligand", f"set bg_rgb, {rgb(c['paper'])}",
              "set ray_opaque_background, 1",
              f'png "{image or _image(path)}", width=2000, height=1500, dpi=300, ray=1',
              ""]
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(lines))
    return path
