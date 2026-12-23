"""
Interactive contact network: a self-contained HTML page (inline SVG and a
small script, no downloads, works offline).

The ligand is drawn as its 2D skeleton; each contacting residue is a node
placed next to the atoms it touches and joined to them by one edge per
contact, coloured by interaction type.  Drag residues to tidy the layout,
hover a residue or an edge to trace it, click the legend to hide types, and
download the current view as SVG or PNG.
"""
import html
import json
import os

import numpy as np

from .diagram import INTERACTION_STYLE, _element
from .figure_parts import (colours, contact_list, default_title, ligand_drawing, place_residues,
                           residue_fill, residue_label, type_colour)
from .ligand_charges import atom_display_label

_DASH = {'-': '', '--': '0.28 0.16', ':': '0.04 0.14'}
_BOX = (2.3, 0.78)                                 # residue node, drawing units


def _ligand_svg(drawing, c):
    pts, layout, unit = drawing['pts'], drawing['layout'], drawing['unit']
    line = lambda p, q, w: (f'<line x1="{p[0]:.3f}" y1="{-p[1]:.3f}" x2="{q[0]:.3f}" '
                            f'y2="{-q[1]:.3f}" stroke="{c["ink"]}" stroke-width="{w}" '
                            f'stroke-linecap="round"/>')
    out = []
    for i, j in layout['bonds']:
        out.append(line(pts[i], pts[j], 0.09))
        if (i, j) in layout['double'] or (j, i) in layout['double']:
            d = pts[j] - pts[i]
            normal = np.array([-d[1], d[0]]) / (np.linalg.norm(d) or 1.0)
            inside = [pts[r].mean(axis=0) for r in layout['rings'] if i in r and j in r]
            if np.dot(normal, (inside[0] if inside else pts.mean(axis=0)) - (pts[i] + pts[j]) / 2) < 0:
                normal = -normal
            out.append(line(pts[i] + d * 0.14 + normal * 0.17 * unit,
                            pts[j] - d * 0.14 + normal * 0.17 * unit, 0.065))
    for ring in layout['aromatic']:
        centre = pts[ring].mean(axis=0)
        r = np.linalg.norm(pts[ring] - centre, axis=1).mean() * 0.58
        out.append(f'<circle cx="{centre[0]:.3f}" cy="{-centre[1]:.3f}" r="{r:.3f}" fill="none" '
                   f'stroke="{c["ink"]}" stroke-width="0.05"/>')
    for i, atom in enumerate(drawing['heavy']):
        element = _element(atom)
        plain_lbl, is_chg = atom_display_label(atom, fmt='plain')
        if element != 'C' or is_chg or not layout['neighbours'][i]:
            x, y = pts[i]
            if is_chg:
                info = getattr(atom, '_pandamap_perceived', None) or {}
                el_d = html.escape(element.capitalize())
                chg = int(info.get('charge', 0))
                nh = int(info.get('h_count', 0))
                mag = abs(chg)
                sgn = f"{mag if mag > 1 else ''}{'+' if chg > 0 else '−'}"
                svg_lbl = el_d
                if nh == 1:
                    svg_lbl += 'H'
                elif nh >= 2:
                    svg_lbl += f'H<tspan dy="0.22em" font-size="70%">{nh}</tspan><tspan dy="-0.22em"></tspan>'
                svg_lbl += f'<tspan dy="-0.35em" font-size="72%">{html.escape(sgn)}</tspan>'
                out.append(f'<rect x="{x - 0.48:.3f}" y="{-y - 0.30:.3f}" width="0.96" height="0.60" '
                           f'rx="0.22" fill="{c["paper"]}"/>'
                           f'<text class="atom" style="font-size:0.46px" x="{x:.3f}" y="{-y:.3f}" fill="'
                           f'{c["atoms"].get(element, c["ink"])}">{svg_lbl}</text>')
            else:
                out.append(f'<circle cx="{x:.3f}" cy="{-y:.3f}" r="0.3" fill="{c["paper"]}"/>'
                           f'<text class="atom" x="{x:.3f}" y="{-y:.3f}" fill="'
                           f'{c["atoms"].get(element, c["ink"])}">{html.escape(plain_lbl)}</text>')
    return ''.join(out)


def write_network_html(mapper, output_file='contact_network.html', title=None, theme=None):
    """
    Write the interactive contact network of an analysed mapper (see module
    docstring).  A non-.html extension is replaced by .html.  Returns the path.
    """
    path = os.path.splitext(output_file)[0] + '.html'
    c = colours(theme)
    drawing = ligand_drawing(mapper.ligand_atoms)
    contacts = contact_list(mapper, drawing)
    centre = place_residues(contacts, drawing['pts'], margin=3.6, spacing=1.55)
    multi = len({x['residue'].get_parent().id for x in contacts}) > 1
    keys = list(centre)
    index = {k: n for n, k in enumerate(keys)}
    esc = lambda s: html.escape(str(s), quote=True)

    edges, counts, per_residue = [], {}, {}
    for x in contacts:
        n, itype = index[id(x['residue'])], x['type']
        label, _, style, _ = INTERACTION_STYLE.get(itype, (itype, '', '-', ''))
        counts[itype] = counts.get(itype, 0) + 1
        per_residue.setdefault(n, []).append(label)
        a, (tx, ty) = centre[id(x['residue'])], x['target']
        patom = x['protein_atom'].get_name() if x['protein_atom'] is not None else ''
        tip = (f"{residue_label(x['residue'], multi)} {patom} → {x['ligand_atom'].get_name()}"
               f"{' (ring)' if x['ring'] else ''} · {label} · {x['distance']:.2f} Å")
        edges.append(f'<line class="edge r{n} t-{itype}" data-r="{n}" x1="{a[0]:.3f}" '
                     f'y1="{-a[1]:.3f}" x2="{tx:.3f}" y2="{-ty:.3f}" '
                     f'stroke="{type_colour(c, itype)}" stroke-width="0.09" '
                     f'stroke-dasharray="{_DASH.get(style, "")}" stroke-linecap="round" '
                     f'data-tip="{esc(tip)}" data-focus=".r{n}"/>'
                     + (f'<circle class="edge r{n} t-{itype}" cx="{tx:.3f}" cy="{-ty:.3f}" r="0.14" '
                        f'fill="{type_colour(c, itype)}"/>' if x['ring'] else ''))
    nodes = []
    for k, n in index.items():
        res = next(x['residue'] for x in contacts if id(x['residue']) == k)
        x, y = centre[k]
        _, fill = residue_fill(c, res.resname.strip())
        types = ', '.join(dict.fromkeys(per_residue[n]))
        tip = f"{residue_label(res, True)}: {len(per_residue[n])} contact" \
              f"{'s' if len(per_residue[n]) > 1 else ''} ({types})"
        nodes.append(f'<g class="res r{n}" data-r="{n}" transform="translate({x:.3f} {-y:.3f})" '
                     f'data-tip="{esc(tip)}" data-focus=".r{n}">'
                     f'<rect x="{-_BOX[0] / 2}" y="{-_BOX[1] / 2}" width="{_BOX[0]}" height="{_BOX[1]}" '
                     f'rx="0.2" fill="{fill}" stroke="{c["edge"]}" stroke-width="0.05"/>'
                     f'<text x="0" y="0">{esc(residue_label(res, multi))}</text></g>')
    every = np.vstack([drawing['pts']] + [centre[k] for k in keys]) if keys else drawing['pts']
    lo, hi = every.min(axis=0) - 2.0, every.max(axis=0) + 2.0
    legend = ''.join(
        f'<button data-type="{t}"><span style="background:{type_colour(c, t)}"></span>'
        f'{esc(INTERACTION_STYLE[t][0])} <small>{counts[t]}</small></button>'
        for t in INTERACTION_STYLE if t in counts)
    title = title or default_title(mapper, 'Contact network')
    page = _PAGE.format(
        title=esc(title), paper=c['paper'], ink=c['title'], muted=c['muted'], text=c['text'],
        weight=c['weight'], x=f"{lo[0]:.2f}", y=f"{-hi[1]:.2f}", w=f"{hi[0] - lo[0]:.2f}",
        h=f"{hi[1] - lo[1]:.2f}", ligand=_ligand_svg(drawing, c), edges=''.join(edges),
        nodes=''.join(nodes), legend=legend or '<p>No interactions detected</p>',
        ratio=json.dumps((hi[1] - lo[1]) / (hi[0] - lo[0])),
        filename=esc(os.path.splitext(os.path.basename(path))[0]))
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(page)
    return path


_PAGE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<style>
  body {{ margin: 0; background: {paper}; color: {ink};
         font: 15px/1.4 "Helvetica Neue", Helvetica, Arial, sans-serif; }}
  main {{ max-width: 980px; margin: 0 auto; padding: 24px 16px; text-align: center; }}
  h1 {{ font-size: 22px; font-weight: 500; margin: 0 0 4px; }}
  svg {{ width: 100%; height: auto; display: block; margin: 0 auto; touch-action: none; }}
  svg text {{ font-size: 0.4px; font-weight: {weight}; text-anchor: middle;
             dominant-baseline: central; pointer-events: none; }}
  svg .res text {{ fill: {text}; }}
  svg text.atom {{ font-size: 0.5px; }}
  .res {{ cursor: grab; }} .res.drag {{ cursor: grabbing; }}
  .edge, .res {{ transition: opacity .15s; }}
  svg.focus .edge, svg.focus .res {{ opacity: .12; }}
  svg.focus .on {{ opacity: 1 !important; }}
  .off {{ display: none; }}
  #legend {{ display: flex; flex-wrap: wrap; gap: 6px; justify-content: center; margin: 8px 0; }}
  #legend button, #tools button {{ font: inherit; font-size: 13px; color: {ink};
      background: transparent; border: 1px solid {muted}; border-radius: 14px;
      padding: 3px 10px; cursor: pointer; }}
  #legend button span {{ display: inline-block; width: 10px; height: 10px;
      border-radius: 50%; margin-right: 6px; }}
  #legend button.hidden {{ opacity: .35; text-decoration: line-through; }}
  #legend small {{ color: {muted}; }}
  #tools {{ margin-top: 10px; display: flex; gap: 8px; justify-content: center; }}
  p {{ color: {muted}; font-size: 13px; margin: 6px 0; }}
  #tip {{ position: fixed; display: none; pointer-events: none; max-width: 360px;
         background: {ink}; color: {paper}; padding: 6px 9px; border-radius: 6px;
         font-size: 13px; text-align: left; }}
</style></head>
<body><main>
<h1>{title}</h1>
<svg id="net" xmlns="http://www.w3.org/2000/svg" viewBox="{x} {y} {w} {h}" role="img"
     aria-label="{title}"><rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{paper}"/>
<g id="edges">{edges}</g><g id="ligand">{ligand}</g><g id="nodes">{nodes}</g></svg>
<div id="legend">{legend}</div>
<p>Drag residues to rearrange them; hover a residue or a contact to trace it; click a legend
entry to hide that type.</p>
<div id="tools"><button id="svg-out">Download SVG</button>
<button id="png-out">Download PNG</button></div>
</main>
<div id="tip"></div>
<script>
const svg = document.getElementById('net'), tip = document.getElementById('tip');
let dragging = null;
function clear() {{
  svg.classList.remove('focus');
  svg.querySelectorAll('.on').forEach(e => e.classList.remove('on'));
  tip.style.display = 'none';
}}
svg.querySelectorAll('[data-tip]').forEach(el => {{
  el.addEventListener('mouseenter', () => {{
    if (dragging) return;
    svg.classList.add('focus');
    svg.querySelectorAll(el.dataset.focus).forEach(e => e.classList.add('on'));
  }});
  el.addEventListener('mousemove', ev => {{
    if (dragging) return;
    tip.textContent = el.dataset.tip;
    tip.style.display = 'block';
    tip.style.left = Math.min(ev.clientX + 14, innerWidth - tip.offsetWidth - 8) + 'px';
    tip.style.top = Math.min(ev.clientY + 14, innerHeight - tip.offsetHeight - 8) + 'px';
  }});
  el.addEventListener('mouseleave', clear);
}});
function point(ev) {{
  const p = svg.createSVGPoint();
  p.x = ev.clientX; p.y = ev.clientY;
  return p.matrixTransform(svg.getScreenCTM().inverse());
}}
svg.querySelectorAll('.res').forEach(g => g.addEventListener('pointerdown', ev => {{
  dragging = g; g.classList.add('drag'); g.setPointerCapture(ev.pointerId); clear();
}}));
svg.addEventListener('pointermove', ev => {{
  if (!dragging) return;
  const p = point(ev);
  dragging.setAttribute('transform', `translate(${{p.x}} ${{p.y}})`);
  svg.querySelectorAll(`line.r${{dragging.dataset.r}}`).forEach(l => {{
    l.setAttribute('x1', p.x); l.setAttribute('y1', p.y);
  }});
}});
svg.addEventListener('pointerup', () => {{
  if (dragging) dragging.classList.remove('drag');
  dragging = null;
}});
document.querySelectorAll('#legend button').forEach(b => b.addEventListener('click', () => {{
  b.classList.toggle('hidden');
  svg.querySelectorAll('.t-' + b.dataset.type).forEach(e => e.classList.toggle('off'));
}}));
const W = 2000, H = Math.round(2000 * {ratio});
function source() {{
  clear();
  const copy = svg.cloneNode(true);
  copy.querySelectorAll('.off').forEach(e => e.remove());
  copy.setAttribute('width', W); copy.setAttribute('height', H);
  copy.insertAdjacentHTML('afterbegin', '<style>text{{font:{weight} 0.4px Helvetica,Arial,sans-serif;' +
    'text-anchor:middle;dominant-baseline:central}}.res text{{fill:{text}}}text.atom{{font-size:0.5px}}</style>');
  return new XMLSerializer().serializeToString(copy);
}}
function save(blob, ext) {{
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob); a.download = '{filename}.' + ext; a.click();
}}
document.getElementById('svg-out').onclick = () =>
  save(new Blob([source()], {{type: 'image/svg+xml'}}), 'svg');
document.getElementById('png-out').onclick = () => {{
  const img = new Image();
  img.onload = () => {{
    const canvas = document.createElement('canvas');
    canvas.width = W; canvas.height = H;
    canvas.getContext('2d').drawImage(img, 0, 0, W, H);
    canvas.toBlob(b => save(b, 'png'));
  }};
  img.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(source());
}};
</script>
</body></html>
"""
