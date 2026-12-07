"""
Declarative chart specs of the contacts, for notebooks and web pages.

* Vega-Lite (``write_vega_lite``): a ``.vl.json`` spec with the contacts
  inline - a residue x ligand-part bubble matrix next to a distance strip,
  linked through a clickable legend - plus an ``.html`` page that renders it.
  The spec also opens in the Vega editor, Observable, JupyterLab or Altair
  (``alt.Chart.from_dict``).
* Plotly (``write_plotly_html``): the same two panels as a Plotly figure,
  saved as ``.json`` (``plotly.io.read_json``) plus an ``.html`` page.

Both write plain JSON, so no Python package is needed; the pages load
vega-embed or plotly.js from a CDN and so need an internet connection.
"""
import html
import json
import os

from .chord_diagram import chord_data
from .diagram import INTERACTION_STYLE
from .figure_parts import colours, default_title, type_colour

VEGA_LITE_SCHEMA = 'https://vega.github.io/schema/vega-lite/v5.json'
_VEGA_SCRIPTS = ('https://cdn.jsdelivr.net/npm/vega@5', 'https://cdn.jsdelivr.net/npm/vega-lite@5',
                 'https://cdn.jsdelivr.net/npm/vega-embed@6')
_PLOTLY_SCRIPT = 'https://cdn.plot.ly/plotly-2.35.2.min.js'


def contact_table(mapper):
    """
    One row per contact: ``residue``, ``part`` (ligand atom or ring),
    ``type``, ``type_label``, ``distance`` and ``detail``; plus the residue
    and part orders and the colour of each type used.
    """
    nodes, links = chord_data(mapper)
    rows = [{'residue': nodes[ln['residue']]['label'], 'part': nodes[ln['ligand']]['label'],
             'type': ln['type'], 'type_label': INTERACTION_STYLE.get(ln['type'], (ln['type'],))[0],
             'distance': round(float(ln['distance']), 2), 'detail': ln['text']} for ln in links]
    order = lambda side: [nodes[i]['label'] for i in sorted(
        {ln[side] for ln in links}, key=lambda i: nodes[i]['order'])]
    return rows, order('residue'), order('ligand')


def _types(c, rows):
    used = [t for t in INTERACTION_STYLE if any(r['type'] == t for r in rows)]
    used += sorted({r['type'] for r in rows} - set(used))
    return ([INTERACTION_STYLE.get(t, (t,))[0] for t in used], [type_colour(c, t) for t in used])


def vega_lite_spec(mapper, title=None, theme=None):
    """The Vega-Lite spec (a dict) of an analysed mapper's contacts."""
    c = colours(theme)
    rows, residues, parts = contact_table(mapper)
    labels, palette = _types(c, rows)
    colour = {'field': 'type_label', 'type': 'nominal', 'title': 'Interaction',
              'scale': {'domain': labels, 'range': palette}}
    pick = {'condition': {'param': 'pick', 'value': 0.9}, 'value': 0.08}
    tooltip = [{'field': 'detail', 'title': 'Contact'},
               {'field': 'type_label', 'title': 'Type'},
               {'field': 'distance', 'title': 'Distance (Å)', 'format': '.2f'}]
    y = {'field': 'residue', 'type': 'nominal', 'sort': residues, 'title': None}
    return {
        '$schema': VEGA_LITE_SCHEMA,
        'title': title or default_title(mapper, 'Contacts'),
        'background': c['paper'],
        'config': {'view': {'stroke': None}, 'font': 'Helvetica, Arial, sans-serif',
                   'title': {'color': c['title'], 'fontSize': 16, 'fontWeight': 'normal'},
                   'axis': {'labelColor': c['text'], 'titleColor': c['text'],
                            'gridColor': c['muted'], 'gridOpacity': 0.2, 'domainColor': c['muted']},
                   'legend': {'labelColor': c['text'], 'titleColor': c['text']}},
        'data': {'values': rows},
        # the clickable legend must belong to the view that defines the selection
        'resolve': {'legend': {'color': 'independent'}},
        'hconcat': [
            {'params': [{'name': 'pick', 'select': {'type': 'point', 'fields': ['type_label']},
                         'bind': 'legend'}],
             'width': max(160, 32 * len(parts)), 'height': max(160, 22 * len(residues)),
             'mark': {'type': 'circle', 'stroke': c['paper'], 'strokeWidth': 0.8},
             'encoding': {
                 'x': {'field': 'part', 'type': 'nominal', 'sort': parts,
                       'title': 'Ligand atom or ring', 'axis': {'labelAngle': -45}},
                 'y': y, 'color': colour, 'opacity': pick, 'tooltip': tooltip,
                 'size': {'field': 'distance', 'type': 'quantitative', 'title': 'Distance (Å)',
                          'scale': {'domain': [2.5, 6.0], 'range': [520, 40]}}}},
            {'width': 220, 'height': max(160, 22 * len(residues)),
             'mark': {'type': 'point', 'filled': True, 'size': 70},
             'encoding': {
                 'x': {'field': 'distance', 'type': 'quantitative', 'title': 'Distance (Å)',
                       'scale': {'zero': False}},
                 'y': dict(y, axis=None), 'color': dict(colour, legend=None), 'opacity': pick,
                 'tooltip': tooltip}},
        ],
    }


def _stem(output_file):
    stem = os.path.splitext(output_file)[0]
    return stem[:-3] if stem.endswith('.vl') else stem


def _page(title, c, body, scripts):
    tags = ''.join(f'<script src="{s}"></script>' for s in scripts)
    return (f'<!DOCTYPE html>\n<html lang="en"><head><meta charset="utf-8">'
            f'<meta name="viewport" content="width=device-width, initial-scale=1">'
            f'<title>{html.escape(title)}</title>{tags}</head>'
            f'<body style="margin:0;padding:24px 16px;background:{c["paper"]};'
            f'font-family:Helvetica,Arial,sans-serif">{body}</body></html>\n')


def _inline(obj):
    """JSON safe to embed in a <script> element."""
    return json.dumps(obj, ensure_ascii=False).replace('</', '<\\/')


def _write(path, text):
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(text)
    return path


def write_vega_lite(mapper, output_file='contacts.vl.json', title=None, theme=None):
    """
    Write ``<stem>.vl.json`` (the spec) and ``<stem>.html`` (a page that
    renders it).  Returns the path of the page.
    """
    spec = vega_lite_spec(mapper, title=title, theme=theme)
    stem = _stem(output_file)
    _write(stem + '.vl.json', json.dumps(spec, indent=1, ensure_ascii=False))
    body = (f'<div id="vis"></div><script>vegaEmbed("#vis", '
            f'{_inline(spec)}, {{actions: true}});</script>')
    return _write(stem + '.html', _page(spec['title'], colours(theme), body, _VEGA_SCRIPTS))


def plotly_figure(mapper, title=None, theme=None):
    """The Plotly figure (a dict with ``data`` and ``layout``) of an analysed mapper."""
    c = colours(theme)
    rows, residues, parts = contact_table(mapper)
    labels, palette = _types(c, rows)
    data = []
    for label, colour in zip(labels, palette):
        group = [r for r in rows if r['type_label'] == label]
        hover = [f"{r['detail']}<br>{label} · {r['distance']:.2f} Å" for r in group]
        common = {'type': 'scatter', 'mode': 'markers', 'name': label, 'legendgroup': label,
                  'y': [r['residue'] for r in group], 'text': hover, 'hoverinfo': 'text'}
        data.append(dict(common, x=[r['part'] for r in group], marker={
            'color': colour, 'opacity': 0.85, 'line': {'color': c['paper'], 'width': 1},
            'size': [max(6.0, 30 - 7 * (r['distance'] - 2.5)) for r in group]}))
        data.append(dict(common, x=[r['distance'] for r in group], xaxis='x2',
                         showlegend=False, marker={'color': colour, 'size': 9}))
    axis = {'color': c['text'], 'gridcolor': 'rgba(134,142,150,0.2)', 'zeroline': False}
    return {'data': data, 'layout': {
        'title': {'text': title or default_title(mapper, 'Contacts'), 'font': {'color': c['title']}},
        'paper_bgcolor': c['paper'], 'plot_bgcolor': c['paper'], 'font': {'color': c['text']},
        'height': max(420, 26 * len(residues) + 200), 'hovermode': 'closest',
        'legend': {'title': {'text': 'Interaction'}, 'itemsizing': 'constant'},
        'xaxis': dict(axis, domain=[0, 0.68], title={'text': 'Ligand atom or ring'},
                      categoryorder='array', categoryarray=parts, type='category'),
        'xaxis2': dict(axis, domain=[0.74, 1], title={'text': 'Distance (Å)'}),
        'yaxis': dict(axis, categoryorder='array', categoryarray=residues[::-1], type='category'),
    }}


def write_plotly_html(mapper, output_file='contacts.html', title=None, theme=None):
    """
    Write ``<stem>.json`` (the figure) and ``<stem>.html`` (a page that
    renders it).  Returns the path of the page.
    """
    figure = plotly_figure(mapper, title=title, theme=theme)
    stem = _stem(output_file)
    _write(stem + '.json', json.dumps(figure, indent=1, ensure_ascii=False))
    body = (f'<div id="plot"></div><script>const fig = {_inline(figure)};'
            f'Plotly.newPlot("plot", fig.data, fig.layout, {{responsive: true, '
            f'toImageButtonOptions: {{format: "svg"}}}});</script>')
    return _write(stem + '.html', _page(figure['layout']['title']['text'], colours(theme), body,
                                        (_PLOTLY_SCRIPT,)))
