"""
Jupyter Notebook & Interactive Python helpers for PandaMap.

Provides rich inline display objects (:class:`PandaMapDisplay` implementing
``_repr_png_`` and ``_repr_svg_``) and one-line plotting functions that work
cleanly in Jupyter Notebook, JupyterLab, VS Code Notebooks, and Google Colab
without manual temporary-file management:

.. code-block:: python

    import pandamap as pm

    # Display any of PandaMap's 36 diagram styles inline in one line
    pm.show_diagram("example/1m17.pdb", ligand="AQ4", style="pharmacophore")
    pm.show_diagram("example/1m17.pdb", ligand="AQ4", style="origami")

    # Display or save individual Publication Plate panels ('a'/'2d', 'b'/'matrix',
    # 'c'/'distances', 'd'/'diagnostics')
    pm.show_publication_panel("example/1m17.pdb", panel="c", ligand="AQ4")

    # Display or save individual MD / AMBER Trajectory Timeline panels
    # ('a'/'occupancy', 'b'/'contacts', 'c'/'score')
    pm.show_trajectory_panel("pandamap_traj/", panel="b")
"""
import os
import tempfile

from .core import HybridProtLigMapper
from .pub_figure import draw_publication_panel, draw_publication_plate
from .report_figure import draw_report_figure, draw_report_panel
from .trajectory import draw_trajectory_panel, draw_trajectory_timeline


class PandaMapDisplay:
    """
    Rich display wrapper returned by ``show_*`` helpers.

    Implements IPython/Jupyter ``_repr_png_()`` and ``_repr_svg_()`` hooks so
    returning it from a notebook cell renders the figure inline immediately.
    Also provides :meth:`save` to write the rendered image to disk at any time.
    """

    def __init__(self, data, fmt='png', path=None, caption=None, panel_paths=None):
        self.data = data
        self.fmt = (fmt or 'png').lstrip('.').lower()
        self.path = path
        self.caption = caption
        self.panel_paths = dict(panel_paths or {})

    def _repr_png_(self):
        return self.data if self.fmt == 'png' else None

    def _repr_svg_(self):
        if self.fmt == 'svg':
            return self.data.decode('utf-8') if isinstance(self.data, bytes) else str(self.data)
        return None

    def save(self, output_file):
        """Write the rendered figure bytes to ``output_file`` and return its path."""
        out_dir = os.path.dirname(os.path.abspath(output_file))
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        mode = 'wb' if isinstance(self.data, bytes) else 'w'
        kwargs = {} if mode == 'wb' else {'encoding': 'utf-8'}
        with open(output_file, mode, **kwargs) as fh:
            fh.write(self.data)
        self.path = output_file
        return output_file

    def __repr__(self):
        size = len(self.data) if self.data is not None else 0
        extra = f", path={self.path!r}" if self.path else ""
        return f"<PandaMapDisplay format={self.fmt!r}, bytes={size}{extra}>"


def _ensure_mapper(source, ligand=None, chain=None, resnum=None, protein_file=None,
                   protonate=False, ph=7.4, charge_overrides=None, smiles=None,
                   use_dssp=False, **mapper_kwargs):
    """Accept either an existing ``HybridProtLigMapper`` or a structure path."""
    if isinstance(source, HybridProtLigMapper):
        mapper = source
        if not getattr(mapper, 'interactions', None) or not any(mapper.interactions.values()):
            mapper.detect_interactions()
            mapper.calculate_realistic_solvent_accessibility()
        return mapper

    if protein_file is not None:
        mapper = HybridProtLigMapper(
            protein_file,
            ligand_file=str(source),
            ligand_resname=ligand,
            ligand_chain=chain,
            ligand_resnum=resnum,
            protonate=protonate,
            ph=ph,
            charge_overrides=charge_overrides,
            smiles=smiles,
            **mapper_kwargs,
        )
    else:
        mapper = HybridProtLigMapper(
            str(source),
            ligand_resname=ligand,
            ligand_chain=chain,
            ligand_resnum=resnum,
            protonate=protonate,
            ph=ph,
            charge_overrides=charge_overrides,
            smiles=smiles,
            **mapper_kwargs,
        )
    mapper.detect_interactions()
    if use_dssp:
        try:
            mapper.calculate_dssp_solvent_accessibility()
        except Exception:
            mapper.calculate_realistic_solvent_accessibility()
    else:
        mapper.calculate_realistic_solvent_accessibility()
    return mapper


def _render_to_display(render_fn, fmt='png', save=None):
    fmt_clean = (fmt or 'png').lstrip('.').lower()
    if fmt_clean not in ('png', 'svg'):
        raise ValueError(f"Notebook display format must be 'png' or 'svg' (got {fmt!r}).")

    if save is not None:
        res = render_fn(save)
        with open(save, 'rb') as fh:
            raw = fh.read()
        ext = os.path.splitext(save)[1].lstrip('.').lower() or fmt_clean
        caption = res.get('caption') if isinstance(res, dict) else None
        panel_paths = res.get('panel_paths') if isinstance(res, dict) else None
        return PandaMapDisplay(raw, fmt=ext, path=save, caption=caption, panel_paths=panel_paths)

    with tempfile.TemporaryDirectory(prefix='pandamap_nb_') as tmpdir:
        tmp_out = os.path.join(tmpdir, f'figure.{fmt_clean}')
        res = render_fn(tmp_out)
        if not os.path.isfile(tmp_out):
            return None
        with open(tmp_out, 'rb') as fh:
            raw = fh.read()
        caption = res.get('caption') if isinstance(res, dict) else None
        return PandaMapDisplay(raw, fmt=fmt_clean, path=None, caption=caption)


def show_diagram(
    source,
    style='modern',
    ligand=None,
    chain=None,
    resnum=None,
    protein_file=None,
    dpi=180,
    format='png',
    save=None,
    title=None,
    color_scheme=None,
    protonate=False,
    ph=7.4,
    charge_overrides=None,
    smiles=None,
    **viz_kwargs,
):
    """
    Render any of PandaMap's 36 single-structure diagram styles (``'modern'``,
    ``'classic'``, ``'3d'``, ``'pharmacophore'``, ``'contour'``, ``'chord'``,
    ``'energy'``, ``'growth'``, ``'strain'``, ``'origami'``, ``'torque'``,
    ``'desolv'``, ``'bioisostere'``, ``'coop'``, etc.) directly inline in a
    Jupyter Notebook.

    ``source`` may be either an analyzed :class:`HybridProtLigMapper` or a
    structure file path (``.pdb``, ``.cif``, ``.pdbqt``).  Pass ``save=`` to
    also write the figure permanently to disk.
    """
    mapper = _ensure_mapper(
        source, ligand=ligand, chain=chain, resnum=resnum,
        protein_file=protein_file, protonate=protonate, ph=ph,
        charge_overrides=charge_overrides, smiles=smiles,
    )
    viz_kwargs.setdefault('interactive', False)

    def _draw(path):
        return mapper.visualize(
            output_file=path, style=style, dpi=dpi, title=title,
            color_scheme=color_scheme, smiles=smiles, **viz_kwargs,
        )

    return _render_to_display(_draw, fmt=format, save=save)


def show_publication_plate(
    source,
    journal='nature',
    dpi=180,
    format='png',
    save=None,
    save_panels=False,
    panels=None,
    title=None,
    color_scheme=None,
    confidence=None,
    ligand=None,
    chain=None,
    resnum=None,
    protein_file=None,
    protonate=False,
    ph=7.4,
):
    """Display the 4-panel Publication Plate inline in Jupyter (optionally saving panels)."""
    mapper = _ensure_mapper(
        source, ligand=ligand, chain=chain, resnum=resnum,
        protein_file=protein_file, protonate=protonate, ph=ph,
    )

    def _draw(path):
        return draw_publication_plate(
            mapper, output_file=path, journal=journal, dpi=dpi,
            title=title, color_scheme=color_scheme, confidence=confidence,
            write_caption=bool(save), save_panels=save_panels, panels=panels,
        )

    return _render_to_display(_draw, fmt=format, save=save)


def show_publication_panel(
    source,
    panel='a',
    dpi=180,
    format='png',
    save=None,
    title=None,
    color_scheme=None,
    confidence=None,
    figsize=None,
    show_legend=True,
    ligand=None,
    chain=None,
    resnum=None,
    protein_file=None,
    protonate=False,
    ph=7.4,
):
    """
    Display a single panel (``'a'``/``'2d'``, ``'b'``/``'matrix'``,
    ``'c'``/``'distances'``, ``'d'``/``'diagnostics'``) from the Publication
    Plate inline in Jupyter, with optional ``save=`` path.
    """
    mapper = _ensure_mapper(
        source, ligand=ligand, chain=chain, resnum=resnum,
        protein_file=protein_file, protonate=protonate, ph=ph,
    )

    def _draw(path):
        return draw_publication_panel(
            mapper, panel=panel, output_file=path, dpi=dpi, title=title,
            color_scheme=color_scheme, confidence=confidence,
            figsize=figsize, show_legend=show_legend,
        )

    return _render_to_display(_draw, fmt=format, save=save)


def show_report_figure(
    source,
    dpi=180,
    format='png',
    save=None,
    save_panels=False,
    panels=None,
    ligand=None,
    chain=None,
    resnum=None,
    protein_file=None,
    protonate=False,
    ph=7.4,
):
    """Display the 5-panel graphical interaction report inline in Jupyter."""
    mapper = _ensure_mapper(
        source, ligand=ligand, chain=chain, resnum=resnum,
        protein_file=protein_file, protonate=protonate, ph=ph,
    )

    def _draw(path):
        return draw_report_figure(
            mapper, output_file=path, dpi=dpi,
            save_panels=save_panels, panels=panels,
        )

    return _render_to_display(_draw, fmt=format, save=save)


def show_report_panel(
    source,
    panel='a',
    dpi=180,
    format='png',
    save=None,
    title=None,
    figsize=None,
    ligand=None,
    chain=None,
    resnum=None,
    protein_file=None,
    protonate=False,
    ph=7.4,
):
    """
    Display a single panel (``'a'``..``'e'``) from the 5-panel graphical
    interaction report inline in Jupyter.
    """
    mapper = _ensure_mapper(
        source, ligand=ligand, chain=chain, resnum=resnum,
        protein_file=protein_file, protonate=protonate, ph=ph,
    )

    def _draw(path):
        return draw_report_panel(
            mapper, panel=panel, output_file=path, dpi=dpi,
            title=title, figsize=figsize,
        )

    return _render_to_display(_draw, fmt=format, save=save)


def show_trajectory_timeline(
    source,
    occupancy_csv=None,
    snapshots=None,
    dpi=180,
    format='png',
    save=None,
    save_panels=False,
    panels=None,
    title=None,
):
    """
    Display the 3-panel MD / AMBER Trajectory Timeline inline in Jupyter.
    ``source`` may be a trajectory output directory or ``trajectory_summary.csv``.
    """
    def _draw(path):
        return draw_trajectory_timeline(
            source, occupancy_csv=occupancy_csv, snapshots=snapshots,
            output_file=path, title=title, dpi=dpi,
            save_panels=save_panels, panels=panels,
        )

    return _render_to_display(_draw, fmt=format, save=save)


def show_trajectory_panel(
    source,
    panel='a',
    occupancy_csv=None,
    snapshots=None,
    dpi=180,
    format='png',
    save=None,
    title=None,
    figsize=None,
):
    """
    Display a single panel (``'a'``/``'occupancy'``, ``'b'``/``'contacts'``,
    ``'c'``/``'score'``) from the MD / AMBER Trajectory Timeline inline in
    Jupyter. ``source`` may be a trajectory output directory or
    ``trajectory_summary.csv``.
    """
    def _draw(path):
        return draw_trajectory_panel(
            source, occupancy_csv=occupancy_csv, panel=panel,
            snapshots=snapshots, output_file=path, title=title,
            dpi=dpi, figsize=figsize,
        )

    return _render_to_display(_draw, fmt=format, save=save)
