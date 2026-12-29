"""
Safe Matplotlib backend selection for PandaMap.

PandaMap runs both in headless CLI/CI servers (where ``Agg`` avoids GUI window
errors) and interactively inside Jupyter notebooks (where unconditionally
calling ``matplotlib.use('Agg')`` would clobber ``matplotlib_inline`` /
``ipympl`` / ``nbAgg``).  Call :func:`use_agg_unless_notebook` before importing
``matplotlib.pyplot``.
"""
import matplotlib

_NOTEBOOK_BACKEND_TOKENS = ('inline', 'nbagg', 'ipympl', 'widget')


def use_agg_unless_notebook():
    """Select ``Agg`` unless an interactive notebook backend is already active."""
    try:
        current = str(matplotlib.get_backend() or '').lower()
    except Exception:
        current = ''
    if any(tok in current for tok in _NOTEBOOK_BACKEND_TOKENS):
        return current
    matplotlib.use('Agg')
    return 'Agg'
