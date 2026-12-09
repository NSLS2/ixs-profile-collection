"""IXS Beamline Alignment Manager: GUI for the Beamline_Setup alignment sequence."""

__version__ = "0.1.0"


def launch(RE, ns=None, mock=False, settings=None):
    """Open the GUI inside an IPython session that owns ``RE``.

    ``ns`` is the IPython user namespace (``globals()``). With ``mock=True`` a
    simulated backend is used and no hardware is touched.
    """
    from .ui.app import launch as _launch
    return _launch(RE, ns, mock=mock, settings=settings)
