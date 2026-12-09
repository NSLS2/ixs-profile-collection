"""Launch the GUI inside the IPython session started by ``pixi run alignment-gui``.

Run with ``ipython --profile-dir=. --gui=qt -i alignment_gui/run.py``: IPython loads
the full startup first (so ``RE``, ``sr_curr``, ``crl``, ``hrm2``, ... exist), then this
script opens the window. The shell stays usable. Set ``IXS_ALIGNMENT_GUI_MOCK=1`` to
use the simulated backend (no hardware).
"""
import os
import sys

_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _root not in sys.path:
    sys.path.insert(0, _root)

from alignment_gui import launch  # noqa: E402

_mock = os.environ.get("IXS_ALIGNMENT_GUI_MOCK") == "1"
alignment_window = launch(RE, ns=globals(), mock=_mock)  # noqa: F821  (RE from startup/00)
print("IXS Beamline Alignment Manager open (variable: alignment_window).")
