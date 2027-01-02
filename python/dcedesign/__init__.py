"""dcedesign: experimental designs for discrete choice experiments.

The Python version of the DCE-design MATLAB toolbox. It reads the same
specifications (SPEC.md), has the same options and error identifiers
(AGENTS.md) and writes the same files, so that an AI agent or a researcher can
use either language:

    python -m dcedesign spec.json outputs/design_v1
    python -m dcedesign spec.json "" Check true

    import dcedesign
    info = dcedesign.check("spec.json")
    result = dcedesign.design("spec.json")
    result = dcedesign.evaluate("spec.json", "old_design.csv")
    out = dcedesign.update("pilot_spec.json", "pilot_estimates.json", "pilot_design.csv")
    files = dcedesign.export(result, "outputs")

How the package is built and tested, and what differs from MATLAB on purpose:
python/PLAN.md.
"""
from ._version import __version__
from .errors import DceError
from .check import check
from .evaluate import evaluate
from .design import design
from .update import update
from .simulate import simulate
from .export import export
from .report import report
from .block import block
from .full import full
from .orthogonal import orthogonal
from .ngene import ngene
from .ngd import read_ngd
from .advice import advise
from .selftest import selftest

__all__ = ["__version__", "DceError", "check", "design", "evaluate", "update", "simulate", "export", "report", "block",
           "full", "orthogonal", "ngene", "read_ngd", "advise", "selftest"]
