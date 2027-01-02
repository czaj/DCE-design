"""What is planned and not yet written: every stub is a skipped test that names its work package."""
import numpy as np
import pytest

import dcedesign
from dcedesign import advice, crit, identify, laplace, panel, panelpolish
from dcedesign.search import candidates, exhaustive, initial, kick, localsearch, model, multistart, precheck, rowexchange

# The public functions have the names of their modules (dcedesign.design is the function, as in MATLAB);
# a module itself is reached with "from dcedesign.design import ..." or importlib.
STUBS = [
    (lambda: dcedesign.design({}), "design"), (lambda: dcedesign.export({}), "export"), (lambda: dcedesign.report({}), "report"),
    (lambda: dcedesign.block(np.zeros((4, 2)), 2), "block"), (lambda: dcedesign.full({}), "full"),
    (lambda: dcedesign.orthogonal({}), "orthogonal"), (lambda: dcedesign.ngene(""), "ngene"), (lambda: dcedesign.read_ngd("x.ngd"), "read_ngd"),
    (lambda: dcedesign.simulate({}), "simulate"), (lambda: dcedesign.selftest("all"), "selftest"),
    (lambda: advice.advice(None), "advice.advice"), (lambda: advice.advise({}), "advise"),
    (lambda: identify.identify(None), "identify"), (lambda: crit.critgrad(None, None, "d"), "crit.critgrad"),
    (lambda: panel.panelinfo(None, None, None, 0, 0), "panel.panelinfo"), (lambda: panel.panelis(*[None] * 8), "panel.panelis"),
    (lambda: panelpolish.panelpolish(*[None] * 5), "panelpolish"), (lambda: laplace.lapinfo(None, None), "laplace.lapinfo"),
    (lambda: laplace.lapdesign(None, None, None, None), "laplace.lapdesign"),
    (lambda: model.search_model(None, None), "search.model"), (lambda: precheck.precheck(None, False), "search.precheck"),
    (lambda: initial.initial_design(None, None), "search.initial"), (lambda: kick.kick(None, None, None, 1), "search.kick"),
    (lambda: candidates.candidate_pool(None, None, None), "search.candidates"),
    (lambda: localsearch.local_search(None, None, None, None), "search.localsearch"),
    (lambda: rowexchange.row_exchange(None, None, None, None, None), "search.rowexchange"),
    (lambda: exhaustive.exhaustive_search(None, None, None), "search.exhaustive"),
    (lambda: multistart.multistart_search(None, None), "search.multistart"),
]


@pytest.mark.parametrize("call, name", STUBS, ids=[n for _, n in STUBS])
def test_stub(call, name):
    try:
        call()
    except NotImplementedError as err:
        pytest.skip(str(err))
    except Exception:
        pass  # the work package is done: the call fails on these dummy arguments, its own tests cover it


def test_public_names():
    for name in ("check", "design", "evaluate", "simulate", "export", "report", "block", "full", "orthogonal", "ngene",
                 "read_ngd", "selftest", "DceError"):
        assert hasattr(dcedesign, name)
