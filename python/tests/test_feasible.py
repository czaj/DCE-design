"""Regressors, feasibility of choice tasks and task informations against MATLAB."""
import numpy as np
import pytest

import reference as ref
from dcedesign.compile import compile_spec
from dcedesign.draws import Draws
from dcedesign.feasible import dups, rowok
from dcedesign.info import rowinfo
from dcedesign.regressors import X

pytestmark = pytest.mark.skipif(not ref.have_reference(), reason="tests/reference is missing: run dce_dev_reference in MATLAB")
IDS = [c for c in ref.case_ids() if "tasks" in ref.case(c)]


def tasks_of(c, C):
    t = c["tasks"]
    return ref.all_tasks(C.L) if t["complete"] else ref.arr(t["D"]).astype(int) - 1


@pytest.mark.parametrize("cid", IDS)
def test_rowok_and_dups(cid):
    c = ref.case(cid)
    C = compile_spec(c["compiledFrom"])
    D = tasks_of(c, C)
    assert D.shape[0] == c["tasks"]["n"]
    ok, why = rowok(C, D, True)
    assert np.array_equal(why, ref.vec(c["tasks"]["why"]))
    assert np.array_equal(ok, why == 0)
    assert np.array_equal(np.flatnonzero(dups(C, D)), ref.idx(c["tasks"]["dup"]))


@pytest.mark.parametrize("cid", IDS)
def test_regressors_and_rowinfo(cid):
    c = ref.case(cid)
    C = compile_spec(c["compiledFrom"])
    D = tasks_of(c, C)[:c["tasks"]["nX"]]
    for m, Mm in enumerate(C.model):
        Xm = X(Mm, D)
        assert ref.close(Xm, ref.X_of(c["tasks"]["X"][m]), rtol=1e-14), ref.explain(Xm, ref.X_of(c["tasks"]["X"][m]))
        w = c["tasks"]["rowinfo"][m]
        if Mm.type != "mnl" or not ref.is_arr(w):
            continue
        I = rowinfo(Mm, Xm, Draws(R=1, B=Mm.b0.reshape(1, -1)))        # at the prior means
        want = ref.pages_first(ref.arr(w), 1)[:, None]          # [n, 1, Pt, Pt]
        assert ref.close(I, want, rtol=1e-12), ref.explain(I, want)
