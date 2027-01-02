"""The table-based task functions of the search (search/tasks.py) against the functions of the foundation."""
import numpy as np
import pytest

import reference as ref
from dcedesign.compile import compile_spec
from dcedesign.draws import Draws
from dcedesign.feasible import rowok
from dcedesign.info import rowinfo
from dcedesign.regressors import X
from dcedesign.search.tasks import RowRules, XPlan, mnl_info

pytestmark = pytest.mark.skipif(not ref.have_reference(), reason="tests/reference is missing: run dce_dev_reference in MATLAB")
IDS = [c for c in ref.case_ids() if "tasks" in ref.case(c)]


def tasks_of(c, C):
    t = c["tasks"]
    return ref.all_tasks(C.L) if t["complete"] else ref.arr(t["D"]).astype(int) - 1


@pytest.mark.parametrize("cid", IDS)
def test_tables_give_the_answers_of_the_foundation(cid):
    c = ref.case(cid)
    C = compile_spec(c["compiledFrom"])
    D = tasks_of(c, C)
    # feasibility: every task of the case, and against MATLAB's rule codes
    rules = RowRules(C)
    ok = rules.ok(D)
    assert np.array_equal(ok, rowok(C, D))
    assert np.array_equal(ok, ref.vec(c["tasks"]["why"]) == 0)
    assert np.array_equal(rules.ok(D[:1]), ok[:1]) and rules.ok(D[:0]).shape == (0,)
    rng = np.random.default_rng(1)
    Ds = D[rng.permutation(D.shape[0])[:400]]
    for Mm in C.model:
        # regressors: the same numbers, bit for bit
        Xp = XPlan(Mm)(Ds)
        assert np.array_equal(Xp, X(Mm, Ds))
        if Mm.type != "mnl":
            continue
        # information: at the prior means and at draws around them
        B = Mm.b0[None, :] + (0.1 * np.abs(Mm.b0) + 1e-3 * (Mm.b0 == 0))[None, :] * rng.standard_normal((6, Mm.P))
        for dr in (Draws(R=1, B=Mm.b0.reshape(1, -1)), Draws(R=6, B=B)):
            want = rowinfo(Mm, Xp, dr)
            got = mnl_info(Mm, Xp, dr)
            assert got.shape == want.shape
            scale = np.sqrt(np.einsum("nrjj->nrj", want)).max(axis=(0, 1))
            scale[scale == 0] = 1.0
            assert np.abs((got - want) / np.outer(scale, scale)).max() <= 1e-13
            assert np.array_equal(got, got.transpose(0, 1, 3, 2))          # symmetric to the last bit, as rowinfo is
