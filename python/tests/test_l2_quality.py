"""Designs for panel mixed logit models against MATLAB's reference designs (tests/reference/designs): as good.

The rule of python/PLAN.md, section 6, and of the brief of M3-L2: the
objective of the Python design, evaluated by the same function and on the
same draws as the reference design (the evaluation of the case file, whose
draws MATLAB wrote), is at most 1.08 times that of the reference design
(``tolEff`` of tests/ai_tasks/tasks.json), the median over the cases at most
1.01; constraints, level frequencies and repeated tasks are exact.

``design`` runs as MATLAB's dce_design ran: the corpus cases with one start
and one round, the task cases at default effort (slow tests). Its draws are
Python's own (scrambled Sobol points, its own normal numbers) and its blocks
those of ``block``, so the design is another one than MATLAB's.
"""
import json
import os

import numpy as np
import pytest

import reference as ref
import s4_common as s4
from dcedesign.compile import compile_spec
from dcedesign.design import design
from dcedesign.draws import draws_from_matlab
from dcedesign.evaluate import _evaluate

#: the panel cases that have a reference design
CASES = ("panel_blocks_exact", "mnl_plus_panel", "task_t09_panel_mxl", "task_t10_mnl_plus_panel", "task_t18_lognormal_cost")
QUICK = ("panel_blocks_exact",)
TOL = 1.08
TOL_MEDIAN = 1.01
RATIO: dict = {}
SECONDS: dict = {}


def have(cid: str) -> bool:
    return ref.have_reference() and os.path.isfile(os.path.join(ref.REF, "designs", cid + ".json")) and cid in ref.case_ids()


def slow(request) -> bool:
    return "slow" in (request.config.getoption("markexpr") or "") or os.environ.get("DCE_SLOW") == "1"


@pytest.fixture
def slow_ok(request):
    if not slow(request):
        pytest.skip("slow: run with -m slow or DCE_SLOW=1")


def case_draws(d: dict, C) -> tuple:
    """The draws that MATLAB's evaluation of the case used: (at the prior means, over the prior distribution)."""
    out = []
    for key in ("fixed", "bayes"):
        lst = []
        for m, Mm in enumerate(C.model):
            q = d["draws"][key][m]
            lst.append(draws_from_matlab({k: (ref.arr(v) if ref.is_arr(v) else v) for k, v in q.items()}, Mm) if isinstance(q, dict) else None)
        out.append(lst)
    for m in range(C.M):                    # a model summarised at the prior means has no second set
        if out[1][m] is None:
            out[1][m] = out[0][m]
    return tuple(out)


def masked(notes: list) -> list:
    import re

    return [re.sub(r"\d+", "#", t) for t in notes]


def ratio_to_reference(cid: str) -> float:
    with open(os.path.join(ref.REF, "designs", cid + ".json"), encoding="utf-8") as f:
        g = json.load(f)
    c = ref.case(cid)
    result = design(c["spec"], Verbose=0, **g["options"])
    SECONDS[cid] = (result["search"]["seconds"], g["seconds"])
    # what does not depend on the draws
    sr, sm = result["search"], g["search"]
    for name in ("method", "methodReason", "candidatePool", "normalized", "starts", "panelSurrogate"):
        assert sr[name] == sm[name], name
    assert sr["options"]["Kicks"] == sm["options"]["Kicks"] and sr["options"]["PanelPolish"] == sm["options"]["PanelPolish"]
    assert masked(result["notes"]) == masked(list(g["notes"]))
    ck = result["checks"]
    assert ck["constraintsOK"] and ck["frequenciesOK"] and np.size(ck["duplicateTasks"]) == 0
    assert np.array_equal(np.bincount(result["blocks"]), np.bincount(ref.vec(g["blocks"]).astype(int)))
    assert sr["panelStage"] is None and list(sr["laplaceStage"]) == ["moves", "before", "after"]
    # the evaluation of the case file, with MATLAB's draws, for both designs
    d = next(q for q in c["designs"] if q["tag"] == "search")
    assert np.array_equal(ref.arr(d["values"]), ref.arr(g["values"]))
    opts = dict(c.get("evaluate") or {}, Verbose=0)
    dr = case_draws(d, compile_spec(d["result"]["spec"], True))
    theirs = _evaluate(c["spec"], ref.arr(d["values"]), dict(opts, Blocks=ref.vec(d["blocks"])), dr)["objective"]
    assert ref.close(theirs, d["result"]["objective"]), "the evaluation here is not MATLAB's"
    mine = _evaluate(c["spec"], s4.values_of(result), dict(opts, Blocks=result["blocks"]), dr)["objective"]
    RATIO[cid] = mine / theirs
    assert mine <= TOL * theirs, "objective %.6g, reference %.6g (ratio %.4f)" % (mine, theirs, mine / theirs)
    return mine / theirs


@pytest.mark.parametrize("cid", [c for c in CASES if c in QUICK and have(c)])
def test_reference_design_small_effort(cid):
    """A corpus case, which MATLAB searched with one start and one round."""
    ratio_to_reference(cid)


@pytest.mark.slow
@pytest.mark.parametrize("cid", [c for c in CASES if c not in QUICK and have(c)])
def test_reference_design_as_matlab_searched_it(cid, slow_ok):
    """The other corpus case (two models), and the gold specifications of the AI tasks at default effort: 4 starts, 60 rounds."""
    ratio_to_reference(cid)


def test_median_over_the_cases():
    """Runs last: the median ratio over the cases of this session (all five with -m slow)."""
    if len(RATIO) < len(CASES):
        pytest.skip("the median needs all cases: run with -m slow or DCE_SLOW=1 (%d of %d ran)" % (len(RATIO), len(CASES)))
    v = np.array([RATIO[c] for c in CASES])
    print("\nl2 quality: objective over the reference " + ", ".join("%s %.4f" % (c, RATIO[c]) for c in CASES) + "; median %.4f" % np.median(v))
    print("l2 seconds (Python here, MATLAB when the reference was made): " + ", ".join("%s %.1f / %.1f" % (c, *SECONDS[c]) for c in CASES))
    assert np.median(v) <= TOL_MEDIAN
