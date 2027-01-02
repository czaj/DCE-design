"""Searches on the C-error, the S-error and weighted sums against MATLAB's dce_design (tests/reference/m7b).

As test_s4_design.py does for the D-error: the same seed must give MATLAB's
design by MATLAB's path, except after a tie (two moves with the same
objective or first-order value to the last digits); then the design must be
as good. Panel models are followed with the blocks that MATLAB made, because
``block`` has random numbers of its own. The full lists and the searches at
the default effort are slow tests (``-m slow`` or DCE_SLOW=1).
"""
import copy

import numpy as np
import pytest

import l2_common as l2
import m7b_common as m7
import reference as ref
import s4_common as s4
import test_s4_design as t4
from dcedesign.compile import compile_spec
from dcedesign.design import design
from dcedesign.evaluate import evaluate
from test_s4_design import slow_ok  # noqa: F401  (a fixture)

pytestmark = pytest.mark.skipif(not m7.have("design"), reason="tests/reference/m7b is missing: run dce_dev_reference in MATLAB")

#: what happened: label -> 'same', 'tie, same design', 'tie'; and the objective over that of MATLAB's design
OUTCOME: dict = {}
RATIO: dict = {}


def records(name: str) -> list:
    """The runs of a file with their specifications, which are in specs.json (the same list, in the same order)."""
    if not m7.have(name):
        return []
    out = []
    for rec, e in zip(m7.load(name)["runs"], m7.load("specs")[name]):
        assert rec["id"] == e["id"]
        out.append(dict(rec, spec=e["spec"], variant=e.get("variant", ""), options=e["options"]))
    return out


def label(rec: dict) -> str:
    return "%s-%s" % (rec["id"], rec["options"]["Seed"])


def objective_of(rec: dict, values, blocks) -> float:
    o = {k: v for k, v in rec["options"].items() if k in ("Seed", "EvalBayesDraws", "EvalRandomDraws", "DrawType")}
    return evaluate(copy.deepcopy(rec["spec"]), np.asarray(values, dtype=float), Blocks=blocks, Verbose=0, **o)["objective"]


def run(rec: dict) -> str:
    """Run ``design`` as MATLAB ran dce_design and compare (see ``run`` in test_s4_design.py)."""
    w = rec["result"]
    result = design(copy.deepcopy(rec["spec"]), Verbose=0, **rec["options"])
    t4.check_fields(result, w)
    t4.check_notes(result, w)
    same = s4.same_design(result, w)
    if same and t4.same_path(result["search"], w["search"]):
        t4.check_same_path(result, w)
        return "same"
    with s4.count_ties() as n:
        again = design(copy.deepcopy(rec["spec"]), Verbose=0, **rec["options"])
    assert np.array_equal(s4.values_of(again), s4.values_of(result)), "not reproducible"
    # two starts that end at the same objective are ranked by rounding, and the rounds of the schedule go by that rank
    theirs = {"search": {"startObjectives": s4.vector(w["search"]["startObjectives"])}}
    assert n["objective"] + n["order"] > 0 or s4.tied_starts(result) or s4.tied_starts(theirs), \
        "another path than MATLAB's (objective %.10g, MATLAB %.10g) and no tie in the search" % (result["objective"], w["objective"])
    theirs = objective_of(rec, ref.arr(w["values"]), ref.arr(w["blocks"]).ravel())
    assert ref.close(theirs, w["objective"], rtol=1e-9)
    # a weighted sum is compared by the score of the search: its parts are on different scales
    if len(result["models"]) > 1:
        scale = s4.vector(w["search"]["evaluationReference"])
        mine = sum(c * m["criterion"] / q for c, m, q in zip(result["weights"], result["models"], scale))
        theirs = sum(c * v / q for c, v, q in zip(result["weights"], ref.vec(w["criterion"]), scale))
    else:
        mine = result["objective"]
    RATIO[label(rec)] = mine / theirs
    assert mine <= 1.05 * theirs
    return "tie, same design" if same else "tie"


DESIGN = records("design")
QUICK_IDS = {"base3_c", "base3_s", "base3_dc", "frequency_rules_s", "units_c", "exclude_known_c", "tiny_exhaustive_c", "tiny_exhaustive_s",
             "tiny_exhaustive_bayes", "frequency_rowexchange_c", "rp_c"}
QUICK = [r for r in DESIGN if r["id"] in QUICK_IDS and r["options"]["Seed"] == 1]


@pytest.mark.parametrize("rec", QUICK, ids=label)
def test_design(rec):
    OUTCOME[label(rec)] = run(rec)


@pytest.mark.slow
@pytest.mark.parametrize("rec", [r for r in DESIGN if r not in QUICK], ids=label)
def test_design_all(rec, slow_ok):  # noqa: F811
    OUTCOME[label(rec)] = run(rec)


@pytest.mark.slow
@pytest.mark.parametrize("rec", records("default"), ids=label)
def test_design_default_effort(rec, slow_ok):  # noqa: F811
    OUTCOME["default:" + label(rec)] = run(rec)


def test_search_finds_the_optimum():
    """The search ends at the design of the exhaustive method on a problem small enough for it."""
    by = {r["id"]: r for r in DESIGN}
    for c in "cs":
        r = design(copy.deepcopy(by["tiny_search_" + c]["spec"]), Verbose=0, **by["tiny_search_" + c]["options"])
        assert ref.close(r["objective"], by["tiny_exhaustive_" + c]["result"]["objective"])


def test_each_criterion_is_best_at_its_own():
    """Among MATLAB's designs for one specification the C-optimal one has the lowest C-error, the S-optimal one the lowest S-error."""
    for base in ("task_t01_basic_sq", "task_t04_wtp_priors", "task_t13_sample_size", "task_t15_effects_coding"):
        by = {r["id"][-1]: r for r in records("default") if r["id"] in (base + "_c", base + "_s")}
        res = {k: evaluate(copy.deepcopy(r["spec"]), ref.arr(r["result"]["values"]), Blocks=ref.arr(r["result"]["blocks"]).ravel(), Verbose=0)["models"][0]
               for k, r in by.items()}
        assert res["c"]["Cerror"] < res["s"]["Cerror"] and res["s"]["Serror"] < res["c"]["Serror"]


# ----------------------------------------------------------------------------- panel models
PANEL = records("panel")
QUICK_PANEL = ("unit_s", "blocks_polish_c")


def run_panel(rec: dict) -> str:
    """The panel stages with a criterion other than the D-error, with the blocks that MATLAB made."""
    w = rec["result"]
    sm = w["search"]
    try:
        with l2.matlab_blocks(rec):
            result = design(copy.deepcopy(rec["spec"]), Verbose=0, **rec["options"])
    except l2.OffPath:
        return "another path"
    sr = result["search"]
    assert result["notes"] == list(w["notes"])
    assert ref.close([mm["criterion"] for mm in result["models"]], ref.vec(w["criterion"]))
    assert np.array_equal(s4.values_of(result), ref.arr(w["values"])) and np.array_equal(result["blocks"], l2.labels(w["blocks"]))
    assert ref.close(result["objective"], w["objective"])
    for name in ("reference", "evaluationReference", "surrogateScale"):
        assert ref.close(sr[name], s4.vector(sm[name]), rtol=1e-9), name
    assert ref.close(sr["candidates"]["Score"], ref.vec(sm["candidates"]["Score"]), rtol=1e-9)
    for name, keys in (("laplaceStage", ("moves", "before", "after")), ("panelStage", ("passes", "moves", "evaluations", "before", "after", "accepted"))):
        a, b = sr[name], sm[name]
        assert (a is None) == (not isinstance(b, dict)), name
        for k in keys if a is not None else ():
            assert a[k] is None or ref.close(np.asarray(a[k], dtype=float).ravel(), np.asarray(b[k], dtype=float).ravel(), rtol=1e-9), (name, k)
    return "same"


@pytest.mark.parametrize("rec", [r for r in PANEL if r["id"] in QUICK_PANEL], ids=label)
def test_panel(rec):
    OUTCOME["panel:" + label(rec)] = out = run_panel(rec)
    assert out == "same"


@pytest.mark.slow
@pytest.mark.parametrize("rec", [r for r in PANEL if r["id"] not in QUICK_PANEL], ids=label)
def test_panel_all(rec, slow_ok):  # noqa: F811
    OUTCOME["panel:" + label(rec)] = out = run_panel(rec)
    assert out == "same"


def test_lists():
    """The lists hold what they are meant to hold: all criteria, sums, Bayesian priors, the methods of the search."""
    assert {r["variant"] for r in DESIGN} >= {"c", "s", "dc", "ds", "rel", "raw", "asc", "bayes", "rp", "exhaustive"}
    assert {r["result"]["search"]["method"] for r in DESIGN} == {"swap", "rowexchange", "both", "exhaustive"}
    assert {"".join(m.crit for m in compile_spec(copy.deepcopy(r["spec"])).model) for r in PANEL} == {"c", "s", "cs"}
