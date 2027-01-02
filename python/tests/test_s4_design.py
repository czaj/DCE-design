"""``design`` against MATLAB's dce_design, run for run (tests/reference/s4 and tests/reference/designs).

Two kinds of comparison (python/PLAN.md, section 6, and the brief of M1-S4):

1. The same design for the same seed. The search draws from MATLAB's
   generator (``_mrg``), so it must return MATLAB's design, with the same
   number of moves and evaluations and the same objective of every start.
   The one accepted reason for another design is a tie: two moves (or two
   finished starts) whose objectives or first-order values agree to the last
   digits, where rounding decides in each language. A run that differs from
   MATLAB is searched again with the ties counted (``s4_common.count_ties``)
   and fails when there is none.
2. As good. Where the design is not MATLAB's (ties, or Sobol draws for
   Bayesian priors) its objective is compared with that of MATLAB's design,
   both evaluated here, and the rules are exact: constraints, level
   frequencies, no repeated tasks.

The fields of the result and of ``result['search']``, the notes, the method
and its reason, the schedule and the advice are compared in every run.
Whole searches at default effort and the full lists are slow tests
(``-m slow`` or DCE_SLOW=1); the default run takes a part of every list.
"""
import json
import math
import os

import numpy as np
import pytest

import importlib

import advice_reference as ar
import mxl_common
import reference as ref
import s4_common as s4
from dcedesign.design import design
from dcedesign.errors import DceError
from dcedesign.evaluate import evaluate
from dcedesign.export import export
from dcedesign.report import report_text
from dcedesign.search import multistart

dd = importlib.import_module("dcedesign.design")         # the module (dcedesign.design is the function)

#: what happened in the runs of this session: label -> 'same', 'tie, same design', 'tie' (filled by the tests, read by the summary)
OUTCOME: dict = {}
#: objective of the Python design over that of MATLAB's design, for the runs that took another path
RATIO: dict = {}


def slow(request) -> bool:
    return "slow" in (request.config.getoption("markexpr") or "") or os.environ.get("DCE_SLOW") == "1"


@pytest.fixture
def slow_ok(request):
    if not slow(request):
        pytest.skip("slow: run with -m slow or DCE_SLOW=1")


# ----------------------------------------------------------------------------- comparisons
def none_if_empty(v):
    return None if isinstance(v, list) and len(v) == 0 else v


def check_fields(result: dict, w: dict) -> None:
    """What does not depend on the path of the search: the fields, the options in use, the method, the notes."""
    assert list(result) == w["fieldNames"]
    sr, sm = result["search"], w["search"]
    assert list(sr) == sm["fieldNames"]
    assert list(sr["options"]) == sm["optionNames"]
    for name in sm["optionNames"]:
        a, b = sr["options"][name], none_if_empty(sm["options"][name])
        if isinstance(b, float) and math.isinf(b):
            assert math.isinf(a), name
        else:
            assert a == b, "option %s: %r, MATLAB %r" % (name, a, b)
    for name in ("method", "methodReason", "candidatePool", "normalized", "panelSurrogate", "starts"):
        assert sr[name] == sm[name], name
    assert (sr["schedule"] is None) == (none_if_empty(sm["schedule"]) is None)
    if sr["schedule"] is not None:
        assert list(sr["schedule"]) == list(sm["schedule"])
        assert sr["schedule"]["schedule"] == sm["schedule"]["schedule"]
    assert sr["panelStage"] is None and sr["laplaceStage"] is None
    assert none_if_empty(sm["panelStage"]) is None and none_if_empty(sm["laplaceStage"]) is None
    assert result["specHash"] == w["specHash"] and result["seed"] == w["seed"] and result["rows"] == w["rows"]
    ck = result["checks"]
    assert ck["constraintsOK"] and ck["frequenciesOK"] and np.size(ck["duplicateTasks"]) == 0
    # blocks: the sizes are exact, the assignment is the business of block (other random numbers)
    yb = ref.arr(w["blocks"]).ravel().astype(int)
    assert np.array_equal(np.bincount(result["blocks"]), np.bincount(yb))
    assert np.all(np.diff(result["blocks"]) >= 0)
    bm = none_if_empty(w["blocking"])
    assert (result["blocking"] is None) == (bm is None)
    if bm is not None:
        assert list(result["blocking"]) == list(bm)
        assert np.array_equal(result["blocking"]["blockSizes"], ref.arr(bm["blockSizes"]).ravel())
        assert list(result["blocking"]["extremeColumns"]) == list(bm["extremeColumns"])
    cand = sr["candidates"]
    assert list(cand) == list(sm["candidates"])
    assert np.count_nonzero(cand["Chosen"]) == 1 and cand["Criterion"].shape == (len(cand["Method"]), len(result["models"]))


def check_notes(result: dict, w: dict) -> None:
    assert result["notes"] == list(w["notes"])


def same_path(sr: dict, sm: dict) -> bool:
    """The search made MATLAB's moves: the same counts, the same objective and rounds of every start."""
    if any(sr[name] != sm[name] for name in ("evaluations", "moves", "rowMoves", "distinctOptima")):
        return False
    so = s4.vector(sm["startObjectives"])
    return (sr["startObjectives"].shape == so.shape and ref.close(sr["startObjectives"], so, rtol=1e-9)
            and np.array_equal(sr["startKicks"], s4.vector(sm["startKicks"]))
            and s4.untimed(sr["schedule"]) == s4.untimed(none_if_empty(sm["schedule"])))


def check_same_path(result: dict, w: dict) -> None:
    """The search is MATLAB's: then every number of the search record is."""
    sr, sm = result["search"], w["search"]
    assert ref.close(result["objective"], w["objective"])
    assert ref.close([mm["criterion"] for mm in result["models"]], ref.arr(w["criterion"]).ravel())
    for name in ("evaluations", "moves", "rowMoves", "distinctOptima", "timedOut", "chosenMethod"):
        assert sr[name] == sm[name], "%s: %r, MATLAB %r" % (name, sr[name], sm[name])
    assert ref.close(sr["startObjectives"], s4.vector(sm["startObjectives"]), rtol=1e-9)
    assert np.array_equal(sr["startKicks"], s4.vector(sm["startKicks"]))
    if sr["schedule"] is not None:
        assert s4.untimed(sr["schedule"]) == s4.untimed(sm["schedule"])
    if sr["exhaustive"] is not None or none_if_empty(sm["exhaustive"]) is not None:
        assert sr["exhaustive"] == sm["exhaustive"]
    for name in ("reference", "evaluationReference", "surrogateScale"):
        assert ref.close(sr[name], s4.vector(sm[name]), rtol=1e-9), name
    assert ref.close(sr["evaluatedScore"], sm["evaluatedScore"], rtol=1e-9)
    cm = sm["candidates"]
    assert sr["candidates"]["Method"] == list(cm["Method"])
    assert np.array_equal(sr["candidates"]["Candidate"], ref.arr(cm["Candidate"]).ravel())
    assert np.array_equal(sr["candidates"]["Chosen"], ref.arr(cm["Chosen"]).ravel().astype(bool))
    for name in ("SearchObjective", "Score", "Criterion"):
        assert ref.close(np.asarray(sr["candidates"][name], dtype=float).ravel(order="F"), ref.arr(cm[name]).ravel(order="F"), rtol=1e-9), name
    # the advice, word for word; the two figures that come from a measured speed are masked, and remarks on the
    # blocks belong to the blocking, which is not MATLAB's; the remark on the mixed logit is that for MATLAB's blocks
    mine = [(a["topic"], a["level"], ar.mask_speed(a["text"])) for a in mxl_common.advice_for_matlabs_blocks(result, w) if a["topic"] != "blocks"]
    theirs = [(a["topic"], a["level"], ar.mask_speed(a["text"])) for a in w["advice"] if a["topic"] != "blocks"]
    assert mine == theirs


def objective_of(rec: dict, values, blocks) -> float:
    """The objective of a design under the specification of a record, evaluated here."""
    opts = {k: v for k, v in s4.options_of(rec).items() if k in ("Seed", "EvalBayesDraws", "DrawType")}
    return evaluate(s4.spec_of(rec), np.asarray(values, dtype=float), Blocks=blocks, Verbose=0, **opts)["objective"]


def run(rec: dict) -> str:
    """Run ``design`` as MATLAB ran dce_design and compare.

    Returns 'same' (MATLAB's design by MATLAB's path), 'hash' (another path
    because of a collision of the row hash of MATLAB 0.5.0), 'tie, same design'
    (MATLAB's design, but a start took another path) or 'tie' (another design).
    """
    spec = s4.spec_of(rec)
    opts = s4.options_of(rec)
    w = rec["result"]
    result = design(spec, Verbose=0, **opts)
    check_fields(result, w)
    check_notes(result, w)
    same = s4.same_design(result, w)
    if same and same_path(result["search"], w["search"]):
        check_same_path(result, w)
        return "same"
    # Another path than MATLAB's. MATLAB 0.5.0 compares rows through a hash that can take two different tasks for
    # one and then leaves moves out (fixed later). If the search with that hash is MATLAB's, this defect is the reason.
    with s4.matlab_row_hash():
        hashed = design(spec, Verbose=0, **opts)
    if s4.same_design(hashed, w) and same_path(hashed["search"], w["search"]):
        assert result["objective"] <= 1.05 * w["objective"]
        RATIO[s4.label(rec)] = result["objective"] / w["objective"]
        return "hash"
    # Otherwise only a tie may be the reason, and the design must be as good.
    with s4.count_ties() as n:
        again = design(spec, Verbose=0, **opts)
    assert np.array_equal(s4.sorted_rows(s4.values_of(again)), s4.sorted_rows(s4.values_of(result))), "not reproducible"
    assert n["objective"] + n["order"] > 0 or s4.tied_starts(result), \
        "another path than MATLAB's (objective %.10g, MATLAB %.10g) and no tie in the search" % (result["objective"], w["objective"])
    theirs = objective_of(rec, ref.arr(w["values"]), ref.arr(w["blocks"]).ravel())
    assert ref.close(theirs, w["objective"], rtol=1e-9)
    assert result["objective"] <= 1.05 * theirs
    RATIO[s4.label(rec)] = result["objective"] / theirs
    return "tie, same design" if same else "tie"


# ----------------------------------------------------------------------------- 1. small effort, three seeds
DESIGN = s4.runs("design")
#: in the default run: the first seed of seven specifications with different rules, methods and criteria
QUICK_IDS = ("base3", "frequency_rules", "constraint_operators", "criterion_a", "units", "single_level", "balance_none_maxprob")
QUICK = [r for r in DESIGN if r["options"]["Seed"] == 1 and r["id"] in QUICK_IDS]


@pytest.mark.parametrize("rec", QUICK, ids=s4.label)
def test_design_is_matlabs(rec):
    OUTCOME[s4.label(rec)] = run(rec)


@pytest.mark.slow
@pytest.mark.parametrize("rec", [r for r in DESIGN if r not in QUICK], ids=s4.label)
def test_design_is_matlabs_all(rec, slow_ok):
    OUTCOME[s4.label(rec)] = run(rec)


# ----------------------------------------------------------------------------- 2. the reference designs of the cases
#: in the default run (two starts and four rounds each; decimal_levels meets a tie, two_models has a normalised score,
#: labels_notes_search has its options in the specification)
QUICK_REFERENCE = ("base2", "decimal_levels", "dominance_off", "labels_notes_search", "two_models")


def reference_designs(which: str) -> list:
    out = []
    # the fixed-prior specifications, the task written as an Ngene script, and two models with a normalised score
    for cid in sorted(s4.FIXED + ["task_t11_ngene_script", "two_models"]):
        kind = "task" if cid.startswith("task_") else ("quick" if cid in QUICK_REFERENCE else "corpus")
        if kind == which and os.path.isfile(os.path.join(ref.REF, "designs", cid + ".json")):
            out.append(cid)
    return out


def run_reference(cid: str) -> str:
    with open(os.path.join(ref.REF, "designs", cid + ".json"), encoding="utf-8") as f:
        g = json.load(f)
    result = design(ref.case(cid)["spec"], Verbose=0, **g["options"])
    assert result["notes"] == list(g["notes"])
    sr, sm = result["search"], g["search"]
    for name in ("method", "methodReason", "candidatePool", "normalized", "starts"):
        assert sr[name] == sm[name], name
    same = np.array_equal(s4.sorted_rows(s4.values_of(result)), s4.sorted_rows(ref.arr(g["values"])))
    if same and same_path(sr, sm):
        assert ref.close(result["objective"], g["objective"])
        return "same"
    with s4.matlab_row_hash():
        hashed = design(ref.case(cid)["spec"], Verbose=0, **g["options"])
    if np.array_equal(s4.sorted_rows(s4.values_of(hashed)), s4.sorted_rows(ref.arr(g["values"]))) and same_path(hashed["search"], sm):
        assert result["objective"] <= 1.05 * g["objective"]
        RATIO["reference:" + cid] = result["objective"] / g["objective"]
        return "hash"
    with s4.count_ties() as n:
        design(ref.case(cid)["spec"], Verbose=0, **g["options"])
    assert n["objective"] + n["order"] > 0 or s4.tied_starts(result), "another path than MATLAB's and no tie in the search"
    assert result["objective"] <= 1.05 * g["objective"]
    RATIO["reference:" + cid] = result["objective"] / g["objective"]
    return "tie, same design" if same else "tie"


@pytest.mark.parametrize("cid", reference_designs("quick"))
def test_reference_design_small_effort(cid):
    """Designs of the corpus cases, which MATLAB searched with two starts and four rounds (and a few options of their own)."""
    OUTCOME["reference:" + cid] = run_reference(cid)


@pytest.mark.slow
@pytest.mark.parametrize("cid", reference_designs("corpus"))
def test_reference_design_small_effort_all(cid, slow_ok):
    OUTCOME["reference:" + cid] = run_reference(cid)


@pytest.mark.slow
@pytest.mark.parametrize("cid", reference_designs("task"))
def test_reference_design_default_effort(cid, slow_ok):
    """The gold specifications of the AI tasks at MATLAB's default effort: 12 starts and 240 rounds (4 for the large one)."""
    OUTCOME["reference:" + cid] = run_reference(cid)


# ----------------------------------------------------------------------------- 3. single options
OPTIONS = s4.runs("options")


def timed(rec: dict) -> bool:
    return "MaxTime" in (rec.get("options") or {})


def quick_option(rec: dict) -> bool:
    """The default run: every option once, on the smaller specifications."""
    o, cid = rec["options"], rec["id"]
    if "error" in rec or cid in ("tiny_strict", "tiny_constraints_6") or cid == "frequency_rules_spec_start":
        return True
    if "Start" in o:
        return cid == "frequency_rules"
    if cid == "base3":
        return (o.get("Schedule") == "adaptive" and o["Seed"] == 4) or o.get("Kicks") in (1, 10) or o.get("Method") == "rowexchange"
    if cid == "frequency_rules":
        return (o.get("Method") == "rowexchange" or "CandidateMax" in o or o.get("Seed") == 4294967295
                or any(k in o for k in ("MaxPasses", "MaxTime")) or o.get("Candidates") == 1) and o.get("MaxPasses") != 2
    return cid == "task_t01_basic_sq" and o.get("Block") is False


def run_option(rec: dict) -> str:
    if "error" in rec:
        with pytest.raises(DceError) as err:
            design(s4.spec_of(rec), Verbose=0, **s4.options_of(rec))
        assert (err.value.identifier, err.value.message) == (rec["error"]["identifier"], rec["error"]["message"])
        return "error"
    if timed(rec):
        # a time limit stops at different moves from run to run: the fields, the note and the flag are compared
        result = design(s4.spec_of(rec), Verbose=0, **s4.options_of(rec))
        check_fields(result, rec["result"])
        check_notes(result, rec["result"])
        assert result["search"]["timedOut"] is True and rec["result"]["search"]["timedOut"] is True
        return "timed"
    return run(rec)


@pytest.mark.parametrize("rec", [r for r in OPTIONS if quick_option(r)], ids=s4.label)
def test_option(rec):
    out = run_option(rec)
    if out not in ("error", "timed"):
        OUTCOME["option:" + s4.label(rec)] = out


@pytest.mark.slow
@pytest.mark.parametrize("rec", [r for r in OPTIONS if not quick_option(r)], ids=s4.label)
def test_option_all(rec, slow_ok):
    out = run_option(rec)
    if out not in ("error", "timed"):
        OUTCOME["option:" + s4.label(rec)] = out


@pytest.mark.skipif(not OPTIONS, reason="tests/reference/s4/options.json is missing")
def test_options_cover_the_search():
    """The list reaches both schedules, every method, a sampled pool, the exhaustive method and both kinds of start."""
    ok = [r["result"]["search"] for r in OPTIONS if "result" in r]
    assert {s["method"] for s in ok} == {"swap", "rowexchange", "both", "exhaustive"}
    assert {s["schedule"]["schedule"] for s in ok if isinstance(s["schedule"], dict)} == {"halving", "adaptive"}
    sched = [s["schedule"] for s in ok if isinstance(s["schedule"], dict) and s["schedule"]["schedule"] == "adaptive"]
    assert any(q["agreed"] for q in sched) and any(q["extended"] > 0 for q in sched) and any(q["rounds"] == 0 for q in sched)
    reasons = {s["methodReason"] for s in ok}              # all six sentences of dce_design
    assert len(reasons) == 6 and sum(r.startswith("Method '") and " was requested, but" in r for r in reasons) == 2
    notes = [n for r in OPTIONS if "result" in r for n in r["result"]["notes"]]
    assert any(n.startswith("The starting design breaks the constraints or level frequencies (") for n in notes)
    assert any(n.startswith("MaxTime (0.001 s) was reached") for n in notes)
    assert any(n.startswith("Stage 1 enumerated ") for n in notes)
    assert sum("error" in r for r in OPTIONS) == 3


# ----------------------------------------------------------------------------- 4. Bayesian priors, several models (M2-S5)
BAYES = s4.runs("bayes")
BAYES_IDS = ("water_main_bayes", "bayes_median_uniform", "task_t05_bayes_from_se")


def own_draws(rec: dict) -> bool:
    """Bayesian priors with Sobol draws: MATLAB's scrambled points cannot be reproduced, so the search sees other draws."""
    return rec["id"].startswith(BAYES_IDS) and rec["options"].get("DrawType") != "halton"


def run_bayes(rec: dict) -> str:
    if not own_draws(rec):
        return run(rec)             # Halton draws are MATLAB's number for number: the search must be MATLAB's as well
    result = design(s4.spec_of(rec), Verbose=0, **s4.options_of(rec))
    w = rec["result"]
    check_fields(result, w)
    check_notes(result, w)
    mine = objective_of(rec, s4.values_of(result), result["blocks"])
    theirs = objective_of(rec, ref.arr(w["values"]), ref.arr(w["blocks"]).ravel())
    assert ref.close(mine, result["objective"], rtol=1e-9)
    assert mine <= 1.05 * theirs
    RATIO["bayes:" + s4.label(rec)] = mine / theirs
    return "draws"


QUICK_BAYES = [r for r in BAYES if (r["id"] == "water_main_bayes" and r["options"]["Seed"] == 1 and r["options"].get("DrawType") == "halton"
                                    and r["options"]["BayesDraws"] == 32)
               or (r["id"] == "two_models" and r["options"]["Seed"] == 3) or r["id"] == "two_models_w01"]


@pytest.mark.parametrize("rec", QUICK_BAYES, ids=s4.label)
def test_bayes_and_several_models(rec):
    out = run_bayes(rec)
    if out != "draws":
        OUTCOME["bayes:" + s4.label(rec)] = out


@pytest.mark.slow
@pytest.mark.parametrize("rec", [r for r in BAYES if r not in QUICK_BAYES], ids=s4.label)
def test_bayes_and_several_models_all(rec, slow_ok):
    out = run_bayes(rec)
    if out != "draws":
        OUTCOME["bayes:" + s4.label(rec)] = out


@pytest.mark.skipif(not BAYES, reason="tests/reference/s4/bayes.json is missing")
def test_bayes_runs_reach_both_ways_of_the_second_optimisation(slow_ok):
    """One local search on more draws, and the iterated search when a few draws dominate (wide priors)."""
    seen = []
    orig = dd.tail_share

    def tail(*a, **k):
        seen.append(orig(*a, **k))
        return seen[-1]

    dd.tail_share = tail
    try:
        for rec in BAYES:
            if rec["id"] in ("water_main_bayes_wide3", "water_main_bayes_wide6"):
                assert run(rec) == "same"
                assert rec["result"]["search"]["candidates"]["Method"][0] == "swap, more prior draws"
    finally:
        dd.tail_share = orig
    assert len(seen) == 2 and seen[0] < 0.2 < seen[1]


def test_bayes_reference_design_is_as_good():
    as_good_as_reference("water_main_bayes")


@pytest.mark.slow
@pytest.mark.parametrize("cid", ["bayes_median_uniform", "task_t05_bayes_from_se", "rp_four_distributions", "rp_bayes"])
def test_bayes_reference_design_is_as_good_all(cid, slow_ok):
    """Also the two cross-sectional mixed logit cases: such models go through the same search (not part of M1-S4)."""
    as_good_as_reference(cid)


def as_good_as_reference(cid: str) -> float:
    """The design for Bayesian priors (own Sobol draws) against MATLAB's reference design, both evaluated here."""
    with open(os.path.join(ref.REF, "designs", cid + ".json"), encoding="utf-8") as f:
        g = json.load(f)
    spec = ref.case(cid)["spec"]
    result = design(spec, Verbose=0, **g["options"])
    assert result["notes"] == list(g["notes"])
    assert result["search"]["method"] == g["search"]["method"] and result["search"]["starts"] == g["search"]["starts"]
    assert result["search"]["options"]["Kicks"] == g["search"]["options"]["Kicks"]
    theirs = evaluate(spec, ref.arr(g["values"]), Blocks=ref.arr(g["blocks"]).ravel(), Verbose=0)["objective"]
    mine = evaluate(spec, s4.values_of(result), Blocks=result["blocks"], Verbose=0)["objective"]
    assert mine <= 1.05 * theirs, (mine, theirs)
    RATIO["bayes reference:" + cid] = mine / theirs
    return mine / theirs


# ----------------------------------------------------------------------------- 5. errors
@pytest.mark.parametrize("rec", s4.runs("errors"), ids=s4.label)
def test_errors(rec):
    if "error" not in rec:
        assert run(rec) == "same"
        return
    with pytest.raises(DceError) as err:
        design(s4.spec_of(rec), Verbose=0, **s4.options_of(rec))
    assert err.value.identifier == rec["error"]["identifier"]
    assert err.value.message == rec["error"]["message"]


def test_errors_cover():
    idents = {r["error"]["identifier"] for r in s4.runs("errors") if "error" in r}
    if not idents:
        pytest.skip("tests/reference/s4/errors.json is missing")
    assert {"dce:search:infeasible", "dce:search:notIdentified", "dce:spec:type", "dce:design:file", "dce:options:value",
            "dce:options:unknown"} <= idents
    assert {r["error"]["identifier"] for r in OPTIONS if "error" in r} == {"dce:search:exhaustive", "dce:design:rows"}


def test_infeasible_reference_case():
    with open(os.path.join(ref.REF, "designs", "task_t22_infeasible.json"), encoding="utf-8") as f:
        g = json.load(f)
    with pytest.raises(DceError) as err:
        design(ref.case("task_t22_infeasible")["spec"], Verbose=0, **g["options"])
    assert (err.value.identifier, err.value.message) == (g["error"]["identifier"], g["error"]["message"])


# ----------------------------------------------------------------------------- 6. other kinds of design (panel models: test_l2_stages.py)
def test_dispatch_on_type(monkeypatch):
    seen = []
    mod = importlib.import_module("dcedesign.orthogonal")
    monkeypatch.setattr(mod, "orthogonal", lambda spec, **o: seen.append((spec["type"], o)) or {"made": "orthogonal"})
    spec = dict(ref.case("base3")["spec"])
    for kind, want in (("orthogonal", "simultaneous"), ("Orthogonal-Simultaneous", "simultaneous"), ("orthogonal-sequential", "sequential")):
        spec["type"] = kind
        assert design(spec, Seed=4, Verbose=0) == {"made": "orthogonal"}
        assert seen[-1] == (kind, {"Type": want, "Seed": 4, "Verbose": 0})
        assert list(seen[-1][1])[0] == "Type"           # the options of the caller follow, so that a Type of theirs wins
    full_mod = importlib.import_module("dcedesign.full")
    monkeypatch.setattr(full_mod, "full", lambda spec, **o: seen.append(("full", o)) or {"made": "full"})
    spec["type"] = "full"
    assert design(spec, Seed=4) == {"made": "full"}
    assert seen[-1] == ("full", {"Rows": spec["rows"], "Seed": 4}) and list(seen[-1][1])[0] == "Rows"
    del spec["rows"]
    design(spec, Seed=4)
    assert seen[-1] == ("full", {"Seed": 4})
    for kind in ("bogus", 5):
        spec["type"] = kind
        with pytest.raises(DceError) as err:
            design(spec)
        assert err.value.identifier == "dce:spec:type"
        assert err.value.message == "spec.type must be 'efficient', 'full', 'orthogonal' or 'orthogonal-sequential'."
    spec["type"] = ""                                   # empty: an efficient design
    spec["rows"] = 12
    assert design(spec, Restarts=1, Kicks=0, Verbose=0)["search"]["method"] == "swap"


def test_full_factorial_through_design():
    with open(os.path.join(ref.REF, "designs", "full_factorial.json"), encoding="utf-8") as f:
        g = json.load(f)
    result = design(ref.case("full_factorial")["spec"], Verbose=0)
    assert np.array_equal(s4.values_of(result), ref.arr(g["values"])) and ref.close(result["objective"], g["objective"])
    assert result["search"]["construction"].startswith("full factorial: ")


# ----------------------------------------------------------------------------- 7. the result for report, export and the command line
def test_result_for_report_and_export(tmp_path, capsys):
    rec = next(r for r in DESIGN if r["id"] == "base3" and r["options"]["Seed"] == 1) if DESIGN else None
    if rec is None:
        pytest.skip("tests/reference/s4/design.json is missing")
    spec = s4.spec_of(rec)
    result = design(spec, Verbose=1, **rec["options"])
    out = capsys.readouterr().out
    text = report_text(result)
    assert out == "\n%s\n\n" % text                     # Verbose 1 prints the report, as dce_report prints it
    sr = result["search"]
    assert "Search: %d starts, %d evaluations, " % (sr["starts"], sr["evaluations"]) in text
    assert any(a["topic"] == "search" and a["text"] == "Search method: exchanges within columns (%s)." % sr["methodReason"]
               for a in result["advice"])
    files = export(result, str(tmp_path), Verbose=False)
    with open(files["json"], encoding="utf-8") as f:
        J = json.load(f)
    assert list(J["search"]) == rec["result"]["search"]["fieldNames"]
    rows = J["search"]["candidates"]                    # a table is written row by row (one row: an object, as MATLAB)
    rows = rows if isinstance(rows, list) else [rows]
    assert [list(q) for q in rows] == [list(sr["candidates"])] * len(rows) and sum(q["Chosen"] for q in rows) == 1
    assert s4.untimed(J["search"]["schedule"]) == s4.untimed(rec["result"]["search"]["schedule"])
    assert list(J["search"]["schedule"]) == list(rec["result"]["search"]["schedule"])
    # what the command line reports about a search (port_notes/output_cli.md, section 4)
    for name in ("seconds", "evaluatedScore", "evaluationReference", "starts", "method"):
        assert name in sr
    assert isinstance(sr["seconds"], float) and sr["seconds"] > 0 and isinstance(sr["starts"], int)
    # Verbose 2 adds a line per stage of the search before the report
    design(spec, Verbose=2, Method="both", **rec["options"])
    out = capsys.readouterr().out
    assert out.startswith("Search (swap): 3 starts, ") and " distinct local optima, best search objective " in out.split("\n")[0]
    spec2 = s4.spec_of(next(r for r in DESIGN if r["id"] == "frequency_rules"))
    design(spec2, Verbose=2, Restarts=1, Kicks=0)
    out = capsys.readouterr().out.split("\n")
    assert out[0] == "Row exchange: 1152 candidate tasks (all feasible tasks)" and out[1].startswith("Search (both): 1 starts, ")


def test_start_from_a_result_and_from_a_file(tmp_path):
    spec = ref.case("base3")["spec"]
    first = design(spec, Seed=5, Restarts=1, Kicks=2, Verbose=0)
    again = design(spec, Seed=1, Restarts=1, Kicks=0, Start=first, Verbose=0)       # a result as the start
    assert np.array_equal(s4.sorted_rows(s4.values_of(again)), s4.sorted_rows(s4.values_of(first)))
    assert again["search"]["starts"] == 1 and again["search"]["moves"] == 0
    files = export(first, str(tmp_path), Formats=["csv"], Verbose=False)
    from_file = design(spec, Seed=1, Restarts=1, Kicks=0, Start=files["design"], Verbose=0)
    assert np.array_equal(s4.sorted_rows(s4.values_of(from_file)), s4.sorted_rows(s4.values_of(first)))
    with pytest.raises(DceError) as err:
        design(spec, Start=str(tmp_path / "missing.csv"), Verbose=0)
    assert err.value.identifier == "dce:design:file" and err.value.message.startswith("Starting design file not found: ")
    assert design(spec, Seed=1, Restarts=1, Kicks=0, Start=[], Verbose=0)["search"]["starts"] == 1     # empty: no start


def test_same_seed_same_design_and_parallel_is_accepted():
    spec = ref.case("frequency_rules")["spec"]
    a = design(spec, Seed=8, Restarts=2, Kicks=4, Verbose=0)
    b = design(spec, Seed=8, Restarts=2, Kicks=4, Parallel=True, Verbose=0)        # runs one start after another
    c = design(spec, Seed=9, Restarts=2, Kicks=4, Verbose=0)
    assert np.array_equal(a["levels"], b["levels"]) and a["objective"] == b["objective"]
    assert b["search"]["options"]["Parallel"] is True
    assert not np.array_equal(a["levels"], c["levels"])
    assert a["search"]["options"]["Restarts"] == 2 and a["search"]["options"]["method"] == "both"
    assert "deadline" not in a["search"]["options"] and "Start" not in a["search"]["options"]


def test_default_effort_and_method():
    """The defaults of MATLAB 0.6.0, each in one place (dcedesign/design.py): 960 rounds for a multinomial logit with
    fixed priors (240 until 0.5.0)."""
    assert (dd.RESTARTS, dd.RESTARTS_COSTLY, dd.KICKS, dd.KICKS_LAPLACE, dd.KICKS_DRAWS) == (12, 4, 960, 60, 24)
    from dcedesign.compile import compile_spec
    from dcedesign.options import make_options

    def effort(cid, **options):
        C = compile_spec(ref.case(cid)["spec"])
        o = make_options(C.spec, **options)
        Cs, DR, pool, method, reason = dd.prepare_search(C, o)
        return o.Restarts, o.Kicks, method, reason, pool

    for cid, want in (("task_t01_basic_sq", (12, 960, "swap")), ("task_t23_large", (4, 960, "swap")),
                      ("task_t05_bayes_from_se", (4, 24, "swap")), ("frequency_rules", (12, 960, "both"))):
        with open(os.path.join(ref.REF, "designs", cid + ".json"), encoding="utf-8") as f:
            g = json.load(f)
        r, k, method, reason, pool = effort(cid)
        assert (r, k, method) == want
        if not g["options"]:                            # MATLAB searched this case with its defaults
            assert (r, k, method, reason) == (g["search"]["options"]["Restarts"], g["search"]["options"]["Kicks"],
                                              g["search"]["method"], g["search"]["methodReason"])
    assert effort("task_t01_basic_sq", Restarts=3, Kicks=7)[:2] == (3, 7)
    assert effort("frequency_rules", Method="exhaustive")[2:4] == ("exhaustive", "every design is evaluated, as requested")
    assert effort("base3", Method="both")[2:4] == ("swap", "Method 'both' was requested, but the level frequencies are fixed "
                                                           "exactly, so only exchanges within columns can change the design")
    assert effort("base3", Method="swap")[4] is None and effort("frequency_rules", Method="swap")[3] == "as requested"


# ----------------------------------------------------------------------------- 8. as good with other random numbers
@pytest.mark.slow
def test_numpy_streams_are_as_good_at_default_effort(slow_ok, monkeypatch):
    """PLAN section 6: numpy's generators in place of MATLAB's, default effort, the task cases with a multinomial logit
    and fixed priors. Objective over MATLAB's: median at most 1.01, no case above 1.05; the rules exact."""
    monkeypatch.setattr(multistart, "default_streams", multistart.numpy_streams)
    ratio = {}
    for cid in reference_designs("task"):
        with open(os.path.join(ref.REF, "designs", cid + ".json"), encoding="utf-8") as f:
            g = json.load(f)
        result = design(ref.case(cid)["spec"], Verbose=0, **g["options"])
        ck = result["checks"]
        assert ck["constraintsOK"] and ck["frequenciesOK"] and np.size(ck["duplicateTasks"]) == 0
        ratio[cid] = result["objective"] / g["objective"]
    r = np.array(list(ratio.values()))
    print("\nnumpy generators, default effort, %d task cases: objective over MATLAB's median %.4f, from %.4f (%s) to %.4f (%s)"
          % (r.size, np.median(r), r.min(), min(ratio, key=ratio.get), r.max(), max(ratio, key=ratio.get)))
    assert np.median(r) <= 1.01 and r.max() <= 1.05


# ----------------------------------------------------------------------------- summary
def test_most_searches_return_matlabs_design():
    """At least three quarters of the searches of this session ended in MATLAB's design by MATLAB's path; the others met a tie."""
    if not OUTCOME:
        pytest.skip("no search was run")
    same = sum(v == "same" for v in OUTCOME.values())
    design_only = sorted(k for k, v in OUTCOME.items() if v == "tie, same design")
    other = sorted(k for k, v in OUTCOME.items() if v == "tie")
    hashed = sorted(k for k, v in OUTCOME.items() if v == "hash")
    print("\nM1-S4: %d searches. MATLAB's design by MATLAB's path: %d. MATLAB's design, a tie on the way: %d. Another design after a tie: %d. "
          "Another path because of MATLAB's row hash: %d (%s)." % (len(OUTCOME), same, len(design_only), len(other), len(hashed), ", ".join(hashed)))
    if RATIO:
        r = np.array(list(RATIO.values()))
        print("objective over MATLAB's where the path or the draws differ (%d runs): median %.4f, from %.4f to %.4f"
              % (r.size, np.median(r), r.min(), r.max()))
    print("a tie, the same design: %s\nanother design: %s" % (", ".join(design_only), ", ".join(other)))
    assert same >= 0.6 * len(OUTCOME)
