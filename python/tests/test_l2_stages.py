"""The panel stages of ``design`` and ``panelpolish`` against MATLAB, state by state (tests/reference/l2).

What is compared, and how (see ``l2_common``):

1. ``panelpolish`` from a blocked random start (polish.json): the exchanges
   MATLAB made, its counts and criteria. All draws are Python's own (Halton).
2. The Laplace stage of every run of stages.json, from MATLAB's blocked
   candidates: the Laplace criteria, the factor to the units of the panel
   criterion, the exchanges within blocks of every candidate, the scores.
   Runs with Sobol draws get MATLAB's draws of the Laplace model, and the
   evaluations of changed candidates on the panel model (importance sampling
   with MATLAB's normal numbers) are taken from the file.
3. The panel stage (PanelPolish), from MATLAB's chosen design: the exchanges,
   the confirmation on other respondents, whether the result was kept.
4. The whole of ``design`` for the runs whose draws Python makes itself, with
   MATLAB's blocks: the design row for row, the objective, the notes word for
   word, the search record with ``laplaceStage`` and ``panelStage``.
5. With Python's own draws and blocks (the defaults): a design that is as
   good, on one evaluation for both, and the same notes apart from counts.

The default run takes a part of every list; ``-m slow`` or DCE_SLOW=1 runs all.
"""
import copy
import math
import os
import re

import numpy as np
import pytest

import advice_reference as ar
import l2_common as l2
import reference as ref
import s4_common as s4
from dcedesign import rng as _rng
from dcedesign.compile import compile_spec
from dcedesign.design import design
from dcedesign.evaluate import evaluate
from dcedesign.feasible import dups, rowok
from dcedesign.measures import measures
from dcedesign.options import make_options
from dcedesign.panelpolish import panelpolish

STAGES = l2.runs("stages") + l2.runs("more")
POLISH = l2.runs("polish")
pytestmark = pytest.mark.skipif(not STAGES, reason="tests/reference/l2 is missing: run dce_dev_reference('Only', '^l2') in MATLAB")

#: what happened in the runs of this session (read by the summary test)
OUTCOME: dict = {}
RATIO: dict = {}

POLISH_KEYS = ["passes", "moves", "evaluations", "before", "after", "timedOut", "confirmed", "accepted", "evalBefore", "evalAfter"]


def slow(request) -> bool:
    return "slow" in (request.config.getoption("markexpr") or "") or os.environ.get("DCE_SLOW") == "1"


@pytest.fixture
def slow_ok(request):
    if not slow(request):
        pytest.skip("slow: run with -m slow or DCE_SLOW=1")


def has(rec: dict, name: str) -> bool:
    return isinstance(rec.get(name), dict)


def say(*args) -> None:
    pass


def criteria(meas: dict) -> np.ndarray:
    return np.array([mm["criterion"] for mm in meas["models"]], dtype=float)


# ----------------------------------------------------------------------------- 1. panelpolish from a random start
@pytest.mark.parametrize("rec", POLISH, ids=l2.run_id)
def test_panelpolish_from_a_start(rec):
    C = compile_spec(copy.deepcopy(rec["spec"]))
    assert C.hash == rec["hash"]
    o = make_options(C.spec, Verbose=0, **l2.options_of(rec))
    if o.PanelPolish is None:
        o.PanelPolish = 3
    o.deadline = 0.0 if rec["limit"] == 0 else math.inf
    D, y, scale = l2.levels(rec["D"]), l2.labels(rec["y"]), ref.vec(rec["scale"])
    if rec["mode"] == "laplace":
        CL, DRL = l2.dd.laplace_model(C, o)
        Dp, st = panelpolish(C, D, y, o, scale, CL, DRL)
    else:
        Dp, st = panelpolish(C, D, y, o, scale)
    l2.check_polish(Dp, st, rec["st"], C.M)
    assert bool(rowok(C, Dp).all()) == bool(rec["rowsOK"]) and int(dups(C, Dp).sum()) == rec["duplicates"]
    # exchanges within blocks keep the levels of every column in every block
    for b in np.unique(y):
        for k in range(C.K):
            assert np.array_equal(np.sort(Dp[y == b, k]), np.sort(D[y == b, k]))
    if rec["limit"] == 0:
        assert st["timedOut"] and st["passes"] == 1
    OUTCOME["polish:" + rec["id"]] = st["moves"]


def test_panelpolish_runs_cover():
    if not POLISH:
        pytest.skip("tests/reference/l2/polish.json is missing")
    st = {r["id"]: r["st"] for r in POLISH}
    assert {r["mode"] for r in POLISH} == {"laplace", "panel"}
    assert any(s["timedOut"] for s in st.values()) and any(s["moves"] >= 5 for s in st.values())
    assert any(s["passes"] >= 3 for s in st.values())


def test_panelpolish_start_not_identified():
    """Every task the same: the criterion is not finite, and the design comes back unchanged."""
    if not l2.have("polish"):
        pytest.skip("tests/reference/l2/polish.json is missing")
    q = l2.load("polish")["notIdentified"]
    C = compile_spec(copy.deepcopy(q["spec"]))
    o = make_options(C.spec, Verbose=0, **q["options"])
    D, y = l2.levels(q["D"]), l2.labels(q["y"])
    Dp, st = panelpolish(C, D, y, o, [1.0])
    assert np.array_equal(Dp, D) and (st["passes"], st["moves"], st["evaluations"]) == (0, 0, 0)
    assert np.all(np.isinf(st["before"])) and np.all(np.isinf(ref.vec(q["st"]["before"])))
    assert not st["timedOut"] and not st["confirmed"]


# ----------------------------------------------------------------------------- 2. the Laplace stage
LAPLACE = [r for r in STAGES if has(r, "laplace")]
QUICK_LAPLACE = ("blocks_default_seed2", "t09_default", "two_models_default", "bayes_default", "blocks_halton_seed5", "t18_halton",
                 "unit_design_halton", "two_models_raw_halton", "no_blocking_halton")


def run_laplace(rec: dict, monkeypatch) -> None:
    C, o, oV = l2.setup(rec)
    L = rec["laplace"]
    cand = rec["candidates"]
    nc = len(cand["D"])
    panel_idx = [int(m) for m in ref.idx(rec["panelIdx"])]
    res = [{"D": l2.levels(cand["D"][i]), "y": l2.labels(cand["y"][i]), "bout": None, "meas": None} for i in range(nc)]
    start = [r["D"].copy() for r in res]
    crit0 = l2.matrix(cand["crit"], nc)
    crit_after = l2.matrix(L["critAfter"], nc)
    scale = ref.vec(rec["scale"])
    polished = [l2.levels(q["D"]) for q in L["polish"]]
    own = l2.reproducible(rec)
    if own:
        # the draws of the Laplace model are Python's own: they must be MATLAB's
        CL, DRL = l2.dd.laplace_model(C, o)
        for m, w in enumerate(L["draws"]):
            assert DRL[m].R == w["R"] and ref.close(DRL[m].B, l2.l1.coefficients(w["B"], C.model[m].P), rtol=1e-12)
        real = measures
    else:
        CL, DRL = l2.laplace_pair(C, o, L["draws"])
        monkeypatch.setattr(l2.dd, "laplace_model", lambda C_, o_: (CL, DRL))

        def real(C_, D_, y_, o_):
            # the panel criterion of a changed candidate needs MATLAB's normal numbers: taken from the file
            assert o_ is oV
            hit = [i for i in range(nc) if np.array_equal(D_, polished[i])]
            assert hit, "a candidate was changed into a design that MATLAB did not reach"
            return l2.stand_in(crit_after[hit[0]])
    monkeypatch.setattr(l2.dd, "measures", real)
    # the Laplace criterion of every candidate before the exchanges
    lc = l2.matrix(L["lc"], nc)
    for i in range(nc):
        mine = l2.dd.laplace_criterion(C, CL, DRL, res[i]["D"], res[i]["y"], panel_idx)
        assert ref.close(mine, lc[i, panel_idx]), ref.explain(mine, lc[i, panel_idx])
    with l2.recorded_polish() as seen:
        lap_stage, scored, crit_ = l2.dd._laplace_stage(C, o, res, crit0.copy(), scale, oV, panel_idx, say)
    stage = L["stage"]
    assert list(lap_stage) == ["moves", "before", "after"]
    assert np.array_equal(lap_stage["moves"], ref.vec(stage["moves"]))
    before, after = l2.matrix(stage["before"], nc), l2.matrix(stage["after"], nc)
    if before is None:
        assert lap_stage["before"] is None and lap_stage["after"] is None and not seen
    else:
        assert lap_stage["before"].shape == (nc, C.M) and lap_stage["after"].shape == (nc, C.M)
        assert ref.close(lap_stage["before"], before), ref.explain(lap_stage["before"], before)
        assert ref.close(lap_stage["after"], after), ref.explain(lap_stage["after"], after)
        assert len(seen) == nc
        for i in range(nc):
            l2.check_polish(seen[i][0], seen[i][1], L["polish"][i], C.M)
            assert np.array_equal(res[i]["D"], polished[i] if lap_stage["moves"][i] > 0 else start[i])
    assert ref.close(scored, l2.matrix(L["scored"], nc)), ref.explain(scored, l2.matrix(L["scored"], nc))
    assert ref.close(crit_, crit_after), ref.explain(crit_, crit_after)
    OUTCOME["laplace:" + rec["id"]] = int(lap_stage["moves"].sum())


@pytest.mark.parametrize("rec", [r for r in LAPLACE if r["id"] in QUICK_LAPLACE], ids=l2.run_id)
def test_laplace_stage(rec, monkeypatch):
    run_laplace(rec, monkeypatch)


@pytest.mark.slow
@pytest.mark.parametrize("rec", [r for r in LAPLACE if r["id"] not in QUICK_LAPLACE], ids=l2.run_id)
def test_laplace_stage_all(rec, monkeypatch, slow_ok):
    run_laplace(rec, monkeypatch)


def test_laplace_runs_cover():
    moves = [int(v) for r in LAPLACE for v in ref.vec(r["laplace"]["stage"]["moves"])]
    assert any(v > 0 for v in moves) and any(v == 0 for v in moves)
    assert any(ref.arr(r["laplace"]["stage"]["before"]).size == 0 for r in LAPLACE)         # only compared
    assert any(len(r["candidates"]["D"]) >= 3 for r in LAPLACE) and any(len(r["candidates"]["D"]) == 1 for r in LAPLACE)
    assert any(ref.arr(r["scale"]).size == 2 for r in LAPLACE)


# ----------------------------------------------------------------------------- 3. the panel stage
PANEL = [r for r in STAGES if has(r, "panel")]
QUICK_PANEL = ("both_stages_halton", "mnl_surrogate_halton", "simulated_halton", "unit_design_blocks_halton", "importance_panel_stage",
               "importance_simulated", "sobol_prior_panel_stage")


def run_panel(rec: dict) -> None:
    C, o, oV = l2.setup(rec)
    Pn = rec["panel"]
    D, y = l2.levels(rec["chosen"]["D"]), l2.labels(rec["chosen"]["y"])
    scale = ref.vec(rec["scale"])
    act = [int(m) for m in np.flatnonzero(np.asarray(C.w, dtype=float).ravel() > 0)]
    own = l2.reproducible(rec)
    kw: dict = {}
    if not own:
        assert isinstance(Pn["draws"], (list, dict)) and len(Pn["draws"]) > 0, "the draws of this run were not written"
        kw["draws"] = l2.polish_draws(C, Pn["draws"])
        if isinstance(Pn["confirmDraws"], (list, dict)) and len(Pn["confirmDraws"]) > 0:
            kw["confirm_draws"] = l2.polish_draws(C, Pn["confirmDraws"])
    Dp, st = panelpolish(C, D, y, o, scale, **kw)
    l2.check_polish(Dp, st, Pn["st"], C.M)
    OUTCOME["panel:" + rec["id"]] = "%d moves, confirmed %d, accepted %d" % (st["moves"], st["confirmed"], Pn["accepted"])
    if not own:
        return
    # the whole stage: the evaluations are reproducible too
    meas, measV = measures(C, D, y, o), measures(C, D, y, oV)
    assert ref.close(criteria(meas), ref.vec(rec["chosen"]["reported"])) and ref.close(criteria(measV), ref.vec(rec["chosen"]["validation"]))
    Df, meas2, bout, polish = l2.dd._panel_stage(C, o, D, y, None, meas, measV, scale, oV, act, say)
    assert list(polish) == POLISH_KEYS
    assert polish["accepted"] == bool(Pn["accepted"])
    assert ref.close(polish["evalBefore"], ref.vec(Pn["evalBefore"])) and ref.close(polish["evalAfter"], ref.vec(Pn["evalAfter"]))
    assert np.array_equal(Df, l2.levels(rec["final"]["D"]))
    assert ref.close(criteria(meas2), ref.vec(rec["final"]["criterion"]))
    if polish["accepted"]:
        assert np.array_equal(Df, Dp) and (bout is not None) == (C.B > 1)
    else:
        assert np.array_equal(Df, D) and meas2 is meas and bout is None
    if polish["moves"] > 0:
        va = criteria(measures(C, Dp, y, oV))
        assert ref.close(va, ref.vec(Pn["validationAfter"]))


@pytest.mark.parametrize("rec", [r for r in PANEL if r["id"] in QUICK_PANEL], ids=l2.run_id)
def test_panel_stage(rec):
    run_panel(rec)


@pytest.mark.slow
@pytest.mark.parametrize("rec", [r for r in PANEL if r["id"] not in QUICK_PANEL], ids=l2.run_id)
def test_panel_stage_all(rec, slow_ok):
    run_panel(rec)


def test_panel_runs_cover():
    st = [r["panel"]["st"] for r in PANEL]
    assert any(s["confirmed"] for s in st) and any(not s["confirmed"] for s in st)
    assert any(s["moves"] > 0 for s in st) and any(s["moves"] == 0 for s in st)
    assert any(r["panel"]["accepted"] for r in PANEL) and any(r["panel"]["st"]["moves"] > 0 and not r["panel"]["accepted"] for r in PANEL)
    assert any(has(r, "laplace") for r in PANEL)            # both stages in one run
    assert any(not l2.reproducible(r) and r["options"].get("PanelIntegration") != "prior" for r in PANEL)    # importance sampling


# ----------------------------------------------------------------------------- 4. the whole of design, with MATLAB's blocks
OWN = [r for r in STAGES if l2.reproducible(r)]
QUICK_DESIGN = ("blocks_halton_seed3", "unit_design_halton", "two_models_halton", "both_stages_halton", "mnl_no_polish_halton")


def same_path(sr: dict, sm: dict) -> bool:
    """The surrogate search made MATLAB's moves: the same counts, the same objective and rounds of every start."""
    if any(sr[name] != sm[name] for name in ("evaluations", "moves", "rowMoves", "distinctOptima")):
        return False
    so = s4.vector(sm["startObjectives"])
    return (sr["startObjectives"].shape == so.shape and ref.close(sr["startObjectives"], so, rtol=1e-9)
            and np.array_equal(sr["startKicks"], s4.vector(sm["startKicks"]))
            and s4.untimed(sr["schedule"]) == s4.untimed(sm["schedule"]))      # the record holds the seconds of the schedule since 0.6.0


def check_result(result: dict, rec: dict, path: bool = True) -> None:
    """Every number and text of the result against MATLAB's run; path False: but not the counts of the search."""
    w = rec["result"]
    sr, sm = result["search"], w["search"]
    assert list(result) == w["fieldNames"] and list(sr) == sm["fieldNames"] and list(sr["options"]) == sm["optionNames"]
    assert result["notes"] == list(w["notes"])
    assert np.array_equal(result["levels"], l2.levels(rec["final"]["D"]))           # row for row, in MATLAB's order
    assert np.array_equal(result["blocks"], l2.labels(rec["final"]["y"]))
    assert np.array_equal(s4.values_of(result), ref.arr(w["values"]))
    assert ref.close(result["objective"], w["objective"]), (result["objective"], w["objective"])
    assert ref.close(criteria(result), ref.vec(w["criterion"]))
    assert ref.close([mm["DerrorFixed"] for mm in result["models"]], ref.vec(w["DerrorFixed"]))
    ck = result["checks"]
    assert ck["constraintsOK"] and ck["frequenciesOK"] and np.size(ck["duplicateTasks"]) == 0
    for name in ("method", "methodReason", "candidatePool", "normalized", "panelSurrogate", "starts", "timedOut", "chosenMethod"):
        assert sr[name] == sm[name], "%s: %r, MATLAB %r" % (name, sr[name], sm[name])
    for name in ("Restarts", "Kicks", "PanelPolish", "PanelSurrogate", "LaplaceDraws", "PanelRespondents", "method"):
        assert sr["options"][name] == sm["options"][name], name
    if path:
        assert same_path(sr, sm)
    for name in ("reference", "evaluationReference", "surrogateScale"):
        assert ref.close(sr[name], s4.vector(sm[name])), name
    assert ref.close(sr["evaluatedScore"], sm["evaluatedScore"])
    cm = sm["candidates"]
    nc = len(cm["Method"])
    assert sr["candidates"]["Method"] == list(cm["Method"]) and list(sr["candidates"]) == list(cm)
    assert np.array_equal(sr["candidates"]["Chosen"], ref.vec(cm["Chosen"]).astype(bool))
    for name in ("SearchObjective", "Score", "Criterion"):
        mine, theirs = np.asarray(sr["candidates"][name], dtype=float), ref.arr(cm[name])
        assert ref.close(mine.reshape(nc, -1), theirs.reshape(nc, -1, order="F")), name
    # the two stages
    if has(rec, "laplace"):
        stage = rec["laplace"]["stage"]
        ls = sr["laplaceStage"]
        assert list(ls) == ["moves", "before", "after"] and np.array_equal(ls["moves"], ref.vec(stage["moves"]))
        before, after = l2.matrix(stage["before"], nc), l2.matrix(stage["after"], nc)
        assert (ls["before"] is None) == (before is None) and (ls["after"] is None) == (after is None)
        if before is not None:
            assert ref.close(ls["before"], before) and ref.close(ls["after"], after)
    else:
        assert sr["laplaceStage"] is None
    if has(rec, "panel"):
        Pn, ps = rec["panel"], sr["panelStage"]
        assert list(ps) == POLISH_KEYS == list(sm["panelStage"])
        for name in ("passes", "moves", "evaluations", "timedOut", "confirmed"):
            assert ps[name] == Pn["st"][name], name
        assert ps["accepted"] == bool(Pn["accepted"])
        for name in ("before", "after"):
            assert ref.close(ps[name], ref.vec(Pn["st"][name])), name
        assert ref.close(ps["evalBefore"], ref.vec(Pn["evalBefore"])) and ref.close(ps["evalAfter"], ref.vec(Pn["evalAfter"]))
    else:
        assert sr["panelStage"] is None
    # the blocks are MATLAB's, evaluated here, also after exchanges within them
    bm = w["blocking"]
    if isinstance(bm, dict):
        bl = result["blocking"]
        assert list(bl) == list(bm)
        for name in ("Psi", "PsiBound", "absentLevels", "absentAvoidable", "extremesOK"):
            assert ref.close(bl[name], bm[name], rtol=1e-9), name
        for name in ("blockSizes", "informationShare", "leaveOneBlockOut"):
            assert ref.close(bl[name], ref.vec(bm[name]), rtol=1e-8), (name, bl[name], ref.vec(bm[name]))
    else:
        assert result["blocking"] is None
    mine = [(a["topic"], a["level"], ar.mask_speed(a["text"])) for a in result["advice"]]
    theirs = [(a["topic"], a["level"], ar.mask_speed(a["text"])) for a in w["advice"]]
    assert mine == theirs


def run_design(rec: dict) -> str:
    """``design`` for a run whose draws are Python's own, with MATLAB's blocks.

    Returns 'same' (MATLAB's design by MATLAB's path: then every number of the
    result is compared), 'tie, same design' (the surrogate search took another
    path to MATLAB's candidates: everything but its counts is compared) or
    'tie' (other candidates: a design that is as good). Only a tie may lead
    away from MATLAB's path (see test_s4_design): two moves with the same
    objective, or two starts that end at the same objective, so that rounding
    decides which of them goes on.
    """
    spec, opts = copy.deepcopy(rec["spec"]), l2.options_of(rec)
    w = rec["result"]
    result = None
    try:
        with l2.matlab_blocks(rec) as used:
            result = design(spec, Verbose=0, **opts)
    except l2.OffPath:
        pass
    same = result is not None and np.array_equal(result["levels"], l2.levels(rec["final"]["D"]))
    if same and same_path(result["search"], w["search"]):
        assert used["n"] > 0 or result["blocking"] is None
        check_result(result, rec)
        return "same"
    with s4.count_ties() as n:
        own = design(spec, Verbose=0, **opts)
    tied = n["objective"] + n["order"] > 0 or s4.tied_starts(own)
    if not tied:                    # the starts before the rounds of perturbation, which choose among them
        tied = s4.tied_starts(design(spec, Verbose=0, **dict(opts, Kicks=0)))
    assert tied, "the search left MATLAB's path and met no tie"
    if same:
        check_result(result, rec, path=False)
        return "tie, same design"
    assert masked(own["notes"]) == masked(w["notes"])
    theirs = evaluate(spec, ref.arr(w["values"]), Blocks=l2.labels(rec["final"]["y"]), Verbose=0, **evaluation_options(opts))["objective"]
    assert ref.close(theirs, w["objective"], rtol=1e-9)
    assert own["objective"] <= 1.08 * theirs
    RATIO["design:" + rec["id"]] = own["objective"] / theirs
    return "tie"


def evaluation_options(opts: dict) -> dict:
    return {k: v for k, v in opts.items() if k in ("Seed", "DrawType", "PanelIntegration", "PanelExactMax", "EvalPanelRespondents",
                                                   "PanelBayesDraws", "EvalPanelDraws", "EvalRandomDraws", "EvalBayesDraws")}


def masked(notes: list) -> list:
    """Notes without what depends on the path of a search: the counts and values, and what the panel stage found."""
    out = []
    for t in notes:
        t = re.sub(r"\d+(\.\d+)?", "#", t)
        cut = t.find(" by exchanges within blocks")
        if t.startswith("Panel mixed logit") and "stage # optimised" in t and cut > 0:
            t = t[:cut]
        out.append(t)
    return out


@pytest.mark.parametrize("rec", [r for r in OWN if r["id"] in QUICK_DESIGN], ids=l2.run_id)
def test_design_with_matlabs_blocks(rec):
    OUTCOME["design:" + rec["id"]] = run_design(rec)


@pytest.mark.slow
@pytest.mark.parametrize("rec", [r for r in OWN if r["id"] not in QUICK_DESIGN], ids=l2.run_id)
def test_design_with_matlabs_blocks_all(rec, slow_ok):
    OUTCOME["design:" + rec["id"]] = run_design(rec)


def test_design_runs_cover_the_notes():
    """The runs reach every text that dce_design writes about a panel model."""
    notes = " ".join(t for r in STAGES for t in r["result"]["notes"])
    for part in ("a respondent answers one block", "a respondent answers every row", "were compared on the same approximation",
                 "were improved by exchanges within blocks (", "the search used the MNL surrogate; the reported",
                 "stage 1 searched with the MNL surrogate", "stage 1 searched with the RP surrogate", "stage 1 searched with the LAPLACE surrogate",
                 " exchange(s), ", "did not improve the objective on the validation sample", "and found nothing to improve.",
                 "The search score scales each active model by its single-model reference design."):
        assert part in notes, part
    reasons = " ".join(r["result"]["search"]["methodReason"] for r in STAGES)
    assert "because of the panel model the search was also run with exchanges within columns only" in reasons
    assert any(ref.vec(r["result"]["search"]["surrogateScale"]).max() != 1 for r in STAGES)


# ----------------------------------------------------------------------------- 5. own draws and own blocks: as good
DEFAULTS = [r for r in STAGES if not l2.reproducible(r) and has(r, "laplace")]


def run_own(rec: dict) -> float:
    """``design`` with the defaults (Sobol draws, importance sampling, own blocks) against MATLAB's design of the run."""
    spec, opts = copy.deepcopy(rec["spec"]), l2.options_of(rec)
    result = design(spec, Verbose=0, **opts)
    w = rec["result"]
    sr, sm = result["search"], w["search"]
    assert list(result) == w["fieldNames"] and list(sr) == sm["fieldNames"] and list(sr["options"]) == sm["optionNames"]
    # the notes are MATLAB's, apart from the numbers of candidates and exchanges (another path)
    assert masked(result["notes"]) == masked(w["notes"])
    for name in ("method", "methodReason", "candidatePool", "normalized", "panelSurrogate", "starts"):
        assert sr[name] == sm[name], name
    ck = result["checks"]
    assert ck["constraintsOK"] and ck["frequenciesOK"] and np.size(ck["duplicateTasks"]) == 0
    assert np.array_equal(np.bincount(result["blocks"]), np.bincount(l2.labels(rec["final"]["y"])))
    nc = len(sr["candidates"]["Method"])
    ls = sr["laplaceStage"]
    assert ls["moves"].shape == (nc,) and (ls["before"] is None) == (ref.arr(rec["laplace"]["stage"]["before"]).size == 0)
    if ls["before"] is not None:
        assert ls["before"].shape == (nc, len(result["models"])) and np.all(ls["after"] <= ls["before"] * (1 + 1e-12))
    # both designs on one evaluation: prior integration with many draws, which has no pools of normal numbers
    ev = dict(evaluation_options(opts), PanelIntegration="prior", DrawType="halton", EvalRandomDraws=2000)
    mine = evaluate(spec, s4.values_of(result), Blocks=result["blocks"], Verbose=0, **ev)["objective"]
    theirs = evaluate(spec, ref.arr(w["values"]), Blocks=l2.labels(rec["final"]["y"]), Verbose=0, **ev)["objective"]
    assert mine <= 1.08 * theirs, (mine, theirs)
    RATIO["own:" + rec["id"]] = mine / theirs
    return mine / theirs


@pytest.mark.slow
@pytest.mark.parametrize("rec", DEFAULTS, ids=l2.run_id)
def test_own_draws_are_as_good(rec, slow_ok):
    """The quick variant of this comparison is test_l2_quality.py::test_reference_design_small_effort."""
    run_own(rec)


# ----------------------------------------------------------------------------- 6. without MATLAB
def test_panelpolish_with_numpy_streams():
    """Another generator of the visiting order gives another path to a design that is at least as good as the start."""
    rec = next(r for r in POLISH if r["id"] == "unit_design_laplace") if POLISH else None
    if rec is None:
        pytest.skip("tests/reference/l2/polish.json is missing")
    C = compile_spec(copy.deepcopy(rec["spec"]))
    o = make_options(C.spec, Verbose=0, **l2.options_of(rec))
    D, y = l2.levels(rec["D"]), l2.labels(rec["y"])
    CL, DRL = l2.dd.laplace_model(C, o)
    Dp, st = panelpolish(C, D, y, o, [1.0], CL, DRL, rng=_rng.stream(o.Seed, _rng.POLISH))
    assert st["moves"] > 0 and st["after"][0] < st["before"][0] and not np.array_equal(Dp, D)
    assert np.array_equal(D, l2.levels(rec["D"]))           # the argument is not changed
    assert rowok(C, Dp).all() and not dups(C, Dp).any()
    # the Laplace criterion that the stage reports is that of the design it returns
    assert ref.close(st["after"][0], l2.dd.laplace_criterion(C, CL, DRL, Dp, y, [0])[0])
    assert ref.close(st["before"][0], l2.dd.laplace_criterion(C, CL, DRL, D, y, [0])[0])
    # without the kept task informations (large problems) the stage makes the same exchanges
    keep = l2.pp._KEEP_ELEMENTS
    try:
        l2.pp._KEEP_ELEMENTS = 0
        Dq, sq = panelpolish(C, D, y, o, [1.0], CL, DRL, rng=_rng.stream(o.Seed, _rng.POLISH))
    finally:
        l2.pp._KEEP_ELEMENTS = keep
    assert np.array_equal(Dq, Dp) and (sq["moves"], sq["evaluations"]) == (st["moves"], st["evaluations"])
    assert ref.close(sq["after"], st["after"], rtol=1e-12)


@pytest.mark.parametrize("cid", ["panel_blocks_exact", "task_t09_panel_mxl", "three_factors", "frequency_rules", "labelled_dominance_list",
                                 "scenario", "task_t23_large"])
def test_repeat_check_is_dups(cid):
    """The fast test for a repeated task that the stage uses gives the answer of ``dups`` (exact and mirrored repeats)."""
    if cid not in ref.case_ids():
        pytest.skip("tests/reference/cases/%s.json is missing" % cid)
    C = compile_spec(copy.deepcopy(ref.case(cid)["spec"]))
    f = l2.pp._repeat_check(C)
    gen = np.random.default_rng(7)
    seen = set()
    for trial in range(300):
        D = np.column_stack([gen.integers(0, int(C.L[k]), size=C.S) for k in range(C.K)])
        kind = trial % 4
        i, j = gen.choice(C.S, size=2, replace=False)
        if kind == 1:                                       # an exact repeat
            D[i] = D[j]
        elif kind == 2 and C.mirrorPairs:                   # a mirrored repeat
            mp = C.mirrorPairs[int(gen.integers(len(C.mirrorPairs)))]
            D[i] = D[j]
            D[i, np.concatenate([mp.ka, mp.kb])] = D[j, np.concatenate([mp.kb, mp.ka])]
        elif kind == 3 and C.mirrorPairs:                   # a task that is its own mirror image is no repeat
            mp = C.mirrorPairs[0]
            D[i, mp.kb] = D[i, mp.ka]
        want = bool(dups(C, D).any())
        assert f(D) == want, (cid, trial, kind)
        seen.add(want)
    assert seen == {True, False} or not C.unique


def test_time_limit_in_the_panel_stage_is_reported(monkeypatch):
    """A panel stage that ran out of time marks the search as timed out, with the note (dce_design.m, lines 499 to 501 and 508)."""
    if "panel_blocks_exact" not in ref.case_ids():
        pytest.skip("tests/reference/cases/panel_blocks_exact.json is missing")
    orig = l2.dd.panelpolish

    def out_of_time(*args, **kw):
        D, st = orig(*args, **kw)
        st["timedOut"] = True
        return D, st

    monkeypatch.setattr(l2.dd, "panelpolish", out_of_time)
    spec = copy.deepcopy(ref.case("panel_blocks_exact")["spec"])
    r = design(spec, Verbose=0, Restarts=1, Kicks=0, PanelSurrogate="mnl", PanelPolish=1, DrawType="halton", PanelIntegration="prior",
               MaxTime=1000)
    assert r["search"]["timedOut"] and r["search"]["panelStage"]["timedOut"]
    assert r["notes"][-1] == "MaxTime (1000 s) was reached; the design is the best found so far."


@pytest.mark.slow
def test_bayesian_logit_next_to_a_panel_model(slow_ok):
    """Not compared with MATLAB: the second optimisation on more prior draws together with the stages of a panel model."""
    if not POLISH:
        pytest.skip("tests/reference/l2/polish.json is missing")
    rec = next(r for r in POLISH if r["id"] == "bayes_mnl_laplace")
    r = design(copy.deepcopy(rec["spec"]), Verbose=0, Restarts=2, Kicks=2, BayesDraws=16, DrawType="halton", PanelIntegration="prior")
    sr = r["search"]
    nc = len(sr["candidates"]["Method"])
    assert sr["laplaceStage"]["moves"].shape == (nc,) and sr["laplaceStage"]["before"].shape == (nc, 2)
    assert np.all(sr["laplaceStage"]["before"][:, 0] == 0) and np.all(sr["laplaceStage"]["before"][:, 1] > 0)
    assert sr["normalized"] and sr["panelSurrogate"] == "laplace" and [mm["stat"] for mm in r["models"]] == ["mean", "fixed"]
    ck = r["checks"]
    assert ck["constraintsOK"] and ck["frequenciesOK"] and np.size(ck["duplicateTasks"]) == 0
    assert any(t.startswith("Panel mixed logit (a respondent answers one block): the search used a Laplace approximation") for t in r["notes"])


def test_summary_of_the_session():
    """Not a test of the package: prints what the runs of this session showed (``-s`` to see it)."""
    if not OUTCOME and not RATIO:
        pytest.skip("no runs in this session")
    kinds = sorted({k.split(":")[0] for k in OUTCOME})
    print("\nl2:", ", ".join("%s %d" % (k, sum(1 for q in OUTCOME if q.startswith(k + ":"))) for k in kinds))
    d = [v for k, v in OUTCOME.items() if k.startswith("design:")]
    if d:
        print("l2 design with MATLAB's blocks: %d same, %d tie with MATLAB's design, %d tie with another design"
              % (d.count("same"), d.count("tie, same design"), d.count("tie")))
    if RATIO:
        v = np.array(list(RATIO.values()))
        print("l2 objective over MATLAB's: median %.4f, from %.4f to %.4f (%d runs)" % (np.median(v), v.min(), v.max(), v.size))
