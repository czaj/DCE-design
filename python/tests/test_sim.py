"""dcedesign.simulate against dce_simulate (work package M6-S1).

Reference: tests/reference/sim, written by ``dce_dev_reference('Only', '^sim$')``: one file per run of
dce_simulate with its whole output, what it printed, and every replication (choice counts, estimates,
standard errors, log-likelihood, Newton steps, why a fit failed); errors.json; probes in INDEX.json.

Three kinds of comparison:
1. deterministic, the estimator: MATLAB's choice counts of every replication go through ``_mnl_fit``;
2. deterministic, everything else: with MATLAB's uniform numbers (``_MatlabStream``) the choices, and so
   the whole output, are MATLAB's wherever the respondents need no normal draws; where they do, the numbers
   MATLAB drew are replayed from the file, and the output is rebuilt from MATLAB's counts;
3. statistical: the package's own streams against MATLAB's output (in test_sim_statistics.py).
"""
import json
import os
from functools import lru_cache

import numpy as np
import pytest

import reference as ref
from dcedesign import DceError
from dcedesign.compile import compile_spec
from dcedesign.evaluate import evaluate
from dcedesign.simulate import (_fixed, _long_data, _MatlabStream, _mnl_fit, _derivatives, _prepare, _probs, _simulate,
                                _simulate_choices, _summarise, simulate)

SIM = os.path.join(ref.REF, "sim")
HAVE = os.path.isfile(os.path.join(SIM, "INDEX.json"))
pytestmark = pytest.mark.skipif(not HAVE, reason="tests/reference/sim is missing: run dce_dev_reference('Only', '^sim$') in MATLAB")

WHY = {0: "converged", 1: "singular", 2: "linesearch", 3: "iterations", 4: "refused"}
# Tolerances of the estimator against MATLAB, relative to 1 + |value|. Seen over the 1849 fits of the reference that
# converge (31.12.2026): estimates 3.4e-13 (regressors of 0.0001; 2e-15 in the other runs), standard errors 5e-14
# (an inverse), log-likelihood 7e-16; the same number of Newton steps and of halved steps in every one.
TOL_B = 1e-11
TOL_SE = 1e-10
TOL_LL = 1e-12
TOL_OUT = 1e-10         # the tables of the output, relative to the largest element of a column (seen: 3e-13)


@lru_cache(maxsize=None)
def load(name: str):
    """A file of tests/reference/sim."""
    with open(os.path.join(SIM, name + ".json"), encoding="utf-8") as f:
        return json.load(f)


ALL = load("INDEX")["runs"] if HAVE else []
RUNS = [r for r in ALL if "error" not in load(r)]
STOPPED = [r for r in ALL if "error" in load(r)]            # runs in which dce_simulate itself stopped with an error


def file_result(q: dict) -> dict:
    """What simulate reads of a result, from MATLAB's result in the file."""
    return {"name": q["name"], "rows": int(q["rows"]), "blocks": ref.vec(q["blocks"]).astype(np.int64),
            "levels": ref.arr(q["levels"]).astype(np.int64) - 1, "alternatives": list(q["alternatives"]), "spec": q["spec"],
            "sampleSize": q["sampleSize"], "design": {}}


@lru_cache(maxsize=None)
def result_of(name: str, i: int = -1):
    """The result of a run (or of an error record): made by ``evaluate`` where Python can evaluate the models.

    Mixed logit and Bayesian models need packages that are not ported yet (M3-R1, M3-P1, M2-D1); for them the
    result is MATLAB's, from the file. Returns (result, made by Python).
    """
    w = load(name) if i < 0 else load(name)[i]
    q = file_result(w["result"])
    V = ref.arr(w["values"])
    y = ref.vec(w["blocks"])
    opts = dict(w.get("evaluate") or {})
    opts["Verbose"] = 0
    if y.size:
        opts["Blocks"] = y
    try:
        r = evaluate(w["spec"], V, **opts)
    except NotImplementedError:
        return q, False
    assert r["rows"] == q["rows"] and r["alternatives"] == q["alternatives"] and r["name"] == q["name"]
    assert np.array_equal(r["blocks"], q["blocks"]) and np.array_equal(r["levels"], q["levels"])
    if all(Mm.type == "mnl" for Mm in compile_spec(w["spec"], True).model):
        assert [s["respondents"] for s in r["sampleSize"]] == [s["respondents"] for s in q["sampleSize"]]
    else:
        # a simulated information matrix depends on the draws: the default number of respondents must be MATLAB's
        r["sampleSize"] = q["sampleSize"]
    return r, True


def options_of(w: dict, **more) -> dict:
    o = dict(w["options"])
    o["Verbose"] = 0
    o.update(more)
    return o


def needs_normals(w: dict) -> bool:
    """The respondents of the run have normal or lognormal coefficients: MATLAB's randn."""
    s = _prepare(result_of(w["id"])[0], None, options_of(w))
    return bool(np.any(np.isin(s.Mt.rdist[s.Mt.ridx], (1, 2)))) if s.mixed else False


def counts(w: dict) -> np.ndarray:
    """MATLAB's choice counts J-by-S-by-R as [R, S, J]."""
    a = ref.arr(w["reps"]["cnt"])
    while a.ndim < 3:
        a = a[..., None]
    return np.transpose(a, (2, 1, 0))


def table(t: dict) -> dict:
    """A table of the reference files as a dict of columns."""
    return {k: (ref.vec(t["columns"][k]) if ref.is_arr(t["columns"][k]) else list(t["columns"][k])) for k in t["names"]}


def same_output(o: dict, w: dict, rtol: float, quantile_rtol: float = None) -> None:
    """The output of simulate against the output of dce_simulate in a reference file."""
    m = w["out"]
    assert [k for k in o if k != "costNotNegative" or m["hasCostNotNegative"]] == m["fields"]
    assert o["estimated"] == m.get("estimated", "mnl")
    assert o["model"] == m["model"] and o["respondents"] == m["respondents"] and o["replications"] == m["replications"]
    assert np.array_equal(o["respondentsPerBlock"], ref.vec(m["respondentsPerBlock"]))
    assert o["successfulFits"] == m["successfulFits"] and o["seed"] == m["seed"]
    assert ref.close(o["converged"], m["converged"], rtol=1e-15)
    par = table(m["parameters"])
    assert list(o["parameters"]) == m["parameters"]["names"]
    assert o["parameters"]["Parameter"] == par["Parameter"]
    for k in m["parameters"]["names"][1:]:
        # the bias is a difference of numbers that are nearly equal: measure it against 100 %
        atol = 100 * rtol if k == "BiasPct" else 0.0
        assert ref.close(o["parameters"][k], par[k], rtol=rtol, atol=atol), (k, ref.explain(o["parameters"][k], par[k]))
    if m["wtp"]["names"]:
        wt = table(m["wtp"])
        assert list(o["wtp"]) == m["wtp"]["names"] and o["wtp"]["Parameter"] == wt["Parameter"]
        for k in m["wtp"]["names"][1:]:
            assert ref.close(o["wtp"][k], wt[k], rtol=quantile_rtol or rtol), (k, ref.explain(o["wtp"][k], wt[k]))
        assert ref.close(o["costNotNegative"], m["costNotNegative"], rtol=1e-15)
    else:
        assert o["wtp"] == {} and "costNotNegative" not in o
    assert o["notes"] == m["notes"]


def same_data(d: dict, m: dict) -> None:
    """A long table of simulate against out.data of dce_simulate."""
    assert list(d) == m["names"] and len(d["Respondent"]) == m["height"] and d["Chosen"].sum() == m["sumChosen"]
    if "table" in m:
        t = table(m["table"])
        assert d["Alternative"] == t["Alternative"]
        for k in m["names"]:
            if k != "Alternative":
                assert np.array_equal(np.asarray(d[k], dtype=float), t[k], equal_nan=True), k


# ---------------------------------------------------------------------------- the set-up
@pytest.mark.parametrize("rid", RUNS)
def test_setup(rid):
    """Respondents per block and per task, the true values and the information matrix that gives PredictedSE."""
    w = load(rid)
    r, _ = result_of(rid)
    s = _prepare(r, None, options_of(w))
    u = w["setup"]
    assert s.N == u["respondents"] and s.mixed == u["mixed"] and s.Mt.type == u["type"]
    assert np.array_equal(s.n_per, ref.vec(u["respondentsPerBlock"]))
    assert np.array_equal(s.n_task, ref.vec(u["respondentsPerTask"]))
    assert np.array_equal(s.blocks, ref.vec(u["blocksUsed"]))
    assert ref.close(s.truth, ref.vec(u["truth"]), rtol=1e-15)
    _, Hs = _derivatives(s.X, _probs(s.X, s.truth), np.zeros(s.X.shape[:2]), s.n_task)
    assert ref.close(Hs, ref.arr(u["information"]), rtol=1e-12), ref.explain(Hs, ref.arr(u["information"]))


# ---------------------------------------------------------------------------- the estimator on MATLAB's data
def fits(rid: str):
    w = load(rid)
    s = _prepare(result_of(rid)[0], None, options_of(w))
    return s, [_mnl_fit(s.X, c, s.n_task, s.truth) for c in counts(w)]


@pytest.mark.parametrize("rid", RUNS)
def test_estimator(rid):
    """Estimates, standard errors, log-likelihood, Newton steps, halvings and the reason of a failure, fit by fit."""
    w = load(rid)
    q = w["reps"]
    s, ff = fits(rid)
    P = s.Mm.P
    b = np.atleast_2d(ref.arr(q["b"])).reshape(P, -1).T
    se = np.atleast_2d(ref.arr(q["se"])).reshape(P, -1).T
    ok = ref.vec(q["ok"]).astype(bool)
    why = ref.vec(q["why"]).astype(int)
    it = ref.vec(q["iterations"]).astype(int)
    ll = ref.vec(q["loglik"])
    nh = ref.vec(q["halvings"]).astype(int)
    assert len(ff) == w["out"]["replications"]
    for r, f in enumerate(ff):
        where = "%s, replication %d (%s)" % (rid, r + 1, WHY[why[r]])
        assert f.ok == ok[r], where
        if WHY[why[r]] in ("converged", "refused"):
            assert f.status == WHY[why[r]] and f.iterations == it[r] and f.halvings == nh[r], where
            assert np.all(np.abs(f.b - b[r]) <= TOL_B * (1 + np.abs(b[r]))), (where, f.b, b[r])
            assert abs(f.loglik - ll[r]) <= TOL_LL * (1 + abs(ll[r])), (where, f.loglik, ll[r])
        else:
            # No maximum (a separated sample): the fit fails in both languages. Once the log-likelihood has reached
            # zero to rounding, gradient and information are rounding noise, and the step at which the information
            # is called singular (or the 60 steps end) is not the same on two machines. Only the verdict is compared.
            assert f.status in ("singular", "linesearch", "iterations"), where
        if f.ok:
            mine = np.sqrt(np.maximum(np.diag(f.V), 0))
            assert np.all(np.abs(mine - se[r]) <= TOL_SE * (1 + se[r])), (where, mine, se[r])
        else:
            assert np.all(np.isnan(se[r])), where


CRAFTED = list(range(len(load("estimator")))) if HAVE and os.path.isfile(os.path.join(SIM, "estimator.json")) else []


@pytest.mark.parametrize("i", CRAFTED, ids=[load("estimator")[i]["id"] for i in CRAFTED])
def test_estimator_on_written_inputs(i):
    """Starts far from the maximum (halved steps, no acceptable step), a fit outside the bounds, inputs without a likelihood."""
    e = load("estimator")[i]
    X = np.transpose(ref.arr(e["Xt"]), (2, 1, 0))               # MATLAB P-by-J-by-S
    f = _mnl_fit(X, ref.arr(e["cnt"]).T, ref.vec(e["nTask"]), ref.vec(e["start"]))
    b, V = ref.vec(e["b"]), ref.arr(e["V"])
    assert f.ok == e["ok"] and f.status == WHY[e["why"]], (f.status, WHY[e["why"]])
    assert f.iterations == e["iterations"] and f.halvings == e["halvings"]
    assert np.all(np.abs(f.b - b) <= TOL_B * (1 + np.abs(b))), (f.b, b)
    assert ref.close(f.loglik, e["loglik"], rtol=TOL_LL)
    assert np.array_equal(np.isnan(f.V), np.isnan(V))
    if not np.any(np.isnan(V)):
        sd = np.sqrt(np.diag(V))
        assert ref.close(f.V / np.outer(sd, sd), V / np.outer(sd, sd), rtol=TOL_SE), ref.explain(f.V, V)


@pytest.mark.parametrize("rid", RUNS)
def test_output_from_counts(rid):
    """MATLAB's counts through the estimator and the summary give MATLAB's output, also for mixed logit respondents."""
    w = load(rid)
    s, ff = fits(rid)
    est = np.array([f.b if f.ok else np.full(s.Mm.P, np.nan) for f in ff])
    se = np.array([np.sqrt(np.maximum(np.diag(f.V), 0)) if f.ok else np.full(s.Mm.P, np.nan) for f in ff])
    out = _summarise(s, est, se, np.array([f.ok for f in ff]))
    same_output(out, w, rtol=TOL_OUT)


# ---------------------------------------------------------------------------- the choices
@pytest.mark.parametrize("rid", RUNS)
def test_choices_with_matlabs_uniform_numbers(rid):
    """With MATLAB's stream the choice counts of every replication are MATLAB's (no normal draws)."""
    w = load(rid)
    if needs_normals(w):
        pytest.skip("normal draws: MATLAB's randn is not reproduced (see test_choices_replayed)")
    s = _prepare(result_of(rid)[0], None, options_of(w))
    src = _MatlabStream(w["out"]["seed"])
    for r, c in enumerate(counts(w)):
        cnt, _ = _simulate_choices(s.Mt, s.X, s.blocks, s.n_per, src, False)
        assert np.array_equal(cnt, c), "%s, replication %d" % (rid, r + 1)


class Replay:
    """The random numbers that MATLAB drew in one replication, call by call."""

    def __init__(self, records: list) -> None:
        self.records = list(records)

    def _next(self, kind: str, n: int) -> np.ndarray:
        rec = self.records.pop(0)
        v = ref.vec(rec["values"])
        assert rec["kind"] == kind and v.size == n, (rec["kind"], kind, v.size, n)
        return v

    def rand(self, n: int) -> np.ndarray:
        return self._next("rand", n)

    def randn(self, n: int) -> np.ndarray:
        return self._next("randn", n)


REPLAYED = [r for r in RUNS if load(r).get("raw")]


@pytest.mark.parametrize("rid", REPLAYED)
def test_choices_replayed(rid):
    """Mixed logit respondents: MATLAB's normal and uniform numbers give MATLAB's choices."""
    w = load(rid)
    s = _prepare(result_of(rid)[0], None, options_of(w))
    c = counts(w)
    for r, records in enumerate(w["raw"]):
        src = Replay(records)
        cnt, chosen = _simulate_choices(s.Mt, s.X, s.blocks, s.n_per, src, True)
        assert not src.records, "numbers left over"
        assert np.array_equal(cnt, c[r]), "%s, replication %d" % (rid, r + 1)
        if r == 0 and "chosen" in w:
            for b, y in enumerate(chosen):
                assert np.array_equal(y + 1, np.atleast_2d(ref.arr(w["chosen"][b])).reshape(y.shape[1], y.shape[0]).T)
            same_data(_long_data(s.C, s.result, chosen, s.n_per, s.blocks), w["out"]["data"])


WITH_CHOICES = [r for r in RUNS if "chosen" in load(r)]


@pytest.mark.parametrize("rid", WITH_CHOICES)
def test_data_layout(rid):
    """out.data for given choices: rows by block, respondent, task and alternative; block labels; attribute values."""
    w = load(rid)
    s = _prepare(result_of(rid)[0], None, options_of(w))
    chosen = []
    for b, n in enumerate(s.n_per):
        T = int(np.sum(s.blocks == b + 1))
        chosen.append(np.atleast_2d(ref.arr(w["chosen"][b])).reshape(T, int(n)).T.astype(int) - 1)
    same_data(_long_data(s.C, s.result, chosen, s.n_per, s.blocks), w["out"]["data"])


# ---------------------------------------------------------------------------- the whole output
@pytest.mark.parametrize("rid", RUNS)
def test_output_with_matlabs_uniform_numbers(rid, capsys):
    """With MATLAB's stream the output is dce_simulate's: every table, the notes, the data, the lines printed."""
    w = load(rid)
    if needs_normals(w):
        pytest.skip("normal draws: MATLAB's randn is not reproduced (see test_output_from_counts)")
    r, _ = result_of(rid)
    o = _simulate(r, None, options_of(w, Verbose=1), _MatlabStream(w["out"]["seed"]))
    same_output(o, w, rtol=TOL_OUT)
    if w["out"]["hasData"]:
        same_data(o["data"], w["out"]["data"])
    else:
        assert o["data"] is None
    # what is printed: the lines that are not MATLAB's display of a table
    keep = ("Simulation of design", "Willingness to pay", "Note: ")
    mine = [ln for ln in capsys.readouterr().out.splitlines() if ln.startswith(keep)]
    theirs = [ln for ln in w["printed"].splitlines() if ln.startswith(keep)]
    assert mine == theirs


@pytest.mark.parametrize("rid, sister", [("one_respondent_data", "water_tiny"), ("one_task_data", "one_task_blocks")])
def test_data_with_one_respondent_or_one_task(rid, sister):
    """Data with a block of one respondent, or of one task.

    dce_simulate 0.5.0 stopped there with MATLAB:table:UnequalVarLengths (longData: repelem of a scalar gives a
    row, so the columns of the table differ in length); since 0.6.0 it returns the table, and the run is compared
    like every other one (test_output_from_counts and the tests beside it). Here the choices are also checked
    against the first replication of the same run without Data (same design, respondents and seed).
    """
    assert rid in RUNS and not STOPPED          # dce_simulate stops in no run of the reference any more
    w = load(rid)
    r, _ = result_of(rid)
    s = _prepare(r, None, options_of(w))
    o = _simulate(r, None, options_of(w), _MatlabStream(w["options"]["Seed"]))
    d = o["data"]
    S, J = r["rows"], len(r["alternatives"])
    answered = sum(int(n) * int(np.sum(s.blocks == b + 1)) for b, n in enumerate(s.n_per))
    assert len(d["Chosen"]) == answered * J and d["Chosen"].sum() == answered
    assert np.array_equal(d["Block"], np.asarray(r["blocks"])[d["Task"] - 1])
    assert d["Respondent"].max() == s.N and np.all(np.diff(d["Respondent"]) >= 0)
    cnt = np.zeros((S, J))
    np.add.at(cnt, (d["Task"] - 1, [r["alternatives"].index(a) for a in d["Alternative"]]), d["Chosen"])
    assert np.array_equal(cnt, counts(load(sister))[0])
    assert np.array_equal(cnt.sum(axis=1), s.n_task)


def test_public_function_uses_its_own_stream():
    """simulate() does not use MATLAB's stream: the same call gives other choices than dce_simulate, and the same ones twice."""
    w = load("water_uneven")
    r, _ = result_of("water_uneven")
    a = simulate(r, **options_of(w))
    b = simulate(r, **options_of(w))
    assert np.array_equal(a["data"]["Chosen"], b["data"]["Chosen"]) and ref.close(a["parameters"]["MeanEstimate"], b["parameters"]["MeanEstimate"], rtol=0)
    m = _simulate(r, None, options_of(w), _MatlabStream(w["out"]["seed"]))
    assert not np.array_equal(a["data"]["Chosen"], m["data"]["Chosen"])
    c = simulate(r, **options_of(w, Seed=10))
    assert not np.array_equal(a["data"]["Chosen"], c["data"]["Chosen"])


# ---------------------------------------------------------------------------- errors
ERRORS = list(range(len(load("errors")))) if HAVE else []


@pytest.mark.parametrize("i", ERRORS, ids=[load("errors")[i]["id"] for i in ERRORS])
def test_errors(i):
    """Calls that must fail: identifier and message are MATLAB's."""
    e = load("errors")[i]
    assert "evaluateError" not in e and e["identifier"].startswith("dce:"), e["id"]
    r, _ = result_of("errors", i)
    with pytest.raises(DceError) as err:
        simulate(r, Verbose=0, **e["options"])
    assert err.value.identifier == e["identifier"]
    assert err.value.message == e["message"]


# ---------------------------------------------------------------------------- MATLAB's own behaviour
def test_number_formats():
    """sprintf('%.0f') and sprintf('%.1f') as MATLAB prints them (the percentages in the notes and in the summary)."""
    pr = load("INDEX")["probes"]
    v = ref.vec(pr["values"])
    assert [_fixed(x, 0) for x in v] == pr["sprintf0"]
    assert [_fixed(x, 1) for x in v] == pr["sprintf1"]
    assert [_fixed(float("nan"), 0), _fixed(float("nan"), 1), _fixed(float("inf"), 0)] == pr["sprintfNaN"][:3]


def test_option_names():
    """Names without regard to case and unique beginnings, as MATLAB's inputParser reads them; unknown names are errors."""
    pr = load("INDEX")["probes"]
    r, _ = result_of("water_uneven")
    o = simulate(r, resp=30, REPLICATIONS=2, verb=0)
    assert [o["respondents"], o["replications"]] == list(ref.vec(pr["partialNames"]))
    assert pr["unknownOption"]["identifier"] and pr["ambiguousOption"]["identifier"]     # errors in MATLAB too (its own identifiers)
    for bad in ("Nope", "Re", ""):
        with pytest.raises(DceError) as err:
            simulate(r, **{bad: 5, "Verbose": 0})
        assert err.value.identifier == "dce:options:unknown"
        assert err.value.message == ("Unknown option '%s'. Options: Respondents, Replications, Model, Truth, Cost, Seed, Data, Estimate, "
                                     "Draws, StartValues, Parallel, Verbose." % bad)
    # MATLAB 0.6.0 has four more options, so that the beginnings D (Data, Draws) and S (Seed, StartValues) are no longer unique
    for bad in ("D", "S"):
        with pytest.raises(DceError) as err:
            simulate(r, **{bad: 1, "Verbose": 0})
        assert err.value.identifier == "dce:options:unknown"
    # the options of the mixed logit on a model that is a multinomial logit (the mixed logit itself: test_m7c_simulate.py)
    for more in ({"Estimate": "mnl", "Parallel": False}, {"Estimate": "auto", "Draws": 500}):
        o = simulate(r, resp=30, REPLICATIONS=2, verb=0, **more)
        assert o["replications"] == 2 and o["estimated"] == "mnl" and "estimation" not in o
    assert pr["secondPositional"]["identifier"]
    with pytest.raises(DceError) as err:
        simulate(r, ref.arr(load("water_uneven")["values"]), Verbose=0)
    assert err.value.identifier == "dce:options:type"
    # MATLAB's RandStream refuses a negative seed with its own error and takes 1.5; Python asks for a whole number
    assert pr["negativeSeed"]["identifier"] == "MATLAB:RandStream:BadSeed" and pr["fractionalSeed"]["identifier"] == ""
    for bad in (-1, 1.5, "x"):
        with pytest.raises(DceError) as err:
            simulate(r, Seed=bad, Replications=2, Verbose=0)
        assert err.value.identifier == "dce:options:value" and err.value.message == "Option Seed must be a non-negative integer."
