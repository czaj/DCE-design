"""dcedesign.simulate with the mixed logit estimated, against dce_simulate (work package M7-C).

Reference: tests/reference/m7c/simulate.json, written by ``dce_dev_reference('Only', 'm7c:simulate')``.

* ``runs``: with Halton draws the draws of the likelihood and the predicted standard errors are MATLAB's, and with
  MATLAB's random numbers so are the choices: uniform and triangular coefficients take them from MATLAB's stream
  (``_MatlabStream``), runs with normal coefficients from the file. What is left are two optimisers on the same
  problem: the tables agree to 1e-7.
* ``long``: runs with the defaults (Sobol draws, importance sampling) for a statistical comparison with the package's
  own random numbers.
* ``errors``: calls that must fail.
"""
import copy
import math

import numpy as np
import pytest

import m7c_helpers as m7c
import reference as ref
from dcedesign import DceError
from dcedesign.evaluate import evaluate
from dcedesign.simulate import _MatlabStream, _prepare, _simulate, simulate
from test_sim import Replay, same_data, same_output, table
from test_sim_statistics import binomial_gap

pytestmark = pytest.mark.skipif(not m7c.have("simulate"), reason="tests/reference/m7c is missing: run dce_dev_reference('Only', '^m7c') in MATLAB")

SIM = m7c.load("simulate") if m7c.have("simulate") else {"runs": [], "long": [], "errors": []}
RUNS = SIM["runs"]
# The estimates agree to 1e-10 standard errors and the standard errors to 1e-9 (test_m7c_mxl.py); a bias in percent
# and the relative range of a willingness to pay are differences of such numbers.
TOL = 1e-7


def options_of(w: dict, **more) -> dict:
    return {**copy.deepcopy(w["options"]), "Verbose": 0, **more}


def result_of(w: dict, **more) -> dict:
    opts = {**(w.get("evaluate") or {}), "EvalNoiseReps": 0, "Verbose": 0, **more}
    return evaluate(copy.deepcopy(w["spec"]), ref.arr(w["values"]), Blocks=ref.vec(w["blocks"]), **opts)


class _Recorded:
    """The random numbers that MATLAB drew, replication by replication."""

    def __init__(self, raw: list) -> None:
        self.raw = raw

    def replication(self, r: int) -> None:
        self.now = Replay(self.raw[r])

    def rand(self, n: int) -> np.ndarray:
        return self.now.rand(n)

    def randn(self, n: int) -> np.ndarray:
        return self.now.randn(n)


def stream_of(w: dict):
    return _Recorded(w["raw"]) if w.get("raw") else _MatlabStream(w["out"]["seed"])


@pytest.mark.parametrize("w", RUNS, ids=[w["id"] for w in RUNS])
def test_run(w, capsys):
    """Every table, note, count and printed line of a run, with MATLAB's choices."""
    r = result_of(w)
    if w["options"].get("Respondents") is None:
        assert [q["respondents"] for q in r["sampleSize"]] == [q["respondents"] for q in w["result"]["sampleSize"]]
    o = _simulate(r, None, options_of(w, Verbose=1), stream_of(w))
    same_output(o, w, rtol=TOL)
    if w["out"]["hasData"]:
        same_data(o["data"], w["out"]["data"])
    if w["out"]["estimated"] == "mxl":
        e, m = o["estimation"], w["out"]["estimation"]
        assert list(e) == w["estimationFields"]
        for k in ("method", "draws", "drawSets", "drawType", "startValues", "parallelWorkers", "predictedFrom", "failures"):
            assert e[k] == m[k], k
        if sum(m["failures"].values()) == 0:            # a search that runs away takes another number of steps on another machine
            assert ref.close(e["evaluations"], m["evaluations"], rtol=1e-14)
        assert ref.close(e["effectiveDraws"], math.nan if m["effectiveDraws"] is None else m["effectiveDraws"], rtol=TOL)
        spread = table(m["spreadAtZero"])
        assert e["spreadAtZero"]["Parameter"] == spread["Parameter"]
        assert ref.close(e["spreadAtZero"]["Share"], spread["Share"], rtol=1e-14)
        est, se = ref.arr(m["estimates"]).T, ref.arr(m["standardErrors"]).T         # MATLAB: one column per replication
        assert e["estimates"].shape == est.shape and np.array_equal(np.isnan(e["estimates"]), np.isnan(est))
        ok = ~np.isnan(est[:, 0])
        assert np.max(np.abs(e["estimates"][ok] - est[ok]) / se[ok]) < TOL
        assert np.max(np.abs(e["standardErrors"][ok] / se[ok] - 1)) < 10 * TOL
    else:
        assert "estimation" not in o
    keep = ("Simulation of design", "Willingness to pay", "Note: ")
    mine = [ln for ln in capsys.readouterr().out.splitlines() if ln.startswith(keep)]
    assert mine == [ln for ln in w["printed"].splitlines() if ln.startswith(keep)]


@pytest.mark.parametrize("e", SIM["errors"], ids=[e["id"] for e in SIM["errors"]])
def test_errors(e):
    r = result_of(dict(e, evaluate={"DrawType": "halton", "PanelIntegration": "prior", "EvalRandomDraws": 16, "EvalPanelRespondents": 20}))
    with pytest.raises(DceError) as err:
        simulate(r, Verbose=0, **copy.deepcopy(e["options"]))
    assert (err.value.identifier, err.value.message) == (e["identifier"], e["message"])


def test_reference_covers_the_notes():
    """Every note of the estimation, both starts, both models, all reasons of a failure that a survey can give."""
    notes = "\n".join(n for w in RUNS + SIM["long"] for n in w["out"]["notes"])
    for text in ("could not be estimated: no maximum of the simulated likelihood was found", "Spreads estimated at zero", "draws carry weight",
                 "the power is below 80%", "in 2 sets that the respondents", "cross-sectional mixed logit", "the mean and the spread of the underlying normal",
                 "simulated respondents", "all choice sequences of a block", "draws per choice", "the median willingness to pay in the population",
                 "the multinomial logit of the same choices", "the true values"):
        assert text in notes, text
    fails = {k: sum(w["out"]["estimation"]["failures"][k] for w in RUNS if "estimation" in w["out"]) for k in ("iterations", "hessian")}
    assert min(fails.values()) > 0, fails


# ---------------------------------------------------------------------------- the package's own random numbers
def own_run(w: dict, replications: int) -> tuple:
    """The run with the package's own draws and choices, and the standard errors of every replication."""
    o = simulate(result_of(w), **options_of(w, Replications=replications, Seed=2027))
    return o, o["estimation"]["standardErrors"]


def gaps(w: dict, replications: int) -> list:
    """Statistical comparisons of a long run with MATLAB's: (quantity, parameter, difference in standard errors)."""
    o, se = own_run(w, replications)
    m = w["out"]
    a, b = o["parameters"], table(m["parameters"])
    n, k = o["successfulFits"], m["successfulFits"]
    assert o["notes"][0] == m["notes"][0]               # the model, the draws and their sets, the integration behind PredictedSE
    assert a["Parameter"] == b["Parameter"] and ref.close(a["Truth"], b["Truth"], rtol=1e-14)
    # The predicted standard errors come from importance sampling with other random numbers. In stat_four they are noisy
    # in both languages: over seeds the one of sd(b_c) has a relative standard deviation of 2.9% (48 seeds each).
    limit = 0.15 if w["id"] == "stat_four" else 0.02
    assert np.max(np.abs(a["PredictedSE"] / b["PredictedSE"] - 1)) < limit, a["PredictedSE"] / b["PredictedSE"]
    out = [("converged", "", binomial_gap(o["converged"], replications, m["converged"], m["replications"]))]
    zero = table(m["estimation"]["spreadAtZero"])
    for i, name in enumerate(zero["Parameter"]):
        out.append(("spreadAtZero", name, binomial_gap(o["estimation"]["spreadAtZero"]["Share"][i], n, zero["Share"][i], k)))
    for i, name in enumerate(a["Parameter"]):
        sa, sb = a["EmpiricalSD"][i], b["EmpiricalSD"][i]
        out.append(("MeanEstimate", name, abs(a["MeanEstimate"][i] - b["MeanEstimate"][i]) / math.sqrt(sa ** 2 / n + sb ** 2 / k)))
        out.append(("EmpiricalSD", name, abs(math.log(sa / sb)) / (1.25 * math.sqrt(1 / (2 * (n - 1)) + 1 / (2 * (k - 1))))))
        if not (name.startswith("sd(") and max(zero["Share"]) > 0):        # a standard error at a spread of zero has no useful mean
            out.append(("MeanSE", name, abs(a["MeanSE"][i] - b["MeanSE"][i])
                        / (1.25 * np.nanstd(se[:, i], ddof=1) * math.sqrt(1 / n + 1 / k) + 1e-3 * b["MeanSE"][i])))
        for c in ("Power", "Coverage"):
            out.append((c, name, binomial_gap(a[c][i], n, b[c][i], k)))
    return out


LONG = {w["id"]: w for w in SIM["long"]}


@pytest.mark.parametrize("rid, replications", [("stat_weak", 24), ("stat_rp", 40)])
def test_long_run_quick(rid, replications):
    """A few replications against MATLAB's 200: shares, means, spreads and standard errors within 5 standard errors."""
    worst = max(gaps(LONG[rid], replications), key=lambda g: g[2])
    assert worst[2] < 5, worst


@pytest.mark.slow
@pytest.mark.parametrize("rid", list(LONG))
def test_long_run(rid, request):
    """As many replications as MATLAB's; and the run on its own: estimates centred, spread and coverage as predicted."""
    if not m7c.slow_on(request):
        pytest.skip("slow: run with -m slow or DCE_SLOW=1")
    w = LONG[rid]
    R = w["out"]["replications"]
    worst = max(gaps(w, R), key=lambda g: g[2])
    assert worst[2] < 5, worst
    if rid in ("stat_weak", "stat_four"):   # spreads at zero: the estimates are not normal
        return
    p = own_run(w, R)[0]["parameters"]
    z = np.abs(p["MeanEstimate"] - p["Truth"]) / (p["EmpiricalSD"] / math.sqrt(R))
    ratio = p["EmpiricalSD"] / p["PredictedSE"]
    assert np.all(z < 4.5) and np.all(np.abs(np.log(ratio)) < 5 / math.sqrt(2 * (R - 1)) + 0.05), (z, ratio)
    assert np.all(np.abs(p["Coverage"] - 0.95) < 5 * math.sqrt(0.05 * 0.95 / R))


# ---------------------------------------------------------------------------- the checks of dce_selftest.m
QUICK = {"PanelIntegration": "prior", "EvalRandomDraws": 2000}         # importance sampling takes seconds in every evaluation


def survey(**more) -> dict:
    return dict(LONG["stat_panel"], evaluate=more)


def test_large_sample_and_both_starts():
    """dce_selftest, section 10: a sample of 3000 respondents is near the truth, and both starts find the same maximum."""
    r = result_of(survey(**QUICK))
    ml = simulate(r, Respondents=3000, Replications=2, Estimate="mxl", Draws=150, Seed=2, Verbose=0)
    ms = simulate(r, Respondents=3000, Replications=2, Estimate="mxl", Draws=150, Seed=2, StartValues="mnl", Verbose=0)
    e, truth = ml["estimation"], ml["parameters"]["Truth"]
    assert ml["converged"] == 1 and e["drawSets"] == 8 and ml["parameters"]["Parameter"] == r["models"][0]["parameters"]
    assert np.max(np.abs(e["estimates"] - truth) / e["standardErrors"]) < 4
    assert np.max(np.abs(ms["estimation"]["estimates"] - e["estimates"]) / e["standardErrors"]) < 1e-3
    assert np.max(np.abs(ms["estimation"]["standardErrors"] / e["standardErrors"] - 1)) < 1e-3
    # the predicted standard errors are those of evaluate for the respondents of a block
    assert ref.close(ml["parameters"]["PredictedSE"], r["models"][0]["se"] / math.sqrt(1000), rtol=1e-9)
    assert np.all(np.abs(ml["parameters"]["MeanSE"] / ml["parameters"]["PredictedSE"] - 1) < 0.1)


def test_settings_of_the_result():
    """dce_selftest, U11: the predicted standard errors use the integration settings and the seed of the result."""
    w = survey(DrawType="halton", PanelIntegration="prior", EvalRandomDraws=512, Seed=5)
    r = result_of(w)
    assert r["evaluationOptions"] == {"DrawType": "halton", "EvalRandomDraws": 512, "EvalPanelDraws": 128, "EvalPanelRespondents": 8000,
                                      "PanelIntegration": "prior", "PanelExactMax": 5000}
    o = simulate(r, Estimate="mxl", Respondents=150, Replications=2, Draws=100, Verbose=0)
    assert o["estimation"]["drawType"] == "halton"
    assert ref.close(o["parameters"]["PredictedSE"], r["models"][0]["se"] / math.sqrt(50), rtol=1e-9)
    # a result of an earlier version has the settings only after a search, in search.options
    old = {k: v for k, v in r.items() if k != "evaluationOptions"}
    searched = dict(old, search={"options": dict(r["evaluationOptions"])})
    again = simulate(searched, Estimate="mxl", Respondents=150, Replications=2, Draws=100, Verbose=0)
    assert np.array_equal(again["parameters"]["PredictedSE"], o["parameters"]["PredictedSE"])


def test_reproducible_and_auto(tmp_path):
    """The same call gives the same result, 'auto' takes the type of the model, Truth can be a file."""
    import json

    w = survey(**QUICK)
    r = result_of(w)
    q = {"Respondents": 60, "Replications": 2, "Draws": 50, "Verbose": 0}
    a = simulate(r, Estimate="auto", **q)
    b = simulate(r, estimate="MXL", Parallel=True, **q)
    assert np.array_equal(a["estimation"]["estimates"], b["estimation"]["estimates"]) and a["estimated"] == b["estimated"] == "mxl"
    c = simulate(dict(r["spec"], search=QUICK), r, Estimate="mxl", **q)     # a specification and a design
    assert np.array_equal(a["estimation"]["estimates"], c["estimation"]["estimates"])
    spec = copy.deepcopy(w["spec"])
    spec["model"]["priors"]["b_q"] = 0.9
    with open(tmp_path / "truth.json", "w") as f:
        json.dump(spec, f)
    d = simulate(r, Estimate="mxl", Truth=str(tmp_path / "truth.json"), **q)
    assert d["parameters"]["Truth"][0] == 0.9 and _prepare(r, None, {"Truth": str(tmp_path / "truth.json")}).Mt.b0[0] == 0.9
