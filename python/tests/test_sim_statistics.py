"""dcedesign.simulate with its own random numbers: statistical agreement with dce_simulate, and the checks of dce_selftest.

The choices are not MATLAB's (the random streams differ), so these tests compare distributions. The seeds are
fixed: a test gives the same answer every time. The bounds are Z = 5 standard errors of a difference wide (each
comparison says of what), so a correct port fails one comparison in more than a million. What is compared with
MATLAB's output of the same case: the share of successful fits, the mean estimates, the empirical standard
deviations, the mean standard errors, power, coverage and the quantiles of the willingness to pay.
"""
import math

import numpy as np
import pytest

import reference as ref
from dcedesign.simulate import _mnl_fit, _prepare, _simulate, _simulate_choices, _Stream, simulate
from test_sim import HAVE, RUNS, load, options_of, result_of, table

pytestmark = pytest.mark.skipif(not HAVE, reason="tests/reference/sim is missing: run dce_dev_reference('Only', '^sim$') in MATLAB")

Z = 5.0
TAILS = 1.25            # allowance for estimates that are not exactly normal, where a formula assumes that they are
SEED = 2027


def binomial_gap(p1: float, n1: int, p2: float, n2: int) -> float:
    """Difference of two shares in standard errors (pooled)."""
    p = (p1 * n1 + p2 * n2) / (n1 + n2)
    se = math.sqrt(max(p * (1 - p), 0.0) * (1 / n1 + 1 / n2))
    return 0.0 if abs(p1 - p2) < 1e-12 else (math.inf if se == 0 else abs(p1 - p2) / se)


def run_with_fits(rid: str, replications: int):
    """A run of the case with the package's own stream; also every fit."""
    w = load(rid)
    r, _ = result_of(rid)
    kept = []

    def spy(X, cnt, n_task, start):
        f = _mnl_fit(X, cnt, n_task, start)
        kept.append(f)
        return f

    o = _simulate(r, None, options_of(w, Replications=replications, Seed=SEED, Data=False), None, spy)
    return w, o, kept


# runs with a number of respondents that a test can afford; the capped ones have 100000
STAT = [r for r in RUNS if load(r)["out"]["respondents"] <= 5000 and load(r)["out"]["replications"] >= 6]


def gaps(rid: str, replications: int = 0) -> list:
    """Every statistical comparison of a run with MATLAB's output: (quantity, coefficient, difference in standard errors).

    The run is repeated with the package's own stream. The replications follow MATLAB's: the standard error of a
    difference is that of the smaller sample, so more than about three times MATLAB's number adds little (and time).
    """
    m = load(rid)["out"]
    w, o, kept = run_with_fits(rid, replications or (600 if m["replications"] >= 200 else (250 if m["respondents"] <= 700 else 150)))
    par = table(m["parameters"])
    Rp, Rm = o["replications"], m["replications"]
    np_, nm = o["successfulFits"], m["successfulFits"]
    # what does not depend on the choices
    assert ref.close(o["parameters"]["Truth"], par["Truth"], rtol=1e-14)
    assert ref.close(o["parameters"]["PredictedSE"], par["PredictedSE"], rtol=1e-10)
    assert np.array_equal(o["respondentsPerBlock"], ref.vec(m["respondentsPerBlock"]))
    # share of successful fits: binomial
    out = [("converged", "", binomial_gap(o["converged"], Rp, m["converged"], Rm))]
    if nm < 2 or np_ < 2:
        return out
    mixed = w["setup"]["mixed"]
    names = par["Parameter"]
    mine = o["parameters"]
    for i, name in enumerate(names):
        # power and coverage: shares of the successful fits
        out.append(("Power", name, binomial_gap(mine["Power"][i], np_, par["Power"][i], nm)))
        if not mixed:
            out.append(("Coverage", name, binomial_gap(mine["Coverage"][i], np_, par["Coverage"][i], nm)))
    if m["hasCostNotNegative"]:
        out.append(("costNotNegative", "", binomial_gap(o["costNotNegative"], np_, m["costNotNegative"], nm)))
    if min(o["converged"], m["converged"]) < 1 or m["respondents"] < 100:
        return out              # with fits near separation the estimates have no useful mean and variance
    ses = np.array([np.sqrt(np.diag(f.V)) for f in kept if f.ok])
    for i, name in enumerate(names):
        sp, sm = mine["EmpiricalSD"][i], par["EmpiricalSD"][i]
        # mean estimate: standard error of the difference of two means
        out.append(("MeanEstimate", name, abs(mine["MeanEstimate"][i] - par["MeanEstimate"][i]) / math.sqrt(sp ** 2 / np_ + sm ** 2 / nm)))
        # empirical standard deviation: the logarithm of a sample s.d. of n normal values has the s.e. 1 / sqrt(2 (n - 1))
        out.append(("EmpiricalSD", name, abs(math.log(sp / sm)) / (TAILS * math.sqrt(1 / (2 * (np_ - 1)) + 1 / (2 * (nm - 1))))))
        # mean standard error: the spread of the standard errors over the replications, taken from this run
        out.append(("MeanSE", name, abs(mine["MeanSE"][i] - par["MeanSE"][i])
                    / (TAILS * np.std(ses[:, i], ddof=1) * math.sqrt(1 / np_ + 1 / nm))))
        if not mixed:
            # this run alone: no bias (beyond a tenth of a standard deviation, which a maximum likelihood estimate may have in a
            # small sample), and a spread as the information matrix predicts (within 5 %)
            out.append(("bias", name, max(0.0, abs(mine["MeanEstimate"][i] - mine["Truth"][i]) - 0.1 * sp) / (sp / math.sqrt(np_))))
            out.append(("SD against predicted SE", name, max(0.0, abs(math.log(sp / mine["PredictedSE"][i])) - 0.05)
                        / (TAILS / math.sqrt(2 * (np_ - 1)))))
    if m["wtp"]["names"] and o["costNotNegative"] == 0 and m["costNotNegative"] == 0:
        wt = table(m["wtp"])
        root = math.sqrt(1 / np_ + 1 / nm)
        for i, name in enumerate(wt["Parameter"]):
            sigma = (o["wtp"]["Q95"][i] - o["wtp"]["Q05"][i]) / 3.29        # of the ratios, if they were normal
            # a sample median has the s.e. 1.2533 sigma / sqrt(n); a 5 % or 95 % quantile 2.11 sigma / sqrt(n)
            out.append(("WTP median", name, abs(o["wtp"]["Median"][i] - wt["Median"][i]) / (TAILS * 1.2533 * sigma * root)))
            for k in ("Q05", "Q95"):
                out.append(("WTP " + k, name, abs(o["wtp"][k][i] - wt[k][i]) / (TAILS * 2.11 * sigma * root)))
            assert ref.close(o["wtp"]["Truth"][i], wt["Truth"][i], rtol=1e-13)
    return out


@pytest.mark.parametrize("rid", STAT)
def test_against_matlab_statistically(rid):
    """Successful fits, mean estimates, empirical s.d., mean s.e., power, coverage and WTP quantiles against MATLAB's run."""
    worst = max(gaps(rid), key=lambda g: g[2])
    assert worst[2] < Z, worst


# ---------------------------------------------------------------------------- the checks of dce_selftest.m
def test_selftest_estimates_centre_and_spread_as_predicted():
    """dce_selftest, section 7: 'the estimates centre on the priors and spread as the design predicts' and the WTP check."""
    w = load("selftest_g")
    r, made = result_of("selftest_g")
    assert made
    sm1 = simulate(r, Respondents=600, Replications=200, Cost="b_cost", Verbose=0)
    p = sm1["parameters"]
    ratio = p["EmpiricalSD"] / p["PredictedSE"]
    zb = np.abs(p["MeanEstimate"] - p["Truth"]) / (p["EmpiricalSD"] / math.sqrt(200))
    assert sm1["converged"] == 1 and np.all((ratio > 0.8) & (ratio < 1.25)) and np.all(zb < 4)
    assert np.all(np.abs(p["Coverage"] - 0.95) < 0.06)
    ic = p["Parameter"].index("b_cost")
    assert p["Power"][ic] > 0.99 and np.all(np.abs(sm1["wtp"]["Median"] / sm1["wtp"]["Truth"] - 1) < 0.1)
    assert sm1["costNotNegative"] == 0 and len(sm1["wtp"]["Parameter"]) == 3
    # MATLAB's own run of the same check, for the record of the test: the same verdict
    q = table(w["out"]["parameters"])
    assert w["out"]["converged"] == 1 and np.all(np.abs(q["EmpiricalSD"] / q["PredictedSE"] - 1) < 0.25)


def test_selftest_truth_and_data():
    """dce_selftest, section 7: 'with Truth: the choices follow the other values; Data holds one choice per respondent and task'."""
    w = load("selftest_g_truth")
    r, _ = result_of("selftest_g_truth")
    sm2 = simulate(r, Respondents=600, Replications=60, Truth=w["options"]["Truth"], Data=True, Verbose=0)
    p = sm2["parameters"]
    i = p["Parameter"].index("b_acc")
    assert i == 2 and abs(p["Truth"][i] - 0.6) < 1e-12 and abs(p["MeanEstimate"][i] - 0.6) < 0.05
    ch = sm2["data"]
    assert len(ch["Chosen"]) == 600 * 8 * 3 and ch["Chosen"].sum() == 600 * 8
    one = np.zeros((600, 24))
    np.add.at(one, (ch["Respondent"] - 1, ch["Task"] - 1), ch["Chosen"])
    answered = np.zeros((600, 24), dtype=bool)
    answered[ch["Respondent"] - 1, ch["Task"] - 1] = True
    assert np.all(one[answered] == 1) and answered.sum() == 600 * 8


def test_selftest_separated_samples():
    """dce_selftest, section 7: 'separated samples have no finite MLE' (one respondent, a coefficient of 20)."""
    sep = {"alternatives": ["a", "b"], "rows": 2, "dominance": False, "balance": "none", "attributes": {"x": [0, 1, 2]},
           "model": {"utility": {"a": "bx*x", "b": "bx*x"}, "priors": {"bx": 20}}}
    s = simulate(sep, [[1, 0], [2, 1]], Replications=2, Respondents=1, Seed=1, Verbose=0)
    assert s["converged"] == 0 and s["successfulFits"] == 0 and np.all(np.isnan(s["parameters"]["Power"]))
    assert np.all(np.isnan(s["parameters"]["MeanEstimate"])) and np.all(np.isnan(s["parameters"]["EmpiricalSD"]))
    assert s["notes"][-1].startswith("In 100% of the replications the multinomial logit could not be estimated")


def test_selftest_whole_panel_respondent():
    """dce_selftest, section 7: 'whole-panel respondent answers all tasks and original block labels remain'."""
    w = load("panel_design_unit")
    r, _ = result_of("panel_design_unit")           # the result is MATLAB's: Python cannot evaluate a panel model before M3-P1
    s = simulate(r, Respondents=20, Replications=3, Data=True, Verbose=0)
    d = s["data"]
    S, J = r["rows"], len(r["alternatives"])
    assert len(d["Chosen"]) == 20 * S * J and np.unique(d["Block"]).size == np.unique(r["blocks"]).size > 1
    assert np.all(np.bincount(d["Respondent"], weights=d["Chosen"])[1:] == S)
    assert np.all(np.isnan(s["parameters"]["Coverage"])) and np.all(np.isnan(s["parameters"]["BiasPct"]))
    assert np.all(np.isnan(s["parameters"]["PredictedSE"])) and np.array_equal(s["respondentsPerBlock"], [20])
    assert s["notes"] == w["out"]["notes"][:1] + s["notes"][1:] and "once per respondent" in s["notes"][0]


def test_selftest_monte_carlo():
    """dce_selftest, section 3: s.d. of 300 re-estimations against the predicted s.e., N = 300, the interaction at 0.004."""
    w = load("hotel_mc")
    r, made = result_of("hotel_mc")
    assert made
    o = simulate(r, Respondents=300, Replications=300, Truth=w["options"]["Truth"], Verbose=0)
    p = o["parameters"]
    assert p["Truth"][6] == 0.004 and o["converged"] == 1
    ratio = p["EmpiricalSD"] / p["PredictedSE"]
    assert np.all((ratio > 0.85) & (ratio < 1.18)), ratio
    assert np.all(np.abs(p["MeanEstimate"] - p["Truth"]) < 4 * p["PredictedSE"] / math.sqrt(300) + 0.03 * np.abs(p["Truth"]) + 1e-4)
    # MATLAB's run of dce_simulate on the same case passes the same check
    q = table(w["out"]["parameters"])
    rm = q["EmpiricalSD"] / q["PredictedSE"]
    assert np.all((rm > 0.85) & (rm < 1.18)), rm


# ---------------------------------------------------------------------------- mixed logit respondents, own streams
def integrated(Mt, X: np.ndarray, n: int, seed: int) -> np.ndarray:
    """Probabilities [n, S, J] of every alternative for n respondents drawn from the model (written again for the test)."""
    g = np.random.default_rng(seed)
    B = np.tile(np.asarray(Mt.b0, dtype=float), (n, 1))
    for i, p in enumerate(Mt.ridx):
        s = Mt.s0[p]
        d = int(Mt.rdist[p])
        if d == 1:
            B[:, p] = Mt.b0[p] + s * g.standard_normal(n)
        elif d == 2:
            B[:, p] = Mt.rsign[p] * np.exp(Mt.b0[p] + s * g.standard_normal(n))
        elif d == 3:
            B[:, p] = Mt.b0[p] + s * g.uniform(-1, 1, n)
        else:
            B[:, p] = Mt.b0[p] + s * (g.random(n) - g.random(n))
    V = np.einsum("sjp,np->nsj", X, B)
    V = V - V.max(axis=2, keepdims=True)
    e = np.exp(V)
    return e / e.sum(axis=2, keepdims=True)


@pytest.mark.parametrize("rid", ["rp_four", "panel_block", "panel_lognormal_cost", "panel_truth_uniform"])
def test_mixed_choices_follow_the_model(rid):
    """Shares of the alternatives in every task against the integrated probabilities; a panel respondent keeps his coefficients."""
    w = load(rid)
    s = _prepare(result_of(rid)[0], None, options_of(w))
    n = 60000
    nd = 200000
    n_per = np.full(s.n_per.size, n)
    src = _Stream(SEED)
    src.replication(0)
    cnt, chosen = _simulate_choices(s.Mt, s.X, s.blocks, n_per, src, True)
    pr = integrated(s.Mt, s.X, nd, 99)
    p1 = pr.mean(axis=0)
    # one share: binomial with n respondents; the integral itself has a simulation error (nd draws)
    se = np.sqrt(p1 * (1 - p1) / n + pr.var(axis=0) / nd)
    assert np.all(np.abs(cnt / n - p1) < Z * se), np.max(np.abs(cnt / n - p1) / se)
    # the first two tasks of block 1 together: with coefficients drawn once per respondent the choices are dependent
    r0, r1 = np.flatnonzero(s.blocks == 1)[:2]
    y = chosen[0][:, :2]
    J = s.X.shape[1]
    joint = np.array([[np.mean((y[:, 0] == a) & (y[:, 1] == b)) for b in range(J)] for a in range(J)])
    both = pr[:, r0, :, None] * pr[:, r1, None, :]
    dep, dep_var = both.mean(axis=0), both.var(axis=0) / nd
    ind = np.outer(p1[r0], p1[r1])
    ind_var = (np.outer(pr[:, r0].var(axis=0), p1[r1] ** 2) + np.outer(p1[r0] ** 2, pr[:, r1].var(axis=0))) / nd
    want, var = (dep, dep_var) if s.Mt.type == "rppanel" else (ind, ind_var)
    se = np.sqrt(want * (1 - want) / n + var)
    assert np.all(np.abs(joint - want) < Z * se), np.max(np.abs(joint - want) / se)
    if rid == "panel_lognormal_cost":
        # the test can tell the two models apart: coefficients drawn for every choice would miss these shares by 2 Z
        assert np.max(np.abs(dep - ind) / np.sqrt(ind * (1 - ind) / n + ind_var)) > 2 * Z


def test_replications_have_their_own_streams():
    """The choices of a replication do not depend on how many replications are run, nor on the others."""
    r, _ = result_of("water_uneven")
    seen = {}
    for R in (3, 7):
        got = []

        def spy(X, cnt, n_task, start, got=got):
            got.append(cnt.copy())
            return _mnl_fit(X, cnt, n_task, start)

        _simulate(r, None, {"Respondents": 60, "Replications": R, "Seed": 4, "Verbose": 0}, None, spy)
        seen[R] = got
    assert all(np.array_equal(a, b) for a, b in zip(seen[3], seen[7])) and not np.array_equal(seen[7][0], seen[7][1])


def test_another_estimator_plugs_in():
    """The estimator is one function: counts, respondents per task and start in, a Fit out."""
    r, _ = result_of("water_uneven")
    s = _prepare(r, None, {"Respondents": 60, "Replications": 4, "Verbose": 0})
    calls = []

    def half(X, cnt, n_task, start):
        calls.append((X.shape, cnt.shape, n_task.shape, start.copy()))
        f = _mnl_fit(X, cnt, n_task, start)
        return f._replace(b=f.b / 2)

    o = _simulate(r, None, {"Respondents": 60, "Replications": 4, "Verbose": 0}, None, half)
    p = _simulate(r, None, {"Respondents": 60, "Replications": 4, "Verbose": 0})
    assert len(calls) == 4 and calls[0][0] == s.X.shape and calls[0][1] == s.X.shape[:2] and calls[0][2] == (s.X.shape[0],)
    assert np.array_equal(calls[0][3], s.truth)
    assert ref.close(o["parameters"]["MeanEstimate"], p["parameters"]["MeanEstimate"] / 2, rtol=1e-14)


def test_spec_and_design_form():
    """simulate(spec, design) evaluates the design first, as dce_simulate(spec, design) does."""
    w = load("water_uneven")
    r, _ = result_of("water_uneven")
    V = ref.arr(w["values"])
    t = {"Block": ref.vec(w["blocks"])}
    t.update({n: V[:, k] for k, n in enumerate(list(r["design"])[2:])})
    a = simulate(w["spec"], t, Respondents=90, Replications=5, Cost="b_cost", Verbose=0)
    b = simulate(r, Respondents=90, Replications=5, Cost="b_cost", Verbose=0)
    for k in ("MeanEstimate", "EmpiricalSD", "MeanSE", "Power"):
        assert np.array_equal(a["parameters"][k], b["parameters"][k])
    assert a["wtp"]["Parameter"] == b["wtp"]["Parameter"] and np.array_equal(a["wtp"]["Median"], b["wtp"]["Median"])


def test_option_values():
    """Empty values are "not given", a list with one number is that number (the JSON conventions), a dict is a specification."""
    from dcedesign import DceError

    r, _ = result_of("water_uneven")
    a = simulate(r, Respondents=[], Cost=None, Truth=None, Replications=3, Verbose=0)
    assert a["respondents"] == r["sampleSize"][0]["respondents"] and a["wtp"] == {} and "costNotNegative" not in a
    b = simulate(r, Respondents=[90], Replications=np.float64(3.0), Model=[1], Seed=np.int64(1), Verbose=False)
    assert b["respondents"] == 90 and b["replications"] == 3 and isinstance(b["respondents"], int)
    with pytest.raises(DceError) as err:
        simulate(r, Truth={}, Verbose=0)
    assert err.value.identifier == "dce:spec:alternatives"


def test_summary_without_fits():
    """One successful fit gives no standard deviation; none gives NaN everywhere (MATLAB's mean of nothing)."""
    r, _ = result_of("water_uneven")
    s = _prepare(r, None, {"Respondents": 60, "Replications": 3, "Cost": "b_cost", "Verbose": 0})
    from dcedesign.simulate import _summarise

    P = s.Mm.P
    est = np.full((3, P), np.nan)
    se = np.full((3, P), np.nan)
    o = _summarise(s, est, se, np.zeros(3, dtype=bool))
    assert o["converged"] == 0 and np.all(np.isnan(o["parameters"]["MeanEstimate"])) and np.all(np.isnan(o["parameters"]["Power"]))
    assert np.all(np.isnan(o["wtp"]["Median"])) and math.isnan(o["costNotNegative"])
    assert np.all(np.isfinite(o["parameters"]["PredictedSE"]))
    est[1] = s.truth
    se[1] = 0.1 * np.abs(s.truth)
    o = _summarise(s, est, se, np.array([False, True, False]))
    assert o["successfulFits"] == 1 and np.all(np.isnan(o["parameters"]["EmpiricalSD"])) and np.all(o["parameters"]["Power"] == 1)
    assert ref.close(o["wtp"]["Median"], o["wtp"]["Truth"], rtol=1e-14) and o["notes"][-1].startswith("In 67% of the replications")
