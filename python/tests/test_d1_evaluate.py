"""evaluate with Python's own draws against dce_evaluate (tests/reference/d1/evaluate.json).

``bayes``: MATLAB evaluated every design of the cases with Bayesian priors
with the default numbers of draws (2048 prior draws for a multinomial logit;
64 prior and 1000 coefficient draws for a mixed logit), for the seeds 1 to 6
with Sobol draws and for the seed 1 with Halton draws. ``halton``: the mixed
logit cases evaluated with the few draws of their case file and Halton draws.

* 'halton': Python's draws are MATLAB's, so the values are equal (1e-10).
* 'sobol': other points of the same kind; the values agree statistically.
  The tolerances are stated in the tests. The yardstick for a multinomial
  logit is the standard error of a plain random sample of the same size,
  ``bayes.sd / sqrt(draws)``: Sobol points are far more accurate than that
  for a mean, and somewhat more accurate for a median.

The information of mixed logit models belongs to other work packages. For a
cross-sectional mixed logit a stand-in below (the 12 lines of dd_rowinfo) is
used until M3-R1 is merged; panel models are skipped until M3-P1.
"""
import importlib

import numpy as np
import pytest

import d1_helpers as h
import m7b_common
import m7c_helpers as m7c
import reference as ref
import dcedesign
from dcedesign.compile import compile_spec
from dcedesign.draws import draws_from_matlab
from dcedesign.evaluate import _evaluate

pytestmark = pytest.mark.skipif(not h.have_d1(), reason="tests/reference/d1 is missing: run dce_dev_reference('Only', '^d1_draws$') in MATLAB")

DESIGNS = h.d1("evaluate")["bayes"] if h.have_d1() else []
HALTON = h.d1("evaluate")["halton"] if h.have_d1() else []
MNL = [w for w in DESIGNS if all(m["type"] == "mnl" for m in w["runs"][0]["models"])]
MIXED = [w for w in DESIGNS if w not in MNL]
SEEDS = (1, 2, 3, 4, 5, 6)


def first_of(lst):
    """The first design of every case."""
    return [w for k, w in enumerate(lst) if w["id"] not in [v["id"] for v in lst[:k]]]


# The Sobol comparison runs for the first design of every case, four seeds of Python against six of MATLAB
# (the suite stays fast). All designs with six seeds in both languages: the table in the report of the work package.
FIRST = first_of(MNL)
PY_SEEDS = SEEDS[:4]


def name(w):
    return "%s-%s" % (w["id"], w["tag"])


def evaluate(w, **options):
    c = ref.case(w["id"])
    d = next(q for q in c["designs"] if q["tag"] == w["tag"])
    y = ref.vec(d["blocks"])
    if y.size:
        options["Blocks"] = y
    return dcedesign.evaluate(c["spec"], ref.arr(d["values"]), Verbose=0, **options)


def runs(w, draw_type, integration="importance"):
    return [g for g in w["runs"] if g["options"]["DrawType"] == draw_type and g["options"].get("PanelIntegration", "importance") == integration]


def check_equal(r, g, rtol=1e-10):
    assert ref.close(r["objective"], g["objective"], rtol=rtol), (r["objective"], g["objective"])
    for mm, q in zip(r["models"], g["models"]):
        assert mm["stat"] == q["stat"] and mm["method"] == q["method"]
        for f in ("Derror", "Aerror", "DerrorFixed", "AerrorFixed", "criterion"):
            assert ref.close(mm[f], q[f], rtol=rtol), (f, mm[f], q[f])
        if isinstance(q["bayes"], dict):
            assert m7b_common.same_bayes(mm["bayes"], q["bayes"], rtol), (mm["bayes"], q["bayes"])
        if isinstance(q.get("panelIntegration"), dict):
            m7c.same_noise(mm["panelIntegration"], q["panelIntegration"])


@pytest.mark.parametrize("w", MNL, ids=name)
def test_halton_default_draws_equal(w):
    """DrawType 'halton', 2048 prior draws made by Python: every Bayesian value equals MATLAB's."""
    (g,) = runs(w, "halton")
    r = evaluate(w, DrawType="halton", Seed=g["options"]["Seed"])
    assert r["models"][0]["bayes"]["draws"] == 2048
    check_equal(r, g)


@pytest.mark.parametrize("w", FIRST, ids=name)
def test_sobol_default_draws_statistically(w):
    """DrawType 'sobol', 2048 prior draws, seeds 1 to 4 here and 1 to 6 in MATLAB.

    se = bayes.sd / sqrt(draws) is the standard error of the mean D-error
    over a plain random sample of the prior (1.2533 se for the median).
    Tolerances:
    * every seed of Python against the mean of MATLAB's six values: the mean
      D-error within 0.25 se, the median D-error within 1.5 * 1.2533 se;
    * the mean over the seeds of Python against that of MATLAB, for the
      D-error and the A-error: within 5 standard errors of the difference,
      taken from the spread over the seeds in both languages;
    * the standard deviation of the D-error over the prior draws within 3%;
    * values at the prior means (no draws): equal.
    """
    gs = runs(w, "sobol")
    assert [g["options"]["Seed"] for g in gs] == list(SEEDS)
    rs = [evaluate(w, DrawType="sobol", Seed=s) for s in PY_SEEDS]
    for m, q0 in enumerate(gs[0]["models"]):
        for r in rs:
            for f in ("DerrorFixed", "AerrorFixed"):
                assert ref.close(r["models"][m][f], q0[f]), f
        if not isinstance(q0["bayes"], dict):
            continue
        draws = q0["bayes"]["draws"]
        sd = np.mean([g["models"][m]["bayes"]["sd"] for g in gs])
        se = sd / np.sqrt(draws)
        assert all(r["models"][m]["bayes"]["draws"] == draws for r in rs)
        for f, tol in (("mean", 0.25 * se), ("median", 1.5 * 1.2533 * se)):
            want = np.mean([g["models"][m]["bayes"][f] for g in gs])
            got = np.array([r["models"][m]["bayes"][f] for r in rs])
            assert np.max(np.abs(got - want)) <= tol, (f, got, want, tol)
        for f in ("Derror", "Aerror"):
            a = np.array([r["models"][m][f] for r in rs])
            b = np.array([g["models"][m][f] for g in gs])
            sed = np.sqrt(a.var(ddof=1) / a.size + b.var(ddof=1) / b.size)
            assert abs(a.mean() - b.mean()) <= 5 * sed, (f, a.mean(), b.mean(), sed)
        got = np.array([r["models"][m]["bayes"]["sd"] for r in rs])
        assert np.max(np.abs(got / sd - 1)) <= 0.03, (got, sd)
        assert all(r["models"][m]["Derror"] == r["models"][m]["bayes"][q0["stat"]] for r in rs)
        assert all(r["models"][m]["bayes"]["shareNotIdentified"] == 0 for r in rs)


CASEFILE = [(cid, i) for cid in ref.case_ids() for i, d in enumerate(ref.case(cid).get("designs", []))
            if "result" in d and all(q["type"] == "mnl" for q in d["result"]["models"]) and any(isinstance(q["bayes"], dict) for q in d["result"]["models"])]


@pytest.mark.parametrize("cid, i", CASEFILE, ids=["%s-%s" % (c, ref.case(c)["designs"][i]["tag"]) for c, i in CASEFILE])
def test_few_draws_statistically(cid, i):
    """The evaluations of the case files (64 prior draws): Python's own draws against MATLAB's result.

    'halton': equal. 'sobol': with se as above (64 draws), the mean within
    0.5 se and the median within 1.5 * 1.2533 se of MATLAB's value.
    """
    c = ref.case(cid)
    d = c["designs"][i]
    opts = dict(c.get("evaluate") or {})
    y = ref.vec(d["blocks"])
    if y.size:
        opts["Blocks"] = y
    r = dcedesign.evaluate(c["spec"], ref.arr(d["values"]), Verbose=0, **opts)
    for mm, q in zip(r["models"], d["result"]["models"]):
        if not isinstance(q["bayes"], dict):
            continue
        if opts.get("DrawType", "sobol") == "halton":
            assert m7b_common.same_bayes(mm["bayes"], q["bayes"]), (mm["bayes"], q["bayes"])
            assert ref.close(mm["Derror"], q["Derror"]) and ref.close(mm["Aerror"], q["Aerror"])
            continue
        se = q["bayes"]["sd"] / np.sqrt(q["bayes"]["draws"])
        assert abs(mm["bayes"]["mean"] - q["bayes"]["mean"]) <= 0.5 * se
        assert abs(mm["bayes"]["median"] - q["bayes"]["median"]) <= 1.5 * 1.2533 * se
        assert mm["bayes"]["draws"] == q["bayes"]["draws"]


def test_evaluate_does_not_depend_on_the_order_of_work():
    """The same seed gives the same Bayesian values, whatever was evaluated before; another seed gives others."""
    w, v = MNL[0], MNL[-1]
    a = evaluate(w, Seed=3, EvalBayesDraws=256)
    evaluate(v, Seed=4, EvalBayesDraws=256)
    evaluate(w, Seed=5, DrawType="halton", EvalBayesDraws=256)
    b = evaluate(w, Seed=3, EvalBayesDraws=256)
    assert a["models"][0]["bayes"] == b["models"][0]["bayes"] and a["objective"] == b["objective"]
    c = evaluate(w, Seed=4, EvalBayesDraws=256)
    assert c["models"][0]["Derror"] != a["models"][0]["Derror"]
    assert c["models"][0]["DerrorFixed"] == a["models"][0]["DerrorFixed"]


# ------------------------------------------------------------------------------------------------ mixed logit
def _rp_rowinfo(model, X, d):
    """Information of single tasks in a cross-sectional mixed logit (dd_rowinfo.m, lines 30 to 43): a stand-in."""
    n, J, P = X.shape
    I = np.zeros((n, d.R, model.Pt, model.Pt))
    for r in range(d.R):
        V = np.einsum("njp,kp->nkj", X, d.Beta[r])
        V = V - V.max(axis=2, keepdims=True)
        p = np.exp(V)
        p = p / p.sum(axis=2, keepdims=True)                                    # [n, Rr, J]
        G0 = p[:, :, :, None] * (X[:, None, :, :] - np.einsum("nkj,njp->nkp", p, X)[:, :, None, :])
        Gm = (G0 * d.dmu[r][None, :, None, :]).mean(axis=1)                     # [n, J, P]
        Gs = (G0[:, :, :, model.ridx] * d.dsig[r][None, :, None, :]).mean(axis=1)
        Z = np.concatenate([Gm, Gs], axis=2) / np.sqrt(p.mean(axis=1))[:, :, None]
        I[:, r] = np.einsum("njp,njq->npq", Z, Z)
    if J < 2:
        I[:] = 0
    return I


@pytest.fixture
def mixed_logit(monkeypatch):
    """info.rowinfo with the stand-in for model type 'rp' as long as the package raises NotImplementedError there."""
    module = importlib.import_module("dcedesign.info")
    real = module.rowinfo

    def rowinfo(model, X, d):
        try:
            return real(model, X, d)
        except NotImplementedError:
            if model.type != "rp":
                raise
            return _rp_rowinfo(model, X, d)

    monkeypatch.setattr(module, "rowinfo", rowinfo)


def _evaluate_or_skip(w, **options):
    try:
        return evaluate(w, **options)
    except NotImplementedError as err:
        pytest.skip(str(err))


def no_panel(w, runs_of=lambda w: w["runs"][0]):
    return all(m["type"] != "rppanel" for m in runs_of(w)["models"])


RP_CASES = [(cid, i) for cid in ref.case_ids() for i, d in enumerate(ref.case(cid).get("designs", []))
            if "result" in d and any(q["type"] == "rp" for q in d["result"]["models"]) and all(q["type"] != "rppanel" for q in d["result"]["models"])]


@pytest.mark.parametrize("cid, i", RP_CASES, ids=["%s-%s" % (c, ref.case(c)["designs"][i]["tag"]) for c, i in RP_CASES])
def test_mixed_logit_with_matlabs_draws(cid, i, mixed_logit):
    """The stand-in (or, once merged, the package) with the draws of the case file: MATLAB's values. This is what makes
    the comparisons below a statement about the draws."""
    c = ref.case(cid)
    d = c["designs"][i]
    w = d["result"]
    C = compile_spec(w["spec"], True)
    src = d if "draws" in d else next(q for q in c["designs"] if q["tag"] == d["drawsOf"])
    sets = []
    for key in ("fixed", "bayes"):
        sets.append([draws_from_matlab({k: (ref.arr(v) if ref.is_arr(v) else v) for k, v in q.items()}, Mm) if isinstance(q, dict) else None
                     for q, Mm in zip(src["draws"][key], C.model)])
    sets[1] = [b if b is not None else a for a, b in zip(*sets)]
    opts = dict(c.get("evaluate") or {})
    opts["Verbose"] = 0
    y = ref.vec(d["blocks"])
    if y.size:
        opts["Blocks"] = y
    r = _evaluate(c["spec"], ref.arr(d["values"]), opts, tuple(sets))
    for mm, q in zip(r["models"], w["models"]):
        assert mm["method"] == q["method"]
        assert ref.close(mm["information"], ref.arr(q["information"]), rtol=1e-12)
        for f in ("Derror", "Aerror", "DerrorFixed", "AerrorFixed"):
            assert ref.close(mm[f], q[f]), f
    assert ref.close(r["probabilities"], ref.arr(w["probabilities"]), rtol=1e-12)


@pytest.mark.parametrize("w", HALTON, ids=name)
def test_mixed_logit_halton_case_options_equal(w, mixed_logit):
    """The evaluation of the case file with 'halton': all draws are made here and are MATLAB's, so are the values.

    Cross-sectional models: prior draws and coefficient draws. Panel models
    (PanelIntegration 'prior' in the case files): also the simulated
    respondents and the uniforms of their choices.
    """
    g = w["run"]
    r = _evaluate_or_skip(w, **g["options"])
    check_equal(r, g)
    for mm, q in zip(r["models"], g["models"]):
        assert ref.close(mm["information"], ref.arr(q["information"]), rtol=1e-10), ref.explain(mm["information"], ref.arr(q["information"]))


RP_FIRST = [w for w in first_of(MIXED) if no_panel(w)]


@pytest.mark.parametrize("w", RP_FIRST, ids=name)
def test_mixed_logit_halton_default_draws_equal(w, mixed_logit):
    """Cross-sectional mixed logit, 'halton', default numbers (64 prior draws, 1000 coefficient draws): equal."""
    (g,) = runs(w, "halton")
    r = _evaluate_or_skip(w, DrawType="halton", Seed=g["options"]["Seed"])
    assert r["models"][0]["bayes"]["draws"] == g["models"][0]["bayes"]["draws"]
    check_equal(r, g)


@pytest.mark.parametrize("w", RP_FIRST, ids=name)
def test_mixed_logit_sobol_default_draws_statistically(w, mixed_logit):
    """Cross-sectional mixed logit, 'sobol', default numbers, seeds 1 and 2 here against 1 to 6 in MATLAB.

    The 1000 coefficient draws are common to all prior draws; their noise
    moves the D-error from seed to seed by 0.2% to 0.6% (standard deviation)
    in both languages. Tolerances: every value of Python within 4% of the
    mean of MATLAB's six; the ratio of the Bayesian D-error to the D-error
    at the prior means, from which that noise cancels, within 0.2% of
    MATLAB's mean ratio.
    """
    gs = runs(w, "sobol")
    for seed in SEEDS[:2]:
        r = _evaluate_or_skip(w, DrawType="sobol", Seed=seed)
        for m, q in enumerate(gs[0]["models"]):
            mm = r["models"][m]
            for f in ("Derror", "DerrorFixed", "Aerror"):
                want = np.mean([x["models"][m][f] for x in gs])
                assert abs(mm[f] / want - 1) <= 0.04, (f, mm[f], want)
            want = np.mean([x["models"][m]["Derror"] / x["models"][m]["DerrorFixed"] for x in gs])
            assert abs(mm["Derror"] / mm["DerrorFixed"] / want - 1) <= 0.002, (mm["Derror"] / mm["DerrorFixed"], want)
            assert mm["bayes"]["draws"] == q["bayes"]["draws"]


@pytest.mark.slow
@pytest.mark.parametrize("w", [w for w in MIXED if not no_panel(w)], ids=name)
def test_panel_default_draws(w, request):
    """Panel mixed logit with the default numbers of draws (after work packages M3-P1 and M3-P2).

    'halton' with PanelIntegration 'prior': all draws are MATLAB's, so the
    values are equal. Importance sampling uses pools of normal numbers that
    are not MATLAB's: within 3% of MATLAB's values (its own two seeds differ
    by 0.7%).
    """
    (g,) = runs(w, "halton", "prior")
    r = _evaluate_or_skip(w, DrawType="halton", Seed=g["options"]["Seed"], PanelIntegration="prior")
    check_equal(r, g, rtol=1e-8)
    if name(w) == "panel_bayes_lognormal-random" and not m7c.slow_on(request):
        return                              # the statistical part takes more than a minute: run with -m slow or DCE_SLOW=1
    for dt in ("halton", "sobol"):
        gs = runs(w, dt)
        r = _evaluate_or_skip(w, DrawType=dt, Seed=gs[0]["options"]["Seed"])
        for m, q in enumerate(gs[0]["models"]):
            for f in ("Derror", "DerrorFixed"):
                want = np.mean([x["models"][m][f] for x in gs])
                assert abs(r["models"][m][f] / want - 1) <= 0.03, (dt, f, r["models"][m][f], want)
