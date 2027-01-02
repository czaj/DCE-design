"""Work package M3-R1: the cross-sectional mixed logit (model type rp) against MATLAB.

betas.betas, the rp branch of info.rowinfo, info.designinfo for rp models and, through them,
dcedesign.evaluate. The two rp cases of the corpus (rp_four_distributions, rp_bayes) are compared
in test_evaluate.py. Here are the numbers of tests/reference/r1, which the section refR1 of
dce_dev_reference.m writes from r1/specs.json:

    r1/cases/<id>.json  whole evaluations, in the format of the case files, of what the corpus
                        leaves out: a positive lognormal coefficient, Bayesian spreads with the
                        median, the mixed logit as first and as second model, random coefficients
                        of coded levels and of the constant, no random coefficient at all, and
                        probabilities that underflow
    r1/direct.json      dd_betas, dd_rowinfo, dd_designinfo and dd_crit called directly
    r1/manydraws.json   dce_evaluate with 16384 draws: what Python must come close to with draws
                        of its own (the only comparison here that is statistical)

The tests at the end need no MATLAB: they compare the information with numerical derivatives
of the simulated probabilities, as dce_selftest.m does for its mixed logit.
"""
import copy
import json
import os
import warnings
from functools import lru_cache

import numpy as np
import pytest
import scipy.special
import scipy.stats

import reference as ref
import test_evaluate as corpus_test
from dcedesign.betas import betas
from dcedesign.compile import compile_spec
from dcedesign.crit import crit
from dcedesign.draws import Draws, draws_from_matlab
from dcedesign.evaluate import _evaluate
from dcedesign.info import designinfo, rowinfo
from dcedesign.options import make_options
from dcedesign.panel import panelinfo
from dcedesign.regressors import X as regressors

R1 = os.path.join(ref.REF, "r1")
pytestmark = pytest.mark.skipif(not os.path.isfile(os.path.join(R1, "direct.json")),
                                reason="tests/reference/r1 is missing: run dce_dev_reference in MATLAB")

# the distributions of random coefficients as (Model.rdist, sign): a lognormal coefficient has two forms
DISTRIBUTIONS = {(1, 1): "normal", (2, 1): "lognormal", (2, -1): "-lognormal", (3, 1): "uniform", (4, 1): "triangular"}


@lru_cache(maxsize=None)
def case(cid: str) -> dict:
    with open(os.path.join(R1, "cases", cid + ".json"), encoding="utf-8") as f:
        return json.load(f)


@lru_cache(maxsize=None)
def specs() -> dict:
    with open(os.path.join(R1, "specs.json"), encoding="utf-8") as f:
        return json.load(f)


@lru_cache(maxsize=None)
def direct() -> dict:
    with open(os.path.join(R1, "direct.json"), encoding="utf-8") as f:
        return {it["id"]: it for it in json.load(f)["items"]}


@lru_cache(maxsize=None)
def manydraws() -> dict:
    with open(os.path.join(R1, "manydraws.json"), encoding="utf-8") as f:
        return json.load(f)


def available() -> bool:
    return os.path.isfile(os.path.join(R1, "direct.json"))


CASES = [c["id"] for c in specs()["cases"]] if available() else []
ITEMS = [(cid, i) for cid in CASES for i, d in enumerate(case(cid)["designs"])]
DIRECT = [k for k, it in direct().items() if "rowinfo" in it] if available() else []       # not the entry "chunks"
DIRECT_RP = [k for k in DIRECT if direct()[k]["type"] == "rp"]


def draws_of(obj, model) -> Draws:
    """draws_from_matlab, completed for a mixed logit without random coefficients.

    MATLAB's eta is then 0-by-Rr, and draws_from_matlab takes an empty array for "not given":
    the coefficients of the Rr draws (all equal to the means) are made here.
    """
    d = draws_from_matlab(obj, model)
    if model.type != "mnl" and d.Beta is None:
        d.eta = np.zeros((np.asarray(obj["eta"]).shape[1], 0))
        out = [betas(model, d.B[r], d.Sg[r], d.eta) for r in range(d.R)]
        d.Beta, d.dmu, d.dsig = (np.stack([q[k] for q in out]) for k in range(3))
    return d


def setup(key: str):
    """Compiled specification, model number, model, draws and tasks (level indices) of a direct entry."""
    it = direct()[key]
    C = compile_spec(it["spec"])
    m = int(it["model"]) - 1
    Mm = C.model[m]
    d = draws_of(corpus_test.unpack(it["draws"]), Mm)
    D = ref.arr(it["levels"]).astype(int) - 1
    return it, C, m, Mm, d, D


def stack(x) -> np.ndarray:
    """Informations MATLAB Pt-by-Pt-by-n-by-R as numpy [n, R, Pt, Pt]."""
    return ref.pages_first(ref.arr(x), 2)


def close_each(a: np.ndarray, b: np.ndarray, rtol: float) -> bool:
    """Every matrix of two stacks [n, R, Pt, Pt] equal to rounding, relative to its own largest element."""
    return a.shape == b.shape and all(ref.close(a[i], b[i], rtol=rtol) for i in np.ndindex(a.shape[:2]))


def worst(a: np.ndarray, b: np.ndarray) -> str:
    """For the message of a failed comparison: the matrix of two stacks that differs most."""
    if a.shape != b.shape:
        return "shapes %s and %s" % (a.shape, b.shape)
    with np.errstate(all="ignore"):
        gap = [np.nanmax(np.abs(a[i] - b[i])) / np.nanmax(np.abs(b[i])) for i in np.ndindex(a.shape[:2])]
    i = list(np.ndindex(a.shape[:2]))[int(np.nanargmax(gap))] if np.isfinite(gap).any() else (0, 0)
    return "task %d, prior draw %d: %s" % (i[0], i[1], ref.explain(a[i], b[i]))


# ---- whole evaluations ---------------------------------------------------------------------


def test_every_distribution_is_compared():
    """The evaluations compared with MATLAB hold every distribution, the lognormal one with either sign."""
    seen = set()
    sources = [ref.case(c) for c in ("rp_four_distributions", "rp_bayes")] + [case(c) for c in CASES]
    for c in sources:
        done = [d for d in c["designs"] if "result" in d]
        assert done, c["id"]
        for Mm in compile_spec(done[0]["result"]["spec"], True).model:
            if Mm.type == "rp":
                seen |= {(int(Mm.rdist[p]), int(Mm.rsign[p])) for p in Mm.ridx}
    assert seen == set(DISTRIBUTIONS), sorted(DISTRIBUTIONS[k] for k in set(DISTRIBUTIONS) - seen)


@pytest.mark.parametrize("cid, i", ITEMS, ids=["%s-%s" % (c, case(c)["designs"][i]["tag"]) for c, i in ITEMS])
def test_evaluate(cid, i, monkeypatch):
    """Every field of the result of evaluate, by the comparison of test_evaluate.py, with the draws MATLAB used."""
    assert "result" in case(cid)["designs"][i], case(cid)["designs"][i].get("error")
    monkeypatch.setattr(ref, "case", case)
    monkeypatch.setattr(corpus_test, "draws_from_matlab", draws_of)
    corpus_test.test_evaluate(cid, i)


def test_underflow_reference_is_not_identified():
    """What test_evaluate compares for r1_underflow: every choice is certain, so the information is next to nothing
    (a number since MATLAB 0.6.0, NaN before), the errors are infinite, the model is not identified, and a note says why."""
    r = case("r1_underflow")["designs"][0]["result"]
    w = r["models"][0]
    info = ref.arr(w["information"])
    assert np.isfinite(info).all() and np.abs(info).max() < 1e-100 and w["DerrorFixed"] == np.inf and not w["identified"]
    assert any(n.startswith("Model M1 is not identified by this design at the prior means. In task ") and "so that one choice is certain there" in n
               for n in r["notes"])


def test_underflow_advice(monkeypatch):
    """Priors that make every choice certain: the warning of the advice names the task and the size, as MATLAB's does."""
    c = case("r1_underflow")
    d = c["designs"][0]
    w = d["result"]
    monkeypatch.setattr(corpus_test, "draws_from_matlab", draws_of)
    V = ref.arr(d["values"])
    opts = dict(c.get("evaluate") or {}, Verbose=0)
    if ref.vec(d["blocks"]).size:
        opts["Blocks"] = ref.vec(d["blocks"])
    Ce = compile_spec(w["spec"], True)
    r = corpus_test._evaluate(c["spec"], V, opts, corpus_test.imported_draws(c, d, Ce))

    def warned(adv):
        return [a["text"] for a in adv if a["level"] == "warning" and " is not identified by this design at the prior means." in a["text"]]

    assert warned(r["advice"]) == warned(w["advice"]) and len(warned(w["advice"])) == 1
    assert "so that one choice is certain there" in warned(w["advice"])[0]


def test_prior_draws_reference_of_an_rp_model():
    """What test_evaluate compares for r1_bayes_median: MATLAB gives a model of type rp min(EvalBayesDraws,
    4 * PanelBayesDraws) = 12 prior draws and uses all of them (a panel model would use PanelBayesDraws = 3)."""
    c = case("r1_bayes_median")
    assert c["evaluate"]["EvalBayesDraws"] == 64 and c["evaluate"]["PanelBayesDraws"] == 3
    for d in c["designs"]:
        assert d["result"]["models"][0]["bayes"]["draws"] == 12


# ---- dd_betas, dd_rowinfo, dd_designinfo called directly -----------------------------------


@pytest.mark.parametrize("key", DIRECT)
def test_betas(key):
    it, C, m, Mm, d, D = setup(key)
    assert len(it["betas"]) == d.R
    Rr = d.eta.shape[0]
    for r, w in enumerate(it["betas"]):
        Beta, dmu, dsig = betas(Mm, d.B[r], d.Sg[r], d.eta)
        assert Beta.shape == (Rr, Mm.P) and dmu.shape == (Rr, Mm.P) and dsig.shape == (Rr, Mm.Pr)
        for got, name in ((Beta, "Beta"), (dmu, "dmu"), (dsig, "dsig")):
            want = ref.arr(w[name]).T
            assert got.shape == want.shape and ref.close(got, want, rtol=1e-14), (name, r, ref.explain(got, want))
        # what the information functions read is the same
        assert np.array_equal(d.Beta[r], Beta) and np.array_equal(d.dmu[r], dmu) and np.array_equal(d.dsig[r], dsig)


def test_betas_cover_every_distribution():
    seen = set()
    for key in DIRECT:
        Mm = setup(key)[3]
        seen |= {(int(Mm.rdist[p]), int(Mm.rsign[p])) for p in Mm.ridx}
    assert seen == set(DISTRIBUTIONS)
    assert any(setup(key)[3].Pr == 0 for key in DIRECT)


@pytest.mark.parametrize("key", DIRECT)
def test_rowinfo(key):
    it, C, m, Mm, d, D = setup(key)
    X = ref.X_of(it["X"])
    assert ref.close(regressors(Mm, D), X, rtol=1e-14)
    I = rowinfo(Mm, X, d)
    want = stack(it["rowinfo"])
    assert want.shape == (D.shape[0], d.R, Mm.Pt, Mm.Pt)
    assert close_each(I, want, 1e-12), worst(I, want)


@pytest.mark.parametrize("key", DIRECT)
def test_rowinfo_one_alternative(key):
    """A task with one alternative carries no information."""
    it, C, m, Mm, d, D = setup(key)
    I = rowinfo(Mm, ref.X_of(it["X"])[:, :1, :], d)
    want = stack(it["rowinfoOneAlternative"])
    assert I.shape == want.shape and not want.any() and not I.any()


@pytest.mark.parametrize("key", DIRECT)
def test_rowinfo_underflow(key):
    """Regressors times 10^4: where an alternative has probability zero in every draw it adds nothing to the information
    of the task (since MATLAB 0.6.0; NaN before), without a warning."""
    it, C, m, Mm, d, D = setup(key)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        I = rowinfo(Mm, it["scale"] * ref.X_of(it["X"]), d)
    want = stack(it["rowinfoScaled"])
    assert np.array_equal(np.isnan(I), np.isnan(want))
    assert close_each(I, want, 1e-10), worst(I, want)


def test_rowinfo_underflow_reference_has_both():
    """The reference of the test above holds no NaN, and both tasks whose information is zero and tasks with information."""
    I = [stack(direct()[k]["rowinfoScaled"]) for k in DIRECT]
    assert not any(np.isnan(a).any() for a in I)
    zero = np.concatenate([(a == 0).all(axis=(2, 3)).ravel() for a in I])
    assert zero.any() and not zero.all()


@pytest.mark.parametrize("key", DIRECT_RP)
def test_designinfo(key):
    it, C, m, Mm, d, D = setup(key)
    o = make_options(C.spec, Verbose=0)
    w = it["designinfo"]
    It, how, pdg = designinfo(C, m, D, None, d, o)
    assert how == w["method"] == "simulated probabilities"
    assert pdg is None and w["pdgEmpty"]
    want = stack(w["information"])
    assert want.shape == (1, d.R, Mm.Pt, Mm.Pt)
    assert close_each(It, want, 1e-12), worst(It, want)
    # the sum of the task informations
    assert close_each(It, rowinfo(Mm, regressors(Mm, D), d).sum(axis=0, keepdims=True), 1e-13)
    for criterion, name in (("d", "Derror"), ("a", "Aerror")):
        f, fr = crit(It, Mm, criterion)
        assert ref.close(f[0], w[name], rtol=1e-10), (name, f[0], w[name])
        assert ref.close(fr[0], ref.vec(w[name + "ByDraw"]), rtol=1e-10), (name, ref.explain(fr[0], ref.vec(w[name + "ByDraw"])))


def test_designinfo_subset_of_prior_draws():
    """rsub picks prior draws, in the order given."""
    keys = [k for k in DIRECT_RP if "designinfoSub" in direct()[k]]
    assert keys
    for key in keys:
        it, C, m, Mm, d, D = setup(key)
        o = make_options(C.spec, Verbose=0)
        w = it["designinfoSub"]
        rsub = ref.idx(w["rsub"])
        assert rsub.size > 1 and rsub.size < d.R and not np.array_equal(rsub, np.sort(rsub))
        It, how, pdg = designinfo(C, m, D, None, d, o, rsub)
        want = stack(w["information"])
        assert how == w["method"] and pdg is None
        assert want.shape == (1, rsub.size, Mm.Pt, Mm.Pt)
        assert close_each(It, want, 1e-12), worst(It, want)
        assert np.array_equal(It, designinfo(C, m, D, None, d, o)[0][:, rsub])


def test_designinfo_in_chunks():
    """More tasks than designinfo takes at a time (2e7 / (R * Pt^2) of them): the chunks add up to MATLAB's result."""
    it, C, m, Mm, d, D = setup("chunks")
    w = it["designinfoShort"]
    assert D.shape[0] > it["chunk"] == int(2e7 // (d.R * Mm.Pt ** 2))
    It, how, pdg = designinfo(C, m, D, None, d, make_options(C.spec, Verbose=0))
    assert how == w["method"] and pdg is None and It.shape == (1, d.R, Mm.Pt, Mm.Pt)
    assert ref.close(It[0].sum(axis=0), ref.arr(w["informationSum"]), rtol=1e-12), ref.explain(It[0].sum(axis=0), ref.arr(w["informationSum"]))
    assert ref.close(It[0, -1], ref.arr(w["informationLast"]), rtol=1e-12), ref.explain(It[0, -1], ref.arr(w["informationLast"]))
    for criterion, name in (("d", "Derror"), ("a", "Aerror")):
        f, fr = crit(It, Mm, criterion)
        assert ref.close(f[0], w[name], rtol=1e-10), (name, f[0], w[name])
        assert ref.close(fr[0], ref.vec(w[name + "ByDraw"]), rtol=1e-10), (name, ref.explain(fr[0], ref.vec(w[name + "ByDraw"])))


# ---- draws that MATLAB did not make ---------------------------------------------------------


def own_draws(Mm, n: int, seed: int) -> Draws:
    """Draws of a model with fixed priors from scipy's scrambled Sobol points, standardised as dd_draws does.

    A stand-in for draws.draws (work package M2-D1): normal and lognormal coefficients take
    standard normal points, uniform ones points on (-1, 1), triangular ones the symmetric
    triangular distribution on (-1, 1).
    """
    u = np.clip(scipy.stats.qmc.Sobol(d=Mm.Pr, scramble=True, seed=seed).random(n), 1e-10, 1 - 1e-10)
    eta = np.empty_like(u)
    for i, p in enumerate(Mm.ridx):
        if Mm.rdist[p] in (1, 2):
            eta[:, i] = scipy.special.ndtri(u[:, i])
        elif Mm.rdist[p] == 3:
            eta[:, i] = 2 * u[:, i] - 1
        else:
            eta[:, i] = np.where(u[:, i] < 0.5, np.sqrt(2 * u[:, i]) - 1, 1 - np.sqrt(2 * (1 - u[:, i])))
    B = np.asarray(Mm.b0, dtype=float).reshape(1, -1)
    Sg = np.asarray(Mm.s0, dtype=float)[Mm.ridx].reshape(1, -1)
    Beta, dmu, dsig = betas(Mm, B[0], Sg[0], eta)
    return Draws(R=1, B=B, Sg=Sg, eta=eta, Beta=Beta[None], dmu=dmu[None], dsig=dsig[None])


@pytest.mark.parametrize("seed", [1, 2, 3])
def test_evaluate_with_other_draws(seed):
    """Statistical agreement: 8192 Sobol points of scipy against the 16384 of MATLAB, all distributions in the model.

    The tolerances are about five times the largest difference seen over 20 seeds: D-error 0.06%,
    A-error 0.19%, standard errors 0.7%, information 0.02% of its largest element, probabilities 4e-5.
    """
    w = manydraws()
    V = ref.arr(w["values"])
    y = ref.vec(w["blocks"])
    Mm = compile_spec(w["spec"]).model[0]
    assert {(int(Mm.rdist[p]), int(Mm.rsign[p])) for p in Mm.ridx} == set(DISTRIBUTIONS)
    d = own_draws(Mm, 8192, seed)
    r = _evaluate(w["spec"], V, {"Blocks": y, "Verbose": 0}, ([d], [d]))
    mm = r["models"][0]
    assert mm["method"] == w["method"] and mm["identified"]
    assert abs(mm["DerrorFixed"] / w["DerrorFixed"] - 1) < 0.005, (mm["DerrorFixed"], w["DerrorFixed"])
    assert abs(mm["AerrorFixed"] / w["AerrorFixed"] - 1) < 0.01, (mm["AerrorFixed"], w["AerrorFixed"])
    assert ref.close(mm["information"], ref.arr(w["information"]), rtol=0.002), ref.explain(mm["information"], ref.arr(w["information"]))
    assert np.max(np.abs(mm["se"] / ref.vec(w["se"]) - 1)) < 0.03
    assert np.max(np.abs(r["probabilities"] - ref.arr(w["probabilities"]))) < 3e-4


# ---- without MATLAB: the formulas ------------------------------------------------------------


def simulated_probabilities(Mm, X: np.ndarray, theta: np.ndarray, eta: np.ndarray) -> np.ndarray:
    """Choice probabilities [n, J] of a mixed logit with the parameters theta (means, then spreads) and the draws eta."""
    Beta = betas(Mm, theta[:Mm.P], theta[Mm.P:], eta)[0]
    V = np.einsum("njp,qp->nqj", X, Beta)
    p = np.exp(V - V.max(axis=2, keepdims=True))
    return (p / p.sum(axis=2, keepdims=True)).mean(axis=1)


@pytest.mark.parametrize("key", DIRECT)
def test_rowinfo_against_numerical_derivatives(key):
    """I = sum_j g_j g_j' / Pbar_j with g_j the derivative of the simulated probability, here by central differences."""
    it, C, m, Mm, d, D = setup(key)
    X = regressors(Mm, D)
    I = rowinfo(Mm, X, d)
    for r in range(d.R):
        theta = np.concatenate([d.B[r], d.Sg[r]])
        G = np.zeros(X.shape[:2] + (Mm.Pt,))
        for k in range(Mm.Pt):
            h = 1e-6 * max(1.0, abs(theta[k]))
            e = np.zeros(Mm.Pt)
            e[k] = h
            G[:, :, k] = (simulated_probabilities(Mm, X, theta + e, d.eta) - simulated_probabilities(Mm, X, theta - e, d.eta)) / (2 * h)
        P = simulated_probabilities(Mm, X, theta, d.eta)
        want = np.einsum("njp,njq->npq", G / P[:, :, None], G)
        for s in range(X.shape[0]):
            assert ref.close(I[s, r], want[s], rtol=1e-6), (s, r, ref.explain(I[s, r], want[s]))


def test_no_random_coefficient_is_a_multinomial_logit():
    """Without random coefficients every draw is the vector of means, and the information is that of the multinomial logit."""
    it, C, m, Mm, d, D = setup("all_fixed")
    assert Mm.Pr == 0 and Mm.Pt == Mm.P and d.Beta.shape[1] > 1
    X = regressors(Mm, D)
    mnl = copy.copy(Mm)
    mnl.type = "mnl"
    want = rowinfo(mnl, X, Draws(R=1, B=Mm.b0.reshape(1, -1)))
    assert close_each(rowinfo(Mm, X, d), want, 1e-12)


def test_panel_of_one_task_is_the_cross_sectional_model():
    """A respondent of a panel model who answers a single task gives the information of the cross-sectional model.

    As in dce_selftest.m (section 2, to 1e-10). The panel information is another work package
    (M3-P1), written independently: until it is merged this test is skipped.
    """
    for key in DIRECT:
        it, C, m, Mm, d, D = setup(key)
        X = regressors(Mm, D)
        panel = copy.copy(Mm)
        panel.type = "rppanel"
        want = rowinfo(Mm, X, d)
        for s, r in np.ndindex(want.shape[:2]):
            try:
                I = panelinfo(panel, X[s:s + 1], d, r, 1e6)[0]
            except NotImplementedError:
                pytest.skip("panel.panelinfo: work package M3-P1")
            assert ref.close(I, want[s, r], rtol=1e-10), (key, s, r, ref.explain(I, want[s, r]))
