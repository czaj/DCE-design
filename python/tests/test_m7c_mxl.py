"""The estimator of the mixed logit (dcedesign.mxl) against dd_mxlsetup, dd_mxlloglik and dd_mxlfit (work package M7-C).

Reference: tests/reference/m7c/mxl.json, written by ``dce_dev_reference('Only', 'm7c:mxl')``: data sets with the
choices that MATLAB drew, the log-likelihood with its derivatives at several points, and fits from several starts.
The draws are Halton draws, which Python makes itself, or MATLAB's Sobol draws from the file.
"""
import copy

import numpy as np
import pytest

import m7c_helpers as m7c
import reference as ref
from dcedesign.compile import compile_spec
from dcedesign.mxl import _distinct_sequences, mxlfit, mxlloglik, mxlsetup
from dcedesign.regressors import X as regressors, to_levels

pytestmark = pytest.mark.skipif(not m7c.have("mxl"), reason="tests/reference/m7c is missing: run dce_dev_reference('Only', '^m7c') in MATLAB")

# Tolerances. The likelihood is a sum in another order than MATLAB's: seen 4e-15 (relative) in the log-likelihood,
# 3e-13 in the gradient (of the largest element), 5e-15 in the outer product, 2e-14 in the effective draws.
TOL_LL = 1e-12
TOL_G = 1e-11
# Two optimisers that take the same steps: both stop at the first point whose Newton step is below 1e-6 of a parameter,
# so that the estimates differ by the rounding of the path, seen 1.3e-10 standard errors; the Hessian is a difference of
# gradients over steps of 1e-4, which magnifies their rounding: standard errors seen 8e-10 (relative).
TOL_TH = 1e-8           # in standard errors
TOL_SE = 1e-7

SETS = m7c.load("mxl")["sets"] if m7c.have("mxl") else []
IDS = [w["id"] for w in SETS]


def setup(w: dict):
    V = ref.arr(w["values"])
    y = ref.vec(w["blocks"]).astype(int)
    C = compile_spec(w["spec"], True, np.bincount(y)[1:])
    X = regressors(C.model[0], to_levels(C, V, "The design"))
    eta = ref.pages_first(ref.arr(w["eta"]), 1).transpose(0, 2, 1) if "eta" in w else None
    n_per = ref.vec(w["nPer"]).astype(int)
    return C.model[0], mxlsetup(C, 0, X, y, n_per, w["draws"], 1, w["method"], w["nSets"] or None, eta), n_per


def choices(s: dict, n_per) -> object:
    if "chosen" in s:
        return [ref.arr(c).reshape(-1, n, order="F").T.astype(int) - 1 for c, n in zip(s["chosen"], n_per)]
    return ref.arr(s["cnt"]).T


@pytest.mark.parametrize("w", SETS, ids=IDS)
def test_setup(w):
    """Halton draws and the number of sets are MATLAB's; the respondents of a block take the sets in turn."""
    Mm, K, n_per = setup(w)
    assert K.sets == w["sets"] and K.eta.shape == (w["sets"], w["draws"], Mm.Pr) and K.type == Mm.type
    assert np.allclose(K.eta.sum(axis=(0, 1)), ref.vec(w["etaSum"]), rtol=0, atol=1e-11)
    for G, n in zip(K.blk, n_per):
        assert G.sets == min(K.sets, n) == len(G.members)
        assert np.array_equal(np.sort(np.concatenate(G.members)), np.arange(n))
        assert all(np.array_equal(q, np.arange(k, n, K.sets)) for k, q in enumerate(G.members))


@pytest.mark.parametrize("w", SETS, ids=IDS)
def test_loglik(w):
    """Log-likelihood, gradient, outer product of the scores and effective draws at the truth, near it, and with spreads at zero."""
    Mm, K, n_per = setup(w)
    Y = choices(w["samples"][0], n_per)
    for z in w["samples"][0]["points"]:
        th = ref.vec(z["th"])
        cases = [(None, z["ll"], z["g"], z["Bh"], z["ess"])]
        if "llW" in z:
            cases.append(([1 + np.arange(1, n + 1) % 3 for n in n_per], z["llW"], z["gW"], z["BhW"], z["essW"]))
        for W, ll0, g0, B0, ess0 in cases:
            ll, g, B, ess = mxlloglik(Mm, K, Y, th, W)
            assert ref.close(ll, ll0, rtol=TOL_LL) and ref.close(ess, ess0, rtol=TOL_LL)
            assert ref.close(g, ref.vec(g0), rtol=TOL_G), ref.explain(g, ref.vec(g0))
            assert ref.close(B, ref.arr(B0), rtol=TOL_G), ref.explain(B, ref.arr(B0))


SLOW = ("panel_four_large", "panel_tiny")       # 1400 respondents, 8 sets of 1000 draws: 7 s; searches that run away: 2 s
FITS = [pytest.param(w, marks=pytest.mark.slow) if w["id"] in SLOW else w for w in SETS]


@pytest.mark.parametrize("w", FITS, ids=IDS)
def test_fit(w, request):
    """Estimates, standard errors, log-likelihood, verdict and the number of evaluations of the likelihood, fit by fit."""
    if w["id"] in SLOW and not m7c.slow_on(request):
        pytest.skip("slow: run with -m slow or DCE_SLOW=1")
    Mm, K, n_per = setup(w)
    for r, s in enumerate(w["samples"]):
        Y = choices(s, n_per)
        for q in s["fits"]:
            where = "%s, sample %d, start %s" % (w["id"], r + 1, q["start"])
            f = mxlfit(Mm, K, Y, ref.vec(q["th0"]))
            assert f.ok == q["ok"] and f.reason == q["reason"], (where, f.reason, q["reason"])
            if not f.ok:
                # no maximum: where a search ends that runs away follows the rounding, and only the verdict is compared
                assert np.all(np.isnan(f.th)) and np.all(np.isnan(f.V)) and np.isnan(f.ess), where
                continue
            assert f.evaluations == q["evaluations"] and f.iterations == q["iterations"], where
            assert ref.close(f.loglik, q["loglik"], rtol=TOL_LL), where
            V = ref.arr(q["V"]).reshape(f.V.shape)
            se = np.sqrt(np.diag(V))
            assert np.max(np.abs(f.th - ref.vec(q["th"])) / se) < TOL_TH, where
            assert np.max(np.abs(np.sqrt(np.diag(f.V)) / se - 1)) < TOL_SE, where
            assert ref.close(f.V / np.outer(se, se), V / np.outer(se, se), rtol=TOL_SE), where
            assert ref.close(f.ess, q["ess"], rtol=1e-7), where


def test_reference_covers_the_outcomes():
    """Fits that succeed and fail, and fits that start at the stationary point of the spreads at zero."""
    fits = [(w["id"], q) for w in SETS for s in w["samples"] for q in s["fits"]]
    assert {q["reason"] for _, q in fits} >= {"", "start", "hessian"}
    for w in SETS:                      # the start with all spreads at zero finds the maximum that the truth finds
        f = {q["start"]: q for q in w["samples"][0]["fits"]}
        if w["id"] in ("rp_four_large", "rp_two"):      # (elsewhere it can end at the other sign of a spread, a slightly other value)
            assert f["zero"]["ok"] and abs(f["zero"]["loglik"] - f["truth"]["loglik"]) < 1e-9
            assert np.allclose(np.abs(ref.vec(f["zero"]["th"])), np.abs(ref.vec(f["truth"]["th"])), rtol=1e-7)


def small():
    w = next(w for w in SETS if w["id"] == "panel_four")
    Mm, K, n_per = setup(w)
    return Mm, K, choices(w["samples"][0], n_per), ref.vec(w["samples"][0]["points"][1]["th"])


def test_derivatives():
    """The gradient is the numerical derivative of the log-likelihood, for the panel and for the cross-section."""
    for cid in ("panel_four", "rp_four"):
        w = next(w for w in SETS if w["id"] == cid)
        Mm, K, n_per = setup(w)
        Y = choices(w["samples"][0], n_per)
        th = ref.vec(w["samples"][0]["points"][1]["th"])
        g = mxlloglik(Mm, K, Y, th)[1]
        h = 1e-6
        num = [(mxlloglik(Mm, K, Y, th + h * e)[0] - mxlloglik(Mm, K, Y, th - h * e)[0]) / (2 * h) for e in np.eye(Mm.Pt)]
        assert np.max(np.abs(g - num) / np.maximum(np.abs(g), 1)) < 1e-6


def test_distinct_sequences():
    """Counting equal choice sequences once, with their number as weight, changes nothing."""
    Mm, K, Y, th = small()
    Y = [np.repeat(y, 2 * K.sets, axis=0) for y in Y]           # every respondent twice in every set
    K = copy.copy(K)
    K.blk = [copy.copy(G) for G in K.blk]
    for G, y in zip(K.blk, Y):
        G.members = [np.arange(k, y.shape[0], K.sets) for k in range(K.sets)]
    Kd, Yd, W = _distinct_sequences(K, Y)
    assert sum(y.shape[0] for y in Yd) < sum(y.shape[0] for y in Y) and sum(w.sum() for w in W) == sum(y.shape[0] for y in Y)
    a, b = mxlloglik(Mm, K, Y, th), mxlloglik(Mm, Kd, Yd, th, W)
    assert all(ref.close(p, q, rtol=1e-11) for p, q in zip(a, b))


def test_covariance_is_that_of_the_estimates():
    """V is the inverse of the observed Hessian at the estimates themselves (dce_selftest, U9), not of the outer product."""
    for cid in ("panel_two", "rp_two"):
        w = next(w for w in SETS if w["id"] == cid)
        Mm, K, n_per = setup(w)
        Y = choices(w["samples"][1], n_per)
        f = mxlfit(Mm, K, Y, np.concatenate([Mm.b0, Mm.s0[Mm.ridx]]))
        H = np.zeros((Mm.Pt, Mm.Pt))
        for j in range(Mm.Pt):
            e = np.zeros(Mm.Pt)
            e[j] = 1e-4 * max(1 / Mm.xs[j], abs(f.th[j]))
            H[:, j] = (mxlloglik(Mm, K, Y, f.th - e)[1] - mxlloglik(Mm, K, Y, f.th + e)[1]) / (2 * e[j])
        V = np.linalg.inv((H + H.T) / 2)
        sd = np.sqrt(np.diag(V))
        assert ref.close(f.V / np.outer(sd, sd), V / np.outer(sd, sd), rtol=1e-8)
        outer = np.linalg.inv(mxlloglik(Mm, K, Y, f.th)[2])
        assert np.max(np.abs(np.sqrt(np.diag(outer)) / np.sqrt(np.diag(f.V)) - 1)) > 1e-4
