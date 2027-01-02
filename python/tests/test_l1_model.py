"""The surrogates of panel models in the search: search.model.search_model and the Laplace part of draws.draws.

Against dd_searchmodel and dd_draws (tests/reference/l1/cases.json, work package M3-L1): every
field of the models for PanelSurrogate 'laplace', 'mnl' and 'rp', and the draws that go with them.
MATLAB's scrambled Sobol points cannot be generated in Python, so the file holds the uniform points
of every stream; with them, and for Halton points from the seed alone, the draws are MATLAB's.
"""
import copy

import numpy as np
import pytest

import l1_common as l1
import reference as ref
from dcedesign.betas import beta0
from dcedesign.draws import draws, sub_draws
from dcedesign.laplace import SPREAD_TO_SD, Lap
from dcedesign.options import make_options
from dcedesign.regressors import regrange
from dcedesign.search.model import search_model

pytestmark = pytest.mark.skipif(not l1.have(), reason="tests/reference/l1 is missing: run dce_dev_reference('Only', '^l1$') in MATLAB")
CASES = l1.cases()
SURROGATES = ("laplace", "mnl", "rp")
PAIRS = [pytest.param(c, s, id="%s-%s" % (c["id"], s)) for c in CASES for s in SURROGATES]
DRAWN = [pytest.param(c, s, k, id="%s-%s-%s" % (c["id"], s, ("sobol", "halton")[k])) for c in CASES for s in SURROGATES for k in (0, 1)]


def same(a, b):
    assert ref.close(a, b, rtol=0, atol=0), ref.explain(a, b)


def assert_model(C, Mm, w):
    """Every field of a model against what compiledOut of dce_dev_reference.m wrote (as tests/test_compile.py does)."""
    for f in ("name", "type", "J", "P", "T", "Pr", "Pt", "Peff", "isBayes", "stat", "exMode", "parNames", "parBase",
              "thNames", "thBase", "zeroPrior", "zeroPriorLn"):
        assert getattr(Mm, f) == w[f], f
    assert np.array_equal(Mm.tAlt, ref.idx(w["tAlt"]))
    assert np.array_equal(Mm.tPar, ref.idx(w["tPar"]))
    assert np.array_equal(Mm.ridx, ref.idx(w["ridx"])) and np.asarray(Mm.ridx).size == Mm.Pr
    assert np.array_equal(Mm.tCol, ref.arr(w["tCol"]).astype(int).reshape(Mm.T, 3) - 1)
    assert np.array_equal(Mm.tNF, ref.vec(w["tNF"]))
    for f in ("tConst", "b0", "bdist", "ba", "bb", "rdist", "rsign", "s0", "sdist", "sa", "sb"):
        same(getattr(Mm, f), ref.vec(w[f]))
    assert np.array_equal(Mm.eff, ref.vec(w["eff"]).astype(bool)) and np.asarray(Mm.eff).size == Mm.Pt
    assert ref.close(Mm.xs, ref.vec(w["xs"]), rtol=1e-14) and np.asarray(Mm.xs).size == Mm.Pt
    assert ref.close(beta0(Mm), ref.vec(w["beta0"]), rtol=1e-15)
    for t in range(Mm.T):
        for f in range(3):
            tab = ref.vec(w["tTab"][t][f])
            assert (Mm.tTab[t][f] is None) == (tab.size == 0)
            if tab.size:
                same(Mm.tTab[t][f], tab)
    for k in range(C.K):
        assert np.array_equal(Mm.colTerms[k], ref.idx(w["colTerms"][k]))
    assert len(Mm.reg) == len(w["reg"])
    for r, q in zip(Mm.reg, w["reg"]):
        assert (r.name, r.coding, r.attr, r.inline) == (q["name"], q["coding"], q["attr"], q["inline"])
        assert np.array_equal(r.idx, ref.idx(q["idx"]))
        same(r.nb, ref.vec(q["nb"]))
    lo, hi, names = regrange(C, Mm)
    same(lo, ref.vec(w["regrange"]["lo"]))
    same(hi, ref.vec(w["regrange"]["hi"]))
    assert names == w["regrange"]["names"]


def assert_lap(lap, w, Pr, rtol=1e-10):
    """A ``Lap`` against Mm.lap of MATLAB."""
    if not isinstance(w, dict):
        assert lap is None
        return
    assert isinstance(lap, Lap)
    assert (lap.units, lap.nOut, lap.nIn, lap.nOutMax) == (w["units"], w["nOut"], w["nIn"], w["nOutMax"])
    assert np.asarray(lap.c).shape == (Pr,) and ref.close(lap.c, ref.vec(w["c"]), rtol=1e-15)
    t = ref.arr(w["t"])
    if Pr == 0:
        assert lap.t is None or lap.t.shape == (lap.nOut, 0)        # no random coefficient: nothing to hold
    elif t.size == 0:
        assert lap.t is None                    # before the draws: t = []
    else:
        assert lap.t.shape == (lap.nOut, Pr)
        assert ref.close(lap.t, t.reshape(Pr, -1, order="F").T, rtol=rtol), ref.explain(lap.t, t.reshape(Pr, -1, order="F").T)


def setup(case, surrogate):
    C = l1.compiled(case)
    o = make_options(C.spec, Verbose=0, **dict(l1.options_of(case), PanelSurrogate=surrogate))
    return C, o


# ---------------------------------------------------------------------------- search_model
@pytest.mark.parametrize("case, surrogate", PAIRS)
def test_search_model(case, surrogate):
    """Every field of the models that dd_searchmodel builds, the Laplace surrogate included; C is not changed."""
    C, o = setup(case, surrogate)
    before = copy.deepcopy(C.model)
    Cs = search_model(C, o)
    w = case["surrogates"][surrogate]
    assert len(Cs.model) == len(w["model"])
    for m, Mm in enumerate(Cs.model):
        assert_model(Cs, Mm, w["model"][m])
        assert_lap(Mm.lap, w["lap"][m], Mm.Pr)
        was = C.model[m]
        assert Mm is not was
        if was.type == "rppanel":
            assert Mm.type == {"laplace": "mnl", "mnl": "mnl", "rp": "rp"}[surrogate]
            assert (Mm.lap is not None) == (surrogate == "laplace")
        else:
            assert Mm.type == was.type and Mm.lap is None
        # the compiled specification keeps its models: no array of theirs was changed in place
        for f in was.__dataclass_fields__:
            a, b = getattr(was, f), getattr(before[m], f)
            if isinstance(a, np.ndarray):
                assert np.array_equal(a, b), f
            elif f == "wtp":
                assert repr(a) == repr(b)
            elif f not in ("reg", "tTab", "colTerms"):
                assert a == b, f
    assert Cs is not C and Cs.model is not C.model


def test_search_model_covers_the_branches():
    """The cases reach what dd_searchmodel distinguishes."""
    seen = set()
    for case in CASES:
        C, o = setup(case, "laplace")
        for Mm in search_model(C, o).model:
            if Mm.lap is None:
                continue
            seen.add("units%d" % min(Mm.lap.units, 2))
            seen.update("rdist%d" % v for v in np.asarray(Mm.rdist)[Mm.ridx])
            seen.add(Mm.stat)
            seen.add(Mm.exMode if not np.all(Mm.eff) else "all")
            seen.add("Pr0" if Mm.Pr == 0 else "Pr")
            if C.panelUnit == "design" and C.B > 1:
                seen.add("design unit with blocks")
            if C.M > 1:
                seen.add("two models")
        Cm = search_model(*setup(case, "mnl"))
        for Mm, was in zip(Cm.model, C.model):
            if was.type == "rppanel":
                seen.add("mnl surrogate %s" % Mm.stat)
                if np.any(np.asarray(Mm.rdist) == 2):
                    seen.add("mnl surrogate keeps the lognormal mark")
    want = {"units1", "units2", "rdist1", "rdist2", "rdist3", "rdist4", "fixed", "mean", "midmean", "all", "known", "nuisance",
            "Pr0", "Pr", "design unit with blocks", "two models", "mnl surrogate fixed", "mnl surrogate mean",
            "mnl surrogate midmean", "mnl surrogate keeps the lognormal mark"}
    assert want <= seen, want - seen


def test_spread_to_sd():
    assert np.allclose(SPREAD_TO_SD, [1, 1, 1 / np.sqrt(3), 1 / np.sqrt(6)], rtol=1e-16)
    # the standard deviation of a uniform draw on (-1, 1) and of a symmetric triangular one
    u = (np.arange(200000) + 0.5) / 200000
    assert abs(np.std(2 * u - 1) - SPREAD_TO_SD[2]) < 1e-6
    tri = np.where(u < 0.5, np.sqrt(2 * u) - 1, 1 - np.sqrt(2 * (1 - u)))
    assert abs(np.std(tri) - SPREAD_TO_SD[3]) < 1e-5


# ---------------------------------------------------------------------------- draws
def assert_draws(Cs, Cd, DR, dr, rtol=1e-10):
    """The draws of all models and the completed surrogates against dd_draws."""
    worst = 0.0
    for m, (Mm, d) in enumerate(zip(Cd.model, DR)):
        q = dr["models"][m]
        assert d.R == q["R"]
        B = l1.coefficients(q["B"], Mm.P)
        assert d.B.shape == B.shape and ref.close(d.B, B, rtol=rtol), ref.explain(d.B, B)
        worst = max(worst, float(np.max(np.abs(d.B - B) / np.maximum(np.abs(B), 1e-300), initial=0.0)))
        Sg = ref.arr(q["Sg"])
        if Mm.lap is not None:
            assert Sg.size == 0 and d.Sg is None                    # MATLAB: Sg = []
            assert d.eta is None and d.Beta is None and d.etaSim is None and d.zIS is None
            assert d.R == Mm.lap.nOut * 2 * int(np.ceil(Mm.lap.nIn / 2))
        elif Mm.Pr == 0:
            assert Sg.size == 0 and (d.Sg is None or d.Sg.size == 0)
        else:
            assert ref.close(d.Sg, Sg.reshape(Mm.Pr, -1, order="F").T, rtol=rtol)
        eta = ref.arr(q["eta"])
        if eta.size:
            assert ref.close(d.eta, eta.reshape(Mm.Pr, -1, order="F").T, rtol=rtol)
        else:
            assert d.eta is None or d.eta.size == 0
        assert_lap(Mm.lap, q["lap"], Mm.Pr, rtol)
        # the specification that went in still has the surrogate without its draws
        if Cs.model[m].lap is not None:
            assert Cs.model[m].lap.t is None and Cs.model[m].lap.nOut == 1 and Cs.model[m] is not Mm
    return worst


@pytest.mark.parametrize("case, surrogate, k", DRAWN)
def test_draws_with_matlab_points(case, surrogate, k):
    """With MATLAB's uniform points (Sobol and Halton) every number of the draws is MATLAB's."""
    C, o = setup(case, surrogate)
    Cs = search_model(C, o)
    dr = case["surrogates"][surrogate]["draws"][k]
    assert dr["method"] == ("sobol", "halton")[k]
    DR, Cd = draws(Cs, dr["nBayes"], dr["nRand"], dr["seed"], dr["method"], 0, points=l1.matlab_points(dr))
    assert_draws(Cs, Cd, DR, dr)
    if not any(Mm.lap is not None for Mm in Cs.model):
        assert Cd is Cs                         # nothing to complete: the same object, as before this package


@pytest.mark.parametrize("case, surrogate", PAIRS)
def test_draws_halton_from_the_seed(case, surrogate):
    """Halton points are MATLAB's number for number, so the draws follow from the seed alone."""
    C, o = setup(case, surrogate)
    Cs = search_model(C, o)
    dr = case["surrogates"][surrogate]["draws"][1]
    DR, Cd = draws(Cs, dr["nBayes"], dr["nRand"], dr["seed"], "halton", 0)
    assert_draws(Cs, Cd, DR, dr)


@pytest.mark.parametrize("case", CASES, ids=[c["id"] for c in CASES])
def test_laplace_draws_structure(case):
    """Python's own (Sobol) draws of a Laplace surrogate: antithetic pairs, the prior draw fastest, determinism."""
    C, o = setup(case, "laplace")
    Cs = search_model(C, o)
    DR, Cd = draws(Cs, o.BayesDraws, o.RandomDraws, o.Seed, o.DrawType, 0)
    DR2, Cd2 = draws(Cs, o.BayesDraws, o.RandomDraws, o.Seed, o.DrawType, 0)
    for m, (Mm, d) in enumerate(zip(Cd.model, DR)):
        if Mm.lap is None:
            continue
        lap = Mm.lap
        n_in = 2 * int(np.ceil(o.LaplaceDraws / 2))
        assert lap.nIn == o.LaplaceDraws and lap.nOutMax == o.PanelBayesDraws
        assert 1 <= lap.nOut <= min(o.BayesDraws, o.PanelBayesDraws) and d.R == lap.nOut * n_in and d.B.shape == (d.R, Mm.P)
        assert lap.t.shape == (lap.nOut, Mm.Pr) and np.all(lap.t > 0)
        assert np.array_equal(d.B, DR2[m].B) and np.array_equal(lap.t, Cd2.model[m].lap.t)
        B = d.B.reshape(n_in, lap.nOut, Mm.P)                       # [coefficient draw, prior draw, P]
        ri = np.asarray(Mm.ridx)
        fixed = np.setdiff1d(np.arange(Mm.P), ri)
        assert np.all(B[:, :, fixed] == B[:1, :, fixed])            # not random: the prior draw itself
        half = n_in // 2
        a, b = B[:half], B[half:]
        ln = np.asarray(Mm.rdist)[ri] == 2
        # antithetic pairs: symmetric about the mean (the geometric mean for a lognormal coefficient)
        mid = (a[:, :, ri[~ln]] + b[:, :, ri[~ln]]) / 2
        assert np.allclose(mid, mid[:1], rtol=1e-12, atol=1e-14)
        gm = a[:, :, ri[ln]] * b[:, :, ri[ln]]
        assert np.allclose(gm, gm[:1], rtol=1e-12)
        # the spread of the draws is that of the model: t = c * spread for every prior draw
        if lap.nOut == 1 and Mm.Pr:
            s0 = np.asarray(Mm.s0, dtype=float)[ri]
            assert np.allclose(lap.t[0], lap.c * s0, rtol=1e-15)
        # sub_draws of a Laplace surrogate (the candidate pool takes the first draws): Sg stays None
        sub = sub_draws(d, np.arange(min(3, d.R)))
        assert sub.Sg is None and sub.B.shape == (min(3, d.R), Mm.P)


def test_draws_prior_draws_are_capped():
    """A Laplace surrogate uses at most PanelBayesDraws prior draws whatever BayesDraws is, and 2 * ceil(LaplaceDraws / 2) coefficient draws."""
    case = next(c for c in CASES if c["id"] == "panel_bayes_lognormal")
    C = l1.compiled(case)
    for nb, npb, nl, want in ((128, 16, 32, (16, 32)), (128, 5, 7, (5, 8)), (3, 16, 1, (3, 2)), (1, 16, 9, (1, 10))):
        o = make_options(C.spec, Verbose=0, BayesDraws=nb, PanelBayesDraws=npb, LaplaceDraws=nl, DrawType="halton")
        DR, Cd = draws(search_model(C, o), o.BayesDraws, o.RandomDraws, o.Seed, o.DrawType, 0)
        assert (Cd.model[0].lap.nOut, DR[0].R // Cd.model[0].lap.nOut) == want


def test_mnl_surrogate_when_only_spreads_are_in_the_criterion():
    """dd_searchmodel.m, lines 40 to 43: if no mean is left in the criterion, all means enter it.

    No specification reaches this (a mean and its spread are left out together, and leaving out everything
    is an error), so there is no MATLAB number: the model is made by hand.
    """
    import dataclasses

    case = next(c for c in CASES if c["id"] == "panel_blocks_exact")
    C, o = setup(case, "mnl")
    Mm = C.model[0]
    eff = np.zeros(Mm.Pt, dtype=bool)
    eff[Mm.P:] = True
    Ch = dataclasses.replace(C, model=[dataclasses.replace(Mm, eff=eff, Peff=int(eff.sum()))])
    Ms = search_model(Ch, o).model[0]
    assert Ms.eff.shape == (Mm.P,) and Ms.eff.all() and Ms.Peff == Mm.P and Ms.Pt == Mm.P
    assert np.array_equal(Ch.model[0].eff, eff)                 # the model that went in keeps its own
