"""dcedesign.draws against the ``draws`` blocks of the case files: the draws dd_measures used for the reference designs.

The case files were written with DrawType 'sobol' (one with 'halton'). Python
makes the same sets of draws from the same options; compared are the
structure (fields, shapes, layout), what does not depend on the Sobol points
(fixed entries, ``uSim``) to the last digit, the Halton case to 1e-10, and the
Sobol draws statistically, against MATLAB's draws in the file.
"""
import copy
from types import SimpleNamespace

import numpy as np
import pytest

import d1_helpers as h
import reference as ref
from dcedesign.compile import compile_spec
from dcedesign.draws import draws
from dcedesign.evaluate import _evaluate
from dcedesign.options import make_options

pytestmark = pytest.mark.skipif(not ref.have_reference(), reason="tests/reference is missing: run dce_dev_reference in MATLAB")

ITEMS = [(cid, i) for cid in ref.case_ids() for i, d in enumerate(ref.case(cid).get("designs", [])) if "draws" in d]
IDS = [c for c, _ in ITEMS]


def unpack(x):
    return {k: (ref.arr(v) if ref.is_arr(v) else v) for k, v in x.items()}


def measures_draws(C, o):
    """The two sets of draws of dd_measures (lines 11 to 34): at the prior means and over the prior distribution."""
    nIS = o.EvalPanelDraws * (o.PanelIntegration == "importance")
    nB = [o.EvalBayesDraws] * C.M
    for m, Mm in enumerate(C.model):
        if Mm.type == "rppanel":
            nB[m] = min(nB[m], o.PanelBayesDraws)
        elif Mm.type == "rp":
            nB[m] = min(nB[m], 4 * o.PanelBayesDraws)
    nSim = o.EvalPanelRespondents
    if any(nB[m] > 1 and C.model[m].type == "rppanel" for m in range(C.M)):
        nSim = max(min(nSim, 2000), int(np.ceil(nSim / o.PanelBayesDraws)))
    Cf = copy.copy(C)
    Cf.model = [copy.copy(Mm) for Mm in C.model]
    for Mm in Cf.model:
        Mm.stat = "fixed"
    DRf, _ = draws(Cf, 1, o.EvalRandomDraws, o.Seed + 1, o.DrawType, o.EvalPanelRespondents, nIS)
    DRe, _ = draws(C, nB, o.EvalRandomDraws, o.Seed + 1, o.DrawType, nSim, nIS)
    return DRf, DRe, nB, nSim, nIS


def setup(cid, i):
    c = ref.case(cid)
    d = c["designs"][i]
    C = compile_spec(d["result"]["spec"], True)
    opts = dict(c.get("evaluate") or {})
    opts["Verbose"] = 0
    o = make_options(C.spec, **opts)
    return c, d, C, o


@pytest.mark.parametrize("cid, i", ITEMS, ids=IDS)
def test_structure_and_exact_parts(cid, i):
    """Fields, shapes and layout of both sets of draws; fixed entries and uSim equal MATLAB's; the Halton case in full."""
    c, d, C, o = setup(cid, i)
    w = d["draws"]
    DRf, DRe, nB, nSim, nIS = measures_draws(C, o)
    assert o.Seed + 1 == w["seed"] and o.DrawType == w["DrawType"] and nIS == w["nIS"] and nSim == w["nSim"]
    assert nB == [int(v) for v in ref.vec(w["nB"])]
    for key, DR in (("fixed", DRf), ("bayes", DRe)):
        for m, Mm in enumerate(C.model):
            q = w[key][m]
            if not isinstance(q, dict):
                continue                                    # no simulation for this model, or (bayes) priors summarised at their means
            q = unpack(q)
            dm = DR[m]
            assert dm.R == int(q["R"]) and dm.nIS == int(q["nIS"]) and dm.fill is False
            B = np.asarray(q["B"], dtype=float).reshape(Mm.P, dm.R, order="F").T
            Sg = np.asarray(q["Sg"], dtype=float).reshape(Mm.Pr, dm.R, order="F").T
            assert dm.B.shape == B.shape and dm.Sg.shape == Sg.shape
            fixed = Mm.bdist == 0
            assert np.array_equal(dm.B[:, fixed], B[:, fixed])
            sfix = Mm.sdist[Mm.ridx] == 0
            assert np.array_equal(dm.Sg[:, sfix], Sg[:, sfix])
            if key == "fixed":
                assert np.array_equal(dm.B, B) and np.array_equal(dm.Sg, Sg)
            if Mm.type == "mnl":
                assert dm.eta is None and dm.Beta is None and dm.etaSim is None and dm.uSim is None and dm.zIS is None
                assert np.size(q["eta"]) == 0 and np.size(q["etaSim"]) == 0 and np.size(q["uSim"]) == 0
            else:
                eta = np.asarray(q["eta"], dtype=float).T
                assert dm.eta.shape == eta.shape == (o.EvalRandomDraws, Mm.Pr)
                assert dm.Beta.shape == dm.dmu.shape == (dm.R, o.EvalRandomDraws, Mm.P)
                assert dm.dsig.shape == (dm.R, o.EvalRandomDraws, Mm.Pr)
            if Mm.type == "rppanel":
                n = o.EvalPanelRespondents if key == "fixed" else nSim
                etaSim = np.asarray(q["etaSim"], dtype=float).T
                uSim = np.asarray(q["uSim"], dtype=float)
                assert dm.etaSim.shape == etaSim.shape == (n, Mm.Pr)
                assert uSim.shape == (n, C.S) and np.array_equal(dm.uSim, uSim)       # MATLAB's uniforms, to the last digit
            elif Mm.type == "rp":
                assert dm.etaSim is None and dm.uSim is None
            if o.DrawType == "halton":
                assert h.same(dm.B, B) and h.same(dm.Sg, Sg), h.worst(dm.B, B)
                if Mm.type != "mnl":
                    assert h.same(dm.eta, eta)
    # both sets share the coefficient draws (the same seed), as in MATLAB
    for m, Mm in enumerate(C.model):
        if Mm.type != "mnl":
            assert np.array_equal(DRf[m].eta, DRe[m].eta)


@pytest.mark.parametrize("cid, i", [(c, i) for c, i in ITEMS if (ref.case(c).get("evaluate") or {}).get("DrawType", "sobol") == "sobol"],
                         ids=[c for c, i in ITEMS if (ref.case(c).get("evaluate") or {}).get("DrawType", "sobol") == "sobol"])
def test_sobol_draws_statistically(cid, i):
    """Python's Sobol draws against MATLAB's in the file, column by column.

    With n = 2^k draws every column, mapped back through its own distribution
    function, has one point in each of n equal intervals: this holds for both
    without tolerance and fails if a column had another distribution. Moments
    of the two samples (n stratified draws): a normal column, mean within 5/n
    and standard deviation within 10/n of each other, in units of its
    standard deviation; a bounded column (uniform, triangular), mean within
    1/n and standard deviation within 2/n of its range. Other n (100 simulated
    respondents, 3 prior draws): mean of the mapped points within 2/n of 1/2.
    """
    c, d, C, o = setup(cid, i)
    w = d["draws"]
    DRf, DRe, _, _, _ = measures_draws(C, o)

    def compare(x, y, cdf, normal, scale):
        n = x.shape[0]
        ux, uy = cdf(x), cdf(y)
        assert ux.min() > 0 and ux.max() < 1 and uy.min() > 0 and uy.max() < 1
        if n >= 8 and n & (n - 1) == 0:
            assert h.strata_ok(ux[:, None]) and h.strata_ok(uy[:, None])
            tm, ts = (5 / n, 10 / n) if normal else (1 / n, 2 / n)
            assert abs(x.mean() - y.mean()) <= tm * scale, (x.mean(), y.mean())
            assert abs(x.std() - y.std()) <= ts * scale, (x.std(), y.std())
        elif n >= 50:
            assert abs(ux.mean() - 0.5) <= 2 / n and abs(uy.mean() - 0.5) <= 2 / n

    for m, Mm in enumerate(C.model):
        q = w["bayes"][m]
        if isinstance(q, dict):
            q = unpack(q)
            R = DRe[m].R
            B = np.asarray(q["B"], dtype=float).reshape(Mm.P, R, order="F").T
            Sg = np.asarray(q["Sg"], dtype=float).reshape(Mm.Pr, R, order="F").T
            for p in np.flatnonzero(Mm.bdist > 0):
                a, b, dist = Mm.ba[p], Mm.bb[p], int(Mm.bdist[p])
                compare(DRe[m].B[:, p], B[:, p], lambda x: h.cdf_of_prior(x, dist, a, b), dist == 1, b if dist == 1 else b - a)
            for k, p in enumerate(Mm.ridx):
                if Mm.sdist[p] > 0 and np.all(Sg[:, k] > 1e-8 * Mm.s0[p]) and np.all(DRe[m].Sg[:, k] > 1e-8 * Mm.s0[p]):
                    a, b, dist = Mm.sa[p], Mm.sb[p], int(Mm.sdist[p])
                    compare(DRe[m].Sg[:, k], Sg[:, k], lambda x: h.cdf_of_prior(x, dist, a, b), dist == 1, b if dist == 1 else b - a)
        q = w["fixed"][m]
        if isinstance(q, dict) and Mm.type != "mnl":
            q = unpack(q)
            eta = np.asarray(q["eta"], dtype=float).T
            for k, p in enumerate(Mm.ridx):
                one = SimpleNamespace(ridx=[p], rdist=Mm.rdist)
                compare(DRf[m].eta[:, k], eta[:, k], lambda x: h.cdf_of_eta(x[:, None], one)[:, 0], Mm.rdist[p] in (1, 2), 1.0 if Mm.rdist[p] in (1, 2) else 2.0)
            if Mm.type == "rppanel":
                etaSim = np.asarray(q["etaSim"], dtype=float).T
                for k, p in enumerate(Mm.ridx):
                    one = SimpleNamespace(ridx=[p], rdist=Mm.rdist)
                    compare(DRf[m].etaSim[:, k], etaSim[:, k], lambda x: h.cdf_of_eta(x[:, None], one)[:, 0], Mm.rdist[p] in (1, 2), 1.0)


MNL = [(c, i) for c, i in ITEMS if all(q["type"] == "mnl" for q in ref.case(c)["compiled"]["model"])]


@pytest.mark.parametrize("cid, i", MNL, ids=[c for c, _ in MNL])
def test_evaluate_uses_these_draws(cid, i):
    """evaluate without imported draws makes the sets of draws compared above (so the tests above are about what evaluate uses)."""
    c, d, C, o = setup(cid, i)
    V = ref.arr(d["values"])
    y = ref.vec(d["blocks"])
    opts = dict(c.get("evaluate") or {})
    opts["Verbose"] = 0
    if y.size:
        opts["Blocks"] = y
    DRf, DRe, _, _, _ = measures_draws(C, o)
    r1 = _evaluate(c["spec"], V, dict(opts), None)
    r2 = _evaluate(c["spec"], V, dict(opts), (DRf, DRe))
    for a, b in zip(r1["models"], r2["models"]):
        assert a["Derror"] == b["Derror"] and a["Aerror"] == b["Aerror"] and a["bayes"] == b["bayes"]
    assert r1["objective"] == r2["objective"]
