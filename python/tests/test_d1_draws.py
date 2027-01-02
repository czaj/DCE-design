"""dcedesign.draws against dd_draws: uniform points, transformations, every field of the draws (tests/reference/d1/draws.json).

What is identical to MATLAB (1e-10): everything computed from MATLAB's uniform
points; with DrawType 'halton' the points themselves, hence all draws; ``uSim``
for either draw type. What is compared statistically: scrambled Sobol points
(SciPy's scrambling is not MATLAB's), with the tolerances stated in the tests.
"""
import importlib
from types import SimpleNamespace

import numpy as np
import pytest

import d1_helpers as h
import reference as ref
from dcedesign import rng
from dcedesign.betas import betas
from dcedesign.compile import compile_spec
from dcedesign.draws import POOL, Draws, _points, draws, draws_from_matlab, from_prior, standardise, sub_draws, uniform_points
from dcedesign.info import designinfo
from dcedesign.options import make_options
from dcedesign.regressors import to_levels

pytestmark = pytest.mark.skipif(not h.have_d1(), reason="tests/reference/d1 is missing: run dce_dev_reference('Only', '^d1_draws$') in MATLAB")

REFD = h.d1("draws") if h.have_d1() else {"points": [], "sets": [], "compiled": []}
SETS = {s["id"]: s for s in REFD["sets"]}
FIELDS = ("B", "Sg", "eta", "etaSim", "uSim", "Beta", "dmu", "dsig")


def check_fields(d: Draws, w, fields=FIELDS, rtol=1e-10):
    """Every array of d equals MATLAB's (w, already in the Python layout): the same shape, element by element."""
    assert d.R == w.R
    for f in fields:
        a, b = getattr(d, f), getattr(w, f)
        if b is None:
            assert a is None, f
        else:
            assert a is not None and a.shape == b.shape, (f, None if a is None else a.shape, b.shape)
            assert h.same(a, b, rtol=rtol), (f, h.worst(a, b))


# ------------------------------------------------------------------------------------------------ uniform points
@pytest.mark.parametrize("q", [q for q in REFD["points"] if q["method"] == "halton" or q["d"] > 1111],
                         ids=lambda q: "%s_n%d_d%d" % (q["method"], q["n"], q["d"]))
def test_halton_points_are_matlabs(q):
    """MATLAB's Halton points, number for number; also where 'sobol' is asked with more than 1111 dimensions."""
    u = uniform_points(q["n"], q["d"], int(q["seed"]), q["method"])
    w = ref.arr(q["u"])
    assert u.shape == w.shape
    assert np.max(np.abs(u - w)) <= 1e-15, np.max(np.abs(u - w))


SOBOL = [q for q in REFD["points"] if q["method"] == "sobol" and q["d"] <= 1111]


@pytest.mark.parametrize("q", SOBOL, ids=lambda q: "n%d_d%d" % (q["n"], q["d"]))
def test_sobol_points_are_of_matlabs_kind(q):
    """Scrambled Sobol points of SciPy and of MATLAB: other numbers, the same properties.

    n a power of two: every dimension has exactly one point in each of n equal
    intervals (no tolerance). Any n: mean within 2/n of 1/2, variance within
    6%/sqrt(n/100) of 1/12, correlation between two dimensions at most
    1.5/sqrt(n) (a random sample has a standard error of 1/sqrt(n)).
    """
    n, d = q["n"], q["d"]
    w = ref.arr(q["u"])
    for seed in (int(q["seed"]), 1, 2, 3):
        u = uniform_points(n, d, seed, "sobol", rng.stream(seed, rng.PRIOR))
        for name, x in (("python", u), ("matlab", w)):
            assert x.shape == (n, d) and x.min() >= 1e-10 and x.max() <= 1 - 1e-10
            if n & (n - 1) == 0:
                assert h.strata_ok(x), name
            assert np.max(np.abs(x.mean(axis=0) - 0.5)) <= 2 / n, (name, x.mean(axis=0))
            assert np.max(np.abs(x.var(axis=0) * 12 - 1)) <= 0.06 / np.sqrt(n / 100), (name, x.var(axis=0) * 12)
            if d > 1:
                cr = np.corrcoef(x, rowvar=False)
                assert np.max(np.abs(cr - np.eye(d))) <= 1.5 / np.sqrt(n), (name, cr)


def test_uniform_points_edge_cases():
    assert uniform_points(5, 0, 1, "sobol").shape == (5, 0)
    assert uniform_points(0, 3, 1, "halton").shape == (0, 3)
    a = uniform_points(100, 3, 4, "Sobol")            # MATLAB compares the method without regard to case
    assert np.array_equal(a, uniform_points(100, 3, 4, "sobol"))
    assert not np.array_equal(a, uniform_points(100, 3, 5, "sobol"))
    assert np.array_equal(uniform_points(10, 2, 4, "anything else"), uniform_points(10, 2, 4, "halton"))
    # the first points of a longer sequence are the shorter sequence, as with MATLAB's net
    assert np.array_equal(uniform_points(64, 3, 4, "sobol"), uniform_points(128, 3, 4, "sobol")[:64])


def test_points_stay_inside_the_unit_interval(monkeypatch):
    """A Sobol point at 0 or 1 is moved to 1e-10 or 1 - 1e-10, as in MATLAB: the normal quantile stays finite."""
    module = importlib.import_module("dcedesign.draws")
    edge = np.array([[0.0, 1.0], [0.5, 1e-12], [1 - 1e-12, 0.25]])
    monkeypatch.setattr(module, "_sobol", lambda d, gen: SimpleNamespace(random=lambda n: edge[:n].copy()))
    u = uniform_points(3, 2, 1, "sobol")
    assert np.array_equal(u, [[1e-10, 1 - 1e-10], [0.5, 1e-10], [1 - 1e-10, 0.25]])
    assert np.all(np.isfinite(from_prior(u, 1, 0.0, 1.0))) and abs(from_prior(u, 1, 0.0, 1.0)).max() < 6.4


def test_moments_of_many_prior_draws():
    """The check of dce_selftest.m (lines 246 to 258) with its tolerances: 4096 Sobol draws of N(-0.02, 0.005) and U(0.1, 0.5)."""
    Mm = h.model_of({"type": "mnl", "stat": "mean", "P": 3, "Pr": 0, **{f: {"size": [3, 1], "data": v} for f, v in (
        ("b0", [-0.02, 0.7, 0.3]), ("bdist", [1, 0, 2]), ("ba", [-0.02, 0.7, 0.1]), ("bb", [0.005, 0, 0.5]), ("rdist", [0, 0, 0]),
        ("rsign", [1, 1, 1]), ("s0", [0, 0, 0]), ("sdist", [0, 0, 0]), ("sa", [0, 0, 0]), ("sb", [0, 0, 0]))}, "ridx": {"size": [1, 0], "data": []}})
    C = SimpleNamespace(M=1, S=4, model=[Mm])
    for seed in (1, 2, 3, 4, 5):
        B = draws(C, 4096, 1, seed, "sobol")[0][0].B
        assert B.shape == (4096, 3) and np.all(B[:, 1] == 0.7)
        assert abs(B[:, 0].mean() + 0.02) < 2e-5 and abs(B[:, 0].std(ddof=1) - 0.005) < 5e-5
        assert abs(B[:, 2].mean() - 0.3) < 1e-4 and B[:, 2].min() > 0.1 and B[:, 2].max() < 0.5
        assert np.array_equal(B, draws(C, 4096, 1, seed, "sobol")[0][0].B)


# ------------------------------------------------------------------------------------------------ transformations
def matlab_points(s):
    """The uniform points MATLAB used for the set s, as the ``points`` argument of draws."""
    def points(n, d, purpose, m):
        w = s["draws"][m]
        u = ref.arr(w[{rng.PRIOR: "uPrior", rng.COEF: "uEta", rng.RESPONDENTS: "uRespondents"}[purpose]]).astype(float)
        assert u.shape == (n, d), (u.shape, n, d)
        return u
    return points


@pytest.mark.parametrize("sid", list(SETS))
def test_draws_from_matlabs_uniform_points(sid):
    """Fed MATLAB's uniform points, every field of the draws equals MATLAB's (Sobol and Halton alike)."""
    s = SETS[sid]
    C = h.compiled_of(s)
    DR, C2 = draws(C, ref.vec(s["nBayes"]), s["nRand"], int(s["seed"]), s["method"], s["nSim"], s["nIS"], points=matlab_points(s))
    assert C2 is C and len(DR) == C.M
    for m, Mm in enumerate(C.model):
        w = h.matlab_draws(s["draws"][m])
        check_fields(DR[m], w)
        assert DR[m].nIS == w.nIS and DR[m].fill is False and w.fill is False
        zsize = [int(v) for v in ref.vec(s["draws"][m]["zISsize"])]
        if zsize[0] > 0 and len(zsize) == 3:
            assert DR[m].zIS.shape == (zsize[2], zsize[1], zsize[0]) == (2, POOL, Mm.Pr)
        else:
            assert DR[m].zIS is None


@pytest.mark.parametrize("sid", [k for k in SETS if k.endswith("halton")])
def test_halton_draws_are_matlabs(sid):
    """DrawType 'halton': from the seed alone, all draws are MATLAB's (prior draws, eta, etaSim, uSim, Beta)."""
    s = SETS[sid]
    C = h.compiled_of(s)
    DR, _ = draws(C, ref.vec(s["nBayes"]), s["nRand"], int(s["seed"]), "halton", s["nSim"], s["nIS"])
    for m in range(C.M):
        w = h.matlab_draws(s["draws"][m])
        check_fields(DR[m], w)
        assert DR[m].nIS == w.nIS


@pytest.mark.parametrize("sid", [k for k in SETS if k.endswith("sobol")])
def test_sobol_draws_structure(sid):
    """DrawType 'sobol': the same shapes, the same fixed entries, the same uSim; the Sobol points are SciPy's own."""
    s = SETS[sid]
    C = h.compiled_of(s)
    DR, _ = draws(C, ref.vec(s["nBayes"]), s["nRand"], int(s["seed"]), "sobol", s["nSim"], s["nIS"])
    for m, Mm in enumerate(C.model):
        w = h.matlab_draws(s["draws"][m])
        d = DR[m]
        assert d.R == w.R and d.nIS == w.nIS
        for f in FIELDS:
            a, b = getattr(d, f), getattr(w, f)
            assert (a is None) == (b is None) and (a is None or a.shape == b.shape), f
        if w.uSim is not None:
            assert np.array_equal(d.uSim, w.uSim)            # the Mersenne Twister with MATLAB's seed
        fixed = Mm.bdist == 0
        assert np.array_equal(d.B[:, fixed], w.B[:, fixed])
        if Mm.stat == "fixed":
            assert np.array_equal(d.B, w.B) and np.array_equal(d.Sg, w.Sg)
        else:
            sfix = Mm.sdist[Mm.ridx] == 0
            assert np.array_equal(d.Sg[:, sfix], w.Sg[:, sfix])
            # the draws of every prior lie where MATLAB's lie: uniform inside its bounds, spreads above the floor
            for p in np.flatnonzero(Mm.bdist == 2):
                assert d.B[:, p].min() > Mm.ba[p] and d.B[:, p].max() < Mm.bb[p]
            assert np.all(d.Sg >= 1e-8 * Mm.s0[Mm.ridx] - 0) and np.all(w.Sg >= 1e-8 * Mm.s0[Mm.ridx])
        if d.eta is not None and Mm.Pr:
            # every column follows its own distribution: mapped back, the points are spread like uniform points
            for x in (h.cdf_of_eta(d.eta, Mm), h.cdf_of_eta(w.eta, Mm)):
                n = x.shape[0]
                assert x.min() > 0 and x.max() < 1
                if n & (n - 1) == 0:
                    assert h.strata_ok(x)
                else:
                    assert np.max(np.abs(x.mean(axis=0) - 0.5)) <= 2 / n


def test_spread_floor():
    """A normal prior on a spread gives draws below zero; they are set to 1e-8 times the prior mean (dd_draws.m, line 50)."""
    s = SETS["rp_halton"]
    C = h.compiled_of(s)
    Mm = C.model[0]
    DR, _ = draws(C, 8, 4, int(s["seed"]), "halton")
    p = int(np.flatnonzero(Mm.sdist == 1)[0])
    i = int(np.flatnonzero(Mm.ridx == p)[0])
    floored = DR[0].Sg[:, i] == 1e-8 * Mm.s0[p]
    w = h.matlab_draws(s["draws"][0])
    assert floored.any() and np.array_equal(floored, w.Sg[:, i] == 1e-8 * Mm.s0[p])


def test_transformations_directly():
    u = np.array([1e-10, 0.001, 0.25, 0.5, 0.75, 0.999, 1 - 1e-10])
    z = from_prior(u, 1, 0.0, 1.0)
    assert np.allclose(z[[2, 3, 4]], [-0.6744897501960817, 0.0, 0.6744897501960817], atol=1e-15)
    assert abs(z[0] + 6.361340902404056) < 1e-9 and np.all(np.diff(z) > 0)
    assert np.allclose(from_prior(u, 1, 2.0, 0.5), 2 + 0.5 * z, rtol=1e-15)
    assert np.array_equal(from_prior(u, 2, -1.0, 3.0), -1 + 4 * u)
    Mm = SimpleNamespace(Pr=4, ridx=np.array([0, 2, 3, 5]), rdist=np.array([1, 0, 2, 3, 0, 4]))
    eta = standardise(np.tile(u[:, None], (1, 4)), Mm)
    assert np.allclose(eta[:, 0], z, rtol=1e-15) and np.array_equal(eta[:, 0], eta[:, 1])
    assert np.array_equal(eta[:, 2], 2 * u - 1)
    t = eta[:, 3]
    assert np.allclose(t, -t[::-1], atol=1e-9) and t[3] == 0 and abs(t[2] - (np.sqrt(0.5) - 1)) < 1e-16 and np.all(np.abs(t) < 1)
    assert np.allclose(h.cdf_of_eta(eta, Mm), np.tile(u[:, None], (1, 4)), atol=1e-12)


# ------------------------------------------------------------------------------------------------ compiled models of the corpus
@pytest.mark.parametrize("w", REFD["compiled"], ids=lambda w: w["id"])
def test_halton_draws_of_corpus_models(w):
    """The models of the corpus (compiled specifications): with 'halton' all draws are MATLAB's."""
    c = ref.case(w["id"])
    d = next(q for q in c["designs"] if q["tag"] == w["tag"])
    C = compile_spec(d["result"]["spec"], True)
    DR, _ = draws(C, w["nBayes"], w["nRand"], w["seed"], w["method"], w["nSim"], w["nIS"])
    wd = w["draws"] if isinstance(w["draws"], list) else [w["draws"]]
    assert len(wd) == C.M
    for m, Mm in enumerate(C.model):
        check_fields(DR[m], h.matlab_draws(wd[m]), fields=("B", "Sg", "eta", "etaSim", "uSim"))
        # the layout is that of draws_from_matlab, through which the mixed logit tests receive MATLAB's draws
        imported = draws_from_matlab({k: (ref.arr(v) if ref.is_arr(v) else v) for k, v in wd[m].items()}, Mm)
        for f in FIELDS:
            a, b = getattr(DR[m], f), getattr(imported, f)
            assert (a is None and b is None) or (a.shape == b.shape and h.same(a, b)), f
        assert DR[m].nIS == 0 and DR[m].fill is False
        if Mm.type != "mnl":
            parts = [betas(Mm, DR[m].B[r], DR[m].Sg[r], DR[m].eta) for r in range(DR[m].R)]
            for k, f in enumerate(("Beta", "dmu", "dsig")):
                assert np.array_equal(getattr(DR[m], f), np.stack([q[k] for q in parts]))
            assert DR[m].Beta.shape == (DR[m].R, w["nRand"], Mm.P) and DR[m].dsig.shape == (DR[m].R, w["nRand"], Mm.Pr)


# ------------------------------------------------------------------------------------------------ pools, counts, subsets
def test_importance_draws_per_sequence():
    """nIS of the draws from the option value: max(8, 2*floor(nIS/4)), and 0 without importance sampling."""
    q = REFD["nIS"]
    Mm = h.model_of({"type": "rppanel", "stat": "fixed", "P": 1, "Pr": 1, **{f: {"size": [1, 1], "data": v} for f, v in (
        ("b0", 0.5), ("bdist", 0), ("ba", 0.5), ("bb", 0), ("rdist", 1), ("rsign", 1), ("s0", 0.4), ("sdist", 0), ("sa", 0.4), ("sb", 0), ("ridx", 1))}})
    C = SimpleNamespace(M=1, S=2, model=[Mm])
    for opt, want in zip(ref.vec(q["option"]), ref.vec(q["nIS"])):
        d = draws(C, 1, 2, 1, "halton", 0, int(opt))[0][0]
        assert d.nIS == int(want)
        assert (d.zIS is None) == (opt == 0)


def test_importance_pools():
    """Two pools of independent standard normal numbers, [2, 2^17, Pr]; the same for either draw type."""
    s = SETS["two_models_sobol"]
    C = h.compiled_of(s)
    a = draws(C, 4, 8, 7, "sobol", 10, 32)[0][1]
    b = draws(C, 4, 8, 7, "halton", 10, 32)[0][1]
    z = a.zIS
    assert z.shape == (2, POOL, C.model[1].Pr) and np.array_equal(z, b.zIS)
    n = POOL
    # 2 * 131072 numbers per coefficient: standard errors 1/sqrt(n) of a mean, 1/sqrt(2n) of a standard deviation; 5 of them
    assert np.max(np.abs(z.mean(axis=1))) < 5 / np.sqrt(n) and np.max(np.abs(z.std(axis=1) - 1)) < 5 / np.sqrt(2 * n)
    cr = np.corrcoef(z.transpose(0, 2, 1).reshape(-1, n))
    assert np.max(np.abs(cr - np.eye(cr.shape[0]))) < 5 / np.sqrt(n)
    assert abs(np.mean(z ** 4) - 3) < 0.05                    # normal, not uniform or antithetic
    # MATLAB's pools have the same size and the same moments
    w = s["draws"][1]
    assert [int(v) for v in ref.vec(w["zISsize"])] == [C.model[1].Pr, POOL, 2]
    assert np.max(np.abs(ref.arr(w["zISmean"]))) < 5 / np.sqrt(n) and np.max(np.abs(ref.arr(w["zISstd"]) - 1)) < 5 / np.sqrt(2 * n)
    # another seed and another model give other pools
    assert not np.array_equal(z, draws(C, 4, 8, 8, "sobol", 10, 32)[0][1].zIS)


def test_subset_of_prior_draws():
    """Information of a subset of the prior draws (subDraws in dd_designinfo) with MATLAB's Halton draws."""
    q = REFD["subset"]
    c = ref.case(q["id"])
    d = next(x for x in c["designs"] if x["tag"] == q["tag"])
    C = compile_spec(d["result"]["spec"], True)
    Mm = C.model[0]
    o = make_options(C.spec, Verbose=0)
    D = to_levels(C, ref.arr(d["values"]), "The design")
    DR, _ = draws(C, q["nBayes"], 1, q["seed"], q["method"])
    assert h.same(DR[0].B, ref.arr(q["B"]).T)
    rsub = ref.idx(q["rsub"])
    It, how, pdg = designinfo(C, 0, D, None, DR[0], o, rsub)
    want = ref.pages_first(ref.arr(q["information"]), 2)
    assert It.shape == want.shape == (1, rsub.size, Mm.Pt, Mm.Pt)
    assert ref.close(It, want, rtol=1e-12), ref.explain(It, want)
    full, _, _ = designinfo(C, 0, D, None, DR[0], o)
    assert ref.close(full, ref.pages_first(ref.arr(q["informationAll"]), 2), rtol=1e-12)
    assert np.array_equal(It, full[:, rsub])


def test_sub_draws_fields():
    s = SETS["two_models_halton"]
    C = h.compiled_of(s)
    DR, _ = draws(C, [8, 4], 16, 7, "halton", 30, 32)
    rsub = [3, 0, 2]
    for d in DR:
        q = sub_draws(d, rsub)
        assert q.R == 3 and np.array_equal(q.B, d.B[rsub]) and np.array_equal(q.Sg, d.Sg[rsub])
        for f in ("Beta", "dmu", "dsig"):
            assert (getattr(q, f) is None and getattr(d, f) is None) or np.array_equal(getattr(q, f), getattr(d, f)[rsub])
        for f in ("eta", "etaSim", "uSim", "zIS"):
            assert getattr(q, f) is getattr(d, f)
        assert q.nIS == d.nIS and q.fill == d.fill and d.R != 3     # the original is not changed
    one = sub_draws(DR[0], np.arange(DR[0].R))
    assert one.R == DR[0].R and np.array_equal(one.B, DR[0].B)


# ------------------------------------------------------------------------------------------------ determinism
@pytest.mark.parametrize("method", ["sobol", "halton"])
def test_draws_do_not_depend_on_the_order_of_work(method):
    """Same seed, same draws, whatever was drawn before; a model's draws depend on its number, not on the other models."""
    s = SETS["two_models_sobol"]
    C = h.compiled_of(s)
    a, _ = draws(C, [8, 4], 16, 7, method, 30, 32)
    draws(C, 5, 3, 99, method, 7, 0)                                 # other work in between
    np.random.seed(123)
    b, _ = draws(C, [8, 4], 16, 7, method, 30, 32)
    other = SimpleNamespace(M=2, S=C.S, model=[SETS["rp_sobol"] and h.compiled_of(SETS["rp_sobol"]).model[0], C.model[1]])
    c, _ = draws(other, [2, 4], 16, 7, method, 30, 32)
    for f in FIELDS + ("zIS",):
        for m in range(2):
            x, y = getattr(a[m], f), getattr(b[m], f)
            assert (x is None and y is None) or np.array_equal(x, y), f
        assert np.array_equal(getattr(a[1], f), getattr(c[1], f)), f
    # the numbers of draws of one stream do not move another stream
    e, _ = draws(C, [8, 4], 5, 7, method, 11, 0)
    assert np.array_equal(e[1].B, a[1].B) and np.array_equal(e[1].Sg, a[1].Sg)
    assert np.array_equal(e[1].eta, a[1].eta[:5]) and np.array_equal(e[1].etaSim, a[1].etaSim[:11])
    # another seed, other draws; the same model in another position, other draws
    f2, _ = draws(C, [8, 4], 16, 8, method, 30, 32)
    assert not np.array_equal(f2[1].B, a[1].B) and not np.array_equal(f2[1].eta, a[1].eta) and not np.array_equal(f2[1].uSim, a[1].uSim)
    sw = SimpleNamespace(M=2, S=C.S, model=[C.model[1], C.model[0]])
    g, _ = draws(sw, [4, 8], 16, 7, method, 30, 32)
    assert not np.array_equal(g[0].B, a[1].B) and not np.array_equal(g[0].eta, a[1].eta)


def test_streams_of_a_model_differ():
    """Coefficient draws and simulated respondents are different scramblings (Sobol): no point is shared.

    They are not independent point by point, in MATLAB as little as here: two
    scramblings of the Sobol sequence keep the leading binary digit of every
    point up to a flip, so point i of one set is correlated with point i of
    the other (0.55 to 0.95 in absolute value in both languages). The toolbox
    never pairs draws of two streams by their number, it crosses them.
    """
    s = SETS["two_models_sobol"]
    C = h.compiled_of(s)
    Mm = C.model[1]
    d = draws(C, 64, 64, 7, "sobol", 64, 0)[0][1]
    u1 = h.cdf_of_eta(d.eta, Mm)
    u2 = h.cdf_of_eta(d.etaSim, Mm)
    assert h.strata_ok(u1) and h.strata_ok(u2)
    assert not np.any(np.isclose(u1, u2, rtol=0, atol=1e-6))
    # every purpose and every model has a stream of its own
    f = _points(7, "sobol")
    sets = [f(64, 3, purpose, m) for purpose in (rng.PRIOR, rng.COEF, rng.RESPONDENTS) for m in (0, 1)]
    for i, a in enumerate(sets):
        assert h.strata_ok(a)
        for b in sets[:i]:
            assert not np.any(np.isclose(a, b, rtol=0, atol=1e-6))
    g = _points(7, "halton")
    sets = [g(64, 3, purpose, m) for purpose in (rng.PRIOR, rng.COEF, rng.RESPONDENTS) for m in (0, 1)]
    assert all(not np.array_equal(a, b) for i, a in enumerate(sets) for b in sets[:i])


def test_defaults_and_scalars():
    s = SETS["rp_sobol"]
    C = h.compiled_of(s)
    a, _ = draws(C, 8, 16, 2)                                        # method 'sobol', no respondents, no pools
    b, _ = draws(C, np.array([8]), 16, 2, None, 0, 0)
    two = SimpleNamespace(M=2, S=C.S, model=[C.model[0], C.model[0]])
    assert [d.R for d in draws(two, [4], 2, 2)[0]] == [4, 4] and [d.R for d in draws(two, [4, 2], 2, 2)[0]] == [4, 2]
    c, _ = draws(C, [8], 16, 2, "SOBOL")
    assert a[0].etaSim is None and a[0].uSim is None and a[0].zIS is None and a[0].nIS == 0 and a[0].fill is False
    for f in FIELDS:
        x = getattr(a[0], f)
        assert (x is None and getattr(b[0], f) is None) or (np.array_equal(x, getattr(b[0], f)) and np.array_equal(x, getattr(c[0], f)))
    assert a[0].B.shape == (8, 6) and a[0].Sg.shape == (8, 5) and a[0].eta.shape == (16, 5)
    assert a[0].Beta.shape == (8, 16, 6) and a[0].dmu.shape == (8, 16, 6) and a[0].dsig.shape == (8, 16, 5)


def test_laplace_part():
    """The draws of a Laplace surrogate (work package M3-L1; against MATLAB: tests/test_l1_model.py)."""
    from dcedesign.laplace import Lap

    s = SETS["rp_halton"]
    C = h.compiled_of(s)
    C.model[0].type = "mnl"
    C.model[0].lap = Lap(units=1, c=np.ones(5), t=None, nOut=1, nIn=8, nOutMax=2)
    DR, Cd = draws(C, 8, 4, 1, "halton")
    lap = Cd.model[0].lap
    assert Cd is not C and C.model[0].lap.t is None             # the surrogate is completed in a copy
    assert lap.nOut == DR[0].R // 8 <= 2 and lap.t.shape == (lap.nOut, 5)
    assert DR[0].B.shape == (lap.nOut * 8, C.model[0].P) and DR[0].Sg is None and DR[0].eta is None
