"""crit.critgrad against dd_critgrad (tests/reference/s2/critgrad.json) and against numerical derivatives."""
import copy

import numpy as np
import pytest

import reference as ref
import s2_common as s2
from dcedesign import crit
from dcedesign.draws import Draws
from dcedesign.info import rowinfo
from dcedesign.regressors import X

pytestmark = pytest.mark.skipif(not s2.have(), reason="tests/reference/s2 is missing: run dce_dev_reference('Only', '^s2$') in MATLAB")
RECS = s2.records("critgrad")
IDS = ["%s-%s-m%d-R%d" % (r["id"], r["design"], r["model"], ref.arr(r["B"]).shape[1]) for r in RECS]


def scaled(G, It):
    """G in units that do not depend on the units of the attributes: G_ij * sqrt(I_ii * I_jj)."""
    d = np.sqrt(np.einsum("rjj->rj", It))
    return G * d[:, :, None] * d[:, None, :]


@pytest.mark.parametrize("rec", RECS, ids=IDS)
def test_critgrad_equals_matlab(rec):
    C = s2.compiled(rec["id"])
    assert C.hash == rec["hash"]
    Mm = copy.copy(C.model[rec["model"] - 1])
    It = ref.pages_first(ref.arr(rec["It"]), 2)[0]                 # [R, P, P], as MATLAB computed it
    for v in rec["variants"]:
        Mm.stat = v["stat"]
        G = crit.critgrad(It, Mm, v["criterion"])
        assert crit.grad_is_bound(Mm) == v["exact"]
        want = ref.arr(v["G"])
        if want.size == 0:
            assert G is None and not np.isfinite(v["f"])
            continue
        want = ref.pages_first(want, 1)
        assert G is not None and G.shape == want.shape
        # an inverse: rounding grows with the condition number of the information in scaled units (PLAN section 6)
        d = np.sqrt(np.einsum("rjj->rj", It))
        cond = max(np.linalg.cond(I / np.outer(q, q)) for I, q in zip(It, d))
        tol = max(1e-10, 50 * np.finfo(float).eps * cond)
        assert ref.close(scaled(G, It), scaled(want, It), rtol=tol), (v["criterion"], v["stat"], ref.explain(scaled(G, It), scaled(want, It)))
        # the same It with the leading axis of crit.crit
        assert np.array_equal(crit.critgrad(It[None], Mm, v["criterion"]), G)
        f = crit.crit(It[None], Mm, v["criterion"])[0][0]
        assert ref.close(f, v["f"], rtol=1e-10)


def information(rec, C, Mm):
    D = s2.levels(rec["D"])
    B = ref.arr(rec["B"])
    return rowinfo(Mm, X(Mm, D), Draws(R=B.shape[1], B=np.ascontiguousarray(B.T))).sum(axis=0), D


def variants_of(Mm):
    """The model as it is, and with its first parameter left out as a nuisance and as a known parameter."""
    out = [("as compiled", Mm)]
    if Mm.eff.all() and Mm.Pt > 2:
        for mode in ("nuisance", "known"):
            M2 = copy.copy(Mm)
            M2.eff = Mm.eff.copy()
            M2.eff[0] = False
            M2.Peff = int(M2.eff.sum())
            M2.exMode = mode
            out.append((mode, M2))
    return out


@pytest.mark.parametrize("rec", [r for r in RECS if r["design"] != "singular" and r["id"] != "units"],
                         ids=[i for i, r in zip(IDS, RECS) if r["design"] != "singular" and r["id"] != "units"])
def test_critgrad_is_the_derivative(rec):
    """Numerical derivative of crit.crit along random symmetric directions (not for the median, which has kinks)."""
    C = s2.compiled(rec["id"])
    rng = np.random.default_rng(5)
    for name, Mm in variants_of(copy.copy(C.model[rec["model"] - 1])):
        It, _ = information(rec, C, Mm)
        R, P = It.shape[0], It.shape[-1]
        d = np.sqrt(np.einsum("rjj->rj", It))
        # a step that is small against the smallest eigenvalue: the random designs are close to singular
        h = 1e-4 * min(np.linalg.eigvalsh(I / np.outer(q, q))[0] for I, q in zip(It, d))
        for criterion in ("d", "a"):
            for stat in (("mean",) if R == 1 else ("mean", "midmean")):
                Mm.stat = stat
                G = crit.critgrad(It, Mm, criterion)
                assert G is not None
                f0 = crit.crit(It[None], Mm, criterion)[0][0]
                for _ in range(3):
                    E = rng.standard_normal((R, P, P))
                    E = (E + E.transpose(0, 2, 1)) * d[:, :, None] * d[:, None, :]      # in the units of the information
                    f = [crit.crit((It + q * h * E)[None], Mm, criterion)[0][0] for q in (-2, -1, 1, 2)]
                    num = (8 * (f[2] - f[1]) - (f[3] - f[0])) / (12 * h)        # five-point rule
                    ana = float((G * E).sum())
                    assert abs(num - ana) <= 2e-6 * max(abs(ana), f0), (name, criterion, stat, num, ana)


@pytest.mark.parametrize("rec", [r for r in RECS if r["design"] == "initial" and r["id"] != "units"],
                         ids=[i for i, r in zip(IDS, RECS) if r["design"] == "initial" and r["id"] != "units"])
def test_first_order_value_is_a_lower_bound(rec):
    """For a mean over the draws the criterion is convex in the information: f(I + dI) >= f(I) + <G, dI>."""
    C = s2.compiled(rec["id"])
    rng = np.random.default_rng(7)
    for name, Mm in variants_of(copy.copy(C.model[rec["model"] - 1])):
        Mm.stat = "mean"
        It, D = information(rec, C, Mm)
        B = ref.arr(rec["B"])
        dr = Draws(R=B.shape[1], B=np.ascontiguousarray(B.T))
        for criterion in ("d", "a"):
            G = crit.critgrad(It, Mm, criterion)
            f0 = crit.crit(It[None], Mm, criterion)[0][0]
            for _ in range(20):                         # exchanges of two levels within a column
                k = int(rng.integers(C.K))
                a, b = rng.choice(C.S, 2, replace=False)
                D2 = D.copy()
                D2[a, k], D2[b, k] = D[b, k], D[a, k]
                It2 = rowinfo(Mm, X(Mm, D2), dr).sum(axis=0)
                f2 = crit.crit(It2[None], Mm, criterion)[0][0]
                bound = f0 + float((G * (It2 - It)).sum())
                assert f2 >= bound - 1e-9 * f0, (name, criterion, f2, bound)


def test_not_identified_gives_none():
    rec = next(r for r in RECS if r["design"] == "singular")
    Mm = s2.compiled(rec["id"]).model[rec["model"] - 1]
    It = ref.pages_first(ref.arr(rec["It"]), 2)[0]
    assert crit.critgrad(It, Mm, "d") is None and crit.critgrad(It, Mm, "a") is None


def test_logdet_fast_equals_logdet():
    """The Cholesky route gives the numbers and the decisions of the elimination, also for singular pages and with units."""
    rng = np.random.default_rng(3)
    for P in (1, 3, 6, 12):
        Z = rng.standard_normal((40, P + 2, P))
        A = np.einsum("nip,niq->npq", Z, Z)
        A[5] = 0                                        # no information at all
        if P > 1:
            A[7][:, -1] = A[7][:, 0]
            A[7][-1, :] = A[7][0, :]                    # two identical parameters
            A[9][0, 0] = -1.0                           # not positive definite
        for s in (None, np.ones(P), 10.0 ** rng.integers(-3, 6, P)):
            B = A if s is None else A * np.outer(s, s)
            want = crit.logdet(B, s)
            got = crit.logdet_fast(B, s)
            assert np.array_equal(np.isfinite(want), np.isfinite(got))
            assert ref.close(got, want, rtol=1e-12)
            ok = np.isfinite(want)
            assert ref.close(crit.logdet_fast(B[ok], s), want[ok], rtol=1e-12)      # a stack without singular pages
            assert crit.logdet_fast(B[ok].reshape(-1, 1, P, P), s).shape == (int(ok.sum()), 1)
