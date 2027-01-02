"""search/kernel.py, the innermost computations of the search, against crit.crit (the port of dd_crit)."""
import copy

import numpy as np
import pytest

import reference as ref
import s2_common as s2
from dcedesign import crit
from dcedesign.search import kernel

pytestmark = pytest.mark.skipif(not ref.have_reference(), reason="tests/reference is missing: run dce_dev_reference in MATLAB")


def model_variants():
    """Models with every way of leaving parameters out, with regressors in equal and in very different units."""
    out = []
    for cid in ("coding_mix", "exclude_known", "exclude_nuisance", "units", "task_t23_large"):
        Mm = s2.compiled(cid).model[0]
        out.append((cid, Mm))
        if Mm.eff.all():
            for mode in ("nuisance", "known"):
                M2 = copy.copy(Mm)
                M2.eff = Mm.eff.copy()
                M2.eff[[0, Mm.Pt - 1]] = False
                M2.Peff = int(M2.eff.sum())
                M2.exMode = mode
                out.append((cid + "-" + mode, M2))
    return out


def stack(Mm, n, R, rng):
    """n by R information matrices in the units of the model; some singular, one not positive definite."""
    P = Mm.Pt
    Z = rng.standard_normal((n, R, P + 3, P)) * np.asarray(Mm.xs)[None, None, None, :]
    A = np.einsum("nrip,nriq->nrpq", Z, Z)
    if n > 3:
        A[1, 0] = 0
        A[2, R - 1][:, 0] = 0
        A[2, R - 1][0, :] = 0
        A[3, 0][0, 0] *= -1
    return A


@pytest.mark.parametrize("name, Mm", model_variants(), ids=[n for n, _ in model_variants()])
def test_criterion_equals_crit(name, Mm):
    rng = np.random.default_rng(11)
    for criterion in ("d", "a"):
        for stat in ("mean", "median", "midmean"):
            M2 = copy.copy(Mm)
            M2.stat = stat
            pl = kernel.plan(M2, criterion)
            for n, R in ((1, 1), (7, 1), (1, 6), (9, 5), (40, 8)):
                A = stack(M2, n, R, rng)
                want, want_r = crit.crit(A, M2, criterion)
                got, got_r = kernel.criterion(A, pl)
                assert got.shape == (n,) and got_r.shape == (n, R)
                assert np.array_equal(np.isfinite(got_r), np.isfinite(want_r)) and ref.close(got_r, want_r, rtol=1e-10)
                assert np.array_equal(np.isfinite(got), np.isfinite(want)), (criterion, stat, n, R)
                assert ref.close(got, want, rtol=1e-10), (criterion, stat, n, R, ref.explain(got, want))
                ok = np.isfinite(want)
                if ok.any() and not ok.all():           # the same designs without the singular ones: the batched route
                    assert ref.close(kernel.criterion(A[ok], pl)[0], want[ok], rtol=1e-10)
                # the gradient with the values per draw handed in is the gradient
                G = crit.critgrad(A[0], M2, criterion)
                G2 = kernel.gradient(A[0], pl, got_r[0])
                assert (G is None) == (G2 is None)
                if G is not None:
                    assert ref.close(G2, G, rtol=1e-10)


def test_moved_and_first_order():
    rng = np.random.default_rng(2)
    S, Lk, R, P = 7, 3, 4, 5
    Is = rng.standard_normal((S, R, P, P))
    QI = rng.standard_normal((Lk * S, R, P, P))
    It = Is.sum(axis=0)
    posA = np.array([3, 8, 20, 5])
    rowA = np.array([3, 1, 6, 5])
    posB = np.array([15, 2, 0, 0])
    rowB = np.array([1, 2, -1, -1])
    swap = np.array([True, True, False, False])
    In = kernel.moved(It, QI, Is, posA, rowA, posB, rowB, swap)
    for i in range(4):
        want = It + QI[posA[i]] - Is[rowA[i]]
        if swap[i]:
            want = want + QI[posB[i]] - Is[rowB[i]]
        assert np.array_equal(In[i], want)
    all_swaps = kernel.moved(It, QI, Is, posA[:2], rowA[:2], posB[:2], rowB[:2], None)
    assert np.array_equal(all_swaps, In[:2])
    few = kernel.moved(It, QI, Is, posA, rowA, posB, rowB, swap, nr=2)
    assert np.array_equal(few, In[:, :2])
    G = rng.standard_normal((R, P, P))
    gN, gO = kernel.first_order(G, QI, Is)
    assert np.allclose(gN, [(G * q).sum() for q in QI], rtol=1e-12, atol=1e-12)
    assert np.allclose(gO, [(G * q).sum() for q in Is], rtol=1e-12, atol=1e-12)
    assert kernel.first_order(G, QI)[1] is None


def test_gradient_is_critgrad():
    Mm = s2.compiled("coding_mix").model[0]
    rng = np.random.default_rng(4)
    It = stack(Mm, 1, 3, rng)[0]
    for criterion in ("d", "a"):
        pl = kernel.plan(Mm, criterion)
        assert np.array_equal(kernel.gradient(It, pl), crit.critgrad(It, Mm, criterion))
    with pytest.raises(ValueError):
        kernel.plan(Mm, "x")
