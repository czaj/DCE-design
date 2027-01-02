"""laplace.lapinfo, laplace.lapdesign and the Laplace branch of crit.crit and crit.critgrad against MATLAB.

tests/reference/l1/cases.json (refL1 of dce_dev_reference.m, work package M3-L1): for 18 panel
specifications and three designs each, with the draws MATLAB used, the outputs of dd_lapinfo (also
for the first columns of the draws, and for several designs at once), dd_lapdesign for three ways of
grouping the rows, dd_crit and dd_critgrad. The gradient is also compared with a numerical derivative.
"""
import dataclasses

import numpy as np
import pytest

import l1_common as l1
import reference as ref
from dcedesign.crit import crit, critgrad, grad_is_bound
from dcedesign.info import rowinfo
from dcedesign.laplace import lapdesign, lapinfo
from dcedesign.options import make_options
from dcedesign.regressors import X
from dcedesign.search.model import search_model

pytestmark = pytest.mark.skipif(not l1.have(), reason="tests/reference/l1 is missing: run dce_dev_reference('Only', '^l1$') in MATLAB")
CASES = l1.cases()
MODELS = [pytest.param(c, m, id="%s-m%d" % (c["id"], m + 1)) for c in CASES for m, q in enumerate(c["models"]) if isinstance(q, dict)]
RTOL = 1e-10
_READY: dict = {}


def prepare(case, m):
    """The Laplace surrogate of model m with MATLAB's draws: (Cs, Mm, d, q, designs)."""
    key = (case["id"], m)
    if key not in _READY:
        C = l1.compiled(case)
        o = make_options(C.spec, Verbose=0, **dict(l1.options_of(case), PanelSurrogate="laplace"))
        Cs = search_model(C, o)
        k = ("sobol", "halton").index(case["drawType"])
        dr = case["surrogates"]["laplace"]["draws"][k]
        Cs, DR = l1.with_matlab_draws(Cs, [mm["B"] for mm in dr["models"]], [mm["lap"] for mm in dr["models"]])
        q = case["models"][m]
        assert np.array_equal(DR[m].B, l1.coefficients(q["B"], Cs.model[m].P))      # the same draws in both places of the file
        _READY[key] = (Cs, Cs.model[m], DR[m], q, [l1.levels(D) for D in case["designs"]])
    return _READY[key]


def summed(Mm, D, d):
    """H [1, R, P, P]: the multinomial-logit information of the design at every coefficient draw."""
    return rowinfo(Mm, X(Mm, D), d).sum(axis=0)[None]


def pages(x, lead):
    """MATLAB (r, c, pages...) as numpy [pages..., r, c] with ``lead`` page dimensions."""
    return ref.pages_first(ref.arr(x), lead)


def close(a, b, rtol=RTOL):
    assert ref.close(a, b, rtol=rtol), ref.explain(a, b)


# ---------------------------------------------------------------------------- lapinfo
@pytest.mark.parametrize("case, m", MODELS)
def test_lapinfo(case, m):
    """I, W, K, t and ct of dd_lapinfo for every design; the summed task informations of the first design."""
    Cs, Mm, d, q, Ds = prepare(case, m)
    P, Pr, Pt, R = Mm.P, Mm.Pr, Mm.Pt, d.R
    n_out = Mm.lap.nOut
    assert (q["R"], q["P"], q["Pr"], q["stat"]) == (R, P, Pr, Mm.stat)
    for D, z in zip(Ds, q["designs"]):
        H = summed(Mm, D, d)
        if "H" in z:
            close(H, pages(z["H"], 2).reshape(1, R, P, P), 1e-12)
        I = lapinfo(H, Mm)
        assert I.shape == (1, n_out, Pt, Pt)
        close(I, pages(z["I"], 2).reshape(1, n_out, Pt, Pt))
        I2, W, K, t, ct = lapinfo(H, Mm, grad=True)
        assert np.array_equal(I, I2) and W.shape == (R, P, P) and K.shape == (R, P, P)
        close(W, pages(z["W"], 1).reshape(R, P, P))
        close(K, pages(z["K"], 1).reshape(R, P, P))
        assert t.shape == (n_out, Pr) and ct.shape == (n_out, Pr)
        if "t" in z and Pr:
            close(t, ref.arr(z["t"]).reshape(Pr, n_out, order="F").T, 1e-14)
            close(ct, ref.arr(z["ct"]).reshape(Pr, n_out, order="F").T, 1e-14)
        assert np.allclose(I[0], np.swapaxes(I[0], -1, -2), rtol=1e-12, atol=1e-14 * np.abs(I).max())
        assert np.all(I[0][:, :P, P:] == 0) and np.all(I[0][:, P:, :P] == 0)       # means and spreads: no cross terms


@pytest.mark.parametrize("case, m", MODELS)
def test_lapinfo_is_the_formula(case, m):
    """W = inv(inv(Hb) + T), K = inv(I + T*Hb), and the blocks of I from them (no MATLAB numbers)."""
    Cs, Mm, d, q, Ds = prepare(case, m)
    P, Pr = Mm.P, Mm.Pr
    ri = np.asarray(Mm.ridx, dtype=int)
    lap = Mm.lap
    H = summed(Mm, Ds[-1], d)
    I, W, K, t, ct = lapinfo(H, Mm, grad=True)
    want = np.zeros_like(I)
    n_in = d.R // lap.nOut
    for r in range(d.R):
        k = r % lap.nOut
        Hb = H[0, r] / lap.units
        T = np.zeros((P, P))
        T[ri, ri] = t[k] ** 2
        Wd = np.linalg.inv(np.linalg.inv(Hb) + T)
        scale = np.sqrt(np.outer(np.diag(Hb), np.diag(Hb)))
        assert np.max(np.abs(Wd - W[r]) / scale) < 1e-9
        assert np.allclose(K[r], np.linalg.inv(np.eye(P) + T @ Hb), rtol=1e-8, atol=1e-10)
        assert np.allclose(Hb @ K[r], W[r], rtol=1e-8, atol=1e-10 * np.abs(Hb).max())
        want[0, k, :P, :P] += Wd
        want[0, k, P:, P:] += 2 * np.outer(ct[k], ct[k]) * Wd[np.ix_(ri, ri)] ** 2
    want *= lap.units / n_in
    assert np.max(np.abs(I - want) / np.sqrt(np.einsum("...ii,...jj->...ij", want, want) + 1e-300)) < 1e-8


@pytest.mark.parametrize("case, m", MODELS)
def test_lapinfo_subsets_and_batches(case, m):
    """The first k columns of the draws (as the search takes them to rank moves), and several designs in one call."""
    Cs, Mm, d, q, Ds = prepare(case, m)
    Pt = Mm.Pt
    n_out = Mm.lap.nOut
    Hs = []
    kinds = set()
    for D, z in zip(Ds, q["designs"]):
        H = summed(Mm, D, d)
        Hs.append(H[0])
        for sub in z["subsets"]:
            k = int(sub["k"])
            no = n_out if k % n_out == 0 else 1
            kinds.add("several averages" if no > 1 else ("one average of a part" if k % n_out else "whole"))
            I = lapinfo(H[:, :k], Mm)
            assert I.shape == (1, no, Pt, Pt)
            close(I, pages(sub["I"], 2).reshape(1, no, Pt, Pt))
            f, fr = crit(H[:, :k], Mm, Cs.criterion)
            close(f, sub["f"])
            close(fr, ref.arr(sub["fr"]).reshape(1, no))
    if n_out > 1:
        assert "one average of a part" in kinds and "several averages" in kinds
    Hall = np.stack(Hs)                                             # [n, R, P, P]
    I = lapinfo(Hall, Mm)
    close(I, pages(q["batchI"], 2).reshape(len(Hs), n_out, Pt, Pt))
    for i in range(len(Hs)):                                        # a design in a stack is the design alone
        assert np.allclose(I[i], lapinfo(Hall[i:i + 1], Mm)[0], rtol=1e-13, atol=0)
    f, fr = crit(Hall, Mm, Cs.criterion)
    close(f, ref.vec(q["batchF"]))
    close(fr, ref.arr(q["batchFr"]).reshape(len(Hs), n_out))
    assert not np.shares_memory(I, Hall) and np.array_equal(Hall, np.stack(Hs))     # the input is not changed


# ---------------------------------------------------------------------------- lapdesign
@pytest.mark.parametrize("case, m", MODELS)
def test_lapdesign(case, m):
    """Blocks with their own tasks: equal blocks, unequal ones with interleaved rows, one respondent for the whole design."""
    Cs, Mm, d, q, Ds = prepare(case, m)
    Pt = Mm.Pt
    n_out = Mm.lap.nOut
    plain = dataclasses.replace(Mm, lap=None)
    for D, z in zip(Ds, q["designs"]):
        Xd = X(Mm, D)
        for g, w in zip(case["groupings"], z["lapdesign"]):
            assert g["name"] == w["name"]
            groups = l1.groups_of(ref.vec(g["y"]))
            I = lapdesign(Mm, Xd, d, groups)
            assert I.shape == (1, n_out, Pt, Pt)
            close(I, pages(w["I"], 2).reshape(1, n_out, Pt, Pt))
            f, fr = crit(I, plain, Cs.criterion)
            close(f, w["f"])
            close(fr, ref.arr(w["fr"]).reshape(1, n_out))
            if g["name"] == "design":
                # one group with all rows and units = 1: the surrogate of the search with one unit
                one = dataclasses.replace(Mm, lap=dataclasses.replace(Mm.lap, units=1))
                assert np.allclose(I, lapinfo(summed(Mm, D, d), one), rtol=1e-13, atol=0)
    assert Mm.lap.units == q["lap"]["units"]                        # lapdesign did not change the model


# ---------------------------------------------------------------------------- crit and critgrad
def variants(case, m):
    Cs, Mm, d, q, Ds = prepare(case, m)
    for D, z in zip(Ds, q["designs"]):
        H = summed(Mm, D, d)
        for v in z["crit"]:
            yield Cs, dataclasses.replace(Mm, stat=v["stat"]), d, H, v


@pytest.mark.parametrize("case, m", MODELS)
def test_crit(case, m):
    """D- and A-error of the surrogate for every prior draw, and their mean, median and midmean."""
    n = 0
    for Cs, M2, d, H, v in variants(case, m):
        f, fr = crit(H, M2, v["criterion"])
        close(f, v["f"])
        close(fr, ref.arr(v["fr"]).reshape(1, -1))
        n += 1
    assert n >= 4


@pytest.mark.parametrize("case, m", MODELS)
def test_critgrad(case, m):
    """The gradient with respect to the summed task informations (chain rule through lapinfo) against dd_critgrad."""
    worst = 0.0
    for Cs, M2, d, H, v in variants(case, m):
        if "G" not in v:
            continue                            # the third design has the values of the criterion only
        G = critgrad(H, M2, v["criterion"])
        want = ref.arr(v["G"])
        assert grad_is_bound(M2) is False and v["exact"] is False   # the first-order value only ranks the moves
        if want.size == 0:
            assert G is None
            continue
        want = pages(v["G"], 1).reshape(d.R, M2.P, M2.P)
        assert G.shape == want.shape
        # in scaled units, G_ij * sqrt(H_ii * H_jj): an inverse is behind it (PLAN section 6)
        s = np.sqrt(np.einsum("rii,rjj->rij", H[0], H[0]))
        I = lapinfo(H, M2)[0]
        cond = max(np.linalg.cond(a / np.sqrt(np.outer(np.diag(a), np.diag(a)))) for a in I)
        tol = max(RTOL, 50 * np.finfo(float).eps * cond)
        err = np.max(np.abs(G - want) * s) / np.max(np.abs(want) * s)
        worst = max(worst, err)
        assert err <= tol, (v["criterion"], v["stat"], err, tol)
        # the same when the caller hands over the criterion of every draw (it is not used for a surrogate)
        assert np.array_equal(G, critgrad(H[0], M2, v["criterion"], fr=crit(H, M2, v["criterion"])[1][0]))
    assert worst < 1e-9


def five_point(f, h):
    return (-f(2 * h) + 8 * f(h) - 8 * f(-h) + f(-2 * h)) / (12 * h)


@pytest.mark.parametrize("case, m", MODELS)
def test_critgrad_is_the_derivative(case, m):
    """sum(G * dH) is the derivative of the criterion along the change from one design to another (not for the median: kinks)."""
    Cs, Mm, d, q, Ds = prepare(case, m)
    H0 = summed(Mm, Ds[0], d)
    dH = summed(Mm, Ds[-1], d) - H0
    stats = ["mean", "midmean"] if Mm.lap.nOut > 1 else [Mm.stat]
    for criterion in ("d", "a"):
        for stat in stats:
            M2 = dataclasses.replace(Mm, stat=stat)
            G = critgrad(H0, M2, criterion)
            assert G is not None
            slope = float((G * dH[0]).sum())
            num = five_point(lambda h: crit(H0 + h * dH, M2, criterion)[0][0], 1e-3)
            assert abs(num - slope) <= 2e-6 * max(abs(slope), 1e-3 * crit(H0, M2, criterion)[0][0]), (criterion, stat, num, slope)


def test_critgrad_not_identified():
    """A design that does not identify the surrogate gives no gradient and an infinite criterion."""
    case = next(c for c in CASES if c["id"] == "panel_blocks_exact")
    Cs, Mm, d, q, Ds = prepare(case, 0)
    D = np.repeat(Ds[0][:1], Cs.S, axis=0)                          # every task the same
    H = summed(Mm, D, d)
    assert np.isinf(crit(H, Mm, "d")[0][0]) and critgrad(H, Mm, "d") is None


def test_summary():
    """Largest differences from MATLAB over all cases (printed with -s)."""
    worst = {"I": 0.0, "W": 0.0, "K": 0.0, "f": 0.0, "lapdesign": 0.0}
    n = 0
    for p in MODELS:
        case, m = p.values
        Cs, Mm, d, q, Ds = prepare(case, m)
        for D, z in zip(Ds, q["designs"]):
            H = summed(Mm, D, d)
            I, W, K, t, ct = lapinfo(H, Mm, grad=True)
            for name, a, b in (("I", I, pages(z["I"], 2)), ("W", W, pages(z["W"], 1)), ("K", K, pages(z["K"], 1))):
                b = b.reshape(a.shape)
                worst[name] = max(worst[name], float(np.max(np.abs(a - b)) / np.max(np.abs(b))))
            for v in z["crit"]:
                f = crit(H, dataclasses.replace(Mm, stat=v["stat"]), v["criterion"])[0][0]
                worst["f"] = max(worst["f"], abs(f / v["f"] - 1))
            for g, w in zip(case["groupings"], z["lapdesign"]):
                I = lapdesign(Mm, X(Mm, D), d, l1.groups_of(ref.vec(g["y"])))
                b = pages(w["I"], 2).reshape(I.shape)
                worst["lapdesign"] = max(worst["lapdesign"], float(np.max(np.abs(I - b)) / np.max(np.abs(b))))
            n += 1
    print("\nLaplace surrogate against MATLAB, %d models and designs: largest relative difference %s"
          % (n, ", ".join("%s %.1e" % kv for kv in worst.items())))
    assert max(worst.values()) < RTOL
