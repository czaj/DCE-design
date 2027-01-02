"""Importance sampling of the panel mixed logit (work package M3-P2): dcedesign._panelis against dd_panelis.

Three sets of reference numbers, all written by MATLAB (dce_dev_reference.m):

* tests/reference/p2/is_*.json: dd_panelis called directly (inputs and every output);
* tests/reference/p2/di_*.json: dd_designinfo with importance sampling from a small pool;
* the ``importance`` blocks of the panel cases in tests/reference/cases.

dd_designinfo and dd_panelinfo belong to work package M3-P1. Until that is merged, the tests of the last
two sets run through small stand-ins for them in this file (the list of choice sequences, the number of
draws per set, the sum over blocks, the pooled fallback and the noise diagnostic); the same comparisons
are made with the functions of the package as soon as they exist (``test_*_package``).
"""
import copy
import dataclasses
import functools
import json
import math
import os

import numpy as np
import pytest

import reference as ref
from dcedesign import _panelis
from dcedesign._panelis import chunk_size, panelis, split_draws
from dcedesign.betas import betas
from dcedesign.compile import compile_spec
from dcedesign.crit import crit, logdet
from dcedesign.draws import draws_from_matlab
from dcedesign.options import make_options
from dcedesign.regressors import X as regX

P2 = os.path.join(ref.REF, "p2")
needs_reference = pytest.mark.skipif(not os.path.isfile(os.path.join(P2, "pool.json")),
                                     reason="tests/reference/p2 is missing: run dce_dev_reference('Only', '^p2$') in MATLAB")


def p2_names(prefix):
    if not os.path.isdir(P2):
        return []
    return sorted(f[len(prefix):-5] for f in os.listdir(P2) if f.startswith(prefix) and f.endswith(".json"))


def p2_file(name):
    with open(os.path.join(P2, name + ".json"), encoding="utf-8") as f:
        return json.load(f)


_POOL = {}


def pool(Pr, M):
    """The pool of a case: MATLAB Z(1:Pr, 1:M, :) as [2, M, Pr]."""
    if "z" not in _POOL:
        _POOL["z"] = ref.arr(p2_file("pool")["zIS"])
    return np.ascontiguousarray(np.transpose(_POOL["z"][:Pr, :M, :], (2, 1, 0)))


def unpack(x):
    return {k: (ref.arr(v) if ref.is_arr(v) else v) for k, v in x.items()}


def fixed_copy(C):
    Cf = copy.copy(C)
    Cf.model = [copy.copy(Mm) for Mm in C.model]
    for Mm in Cf.model:
        Mm.stat = "fixed"
    return Cf


def close_columns(a, b, rtol=1e-10):
    """Scores [..., Pt]: every parameter within rtol of its own largest score (the parameters have different units)."""
    a = np.asarray(a, dtype=float).reshape(-1, np.shape(a)[-1])
    b = np.asarray(b, dtype=float).reshape(-1, np.shape(b)[-1])
    return a.shape == b.shape and all(ref.close(a[:, k], b[:, k], rtol=rtol) for k in range(a.shape[1]))


def worst_columns(a, b):
    a = np.asarray(a, dtype=float).reshape(-1, np.shape(a)[-1])
    b = np.asarray(b, dtype=float).reshape(-1, np.shape(b)[-1])
    return float(np.max(np.max(np.abs(a - b), axis=0) / np.max(np.abs(b), axis=0)))


# ---- stand-ins for work package M3-P1 (dd_panelinfo and the panel part of dd_designinfo) ----------------

def all_sequences(J, T):
    """Every choice sequence, the first task varying fastest (dd_panelinfo.m, lines 26 to 31)."""
    idx = np.arange(J ** T)
    return np.stack([(idx // J ** t) % J for t in range(T)], axis=1)


def simulated_sequences(Mm, X, mu, sg, etaSim, uSim):
    """The choices of the simulated respondents (dd_panelinfo.m, lines 37 to 44)."""
    T, J, _ = X.shape
    Beta = betas(Mm, mu, sg, etaSim)[0]
    V = np.einsum("tjp,np->ntj", X, Beta)
    V = V - V.max(axis=2, keepdims=True)
    ps = np.exp(V)
    ps = np.cumsum(ps / ps.sum(axis=2, keepdims=True), axis=2)
    return (uSim[:, :T, None] > ps[:, :, :J - 1]).sum(axis=2)


def standin_panelinfo(Mm, X, d, r, exactMax):
    T, J, _ = X.shape
    exact = J ** T <= exactMax
    Y = all_sequences(J, T) if exact else simulated_sequences(Mm, X, d.B[r], d.Sg[r], d.etaSim, d.uSim)
    nIS = d.nIS
    if exact and d.fill:
        nIS = max(nIS, min(2048, 2 * int(math.floor(d.zIS.shape[1] / Y.shape[0] / 2))))
    I, dg, S = panelis(Mm, X, d.B[r], d.Sg[r], Y, exact, d.zIS, nIS, 0.8)
    dg.S = S
    dg.exact = exact
    dg.draws = nIS
    return I, ("exact" if exact else "simulated"), dg


def standin_designinfo(C, m, D, y, d, exactMax, rsub=None):
    """The panel part of dd_designinfo.m with importance sampling. Returns (It [1, R, Pt, Pt], how, pdg as a dict)."""
    Mm = C.model[m]
    rsub = list(range(d.R)) if rsub is None else list(rsub)
    Xd = regX(Mm, D)
    if C.panelUnit == "block" and y is not None and np.size(y):
        groups = [np.flatnonzero(y == b) for b in np.unique(y)]
    else:
        groups = [np.arange(D.shape[0])]
    It = np.zeros((1, len(rsub), Mm.Pt, Mm.Pt))
    Ipool = np.zeros((len(rsub), Mm.Pt, Mm.Pt))
    used, ess, noise = [], [], []
    perSet = np.full(len(groups), np.nan)
    pooled = False
    for i, r in enumerate(rsub):
        for g, rows in enumerate(groups):
            Ib, meth, dg = standin_panelinfo(Mm, Xd[rows], d, r, exactMax)
            It[0, i] += Ib
            used.append(meth)
            ess.append(dg.ess)
            noise.append(dg.noise)
            Ipool[i] += dg.pooled
            if i == 0:
                perSet[g] = dg.draws
        if not np.isfinite(logdet(It[0, i], Mm.xs)) and np.isfinite(logdet(Ipool[i], Mm.xs)):
            It[0, i] = Ipool[i]
            pooled = True
    pdg = dict(integration="importance", tasks=max(len(g) for g in groups), ess=float(np.mean(ess)), noise=float(np.max(noise)),
               pooled=pooled, drawsPerSetByBlock=perSet)
    nsim = 0 if d.etaSim is None else d.etaSim.shape[0]
    if all(u == "exact" for u in used):
        how = "exact over choice sequences"
    elif all(u == "simulated" for u in used):
        how = "%d simulated respondents" % nsim
    else:
        how = "exact or %d simulated respondents, by block" % nsim
    return It, how, pdg


def package_designinfo(C, m, D, y, d, exactMax, rsub=None):
    """The same through info.designinfo (work package M3-P1); skips while that is a stub."""
    from dcedesign.info import designinfo

    try:
        It, how, pdg = designinfo(C, m, D, y, d, make_options(PanelExactMax=exactMax), rsub)
    except NotImplementedError as err:
        pytest.skip(str(err))
    if dataclasses.is_dataclass(pdg):
        pdg = dataclasses.asdict(pdg)
    return It, how, dict(pdg)


def compare_designinfo(got, w, Mm):
    """(It, how, pdg) against one run that MATLAB wrote: information, method and all diagnostics.

    The delta-method figure ``se`` of 0.5.0 is gone from dd_designinfo (MATLAB 0.6.0 measures the noise of the
    criterion from repetitions of the evaluation instead: evalnoise.py).
    """
    It, how, pdg = got
    want = ref.pages_first(ref.arr(w["information"]), 2)
    assert It.shape == want.shape
    assert ref.close(It, want), ref.explain(It, want)
    assert how == w["method"]
    wp = w["panelIntegration"]
    assert pdg["integration"] == wp["integration"] == "importance"
    assert pdg["tasks"] == wp["tasks"]
    assert bool(pdg["pooled"]) == bool(wp["pooled"])
    assert np.array_equal(np.asarray(pdg["drawsPerSetByBlock"], dtype=float).ravel(), ref.vec(wp["drawsPerSetByBlock"]))
    assert ref.close(pdg["ess"], wp["ess"]), (pdg["ess"], wp["ess"])
    # the noise is a difference of two traces, relative to one of them: absolute rounding of the size of eps
    assert ref.close(pdg["noise"], wp["noise"], atol=1e-13), (pdg["noise"], wp["noise"])
    assert np.isnan(pdg.get("se", np.nan)) and "se" not in wp          # filled later, by evalnoise
    f, fr = crit(It, Mm, "d")
    want_d = w["DerrorFixed"] if "DerrorFixed" in w else w["Derror"]
    assert ref.close(f[0], want_d), (f[0], want_d)
    if "DerrorByDraw" in w:
        assert ref.close(fr[0], ref.vec(w["DerrorByDraw"]))


# ---- dd_panelis called directly ------------------------------------------------------------------------

@functools.lru_cache(maxsize=None)
def direct(name):
    """One direct case: what MATLAB wrote, the model, the inputs of panelis, its outputs and the trace of the Newton search."""
    w = p2_file("is_" + name)
    Mm = compile_spec(w["spec"]).model[0]
    X = ref.X_of(w["X"])                                # [T, J, P]
    Y = ref.arr(w["Y"]).astype(int) - 1
    args = (Mm, X, ref.vec(w["mu"]), ref.vec(w["sg"]), Y, bool(w["allSequences"]), pool(Mm.Pr, int(w["M"])), w["Rh"], w["share"])
    tr = {}
    I, dg, S = panelis(*args, _trace=tr)
    return w, Mm, args, I, dg, S, tr


@needs_reference
@pytest.mark.parametrize("name", p2_names("is_"))
def test_panelis(name):
    w, Mm, args, I, dg, S, tr = direct(name)
    X, Y = args[1], args[4]
    n = Y.shape[0]
    assert ref.close(regX(Mm, ref.arr(w["levels"]).astype(int) - 1), X, rtol=1e-14)
    assert S.shape == (2, n, Mm.Pt) and dg.S is S and dg.wy.shape == (n,)
    info = ref.arr(w["information"])
    assert ref.close(I, info), ref.explain(I, info)
    assert np.array_equal(I, I.T)
    assert ref.close(dg.pooled, ref.arr(w["pooled"])), ref.explain(dg.pooled, ref.arr(w["pooled"]))
    assert dg.pooled_info is dg.pooled and dg["pooled"] is dg.pooled
    assert ref.close(dg.ess, w["ess"]), (dg.ess, w["ess"])
    assert ref.close(dg.noise, w["noise"], atol=1e-13), (dg.noise, w["noise"])
    assert ref.close(dg.wy, ref.vec(w["wy"])), ref.explain(dg.wy, ref.vec(w["wy"]))
    # scores: MATLAB Pt-by-n-by-2; of all sequences, or of those around the chunk borders and a sample
    keep = ref.idx(w["keep"])
    want = np.transpose(ref.arr(w["S"]).reshape(Mm.Pt, keep.size, 2), (2, 1, 0))
    assert close_columns(S[:, keep, :], want), worst_columns(S[:, keep, :], want)
    # all sequences: sums of the scores (they cancel in part, so the yardstick is the sum of their absolute values)
    sabs = ref.arr(w["Sabs"]).reshape(Mm.Pt, 2).T
    assert close_columns(np.abs(S).sum(axis=1), sabs)
    assert np.all(np.abs(S.sum(axis=1) - ref.arr(w["Ssum"]).reshape(Mm.Pt, 2).T) <= 1e-10 * sabs)
    # the chunks are MATLAB's
    T, J, _ = X.shape
    Rh = max(8, 2 * (int(w["Rh"]) // 2))
    assert tr["chunk"] == max(1, int(3e6 // (J * T * Rh))) and len(tr["iterations"]) == -(-n // tr["chunk"])


def test_reference_covers_the_branches():
    """What the direct cases are for: every stopping reason of the Newton search, several chunks, shortened steps."""
    if not p2_names("is_"):
        pytest.skip("tests/reference/p2 is missing")
    seen = {"early": 0, "limit": 0, "between": 0, "shortened": 0, "chunks": 0, "chunks differ": 0, "wrap": 0}
    dists = set()
    for name in p2_names("is_"):
        w, Mm, args, _, _, _, tr = direct(name)
        dists.update(int(v) for v in Mm.rdist[Mm.ridx])
        Y = args[4]
        it = tr["iterations"]
        seen["early"] += min(it) <= 6
        seen["limit"] += max(it) == 15
        seen["between"] += any(6 < v < 15 for v in it)
        seen["shortened"] += sum(tr["shortened"]) > 0
        seen["chunks"] += len(it) > 1
        seen["chunks differ"] += len(set(it)) > 1
        seen["wrap"] += Y.shape[0] * tr["Rh"] > int(w["M"])
    assert all(v > 0 for v in seen.values()), seen
    assert dists == {1, 2, 3, 4}


@needs_reference
def test_chunks_are_matlabs(monkeypatch):
    """The Newton search stops for a whole chunk at once, so the chunks are part of the result: with all sequences
    of this case in one chunk (its second chunk then takes one more step) the result leaves MATLAB's by several
    1e-9, with MATLAB's chunks it agrees to rounding."""
    w, Mm, args, I, _, _, tr = direct("four_1024_chunks")
    info = ref.arr(w["information"])
    assert len(set(tr["iterations"])) > 1
    assert ref.close(I, info), ref.explain(I, info)
    monkeypatch.setattr(_panelis, "chunk_size", lambda J, T, Rh: 10 ** 9)
    tr1 = {}
    I1 = panelis(*args, _trace=tr1)[0]
    assert tr1["iterations"] == [max(tr["iterations"])]
    assert not ref.close(I1, info, rtol=1e-9), ref.explain(I1, info)
    assert ref.close(I1, info, rtol=1e-6)


# ---- dd_designinfo with importance sampling: the cases of this work package ---------------------------------

def di_setup(name):
    w = p2_file("di_" + name)
    C = fixed_copy(compile_spec(w["spec"]))
    Mm = C.model[0]
    d = draws_from_matlab(unpack(w["draws"]), Mm)
    d.zIS = pool(Mm.Pr, int(w["M"]))
    D = ref.arr(w["levels"]).astype(int) - 1
    y = ref.vec(w["blocks"])
    runs = []
    for q in w["runs"]:
        rsub = ref.idx(q["rsub"])
        runs.append((bool(q["fill"]), None if rsub.size == 0 else rsub, q))
    return w, C, Mm, d, D, y, runs


@needs_reference
@pytest.mark.parametrize("name", p2_names("di_"))
def test_designinfo_standin(name):
    w, C, Mm, d, D, y, runs = di_setup(name)
    for fill, rsub, q in runs:
        d.fill = fill
        compare_designinfo(standin_designinfo(C, 0, D, y, d, w["PanelExactMax"], rsub), q, Mm)


@needs_reference
@pytest.mark.parametrize("name", p2_names("di_"))
def test_designinfo_package(name):
    w, C, Mm, d, D, y, runs = di_setup(name)
    for fill, rsub, q in runs:
        d.fill = fill
        compare_designinfo(package_designinfo(C, 0, D, y, d, w["PanelExactMax"], rsub), q, Mm)


def test_reference_covers_designinfo():
    if not p2_names("di_"):
        pytest.skip("tests/reference/p2 is missing")
    runs = [q for name in p2_names("di_") for q in p2_file("di_" + name)["runs"]]
    draws = [tuple(ref.vec(q["panelIntegration"]["drawsPerSetByBlock"]).astype(int)) for q in runs]
    assert any(len(set(v)) > 1 for v in draws)                              # blocks with different numbers of draws
    assert any(q["panelIntegration"]["pooled"] for q in runs)               # the pooled fallback
    assert any("exact or" in q["method"] for q in runs)                     # listed and simulated sequences in one design
    assert any(ref.arr(q["information"]).ndim == 4 for q in runs)           # several prior draws


# ---- the importance blocks of the case files ---------------------------------------------------------------

CASE_ITEMS = []
for _cid in ref.case_ids():
    for _i, _d in enumerate(ref.case(_cid).get("designs", [])):
        for _m, _q in enumerate(_d.get("importance") or []):
            if isinstance(_q, dict):
                for _k in range(len(_q["runs"])):
                    CASE_ITEMS.append((_cid, _i, _m, _k))


def case_setup(cid, i, m, k):
    c = ref.case(cid)
    dz = c["designs"][i]
    src = dz if "drawsOf" not in dz else next(q for q in c["designs"] if q["tag"] == dz["drawsOf"])
    C = fixed_copy(compile_spec(dz["result"]["spec"], True))
    Mm = C.model[m]
    q = dz["importance"][m]
    d = draws_from_matlab(unpack(src["draws"]["fixed"][m]), Mm)
    d.zIS = np.ascontiguousarray(np.transpose(ref.arr(q["zIS"]), (2, 1, 0)))
    d.nIS = int(q["nIS"])
    w = q["runs"][k]
    d.fill = bool(w["fill"])
    D = ref.arr(dz["levels"]).astype(int) - 1
    y = ref.vec(dz["blocks"])
    return C, Mm, d, D, (y if y.size else None), src["draws"]["PanelExactMax"], w


CASE_IDS = ["%s-%s-m%d-fill%d" % (c, ref.case(c)["designs"][i]["tag"], m, k) for c, i, m, k in CASE_ITEMS]


@pytest.mark.parametrize("cid, i, m, k", CASE_ITEMS, ids=CASE_IDS)
def test_importance_of_cases_standin(cid, i, m, k):
    C, Mm, d, D, y, exactMax, w = case_setup(cid, i, m, k)
    compare_designinfo(standin_designinfo(C, m, D, y, d, exactMax), w, Mm)


@pytest.mark.parametrize("cid, i, m, k", CASE_ITEMS, ids=CASE_IDS)
def test_importance_of_cases_package(cid, i, m, k):
    C, Mm, d, D, y, exactMax, w = case_setup(cid, i, m, k)
    compare_designinfo(package_designinfo(C, m, D, y, d, exactMax), w, Mm)


# ---- without MATLAB -------------------------------------------------------------------------------------------

def test_split_draws():
    """Draws around the mode and from the standard normal (port_notes/mixedlogit.md, section 3.7), and the two halves."""
    for Rh, want in ((8, (8, 4, 4)), (16, (16, 12, 4)), (64, (64, 48, 16)), (2048, (2048, 1636, 412)), (5, (8, 4, 4)),
                     (9.9, (8, 4, 4)), (12, (12, 8, 4)), (13, (12, 8, 4))):
        Rh2, R1, R0, h1, h2 = split_draws(Rh, 0.8)
        assert (Rh2, R1, R0) == want
        assert sorted(np.concatenate([h1, h2]).tolist()) == list(range(Rh2)) and h1.size == h2.size == Rh2 // 2
        # an antithetic pair (j, j + R1/2) stays in one half
        assert all((j + R1 // 2 in h1) for j in h1[h1 < R1 // 2])
    assert split_draws(24, 0.5)[1:3] == (12, 12) and split_draws(10, 0.3)[1:3] == (4, 6) and split_draws(10, 0.0)[1:3] == (4, 6)
    assert chunk_size(3, 6, 8) == 20833 and chunk_size(3, 6, 64) == 2604 and chunk_size(2, 12, 64) == 1953 and chunk_size(50, 80, 2048) == 1


class Toy:
    """A model as panelis reads it."""

    def __init__(self, rdist, rsign, s0):
        self.rdist = np.asarray(rdist)
        self.rsign = np.asarray(rsign, dtype=float)
        self.s0 = np.asarray(s0, dtype=float)
        self.P = self.rdist.size
        self.ridx = np.flatnonzero(self.rdist > 0)
        self.Pr = self.ridx.size
        self.Pt = self.P + self.Pr


def quadrature_information(Mm, X, mu, sg, nodes=96):
    """The panel information by Gauss-Hermite quadrature over the standard normal z, written independently of
    the package. Normal, lognormal and uniform coefficients. Returns (I, L): information and sequence probabilities."""
    from scipy.special import ndtr

    T, J, P = X.shape
    x, wt = np.polynomial.hermite_e.hermegauss(nodes)
    wt = wt / math.sqrt(2 * math.pi)
    grids = np.meshgrid(*([x] * Mm.Pr), indexing="ij")
    z = np.column_stack([g.ravel() for g in grids])                     # [N, Pr]
    wz = np.prod(np.column_stack([g.ravel() for g in np.meshgrid(*([wt] * Mm.Pr), indexing="ij")]), axis=1)
    b = np.tile(np.asarray(mu, dtype=float), (z.shape[0], 1))
    dm = np.ones_like(b)                                                # d beta / d mean
    ds = np.zeros((z.shape[0], Mm.Pr))                                  # d beta / d spread
    for i, r in enumerate(Mm.ridx):
        if Mm.rdist[r] == 1:
            b[:, r] = mu[r] + sg[i] * z[:, i]
            ds[:, i] = z[:, i]
        elif Mm.rdist[r] == 2:
            b[:, r] = Mm.rsign[r] * np.exp(mu[r] + sg[i] * z[:, i])
            dm[:, r] = b[:, r]
            ds[:, i] = b[:, r] * z[:, i]
        else:
            e = 2 * ndtr(z[:, i]) - 1
            b[:, r] = mu[r] + sg[i] * e
            ds[:, i] = e
    V = np.einsum("tjp,np->ntj", X, b)
    p = np.exp(V - V.max(axis=2, keepdims=True))
    p = p / p.sum(axis=2, keepdims=True)                                # [N, T, J]
    xbar = np.einsum("ntj,tjp->ntp", p, X)
    Y = all_sequences(J, T)
    I = np.zeros((Mm.Pt, Mm.Pt))
    L = np.zeros(Y.shape[0])
    for s, yy in enumerate(Y):
        like = np.prod(p[:, np.arange(T), yy], axis=1) * wz             # [N]
        g = (X[np.arange(T), yy][None, :, :] - xbar).sum(axis=1)        # d log prod p / d beta, [N, P]
        dL = np.concatenate([(like[:, None] * g * dm).sum(axis=0), (like[:, None] * g[:, Mm.ridx] * ds).sum(axis=0)])
        L[s] = like.sum()
        I += np.outer(dL, dL) / L[s]
    return I, L


QUAD = [
    ("one normal", [1], [1], [0.5], [0.4]),
    ("normal and fixed", [1, 0], [1, 1], [0.6, 0], [0.5, -0.4]),
    ("lognormal and uniform", [2, 3, 0], [-1, 1, 1], [0.5, 0.8, 0], [-1.2, 0.4, 0.3]),
]


@pytest.mark.parametrize("label, rdist, rsign, s0, mu", QUAD, ids=[q[0] for q in QUAD])
def test_against_quadrature(label, rdist, rsign, s0, mu):
    """With draws of numpy: the estimate agrees with the integral, the weights are the sequence probabilities,
    and the noise term that is removed is small. The seed is fixed; the tolerances are statistical."""
    Mm = Toy(rdist, rsign, s0)
    rng = np.random.default_rng(20261231)
    T, J = 4, 3
    X = rng.integers(0, 3, size=(T, J, Mm.P)).astype(float)
    X[:, J - 1, :] = 0
    mu = np.asarray(mu, dtype=float)
    sg = Mm.s0[Mm.ridx]
    Iq, L = quadrature_information(Mm, X, mu, sg)
    assert abs(L.sum() - 1) < 1e-9
    Y = all_sequences(J, T)
    Rh = 1024
    Z = rng.standard_normal((2, Y.shape[0] * Rh, Mm.Pr))
    I, dg, S = panelis(Mm, X, mu, sg, Y, True, Z, Rh)
    # measured over four seeds: matrix within 0.5%, D-error within 0.9%, weights within 0.7% of the largest
    rel = np.linalg.norm(I - Iq) / np.linalg.norm(Iq)
    assert rel < 0.015, rel
    assert abs(np.linalg.det(I) ** (-1 / Mm.Pt) / np.linalg.det(Iq) ** (-1 / Mm.Pt) - 1) < 0.02
    assert np.max(np.abs(dg.wy - L)) < 0.02 * L.max()
    assert 0 <= dg.noise < 0.01 and 0.5 < dg.ess <= 1
    # equal weights: respondents drawn from the sequence probabilities
    pick = rng.choice(Y.shape[0], size=3000, p=L / L.sum())
    Z2 = rng.standard_normal((2, 4096, Mm.Pr))
    I2, dg2, _ = panelis(Mm, X, mu, sg, Y[pick], False, Z2, 64)
    assert np.allclose(dg2.wy, 1 / 3000)
    assert abs(np.linalg.det(I2) ** (-1 / Mm.Pt) / np.linalg.det(Iq) ** (-1 / Mm.Pt) - 1) < 0.08


def test_inputs_and_shapes():
    Mm = Toy([1, 3, 0], [1, 1, 1], [0.5, 0.4, 0])
    rng = np.random.default_rng(3)
    X = rng.standard_normal((3, 2, 3))
    Y = all_sequences(2, 3)
    Z = rng.standard_normal((2, 100, 2))
    mu = np.array([0.3, -0.2, 0.5])
    I, dg, S = panelis(Mm, X, mu, [0.5, 0.4], Y, True, Z, 8)
    assert I.shape == (5, 5) and S.shape == (2, 8, 5) and dg.pooled.shape == (5, 5)
    assert abs(dg.wy.sum() - 1) < 1e-12 and np.all(np.linalg.eigvalsh(dg.pooled) > -1e-12)
    # an odd number of draws is rounded down to an even one, at least 8; sequences may come as floating-point numbers
    for Rh, Yv in ((9, Y), (3, Y), (8.0, Y.astype(float))):
        I2, dg2, S2 = panelis(Mm, X, mu, [0.5, 0.4], Yv, True, Z, Rh)
        assert np.array_equal(I2, I) and np.array_equal(S2, S) and dg2.ess == dg.ess
    # a spread of zero is kept away from zero, relative to its prior
    I3 = panelis(Mm, X, mu, [0.0, 0.4], Y, True, Z, 8)[0]
    assert np.all(np.isfinite(I3))
    # the delegate of the package
    from dcedesign import panel

    I4, dg4, S4 = panel.panelis(Mm, X, mu, [0.5, 0.4], Y, True, Z, 8)
    assert np.array_equal(I4, I) and isinstance(dg4, _panelis.ISDiag) and np.array_equal(S4, S)
    with pytest.raises(ValueError):
        panelis(Mm, X, mu, [0.5, 0.4], Y + 1, True, Z, 8)               # alternatives are 0 .. J-1
    with pytest.raises(ValueError):
        panelis(Mm, X, mu, [0.5, 0.4], Y[:, :2], True, Z, 8)
    with pytest.raises(ValueError):
        panelis(Mm, X, mu, [0.5, 0.4], Y, True, Z[:, :, :1], 8)


def test_chunks_decide_only_through_the_newton_search(monkeypatch):
    """Every sequence in a chunk of its own, so that each stops when it has converged itself. Normal coefficients:
    the search converges quadratically and nothing visible changes. Other distributions: it converges linearly,
    the sequences stop after different numbers of steps, and the result moves far above rounding (and far below the
    simulation noise), which is why the chunks have to be MATLAB's."""
    rng = np.random.default_rng(11)
    T, J = 5, 3
    Y = all_sequences(J, T)
    Z = rng.standard_normal((2, 4096, 2))
    out = {}
    for label, rdist in (("normal", [1, 1, 0]), ("other", [2, 3, 0])):
        Mm = Toy(rdist, [1, 1, 1], [0.5, 0.6, 0])
        X = rng.integers(0, 3, size=(T, J, 3)).astype(float)
        mu = np.array([-0.5, 0.4, 0.3])
        ref_I = panelis(Mm, X, mu, [0.5, 0.6], Y, True, Z, 16)[0]
        monkeypatch.setattr(_panelis, "chunk_size", lambda J, T, Rh: 1)
        other_I = panelis(Mm, X, mu, [0.5, 0.6], Y, True, Z, 16)[0]
        monkeypatch.undo()
        out[label] = np.max(np.abs(other_I - ref_I)) / np.max(np.abs(ref_I))
    assert out["normal"] < 1e-10, out          # measured: 3e-14
    assert 1e-9 < out["other"] < 1e-3, out     # measured: 1e-7
