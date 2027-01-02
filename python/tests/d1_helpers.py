"""Helpers of the tests of work package M2-D1 (draws): the reference files of tests/reference/d1 in the Python layout."""
from __future__ import annotations

import json
import os
from functools import lru_cache
from types import SimpleNamespace

import numpy as np
from scipy.special import ndtr

import reference as ref

D1 = os.path.join(ref.REF, "d1")


def have_d1() -> bool:
    return os.path.isfile(os.path.join(D1, "draws.json")) and os.path.isfile(os.path.join(D1, "evaluate.json"))


@lru_cache(maxsize=None)
def d1(name: str) -> dict:
    with open(os.path.join(D1, name + ".json"), encoding="utf-8") as f:
        return json.load(f)


def same(a, b, rtol: float = 1e-10, atol: float = 1e-13) -> bool:
    """Equal element by element (not only relative to the largest element, as reference.close)."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    return a.shape == b.shape and bool(np.all(np.abs(a - b) <= atol + rtol * np.abs(b)))


def worst(a, b) -> float:
    """Largest difference relative to max(|b|, 1e-3) (for messages)."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.shape != b.shape:
        return float("inf")
    return float(np.max(np.abs(a - b) / np.maximum(np.abs(b), 1e-3), initial=0.0))


def model_of(q: dict) -> SimpleNamespace:
    """A hand-made model of draws.json: the fields that draws, betas and beta0 read."""
    Mm = SimpleNamespace(name="m", type=q["type"], stat=q["stat"], P=int(q["P"]), Pr=int(q["Pr"]), lap=None, pcov=None)
    for f in ("b0", "bdist", "ba", "bb", "rdist", "rsign", "s0", "sdist", "sa", "sb"):
        setattr(Mm, f, ref.vec(q[f]))
    Mm.ridx = ref.idx(q["ridx"])
    Mm.Pt = Mm.P + Mm.Pr
    return Mm


def compiled_of(s: dict) -> SimpleNamespace:
    """The hand-made compiled specification of one set of draws.json."""
    models = [model_of(q) for q in s["models"]]
    return SimpleNamespace(M=len(models), S=int(s["S"]), model=models)


def pages(x, last: int) -> np.ndarray:
    """MATLAB (rows, draws, R) as numpy [R, draws, rows]; a missing third dimension has size 1."""
    a = ref.arr(x)
    if a.size == 0 and a.ndim == 2 and a.shape == (0, 0):
        return None
    if a.ndim == 2:
        a = a[:, :, None]
    return np.transpose(a, (2, 1, 0))


def matlab_draws(w: dict) -> SimpleNamespace:
    """One element of MATLAB's DR in the Python layout (None where MATLAB has an empty array of size 0-by-0)."""
    def get(name):
        a = ref.arr(w[name])
        return None if a.shape == (0, 0) else a.astype(float)

    out = SimpleNamespace(R=int(w["R"]), nIS=int(w["nIS"]), fill=bool(w["fill"]))
    out.B = ref.arr(w["B"]).astype(float).T
    out.Sg = ref.arr(w["Sg"]).astype(float).T
    eta = get("eta")
    out.eta = None if eta is None else eta.T
    etaSim = get("etaSim")
    out.etaSim = None if etaSim is None else etaSim.T
    out.uSim = get("uSim")
    for f in ("Beta", "dmu", "dsig"):
        setattr(out, f, pages(w[f], 0) if f in w else None)
    return out


def strata_ok(u) -> bool:
    """n = 2^k points of a scrambled Sobol sequence: every dimension has one point in each of n equal intervals."""
    u = np.asarray(u, dtype=float)
    n = u.shape[0]
    cells = np.sort(np.floor(u * n).astype(int), axis=0)
    return bool(np.all(cells == np.arange(n)[:, None]))


def cdf_of_eta(eta, model) -> np.ndarray:
    """The uniform points behind standardised draws [n, Pr]: the distribution function of every random coefficient."""
    eta = np.asarray(eta, dtype=float)
    u = np.zeros_like(eta)
    for i, p in enumerate(model.ridx):
        e = eta[:, i]
        kind = int(model.rdist[p])
        if kind in (1, 2):
            u[:, i] = ndtr(e)
        elif kind == 3:
            u[:, i] = (e + 1) / 2
        else:
            u[:, i] = np.where(e < 0, (e + 1) ** 2 / 2, 1 - (1 - e) ** 2 / 2)
    return u


def cdf_of_prior(x, dist: int, a: float, b: float) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    return ndtr((x - a) / b) if dist == 1 else (x - a) / (b - a)
