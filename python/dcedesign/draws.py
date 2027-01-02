"""Prior and random-coefficient draws. Port of private/dd_draws.m.

For every model: draws of the Bayesian priors (``B``, ``Sg``), standardised
draws of the random coefficients (``eta``) with the coefficients of the
individuals they give (``Beta``, ``dmu``, ``dsig``), simulated respondents of a
panel model (``etaSim``, ``uSim``) and the pools of normal points for
importance sampling (``zIS``, ``nIS``). Everything is determined by the seed
and the number of the model; no stream depends on another one.

How the numbers relate to MATLAB's (port_notes/mixedlogit.md, section 2):

* ``DrawType = 'halton'``: the quasi-random points are MATLAB's, number for
  number (``_matlab.halton_points``), so the prior draws, ``eta`` and
  ``etaSim``, and everything computed from them, are the same in both languages.
* ``DrawType = 'sobol'`` (the default): scrambled Sobol points of
  ``scipy.stats.qmc``. MATLAB's scrambling has no public definition, so these
  are other points of the same kind; results agree statistically.
* ``uSim`` comes from the Mersenne Twister with MATLAB's seed and is MATLAB's
  for either draw type (``_matlab.MatlabMT``).
* ``zIS`` holds standard normal numbers of numpy (MATLAB's ``randn`` is not
  reproduced): independent pseudo-random numbers in both languages.

The transformations of the uniform points (normal quantile through
``erfcinv``, as in MATLAB) and all shapes are those of dd_draws; arrays have
the layout of python/PLAN.md, section 4.1 (draws first).
"""
from __future__ import annotations

import copy
import math
import warnings
from dataclasses import dataclass, replace
from typing import Any, Callable, Mapping, Optional, Sequence

import numpy as np
from scipy.special import erfcinv
from scipy.stats import qmc

from . import rng
from ._matlab import MatlabMT, halton_points
from .betas import beta0, betas
from .crit import critvec

# MATLAB's seed of a stream of model m (1-based): seed + factor * m + offset (dd_draws). Its fifth stream,
# the pools of normal numbers (49979687, 4), has no counterpart here: they come from rng.stream.
_MATLAB_SEED = {rng.PRIOR: (7919, 0), rng.COEF: (104729, 1), rng.RESPONDENTS: (15485863, 2), rng.CHOICES: (32452843, 3)}
POOL = 2 ** 17              # points in each of the two pools of zIS, as in MATLAB
SOBOL_MAX_DIM = 1111        # MATLAB's sobolset has no more dimensions; beyond, dd_draws uses Halton points
U_MIN = 1e-10               # uniform points are kept inside [U_MIN, 1 - U_MIN]: the normal quantile stays finite


@dataclass
class Draws:
    """The draws of one model (MATLAB: DR(m)). Draws come first in every array."""

    R: int                                  # number of prior draws; 1 when the priors are fixed or stat is 'fixed'
    B: np.ndarray                           # [R, P] coefficients (means, for random coefficients)
    Sg: Optional[np.ndarray] = None         # [R, Pr] spreads of the random coefficients (None for a Laplace surrogate)
    Beta: Optional[np.ndarray] = None       # [R, Rr, P] individual coefficients (rp, rppanel)
    dmu: Optional[np.ndarray] = None        # [R, Rr, P]
    dsig: Optional[np.ndarray] = None       # [R, Rr, Pr]
    eta: Optional[np.ndarray] = None        # [Rr, Pr] standardised random-coefficient draws
    etaSim: Optional[np.ndarray] = None     # [nSim, Pr] simulated respondents (rppanel)
    uSim: Optional[np.ndarray] = None       # [nSim, S] uniforms that decide their choices
    zIS: Optional[np.ndarray] = None        # [2, M, Pr] two pools of standard normal points (importance sampling)
    nIS: int = 0                            # draws per choice sequence and pool
    fill: bool = False                      # reported values: more draws per sequence where the sequences are few
    Bm: Optional[np.ndarray] = None         # [R0, P] the prior draws of the means as they are (B can hold something else: a surrogate)
    Sm: Optional[np.ndarray] = None         # [R0, Pr] the prior draws of the spreads
    cv: Any = None                          # model with criterion 'c' or 's': its terms (crit.Terms)


# ---------------------------------------------------------------------------- uniform points
def _sobol(d: int, gen: np.random.Generator):
    try:
        return qmc.Sobol(d, scramble=True, rng=gen)
    except TypeError:                       # SciPy before 1.15 names the argument seed
        return qmc.Sobol(d, scramble=True, seed=gen)


def uniform_points(n: int, d: int, seed: int, method: str = "sobol", gen: Optional[np.random.Generator] = None) -> np.ndarray:
    """n-by-d quasi-random points in (0, 1), determined by seed (uniformPoints in dd_draws).

    'halton' (and, as in MATLAB, any method with more than 1111 dimensions):
    MATLAB's points for this seed, number for number: the Halton sequence
    with one random shift per dimension.
    'sobol': the first n points of a scrambled Sobol sequence of SciPy. The
    scrambling takes its random numbers from gen (a generator of
    ``rng.stream``); without gen from ``rng.stream(seed, rng.PRIOR)``.

    seed is the number MATLAB hands to uniformPoints, for model m (1-based)
    ``Seed + 7919*m`` for the priors, ``Seed + 104729*m + 1`` for the random
    coefficients and ``Seed + 15485863*m + 2`` for simulated respondents.
    """
    n, d = int(n), int(d)
    if d == 0 or n == 0:
        return np.zeros((n, d))
    if (method is not None and str(method).lower() not in ("sobol", "")) or d > SOBOL_MAX_DIM:
        return halton_points(n, d, seed)
    if gen is None:
        gen = rng.stream(seed, rng.PRIOR)
    with warnings.catch_warnings():
        # the numbers of draws need not be powers of two (1000 coefficient draws, 500 respondents)
        warnings.filterwarnings("ignore", message="The balance properties of Sobol", category=UserWarning)
        u = _sobol(d, gen).random(n)
    return np.minimum(np.maximum(u, U_MIN), 1 - U_MIN)


def _points(seed: int, method: str) -> Callable[[int, int, int, int], np.ndarray]:
    """The source of quasi-random points of ``draws``: f(n, d, purpose, m) for model m (0-based)."""

    def points(n: int, d: int, purpose: int, m: int) -> np.ndarray:
        factor, offset = _MATLAB_SEED[purpose]
        return uniform_points(n, d, seed + factor * (m + 1) + offset, method, rng.stream(seed, purpose, 0, m))

    return points


# ---------------------------------------------------------------------------- transformations
def _normal_quantile(u: np.ndarray) -> np.ndarray:
    return -np.sqrt(2) * erfcinv(2 * u)


def from_prior(u, dist: int, a: float, b: float) -> np.ndarray:
    """Draws of a prior from uniform points (fromPrior in dd_draws): normal(a, b) for dist 1, else uniform on a to b."""
    u = np.asarray(u, dtype=float)
    if dist == 1:
        return a - b * np.sqrt(2) * erfcinv(2 * u)
    return a + (b - a) * u


def standardise(u: np.ndarray, model) -> np.ndarray:
    """Standardised draws [n, Pr] of the random coefficients from uniform points [n, Pr] (standardise in dd_draws).

    normal and lognormal: standard normal; uniform: on (-1, 1); triangular:
    symmetric on (-1, 1). The coefficient is mean + spread * eta (dd_betas),
    so the spread of a uniform or triangular coefficient is its half-range.
    """
    u = np.asarray(u, dtype=float)
    n = u.shape[0]
    eta = np.zeros((n, model.Pr))
    for i, p in enumerate(np.asarray(model.ridx, dtype=int)):
        ui = u[:, i]
        kind = int(model.rdist[p])
        if kind in (1, 2):
            eta[:, i] = _normal_quantile(ui)
        elif kind == 3:
            eta[:, i] = 2 * ui - 1
        elif kind == 4:
            low = ui < 0.5
            t = np.zeros(n)
            t[low] = np.sqrt(2 * ui[low]) - 1
            t[~low] = 1 - np.sqrt(2 * (1 - ui[~low]))
            eta[:, i] = t
    return eta


def _correlate(Mm, u: np.ndarray, ib: np.ndarray, isp: np.ndarray, B: np.ndarray, Sg: np.ndarray) -> None:
    """The draws of a correlated normal prior (priorCovariance), written into B [R, P] and Sg [R, P].

    The factor L of the covariance matrix, V = L L', applied to the standard
    normal points of these parameters. Written as in ``from_prior``, so that
    a diagonal matrix gives the draws of independent normal priors bit for
    bit. u: the uniform points, one column for every coefficient of ib and
    then of isp.
    """
    pc = Mm.pcov
    col = [ib.size + int(np.flatnonzero(isp == p)[0]) if sp else int(np.flatnonzero(ib == p)[0]) for p, sp in zip(pc.par, pc.spread)]
    E = erfcinv(2 * u[:, col])
    for i, p in enumerate(pc.par):
        dev = np.zeros(u.shape[0])
        for j in np.flatnonzero(pc.L[i, :i + 1]):
            dev = dev + pc.L[i, j] * np.sqrt(2) * E[:, j]
        if pc.spread[i]:
            Sg[:, p] = np.maximum(Mm.s0[p] - dev, 1e-8 * Mm.s0[p])
        else:
            B[:, p] = Mm.b0[p] - dev


# ---------------------------------------------------------------------------- the draws of every model
def draws(C, nBayes, nRand: int, seed: int, method: Optional[str] = "sobol", nSim: int = 0, nIS: int = 0, *,
          points: Optional[Callable[[int, int, int, int], np.ndarray]] = None):
    """Prior and random-coefficient draws for every model (dd_draws).

    nBayes: prior draws, one number or one per model; nRand: draws of the
    random coefficients; seed: a non-negative integer; method: 'sobol' or
    'halton'; nSim: simulated respondents of panel models; nIS: importance
    draws per choice sequence, both pools together (0: no pools).

    Returns (DR, C): a list with one ``Draws`` per model, and the compiled
    specification. With a Laplace surrogate of a panel model (``Mm.lap``,
    made by ``search_model``) it is a copy in which ``lap.nOut`` and ``lap.t``
    are those of these draws (the argument is not changed); keep the pair
    together. For such a model ``B`` holds the coefficients of respondents,
    [nOut * nIn, P]: nOut prior draws (at most ``lap.nOutMax``) times
    nIn = 2 * ceil(lap.nIn / 2) coefficient draws in antithetic pairs, the
    prior draw varying fastest; ``R`` is their number and ``Sg`` is None.

    points: for tests. A function f(n, d, purpose, m) that returns the [n, d]
    uniform points of one stream of model m (0-based; purpose ``rng.PRIOR``,
    ``rng.COEF`` or ``rng.RESPONDENTS``) in place of the generator, so that
    MATLAB's points can be fed in.
    """
    method = "sobol" if method is None or method == "" else str(method).lower()
    seed = int(seed)
    nRand, nSim = int(nRand), int(nSim)
    nB = [int(v) for v in np.ravel(nBayes)]
    if len(nB) == 1:
        nB = nB * C.M
    if points is None:
        points = _points(seed, method)
    DR = []
    Cout = C
    for m, Mm in enumerate(C.model):
        b0 = np.asarray(Mm.b0, dtype=float)
        s0 = np.asarray(Mm.s0, dtype=float)
        ridx = np.asarray(Mm.ridx, dtype=int)
        ib = np.flatnonzero(Mm.bdist > 0)                       # coefficients with a Bayesian mean
        isp = ridx[Mm.sdist[ridx] > 0]                          # random coefficients with a Bayesian spread
        nd = ib.size + isp.size
        d = Draws(R=1, B=b0.reshape(1, -1).copy(), Sg=s0[ridx].reshape(1, -1))
        if nd > 0 and Mm.stat != "fixed":
            R = nB[m]
            if Mm.lap is not None:
                R = min(R, int(Mm.lap.nOutMax))
            # the dimensions of the point set: Bayesian means in the order of the coefficients, then Bayesian spreads
            u = points(R, nd, rng.PRIOR, m)
            B = np.tile(b0, (R, 1))
            Sg = np.tile(s0, (R, 1))
            for i, p in enumerate(ib):
                B[:, p] = from_prior(u[:, i], Mm.bdist[p], Mm.ba[p], Mm.bb[p])
            for i, p in enumerate(isp):
                # a normal prior can give a spread below zero; the smallest value is relative to its prior mean, so that it does not depend on units
                Sg[:, p] = np.maximum(from_prior(u[:, ib.size + i], Mm.sdist[p], Mm.sa[p], Mm.sb[p]), 1e-8 * s0[p])
            if Mm.pcov is not None:
                _correlate(Mm, u, ib, isp, B, Sg)
            d.R = R
            d.B = B
            d.Sg = Sg[:, ridx]
        _keep_prior(d, Mm)
        if Mm.lap is not None:
            # Laplace surrogate of a panel model: for every prior draw, coefficients of respondents
            # (antithetic pairs); prior draws vary fastest
            eta = standardise(points(int(math.ceil(Mm.lap.nIn / 2)), Mm.Pr, rng.COEF, m), Mm)
            eta = np.concatenate([eta, -eta])
            # the number of prior draws and the standard deviations belong to these draws: they go into the copy
            # of the specification that is returned (MATLAB: its second output), not into the caller's
            if Cout is C:
                Cout = copy.copy(C)
                Cout.model = list(C.model)
            Cout.model[m] = copy.copy(Mm)
            Cout.model[m].lap = replace(Mm.lap, nOut=d.R, t=d.Sg * np.asarray(Mm.lap.c, dtype=float).reshape(1, -1))
            Bl = np.stack([betas(Mm, d.B[r], d.Sg[r], eta)[0] for r in range(d.R)])     # [nOut, nIn, P]
            d.B = np.ascontiguousarray(Bl.transpose(1, 0, 2)).reshape(-1, Mm.P)         # row r + nOut * k: prior draw r, coefficient draw k
            d.R = d.B.shape[0]
            d.Sg = None
        elif Mm.type == "mnl" and np.any(Mm.rdist == 2):
            # multinomial-logit surrogate of a panel model (dd_searchmodel): a lognormal coefficient enters
            # with its own value (its median), not with the mean of the underlying normal
            d.B = beta0(Mm, d.B)
        if Mm.type != "mnl":
            d.eta = standardise(points(nRand, Mm.Pr, rng.COEF, m), Mm)
            parts = [betas(Mm, d.B[r], d.Sg[r], d.eta) for r in range(d.R)]
            d.Beta = np.stack([q[0] for q in parts])
            d.dmu = np.stack([q[1] for q in parts])
            d.dsig = np.stack([q[2] for q in parts])
            if Mm.type == "rppanel" and nSim > 0:
                d.etaSim = standardise(points(nSim, Mm.Pr, rng.RESPONDENTS, m), Mm)
                factor, offset = _MATLAB_SEED[rng.CHOICES]
                d.uSim = MatlabMT((seed + factor * (m + 1) + offset) % (2 ** 32 - 1)).rand(nSim, C.S)
            if Mm.type == "rppanel" and nIS > 0:
                if Mm.Pr > 0:           # without random coefficients there is nothing to integrate (MATLAB: an empty pool)
                    d.zIS = rng.stream(seed, rng.IMPORTANCE, 0, m).standard_normal((2, POOL, Mm.Pr))
                d.nIS = max(8, 2 * int(np.floor(nIS / 4)))
        DR.append(d)
    return DR, Cout


def _keep_prior(d: Draws, Mm) -> None:
    """The prior draws for the criteria that depend on the values of the parameters (dd_draws: Bm, Sm, cv).

    The C-error and the S-error take the prior draws as they are, before a
    surrogate replaces them, and for the criterion of the model the terms
    that follow from them (``crit.critvec``).
    """
    d.Bm = d.B
    d.Sm = d.Sg
    if getattr(Mm, "crit", "d") in ("c", "s"):
        d.cv = critvec(Mm, Mm.crit, d)


def sub_draws(d: Draws, rsub: Sequence[int]) -> Draws:
    """The draws restricted to the prior draws rsub (0-based) (subDraws in dd_designinfo and dd_candidates)."""
    rsub = np.asarray(rsub, dtype=int).ravel()
    out = replace(d, R=int(rsub.size), B=d.B[rsub])
    if d.Sg is not None:
        out.Sg = d.Sg[rsub]
    for f in ("Beta", "dmu", "dsig"):
        if getattr(d, f) is not None:
            setattr(out, f, getattr(d, f)[rsub])
    return out


def draws_from_matlab(obj: Mapping[str, Any], model) -> Draws:
    """A ``Draws`` object from what dce_dev_reference.m wrote (arrays in MATLAB's layout, already as numpy).

    obj: dict with R, B (P-by-R), Sg (Pr-by-R), eta (Pr-by-Rr), etaSim
    (Pr-by-nSim), uSim (nSim-by-S), nIS, fill; optionally zIS (Pr-by-M-by-2).
    """
    def get(name):
        a = obj.get(name)
        return None if a is None or np.size(a) == 0 else np.asarray(a, dtype=float)

    def per_draw(name):
        """A Pr-by-n array of MATLAB as [n, Pr]; with no random coefficient it is 0-by-n and still says how many draws there are."""
        a = obj.get(name)
        if a is None or np.ndim(a) != 2 or np.shape(a)[1] == 0:
            return None
        return np.asarray(a, dtype=float).reshape(np.shape(a)).T

    R = int(obj["R"])
    B = np.asarray(obj["B"], dtype=float).reshape(model.P, R, order="F").T
    Sg = get("Sg")
    Sg = np.zeros((R, 0)) if Sg is None else Sg.reshape(model.Pr, R, order="F").T
    d = Draws(R=R, B=B, Sg=Sg, nIS=int(obj.get("nIS", 0)), fill=bool(obj.get("fill", False)))
    _keep_prior(d, model)
    eta = per_draw("eta")
    if eta is not None:
        d.eta = eta
        out = [betas(model, B[r], Sg[r], d.eta) for r in range(R)]
        d.Beta = np.stack([q[0] for q in out])
        d.dmu = np.stack([q[1] for q in out])
        d.dsig = np.stack([q[2] for q in out])
    if per_draw("etaSim") is not None:
        d.etaSim = per_draw("etaSim")
        d.uSim = get("uSim")
    if get("zIS") is not None:
        d.zIS = np.transpose(get("zIS"), (2, 1, 0))
    return d
