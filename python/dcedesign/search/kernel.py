"""The innermost computations of the search, behind one small boundary.

Everything the local search computes about candidate designs goes through the
functions of this module:

    plan(model, criterion, d)     constants of one model for the functions below
    criterion(In, pl)             criterion of a batch of information matrices
    moved(It, QI, Is, ...)        information matrices of the design after each candidate move
    first_order(G, QI, Is)        first-order value of every (row, level) of a column, and of the present rows
    gradient(It, pl)              gradient of the criterion with respect to the information

They are plain numpy, take and return ordinary arrays and keep no state. That
is the place where compiled code could enter later (a C extension, numba): a
replacement of ``criterion`` and ``moved`` (or of this module) changes nothing
in the search logic of localsearch.py. ``criterion`` returns the numbers of
``crit.crit`` (the port of dd_crit, which is the reference); tests/test_s2_kernel.py
compares the two.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Optional

import numpy as np

from .. import crit as _crit
from ..laplace import lapinfo as _lapinfo


@dataclass
class Plan:
    """Constants of one model and criterion (see ``plan``)."""

    model: Any
    criterion: str
    general: bool                       # Laplace surrogate of a panel model: laplace.lapinfo comes before the criterion
    keep: Optional[np.ndarray]          # 'known' parameters left out: the rows and columns that stay; None = all
    nuis: Optional[np.ndarray]          # nuisance parameters (positions among the kept ones); None = none
    e: np.ndarray                       # parameters in the criterion (positions among the kept ones)
    Pe: int
    xs: Optional[np.ndarray]            # size of the regressors of the kept parameters (for the test of the pivots)
    xsn: Optional[np.ndarray]           # the same for the nuisance parameters
    xs2: Optional[np.ndarray]           # their squares
    xsn2: Optional[np.ndarray]
    stat: str
    V: Optional[np.ndarray] = None      # 'c' and 's': the vectors of crit.critvec for the kept parameters, in the units of their regressors
    w: Optional[np.ndarray] = None      # weights of the terms
    unit: Optional[np.ndarray] = None   # outer product of xs
    draws: Any = None                   # the draws of the model


def plan(model, criterion: str, draws: Any = None) -> Plan:
    """Work out once per search what ``crit.crit`` works out at every call.

    draws: the draws of the model; the C-error and the S-error depend on them.
    """
    if criterion not in ("d", "a", "c", "s"):
        raise ValueError("criterion must be 'd', 'a', 'c' or 's'")
    eff = np.asarray(model.eff, dtype=bool)
    xs = np.asarray(model.xs, dtype=float)
    keep = None
    if not eff.all() and model.exMode == "known":
        keep = np.flatnonzero(eff)
        xs = xs[eff] if xs.size else xs
        eff = np.ones(keep.size, dtype=bool)
    nuis = None if eff.all() else np.flatnonzero(~eff)
    xs = xs if xs.size > 0 else None
    xsn = xs[nuis] if (xs is not None and nuis is not None) else None
    V = w = unit = None
    if criterion in ("c", "s"):
        terms = _crit.critvec(model, criterion, draws)
        V = terms.A if keep is None else terms.A[:, keep]
        V = V / xs[:, None]
        w = terms.w
        unit = np.outer(xs, xs)
    return Plan(model=model, criterion=criterion, general=model.lap is not None, keep=keep, nuis=nuis,
                e=np.flatnonzero(eff), Pe=model.Peff, xs=xs, xsn=xsn, xs2=None if xs is None else xs ** 2,
                xsn2=None if xsn is None else xsn ** 2, stat=model.stat, V=V, w=w, unit=unit, draws=draws)


def criterion(In: np.ndarray, pl: Plan):
    """Criterion of n candidate designs: In [n, R, Pt, Pt] -> (f [n], fr [n, R]), the two outputs of ``crit.crit``.

    f is the summary over the prior draws, fr the value for every draw. One
    batched Cholesky factorisation gives the log-determinants of all matrices
    (``crit.logdet_fast``; the elimination of ``crit.logdet`` decides when a
    matrix of the batch is singular or nearly so).
    """
    A = In
    if pl.general:
        A = _lapinfo(In, pl.model)          # surrogate of a panel model: In is the sum of multinomial-logit informations
    if pl.keep is not None:
        A = A[:, :, pl.keep[:, None], pl.keep[None, :]]
    ld = _crit.logdet_fast(A, pl.xs, pl.xs2)                # [n, R]
    with np.errstate(all="ignore"):
        if pl.criterion == "d":
            if pl.nuis is not None:
                ldn = _crit.logdet_fast(A[:, :, pl.nuis[:, None], pl.nuis[None, :]], pl.xsn, pl.xsn2)
                valid = np.isfinite(ld) & np.isfinite(ldn)
                ld = np.where(valid, ld - np.where(valid, ldn, 0.0), -np.inf)
            fr = np.exp(-ld / pl.Pe)
        elif pl.V is not None:
            fr = _terms(A, ld, pl)
        else:
            ok = np.isfinite(ld)
            try:
                if ok.all():
                    fr = np.linalg.inv(A)[:, :, pl.e, pl.e].sum(axis=-1) / pl.Pe
                else:
                    fr = np.full(ld.shape, np.inf)
                    if ok.any():
                        fr[ok] = np.linalg.inv(A[ok])[:, pl.e, pl.e].sum(axis=-1) / pl.Pe
            except np.linalg.LinAlgError:
                return _crit.crit(In, pl.model, pl.criterion)
        R = fr.shape[1]
        if pl.stat == "median":
            return np.median(fr, axis=1), fr
        if pl.stat == "midmean":            # geometric mean of the middle half of the draws
            lf = np.sort(np.log(fr), axis=1)
            return np.exp(np.mean(lf[:, R // 4: -(-3 * R // 4)], axis=1)), fr
        if R == 1:
            return fr[:, 0], fr
        return np.mean(fr, axis=1), fr


def _terms(A: np.ndarray, ld: np.ndarray, pl: Plan) -> np.ndarray:
    """The C-error or the S-error of every design and draw [n, R] (the branch 'c', 's' of ``crit.crit``).

    A [n, R, Pk, Pk]; pages with ld = -inf are not identified and give inf.
    A search on a few prior draws (``moved`` with nr) uses the first draws,
    so their vectors are the first pages of pl.V.
    """
    R = A.shape[1]
    V = pl.V
    if V.shape[2] == 0:
        return np.full(ld.shape, np.nan)
    if V.shape[0] > 1 and V.shape[0] != R:
        V = V.mean(axis=0, keepdims=True) if pl.general else V[:R]
    ok = np.isfinite(ld)
    some = not ok.all()
    if some:
        A = A.copy()
        A[~ok] = np.diag(np.diag(pl.unit))  # any matrix that can be factorised: the value is replaced below
    # a' * inv(I) * a = |z|^2 with L*z = a, L the Cholesky factor of I in the units of the regressors: one column of L
    # at a time for all matrices, which is several times faster than their inverses
    try:
        Lc = np.linalg.cholesky(A / pl.unit)
    except np.linalg.LinAlgError:
        Om = np.linalg.inv(A / pl.unit)
        t = (V * (Om @ V)).sum(axis=-2)
    else:
        P = A.shape[-1]
        Z = np.empty(A.shape[:2] + V.shape[1:])
        for j in range(P):
            z = V[:, j]                     # [1 or R, K]
            if j:
                z = z - (Lc[:, :, j, None, :j] @ Z[:, :, :j])[:, :, 0]
            Z[:, :, j] = z / Lc[:, :, j, j, None]
        t = (Z * Z).sum(axis=-2)
    fr = t @ pl.w if pl.criterion == "c" else t.max(axis=-1)
    if some:
        fr[~ok] = np.inf
    return fr


def moved(It: np.ndarray, QI: np.ndarray, Is: np.ndarray, posA: np.ndarray, rowA: np.ndarray,
          posB: np.ndarray, rowB: np.ndarray, swap: Optional[np.ndarray] = None, nr: Optional[int] = None) -> np.ndarray:
    """Information of the design after each of n candidate moves: [n, R, Pt, Pt].

    It [R, Pt, Pt]: the present design. Is [S, R, Pt, Pt]: its rows. QI
    [Lk * S, R, Pt, Pt]: every row with every level of the column that is
    changed (row s with level l at position l * S + s). Move i puts the task at
    position posA[i] in the place of row rowA[i], and, where swap[i] is true
    (None: in every move), the task at posB[i] in the place of row rowB[i].
    nr: only the first nr prior draws (screening).

    The order of the additions is that of dd_localsearch, so that the sums
    agree with MATLAB's to the last bit where the terms do.
    """
    if nr is not None and nr < It.shape[0]:
        It, QI, Is = It[:nr], QI[:, :nr], Is[:, :nr]
    In = QI[posA]
    In += It
    In -= Is[rowA]
    if swap is None:
        In += QI[posB]
        In -= Is[rowB]
    elif swap.any():
        In[swap] = In[swap] + QI[posB[swap]] - Is[rowB[swap]]
    return In


def first_order(G: np.ndarray, QI: np.ndarray, Is: Optional[np.ndarray] = None):
    """Inner products of the gradient G [R, Pt, Pt] with the stacks QI [n, ...] and Is [S, ...] (inner in dd_localsearch).

    Returns (gN [n], gO [S] or None): the first-order change of the criterion
    by a move is gN of the task that comes in minus gO of the row that goes.
    """
    g = G.ravel()
    gN = QI.reshape(QI.shape[0], -1) @ g
    gO = None if Is is None else Is.reshape(Is.shape[0], -1) @ g
    return gN, gO


def gradient(It: np.ndarray, pl: Plan, fr: Optional[np.ndarray] = None) -> Optional[np.ndarray]:
    """Gradient of the criterion of one design, It [R, Pt, Pt] -> G [R, Pt, Pt]; None when it is not identified for some draw.

    fr [R]: the criterion of every draw for this It (second output of ``criterion``), when it is at hand.
    """
    return _crit.critgrad(It, pl.model, pl.criterion, fr, pl.draws)
