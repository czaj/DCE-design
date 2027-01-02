"""Coefficients that no design can tell apart. Port of private/dd_identify.m. Work package M6-A2.

``identify`` is the check; ``require_identified`` is what ``dce_design`` does
with it before a search. ``rref`` and ``rat`` are MATLAB's functions of these
names, ported step by step: the texts of the messages depend on which
columns ``rref`` takes as pivots and on its tolerance.
"""
from __future__ import annotations

import math
from typing import Optional

import numpy as np

from ._matlab import MatlabMT, mround
from .errors import DceError
from .feasible import rowok
from .regressors import X as _X

_EPS = float(np.finfo(float).eps)
_REALMIN = float(np.finfo(float).tiny)
_FLINTMAX = 2.0 ** 53
#: Up to this many possible tasks all of them are listed; above it 4000 are drawn (dd_identify.m, lines 25 and 28).
LIST_MAX = 2e4
SAMPLE = 4000


def rat(X, tol: Optional[float] = None):
    """MATLAB's ``[N, D] = rat(X, tol)``: continued fractions N./D that approximate X to within tol.

    The default tolerance is ``1e-6 * norm(X(:), 1)`` over the finite
    elements. Every step rounds to the nearest whole number, halves away
    from zero. Returns (N, D) with the shape of X; for an element that is
    not finite D is 0 and N its sign (0 for NaN), as in MATLAB.
    """
    X = np.asarray(X, dtype=float)
    if tol is None:
        tol = 1e-6 * float(np.sum(np.abs(X[np.isfinite(X)])))
    N = np.zeros(X.shape)
    D = np.zeros(X.shape)
    for j, x0 in np.ndenumerate(X):
        x0 = float(x0)
        if not math.isfinite(x0):
            N[j] = 0.0 if math.isnan(x0) else math.copysign(1.0, x0)
            continue
        stop = max(tol, float(np.spacing(abs(x0))))
        x = x0
        n1, n0, d1, d0 = 1.0, 0.0, 0.0, 1.0          # numerator and denominator of this and the previous step
        while True:
            d = float(mround(x))
            x = x - d
            n1, n0 = n1 * d + n0, n1
            d1, d0 = d1 * d + d0, d1
            if x == 0 or (d1 != 0 and abs(n1 / d1 - x0) <= stop):
                break
            x = 1.0 / x
        sgn = (d1 > 0) - (d1 < 0)
        N[j] = n1 / sgn if sgn else math.copysign(math.inf, n1) if n1 else math.nan
        D[j] = abs(d1)
    return N, D


def rref(A, tol: Optional[float] = None, pivots: bool = False):
    """MATLAB's ``rref``: reduced row echelon form by Gauss-Jordan elimination with partial pivoting.

    A column whose largest remaining element is at most ``tol`` (default
    ``max(m, n) * eps * norm(A, inf)``) is set to zero and gets no pivot. A
    matrix whose elements are all ratios of small whole numbers (``rat``
    gives them back exactly) is returned as such ratios, as MATLAB does.
    With ``pivots`` also the pivot columns (0-based) are returned.
    """
    A = np.array(A, dtype=float)
    if A.ndim != 2:
        raise ValueError("rref: a matrix is expected")
    m, n = A.shape
    with np.errstate(divide="ignore", invalid="ignore"):
        num, den = rat(A)
        rats = bool(np.array_equal(A, num / den))
    if tol is None:
        tol = max(m, n) * _EPS * (float(np.max(np.sum(np.abs(A), axis=1))) if A.size else 0.0)
    i = j = 0
    jb = []
    while i < m and j < n:
        k = i + int(np.argmax(np.abs(A[i:, j])))        # the first of the largest elements, as MATLAB's max
        if abs(A[k, j]) <= tol:
            A[i:, j] = 0.0                               # the column is negligible
            j += 1
            continue
        jb.append(j)
        A[[i, k], j:] = A[[k, i], j:]
        A[i, j:] = A[i, j:] / A[i, j]
        for r in range(m):
            if r != i:
                A[r, j:] = A[r, j:] - A[r, j] * A[i, j:]
        i += 1
        j += 1
    if rats:
        with np.errstate(divide="ignore", invalid="ignore"):
            num, den = rat(A)
            A = num / den
    return (A, np.asarray(jb, dtype=np.int64)) if pivots else A


def all_tasks(L) -> np.ndarray:
    """Every combination of levels, the first column varying fastest (MATLAB's ndgrid order); level indices [n, K]."""
    L = [int(v) for v in np.asarray(L).ravel()]
    n = int(np.prod(L)) if L else 0
    D = np.zeros((n, len(L)), dtype=np.int64)
    rep = 1
    for k, lk in enumerate(L):
        D[:, k] = (np.arange(n) // rep) % lk
        rep *= lk
    return D


def _term(c: float, name: str, first: bool) -> str:
    sgn = "+"
    if c < 0:
        sgn = "-"
    if first and c > 0:
        sgn = ""
    a = abs(c)
    if abs(a - 1) < 1e-9:
        return ("%s %s" % (sgn, name)).strip()
    return ("%s %.4g x %s" % (sgn, a, name)).strip()


def identify(C, D: Optional[np.ndarray] = None):
    """Look for combinations of regressors that are the same in every alternative of every feasible task (dd_identify).

    Without ``D`` the feasible choice tasks of the compiled specification are
    used: all of them when the possible tasks can be listed (at most 20000),
    otherwise the feasible ones among 4000 random tasks (MATLAB's stream
    with seed 4711, so the same tasks). For every model with a positive
    weight the coefficients that are estimated and enter utility additively
    are checked (not those taken as known, not lognormal ones; of random
    coefficients the means, not the spreads). A combination of their
    regressors that is the same in every alternative of every task means
    that no design can tell these coefficients apart: a constant of the
    status quo next to a dummy coded attribute whose base level only the
    status quo has, or the main effect of a scenario variable.

    Returns ``(msg, stop)``, two lists of texts. ``msg``: one or two
    messages per model, for the advice (warnings). ``stop``: the subset that
    is certain: all feasible tasks were listed and the dependency holds
    exactly in whole numbers (the weights of the coefficients, or a multiple
    of them up to 24 times, are whole, and the sum is exactly zero in integer
    arithmetic). Only these stop a search (``dce:search:notIdentified``, see
    ``require_identified``); a dependency found in a sample, or only
    numerically, is a warning, and the information matrix of the design
    decides. When all feasible tasks are listed and they give fewer
    independent choice observations than the model has coefficients, ``msg``
    says so (no stop: the search reports the number of tasks first).

    With ``D`` (level indices [n, K], 0-based) those tasks are used as they
    are, and nothing is certain. Empty lists do not prove that a given
    design identifies the model.
    """
    msg: list = []
    stop: list = []
    given = D is not None
    n_all = float(np.prod(np.asarray(C.L, dtype=float)))
    complete = (not given) and n_all <= LIST_MAX
    if given:
        D = np.asarray(D)
        if D.ndim == 1:
            D = D.reshape(1, -1)
        D = D.astype(np.int64)
    else:
        if n_all <= LIST_MAX:
            D = all_tasks(C.L)
        else:
            rs = MatlabMT(4711)             # the same 4000 random tasks as in MATLAB
            D = np.column_stack([rs.randi(int(C.L[k]), SAMPLE) - 1 for k in range(C.K)])
        D = D[rowok(C, D)]
    n = D.shape[0]
    for m, Mm in enumerate(C.model):
        if C.w[m] == 0:
            continue
        keep = np.asarray(Mm.rdist).ravel() != 2
        if Mm.exMode == "known":
            keep = keep & np.asarray(Mm.eff, dtype=bool).ravel()[:Mm.P]
        P = int(np.count_nonzero(keep))
        if P == 0:
            continue
        if n * (Mm.J - 1) < P:
            # too few tasks to look for dependencies; when these are all the feasible tasks, no design has more
            if complete and n > 0:
                msg.append("Model %s cannot be identified by any design: its %d coefficients need at least %d independent choice "
                           "observations, but the %d feasible choice task(s) give at most %d (%d alternatives, one difference less in "
                           "each task). Relax the constraints, add levels or attributes, or drop coefficients."
                           % (Mm.name, P, P, n, n * (Mm.J - 1), Mm.J))
            continue
        labels = [nm for nm, k in zip(Mm.parNames, keep) if k]
        Xk = _X(Mm, D)[:, :, keep]
        # differences from the first alternative, one row per task and alternative
        Xd = (Xk[:, 1:, :] - Xk[:, :1, :]).reshape(n * (Mm.J - 1), P)
        sc = np.max(np.abs(Xd), axis=0)
        sc[sc == 0] = 1.0
        Xs = Xd / sc
        _, s, Vh = np.linalg.svd(Xs, full_matrices=False)
        null = s <= 1e-9 * max(s[0], _REALMIN)
        if not null.any():
            continue
        B = rref(Vh[null] / sc)             # one dependency per row, in the units of the regressors
        part = []
        soft = []
        certified = []
        whole = bool(np.all(Xd == np.trunc(Xd)))
        big = float(np.max(np.abs(Xd)))
        for row in B:
            top = float(np.max(np.abs(row)))
            if not top > 0:
                # rref emptied the row (regressors of very different size next to another dependency)
                continue
            c = row / top
            # which coefficients are part of the dependency is decided where every regressor has size one:
            # in the units of the regressors a weight can be tiny only because its regressor is large
            cs = np.abs(row) * sc
            inside = cs > 1e-7 * np.max(cs)
            idx = np.flatnonzero(inside)
            zz = c / np.min(np.abs(c[idx]))                 # the smallest coefficient of the dependency becomes 1
            zz[~inside] = 0.0
            # whole numbers: these weights, or a small multiple of them (3 and -2 are 1.5 and -1 here, and whole when doubled)
            z = None
            for q in range(1, 25):
                if np.max(np.abs(q * zz - mround(q * zz))) < 1e-6:
                    z = mround(q * zz)
                    break
            certified.append(bool(
                complete and z is not None and whole
                and big * float(np.sum(np.abs(z))) < _FLINTMAX / 2 and np.all(Xd @ z == 0)))
            if idx.size == 1:
                name = labels[idx[0]]
                part.append("%s has no variation between the alternatives of any feasible choice task (its regressor is the same in "
                            "all of them), so no design can estimate it" % name)
                soft.append("%s has no variation between the alternatives" % name)
            else:
                c = c / c[idx[0]]
                terms = " ".join(_term(float(c[q]), labels[q], q == idx[0]) for q in idx).strip()
                part.append("%s cannot be told apart: the regressors of %s add up to the same value in every alternative of every "
                            "feasible choice task" % (", ".join(labels[q] for q in idx), terms))
                soft.append("the regressors of %s add up to (nearly) the same value in every alternative" % terms)
        if any(certified):
            stop.append("Model %s is not identified by any design: %s. Drop one of these coefficients or change the levels. The "
                        "usual cause is a constant next to a dummy coded attribute whose base level only that alternative takes, or an "
                        "effect of a scenario variable that is not interacted with an attribute."
                        % (Mm.name, "; ".join(p for p, ok in zip(part, certified) if ok)))
            msg.append(stop[-1])
        if not all(certified):
            msg.append("Model %s may not be identified: in the %d feasible choice tasks that were checked (%s) %s. If that holds for "
                       "every task, no design can tell these coefficients apart. Check the coding; the information matrix of the "
                       "design decides."
                       % (Mm.name, n, "all of them" if complete else "a sample",
                          "; ".join(p for p, ok in zip(soft, certified) if not ok)))
    return msg, stop


def require_identified(C) -> None:
    """Raise ``dce:search:notIdentified`` when the check is certain that no design identifies a model.

    What ``dce_design`` does before it searches (dce_design.m, lines 94 to
    97): the certain messages of ``identify``, joined by a space.
    """
    _, stop = identify(C)
    if stop:
        raise DceError("search:notIdentified", "%s", " ".join(stop))
