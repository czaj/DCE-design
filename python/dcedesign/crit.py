"""Efficiency criteria. Ports of private/dd_logdet.m, private/dd_crit.m, private/dd_critvec.m and private/dd_critgrad.m."""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass
from typing import Any, Optional, Sequence

import numpy as np
import scipy.linalg

from .betas import beta0
from .errors import DceError


def logdet(A: np.ndarray, s: Optional[np.ndarray] = None) -> np.ndarray:
    """Log-determinants of a stack of symmetric matrices (dd_logdet).

    A [..., P, P]; the result has the leading shape. Matrices that are not
    positive definite give -inf. An LDL' elimination without pivoting,
    vectorised over the stack; it is the same sequence of operations as in
    MATLAB, so that the decisions "singular or not" agree.

    A pivot counts as zero when it is not above 1e-12 of the largest diagonal
    element. With s [P], the size of the regressor behind each row and column,
    a pivot is also accepted when it passes the same test in the matrix with
    rows and columns divided by s: an information matrix is then not taken for
    singular only because one attribute is in millions and another is 0/1. A
    pivot below 1e-25*s^2 is never accepted.
    """
    A = np.array(A, dtype=float, copy=True)
    lead = A.shape[:-2]
    P = A.shape[-1]
    A = A.reshape((-1, P, P))
    N = A.shape[0]
    ld = np.zeros(N)
    bad = np.zeros(N, dtype=bool)
    if P == 0:
        return ld.reshape(lead)
    diag = np.abs(np.einsum("njj->nj", A))
    scale = diag.max(axis=1)
    tol = np.repeat((1e-12 * scale)[:, None], P, axis=1)
    if s is not None and np.size(s) > 0:
        s2 = np.asarray(s, dtype=float).ravel() ** 2
        scale_s = (diag / s2).max(axis=1)
        tol = np.maximum(np.minimum(tol, 1e-12 * scale_s[:, None] * s2[None, :]), 1e-25 * s2[None, :])
    with np.errstate(all="ignore"):
        for j in range(P):
            d = A[:, j, j].copy()
            bad |= ~(d > tol[:, j])
            d[bad] = 1.0
            ld += np.log(d)
            if j < P - 1:
                v = A[:, j + 1:, j]
                A[:, j + 1:, j + 1:] -= v[:, :, None] * v[:, None, :] / d[:, None, None]
    ld[bad] = -np.inf
    return ld.reshape(lead)


@dataclass
class Terms:
    """The terms a_k' * Omega * a_k of the C-error or of the S-error of a model (``critvec``)."""

    crit: str
    A: np.ndarray                   # [R, Pt, K] the vectors a_k for every prior draw; R = 1 when they are the same for all
    w: np.ndarray                   # [K] weights of the terms (ones for 's')
    idx: np.ndarray                 # [K] the parameter behind every term (the numerator for 'c')


def critvec(model, criterion: str, d) -> Terms:
    """Terms of the C-error and of the S-error as linear combinations (dd_critvec).

    Both criteria are built from terms a_k' * Omega * a_k, Omega being the
    covariance matrix of the estimates for one replication of the design:

    'c'  a_k is the gradient of the k-th ratio -b[num] / b[cost] with respect
         to the parameters, so the term is its variance by the delta method;
         the C-error is the sum of the terms with their weights;
    's'  a_k = (1.96 / |theta_k|) * e_k for every parameter of the criterion
         (means and spreads) with a non-zero prior, so the term is the number
         of replications that gives it a t-ratio of 1.96; the S-error is the
         largest term.

    The vectors depend on the values of the parameters, i.e. on the prior
    draw: d are the draws of the model (``Draws.Bm`` and ``Draws.Sm``).

    A lognormal coefficient is sign*exp(m + s*z). Its parameter is m, its
    value in a ratio the median sign*exp(m) (``beta0``), and the derivative of
    that value with respect to m is the value itself.
    """
    if d is None or d.Bm is None:
        raise DceError("internal:draws", "The C-error and the S-error need the prior draws of the model (dd_draws).")
    cv = d.cv
    if cv is not None and cv.crit == criterion and cv.A.shape[1] == model.Pt:
        return cv
    P, Pt = model.P, model.Pt
    Bm = np.asarray(d.Bm, dtype=float)
    R = Bm.shape[0]
    with np.errstate(all="ignore"):
        if criterion == "s":
            th = Bm
            prior = np.asarray(model.b0, dtype=float)
            if Pt > P:
                th = np.concatenate([Bm, np.asarray(d.Sm, dtype=float).reshape(R, -1)], axis=1)
                prior = np.concatenate([prior, np.asarray(model.s0, dtype=float)[model.ridx]])
            idx = np.flatnonzero(np.asarray(model.eff, dtype=bool) & (prior != 0))
            if np.all(th[:, idx] == th[:1, idx]):
                R = 1
            A = np.zeros((R, Pt, idx.size))
            k = np.arange(idx.size)
            A[:, idx, k] = 1.96 / np.abs(th[:R, idx])
            return Terms("s", A, np.ones(idx.size), idx)
        W = model.wtp
        if W is None or not W.known:
            num = np.zeros(0, dtype=np.int64) if W is None else W.num
            return Terms("c", np.zeros((1, Pt, 0)), np.zeros(0) if W is None else W.w, num)
        c, idx = W.cost, np.asarray(W.num, dtype=np.int64)
        use = np.append(idx, c)
        if np.all(Bm[:, use] == Bm[:1, use]):
            Bm = Bm[:1]
            R = 1
        b = beta0(model, Bm)
        db = np.ones((R, P))                            # derivative of the value of a coefficient with respect to its parameter
        ln = np.asarray(model.rdist) == 2
        db[:, ln] = b[:, ln]
        A = np.zeros((R, Pt, idx.size))
        for k, p in enumerate(idx):
            A[:, p, k] = -db[:, p] / b[:, c]
            A[:, c, k] = b[:, p] * db[:, c] / b[:, c] ** 2
    return Terms("c", A, np.asarray(W.w, dtype=float), idx)


def _pages(A: np.ndarray, model, R: int, rsub: Optional[Sequence[int]] = None) -> np.ndarray:
    """The vectors of ``critvec`` that belong to an information array of R pages over the draws rsub (None: all).

    One page when the vectors are the same for every draw. For the Laplace
    surrogate of a panel model the pages are its prior draws; a subset of its
    draws, which ``laplace.lapinfo`` averages into one page, gets the average
    vectors (such subsets only rank moves).
    """
    if A.shape[0] == 1:
        return A
    lap = getattr(model, "lap", None) is not None
    if not lap and rsub is not None:
        A = A[np.asarray(rsub, dtype=np.int64)]
    if A.shape[0] != R:
        if lap and R == 1:
            return A.mean(axis=0, keepdims=True)
        raise DceError("internal:draws", "The information has %d pages, but the model has %d prior draws.", R, A.shape[0])
    return A


def crit(It: np.ndarray, model, criterion: str, d: Any = None, rsub: Optional[Sequence[int]] = None):
    """Efficiency criterion from information matrices (dd_crit).

    It [n, R, Pt, Pt]: n candidate designs, R prior draws. Returns f [n], the
    mean over the draws (or the median, or the geometric mean of the middle
    half; ``model.stat``) of the D-error ('d'), A-error ('a'), C-error ('c')
    or S-error ('s'), and fr [n, R] with the value for each draw. A draw for
    which the parameters are not identified gives inf. The criterion of a
    model is ``crit(It, model, model.crit, d)``.

    D-error = det(Omega)^(1/P), Omega = inv(I), for one respondent who answers
    every choice task. Parameters with ``model.eff`` false are left out: as
    nuisance parameters (Omega is the block of the full inverse) or as known
    constants (their rows and columns are dropped from I).

    C-error = sum of the variances of the willingness-to-pay ratios of
    ``model.wtp`` (delta method, with their weights); S-error = the largest
    number of replications of the design that a parameter of the criterion
    with a non-zero prior needs for a t-ratio of 1.96. Both depend on the
    values of the parameters, so they need the draws d of the model (from
    ``draws.draws``) and, when It holds only some of them, their numbers rsub.
    See ``critvec``. NaN when there is no term (no ratio; no non-zero prior).
    """
    if model.lap is not None:
        from .laplace import lapinfo

        It = lapinfo(It, model)         # surrogate of a panel model: It is the sum of multinomial-logit informations
    It = np.asarray(It, dtype=float)
    n, R = It.shape[0], It.shape[1]
    eff = np.asarray(model.eff, dtype=bool)
    all_in = bool(eff.all())
    xs = np.asarray(model.xs, dtype=float)
    terms = None
    if criterion in ("c", "s"):
        terms = critvec(model, criterion, d)
        V = _pages(terms.A, model, R, rsub)
    if not all_in and model.exMode == "known":
        if terms is not None:
            V = V[:, eff]                   # a known parameter has no variance
        It = It[:, :, eff][:, :, :, eff]
        xs = xs[eff]
        all_in = True
    Pe = model.Peff
    ld = logdet(It, xs)
    with np.errstate(all="ignore"):
        if criterion == "d":
            if not all_in:
                nuisance = logdet(It[:, :, ~eff][:, :, :, ~eff], xs[~eff])
                valid = np.isfinite(ld) & np.isfinite(nuisance)
                ld = np.where(valid, ld - np.where(valid, nuisance, 0.0), -np.inf)
            fr = np.exp(-ld / Pe)
        elif criterion == "a":
            fr = np.full((n, R), np.inf)
            ok = np.isfinite(ld)
            if ok.any():
                e = np.ones(It.shape[-1], dtype=bool) if all_in else eff
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")         # attributes in very different units: logdet has accepted the matrix
                    # all matrices in one call: a search evaluates thousands of candidate designs at once
                    Om = np.linalg.inv(It[ok])
                    fr[ok] = np.trace(Om[:, e][:, :, e], axis1=1, axis2=2) / Pe
        elif terms is not None:
            fr = np.full((n, R), np.inf if V.shape[2] else np.nan)
            ok = np.isfinite(ld)
            if V.shape[2] and ok.any():
                # in the units of the regressors: the inverse then does not suffer from attributes in very different units
                Om = np.linalg.inv(It[ok] / np.outer(xs, xs))
                V = V / xs[:, None]
                if V.shape[0] > 1:
                    V = V[np.nonzero(ok)[1]]                # the prior draw of every page
                t = (V * (Om @ V)).sum(axis=1)              # [pages, K]
                fr[ok] = t @ terms.w if criterion == "c" else np.fmax.reduce(t, axis=1)
        else:
            raise ValueError("criterion must be 'd', 'a', 'c' or 's'")
        if model.stat == "median":
            f = np.median(fr, axis=1)
        elif model.stat == "midmean":       # smooth stand-in for the median in the search: geometric mean of the middle half
            lf = np.sort(np.log(fr), axis=1)
            f = np.exp(np.mean(lf[:, R // 4: -(-3 * R // 4)], axis=1))
        else:
            f = np.mean(fr, axis=1)
    return f, fr


def logdet_fast(A: np.ndarray, s: Optional[np.ndarray] = None, s2: Optional[np.ndarray] = None) -> np.ndarray:
    """``logdet`` through a Cholesky factorisation: the same values to rounding, for a fraction of the time.

    The pivots of the elimination in ``logdet`` are the squares of the diagonal
    of the Cholesky factor, so the same test of the pivots is applied to them.
    When any matrix of the stack fails it, or is not positive definite for
    LAPACK, the whole stack goes through ``logdet``, which decides page by page
    as MATLAB does. The search calls this for every batch of candidate moves
    (s2 = s ** 2 saves it the squaring).
    """
    A = np.asarray(A, dtype=float)
    P = A.shape[-1]
    if P == 0 or A.size == 0:
        return logdet(A, s)
    try:
        Lc = np.linalg.cholesky(A)
    except np.linalg.LinAlgError:
        return logdet(A, s)
    lead = A.shape[:-2]
    d = Lc.reshape(lead + (P * P,))[..., ::P + 1]
    piv = d * d
    diag = np.abs(A.reshape(lead + (P * P,))[..., ::P + 1])
    tol = 1e-12 * diag.max(axis=-1, keepdims=True)
    if s2 is None and s is not None and np.size(s) > 0:
        s2 = np.asarray(s, dtype=float).ravel() ** 2
    if s2 is not None:
        tol = np.maximum(np.minimum(tol, 1e-12 * (diag / s2).max(axis=-1, keepdims=True) * s2), 1e-25 * s2)
    if not (piv > tol).all():
        return logdet(A, s)
    return np.log(piv).sum(axis=-1)


def grad_is_bound(model) -> bool:
    """True when the first-order value from ``critgrad`` is a lower bound on the criterion after a change (second output of dd_critgrad).

    It is for models whose information adds up over tasks, averaged over
    prior draws, because every criterion is a convex function of I:
    det(I)^(-1/P) and trace(inv(I)) are, and so are the C-error,
    trace(inv(I) * W) with W positive semidefinite, and the S-error, the
    largest of such terms (the gradient of the term that attains the maximum
    is a subgradient). For a median over prior draws and for the Laplace
    surrogate the first-order value only ranks the moves.
    """
    return model.lap is None and model.stat not in ("median", "midmean")


def _scaled_inverse(A: np.ndarray) -> np.ndarray:
    """Inverses of a stack [R, n, n] through the correlation form (as dd_critgrad does draw by draw)."""
    d = 1.0 / np.sqrt(np.einsum("rjj->rj", A))
    return d[:, :, None] * np.linalg.inv(A * (d[:, :, None] * d[:, None, :])) * d[:, None, :]


def critgrad(It: np.ndarray, model, criterion: str, fr: Optional[np.ndarray] = None, d: Any = None) -> Optional[np.ndarray]:
    """Gradient of the efficiency criterion of one design (dd_critgrad).

    It [R0, P0, P0] (or [1, R0, P0, P0], as ``crit`` takes it): the information
    of the design for R0 prior draws, or for the coefficient draws of a Laplace
    surrogate. Returns G [R0, P0, P0]: if It changes by dI, the criterion
    changes by ``(G * dI).sum()`` to first order. ``grad_is_bound(model)``
    says whether that is also a lower bound on the new value. Returns None
    when a parameter is not identified for some draw.

    fr [R]: the criterion of every draw for this It, as ``crit`` returned it
    (its second output); the search has it already, and the log-determinants
    are then not computed again (not for a Laplace surrogate).

    d: the draws of the model, for the C-error and the S-error (see ``crit``).
    """
    It = np.asarray(It, dtype=float)
    if It.ndim == 4:
        It = It[0]
    lap = model.lap is not None
    R0, P0 = It.shape[0], It.shape[-1]
    if lap:
        from .laplace import lapinfo

        I, W, K, _, ct = lapinfo(It[None], model, grad=True)       # I [1, nOut, Pt, Pt]; W, K [R0, P, P]; ct [nOut, Pr]
        I = np.asarray(I, dtype=float)[0]
    else:
        I = It
    R = I.shape[0]
    eff = np.asarray(model.eff, dtype=bool)
    xs = np.asarray(model.xs, dtype=float)
    keep = np.arange(I.shape[-1])
    if not eff.all() and model.exMode == "known":
        keep = np.flatnonzero(eff)
        I = I[:, keep[:, None], keep[None, :]]
        eff = np.ones(keep.size, dtype=bool)
    terms = None
    if criterion in ("c", "s"):
        terms = critvec(model, criterion, d)
        V = _pages(terms.A, model, R)[:, keep]
        if V.shape[2] == 0:
            return None
    Pe = model.Peff
    given = fr is not None and not lap
    if given:
        fr = np.asarray(fr, dtype=float).ravel()
        if not np.all(np.isfinite(fr)):         # Inf: a draw for which the parameters are not identified
            return None
    else:
        lds = logdet_fast(I, xs[keep] if xs.size else None)
        if not np.all(np.isfinite(lds)):
            return None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")         # attributes in very different units: logdet has accepted the matrices
        Om = _scaled_inverse(I)
        Om = (Om + Om.transpose(0, 2, 1)) / 2
        if criterion == "d":
            if not eff.all():
                ne = np.flatnonzero(~eff)
                An = I[:, ne[:, None], ne[None, :]]
                if not given:
                    ldn = logdet_fast(An, xs[keep][ne] if xs.size else None)
                    if not np.all(np.isfinite(ldn)):
                        return None
                    lds = lds - ldn
                Om[:, ne[:, None], ne[None, :]] -= _scaled_inverse(An)
            if not given:
                fr = np.exp(-lds / Pe)
            Gk = -(fr / Pe)[:, None, None] * Om
        elif criterion == "a":
            e = np.flatnonzero(eff)
            fr = Om[:, e, e].sum(axis=1) / Pe
            Gk = -(Om[:, :, e] @ Om[:, e, :]) / Pe
        elif terms is not None:
            Ov = Om @ V                                         # [R, Pk, K]
            tv = (V * Ov).sum(axis=1)                           # [R, K]
            if criterion == "c":
                fr = tv @ terms.w
                Gk = -(Ov * terms.w) @ Ov.transpose(0, 2, 1)
            else:
                top = np.argmax(tv, axis=1)
                fr = tv[np.arange(R), top]
                g1 = Ov[np.arange(R), :, top]                   # [R, Pk]
                Gk = -(g1[:, :, None] * g1[:, None, :])
        else:
            raise ValueError("criterion must be 'd', 'a', 'c' or 's'")
    if model.stat == "median" and R > 1:
        # the draws around the median decide
        order = np.argsort(fr, kind="stable")
        wt = np.zeros(R)
        mid = order[max(1, math.ceil(0.35 * R)) - 1:min(R, math.ceil(0.65 * R))]
        wt[mid] = 1.0 / mid.size
    elif model.stat == "midmean":
        order = np.argsort(fr, kind="stable")
        mid = order[R // 4:math.ceil(3 * R / 4)]
        wt = np.zeros(R)
        wt[mid] = np.exp(np.mean(np.log(fr[mid]))) / (mid.size * fr[mid])
    else:
        wt = np.full(R, 1.0 / R)
    Gk = Gk * wt[:, None, None]
    if not lap:
        if keep.size == P0:
            return Gk
        G = np.zeros((R0, P0, P0))
        G[:, keep[:, None], keep[None, :]] = Gk
        return G
    # ---- chain rule through lapinfo: W = K'*Hb*..., dW = K'*dHb*K, K = inv(I + T*Hb)
    P = P0
    ri = np.asarray(model.ridx, dtype=int)
    Pr = ri.size
    Gf = np.zeros((R, P + Pr, P + Pr))
    Gf[:, keep[:, None], keep[None, :]] = Gk
    out = np.arange(R0) % R
    n_in = R0 / R
    g = Gf[out]                                                     # [R0, P + Pr, P + Pr]
    Q = g[:, :P, :P].copy()
    ctr = ct[out][:, :, None] * ct[out][:, None, :]                 # [R0, Pr, Pr]
    Q[:, ri[:, None], ri[None, :]] += 4 * ctr * W[:, ri[:, None], ri[None, :]] * g[:, P:, P:]
    return K @ Q @ K.transpose(0, 2, 1) / n_in                      # the units cancel: I = units * mean, Hb = It / units
