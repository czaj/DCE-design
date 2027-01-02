"""Panel mixed logit information by importance sampling. Port of private/dd_panelis.m (work package M3-P2).

The information of one respondent who answers T choice tasks is
I = E_y[ s(y) s(y)' ], with s(y) the score of the probability of the whole
choice sequence, L(y) = E_beta[ prod_t p_t,y_t(beta) ]. s(y) is an expectation
over the distribution of the coefficients given y. After several choices that
distribution is far narrower than the distribution of the coefficients in the
population, so draws from the latter leave few effective draws per sequence,
the simulated score is noisy, and its outer product overstates the information
(the D-error is understated, the more the longer the sequence).

Here every sequence gets its own draws.

1. The coefficients are written as functions of standard normal z. The mode of
   the density of z given y is found by Newton steps, and z is drawn from a
   mixture of the normal approximation at the mode (Laplace) and the standard
   normal itself, which keeps the weights bounded.
2. With u = d log prod_t p_t / dz, any smooth v(z) satisfies
   E[ div v + v'(u - z) | y ] = 0 (integration by parts). The score is written
   with the v that makes its integrand constant when the density of z given y
   is exactly normal: for a normal or lognormal coefficient
       d/d mean   = E[ z_i + c_i | y ] / spread_i
       d/d spread = E[ z_i^2 + V_ii + (z_i + m_i) c_i - 1 | y ] / spread_i
   with c = V (u - z), m the mode and V the Laplace covariance; for the other
   coefficients g_k + (dg_k/dz at the mode) c, g = d log prod p / d beta.
   What is left to simulate is the departure from normality.
3. The draws around the mode come in antithetic pairs, and the bias of the
   weighted mean (a ratio of two means) is removed to first order by a
   jackknife over two halves of the draws.
4. The score is computed twice, from two independent sets of draws, and the
   information is the average of the cross products s_A s_B', whose
   expectation does not contain the variance of the simulation noise.

Equality with MATLAB (to rounding, given the same pool of points) rests on two
rules that look like implementation details and are not:

* The sequences are processed in chunks of max(1, floor(3e6 / (J*T*Rh))), and
  the Newton search stops for a whole chunk at once: every sequence of a chunk
  takes steps until the slowest one has converged. The mode found for a
  sequence therefore depends on its chunk. For coefficients that are not
  normal the search converges only linearly (its Hessian leaves out the
  second derivative of the coefficients): where it stops before its limit of
  15 iterations, one step more or less moves the information by about 1e-9
  to 1e-7 of its size (measured on the reference cases), far above rounding.
* Sequence number i takes the pool points (i*Rh + 0..Rh-1) mod M of both pools.

Arrays have the pages in front (python/PLAN.md, section 4.1): chunk arrays are
[nc, ...] with one row per sequence, draws [nc, Rh, ...], and the rows of
X2 [T*J, P] are (task, alternative) with the alternative varying fastest, as
in MATLAB.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Optional, Tuple

import numpy as np
from scipy.special import erf, erfc

from ._matlab import mround

_TINY = float(np.finfo(float).tiny)       # MATLAB realmin
_SQRT2 = math.sqrt(2.0)
_SQRT2PI = math.sqrt(2.0 * math.pi)
_NEWTON_ITERATIONS = 15                   # at most so many steps of the search for the mode (dd_panelis.m, line 97)
_NEWTON_TRIALS = 8                        # trial lengths of one step: 1, 1/2, ..., 1/128


@dataclass
class ISDiag:
    """Diagnostics of the importance sampling of one block (MATLAB: dg of dd_panelis).

    ``pooled`` is a matrix here (MATLAB uses the same field name for it and
    for the flag of dd_designinfo, ``PanelDiag.pooled``); ``pooled_info`` is
    another name for it. ``S``, ``exact`` and ``draws`` are for the caller
    (dd_panelinfo adds them to the struct): ``panelis`` sets ``S`` and leaves
    the other two at their defaults. Fields can also be read and set like
    those of a dict (``dg['ess']``).
    """

    ess: float                              # mean effective share of the draws
    noise: float                            # trace of the removed noise term relative to the trace of I
    pooled: np.ndarray                      # [Pt, Pt] the estimate from the mean of the two scores (positive semidefinite)
    wy: np.ndarray                          # [n] weights of the sequences
    S: Optional[np.ndarray] = None          # [2, n, Pt] scores of the sequences from the two sets of draws
    exact: bool = False                     # all sequences are listed (set by panelinfo)
    draws: int = 0                          # draws per sequence and set that were asked for (set by panelinfo)

    @property
    def pooled_info(self) -> np.ndarray:
        return self.pooled

    @pooled_info.setter
    def pooled_info(self, value: np.ndarray) -> None:
        self.pooled = value

    def __getitem__(self, name: str) -> Any:
        return getattr(self, name)

    def __setitem__(self, name: str, value: Any) -> None:
        setattr(self, name, value)


def split_draws(Rh: float, share: float) -> Tuple[int, int, int, np.ndarray, np.ndarray]:
    """How the draws of one sequence and set are used: (Rh, R1, R0, h1, h2).

    Rh is made even and at least 8. R1 draws are taken around the mode, a
    multiple of 4 (antithetic pairs, split in two halves): the first R1/2
    points and their mirror images. R0 = Rh - R1 >= 2 come from the standard
    normal. h1 and h2 (0-based positions) are the two halves of the
    jackknife, with the antithetic pairs kept together.
    """
    Rh = max(8, 2 * int(math.floor(Rh / 2)))
    R1 = max(4, 4 * int(math.floor(min(Rh - 2, mround(share * Rh)) / 4)))
    R0 = Rh - R1
    h1 = np.concatenate([np.arange(R1 // 4), R1 // 2 + np.arange(R1 // 4), R1 + np.arange(R0 // 2)])
    h2 = np.setdiff1d(np.arange(Rh), h1)
    return Rh, R1, R0, h1, h2


def chunk_size(J: int, T: int, Rh: int) -> int:
    """Sequences per chunk for draws Rh as ``split_draws`` returns it. Part of the result: the Newton search stops per chunk."""
    return max(1, int(3e6 // (J * T * Rh)))


def _zmap(z: np.ndarray, mur: np.ndarray, sg: np.ndarray, rd: np.ndarray, rsg: np.ndarray):
    """Coefficients as functions of standard normal z [m, Pr]: b, db/dz, and eta with db/dspread = db/dmean * eta."""
    b = np.zeros_like(z)
    dbz = np.zeros_like(z)
    eta = z.copy()
    for i in range(rd.size):
        zi = z[:, i]
        if rd[i] == 1:              # normal
            b[:, i] = mur[i] + sg[i] * zi
            dbz[:, i] = sg[i]
        elif rd[i] == 2:            # lognormal
            e = rsg[i] * np.exp(mur[i] + sg[i] * zi)
            b[:, i] = e
            dbz[:, i] = e * sg[i]
        elif rd[i] == 3:            # uniform on mean -/+ spread
            eta[:, i] = erf(zi / _SQRT2)
            b[:, i] = mur[i] + sg[i] * eta[:, i]
            dbz[:, i] = sg[i] * 2 * np.exp(-0.5 * zi ** 2) / _SQRT2PI
        elif rd[i] == 4:            # triangular on mean -/+ spread
            u = 0.5 * erfc(-zi / _SQRT2)
            uc = 0.5 * erfc(zi / _SQRT2)
            lo = zi < 0
            e = np.where(lo, np.sqrt(2 * u) - 1, 1 - np.sqrt(2 * uc))
            de = 1 / np.sqrt(2 * np.fmax(np.where(lo, u, uc), _TINY))
            eta[:, i] = e
            b[:, i] = mur[i] + sg[i] * e
            dbz[:, i] = sg[i] * de * np.exp(-0.5 * zi ** 2) / _SQRT2PI
    return b, dbz, eta


def _probs(v0: np.ndarray, Xr: np.ndarray, b: np.ndarray, J: int, T: int, chosen: np.ndarray):
    """Choice probabilities of every alternative of every task, p [m, T*J], and the log-probability of the sequence, lw [m].

    b [m, Pr]: m coefficient vectors; chosen [m, T]: the column of p that holds the chosen alternative of every task.
    """
    m = b.shape[0]
    p = b @ Xr.T
    p += v0
    V = p.reshape(m, T, J)                  # a view: the steps below work in place, the arrays are large
    mx = V[:, :, 0].copy()
    for j in range(1, J):                   # three times faster than a reduction over the short axis
        np.maximum(mx, V[:, :, j], out=mx)
    V -= mx[:, :, None]
    np.exp(V, out=V)
    V /= V.sum(axis=2, keepdims=True)
    lw = np.log(np.fmax(np.take_along_axis(p, chosen, axis=1), _TINY)).sum(axis=1)
    return p, lw


def _centred(p: np.ndarray, X2: np.ndarray, J: int, T: int) -> np.ndarray:
    """sqrt(p) .* (x - sum_j p x) by task: Zf [m, T*J, P] with Zf' Zf = sum_t X_t' (diag(p_t) - p_t p_t') X_t."""
    m = p.shape[0]
    P = X2.shape[1]
    p3 = p.reshape(m, T, J)
    X3 = X2.reshape(T, J, P)
    xbar = np.einsum("mtj,tjq->mtq", p3, X3)
    return (np.sqrt(p3)[:, :, :, None] * (X3[None, :, :, :] - xbar[:, :, None, :])).reshape(m, T * J, P)


def _gnhess(p: np.ndarray, dbz: np.ndarray, Xr: np.ndarray, J: int, T: int) -> np.ndarray:
    """Minus the Hessian of the log density of z given the sequence, [m, Pr, Pr].

    Without the term in the second derivative of the coefficients: exact for
    normal coefficients, positive definite always.
    """
    Zm = _centred(p, Xr, J, T)
    return (Zm.swapaxes(1, 2) @ Zm) * dbz[:, :, None] * dbz[:, None, :] + np.eye(Xr.shape[1])


def _pchol(H: np.ndarray):
    """Cholesky factors (lower, H = L L') and log-determinants of a stack of positive definite matrices [m, Pr, Pr]."""
    m, Pr = H.shape[0], H.shape[1]
    L = np.zeros_like(H)
    ld = np.zeros(m)
    for k in range(Pr):
        s = H[:, k, k] - np.sum(L[:, k, :k] ** 2, axis=1)
        s = np.sqrt(np.fmax(s, 1e-12))
        L[:, k, k] = s
        ld = ld + 2 * np.log(s)
        if k < Pr - 1:
            L[:, k + 1:, k] = (H[:, k + 1:, k] - (L[:, k + 1:, :k] @ L[:, k, :k, None])[:, :, 0]) / s[:, None]
    return L, ld


def panelis(model, X, mu, sg, Y, allSequences: bool, Z, Rh, share: float = 0.8, _trace: Optional[dict] = None):
    """Panel mixed logit information by importance sampling (dd_panelis).

    model: the compiled model (``Pr``, ``Pt``, ``ridx``, ``rdist``, ``rsign``
    and ``s0`` are read).
    X [T, J, P]: the choice tasks one respondent answers.
    mu [P] means, sg [Pr] spreads of the random coefficients.
    Y [n, T]: choice sequences, alternatives 0 .. J-1. allSequences true: Y
    lists every possible sequence and each is weighted by its probability;
    false: Y are the sequences of n simulated respondents, equally weighted.
    Z [2, M, Pr]: two independent pools of standard normal points. Sequence
    number i takes Rh consecutive points of each pool, starting at i*Rh
    (wrapping around), so that sequences have their own points and their
    simulation errors average out over sequences.
    Rh: draws per sequence and set; share: share of each set drawn from the
    proposal around the mode (the rest is drawn from the distribution of the
    coefficients).

    Returns (I, dg, S). I [Pt, Pt] is symmetric but, being a difference, need
    not be positive definite: the information of one block alone is often
    singular, and the simulation noise can then make an eigenvalue negative.
    Callers add up the blocks first. dg: ``ISDiag`` (``dg.pooled`` is for the
    caller to fall back on if the sum of I over blocks is not positive
    definite). S [2, n, Pt]: the scores of the sequences from the two sets of
    draws (also in ``dg.S``).

    _trace: a dict that receives, per chunk, the number of Newton iterations
    and of trial steps that were shortened (for tests of the stopping rule).
    """
    X = np.asarray(X, dtype=float)
    T, J, P = X.shape
    Y = np.asarray(Y)
    n = Y.shape[0]
    if Y.ndim != 2 or Y.shape[1] != T:
        raise ValueError("panelis: Y must be [n, T] with T = %d tasks" % T)
    Y = Y.astype(np.int64)
    if n and (Y.min() < 0 or Y.max() >= J):
        raise ValueError("panelis: the alternatives in Y must be 0 .. J-1")
    Pr, Pt = int(model.Pr), int(model.Pt)
    ridx = np.asarray(model.ridx, dtype=np.int64).ravel()
    JT = J * T
    X2 = X.reshape(JT, P)                               # rows (t, j), j fastest
    Xr = X2[:, ridx]
    fix = np.setdiff1d(np.arange(P), ridx)
    mu = np.asarray(mu, dtype=float).ravel()
    v0 = X2[:, fix] @ mu[fix]                           # zeros for a model without fixed coefficients
    rd = np.asarray(model.rdist)[ridx]
    rsg = np.asarray(model.rsign, dtype=float)[ridx]
    mur = mu[ridx]
    sg = np.fmax(np.asarray(sg, dtype=float).ravel(), 1e-8 * np.asarray(model.s0, dtype=float)[ridx])
    Z = np.asarray(Z, dtype=float)
    if Z.ndim != 3 or Z.shape[0] != 2 or Z.shape[2] != Pr:
        raise ValueError("panelis: Z must be [2, M, Pr] with Pr = %d random coefficients" % Pr)
    M = Z.shape[1]
    Rh, R1, R0, h1, h2 = split_draws(Rh, share)
    a1 = R1 / Rh
    a0 = 1 - a1
    eyeP = np.eye(Pr)
    tsk = np.arange(T) * J

    S = np.zeros((2, n, Pt))
    Lh = np.zeros((2, n))
    essSum = 0.0
    chunk = chunk_size(J, T, Rh)
    if _trace is not None:
        _trace.update(Rh=Rh, R1=R1, R0=R0, chunk=chunk, iterations=[], shortened=[], lastMove=[])
    with np.errstate(all="ignore"):                     # MATLAB computes exp(Inf), 0*Inf and x/0 silently
        for c0 in range(0, n, chunk):
            ii = np.arange(c0, min(n, c0 + chunk))
            nc = ii.size
            chosen = tsk[None, :] + Y[ii]               # [nc, T] positions of the chosen alternatives in a row of p
            Ych = np.zeros((nc, JT))
            np.put_along_axis(Ych, chosen, 1.0, axis=1)

            # ---- mode of the density of z given the sequence: damped Newton ----------
            z = np.zeros((nc, Pr))
            b, dbz, eta = _zmap(z, mur, sg, rd, rsg)
            p, lw = _probs(v0, Xr, b, J, T, chosen)
            f = lw - 0.5 * np.sum(z ** 2, axis=1)
            nit = 0
            nshort = 0
            moved = math.nan
            for _ in range(_NEWTON_ITERATIONS):
                nit += 1
                g = dbz * ((Ych - p) @ Xr) - z
                H = _gnhess(p, dbz, Xr, J, T)
                step = np.linalg.solve(H, g[:, :, None])[:, :, 0]
                t = np.ones(nc)
                for _h in range(_NEWTON_TRIALS):
                    zn = z + t[:, None] * step
                    bn, dbzn, etan = _zmap(zn, mur, sg, rd, rsg)
                    pn, lwn = _probs(v0, Xr, bn, J, T, chosen)
                    fn = lwn - 0.5 * np.sum(zn ** 2, axis=1)
                    ok = fn >= f - 1e-10
                    if ok.all():
                        break
                    nshort += int((~ok).sum())
                    t[~ok] = t[~ok] / 2
                # the largest step that was taken; as MATLAB's max, it skips what is not a number
                moved = float(np.fmax.reduce((np.abs(t[:, None] * step) * ok[:, None]).ravel()))
                z[ok] = zn[ok]
                dbz[ok] = dbzn[ok]
                eta[ok] = etan[ok]
                p[ok] = pn[ok]
                f[ok] = fn[ok]
                if moved < 1e-5:                        # for the whole chunk: the slowest sequence decides
                    break
            if _trace is not None:
                _trace["iterations"].append(nit)
                _trace["shortened"].append(nshort)
                _trace["lastMove"].append(moved)

            # ---- at the mode ---------------------------------------------------------------
            g0 = (Ych - p) @ X2                                         # d log prod p / d beta, [nc, P]
            Zf = _centred(p, X2, J, T)
            Hpr = Zf.swapaxes(1, 2) @ Zf[:, :, ridx]                    # minus d g / d beta_random, [nc, P, Pr]
            H = Hpr[:, ridx, :] * dbz[:, None, :] * dbz[:, :, None] + eyeP
            Lc, ld = _pchol(H)
            Lt = Lc.swapaxes(1, 2)
            Ci = np.linalg.solve(Lt, np.broadcast_to(eyeP, (nc, Pr, Pr)))    # Ci Ci' = inv(H)
            Vz = Ci @ Ci.swapaxes(1, 2)                                 # Laplace covariance of z
            BV = (-Hpr * dbz[:, None, :]) @ Vz                          # (d g / d z) Vz, [nc, P, Pr]
            zc = z[:, None, :]

            # ---- two independent sets of draws -----------------------------------------
            cols = (ii[:, None] * Rh + np.arange(Rh)[None, :]) % M      # the points of each sequence, [nc, Rh]
            for k in range(2):
                E = Z[k][cols]                                          # [nc, Rh, Pr]
                EL = E[:, :R1, :].copy()
                EL[:, R1 // 2:, :] = -EL[:, :R1 // 2, :]                # antithetic pairs
                zL = zc + EL @ Ci.swapaxes(1, 2)                        # around the mode
                z0 = E[:, R1:, :]                                       # from the standard normal
                q0 = np.sum(((z0 - zc) @ Lc) ** 2, axis=2)
                zz = np.concatenate([zL, z0], axis=1)                   # [nc, Rh, Pr]
                quad = np.concatenate([np.sum(EL ** 2, axis=2), q0], axis=1)
                tq = 0.5 * ld[:, None] - 0.5 * quad + 0.5 * np.sum(zz ** 2, axis=2)     # log(q_mode / phi)
                bd, dbzd, etad = _zmap(zz.reshape(nc * Rh, Pr), mur, sg, rd, rsg)
                pdr, lwd = _probs(v0, Xr, bd, J, T, np.repeat(chosen, Rh, axis=0))
                np.subtract(Ych[:, None, :], pdr.reshape(nc, Rh, JT), out=pdr.reshape(nc, Rh, JT))
                G = pdr @ X2                                            # [nc*Rh, P], from chosen minus probability
                dU = (dbzd * G[:, ridx]).reshape(nc, Rh, Pr) - zz       # u - z
                Cc = dU @ Vz.swapaxes(1, 2)                             # [nc, Rh, Pr]
                G3 = G.reshape(nc, Rh, P)
                A = np.zeros((nc, Rh, Pt))
                A[:, :, :P] = G3 + dU @ BV.swapaxes(1, 2)
                etad = etad.reshape(nc, Rh, Pr)
                for i in range(Pr):
                    zi = zz[:, :, i]
                    ci = Cc[:, :, i]
                    r = ridx[i]
                    if rd[i] <= 2:
                        A[:, :, r] = (zi + ci) / sg[i]
                        A[:, :, P + i] = (zi ** 2 + Vz[:, i, i, None] + (zi + z[:, i, None]) * ci - 1) / sg[i]
                    else:
                        gi = G3[:, :, r]
                        A[:, :, P + i] = (etad[:, :, i] * gi
                                          + (dbz[:, i] / sg[i] * g0[:, r])[:, None] * ci
                                          + eta[:, i, None] * (A[:, :, r] - gi))
                tm = np.fmax(tq, 0)
                lwt = lwd.reshape(nc, Rh) - tm - np.log(a1 * np.exp(tq - tm) + a0 * np.exp(-tm))
                mx = lwt.max(axis=1, keepdims=True)
                w = np.exp(lwt - mx)
                sw = w.sum(axis=1)
                # the ratio of two means is biased in 1/draws; the jackknife over the two halves removes that term
                sw1 = w[:, h1].sum(axis=1)
                Aw = A * w[:, :, None]
                g1 = Aw[:, h1, :].sum(axis=1)
                g2 = Aw[:, h2, :].sum(axis=1)
                S[k, ii, :] = 2 * (g1 + g2) / sw[:, None] - 0.5 * (g1 / sw1[:, None] + g2 / (sw - sw1)[:, None])
                Lh[k, ii] = np.exp(mx[:, 0]) * sw / Rh
                essSum += float(np.sum(sw ** 2 / np.sum(w ** 2, axis=1))) / Rh

        if allSequences:
            wy = Lh.mean(axis=0)
            wy = wy / wy.sum()
        else:
            wy = np.full(n, 1.0 / n)
        SA, SB = S[0], S[1]
        I = (SA * wy[:, None]).T @ SB
        I = (I + I.T) / 2
        Sm = (SA + SB) / 2
        Ip = (Sm * wy[:, None]).T @ Sm
        noise = (np.trace(Ip) - np.trace(I)) / np.fmax(np.trace(I), _TINY)
    dg = ISDiag(ess=essSum / (2 * n), noise=float(noise), pooled=Ip, wy=wy, S=S)
    return I, dg, S
