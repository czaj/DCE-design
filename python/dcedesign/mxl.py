"""Maximum simulated likelihood of a mixed logit. Ports of private/dd_mxlsetup.m, dd_mxlloglik.m and dd_mxlfit.m.

Used by ``simulate`` with ``Estimate='mxl'``: the mixed logit that generated
the choices of a simulated survey is estimated on them. Layout of the arrays
(PLAN.md, section 4.1): regressors ``X[S, J, P]``, draws ``eta[sets, R, Pr]``,
parameters ``th[Pt]`` (the P means, then the Pr spreads; for a lognormal
coefficient those of the underlying normal). Choices:

* ``rp``: the counts ``Y[S, J]`` of the choices in every task;
* ``rppanel``: a list with one array ``[n, T]`` per block, the alternative
  (0-based) that each of its n respondents chose in each of its T tasks.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace
from typing import Any, Optional, Sequence

import numpy as np
import scipy.linalg
import scipy.sparse

from .betas import betas
from .draws import draws as make_draws
from .measures import _fixed_copy, rcond

_TINY = float(np.finfo(float).tiny)             # MATLAB's realmin


@dataclass
class Block:
    """One block of a panel: what its respondents share."""

    J: int
    T: int
    X2: np.ndarray              # [T * J, P] regressors, alternatives within tasks
    sets: int                   # sets of draws in use
    members: list               # per set: the respondents (rows of Y) who use it


@dataclass
class Setup:
    """What the simulated likelihood needs besides the choices (MATLAB: K)."""

    type: str                   # 'rp' or 'rppanel'
    draws: int                  # draws per respondent (rp: per choice)
    sets: int
    X: np.ndarray               # [S, J, P]
    eta: np.ndarray             # [sets, draws, Pr] standardised random coefficients
    blk: list = field(default_factory=list)


@dataclass
class MxlFit:
    """What ``mxlfit`` returns."""

    th: np.ndarray              # [Pt] estimates, NaN unless ok
    V: np.ndarray               # [Pt, Pt] inverse of the observed Hessian at th, NaN unless ok
    ok: bool
    reason: str = ""            # '' or why not: 'start', 'iterations', 'linesearch', 'hessian', 'diverged'
    loglik: float = float("nan")
    iterations: int = 0         # steps of the BFGS stage
    evaluations: int = 0        # of the log-likelihood with its gradient
    ess: float = float("nan")   # effective draws per respondent (rppanel)


def mxlsetup(C, m: int, X: np.ndarray, blocks: np.ndarray, n_per: Sequence[int], n_draws: int, seed: int, method: str,
             n_sets: Optional[int] = None, eta: Optional[np.ndarray] = None) -> Setup:
    """The draws and the blocks of the simulated likelihood of model m (dd_mxlsetup).

    X [S, J, P]: regressors of the S tasks; blocks [S]: the block of every
    task (1-based labels); n_per [B]: the respondents of every block; n_draws:
    quasi-random draws of the random coefficients per respondent; seed,
    method: as in ``draws``, which makes them, so that the estimated model is
    the model of the package. The draws stay the same over the iterations and
    over the replications.

    rp: every choice has its own coefficients, so the probability of a choice
    depends on its task only, and one set of draws serves all choices.
    rppanel: the probability of a respondent's whole choice sequence is the
    integral. Respondents who answer the same block with the same draws share
    the choice probabilities at every draw, which makes the likelihood cheap;
    with one set of draws for everybody, however, the integration error would
    not average out over respondents. So the respondents of a block are dealt
    in turn to n_sets sets of draws (consecutive segments of one quasi-random
    sequence): one for every 50 respondents of the largest block, at most 8.

    eta: for tests. The draws [sets, n_draws, Pr] in place of the package's.
    """
    Mm = C.model[m]
    X = np.asarray(X, dtype=float)
    n_per = [int(n) for n in n_per]
    n_draws = int(n_draws)
    panel = Mm.type == "rppanel"
    if panel:
        if n_sets is None:
            n_sets = min(8, max(1, max(n_per) // 50))
        n_sets = min(int(n_sets), max(n_per))
    else:
        n_sets = 1
    if eta is None:
        d, _ = make_draws(_fixed_copy(C), 1, n_draws * n_sets, seed, method)
        eta = d[m].eta
    K = Setup(type=Mm.type, draws=n_draws, sets=n_sets, X=X, eta=np.asarray(eta, dtype=float).reshape(n_sets, n_draws, Mm.Pr))
    if panel:
        J, P = X.shape[1:]
        for b, n in enumerate(n_per):
            rows = np.flatnonzero(np.asarray(blocks) == b + 1)
            K.blk.append(Block(J=J, T=rows.size, X2=X[rows].reshape(-1, P), sets=min(n_sets, n),
                               members=[np.arange(s, n, n_sets) for s in range(min(n_sets, n))]))
    return K


# ============================================================================ the simulated log-likelihood
def mxlloglik(Mm, K: Setup, Y: Any, th: np.ndarray, W: Optional[list] = None) -> tuple:
    """Simulated log-likelihood of a mixed logit, its gradient and more (dd_mxlloglik).

    Returns (ll, g [Pt], Bh [Pt, Pt], ess): the log-likelihood, its analytic
    gradient, the sum over the independent observations (choices in rp,
    respondents in rppanel) of the outer products of their scores, and for
    rppanel the mean over respondents of the effective number of draws behind
    the probability of their choice sequence, (sum w)^2 / sum w^2.

      rp       ll = sum_s sum_j count_sj log( mean_r p_sj(beta_r) )
      rppanel  ll = sum_n log( mean_r prod_t p_t,y_nt(beta_r) )

    W (rppanel): per block the number of respondents that every row of Y[b]
    stands for (respondents with the same choices); default one each.
    """
    th = np.asarray(th, dtype=float).ravel()
    P, Pt = Mm.P, Mm.Pt
    eta = K.eta.reshape(K.eta.shape[0] * K.eta.shape[1], Mm.Pr)
    Beta, dmu, dsig = betas(Mm, th[:P], th[P:Pt], eta)                  # all draws at once
    Dm = np.concatenate([dmu, dsig], axis=1)                            # [draws, Pt] d coefficient / d parameter
    with np.errstate(all="ignore"):
        if K.type == "rp":
            return _loglik_rp(Mm, K, Y, Beta, Dm)
        return _loglik_panel(Mm, K, Y, Beta, Dm, W)


def _loglik_rp(Mm, K: Setup, Y: np.ndarray, Beta: np.ndarray, Dm: np.ndarray) -> tuple:
    X = K.X
    S, J, P = X.shape
    Pt = Mm.Pt
    ridx = np.asarray(Mm.ridx, dtype=int)
    R = Beta.shape[0]
    Pbar = np.zeros((S, J))
    dP = np.zeros((S, J, Pt))
    chunk = max(1, int(4e6 // (R * max(J, Pt))))                        # tasks at a time, to bound memory
    for c0 in range(0, S, chunk):
        Xc = X[c0:c0 + chunk]
        V = np.matmul(Xc, Beta.T)                                       # [n, J, R]
        V -= V.max(axis=1, keepdims=True)
        p = np.exp(V, out=V)
        p /= p.sum(axis=1, keepdims=True)
        xbar = np.matmul(p.transpose(0, 2, 1), Xc)                      # [n, R, P] expected regressors
        # d Pbar_j / d theta = mean_r p_jr (x_j - xbar_r) d beta_r / d theta
        xx = np.concatenate([Xc, Xc[:, :, ridx]], axis=2)
        xb = np.concatenate([xbar, xbar[:, :, ridx]], axis=2)
        dP[c0:c0 + chunk] = (xx * np.matmul(p, Dm) - np.matmul(p, xb * Dm)) / R
        Pbar[c0:c0 + chunk] = p.mean(axis=2)
    Pbar = np.fmax(Pbar, _TINY)
    Y = np.asarray(Y, dtype=float)
    ll = float(np.sum(Y * np.log(Pbar)))
    Z = (dP / Pbar[:, :, None]).reshape(S * J, Pt)                      # score of one choice of j in task s
    y = Y.ravel()
    return ll, Z.T @ y, (Z * y[:, None]).T @ Z, float("nan")


def _loglik_panel(Mm, K: Setup, Y: list, Beta: np.ndarray, Dm: np.ndarray, W: Optional[list]) -> tuple:
    P, Pt = Mm.P, Mm.Pt
    ridx = np.asarray(Mm.ridx, dtype=int)
    R = K.eta.shape[1]
    ll = 0.0
    g = np.zeros(Pt)
    Bh = np.zeros((Pt, Pt))
    ess_sum = 0.0
    w_sum = 0.0
    for b, G in enumerate(K.blk):
        J, T = G.J, G.T
        Q = R * G.sets
        V = (G.X2 @ Beta[:Q].T).reshape(T, J, Q)                        # the operations run along the draws
        V -= V.max(axis=1, keepdims=True)
        p = np.exp(V)
        s = p.sum(axis=1, keepdims=True)
        lp = (V - np.log(s)).reshape(T * J, Q)
        p /= s
        Bs = p.reshape(T * J, Q).T @ G.X2                               # [Q, P] expected regressors, summed over the tasks
        M = np.concatenate([Dm[:Q], Dm[:Q, :P] * Bs, Dm[:Q, P:] * Bs[:, ridx]], axis=1)
        y = np.asarray(Y[b])
        wb = np.ones(y.shape[0]) if W is None else np.asarray(W[b], dtype=float).ravel()
        w_sum += wb.sum()
        for k in range(G.sets):
            rk = slice(k * R, (k + 1) * R)
            lpk = lp[:, rk]
            Mk = M[rk]
            mem = np.asarray(G.members[k])
            chunk = max(1, int(4e6 // R))                               # respondents at a time, to bound memory
            for c0 in range(0, mem.size, chunk):
                ii = mem[c0:c0 + chunk]
                n = ii.size
                w = wb[ii]
                cols = (np.arange(T) * J + y[ii]).ravel()
                chosen = scipy.sparse.csr_matrix((np.ones(n * T), cols, np.arange(0, n * T + 1, T)), shape=(n, T * J))
                LP = chosen @ lpk                                       # [n, R] log-probability of each sequence at each draw
                mx = LP.max(axis=1, keepdims=True)
                LP -= mx
                Wd = np.exp(LP, out=LP)
                sw = Wd.sum(axis=1, keepdims=True)
                ll += float(np.sum(w * (mx + np.log(sw / R)).ravel()))
                A = chosen @ G.X2                                       # [n, P] chosen regressors, summed over the tasks
                Wd /= sw                                                # weights of the draws given the sequence
                WM = Wd @ Mk
                Sc = np.concatenate([A, A[:, ridx]], axis=1) * WM[:, :Pt] - WM[:, Pt:]
                g += Sc.T @ w
                Bh += Sc.T @ (w[:, None] * Sc)
                ess_sum += float(np.sum(w / np.einsum("nr,nr->n", Wd, Wd)))
    return ll, g, Bh, ess_sum / w_sum


# ============================================================================ the estimator
class _Search:
    """One maximisation of the simulated likelihood, in scaled parameters z = th * xs (the nested functions of dd_mxlfit)."""

    def __init__(self, Mm, K: Setup, Y: Any, W: Optional[list], sc: np.ndarray, z0: np.ndarray) -> None:
        self.Mm, self.K, self.Y, self.W, self.sc = Mm, K, Y, W, sc
        self.z = z0.copy()
        self.evaluations = 0
        self.iterations = 0
        self.H: Optional[np.ndarray] = None
        self.f, self.g, self.Bh = self.objective(self.z)

    def objective(self, z: np.ndarray) -> tuple:
        """Minus the log-likelihood in the scaled parameters, its gradient, and the outer product of the scores."""
        self.evaluations += 1
        ll, g, B, _ = mxlloglik(self.Mm, self.K, self.Y, z * self.sc, self.W)
        return -ll, -g * self.sc, B * np.outer(self.sc, self.sc)

    def bfgs(self) -> None:
        Pt = self.z.size
        Hi = _start_metric(self.Bh)
        for _ in range(200):
            d = -Hi @ self.g
            slope = float(self.g @ d)
            if not slope < 0:                       # rounding spoiled the metric: start again from steepest descent
                Hi = np.eye(Pt) / max(float(np.linalg.norm(self.g)), 1.0)
                d = -Hi @ self.g
                slope = float(self.g @ d)
            if -slope < 1e-7:
                return
            t = min(1.0, 5 / float(np.max(np.abs(d))))      # no step moves utility by more than about 5 at the largest level
            accepted = False
            for _ in range(30):
                zn = self.z + t * d
                fn, gn, _ = self.objective(zn)
                if math.isfinite(fn) and np.all(np.isfinite(gn)) and fn <= self.f + 1e-4 * t * slope:
                    accepted = True
                    break
                t /= 2
            self.iterations += 1
            if not accepted:
                return                              # the Newton stage decides whether this is a maximum
            s = zn - self.z
            yv = gn - self.g
            self.z, self.f, self.g = zn, fn, gn
            sy = float(s @ yv)
            if sy > 1e-10 * np.linalg.norm(s) * np.linalg.norm(yv):
                rho = 1 / sy
                A = np.eye(Pt) - rho * np.outer(s, yv)
                Hi = A @ Hi @ A.T + rho * np.outer(s, s)

    def newton(self) -> str:
        """Newton steps with the observed Hessian until the step is negligible; returns how it ended."""
        self.H = None
        zH = self.z
        se = np.full(self.z.size, np.inf)
        it = 0
        while it < 20:                              # at most 20 Newton steps
            # the Hessian is computed again when the estimate has left the point where it was taken
            if self.H is None or np.any(np.abs(self.z - zH) > 0.02 * se):
                self.H = self.hessian(self.z)
                zH = self.z
                if not np.all(np.isfinite(self.H)):
                    return "hessian"
                try:
                    factor = scipy.linalg.cho_factor(self.H, check_finite=False)
                except np.linalg.LinAlgError:
                    return "saddle"
                if rcond(self.H) < 1e-12:
                    return "hessian"
                se = np.sqrt(np.diag(np.linalg.inv(self.H)))
            step = -scipy.linalg.cho_solve(factor, self.g, check_finite=False)
            dec = -float(self.g @ step)
            if dec < 1e-8 and np.all(np.abs(step) <= 1e-6 * (1 + np.abs(self.z))):
                if np.array_equal(zH, self.z):
                    return "ok"
                # The step is negligible, but this Hessian is that of an earlier point (at most 0.02 standard errors
                # away). The covariance of the estimates is the inverse of the Hessian at the estimates themselves:
                # take it there, check it, and test the step once more.
                self.H = None
                continue
            it += 1
            t = 1.0
            accepted = False
            for _ in range(25):
                zn = self.z + t * step
                fn, gn, _ = self.objective(zn)
                if math.isfinite(fn) and np.all(np.isfinite(gn)) and fn <= self.f + 1e-12 * (1 + abs(self.f)):
                    accepted = True
                    break
                t /= 2
            if not accepted:
                return "linesearch"
            self.z, self.f, self.g = zn, fn, gn
        return "iterations"

    def leave_saddle(self) -> bool:
        """A step along the direction in which the likelihood curves upwards, to whichever side is better."""
        lam, Q = np.linalg.eigh(self.H)
        if not lam[0] < 0:
            return False
        v = Q[:, 0]
        best = self.f
        zb = None
        for t in (1, 0.3, 0.1, 0.03, 0.01):
            for sgn in (1, -1):
                zn = self.z + sgn * t * v
                fn = self.objective(zn)[0]
                if math.isfinite(fn) and fn < best - 1e-10 * (1 + abs(self.f)):
                    best = fn
                    zb = zn
            if zb is not None:
                self.z = zb
                return True
        return False

    def hessian(self, z: np.ndarray) -> np.ndarray:
        """Central differences of the analytic gradient; the parameters are of order one after scaling."""
        Pt = z.size
        H = np.zeros((Pt, Pt))
        for i in range(Pt):
            e = np.zeros(Pt)
            e[i] = 1e-4 * max(1.0, abs(z[i]))
            H[:, i] = (self.objective(z + e)[1] - self.objective(z - e)[1]) / (2 * e[i])
        return (H + H.T) / 2


def mxlfit(Mm, K: Setup, Y: Any, th0: np.ndarray) -> MxlFit:
    """Maximum simulated likelihood estimates of a mixed logit (dd_mxlfit), from the starting values th0 [Pt].

    BFGS with a backtracking line search, started from the outer product of
    the scores, then Newton steps with the observed Hessian. Where BFGS stops
    at a saddle (a spread near zero is a stationary point of the likelihood),
    the search goes on along the direction of negative curvature. The
    parameters are scaled by the size of their regressors (``Mm.xs``). In
    rppanel, respondents of a block who made the same choices with the same
    draws are counted once, with their number as weight.

    ok only if a maximum was found: the Newton step computed with the Hessian
    at the estimates is negligible (its decrement below 1e-8 and every element
    below 1e-6 of the parameter), the Hessian is positive definite and well
    conditioned, and the variances are finite and positive. V is the inverse
    of the observed Hessian of minus the log-likelihood at the estimates
    themselves, from central differences of the analytic gradient.

    reason: '' or why not: 'start' (no finite likelihood at th0),
    'iterations', 'linesearch' (no step improves the likelihood), 'hessian'
    (singular, or not positive definite with no way out: the choices do not
    identify the parameters), 'diverged' (estimates beyond any plausible
    value). A spread can come out with either sign: the model depends on its
    absolute value only, the simulated likelihood nearly so.
    """
    sc = 1 / np.asarray(Mm.xs, dtype=float).ravel()
    Pt = Mm.Pt
    z0 = np.asarray(th0, dtype=float).ravel() / sc
    none = MxlFit(th=np.full(Pt, np.nan), V=np.full((Pt, Pt), np.nan), ok=False)
    W = None
    if K.type == "rppanel":
        K, Y, W = _distinct_sequences(K, Y)
    with np.errstate(all="ignore"):
        q = _Search(Mm, K, Y, W, sc, z0)
        if not math.isfinite(q.f) or not np.all(np.isfinite(q.g)):
            return replace(none, reason="start", evaluations=q.evaluations)
        for attempt in range(1, 5):
            q.bfgs()
            status = q.newton()
            if status != "saddle" or attempt == 4 or not q.leave_saddle():
                break
            q.f, q.g, q.Bh = q.objective(q.z)
        out = replace(none, loglik=-q.f, iterations=q.iterations, evaluations=q.evaluations)
        if status != "ok":
            return replace(out, reason="hessian" if status == "saddle" else status)
        Vz = np.linalg.inv(q.H)
        if np.any(np.abs(q.z) > 1e3 * (1 + np.abs(z0))):
            return replace(out, reason="diverged")
        if not np.all(np.isfinite(Vz)) or np.any(np.diag(Vz) <= 0):
            return replace(out, reason="hessian")
        th = q.z * sc
        return replace(out, ok=True, th=th, V=Vz * np.outer(sc, sc), ess=mxlloglik(Mm, K, Y, th, W)[3])


def _start_metric(Bh: np.ndarray) -> np.ndarray:
    """Inverse of the outer product of the scores, which is close to the Hessian when the model is the one that
    generated the data; with a ridge where it is singular (a spread at zero has a zero score)."""
    if np.all(np.isfinite(Bh)):
        dg = np.diag(Bh)
        Bh = Bh + 1e-6 * np.diag(np.maximum(dg, dg.max() * 1e-8 + _TINY))
        if rcond(Bh) > 1e-12:
            return np.linalg.inv(Bh)
    return np.eye(Bh.shape[0])


def _distinct_sequences(K: Setup, Y: list) -> tuple:
    """The distinct choice sequences of every block and set of draws, and how many respondents made each: the
    likelihood needs every one of them only once."""
    blk, Yd, W = [], [], []
    for b, G in enumerate(K.blk):
        yb, wb, mem = [], [], []
        n0 = 0
        for k in range(G.sets):
            u, n = np.unique(np.asarray(Y[b])[G.members[k]], axis=0, return_counts=True)
            yb.append(u)
            wb.append(n.astype(float))
            mem.append(np.arange(n0, n0 + u.shape[0]))
            n0 += u.shape[0]
        Yd.append(np.concatenate(yb))
        W.append(np.concatenate(wb))
        blk.append(replace(G, members=mem))
    return replace(K, blk=blk), Yd, W
