"""Laplace surrogate of a panel mixed logit. Ports of private/dd_lapinfo.m and private/dd_lapdesign.m. Work package M3-L1.

The search needs models whose information adds up over choice tasks. The
information of a panel mixed logit does not: it belongs to whole sequences of
choices and has to be simulated. ``lapinfo`` approximates it from sums of
multinomial-logit informations at draws of the coefficients, which do add up,
so the search can update it from the rows that change, and it has no
simulation noise beyond the fixed coefficient draws.

A respondent with coefficients b who answers tasks with information Hb tells
about b as much as an estimate with covariance inv(Hb) would. In the
population that estimate has the covariance inv(Hb) + T, T being the variances
of the coefficients, so the respondent contributes

    means          W = inv(inv(Hb) + T) = Hb - Hb*T^.5*inv(I + T^.5*Hb*T^.5)*T^.5*Hb
    spreads k, l   2 * c_k*c_l*t_k*t_l * W_kl^2,    t = c*spread = T_kk^.5

(c = 1 for normal and, for the underlying normal, lognormal coefficients,
1/sqrt(3) for uniform and 1/sqrt(6) for triangular ones). W is averaged over
the draws of b. Unlike the multinomial logit at the prior means, this takes
into account that a respondent's answers are correlated (W never exceeds
inv(T)), that choice probabilities differ between respondents, and that the
spreads are estimated too.

Who fills what: ``search.model.search_model`` (option PanelSurrogate
'laplace') gives the model its ``Lap``; ``draws.draws`` then draws the
coefficients (``Draws.B``, the prior draw varies fastest) and completes
``Lap.t`` and ``Lap.nOut`` in the copy of the specification that it returns.
A ``Lap`` belongs to the draws it was completed with: keep each pair together.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Optional, Sequence

import numpy as np

#: c of every distribution of a random coefficient (rdist 1 normal, 2 lognormal, 3 uniform, 4 triangular): its
#: standard deviation is c * spread (dd_searchmodel)
SPREAD_TO_SD = np.array([1.0, 1.0, 1.0 / np.sqrt(3.0), 1.0 / np.sqrt(6.0)])


@dataclass
class Lap:
    """Laplace surrogate of a panel model (MATLAB: Mm.lap)."""

    units: int                          # respondents who share a design: the number of blocks, or 1
    c: np.ndarray                       # [Pr] standard deviation of a random coefficient = c * its spread
    t: Optional[np.ndarray] = None      # [nOut, Pr] standard deviations for every prior draw (set by draws.draws)
    nOut: int = 1                       # prior draws (set by draws.draws)
    nIn: int = 32                       # coefficient draws for every prior draw (option LaplaceDraws)
    nOutMax: int = 16                   # most prior draws (option PanelBayesDraws)


#: Most numbers (P * P * designs * draws) that ``lapinfo`` works on at a time: about half a megabyte, so that its
#: arrays stay in the cache of a core. Larger stacks of designs are done in pieces (measured: 2 to 3 times faster).
PAGE_CELLS = 60000


def lapinfo(H, model, grad: bool = False):
    """Approximate information of a panel mixed logit from task informations (dd_lapinfo).

    H [n, R, P, P]: for n designs, the multinomial-logit information of all
    tasks of the design, summed, at the R coefficient vectors of the draws
    (``Draws.B`` of a Laplace surrogate: column r belongs to the prior draw
    ``r % nOut`` and to the coefficient draw ``r // nOut``).
    Returns I [n, nOut, Pt, Pt], the approximate information of the means and
    the spreads from one replication of the design. With ``model.lap.units``
    = the number of blocks, every respondent answers one block and Hb is taken
    as the design's information / units.

    When R is not a multiple of ``lap.nOut`` (a subset of the draws, used to
    screen moves) the result is one average, I [n, 1, Pt, Pt]. The columns keep
    the prior draws they have in the full set, so a subset must be its first
    columns.

    grad (for ``crit.critgrad``): returns (I, W, K, t, ct) with, for the first
    design, W [R, P, P] and K = inv(I + T*Hb) [R, P, P], and t [nOut, Pr],
    ct = c * t [nOut, Pr]; then W = Hb*K and dW = K'*dHb*K.
    """
    L = model.lap
    if L.t is None:
        raise ValueError("lapinfo: the Laplace surrogate has no draws yet (draws.draws completes it)")
    H = np.asarray(H, dtype=float)
    n, R, P = H.shape[0], H.shape[1], H.shape[-1]
    ri = np.asarray(model.ridx, dtype=np.int64)
    Pr = ri.size
    n_out = int(L.nOut)
    out = np.arange(R) % n_out          # the prior draw of every column
    t = np.asarray(L.t, dtype=float).reshape(n_out, Pr)
    ct = np.asarray(L.c, dtype=float).ravel() * t
    if R % n_out != 0:
        n_out = 1                       # a subset of the draws (screening of moves): one average
    T, CT = t[out].T, ct[out].T         # [Pr, R]
    if grad:
        I, Wp = _lapinfo(H[:1], L.units, T, CT, ri, n_out, True)
        if n > 1:
            I = np.concatenate([I, lapinfo(H[1:], model)])
        W = np.ascontiguousarray(Wp.reshape(P * P, R).T).reshape(R, P, P)
        K = np.zeros((R, P, P))
        K[:, np.arange(P), np.arange(P)] = 1.0
        if Pr:
            # inv(I + T*Hb) = I - T*W, because W = Hb - Hb*T*W: no inverse is needed
            K[:, ri, :] -= (T.T ** 2)[:, :, None] * W[:, ri, :]
        return I, W, K, t, ct
    step = max(1, PAGE_CELLS // (R * P * P))
    if n <= step:
        return _lapinfo(H, L.units, T, CT, ri, n_out, False)[0]
    return np.concatenate([_lapinfo(H[c:c + step], L.units, T, CT, ri, n_out, False)[0] for c in range(0, n, step)])


def _lapinfo(H: np.ndarray, units, T: np.ndarray, CT: np.ndarray, ri: np.ndarray, n_out: int, keep: bool):
    """``lapinfo`` for one piece of the stack: (I [n, n_out, Pt, Pt], W [P, P, n * R] or None).

    The work is on arrays [P, P, pages] with one page per design and draw.
    With the pages as the last axis every operation runs along them, which is
    several times faster in numpy than the same arithmetic page by page.
    """
    n, R, P = H.shape[0], H.shape[1], H.shape[-1]
    Pr = ri.size
    N = n * R
    W = np.empty((P, P, N))             # Hb; becomes W
    W.reshape(P * P, N)[:] = H.reshape(N, P * P).T
    if units != 1:
        W /= units
    n_in = R // n_out
    I = np.zeros((n, n_out, P + Pr, P + Pr))
    if Pr:
        if n > 1:
            T, CT = np.tile(T, (1, n)), np.tile(CT, (1, n))
        # The bordered matrix [I + T*Hb(ri, ri)*T, . ; Hb(:, ri)*T, Hb] of dd_lapinfo, kept as its three blocks
        # M, C and W. Eliminating the first Pr rows and columns leaves W. The pivots are at least 1, so no
        # pivoting is needed; the operations and their order are MATLAB's.
        C = W[:, ri, :] * T                                         # [P, Pr, N]
        M = C[ri] * T[:, None, :]                                   # [Pr, Pr, N]
        for j in range(Pr):
            M[j, j] += 1.0
        for j in range(Pr):
            d = M[j, j]
            vc = C[:, j]
            wc = vc / d
            if j + 1 < Pr:
                vm = M[j + 1:, j]
                wm = vm / d
                M[j + 1:, j + 1:] -= vm[:, None] * wm[None]
                C[:, j + 1:] -= vc[:, None] * wm[None]
            W -= vc[:, None] * wc[None]
        Ss = (2.0 * CT)[:, None] * CT[None] * W[ri[:, None], ri[None, :]] ** 2
        # the coefficient draw is the slow index of the columns: [., ., n, n_in, n_out], summed over the coefficient draws
        I[:, :, P:, P:] = Ss.reshape(Pr, Pr, n, n_in, n_out).sum(axis=3).transpose(2, 3, 0, 1)
    I[:, :, :P, :P] = W.reshape(P, P, n, n_in, n_out).sum(axis=3).transpose(2, 3, 0, 1)
    I /= n_in
    if units != 1:
        I *= units
    return I, (W if keep else None)


def lapdesign(model, X, d, groups: Sequence):
    """Laplace approximation of the information of a blocked design (dd_lapdesign).

    model and d are a panel model prepared by ``search_model`` (option
    PanelSurrogate 'laplace') and its draws; X [S, J, P] is the coded design;
    groups lists, for every block, the rows that one respondent answers
    (0-based). Returns I [1, nOut, Pt, Pt], the sum over groups of the
    approximate information of ``lapinfo``.

    The search approximates every block by the average block
    (``model.lap.units``). Here each block enters with its own tasks. The
    result already is the information of means and spreads: pass it to
    ``crit.crit`` with a model whose ``lap`` is None.
    """
    from .info import rowinfo           # info imports crit, which calls this module

    Mm = replace(model, lap=replace(model.lap, units=1))
    Is = rowinfo(Mm, X, d)              # [S, R, P, P]
    I = 0.0
    for g in groups:
        rows = np.asarray(g, dtype=np.int64).ravel()
        I = I + lapinfo(Is[rows].sum(axis=0)[None], Mm)
    return I
