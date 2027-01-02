"""Improve a design by replacing whole choice tasks. Port of private/dd_rowexchange.m.

For every row in random order, each candidate task (``candidates.py``) that
keeps the level frequencies within their bounds and does not repeat another
row is tried in its place; the best replacement is made if it lowers the
objective. This is a modified Fedorov exchange. Unlike a swap within a column
it changes several attributes of a task at once, which matters when
constraints tie attributes together, and it changes the level frequencies, so
it only has room to work where they are not fixed. Passes repeat until one
makes no replacement (at most ``o.MaxPasses``).

The gradient of the objective bounds what every candidate can achieve, and
only candidates that could improve the design are evaluated (for a median over
prior draws and the Laplace surrogate the gradient ranks them, and the best
``16 * o.ScreenTop`` are evaluated). With many prior draws those are first
ranked on the draws stored in the pool, and the best are evaluated on all
draws.

All candidates that are evaluated for a row go through ``crit`` as one stack
of information matrices (in the chunk sizes of the MATLAB code: 16, 64, 256,
... while the bound says that a better one may follow); nothing is evaluated
task by task. Given the same order of the rows, the replacements are those of
MATLAB, except where two candidates have the same objective to the last digit
(see ``_best``).

Not copied from MATLAB: tasks are compared by their position in the candidate
pool, not by a hash (``candidates.py``); and the dead variable ``X`` of
dd_rowexchange.m (lines 25, 30, 163) is left out.
"""
from __future__ import annotations

import math
import time
from dataclasses import dataclass
from typing import Mapping, Optional, Sequence

import numpy as np

from .. import crit as _crit
from ..info import rowinfo
from ..regressors import X as _X
from ..rng import START, stream
from .candidates import CandidatePool, mirror_image

#: Largest number of elements of the stacked information matrices in one call of ``crit``.
_MAX_ELEMENTS = 4e6


@dataclass
class ExchangeStats:
    """What a call of ``row_exchange`` did (MATLAB: the struct ``st``)."""

    passes: int = 0
    evaluations: int = 0            # candidate replacements whose criterion was computed
    moves: int = 0                  # replacements made
    timedOut: bool = False


def _gradient(It: np.ndarray, model, criterion: str, d=None) -> Optional[np.ndarray]:
    """``crit.critgrad`` (dd_critgrad) in the layout of this module: It [R, Pt, Pt] -> G [R, Pt, Pt], or None.

    This is the only place that knows how ``critgrad`` is called: with the
    information of one design as ``crit`` takes it, [1, R, Pt, Pt] (MATLAB:
    Pt-by-Pt-by-1-by-R). It may answer with G alone or, as MATLAB, with
    (G, exact); G with or without the leading axis; None or an empty array
    when a parameter is not identified for some draw. d: the draws of the
    model, which the C-error and the S-error need.
    """
    G = _crit.critgrad(It[None], model, criterion) if d is None else _crit.critgrad(It[None], model, criterion, d=d)
    if isinstance(G, tuple):
        G = G[0]
    if G is None or np.size(G) == 0:
        return None
    return np.asarray(G, dtype=float).reshape(It.shape)


def _values(base: Mapping, cand_I: Mapping, models: Sequence, w: np.ndarray, act: Sequence[int], DR: Sequence, rsub=None) -> np.ndarray:
    """Objective of n designs: for every active model m, ``base[m] [R, Pt, Pt] + cand_I[m] [n, R, Pt, Pt]`` through ``crit``.

    base[m] is the information of the design without the row that is replaced,
    cand_I[m] the information of n candidates for its place, both for the
    draws DR[m] of the model (rsub[m]: only these draws of it). One call of
    ``crit`` per model for all n; in pieces when the stack would be large (the
    values are the same).
    """
    n = cand_I[act[0]].shape[0]
    per = max(max(int(np.prod(cand_I[m].shape[1:])) for m in act), 1)
    step = max(16, int(_MAX_ELEMENTS // per))
    f = np.zeros(n)
    for c0 in range(0, n, step):
        for m in act:
            f[c0:c0 + step] += w[m] * _crit.crit(base[m][None] + cand_I[m][c0:c0 + step], models[m], models[m].crit, DR[m],
                                                 None if rsub is None else rsub[m])[0]
    return f


def _best(f: np.ndarray, ii: np.ndarray, s: int) -> int:
    """Position of the best of the replacements ii of row s, whose objectives are f: the first of the smallest (MATLAB: min).

    Two replacements can have the same objective, for example a task and its
    mirror image. Which of them comes first then depends on the last digit of
    the gradient, the one thing in which a run can differ from MATLAB's for
    the same order of the rows. The choice is a function of its own so that
    the tests can make it the way MATLAB's rounding did
    (tests/test_s3_rowexchange.py).
    """
    f[np.isnan(f)] = math.inf
    return int(np.argmin(f))


def row_exchange(C, D: np.ndarray, DR: Sequence, o, pool: CandidatePool, rng=None, trace: Optional[list] = None):
    """Replace whole tasks by the best candidate (modified Fedorov exchange; dd_rowexchange).

    C: the compiled specification as the search sees it; D [S, K]: the design
    (level indices); DR: the draws of every model; o: options (``ScreenTop``,
    ``MaxPasses``, ``Tol``, ``deadline``); pool: the candidate tasks
    (``candidate_pool``); rng: the random generator that orders the rows of a
    pass (anything with ``permutation(n)``; default: the stream of the first
    start of ``o.Seed``); trace: a list that receives one tuple (row, candidate,
    objective after the replacement) per replacement made.

    Returns (D, obj, st): the improved design (a new array), its objective and
    ``ExchangeStats``.
    """
    if rng is None:
        rng = stream(o.Seed, START)
    S, K, M = int(C.S), int(C.K), int(C.M)
    w = np.asarray(C.w, dtype=float)
    models = C.model
    act = [int(m) for m in np.flatnonzero(w > 0)]
    D = np.array(D, dtype=np.int64, copy=True)
    Is: list = [None] * M           # information of every row [S, R, Pt, Pt]
    It: list = [None] * M           # information of the design [R, Pt, Pt]
    fm = np.zeros(M)
    for m in act:
        Is[m] = np.ascontiguousarray(rowinfo(models[m], _X(models[m], D), DR[m]))
        It[m] = Is[m].sum(axis=0)
        fm[m] = _crit.crit(It[m][None], models[m], models[m].crit, DR[m])[0][0]
    obj = float(sum(w[m] * fm[m] for m in act))

    # level frequencies, all columns in one table: position off[k] + l holds level l of column k
    L = np.asarray(C.L, dtype=np.int64)
    off = np.concatenate([[0], np.cumsum(L)[:-1]]).astype(np.int64)
    lo = np.concatenate([np.asarray(C.lo[k], dtype=float) for k in range(K)])
    hi = np.concatenate([np.asarray(C.hi[k], dtype=float) for k in range(K)])
    cnt = np.zeros(int(L.sum()))
    np.add.at(cnt, (D + off).ravel(), 1)
    bounded = bool(np.any(lo > 0) or np.any(hi < S))
    cand_flat = pool.D + off                            # [nCand, K]
    enter = None                                        # [nCand, K]: the level of the candidate has room for one more row

    # which candidate every row is, and of which candidate it is the mirror image (-1: of none). MATLAB compares
    # hashes of the rows; the positions say the same without the false matches that a hash allows.
    unique = bool(C.unique)
    jrow = pool.index_of(D)
    pairs = C.mirrorPairs if (unique and C.mirror) else []
    jmir = [pool.index_of(mirror_image(C, D, pair)) for pair in pairs]

    st = ExchangeStats()
    nCand = pool.n
    screen = not all(pool.full[m] for m in act)
    n_wide = 16 * int(o.ScreenTop)
    n_top = 2 * int(o.ScreenTop)
    exact = all(getattr(models[m], "lap", None) is None and models[m].stat not in ("median", "midmean") for m in act)
    gC = None                       # first-order change of the objective: adding each candidate,
    gO = np.zeros(S)                # and taking away each row

    def gradients():
        a = np.zeros(nCand)
        b = np.zeros(S)
        for mm in act:
            G = _gradient(It[mm], models[mm], models[mm].crit, DR[mm] if models[mm].crit in ("c", "s") else None)
            if G is None:
                return None, b
            R = G.shape[0]
            b += w[mm] * (Is[mm].reshape(S, -1) @ G.ravel())
            rr = pool.rsub[mm]
            a += w[mm] * R / rr.size * (pool.I[mm].reshape(nCand, -1) @ np.ascontiguousarray(G[rr]).ravel())
        return a, b

    for npass in range(1, int(o.MaxPasses) + 1):
        improved = False
        for s in rng.permutation(S):
            s = int(s)
            # candidates that keep every column within its frequency bounds
            if bounded:
                if enter is None:
                    enter = (cnt + 1 <= hi)[cand_flat]
                leave = (cnt - 1 >= lo)[D[s] + off]
                ok = ((pool.D == D[s]) | (enter & leave)).all(axis=1)
            else:
                ok = np.ones(nCand, dtype=bool)
            # not the task that is there, and no task (or mirror image of a task) of another row
            if unique:
                ok[jrow[jrow >= 0]] = False
                for jm in jmir:
                    t = np.delete(jm, s)
                    ok[t[t >= 0]] = False
            elif jrow[s] >= 0:
                ok[jrow[s]] = False
            if gC is None and math.isfinite(obj):
                gC, gO = gradients()
            if gC is not None:
                d = gC - gO[s]
                if exact and not screen:
                    ok &= d < -obj * o.Tol
                elif np.count_nonzero(ok) > n_wide:
                    od = np.argsort(np.where(ok, d, np.inf), kind="stable")[:n_wide]
                    ok = np.zeros(nCand, dtype=bool)
                    ok[od] = True
            idx = np.flatnonzero(ok)
            if idx.size == 0:
                continue
            if screen and idx.size > n_top:
                # ranked on the draws that the pool holds
                sub = {m: (It[m][pool.rsub[m]] - Is[m][s][pool.rsub[m]]) for m in act}
                fs = _values(sub, {m: pool.I[m][idx] for m in act}, models, w, act, DR, pool.rsub)
                st.evaluations += int(idx.size)
                idx = idx[np.argsort(fs, kind="stable")[:n_top]]
            # the replacements on all prior draws; where the bound is exact, the most
            # promising first, until none of the others can be better
            lb = None
            if gC is not None and exact and not screen:
                lb = obj + gC[idx] - gO[s]
                od = np.argsort(lb, kind="stable")
                lb = lb[od]
                idx = idx[od]
            base = {m: It[m] - Is[m][s] for m in act}
            fb = math.inf
            c = -1
            In: dict = {}
            c1 = 0
            nb = 16
            while c1 < idx.size:
                c0 = c1
                if lb is not None:
                    if lb[c0] >= fb:
                        break
                    c1 = min(idx.size, c1 + nb)
                    nb = 4 * nb
                else:
                    c1 = idx.size
                ii = idx[c0:c1]
                Ii = {}
                for m in act:
                    if pool.full[m]:
                        Ii[m] = pool.I[m][ii]
                    else:
                        Ii[m] = rowinfo(models[m], pool.X[m][ii], DR[m])
                f = _values(base, Ii, models, w, act, DR)
                st.evaluations += int(ii.size)
                i1 = _best(f, ii, s)
                if f[i1] < fb:
                    fb = float(f[i1])
                    c = int(ii[i1])
                    In = {m: Ii[m][i1].copy() for m in act}
            if fb < obj * (1 - o.Tol) or (not math.isfinite(obj) and math.isfinite(fb)):
                cnt[D[s] + off] -= 1
                cnt[pool.D[c] + off] += 1
                enter = None
                D[s] = pool.D[c]
                jrow[s] = c
                for i, jm in enumerate(jmir):
                    jm[s] = pool.mirror[i][c]
                for m in act:
                    It[m] = It[m] - Is[m][s] + In[m]
                    Is[m][s] = In[m]
                    fm[m] = _crit.crit(It[m][None], models[m], models[m].crit, DR[m])[0][0]
                obj = float(sum(w[m] * fm[m] for m in act))
                improved = True
                st.moves += 1
                gC = None
                if trace is not None:
                    trace.append((s, c, fb))
        st.passes = npass
        for m in act:
            It[m] = Is[m].sum(axis=0)
            fm[m] = _crit.crit(It[m][None], models[m], models[m].crit, DR[m])[0][0]
        gC = None
        obj = float(sum(w[m] * fm[m] for m in act))
        if not improved:
            break
        if time.time() > o.deadline:
            st.timedOut = True
            break
    return D, obj, st
