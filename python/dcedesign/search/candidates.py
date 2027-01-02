"""Candidate choice tasks for row exchange and the exhaustive search. Port of private/dd_candidates.m.

All feasible tasks when they can be listed (at most ``o.CandidateMax``),
otherwise a random sample of feasible tasks, the same for a given seed. For
every active model the coded regressors of the candidates are stored, and
their information matrices: for all prior draws when that fits in memory,
otherwise for the first draws only (used to rank candidates; the best are then
evaluated on all draws).

What is not as in the MATLAB file, and what is not as python/PLAN.md foresaw:

* MATLAB recognises equal tasks by their row keys (``C.hashW``; exact since
  0.6.0, a random linear hash before). Here a candidate is known by
  its position in the pool: ``index_of`` finds the candidate that equals a
  given task, and ``mirror`` holds, for every pair of interchangeable
  alternatives, the candidate that is the mirror image of each candidate.
* The sample is drawn with MATLAB's own generator (``_matlab.MatlabMT`` with
  the seed ``mod(Seed + 7001, 2^32 - 1)``, and ``matlab_randperm``), not with
  ``rng.stream(seed, rng.POOL)``: the pool is then the one MATLAB builds for
  the same seed, in all three cases. A search still differs from MATLAB's,
  because the order in which it visits the rows does.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Optional, Sequence

import numpy as np

from .._matlab import MatlabMT
from ..draws import Draws, sub_draws
from ..feasible import rowok
from ..info import rowinfo
from ..regressors import X as _X

#: Largest number of elements of the stored candidate informations of one model (dd_candidates.m:57).
MAX_ELEMENTS = 2.5e7


@dataclass
class CandidatePool:
    """The candidate tasks (MATLAB: the struct ``cand`` of dd_candidates)."""

    D: np.ndarray                   # [nCand, K] level indices, distinct rows
    all: bool                       # every feasible task is a candidate
    X: list                         # per model [nCand, J, P]; None for a model without weight
    I: list                         # per model [nCand, Rc, Pt, Pt]; None for a model without weight
    rsub: list                      # per model: the prior draws that I covers (0-based); None for a model without weight
    full: np.ndarray                # [M] bool: I covers all prior draws
    mirror: list                    # per mirror pair [nCand]: the candidate that is the mirror image, -1 = not in the pool
    _where: dict = field(default_factory=dict, repr=False)      # bytes of a row -> its position

    @property
    def n(self) -> int:
        return int(self.D.shape[0])

    def index_of(self, rows: np.ndarray) -> np.ndarray:
        """Position in the pool of every task of rows [n, K]; -1 for a task that is not a candidate."""
        keys = _keys(rows)
        return np.fromiter((self._where.get(k, -1) for k in keys), dtype=np.int64, count=len(keys))


def _keys(rows: np.ndarray) -> list:
    """One hashable key per row (the bytes of its level indices)."""
    rows = np.ascontiguousarray(rows, dtype=np.int64)
    if rows.ndim == 1:
        rows = rows.reshape(1, -1)
    n, K = rows.shape
    raw = rows.tobytes()
    step = 8 * K
    return [raw[i * step:(i + 1) * step] for i in range(n)]


def mirror_image(C, D: np.ndarray, pair) -> np.ndarray:
    """The tasks D with the columns of two interchangeable alternatives exchanged."""
    D = np.asarray(D)
    Dm = D.copy()
    Dm[:, np.concatenate([pair.ka, pair.kb])] = D[:, np.concatenate([pair.kb, pair.ka])]
    return Dm


def all_tasks(L: Sequence[int]) -> np.ndarray:
    """Every task [prod(L), K] in the order of MATLAB's ndgrid: the first column varies fastest."""
    L = [int(v) for v in L]
    n = math.prod(L)
    D = np.empty((n, len(L)), dtype=np.int64)
    i = np.arange(n, dtype=np.int64)
    for k, lk in enumerate(L):
        D[:, k] = i % lk
        i //= lk
    return D


def _unique_stable(D: np.ndarray) -> np.ndarray:
    """First occurrences of the rows, in order of appearance (MATLAB: unique(D, 'rows', 'stable'))."""
    if D.shape[0] == 0:
        return D
    _, first = np.unique(D, axis=0, return_index=True)
    return D[np.sort(first)]


def matlab_randperm(rs: MatlabMT, n: int, k: Optional[int] = None) -> np.ndarray:
    """MATLAB's ``randperm(rs, n)`` and ``randperm(rs, n, k)`` for an 'mt19937ar' stream; values 1..n.

    MATLAB does not document how it draws them. What R2026b does was found by
    comparison (tests/reference/s3/randperm.json holds MATLAB's output for
    sizes on both sides of every boundary; tests/test_s3_candidates.py):

    * ``randperm(n)``: the order of n uniform numbers.
    * ``randperm(n, k)`` with k < n/4: one uniform number per value picks one
      of the numbers that are left, and the last of them takes its place.
    * ``randperm(n, k)`` with n/4 <= k < n: two uniform numbers per value. The
      first ones select k numbers in increasing order (sequential sampling,
      Vitter's method A: the number of values skipped is drawn directly); the
      second ones put them in random order (each new value changes places
      with one of those before it, or stays last).
    * ``randperm(n, n)``: that shuffle alone, with n - 1 uniform numbers.
    """
    n = int(n)
    if k is None:
        return np.argsort(np.atleast_1d(rs.rand(n, 1)).ravel(), kind="stable") + 1
    k = int(k)
    p = np.zeros(k, dtype=np.int64)
    if k == 0:
        return p
    if k == n:
        u = np.atleast_1d(rs.rand(n - 1, 1)).ravel() if n > 1 else np.zeros(0)
        p[0] = 1
        for i in range(2, n + 1):
            j = int(math.floor(u[i - 2] * i))
            p[i - 1] = p[j]
            p[j] = i
        return p
    if 4 * k < n:
        u = np.atleast_1d(rs.rand(k, 1)).ravel()
        left = np.arange(1, n + 1, dtype=np.int64)
        for i in range(k):
            m = n - i
            j = int(math.floor(u[i] * m))
            p[i] = left[j]
            left[j] = left[m - 1]
        return p
    u = np.atleast_1d(rs.rand(2, k)).ravel(order="F")       # in the order drawn: value, place, value, place, ...
    top = n - k             # numbers left that will not be selected
    left = n                # numbers left
    cur = 0                 # the last number looked at
    for i in range(1, k + 1):
        x = float(u[2 * i - 2])
        if k - i + 1 >= 2:
            v = 1.0 - x
            skip = 0
            quot = top / left
            while quot > v:
                skip += 1
                top -= 1
                left -= 1
                quot = quot * top / left
            left -= 1
        else:
            skip = int(math.floor(left * x))
        cur += skip + 1
        j = int(math.floor(float(u[2 * i - 1]) * i))
        p[i - 1] = p[j]
        p[j] = cur
    return p


def candidate_pool(C, DR: Sequence[Optional[Draws]], o) -> CandidatePool:
    """The candidate tasks for row exchange with their regressors and task informations (dd_candidates).

    C: the compiled specification as the search sees it; DR: the draws of
    every model; o: options (``Seed``, ``CandidateMax``, ``ScreenDraws``).
    """
    D, complete = candidate_tasks(C, o)
    return pool_of(C, DR, o, D, complete)


def candidate_tasks(C, o):
    """The candidate tasks alone (the first half of dd_candidates): (D [nCand, K], complete).

    All feasible tasks in the order of ndgrid when there are at most
    ``o.CandidateMax`` (complete is then true); a random subset of them in
    that order when all tasks can be listed (at most 20 times as many);
    otherwise the first ``o.CandidateMax`` distinct feasible tasks among
    random ones.
    """
    K = C.K
    L = [int(v) for v in C.L]
    cmax = int(o.CandidateMax)
    rs = MatlabMT((int(o.Seed) + 7001) % (2 ** 32 - 1))
    if math.prod(L) <= 20 * cmax:
        D = all_tasks(L)
        D = D[rowok(C, D)]
        complete = D.shape[0] <= cmax
        if not complete:
            D = D[np.sort(matlab_randperm(rs, D.shape[0], cmax) - 1)]      # a random subset, in the order of the list
    else:
        D = np.zeros((0, K), dtype=np.int64)
        tries = 0
        while D.shape[0] < cmax and tries < 200:
            tries += 1
            Dr = np.column_stack([rs.randi(L[k], 4 * cmax, 1).ravel() - 1 for k in range(K)])
            D = _unique_stable(np.vstack([D, Dr[rowok(C, Dr)]]))
        D = D[:cmax]
        complete = False
    return D, bool(complete)


def pool_of(C, DR: Sequence[Optional[Draws]], o, D: np.ndarray, complete: bool) -> CandidatePool:
    """A pool from given candidate tasks D [nCand, K] (the second half of dd_candidates).

    complete: D holds every feasible task. The rows of D must be distinct.
    """
    D = np.ascontiguousarray(D, dtype=np.int64)
    n = D.shape[0]
    keys = _keys(D)
    where = {k: i for i, k in enumerate(keys)}
    if len(where) != n:
        raise ValueError("candidate tasks must be distinct")
    M = C.M
    Xs: list = [None] * M
    Is: list = [None] * M
    rsubs: list = [None] * M
    full = np.ones(M, dtype=bool)
    for m in np.flatnonzero(np.asarray(C.w, dtype=float) > 0):
        Mm = C.model[m]
        Xs[m] = _X(Mm, D)
        R = int(DR[m].R)
        d = DR[m]
        if n * R * Mm.Pt ** 2 <= MAX_ELEMENTS:
            rsubs[m] = np.arange(R)
        else:
            full[m] = False
            rsubs[m] = np.arange(min(R, max(int(o.ScreenDraws), int(MAX_ELEMENTS // (n * Mm.Pt ** 2)))))
            d = sub_draws(d, rsubs[m])
        Is[m] = _rowinfo_chunked(Mm, Xs[m], d)
    mirror = []
    if C.unique and C.mirror:
        for pair in C.mirrorPairs:
            mk = _keys(mirror_image(C, D, pair))
            mirror.append(np.fromiter((where.get(k, -1) for k in mk), dtype=np.int64, count=n))
    return CandidatePool(D=D, all=bool(complete), X=Xs, I=Is, rsub=rsubs, full=full, mirror=mirror, _where=where)


def _rowinfo_chunked(Mm, Xm: np.ndarray, d: Draws) -> np.ndarray:
    """``rowinfo`` of many tasks, in pieces: its temporary arrays are several times the size of the result."""
    n = Xm.shape[0]
    R = max(1, int(d.R))
    step = max(1, int(2e6 // (R * max(1, Mm.J) * max(1, Mm.Pt))))
    if n <= step:
        return rowinfo(Mm, Xm, d)
    return np.concatenate([rowinfo(Mm, Xm[c0:c0 + step], d) for c0 in range(0, n, step)], axis=0)
