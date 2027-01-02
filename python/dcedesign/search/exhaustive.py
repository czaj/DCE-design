"""Evaluate every design and return the best. Port of private/dd_exhaustive.m.

A design is a set of ``C.S`` feasible choice tasks (distinct ones, unless
``C.unique`` is false) whose level frequencies are within their bounds.
Possible only for small problems: all feasible tasks must be in the candidate
pool and the number of sets must not exceed ``o.ExhaustiveMax``. The result is
the global optimum of the search objective (for Bayesian priors: on the search
draws). Where several designs share the best value to the last digit, the
first in the order of the list is returned; which one that is can differ from
MATLAB by rounding.

Not copied from MATLAB: mirror images are found by the position of a task in
the candidate pool, not by a hash (``candidates.py``).
"""
from __future__ import annotations

import itertools
import math
import time
from typing import Optional, Sequence

import numpy as np

from ..crit import crit
from ..errors import DceError
from .candidates import CandidatePool, candidate_pool

#: Designs evaluated between two looks at the clock (dd_exhaustive.m:62).
CHUNK = 20000
#: Largest number of elements of the stacked information matrices in one call of ``crit``.
_MAX_ELEMENTS = 4e6


def exhaustive_search(C, DR: Sequence, o, pool: Optional[CandidatePool] = None):
    """The best of all designs (dd_exhaustive).

    Returns (D, f, nTried, nValid): the design [S, K] (level indices, tasks in
    the order of the candidate pool), its objective, the number of sets of
    tasks and the number of them that keep the level frequencies (and hold no
    task together with its mirror image). pool: the candidate pool of
    ``candidate_pool(C, DR, o)``, built here when it is not given.

    Raises ``dce:search:exhaustive`` (too large, too few feasible tasks,
    MaxTime reached), ``dce:search:infeasible`` (no set keeps the level
    frequencies) and ``dce:search:notIdentified``.
    """
    if pool is None:
        pool = candidate_pool(C, DR, o)
    S = int(C.S)
    nF = pool.n
    w = np.asarray(C.w, dtype=float)
    act = [int(m) for m in np.flatnonzero(w > 0)]
    nE = nF + (0 if C.unique else S - 1)        # with repeated tasks: sets of S out of nE, shifted below
    total = (math.lgamma(nE + 1) - math.lgamma(S + 1) - math.lgamma(max(nE - S, 0) + 1)) / math.log(10)   # log10 of the number of sets
    if not pool.all or not all(pool.full[m] for m in act):
        raise DceError("search:exhaustive", "Method 'exhaustive' needs every feasible choice task in the candidate pool, with its "
                       "information for all prior draws; this problem has too many. Use the default method.")
    if nE < S:
        raise DceError("search:exhaustive", "Only %d feasible choice tasks exist for %d rows.", nF, S)
    if total > math.log10(o.ExhaustiveMax):
        raise DceError("search:exhaustive", "Method 'exhaustive' would have to evaluate about 10^%.0f designs (%d feasible tasks, %d rows); "
                       "the limit is %g (option ExhaustiveMax). Use the default method.", total, nF, S, o.ExhaustiveMax)
    nTried = math.comb(nE, S)
    combos = np.fromiter(itertools.chain.from_iterable(itertools.combinations(range(nE), S)), dtype=np.int32,
                         count=nTried * S).reshape(nTried, S)       # lexicographic, as nchoosek(1:nE, S)
    if not C.unique:
        combos = combos - np.arange(S, dtype=np.int32)              # every multiset of tasks once
    # level frequencies
    ok = np.ones(nTried, dtype=bool)
    for k in range(C.K):
        lo = np.asarray(C.lo[k])
        hi = np.asarray(C.hi[k])
        if np.all(lo <= 0) and np.all(hi >= S):
            continue
        lev = pool.D[:, k].astype(np.int16)[combos]                 # [nTried, S]
        for l in range(int(C.L[k])):
            c = np.count_nonzero(lev == l, axis=1)
            ok &= (c >= lo[l]) & (c <= hi[l])
    # mirror images of a task inside the same design
    if C.unique and C.mirror:
        for mi in pool.mirror:
            Hm = mi.astype(np.int32)[combos]
            clash = np.zeros(nTried, dtype=bool)
            for a in range(S):
                others = [b for b in range(S) if b != a]
                clash |= (Hm[:, [a]] == combos[:, others]).any(axis=1)
            ok &= ~clash
    combos = combos[ok]
    nValid = int(combos.shape[0])
    if nValid == 0:
        raise DceError("search:infeasible", "No set of %d feasible tasks keeps the level frequencies within their bounds.", S)
    f = math.inf
    best = 0
    per_design = max(sum(int(np.prod(pool.I[m].shape[1:])) for m in act), 1)
    step = max(1, int(_MAX_ELEMENTS // per_design))
    for c0 in range(0, nValid, CHUNK):
        c1 = min(nValid, c0 + CHUNK)
        # in pieces that fit in memory; the first of equal values wins, as in one call
        for p0 in range(c0, c1, step):
            ii = combos[p0:min(c1, p0 + step)]
            fc = np.zeros(ii.shape[0])
            for m in act:
                It = pool.I[m][ii[:, 0]]
                for t in range(1, S):
                    It = It + pool.I[m][ii[:, t]]
                fc += w[m] * crit(It, C.model[m], C.model[m].crit, DR[m])[0]
            fc[np.isnan(fc)] = math.inf
            ib = int(np.argmin(fc))
            if fc[ib] < f:
                f = float(fc[ib])
                best = p0 + ib
        if c1 < nValid and time.time() > o.deadline:        # after the last design nothing is cut short
            raise DceError("search:exhaustive", "MaxTime was reached after %d of %d designs; an exhaustive search cannot be cut short.",
                           c1, nValid)
    if not math.isfinite(f):
        raise DceError("search:notIdentified", "None of the %d designs identifies all parameters.", nValid)
    return pool.D[combos[best]].copy(), f, int(nTried), nValid
