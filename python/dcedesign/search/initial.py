"""Port of private/dd_initial.m. Work package M1-S1; details in port_notes/search.md."""
from __future__ import annotations

from typing import Optional

import numpy as np

from ..errors import DceError
from ..feasible import rowok
from ..pct import pct
from ._rows import RowCheck
from .precheck import excluded_by

ATTEMPTS = 8        # designs that are drawn and repaired before the search gives up


def initial_design(C, rng: np.random.Generator, check: Optional[RowCheck] = None) -> np.ndarray:
    """A random feasible starting design: level indices [S, K], 0-based.

    Every column is drawn within the level-frequency bounds ``C.lo``,
    ``C.hi``. Rows that break a rule (``rowok``) or repeat another row
    (``dups``) are then repaired by exchanging two levels within a column
    and, where the bounds leave room, by changing a level. A repair move is
    kept when it does not increase the number of offending rows. After 8
    designs that could not be repaired: ``dce:search:infeasible``, with the
    share of feasible tasks among 4000 random ones; the message says whether
    constraints were still broken or only repeated tasks were left (then the
    level frequencies do not leave enough distinct tasks).

    ``rng``: the generator of the start, one per start, so that a start does
    not depend on the others: ``_mrg.matlab_generator(seed, r)`` in a search
    (MATLAB's substream r), or ``dcedesign.rng.stream(seed, START, 0, r)``.
    ``check``: the ``RowCheck`` of the search (one for all starts and kicks is
    faster); the result does not depend on it.
    The procedure is MATLAB's step by step, with the same calls in the same
    order. On MATLAB's stream the design is therefore MATLAB's for the same
    seed (tests/test_s4_starts.py); on a numpy generator the starts have the
    same distribution. MATLAB: dd_initial, port_notes/search.md, section 2.5.
    """
    S = int(C.S)
    K = int(C.K)
    L = [int(v) for v in C.L]
    lo = [np.asarray(v) for v in C.lo]
    hi = [np.asarray(v) for v in C.hi]
    if check is None:
        check = RowCheck(C)
    n_broken = n_repeat = 0
    for _ in range(ATTEMPTS):
        D = np.zeros((S, K), dtype=np.int64)
        for k in range(K):
            cnt = lo[k].astype(np.int64)
            left = S - int(cnt.sum())
            while left > 0:
                room = np.flatnonzero(cnt < hi[k])      # the compiler made sure that the bounds can be met
                cnt[room[rng.integers(room.size)]] += 1
                left -= 1
            col = np.repeat(np.arange(L[k]), cnt)
            D[:, k] = col[rng.permutation(S)]
        ok_row = check.rowok(D)
        bad = ~ok_row | check.dups(D)
        n_bad = int(np.count_nonzero(bad))
        cnt = [np.bincount(D[:, k], minlength=L[k]) for k in range(K)]
        it = 0
        last_gain = 0
        max_it = 400 * S * K
        while n_bad > 0 and it < max_it and it - last_gain < 60 * S * K:
            it += 1
            ib = np.flatnonzero(bad)
            s = int(ib[rng.integers(ib.size)])
            k = int(rng.integers(K))
            cur = int(D[s, k])
            free = np.flatnonzero((cnt[k] + 1 <= hi[k]) & (np.arange(L[k]) != cur))     # levels that may gain a row
            # the random number is drawn only when a level change is possible, as in MATLAB
            if free.size > 0 and cnt[k][cur] - 1 >= lo[k][cur] and rng.random() < 0.5:
                new = int(free[rng.integers(free.size)])
                rows = np.array([s])
                new_rows = D[rows]
                new_rows[0, k] = new
                change_level = True
            else:
                cand = np.flatnonzero(D[:, k] != cur)
                if cand.size == 0:
                    continue
                s2 = int(cand[rng.integers(cand.size)])
                rows = np.array([s, s2])
                new_rows = D[rows]
                new_rows[:, k] = D[[s2, s], k]
                change_level = False
            ok_new = check.rowok(new_rows)
            # cheap screen on the changed rows; repeats are counted again only when it passes
            if np.count_nonzero(~ok_new) > np.count_nonzero(~ok_row[rows]):
                continue
            Dn = D.copy()
            Dn[rows] = new_rows
            ok_n = ok_row.copy()
            ok_n[rows] = ok_new
            bad_n = ~ok_n | check.dups(Dn)
            n_new = int(np.count_nonzero(bad_n))
            if n_new <= n_bad:
                if n_new < n_bad:
                    last_gain = it
                D = Dn
                ok_row = ok_n
                bad = bad_n
                n_bad = n_new
                if change_level:
                    cnt[k][cur] -= 1
                    cnt[k][new] += 1
        if n_bad == 0:
            return D
        n_broken = int(np.count_nonzero(~ok_row))       # of the last attempt, for the message
        n_repeat = int(np.count_nonzero(bad & ok_row))
    n = 4000
    Dr = np.column_stack([rng.integers(Lk, size=n) for Lk in L])
    ok, why = rowok(C, Dr, True)
    txt = excluded_by(why)
    if txt:
        txt = " (excluded by: %s)" % txt
    if n_broken == 0:
        # every task of the last attempt kept the constraints: what could not be repaired are repeated tasks
        raise DceError("search:infeasible", "No design was found that has the level frequencies of the specification without repeating "
                       "a choice task: the last attempt ended with %d repeated task(s) and no broken constraint. Of random choice tasks, "
                       "%s are feasible%s. The level frequencies (with the constraints, if any) leave too few distinct tasks for %d rows: "
                       "reduce spec.rows, use wider spec.frequency bounds or spec.balance = 'none', add levels or attributes, or allow "
                       "repeated tasks with spec.unique = false.", n_repeat, pct(float(np.mean(ok)), 1), txt, S)
    raise DceError("search:infeasible", "No design was found that satisfies the constraints together with the level frequencies. "
                   "Of random choice tasks, %s are feasible%s. Relax the constraints, use spec.balance = 'none' "
                   "or spec.frequency bounds, or increase the number of rows.", pct(float(np.mean(ok)), 1), txt)
