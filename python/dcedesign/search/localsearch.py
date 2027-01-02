"""Port of private/dd_localsearch.m. Work package M1-S2; details in port_notes/search.md, section 2.8.

The moves, their order, the bounds that leave moves out and the rule for
applying them are those of MATLAB, so that a search given the same column
orders follows the same path (tests/test_s2_localsearch.py does that with
the orders MATLAB drew). What differs:

* rows are compared through exact codes; MATLAB's row keys D * C.hashW are
  exact as well since 0.6.0 (until then a hash that could give two different
  rows the same number, and then hid moves);
* with a single design column MATLAB computes nothing (its column
  information is never filled); here the column is searched;
* the arithmetic of candidate designs is in kernel.py (one batched Cholesky
  factorisation per group of moves in place of dd_logdet's elimination), so
  values agree with MATLAB's to rounding, and a tie between two moves can go
  the other way;
* what the search needs to know about single tasks (allowed or not,
  regressors, information) comes from tables (tasks.py), and for small
  specifications from one table of all tasks (``TaskTable``): the same
  numbers, without a Python loop over terms and rules.

For the callers (multistart.py): ``local_search`` returns the cache to pass
on to the next search of the same chain; ``cache.fresh()`` gives a cache for
another start or chain that shares what does not depend on the design.
"""
from __future__ import annotations

import copy
import math
import time
from dataclasses import dataclass
from typing import Any, List, Optional, Sequence, Tuple

import numpy as np

from ..crit import grad_is_bound
from . import kernel
from .tasks import RowRules, XPlan, mnl_info


#: Largest size of the column information of all columns (numbers: Pt^2 * S * sum(L) * R over the models) that is
#: kept from one look at a column to the next; above it every look computes its column again (dd_localsearch: 6e7).
CACHE_CELLS = 6e7


@dataclass
class SearchStats:
    """Counts of one search (MATLAB: st). dd_search adds rowMoves, kicks, seconds and objective."""

    passes: int = 0             # passes run, a wide one included
    evaluations: int = 0        # moves whose objective was computed, screening included
    moves: int = 0              # moves applied
    timedOut: bool = False
    rowMoves: int = 0
    kicks: int = 0
    seconds: float = 0.0
    objective: float = math.inf


@dataclass
class ColumnInfo:
    """Every row of the design with every level of one column (MATLAB: Q). Row s with level l is at position l * S + s."""

    D: np.ndarray               # [S, K] the design rows this was computed for
    have: np.ndarray            # [S] bool: the row has been computed
    ok: np.ndarray              # [Lk * S] bool: the task is allowed (rowok)
    code: np.ndarray            # [Lk * S] (or [Lk * S, words]) code of the task
    mcode: List[np.ndarray]     # per mirror pair: code of its mirror image
    I: List[Optional[np.ndarray]]   # per model [Lk * S, R, Pt, Pt], None for a model that does not use the column
    act: tuple = ()             # the models it was computed for


class RowCodes:
    """Exact codes of design rows: two rows have the same code if and only if they are equal.

    A row is a number in the mixed radix of the levels. When that needs more
    than 62 bits it is split into several words (``words`` > 1), and the
    search turns the codes it compares into dense numbers (``dense``).
    The mirror image of a row (two interchangeable alternatives exchanged)
    is again a row, because such alternatives have the same levels.
    """

    def __init__(self, C, weights: Optional[np.ndarray] = None) -> None:
        K = C.K
        cols = []
        wk = np.zeros(K, dtype=np.int64)
        p = 1
        for k in range(K):
            if p * int(C.L[k]) >= 2 ** 62:
                cols.append(wk)
                wk = np.zeros(K, dtype=np.int64)
                p = 1
            wk[k] = p
            p *= int(C.L[k])
        cols.append(wk)
        self.hashed = weights is not None
        if self.hashed:                     # the weights of a hash, as MATLAB's C.hashW (tests only: not exact)
            cols = [np.asarray(weights, dtype=np.int64).ravel()]
        self.words = len(cols)
        self.W = np.stack(cols, axis=1) if self.words > 1 else cols[0]
        self.mirror: List[np.ndarray] = []
        if C.unique and C.mirror:
            for mp in C.mirrorPairs:
                pm = np.arange(K)
                ka = np.asarray(mp.ka, dtype=int).ravel()
                kb = np.asarray(mp.kb, dtype=int).ravel()
                pm[np.concatenate([ka, kb])] = np.concatenate([kb, ka])
                self.mirror.append(self.W[pm])

    def of(self, D: np.ndarray, W: Optional[np.ndarray] = None) -> np.ndarray:
        """Codes of rows D [n, K]: [n], or [n, words]."""
        return D @ (self.W if W is None else W)

    def dense(self, arrays: Sequence[np.ndarray]) -> List[np.ndarray]:
        """The codes of several arrays as single numbers that are equal where the codes are."""
        if self.words == 1:
            return list(arrays)
        flat = [a.reshape(-1, self.words) for a in arrays]
        _, inv = np.unique(np.concatenate(flat), axis=0, return_inverse=True)
        inv = inv.ravel()
        out, at = [], 0
        for a in flat:
            out.append(inv[at:at + a.shape[0]])
            at += a.shape[0]
        return out


class TaskTable:
    """Every possible task of a small specification, evaluated once (the idea of C.fast.tab in the faster MATLAB loop).

    Task number = code of the row (``RowCodes`` with one word: the first
    column varies fastest). ok [n]: the task is allowed; mirror [pairs][n]:
    the number of its mirror image; I [models]: its information
    [n, R, Pt, Pt]. With it, a look at a column reads everything from the
    table and computes nothing about tasks.

    Building it takes about a microsecond per task and prior draw. A single
    search from a new start gains little from it, a chain of searches from
    perturbed designs gains with every round, and with many prior draws every
    look at a column gains. Hence the default limit of 5000 tasks (and 64 MB)
    per cache; a caller that shares one cache between all starts and chains
    (``SearchCache.fresh``) can raise it (``SearchCache(C, max_tasks=100000)``).
    """

    MAX_BYTES = 64e6

    def __init__(self, C, DR, act: Sequence[int], cache: "SearchCache") -> None:
        n = int(np.prod([int(v) for v in C.L]))
        number = np.arange(n)
        D = np.stack([(number // int(cache.codes.W[k])) % int(C.L[k]) for k in range(C.K)], axis=1)
        self.ok = np.concatenate([cache.rules.ok(D[c:c + 20000]) for c in range(0, n, 20000)])
        self.mirror = [cache.codes.of(D, Wm) for Wm in cache.codes.mirror]
        self.I: List[Optional[np.ndarray]] = [None] * C.M
        for m in act:
            Mm = C.model[m]
            step = max(1, int(2e6 // (DR[m].B.shape[0] * Mm.J * Mm.P)))       # tasks at a time: bounds the working memory
            self.I[m] = np.concatenate([mnl_info(Mm, cache.xplans[m](D[c:c + step]), DR[m]) for c in range(0, n, step)])

    @staticmethod
    def fits(C, DR, act: Sequence[int], codes: RowCodes, max_tasks: int) -> bool:
        if codes.words > 1 or codes.hashed:
            return False
        n = float(np.prod([float(v) for v in C.L]))
        cells = sum(DR[m].B.shape[0] * C.model[m].Pt ** 2 for m in act if C.model[m].type == "mnl")
        return n <= max_tasks and 8 * n * cells <= TaskTable.MAX_BYTES and all(C.model[m].type == "mnl" for m in act)


class SearchCache:
    """What ``local_search`` keeps from call to call with the same models and draws (MATLAB: cache).

    Constants of the specification, and either the table of all tasks (small
    specifications, see ``TaskTable``) or, per column, the information of
    every row with every level of that column, so that only rows that have
    changed are computed again.

    ``fresh()`` gives a cache for another design under the same models and
    draws (another start, another chain): it shares the constants and the
    table of tasks, which do not depend on the design.
    max_tasks: the largest number of possible tasks for which the table is
    built (0: never).
    """

    def __init__(self, C, hash_weights: Optional[np.ndarray] = None, max_tasks: int = 5000) -> None:
        self.cols: List[Optional[ColumnInfo]] = [None] * C.K
        self.codes = RowCodes(C, hash_weights)
        self.L = [int(v) for v in C.L]
        self.lower = np.tri(C.S, C.S, -1, dtype=bool)          # [b, a]: b > a
        self.lo = [np.asarray(v, dtype=float).ravel() for v in C.lo]
        self.hi = [np.asarray(v, dtype=float).ravel() for v in C.hi]
        self.plans: Optional[list] = None                      # constants of the criteria, made at the first search (they need the draws)
        self.xplans = [XPlan(Mm) for Mm in C.model]            # regressors and feasibility of tasks from tables
        self.rules = RowRules(C, self.xplans[0] if C.M else None)
        self.max_tasks = max_tasks
        self.table: Optional[TaskTable] = None
        self.table_models: Optional[tuple] = None              # the models the table was built for

    def fresh(self) -> "SearchCache":
        other = copy.copy(self)
        other.cols = [None] * len(self.cols)
        return other

    def criteria(self, C, DR) -> list:
        """The constants of the criterion of every model (``kernel.plan``), for its draws."""
        if self.plans is None:
            self.plans = [kernel.plan(Mm, Mm.crit, d) for Mm, d in zip(C.model, DR)]
        return self.plans

    def tasks(self, C, DR, act: Sequence[int]) -> Optional[TaskTable]:
        """The table of all tasks, built at the first call, or None when the specification is too large for it."""
        if self.table_models != tuple(act):
            self.table = TaskTable(C, DR, act, self) if TaskTable.fits(C, DR, act, self.codes, self.max_tasks) else None
            self.table_models = tuple(act)
        return self.table


def _member(x: np.ndarray, hs: np.ndarray) -> np.ndarray:
    """Which elements of x are among the sorted numbers hs."""
    j = np.searchsorted(hs, x)
    j[j == hs.size] = 0                     # larger than all of hs: equal to none, also not to the first
    return hs[j] == x


def _first(lb: np.ndarray, n: int) -> np.ndarray:
    """Positions of the n smallest values in ascending order, equal values in order of position (a stable sort, cut at n)."""
    if n >= lb.size or lb.size <= 64:
        return np.argsort(lb, kind="stable")[:n]
    v = lb[np.argpartition(lb, n - 1)[:n]].max()
    if v != v:                              # NaN among the values: the plain sort puts them last
        return np.argsort(lb, kind="stable")[:n]
    cand = np.flatnonzero(lb <= v)
    return cand[np.argsort(lb[cand], kind="stable")[:n]]


def column_info(C, D: np.ndarray, DR, act: Sequence[int], k: int, cache: SearchCache, keep: bool = True) -> ColumnInfo:
    """Every row with every level of column k (columnInfo in dd_localsearch).

    Whether the task is allowed, its code, the code of its mirror images and
    its information for every model in act. Only rows whose other columns
    differ from the cached ones are looked at again: read from the table of
    all tasks when the cache has one, computed otherwise.
    """
    S, K = D.shape
    Lk = cache.L[k]
    codes = cache.codes
    Q = cache.cols[k]
    cache.cols[k] = None
    if Q is None or Q.act != tuple(act):
        shape = (Lk * S,) if codes.words == 1 else (Lk * S, codes.words)
        Q = ColumnInfo(D=np.zeros((S, K), dtype=np.int64), have=np.zeros(S, dtype=bool), ok=np.zeros(Lk * S, dtype=bool),
                       code=np.zeros(shape, dtype=np.int64), mcode=[np.zeros(shape, dtype=np.int64) for _ in codes.mirror],
                       I=[None] * C.M, act=tuple(act))
    diff = Q.D != D
    diff[:, k] = False
    # rows that nothing is known of yet are computed too, also when there is no other column to differ in
    # (a design with one column; MATLAB does the same since 0.6.0)
    s = np.flatnonzero(diff.any(axis=1) | ~Q.have)
    if s.size:
        n = s.size
        Ds = np.tile(D[s], (Lk, 1))
        Ds[:, k] = np.repeat(np.arange(Lk), n)
        pos = (np.arange(Lk)[:, None] * S + s[None, :]).ravel()          # level by level, as the rows of Ds
        tc = codes.of(Ds)
        Q.code[pos] = tc
        tab = cache.tasks(C, DR, act)
        if tab is not None:
            Q.ok[pos] = tab.ok[tc]
            for i, mt in enumerate(tab.mirror):
                Q.mcode[i][pos] = mt[tc]
        else:
            Q.ok[pos] = cache.rules.ok(Ds)
            for i, Wm in enumerate(codes.mirror):
                Q.mcode[i][pos] = codes.of(Ds, Wm)
        for m in act:
            Mm = C.model[m]
            if len(Mm.colTerms[k]) == 0:
                continue
            Inew = mnl_info(Mm, cache.xplans[m](Ds), DR[m]) if tab is None else tab.I[m][tc]    # [Lk * n, R, Pt, Pt]
            if n == S:
                Q.I[m] = Inew
            else:
                Q.I[m][pos] = Inew
        Q.D[s] = D[s]
        Q.have[s] = True
    if keep:
        cache.cols[k] = Q
    return Q


def local_search(C, D: np.ndarray, DR, o, rng, cache: Optional[SearchCache] = None, quick: bool = False,
                 trace: Optional[list] = None) -> Tuple[np.ndarray, float, SearchStats, SearchCache]:
    """Improve a design by swaps within columns and level changes (dd_localsearch).

    Moves: exchange the levels of two tasks in one column (keeps the level
    frequencies), or change one level where the frequency bounds leave room.
    Columns are visited in random order (``rng.permutation(K)``, once per
    pass). In a column the best move is applied if it lowers the objective;
    the remaining moves that touch other rows are then compared again, and
    applied while they keep improving. Passes repeat until one finds no
    improving move, which makes the design a local optimum with respect to
    all such moves.

    The models are additive over tasks (mnl, rp, and the surrogates of
    rppanel), so the information matrix is updated from the rows that change.
    obj = sum_m w_m * criterion_m.

    Few moves are evaluated in full. The gradient of the objective with
    respect to the information matrix (``crit.critgrad``) gives the
    first-order change of the objective for all moves of a column at the cost
    of one matrix product. The ``4 * o.ScreenTop`` most promising moves are
    evaluated on all prior draws. When a pass finds no improvement, the next
    one looks at all moves that could improve the design: the first-order
    value is a lower bound on the objective after the move, so the moves
    whose bound is not below the present objective cannot. With a median over
    prior draws or a Laplace surrogate it is not a bound, and that pass
    evaluates four times as many moves as the others (all of them with
    ``o.FullCheck``). With many prior draws it is limited to 16 times as many
    (again, all with ``o.FullCheck``). With quick that last look is left out.

    D [S, K]: level indices of a feasible design (not changed; a copy is
    returned). DR: the draws of every model. cache: what an earlier call with
    the same models and draws returned, or None. Returns (D, obj, st, cache).

    trace (for tests): a list that receives one dict per look at a column
    (the design before the move, the moves evaluated in full with their
    objective and first-order value, the move that was applied).
    """
    S, K, M = C.S, C.K, C.M
    D = np.array(D, dtype=np.int64)
    w = np.asarray(C.w, dtype=float).ravel()
    act = [int(m) for m in np.flatnonzero(w > 0)]
    if cache is None:
        cache = SearchCache(C)
    plans, codes, L = cache.criteria(C, DR), cache.codes, cache.L
    unique = bool(C.unique)
    Is: List[Any] = [None] * M          # information of every row [S, R, Pt, Pt]
    It: List[Any] = [None] * M          # information of the design [R, Pt, Pt]
    G: List[Any] = [None] * M           # gradient of the criterion [R, Pt, Pt]
    gO: List[Any] = [None] * M          # its inner product with every row
    fm = np.zeros(M)                    # criterion of every model
    frm: List[Any] = [None] * M         # and its value for every prior draw [R]
    exact = True
    Rmax = 1
    cells = 0
    h = codes.of(D)
    tab = cache.tasks(C, DR, act)
    for m in act:
        Mm = C.model[m]
        Is[m] = mnl_info(Mm, cache.xplans[m](D), DR[m]) if tab is None else tab.I[m][h]
        It[m] = Is[m].sum(axis=0)
        f1, fr1 = kernel.criterion(It[m][None], plans[m])
        fm[m], frm[m] = f1[0], fr1[0]
        Rmax = max(Rmax, Is[m].shape[1])
        exact = exact and grad_is_bound(Mm)
        cells += Is[m].shape[-1] ** 2 * S * sum(L) * Is[m].shape[1]
    keep_cache = cells <= CACHE_CELLS       # at most about 0.5 GB
    n_top = 4 * int(o.ScreenTop)
    tol1 = 1 - o.Tol
    full_check = bool(o.FullCheck)

    def objective() -> float:
        return float(sum(w[m] * fm[m] for m in act))

    obj = objective()
    cnt = [np.bincount(D[:, k], minlength=L[k]) for k in range(K)]
    st = SearchStats()
    batch = max(8, 4000 // Rmax)            # most moves evaluated at a time
    n_screen = min(Rmax, int(o.ScreenDraws))
    wide = False
    rows = np.arange(S)

    # the state of the column that is being searched; move_values reads it
    Q: Any = None
    QI: List[Any] = [None] * M
    posA = rowA = posB = rowB = None
    nS = 0
    all_swaps = True

    parts: List[Any] = [None] * M       # what the last call of move_values found for every model: (f [n], fr [n, R])

    def move_values(ii: np.ndarray, nr: Optional[int]) -> np.ndarray:
        """Objective after each of the moves ii (on the first nr prior draws; None = all)."""
        f = np.zeros(ii.size)
        pA, rA, pB, rB = posA[ii], rowA[ii], posB[ii], rowB[ii]
        sw = None if all_swaps else ii < nS
        for mm in act:
            if QI[mm] is None:
                f += w[mm] * fm[mm]
                continue
            parts[mm] = kernel.criterion(kernel.moved(It[mm], QI[mm], Is[mm], pA, rA, pB, rB, sw, nr), plans[mm])
            f += w[mm] * parts[mm][0]
        st.evaluations += ii.size
        return f

    max_passes = o.MaxPasses if math.isfinite(o.MaxPasses) else 2 ** 62
    pas = 0
    while pas < max_passes:
        pas += 1
        improved = False
        for k in rng.permutation(K):
            k = int(k)
            Lk = L[k]
            if Lk < 2:
                continue
            Q = column_info(C, D, DR, act, k, cache, keep_cache)
            for m in act:
                QI[m] = Q.I[m]
            col = D[:, k].copy()
            ok1 = Q.ok
            Qhm: List[np.ndarray] = []
            Qh = hd = None
            if unique:
                # the new task must not be a row of the design, nor the mirror image of one (the row that
                # changes included, as in MATLAB: a row does not become the mirror image of its old self)
                dn = codes.dense([Q.code] + Q.mcode + [h])
                Qh, Qhm, hd = dn[0], dn[1:-1], dn[-1]
                hs = np.sort(hd)
                ok1 = ok1 & ~_member(Qh, hs)
                for hm in Qhm:
                    ok1 &= ~_member(hm, hs)
            okk = ok1.reshape(Lk, S)
            # ---- swap moves: pairs of rows a < b with different levels, ordered by b, then a
            A = okk[col]                                    # [b, a]: row a may take the level of row b
            V = A & A.T & (col[:, None] != col[None, :]) & cache.lower
            if Qhm:
                Hc = Qh.reshape(Lk, S)[col]                 # [b, a]: code of row a with the level of row b
                for hm in Qhm:
                    Hm = hm.reshape(Lk, S)[col]
                    V &= (Hm != Hc.T) & (Hm.T != Hc)        # the two new tasks are not mirror images of each other
            sb, sa = np.nonzero(V)
            pa = sa + col[sb] * S
            pb = sb + col[sa] * S
            nS = sa.size
            # ---- level changes allowed by the frequency bounds, ordered by level, then row
            can_leave = cnt[k][col] - 1 >= cache.lo[k][col]
            can_enter = cnt[k] + 1 <= cache.hi[k]
            nC = 0
            if can_leave.any() and can_enter.any():
                mask = can_enter[:, None] & can_leave[None, :] & okk
                mask[col, rows] = False
                cl, ca = np.nonzero(mask)
                nC = ca.size
            if nC:
                rowA = np.concatenate([sa, ca])
                rowB = np.concatenate([sb, np.full(nC, -1)])
                posA = np.concatenate([pa, ca + cl * S])
                posB = np.concatenate([pb, np.zeros(nC, dtype=np.int64)])
            else:
                rowA, rowB, posA, posB = sa, sb, pa, pb
            n_cand = rowA.size
            if n_cand == 0:
                continue
            all_swaps = nC == 0
            alive: Optional[np.ndarray] = None              # None: every move is alive
            new_codes: Optional[list] = None                # codes of the tasks every move would create
            while True:
                # ---- the bound (or first-order value) of every move
                idx = np.arange(n_cand) if alive is None else np.flatnonzero(alive)
                if idx.size == 0:
                    break
                lb = None
                if math.isfinite(obj):
                    lb = obj
                    nsw = idx.size if all_swaps else int(np.searchsorted(idx, nS))
                    pA, rA = (posA, rowA) if alive is None else (posA[idx], rowA[idx])
                    for m in act:
                        if QI[m] is None:
                            continue
                        if G[m] is None:
                            G[m] = kernel.gradient(It[m], plans[m], frm[m])
                            gO[m] = None
                        if G[m] is None:
                            lb = None                       # not identified for some draw
                            break
                        gN, g_rows = kernel.first_order(G[m], QI[m], Is[m] if gO[m] is None else None)
                        if gO[m] is None:
                            gO[m] = g_rows
                        d = gN[pA] - gO[m][rA]
                        if nsw:
                            d[:nsw] = d[:nsw] + gN[posB[idx[:nsw]]] - gO[m][rowB[idx[:nsw]]]
                        lb = lb + w[m] * d
                    if lb is not None and np.ndim(lb) == 0:
                        lb = np.full(idx.size, obj)         # no model uses the column
                if lb is not None:
                    if exact:
                        below = np.flatnonzero(lb < obj * tol1)
                        n = below.size
                        if n == 0:
                            break
                        if not wide:
                            n = min(n, n_top)
                        elif Rmax > 1 and not full_check:
                            n = min(n, 16 * n_top)
                        order = below[_first(lb[below], n)]
                    elif wide and full_check:
                        order = np.argsort(lb, kind="stable")
                    else:
                        order = _first(lb, min(idx.size, n_top * (1 + 3 * wide)))
                    idx = idx[order]
                    lb = lb[order]
                    if idx.size > batch and n_screen < Rmax:
                        # many moves could still improve: rank them on a few prior draws
                        fs = move_values(idx, n_screen)
                        idx = idx[np.argsort(fs, kind="stable")]
                        lb = None
                # ---- the objective of the moves on all prior draws
                fb = math.inf
                ib = -1
                c1 = 0
                nb = min(16, batch)
                if trace is not None:
                    tr = dict(pas=pas, k=k, wide=wide, alive=n_cand if alive is None else int(alive.sum()), nsel=idx.size,
                              obj=obj, lb=None if lb is None else lb.copy(), D=D.copy(), moves=[], f=[], best=None)
                    trace.append(tr)
                while c1 < idx.size:
                    c0 = c1
                    c1 = min(idx.size, c1 + nb)
                    nb = min(4 * nb, batch)
                    if math.isfinite(fb) and (lb is None or lb[c0] >= fb):
                        break               # the remaining moves cannot be better, or one that improves was found
                    ii = idx[c0:c1]
                    f = move_values(ii, None)
                    if trace is not None:
                        tr["moves"] += [(int(rowA[i]), int(rowB[i]), int(posA[i]) // S) for i in ii]
                        tr["f"] += [float(v) for v in f]
                    if np.isnan(f).any():
                        f = np.where(np.isnan(f), np.inf, f)
                    ic = int(np.argmin(f))
                    fc = float(f[ic])
                    if fc < fb and (fc < obj * tol1 or (not math.isfinite(obj) and math.isfinite(fc))):
                        fb = fc
                        ib = int(ii[ic])
                        best = [None if (QI[m] is None or parts[m] is None) else (parts[m][0][ic], parts[m][1][ic].copy()) for m in range(M)]
                if not math.isfinite(fb):
                    break
                # ---- apply the best move
                s1 = int(rowA[ib])
                s2 = int(rowB[ib])
                new_level = int(posA[ib]) // S
                if trace is not None:
                    tr["best"] = (s1, s2, new_level, fb)
                if s2 >= 0:
                    D[s1, k], D[s2, k] = D[s2, k], D[s1, k]
                else:
                    cnt[k][D[s1, k]] -= 1
                    cnt[k][new_level] += 1
                    D[s1, k] = new_level
                for m in act:
                    if QI[m] is None:
                        continue
                    It[m] = It[m] + QI[m][posA[ib]] - Is[m][s1]
                    Is[m][s1] = QI[m][posA[ib]]
                    if s2 >= 0:
                        It[m] = It[m] + QI[m][posB[ib]] - Is[m][s2]
                        Is[m][s2] = QI[m][posB[ib]]
                    # the criterion of the new design is what the evaluation of the move found: the same sums
                    # in the same order (dd_localsearch computes it again and gets the same number)
                    fm[m], frm[m] = best[m]
                    G[m] = None
                    gO[m] = None
                obj = objective()
                h[s1] = Q.code[posA[ib]]
                if s2 >= 0:
                    h[s2] = Q.code[posB[ib]]
                improved = True
                st.moves += 1
                # moves that touch a changed row are no longer valid
                gone = (rowA == s1) | (rowB == s1)
                if s2 >= 0:
                    gone |= (rowA == s2) | (rowB == s2)
                else:
                    gone[nS:] = True        # the counts that the level changes were built on have changed
                if unique:
                    # nor are moves that would now repeat a changed row (or its mirror image)
                    if new_codes is None:
                        new_codes = [(t[posA], t[posB[:nS]]) for t in [Qh] + Qhm]
                    for c in ((Qh[posA[ib]], Qh[posB[ib]]) if s2 >= 0 else (Qh[posA[ib]],)):
                        for tA, tB in new_codes:
                            gone |= tA == c
                            gone[:nS] |= tB == c
                alive = ~gone if alive is None else alive & ~gone
        st.passes = pas
        # remove accumulated rounding from the running totals
        for m in act:
            It[m] = Is[m].sum(axis=0)
            f1, fr1 = kernel.criterion(It[m][None], plans[m])
            fm[m], frm[m] = f1[0], fr1[0]
            G[m] = None
            gO[m] = None
        obj = objective()
        if not improved:
            if wide or quick:
                break
            wide = True
            continue
        wide = False
        if time.time() > o.deadline:
            st.timedOut = True
            break
    return D, obj, st, cache
