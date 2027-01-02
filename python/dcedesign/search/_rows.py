"""Helpers of the search for whole choice tasks: listing all of them, and fast row checks.

``all_tasks`` is MATLAB's ``ndgrid`` listing (dd_precheck, dd_candidates,
dd_identify). ``RowCheck`` answers the two questions that the starting
design, the kicks and the local searches ask thousands of times about
designs that differ in one or two rows: does a row satisfy the rules
(``feasible.rowok``), and does a row repeat an earlier one (``feasible.dups``).
The answers are those of the two functions, always; only the way to them is
shorter.
"""
from __future__ import annotations

import math
from typing import Optional, Sequence

import numpy as np

from ..feasible import dups, rowok


def all_tasks(L: Sequence[int]) -> np.ndarray:
    """All choice tasks as level indices [prod(L), K], the first column varying fastest (MATLAB ``ndgrid`` and ``v(:)``)."""
    L = [int(v) for v in L]
    n = math.prod(L)
    D = np.empty((n, len(L)), dtype=np.int64)
    rep = 1
    for k, Lk in enumerate(L):
        D[:, k] = np.tile(np.repeat(np.arange(Lk, dtype=np.int64), rep), n // (rep * Lk))
        rep *= Lk
    return D


class RowCheck:
    """``rowok`` and ``dups`` for the designs of one compiled specification.

    A row is identified by its code: the number with the level indices as
    digits (mixed radix; the position of the task in ``all_tasks``). Two
    rows are equal exactly when their codes are, so nothing can collide
    (MATLAB's row keys ``C.hashW``, exact as well since 0.6.0, are not ported).

    * ``dups(D)`` sorts the codes instead of comparing whole rows.
    * ``rowok(Dr)`` looks the rows up in a table of all tasks once that pays:
      the table is built when the calls so far have cost about as much as
      building it, and only for at most ``table_max`` tasks (200000, the
      number of tasks that ``precheck`` lists as well).

    Create one per search and pass it to ``initial_design``, ``kick`` and the
    local searches (``check=``); they make their own when none is given. It
    must not outlive a change of the rules of ``C`` (constraints, dominance,
    ``maxProb``, the priors of model 1, ``unique``, ``mirror``).
    """

    #: a direct call of ``rowok`` on a few rows costs about as much as this many entries of the table
    CALL_COST = 400

    def __init__(self, C, table_max: int = 200000) -> None:
        self.C = C
        L = [int(v) for v in C.L]
        self.n_tasks = math.prod(L)
        self.coded = self.n_tasks < 2 ** 62             # the codes fit into 64-bit whole numbers
        self.w = np.ones(len(L), dtype=np.int64)
        self.wm: Optional[list] = []                    # per mirror pair: weights that give the code of the mirror image
        self.table: Optional[np.ndarray] = None
        self._table_ok = self.coded and self.n_tasks <= table_max
        self._calls = 0
        if not self.coded:
            self.wm = None
            return
        for k in range(1, len(L)):
            self.w[k] = self.w[k - 1] * L[k - 1]
        if C.mirror:
            for mp in C.mirrorPairs:
                if any(L[a] != L[b] for a, b in zip(mp.ka, mp.kb)):
                    self.wm = None                      # exchanged columns with different levels: no code for the image
                    break
                wm = self.w.copy()
                wm[mp.ka] = self.w[mp.kb]
                wm[mp.kb] = self.w[mp.ka]
                self.wm.append(wm)

    def build_table(self) -> None:
        """Evaluate ``rowok`` for every task now (done by itself when it pays)."""
        if self._table_ok and self.table is None:
            self.table = rowok(self.C, all_tasks(self.C.L))

    def rowok(self, Dr: np.ndarray) -> np.ndarray:
        """bool [n]: the rows satisfy reject, require, dominance and maxProb (``feasible.rowok``)."""
        if self.table is None:
            self._calls += 1
            if not self._table_ok or self._calls * self.CALL_COST < self.n_tasks:
                return rowok(self.C, Dr)
            self.build_table()
        return self.table[np.asarray(Dr, dtype=np.int64) @ self.w]

    def dups(self, D: np.ndarray) -> np.ndarray:
        """bool [S]: the row repeats an earlier row, or the mirror image of an earlier row (``feasible.dups``)."""
        C = self.C
        D = np.asarray(D, dtype=np.int64)
        S = D.shape[0]
        if not C.unique or S == 0:
            return np.zeros(S, dtype=bool)
        if self.wm is None:
            return dups(C, D)
        code = D @ self.w
        order = np.argsort(code, kind="stable")         # stable: the first of equal rows is the earliest
        sc = code[order]
        idx = np.arange(S)
        dup = order[np.searchsorted(sc, code)] < idx
        for wm in self.wm:
            cm = D @ wm
            pos = np.minimum(np.searchsorted(sc, cm), S - 1)
            dup |= (sc[pos] == cm) & (order[pos] < idx)
        return dup
