"""Regressors, information and feasibility of single choice tasks, prepared once for a search.

The local search asks the same three questions about small sets of tasks many
thousands of times: what are the regressors (``regressors.X``), what is the
information (``info.rowinfo``), is the task allowed (``feasible.rowok``). The
functions of the foundation answer them with a Python loop over the terms of
the utility functions and over the attributes of the dominance rules. Here the
same answers come from tables that are worked out once per search:

    XPlan(model)(Dr)        regressors, the same numbers as regressors.X
    mnl_info(model, X, B)   information of tasks, the numbers of info.rowinfo to rounding
    RowRules(C).ok(Dr)      feasibility, the same answers as feasible.rowok

tests/test_s2_tasks.py compares them with the foundation on the tasks of every
reference case. Nothing here changes a result of the search.
"""
from __future__ import annotations

from typing import List, Optional

import numpy as np

from ..betas import beta0
from ..info import rowinfo


class XPlan:
    """The terms of a model that can be filled in at once (the idea of dd_xplan in the faster MATLAB loop).

    Most regressors are one coefficient times one attribute, and the only term
    of their place in the J-by-P matrix of a task. Their values at every level
    are tabulated, and read for all tasks in one statement. Terms with several
    attributes, and terms that share a place, are added one by one in the order
    of the terms, as ``regressors.X`` does, so the sums are the same to the
    last bit.
    """

    def __init__(self, model) -> None:
        self.J, self.P = int(model.J), int(model.P)
        T = int(model.T)
        place = np.asarray(model.tAlt, dtype=np.int64) * self.P + np.asarray(model.tPar, dtype=np.int64)
        alone = np.bincount(place, minlength=self.J * self.P)[place] == 1 if T else np.zeros(0, dtype=bool)
        nf = np.asarray(model.tNF, dtype=np.int64)
        one = [t for t in range(T) if alone[t] and nf[t] == 1]
        con = [t for t in range(T) if alone[t] and nf[t] == 0]
        self.rest = [t for t in range(T) if not alone[t] or nf[t] > 1]
        self.place = place
        self.cell1 = place[one]
        self.col1 = np.asarray([model.tCol[t, 0] for t in one], dtype=np.int64)
        width = max([len(model.tTab[t][0]) for t in one] + [1])
        self.tab = np.zeros((len(one), width))
        for i, t in enumerate(one):
            v = 0.0 + model.tConst[t] * np.asarray(model.tTab[t][0], dtype=float)      # 0 + value, as X adds it to zeros
            self.tab[i, :v.size] = v
        self.term1 = np.arange(len(one))[None, :]
        self.cellC = place[con]
        self.valC = np.asarray([0.0 + model.tConst[t] for t in con], dtype=float)
        self.model = model

    def __call__(self, Dr: np.ndarray) -> np.ndarray:
        """Coded regressors [n, J, P] of the tasks Dr [n, K]."""
        n = Dr.shape[0]
        out = np.zeros((n, self.J * self.P))
        if self.cellC.size:
            out[:, self.cellC] = self.valC
        if self.cell1.size:
            out[:, self.cell1] = self.tab[self.term1, Dr[:, self.col1]]
        Mm = self.model
        for t in self.rest:
            v = np.full(n, Mm.tConst[t])
            for f in range(Mm.tNF[t]):
                v = v * Mm.tTab[t][f][Dr[:, Mm.tCol[t, f]]]
            out[:, self.place[t]] += v
        return out.reshape(n, self.J, self.P)


def mnl_info(model, X: np.ndarray, d) -> np.ndarray:
    """Information of tasks for a model of type mnl: X [n, J, P] -> [n, R, Pt, Pt].

    The formula of ``info.rowinfo``, I = sum_j p_j (x_j - xbar)(x_j - xbar)',
    with matrix products in place of its ``einsum`` calls (two to three times
    faster for many prior draws). Other model types go to ``info.rowinfo``.
    """
    if model.type != "mnl":
        return rowinfo(model, X, d)
    n, J, P = X.shape
    B = np.asarray(d.B, dtype=float).reshape(-1, P)                 # [R, P]
    R = B.shape[0]
    if J < 2:
        return np.zeros((n, R, P, P))
    V = np.matmul(X, B.T)                                           # [n, J, R]
    V -= V.max(axis=1, keepdims=True)
    p = np.exp(V, out=V)
    p /= p.sum(axis=1, keepdims=True)
    xbar = np.matmul(X.transpose(0, 2, 1), p)                       # [n, P, R]
    Z = X[:, None, :, :] - xbar.transpose(0, 2, 1)[:, :, None, :]   # [n, R, J, P]
    Z *= np.sqrt(p).transpose(0, 2, 1)[:, :, :, None]
    ln = np.asarray(model.rdist) == 2
    if ln.any():
        # surrogate of a panel model with a lognormal coefficient b: dV/dm = b*x takes the place of x
        g = np.ones_like(B)
        g[:, ln] = B[:, ln]
        Z *= g[None, :, None, :]
    return np.matmul(Z.transpose(0, 1, 3, 2), Z)


_EQ, _GE, _LE, _GT, _LT, _UNK = 1, 2, 4, 8, 16, 32


def _bad_table() -> np.ndarray:
    """For the AND and the OR of the flags over the attributes of a pair: is the task excluded."""
    a = np.arange(256)[:, None]
    o = np.arange(256)[None, :]
    known = (o & _UNK) == 0
    a_dom = ((a & _GE) > 0) & ((o & _GT) > 0) & known
    b_dom = ((a & _LE) > 0) & ((o & _LT) > 0) & known
    return a_dom | b_dom | ((a & _EQ) > 0)


class RowRules:
    """Which tasks the rules allow, with the dominance rules read from tables (the idea of dd_domtab).

    For every pair of alternatives that the dominance check compares, and
    every attribute they are compared on, the difference of the partial
    utilities and the equality of the levels are worked out once for every
    combination of the two levels, as six flags. ``ok`` then reads them for
    all tasks and attributes at once. Reject and require expressions and
    maxProb are evaluated as in ``feasible.rowok``; the answers are the same.
    """

    _BAD = _bad_table()

    def __init__(self, C, xplan: Optional[XPlan] = None) -> None:
        self.C = C
        K = C.K
        tol = 1e-12
        self.dom: List[tuple] = []
        for d in C.dom:
            nq = d.ka.size
            ca = np.where(d.ka >= 0, d.ka, K).astype(np.int64)      # column K of the padded design holds zeros
            cb = np.where(d.kb >= 0, d.kb, K).astype(np.int64)
            La = np.ones(nq, dtype=np.int64)
            off = np.zeros(nq, dtype=np.int64)
            flags: List[np.ndarray] = []
            at = 0
            for q in range(nq):
                if d.ka[q] >= 0:
                    ua, va = np.asarray(d.ua[q], dtype=float).ravel(), np.asarray(C.LV[d.ka[q]], dtype=float)
                else:
                    ua, va = np.atleast_1d(np.asarray(d.ua[q], dtype=float)), np.atleast_1d(np.asarray(d.va[q], dtype=float))
                if d.kb[q] >= 0:
                    ub, vb = np.asarray(d.ub[q], dtype=float).ravel(), np.asarray(C.LV[d.kb[q]], dtype=float)
                else:
                    ub, vb = np.atleast_1d(np.asarray(d.ub[q], dtype=float)), np.atleast_1d(np.asarray(d.vb[q], dtype=float))
                dl = ua[:, None] - ub[None, :]                      # [La, Lb]
                eq = va[:, None] == vb[None, :]
                if d.comp[q]:
                    f = (eq * _EQ + (dl >= -tol) * _GE + (dl <= tol) * _LE + (dl > tol) * _GT + (dl < -tol) * _LT)
                else:
                    f = eq * _EQ + _GE + _LE + (~eq) * _UNK
                La[q] = ua.size
                off[q] = at
                flags.append(f.astype(np.uint8).ravel(order="F"))   # position la + lb * La
                at += f.size
            self.dom.append((ca, cb, La, off, np.concatenate(flags) if flags else np.zeros(0, dtype=np.uint8)))
        self.xplan = xplan if (xplan is not None or C.maxProb is None) else XPlan(C.model[0])
        self.b0 = None if C.maxProb is None else beta0(C.model[0])

    def ok(self, Dr: np.ndarray) -> np.ndarray:
        """Feasibility of the tasks Dr [n, K] (level indices): bool [n]."""
        C = self.C
        n = Dr.shape[0]
        ok = np.ones(n, dtype=bool)
        for f in C.rejectFun:
            ok &= ~f(Dr, C.LV)
        for f in C.requireFun:
            ok &= f(Dr, C.LV)
        if self.dom:
            Dp = np.concatenate([Dr, np.zeros((n, 1), dtype=Dr.dtype)], axis=1)
            for ca, cb, La, off, flags in self.dom:
                if ca.size == 0:
                    ok[:] = False                           # no attribute to compare: the alternatives are identical
                    continue
                F = flags[Dp[:, ca] + Dp[:, cb] * La + off]                 # [n, nq]
                ok &= ~self._BAD[np.bitwise_and.reduce(F, axis=1), np.bitwise_or.reduce(F, axis=1)]
        if C.maxProb is not None and ok.any():
            V = self.xplan(Dr[ok]) @ self.b0
            V = V - V.max(axis=1, keepdims=True)
            p = np.exp(V)
            p = p / p.sum(axis=1, keepdims=True)
            idx = np.flatnonzero(ok)
            ok[idx[p.max(axis=1) > C.maxProb]] = False
        return ok
