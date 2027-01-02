"""Which choice tasks the rules allow. Ports of private/dd_rowok.m and private/dd_dups.m."""
from __future__ import annotations

import numpy as np

from .betas import beta0
from .regressors import X as _X

#: Text of the rule codes that ``rowok`` returns in ``why`` (codes 1 to 5).
RULES = ["reject expression", "require expression", "dominated alternative", "identical alternatives", "maxProb"]


def rowok(C, Dr: np.ndarray, want_why: bool = False):
    """Row-level feasibility of choice tasks (dd_rowok).

    Dr: level indices [n, K]. Returns ok [n] (bool), and with ``want_why``
    also why [n]: the first violated rule, 0 none, 1 reject expression,
    2 require expression, 3 dominated alternative, 4 identical alternatives,
    5 maxProb.
    """
    Dr = np.asarray(Dr)
    n = Dr.shape[0]
    ok = np.ones(n, dtype=bool)
    why = np.zeros(n, dtype=np.int64)
    for f in C.rejectFun:
        r = f(Dr, C.LV)
        why[ok & r] = 1
        ok &= ~r
    for f in C.requireFun:
        r = f(Dr, C.LV)
        why[ok & ~r] = 2
        ok &= r
    for d in C.dom:
        nq = d.ka.size
        dl = np.zeros((n, nq))
        eq = np.zeros((n, nq), dtype=bool)
        for q in range(nq):
            ua, va = _one_side(C, Dr, d.ka[q], d.ua[q], d.va[q])
            ub, vb = _one_side(C, Dr, d.kb[q], d.ub[q], d.vb[q])
            dl[:, q] = ua - ub
            eq[:, q] = va == vb
        ident = eq.all(axis=1)
        unknown = (~eq[:, ~d.comp]).any(axis=1)
        dc = dl[:, d.comp]
        tol = 1e-12
        a_dom = (dc >= -tol).all(axis=1) & (dc > tol).any(axis=1) & ~unknown
        b_dom = (dc <= tol).all(axis=1) & (dc < -tol).any(axis=1) & ~unknown
        why[ok & (a_dom | b_dom)] = 3
        why[ok & ident & ~(a_dom | b_dom)] = 4
        ok &= ~(a_dom | b_dom | ident)
    if C.maxProb is not None and ok.any():
        Mm = C.model[0]
        V = _X(Mm, Dr[ok]) @ beta0(Mm)
        V = V - V.max(axis=1, keepdims=True)
        p = np.exp(V)
        p = p / p.sum(axis=1, keepdims=True)
        big = p.max(axis=1) > C.maxProb
        idx = np.flatnonzero(ok)
        why[idx[big]] = 5
        ok[idx[big]] = False
    return (ok, why) if want_why else ok


def _one_side(C, Dr, k, u, v):
    """Partial utility and level of an attribute of one alternative in every task; k < 0: the attribute is fixed there."""
    if k >= 0:
        l = Dr[:, k]
        return np.asarray(u)[l], C.LV[k][l]
    return u, v


def dups(C, D: np.ndarray) -> np.ndarray:
    """Flag choice tasks that repeat an earlier task (dd_dups); bool [S].

    With ``C.mirror``, a task that equals an earlier task after exchanging two
    interchangeable alternatives also counts as a repeat.
    """
    D = np.asarray(D)
    S = D.shape[0]
    dup = np.zeros(S, dtype=bool)
    if not C.unique or S == 0:
        return dup
    idx = np.arange(S)
    _, first, inv = np.unique(D, axis=0, return_index=True, return_inverse=True)
    inv = inv.ravel()
    dup = first[inv] < idx
    if C.mirror:
        for mp in C.mirrorPairs:
            Dm = D.copy()
            Dm[:, np.concatenate([mp.ka, mp.kb])] = D[:, np.concatenate([mp.kb, mp.ka])]
            _, inv2 = np.unique(np.vstack([D, Dm]), axis=0, return_inverse=True)
            inv2 = inv2.ravel()
            loc = np.full(inv2.max() + 1, S)
            np.minimum.at(loc, inv2[:S], idx)           # first row of D with that content
            dup |= loc[inv2[S:]] < idx
    return dup
