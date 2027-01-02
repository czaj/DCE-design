"""Regressors and designs in level values.

Ports of private/dd_X.m, private/dd_tolevels.m, private/dd_lincols.m and
private/dd_regrange.m.
"""
from __future__ import annotations

from typing import Any, Optional, Sequence

import numpy as np

from . import _matlab
from .errors import DceError


def X(model, Dr: np.ndarray, tl: Optional[Sequence[int]] = None) -> np.ndarray:
    """Coded utility regressors of design rows (dd_X).

    Dr: level indices [n, K] (0-based). Returns X [n, J, P]: for each row the
    regressor of every coefficient in every alternative (MATLAB: J-by-P-by-n).
    tl: only these terms are summed.
    """
    Dr = np.asarray(Dr)
    n = Dr.shape[0]
    out = np.zeros((n, model.J, model.P))
    for t in (range(model.T) if tl is None else tl):
        v = np.full(n, model.tConst[t])
        for f in range(model.tNF[t]):
            v = v * model.tTab[t][f][Dr[:, model.tCol[t, f]]]
        out[:, model.tAlt[t], model.tPar[t]] += v
    return out


def values(C, D: np.ndarray) -> np.ndarray:
    """Level values [n, K] of level indices [n, K]."""
    D = np.asarray(D)
    return np.column_stack([C.LV[k][D[:, k]] for k in range(C.K)])


def table_names(C) -> list:
    """Names of the columns in a design table of the toolbox: 'alt_attr' (see result.py)."""
    return _matlab.make_unique_strings([_matlab.make_valid_name(c.replace(".", "_")) for c in C.colName], ["Task", "Block"])


def to_levels(C, V: Any, where: str = "the design") -> np.ndarray:
    """Convert a design in level values to level indices (dd_tolevels).

    V: a matrix [S, K] in the column order of ``C.colName``, or a table (a
    dict of columns) whose columns are named like the design columns
    ('alt.attr', 'alt_attr', or the attribute name for a scenario variable; a
    scenario variable can also be given as 'alt.attr' in every alternative, as
    in a design saved by Ngene). Other columns of a table are ignored.
    Returns level indices [S, K], 0-based. Raises ``dce:design:columns`` and
    ``dce:design:levels``.
    """
    if isinstance(V, dict):
        vn = list(V.keys())
        own = table_names(C)
        exact = [v in own or v in C.colName for v in vn]     # a variable that has the name of a column is that column and no other
        n = len(next(iter(V.values()))) if vn else 0
        M = np.zeros((n, C.K))
        low = [v.lower() for v in vn]
        for k in range(C.K):
            # exact names first: two columns can differ in upper and lower case only
            hit = vn.index(own[k]) if own[k] in vn else None
            if hit is None and C.colName[k] in vn:
                hit = vn.index(C.colName[k])
            if hit is None:
                cand = [i for i, v in enumerate(low) if v in (own[k].lower(), C.colName[k].lower()) and not exact[i]]
                hit = cand[0] if cand else None
            if hit is None and C.colAlt[k] < 0:
                names = [(a + "." + C.colName[k]).lower() for a in C.altNames]
                every = [i for i, v in enumerate(low) if v in names]
                if every:
                    cols = np.column_stack([np.asarray(V[vn[i]], dtype=float) for i in every])
                    if np.any(cols != cols[:, [0]]):
                        raise DceError("design:columns", "%s: scenario variable %s differs between the alternatives.", where, C.colName[k])
                    hit = every[0]
            if hit is None:
                raise DceError("design:columns", "%s has no column '%s'. Columns expected: %s.", where, C.colName[k], ", ".join(C.colName))
            M[:, k] = np.asarray(V[vn[hit]], dtype=float)
        V = M
    try:
        V = np.asarray(V, dtype=float)
    except (TypeError, ValueError):
        V = None
    if V is not None and V.ndim == 1:
        V = V.reshape(1, -1)
    if V is None or V.ndim != 2 or V.shape[1] != C.K:
        raise DceError("design:columns", "%s must have %d columns: %s.", where, C.K, ", ".join(C.colName))
    D = np.zeros(V.shape, dtype=np.int64)
    for k in range(C.K):
        lv = np.asarray(C.levels[k], dtype=float)
        dist = np.abs(V[:, [k]] - lv[None, :])
        near = np.argmin(dist, axis=1)
        exact_hit = V[:, [k]] == lv[None, :]
        loc = np.where(exact_hit.any(axis=1), np.argmax(exact_hit, axis=1), near)
        # a value that went through a text file can differ from its level in the last digits (a csv holds 1/3 as 0.333333333333333)
        tf = exact_hit.any(axis=1) | (dist[np.arange(V.shape[0]), near] <= 1e-9 * np.max(np.abs(lv)))
        if not np.all(tf):
            bad = np.unique(V[~tf, k])
            raise DceError("design:levels", "%s: column %s contains %s, not among its levels (%s).", where, C.colName[k],
                           _matlab.mat2str(bad), _matlab.mat2str(lv))
        D[:, k] = loc
    return D


def lincols(C) -> np.ndarray:
    """Design columns that enter model 1 linearly and have at least three levels (dd_lincols); bool [K]."""
    Mm = C.model[0]
    lin = np.zeros(C.K, dtype=bool)
    for t in range(Mm.T):
        for f in range(Mm.tNF[t]):
            k = Mm.tCol[t, f]
            if C.L[k] >= 3 and np.array_equal(Mm.tTab[t][f], C.LV[k]):
                lin[k] = True
    return lin


def regrange(C, Mm, own: bool = False):
    """Range of the regressor of every coefficient (dd_regrange).

    Outer bounds over all alternatives and levels (0 in an alternative without
    the coefficient), and the name of the coefficient together with the
    attributes it multiplies. With ``own`` an alternative without the
    coefficient does not count, unless it has fixed levels of all the
    attributes that the coefficient multiplies (a status quo, whose regressor
    is 0). Returns lo [P], hi [P], names [P].
    """
    lo = np.zeros(Mm.P)
    hi = np.zeros(Mm.P)
    names = list(Mm.parBase)
    for p in range(Mm.P):
        vals: list = []
        cols = np.unique(Mm.tCol[Mm.tPar == p])
        attrs = [C.colAttr[k] for k in cols if k >= 0]
        for j in range(Mm.J):
            terms = np.flatnonzero((Mm.tPar == p) & (Mm.tAlt == j))
            if own and terms.size == 0:
                levels = C.fixed.get(C.altNames[j])
                if not attrs or levels is None or not all(a in levels for a in attrs):
                    continue
            bounds = np.zeros(2)
            for t in terms:
                v = np.full(2, Mm.tConst[t])
                for f in range(Mm.tNF[t]):
                    z = Mm.tTab[t][f]
                    corners = np.outer(v, [z.min(), z.max()])
                    v = np.array([corners.min(), corners.max()])
                    names[p] = names[p] + " " + C.colAttr[Mm.tCol[t, f]]
                bounds = bounds + v                      # outer bounds if terms share a factor
            vals.extend(bounds)
        lo[p] = min(vals)
        hi[p] = max(vals)
    return lo, hi, names
