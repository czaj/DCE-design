"""Orthogonal arrays by search. Port of private/dd_oa.m. Work package M4-O1.

The arrays are found with the J2 algorithm of Xu (2002), "An algorithm for
constructing orthogonal and nearly-orthogonal arrays with mixed levels and
small runs", Technometrics 44, 356-368.

The search draws only random permutations, ``randperm(rs, S)`` in MATLAB, and
all its quantities are whole numbers. With the stream of MATLAB
(``_matlab.MatlabMT``) it therefore returns MATLAB's array for the same seed,
entry for entry (tests/reference/orth).
"""
from __future__ import annotations

from typing import Any, Sequence, Tuple

import numpy as np

from .errors import DceError
from .report import sprintf


def oa(S: int, Lv: Sequence[int], tries: int, rng: Any) -> Tuple[np.ndarray, bool, float]:
    """Orthogonal array of strength 2 with mixed levels, by search (dd_oa).

    Returns ``(A, isOA, maxDev)``. A is [S, K] with entries ``0 .. Lv[k] - 1``
    (MATLAB: 1 .. Lv(k)), every level equally often in a column. The array is
    built column by column: each new column starts as a random balanced column
    and pairs of its entries are exchanged while that lowers
    J2 = sum_{i<j} delta_ij^2, where delta_ij counts (with weights Lv) the
    columns in which rows i and j coincide. J2 reaches its lower bound exactly
    when the array is orthogonal.

    isOA is true if every pair of columns shows every pair of levels equally
    often. Otherwise A is the most nearly orthogonal array found in ``tries``
    attempts, and maxDev the largest deviation of a pair count from its
    expected value, relative to that value.

    rng: the source of the random permutations, an object with
    ``randperm(n)`` that returns the numbers 1..n in random order
    (``_matlab.MatlabMT``; the calls are those of MATLAB, in the same order).

    Raises ``dce:orthogonal:rows`` if S is not a multiple of every number of
    levels.
    """
    Lv = np.asarray(Lv).ravel()
    K = Lv.size
    with np.errstate(invalid="ignore"):
        fits = not np.any(np.mod(S, Lv) != 0)
    if not fits:
        raise DceError("orthogonal:rows", sprintf("The number of rows (%d) must be a multiple of every number of levels.", S))
    S = int(S)
    Lv = Lv.astype(np.int64)
    order = np.argsort(-Lv, kind="stable")          # the columns with most levels first
    Ls = Lv[order]
    best = None
    best_dev = np.inf
    for _ in range(int(tries)):
        A = np.zeros((S, K), dtype=np.int64)
        Delta = np.zeros((S, S))
        for c in range(K):
            L = int(Ls[c])
            base = np.repeat(np.arange(L), S // L)
            best_col = None
            best_g = np.inf
            # the smallest possible g for this column is reached when it is
            # orthogonal to all earlier ones: then every earlier column contributes
            # w * (number of pairs coinciding in both) = w * S * (S/(L*Lk) - 1) / 2
            g_min = 0.0
            for q in range(c):
                g_min = g_min + int(Ls[q]) * S * (S / (L * int(Ls[q])) - 1) / 2
            for _ in range(max(10, 3 * int(tries))):
                col = base[np.asarray(rng.randperm(S)) - 1]
                col, g = _improve_column(col, Delta, L)
                if g < best_g:
                    best_g = g
                    best_col = col
                if best_g <= g_min + 1e-9:
                    break
            A[:, c] = best_col
            Delta = Delta + L * (best_col[:, None] == best_col[None, :])
            np.fill_diagonal(Delta, 0.0)
        dev = _orth_deviation(A, Ls)
        if dev < best_dev:
            best_dev = dev
            best = A
        if best_dev < 1e-12:
            break
    A = np.zeros((S, K), dtype=np.int64)
    if K:
        A[:, order] = best
    return A, bool(best_dev < 1e-12), float(best_dev)


def _improve_column(col: np.ndarray, Delta: np.ndarray, L: int) -> Tuple[np.ndarray, float]:
    """Exchange two entries of a balanced column while that lowers g (improveColumn): the column and its g.

    g = sum over pairs of rows i < j with the same entry of Delta[i, j]. Each
    step takes the exchange that lowers g most, the first of them in MATLAB's
    order when several do (column by column through the matrix of changes).
    All numbers are whole, so the arithmetic is exact.
    """
    col = np.array(col, dtype=np.int64)
    S = col.size
    rows = np.arange(S)
    for _ in range(10 * S):
        H = np.zeros((S, L))
        H[rows, col] = 1.0
        Sm = Delta @ H                              # Sm[i, l]: sum of Delta[i, j] over the rows j with entry l
        own = Sm[rows, col]
        M1 = Sm[:, col]
        dg = M1 + M1.T - 2 * Delta - own[:, None] - own[None, :]
        dg[col[:, None] == col[None, :]] = 0.0
        # dg is symmetric: the first minimum row by row is the pair of rows that MATLAB finds column by column
        ix = int(np.argmin(dg))
        b, a = divmod(ix, S)
        if dg[b, a] >= -1e-9:
            break
        col[a], col[b] = col[b], col[a]
    same = col[:, None] == col[None, :]
    g = float(Delta[same].sum()) / 2
    return col, g


def _orth_deviation(A: np.ndarray, Lv: np.ndarray) -> float:
    """Largest deviation of a pair count from its expected value, relative to that value, over all pairs of columns."""
    S, K = A.shape
    dev = 0.0
    for a in range(K - 1):
        for b in range(a + 1, K):
            La, Lb = int(Lv[a]), int(Lv[b])
            tab = np.bincount(A[:, a] * Lb + A[:, b], minlength=La * Lb)
            e = S / (La * Lb)
            dev = max(dev, float(np.max(np.abs(tab - e))) / e)
    return dev
