"""Port of private/dd_kick.m. Work package M1-S1; details in port_notes/search.md."""
from __future__ import annotations

from typing import Optional

import numpy as np

from ._rows import RowCheck


def kick(C, D: np.ndarray, rng: np.random.Generator, n: int, check: Optional[RowCheck] = None) -> np.ndarray:
    """Perturb a design by n random feasible swaps within columns; returns a new array [S, K].

    A swap exchanges the levels of two rows in one column. It is kept when
    both rows still pass ``rowok`` and the design has no repeated row. Level
    counts never change, also where the frequency bounds would leave room.
    After ``200 * n`` tries the design comes back with fewer than n swaps,
    possibly unchanged; there is no error.

    ``rng``: the generator of the chain: ``_mrg.matlab_generator`` on the
    substream of the chain in a search, or ``dcedesign.rng.stream(seed, KICK, stage, chain)``.
    ``check``: the ``RowCheck`` of the search (one for all starts and kicks is
    faster); the result does not depend on it.
    MATLAB: dd_kick, port_notes/search.md, section 2.10. MATLAB draws the two
    rows with ``randperm(S, 2)``; here two draws give the same thing, an
    ordered pair of different rows with equal probabilities. A generator on
    MATLAB's own stream (``_mrg.MatlabGenerator``) has the method ``pair``,
    which is that ``randperm`` call; with it the perturbation is MATLAB's.
    """
    S = int(C.S)
    K = int(C.K)
    D = np.array(D, dtype=np.int64)                 # a copy: the caller keeps its design
    if check is None:
        check = RowCheck(C)
    pair = getattr(rng, "pair", None)
    done = 0
    tries = 0
    while done < n and tries < 200 * n:
        tries += 1
        k = int(rng.integers(K))
        if pair is not None:
            i, j = pair(S)
        else:
            i = int(rng.integers(S))
            j = int(rng.integers(S - 1))
            if j >= i:
                j += 1
        if D[i, k] == D[j, k]:
            continue
        Dn = D.copy()
        Dn[i, k] = D[j, k]
        Dn[j, k] = D[i, k]
        if check.rowok(Dn[[i, j]]).all() and not check.dups(Dn).any():
            D = Dn
            done += 1
    return D
