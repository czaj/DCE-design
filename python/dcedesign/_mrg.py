"""MATLAB's ``RandStream('mrg32k3a', 'Seed', seed)`` with its substreams, number for number.

The search of the MATLAB toolbox (dd_search, dce_design) draws every start,
every chain of every stage and the final look from one substream each of this
generator. With the class below a search in Python makes the same draws, so it
builds the same starts, visits the columns in the same order and perturbs the
designs in the same way as MATLAB does for the same seed.

The generator is L'Ecuyer's combined multiple recursive generator MRG32k3a
(Operations Research 47, 1999) as packaged in RngStreams (L'Ecuyer, Simard,
Chen and Kelton, Operations Research 50, 2002). What MATLAB adds is not
documented and was found by comparison with R2026b (tests/reference/s4/mrg.json
holds its states and numbers):

* ``rand`` is the "increased precision" number of RngStreams: two steps of the
  recurrence per double, ``u = u1 + u2 * 2^-24``, less 1 when that reaches 1.
* The state after ``RandStream('mrg32k3a', 'Seed', s)`` is the vector
  ``(s, s + 1, s + 2)`` (in 32-bit arithmetic, for both components) advanced
  by 256 steps.
* ``rs.Substream = k`` puts the stream at the start of its k-th substream;
  substreams are 2^76 steps apart (2^75 doubles).
* ``randi(rs, n)`` is ``floor(n * rand) + 1``; ``randperm(rs, n)`` and
  ``randperm(rs, n, k)`` take the uniform numbers of the stream exactly as
  they do for 'mt19937ar' (``_matlab.MatlabMT.randperm``).

``randn`` is not reproduced (the toolbox does not use it on these streams).
"""
from __future__ import annotations

from typing import Optional

import numpy as np

from ._matlab import MatlabMT

M1 = 4294967087
M2 = 4294944443
A12, A13N = 1403580, 810728
A21, A23N = 527612, 1370589
NORM = 2.328306549295727688e-10         # 1 / (M1 + 1)
FACT = 5.9604644775390625e-8            # 2^-24
WARM_UP = 256                           # steps between the seed vector and the first state
SUBSTREAM_LOG2 = 76                     # substreams are 2^76 steps apart

_A1 = ((0, 1, 0), (0, 0, 1), (M1 - A13N, A12, 0))       # one step of the first component: s -> A1 s (mod M1)
_A2 = ((0, 1, 0), (0, 0, 1), (M2 - A23N, 0, A21))


def _mat_mul(A, B, m: int):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(3)) % m for j in range(3)) for i in range(3))


def _mat_vec(A, v, m: int):
    return tuple(sum(A[i][k] * v[k] for k in range(3)) % m for i in range(3))


def _mat_pow(A, n: int, m: int):
    R = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    while n > 0:
        if n & 1:
            R = _mat_mul(R, A, m)
        A = _mat_mul(A, A, m)
        n >>= 1
    return R


_WARM = (_mat_pow(_A1, WARM_UP, M1), _mat_pow(_A2, WARM_UP, M2))
_JUMP = (_mat_pow(_A1, 2 ** SUBSTREAM_LOG2, M1), _mat_pow(_A2, 2 ** SUBSTREAM_LOG2, M2))


def mrg_state(seed: int, substream: int = 1) -> tuple:
    """The six numbers of ``rs.State`` after ``RandStream('mrg32k3a', 'Seed', seed)`` and ``rs.Substream = substream``."""
    seed = int(seed)
    substream = int(substream)
    if not 0 <= seed < 2 ** 32:
        raise ValueError("mrg32k3a: the seed must be a whole number from 0 to 2^32 - 1")
    if substream < 1:
        raise ValueError("mrg32k3a: substreams are numbered from 1")
    raw = [(seed + i) % 2 ** 32 for i in range(3)]
    s1 = _mat_vec(_WARM[0], [v % M1 for v in raw], M1)
    s2 = _mat_vec(_WARM[1], [v % M2 for v in raw], M2)
    if substream > 1:
        s1 = _mat_vec(_mat_pow(_JUMP[0], substream - 1, M1), s1, M1)
        s2 = _mat_vec(_mat_pow(_JUMP[1], substream - 1, M2), s2, M2)
    return s1 + s2


class _Source:
    """The uniform numbers of the stream, with the method of ``numpy.random.RandomState`` that ``MatlabMT`` calls."""

    __slots__ = ("s",)

    def __init__(self, state: tuple) -> None:
        self.s = tuple(int(v) for v in state)

    def next(self) -> float:
        s10, s11, s12, s20, s21, s22 = self.s
        p1 = (A12 * s11 - A13N * s10) % M1
        p2 = (A21 * s22 - A23N * s20) % M2
        q1 = (A12 * s12 - A13N * s11) % M1
        q2 = (A21 * p2 - A23N * s21) % M2
        self.s = (s12, p1, q1, s22, p2, q2)
        u = (((p1 - p2) % M1) or M1) * NORM
        u += ((((q1 - q2) % M1) or M1) * NORM) * FACT
        return u if u < 1.0 else u - 1.0

    def random_sample(self, n: int) -> np.ndarray:
        nxt = self.next
        return np.array([nxt() for _ in range(int(n))], dtype=float)


class MatlabMRG(MatlabMT):
    """``rs = RandStream('mrg32k3a', 'Seed', seed); rs.Substream = substream`` for ``rand``, ``randi`` and ``randperm``.

    The methods are those of ``_matlab.MatlabMT`` (1-based results, matrices
    filled column by column); only the source of the uniform numbers differs.
    ``state`` is what MATLAB shows as the first six numbers of ``rs.State``.
    """

    def __init__(self, seed: int, substream: int = 1) -> None:      # noqa: the parent's generator is not created
        self._rs = _Source(mrg_state(seed, substream))

    @property
    def state(self) -> tuple:
        return self._rs.s


class MatlabGenerator:
    """A MATLAB stream behind the few methods of ``numpy.random.Generator`` that the search calls.

    ``initial_design``, ``kick``, ``local_search`` and ``row_exchange`` draw
    with ``integers``, ``permutation`` and ``random``. Here these make
    MATLAB's calls on the stream: ``randi(rs, n) - 1``, ``randperm(rs, n) - 1``
    and ``rand(rs)``. ``pair(n)`` is ``randperm(rs, n, 2) - 1``, the two rows
    of a perturbation (dd_kick), which numpy has no call for.
    """

    def __init__(self, rs: MatlabMT) -> None:
        self.rs = rs
        src = rs._rs
        self._next = src.next if isinstance(src, _Source) else (lambda: float(src.random_sample()))

    def random(self) -> float:
        return self._next()

    def integers(self, n: int, size: Optional[int] = None):
        if size is None:
            return int(self._next() * n)
        return np.floor(self.rs.rand(int(size)) * n).astype(np.int64)

    def permutation(self, n: int) -> np.ndarray:
        return self.rs.randperm(int(n)) - 1

    def pair(self, n: int) -> tuple:
        n = int(n)
        if 8 < n:                               # randperm(rs, n, 2) with 4 * 2 < n: one number per pick
            i = int(self._next() * n)
            j = int(self._next() * (n - 1))
            return i, (n - 1 if j == i else j)  # the last entry has taken the place of the first pick
        p = self.rs.randperm(n, 2) - 1
        return int(p[0]), int(p[1])


def matlab_generator(seed: int, substream: int) -> MatlabGenerator:
    """The generator of one substream of the search: ``RandStream('mrg32k3a', 'Seed', seed)``, ``Substream = substream``."""
    return MatlabGenerator(MatlabMRG(seed, substream))
