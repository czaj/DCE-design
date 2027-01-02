"""MATLAB behaviours that the port has to reproduce exactly.

Names, messages and identification of specifications depend on how MATLAB
formats numbers (``num2str``, ``mat2str``, ``jsonencode``), rounds
(``round``: halves away from zero) and draws from its legacy Mersenne Twister
streams. These helpers are the only place where such rules live.
"""
from __future__ import annotations

import hashlib
import math
import re
from typing import Any, Optional, Sequence

import numpy as np

_KEYWORDS = {
    "break", "case", "catch", "classdef", "continue", "else", "elseif", "end", "for", "function",
    "global", "if", "otherwise", "parfor", "persistent", "return", "spmd", "switch", "try", "while",
}
_NAME = re.compile(r"[A-Za-z][A-Za-z0-9_]*\Z")


def isvarname(s: Any) -> bool:
    """``isvarname``: a letter, then letters, digits or underscores; at most 63 characters; no keyword."""
    return isinstance(s, str) and _NAME.match(s) is not None and len(s) <= 63 and s not in _KEYWORDS


def mround(x):
    """``round``: to the nearest integer, halves away from zero (numpy rounds halves to even)."""
    x = np.asarray(x, dtype=float)
    r = np.trunc(x)
    r = r + np.sign(x) * (np.abs(x - r) >= 0.5)
    return r if r.ndim else float(r)


def is_number(v: Any) -> bool:
    """A real number as ``isnumeric`` sees it: not a logical value, not text."""
    return isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, (bool, np.bool_))


def is_bool(v: Any) -> bool:
    return isinstance(v, (bool, np.bool_))


# ---------------------------------------------------------------------------- number formats
def _g(x: float, digits: int) -> str:
    return "%.*g" % (digits, x)


def num2str(x) -> str:
    """``num2str`` of a real scalar or row vector (the default format).

    Whole numbers are written in full; other values with four digits after the
    leading digit of the largest element, at least five significant digits.
    Elements of a vector are separated by two spaces or more, as in MATLAB.
    """
    a = np.atleast_1d(np.asarray(x, dtype=float)).ravel()
    if a.size == 0:
        return ""
    a = a + 0.0                       # no negative zero
    fin = a[np.isfinite(a)]
    xmax = float(np.max(np.abs(fin))) if fin.size else 0.0
    if np.all(a[np.isfinite(a)] == np.trunc(a[np.isfinite(a)])):
        d = 1 if xmax == 0 else int(math.floor(math.log10(xmax))) + 1
        width = max(d, 3 if not np.all(np.isfinite(a)) else 1) + 2
        parts = []
        for v in a:
            if np.isnan(v):
                s = "NaN"
            elif np.isinf(v):
                s = "Inf" if v > 0 else "-Inf"
            else:
                s = "%d" % v if abs(v) <= 1e15 else _g(v, 15)
            parts.append(s.rjust(width))
        return "".join(parts).strip()
    d = 1 if xmax == 0 else int(math.floor(math.log10(xmax))) + 1
    d = min(16, max(d + 4, 5))
    width = d + 7
    parts = []
    for v in a:
        if np.isnan(v):
            s = "NaN"
        elif np.isinf(v):
            s = "Inf" if v > 0 else "-Inf"
        else:
            s = _g(v, d)
        parts.append(s.rjust(width))
    return "".join(parts).strip()


def mat2str(x, column: bool = False) -> str:
    """``mat2str`` of a scalar, a row (default) or a column vector, 15 significant digits."""
    if isinstance(x, (bool, np.bool_)):
        return "true" if x else "false"
    a = np.atleast_1d(np.asarray(x)).ravel()
    if a.size == 0:
        return "zeros(0,1)" if column else "zeros(1,0)"

    def one(v) -> str:
        if isinstance(v, (bool, np.bool_)):
            return "true" if v else "false"
        v = float(v)
        if np.isnan(v):
            return "NaN"
        if np.isinf(v):
            return "Inf" if v > 0 else "-Inf"
        return _g(v, 15)

    if a.size == 1:
        return one(a[0])
    return "[" + (";" if column else " ").join(one(v) for v in a) + "]"


def json_number(x: float) -> str:
    """One number as MATLAB's ``jsonencode`` writes it (R2026b).

    15 significant digits when they give the number back, otherwise 17;
    plain decimals from 1e-4 up to (not including) 1e6, otherwise a mantissa
    and ``E-5`` or ``E+6``: ``0.3``, ``24``, ``1E-5``, ``1.0E+6``,
    ``0.33333333333333331``.
    """
    if isinstance(x, (bool, np.bool_)):
        return "true" if x else "false"
    x = float(x)
    if math.isnan(x) or math.isinf(x):
        return "null"
    if x == 0:
        return "-0" if math.copysign(1.0, x) < 0 else "0"       # MATLAB keeps the sign of a negative zero
    digits = 15 if float("%.15g" % x) == x else 17
    mant, exp = ("%.*e" % (digits - 1, x)).split("e")
    e = int(exp)
    if -5 < e < 6:
        s = "%.*f" % (max(digits - 1 - e, 0), x)
        if "." in s:
            s = s.rstrip("0").rstrip(".")
        return s
    mant = mant.rstrip("0").rstrip(".") if "." in mant else mant
    if e > 0 and "." not in mant:
        mant += ".0"
    return "%sE%s%d" % (mant, "-" if e < 0 else "+", abs(e))


_ESC = {'"': '\\"', "\\": "\\\\", "\b": "\\b", "\f": "\\f", "\n": "\\n", "\r": "\\r", "\t": "\\t"}


def json_string(s: str) -> str:
    out = ['"']
    for ch in s:
        if ch in _ESC:
            out.append(_ESC[ch])
        elif ord(ch) < 32:
            out.append("\\u%04x" % ord(ch))
        else:
            out.append(ch)
    out.append('"')
    return "".join(out)


def jsonencode(v: Any) -> str:
    """The text that MATLAB's ``jsonencode(jsondecode(text))`` gives for a decoded JSON value.

    ``jsondecode`` turns ``[5]`` into a scalar, a list of numbers into a vector,
    a list of objects with the same fields into a struct array (one object
    alone loses its brackets) and anything mixed into a cell array;
    ``jsonencode`` writes them back accordingly. Used for the identification
    of a specification (``specHash``), which must not depend on the language.
    """
    if v is None:
        return "[]"
    if is_bool(v):
        return "true" if v else "false"
    if is_number(v):
        return json_number(v)
    if isinstance(v, str):
        return json_string(v)
    if isinstance(v, dict):
        return "{" + ",".join(json_string(str(k)) + ":" + jsonencode(x) for k, x in v.items()) + "}"
    if isinstance(v, np.ndarray):
        v = v.tolist()
    if isinstance(v, (list, tuple)):
        v = list(v)
        if len(v) == 0:
            return "[]"
        if all(is_number(x) or x is None for x in v):           # null among numbers, or alone in a list, is NaN
            if len(v) == 1:
                return "null" if v[0] is None else json_number(v[0])
            return "[" + ",".join("null" if x is None else json_number(x) for x in v) + "]"
        if all(is_bool(x) for x in v):
            if len(v) == 1:
                return "true" if v[0] else "false"
            return "[" + ",".join("true" if x else "false" for x in v) + "]"
        if all(isinstance(x, dict) for x in v):
            keys = [list(x.keys()) for x in v]
            if len(v) == 1:
                return jsonencode(v[0])
            if all(k == keys[0] for k in keys):
                return "[" + ",".join(jsonencode(x) for x in v) + "]"
        if all(isinstance(x, (list, tuple)) and len(x) == len(v[0]) and len(x) > 0 and all(is_number(y) for y in x) for x in v) \
                and (len(v) == 1 or len(v[0]) == 1):
            return jsonencode([y for x in v for y in x])        # a matrix with one row or one column is written as a vector, [[5]] as 5
        if all(isinstance(x, (list, tuple)) and len(x) == len(v[0]) and len(x) > 1
               and all(is_number(y) for y in x) for x in v) and isinstance(v[0], (list, tuple)):
            return "[" + ",".join("[" + ",".join(json_number(y) for y in x) + "]" for x in v) + "]"
        return "[" + ",".join(jsonencode(x) for x in v) + "]"
    return json_string(str(v))


def sha256_16(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


# ---------------------------------------------------------------------------- names of table variables
def make_valid_name(s: str) -> str:
    """``matlab.lang.makeValidName`` for the names that occur here (letters, digits, underscore, dot)."""
    s = re.sub(r"[^A-Za-z0-9_]", "_", s)
    if not s or not s[0].isalpha():
        s = "x" + s
    if s in _KEYWORDS:
        s = "x" + s[0].upper() + s[1:]
    return s[:63]


def make_unique_strings(names: Sequence[str], exclude: Sequence[str] = ()) -> list[str]:
    """``matlab.lang.makeUniqueStrings``: a name that repeats an excluded or earlier one gets ``_1``, ``_2``, ..."""
    taken = set(exclude)
    out = []
    for n in names:
        new = n
        i = 0
        while new in taken:
            i += 1
            new = "%s_%d" % (n, i)
        taken.add(new)
        out.append(new)
    return out


# ---------------------------------------------------------------------------- random numbers
class MatlabMT:
    """``RandStream('mt19937ar', 'Seed', seed)`` for ``rand``, ``randi`` and ``randperm``.

    MATLAB's generator is the standard Mersenne Twister with 53-bit doubles,
    the same as ``numpy.random.RandomState``; ``randi(rs, n, ...)`` is
    ``floor(n * rand) + 1``. Matrices are filled column by column.
    ``randperm`` is rebuilt from the uniform numbers of the stream (see the
    method). ``randn`` uses an algorithm of its own and is not reproduced.
    Only for the few places where the toolbox draws a fixed sample that is part
    of a deterministic result (seed 4711 in dce_check, dd_precheck and
    dd_identify; the random fraction of dce_full); searches use
    ``numpy.random.Generator``.
    """

    def __init__(self, seed: int) -> None:
        self._rs = np.random.RandomState(5489 if seed == 0 else int(seed))

    def rand(self, *shape: int) -> np.ndarray:
        n = int(np.prod(shape)) if shape else 1
        u = self._rs.random_sample(n)
        return u.reshape(shape, order="F") if shape else u[0]

    def randi(self, imax: int, *shape: int) -> np.ndarray:
        """Whole numbers 1..imax, as MATLAB returns them (1-based)."""
        return (np.floor(self.rand(*shape) * imax) + 1).astype(np.int64)

    def randperm(self, n: int, k: Optional[int] = None) -> np.ndarray:
        """``randperm(rs, n)`` or ``randperm(rs, n, k)``: the numbers MATLAB returns (1-based), from the same stream.

        MATLAB does not document how it draws them. What is here was fitted to
        its results (R2026b; tests/reference/f1/randperm.json holds results for
        every k up to n = 10 and for single cases up to n = 5 000 000, with the
        count of uniform numbers taken from the stream) and reproduces all of
        them. There are four procedures:

        * ``randperm(rs, n)``: the order of n uniform numbers (their ``sort`` index).
        * k = n: an inside-out shuffle, n - 1 numbers: i = 2..n goes to place
          ``floor(i * rand) + 1`` and what was there moves to place i.
        * 4 k < n: one number per pick, ``floor((n - i + 1) * rand) + 1`` among
          the entries that are left; the last of them takes the picked place.
        * otherwise: two numbers per pick. The picks come in increasing order:
          the first number decides how many candidates are skipped, by the
          distribution of that gap in a random sample. The second puts the
          pick at a random place of the result, as in the shuffle above.
        """
        n = int(n)
        if k is None:
            return np.argsort(self._rs.random_sample(n), kind="stable") + 1
        k = int(k)
        if not 0 <= k <= n:
            raise ValueError("randperm: k must be a whole number from 0 to n")
        if k == n:
            u = self._rs.random_sample(max(n - 1, 0)).tolist()
            p = [1] if n else []
            for i in range(2, n + 1):
                j = int(u[i - 2] * i)
                if j < i - 1:
                    p.append(p[j])
                    p[j] = i
                else:
                    p.append(i)
        elif 4 * k < n:
            u = self._rs.random_sample(k).tolist()
            moved: dict = {}                    # entries that are no longer at their own place
            p = []
            for i in range(k):
                m = n - i
                j = int(u[i] * m)
                p.append(moved.get(j, j) + 1)
                moved[j] = moved.get(m - 1, m - 1)
        else:
            u = self._rs.random_sample(2 * k).tolist()
            p = []
            c = 0                               # the candidates c + 1 .. n are left
            for i in range(k):
                left, need = n - c, k - i
                skip = 0
                above = (left - need) / left    # probability that more than `skip` candidates are passed over
                while not u[2 * i] < 1 - above:
                    skip += 1
                    above = above * (left - need - skip) / (left - skip)
                c += skip + 1
                j = int(u[2 * i + 1] * (i + 1))
                if j < i:
                    p.append(p[j])
                    p[j] = c
                else:
                    p.append(c)
        return np.asarray(p, dtype=np.int64)


def halton_points(n: int, d: int, seed: int) -> np.ndarray:
    """MATLAB's Halton points of dd_draws (uniformPoints with method 'halton'), number for number.

    n-by-d points in (0, 1): the radical inverse of 1..n in the first d primes,
    each dimension shifted by one uniform number of ``RandStream('mt19937ar',
    'Seed', mod(seed, 2^32 - 1))`` (modulo 1), then kept inside
    [1e-10, 1 - 1e-10]. With these, the Bayesian draws of a model are the
    same in both languages when ``DrawType`` is 'halton'.
    """
    rs = MatlabMT(int(seed) % (2 ** 32 - 1))
    u = np.zeros((n, d))
    primes = []
    q = 2
    while len(primes) < d:
        if all(q % p for p in primes):
            primes.append(q)
        q += 1
    for j, base in enumerate(primes):
        i = np.arange(1, n + 1, dtype=float)
        h = np.zeros(n)
        f = 1.0 / base
        while np.any(i > 0):
            h = h + f * np.mod(i, base)
            i = np.floor(i / base)
            f = f / base
        u[:, j] = np.mod(h + rs.rand(), 1)
    return np.minimum(np.maximum(u, 1e-10), 1 - 1e-10)
