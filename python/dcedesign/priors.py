"""Priors of one parameter. Port of private/dd_parseprior.m."""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from . import _matlab
from .errors import DceError

_NUM = r"([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)"
_PLAIN = re.compile(r"\s*[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?\s*\Z")
_DIST = re.compile(r"(normal|n|uniform|u)\s*\(\s*" + _NUM + r"\s*,\s*" + _NUM + r"\s*\)\Z", re.I)
_DIST_NGENE = re.compile(r"\(\s*(normal|n|uniform|u)\s*,\s*" + _NUM + r"\s*,\s*" + _NUM + r"\s*\)\Z", re.I)
_RANDOM = re.compile(r"(-?)\s*(normal|n|lognormal|ln|uniform|u|triangular|t)\s*\((.*)\)\Z", re.I)


@dataclass
class Prior:
    """Parsed priors of the n coefficients of one parameter (arrays of length n).

    dist: 0 fixed, 1 normal, 2 uniform; a, b: its two numbers; mean: the prior
    mean. For random coefficients also rdist (0 fixed, 1 normal, 2 lognormal,
    3 uniform, 4 triangular) and rsign.
    """

    dist: np.ndarray
    a: np.ndarray
    b: np.ndarray
    mean: np.ndarray
    rdist: np.ndarray = field(default=None)
    rsign: np.ndarray = field(default=None)


def str2double(s: str) -> float:
    """A plain decimal number, or NaN (the part of ``str2double`` that dd_parseprior relies on)."""
    if _PLAIN.match(s):
        return float(s.strip())
    return math.nan


def parse_prior(v: Any, n: int, where: str, is_random: bool = False) -> Prior:
    """Parse the prior values of one parameter with n coefficients (dd_parseprior).

    v: a number, a list of numbers, text (entries separated by ``|``) or a
    list of numbers and texts. Raises ``dce:spec:priors`` or
    ``dce:spec:random`` with ``where`` at the start of the message.
    """
    if v is None:
        ent: list = []
    elif _matlab.is_number(v) or _matlab.is_bool(v):
        ent = [float(v)]
    elif isinstance(v, str):
        ent = [s.strip() for s in re.split(r"\|+", v)]
    elif isinstance(v, (list, tuple)):
        ent = [float(x) if (_matlab.is_number(x) or _matlab.is_bool(x)) else x for x in v]
    else:
        raise DceError("spec:priors", "%s: cannot read the value.", where)
    if len(ent) != n:
        raise DceError("spec:priors", "%s: %d value(s) given, %d needed (one per coefficient; for dummy or effects "
                       "coding one per non-base level).", where, len(ent), n)
    q = Prior(np.zeros(n), np.zeros(n), np.zeros(n), np.zeros(n), np.zeros(n, dtype=int), np.ones(n))
    q.dist = q.dist.astype(int)
    for i, e in enumerate(ent):
        if is_random:
            if not isinstance(e, str):
                raise DceError("spec:random", "%s: a random coefficient is written as distribution(spread), e.g. 'normal(0.3)'.", where)
            s = e.strip()
            if s.lower() == "fixed":
                continue
            tk = _RANDOM.match(s)
            if tk is None:
                raise DceError("spec:random", "%s: cannot read '%s'. Use normal(s), lognormal(s), -lognormal(s), uniform(s), "
                               "triangular(s) or fixed.", where, s)
            name = tk.group(2).lower()
            q.rdist[i] = {"normal": 1, "n": 1, "lognormal": 2, "ln": 2, "uniform": 3, "u": 3, "triangular": 4, "t": 4}[name]
            if tk.group(1):
                if q.rdist[i] != 2:
                    raise DceError("spec:random", "%s: a leading minus is only meaningful for lognormal coefficients.", where)
                q.rsign[i] = -1
            q.dist[i], q.a[i], q.b[i], q.mean[i] = _parse_value(tk.group(3), where)
            lowest = q.mean[i] if q.dist[i] == 1 else q.a[i]
            if not (lowest >= 0) or not (q.mean[i] > 0):
                raise DceError("spec:random", "%s: the spread of a random coefficient must be positive.", where)
        else:
            q.dist[i], q.a[i], q.b[i], q.mean[i] = _parse_value(e, where)
    return q


def _parse_value(e: Any, where: str):
    if isinstance(e, float) or _matlab.is_number(e):
        if not math.isfinite(e):
            raise DceError("spec:priors", "%s: a prior must be a finite number.", where)
        return 0, float(e), 0.0, float(e)
    if not isinstance(e, str):
        raise DceError("spec:priors", "%s: a prior must be a finite number.", where)
    s = e.strip()
    x = str2double(s)
    if not math.isnan(x) and math.isfinite(x) and "," not in s:
        return 0, x, 0.0, x
    tk = _DIST.match(s) or _DIST_NGENE.match(s)
    if tk is None:
        raise DceError("spec:priors", "%s: cannot read '%s'. Use a number (with a decimal point), N(mean,sd) or U(lo,hi).", where, s)
    a = float(tk.group(2))
    b = float(tk.group(3))
    if tk.group(1).lower() in ("normal", "n"):
        if not (b > 0):
            raise DceError("spec:priors", "%s: the standard deviation in '%s' must be positive.", where, s)
        return 1, a, b, a
    if not (b > a):
        raise DceError("spec:priors", "%s: the bounds in '%s' must be increasing.", where, s)
    return 2, a, b, (a + b) / 2
