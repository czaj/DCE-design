"""A share in percent that does not hide what is left. Port of private/dd_pct.m."""
from __future__ import annotations

import math


def pct(share: float, nd: int = 0) -> str:
    """``share`` (between 0 and 1) as text in percent with ``nd`` decimals and the sign: ``'42%'`` (dd_pct).

    A share that is not exactly 0 or 1 is never printed as 0% or 100%: it
    gets one more decimal (``'0.2%'``, ``'99.7%'``), and where that is not
    enough ``'under 0.1%'`` or ``'over 99.9%'`` (with nd decimals: one digit
    further).
    """
    v = 100 * float(share)
    if not (0 < v < 100):               # also NaN, as in MATLAB
        if math.isnan(v) or math.isinf(v):
            return ("NaN" if math.isnan(v) else "Inf" if v > 0 else "-Inf") + "%"     # as MATLAB's sprintf writes them
        return "%.*f%%" % (nd, v)
    p = 0.0
    for d in (nd, nd + 1):
        s = "%.*f%%" % (d, v)
        p = float(s[:-1])
        if 0 < p < 100:
            return s
    lim = 10.0 ** -(nd + 1)
    if p == 0:
        return "under %g%%" % lim
    return "over %g%%" % (100 - lim)
