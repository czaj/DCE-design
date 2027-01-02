"""Choice tasks in which the priors make one choice certain. Port of private/dd_certain.m."""
from __future__ import annotations

import math

import numpy as np

from .betas import beta0
from .regressors import X as _X


def _d(x: float) -> str:
    """MATLAB's ``sprintf('%d', x)`` for the numbers of the sentence (a difference without a number gives Inf or NaN)."""
    x = float(x)
    if math.isnan(x):
        return "NaN"
    if math.isinf(x):
        return "Inf" if x > 0 else "-Inf"
    return "%d" % int(x) if x == math.floor(x) else "%e" % x


def certain(Mm, D: np.ndarray):
    """The task with the largest utility difference at the prior means (dd_certain).

    Looks at the utilities of the alternatives of every task of the design
    ``D`` (level indices) at the prior means of model ``Mm`` (for a random
    coefficient: the middle of its distribution, ``beta0``). Returns
    ``(txt, gap, task, n)``: ``gap`` is the largest difference between two
    alternatives of one task, ``task`` the task that has it (1-based, as in
    the sentence) and ``n`` the number of tasks with a difference above 36.
    There the probabilities of the other alternatives are below 2e-16, the
    smallest number that changes 1 in the computer, so that the choice is
    certain and the task says nothing about the coefficients. ``txt`` is a
    sentence for the note and the advice of a model that the design does not
    identify, ``''`` when no task has such a difference.
    """
    D = np.asarray(D)
    V = _X(Mm, D) @ beta0(Mm)                            # [n, J]
    d = V.max(axis=1) - V.min(axis=1)
    if d.size == 0:
        return "", math.nan, 0, 0
    # MATLAB's max skips NaN and returns the first of equal values
    if np.all(np.isnan(d)):
        task, gap = 0, math.nan
    else:
        task = int(np.nanargmax(d))
        gap = float(d[task])
    n = int(np.count_nonzero(d > 36))
    txt = ""
    if n > 0:
        txt = ("In task %d the utilities of the alternatives differ by %s at the prior means, so that one choice is certain there "
               "(the other alternatives have probabilities below 10^-%s); %d of the %d tasks have a difference above 36, and such a task says "
               "nothing about the coefficients. A difference of this size is as a rule a prior in the wrong unit (per 1 instead of per 100, "
               "or the reverse): compare the priors with the levels they multiply (dce_check)."
               % (task + 1, ("%.4g" % gap) if math.isfinite(gap) else _d(gap),
                  _d(math.floor(gap / math.log(10)) if math.isfinite(gap) else gap), n, D.shape[0]))
    return txt, gap, task + 1, n
