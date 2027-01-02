"""Noise of simulated panel criteria, from repetitions of the evaluation. Port of private/dd_evalnoise.m."""
from __future__ import annotations

import copy
import time
from typing import Callable, Optional

import numpy as np
from scipy.special import gammaincinv

from .measures import measures

#: The values whose noise is estimated, in MATLAB's order.
NAMES = ("criterion", "criterionFixed", "Derror", "DerrorFixed", "Aerror", "AerrorFixed")
SEED_STEP = 1000003         # repetition k uses the seed Seed + k * SEED_STEP


def evalnoise(C, D: np.ndarray, y: Optional[np.ndarray], o, meas: dict, draws: Optional[Callable[[int], tuple]] = None) -> dict:
    """Complete ``meas``, the output of ``measures`` for (D, y), with the noise of its panel criteria (dd_evalnoise).

    For every panel mixed logit model ``panelIntegration`` gets

      se, seInterval            relative standard deviation of one evaluation
                                of the model's criterion as it is reported
                                (the Bayesian value when the priors are
                                Bayesian), and its 95% interval
      seFixed, seFixedInterval  the same for the criterion at the prior means
      seMethod                  'repetitions', or 'none' (o.EvalNoiseReps is
                                0, or the reported criterion is not finite)
      repetitions               the evaluations behind the figures, or None

    The criterion of a panel model is simulated, so the reported value depends
    on the seed. The evaluation of the frozen design is repeated
    K = o.EvalNoiseReps times: the same computation with the same numbers of
    draws and the seeds o.Seed + k * 1000003, so that repetition k is what
    ``evaluate`` returns for that seed. The reported value and the K
    repetitions are K + 1 independent draws from the distribution of one
    evaluation; their standard deviation over their mean is the figure, with K
    degrees of freedom. If the values are roughly normal, the interval from
    factor95[0] to factor95[1] times the estimate covers the true figure in
    95% of cases: 0.52 and 6.28 for K = 2 (the default, chosen for its cost),
    0.60 and 2.87 for K = 4, 0.69 and 1.83 for K = 9.

    The reported values are not touched: they stay those of o.Seed. When a
    repetition is not finite the figure is NaN, with a NaN interval: the noise
    is larger than any number computed from the other evaluations.
    ``repetitions`` holds all values, and the advice has a warning.

    repetitions: count (K), evaluations (K + 1), df, factor95, seeds, for
    every name of NAMES the values of all evaluations (the reported one
    first), relSD with their relative standard deviations, and seconds, the
    time the repetitions took (all panel models together).

    draws: for tests. A function of the seed that returns the pair of draws
    which ``measures`` takes, in place of the package's own.

    The repetitions run one after another in this process (MATLAB uses an
    open parallel pool; the values do not depend on it).
    """
    act = []
    for m, Mm in enumerate(C.model):
        if Mm.type != "rppanel":
            continue
        pg = meas["models"][m]["panelIntegration"]
        pg.se = pg.seFixed = float("nan")
        pg.seInterval = np.full(2, np.nan)
        pg.seFixedInterval = np.full(2, np.nan)
        pg.seMethod = "none"
        pg.repetitions = None
        if np.isfinite(meas["models"][m]["criterion"]):
            act.append(m)
    K = int(o.EvalNoiseReps)
    if K < 1 or not act:
        return meas
    seeds = [o.Seed + k * SEED_STEP for k in range(1, K + 1)]
    V = np.full((K + 1, len(NAMES), len(act)), np.nan)              # evaluations by quantities by models; the reported values first
    V[0] = np.column_stack([_quantities(C, meas["models"][m]) for m in act])
    t0 = time.perf_counter()
    for k, seed in enumerate(seeds):
        ok = copy.copy(o)
        ok.Seed = seed
        mk = measures(C, D, y, ok, None if draws is None else draws(seed), only=act)
        V[k + 1] = np.column_stack([_quantities(C, mk["models"][m]) for m in act])
    sec = time.perf_counter() - t0
    for j, m in enumerate(act):
        rep: dict = {"count": K, "evaluations": K + 1, "df": float("nan"), "factor95": np.full(2, np.nan),
                     "seeds": np.array([o.Seed] + seeds, dtype=float)}
        rel: dict = {}
        ci = []
        for q, name in enumerate(NAMES):
            x = V[:, q, j].copy()
            rep[name] = x
            rel[name], c, df, f95 = relative_sd(x)
            ci.append(c)
            if q == 0:
                rep["df"] = df
                rep["factor95"] = f95
        rep["relSD"] = rel
        rep["seconds"] = sec
        pg = meas["models"][m]["panelIntegration"]
        pg.se = rel["criterion"]
        pg.seInterval = ci[0]
        pg.seFixed = rel["criterionFixed"]
        pg.seFixedInterval = ci[1]
        pg.seMethod = "repetitions"
        pg.repetitions = rep
    if o.Verbose >= 2:
        print("Noise of the simulated panel criterion: %d repetitions of the evaluation, %.1f s" % (K, sec))
    return meas


def criterion_name(C, r: dict) -> str:
    """The criterion of a model of a result: 'd', 'a', 'c' or 's' (criterionName where the result has it, else that of the specification)."""
    return r.get("criterionName") or C.criterion


def _quantities(C, r: dict) -> list:
    """The values of NAMES from one model of ``measures``; the criterion is that of the model, also at the prior means."""
    fixed = r.get(criterion_name(C, r).upper() + "errorFixed")
    return [r["criterion"], np.nan if fixed is None else fixed, r["Derror"], r["DerrorFixed"], r["Aerror"], r["AerrorFixed"]]


def relative_sd(x) -> tuple:
    """(s, interval, df, factors): standard deviation of the values relative to their mean, with its 95% interval.

    The interval is that of the chi-square distribution of a variance
    estimate. NaN when a value is not finite: the others alone would
    understate the spread.
    """
    x = np.asarray(x, dtype=float)
    df = x.size - 1
    nan2 = np.full(2, np.nan)
    if not np.all(np.isfinite(x)) or df < 1 or np.mean(x) == 0:
        return float("nan"), nan2, df, nan2.copy()
    s = float(np.std(x, ddof=1) / abs(np.mean(x)))
    f95 = np.sqrt(df / (2 * gammaincinv(df / 2, np.array([0.975, 0.025]))))
    return s, s * f95, df, f95
