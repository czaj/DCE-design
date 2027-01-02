"""Simulated surveys. Port of dce_simulate.m.

N simulated respondents answer a design, a multinomial logit with the same
utility functions (or, with ``Estimate``, the mixed logit that generated the
choices) is estimated on their choices, and this is repeated R times.
Nothing is searched. Layout of the arrays (PLAN.md, section 4.1): regressors
``X[S, J, P]``, choice counts ``cnt[S, J]``, estimates ``est[R, P]``.

Random numbers: every replication has its own stream,
``rng.stream(Seed, rng.SIMULATE, 0, r)``, used in MATLAB's order (block by
block: the random coefficients in turn, then one uniform number per choice).
The numbers are not MATLAB's, so a run agrees with ``dce_simulate``
statistically. ``_MatlabStream`` is MATLAB's own stream for the uniform
numbers: with it a simulation whose respondents need no normal draws
(multinomial logit; uniform and triangular coefficients) reproduces
``dce_simulate`` choice for choice. The tests use it; ``simulate`` does not.

The estimator of the multinomial logit is ``_mnl_fit`` (MATLAB's Newton
iterations), that of the mixed logit ``mxl.mxlfit``. The draws of the latter
come from ``draws`` with the seed of the simulation: MATLAB's with
``DrawType = 'halton'``, other points of the same kind with Sobol draws.

Where the port differs from dce_simulate.m on purpose: an unknown option and a
seed that is no whole number are errors with an identifier (MATLAB: errors of
inputParser; a seed of 1.5 is taken), ``Parallel`` is accepted and the
replications run one after another (in MATLAB a pool changes nothing but the
time), and the estimates of every replication have one row per replication
(MATLAB: one column).
"""
from __future__ import annotations

import math
import time
from dataclasses import dataclass, field
from typing import Any, Callable, NamedTuple, Optional, Sequence

import numpy as np
import scipy.linalg

from . import rng
from ._matlab import MatlabMT, is_bool, is_number, make_unique_strings
from .betas import beta0, betas
from .compile import compile_spec
from .crit import logdet
from .draws import draws as make_draws
from .errors import DceError
from .info import rowinfo
from .measures import _fixed_copy, quant, rcond
from .mxl import Setup, mxlfit, mxlsetup
from .options import make_options
from .panel import panelinfo
from .regressors import X as _X
from .result import EVALUATION_OPTIONS
from .spec import read_spec

_OPTIONS = ("Respondents", "Replications", "Model", "Truth", "Cost", "Seed", "Data", "Estimate", "Draws", "StartValues", "Parallel",
            "Verbose")
_TINY = float(np.finfo(float).tiny)             # MATLAB's realmin


def simulate(result: Any, design: Any = None, **options: Any) -> dict:
    """Simulate the survey: can the coefficients and the WTP be estimated? (dce_simulate)

    ``simulate(result)`` or ``simulate(spec, design)`` lets N simulated
    respondents answer the design, estimates a multinomial logit on their
    choices (or, with Estimate, the mixed logit that generated them) and
    repeats this R times. It answers the questions a design is
    made for: are the coefficients recovered, how precise are they and the
    willingness to pay with this many respondents, and how often would each
    coefficient be significant. Nothing is searched.

    result  a result of ``design`` or ``evaluate``; or
    spec    a dict, a .json file or an Ngene .ngs script, with
    design  as in ``evaluate`` (matrix, table with a Block column, file).

    Options (keywords with MATLAB's names; as there, case does not matter and
    a unique beginning is enough; an unknown name is ``dce:options:unknown``):
      Respondents   N per replication. Default: the number the design needs
                    for an expected t of 1.96 on nonzero criterion terms
                    (maximum across reported models, bounded to 100..100000,
                    at least one per block). One block per respondent except
                    for rppanel with panelUnit='design'.
      Replications  R, default 300.
      Model         which model of the specification generates the choices
                    (name, or number counted from 1), default the first. A
                    cross-sectional mixed logit draws new coefficients for
                    every choice, a panel mixed logit one set per respondent.
      Truth         a second specification (a dict or a file) with the same models whose priors
                    are the "true" values. The choices then come from it,
                    while the design stays the one made for spec: this shows
                    what happens when the priors were wrong.
      Cost          name of the cost coefficient. With it, the willingness to
                    pay for every other attribute coefficient, -b/b_cost, is
                    reported with its simulated distribution.
      Seed          default 1 (a whole number, not negative).
      Data          True: out['data'] holds the choices of the first
                    replication in long format (Respondent, Block, Task,
                    Alternative, Chosen and the attributes), for estimation
                    in other software.
      Estimate      which model is estimated on the simulated choices:
                    'mnl' the multinomial logit (default); 'mxl' the mixed
                    logit that generated them (a model of type rp or rppanel),
                    by maximum simulated likelihood; 'auto' 'mxl' for a mixed
                    logit, otherwise 'mnl'.
      Draws         with 'mxl': quasi-random draws of the random coefficients
                    per respondent (rp: per choice). Default: 500 for every
                    random coefficient, at least 1000. They are fixed by Seed
                    and are the same in every iteration and replication.
      StartValues   with 'mxl': 'truth' (default) starts the search at the
                    true values, 'mnl' at the multinomial logit estimates of
                    the same choices with spreads of half the coefficients. A
                    replication in which the multinomial logit cannot be
                    estimated still starts at the true values, and so does a
                    lognormal coefficient whose estimate has the wrong sign.
      Parallel      accepted ('auto', True or False); the replications run
                    one after another.
      Verbose       1 (default) prints the tables; 0 is silent.

    Returns a dict with the fields of the MATLAB struct, in its order:
    model, respondents, respondentsPerBlock, replications, converged (share),
    successfulFits, seed, parameters, wtp, costNotNegative (only with Cost),
    notes, data, estimated ('mnl' or 'mxl'), estimation (only with 'mxl').
      parameters  table (dict of columns): Parameter, Truth, MeanEstimate,
                  BiasPct, EmpiricalSD, MeanSE, PredictedSE (from the
                  information matrix of the design at the true values), Power
                  (share of replications with |t| > 1.96) and Coverage of the
                  95% interval.
      wtp         table (with Cost, otherwise {}): Parameter, Truth, Median,
                  Q05, Q95 of the estimates, HalfRangePct (their relative
                  precision).
      data        None, or with Data the long table of the first replication.

    Estimate='mnl'. Power, coverage and ratios use converged fits.
    With mixed choices, Truth is a reference point (median for lognormal).
    Rejection rates describe the fitted MNL; coverage, relative bias and
    predicted SE for the underlying mixed parameters are unavailable.
    Cost requires a linear marginal price. Ratios are per regressor unit.
    Effects coding and interactions require explicit contrasts and are
    outside this shortcut. These quantiles describe fitted ratios across
    surveys, not the distribution of individual WTP.

    Estimate='mxl'. The rows of ``parameters`` are the parameters of the mixed
    logit: the means, then the spreads sd(.) of the random coefficients in
    absolute value (for a lognormal coefficient the mean and the spread of the
    underlying normal). With Truth it is the mixed logit of that
    specification. MeanSE comes from the inverse of the observed Hessian at
    the estimates, PredictedSE from the information matrix of the same model
    at the true values, as ``evaluate`` computes it with the integration
    settings of the result, for the respondents of this simulation. A
    replication counts as estimated only if a maximum of the simulated
    likelihood was found. ``estimation`` holds method, draws, drawSets,
    drawType, startValues, parallelWorkers, seconds, evaluations (of the
    likelihood per replication), effectiveDraws (mean per respondent),
    failures (why replications were not estimated), spreadAtZero (table: the
    share of estimated replications in which each spread came out at zero),
    predictedFrom, and estimates and standardErrors, [replications,
    parameters]. With Cost (the cost coefficient must not be random) ``wtp``
    holds minus the ratio of the median of every other coefficient to the cost
    coefficient.

    The simulated choices are not those of MATLAB for the same seed; the
    results agree statistically. Raises ``dce:simulate:*``.
    """
    return _simulate(result, design, options, None)


# ============================================================================ random numbers
class _Stream:
    """The random numbers of one call: a stream of its own for every replication."""

    def __init__(self, seed: int) -> None:
        self.seed = seed
        self.gen: Optional[np.random.Generator] = None

    def replication(self, r: int) -> None:
        self.gen = rng.stream(self.seed, rng.SIMULATE, 0, r)

    def rand(self, n: int) -> np.ndarray:
        return self.gen.random(n)

    def randn(self, n: int) -> np.ndarray:
        return self.gen.standard_normal(n)


class _MatlabStream:
    """MATLAB's stream of dce_simulate: ``RandStream('mt19937ar', 'Seed', seed)``, one for the whole call.

    ``rand`` gives MATLAB's numbers (``_matlab.MatlabMT``). ``randn`` cannot be
    reproduced, and after a call of ``randn`` MATLAB's ``rand`` cannot be
    either: respondents with normal or lognormal coefficients need the
    package's own stream.
    """

    def __init__(self, seed: int) -> None:
        self._mt = MatlabMT(seed)

    def replication(self, r: int) -> None:
        pass

    def rand(self, n: int) -> np.ndarray:
        return self._mt.rand(n)

    def randn(self, n: int) -> np.ndarray:
        raise NotImplementedError("MATLAB's randn is not reproduced: normal and lognormal coefficients need the package's own stream.")


# ============================================================================ the estimator
class Fit(NamedTuple):
    """What an estimator returns for one replication."""

    b: np.ndarray               # [P] estimates (where the iterations stopped, if the fit failed)
    V: np.ndarray               # [P, P] covariance, NaN if the fit failed before the end
    ok: bool                    # the replication counts
    iterations: int             # Newton steps taken (or tried)
    loglik: float               # log-likelihood at b
    status: str                 # 'converged', 'refused' (converged, but outside the bounds or without a covariance),
                                # 'singular', 'linesearch', 'iterations'
    halvings: int = 0           # step halvings in all


def _probs(X: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Choice probabilities [S, J]."""
    V = X @ b
    V = V - V.max(axis=1, keepdims=True)
    p = np.exp(V)
    return p / p.sum(axis=1, keepdims=True)


def _derivatives(X: np.ndarray, p: np.ndarray, cnt: np.ndarray, n_task: np.ndarray):
    """Gradient of the log-likelihood [P] and minus its Hessian [P, P]."""
    xbar = np.einsum("sjp,sj->sp", X, p)
    g = np.einsum("sjp,sj->p", X, cnt - n_task[:, None] * p)
    Z = (X - xbar[:, None, :]) * np.sqrt(p * n_task[:, None])[:, :, None]
    Z = Z.reshape(-1, X.shape[2])
    return g, Z.T @ Z


def _loglik(X: np.ndarray, b: np.ndarray, cnt: np.ndarray) -> float:
    # fmax, as MATLAB's max, takes realmin where a probability is NaN
    return float(np.sum(cnt * np.log(np.fmax(_probs(X, b), _TINY))))


def _solve(H: np.ndarray, g: np.ndarray) -> np.ndarray:
    """``H \\ g``: MATLAB takes the Cholesky factor of a symmetric positive definite matrix."""
    try:
        return scipy.linalg.cho_solve(scipy.linalg.cho_factor(H, check_finite=False), g, check_finite=False)
    except (np.linalg.LinAlgError, ValueError):
        return np.linalg.solve(H, g)


def _singular(H: np.ndarray) -> bool:
    return bool(not np.all(np.isfinite(H)) or rcond(H) < 1e-13)


def _mnl_fit(X: np.ndarray, cnt: np.ndarray, n_task: np.ndarray, start: np.ndarray) -> Fit:
    """Maximum likelihood of the multinomial logit by Newton steps with step halving (mnl in dce_simulate.m).

    X [S, J, P] regressors, cnt [S, J] choice counts, n_task [S] respondents
    who answered every task, start [P]. The fit starts at the true values and
    is refused when a coefficient leaves 1e3 * (1 + |start|).
    """
    start = np.asarray(start, dtype=float)
    b = start.copy()
    P = b.size
    V = np.full((P, P), np.nan)
    nh = 0
    with np.errstate(all="ignore"):
        ll = _loglik(X, b, cnt)
        for it in range(1, 61):
            g, H = _derivatives(X, _probs(X, b), cnt, n_task)
            if _singular(H):
                return Fit(b, V, False, it, ll, "singular", nh)
            step = _solve(H, g)
            accepted = False
            t = 1.0
            for _ in range(25):
                bn = b + t * step
                ln = _loglik(X, bn, cnt)
                if math.isfinite(ln) and ln >= ll - 1e-12 * (1 + abs(ll)):
                    accepted = True
                    break
                t = t / 2
                nh += 1
            if not accepted:
                return Fit(b, V, False, it, ll, "linesearch", nh)
            # In separation the decrement vanishes but the Newton step persists.
            done = bool(abs(g @ step) < 1e-8 and np.all(np.abs(step) <= 1e-6 * (1 + np.abs(b))))
            b = bn
            ll = ln
            if done:
                ok = bool(np.all(np.abs(b) < 1e3 * (1 + np.abs(start))))
                _, H = _derivatives(X, _probs(X, b), cnt, n_task)
                if _singular(H):
                    return Fit(b, V, False, it, ll, "singular", nh)
                V = np.linalg.inv(H)
                ok = bool(ok and np.all(np.isfinite(V)) and np.all(np.diag(V) > 0))
                return Fit(b, V, ok, it, ll, "converged" if ok else "refused", nh)
    return Fit(b, V, False, 60, ll, "iterations", nh)


def _mnl_start(Mt, X: np.ndarray, cnt: np.ndarray, n_task: np.ndarray, truth: np.ndarray) -> np.ndarray:
    """Starting values from the multinomial logit of the same choices (mnlStart in dce_simulate.m).

    Its coefficients as the means (for a lognormal coefficient the logarithm,
    if the sign fits) and half their size as the spreads. Where the
    multinomial logit cannot be estimated, the true values.
    """
    f = _mnl_fit(X, cnt, n_task, truth)
    if not f.ok:
        return np.concatenate([Mt.b0, Mt.s0[Mt.ridx]])
    mu = f.b.copy()
    sg = np.zeros(Mt.Pr)
    for i, p in enumerate(Mt.ridx):
        if Mt.rdist[p] == 2:
            v = Mt.rsign[p] * f.b[p]
            mu[p] = math.log(v) if v > 0 else Mt.b0[p]
            sg[i] = 0.5
        else:
            sg[i] = max(0.5 * abs(f.b[p]), 0.1 / Mt.xs[p])
    return np.concatenate([mu, sg])


def _predicted_mixed(C, m: int, X: np.ndarray, blocks: np.ndarray, n_per: np.ndarray, n_task: np.ndarray, o, draws=None) -> tuple:
    """Standard errors that the information matrix of the mixed logit promises at the true values (predictedMixed).

    The information is the one of ``evaluate`` (at the prior means, with the
    same draws), added up with the number of respondents of every block, which
    need not be equal. Returns (standard errors [Pt], text on the integration).
    draws: for tests, the ``Draws`` of the model in place of the package's.
    """
    Cf = _fixed_copy(C)
    Mt = Cf.model[m]
    if draws is None:
        n_is = o.EvalPanelDraws * (o.PanelIntegration == "importance")
        draws = make_draws(Cf, 1, o.EvalRandomDraws, o.Seed + 1, o.DrawType, o.EvalPanelRespondents, n_is)[0][m]
    draws.fill = True
    xs = np.asarray(Mt.xs, dtype=float)
    if Mt.type == "rp":
        info = np.einsum("s,spq->pq", n_task, rowinfo(Mt, X, draws)[:, 0])
        how = "%d draws per choice" % o.EvalRandomDraws
    else:
        info = np.zeros((Mt.Pt, Mt.Pt))
        pooled = np.zeros((Mt.Pt, Mt.Pt))
        used = []
        corrected = False
        for b, n in enumerate(n_per):
            Ib, method, dg = panelinfo(Mt, X[blocks == b + 1], draws, 0, o.PanelExactMax)
            info += n * Ib
            used.append(method)
            if dg is not None:
                pooled += n * dg["pooled"]
                corrected = True
        # as in designinfo: the noise-corrected estimate is a difference and can fail to be positive definite
        if corrected and not np.isfinite(logdet(info, xs)) and np.isfinite(logdet(pooled, xs)):
            info = pooled
        if all(u == "exact" for u in used):
            how = "all choice sequences of a block"
        else:
            how = "%d simulated respondents" % np.shape(draws.etaSim)[0]
    pred = np.full(Mt.Pt, np.nan)
    if np.isfinite(logdet(info, xs)):
        if rcond(info) > np.finfo(float).eps:
            Om = np.linalg.inv(info)
        else:
            unit = np.outer(xs, xs)
            Om = np.linalg.inv(info / unit) / unit
        pred = np.sqrt(np.maximum(np.diag(Om), 0))
    return pred, how


# ============================================================================ the choices
def _draws(Mt, n: int, src) -> np.ndarray:
    """Standardised random coefficients [n, Pr] (draws in dce_simulate.m)."""
    eta = np.zeros((n, Mt.Pr))
    for i, p in enumerate(Mt.ridx):
        d = int(Mt.rdist[p])
        if d in (1, 2):
            eta[:, i] = src.randn(n)
        elif d == 3:
            eta[:, i] = 2 * np.asarray(src.rand(n)) - 1
        elif d == 4:
            first = np.asarray(src.rand(n))
            eta[:, i] = first - np.asarray(src.rand(n))
    return eta


def _simulate_choices(Mt, X: np.ndarray, blocks: np.ndarray, n_per: np.ndarray, src, keep: bool):
    """Choice counts of every task [S, J] and, with keep, the choices themselves (simulate in dce_simulate.m).

    blocks [S]: the block of every task (1-based labels); n_per [B]: the
    respondents of every block. chosen: per block an array [n, T] with the
    alternative (0-based) that each respondent chose in each task of the block.
    """
    S, J, P = X.shape
    cnt = np.zeros((S, J))
    chosen = []
    b0 = beta0(Mt)
    for b in range(len(n_per)):
        rows = np.flatnonzero(blocks == b + 1)
        n = int(n_per[b])
        T = rows.size
        Xr = X[rows]
        if Mt.type == "mnl":
            V = (Xr @ b0)[None, :, :]                               # the same for every respondent
        elif Mt.type == "rppanel":
            eta = _draws(Mt, n, src)                                # one set of coefficients per respondent
            V = np.einsum("tjp,ip->itj", Xr, betas(Mt, Mt.b0, Mt.s0[Mt.ridx], eta)[0])
        else:
            eta = _draws(Mt, n * T, src)                            # respondents in turn, tasks within them
            V = np.einsum("tjp,itp->itj", Xr, betas(Mt, Mt.b0, Mt.s0[Mt.ridx], eta)[0].reshape(n, T, P))
        V = V - V.max(axis=2, keepdims=True)
        pr = np.exp(V)
        pr = np.cumsum(pr / pr.sum(axis=2, keepdims=True), axis=2)
        u = np.asarray(src.rand(n * T)).reshape(n, T)
        y = (u[:, :, None] > pr[:, :, :J - 1]).sum(axis=2)         # [n, T], 0-based alternative
        cnt[rows] = np.bincount((y + J * np.arange(T)).ravel(), minlength=J * T).reshape(T, J)
        if keep:
            chosen.append(y)
    return cnt, chosen


def _long_data(C, result: dict, chosen: list, n_per: np.ndarray, groups: np.ndarray) -> dict:
    """One simulated data set in long format (longData in dce_simulate.m): a table as a dict of columns.

    Rows by block, respondent, task and alternative. chosen: per block [n, T]
    (0-based alternatives); groups: the block of every task as the respondents
    got them, while the column Block keeps the labels of the result.
    """
    S = int(result["rows"])
    alts = list(result["alternatives"])
    J = len(alts)
    att = list(C.attrNames)
    lev = np.asarray(result["levels"])
    L = np.full((S, J, len(att)), np.nan)                           # the value of every attribute in every task and alternative
    for j in range(J):
        for a, name in enumerate(att):
            if C.scenCol[a] >= 0:
                L[:, j, a] = C.LV[C.scenCol[a]][lev[:, C.scenCol[a]]]
            elif C.colIndex[j, a] >= 0:
                k = C.colIndex[j, a]
                L[:, j, a] = C.LV[k][lev[:, k]]
            elif alts[j] in C.fixed and name in C.fixed[alts[j]]:
                L[:, j, a] = C.fixed[alts[j]][name]
    att_var = make_unique_strings(att, ["Respondent", "Block", "Task", "Alternative", "Chosen"])
    labels = np.asarray(result["blocks"]).ravel()
    cols: dict = {k: [] for k in ["Respondent", "Block", "Task", "Alternative", "Chosen"] + att_var}
    id0 = 0
    for b in range(len(n_per)):
        rows = np.flatnonzero(groups == b + 1)
        T = rows.size
        n = int(n_per[b])
        y = chosen[b]                                               # [n, T]
        task = np.tile(np.repeat(rows, J), n)
        alt = np.tile(np.arange(J), T * n)
        cols["Respondent"].append(np.repeat(id0 + np.arange(1, n + 1), T * J))
        cols["Block"].append(labels[task])
        cols["Task"].append(task + 1)
        cols["Alternative"].append(alt)
        cols["Chosen"].append((np.repeat(y.ravel(), J) == alt).astype(float))
        for a, name in enumerate(att_var):
            cols[name].append(L[task, alt, a])
        id0 += n
    out = {k: np.concatenate(v) if v else np.zeros(0) for k, v in cols.items()}
    out["Alternative"] = [alts[j] for j in out["Alternative"].astype(int)]
    return out


# ============================================================================ helpers
def _is_empty(v: Any) -> bool:
    """MATLAB's isempty for an option value (a struct, here a dict, is never empty)."""
    return v is None or (isinstance(v, (str, list, tuple)) and len(v) == 0) or (isinstance(v, np.ndarray) and v.size == 0)


def _one(v: Any) -> Any:
    """A list or array with one element is that element, as in MATLAB."""
    if isinstance(v, (list, tuple, np.ndarray)) and np.size(v) == 1:
        return np.asarray(v).ravel()[0]
    return v


def _whole(v: Any, least: float) -> bool:
    return bool(is_number(v) and math.isfinite(v) and v >= least and v == round(v))


def _fixed(x: float, digits: int) -> str:
    """``sprintf('%.<digits>f', x)`` as MATLAB prints it.

    MATLAB R2026b rounds as Python does (the exact binary value to the nearest
    decimal, a tie to the even digit: 0.5 is '0', 2.5 is '2', 0.25 is '0.2');
    the probes in tests/reference/sim/INDEX.json hold MATLAB's answers.
    """
    if not math.isfinite(x):
        return "NaN" if math.isnan(x) else ("Inf" if x > 0 else "-Inf")
    return "%.*f" % (digits, x)


def _mean(a: np.ndarray) -> np.ndarray:
    """Mean over the replications [n, P] -> [P]; NaN when there are none (MATLAB's mean of nothing)."""
    a = np.asarray(a, dtype=float)
    return a.mean(axis=0) if a.shape[0] else np.full(a.shape[1], np.nan)


def _options(given: dict) -> dict:
    """The options with their defaults; names without regard to case, unique beginnings accepted (inputParser)."""
    q = {"Respondents": None, "Replications": 300, "Model": 1, "Truth": None, "Cost": "", "Seed": 1, "Data": False, "Estimate": "mnl",
         "Draws": None, "StartValues": "", "Parallel": "auto", "Verbose": 1}
    for name, value in given.items():
        low = str(name).lower()
        hit = [n for n in _OPTIONS if n.lower() == low] or [n for n in _OPTIONS if low and n.lower().startswith(low)]
        if len(hit) != 1:
            raise DceError("options:unknown", "Unknown option '%s'. Options: %s.", name, ", ".join(_OPTIONS))
        q[hit[0]] = value
    q["Estimate"] = _text_value(q["Estimate"], "Estimate", ("mnl", "mxl", "auto"), "estimate")
    start_given = not _is_empty(q["StartValues"])
    q["StartValues"] = _text_value(q["StartValues"] if start_given else "truth", "StartValues", ("truth", "mnl"), "start")
    given_draws = not _is_empty(q["Draws"])
    if q["Estimate"] == "mnl" and (given_draws or start_given):
        raise DceError("simulate:estimate", "Options Draws and StartValues belong to the estimation of the mixed logit. "
                       "Add 'Estimate', 'mxl' (or 'auto'), or leave them out.")
    if given_draws:
        q["Draws"] = _one(q["Draws"])
        if not _whole(q["Draws"], 16):
            raise DceError("simulate:draws", "Option Draws must be a whole number of at least 16.")
    par = _one(q["Parallel"])
    if not ((isinstance(par, str) and par.lower() in ("auto", "on", "off")) or is_bool(par) or is_number(par)):
        raise DceError("simulate:parallel", "Option Parallel must be 'auto', true or false.")
    return q


def _text_value(v: Any, name: str, allowed: Sequence[str], ident: str) -> str:
    """An option whose value is one of a few words (textValue in dce_simulate.m)."""
    v = _one(v)
    if not isinstance(v, str) or v.lower() not in allowed:
        raise DceError("simulate:" + ident, "Option %s must be %s or '%s'.", name, ", ".join("'%s'" % a for a in allowed[:-1]), allowed[-1])
    return str(v).lower()


def _model_index(C, which: Any) -> int:
    """The model that generates the choices, 0-based (modelIndex in dce_simulate.m; a number counts from 1)."""
    if isinstance(which, str):
        names = [Mm.name for Mm in C.model]
        hit = [k for k, nm in enumerate(names) if nm == which]
        if len(hit) > 1:
            raise DceError("simulate:model", "The specification has %d models called '%s' (models %s). Give Model the number of the one "
                           "that is meant.", len(hit), which, ", ".join("%d" % (k + 1) for k in hit))
        if not hit:
            raise DceError("simulate:model", "Model '%s' is not in the specification (%s).", which, ", ".join(names))
        return hit[0]
    which = _one(which)
    if not (is_number(which) and 1 <= which <= C.M and which == round(which)):
        raise DceError("simulate:model", "Option Model must be the name or the number (1 to %d) of a model.", C.M)
    return int(which) - 1


def _for_design(spec: Any, S: int, B: int) -> dict:
    """A specification prepared for an existing design of S rows in B blocks."""
    s = read_spec(spec)
    s["rows"] = S
    s["balance"] = "none"
    s.pop("frequency", None)
    if B > 1:
        s["blocks"] = B
    else:
        s.pop("blocks", None)
    return s


def _same_levels(a: list, b: list) -> bool:
    return len(a) == len(b) and all(np.array_equal(np.asarray(x), np.asarray(y)) for x, y in zip(a, b))


def _table_text(t: dict) -> str:
    """A table (dict of columns) as plain text, for the printed summary."""
    names = list(t)
    n = len(t[names[0]]) if names else 0
    cells = [[str(t[k][i]) if isinstance(t[k][i], str) else "%.5g" % t[k][i] for k in names] for i in range(n)]
    width = [max([len(k)] + [len(row[c]) for row in cells]) for c, k in enumerate(names)]
    lines = ["    " + "    ".join(k.ljust(w) if c == 0 else k.rjust(w) for c, (k, w) in enumerate(zip(names, width)))]
    for row in cells:
        lines.append("    " + "    ".join(v.ljust(w) if c == 0 else v.rjust(w) for c, (v, w) in enumerate(zip(row, width))))
    return "\n".join(lines)


# ============================================================================ the simulation
@dataclass
class _Setup:
    """What a call needs before the first replication (dce_simulate.m, lines 60 to 185)."""

    result: dict
    C: Any                      # the compiled specification of the design
    Mm: Any                     # the model that is estimated (the design's)
    Mt: Any                     # the model that generates the choices (the same, or that of Truth)
    X: np.ndarray               # [S, J, P] regressors of the design
    blocks: np.ndarray          # [S] the block of every task as the respondents get them (all 1 when they answer every row)
    N: int
    R: int
    seed: Any
    n_per: np.ndarray           # [B] respondents of every block
    n_task: np.ndarray          # [S] respondents who answer every task
    truth: np.ndarray           # [P] the true coefficients (a lognormal one at its median)
    mixed: bool
    ic: int                     # the cost coefficient, -1 = none
    is_const: np.ndarray        # [P] bool
    notes: list
    data: bool
    verbose: Any
    m: int = 0                  # the number of the model (0-based)
    Cg: Any = None              # the compiled specification of Mt (that of the design, or of Truth)
    est_mxl: bool = False       # the mixed logit Mt is estimated, not the multinomial logit
    n_draws: int = 0            # draws of the simulated likelihood
    start: str = "truth"        # its starting values: 'truth' or 'mnl'


@dataclass
class _Mixed:
    """What the estimation of the mixed logit gave besides the estimates, for ``_summarise``."""

    K: Setup                    # draws and sets of the simulated likelihood
    draw_type: str
    pred: np.ndarray            # [Pt] predicted standard errors
    pred_how: str
    fits: list = field(default_factory=list)    # one MxlFit per replication
    seconds: float = 0.0


def _prepare(result: Any, design: Any, options: dict) -> _Setup:
    """Read the arguments, check them in MATLAB's order and set up the simulation."""
    if isinstance(result, dict) and "design" in result and "spec" in result:
        if design is not None:
            # MATLAB takes a second argument after a result as the name of an option
            raise DceError("options:type", "Options must be name-value pairs.")
        q = _options(options)
    else:
        spec = read_spec(result)
        q = _options(options)
        from .evaluate import evaluate

        result = evaluate(spec, design, Verbose=0, EvalNoiseReps=0, MxlCheck="off")     # neither the noise of a panel criterion nor the check of a mixed logit is used here
    blocks = np.asarray(result["blocks"]).astype(np.int64).ravel()
    S = int(result["rows"])
    B = int(blocks.max())
    sizes = np.bincount(blocks, minlength=B + 1)[1:]
    C = compile_spec(_for_design(result["spec"], S, B), True, sizes)
    D = np.asarray(result["levels"])
    m = _model_index(C, q["Model"])
    Mm = C.model[m]
    Mt = Mm
    Cg = C
    if not _is_empty(q["Truth"]):
        Ct = compile_spec(_for_design(q["Truth"], S, B), True, sizes)
        if (len(Ct.model) <= m or list(Ct.model[m].parNames) != list(Mm.parNames) or list(Ct.colName) != list(C.colName)
                or list(Ct.altNames) != list(C.altNames) or not _same_levels(Ct.LV, C.LV) or Ct.fixed != C.fixed
                or Ct.base != C.base or Ct.panelUnit != C.panelUnit or Ct.model[m].type != Mm.type
                or not np.array_equal(_X(Ct.model[m], D), _X(Mm, D))):
            raise DceError("simulate:truth", "The specification in 'Truth' must have the same alternatives, attributes and coefficients "
                           "as the design's (model %d: %s).", m + 1, ", ".join(Mm.parNames))
        Mt = Ct.model[m]
        Cg = Ct
    if (Mm.exMode == "known" and np.any(~Mm.eff[:Mm.P])) or (Mt.exMode == "known" and np.any(~Mt.eff[:Mt.P])):
        raise DceError("simulate:known", "Fitting with known coefficients requires a constrained estimator.")
    mixed = Mt.type != "mnl"
    est_mxl = q["Estimate"] == "mxl" or (q["Estimate"] == "auto" and mixed)
    if est_mxl and not mixed:
        raise DceError("simulate:estimate", "Estimate = 'mxl' needs a model of type rp or rppanel, and model %s is a multinomial logit. "
                       "Use 'auto' or 'mnl', or choose another model with option Model.", Mt.name)
    # the integration error grows with the number of random coefficients
    n_draws = max(1000, 500 * Mt.Pr) if _is_empty(q["Draws"]) else int(q["Draws"])
    if Mt.type == "rppanel" and C.panelUnit == "design":
        blocks = np.ones_like(blocks)               # every respondent answers every row
        B = 1
    sample = result.get("sampleSize") or []
    if isinstance(sample, dict):
        sample = [sample]
    needed = np.array([np.nan if s.get("respondents") is None else s["respondents"] for s in sample], dtype=float)
    given_n = not _is_empty(q["Respondents"])
    N = _one(q["Respondents"])
    if not given_n:
        N = max(100, B)
        if needed.size:
            N = float(np.fmax(N, np.fmin(np.fmax.reduce(needed), 1e5)))
    if not _whole(N, B):
        raise DceError("simulate:respondents", "Option Respondents must be a whole number of at least one respondent per block (%d).", B)
    N = int(N)
    R = _one(q["Replications"])
    if not _whole(R, 2):
        raise DceError("simulate:replications", "Option Replications must be a whole number of at least 2.")
    R = int(R)
    n_per = N // B + (np.arange(1, B + 1) <= N % B)
    truth = beta0(Mt)
    notes = []
    if mixed and not est_mxl:
        notes.append("The choices come from the %s model %s (random coefficients drawn %s); the estimated model is the multinomial logit with "
                     "the same utility functions. Truth is then a reference point (the median for a lognormal coefficient), power is the "
                     "rejection rate of the multinomial logit, and bias, coverage and predicted standard errors for the parameters of the "
                     "mixed logit are not reported. out.data (option Data) lets you estimate the mixed logit itself."
                     % (Mt.type, Mt.name, "once per respondent" if Mt.type == "rppanel" else "for every choice"))
    if not given_n and np.any(needed > 1e5):
        notes.append("The automatic respondent count was capped at 100000. Set Respondents explicitly to increase it.")
    ic = -1
    if not _is_empty(q["Cost"]):
        cost = str(q["Cost"])
        if cost not in Mm.parNames:
            raise DceError("simulate:cost", "Option Cost names '%s', which is not a coefficient of model %s (%s).", cost, Mm.name,
                           ", ".join(Mm.parNames))
        ic = list(Mm.parNames).index(cost)
    is_const = np.array([nm in Mm.constantNames for nm in Mm.parBase], dtype=bool)     # the constants of this model only
    if ic >= 0:
        rc = next(g for g in Mm.reg if np.any(np.asarray(g.idx) == ic))
        tc = np.flatnonzero((Mm.tPar == ic) & (Mm.tNF == 1))
        if (is_const[ic] or rc.coding != "linear" or tc.size == 0 or np.any(Mm.tNF[Mm.tPar == ic] > 1)
                or len({C.colAttr[k] for k in Mm.tCol[tc, 0]}) != 1 or np.any(Mm.tConst[tc] != 1) or truth[ic] >= 0):
            raise DceError("simulate:cost", "Option Cost must name the linear coefficient of one cost attribute that is negative at the true "
                           "values and is not part of an interaction; %s is not. A willingness to pay from another specification needs its "
                           "own contrast.", Mm.parNames[ic])
        if est_mxl and Mt.rdist[ic] > 0:
            raise DceError("simulate:cost", "With Estimate = 'mxl' the cost coefficient must not be random: the ratio of two random "
                           "coefficients has no simple mean or median, so the ratio of their parameters is not a willingness to pay. %s is "
                           "random in model %s. Leave Cost out, or use a model with a fixed cost coefficient.", Mm.parNames[ic], Mt.name)
        if est_mxl:
            notes.append("WTP here is minus the ratio of the median of a coefficient to the cost coefficient, per unit of its regressor (for "
                         "a dummy coded level: against the base level). It is the median willingness to pay in the population and, for a "
                         "normal, uniform or triangular coefficient, also the mean. The quantiles describe these estimates across simulated "
                         "surveys, not the distribution of individual WTP.")
        else:
            notes.append("WTP here is minus the ratio of a coefficient to the cost coefficient, per unit of its regressor (for a dummy coded "
                         "level: against the base level). The quantiles describe the estimates across simulated surveys, not the distribution "
                         "of individual WTP.")
        multi = any(np.unique(Mm.tPar[Mm.tAlt == j]).size < np.count_nonzero(Mm.tAlt == j) for j in range(Mm.J))
        if np.any(Mm.tNF > 1) or multi or any(g.coding == "effects" for g in Mm.reg):
            notes.append("The model has interactions, effects coding or a coefficient in several terms. The ratio of an effects coded level "
                         "is relative to the mean of the levels; the ratio of a main effect is the WTP where the interacting variable is "
                         "zero; the ratio of an interaction term is the change of that WTP. If the cost attribute itself enters an "
                         "interaction with another coefficient, the cost coefficient is not the whole marginal utility of cost and the "
                         "ratios are not WTP.")
    return _Setup(result=result, C=C, Mm=Mm, Mt=Mt, X=_X(Mm, D), blocks=blocks, N=N, R=R, seed=_one(q["Seed"]), n_per=n_per,
                  n_task=n_per[blocks - 1].astype(float), truth=truth, mixed=mixed, ic=ic, is_const=is_const, notes=notes,
                  data=bool(q["Data"]), verbose=q["Verbose"], m=m, Cg=Cg, est_mxl=est_mxl, n_draws=n_draws, start=q["StartValues"])


def _evaluation_options(s: _Setup):
    """The options of the integration for the predicted standard errors of the mixed logit.

    Those of the result that was passed, also where they were options of the
    call that made it and are not in the specification (a result without
    ``evaluationOptions`` has them only after a search, in search.options;
    otherwise the defaults are used), and its seed.
    """
    o = make_options(_for_design(s.result["spec"], int(s.result["rows"]), int(np.max(s.result["blocks"]))))
    used = s.result.get("evaluationOptions")
    if not isinstance(used, dict):
        search = s.result.get("search")
        used = search.get("options") if isinstance(search, dict) else None
    for key in EVALUATION_OPTIONS:
        if isinstance(used, dict) and key in used:
            setattr(o, key, used[key])
    if not _is_empty(s.result.get("seed")):
        o.Seed = int(s.result["seed"])              # the draws behind the standard errors of the result
    return o


def _prepare_mixed(s: _Setup, eta: Optional[np.ndarray] = None, draws=None) -> _Mixed:
    """Draws of the simulated likelihood and predicted standard errors. eta, draws: for tests (``mxlsetup``, ``_predicted_mixed``)."""
    o = _evaluation_options(s)
    pred, how = _predicted_mixed(s.Cg, s.m, s.X, s.blocks, s.n_per, s.n_task, o, draws)
    K = mxlsetup(s.Cg, s.m, s.X, s.blocks, s.n_per, s.n_draws, s.seed, o.DrawType, eta=eta)
    return _Mixed(K=K, draw_type=o.DrawType, pred=pred, pred_how=how)


def _mxl_notes(s: _Setup, mx: _Mixed, okc: np.ndarray, E: np.ndarray, truth_v: np.ndarray) -> tuple:
    """What the estimation of the mixed logit did, in words and in numbers (mxlNotes in dce_simulate.m).

    Returns (the first note, the notes that follow those of the set-up, failures, spreadAtZero, effectiveDraws).
    """
    Mt, K = s.Mt, mx.K
    panel = Mt.type == "rppanel"
    if panel:
        kind = "panel mixed logit"
        per = "per respondent"
        if K.sets > 1:
            per = "per respondent, in %d sets that the respondents of a block take in turn" % K.sets
    else:
        kind = "cross-sectional mixed logit"
        per = "per choice"
    first = ("The choices come from the %s %s, and the same model was estimated in every replication by maximum simulated likelihood: %d "
             "quasi-random draws (%s) %s, the same in all replications; starting values: %s. The rows are the means and, as sd(.), the "
             "spreads of the random coefficients in absolute value%s. MeanSE comes from the inverse of the observed Hessian, PredictedSE from "
             "the information matrix of this model at the true values (%s) for the respondents of this simulation. The power of a spread is "
             "the share of replications in which its t-ratio exceeds 1.96; zero is the edge of the parameter space, where a t-ratio does not "
             "have its usual distribution, so read it as a guide."
             % (kind, Mt.name, K.draws, mx.draw_type, per,
                "the true values" if s.start == "truth" else "the multinomial logit of the same choices",
                "; for a lognormal coefficient they are the mean and the spread of the underlying normal" if np.any(Mt.rdist == 2) else "",
                mx.pred_how))
    notes = []

    # why replications were not estimated
    words = (("iterations", "no convergence within the iterations"), ("linesearch", "no step that improves the likelihood"),
             ("hessian", "a Hessian that is not positive definite"), ("diverged", "estimates that run away"),
             ("start", "no finite likelihood at the starting values"))
    failures = {k: sum(1 for f, ok in zip(mx.fits, okc) if f.reason == k and not ok) for k, _ in words}
    if not np.all(okc):
        notes.append("In %s%% of the replications the mixed logit could not be estimated: no maximum of the simulated likelihood was found "
                     "(%s). With few respondents the choices can hold too little on the spreads. Reported means, rates and quantiles "
                     "condition on the replications that were estimated."
                     % (_fixed(100 * float(np.mean(~okc)), 0), ", ".join("%d with %s" % (failures[k], w) for k, w in words if failures[k] > 0)))

    # spreads that came out at zero: below 1% of the value that moves utility by one at the largest level of the attribute
    isd = np.arange(Mt.P, Mt.Pt)
    at_zero = np.full(Mt.Pr, np.nan)
    if np.any(okc):
        at_zero = np.mean(E[:, isd] * np.asarray(Mt.xs)[isd] < 0.01, axis=0)
    spread = {"Parameter": [Mt.thNames[i] for i in isd], "Share": at_zero}
    hit = [i for i in range(Mt.Pr) if at_zero[i] > 0 and truth_v[isd[i]] > 0]
    if hit:
        notes.append("Spreads estimated at zero (share of the estimated replications; zero means below 0.01 in units of utility at the "
                     "largest level of the attribute): %s. The choices of %d respondents then show no heterogeneity in that coefficient "
                     "although it is there. These replications are kept: they are what such a survey can return, they pull the mean "
                     "estimate of the spread down, and a standard error at zero is not reliable."
                     % (", ".join("%s in %s%%" % (Mt.thNames[isd[i]], _fixed(100 * at_zero[i], 0)) for i in hit), s.N))

    # few effective draws: the simulated likelihood is then a poor approximation
    ess = np.array([f.ess for f, ok in zip(mx.fits, okc) if ok and not math.isnan(f.ess)])
    effective = float(np.mean(ess)) if ess.size else float("nan")
    if panel and math.isfinite(effective) and effective < 200:
        notes.append("On average only %s of the %d draws carry weight in the probability of a respondent's choices. With fewer than about "
                     "200 the estimates can differ from the exact maximum likelihood estimates by a noticeable part of a standard error: "
                     "repeat with more draws (option Draws) and compare." % (_fixed(effective, 0), K.draws))
    return first, notes, failures, spread, effective


def _summarise(s: _Setup, est: np.ndarray, se: np.ndarray, conv: np.ndarray, mx: Optional[_Mixed] = None) -> dict:
    """The output of a simulation from the estimates est [R, P], their standard errors se [R, P] and the flags conv [R].

    With mx the estimated model is the mixed logit: the columns are its Pt
    parameters, and mx holds what its estimation gave besides the estimates.
    """
    Mm, truth, N, ic = s.Mm, s.truth, s.N, s.ic
    P = Mm.P
    names, truth_v, n_par = list(Mm.parNames), truth, P
    surrogate = s.mixed and mx is None              # the multinomial logit on the choices of a mixed logit
    if mx is not None:
        names = list(s.Mt.thNames)
        truth_v = np.concatenate([s.Mt.b0, np.abs(s.Mt.s0[s.Mt.ridx])])
        n_par = s.Mt.Pt
        # either sign of a spread is the same model; the standard error is that of the estimate found
        est = np.concatenate([est[:, :P], np.abs(est[:, P:])], axis=1)
    with np.errstate(all="ignore"):
        if mx is None:
            # the precision the design promises at the true values (multinomial logit)
            _, Hs = _derivatives(s.X, _probs(s.X, truth), np.zeros(s.X.shape[:2]), s.n_task)
            pred = np.full(P, np.nan)
            if rcond(Hs) > 1e-14:
                pred = np.sqrt(np.diag(np.linalg.inv(Hs)))
        else:
            pred = mx.pred.copy()
        okc = conv & np.all(np.isfinite(est) & np.isfinite(se) & (se > 0), axis=1)
        E = est[okc]
        SEs = se[okc]
        n_ok = int(okc.sum())
        cover = _mean(np.abs(E - truth_v) <= 1.96 * SEs)
        if surrogate:
            cover[:] = np.nan                       # the multinomial logit does not estimate the means of the mixed logit
        out: dict = {}
        out["model"] = Mm.name
        out["respondents"] = N
        out["respondentsPerBlock"] = s.n_per.astype(np.int64)
        out["replications"] = s.R
        out["converged"] = float(np.mean(okc))
        out["successfulFits"] = n_ok
        out["seed"] = s.seed
        bias = 100 * (_mean(E) - truth_v) / np.abs(truth_v)
        bias[truth_v == 0] = np.nan
        if surrogate:
            bias[:] = np.nan
            pred[:] = np.nan
        sd = np.std(E, axis=0, ddof=1) if n_ok >= 2 else np.full(n_par, np.nan)
        out["parameters"] = {"Parameter": names, "Truth": truth_v.copy(), "MeanEstimate": _mean(E), "BiasPct": bias,
                             "EmpiricalSD": sd, "MeanSE": _mean(SEs), "PredictedSE": pred, "Power": _mean(np.abs(E / SEs) > 1.96),
                             "Coverage": cover}
        out["wtp"] = {}
        if ic >= 0:
            others = np.flatnonzero(~s.is_const & (np.arange(P) != ic))
            Em = E if mx is None else beta0(s.Mt, E[:, :P])         # mixed logit: the median coefficient of every replication
            W = -Em[:, others] / E[:, [ic]]
            wT = -truth[others] / truth[ic]
            q05 = np.zeros(others.size)
            q50 = np.zeros(others.size)
            q95 = np.zeros(others.size)
            for i in range(others.size):
                w = W[np.isfinite(W[:, i]), i]
                q05[i], q50[i], q95[i] = quant(w, 0.05), quant(w, 0.5), quant(w, 0.95)
            half = 100 * (q95 - q05) / 2 / np.abs(wT)
            half[wT == 0] = np.nan
            out["wtp"] = {"Parameter": [Mm.parNames[i] for i in others], "Truth": wT, "Median": q50, "Q05": q05, "Q95": q95,
                          "HalfRangePct": half}
            out["costNotNegative"] = float(np.mean(E[:, ic] >= 0)) if n_ok else float("nan")
    notes = list(s.notes)
    estimation = None
    if mx is not None:
        first, more, failures, spread, effective = _mxl_notes(s, mx, okc, E, truth_v)
        notes = [first] + notes + more
        est = np.where(okc[:, None], est, np.nan)
        se = np.where(okc[:, None], se, np.nan)
        estimation = {"method": "maximum simulated likelihood", "draws": mx.K.draws, "drawSets": mx.K.sets, "drawType": mx.draw_type,
                      "startValues": s.start, "parallelWorkers": 0, "seconds": mx.seconds,
                      "evaluations": float(np.mean([f.evaluations for f in mx.fits])), "effectiveDraws": effective, "failures": failures,
                      "spreadAtZero": spread, "predictedFrom": mx.pred_how,
                      "estimates": est, "standardErrors": se}               # one row per replication, NaN where it was not estimated
    elif out["converged"] < 1:
        notes.append("Reported rates and quantiles condition on successful fits. Check the convergence rate.")
        notes.append("In %s%% of the replications the multinomial logit could not be estimated (a coefficient not identified by the choices "
                     "of %d respondents, as a rule because an alternative or a level was hardly ever chosen)."
                     % (_fixed(100 * (1 - out["converged"]), 0), N))
    weak = (out["parameters"]["Power"] < 0.8) & (truth_v != 0)
    if np.any(weak) and not surrogate:
        notes.append("With %d respondents the power is below 80%% for %s." % (N, ", ".join(names[i] for i in np.flatnonzero(weak))))
    out["notes"] = notes
    out["data"] = None
    out["estimated"] = "mnl" if mx is None else "mxl"
    if estimation is not None:
        out["estimation"] = estimation
    return out


def _show(s: _Setup, out: dict) -> None:
    """What dce_simulate prints with Verbose >= 1; the tables are plain text, not MATLAB's layout."""
    per = " ".join("%d" % v for v in s.n_per)
    share = _fixed(100 * out["converged"], 0)
    if s.est_mxl:
        print('\nSimulation of design "%s": model %s (%s) estimated by maximum simulated likelihood with %d draws, %d respondents (%s per '
              'block), %d replications, %s%% estimated' % (s.result["name"], s.Mm.name, s.Mt.type, s.n_draws, s.N, per, s.R, share))
    else:
        print('\nSimulation of design "%s": model %s, %d respondents (%s per block), %d replications, %s%% estimated'
              % (s.result["name"], s.Mm.name, s.N, per, s.R, share))
    print(_table_text(out["parameters"]) + "\n")
    if s.ic >= 0:
        print("Willingness to pay, -b / %s (5%%, 50%% and 95%% of the estimates); cost coefficient not negative in %s%% of the replications:"
              % (s.Mm.parNames[s.ic], _fixed(100 * out["costNotNegative"], 1)))
        print(_table_text(out["wtp"]) + "\n")
    for note in out["notes"]:
        print("Note: %s" % note)


def _simulate(result: Any, design: Any, options: dict, stream: Any = None, estimator: Optional[Callable] = None,
              mixed: Optional[Callable] = None) -> dict:
    """``simulate`` with the random numbers of ``stream`` (default: the package's own, from Seed).

    estimator: in place of ``_mnl_fit`` (or of ``mxl.mxlfit`` when the mixed
    logit is estimated); mixed: in place of ``_prepare_mixed``. For tests.
    """
    s = _prepare(result, design, options)
    if stream is None:
        if not _whole(s.seed, 0):
            raise DceError("options:value", "Option Seed must be a non-negative integer.")
        s.seed = int(s.seed)
        stream = _Stream(s.seed)
    mx = None
    if s.est_mxl:
        fit = estimator or mxlfit
        mx = (mixed or _prepare_mixed)(s)
        th0 = np.concatenate([s.Mt.b0, s.Mt.s0[s.Mt.ridx]])
    else:
        fit = estimator or _mnl_fit
    panel = s.Mt.type == "rppanel"
    P = s.Mt.Pt if s.est_mxl else s.Mm.P
    est = np.full((s.R, P), np.nan)
    se = np.full((s.R, P), np.nan)
    conv = np.zeros(s.R, dtype=bool)
    data = None
    for r in range(s.R):
        stream.replication(r)
        keep = s.data and r == 0
        cnt, chosen = _simulate_choices(s.Mt, s.X, s.blocks, s.n_per, stream, keep or (s.est_mxl and panel))
        if keep:
            data = _long_data(s.C, s.result, chosen, s.n_per, s.blocks)
        if mx is not None:
            t0 = time.perf_counter()
            start = _mnl_start(s.Mt, s.X, cnt, s.n_task, s.truth) if s.start == "mnl" else th0
            f = fit(s.Mt, mx.K, chosen if panel else cnt, start)
            mx.fits.append(f)
            mx.seconds += time.perf_counter() - t0
        else:
            f = fit(s.X, cnt, s.n_task, s.truth)
        conv[r] = f.ok
        if f.ok:
            est[r] = f.b if mx is None else f.th
            se[r] = np.sqrt(np.maximum(np.diag(f.V), 0))
    out = _summarise(s, est, se, conv, mx)
    out["data"] = data
    if s.verbose >= 1:
        _show(s, out)
    return out
