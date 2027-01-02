"""Generate a design. Port of dce_design.m (work package M1-S4, with the Bayesian and several-model parts of M2-S5).

``design`` searches for the design that minimises the D-error (or A-, C- or S-error) of
the model(s) of a specification, subject to its constraints, assigns blocks,
evaluates the design and returns everything in one dict.

What is ported: the dispatch on ``spec['type']``; the starting design; the
default effort and the choice of the method with its reason; the search
(``search.multistart``) with every option; the scaling of several models by
single-model reference searches; the second optimisation on more prior draws
for Bayesian priors; the choice among the best candidates; blocking; the
search record, the notes and the advice.

A panel mixed logit ('rppanel') is searched through a surrogate
(``search.model.search_model``) and the best candidates go through one or two
more stages (work package M3-L2): ``_laplace_stage`` compares them on the
Laplace approximation with more draws, after exchanges within blocks
(``panelpolish``), and ``_panel_stage`` (option PanelPolish) works on the
panel criterion itself.

The same seed gives the same design, and for a multinomial logit with fixed
priors it is the design of MATLAB's dce_design for that seed (see
``search.multistart``); the blocks come from ``block`` and are as good as
MATLAB's, not the same. With a panel model the candidates are blocked before
they are compared, so its design is as good as MATLAB's and not the same one;
given MATLAB's blocks and draws the stages make MATLAB's exchanges.
"""
from __future__ import annotations

import copy
import dataclasses
import math
import os
import time
from typing import Any, List, Optional, Sequence

import numpy as np

from . import rng as _rng
from .betas import beta0
from .block import block, blocking_summary
from .compile import _scalar, compile_spec, is_empty
from .crit import crit
from .draws import draws
from .errors import DceError
from .evalnoise import evalnoise
from .evaluate import read_table
from .feasible import dups, rowok
from .identify import require_identified
from .info import designinfo, rowinfo
from .laplace import lapdesign
from .measures import measures
from .mxlcheck import mxlcheck
from .options import make_options
from .panelpolish import panelpolish
from .regressors import X as _X, lincols, to_levels, values
from .report import mat2str
from .result import make_result
from .search import multistart
from .search.candidates import candidate_pool
from .search.exhaustive import exhaustive_search
from .search.localsearch import SearchStats, local_search
from .search.model import search_model
from .search.precheck import precheck
from .spec import read_spec

# ---- the default effort (dce_design.m, lines 178 to 196); MATLAB 0.6.0
RESTARTS = 12               # random starts
RESTARTS_COSTLY = 4         # for costly problems (see default_effort)
KICKS = 960                 # perturb-and-reoptimise rounds of the best start: a multinomial logit with fixed priors (240 until 0.5.0)
KICKS_LAPLACE = 60          # with a panel model searched through its Laplace approximation
KICKS_DRAWS = 24            # with Bayesian priors or a cross-sectional mixed logit: every round is costly
COSTLY_PARAMETERS = 25      # a model with this many parameters, or
COSTLY_CELLS = 600          # rows times columns of this size, make a problem costly
#: Elements of the task informations above which a design is summed over its rows in pieces.
_SUM_ELEMENTS = 2e7


# ============================================================================= pieces of dce_design
def default_effort(C, Cs, DR: Sequence, o):
    """Fill ``o.Restarts``, ``o.PanelPolish`` and ``o.Kicks`` where they are None; returns o.

    Costly problems get fewer starts: prior or coefficient draws in the
    search (which includes every Laplace surrogate), a cross-sectional mixed
    logit, 25 parameters or more, or rows times columns of 600 or more.
    """
    w = np.asarray(C.w, dtype=float).ravel()
    act = [int(m) for m in np.flatnonzero(w > 0)]
    rp = any(Cs.model[m].type == "rp" for m in act)
    costly = (any(DR[m].R > 1 for m in act) or rp or max([Cs.model[m].Pt for m in act], default=0) >= COSTLY_PARAMETERS
              or C.S * C.K >= COSTLY_CELLS)
    if o.Restarts is None:
        o.Restarts = RESTARTS_COSTLY if costly else RESTARTS
    if o.PanelPolish is None:
        o.PanelPolish = 0 if o.PanelSurrogate == "laplace" else 3
    if o.Kicks is None:
        no_lap = [m for m in act if Cs.model[m].lap is None]
        if any(DR[m].R > 1 for m in no_lap) or rp:
            o.Kicks = KICKS_DRAWS
        elif len(no_lap) < len(act):
            o.Kicks = KICKS_LAPLACE
        else:
            o.Kicks = KICKS
    return o


def reference_kicks(kicks: int) -> int:
    """Rounds of the shorter searches that give the reference value of every model: a sixth (dce_design.m, line 208)."""
    return math.ceil(kicks / 6)


def reference_starts(restarts: int) -> int:
    """Starts of the reference search of one model: a third, at least two (dce_design.m, line 220)."""
    return max(2, math.ceil(restarts / 3))


def surrogate_starts(restarts: int) -> int:
    """Starts of the short search that scales the surrogate of a panel model: a quarter (dce_design.m, line 239)."""
    return max(1, math.ceil(restarts / 4))


def heavy_kicks(kicks: int) -> int:
    """Rounds of the search on more prior draws when a few draws dominate the criterion: a third (dce_design.m, line 293)."""
    return math.ceil(kicks / 3)


def choose_method(C, o) -> tuple:
    """(method, methodReason): what ``o.Method`` becomes for this specification.

    Exchanges within columns always work; whole tasks can be replaced only
    where the level frequencies are not fixed exactly.
    """
    freedom = any(bool(np.any(np.asarray(hi) > np.asarray(lo))) for lo, hi in zip(C.lo, C.hi))
    method = o.Method
    if method == "exhaustive":
        return method, "every design is evaluated, as requested"
    if method == "auto":
        if freedom:
            return "both", ("level frequencies have room, so whole tasks are replaced from the feasible candidates (row exchange) "
                            "in turn with exchanges within columns")
        return "swap", "level frequencies are fixed exactly, so the design can only change by exchanges within columns"
    if not freedom and method != "swap":
        return "swap", ("Method '%s' was requested, but the level frequencies are fixed exactly, so only exchanges within columns "
                        "can change the design" % method)
    return method, "as requested"


def prepare_search(C, o):
    """What a search needs besides the options: (Cs, DR, pool, method, methodReason) (dce_design.m, lines 143 to 190).

    Cs: the specification as the search sees it; DR: the draws of the
    search; pool: the candidate tasks, None for the method 'swap'. Fills the
    default effort and sets ``o.method`` to the method in use.
    """
    Cs = search_model(C, o)
    DR, Cs = draws(Cs, o.BayesDraws, o.RandomDraws, o.Seed, o.DrawType, 0)
    default_effort(C, Cs, DR, o)
    method, reason = choose_method(C, o)
    o.method = method
    pool = candidate_pool(Cs, DR, o) if method != "swap" else None
    return Cs, DR, pool, method, reason


def block_design(C, D: np.ndarray, o, y0: Optional[np.ndarray] = None):
    """Assign blocks with ``block`` and sort the rows by block: (D, y, blocking) (blockDesign in dce_design).

    With y0 these blocks are evaluated and none are searched for. Without
    blocks (``C.B < 2`` or ``o.Block`` false) y is all ones and blocking None.
    """
    S = D.shape[0]
    y = np.ones(S, dtype=np.int64)
    if C.B < 2 or not o.Block:
        return D, y, None
    Mm = C.model[0]
    lin = np.flatnonzero(lincols(C))        # lowest and highest level of numeric attributes that enter linearly
    opts: dict = {"Names": list(C.colName), "Verbose": False, "Seed": o.Seed}
    if lin.size:
        opts["Extremes"] = lin
    if y0 is not None:
        opts["Evaluate"] = y0
    y, b = block(values(C, D), C.B, **opts, Info={"X": _X(Mm, D), "beta": beta0(Mm)}, Restarts=o.BlockRestarts,
                 Iterations=max(1000, 20 * S))
    y = np.asarray(y, dtype=np.int64).ravel()
    order = np.argsort(y, kind="stable")
    return D[order], y[order], blocking_summary(b, [C.colName[k] for k in lin])


def _design_information(Mm, D: np.ndarray, d) -> np.ndarray:
    """Sum of the task informations of a design, [1, R, Pt, Pt]; in pieces when the tasks do not fit in memory at once."""
    Xd = _X(Mm, D)
    n = Xd.shape[0]
    R = max(1, int(d.R))
    step = n if n * R * Mm.Pt ** 2 <= _SUM_ELEMENTS else max(1, int(_SUM_ELEMENTS // (R * Mm.Pt ** 2)))
    It = None
    for c0 in range(0, n, step):
        part = rowinfo(Mm, Xd[c0:c0 + step], d).sum(axis=0)
        It = part if It is None else It + part
    return It[None]


def search_objective(Cs, D: np.ndarray, DR: Sequence) -> float:
    """Objective of the search for the design D (level indices): the weighted criteria on the draws DR."""
    f = 0.0
    w = np.asarray(Cs.w, dtype=float).ravel()
    for m in np.flatnonzero(w > 0):
        Mm = Cs.model[m]
        f += w[m] * float(crit(_design_information(Mm, D, DR[m]), Mm, Mm.crit, DR[m])[0][0])
    return f


def tail_share(Cs, D: np.ndarray, DR: Sequence, bayes: Sequence[int]) -> float:
    """Share of the largest 1% of the prior draws in the mean criterion (the largest share over the models ``bayes``)."""
    s = 0.0
    for m in bayes:
        Mm = Cs.model[m]
        if Mm.stat == "mean":
            fr = np.asarray(crit(_design_information(Mm, D, DR[m]), Mm, Mm.crit, DR[m])[1], dtype=float).ravel()
            top = np.sort(fr)[::-1][:math.ceil(0.01 * fr.size)]
            with np.errstate(invalid="ignore", divide="ignore"):
                share = float(top.sum() / fr.sum())
            if share > s:                   # a share that is NaN (a draw without identification) does not count, as in MATLAB
                s = share
    return s


def _first_min(v: Sequence[float]) -> int:
    """Position of the first smallest value; NaN counts as larger than everything (MATLAB: min)."""
    a = np.asarray(v, dtype=float)
    return int(np.argmin(np.where(np.isnan(a), np.inf, a)))


def _weighted(w: np.ndarray, value: Sequence[float], scale: np.ndarray, act: Sequence[int]) -> float:
    """``sum(C.w(act)' .* value(act) ./ scale(act))``, added in the order of the models."""
    total = 0.0
    for m in act:
        total += w[m] * value[m] / scale[m]
    return float(total)


def _starting_design(C, spec: dict, o) -> Optional[np.ndarray]:
    """The starting design as level indices, or None: ``o.Start``, else ``spec['start']`` (dce_design.m, lines 100 to 135).

    A design that breaks the constraints or the level frequencies is not
    used; a note says so. Raises ``dce:design:file`` and ``dce:design:rows``.
    """
    start = o.Start
    if _no_value(start) and "start" in spec and not _no_value(spec["start"]):
        start = spec["start"]
    if _no_value(start):
        return None
    if isinstance(start, dict) and "design" in start:
        start = start["design"]
    elif isinstance(start, (str, os.PathLike)):
        file = os.fspath(start)
        if not os.path.isfile(file):
            raise DceError("design:file", "Starting design file not found: %s", file)
        if os.path.splitext(file)[1].lower() == ".ngd":
            from .ngd import read_ngd

            start = read_ngd(file)
            if isinstance(start, tuple):
                start = start[0]
        else:
            start = read_table(file)
    D0 = to_levels(C, start, "The starting design")
    if D0.shape[0] != C.S:
        raise DceError("design:rows", "The starting design has %d rows; spec.rows is %d.", D0.shape[0], C.S)
    bad = ~rowok(C, D0) | dups(C, D0)
    ok_freq = True
    for k in range(C.K):
        c = np.bincount(D0[:, k], minlength=int(C.L[k]))
        ok_freq = ok_freq and bool(np.all((c >= np.asarray(C.lo[k])) & (c <= np.asarray(C.hi[k]))))
    if bad.any() or not ok_freq:
        C.notes.append("The starting design breaks the constraints or level frequencies (%d tasks), "
                       "so it was not used as a start." % int(np.count_nonzero(bad)))
        return None
    return D0


def _no_value(v: Any) -> bool:
    """MATLAB's isempty of an option or field: None, '' or an array without elements."""
    if v is None:
        return True
    if isinstance(v, (str, list, tuple)):
        return len(v) == 0
    if isinstance(v, np.ndarray):
        return v.size == 0
    return False


# ============================================================================= panel stages (work package M3-L2)
#: The candidates of a panel model are compared on a Laplace approximation with this many times ``o.LaplaceDraws``
#: coefficient draws (dce_design.m, line 361), from another seed than the search: ``o.Seed + VALIDATION_SEED``,
#: which is also the seed of the validation sample.
LAPLACE_DRAWS_FACTOR = 8
VALIDATION_SEED = 7331


def laplace_model(C, o):
    """The Laplace surrogate on which the candidates are compared, with its draws: (CL, DRL) (dce_design.m, lines 360 to 364).

    Eight times the coefficient draws of the search, from a seed of their own,
    so that the search has not seen them.
    """
    oL = copy.copy(o)
    oL.LaplaceDraws = LAPLACE_DRAWS_FACTOR * o.LaplaceDraws
    oL.Seed = o.Seed + VALIDATION_SEED
    CL = search_model(C, oL)
    DRL, CL = draws(CL, o.BayesDraws, o.RandomDraws, oL.Seed, o.DrawType, 0)
    return CL, DRL


def laplace_criterion(C, CL, DRL: Sequence, D: np.ndarray, y: Optional[np.ndarray], panel_idx: Sequence[int]) -> np.ndarray:
    """Criterion of the panel models under the Laplace approximation, block by block (laplaceCriterion in dce_design)."""
    if C.panelUnit == "block" and y is not None and np.size(y) > 0:
        yv = np.asarray(y).ravel()
        groups = [np.flatnonzero(yv == b) for b in np.unique(yv)]
    else:
        groups = [np.arange(D.shape[0])]
    f = np.zeros(len(panel_idx))
    for i, m in enumerate(panel_idx):
        Mm = CL.model[m]
        I = lapdesign(Mm, _X(Mm, D), DRL[m], groups)
        # the approximation already is the information of means and spreads
        f[i] = float(crit(I, dataclasses.replace(Mm, lap=None), Mm.crit, DRL[m])[0][0])
    return f


def _criteria(meas: dict) -> np.ndarray:
    return np.array([mm["criterion"] for mm in meas["models"]], dtype=float)


def _laplace_stage(C, o, res: list, crit_: np.ndarray, scale: np.ndarray, oV, panel_idx: Sequence[int], say):
    """Compare (and improve) the candidates on the Laplace approximation with more draws: dce_design.m, lines 353 to 390.

    The simulation noise of the panel criterion (one to two percent with 2000
    respondents) is larger than the differences among good designs. The
    Laplace approximation has none, and with many draws of its own, which the
    search has not seen, it orders them more reliably. Where a respondent
    answers one block, the designs are first improved on it by exchanges
    within blocks, every block with its own tasks.

    res: the candidates as dicts ``D``, ``y``, ``bout``, ``meas`` (blocked and
    evaluated with the validation options oV); crit_ [nc, M]: their criteria.
    Returns (lap_stage, scored, crit_): the dict ``moves`` [nc], ``before``,
    ``after`` (None, or [nc, M] with zeros for the other models) of
    ``result['search']['laplaceStage']``; the criteria on which the candidates
    are compared (the panel models: the Laplace criterion in the units of the
    panel criterion); the criteria after the exchanges. res is updated in
    place: a candidate that was changed has its new design and evaluation.
    """
    nc = len(res)
    panel_idx = [int(m) for m in panel_idx]
    crit_ = np.array(crit_, dtype=float)
    CL, DRL = laplace_model(C, o)
    lc = np.zeros((nc, C.M))
    for i in range(nc):
        lc[i, panel_idx] = laplace_criterion(C, CL, DRL, res[i]["D"], res[i]["y"], panel_idx)
    to_panel = np.ones(C.M)                 # units of the panel criterion: the geometric mean of the ratios over the candidates
    with np.errstate(all="ignore"):
        to_panel[panel_idx] = np.exp(np.mean(np.log(crit_[:, panel_idx] / lc[:, panel_idx]), axis=0))
    to_panel[~np.isfinite(to_panel)] = 1.0
    lap_stage: dict = {"moves": np.zeros(nc, dtype=np.int64), "before": None, "after": None}
    if C.panelUnit == "block" and C.B > 1 and o.Block:
        lap_stage["before"] = lc * to_panel
        for i in range(nc):
            Dp, ps = panelpolish(C, res[i]["D"], res[i]["y"], o, scale / to_panel, CL, DRL)
            lap_stage["moves"][i] = ps["moves"]
            if ps["moves"] > 0:
                res[i]["D"] = Dp
                res[i]["meas"] = measures(C, Dp, res[i]["y"], oV)
                crit_[i] = _criteria(res[i]["meas"])
                lc[i, panel_idx] = laplace_criterion(C, CL, DRL, Dp, res[i]["y"], panel_idx)
        lap_stage["after"] = lc * to_panel
        say(2, "Exchanges within blocks (Laplace approximation): %s\n", mat2str(lap_stage["moves"]))
    scored = crit_.copy()
    scored[:, panel_idx] = lc[:, panel_idx] * to_panel[panel_idx]
    return lap_stage, scored, crit_


def _panel_stage(C, o, D: np.ndarray, y: np.ndarray, bout, meas: dict, measV: dict, scale: np.ndarray, oV, act: Sequence[int], say):
    """The second stage on the panel criterion itself, by exchanges within blocks: dce_design.m, lines 410 to 431.

    The first stage could only use a surrogate. The result of this one is
    kept only if it is also better on the validation sample (``measures``
    with oV against measV, the evaluation of the chosen design on that
    sample); then the reported values and the blocking diagnostics are
    computed again. Returns (D, meas, bout, polish): polish is the dict of
    ``result['search']['panelStage']``, the record of
    ``panelpolish.panelpolish`` (``passes``, ``moves``, ``evaluations``,
    ``before``, ``after``, ``timedOut``, ``confirmed``) with ``accepted``,
    ``evalBefore`` and ``evalAfter`` (the reported criteria of the models).
    """
    w = np.asarray(C.w, dtype=float).ravel()
    Dp, polish = panelpolish(C, D, y, o, scale)
    say(2, "Panel stage: %d moves in %d pass(es), %d evaluations\n", polish["moves"], polish["passes"], polish["evaluations"])
    polish["accepted"] = False
    polish["evalBefore"] = _criteria(meas)
    polish["evalAfter"] = polish["evalBefore"]
    if polish["moves"] > 0:
        # keep the result only if it is also better on the validation sample
        measP = measures(C, Dp, y, oV)
        if _weighted(w, _criteria(measP), scale, act) < _weighted(w, _criteria(measV), scale, act):
            D = Dp
            meas = measures(C, Dp, y, o)
            bout = block_design(C, D, o, y)[2]      # the exchanges change the information of the blocks
            polish["accepted"] = True
            polish["evalAfter"] = _criteria(meas)
    return D, meas, bout, polish


# ============================================================================= design
def design(spec: Any, **options: Any) -> dict:
    """Search for an efficient design, or construct a full factorial or orthogonal one (dce_design).

    spec: a dict, a .json file or an Ngene .ngs script (SPEC.md documents every
    field); ``spec['type']`` selects 'efficient' (default), 'full' (``full``),
    'orthogonal' or 'orthogonal-sequential' (``orthogonal``).

    ``spec['criterion']`` is 'd' (D-error, default), 'a' (A-error), 'c'
    (C-error: the sum of the variances of the ratios -b / b_cost; ``spec['wtp']``
    names the cost coefficient and, if not all of them, the coefficients and
    their weights, or ``"weights": "relative"``) or 's' (S-error: the
    replications of the design that give every coefficient of the criterion
    with a non-zero prior a t-ratio of 1.96). With Bayesian priors 'c' and 's'
    are the median over the prior draws unless the model says stat = 'mean'.
    A model can have a criterion of its own: the same model listed twice in
    ``spec['models']`` with two criteria gives a weighted sum of them. Every
    result holds the S-error and, when a cost coefficient is declared or found
    by its name, the C-error and the willingness to pay, whatever the criterion.

    Options (keywords with MATLAB's names, also accepted in ``spec['search']``;
    all of them in ``options.Options``). The main ones:
      Seed       1        one seed fixes the starts and all draws
      Restarts   12       independent random starts (4 for costly problems)
      Kicks      960      perturb-and-reoptimise rounds of the best start (24 with
                          Bayesian priors)
      Schedule   'halving'  or 'adaptive' (with Extend)
      Method     'auto'   'swap' (exchanges within columns), 'rowexchange' (whole
                          tasks from the feasible candidates), 'both' or
                          'exhaustive' (every design; small problems). 'auto'
                          uses 'both' where the level frequencies have room and
                          'swap' where they are fixed exactly.
      MaxTime    inf      seconds; the best design so far is then returned
      Start      None     starting design (level values, a table, a file) or an
                          earlier result
      Parallel   'auto'   accepted; the starts run one after another
      PanelSurrogate 'laplace'  how a panel mixed logit enters the search
                          ('laplace', 'mnl' or 'rp')
      PanelPolish None    passes of a last stage on the panel criterion itself
                          (0 with the Laplace surrogate, else 3)
      EvalNoiseReps 2     panel models: repetitions of the final evaluation with
                          other seeds, for the noise of its simulated value
                          (0 = none; see ``evaluate``)
      MxlCheck   'report'  multinomial logits only: would the design also serve a
                          panel mixed logit? The companion model (normal
                          coefficients, see MxlSpread) is evaluated on the
                          finished design and reported in result['mxlCheck'];
                          'off' leaves it out; 'guard' returns the best of the
                          final designs of the starts that identifies it
      MxlSpread  [0.5, 0.25]  [Rel, Abs]: the spreads of that model are
                          max(Rel * |prior mean|, Abs / range of the regressor)
      Verbose    1        0 silent, 1 report, 2 progress

    Returns the result dict of ``result.make_result`` with ``blocking``,
    ``search`` and ``advice`` filled in: ``search`` has the options in use,
    the method and its reason, the objectives of the starts, the schedule and
    the candidates that were compared, and for a panel model what the stages
    after the search did (``laplaceStage``, ``panelStage``).

    The same seed and specification always give the same design. For a
    multinomial logit with fixed priors it is as a rule the design that
    MATLAB finds for that seed; where two moves tie to the last digit,
    rounding decides, and the design can be another one of the same quality
    (README.md gives the counts). The blocks, designs
    for Bayesian priors with Sobol draws, and designs for a panel mixed logit
    (its candidates are blocked before they are compared) are as good as
    MATLAB's.
    Raises ``dce:search:infeasible``, ``dce:search:notIdentified``,
    ``dce:search:exhaustive``, ``dce:design:*``, ``dce:spec:*``, ``dce:options:*``.
    """
    t0 = time.perf_counter()
    spec = read_spec(spec)
    if "type" in spec and not is_empty(spec["type"]):
        kind = str(_scalar(spec["type"])).lower()
        if kind == "full":
            from .full import full

            args = dict(options)
            if "rows" in spec and not is_empty(spec["rows"]):
                args = {"Rows": spec["rows"], **options}     # a Rows of the caller comes later and wins
            return full(spec, **args)
        if kind in ("orthogonal", "orthogonal-simultaneous"):
            from .orthogonal import orthogonal

            return orthogonal(spec, **{"Type": "simultaneous", **options})
        if kind == "orthogonal-sequential":
            from .orthogonal import orthogonal

            return orthogonal(spec, **{"Type": "sequential", **options})
        if kind != "efficient":
            raise DceError("spec:type", "spec.type must be 'efficient', 'full', 'orthogonal' or 'orthogonal-sequential'.")
    C = compile_spec(spec)
    o = make_options(C.spec, **options)
    require_identified(C)
    verbose = float(o.Verbose)

    def say(level: int, text: str, *args: Any) -> None:
        if verbose >= level:
            print(text % args if args else text, end="", flush=True)

    # ---- starting design --------------------------------------------------------------
    D0 = _starting_design(C, spec, o)
    if precheck(C, D0 is not None):
        o.Restarts = 1
        C.notes.append("None of 4000 random choice tasks satisfies the constraints, so the search starts from the given design only "
                       "(no random starts).")

    # ---- search -----------------------------------------------------------------------
    Cs, DR, pool, method, method_reason = prepare_search(C, o)
    w = np.asarray(C.w, dtype=float).ravel()
    act = [int(m) for m in np.flatnonzero(w > 0)]
    streams = multistart.default_streams(o.Seed)
    if pool is not None:
        say(2, "Row exchange: %d candidate tasks%s\n", pool.n,
            " (all feasible tasks)" if pool.all else " (a random sample of the feasible tasks)")
    normalize = o.Normalize
    if _no_value(normalize):
        normalize = len(act) > 1
    normalize = bool(normalize) and len(act) > 1
    ref = np.ones(C.M)
    kappa = np.ones(C.M)
    panel_idx = [m for m in act if C.model[m].type == "rppanel"]
    panel = len(panel_idx) > 0
    oV = copy.copy(o)
    bayes = [m for m in act if Cs.model[m].type == "mnl" and Cs.model[m].lap is None and DR[m].R > 1]
    if panel or bayes:
        oV.Seed = o.Seed + 7331
        oV.EvalPanelRespondents = min(o.EvalPanelRespondents, 2000)
    scale = np.ones(C.M)
    oRef = copy.copy(o)                 # shorter searches for the reference values
    oRef.Kicks = reference_kicks(o.Kicks)
    oRef.Checkpoint = ""
    if normalize:
        # each model is scaled by the best value found for it alone
        say(2, "Reference optimum of each model:\n")
        for m in act:
            Cm = copy.copy(Cs)
            Cm.w = np.zeros(C.M)
            Cm.w[m] = 1.0
            if method == "exhaustive":
                Dm, ref[m], _, _ = exhaustive_search(Cm, DR, o, pool)
            else:
                cm = multistart.multistart_search(Cm, oRef, D0, DR=DR, n_restarts=reference_starts(o.Restarts), pool=pool,
                                                  streams=streams)[0]
                ref[m] = cm[0]["f"]
                Dm = cm[0]["D"]
            ym = None
            if panel:
                Dm, ym, _ = block_design(C, Dm, o)
            scale[m] = measures(C, Dm, ym, oV)["models"][m]["criterion"]
            if not (math.isfinite(scale[m]) and scale[m] > 0 and math.isfinite(ref[m]) and ref[m] > 0):
                raise DceError("search:notIdentified", "No finite positive reference criterion was found for model %s.", C.model[m].name)
            say(2, "  %-12s %.6g\n", C.model[m].name, ref[m])
        Cs.w = w / ref
    elif len(act) > 1 and panel and method != "exhaustive":
        # raw weights refer to the panel criterion; rescale its surrogate so that the weighted sum in the
        # search has the same balance
        c0 = multistart.multistart_search(Cs, oRef, D0, DR=DR, n_restarts=surrogate_starts(o.Restarts), pool=pool,
                                          streams=streams)[0]
        Dk, yk, _ = block_design(C, c0[0]["D"], o)
        mk = measures(C, Dk, yk, o)
        for m in panel_idx:
            fsur = float(crit(designinfo(Cs, m, Dk, None, DR[m], o)[0], Cs.model[m], Cs.model[m].crit, DR[m])[0][0])
            kappa[m] = mk["models"][m]["criterion"] / fsur
        Cs.w = w * kappa
        D0 = c0[0]["D"]
        say(2, "Surrogate scale of the panel model(s): %s\n", mat2str(kappa[panel_idx], 4))
    exhaustive = None
    sinfo = None
    n_left_out = 0
    if method == "exhaustive":
        tx = time.perf_counter()
        Dx, fx, n_tried, n_valid = exhaustive_search(Cs, DR, o, pool)
        cand = [{"D": Dx, "f": float(fx)}]
        slog = [SearchStats(evaluations=int(n_valid), seconds=time.perf_counter() - tx, objective=float(fx))]
        exhaustive = {"sets": int(n_tried), "designs": int(n_valid)}
    else:
        cand, slog, n_left_out, sinfo = multistart.multistart_search(Cs, o, D0, DR=DR, pool=pool, streams=streams)
    say(2, "Search (%s): %d starts, %d distinct local optima, best search objective %.6g\n", method, len(slog), len(cand), cand[0]["f"])
    n_distinct = len(cand)
    reserve = cand[int(o.Candidates):]              # used only by MxlCheck = 'guard'
    cand = cand[:min(int(o.Candidates), len(cand))]
    cand_method = [method] * len(cand)
    if bayes and method != "exhaustive":
        # A design tuned to the prior draws of the search does less well on others. So the best design on a
        # larger sample is optimised once more on that sample. One local search is enough where the draws
        # agree. Where a few draws dominate the mean D-error (1% of them make up more than a fifth of it,
        # which happens with wide priors), an iterated search is run on an even larger sample.
        n_big = max(1024, 4 * int(o.BayesDraws))
        DRb = list(DR)
        big, _ = draws(Cs, n_big, 1, o.Seed + 5437, o.DrawType, 0)
        for m in bayes:
            DRb[m] = big[m]
        fb = [search_objective(Cs, c["D"], DRb) for c in cand]
        ib = _first_min(fb)
        heavy = tail_share(Cs, cand[ib]["D"], DRb, bayes) > 0.2
        if heavy:
            big, _ = draws(Cs, 4 * n_big, 1, o.Seed + 5437, o.DrawType, 0)
            for m in bayes:
                DRb[m] = big[m]
            fb = [search_objective(Cs, c["D"], DRb) for c in cand]
            ib = _first_min(fb)
            oB = copy.copy(o)
            oB.method = "swap"
            oB.Checkpoint = ""
            oB.Candidates = 1
            oB.Kicks = heavy_kicks(o.Kicks)
            Db = multistart.multistart_search(Cs, oB, cand[ib]["D"], DR=DRb, n_restarts=1, pool=None, streams=streams)[0][0]["D"]
        else:
            Db = local_search(Cs, cand[ib]["D"], DRb, o, streams(_rng.MORE_DRAWS), None, True)[0]
        oV.EvalBayesDraws = max(o.EvalBayesDraws, 8192)
        if not np.array_equal(Db, cand[ib]["D"]):
            cand = [{"D": Db, "f": search_objective(Cs, Db, DR)}] + cand
            cand_method = ["swap, more prior draws"] + cand_method
        say(2, "Prior draws: best design optimised again on %d draws, objective %.6g -> %.6g\n", DRb[bayes[0]].R, fb[ib],
            search_objective(Cs, Db, DRb))
    if panel and method == "both" and o.Method == "auto" and o.PanelSurrogate != "laplace":
        # A panel model is searched through a surrogate, and in some problems the surrogate gains more from
        # the freedom of row exchange than the panel criterion does. So the search is also run with exchanges
        # within columns only, and the panel criterion chooses among the designs of both.
        o2 = copy.copy(o)
        o2.method = "swap"
        cand2, slog2, more, _ = multistart.multistart_search(Cs, o2, D0, DR=DR, pool=None, streams=streams)
        n_left_out += more
        n_distinct += len(cand2)
        n2 = min(int(o.Candidates), len(cand2))
        cand = cand + cand2[:n2]
        cand_method = cand_method + ["swap"] * n2
        slog = slog + slog2
        method_reason += ("; because of the panel model the search was also run with exchanges within columns only, "
                          "and the designs of both were compared on the panel criterion")
    nc = len(cand)

    # ---- block and evaluate the best candidates ---------------------------------------
    # The blocking changes the information only in panel models (a respondent answers one block). With panel
    # models every candidate is blocked before it is evaluated; otherwise only the chosen design is blocked.
    #
    # A panel criterion is simulated. Choosing the best of several designs on the sample that also gives the
    # reported values would flatter those values, so with panel models the choices (among the candidates, and
    # whether to keep the result of the second stage) are made on a separate validation sample.
    res: List[dict] = []
    crit_ = np.zeros((nc, C.M))
    for i in range(nc):
        D = cand[i]["D"]
        y = None
        bout = None
        if panel:
            D, y, bout = block_design(C, D, o)
        meas = measures(C, D, y, oV)
        res.append({"D": D, "y": y, "bout": bout, "meas": meas})
        crit_[i] = [mm["criterion"] for mm in meas["models"]]
    scored = crit_
    lap_stage = None
    if panel and o.PanelSurrogate == "laplace":
        lap_stage, scored, crit_ = _laplace_stage(C, o, res, crit_, scale, oV, panel_idx, say)
    score = np.array([_weighted(w, scored[i], scale, act) for i in range(nc)])
    best = _first_min(score)
    D, y, bout, meas = res[best]["D"], res[best]["y"], res[best]["bout"], res[best]["meas"]
    measV = meas
    if lap_stage is not None and lap_stage["moves"][best] > 0:
        bout = block_design(C, D, o, y)[2]          # the exchanges change the information of the blocks
    if panel:
        meas = measures(C, D, y, o)                 # the reported values: not the sample the design was chosen on
    polish = None
    if not panel:
        D, y, bout = block_design(C, D, o)
        meas = measures(C, D, y, o)
    elif o.PanelPolish > 0:
        D, meas, bout, polish = _panel_stage(C, o, D, y, bout, meas, measV, scale, oV, act, say)
    meas = evalnoise(C, D, y, o, meas)              # panel models: how far the reported values move with the seed
    # ---- would the design also serve a mixed logit? (a specification with multinomial logits only)
    mxl = mxlcheck(C, D, y, o)
    if o.MxlCheck == "guard" and mxl is not None:
        # The design has to identify the companion model as well: the best of the final designs of the starts that
        # does. The best design is looked at first, so the guard changes nothing unless it fails.
        first, first_score = mxl, _weighted(w, _criteria(meas), scale, act)
        tried = 1
        if not mxl["identified"] and not mxl["reason"]:     # (with a reason no design of this size can identify it)
            order = [int(i) for i in np.argsort(score, kind="stable") if i != best]
            for i in order + list(range(nc, nc + len(reserve))):
                if i >= nc:                                 # a design that was not evaluated so far
                    cand.append(reserve[i - nc])
                    cand_method.append(method)
                    ci = _criteria(measures(C, cand[i]["D"], None, oV))
                    crit_ = np.vstack([crit_, ci])
                    score = np.append(score, _weighted(w, ci, scale, act))
                Di, yi, bi = block_design(C, cand[i]["D"], o)
                mxi = mxlcheck(C, Di, yi, o)
                tried += 1
                if mxi["identified"]:
                    D, y, bout, mxl, best = Di, yi, bi, mxi, i
                    meas = measures(C, D, y, o)
                    break
            nc = len(cand)
        loss = _weighted(w, _criteria(meas), scale, act) / first_score - 1
        if abs(loss) < 1e-12:                               # a design as good as the best one: zero, not the last digit of a sum
            loss = 0.0
        mxl["guard"] = {"designsChecked": tried, "passed": mxl["identified"], "changedDesign": mxl["identified"] and not first["identified"],
                        "loss": loss, "notIdentifiedByBest": list(first["notIdentified"])}
    result = make_result(C, D, y, o, meas)
    result["mxlCheck"] = mxl
    result["blocking"] = bout

    # ---- search record ----------------------------------------------------------------
    sr: dict = {}
    sr["options"] = {f.name: getattr(o, f.name) for f in dataclasses.fields(o) if f.name not in ("deadline", "Start")}
    sr["seconds"] = time.perf_counter() - t0
    sr["starts"] = len(slog)
    sr["evaluations"] = int(sum(s.evaluations for s in slog))
    sr["startObjectives"] = np.array([s.objective for s in slog], dtype=float)
    sr["startKicks"] = np.array([s.kicks for s in slog], dtype=np.int64)
    sr["schedule"] = sinfo
    sr["timedOut"] = any(s.timedOut for s in slog)
    sr["distinctOptima"] = n_distinct
    sr["method"] = method
    sr["methodReason"] = method_reason
    sr["moves"] = int(sum(s.moves for s in slog))
    sr["rowMoves"] = int(sum(s.rowMoves for s in slog))
    sr["candidatePool"] = 0 if pool is None else pool.n
    sr["exhaustive"] = exhaustive
    if exhaustive is not None:
        result["notes"].append("Stage 1 enumerated %d designs that satisfy the constraints and level frequencies "
                               "(%d sets of feasible tasks) and selected its minimum search criterion."
                               % (exhaustive["designs"], exhaustive["sets"]))
    sr["normalized"] = normalize
    sr["reference"] = ref
    sr["evaluationReference"] = scale
    sr["evaluatedScore"] = _weighted(w, [mm["criterion"] for mm in meas["models"]], scale, act)
    sr["surrogateScale"] = kappa
    sr["candidates"] = {"Candidate": np.arange(1, nc + 1), "Method": list(cand_method),
                        "SearchObjective": np.array([c["f"] for c in cand], dtype=float), "Score": score, "Criterion": crit_,
                        "Chosen": np.arange(nc) == best}
    sr["chosenMethod"] = cand_method[best]
    sr["panelSurrogate"] = ""
    sr["panelStage"] = polish
    sr["laplaceStage"] = lap_stage
    if panel:
        sr["panelSurrogate"] = o.PanelSurrogate
        unit = "every row" if (C.panelUnit == "design" or C.B < 2) else "one block"
        if lap_stage is not None and polish is None:
            txt = "compared"
            if lap_stage["before"] is not None:
                txt = "improved by exchanges within blocks (%d in the chosen design) and compared" % lap_stage["moves"][best]
            result["notes"].append("Panel mixed logit (a respondent answers %s): the search used a Laplace approximation of the panel "
                                   "information. The best designs (%d) were %s on the same approximation with more draws. The reported "
                                   "values use the panel model itself." % (unit, nc, txt))
        elif polish is None:
            result["notes"].append("Panel mixed logit (a respondent answers %s): the search used the %s surrogate; the reported "
                                   "values and the choice among the %d best designs use the panel model itself."
                                   % (unit, o.PanelSurrogate.upper(), nc))
        else:
            base = ("Panel mixed logit (a respondent answers %s): stage 1 searched with the %s surrogate and the best of "
                    "%d designs was chosen on the panel criterion; stage 2 optimised the objective with the panel model itself "
                    "by exchanges within blocks" % (unit, o.PanelSurrogate.upper(), nc))
            if polish["accepted"]:
                chg = ["%s %.4g -> %.4g" % (C.model[m].name, polish["evalBefore"][m], polish["evalAfter"][m]) for m in act]
                result["notes"].append("%s: %d exchange(s), %s." % (base, polish["moves"], ", ".join(chg)))
            elif polish["moves"] > 0:
                result["notes"].append("%s, but its %d exchange(s) did not improve the objective on the validation sample, "
                                       "so the stage-1 design was kept. More PanelRespondents or PanelDraws make stage 2 more reliable."
                                       % (base, polish["moves"]))
            else:
                result["notes"].append("%s and found nothing to improve." % base)
            if polish["timedOut"]:
                sr["timedOut"] = True
    if n_left_out > 0:
        result["notes"].append("%d of %d starts were left out: no random design was found for them that satisfies the constraints "
                               "together with the level frequencies." % (n_left_out, n_left_out + len(slog)))
    if sr["timedOut"]:
        result["notes"].append("MaxTime (%g s) was reached; the design is the best found so far." % o.MaxTime)
    if sr["normalized"]:
        result["notes"].append("The search score scales each active model by its single-model reference design. A panel reference is "
                               "generated with the stage-1 surrogate and scored on the panel model.")
    result["search"] = sr
    ck = result["checks"]
    if not ck["constraintsOK"] or np.size(ck["duplicateTasks"]) > 0 or not ck["frequenciesOK"]:
        raise DceError("internal:check", "The final design fails its own checks. Please report this specification.")
    from .advice import advice

    result["advice"] = advice(C, result)
    if verbose >= 1:
        from .report import print_report

        print_report(result)
    return result
