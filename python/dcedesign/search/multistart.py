"""Multi-start search. Port of private/dd_search.m; details in port_notes/search.md, section 2.7.

1. Each start: a random feasible design (start 1 uses the given design when
   there is one) and a local optimisation.
2. The best starts go on: the design is perturbed by a few random exchanges,
   optimised again, and kept if it is better (iterated local search). With the
   schedule 'halving' the four best designs get a quarter of ``o.Kicks`` such
   rounds, the two that are then best another quarter, and the best of all the
   rest; each stage ends early when half of its rounds in a row bring nothing.
   With 'adaptive' the chains run in batches and are compared after each.
   Local optima are many and the good ones lie close to each other, so the
   same time spent on new random starts gains much less.
3. The ``o.Candidates`` best designs are optimised once more, now with a look
   at every move that could still improve them (``local_search``).

The local optimisation follows ``o.method``: 'swap' (exchanges within columns
and level changes), 'rowexchange' (whole tasks from the candidate pool) or
'both' (the two in turn until neither finds an improvement).

Random numbers. Every start, every chain of every stage and every final look
draws from a stream of its own, so the result does not depend on the order of
the work. By default these are the substreams of MATLAB's generator
(``_mrg.MatlabMRG``: ``RandStream('mrg32k3a', 'Seed', Seed)`` with the
substream numbers of dd_search), and the calls are MATLAB's in MATLAB's order.
A search then builds MATLAB's starts, visits the columns in MATLAB's order
and perturbs the designs as MATLAB does: for the same seed it returns the
design that dce_design returns, unless two moves tie to the last digit and
rounding decides (MATLAB's row keys are exact since 0.6.0, like the codes of
``local_search``). ``streams=numpy_streams(seed)`` uses numpy's generators
instead (``rng.stream``): designs that are as good, not the same.
"""
from __future__ import annotations

import json
import math
import os
import time
from typing import Any, Callable, List, Optional, Sequence

import numpy as np

from .. import rng as _rng
from .._matlab import mround
from .._mrg import matlab_generator
from ..errors import DceError
from ._rows import RowCheck
from .initial import initial_design
from .kick import kick
from .localsearch import SearchCache, SearchStats, local_search
from .rowexchange import row_exchange

#: Largest number of possible tasks for which one table of all tasks is shared by the starts and chains of a search
#: (``localsearch.TaskTable``; it is also limited to 64 MB).
TABLE_TASKS = 100000
#: Rounds of row exchange and local search in turn within one optimisation (dd_search.m, line 292).
TURNS = 25


# ============================================================================= random streams
def matlab_streams(seed: int) -> Callable[..., Any]:
    """The streams of dd_search: ``f(purpose, stage, index)`` gives the generator of one start, chain or final look.

    Substream numbers as in MATLAB: the start r has substream r; the chain of
    start r in stage (or batch) q has ``1e6 * q + r``; the final look at start
    r has ``4e6 + r``; the search on more prior draws (dce_design) has
    ``5e6``; the exchanges within blocks of a panel model (dd_panelpolish)
    have 9001. As in MATLAB, batch 4 of the adaptive schedule and the final
    look therefore share their substreams. A seed of 2^32 or more, which
    MATLAB's generator refuses, is taken modulo 2^32.
    """
    seed = int(seed) % 2 ** 32

    def make(purpose: int, stage: int = 0, index: int = 0):
        if purpose == _rng.START:
            sub = index
        elif purpose == _rng.KICK:
            sub = 1000000 * stage + index
        elif purpose == _rng.FINAL:
            sub = 4000000 + index
        elif purpose == _rng.MORE_DRAWS:
            sub = 5000000
        elif purpose == _rng.POLISH:
            sub = 9001
        else:
            raise ValueError("no MATLAB substream for purpose %r" % (purpose,))
        return matlab_generator(seed, sub)

    return make


def numpy_streams(seed: int) -> Callable[..., Any]:
    """The streams of ``rng.stream``: numpy generators, one per purpose, stage and start (not MATLAB's numbers)."""
    def make(purpose: int, stage: int = 0, index: int = 0):
        return _rng.stream(seed, purpose, stage, index)

    return make


#: The streams of a search when the caller gives none: a function of the seed (the one place of this default).
default_streams = matlab_streams


# ============================================================================= schedules
def halving_stages(kicks: int) -> List[int]:
    """Rounds per chain in the three stages of the schedule 'halving': a quarter, a quarter and a half of ``kicks``.

    ``diff(round(Kicks * [0 0.25 0.5 1]))`` with MATLAB's rounding (halves away
    from zero): 240 gives [60, 60, 120], 10 gives [3, 2, 5], 2 gives [1, 0, 1].
    """
    edge = [int(mround(kicks * q)) for q in (0.0, 0.25, 0.5, 1.0)]
    return [edge[i + 1] - edge[i] for i in range(3)]


def adaptive_constants(kicks: int) -> tuple:
    """(batch, idleMax, budget) of the schedule 'adaptive': rounds per batch, idle rounds before a chain rests, rounds in all."""
    batch = max(4, math.ceil(kicks / 12))
    return batch, 3 * batch, 2 * kicks


def first_starts(restarts: int) -> int:
    """How many of the first starts are tried before the search gives up: a third of them, at least four (dd_search.m, line 57)."""
    return min(int(restarts), max(4, math.ceil(restarts / 3)))


def distinct_best(Dall: Sequence[Optional[np.ndarray]], fall: np.ndarray, n: int) -> List[int]:
    """The (at most) n starts with the best distinct designs, best first (0-based start numbers).

    Designs are distinct when they differ after sorting their rows. Equal
    objectives keep the lower start number first; a start without a finite
    objective ends the list.
    """
    order = np.argsort(np.asarray(fall, dtype=float), kind="stable")
    seen: list = []
    out: List[int] = []
    for i in order:
        if not math.isfinite(fall[i]) or len(out) == n:
            break
        D = np.asarray(Dall[i])
        Ds = D[np.lexsort(D.T[::-1])]
        if not any(np.array_equal(q, Ds) for q in seen):
            seen.append(Ds)
            out.append(int(i))
    return out


# ============================================================================= one optimisation
def _add(s: SearchStats, a: Any, is_row: bool = False) -> None:
    s.passes += a.passes
    s.evaluations += a.evaluations
    s.moves += a.moves
    s.timedOut = s.timedOut or bool(a.timedOut)
    if is_row:
        s.rowMoves += a.moves
    else:
        s.rowMoves += getattr(a, "rowMoves", 0)


def optimise(C, D: np.ndarray, DR, o, rng, pool, cache: Optional[SearchCache], quick: bool):
    """One local optimisation by the method ``o.method`` (optimise in dd_search): (D, f, stats, cache)."""
    s = SearchStats()
    use_swap = o.method != "rowexchange"
    use_row = pool is not None and o.method != "swap"
    f = math.inf
    if use_swap:
        D, f, a, cache = local_search(C, D, DR, o, rng, cache, quick)
        _add(s, a)
    if use_row:
        for _ in range(TURNS):
            D, f, b = row_exchange(C, D, DR, o, pool, rng)
            _add(s, b, True)
            if b.moves == 0 or not use_swap or s.timedOut:
                break
            D, f, a, cache = local_search(C, D, DR, o, rng, cache, quick)
            _add(s, a)
            if a.moves == 0 or s.timedOut:
                break
    return D, f, s, cache


def kick_rounds(C, D: np.ndarray, f: float, s: SearchStats, DR, o, rng, pool, n: int, idle: int, idle_max: float,
                cache: Optional[SearchCache] = None, check: Optional[RowCheck] = None):
    """At most n rounds of perturbation and re-optimisation; the better design is kept (kickRounds in dd_search).

    idle counts the rounds since the last gain (carried from batch to batch);
    ``idle_max`` of them in a row end the rounds. Returns (D, f, s, idle); s
    is updated in place.
    """
    t0 = time.perf_counter()
    for _ in range(int(n)):
        if time.time() > o.deadline:
            s.timedOut = True               # the remaining rounds are dropped
            break
        D2, f2, s2, cache = optimise(C, kick(C, D, rng, o.KickSize, check), DR, o, rng, pool, cache, True)
        _add(s, s2)
        s.kicks += 1
        idle += 1
        if f2 < f * (1 - o.Tol):
            D, f = D2, f2
            idle = 0
        elif idle >= idle_max:
            break
    s.seconds += time.perf_counter() - t0
    s.objective = f
    return D, f, s, idle


def _save_checkpoint(file: str, r: int, D: np.ndarray, f: float) -> None:
    """The design of start r (1-based) in ``<name>_start<rrr><ext>`` next to ``file``.

    MATLAB saves D, f and r in a .mat file. Python writes no .mat files: the
    same three values go into a JSON file (extension .json unless the name has
    one), D in level indices from 1, as MATLAB holds them.
    """
    folder, base = os.path.split(str(file))
    name, ext = os.path.splitext(base)
    with open(os.path.join(folder, "%s_start%03d%s" % (name, r, ext or ".json")), "w", encoding="utf-8") as fh:
        json.dump({"D": (np.asarray(D) + 1).tolist(), "f": float(f), "r": int(r)}, fh)


# ============================================================================= the search
def multistart_search(C, o, start: Optional[np.ndarray] = None, *, DR: Optional[Sequence] = None, n_restarts: Optional[int] = None,
                      pool=None, streams: Optional[Callable[..., Any]] = None, cache: Optional[SearchCache] = None):
    """Starts, perturb-and-reoptimise rounds and their schedule; returns the best distinct designs (dd_search).

    C         the compiled specification as the search sees it (``search_model``)
    o         options; ``o.method`` is the method in use ('swap', 'rowexchange',
              'both'), ``o.Restarts`` and ``o.Kicks`` are numbers (``design``
              fills the defaults; here they are filled when still None)
    start     level indices [S, K] of a feasible design that is used as start 1
    DR        the draws of every model (default: ``draws`` with the options of the search)
    n_restarts  number of starts when it is not ``o.Restarts`` (the reference searches of ``design``)
    pool      the candidate tasks for row exchange (``candidate_pool``)
    streams   ``f(purpose, stage, index)``: the random generator of a start, chain or final
              look; default ``default_streams(o.Seed)``, MATLAB's substreams
    cache     a ``SearchCache`` for these models and draws to share (tests pass one with
              MATLAB's row hash); default: a new one

    Returns (cand, log, n_left_out, info):
    cand  list of dicts ``D`` [S, K], ``f``: the distinct designs, best first;
    log   one ``SearchStats`` per start that was built, in the order of the starts;
    n_left_out  starts for which ``initial_design`` found no design. It is an error when
          that happens to the first third of the starts, at least four (each takes
          long to fail), or to all of them;
    info  dict ``schedule``, ``rounds``, ``kickRounds``, ``agreed``, ``extended``, ``chains``, and
          ``seconds``: the time this search took, all its stages.

    ``o.Parallel`` is accepted; the starts run one after another. The result
    does not depend on that, because every start has its own stream.
    Raises ``dce:search:infeasible`` and ``dce:search:notIdentified``.
    """
    t_search = time.perf_counter()
    if DR is None:
        from ..draws import draws

        DR, C = draws(C, o.BayesDraws, o.RandomDraws, o.Seed, o.DrawType, 0)
    if o.Restarts is None or o.Kicks is None:
        from ..design import default_effort

        default_effort(C, C, DR, o)
    if streams is None:
        streams = default_streams(o.Seed)
    if cache is None:
        cache = SearchCache(C, max_tasks=TABLE_TASKS)
    check = RowCheck(C)
    D0 = None if start is None else np.array(start, dtype=np.int64)
    restarts, kicks = int(o.Restarts), int(o.Kicks)
    n = restarts if n_restarts is None else int(n_restarts)
    ck = o.Checkpoint
    built: dict = {}

    def random_start(r: int):
        """Start r (0-based): its design, or the error that says why none was found. Built once."""
        if r not in built:
            g = streams(_rng.START, 0, r + 1)
            try:
                built[r] = (initial_design(C, g, check), g, None)
            except DceError as err:
                if err.identifier != "dce:search:infeasible":
                    raise
                built[r] = (None, g, err)
        return built[r]

    if D0 is None:
        # stop early when none of the first starts can be built (MATLAB builds them twice; here they are kept)
        err = None
        for r in range(first_starts(restarts)):
            err = random_start(r)[2]
            if err is None:
                break
        if err is not None:
            raise err
    Dall: List[Optional[np.ndarray]] = [None] * n
    fall = np.full(n, math.inf)
    st: List[Optional[SearchStats]] = [None] * n
    not_built: List[Optional[DceError]] = [None] * n
    for r in range(n):
        t0 = time.perf_counter()
        if r == 0 and D0 is not None:
            D, g = D0, streams(_rng.START, 0, 1)
        else:
            D, g, err = random_start(r)
            built.pop(r, None)
            if err is not None:
                not_built[r] = err
                continue
        D, f, s, _ = optimise(C, D, DR, o, g, pool, cache.fresh(), True)
        s.kicks = 0
        s.seconds = time.perf_counter() - t0
        s.objective = f
        Dall[r], fall[r], st[r] = D, f, s
        if ck:
            _save_checkpoint(ck, r + 1, D, f)
    n_left_out = sum(e is not None for e in not_built)
    if n_left_out == n:
        if n < restarts:            # a reference search with one or two starts: try as many as the main search does
            return multistart_search(C, o, D0, DR=DR, n_restarts=restarts, pool=pool, streams=streams, cache=cache)
        raise not_built[0]

    # ---- iterated local search from the best starts
    info = {"schedule": o.Schedule, "rounds": 0, "kickRounds": 0, "agreed": False, "extended": 0, "chains": 0}
    if o.Schedule == "halving":
        # 4, 2 and 1 chains with a quarter, a quarter and a half of the rounds
        for q, rounds in enumerate(halving_stages(kicks), start=1):
            if rounds == 0:
                continue
            go = distinct_best(Dall, fall, 2 ** (3 - q))
            for g in go:
                Dall[g], fall[g], st[g], _ = kick_rounds(C, Dall[g], fall[g], st[g], DR, o, streams(_rng.KICK, q, g + 1), pool,
                                                         rounds, 0, max(15, rounds / 2), cache.fresh(), check)
            info["rounds"] += 1
            if ck:
                for g in go:
                    _save_checkpoint(ck, g + 1, Dall[g], fall[g])
        info["kickRounds"] = int(sum(s.kicks for s in st if s is not None))
    elif kicks > 0:
        # Chains of perturb-and-reoptimise rounds from the best starts, in batches. After every batch the chains
        # are compared:
        #  - two chains that have reached the same objective and no longer improve have very likely found the
        #    same, best design: the search stops;
        #  - every third batch the worst chain is dropped, down to two, so that the end is reached by two
        #    independent chains and not by one;
        #  - a chain that has not improved for idle_max rounds rests;
        #  - when the rounds are used up and the best chain was still improving, the search goes on (at most
        #    o.Extend times half of the rounds again).
        # The initial budget is 2 * o.Kicks across chains.
        go = distinct_best(Dall, fall, 4)
        info["chains"] = len(go)
        batch, idle_max, budget = adaptive_constants(kicks)
        idle = np.zeros(n, dtype=np.int64)
        while go:
            active = [g for g in go if idle[g] < idle_max]
            if not active:
                break
            left = budget - info["kickRounds"]
            if left <= 0:
                break
            active = active[:min(len(active), left)]
            n_batch = min(batch, left // len(active))
            info["rounds"] += 1
            timed_out = False
            for g in active:
                k0 = st[g].kicks
                Dall[g], fall[g], st[g], idle[g] = kick_rounds(C, Dall[g], fall[g], st[g], DR, o, streams(_rng.KICK, info["rounds"], g + 1),
                                                               pool, n_batch, int(idle[g]), idle_max, cache.fresh(), check)
                info["kickRounds"] += st[g].kicks - k0
                timed_out = timed_out or st[g].timedOut
            if ck:
                for g in active:
                    _save_checkpoint(ck, g + 1, Dall[g], fall[g])
            if timed_out:
                break
            go = [go[i] for i in np.argsort(fall[go], kind="stable")]
            if len(go) >= 2:
                f1, f2 = fall[go[0]], fall[go[1]]
                if f2 - f1 <= 1e-9 * abs(f1) and idle[go[0]] >= batch and idle[go[1]] >= batch:
                    info["agreed"] = True
                    break
            if info["rounds"] % 3 == 0 and len(go) > 2:
                go.pop()
            if info["kickRounds"] >= budget:
                if info["extended"] < o.Extend and idle[go[0]] < idle_max:
                    info["extended"] += 1
                    budget += kicks
                else:
                    break

    # ---- the best designs, with a look at every move that could still improve them
    for g in distinct_best(Dall, fall, int(o.Candidates)):
        Dall[g], fall[g], s, _ = optimise(C, Dall[g], DR, o, streams(_rng.FINAL, 0, g + 1), pool, cache.fresh(), False)
        _add(st[g], s)
        st[g].objective = fall[g]
    info["seconds"] = time.perf_counter() - t_search    # of this search, all its stages
    log = [s for s in st if s is not None]
    cand = [{"D": Dall[g], "f": float(fall[g])} for g in distinct_best(Dall, fall, n)]
    if not cand:
        raise DceError("search:notIdentified", "No start produced a design that identifies all parameters. "
                       "Check for parameters without variation across alternatives (for example a main effect of a scenario variable), "
                       "for attributes that are perfectly related by the constraints, or increase the number of rows.")
    return cand, log, n_left_out, info
