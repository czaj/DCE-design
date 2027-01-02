"""``search.multistart`` against MATLAB's dd_search, and the rules of its schedules.

* tests/reference/s4/schedule.json: the whole numbers of the schedules (rounds
  per stage with MATLAB's rounding, batches, reference searches).
* tests/reference/s4/search.json: dd_search called as dce_design calls it, for
  the 43 specifications with one multinomial logit and fixed priors (three
  starts and twelve rounds; two starts without rounds): every distinct design
  with its objective, the log of every start, the schedule. Python must
  return the same, start for start, unless a tie decided (test_s4_design.py
  explains the rule).
* Properties that need no MATLAB: the order of ``distinct_best``, the adaptive
  schedule with scripted rounds, starts that cannot be built, checkpoints,
  numpy's generators in place of MATLAB's.
"""
import json
import math
import os
import time

import numpy as np
import pytest

import importlib

import reference as ref
import s4_common as s4
from dcedesign import rng
from dcedesign._mrg import matlab_generator
from dcedesign.compile import compile_spec
from dcedesign.errors import DceError
from dcedesign.options import make_options
from dcedesign.search import multistart
from dcedesign.search.localsearch import SearchStats
from dcedesign.search.multistart import (adaptive_constants, distinct_best, first_starts, halving_stages, matlab_streams,
                                         multistart_search, numpy_streams)

dd = importlib.import_module("dcedesign.design")         # the module (dcedesign.design is the function)

SEARCH = s4.runs("search")
#: searches that met a tie in this session
OUTCOME: dict = {}


def slow(request) -> bool:
    return "slow" in (request.config.getoption("markexpr") or "") or os.environ.get("DCE_SLOW") == "1"


def setup(spec: dict, **options):
    C = compile_spec(spec)
    o = make_options(C.spec, Verbose=0, **options)
    Cs, DR, pool, method, _ = dd.prepare_search(C, o)
    return C, Cs, DR, o, pool, method


# ----------------------------------------------------------------------------- the whole numbers of the schedules
@pytest.mark.skipif(not s4.have("schedule"), reason="tests/reference/s4/schedule.json is missing")
def test_schedule_numbers():
    g = s4.load("schedule")
    kicks = ref.arr(g["Kicks"]).ravel().astype(int)
    stage = ref.arr(g["stage"]).astype(int)
    idle = ref.arr(g["idleMax"])
    assert {0, 1, 2, 10, 50, 240, 960} <= set(kicks.tolist())
    for i, k in enumerate(kicks):
        st = halving_stages(int(k))
        assert st == stage[i].tolist(), k
        assert sum(st) == k
        assert [max(15, s / 2) for s in st] == idle[i].tolist()
        batch, idle_max, budget = adaptive_constants(int(k))
        assert batch == ref.arr(g["batch"]).ravel()[i] and idle_max == 3 * batch and budget == 2 * k
        assert dd.reference_kicks(int(k)) == ref.arr(g["referenceKicks"]).ravel()[i]
        assert dd.heavy_kicks(int(k)) == ref.arr(g["heavyKicks"]).ravel()[i]
    # halves are rounded away from zero, not to even: Kicks = 2, 10 and 50 show it
    assert halving_stages(2) == [1, 0, 1] and halving_stages(10) == [3, 2, 5] and halving_stages(50) == [13, 12, 25]
    for i, r in enumerate(ref.arr(g["Restarts"]).ravel().astype(int)):
        assert dd.reference_starts(int(r)) == ref.arr(g["referenceStarts"]).ravel()[i]
        assert dd.surrogate_starts(int(r)) == ref.arr(g["surrogateStarts"]).ravel()[i]
        assert first_starts(int(r)) == ref.arr(g["firstStarts"]).ravel()[i]


# ----------------------------------------------------------------------------- dd_search
def compare_search(rec: dict) -> str:
    C, Cs, DR, o, pool, method = setup(s4.spec_of(rec), **s4.options_of(rec))
    assert C.hash == rec["hash"]
    assert method == rec["method"] and o.Restarts == rec["Restarts"] and o.Kicks == rec["Kicks"]
    assert (0 if pool is None else pool.n) == rec["candidatePool"]
    cand, log, n_left, info = multistart_search(Cs, o, None, DR=DR, pool=pool)
    assert n_left == rec["nLeftOut"] == 0
    assert list(info) == list(rec["info"]) and info["schedule"] == rec["info"]["schedule"]
    assert len(log) == ref.arr(rec["log"]["objective"]).size
    f = ref.arr(rec["f"]).ravel()
    lm = {k: ref.arr(v).ravel() for k, v in rec["log"].items()}
    same = (len(cand) == f.size and ref.close([c["f"] for c in cand], f, rtol=1e-9)
            and all(np.array_equal(c["D"], ref.arr(D).astype(np.int64) - 1) for c, D in zip(cand, rec["D"]))
            and all(np.array_equal([getattr(s, k) for s in log], lm[k]) for k in ("passes", "evaluations", "moves", "rowMoves", "kicks"))
            and ref.close([s.objective for s in log], lm["objective"], rtol=1e-9) and s4.untimed(info) == s4.untimed(rec["info"]))
    assert isinstance(info["seconds"], float) and info["seconds"] >= 0 and rec["info"]["seconds"] >= 0
    # what holds on any path: the designs are distinct, sorted by objective, feasible, and the log adds up
    fs = [c["f"] for c in cand]
    assert fs == sorted(fs) and all(math.isfinite(v) for v in fs)
    keys = {s4.sorted_rows(c["D"]).tobytes() for c in cand}
    assert len(keys) == len(cand)
    assert info["kickRounds"] == sum(s.kicks for s in log) and len(cand) <= len(log)
    if same:
        return "same"
    with s4.count_ties() as n:
        cand2 = multistart_search(Cs, o, None, DR=DR, pool=pool)[0]
    assert all(np.array_equal(a["D"], b["D"]) for a, b in zip(cand, cand2)), "not reproducible"
    close_starts = np.sort(np.array([s.objective for s in log]))
    tied = bool(np.any(np.diff(close_starts) <= s4.TIE * np.abs(close_starts[:-1])))
    assert n["objective"] + n["order"] > 0 or tied, "another path than MATLAB's and no tie in the search"
    assert cand[0]["f"] <= 1.05 * f[0]
    return "tie"


#: in the default run: the searches without rounds of every third specification, and five with rounds
QUICK = ([r for i, r in enumerate(SEARCH) if r["options"]["Kicks"] == 0 and i % 10 == 1]
         + [r for r in SEARCH if r["options"]["Kicks"] > 0 and r["id"] in ("base3", "frequency_rules", "exclude_known", "constraint_operators")])


@pytest.mark.parametrize("rec", QUICK, ids=s4.label)
def test_search_is_matlabs(rec):
    OUTCOME[s4.label(rec)] = compare_search(rec)


@pytest.mark.slow
@pytest.mark.parametrize("rec", [r for r in SEARCH if r not in QUICK], ids=s4.label)
def test_search_is_matlabs_tasks(rec, request):
    if not slow(request):
        pytest.skip("slow: run with -m slow or DCE_SLOW=1")
    OUTCOME[s4.label(rec)] = compare_search(rec)


def test_most_searches_follow_matlab():
    if not OUTCOME:
        pytest.skip("no search was run")
    same = sum(v == "same" for v in OUTCOME.values())
    print("\nM1-S4, dd_search: %d of %d searches are MATLAB's start for start; a tie in: %s"
          % (same, len(OUTCOME), ", ".join(sorted(k for k, v in OUTCOME.items() if v != "same"))))
    assert same >= 0.75 * len(OUTCOME)


# ----------------------------------------------------------------------------- distinct_best
def test_distinct_best():
    A = np.array([[0, 1], [1, 0], [2, 2]])
    B = A[[2, 0, 1]]                    # the same tasks in another order: not distinct
    Cc = np.array([[0, 1], [1, 1], [2, 2]])
    Dall = [A, B, Cc, None, A.copy()]
    fall = np.array([2.0, 1.0, 2.0, math.inf, 0.5])
    assert distinct_best(Dall, fall, 5) == [4, 2]           # start 4 first; 1 and 0 repeat its design; 3 has no objective
    assert distinct_best(Dall, fall, 1) == [4]
    assert distinct_best(Dall, fall, 0) == []
    fall = np.array([1.0, 3.0, 1.0, math.inf, 3.0])         # equal objectives: the lower start number first
    assert distinct_best(Dall, fall, 5) == [0, 2]
    assert distinct_best([None, None], np.array([math.inf, math.nan]), 3) == []
    assert distinct_best([A, Cc], np.array([math.nan, 1.0]), 3) == [1]      # NaN sorts last and ends the list


# ----------------------------------------------------------------------------- the adaptive schedule with scripted rounds
def scripted(monkeypatch, improve: bool) -> list:
    """Replace kick_rounds by rounds that never improve a design, or that improve it by 0.1% every time.

    Returns the list that receives (rounds asked for, idle rounds at the start, idle_max) of every call.
    """
    calls = []

    def fake(C, D, f, s, DR, o, rng_, pool, n, idle, idle_max, cache=None, check=None):
        calls.append((n, idle, idle_max))
        for _ in range(int(n)):
            s.kicks += 1
            idle += 1
            if improve:
                f = f * 0.999
                idle = 0
            elif idle >= idle_max:
                break
        s.objective = f
        return D, f, s, idle

    monkeypatch.setattr(multistart, "kick_rounds", fake)
    return calls


def test_adaptive_schedule_rules(monkeypatch):
    C, Cs, DR, o, pool, _ = setup(ref.case("base3")["spec"], Seed=1, Restarts=6, Kicks=24, Schedule="adaptive", Extend=2)
    batch, idle_max, budget = adaptive_constants(24)
    assert (batch, idle_max, budget) == (4, 12, 48)
    # no chain ever improves: three batches of 4 rounds for the 4 chains use the budget; every chain is then idle
    # for idle_max rounds, so the search is not extended
    calls = scripted(monkeypatch, False)
    cand, log, _, info = multistart_search(Cs, o, None, DR=DR, pool=pool)
    assert s4.untimed(info) == {"schedule": "adaptive", "rounds": 3, "kickRounds": 48, "agreed": False, "extended": 0, "chains": 4}
    assert [c[0] for c in calls] == [batch] * 12 and all(c[2] == idle_max for c in calls)
    assert sorted(s.kicks for s in log) == [0, 0, 12, 12, 12, 12]      # two of the six starts were never developed
    # chains that improve in every round: the budget is used, extended Extend times by Kicks rounds, and after every
    # third batch the worst chain is dropped, down to two
    calls = scripted(monkeypatch, True)
    cand, log, _, info = multistart_search(Cs, o, None, DR=DR, pool=pool)
    assert s4.untimed(info) == {"schedule": "adaptive", "rounds": 8, "kickRounds": 96, "agreed": False, "extended": 2, "chains": 4}
    assert sorted(s.kicks for s in log) == [0, 0, 12, 24, 30, 30]
    assert [c[0] for c in calls] == [4] * 12 + [4] * 3 + [4] * 3 + [4] * 3 + [4] * 2 + [2] * 2
    # two chains at the same objective that have both stopped improving end the search ("agreed")
    monkeypatch.undo()
    real = multistart.optimise

    def same_objective(*a, **k):
        D, f, s, cache = real(*a, **k)
        return D, 1.0, s, cache

    monkeypatch.setattr(multistart, "optimise", same_objective)
    calls = scripted(monkeypatch, False)
    info = multistart_search(Cs, o, None, DR=DR, pool=pool)[3]
    assert info["agreed"] and info["rounds"] == 1 and info["kickRounds"] == 16


def test_halving_schedule_rules(monkeypatch):
    C, Cs, DR, o, pool, _ = setup(ref.case("base3")["spec"], Seed=1, Restarts=6, Kicks=50)
    calls = scripted(monkeypatch, False)
    cand, log, _, info = multistart_search(Cs, o, None, DR=DR, pool=pool)
    # 4, 2 and 1 chains with 13, 12 and 25 rounds; without a gain a chain stops after max(15, rounds / 2) idle rounds
    assert [c[0] for c in calls] == [13] * 4 + [12] * 2 + [25]
    assert [c[2] for c in calls] == [15] * 6 + [15]
    assert s4.untimed(info) == {"schedule": "halving", "rounds": 3, "kickRounds": 4 * 13 + 2 * 12 + 15, "agreed": False, "extended": 0,
                                "chains": 0}
    assert list(info)[-1] == "seconds"          # the time of the search, the last field as in MATLAB 0.6.0
    monkeypatch.undo()
    C, Cs, DR, o, pool, _ = setup(ref.case("base3")["spec"], Seed=1, Restarts=3, Kicks=1)
    calls = scripted(monkeypatch, False)
    info = multistart_search(Cs, o, None, DR=DR, pool=pool)[3]
    assert [c[0] for c in calls] == [1, 1] and info["rounds"] == 1      # stages of 0, 1 and 0 rounds: only the second runs


# ----------------------------------------------------------------------------- starts that cannot be built
def infeasible(only=None):
    real = multistart.initial_design
    n = {"calls": 0}

    def fake(C, g, check=None):
        n["calls"] += 1
        D = real(C, g, check)
        if only is None or n["calls"] in only:
            raise DceError("search:infeasible", "start %d cannot be built" % n["calls"])
        return D

    return fake, n


def test_starts_that_cannot_be_built(monkeypatch):
    spec = ref.case("base3")["spec"]
    C, Cs, DR, o, pool, _ = setup(spec, Seed=1, Restarts=6, Kicks=2)
    fake, n = infeasible(only={1, 4})                      # starts 1 and 4 fail: they are left out and counted
    monkeypatch.setattr(multistart, "initial_design", fake)
    cand, log, n_left, info = multistart_search(Cs, o, None, DR=DR, pool=pool)
    assert n_left == 2 and len(log) == 4 and n["calls"] == 6    # every start is built once (MATLAB builds the first ones twice)
    n["calls"] = 0
    result = dd.design(spec, Seed=1, Restarts=6, Kicks=2, Verbose=0)
    assert result["search"]["starts"] == 4
    assert result["notes"][-1] == ("2 of 6 starts were left out: no random design was found for them that satisfies the constraints "
                                   "together with the level frequencies.")
    # none of the first third of the starts, at least four: the error of the last one tried, at once
    monkeypatch.undo()
    fake, n = infeasible()
    monkeypatch.setattr(multistart, "initial_design", fake)
    C, Cs, DR, o, pool, _ = setup(spec, Seed=1, Restarts=15, Kicks=2)
    with pytest.raises(DceError) as err:
        multistart_search(Cs, o, None, DR=DR, pool=pool)
    assert err.value.identifier == "dce:search:infeasible" and err.value.message == "start 5 cannot be built" and n["calls"] == 5
    # with a starting design the search goes on from it alone
    start = ref.arr(ref.case("base3")["designs"][0]["levels"]).astype(np.int64) - 1
    n["calls"] = 0
    cand, log, n_left, info = multistart_search(Cs, o, start, DR=DR, pool=pool)
    assert n_left == 14 and len(log) == 1 and n["calls"] == 14
    # a reference search with fewer starts than the main search tries as many as the main search when none is built
    monkeypatch.undo()
    fake, n = infeasible(only={1, 2})
    monkeypatch.setattr(multistart, "initial_design", fake)
    C, Cs, DR, o, pool, _ = setup(spec, Seed=1, Restarts=6, Kicks=0)
    monkeypatch.setattr(multistart, "first_starts", lambda r: 0)       # without the first look at the starts
    cand, log, n_left, info = multistart_search(Cs, o, None, DR=DR, n_restarts=2, pool=pool)
    assert len(log) == 6 and n_left == 0 and n["calls"] == 8


def test_no_start_identifies_the_model(monkeypatch):
    C, Cs, DR, o, pool, _ = setup(ref.case("base3")["spec"], Seed=1, Restarts=2, Kicks=0)
    monkeypatch.setattr(multistart, "optimise", lambda C, D, DR, o, g, pool, cache, quick: (D, math.inf, SearchStats(), cache))
    with pytest.raises(DceError) as err:
        multistart_search(Cs, o, None, DR=DR, pool=pool)
    assert err.value.identifier == "dce:search:notIdentified"
    assert err.value.message.startswith("No start produced a design that identifies all parameters. Check for parameters without variation")


# ----------------------------------------------------------------------------- streams, defaults, checkpoints, time
def test_numpy_streams_give_other_designs_that_are_as_good():
    spec = ref.case("base3")["spec"]
    C, Cs, DR, o, pool, _ = setup(spec, Seed=1, Restarts=4, Kicks=12)
    a = multistart_search(Cs, o, None, DR=DR, pool=pool)[0]
    b = multistart_search(Cs, o, None, DR=DR, pool=pool, streams=numpy_streams(1))[0]
    c = multistart_search(Cs, o, None, DR=DR, pool=pool, streams=numpy_streams(1))[0]
    assert np.array_equal(b[0]["D"], c[0]["D"]) and b[0]["f"] == c[0]["f"]         # reproducible
    assert not np.array_equal(a[0]["D"], b[0]["D"])
    assert b[0]["f"] <= 1.05 * a[0]["f"] and a[0]["f"] <= 1.05 * b[0]["f"]
    assert multistart.default_streams is matlab_streams
    g = matlab_streams(2 ** 32 + 5)(rng.START, 0, 3)       # MATLAB refuses such a seed; here it is taken modulo 2^32
    assert g.random() == matlab_streams(5)(rng.START, 0, 3).random()
    # the substream numbers of dd_search
    for purpose, stage, index, sub in ((rng.START, 0, 7, 7), (rng.KICK, 2, 3, 2000003), (rng.FINAL, 0, 2, 4000002), (rng.MORE_DRAWS, 0, 0, 5000000)):
        assert matlab_streams(9)(purpose, stage, index).random() == matlab_generator(9, sub).random()


def test_defaults_are_filled_when_the_search_is_called_directly():
    C = compile_spec(ref.case("base3")["spec"])
    o = make_options(C.spec, Verbose=0, Restarts=2, Kicks=2)
    o.method = "swap"
    cand, log, n_left, info = multistart_search(C, o)       # without draws, pool or streams
    assert len(log) == 2 and n_left == 0 and math.isfinite(cand[0]["f"])
    o = make_options(C.spec, Verbose=0)
    o.method = "swap"
    dd.default_effort(C, C, [type("d", (), {"R": 1})()], o)
    assert (o.Restarts, o.Kicks, o.PanelPolish) == (dd.RESTARTS, dd.KICKS, 0)


def test_checkpoints(tmp_path):
    C, Cs, DR, o, pool, _ = setup(ref.case("base3")["spec"], Seed=1, Restarts=3, Kicks=4, Checkpoint=str(tmp_path / "run"))
    cand, log, _, _ = multistart_search(Cs, o, None, DR=DR, pool=pool)
    files = sorted(os.listdir(tmp_path))
    assert files == ["run_start001.json", "run_start002.json", "run_start003.json"]
    best = None
    for name in files:
        with open(tmp_path / name, encoding="utf-8") as f:
            q = json.load(f)
        assert set(q) == {"D", "f", "r"} and np.asarray(q["D"]).shape == (C.S, C.K) and np.min(q["D"]) >= 1
        if best is None or q["f"] < best["f"]:
            best = q
    # the files hold the design of every start after its last stage; the final look can still improve the best
    assert cand[0]["f"] <= best["f"] * (1 + 1e-12)


def test_time_limit():
    spec = ref.case("task_t01_basic_sq")["spec"]
    t = time.perf_counter()
    result = dd.design(spec, Seed=1, Restarts=3, Kicks=200, MaxTime=1e-3, Verbose=0)
    assert time.perf_counter() - t < 5
    assert result["search"]["timedOut"] is True
    assert result["notes"][-1] == "MaxTime (0.001 s) was reached; the design is the best found so far."
    assert result["search"]["schedule"]["kickRounds"] == 0      # every round was dropped; every start made its first pass
    assert all(a["text"] != "" for a in result["advice"]) and any(a["level"] == "warning" and a["topic"] == "search" for a in result["advice"])
