"""search.localsearch against dd_localsearch (tests/reference/s2) and against plain evaluations of single moves.

MATLAB ran dd_localsearch from the random design of a case and from a start
of dd_initial, and wrote the design it reached, the counts and the order of
the columns in every pass. Python gets the same start and the same column
orders. With MATLAB's row hash in place of exact row codes it follows the same
path unless two moves have the same objective and rounding decides between
them; the tests say how often that happens and bound the difference.
"""
import copy
import math
import time
from functools import lru_cache

import numpy as np
import pytest

import reference as ref
import s2_common as s2
from dcedesign.compile import compile_spec
from dcedesign.crit import crit, grad_is_bound
from dcedesign.draws import draws
from dcedesign.feasible import dups, rowok
from dcedesign.info import rowinfo
from dcedesign.options import make_options
from dcedesign.regressors import X
from dcedesign.rng import START, stream
from dcedesign.search.localsearch import RowCodes, SearchCache, SearchStats, local_search

pytestmark = pytest.mark.skipif(not s2.have(), reason="tests/reference/s2 is missing: run dce_dev_reference('Only', '^s2$') in MATLAB")
RECS = s2.records("localsearch")
IDS = ["%02d-%s-%s%s" % (i, r["id"], r["start"], "-quick" if r["quick"] else "") for i, r in enumerate(RECS)]
KICKS = s2.records("kicks")


@lru_cache(maxsize=None)
def run(i: int, matlab_hash: bool):
    """Record i searched in Python with the column orders of MATLAB: (C, DR, o, D, obj, st, looks)."""
    rec = RECS[i]
    C, DR, o = s2.setup(rec)
    cache = SearchCache(C, s2.matlab_hash(C) if matlab_hash else None)
    looks: list = []
    D, obj, st, _ = local_search(C, s2.levels(rec["D0"]), DR, o, s2.Replay(s2.levels(rec["perms"])), cache, rec["quick"], trace=looks)
    return C, DR, o, D, obj, st, looks


def check_design(C, DR, D, obj, start):
    """What must hold for every design a search returns."""
    assert rowok(C, D).all() and not dups(C, D).any()
    assert s2.out_of_bounds(C, D) <= s2.out_of_bounds(C, start)
    assert ref.close(obj, s2.objective(C, D, DR), rtol=1e-10)      # the running objective is the objective of the design


# ---------------------------------------------------------------------------- the same path as MATLAB
@pytest.mark.parametrize("i", range(len(RECS)), ids=IDS)
def test_follows_matlab(i):
    rec = RECS[i]
    C, DR, o, D, obj, st, _ = run(i, True)
    start = s2.levels(rec["D0"])
    check_design(C, DR, D, obj, start)
    assert obj <= rec["f0"] * (1 + 1e-12) and not st.timedOut
    if np.array_equal(D, s2.levels(rec["D1"])):
        assert ref.close(obj, rec["objective"], rtol=1e-10)
        assert st.moves == rec["moves"] and st.passes == rec["passes"]
    else:
        # two moves with the same objective, and rounding chose the other one: another local optimum
        assert obj <= rec["objective"] * 1.05


def test_path_and_quality_summary():
    """How often the design is MATLAB's, and how the objectives compare when rows are compared exactly (the default)."""
    same = sum(np.array_equal(run(i, True)[3], s2.levels(r["D1"])) for i, r in enumerate(RECS))
    counts = sum(np.array_equal(run(i, True)[3], s2.levels(r["D1"])) and run(i, True)[5].evaluations == r["evaluations"]
                 for i, r in enumerate(RECS))
    assert same >= 0.9 * len(RECS), "the search left MATLAB's path in %d of %d cases" % (len(RECS) - same, len(RECS))
    assert counts >= 0.85 * len(RECS)
    ratio = np.array([run(i, False)[4] / r["objective"] for i, r in enumerate(RECS)])
    for i, r in enumerate(RECS):
        C, DR, o, D, obj, st, _ = run(i, False)
        check_design(C, DR, D, obj, s2.levels(r["D0"]))
    better = int((ratio < 1 - 1e-9).sum())
    worse = int((ratio > 1 + 1e-9).sum())
    print("\nlocal search from MATLAB's starts, exact row codes: %d cases, same objective %d, better %d, worse %d, "
          "median ratio %.6f, largest %.6f, smallest %.6f; with MATLAB's hash the same design in %d, the same counts in %d"
          % (len(RECS), len(RECS) - better - worse, better, worse, np.median(ratio), ratio.max(), ratio.min(), same, counts))
    assert np.median(ratio) <= 1 + 1e-9 and ratio.max() <= 1.05          # PLAN section 6: median 1.01, no case above 1.05


def test_ranking_on_few_draws_follows_matlab():
    """With many prior draws and many promising moves the search ranks the moves on ScreenDraws draws first.

    The last records of the reference were made to do so (large ScreenTop, FullCheck, a median over the
    draws): the counts of evaluated moves, which include the screening, are MATLAB's.
    """
    screened = 0
    for i, rec in enumerate(RECS):
        if rec["options"]["ScreenTop"] < 12:
            continue
        C, DR, o, D, obj, st, looks = run(i, True)
        n = sum(1 for t in looks if t["lb"] is None and math.isfinite(t["obj"]))
        if n:
            assert st.evaluations > sum(len(t["f"]) for t in looks)        # moves counted for the screening too
        if np.array_equal(D, s2.levels(rec["D1"])):
            screened += n
            assert st.evaluations == rec["evaluations"] and st.moves == rec["moves"]
    assert screened >= 20


# ---------------------------------------------------------------------------- single moves
def by_foundation(C, DR, D, moves, full=False):
    """Objective after each move, from regressors.X, info.rowinfo and crit.crit only.

    full: every design after a move is evaluated from nothing. Otherwise the
    information of the two rows that change is exchanged in the sum over
    rows (the same number to rounding; for the checks over thousands of moves).
    """
    if full:
        return np.array([s2.objective(C, s2.apply_move(D, mv), DR) for mv in moves])
    f = np.zeros(len(moves))
    for m, Mm in enumerate(C.model):
        if C.w[m] <= 0:
            continue
        Is = rowinfo(Mm, X(Mm, D), DR[m])
        It = Is.sum(axis=0)
        In = np.empty((len(moves),) + It.shape)
        for q, mv in enumerate(moves):
            rows = [mv[1]] if mv[2] is None else [mv[1], mv[2]]
            new = rowinfo(Mm, X(Mm, s2.apply_move(D, mv)[rows]), DR[m])
            In[q] = It + (new.sum(axis=0) - Is[rows].sum(axis=0))
        f += C.w[m] * crit(In, Mm, C.criterion)[0]
    return f


def first(name, start="initial", **options):
    for i, r in enumerate(RECS):
        if r["id"] == name and r["start"] == start and all(r["options"][k] == v for k, v in options.items()) and not r["quick"]:
            return i
    raise KeyError(name)


MOVE_CASES = [("base3", "random"), ("criterion_a", "initial"), ("exclude_known", "random"), ("exclude_nuisance", "initial"),
              ("two_models", "random"), ("frequency_rules", "random"), ("balance_none_maxprob", "random"), ("units", "random"),
              ("three_factors", "initial"), ("water_main_bayes", "initial"), ("bayes_median_uniform", "initial"),
              ("task_t06_constraints", "random"), ("task_t23_large", "initial")]


@pytest.mark.parametrize("name, start", MOVE_CASES, ids=["%s-%s" % c for c in MOVE_CASES])
def test_every_look_at_a_column(name, start):
    """The objective the search computes for a move is that of the design after the move; every accepted move keeps the rules."""
    i = first(name, start)
    C, DR, o, D1, obj1, st, looks = run(i, False)
    exact = all(grad_is_bound(Mm) for Mm in C.model)
    assert sum(len(t["f"]) for t in looks) <= st.evaluations        # screening on a few draws is counted too
    assert sum(t["best"] is not None for t in looks) == st.moves
    checked = 0
    for q, t in enumerate(looks):
        D = t["D"]
        moves = [(t["k"], a, None if b < 0 else b, None if b >= 0 else lev) for a, b, lev in t["moves"]]
        f = np.array(t["f"])
        if checked < 250 and moves:                                 # the first looks in full; later ones only the move taken
            # the change of the criterion that the search computes is the difference of two full evaluations
            want = by_foundation(C, DR, D, moves, full=True)
            assert ref.close(f, want, rtol=1e-9), (q, ref.explain(f, want))
            assert ref.close(t["obj"], s2.objective(C, D, DR), rtol=1e-10)
            checked += len(moves)
            allowed = set(s2.moves_of(C, D))
            assert set(moves) <= allowed                            # only moves that the rules allow are evaluated
            if exact and t["lb"] is not None:
                assert np.all(f >= t["lb"][:f.size] - 1e-9 * t["obj"])      # the first-order value is a lower bound
                assert np.all(np.diff(t["lb"]) >= 0)
        if t["best"] is None:
            continue
        s1, s2_, lev, fb = t["best"]
        mv = (t["k"], s1, None if s2_ < 0 else s2_, None if s2_ >= 0 else lev)
        assert fb == f.min() and fb < t["obj"] * (1 - o.Tol)        # the best of those evaluated, and an improvement
        after = s2.apply_move(D, mv)
        assert rowok(C, after).all() and not dups(C, after).any()
        assert s2.out_of_bounds(C, after) <= s2.out_of_bounds(C, D)
        nxt = looks[q + 1]["D"] if q + 1 < len(looks) else D1
        assert np.array_equal(after, nxt)
        if q + 1 < len(looks):
            assert ref.close(looks[q + 1]["obj"], fb, rtol=1e-12)
    assert checked > 0


def local_optimum(C, DR, o, D, obj):
    moves = list(s2.moves_of(C, D))
    if not moves:
        return True
    return by_foundation(C, DR, D, moves).min() >= obj * (1 - o.Tol) * (1 - 1e-9)


# searches that ended with a look at every move that could improve: fixed priors, or FullCheck
CONVERGED = [i for i, r in enumerate(RECS) if not r["quick"]
             and (r["options"]["FullCheck"] or (max(ref.vec(r["R"])) == 1 and "midmean" not in r["stat"]))]


@pytest.mark.parametrize("i", CONVERGED[::3], ids=[IDS[i] for i in CONVERGED[::3]])
def test_converged_design_admits_no_improving_move(i):
    """After the wide pass no swap and no level change that MATLAB would try lowers the objective (every third record)."""
    C, DR, o, D, obj, st, _ = run(i, False)
    assert st.passes < o.MaxPasses
    assert local_optimum(C, DR, o, D, obj)


def test_matlab_optimum_is_a_fixed_point():
    """A design that dd_localsearch returned after its wide pass comes back unchanged, whatever the column order.

    Not where MATLAB's hash took two different rows for the same one and so
    left an improving move out (exact codes find it); that must stay rare.
    """
    moved = []
    for i in CONVERGED:
        rec = RECS[i]
        C, DR, o = s2.setup(rec)
        D1 = s2.levels(rec["D1"])
        D, obj, st, _ = local_search(C, D1, DR, o, np.random.default_rng(i), None, False)
        if st.moves:
            moved.append(IDS[i])
            assert obj < rec["objective"]
        else:
            assert np.array_equal(D, D1) and ref.close(obj, rec["objective"], rtol=1e-10) and st.passes == 2
    assert len(moved) <= 0.1 * len(CONVERGED), moved


# ---------------------------------------------------------------------------- the cache, rounds of perturbation
@pytest.mark.parametrize("rec", KICKS, ids=[r["id"] for r in KICKS])
def test_rounds_with_cache_follow_matlab(rec):
    """Searches from perturbed designs with the column information passed on, as dd_search runs them."""
    C, DR, o = s2.setup(rec)
    n = min(rec["rounds"], 6 if rec["id"] == "task_t23_large" else 12)      # all rounds: the benchmark of the work package
    Dk = np.transpose(s2.levels(rec["Dk"]), (2, 0, 1))
    Dend = np.transpose(s2.levels(rec["Dend"]), (2, 0, 1))
    fm, moves = ref.vec(rec["f"]), ref.vec(rec["moves"])
    cache = SearchCache(C, s2.matlab_hash(C))
    plain = SearchCache(C)
    same = 0
    for q in range(n):
        D, obj, st, cache = local_search(C, Dk[q], DR, o, s2.Replay(s2.levels(rec["perms"][q])), cache, True)
        check_design(C, DR, D, obj, Dk[q])
        if np.array_equal(D, Dend[q]):
            same += 1
            assert ref.close(obj, fm[q], rtol=1e-10) and st.moves == moves[q]
        else:
            assert obj <= fm[q] * 1.05
        if q < 8:
            # the cache changes nothing: the same search without it, and with a cache that other searches have used
            perms = s2.levels(rec["perms"][q])
            a = local_search(C, Dk[q], DR, o, s2.Replay(perms), None, True)
            b = local_search(C, Dk[q], DR, o, s2.Replay(perms), plain, True)
            plain = b[3]
            assert np.array_equal(a[0], b[0]) and a[1] == b[1] and a[2] == b[2]
    assert same >= 0.9 * n


# ---------------------------------------------------------------------------- options and special cases
def small(name="base3", start="initial"):
    rec = RECS[first(name, start)]
    C, DR, o = s2.setup(rec)
    return rec, C, DR, o, s2.levels(rec["D0"])


def test_start_is_not_changed_and_stats():
    rec, C, DR, o, D0 = small()
    keep = D0.copy()
    D, obj, st, cache = local_search(C, D0, DR, o, stream(1, START, 0, 1))
    assert np.array_equal(D0, keep) and isinstance(st, SearchStats) and isinstance(cache, SearchCache)
    assert st.moves > 0 and st.passes >= 2 and st.evaluations >= st.moves and obj < rec["f0"]
    again = local_search(C, D0, DR, o, stream(1, START, 0, 1))
    assert np.array_equal(again[0], D) and again[1] == obj and again[2] == st          # the seed decides everything
    other = local_search(C, D0, DR, o, stream(2, START, 0, 1))
    check_design(C, DR, other[0], other[1], D0)


def test_quick_leaves_out_the_wide_pass():
    rec, C, DR, o, D0 = small("task_t01_basic_sq")
    perms = [np.arange(C.K)] * 40
    full = local_search(C, D0, DR, o, s2.Replay(perms), None, False)
    quick = local_search(C, D0, DR, o, s2.Replay(perms), None, True)
    assert quick[2].passes <= full[2].passes - 1 and quick[2].evaluations < full[2].evaluations
    assert full[1] <= quick[1]


def test_max_passes_and_deadline():
    rec, C, DR, o, D0 = small("task_t01_basic_sq", "random")
    one = copy.copy(o)
    one.MaxPasses = 1
    D, obj, st, _ = local_search(C, D0, DR, one, s2.Replay(s2.levels(rec["perms"])))
    assert st.passes == 1 and not st.timedOut
    check_design(C, DR, D, obj, D0)
    late = copy.copy(o)
    late.deadline = time.time() - 1
    D, obj, st, _ = local_search(C, D0, DR, late, s2.Replay(s2.levels(rec["perms"])))
    assert st.timedOut and st.passes == 1          # the time is looked at after a pass that improved the design
    check_design(C, DR, D, obj, D0)


def test_model_without_weight_is_ignored():
    rec, C, DR, o, D0 = small("two_models", "random")
    perms = s2.levels(rec["perms"])
    C1 = copy.copy(C)
    C1.w = np.array([C.w[0], 0.0])
    a = local_search(C1, D0, DR, o, s2.Replay(perms))
    C2 = copy.copy(C)
    C2.model, C2.M, C2.w = [C.model[0]], 1, C.w[:1]
    b = local_search(C2, D0, DR[:1], o, s2.Replay(perms))
    assert np.array_equal(a[0], b[0]) and a[1] == b[1] and a[2] == b[2]
    both = local_search(C, D0, DR, o, s2.Replay(perms))
    assert ref.close(both[1], s2.objective(C, both[0], DR), rtol=1e-10)
    # a cache that was filled for one model is not used for two
    again = local_search(C, D0, DR, o, s2.Replay(perms), local_search(C1, D0, DR, o, s2.Replay(perms), SearchCache(C, max_tasks=0))[3])
    assert np.array_equal(again[0], both[0]) and again[1] == both[1]


def test_start_that_identifies_nothing():
    """From a design without information (objective Inf) the search takes the first move that gives a finite objective."""
    rec, C, DR, o, D0 = small("frequency_rules", "random")
    C = copy.copy(C)
    C.unique, C.dom = False, []
    C.lo = [np.zeros_like(v) for v in C.lo]
    C.hi = [np.full_like(v, C.S) for v in C.hi]
    D0 = D0.copy()
    D0[:, [0, 3]] = 0                       # the first attribute is the same in both alternatives of every task
    assert not math.isfinite(s2.objective(C, D0, DR))
    looks: list = []
    D, obj, st, _ = local_search(C, D0, DR, o, np.random.default_rng(3), trace=looks)
    assert math.isfinite(obj) and st.moves > 0
    assert ref.close(obj, s2.objective(C, D, DR), rtol=1e-10)
    assert looks[0]["lb"] is None and not math.isfinite(looks[0]["obj"])


def one_column_spec():
    return {"alternatives": ["a", "none"], "rows": 6, "attributes": {"x": [1, 2, 3, 4]}, "balance": "none",
            "model": {"type": "mnl", "utility": {"a": "asc + b_x.dummy*x"}, "priors": {"asc": 0.2, "b_x": [0.3, 0.5, 0.9]}},
            "unique": False}


def test_single_column_is_searched():
    """MATLAB never fills its column information when there is one design column; Python searches it (level changes)."""
    C = compile_spec(one_column_spec())
    assert C.K == 1
    DR, C = draws(C, 1, 1, 1)
    o = make_options(None)
    D0 = np.array([[0], [0], [0], [1], [2], [3]])
    D, obj, st, _ = local_search(C, D0, DR, o, np.random.default_rng(1))
    assert st.moves > 0 and obj < s2.objective(C, D0, DR)
    assert ref.close(obj, s2.objective(C, D, DR), rtol=1e-10)
    assert local_optimum(C, DR, o, D, obj)


def wide_spec(n_attr=17):
    """Two alternatives with 17 attributes of four levels: 4^34 possible tasks, more than fit into one 62-bit code."""
    names = ["x%d" % i for i in range(n_attr)]
    u = " + ".join("b%d*%s" % (i, n) for i, n in enumerate(names))
    return {"alternatives": ["a", "b"], "rows": 20, "attributes": {n: [0, 1, 2, 3] for n in names},
            "model": {"type": "mnl", "utility": {"a": u, "b": u}, "priors": {"b%d" % i: 0.1 * (1 + i % 3) for i in range(n_attr)}}}


def test_codes_of_rows():
    C = compile_spec(wide_spec())
    codes = RowCodes(C)
    assert codes.words == 2 and len(codes.mirror) == 1
    rng = np.random.default_rng(0)
    D = rng.integers(0, 4, (50, C.K))
    D[7] = D[3]
    Dm = D.copy()
    Dm[:, :17], Dm[:, 17:] = D[:, 17:], D[:, :17]              # the mirror image: the two alternatives exchanged
    Dm[9] = D[4]
    a, b, c = codes.dense([codes.of(D), codes.of(Dm), codes.of(D, codes.mirror[0])])
    for i in range(50):
        for j in range(50):
            assert (a[i] == a[j]) == np.array_equal(D[i], D[j])
            assert (a[i] == b[j]) == np.array_equal(D[i], Dm[j])
    assert np.array_equal(b, np.where(np.arange(50) == 9, b, c))    # the mirror weights give the code of the mirror image
    C1 = s2.compiled("base3")
    one = RowCodes(C1)
    assert one.words == 1
    T = ref.all_tasks(C1.L)
    assert np.unique(one.of(T)).size == T.shape[0]                  # every task has a code of its own


def test_search_with_codes_of_several_words():
    C = compile_spec(wide_spec())
    DR, C = draws(C, 1, 1, 1)
    o = make_options(None)
    rng = np.random.default_rng(5)
    D0 = np.column_stack([rng.permutation(np.repeat(np.arange(4), 5)) for _ in range(C.K)])
    assert rowok(C, D0).all() and not dups(C, D0).any()
    D, obj, st, cache = local_search(C, D0, DR, o, np.random.default_rng(1), None, True)
    assert cache.codes.words == 2 and st.moves > 0
    check_design(C, DR, D, obj, D0)
    assert s2.out_of_bounds(C, D) == 0


def test_table_of_tasks_changes_nothing():
    """Small specifications read everything about tasks from a table of all tasks: the same search, bit for bit."""
    for name in ("base3", "two_models", "frequency_rules", "water_main_bayes", "task_t19_maxprob", "scenario"):
        rec, C, DR, o, D0 = small(name, "random")
        perms = s2.levels(rec["perms"])
        a = local_search(C, D0, DR, o, s2.Replay(perms), SearchCache(C, max_tasks=0))
        b = local_search(C, D0, DR, o, s2.Replay(perms), SearchCache(C))
        assert a[3].table is None and b[3].table is not None
        assert np.array_equal(a[0], b[0]) and a[1] == b[1] and a[2] == b[2]
        # a cache for another design shares the table and nothing that belongs to the design
        other = b[3].fresh()
        assert other.table is b[3].table and all(q is None for q in other.cols)
        c = local_search(C, D0, DR, o, s2.Replay(perms), other)
        assert np.array_equal(c[0], b[0]) and c[1] == b[1]
    rec, C, DR, o, D0 = small("task_t23_large")
    assert local_search(C, D0, DR, o, np.random.default_rng(0), None, True)[3].table is None     # 8e7 tasks: no table
    rec, C, DR, o, D0 = small("task_t08_labelled")
    assert SearchCache(C).tasks(C, DR, [0]) is not None and SearchCache(C, max_tasks=4000).tasks(C, DR, [0]) is None


def test_without_column_cache(monkeypatch):
    """Problems whose column information would need more than about 0.5 GB compute every column at every look: the same search."""
    import dcedesign.search.localsearch as ls

    for name in ("base3", "water_main_bayes", "task_t23_large"):
        rec, C, DR, o, D0 = small(name, "random")
        perms = s2.levels(rec["perms"])
        a = local_search(C, D0, DR, o, s2.Replay(perms), SearchCache(C, max_tasks=0), True)
        monkeypatch.setattr(ls, "CACHE_CELLS", 0)
        b = local_search(C, D0, DR, o, s2.Replay(perms), SearchCache(C, max_tasks=0), True)
        monkeypatch.undo()
        assert all(q is None for q in b[3].cols) and any(q is not None for q in a[3].cols)
        assert np.array_equal(a[0], b[0]) and a[1] == b[1] and a[2] == b[2]
