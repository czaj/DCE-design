"""The searches with the surrogates of a panel model: local search, rounds with the cache, row exchange.

tests/reference/l1/searches.json (refL1 of dce_dev_reference.m, work package M3-L1): MATLAB ran
dd_localsearch and dd_rowexchange with the surrogate (PanelSurrogate 'laplace') from given starts and
wrote the order of the columns, or of the rows, in every pass. Python gets the same start, the same
draws and the same orders, and should make the same moves. A tie between two moves, which rounding
decides, is the only reason left for another path; the tests say how often that happens. The last
local searches use the surrogates 'mnl' and 'rp' (a multinomial logit at the prior means, the
cross-sectional mixed logit) in place of the Laplace approximation.
"""
import dataclasses
import math
from functools import lru_cache

import numpy as np
import pytest

import l1_common as l1
import reference as ref
import s2_common as s2
import s3_common as s3
from dcedesign.crit import grad_is_bound
from dcedesign.feasible import dups, rowok
from dcedesign.search import rowexchange
from dcedesign.search.candidates import candidate_tasks, pool_of
from dcedesign.search.localsearch import SearchCache, local_search
from dcedesign.search.rowexchange import row_exchange

pytestmark = pytest.mark.skipif(not l1.have("searches.json"), reason="tests/reference/l1 is missing: run dce_dev_reference('Only', '^l1$') in MATLAB")
LOCAL = l1.searches("localsearch")
RUNS = [(i, q) for i, rec in enumerate(LOCAL) for q in range(len(rec["runs"]))]
RUN_IDS = ["%s-%s" % (LOCAL[i]["id"], LOCAL[i]["runs"][q]["start"]) for i, q in RUNS]
KICKS = l1.searches("kicks")
EXCHANGE = l1.searches("rowexchange")
XRUNS = [pytest.param(c, i, id="%s-%d" % (c["id"], i + 1)) for c in EXCHANGE for i in range(len(c["runs"]))]


@lru_cache(maxsize=None)
def setup(i: int):
    rec = LOCAL[i]
    C, Cs, DR, o = l1.search_setup(rec)
    w = rec["search"]
    assert (o.ScreenTop, o.ScreenDraws, bool(o.FullCheck), o.MaxPasses, o.Tol, o.KickSize) == (
        w["ScreenTop"], w["ScreenDraws"], w["FullCheck"], w["MaxPasses"], w["Tol"], w["KickSize"])
    return Cs, DR, o


@lru_cache(maxsize=None)
def run(i: int, q: int, matlab_hash: bool = True):
    """Run q of record i searched in Python with MATLAB's column orders: (Cs, DR, D, obj, st, looks)."""
    rec = LOCAL[i]
    r = rec["runs"][q]
    Cs, DR, o = setup(i)
    cache = SearchCache(Cs, s2.matlab_hash(Cs) if matlab_hash else None)
    looks: list = []
    D, obj, st, _ = local_search(Cs, l1.levels(r["D0"]), DR, o, s2.Replay(l1.levels(r["perms"])), cache, bool(rec["quick"]), trace=looks)
    return Cs, DR, D, obj, st, looks


def check_design(Cs, DR, D, obj, start):
    """What must hold for every design a search returns."""
    assert rowok(Cs, D).all() and not dups(Cs, D).any()
    assert s2.out_of_bounds(Cs, D) <= s2.out_of_bounds(Cs, start)
    assert ref.close(obj, l1.objective(Cs, D, DR), rtol=1e-10)      # the running objective is the objective of the design


# ---------------------------------------------------------------------------- local search
@pytest.mark.parametrize("i, q", RUNS, ids=RUN_IDS)
def test_local_search_follows_matlab(i, q):
    r = LOCAL[i]["runs"][q]
    Cs, DR, D, obj, st, _ = run(i, q)
    start = l1.levels(r["D0"])
    assert ref.close(l1.objective(Cs, start, DR), r["f0"], rtol=1e-10)
    assert ref.close(l1.objective(Cs, l1.levels(r["D1"]), DR), r["objective"], rtol=1e-10)      # MATLAB's design, evaluated here
    check_design(Cs, DR, D, obj, start)
    assert obj <= r["f0"] * (1 + 1e-12) and not st.timedOut
    if any(Mm.lap is not None for Mm in Cs.model):
        assert any(not grad_is_bound(Mm) for Mm in Cs.model)        # the first-order values only rank the moves
    if np.array_equal(D, l1.levels(r["D1"])):
        assert ref.close(obj, r["objective"], rtol=1e-10)
        assert st.moves == r["moves"] and st.passes == r["passes"]
    else:
        # two moves with the same objective, and rounding chose the other one: another local optimum
        assert obj <= r["objective"] * 1.08                         # the bound of PLAN section 6 for panel models


def test_local_search_summary():
    """How many searches end in MATLAB's design, and how the objectives compare when rows are compared exactly (the default)."""
    same = counts = 0
    for i, q in RUNS:
        r = LOCAL[i]["runs"][q]
        D, st = run(i, q)[2], run(i, q)[4]
        if np.array_equal(D, l1.levels(r["D1"])):
            same += 1
            counts += st.evaluations == r["evaluations"]
    ratio = []
    exact = RUNS[::2]                           # the searches from the random design, with exact row codes (the default)
    for i, q in exact:
        r = LOCAL[i]["runs"][q]
        Cs, DR, D, obj, st, _ = run(i, q, False)
        check_design(Cs, DR, D, obj, l1.levels(r["D0"]))
        ratio.append(obj / r["objective"])
    ratio = np.array(ratio)
    better = int((ratio < 1 - 1e-9).sum())
    worse = int((ratio > 1 + 1e-9).sum())
    print("\nlocal search with the surrogates from MATLAB's starts: %d searches; with MATLAB's row hash the same design in %d, "
          "the same number of evaluated moves in %d; with exact row codes (%d searches) the same objective in %d, better %d, worse %d, "
          "median ratio %.6f, largest %.6f, smallest %.6f"
          % (len(RUNS), same, counts, len(exact), len(exact) - better - worse, better, worse, np.median(ratio), ratio.max(), ratio.min()))
    assert same >= 0.9 * len(RUNS), "the search left MATLAB's path in %d of %d searches" % (len(RUNS) - same, len(RUNS))
    assert counts >= 0.85 * len(RUNS)
    assert np.median(ratio) <= 1 + 1e-9 and ratio.max() <= 1.08


def test_ranking_on_few_draws():
    """With many coefficient draws the search ranks the moves of a column on the first ScreenDraws draws.

    For a Laplace surrogate these are the first columns of the draws: lapinfo then gives one average, or
    one per prior draw when the number is a multiple of the prior draws. The counts of evaluated moves,
    which include the ranking, are MATLAB's.
    """
    screened = 0
    kinds = set()
    for i, q in RUNS:
        rec = LOCAL[i]
        Cs, DR, o = setup(i)
        Rmax = max(d.R for d in DR)
        batch = max(8, 4000 // Rmax)
        if min(Rmax, o.ScreenDraws) >= Rmax or 16 * o.ScreenTop <= batch or all(Mm.lap is None for Mm in Cs.model):
            continue                                        # no look at a column can have more moves than one batch
        r = rec["runs"][q]
        Cs, DR, D, obj, st, looks = run(i, q)
        n = sum(1 for t in looks if t["lb"] is None and math.isfinite(t["obj"]))
        if n:
            assert st.evaluations > sum(len(t["f"]) for t in looks)        # moves counted for the ranking too
            lap = next(Mm.lap for Mm in Cs.model if Mm.lap is not None)
            kinds.add("one average" if o.ScreenDraws % lap.nOut else "an average per prior draw")
        if np.array_equal(D, l1.levels(r["D1"])):
            screened += n
            assert st.evaluations == r["evaluations"] and st.moves == r["moves"]
    assert screened >= 20 and kinds == {"one average", "an average per prior draw"}


@pytest.mark.parametrize("i, q", RUNS[::5], ids=RUN_IDS[::5])
def test_every_look_at_a_column(i, q):
    """The objective the search computes for a move is that of the design after the move, evaluated from nothing."""
    r = LOCAL[i]["runs"][q]
    Cs, DR, D, obj, st, looks = run(i, q)
    checked = 0
    for t in looks:
        if t["best"] is None:
            continue
        s1, s2_, level, fb = t["best"]
        Dn = t["D"].copy()
        k = t["k"]
        if s2_ >= 0:
            Dn[s1, k], Dn[s2_, k] = t["D"][s2_, k], t["D"][s1, k]
        else:
            Dn[s1, k] = level
        assert ref.close(l1.objective(Cs, Dn, DR), fb, rtol=1e-9)
        assert fb < t["obj"] * (1 - 1e-9) or not math.isfinite(t["obj"])
        assert fb <= min(t["f"]) * (1 + 1e-12)                      # the best of the moves that were evaluated
        checked += 1
    assert checked == st.moves


# ---------------------------------------------------------------------------- rounds of perturbation with the cache
@pytest.mark.parametrize("rec", KICKS, ids=[r["id"] for r in KICKS])
def test_rounds_with_cache_follow_matlab(rec):
    """Searches from perturbed designs with the column information passed on, as dd_search runs them."""
    C, Cs, DR, o = l1.search_setup(rec)
    n = min(rec["rounds"], 6 if max(d.R for d in DR) > 100 else 12)        # all rounds: the benchmark of the work package
    Dk = np.transpose(l1.levels(rec["Dk"]), (2, 0, 1))
    Dend = np.transpose(l1.levels(rec["Dend"]), (2, 0, 1))
    fm, moves = ref.vec(rec["f"]), ref.vec(rec["moves"])
    cache = SearchCache(Cs, s2.matlab_hash(Cs))
    same = 0
    for q in range(n):
        D, obj, st, cache = local_search(Cs, Dk[q], DR, o, s2.Replay(l1.levels(rec["perms"][q])), cache, True)
        check_design(Cs, DR, D, obj, Dk[q])
        if np.array_equal(D, Dend[q]):
            same += 1
            assert ref.close(obj, fm[q], rtol=1e-10) and st.moves == moves[q]
        else:
            assert obj <= fm[q] * 1.08
        if q < 3:
            # the cache changes nothing: the same search without it
            a = local_search(Cs, Dk[q], DR, o, s2.Replay(l1.levels(rec["perms"][q])), SearchCache(Cs, s2.matlab_hash(Cs)), True)
            assert np.array_equal(a[0], D) and a[1] == obj and a[2] == st
    assert same >= 0.9 * n


# ---------------------------------------------------------------------------- row exchange
_POOLS: dict = {}


def prepare(case, i):
    if case["id"] not in _POOLS:
        C, Cs, DR, o = l1.search_setup(case)
        D, complete = candidate_tasks(Cs, o)
        assert np.array_equal(D, s3.levels(case["D"])) and complete == bool(case["all"])        # MATLAB's candidates, from the seed
        pool = pool_of(Cs, DR, o, D, complete)
        assert pool.n == case["n"] and np.array_equal(pool.full[np.asarray(Cs.w) > 0], ref.vec(case["full"])[np.asarray(Cs.w) > 0].astype(bool))
        for m in np.flatnonzero(np.asarray(Cs.w) > 0):
            assert pool.rsub[m].size == int(ref.vec(case["rsubN"])[m])
        _POOLS[case["id"]] = (Cs, DR, o, pool)
    Cs, DR, o, pool = _POOLS[case["id"]]
    r = case["runs"][i]
    orders = ref.arr(r["orders"]).astype(np.int64).reshape(r["passes"], -1, order="F") - 1
    after = ref.arr(r["after"]).astype(np.int64).reshape(Cs.S, Cs.K, -1, order="F") - 1
    return Cs, DR, dataclasses.replace(o), pool, r, s3.levels(r["start"]), orders, np.moveaxis(after, 2, 0)


@pytest.mark.parametrize("case, i", XRUNS)
def test_row_exchange_makes_matlabs_replacements(case, i, monkeypatch):
    """Given MATLAB's order of the rows: the same replacements pass by pass, the same counts and the same design.

    Where two candidates give the same objective to rounding (1e-12), MATLAB's choice is taken; any other
    difference fails.
    """
    Cs, DR, o, pool, r, D0, orders, after = prepare(case, i)
    assert ref.close(l1.objective(Cs, D0, DR), r["objective0"], rtol=1e-10)
    # the gradient of the start, through the chain rule of the surrogate
    for m, w in enumerate(r["G"]):
        if ref.is_arr(w) and ref.arr(w).size:
            from dcedesign.info import rowinfo
            from dcedesign.regressors import X
            It = rowinfo(Cs.model[m], X(Cs.model[m], D0), DR[m]).sum(axis=0)
            G = rowexchange._gradient(It, Cs.model[m], Cs.criterion)
            want = ref.pages_first(ref.arr(w), 1).reshape(G.shape)
            s = np.sqrt(np.einsum("rii,rjj->rij", It, It))
            assert np.max(np.abs(G - want) * s) <= 1e-9 * np.max(np.abs(want) * s)
    rng = s3.Replay(orders)
    before = [D0] + list(after[:-1])
    ties = []

    def best(f, ii, s):
        f[np.isnan(f)] = np.inf
        j = int(np.argmin(f))
        p = rng.used - 1
        if not np.array_equal(after[p][s], before[p][s]):
            want = np.flatnonzero((pool.D[ii] == after[p][s]).all(axis=1))
            if want.size and want[0] != j and f[want[0]] <= f[j] * (1 + 1e-12):
                ties.append((p, s))
                return int(want[0])
        return j

    monkeypatch.setattr(rowexchange, "_best", best)
    trace = []
    D1, f1, st = row_exchange(Cs, D0, DR, o, pool, rng=rng, trace=trace)
    made = 0
    D = D0.copy()
    for p in range(min(r["passes"], rng.used)):
        n_moved = int(np.count_nonzero((after[p] != before[p]).any(axis=1)))       # a pass replaces a row at most once
        for s, c, _ in trace[made:made + n_moved]:
            D[s] = pool.D[c]
        made += n_moved
        assert np.array_equal(D, after[p]), "pass %d of %d: other replacements than MATLAB (%d ties taken MATLAB's way)" % (
            p + 1, r["passes"], len(ties))
    assert st.passes == r["passes"] and rng.used == r["passes"]
    assert st.moves == r["moves"] == len(trace)
    assert st.evaluations == r["evaluations"]
    assert np.array_equal(D1, s3.levels(r["design"]))
    assert ref.close(f1, r["objective"], rtol=1e-10), ref.explain(f1, r["objective"])
    assert ref.close(f1, l1.objective(Cs, D1, DR), rtol=1e-10)      # the running objective is the objective of the design
    assert rowok(Cs, D1).all() and not dups(Cs, D1).any()
    print(" %s run %d: %d replacements in %d passes, %d ties taken MATLAB's way" % (case["id"], i + 1, st.moves, st.passes, len(ties)))


def test_row_exchange_covers_the_screened_pool():
    """One case keeps the informations of the candidates for the first draws only (the pool does not fit otherwise)."""
    full = {c["id"]: bool(np.all(ref.vec(c["full"]) > 0)) for c in EXCHANGE}
    assert not full["l1_bayes_four_screen"] and sum(full.values()) == len(full) - 1
