"""Row exchange (search/rowexchange.py) against MATLAB's dd_rowexchange. Work package M1-S3.

tests/reference/s3/rowexchange.json holds, for cases whose level frequencies
have room, starting designs, the order in which MATLAB's search visited the
rows in every pass, the design after every pass and the result. A pass visits
a row once, so the file tells every replacement MATLAB made. The Python
search, given the same orders, must make the same replacements.

``crit.critgrad`` (the gradient that bounds and ranks the candidates) is work
package M1-S2. While it is a stub, ``s3_common.critgrad_standin`` (a port of
dd_critgrad.m, itself compared with MATLAB below) takes its place; once it
exists, these tests use it.
"""
import dataclasses

import numpy as np
import pytest

import reference as ref
import s3_common as s3
from dcedesign import crit as critmod
from dcedesign.crit import crit
from dcedesign.feasible import dups, rowok
from dcedesign.info import rowinfo
from dcedesign.regressors import X
from dcedesign.search import candidates, rowexchange
from dcedesign.search.candidates import candidate_pool, pool_of
from dcedesign.search.rowexchange import row_exchange

pytestmark = pytest.mark.skipif(not s3.have("rowexchange.json"), reason="tests/reference/s3 is missing: run dce_dev_reference('Only', '^s3$')")
CASES = s3.load("rowexchange.json")["cases"] if s3.have("rowexchange.json") else []
SLOW = {"t23_bayes_screen"}                 # 10 to 20 s to replay; t23_bayes_screen_small is its quick variant
RUNS = [pytest.param(c, i, id="%s-%d" % (c["id"], i + 1)) for c in CASES for i in range(len(c["runs"]))]
REPLAY = [pytest.param(*p.values, id=p.id, marks=[pytest.mark.slow] if p.values[0]["id"] in SLOW else []) for p in RUNS]


def large(case) -> bool:
    """Thousands of candidates with hundreds of prior draws: seconds per search, compared with MATLAB move by move only."""
    return case["n"] * max(ref.vec(case["R"])) > 50000


# for the tests that evaluate every candidate from scratch: the first start of the small cases
SMALL = [p for p in RUNS if p.values[1] == 0 and p.values[0]["n"] <= 400 and max(ref.vec(p.values[0]["R"])) <= 32]


def real_critgrad() -> bool:
    try:
        critmod.critgrad(np.eye(2)[None, None], None, "d")
    except NotImplementedError:
        return False
    except Exception:
        pass
    return True


@pytest.fixture(autouse=True)
def gradient(monkeypatch):
    if not real_critgrad():
        monkeypatch.setattr(critmod, "critgrad", s3.critgrad_standin)


_READY: dict = {}


def prepare(case, i=None):
    """The search specification, draws, options and pool of a case; with i also its run i, the start, MATLAB's orders of
    the rows [passes, S] and the design after every pass [passes, S, K]."""
    if case["id"] in _READY:
        Cs, DR, o, pool = _READY[case["id"]]
    else:
        Cs, DR, o = s3.setup(case)
        pool = pool_of(Cs, DR, o, s3.levels(case["D"]), bool(case["all"]))
        if not large(case):                                 # kept for the other tests, unless it holds hundreds of megabytes
            _READY[case["id"]] = (Cs, DR, o, pool)
    o = dataclasses.replace(o)                              # a test may change the options
    if i is None:
        return Cs, DR, o, pool
    run = case["runs"][i]
    orders = ref.arr(run["orders"]).astype(np.int64).reshape(run["passes"], -1, order="F") - 1
    after = ref.arr(run["after"]).astype(np.int64).reshape(Cs.S, Cs.K, -1, order="F") - 1
    return Cs, DR, o, pool, run, s3.levels(run["start"]), orders, np.moveaxis(after, 2, 0)


def within_bounds(C, D) -> bool:
    return all(np.all(np.bincount(D[:, k], minlength=int(C.L[k])) >= C.lo[k]) and np.all(np.bincount(D[:, k], minlength=int(C.L[k])) <= C.hi[k])
               for k in range(C.K))


def information(C, D, DR):
    """Per active model: the information of every row [S, R, Pt, Pt]."""
    return {int(m): rowinfo(C.model[m], X(C.model[m], D), DR[m]) for m in np.flatnonzero(np.asarray(C.w) > 0)}


def allowed(C, D, pool, s):
    """The candidates that may replace row s, each tested by making the design: frequencies, another task, no repeated task."""
    ok = np.zeros(pool.n, dtype=bool)
    for c in range(pool.n):
        if np.array_equal(pool.D[c], D[s]):
            continue
        Dn = D.copy()
        Dn[s] = pool.D[c]
        fine = True
        for k in np.flatnonzero(Dn[s] != D[s]):             # only a changed column can leave its bounds
            cn = np.bincount(Dn[:, k], minlength=int(C.L[k]))
            fine = fine and cn[Dn[s, k]] <= C.hi[k][Dn[s, k]] and cn[D[s, k]] >= C.lo[k][D[s, k]]
        ok[c] = fine and not (C.unique and repeats(C, Dn, s))
    return ok


def repeats(C, D, s) -> bool:
    """Row s of D equals another row, or the mirror image of another row."""
    others = np.delete(D, s, axis=0)
    if (others == D[s]).all(axis=1).any():
        return True
    if C.mirror:
        for pair in C.mirrorPairs:
            if (candidates.mirror_image(C, others, pair) == D[s]).all(axis=1).any():
                return True
    return False


# ---------------------------------------------------------------------------- the gradient
@pytest.mark.parametrize("case, i", RUNS)
def test_standin_gradient_is_matlabs(case, i):
    """The port of dd_critgrad.m used in these tests, against dd_critgrad for the starting design."""
    Cs, DR, o, pool, run, D0, _, _ = prepare(case, i)
    Is = information(Cs, D0, DR)
    seen = 0
    for m, Im in Is.items():
        It = Im.sum(axis=0)
        G = s3.critgrad_standin(It[None], Cs.model[m], Cs.criterion)
        want = run["G"][m]
        if not ref.is_arr(want):
            continue                        # too large for the file
        if ref.arr(want).size == 0:
            assert G is None                # not identified
            continue
        want = ref.pages_first(ref.arr(want), 1)
        A = It / np.sqrt(np.einsum("rii,rjj->rij", It, It))
        tol = max(1e-10, 50 * np.finfo(float).eps * max(np.linalg.cond(a) for a in A))
        assert ref.close(G, want, rtol=tol), ref.explain(G, want)
        seen += 1
    assert seen or not np.isfinite(run["objective0"]) or max(ref.vec(case["R"])) > 32


@pytest.mark.parametrize("name", ["water_none", "criterion_a_none", "exclude_known_none", "exclude_nuisance_none", "water_bayes_none",
                                  "bayes_median_d_none", "two_models_none"])
def test_gradient_is_the_derivative(name):
    """sum(G * dI) is the first-order change of the criterion (central differences along the information of candidate tasks)."""
    case = next(c for c in CASES if c["id"] == name)
    Cs, DR, o, pool, run, D0, _, _ = prepare(case, 0)
    Is = information(Cs, D0, DR)
    rng = np.random.default_rng(3)
    for m, Im in Is.items():
        Mm = Cs.model[m]
        It = Im.sum(axis=0)
        G = rowexchange._gradient(It, Mm, Cs.criterion)
        assert G.shape == It.shape
        for c in rng.choice(pool.n, 5, replace=False):
            dI = pool.I[m][c] - Im[rng.integers(Cs.S)]
            h = 1e-5
            num = (crit((It + h * dI)[None], Mm, Cs.criterion)[0][0] - crit((It - h * dI)[None], Mm, Cs.criterion)[0][0]) / (2 * h)
            ana = float(np.sum(G * dI))
            assert abs(num - ana) <= 1e-6 * max(abs(ana), abs(num)) + 1e-12, (name, m, num, ana)


def test_real_gradient_agrees_with_the_standin():
    """Once crit.critgrad exists (M1-S2): it is called as this package expects and returns what dd_critgrad returns."""
    if not real_critgrad():
        pytest.skip("crit.critgrad: work package M1-S2 (the stand-in of s3_common is used)")
    for name in ("water_none", "criterion_a_none", "exclude_known_none", "exclude_nuisance_none", "water_bayes_none", "bayes_median_d_none"):
        case = next(c for c in CASES if c["id"] == name)
        Cs, DR, o, pool, run, D0, _, _ = prepare(case, 0)
        for m, Im in information(Cs, D0, DR).items():
            It = Im.sum(axis=0)
            G = rowexchange._gradient(It, Cs.model[m], Cs.criterion)
            want = s3.critgrad_standin(It, Cs.model[m], Cs.criterion)
            assert ref.close(G, want, rtol=1e-9), (name, ref.explain(G, want))
        singular = np.zeros_like(It)
        assert rowexchange._gradient(singular, Cs.model[m], Cs.criterion) is None


# ---------------------------------------------------------------------------- the same moves as MATLAB
@pytest.mark.parametrize("case, i", REPLAY)
def test_same_replacements_as_matlab(case, i, monkeypatch):
    """Given MATLAB's order of the rows: the same replacements, pass by pass, the same counts and the same design.

    Where two candidates give the same objective to rounding (1e-12), MATLAB's
    choice is taken; any other difference fails.
    """
    Cs, DR, o, pool, run, D0, orders, after = prepare(case, i)
    assert ref.close(s3.objective(Cs, D0, DR, o), run["objective0"], rtol=1e-10)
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
    for p in range(min(run["passes"], rng.used)):
        n_moved = int(np.count_nonzero((after[p] != before[p]).any(axis=1)))       # a pass replaces a row at most once
        for s, c, _ in trace[made:made + n_moved]:
            D[s] = pool.D[c]
        made += n_moved
        assert np.array_equal(D, after[p]), "pass %d of %d: other replacements than MATLAB (%d ties taken MATLAB's way)" % (
            p + 1, run["passes"], len(ties))
    assert st.passes == run["passes"] and rng.used == run["passes"]
    assert st.moves == run["moves"] == len(trace)
    assert st.evaluations == run["evaluations"]
    assert bool(st.timedOut) == bool(run["timedOut"])
    assert np.array_equal(D1, s3.levels(run["design"]))
    assert ref.close(f1, run["objective"], rtol=1e-10), ref.explain(f1, run["objective"])
    # the running objective is the objective of the design
    assert ref.close(f1, s3.objective(Cs, D1, DR, o), rtol=1e-10)
    assert D0 is not D1 and np.array_equal(D0, s3.levels(run["start"]))        # the start is not changed in place


# ---------------------------------------------------------------------------- properties, with Python's own order of the rows
@pytest.mark.parametrize("case, i", SMALL)
def test_every_replacement_is_the_best_one(case, i):
    """Each replacement, checked by evaluating every allowed candidate from scratch: allowed, an improvement, and none better."""
    Cs, DR, o, pool, run, D0, _, _ = prepare(case, i)
    exact = all(Mm.stat not in ("median", "midmean") for Mm in Cs.model)
    trace = []
    D1, f1, st = row_exchange(Cs, D0, DR, o, pool, rng=np.random.default_rng(100 + i), trace=trace)
    D = D0.copy()
    f = s3.objective(Cs, D, DR, o)
    step = max(1, len(trace) // 3)
    for q, (s, c, fb) in enumerate(trace):
        if q % step == 0:                                   # a sample of the moves: each costs a full evaluation per candidate
            ok = allowed(Cs, D, pool, s)
            assert ok[c]
            vals = np.full(pool.n, np.inf)
            for cc in np.flatnonzero(ok):
                Dn = D.copy()
                Dn[s] = pool.D[cc]
                vals[cc] = s3.objective(Cs, Dn, DR, o)
            assert ref.close(vals[c], fb, rtol=1e-10)       # the change of the criterion is the difference of two full evaluations
            if exact:
                assert vals[c] <= vals.min() * (1 + 1e-10)
        D[s] = pool.D[c]
        fn = s3.objective(Cs, D, DR, o)
        assert ref.close(fn, fb, rtol=1e-10)
        assert fn < f * (1 - o.Tol) or not np.isfinite(f)
        f = fn
    assert np.array_equal(D, D1) and ref.close(f, f1, rtol=1e-10)


@pytest.mark.parametrize("case, i", SMALL)
def test_converged_design_admits_no_improving_exchange(case, i):
    Cs, DR, o, pool, run, D0, _, _ = prepare(case, i)
    if any(Mm.stat in ("median", "midmean") for Mm in Cs.model):
        pytest.skip("with a median over prior draws the gradient only ranks the candidates")
    D1, f1, st = row_exchange(Cs, D0, DR, o, pool, rng=np.random.default_rng(7 + i))
    if st.passes >= o.MaxPasses:
        pytest.skip("stopped by MaxPasses")
    Is = information(Cs, D1, DR)
    for s in range(Cs.S):
        ok = np.flatnonzero(allowed(Cs, D1, pool, s))
        if ok.size == 0:
            continue
        f = np.zeros(ok.size)
        for m, Im in Is.items():
            # every other row's information, summed without row s, plus the candidate's
            rest = np.delete(Im, s, axis=0).sum(axis=0)
            f += Cs.w[m] * crit(rest[None] + pool.I[m][ok], Cs.model[m], Cs.criterion)[0]
        assert f.min() >= f1 * (1 - o.Tol) * (1 - 1e-12), "row %d can be improved: %.12g < %.12g" % (s, f.min(), f1)
        # two of them from scratch
        for j in (0, int(np.argmin(f))):
            Dn = D1.copy()
            Dn[s] = pool.D[ok[j]]
            assert ref.close(s3.objective(Cs, Dn, DR, o), f[j], rtol=1e-10)
    # and a second call finds nothing to do
    D2, f2, st2 = row_exchange(Cs, D1, DR, o, pool, rng=np.random.default_rng(1))
    assert st2.moves == 0 and st2.passes == 1 and np.array_equal(D2, D1) and ref.close(f2, f1, rtol=1e-12)


@pytest.mark.parametrize("case", [c for c in CASES if not large(c)], ids=lambda c: c["id"])
def test_rules_hold(case):
    """From MATLAB's start with Python's own order of the rows: frequencies, constraints, no repeated task, a better design."""
    Cs, DR, o, pool, run, D0, _, _ = prepare(case, 0)
    start_ok = within_bounds(Cs, D0) and rowok(Cs, D0).all() and not dups(Cs, D0).any()
    assert start_ok or case["id"] == "water_none_not_identified"
    for seed in range(2):
        D1, f1, st = row_exchange(Cs, D0, DR, o, pool, rng=np.random.default_rng(seed))
        assert rowok(Cs, D1).all() and within_bounds(Cs, D1) and not dups(Cs, D1).any()
        assert f1 < run["objective0"]
        assert ref.close(f1, s3.objective(Cs, D1, DR, o), rtol=1e-10)
        changed = (D1 != D0).any(axis=1)
        assert changed.any() and np.all(pool.index_of(D1[changed]) >= 0)       # new rows come from the pool
        assert st.moves >= np.count_nonzero(changed)


def test_quality_against_matlab_from_the_same_starts():
    """Python's own order of the rows leads to other local optima than MATLAB's order. Over all starts they are as good:
    the middle ratio of the objectives is 1 (at most 1.01), and no start ends more than 8% above MATLAB's value."""
    ratios = []
    for case in CASES:
        if large(case):
            continue
        for i in range(len(case["runs"])):
            Cs, DR, o, pool, run, D0, _, _ = prepare(case, i)
            fs = [row_exchange(Cs, D0, DR, o, pool, rng=np.random.default_rng(10 * i + seed))[1] for seed in range(3)]
            ratios.append(float(np.median(fs)) / run["objective"])
    ratios = np.array(ratios)
    assert ratios.size >= 40
    assert np.median(ratios) <= 1.01, np.median(ratios)
    assert ratios.max() <= 1.08, ratios.max()
    assert ratios.min() >= 0.90, ratios.min()               # and none is suspiciously better


def test_same_seed_same_result():
    case = next(c for c in CASES if c["id"] == "frequency_rules")
    Cs, DR, o, pool, run, D0, _, _ = prepare(case, 0)
    a = row_exchange(Cs, D0, DR, o, pool)
    b = row_exchange(Cs, D0, DR, o, pool)
    assert np.array_equal(a[0], b[0]) and a[1] == b[1] and a[2] == b[2]
    c = row_exchange(Cs, D0, DR, o, pool, rng=np.random.default_rng(5))
    d = row_exchange(Cs, D0, DR, o, pool, rng=np.random.default_rng(5))
    assert np.array_equal(c[0], d[0]) and c[2] == d[2]


def test_time_limit():
    """MaxTime passed: the search stops after the first pass that made a replacement and says so."""
    case = next(c for c in CASES if c["id"] == "water_none")
    Cs, DR, o, pool, run, D0, _, _ = prepare(case, 0)
    o.deadline = 0.0
    D1, f1, st = row_exchange(Cs, D0, DR, o, pool, rng=np.random.default_rng(0))
    assert st.timedOut and st.passes == 1 and st.moves > 0
    assert ref.close(f1, s3.objective(Cs, D1, DR, o), rtol=1e-10)


def test_start_that_is_not_identified():
    """An infinite objective: no gradient, every allowed candidate is evaluated, and the first finite design is taken."""
    case = next(c for c in CASES if c["id"] == "water_none_not_identified")
    Cs, DR, o, pool, run, D0, _, _ = prepare(case, 0)
    assert np.isinf(run["objective0"]) and np.isinf(s3.objective(Cs, D0, DR, o))
    trace = []
    D1, f1, st = row_exchange(Cs, D0, DR, o, pool, rng=np.random.default_rng(0), trace=trace)
    assert np.isfinite(f1) and np.isfinite(trace[0][2])
    # a start that no single replacement can repair stays as it is
    D00 = np.repeat(pool.D[:1], Cs.S, axis=0)
    if not Cs.unique:
        D2, f2, st2 = row_exchange(Cs, D00, DR, o, pool, rng=np.random.default_rng(0))
        assert np.isinf(f2) and st2.moves == 0 and st2.passes == 1 and np.array_equal(D2, D00)


def test_one_task_repeated_cannot_be_repaired():
    case = next(c for c in CASES if c["id"] == "repeats_allowed_none")
    Cs, DR, o, pool = prepare(case)
    D0 = np.repeat(pool.D[:1], Cs.S, axis=0)
    D1, f1, st = row_exchange(Cs, D0, DR, o, pool, rng=np.random.default_rng(0))
    assert np.isinf(f1) and st.moves == 0 and st.passes == 1 and np.array_equal(D1, D0)
    assert st.evaluations == Cs.S * (pool.n - 1)             # every other candidate was tried for every row


def test_screening_on_stored_draws(monkeypatch):
    """The quick variant of the screened case: a small limit on the stored informations makes a small problem use the
    draws of the pool for ranking (MATLAB's limit is fixed, so there is no reference; the rules and the bookkeeping are tested)."""
    case = next(c for c in CASES if c["id"] == "water_bayes_none")
    Cs, DR, o = s3.setup(case)
    monkeypatch.setattr(candidates, "MAX_ELEMENTS", 180 * 12 * 25)
    pool = candidate_pool(Cs, DR, o)
    assert not pool.full[0] and pool.rsub[0].size == 12 and pool.I[0].shape[:2] == (180, 12)
    run = case["runs"][0]
    D0 = s3.levels(run["start"])
    trace = []
    D1, f1, st = row_exchange(Cs, D0, DR, o, pool, rng=np.random.default_rng(2), trace=trace)
    assert st.moves == len(trace) > 5
    assert ref.close(f1, s3.objective(Cs, D1, DR, o), rtol=1e-10)
    assert f1 < run["objective0"] and f1 <= run["objective"] * 1.03
    assert rowok(Cs, D1).all() and not dups(Cs, D1).any()
    D = D0.copy()
    f = s3.objective(Cs, D, DR, o)
    for s, c, fb in trace:
        D[s] = pool.D[c]
        fn = s3.objective(Cs, D, DR, o)
        assert ref.close(fn, fb, rtol=1e-10) and fn < f      # judged on all draws, not on the stored ones
        f = fn
