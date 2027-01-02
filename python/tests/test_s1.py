"""Search basics (work package M1-S1): precheck, initial_design, kick, search_model against MATLAB.

What MATLAB decides without random numbers of its own is compared exactly:
the outcome and the message of dd_precheck (its 4000 random tasks come from
``MatlabMT(4711)``), the messages of dd_initial where they do not depend on
the stream, what dd_searchmodel changes. Random starts and kicks cannot be
MATLAB's (``randperm`` and ``mrg32k3a`` substreams are not reproduced), so
they are tested by their properties on every case, and their distributions
are compared with those of MATLAB's own starts and kicks
(tests/reference/s1/cases.json).

Slow variants (all cases, 200 starts each) run with ``-m slow`` or DCE_SLOW=1.
"""
import copy
import json
import math
import os
import re
from functools import lru_cache

import numpy as np
import pytest

import reference as ref
from dcedesign.compile import compile_spec
from dcedesign.errors import DceError
from dcedesign.feasible import dups, rowok
from dcedesign.options import make_options
from dcedesign.rng import KICK, START, stream
from dcedesign.search._rows import RowCheck, all_tasks
from dcedesign.search.initial import initial_design
from dcedesign.search.kick import kick
from dcedesign.search.model import search_model
from dcedesign.search.precheck import excluded_by, precheck

S1 = os.path.join(ref.REF, "s1")
pytestmark = pytest.mark.skipif(not (ref.have_reference() and os.path.isfile(os.path.join(S1, "cases.json"))),
                                reason="tests/reference/s1 is missing: run dce_dev_reference('Only', '^#s1$') in MATLAB")

ALL = ref.case_ids()
EFFICIENT = [c for c in ALL if ref.case(c)["kind"] == "efficient"]
INFEASIBLE = "task_t22_infeasible"
FEASIBLE = [c for c in ALL if c != INFEASIBLE]
# structurally different problems for the quick comparisons of distributions
QUICK = [c for c in ("base2", "water_main_fixed", "scenario", "labelled_dominance_list", "dominance_text_on", "frequency_rules",
                     "balance_none_maxprob", "constraint_operators", "decimal_levels", "single_level", "task_t06_constraints",
                     "task_t19_maxprob") if c in ALL]


# ---------------------------------------------------------------------------------------------- helpers
def _load(name):
    with open(os.path.join(S1, name), encoding="utf-8") as f:
        return json.load(f)


@lru_cache(maxsize=None)
def built():
    return {r["id"]: r for r in _load("built.json")}


@lru_cache(maxsize=None)
def s1_cases():
    return {r["id"]: r for r in _load("cases.json")}


def built_ids(group=None):
    if not os.path.isfile(os.path.join(S1, "built.json")):
        return []
    return [i for i, r in built().items() if group is None or r["group"] == group]


@lru_cache(maxsize=None)
def compiled(cid):
    """The compiled specification of a case.

    Full factorial and orthogonal cases are compiled with their own numbers of rows (1e6 where none is given) and
    without level balance; for the tests of starts and kicks they get 6 rows, which their feasible tasks allow.
    """
    if cid in built_ids():
        return compile_spec(built()[cid]["spec"])
    spec = ref.case(cid)["compiledFrom"]
    if ref.case(cid)["kind"] != "efficient":
        spec = dict(spec, rows=6)
    return compile_spec(spec)


def outcome(fun):
    """What MATLAB's try/catch records: {'rare': bool} or {'error': {identifier, message}}."""
    try:
        return {"rare": bool(fun())}
    except DceError as err:
        return {"error": {"identifier": err.identifier, "message": err.message}}


def without_seconds(s):
    return {k: v for k, v in s.items() if k != "seconds"}


def counts(C, D, k):
    return np.bincount(D[:, k], minlength=int(C.L[k]))


def assert_valid_design(C, D):
    """The properties of a start: shape, levels, level counts within the bounds, rules, no repeated task."""
    assert D.shape == (C.S, C.K)
    assert D.dtype == np.int64
    for k in range(C.K):
        assert D[:, k].min() >= 0 and D[:, k].max() < C.L[k]
        n = counts(C, D, k)
        assert np.all(n >= C.lo[k]) and np.all(n <= C.hi[k]), (C.colName[k], n, C.lo[k], C.hi[k])
        assert np.array_equal(n[C.lo[k] == C.hi[k]], C.lo[k][C.lo[k] == C.hi[k]])        # exact frequencies exactly
    assert rowok(C, D).all()
    assert not dups(C, D).any()
    if C.unique:
        assert np.unique(D, axis=0).shape[0] == C.S


@pytest.fixture
def slow_ok(request):
    if os.environ.get("DCE_SLOW") != "1" and "slow" not in (request.config.getoption("markexpr") or ""):
        pytest.skip("slow: run with -m slow or DCE_SLOW=1")


# ---------------------------------------------------------------------------------------------- rows
@pytest.mark.parametrize("L", [[4], [2, 3], [3, 2, 4], [2, 2, 2, 2], [5, 1, 3]])
def test_all_tasks_order(L):
    D = all_tasks(L)
    assert D.dtype == np.int64 and D.shape == (math.prod(L), len(L))
    assert np.array_equal(D, ref.all_tasks(L))                       # MATLAB ndgrid: the first column varies fastest
    w = np.cumprod([1] + L[:-1])
    assert np.array_equal(D @ w, np.arange(math.prod(L)))            # the row code is the position in the list


@pytest.mark.parametrize("cid", ALL)
def test_rowcheck_is_rowok_and_dups(cid):
    """The table of all tasks and the coded test for repeats give what feasible.rowok and feasible.dups give."""
    c = ref.case(cid)
    C = compiled(cid)
    D = ref.all_tasks(C.L) if c["tasks"]["complete"] else ref.arr(c["tasks"]["D"]).astype(np.int64) - 1
    chk = RowCheck(C)
    assert np.array_equal(chk.rowok(D), rowok(C, D))                  # by direct calls, or the table
    chk.build_table()
    assert (chk.table is not None) == (math.prod(int(v) for v in C.L) <= 200000)
    assert np.array_equal(chk.rowok(D), rowok(C, D))
    assert np.array_equal(chk.dups(D), dups(C, D))
    rs = np.random.default_rng(5)
    for _ in range(60):                                              # two rows at a time, as the starts and kicks ask
        ij = rs.integers(D.shape[0], size=2)
        assert np.array_equal(chk.rowok(D[ij]), rowok(C, D[ij]))
    for _ in range(20):                                              # small designs with repeats and mirror images
        Dd = D[rs.integers(D.shape[0], size=min(C.S, 30))]
        if C.mirrorPairs and rs.random() < 0.5:
            mp = C.mirrorPairs[int(rs.integers(len(C.mirrorPairs)))]
            Dd[::3][:, np.concatenate([mp.ka, mp.kb])] = Dd[::3][:, np.concatenate([mp.kb, mp.ka])]
        Dd = Dd[rs.permutation(Dd.shape[0])]
        assert np.array_equal(chk.dups(Dd), dups(C, Dd))


def test_rowcheck_table_is_built_when_it_pays():
    C = compiled("task_t23_large")                                   # 8e7 tasks: never a table
    chk = RowCheck(C)
    D = initial_design(C, stream(1, START, 0, 0), chk)
    assert chk.table is None and chk.coded
    assert np.array_equal(chk.rowok(D), rowok(C, D))
    C = compiled("base2")                                            # 2304 tasks: after a few calls
    chk, never = RowCheck(C), RowCheck(C, table_max=0)
    D = initial_design(C, stream(1, START, 0, 0), never)
    assert chk.table is None
    for _ in range(10):
        assert np.array_equal(chk.rowok(D[:2]), rowok(C, D[:2]))
        assert np.array_equal(never.rowok(D[:2]), rowok(C, D[:2]))
    assert chk.table is not None and chk.table.shape == (2304,) and never.table is None


def many_columns_spec():
    """28 columns of 5 levels: more tasks than 64-bit codes can number."""
    names = ["x%d" % i for i in range(14)]
    u = " + ".join("b%d*%s" % (i, n) for i, n in enumerate(names))
    return {"alternatives": ["a", "b"], "rows": 30, "attributes": {n: [1, 2, 3, 4, 5] for n in names},
            "model": {"type": "mnl", "utility": {"a": u, "b": u}, "priors": {"b%d" % i: 0.1 * (-1) ** i for i in range(14)}}}


def test_rowcheck_without_codes():
    C = compile_spec(many_columns_spec())
    chk = RowCheck(C)
    assert not chk.coded and chk.wm is None
    assert precheck(C, False) is False
    D = initial_design(C, stream(3, START, 0, 0), chk)
    assert_valid_design(C, D)
    Dd = np.vstack([D[:5], D[:5], D[2:4]])
    assert np.array_equal(chk.dups(Dd), dups(C, Dd)) and chk.dups(Dd).sum() == 7
    D2 = kick(C, D, stream(3, KICK, 0, 0), 2, chk)
    assert_valid_design(C, D2)
    assert np.array_equal(D2, kick(C, D, stream(3, KICK, 0, 0), 2))


# ---------------------------------------------------------------------------------------------- precheck
@pytest.mark.parametrize("cid", EFFICIENT)
def test_precheck_cases(cid):
    """The result of dd_precheck(C, false) for every efficient case: the same outcome, identifier and message."""
    assert outcome(lambda: precheck(compiled(cid), False)) == ref.case(cid)["precheck"]


@pytest.mark.parametrize("sid", built_ids())
@pytest.mark.parametrize("has_start", [False, True])
def test_precheck_built(sid, has_start):
    """Every branch and message of dd_precheck on constructed specifications, with and without a start."""
    r = built()[sid]
    C = compiled(sid)
    assert (C.K, C.S, len(C.mirrorPairs), C.unique) == (r["K"], r["S"], r["mirrorPairs"], r["unique"])
    assert outcome(lambda: precheck(C, has_start)) == without_seconds(r["precheck"]["withStart" if has_start else "noStart"])


def test_precheck_is_the_error_of_dce_design():
    """Where dce_design itself stopped as infeasible, its error is the one that precheck raises."""
    with open(os.path.join(ref.REF, "designs", INFEASIBLE + ".json"), encoding="utf-8") as f:
        want = [(INFEASIBLE, json.load(f)["error"])]
    want += [(i, r["design"]["error"]) for i, r in built().items()
             if r.get("design", {}).get("error", {}).get("identifier") == "dce:search:infeasible"]
    assert len(want) >= 3
    for cid, e in want:
        assert outcome(lambda: precheck(compiled(cid), False)) == {"error": e}, cid


def test_precheck_branches_are_covered():
    """The constructed specifications reach all three messages and the result true (as MATLAB answered)."""
    msgs = [r["precheck"][w].get("error", {}).get("message", "") for r in built().values() for w in ("noStart", "withStart")]
    for start in ("The levels give only ", "Only ", "None of 4000 random choice tasks"):
        assert any(m.startswith(start) for m in msgs), start
    assert any("(mirror images counted once)" in m for m in msgs)
    assert any(r["precheck"]["withStart"].get("rare") is True for r in built().values())
    assert all(r["precheck"]["noStart"].get("rare") is not True for r in built().values())
    assert any(m.count("%") == 5 for m in msgs)                      # all five rules in one message


def test_percentages_as_matlab_prints_them():
    """Every share of 4000 tasks, printed as the messages print it ('%.0f%%' and '%.1f%%' of 100 * mean)."""
    f = _load("formats.json")
    assert f["n"] == 4000 and len(f["percent0"]) == 4001
    x = np.zeros(4000, dtype=bool)
    for k in range(4001):
        x[:k] = True
        share = float(np.mean(x))
        assert "%.0f%%" % (100 * share) == f["percent0"][k], k
        assert "%.1f%%" % (100 * share) == f["percent1"][k], k


def test_excluded_by():
    assert excluded_by(np.zeros(4000, dtype=int)) == ""
    why = np.zeros(4000, dtype=int)
    why[:3360] = 1
    assert excluded_by(why) == "a reject expression 84%"
    why[3360:3400] = 3
    why[3400:3401] = 5
    why[3401:3500] = 4
    why[3500:3700] = 2
    # one task of 4000 is 0.025%: a share that is not zero is never printed as 0% (dd_pct, MATLAB 0.6.0)
    assert excluded_by(why) == "a reject expression 84%, a require expression 5%, dominance 1%, identical alternatives 2%, maxProb under 0.1%"


# ---------------------------------------------------------------------------------------------- initial_design
@pytest.mark.parametrize("cid", FEASIBLE)
def test_start_properties(cid):
    """Every start meets the level frequencies exactly, satisfies the rules and repeats no task; a stream fixes it."""
    C = compiled(cid)
    chk = RowCheck(C)
    starts = [initial_design(C, stream(1, START, 0, r), chk) for r in range(3)]
    for D in starts:
        assert_valid_design(C, D)
    assert np.array_equal(starts[1], initial_design(C, stream(1, START, 0, 1)))          # the same without a shared check
    assert not all(np.array_equal(starts[0], D) for D in starts[1:])
    assert not np.array_equal(starts[0], initial_design(C, stream(2, START, 0, 0), chk))


@pytest.mark.parametrize("cid", [c for c in EFFICIENT if c != INFEASIBLE])
def test_matlab_starts_have_the_same_properties(cid):
    """The designs that dd_initial returned pass the checks that the Python starts pass."""
    C = compiled(cid)
    s = s1_cases()[cid]["starts"]
    assert s["n"] == 200 and s["failed"] == 0 and len(s["designs"]) == 3
    for d in s["designs"]:
        assert_valid_design(C, ref.arr(d).astype(np.int64) - 1)


def start_statistics(C, n, seed=1, first=0):
    """Mean and standard deviation over n starts of the level counts and of the joint counts of every pair of columns."""
    chk = RowCheck(C)
    pairs = [(a, b) for a in range(C.K) for b in range(a + 1, C.K)]
    Ds = np.stack([initial_design(C, stream(seed, START, 0, r), chk) for r in range(first, first + n)])      # [n, S, K]
    E = [(Ds[:, :, k, None] == np.arange(int(C.L[k]))).astype(float) for k in range(C.K)]                   # [n, S, L_k]
    stat = lambda v: (np.mean(v, axis=0), np.std(v, axis=0, ddof=1))
    return pairs, [stat(e.sum(axis=1)) for e in E], [stat(np.einsum("nsa,nsb->nab", E[a], E[b])) for a, b in pairs]


def z_values(m1, s1, n1, m2, s2, n2):
    """z of the difference of two sample means, cell by cell; cells that never vary in either sample must be equal."""
    m1, s1, m2, s2 = (np.asarray(v, dtype=float).ravel() for v in (m1, s1, m2, s2))
    se = np.sqrt(s1 ** 2 / n1 + s2 ** 2 / n2)
    fixed = se == 0
    assert np.allclose(m1[fixed], m2[fixed], rtol=0, atol=1e-12)
    return (m1[~fixed] - m2[~fixed]) / se[~fixed]


def compare_starts(cid, n):
    C = compiled(cid)
    s = s1_cases()[cid]["starts"]
    pairs, one, two = start_statistics(C, n)
    assert [list(p) for p in pairs] == (ref.arr(s["pairs"]).astype(int) - 1).reshape(-1, 2).tolist()
    z = []
    for k in range(C.K):
        z.append(z_values(one[k][0], one[k][1], n, ref.vec(s["countMean"][k]), ref.vec(s["countSd"][k]), s["n"]))
    for q in range(len(pairs)):
        z.append(z_values(two[q][0], two[q][1], n, ref.arr(s["pairMean"][q]), ref.arr(s["pairSd"][q]), s["n"]))
    return np.concatenate(z)


def test_start_distribution_quick():
    """Level counts and joint counts of pairs of columns: means over starts as over MATLAB's 200 starts (a few cases)."""
    z = np.concatenate([compare_starts(cid, 40) for cid in QUICK])
    assert z.size > 1000
    assert np.max(np.abs(z)) < 5, np.max(np.abs(z))
    assert 0.8 < np.sqrt(np.mean(z ** 2)) < 1.2, np.sqrt(np.mean(z ** 2))


@pytest.mark.slow
def test_start_distribution_all(slow_ok):
    """The same on every feasible efficient case with 200 starts each."""
    zs = {cid: compare_starts(cid, 200) for cid in EFFICIENT if cid != INFEASIBLE}
    z = np.concatenate(list(zs.values()))
    worst = max(zs, key=lambda c: np.max(np.abs(zs[c]), initial=0))
    print("\nstart distribution: %d cells, max |z| %.2f (%s), rms z %.3f" % (z.size, np.max(np.abs(z)), worst, np.sqrt(np.mean(z ** 2))))
    assert np.max(np.abs(z)) < 5, (worst, np.max(np.abs(z)))
    assert 0.9 < np.sqrt(np.mean(z ** 2)) < 1.1, np.sqrt(np.mean(z ** 2))


# The two messages of dd_initial (MATLAB 0.6.0): constraints that are still broken, or only repeated tasks left.
# Group 1: the share of feasible tasks in percent; group 2: the rules that exclude tasks (None when nothing is excluded).
NO_DESIGN = re.compile(r"^(?:No design was found that satisfies the constraints together with the level frequencies\. "
                       r"|No design was found that has the level frequencies of the specification without repeating a choice task: "
                       r"the last attempt ended with \d+ repeated task\(s\) and no broken constraint\. )"
                       r"Of random choice tasks, (?:under |over )?(\d+\.\d+)% are feasible(?: \(excluded by: (.*)\))?\. "
                       r"(?:Relax the constraints, use spec\.balance = 'none' or spec\.frequency bounds, or increase the number of rows\."
                       r"|The level frequencies \(with the constraints, if any\) leave too few distinct tasks for \d+ rows: reduce "
                       r"spec\.rows, use wider spec\.frequency bounds or spec\.balance = 'none', add levels or attributes, or allow "
                       r"repeated tasks with spec\.unique = false\.)$")


@pytest.mark.parametrize("sid", built_ids("initial"))
def test_start_failure_message(sid):
    """Where the message of dd_initial does not depend on the random numbers it is MATLAB's, word for word."""
    r = built()[sid]
    C = compiled(sid)
    want = {e["error"]["message"] for e in r["initial"]}
    assert len(want) == 1 and all(e["error"]["identifier"] == "dce:search:infeasible" for e in r["initial"])
    with pytest.raises(DceError) as err:
        initial_design(C, stream(1, START, 0, 0))
    assert err.value.identifier == "dce:search:infeasible"
    assert err.value.message == want.pop()
    assert NO_DESIGN.match(err.value.message)


@pytest.mark.parametrize("sid", built_ids("onecolumn"))
def test_one_design_column(sid):
    """A single design column: MATLAB lists every task once (ndgrid with one argument returns a column), and so do we.

    The starts succeed and fail where dd_initial does; a failure whose shares are exact has MATLAB's message.
    """
    r = built()[sid]
    C = compiled(sid)
    L = int(C.L[0])
    assert C.K == 1 and ref.vec(r["ndgridSize"]).tolist() == [L, 1]
    assert np.array_equal(ref.arr(r["listed"]).astype(np.int64) - 1, all_tasks(C.L))
    w = r["start"]
    if "design" in w:
        assert_valid_design(C, ref.arr(w["design"]).astype(np.int64) - 1)            # MATLAB's start
        D = initial_design(C, stream(1, START, 0, 0))
        assert_valid_design(C, D)
        assert_valid_design(C, kick(C, D, stream(1, KICK, 0, 0), 2))
    else:
        with pytest.raises(DceError) as err:
            initial_design(C, stream(1, START, 0, 0))
        assert err.value.identifier == w["error"]["identifier"] == "dce:search:infeasible"
        assert NO_DESIGN.match(err.value.message) and NO_DESIGN.match(w["error"]["message"])
        if NO_DESIGN.match(w["error"]["message"]).group(1) in ("0.0", "100.0"):
            assert err.value.message == w["error"]["message"]


def test_start_failure_infeasible_task():
    """task_t22: constraints and level balance cannot be met together; the shares in the message are those of a sample."""
    C = compiled(INFEASIBLE)
    s = s1_cases()[INFEASIBLE]["starts"]
    assert s["n"] == 0 and s["failed"] == 3
    A = ref.all_tasks(C.L)
    ok, why = rowok(C, A, True)
    share = 100 * ok.mean()                                          # 16.7% of all tasks are feasible
    se = 100 * math.sqrt(ok.mean() * (1 - ok.mean()) / 4000)
    with pytest.raises(DceError) as err:
        initial_design(C, stream(1, START, 0, 0))
    assert err.value.identifier == "dce:search:infeasible"
    for msg in [err.value.message] + [e["message"] for e in s["errors"]]:      # Python's and MATLAB's three
        m = NO_DESIGN.match(msg)
        assert m, msg
        assert abs(float(m.group(1)) - share) < 4.5 * se
        rules = re.fullmatch(r"a reject expression (\d+)%", m.group(2))
        assert rules and abs(float(rules.group(1)) - 100 * np.mean(why == 1)) < 4.5 * se + 0.5


def test_start_draws_counts_within_loose_bounds():
    """balance 'none' with bounds: counts are drawn, differ between starts, and stay inside the bounds."""
    C = compiled("frequency_rules")
    loose = [k for k in range(C.K) if np.any(C.lo[k] < C.hi[k])]
    assert loose
    seen = {k: set() for k in loose}
    for r in range(30):
        D = initial_design(C, stream(7, START, 0, r))
        assert_valid_design(C, D)
        for k in loose:
            seen[k].add(tuple(counts(C, D, k)))
    assert all(len(v) > 1 for v in seen.values())


# ---------------------------------------------------------------------------------------------- kick
@pytest.mark.parametrize("cid", FEASIBLE)
def test_kick_properties(cid):
    """A kick keeps the level counts of every column, the rules and uniqueness, and changes at most 2 n cells."""
    C = compiled(cid)
    chk = RowCheck(C)
    D0 = initial_design(C, stream(1, START, 0, 0), chk)
    keep = D0.copy()
    assert np.array_equal(kick(C, D0, stream(1, KICK, 0, 0), 0), D0)
    moved = 0
    for n in (1, 2, 5):
        for i in range(6):
            D = kick(C, D0, stream(1, KICK, n, i), n, chk)
            assert D is not D0 and np.array_equal(D0, keep)          # the caller's design is not touched
            assert_valid_design(C, D)
            ch = D != D0
            assert np.array_equal(np.sort(D, axis=0), np.sort(D0, axis=0))      # swaps within columns only
            assert ch.sum() <= 2 * n and ch.sum() != 1
            assert ch.any(axis=0).sum() <= n
            if n == 1 and ch.any():
                (k,) = np.flatnonzero(ch.any(axis=0))                # one swap: two rows of one column exchange levels
                i1, i2 = np.flatnonzero(ch[:, k])
                assert D[i1, k] == D0[i2, k] and D[i2, k] == D0[i1, k]
            moved += int(ch.any())
            assert np.array_equal(D, kick(C, D0, stream(1, KICK, n, i), n))     # a stream fixes the kick
    assert moved > 0


def kick_statistics(C, D0, sizes, n):
    """As s1Kicks in dce_dev_reference.m: per size, counts of kicks by the number of changed cells and by changed column."""
    chk = RowCheck(C)
    changed, columns = [], []
    for q, size in enumerate(sizes):
        h = np.zeros(2 * size + 1)
        hc = np.zeros(C.K)
        for i in range(n):
            ch = kick(C, D0, stream(1, KICK, q + 1, i), size, chk) != D0
            h[ch.sum()] += 1
            hc += ch.any(axis=0)
        changed.append(h)
        columns.append(hc)
    return changed, columns


def share_z(a, na, b, nb):
    """z of the difference of two shares (counts a of na, b of nb); shares that are 0 or 1 in both samples are skipped."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    p = (a + b) / (na + nb)
    se = np.sqrt(p * (1 - p) * (1 / na + 1 / nb))
    use = se > 0
    return (a[use] / na - b[use] / nb) / se[use]


def compare_kicks(cid, n):
    C = compiled(cid)
    w = s1_cases()[cid]["kicks"]
    assert w["countsKept"] is True and w["feasible"] is True          # MATLAB's kicks have the properties tested above
    D0 = ref.arr(w["from"]).astype(np.int64) - 1                      # MATLAB's first start
    sizes = [int(v) for v in ref.vec(w["sizes"])]
    changed, columns = kick_statistics(C, D0, sizes, n)
    z = []
    for q, size in enumerate(sizes):
        wm = ref.vec(w["changed"][q])
        assert wm.size == 2 * size + 1 and wm.sum() == w["n"]
        assert wm[1] == 0 and changed[q][1] == 0                      # a swap changes two cells, never one
        z.append(share_z(changed[q], n, wm, w["n"]))
        z.append(share_z(columns[q], n, ref.vec(w["columns"][q]), w["n"]))
    return np.concatenate(z)


def test_kick_distribution_quick():
    """From MATLAB's first start: how many cells a kick changes and which columns, as often as MATLAB's 300 kicks."""
    z = np.concatenate([compare_kicks(cid, 100) for cid in QUICK])
    assert z.size > 200
    assert np.max(np.abs(z)) < 5, np.max(np.abs(z))
    assert 0.75 < np.sqrt(np.mean(z ** 2)) < 1.25, np.sqrt(np.mean(z ** 2))


@pytest.mark.slow
def test_kick_distribution_all(slow_ok):
    zs = {cid: compare_kicks(cid, 300) for cid in EFFICIENT if cid != INFEASIBLE}
    z = np.concatenate(list(zs.values()))
    worst = max(zs, key=lambda c: np.max(np.abs(zs[c]), initial=0))
    print("\nkick distribution: %d shares, max |z| %.2f (%s), rms z %.3f" % (z.size, np.max(np.abs(z)), worst, np.sqrt(np.mean(z ** 2))))
    assert np.max(np.abs(z)) < 5, (worst, np.max(np.abs(z)))
    assert 0.9 < np.sqrt(np.mean(z ** 2)) < 1.1, np.sqrt(np.mean(z ** 2))


def test_kick_without_a_feasible_swap_returns_the_design():
    """Only two tasks are feasible and they differ in every column: every swap breaks a rule; no error, no change."""
    spec = dict(built()["dominance_nomirror"]["spec"], unique=False)
    C = compile_spec(spec)
    A = all_tasks(C.L)
    T = A[rowok(C, A)]
    assert T.shape[0] == 2 and np.all(T[0] != T[1])
    D0 = T[np.arange(C.S) % 2]
    assert_valid_design(C, D0)
    for n in (1, 2, 7):
        assert np.array_equal(kick(C, D0, stream(1, KICK, 0, n), n), D0)


# ---------------------------------------------------------------------------------------------- search_model
@pytest.mark.parametrize("cid", EFFICIENT)
def test_search_model(cid):
    """dd_searchmodel with the default options: 'median' becomes 'midmean', nothing else changes in mnl and rp models."""
    w = s1_cases()[cid]["searchmodel"]
    assert "error" not in w
    C = compiled(cid)
    before = copy.deepcopy([(Mm.type, Mm.stat) for Mm in C.model])
    assert [list(t) for t in zip(*before)] == [w["typeBefore"], w["statBefore"]]
    o = make_options(ref.case(cid)["compiledFrom"])
    if any(Mm.type == "rppanel" for Mm in C.model):
        # a panel model is replaced by its surrogate (work package M3-L1; every field: tests/test_l1_model.py)
        Cs = search_model(C, o)
        assert [Mm.type for Mm in Cs.model] == w["type"] and [Mm.stat for Mm in Cs.model] == w["stat"]
        assert [(Mm.type, Mm.stat) for Mm in C.model] == before
        return
    Cs = search_model(C, o)
    assert [Mm.type for Mm in Cs.model] == w["type"] == w["typeBefore"]
    assert [Mm.stat for Mm in Cs.model] == w["stat"]
    assert bool(np.all(ref.arr(w["modelSameButStat"]))) and w["restSame"] is True     # MATLAB changed nothing else
    assert [(Mm.type, Mm.stat) for Mm in C.model] == before                           # C itself is not changed
    assert Cs is not C and Cs.model is not C.model and Cs.notes is not C.notes
    for a, b in zip(Cs.model, C.model):
        assert a is not b
        for f in a.__dataclass_fields__:
            if f != "stat":
                assert getattr(a, f) is getattr(b, f), f
    for f in C.__dataclass_fields__:
        if f not in ("model", "notes"):
            assert getattr(Cs, f) is getattr(C, f), f
    assert Cs.notes == C.notes


def test_search_model_median_cases_exist():
    stats = [s for r in s1_cases().values() for s in zip(r["searchmodel"]["statBefore"], r["searchmodel"].get("stat", []))]
    assert ("median", "midmean") in stats and ("mean", "mean") in stats and ("fixed", "fixed") in stats
    assert all(b == ("midmean" if a == "median" else a) for a, b in stats)
