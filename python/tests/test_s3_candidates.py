"""Candidate tasks for row exchange (search/candidates.py) against MATLAB's dd_candidates. Work package M1-S3."""
import numpy as np
import pytest

import reference as ref
import s3_common as s3
from dcedesign._matlab import MatlabMT
from dcedesign.compile import compile_spec
from dcedesign.feasible import rowok
from dcedesign.options import make_options
from dcedesign.search.candidates import all_tasks, candidate_pool, candidate_tasks, matlab_randperm, mirror_image, pool_of

pytestmark = pytest.mark.skipif(not ref.have_reference(), reason="tests/reference is missing: run dce_dev_reference in MATLAB")
need_s3 = pytest.mark.skipif(not s3.have("candidates.json"), reason="tests/reference/s3 is missing: run dce_dev_reference('Only', '^s3$')")

COMPLETE = [c for c in ref.case_ids() if "tasks" in ref.case(c) and ref.case(c)["tasks"]["complete"]]
POOLS = s3.load("candidates.json") if s3.have("candidates.json") else []
PERMS = s3.load("randperm.json") if s3.have("randperm.json") else []
SIZES = sorted({(r["n"], r["k"]) for r in PERMS})


def test_all_tasks_order():
    assert np.array_equal(all_tasks([2, 3]), [[0, 0], [1, 0], [0, 1], [1, 1], [0, 2], [1, 2]])
    assert np.array_equal(all_tasks([3, 2, 4]), ref.all_tasks([3, 2, 4]))
    assert np.array_equal(all_tasks([5]), np.arange(5).reshape(5, 1))


@pytest.mark.parametrize("cid", COMPLETE)
def test_candidate_list_of_case(cid):
    """Every feasible task of a small specification, in the order of ndgrid (the rule codes are MATLAB's dd_rowok)."""
    c = ref.case(cid)
    C = compile_spec(c["compiledFrom"])
    feasible = ref.all_tasks(C.L)[ref.vec(c["tasks"]["why"]) == 0]
    D, complete = candidate_tasks(C, make_options(C.spec, Verbose=0))
    assert feasible.shape[0] <= 3000
    assert complete
    assert np.array_equal(D, feasible)
    if feasible.shape[0] > 12:
        # fewer candidates than feasible tasks: a subset in the order of the list, or distinct feasible tasks drawn at random
        o = make_options(C.spec, Verbose=0, CandidateMax=10)
        D, complete = candidate_tasks(C, o)
        assert not complete and D.shape[0] == 10
        assert np.unique(D, axis=0).shape[0] == 10 and rowok(C, D).all()
        if np.prod(C.L) <= 200:
            where = [int(np.flatnonzero((feasible == d).all(axis=1))[0]) for d in D]
            assert where == sorted(where)


@need_s3
@pytest.mark.parametrize("rec", POOLS, ids=[r["id"] for r in POOLS])
def test_pool_against_matlab(rec):
    """The pool of dd_candidates: the tasks (also where they are a random sample), regressors and task informations."""
    Cs, DR, o = s3.setup(rec)
    pool = candidate_pool(Cs, DR, o)
    assert pool.n == rec["n"]
    assert pool.all == bool(rec["all"])
    assert np.array_equal(pool.D, s3.levels(rec["D"]))
    assert np.array_equal(pool.full, ref.arr(rec["full"]).ravel().astype(bool))
    n_sub = ref.vec(rec["rsubN"])
    for m in range(Cs.M):
        if Cs.w[m] <= 0:
            assert pool.X[m] is None and pool.I[m] is None and pool.rsub[m] is None and n_sub[m] == 0
            continue
        assert np.array_equal(pool.rsub[m], np.arange(int(n_sub[m])))
        assert bool(pool.full[m]) == (n_sub[m] == DR[m].R)
        X = ref.X_of(rec["X"][m])
        assert ref.close(pool.X[m][:X.shape[0]], X, rtol=1e-14), ref.explain(pool.X[m][:X.shape[0]], X)
        I = ref.pages_first(ref.arr(rec["I"][m]), 2)                # MATLAB Pt-by-Pt-by-n-by-Rc
        assert pool.I[m].shape[1:] == I.shape[1:]
        assert ref.close(pool.I[m][:I.shape[0]], I, rtol=1e-12), ref.explain(pool.I[m][:I.shape[0]], I)


@need_s3
@pytest.mark.parametrize("rec", POOLS, ids=[r["id"] for r in POOLS])
def test_positions_and_mirror_images(rec):
    Cs, DR, o = s3.setup(rec)
    D = s3.levels(rec["D"])
    if rec["n"] * max(d.R for d in DR) > 50000:
        DR = [type(d)(R=1, B=d.B[:1], Sg=d.Sg[:1]) for d in DR]         # the informations do not matter here
    pool = pool_of(Cs, DR, o, D, bool(rec["all"]))
    assert np.array_equal(pool.index_of(D), np.arange(pool.n))
    assert np.array_equal(pool.index_of(D[::-1][:5]), np.arange(pool.n)[::-1][:5])
    outside = D[:3].copy()
    outside[:, 0] = Cs.L[0] + 5                                         # no task has this level
    assert np.array_equal(pool.index_of(outside), [-1, -1, -1])
    pairs = Cs.mirrorPairs if (Cs.unique and Cs.mirror) else []
    assert len(pool.mirror) == len(pairs)
    for pair, mi in zip(pairs, pool.mirror):
        Dm = mirror_image(Cs, D, pair)
        hit = mi >= 0
        assert np.array_equal(D[mi[hit]], Dm[hit])
        if pool.all:
            # a feasible task whose mirror image is not in the complete pool: the image must be infeasible
            assert not rowok(Cs, Dm[~hit]).any()
        codes = {tuple(r) for r in D.tolist()}
        assert all(tuple(r) not in codes for r in Dm[~hit].tolist())
    with pytest.raises(ValueError):
        pool_of(Cs, DR, o, np.vstack([D[:4], D[:1]]), False)


@need_s3
@pytest.mark.parametrize("n, k", SIZES)
def test_matlab_randperm(n, k):
    """randperm of an 'mt19937ar' stream, value for value, and the stream is left where MATLAB leaves it."""
    recs = [r for r in PERMS if (r["n"], r["k"]) == (n, k)]
    assert recs
    for r in recs:
        rs = MatlabMT(r["seed"])
        q = matlab_randperm(rs, n) if k < 0 else matlab_randperm(rs, n, k)
        first = ref.vec(r["first"]).astype(np.int64)
        assert q.size == (n if k < 0 else k)
        assert np.array_equal(q[:first.size], first), "seed %d" % r["seed"]
        assert int(np.sum(q * np.arange(1, q.size + 1))) == int(r["sum"]), "seed %d" % r["seed"]
        assert rs.rand() == r["next"], "seed %d" % r["seed"]
        assert np.array_equal(np.sort(q), np.unique(q)) and q.min() >= 1 and q.max() <= n
