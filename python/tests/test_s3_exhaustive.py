"""The exhaustive search (search/exhaustive.py) against MATLAB's dd_exhaustive on tiny problems. Work package M1-S3."""
import itertools

import numpy as np
import pytest

import reference as ref
import s3_common as s3
from dcedesign.errors import DceError
from dcedesign.feasible import dups, rowok
from dcedesign.search.candidates import candidate_pool
from dcedesign.search.exhaustive import exhaustive_search

pytestmark = pytest.mark.skipif(not s3.have("exhaustive.json"), reason="tests/reference/s3 is missing: run dce_dev_reference('Only', '^s3$')")
RECS = s3.load("exhaustive.json") if s3.have("exhaustive.json") else []
GOOD = [r for r in RECS if "error" not in r]
BAD = [r for r in RECS if "error" in r]
TIED = {"tiny_constraints"}         # MATLAB returns another design with exactly the same objective


def run(rec):
    Cs, DR, o = s3.setup(rec)
    if "deadline" in rec:
        o.deadline = rec["deadline"]            # MaxTime has passed
    pool = candidate_pool(Cs, DR, o)
    return Cs, DR, o, pool


@pytest.mark.parametrize("rec", GOOD, ids=[r["id"] for r in GOOD])
def test_optimum_is_matlabs(rec):
    Cs, DR, o, pool = run(rec)
    D, f, n_tried, n_valid = exhaustive_search(Cs, DR, o, pool)
    assert n_tried == rec["nTried"]
    assert n_valid == rec["nValid"]
    assert ref.close(f, rec["objective"], rtol=1e-10), ref.explain(f, rec["objective"])
    Dm = s3.levels(rec["design"])
    if rec["id"] in TIED:
        # two designs with the same objective to the last digit: which is found first is a matter of rounding
        assert not np.array_equal(D, Dm)
        assert ref.close(s3.objective(Cs, Dm, DR, o), s3.objective(Cs, D, DR, o), rtol=1e-14)
    else:
        assert np.array_equal(D, Dm)
    # the design is what it claims to be
    assert ref.close(s3.objective(Cs, D, DR, o), f, rtol=1e-10)
    assert rowok(Cs, D).all() and not dups(Cs, D).any()
    for k in range(Cs.K):
        c = np.bincount(D[:, k], minlength=int(Cs.L[k]))
        assert np.all(c >= Cs.lo[k]) and np.all(c <= Cs.hi[k])
    if n_tried <= 20000:
        # without a pool the function builds the same one
        D2, f2, _, _ = exhaustive_search(Cs, DR, o)
        assert f2 == f and np.array_equal(D2, D)


@pytest.mark.parametrize("rec", BAD, ids=[r["id"] for r in BAD])
def test_errors_are_matlabs(rec):
    Cs, DR, o, pool = run(rec)
    with pytest.raises(DceError) as e:
        exhaustive_search(Cs, DR, o, pool)
    assert e.value.identifier == rec["error"]["identifier"]
    assert e.value.message == rec["error"]["message"]


@pytest.mark.parametrize("name", ["tiny_strict", "tiny_frequency", "tiny_multiset", "tiny_bayes"])
def test_no_design_is_better(name):
    """The optimum against a plain loop over all sets of tasks, each evaluated from scratch."""
    rec = next(r for r in RECS if r["id"] == name)
    Cs, DR, o, pool = run(rec)
    D, f, _, n_valid = exhaustive_search(Cs, DR, o, pool)
    sets = itertools.combinations(range(pool.n), Cs.S) if Cs.unique else itertools.combinations_with_replacement(range(pool.n), Cs.S)
    best = np.inf
    valid = 0
    for i, combo in enumerate(sets):
        Dc = pool.D[list(combo)]
        if any(np.any(np.bincount(Dc[:, k], minlength=int(Cs.L[k])) < Cs.lo[k]) or np.any(np.bincount(Dc[:, k], minlength=int(Cs.L[k])) > Cs.hi[k])
               for k in range(Cs.K)):
            continue
        if dups(Cs, Dc).any():
            continue
        valid += 1
        if valid % 7 == 0 or n_valid <= 300:        # every design of a small problem, a seventh of a larger one
            best = min(best, s3.objective(Cs, Dc, DR, o))
    assert valid == n_valid
    assert f <= best * (1 + 1e-12)
    if n_valid <= 300:
        assert ref.close(f, best, rtol=1e-10)


def test_deadline_is_tested_after_every_chunk(monkeypatch):
    """With chunks of 100 designs and MaxTime passed, the search stops after the first chunk, as MATLAB's does after 20000."""
    from dcedesign.search import exhaustive

    rec = next(r for r in RECS if r["id"] == "tiny_none")
    Cs, DR, o, pool = run(rec)
    monkeypatch.setattr(exhaustive, "CHUNK", 100)
    o.deadline = 0.0
    with pytest.raises(DceError) as e:
        exhaustive_search(Cs, DR, o, pool)
    assert e.value.identifier == "dce:search:exhaustive"
    assert e.value.message == "MaxTime was reached after 100 of %d designs; an exhaustive search cannot be cut short." % rec["nValid"]


def test_small_pieces_give_the_same_optimum(monkeypatch):
    """Large stacks of information matrices are evaluated in pieces; the first of equal designs still wins."""
    from dcedesign.search import exhaustive

    rec = next(r for r in RECS if r["id"] == "tiny_bayes")
    Cs, DR, o, pool = run(rec)
    D, f, _, _ = exhaustive_search(Cs, DR, o, pool)
    monkeypatch.setattr(exhaustive, "_MAX_ELEMENTS", 500)
    D2, f2, _, _ = exhaustive_search(Cs, DR, o, pool)
    assert f2 == f and np.array_equal(D2, D)
