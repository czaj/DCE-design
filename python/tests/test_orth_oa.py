"""dcedesign._oa against private/dd_oa.m (work package M4-O1): the search for orthogonal arrays.

Reference numbers: tests/reference/orth/oa.json, written by refOrth of dce_dev_reference.m. Every sequence
is one stream RandStream('mt19937ar', 'Seed', seed) with several calls of dd_oa on it. dd_oa draws only
randperm(rs, S) and counts in whole numbers, so with MatlabMT the Python function must return MATLAB's
array entry for entry and leave the stream at the same place.
"""
import math

import numpy as np
import pytest

import orth_helpers as oh
import reference as ref
from dcedesign._matlab import MatlabMT
from dcedesign._oa import _improve_column, _orth_deviation, oa
from dcedesign.errors import DceError

pytestmark = pytest.mark.skipif(not oh.have(), reason="tests/reference/orth is missing: run dce_dev_reference in MATLAB")

SEQ = oh.sequences()


@pytest.mark.parametrize("sid", list(SEQ))
def test_same_arrays_as_matlab(sid):
    """Every array of a sequence is MATLAB's, also the nearest one when none is orthogonal; then the same next number."""
    q = SEQ[sid]
    rs = MatlabMT(int(q["seed"]))
    for w in q["calls"]:
        Lv = ref.vec(w["levels"]).astype(int)
        if "error" in w:
            with pytest.raises(DceError) as err:
                oa(w["rows"], Lv, w["tries"], rs)
            assert err.value.identifier == w["error"]["identifier"] == "dce:orthogonal:rows"
            assert err.value.message == w["error"]["message"]
            continue
        A, is_oa, dev = oa(w["rows"], Lv, w["tries"], rs)
        want = ref.arr(w["A"]).astype(int).reshape(w["rows"], Lv.size) - 1
        assert A.dtype.kind == "i" and np.array_equal(A, want)
        assert is_oa is w["isOA"]
        assert abs(dev - w["maxDev"]) <= 1e-14 * max(1.0, w["maxDev"])
        # what MATLAB's outputs mean, checked on its own numbers
        assert oh.is_orthogonal(want, Lv) is w["isOA"]
        assert (w["maxDev"] == 0) is w["isOA"]
    assert rs.rand() == q["next"]                       # the stream is where MATLAB's is


def test_a_seed_for_which_the_selftest_would_fail():
    """With seed 4 in place of 5 the third array of dce_selftest.m:741 is not found, in MATLAB and here."""
    if "selftest_seed4" not in SEQ:
        pytest.skip("the sequence selftest_seed4 is not in the reference")
    found = [w["isOA"] for w in SEQ["selftest_seed4"]["calls"]]
    assert found == [True, True, False, True, True, True]
    assert [w["isOA"] for w in SEQ["selftest"]["calls"]] == [True] * 6


def test_reference_covers_both_outcomes():
    found = [w["isOA"] for q in SEQ.values() for w in q["calls"] if "A" in w]
    assert sum(found) >= 30 and len(found) - sum(found) >= 15
    assert max(w["rows"] for q in SEQ.values() for w in q["calls"]) == 144


@pytest.mark.parametrize("seed", [1, 2, 3, 6, 7])
def test_arrays_of_the_selftest_other_seeds(seed):
    """dce_selftest.m:741: L8, L9, L16, L12 (2^11), L18 (2 x 3^7), L36 (3^4 x 2^2) are found with 30 tries.

    Seed 5, that of the self-test, and seed 4 are in the reference. The search is a random one: of the
    seeds 1 to 20 it misses one array for one seed (4^5 in 16 rows, seed 4; sequence selftest_seed4).
    """
    rs = MatlabMT(seed)
    for S, Lv in [(8, [2] * 7), (9, [3] * 4), (16, [4] * 5), (12, [2] * 11), (18, [2] + [3] * 7), (36, [3, 3, 3, 3, 2, 2])]:
        A, is_oa, dev = oa(S, Lv, 30, rs)
        assert A.shape == (S, len(Lv)) and is_oa and dev == 0 and oh.is_orthogonal(A, Lv)


def test_columns_are_balanced_also_without_an_array():
    """Every level equally often in every column, whatever the search finds; the deviation is that of the pair counts."""
    for S, Lv, tries in [(9, [3] * 6, 2), (12, [3, 2, 2, 2, 2, 2], 2), (6, [3, 2, 2], 3), (12, [4, 6], 3), (8, [2] * 6 + [4], 2)]:
        A, is_oa, dev = oa(S, Lv, tries, MatlabMT(7))
        assert not is_oa and dev > 0
        for k, L in enumerate(Lv):
            assert np.array_equal(np.bincount(A[:, k], minlength=L), np.full(L, S // L))
        worst = 0.0
        for a in range(len(Lv)):
            for b in range(a + 1, len(Lv)):
                e = S / (Lv[a] * Lv[b])
                worst = max(worst, np.max(np.abs(oh.pair_counts(A, a, b) - e)) / e)
        assert dev == pytest.approx(worst, rel=1e-15)
        assert dev == _orth_deviation(A, np.array(Lv))


def test_one_column_and_no_column():
    A, is_oa, dev = oa(6, [3], 5, MatlabMT(1))
    assert A.shape == (6, 1) and is_oa and dev == 0 and sorted(A[:, 0].tolist()) == [0, 0, 1, 1, 2, 2]
    rs = MatlabMT(1)
    A, is_oa, dev = oa(4, [], 5, rs)
    assert A.shape == (4, 0) and is_oa and dev == 0
    assert rs.rand() == MatlabMT(1).rand()              # nothing was drawn


def test_same_seed_same_array():
    a = oa(36, [3, 2, 3, 2, 2], 20, MatlabMT(9))[0]
    assert np.array_equal(a, oa(36, [3, 2, 3, 2, 2], 20, MatlabMT(9))[0])
    assert not np.array_equal(a, oa(36, [3, 2, 3, 2, 2], 20, MatlabMT(10))[0])


def g_of(col: np.ndarray, Delta: np.ndarray) -> float:
    """g by its definition: the sum of Delta over the pairs of rows with the same entry."""
    return float(sum(Delta[i, j] for i in range(col.size) for j in range(i + 1, col.size) if col[i] == col[j]))


def test_improve_column():
    """The exchanges never raise g, the g returned is that of the column, and no exchange of two entries lowers it further."""
    rng = np.random.default_rng(3)
    for S, Ls in [(12, [3, 2, 2]), (18, [3, 3, 2]), (16, [4, 4, 2, 2]), (9, [3, 3, 3, 3, 3])]:
        Delta = np.zeros((S, S))
        for L in Ls[:-1]:                               # columns placed so far: random balanced ones
            c = rng.permutation(np.repeat(np.arange(L), S // L))
            Delta += L * (c[:, None] == c[None, :])
            np.fill_diagonal(Delta, 0)
        L = Ls[-1]
        start = rng.permutation(np.repeat(np.arange(L), S // L))
        col, g = _improve_column(start, Delta, L)
        assert np.array_equal(np.bincount(col, minlength=L), np.full(L, S // L))        # still balanced
        assert g == g_of(col, Delta) and g <= g_of(start, Delta)
        assert not np.shares_memory(col, start)
        for a in range(S):
            for b in range(a + 1, S):
                if col[a] != col[b]:
                    other = col.copy()
                    other[a], other[b] = other[b], other[a]
                    assert g_of(other, Delta) >= g


def test_rows_must_fit():
    """dd_oa.m:16-18. The number is written as sprintf('%d') writes it."""
    with pytest.raises(DceError) as err:
        oa(10, [2, 3], 5, MatlabMT(1))
    assert err.value.identifier == "dce:orthogonal:rows"
    assert err.value.message == "The number of rows (10) must be a multiple of every number of levels."
    with pytest.raises(DceError) as err:
        oa(math.inf, [2, 3], 5, MatlabMT(1))
    assert err.value.message == "The number of rows (Inf) must be a multiple of every number of levels."
