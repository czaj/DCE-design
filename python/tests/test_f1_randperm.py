"""MatlabMT.randperm against MATLAB's randperm (work package M4-F1).

Reference: tests/reference/f1/randperm.json, written by fullRandperm of dce_dev_reference.m: the results of
randperm(rs, n) and randperm(rs, n, k) for streams RandStream('mt19937ar', 'Seed', s), and how many uniform
numbers each call took from its stream. dce_full draws its random fraction with randperm(rs, n, k).
"""
import json
import os

import numpy as np
import pytest

import reference as ref
from dcedesign._matlab import MatlabMT

FILE = os.path.join(ref.REF, "f1", "randperm.json")
pytestmark = pytest.mark.skipif(not os.path.isfile(FILE), reason="tests/reference/f1 is missing: run dce_dev_reference in MATLAB")


def _data() -> dict:
    if not os.path.isfile(FILE):
        return {"sweep": [], "cases": []}
    with open(FILE, encoding="utf-8") as f:
        return json.load(f)


DATA = _data()


def has_taken(rs: MatlabMT, seed: int, taken: int) -> bool:
    """The stream has given `taken` uniform numbers: its next one is that of a fresh stream after as many."""
    fresh = MatlabMT(seed)
    if taken:
        fresh.rand(1, taken)
    return rs.rand() == fresh.rand()


def test_every_k_up_to_ten():
    """n = 1..10, every k (0 stands for randperm(rs, n)), seeds 1..12: the numbers and the state of the stream."""
    count = 0
    for q in DATA["sweep"]:
        want = ref.arr(q["perms"]).astype(int)
        taken = ref.vec(q["taken"]).astype(int)
        for s in range(1, want.shape[0] + 1):
            rs = MatlabMT(s)
            p = rs.randperm(q["n"]) if q["k"] == 0 else rs.randperm(q["n"], q["k"])
            assert np.array_equal(p, want[s - 1]), (q["n"], q["k"], s)
            assert taken[s - 1] >= 0 and has_taken(rs, s, taken[s - 1]), (q["n"], q["k"], s)
            count += 1
    assert count == 12 * sum(n + 1 for n in range(1, 11))


def same(p: np.ndarray, q: dict, name: str) -> None:
    """A result against the reference: whole, or by its ends and the two sums that MATLAB wrote."""
    if name in q:
        assert np.array_equal(p, ref.vec(q[name]))
        return
    assert np.array_equal(p[:20], ref.vec(q[name + "Head"])) and np.array_equal(p[-20:], ref.vec(q[name + "Tail"]))
    assert int(p.sum()) == q[name + "Sum"]
    assert int(((p * np.arange(1, p.size + 1)) % 9973).sum()) == q[name + "Check"]


@pytest.mark.parametrize("q", DATA["cases"], ids=["seed%d_%d_of_%d" % (q["seed"], q["k"], q["n"]) for q in DATA["cases"]])
def test_single_case(q):
    """Larger cases on both sides of the borders between the procedures (k = n, 4k < n, the rest)."""
    rs = MatlabMT(q["seed"])
    p = rs.randperm(q["n"], q["k"])
    assert p.size == q["k"] and np.unique(p).size == q["k"] and p.min() >= 1 and p.max() <= q["n"]
    same(p, q, "perm")
    assert has_taken(rs, q["seed"], q["permTaken"])
    if "allTaken" in q:
        rs = MatlabMT(q["seed"])
        same(rs.randperm(q["n"]), q, "all")
        assert has_taken(rs, q["seed"], q["allTaken"])


def test_edges():
    assert MatlabMT(1).randperm(0).size == 0 and MatlabMT(1).randperm(0, 0).size == 0 and MatlabMT(1).randperm(5, 0).size == 0
    assert MatlabMT(1).randperm(1, 1).tolist() == [1] and MatlabMT(1).randperm(1).tolist() == [1]
    with pytest.raises(ValueError):
        MatlabMT(1).randperm(3, 4)
