"""MATLAB's generator of the search, RandStream('mrg32k3a') with substreams, against MATLAB (tests/reference/s4/mrg.json).

Every number is compared without tolerance: the states for seeds and
substreams, the uniform numbers, ``randi``, ``randperm(n)``, ``randperm(n, 2)``
and the sequence of calls that dd_kick makes.
"""
import numpy as np
import pytest

import reference as ref
import s4_common as s4
from dcedesign import _mrg
from dcedesign._mrg import MatlabGenerator, MatlabMRG, matlab_generator, mrg_state

needs = pytest.mark.skipif(not s4.have("mrg"), reason="tests/reference/s4/mrg.json is missing: run dce_dev_reference('Only', 's4:mrg')")
G = s4.load("mrg") if s4.have("mrg") else {"seeds": [], "substreams": [], "calls": []}


def ints(x) -> list:
    return [int(v) for v in ref.arr(x).ravel(order="F")]


@needs
@pytest.mark.parametrize("q", G["seeds"] + G["substreams"], ids=lambda q: "seed%d-sub%d" % (q["seed"], q["substream"]))
def test_state_and_uniform_numbers(q):
    rs = MatlabMRG(q["seed"], q["substream"])
    assert list(rs.state) == ints(q["state"])
    u = ref.arr(q["rand"]).ravel()
    assert rs.rand(1, u.size).ravel().tolist() == u.tolist()
    assert list(rs.state) == ints(q["stateAfter"])
    assert list(mrg_state(q["seed"], q["substream"])) == ints(q["state"])


@needs
def test_seeds_cover_the_special_cases():
    seeds = {q["seed"] for q in G["seeds"]}
    # the seed vector (s, s + 1, s + 2) wraps at 2^32, and is reduced by the two moduli
    assert {0, 1, 2 ** 31, _mrg.M2, _mrg.M1, 2 ** 32 - 2, 2 ** 32 - 1} <= seeds
    assert max(q["substream"] for q in G["substreams"]) == 5000000
    assert G["seedTooLarge"]["identifier"] == "MATLAB:RandStream:BadSeed"
    with pytest.raises(ValueError):
        mrg_state(2 ** 32)
    with pytest.raises(ValueError):
        mrg_state(1, 0)


@needs
@pytest.mark.parametrize("q", G["calls"], ids=lambda q: "seed%d-sub%d" % (q["seed"], q["substream"]))
def test_calls(q):
    def new():
        return MatlabMRG(q["seed"], q["substream"])

    assert new().rand(1, 40).ravel().tolist() == ref.arr(q["rand"]).ravel().tolist()
    assert np.array_equal(new().rand(3, 2), ref.arr(q["rand32"]))          # a matrix is filled column by column
    for w in q["randi"]:
        rs = new()
        assert rs.randi(int(w["n"]), 1, 12).ravel().tolist() == ints(w["values"]), w["n"]
        assert rs.rand() == w["next"]
        g = MatlabGenerator(new())
        assert [g.integers(int(w["n"])) + 1 for _ in range(12)] == ints(w["values"])
        assert g.random() == w["next"]
    w = q["randiScalars"]                   # randi(rs, 1) takes a number from the stream as well
    g = MatlabGenerator(new())
    assert [g.integers(n) + 1 for n in ints(w["n"])] == ints(w["values"])
    assert g.random() == w["next"]
    w = q["randiColumn"]
    g = MatlabGenerator(new())
    assert (g.integers(int(w["n"]), size=6) + 1).tolist() == ints(w["values"])
    assert g.random() == w["next"]
    for w in q["randperm"]:
        rs = new()
        assert rs.randperm(int(w["n"])).tolist() == ints(w["values"]), w["n"]
        assert rs.rand() == w["next"]
        g = MatlabGenerator(new())
        assert (g.permutation(int(w["n"])) + 1).tolist() == ints(w["values"])
        assert g.random() == w["next"]
    for w in q["randperm2"]:                # 2 of n: three procedures (n = 2, n up to 8, larger n)
        n = int(w["n"])
        want = ref.arr(w["values"]).astype(int)
        rs = new()
        assert [rs.randperm(n, 2).tolist() for _ in range(3)] == want.tolist(), n
        assert rs.rand() == w["next"]
        g = MatlabGenerator(new())
        assert [[v + 1 for v in g.pair(n)] for _ in range(3)] == want.tolist(), n
        assert g.random() == w["next"]
    w = q["kicks"]                          # the calls of dd_kick: a column, then two rows
    g = MatlabGenerator(new())
    got = []
    for _ in range(40):
        k = g.integers(int(w["K"])) + 1
        i, j = g.pair(int(w["S"]))
        got.append([k, i + 1, j + 1])
    assert got == ref.arr(w["values"]).astype(int).tolist()
    assert g.random() == w["next"]


def test_generator_of_a_substream_is_its_own():
    a = matlab_generator(3, 2)
    b = matlab_generator(3, 2)
    u = [a.random() for _ in range(5)]
    assert u == [b.random() for _ in range(5)]
    assert u != [matlab_generator(3, 3).random() for _ in range(5)]
    assert u != [matlab_generator(4, 2).random() for _ in range(5)]
    assert all(0 < v < 1 for v in u)


def test_recurrence_constants():
    # L'Ecuyer (1999): the two components, and the jump of 2^76 steps as RngStreams tabulates it (A1p76, A2p76)
    assert _mrg._JUMP[0] == ((82758667, 1871391091, 4127413238), (3672831523, 69195019, 1871391091),
                             (3672091415, 3528743235, 69195019))
    assert _mrg._JUMP[1] == ((1511326704, 3759209742, 1610795712), (4292754251, 1511326704, 3889917532),
                             (3859662829, 4292754251, 3708466080))
