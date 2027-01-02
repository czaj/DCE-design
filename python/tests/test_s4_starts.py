"""Starts and perturbations on MATLAB's substreams: the designs of dd_initial and dd_kick, row for row.

tests/reference/s4/starts.json holds, for 48 specifications, the designs
that dd_initial builds on the substreams of the first starts of dd_search
(two seeds), rounds of dd_kick on the substreams of the first stage, and the
next uniform number of the stream after each. ``initial_design`` and ``kick``
with ``_mrg.matlab_generator`` must give the same designs and leave the
stream at the same place. That is the first half of "the same design as
MATLAB for the same seed"; the second half is in test_s4_design.py.
"""
import os

import numpy as np
import pytest

import reference as ref
import s4_common as s4
from dcedesign._mrg import matlab_generator
from dcedesign.compile import compile_spec
from dcedesign.errors import DceError
from dcedesign.search._rows import RowCheck
from dcedesign.search.initial import initial_design
from dcedesign.search.kick import kick

needs = pytest.mark.skipif(not s4.have("starts"), reason="tests/reference/s4/starts.json is missing: run dce_dev_reference('Only', 's4:starts')")
CASES = s4.load("starts")["cases"] if s4.have("starts") else []
#: a start that cannot be built takes seconds (8 attempts); one of them stays in the default run
SLOW = {"task_t22_infeasible"}
#: the specifications of the default run; all 48 with -m slow or DCE_SLOW=1
QUICK = {"base3", "frequency_rules", "constraint_operators", "dominance_list_sq", "scenario", "single_level", "units",
         "three_factors", "balance_none_maxprob", "labelled_dominance_list", "two_models", "water_main_bayes",
         "task_t01_basic_sq", "task_t06_constraints", "task_t09_panel_mxl", "task_t19_maxprob"}


def slow(request) -> bool:
    return "slow" in (request.config.getoption("markexpr") or "") or os.environ.get("DCE_SLOW") == "1"


def check_case(q: dict, starts: list) -> tuple:
    C = compile_spec(ref.case(q["id"])["spec"])
    assert C.hash == q["hash"], "the case file and tests/reference/s4 were written from different specifications"
    assert np.array_equal(s4.matlab_hash(C), ref.arr(q["hashW"]).ravel().astype(np.int64))
    check = RowCheck(C)
    n_starts = n_kicks = 0
    for w in starts:
        g = matlab_generator(w["seed"], w["substream"])
        if "error" in w:
            with pytest.raises(DceError) as err:
                initial_design(C, g, check)
            assert err.value.identifier == w["error"]["identifier"]
            assert err.value.message == w["error"]["message"]       # the shares of 4000 random tasks included
        else:
            D = initial_design(C, g, check)
            assert np.array_equal(D, ref.arr(w["D"]).astype(np.int64) - 1), (q["id"], w["seed"], w["substream"])
            n_starts += 1
        assert g.random() == w["next"], "the stream is not where MATLAB's is after the start"
        for size in (2, 1, 5):
            k = w.get("kick%d" % size)
            if k is None:
                continue
            g = matlab_generator(w["seed"], k["substream"])
            Dk = D
            for step in k["D"]:
                Dk = kick(C, Dk, g, size, check)
                assert np.array_equal(Dk, ref.arr(step).astype(np.int64) - 1), (q["id"], w["seed"], size)
                n_kicks += 1
            assert g.random() == k["next"]
    return n_starts, n_kicks


@needs
@pytest.mark.parametrize("q", [q for q in CASES if q["id"] in QUICK], ids=lambda q: q["id"])
def test_starts_and_kicks_are_matlabs(q):
    n_starts, n_kicks = check_case(q, q["starts"])
    assert n_starts >= 4 and n_kicks >= 24


@needs
@pytest.mark.slow
@pytest.mark.parametrize("q", [q for q in CASES if q["id"] not in QUICK | SLOW], ids=lambda q: q["id"])
def test_starts_and_kicks_are_matlabs_all(q, request):
    if not slow(request):
        pytest.skip("slow: run with -m slow or DCE_SLOW=1")
    n_starts, n_kicks = check_case(q, q["starts"])
    assert n_starts >= 4 and n_kicks >= 24


@needs
@pytest.mark.parametrize("q", [q for q in CASES if q["id"] in SLOW], ids=lambda q: q["id"])
def test_message_of_a_start_that_cannot_be_built(q):
    """dd_initial gives up after 8 designs; its message quotes shares of 4000 random tasks from the stream of the start."""
    failed = [w for w in q["starts"] if "error" in w]
    assert failed and all(w["error"]["identifier"] == "dce:search:infeasible" for w in failed)
    check_case(q, failed[:1])


@needs
@pytest.mark.slow
@pytest.mark.parametrize("q", [q for q in CASES if q["id"] in SLOW], ids=lambda q: q["id"])
def test_all_failing_starts(q, request):
    if not slow(request):
        pytest.skip("slow: run with -m slow or DCE_SLOW=1")
    check_case(q, q["starts"])


@needs
def test_without_a_shared_row_check_the_start_is_the_same():
    q = next(q for q in CASES if q["id"] == "task_t06_constraints")
    C = compile_spec(ref.case(q["id"])["spec"])
    w = q["starts"][0]
    D = initial_design(C, matlab_generator(w["seed"], w["substream"]))
    assert np.array_equal(D, ref.arr(w["D"]).astype(np.int64) - 1)
    k = w["kick2"]
    assert np.array_equal(kick(C, D, matlab_generator(w["seed"], k["substream"]), 2), ref.arr(k["D"][0]).astype(np.int64) - 1)


def test_numpy_generators_still_work():
    """``kick`` draws its two rows itself when the generator has no ``pair`` (numpy's generators)."""
    from dcedesign import rng

    C = compile_spec(ref.case("base3")["spec"])
    D = initial_design(C, rng.stream(1, rng.START, 0, 1))
    D2 = kick(C, D, rng.stream(1, rng.KICK, 1, 1), 2)
    assert D2.shape == D.shape and not np.array_equal(D, D2)
    assert all(np.array_equal(np.sort(D[:, k]), np.sort(D2[:, k])) for k in range(C.K))
