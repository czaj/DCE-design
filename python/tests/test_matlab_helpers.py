"""MATLAB behaviours that names, messages and the identification of specifications depend on."""
import numpy as np
import pytest

import reference as ref
from dcedesign import _matlab
from dcedesign.expr import as_decimal

pytestmark = pytest.mark.skipif(not ref.have_reference(), reason="tests/reference is missing: run dce_dev_reference in MATLAB")


def probes():
    return ref.index()["probes"]


def test_jsonencode_numbers():
    p = probes()
    for x, want in zip(ref.vec(p["numbers"]), p["jsonencode"]):
        assert _matlab.json_number(x) == want


def test_num2str_mat2str_sprintf():
    p = probes()
    for x, n2s, m2s, g in zip(ref.vec(p["numbers"]), p["num2str"], p["mat2str"], p["sprintf_g"]):
        assert _matlab.num2str(x) == n2s
        assert _matlab.mat2str(x) == m2s
        assert "%g" % x == g
    for v, n2s, m2s, col in zip(p["vectors"], p["vectorNum2str"], p["vectorMat2str"], p["columnMat2str"]):
        v = ref.vec(v)
        assert _matlab.num2str(v) == n2s
        assert _matlab.mat2str(v) == m2s
        assert _matlab.mat2str(v, column=True) == col


def test_mersenne_twister_stream():
    p = probes()
    assert np.array_equal(_matlab.MatlabMT(4711).rand(3, 2), ref.arr(p["rand4711"]))
    assert np.array_equal(_matlab.MatlabMT(4711).randi(7, 8), ref.vec(p["randi4711"]))
    assert np.array_equal(_matlab.MatlabMT(12345).randi(2 ** 20, 5), ref.vec(p["randi12345"]))


def test_round_half_away_from_zero():
    assert list(_matlab.mround(np.array([2.5, -2.5, 0.5, -0.5, 1.4999, 0.49999999999999994]))) == [3, -3, 1, -1, 1, 0]


def test_as_decimal():
    lv = np.array([0.1, 0.2, 0.1 + 0.2, 0.4, 0.5])
    assert as_decimal(lv)[2] == 0.3
    assert as_decimal(5.551115123125783e-17, [-0.3, 0.5]) == 0
    assert as_decimal(1 / 3, [1.0]) == 1 / 3
    assert as_decimal(0.0) == 0


def test_names():
    assert _matlab.isvarname("b_cost") and not _matlab.isvarname("2nd") and not _matlab.isvarname("end") and not _matlab.isvarname("a.b")
    assert _matlab.make_unique_strings(["Task", "a_cost", "a_cost"], ["Task", "Block"]) == ["Task_1", "a_cost", "a_cost_1"]
