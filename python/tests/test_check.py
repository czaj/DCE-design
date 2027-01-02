"""dcedesign.check against dce_check: columns, coefficients, the reading of the priors, notes."""
import math

import numpy as np
import pytest

import reference as ref
import dcedesign

pytestmark = pytest.mark.skipif(not ref.have_reference(), reason="tests/reference is missing: run dce_dev_reference in MATLAB")
IDS = [c for c in ref.case_ids() if "error" not in ref.case(c)["check"]]


def same_number(a, b):
    return (isinstance(a, float) and isinstance(b, float) and math.isnan(a) and math.isnan(b)) or a == b


@pytest.mark.parametrize("cid", IDS)
def test_check(cid):
    c = ref.case(cid)
    w = c["check"]
    info = dcedesign.check(c["spec"])
    for f in ("name", "blocks", "alternatives", "fixed", "reject", "require", "dominancePairs", "notes", "specHash"):
        assert info[f] == w[f], f
    assert same_number(float(info["rows"]), float(w["rows"]))
    assert abs(info["feasibleShare"] - w["feasibleShare"]) < 1e-12
    cols = info["columns"]
    assert [{k: cols[k][i] for k in cols} for i in range(len(cols["Column"]))] == w["columns"]
    assert len(info["models"]) == len(w["models"])
    for mm, q in zip(info["models"], w["models"]):
        for f in ("name", "type", "stat", "weight", "reading"):
            assert mm[f] == q[f], f
        t = mm["coefficients"]
        for i, row in enumerate(q["coefficients"]):
            for k in row:
                assert same_number(t[k][i], row[k]), (k, i, t[k][i], row[k])


@pytest.mark.parametrize("cid", IDS)
def test_check_advice(cid):
    """Topics, levels and texts of the advice, word for word and in MATLAB's order.

    Masked: the two figures that come from the speed of the computer (designs
    evaluated per second and the time that follows from it); see
    advice_reference.py. test_a1_advice.py compares them too, at MATLAB's rate.
    """
    from advice_reference import masked

    assert masked(dcedesign.check(ref.case(cid)["spec"])["advice"]) == masked(ref.case(cid)["check"]["advice"])
