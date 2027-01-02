"""MATLAB's Halton draws can be reproduced number for number (a target for work package M2-D1)."""
import numpy as np
import pytest
from scipy.special import erfcinv

import reference as ref
from dcedesign import _matlab
from dcedesign.compile import compile_spec

CID = "bayes_halton"
pytestmark = pytest.mark.skipif(CID not in ref.case_ids(), reason="case bayes_halton is missing: run dce_dev_reference in MATLAB")


def test_prior_draws_of_matlab():
    c = ref.case(CID)
    d = next(q for q in c["designs"] if "draws" in q)
    C = compile_spec(d["result"]["spec"], True)
    Mm = C.model[0]
    w = d["draws"]["bayes"][0]
    R = int(w["R"])
    B_matlab = ref.arr(w["B"]).reshape(Mm.P, R, order="F").T
    ib = np.flatnonzero(Mm.bdist > 0)
    # dd_draws: the points of model m (1-based) come from the seed "Seed + 1" + 7919*m
    u = _matlab.halton_points(R, ib.size, d["draws"]["seed"] + 7919 * 1)
    B = np.tile(Mm.b0, (R, 1))
    for i, p in enumerate(ib):
        if Mm.bdist[p] == 1:
            B[:, p] = Mm.ba[p] - Mm.bb[p] * np.sqrt(2) * erfcinv(2 * u[:, i])
        else:
            B[:, p] = Mm.ba[p] + (Mm.bb[p] - Mm.ba[p]) * u[:, i]
    assert ref.close(B, B_matlab, rtol=1e-12), ref.explain(B, B_matlab)
