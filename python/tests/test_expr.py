"""Constraint expressions: MATLAB's operators and their precedence, evaluated task by task."""
import numpy as np
import pytest

from dcedesign import DceError
from dcedesign.compile import compile_spec


def spec(**kw):
    u = "b_q*q + b_c*c"
    s = {"alternatives": ["a", "b", "sq"], "rows": 12,
         "attributes": {"q": [0, 1, 2], "c": [0, 10, 20, 30]},
         "altLevels": {"a": {"c": [10, 20, 30]}, "b": {"c": [10, 20, 30]}},
         "fixed": {"sq": {"q": 0, "c": 0}},
         "model": {"utility": {"a": u, "b": u, "sq": "asc"}, "priors": {"b_q": 0.5, "b_c": -0.05}},
         "dominance": False}
    s.update(kw)
    return s


def run(expr):
    C = compile_spec(spec(reject=[expr]))
    L = C.L
    D = np.array([[i, j, k, l] for i in range(L[0]) for j in range(L[1]) for k in range(L[2]) for l in range(L[3])])
    aq, ac, bq, bc = (C.LV[k][D[:, k]] for k in range(4))
    return C.rejectFun[0](D, C.LV), aq, ac, bq, bc


@pytest.mark.parametrize("expr, fun", [
    ("a.q == b.q", lambda aq, ac, bq, bc: aq == bq),
    ("a.q ~= b.q & a.c > b.c", lambda aq, ac, bq, bc: (aq != bq) & (ac > bc)),
    ("a.q > 1 | b.q > 1 & a.c >= 20", lambda aq, ac, bq, bc: (aq > 1) | ((bq > 1) & (ac >= 20))),
    ("~a.q == 1", lambda aq, ac, bq, bc: (aq == 0)),                       # (~a.q) == 1
    ("-a.q + 2 * b.q - 1 > 0", lambda aq, ac, bq, bc: -aq + 2 * bq - 1 > 0),
    ("a.c - sq.c > 15", lambda aq, ac, bq, bc: ac > 15),
    ("a.c / 10 .* b.q ./ 2 >= 1", lambda aq, ac, bq, bc: ac / 10 * bq / 2 >= 1),
    ("abs(a.c - b.c) > 10", lambda aq, ac, bq, bc: np.abs(ac - bc) > 10),
    ("min(a.c, b.c) == 10 & max(a.q, b.q) == 2", lambda aq, ac, bq, bc: (np.minimum(ac, bc) == 10) & (np.maximum(aq, bq) == 2)),
    ("mod(a.c + b.c, 30) == 0", lambda aq, ac, bq, bc: np.mod(ac + bc, 30) == 0),
    ("round(a.c / 20) == 1", lambda aq, ac, bq, bc: np.isin(ac, [10, 20])),             # 0.5 rounds to 1, 1.5 to 2
    ("xor(a.q, b.q) & not(a.q)", lambda aq, ac, bq, bc: (aq == 0) & (bq != 0)),
    ("(a.q > 1) == (b.q > 1) & true", lambda aq, ac, bq, bc: (aq > 1) == (bq > 1)),
    ("a.q + (a.c > 10) >= 2", lambda aq, ac, bq, bc: aq + (ac > 10) >= 2),
    ("a.c > 1e1 & b.c < .3e2", lambda aq, ac, bq, bc: (ac > 10) & (bc < 30)),
])
def test_expression(expr, fun):
    got, aq, ac, bq, bc = run(expr)
    assert got.dtype == bool
    assert np.array_equal(got, fun(aq, ac, bq, bc))


@pytest.mark.parametrize("expr", ["a.q == ", "a.q = 1", "a.q > 0 && b.q > 0", "(a.q > 0", "a.q 1", "abs(a.q, 1) > 0",
                                  "import(a.q)", "a.q > 0; b.q", "a.q ^ 2 > 1", "__import__('os').system('x') | a.q"])
def test_rejected(expr):
    with pytest.raises(DceError) as e:
        compile_spec(spec(reject=[expr]))
    assert e.value.identifier == "dce:spec:constraint"
