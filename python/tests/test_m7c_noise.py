"""The noise figure of a simulated panel criterion, dcedesign.evalnoise, against dd_evalnoise (work package M7-C).

Exact: the evaluations of tests/reference/m7c/noise.json use Halton draws and PanelIntegration = 'prior', for which
Python makes MATLAB's draws itself, also those of the repetitions. (The same figures of the evaluations of the other
reference files are compared with MATLAB's Sobol draws from draws.json: ``m7c_helpers.same_noise``, called by
test_evaluate.py, test_p1.py, test_orth.py and test_d1_evaluate.py.)
Statistical: the default integration, importance sampling with Sobol draws, whose random numbers are the package's own.
"""
import copy
import math

import numpy as np
import pytest

import advice_reference as ar
import m7c_helpers as m7c
import reference as ref
from dcedesign.evalnoise import relative_sd
from dcedesign.evaluate import evaluate
from dcedesign.info import PanelDiag
from dcedesign.report import report_text

pytestmark = pytest.mark.skipif(not m7c.have("noise"), reason="tests/reference/m7c is missing: run dce_dev_reference('Only', '^m7c') in MATLAB")

RUNS = m7c.load("noise")["runs"] if m7c.have("noise") else []
SEEDS = m7c.load("noise")["seeds"] if m7c.have("noise") else []
BY_ID = {w["id"]: w for w in RUNS}


def evaluated(w: dict, **more) -> dict:
    y = ref.vec(w["blocks"])
    opts = {**w["options"], "Verbose": 0, **({"Blocks": y} if y.size else {}), **more}
    return evaluate(copy.deepcopy(w["spec"]), ref.arr(w["values"]), **opts)


@pytest.mark.parametrize("w", RUNS, ids=[w["id"] for w in RUNS])
def test_noise(w):
    """The figure, its interval, every repeated value, the advice and the report."""
    r = evaluated(w)
    want = copy.deepcopy(w["result"])
    assert r["evaluationOptions"] == w["evaluationOptions"] and list(r["evaluationOptions"]) == list(w["evaluationOptions"])
    for mm, q in zip(r["models"], want["models"]):
        for f in ("Derror", "DerrorFixed", "Aerror", "AerrorFixed", "criterion"):
            assert ref.close(mm[f], q[f]), f
        if isinstance(q["panelIntegration"], dict):
            m7c.same_noise(mm["panelIntegration"], q["panelIntegration"])
        else:
            assert mm["panelIntegration"] is None
    assert ar.masked(r["advice"]) == ar.masked(want["advice"])
    want_text = w["report"]
    assert ar.mask_speed(report_text(r)) == ar.mask_speed(want_text)
    assert ("Simulation noise: " in want_text) == (w["id"] not in ("off", "not_identified"))


def test_reference_covers_the_texts():
    """Both warnings of the advice, both lines of the report, and the addition for Bayesian priors."""
    warn = [a["text"] for w in RUNS for a in w["result"]["advice"] if a["level"] == "warning"]
    text = "\n".join(w["report"] for w in RUNS)
    for s in ("A-error is simulated, and one evaluation", "D-error is simulated, and one evaluation", "At the prior means the figure is",
              "PanelBayesDraws for the prior draws", "are not finite (with those draws"):
        assert any(s in t for t in warn), s
    for s in ("one evaluation of the A-error", ", also of the priors", "; at the prior means ", "Simulation noise: not given, because "):
        assert s in text, s


def test_reported_values_do_not_depend_on_the_repetitions():
    """dce_selftest, section 9: 0, 2 and 4 repetitions; a repetition is the evaluation with its seed."""
    w = BY_ID["default"]
    off, two, four = (evaluated(w, EvalNoiseReps=k) for k in (0, 2, 4))
    a, b, c = (r["models"][0] for r in (off, two, four))
    for mm in (b, c):
        assert all(np.array_equal(a[f], mm[f]) for f in ("Derror", "Aerror", "information", "se"))
    assert a["panelIntegration"].repetitions is None and a["panelIntegration"].seMethod == "none" and math.isnan(a["panelIntegration"].se)
    g2, g4 = b["panelIntegration"].repetitions, c["panelIntegration"].repetitions
    assert np.array_equal(g4["Derror"][:3], g2["Derror"]) and g2["Derror"][0] == b["Derror"] and g2["seeds"][0] == two["seed"]
    again = evaluated(w, Seed=int(g2["seeds"][2]), EvalNoiseReps=0)["models"][0]
    assert again["Derror"] == g2["Derror"][2] and again["Aerror"] == g2["Aerror"][2]


def test_relative_sd():
    """The factors of the 95% interval for 2, 4 and 9 repetitions as dd_evalnoise states them; no figure with a value that is not finite."""
    rs = np.random.default_rng(1)
    for k, lo, hi in ((2, 0.52066, 6.28474), (4, 0.59914, 2.87357), (9, 0.69, 1.83)):
        s, ci, df, f95 = relative_sd(rs.normal(10, 1, k + 1))
        assert df == k and np.allclose(f95, (lo, hi), atol=1e-4 if k < 9 else 0.005) and np.allclose(ci, s * f95)
    for x in ([1, 1, np.inf], [1, np.nan, 2], [3], [-1, 1]):
        s, ci, df, f95 = relative_sd(x)
        assert math.isnan(s) and np.all(np.isnan(ci)) and np.all(np.isnan(f95)) and df == len(x) - 1
    assert PanelDiag().seMethod == "none"


@pytest.mark.parametrize("w", SEEDS, ids=[w["id"] for w in SEEDS])
def test_default_integration_statistically(w, request):
    """Importance sampling with the package's own random numbers against 40 seeds of MATLAB.

    The evaluations of one call with n - 1 repetitions are n independent values. Compared: their mean with MATLAB's
    (5 standard errors of the difference) and their relative standard deviation with MATLAB's (the logarithm of a
    sample s.d. of n normal values has the s.e. 1 / sqrt(2 (n - 1)); 5 of them, widened by 1.25 for tails).
    """
    slow = m7c.slow_on(request)
    if w["id"] == "bayes" and not slow:
        pytest.skip("slow: run with -m slow or DCE_SLOW=1")
    n = 40 if slow else 10
    r = evaluated(w, EvalNoiseReps=n - 1, Seed=101)
    pg = r["models"][0]["panelIntegration"]
    assert pg.integration == "importance" and pg.repetitions["evaluations"] == n
    for f, se in (("Derror", pg.se), ("DerrorFixed", pg.seFixed)):
        a, b = pg.repetitions[f], ref.vec(w[f])
        gap = abs(a.mean() - b.mean()) / math.sqrt(a.var(ddof=1) / a.size + b.var(ddof=1) / b.size)
        assert gap < 5, (f, gap)
        sb = b.std(ddof=1) / b.mean()
        assert abs(math.log(se / sb)) < 5 * 1.25 * math.sqrt(1 / (2 * (n - 1)) + 1 / (2 * (b.size - 1))), (f, se, sb)
