"""The features of the work packages M7-B, M7-C and M7-D together, against MATLAB (tests/reference/int, written by refInt).

The noise figure of a simulated panel criterion when that criterion is the C-error or the S-error; correlated priors
(priorCovariance) with these criteria; the update of a design after a pilot for a specification that has them, or
``wtp``; and the command line for all of it. Every draw is a Halton point and every panel model is integrated over its
prior draws, so that Python makes MATLAB's draws itself and nothing is fed in. Two evaluations with the default
integration, whose random numbers are the package's own, are compared statistically.
"""
import copy
import json
import math
import os
from functools import lru_cache

import numpy as np
import pytest

import m7c_helpers as m7c
import reference as ref
import test_m7b_criteria as crit_tests
import test_m7b_search as search_tests
import test_m7d_cli as cli_tests
import test_m7d_update as update_tests
import dcedesign
from dcedesign.compile import compile_spec
from dcedesign.crit import critvec
from dcedesign.draws import draws
from dcedesign.evaluate import _evaluate
from dcedesign.options import make_options
from dcedesign.search.model import search_model
from test_m7d_cli import matlab_stream  # noqa: F401  (a fixture)
from test_s4_design import slow

INT = os.path.join(ref.REF, "int")
pytestmark = pytest.mark.skipif(not os.path.isfile(os.path.join(INT, "cov.json")),
                                reason="tests/reference/int is missing: run dce_dev_reference('Only', '^int') in MATLAB")


@lru_cache(maxsize=None)
def load(name: str) -> dict:
    with open(os.path.join(INT, name + ".json"), encoding="utf-8") as f:
        return json.load(f)


def runs(name: str, key: str = "runs") -> list:
    return load(name)[key] if os.path.isfile(os.path.join(INT, name + ".json")) else []


def ident(rec) -> str:
    return rec["id"]


EVALUATIONS = runs("noise") + runs("cov")
BY_ID = {w["id"]: w for w in runs("noise")}


@lru_cache(maxsize=None)
def _evaluated(k: int) -> dict:
    w = EVALUATIONS[k]
    y = ref.vec(w["blocks"])
    r = _evaluate(copy.deepcopy(w["spec"]), ref.arr(w["values"]), {**w["options"], "Verbose": 0, **({"Blocks": y} if y.size else {})}, None)
    r["created"] = w["created"]
    return r


def evaluated(w: dict) -> dict:
    return copy.deepcopy(_evaluated(next(k for k, q in enumerate(EVALUATIONS) if q is w)))


# ----------------------------------------------------------------------------- evaluations
@pytest.mark.parametrize("w", EVALUATIONS, ids=ident)
def test_evaluation(w):
    """Every criterion, the willingness to pay, the noise figure with all repeated values, the report and the advice."""
    r = evaluated(w)
    for mm, q in zip(r["models"], w["result"]["models"]):
        if isinstance(q["panelIntegration"], dict):
            m7c.same_noise(mm["panelIntegration"], q["panelIntegration"])
        else:
            assert mm["panelIntegration"] is None
    crit_tests.same_advice(r["advice"], w["result"]["advice"])
    crit_tests.same_evaluation(r, w)


@pytest.mark.parametrize("w", EVALUATIONS, ids=ident)
def test_files(w, tmp_path):
    """MATLAB's own result: the exported .json file byte for byte (length and SHA-256), the report character for character."""
    crit_tests.same_files(w, tmp_path)


def test_noise_is_that_of_the_criterion():
    """dce_selftest, topic criteria: the noise figure of the simulated criterion is that of the S-error (C-error)."""
    for cid, name in (("s", "Serror"), ("c", "Cerror"), ("s_simulated", "Serror"), ("c_simulated", "Cerror"), ("bayes_s", "Serror"), ("bayes_c", "Cerror")):
        w = BY_ID[cid]
        mm = evaluated(w)["models"][0]
        rep = mm["panelIntegration"].repetitions
        assert rep["criterion"][0] == mm["criterion"] == mm[name] and rep["criterionFixed"][0] == mm[name + "Fixed"]
        # repetition k is the evaluation with its seed
        y = ref.vec(w["blocks"])
        again = dcedesign.evaluate(copy.deepcopy(w["spec"]), ref.arr(w["values"]),
                                   **{**w["options"], "Verbose": 0, "Blocks": y, "EvalNoiseReps": 0, "Seed": int(rep["seeds"][1])})["models"][0]
        assert again[name] == rep["criterion"][1] and again[name + "Fixed"] == rep["criterionFixed"][1]
        x = rep["criterion"]
        assert ref.close(mm["panelIntegration"].se, x.std(ddof=1) / x.mean()) and mm["panelIntegration"].se != rep["relSD"]["Derror"]


def test_evaluations_cover():
    text = "\n".join(w["report"] for w in EVALUATIONS)
    for s in ("one evaluation of the C-error", "one evaluation of the S-error", ", also of the priors", "Simulation noise: not given, because "):
        assert s in text, s
    warn = [a["text"] for w in EVALUATIONS for a in w["result"]["advice"] if a["level"] == "warning"]
    for s in ("the reported panel C-error is simulated", "the reported panel S-error is simulated", "simulated panel S-error with independent draws are not finite"):
        assert any(s in t for t in warn), s


@pytest.mark.parametrize("w", runs("noise", "seeds"), ids=ident)
def test_default_integration_statistically(w, request):
    """Importance sampling with the package's own random numbers against 40 seeds of MATLAB (as in test_m7c_noise.py)."""
    n = 40 if slow(request) else 10
    r = dcedesign.evaluate(copy.deepcopy(w["spec"]), ref.arr(w["values"]), Blocks=ref.vec(w["blocks"]), Verbose=0, EvalNoiseReps=n - 1, Seed=101,
                           **w["options"])
    pg = r["models"][0]["panelIntegration"]
    assert pg.integration == "importance" and pg.repetitions["evaluations"] == n
    a, b = pg.repetitions["criterion"], ref.vec(w["criterion"])
    gap = abs(a.mean() - b.mean()) / math.sqrt(a.var(ddof=1) / a.size + b.var(ddof=1) / b.size)
    assert gap < 5, gap
    sb = b.std(ddof=1) / b.mean()
    assert abs(math.log(pg.se / sb)) < 5 * 1.25 * math.sqrt(1 / (2 * (n - 1)) + 1 / (2 * (b.size - 1))), (pg.se, sb)


# ----------------------------------------------------------------------------- correlated priors
@pytest.mark.parametrize("w", runs("cov"), ids=ident)
def test_check(w):
    crit_tests.test_check(w["id"], w["spec"], w["check"])


@pytest.mark.parametrize("w", runs("cov"), ids=ident)
def test_criterion_sees_the_correlated_draws(w):
    """The vectors behind the C-error and the S-error, for the draws of the specification and of every search model."""
    C = compile_spec(copy.deepcopy(w["spec"]))
    assert all(Mm.pcov is not None for Mm in C.model)
    for q in w["searchModels"]:
        Cs = search_model(C, make_options(C.spec, PanelSurrogate=q["surrogate"], LaplaceDraws=8)) if q["surrogate"] else C
        DR, Cs = draws(Cs, 32, 8, 3, "halton")
        for Mm, d, v in zip(Cs.model, DR, q["models"]):
            assert (Mm.crit, Mm.stat) == (v["crit"], v["stat"])
            if Mm.crit not in "cs":
                assert d.cv is None
                continue
            for T in (d.cv, critvec(Mm, Mm.crit, d)):       # as kept with the draws, and worked out again
                A = ref.pages_first(ref.arr(v["A"]), 1)
                assert ref.close(T.A, A.reshape(T.A.shape)) and ref.close(T.w, ref.vec(v["w"])) and np.array_equal(T.idx, ref.idx(v["idx"]))


def test_correlation_matters():
    """The same standard deviations without the correlations give another criterion: the comparison above would notice."""
    for cid in ("c", "s", "panel_s"):
        w = next(q for q in runs("cov") if q["id"] == cid)
        spec = copy.deepcopy(w["spec"])
        M = np.asarray(spec["model"]["priorCovariance"]["matrix"])
        spec["model"]["priorCovariance"]["matrix"] = np.diag(np.diag(M)).tolist()
        r = dcedesign.evaluate(spec, ref.arr(w["values"]), Blocks=ref.vec(w["blocks"]), **{**w["options"], "Verbose": 0})
        assert abs(r["objective"] / w["result"]["objective"] - 1) > 1e-3


SEARCHES = runs("cov", "searches")
OUTCOME: dict = {}


@pytest.mark.parametrize("rec", SEARCHES, ids=search_tests.label)
def test_search(rec, request):
    """The same seed gives MATLAB's design, except after a tie (``run`` of test_m7b_search.py)."""
    if rec["options"]["Seed"] != 1 and not slow(request):
        pytest.skip("slow: run with -m slow or DCE_SLOW=1")
    OUTCOME[search_tests.label(rec)] = how = search_tests.run(rec)
    print(search_tests.label(rec), how)


@pytest.mark.parametrize("rec", runs("cov", "panel"), ids=ident)
def test_panel_search(rec):
    """The panel stages with MATLAB's blocks."""
    assert search_tests.run_panel(rec) == "same"


# ----------------------------------------------------------------------------- the update after a pilot
UPDATES = runs("update")
QUICK_UPDATE = ("c_1", "s_1", "sum_dc", "c_relative", "c_fixed", "small_kept")


@pytest.mark.parametrize("rec", [r for r in UPDATES if "error" not in r], ids=ident)
def test_update(rec, tmp_path, request):
    if rec["out"]["new"] and rec["id"] not in QUICK_UPDATE and not slow(request):
        pytest.skip("slow: run with -m slow or DCE_SLOW=1")
    update_tests.same_update(rec, tmp_path)


@pytest.mark.parametrize("rec", [r for r in UPDATES if "error" in r], ids=ident)
def test_update_errors(rec, tmp_path):
    update_tests.same_error(rec, tmp_path)


def test_updates_cover():
    good = [r["out"] for r in UPDATES if "error" not in r]
    assert any(w["kept"] for w in good) and any(w["correlated"] for w in good) and any(not w["correlated"] for w in good)
    assert {r["error"]["identifier"] for r in UPDATES if "error" in r} == {"dce:spec:wtp", "dce:spec:criterion"}


# ----------------------------------------------------------------------------- the command line
@pytest.mark.parametrize("rec", runs("cli"), ids=ident)
def test_command_line(rec, tmp_path, matlab_stream):  # noqa: F811
    cli_tests.same_run(rec, tmp_path)
