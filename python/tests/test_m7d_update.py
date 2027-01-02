"""The update of a design after a pilot (dcedesign.update) against dce_update, call for call.

Reference: tests/reference/m7d/update.json (estimates as .json, .csv, .txt and .xlsx files) and dce.json (synthetic
results of the estimation package DCE in .mat files). A record holds every input as the content of a file, and the
whole output or the error. All prior draws are Halton draws, so everything is a number that Python can reproduce; the
updated specification is compared as text, character for character, and so is the printed summary.
"""
import json
import re

import numpy as np
import pytest

import dcedesign
import m7d_helpers as m7d
import reference as ref
import s4_common as s4
import test_s4_design as design_tests
from dcedesign._matlab import jsonencode
from dcedesign.errors import DceError
from dcedesign.export import json_value
from dcedesign.spec import spec_hash

pytestmark = pytest.mark.skipif(not m7d.have("update"), reason="tests/reference/m7d is missing: run dce_dev_reference('Only', '^m7d') in MATLAB")

ALL = [("update", r) for r in m7d.runs("update")] + [("dce", r) for r in m7d.runs("dce")]
#: runs that MATLAB makes and Python refuses, with the beginning of the message: forms of a .mat file that SciPy cannot read
REFUSED = {"v73": "<in>/results.mat was saved in the format of MATLAB 7.3 (HDF5)",
           "table": "The variable in <in>/results.mat is a MATLAB object (a table, for example)",
           "names_string_cells": "The Python package cannot read the names of the attributes in EstimOpt.NamesA"}
GOOD = [(k, r) for k, r in ALL if "error" not in r and r["id"] not in REFUSED]
BAD = [(k, r) for k, r in ALL if "error" in r]
#: a panel model is searched on blocks of the package's own (py_l2.md): another design than MATLAB's, as good
OWN_BLOCKS = {"two_search"}
#: two starts end at the same criterion to the last digit, and rounding picks one: another design with the same criterion
TIED = {"small_flip"}
#: ``models`` with one element: dce_update holds it as a cell array and writes [{...}], which MATLAB reads back as one
#: struct. Its hash in memory is therefore not that of the file it writes; Python's is that of the file, in both places.
ONE_MODEL = "list_of_one"
#: a file that no reader can use (decimal commas): MATLAB takes its header for data and misses the columns, Python finds
#: the columns and says that they are not numbers
OWN_WORDS = {"fail_csv_text": "The estimates and standard errors in the table must be numbers."}
#: searches in the default run
QUICK = {"example_1", "dummy_map_1", "example_fixed", "example_no_blocks", "small_kept", "small_flip", "small_blocks", "one_coefficient"}


def ids(lst):
    return ["%s-%s" % (k, r["id"]) for k, r in lst]


def same_result(r: dict, w: dict) -> None:
    """An evaluated design against what the dumper wrote of it: the tasks, the criteria, the notes."""
    assert r["rows"] == w["rows"] and r["specHash"] == w["specHash"]
    assert s4.same_design(r, w)
    assert ref.close([q["Derror"] for q in r["models"]], ref.vec(w["Derror"]))
    assert ref.close([q["DerrorFixed"] for q in r["models"]], ref.vec(w["DerrorFixed"]))
    assert ref.close(r["objective"], w["objective"])
    assert r["notes"] == w["notes"]


@pytest.mark.parametrize("kind, rec", GOOD, ids=ids(GOOD))
def test_update(kind, rec, tmp_path, request):
    w = rec["out"]
    searched = bool(w["new"])
    if searched and rec["id"] not in QUICK and not design_tests.slow(request):
        pytest.skip("slow: run with -m slow or DCE_SLOW=1")
    same_update(rec, tmp_path)


def same_update(rec: dict, tmp_path) -> None:
    """The recorded call made here, and everything that it returns against MATLAB's output."""
    w = rec["out"]
    searched = bool(w["new"])
    u = m7d.call(rec, tmp_path)
    if rec["id"] == ONE_MODEL:
        assert jsonencode(u["spec"]) == jsonencode(json.loads(w["specText"])) != w["specText"]
        assert w["old"]["specHash"] != u["old"]["specHash"] == spec_hash(json.loads(w["specText"]))
        w["old"]["specHash"] = u["old"]["specHash"]
    else:
        assert jsonencode(u["spec"]) == w["specText"]
    for f in ("name", "models", "priors", "correlated", "seMultiplier", "startUsed"):
        assert u[f] == w[f], f
    for f in ("names", "source"):
        assert u["estimates"][f] == w["estimates"][f]
    assert not m7d.differences(w["estimates"]["respondents"], u["estimates"]["respondents"])
    for f in ("estimates", "se", "covariance"):
        v = u["estimates"][f]
        assert ref.close(np.zeros(0) if v is None else np.asarray(v).ravel(order="F"), ref.vec(w["estimates"][f]), rtol=1e-14), f
    t = u["coefficients"]
    assert not m7d.differences(w["coefficients"], [{k: t[k][i] for k in t} for i in range(len(t["Model"]))])
    assert (u["old"] is not None) == bool(w["old"])
    if w["old"]:
        same_result(u["old"], w["old"])
    assert (u["new"] is not None) == searched
    if searched and rec["id"] in OWN_BLOCKS:
        ck = u["new"]["checks"]
        assert ck["constraintsOK"] and ck["frequenciesOK"] and u["new"]["objective"] <= 1.05 * w["new"]["objective"]
        return
    assert u["kept"] == w["kept"] and (u["searched"] is not None) == bool(w["searched"])
    if searched and rec["id"] in TIED and not s4.same_design(u["new"], w["new"]):
        assert s4.tied_starts(u["new"]) and ref.close(u["new"]["objective"], w["new"]["objective"])
        assert u["notes"] == w["notes"]
        return
    if searched:
        same_result(u["new"], w["new"])
        assert np.array_equal(np.sort(np.bincount(u["new"]["blocks"])), np.sort(np.bincount(ref.vec(w["new"]["blocks"]).astype(int))))
    diff = m7d.differences(w["comparison"], u["comparison"], rtol=1e-9)
    assert not diff, "\n".join(diff[:10])
    assert u["notes"] == w["notes"]
    assert u["text"].splitlines() == w["text"].splitlines()


@pytest.mark.parametrize("kind, rec", BAD, ids=ids(BAD))
def test_errors(kind, rec, tmp_path):
    same_error(rec, tmp_path)


def same_error(rec: dict, tmp_path) -> None:
    with pytest.raises(DceError) as got:
        m7d.call(rec, tmp_path)
    assert got.value.identifier == rec["error"]["identifier"]

    def plain(s: str) -> str:
        return re.sub(r" as JSON \(.*\)\.$", " as JSON (...).", s, flags=re.S)        # the words of the two JSON readers

    import os

    want = OWN_WORDS.get(rec["id"], rec["error"]["message"])
    assert plain(got.value.message.replace(str(tmp_path) + os.sep, "<in>/")) == plain(want)


@pytest.mark.parametrize("rec", [r for _, r in ALL if r["id"] in REFUSED], ids=lambda r: r["id"])
def test_forms_that_python_refuses(rec, tmp_path):
    """MATLAB reads these files. Python says that it cannot, and what to do; it does not guess."""
    import os

    assert "error" not in rec
    with pytest.raises(DceError) as got:
        m7d.call(rec, tmp_path)
    assert got.value.identifier in ("dce:update:estimates", "dce:update:results")
    message = got.value.message.replace(str(tmp_path) + os.sep, "<in>/")
    assert message.startswith(REFUSED[rec["id"]]) and ".json" in message


# ----------------------------------------------------------------------------- what only Python has
SMALL = {"alternatives": ["a", "b"], "rows": 4, "attributes": {"x": [0, 1], "p": [1, 2, 3, 4]},
         "model": {"utility": {"a": "bx*x + bp*p", "b": "bx*x + bp*p"}, "priors": {"bx": 0.8, "bp": -0.5}}}
QUIET = {"Search": False, "Verbose": 0}


def test_python_values():
    """Estimates, maps and options as Python values; the caller's specification is not changed."""
    before = json.dumps(SMALL)
    V = np.array([[0.04, 0.001], [0.001, 0.01]])
    want = dcedesign.update(SMALL, {"names": ["bx", "bp"], "estimates": [0.6, -0.4], "covariance": V.tolist()}, **QUIET)["spec"]["model"]
    for est, kw in (({"names": ("bx", "bp"), "estimates": np.array([0.6, -0.4]), "covariance": V}, {}),
                    ({"names": ["bx", "price"], "estimates": [0.6, 4], "covariance": [[0.04, -0.01], [-0.01, 1]]}, {"Map": [("bp", "price", -0.1)]}),
                    ({"names": ["bx", "price"], "estimates": [0.6, 4], "covariance": [[0.04, -0.01], [-0.01, 1]],
                      "map": {"coefficient": "bp", "estimate": "price", "scale": -0.1}}, {})):
        got = dcedesign.update(SMALL, est, **kw, **QUIET)["spec"]["model"]
        assert not m7d.differences(want["priors"], got["priors"]) and not m7d.differences(want["priorCovariance"], got["priorCovariance"])
    got = dcedesign.update(SMALL, {"names": ["bx", "bp"], "estimates": [0.6, -0.4], "se": [0.2, 0.1]}, semultiplier=2, search=False, verbose=0)
    assert got["spec"]["model"]["priors"] == {"bx": "N(0.6, 0.4)", "bp": "N(-0.4, 0.2)"}
    assert json.dumps(SMALL) == before


def test_data_frame():
    """Anything with the columns of a pandas DataFrame (pandas itself is not needed)."""
    class Frame(dict):
        columns = ["Parameter", "Estimate", "Std. err."]

        def to_dict(self):
            return dict(self)

    got = dcedesign.update(SMALL, Frame({"Parameter": ["bx", "bp"], "Estimate": np.array([0.6, -0.4]), "Std. err.": [0.2, 0.1]}), **QUIET)
    assert got["spec"]["model"]["priors"] == {"bx": "N(0.6, 0.2)", "bp": "N(-0.4, 0.1)"}


def test_without_estimates():
    with pytest.raises(DceError) as got:
        dcedesign.update(SMALL)
    assert got.value.identifier == "dce:update:estimates"


def test_printed_summary(capsys):
    u = dcedesign.update(SMALL, {"names": ["bx", "bp"], "estimates": [0.6, -0.4]}, Search=False)
    assert capsys.readouterr().out == "\n%s\n\n" % u["text"]


def test_mean_over_the_draws_is_the_reported_value():
    """With the package's own Sobol draws: the comparison uses the draws of the reported Bayesian D-error."""
    rec = next(r for _, r in ALL if r["id"] == "mixed_all")
    spec = json.loads(rec["specText"])
    V = [[float(c) for c in line.split(",")[2:]] for line in rec["old"].splitlines()[1:]]
    u = dcedesign.update(spec, {"names": ["bx", "bp", "sd(bx)"], "estimates": [0.62, -0.36, 0.5], "se": [0.1, 0.05, 0.05]}, V,
                         Blocks=np.repeat([1, 2, 3], 4), EvalNoiseReps=0, **QUIET)
    c = json_value(u["comparison"])
    assert c["draws"]["n"] == 16 and ref.close(c["draws"]["DerrorMeanOld"], u["old"]["models"][0]["Derror"], rtol=1e-12)
