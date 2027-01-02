"""dcedesign.export against dce_export: the files it writes, what it prints, what it refuses.

For MATLAB's own results (loaded from the reference files) the csv files and
the report must be the same text (line ends apart: MATLAB's writetable ends
lines as the system does), the JSON file the same bytes, and the workbook the
same cells. For designs evaluated in Python the csv files are the same text
and the JSON file has the same structure, with the numbers equal to rounding.
"""
import hashlib
import json
import math
import os
import re

import numpy as np
import pytest

import o1_reference as o1
from dcedesign import export as export_function
from dcedesign.errors import DceError
from dcedesign.export import (NO_MAT, NO_XLSX, check_free, csv_text, default_formats, export, have_openpyxl, json_text, json_view,
                              sheet_cells)

pytestmark = pytest.mark.skipif(not o1.have(), reason="tests/reference/o1 is missing: run dce_dev_reference in MATLAB")

EXPORTED = o1.items(exported=True)
PYTHON = [it for it in EXPORTED if o1.computable(*it)]
needs_openpyxl = pytest.mark.skipif(not have_openpyxl(), reason="the workbook needs openpyxl")


def lf(text: str) -> str:
    return text.replace("\r\n", "\n")


def read(file) -> str:
    with open(file, "rb") as f:
        return f.read().decode("utf-8")


def minified(text: str) -> str:
    """Pretty JSON without its line ends and indentation, as the reference keeps MATLAB's file."""
    return re.sub(r"\n\s*", "", text)


def first_difference(a: str, b: str) -> str:
    n = next((k for k, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
    return "at %d: %r / %r" % (n, a[max(0, n - 60):n + 40], b[max(0, n - 60):n + 40])


def formats_of(e: dict) -> list:
    """The formats MATLAB wrote for a reference export, without the .mat file."""
    return ["csv", "xlsx", "json", "txt"] if "xlsx" in e["keys"] else ["csv", "txt", "json"]


def read_sheets(file) -> list:
    import openpyxl

    wb = openpyxl.load_workbook(file)
    return [(ws.title, [[c.value for c in row] for row in ws.iter_rows()]) for ws in wb.worksheets]


def same_cells(got: list, want: list, rtol: float = 0.0) -> str:
    """Compare the rows of a sheet with those MATLAB read back (NaN there is an empty cell); '' when equal."""
    width = max([len(r) for r in got] + [len(r) for r in want])
    if len(got) != len(want):
        return "%d rows, MATLAB %d" % (len(got), len(want))
    for i, (g, w) in enumerate(zip(got, want)):
        g = list(g) + [None] * (width - len(g))
        w = list(w) + [float("nan")] * (width - len(w))
        for j, (a, b) in enumerate(zip(g, w)):
            empty = isinstance(b, float) and math.isnan(b)
            if empty or a is None:
                ok = empty and a is None
            elif isinstance(b, str) or isinstance(a, str):
                ok = a == b
            else:
                ok = isinstance(a, bool) == isinstance(b, bool) and abs(float(a) - float(b)) <= rtol * abs(float(b))
            if not ok:
                return "row %d, column %d: %r, MATLAB %r" % (i + 1, j + 1, a, b)
    return ""


@pytest.mark.parametrize("item", EXPORTED, ids=[o1.label(it) for it in EXPORTED])
def test_export_of_matlab_result(item, tmp_path):
    fid, i = item
    e = o1.load(fid)["designs"][i]["exported"]
    r = o1.matlab_result(fid, i)
    fmt = [f for f in formats_of(e) if f != "xlsx" or have_openpyxl()]
    files = export(r, tmp_path / "out", Formats=fmt, Verbose=False)
    want = [(k, n) for k, n in zip(e["keys"], e["names"]) if k != "mat" and (k != "xlsx" or have_openpyxl())]
    assert [(k, os.path.basename(p)) for k, p in files.items()] == want
    assert all(os.path.dirname(p) == str(tmp_path / "out") and os.path.isfile(p) for p in files.values())
    assert lf(read(files["design"])) == lf(e["design_csv"])
    assert lf(read(files["long"])) == lf(e["long_csv"])
    assert read(files["report"]) == e["report_txt"]
    text = read(files["json"])
    assert minified(text) == e["json"], first_difference(minified(text), e["json"])
    raw = open(files["json"], "rb").read()
    assert len(raw) == e["jsonBytes"] and hashlib.sha256(raw).hexdigest() == e["jsonSha256"]
    if "sheets" in e and have_openpyxl():
        got = read_sheets(files["xlsx"])
        assert [n for n, _ in got] == [s["name"] for s in e["sheets"]]
        for (name, cells), s in zip(got, e["sheets"]):
            # openpyxl stores a number with 16 significant digits, MATLAB with 17
            assert same_cells(cells, s["cells"], rtol=1e-15) == "", name


def same_json(a, b, path: str = "") -> str:
    """Compare two parsed JSON values: the same structure, texts equal, numbers equal to rounding; '' when equal."""
    if path == ".mxlCheck.seconds":
        return ""                                       # a measured time
    if isinstance(a, dict) or isinstance(b, dict):
        if not (isinstance(a, dict) and isinstance(b, dict)) or list(a) != list(b):
            return "%s: keys %s / %s" % (path, list(a) if isinstance(a, dict) else type(a).__name__,
                                         list(b) if isinstance(b, dict) else type(b).__name__)
        return next((d for d in (same_json(a[k], b[k], path + "." + k) for k in a) if d), "")
    if isinstance(a, list) or isinstance(b, list):
        if not (isinstance(a, list) and isinstance(b, list)) or len(a) != len(b):
            return "%s: %r / %r" % (path, a, b)
        return next((d for d in (same_json(x, y, "%s[%d]" % (path, k)) for k, (x, y) in enumerate(zip(a, b))) if d), "")
    if isinstance(a, bool) or isinstance(b, bool) or isinstance(a, str) or isinstance(b, str) or a is None or b is None:
        if path.endswith((".weakest", ".Sweakest")) or path == ".created":
            return ""
        return "" if (a == b and type(a) is type(b)) else "%s: %r / %r" % (path, a, b)
    # the covariance and what follows from it come from an inverse: its rounding error grows with the condition number
    loose = any(k in path for k in (".avc", ".se", ".tRatio", ".Sestimate", ".replications", ".respondents", "Serror", "Cerror", ".wtp"))
    tol = (1e-8 if loose else 1e-10) * max(abs(a), abs(b)) + 1e-12
    if path.endswith(".respondents"):
        tol = 1                                         # a whole number: rounding up of replications times blocks
    return "" if abs(a - b) <= tol else "%s: %r / %r" % (path, a, b)


@pytest.mark.parametrize("item", PYTHON, ids=[o1.label(it) for it in PYTHON])
def test_export_of_python_result(item, tmp_path):
    fid, i = item
    e = o1.load(fid)["designs"][i]["exported"]
    r = o1.python_result(fid, i)
    files = export(r, tmp_path, Formats=["csv", "json"], Verbose=False)
    assert list(files) == ["design", "long", "json"]
    assert lf(read(files["design"])) == lf(e["design_csv"])
    assert lf(read(files["long"])) == lf(e["long_csv"])
    got = json.loads(read(files["json"]))
    want = json.loads(e["json"])
    if isinstance(want["spec"], dict) and "source" in want["spec"]:
        got["spec"]["source"] = want["spec"]["source"]
    assert same_json(got, want) == ""


# ---------------------------------------------------------------------------- what MATLAB leaves out of the JSON file
def test_json_file_has_no_advice():
    """MATLAB's .json has no advice, levels, maxProbability and correlations (jsonView in dce_export.m); nor has Python's."""
    keys = ["name", "toolbox", "created", "specHash", "seed", "rows", "alternatives", "columns", "criterion", "weights",
            "objective", "meanShare", "utilityBalance", "notes", "design", "blocks", "probabilities", "levelCounts", "checks",
            "sampleSize", "blocking", "models"]
    n = 0
    for fid, i in EXPORTED:
        want = json.loads(o1.load(fid)["designs"][i]["exported"]["json"])
        r = o1.matlab_result(fid, i)
        models = want["models"] if isinstance(want["models"], list) else [want["models"]]
        check = ["mxlCheck"] if all(m["type"] == "mnl" for m in models) else []        # after sampleSize, for multinomial logits only
        k = keys.index("blocking")
        assert list(want) == keys[:k] + check + keys[k:] + (["search"] if r["search"] is not None else []) + ["spec"]
        assert list(json_view(r)) == list(want)
        assert len(r["advice"]) > 0
        n += 1
    assert n >= 60


def test_json_shapes():
    """One element or several changes the JSON type, as in MATLAB: models, weights, violations, levelCounts."""
    one = json_view(o1.matlab_result("extra_single_column", 0))
    assert isinstance(one["models"], dict) and isinstance(one["weights"], (int, float)) and one["columns"] == ["a.x"]
    assert isinstance(one["models"]["prior"], float) and isinstance(one["models"]["information"], float)
    assert one["models"]["parameters"] == ["b"] and one["models"]["inCriterion"] is True
    assert one["levelCounts"] == [1, 1, 1, 1] and one["blocking"] == [] and one["models"]["bayes"] == []
    two = json_view(o1.matlab_result("two_models", 0))
    assert isinstance(two["models"], list) and len(two["weights"]) == 2 and isinstance(two["sampleSize"], list)
    v = json_view(o1.matlab_result("extra_one_violation", 0))["checks"]
    assert v["constraintsOK"] is False and len(v["violations"]) == 2 and isinstance(v["violations"][0], int)
    assert isinstance(v["duplicateTasks"], int)
    inf = json_view(o1.matlab_result("extra_not_identified", 0))
    assert math.isinf(inf["objective"]) and '"objective": null' in json_text(inf) and inf["sampleSize"] == []
    assert json_text({"a": [], "b": {}, "c": [1.0, float("nan")], "d": "x\"y", "e": True, "f": 1e-7, "g": None}) == \
        '{\n  "a": [],\n  "b": {},\n  "c": [\n    1,\n    null\n  ],\n  "d": "x\\"y",\n  "e": true,\n  "f": 1E-7,\n  "g": null\n}'


def test_csv_as_writetable():
    """Numbers with 15 digits, NaN, logical values as 1 and 0, text quoted only when it must be (MATLAB's own file)."""
    pr = o1.index()["probes"]
    table = {"N": [1.0, math.inf, -math.inf, math.nan, 0.1], "L": [True, False, True, False, True],
             "T": ["a", "", "=b", "1", 'x,y "z"']}
    assert csv_text(table) == lf(pr["csv"])
    assert csv_text({"x": np.array([1 / 3, 1e-5, 2e6, 123456789012345678.0])}) == \
        "x\n0.333333333333333\n1e-05\n2000000\n1.23456789012346e+17\n"


def test_workbook_cells_as_writetable():
    """Empty cells for NaN and empty text, 65535 for Inf, logical values as booleans: what MATLAB's writetable stores."""
    pr = o1.index()["probes"]
    table = {"N": [1.0, math.inf, -math.inf, math.nan, 0.1], "L": [True, False, True, False, True],
             "T": ["a", "", "=b", "1", 'x,y "z"']}
    assert same_cells(sheet_cells(table), pr["workbook"]) == ""


# ---------------------------------------------------------------------------- options, messages, refusals
def small():
    return o1.matlab_result("example_pilot", 0)


def raises(call, identifier: str) -> str:
    with pytest.raises(DceError) as e:
        call()
    assert e.value.identifier == identifier
    return e.value.message


@needs_openpyxl
def test_saved_lines(tmp_path, capsys):
    """One line per file says where it was saved, the workbook last; MATLAB's lines without the one for the .mat file."""
    fid, i = "example_pilot", next(k for f, k in EXPORTED if f == "example_pilot")
    e = o1.load(fid)["designs"][i]["exported"]
    r = o1.matlab_result(fid, i)
    out = tmp_path / "new folder" / "deeper"
    files = export_function(r, str(out))
    printed = capsys.readouterr().out
    assert list(files) == ["design", "long", "report", "json", "xlsx"] and files.notes == [NO_MAT]
    matlab = [ln for ln in e["printed"].strip().splitlines() if not ln.startswith("Result struct saved to: ")]
    assert len(matlab) == 5 and matlab[0].startswith("Design saved to: ") and matlab[-1].startswith("Results saved to: ")
    assert printed.replace(str(out) + os.sep, "").splitlines() == ["Note: " + NO_MAT] + matlab
    assert all((" saved to: " + p) in printed for p in files.values())
    assert not os.path.exists(os.path.join(str(out), "pilot.mat"))


def test_verbose(tmp_path, capsys):
    r = small()
    for k, v in enumerate([False, 0, 0.0]):
        export(r, tmp_path / ("quiet%d" % k), Formats="csv", Verbose=v)
        assert capsys.readouterr().out == ""
    for k, v in enumerate([True, 1, "off"]):                # silent only for false and 0, as in MATLAB
        export(r, tmp_path / ("loud%d" % k), Formats="csv", verbose=v)
        assert capsys.readouterr().out.count(" saved to: ") == 2


def test_relative_folder_and_formats(tmp_path, monkeypatch, capsys):
    """A relative folder is returned as a full path; formats without regard to case; a single format as text."""
    monkeypatch.chdir(tmp_path)
    here = os.getcwd()
    r = small()
    fr = export(r, "relative", Formats=["CSV", "txt"], Verbose=False)
    assert capsys.readouterr().out == ""
    assert list(fr) == ["design", "long", "report"] and fr.notes == []
    assert fr["design"] == os.path.join(here, "relative", "pilot_design.csv") and all(os.path.isfile(p) for p in fr.values())
    assert list(export(r, "relative", Formats="json", Verbose=False)) == ["json"]
    assert list(export(r, "relative", Formats=[], Name="nothing", Verbose=False)) == []
    assert list(export(r, os.path.join("relative", ""), formats=("txt",), name="given name", Verbose=False).values()) == \
        [os.path.join(here, "relative", "given name_report.txt")]


def test_name_from_result(tmp_path):
    """The stem is result.name with other characters than letters, digits, - and _ replaced; a Name is used as given."""
    r = o1.matlab_result("extra_block_attribute", 0)
    e = o1.load("extra_block_attribute")["designs"][0]["exported"]
    files = export(r, tmp_path, Formats=["csv"], Verbose=False)
    assert os.path.basename(files["design"]) == e["names"][0] == "hotel____w_design.csv"
    assert read(files["long"]).splitlines()[0] == "Task,Block,Alternative,Block_1,share"
    assert "0.333333333333333" in read(files["design"])


def test_existing_files(tmp_path):
    r = small()
    fmt = default_formats()
    export(r, tmp_path, Name="hotel_test", Verbose=False)
    msg = raises(lambda: export(r, tmp_path, Name="hotel_test", Verbose=False), "dce:export:exists")
    assert msg == "%s already exists. Choose another Name or folder, or set Overwrite to true." % (tmp_path / "hotel_test_design.csv")
    # a collision on the last file leaves earlier destinations untouched
    last = "collision.xlsx" if "xlsx" in fmt else "collision.json"
    (tmp_path / last).write_bytes(b"")
    msg = raises(lambda: export(r, tmp_path, Name="collision", Verbose=False), "dce:export:exists")
    assert msg.startswith(str(tmp_path / last)) and not (tmp_path / "collision_design.csv").exists()
    raises(lambda: check_free(str(tmp_path), "hotel_test", ["txt"]), "dce:export:exists")
    check_free(str(tmp_path), "hotel_test", ["mat"])
    check_free(str(tmp_path), "free", fmt)
    # Overwrite replaces
    before = (tmp_path / "hotel_test.json").read_bytes()
    (tmp_path / "hotel_test.json").write_bytes(b"old")
    files = export(r, tmp_path, Name="hotel_test", Overwrite=True, Verbose=False)
    assert (tmp_path / "hotel_test.json").read_bytes() == before and len(files) == len(fmt) + 1
    export(r, tmp_path, Name="hotel_test", Overwrite=1, Formats=["txt"], Verbose=False)


def test_option_errors(tmp_path):
    r = small()
    out = tmp_path / "guard"
    assert raises(lambda: export(r, out, Formats=["pdf"]), "dce:export:format") == \
        "Unknown format 'pdf'. Formats are csv, xlsx, json, mat and txt."
    assert raises(lambda: export(r, out, Formats=["pdf", "csv", "doc"]), "dce:export:format") == \
        "Unknown format 'doc', 'pdf'. Formats are csv, xlsx, json, mat and txt."
    assert raises(lambda: export(r, out, Formats=""), "dce:export:format").startswith("Unknown format ''.")
    assert "MATLAB result struct" in raises(lambda: export(r, out, Formats=["csv", "mat"]), "dce:export:format")
    assert raises(lambda: export(r, out, Overwrite="false"), "dce:options:value") == "Option Overwrite must be true or false."
    assert raises(lambda: export(r, out, Overwrite=[True]), "dce:options:value") == "Option Overwrite must be true or false."
    assert raises(lambda: export(r, out, Format=["csv"], Nme="x"), "dce:options:unknown") == \
        "Unknown option 'Nme'. Options: Formats, Name, Overwrite, Verbose."
    assert not out.exists()                             # nothing was written, not even the folder


def test_without_openpyxl(tmp_path, monkeypatch, capsys):
    """Without openpyxl the other files are written and a note says that the workbook is missing."""
    import importlib

    module = importlib.import_module("dcedesign.export")      # the module: dcedesign.export itself is the function

    monkeypatch.setattr(module, "have_openpyxl", lambda: False)
    r = small()
    files = export(r, tmp_path)
    assert list(files) == ["design", "long", "report", "json"] and files.notes == [NO_MAT, NO_XLSX]
    lines = capsys.readouterr().out.splitlines()
    assert lines[:2] == ["Note: " + NO_MAT, "Note: " + NO_XLSX] and lines[-1].startswith("Result in JSON saved to: ")
    assert "openpyxl" in raises(lambda: export(r, tmp_path / "x", Formats=["xlsx"]), "dce:export:format")


@needs_openpyxl
def test_workbook_special_sheets(tmp_path):
    """Labels as text; an infinite D-error as an empty cell, with the reason on the sheet Notes (dce_selftest)."""
    r = o1.matlab_result("extra_not_identified", 0)
    f = export(r, tmp_path, Name="infinite", Formats=["xlsx"], Verbose=False)
    sheets = dict(read_sheets(f["xlsx"]))
    head = sheets["Models"][0]
    assert all(row[head.index("Derror")] is None and row[head.index("Aerror")] is None for row in sheets["Models"][1:])
    assert any("is not identified at the prior means" in row[0] for row in sheets["Notes"][1:])
    assert all(isinstance(row[head.index("InCriterion")], bool) for row in sheets["Models"][1:])
    k = next(k for f, k in EXPORTED if f == "labels_notes_search")
    r = o1.matlab_result("labels_notes_search", k)
    f = export(r, tmp_path, Formats=["xlsx"], Verbose=False)
    sheets = read_sheets(f["xlsx"])
    assert [n for n, _ in sheets] == ["Design", "Long", "Labels", "Models", "WTP", "MixedLogitCheck", "Probabilities", "LevelCounts", "Notes"]
    labels = dict(sheets)["Labels"]
    assert labels[0][:4] == ["Task", "Block", "Alternative", "quality"] and labels[1][3] in ("poor", "moderate", "good")
    assert any("Za\u017c\u00f3\u0142\u0107 g\u0119\u015bl\u0105 ja\u017a\u0144." == row[0] for row in dict(sheets)["Notes"])


# ---------------------------------------------------------------------------- through the public functions
def test_round_trip(tmp_path, capsys):
    """evaluate, export, and evaluate the exported design again: the same design, also with levels such as 1/3 (dce_selftest)."""
    import dcedesign

    spec = {"alternatives": ["a", "b"], "rows": 4, "attributes": {"share": [0, 1 / 3, 2 / 3, 1]}, "dominance": False,
            "model": {"utility": {"a": "bs*share", "b": "bs*share"}, "priors": {"bs": 0.8}}}
    V = [[0, 1 / 3], [1 / 3, 1], [2 / 3, 0], [1, 2 / 3]]
    r = dcedesign.evaluate(spec, V, Verbose=1)
    assert capsys.readouterr().out == "\n" + dcedesign.report(r) + "\n\n"       # as dce_report prints it
    f = dcedesign.export(r, tmp_path / "out", Verbose=False)
    assert read(f["design"]).splitlines()[2] == "2,1,0.333333333333333,1"
    again = dcedesign.evaluate(spec, f["design"], Verbose=0)
    assert abs(again["objective"] - r["objective"]) < 1e-12
    js = json.loads(read(f["json"]))
    assert js["rows"] == 4 and js["models"]["parameters"] == ["bs"] and js["spec"]["attributes"]["share"][1] == 1 / 3
    replay = dcedesign.evaluate(js["spec"], f["design"], Verbose=0)             # the file holds what reproduces the result
    # (the hash is that of the file's evaluation: its Block column adds blocks = 1 to the specification, as in MATLAB)
    assert abs(replay["objective"] - r["objective"]) < 1e-12 and replay["specHash"] == again["specHash"]
    if have_openpyxl():
        assert abs(dcedesign.evaluate(spec, f["xlsx"], Verbose=0)["objective"] - r["objective"]) < 1e-12
    assert read(f["report"]) == dcedesign.report(r) + "\n"
