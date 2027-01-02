"""dcedesign.report against dce_report: the text, line by line.

Two sets of results. MATLAB's own results (every model type, searches,
constructions), loaded from the reference files: the text must be the same,
character for character. And the designs of the multinomial logit cases
evaluated by the Python package: the same text again, except where two
parameters need exactly the same sample in MATLAB and rounding decides which
one is named as the weakest (a symmetric design).
"""
import os

import numpy as np
import pytest

import m7b_common
import o1_reference as o1
import reference as ref
from dcedesign.errors import DceError
from dcedesign.report import full_path, mat2str, print_report, report, report_text, sprintf, write_report

pytestmark = pytest.mark.skipif(not o1.have(), reason="tests/reference/o1 is missing: run dce_dev_reference in MATLAB")

ITEMS = o1.items()
PYTHON = [it for it in ITEMS if o1.computable(*it)]


@pytest.mark.parametrize("item", ITEMS, ids=[o1.label(it) for it in ITEMS])
def test_report_of_matlab_result(item):
    fid, i = item
    want = o1.load(fid)["designs"][i]["report"].split("\n")
    got = report_text(o1.matlab_result(fid, i)).split("\n")
    for a, b in zip(got, want):
        assert a == b
    assert len(got) == len(want)


def tie(got: str, want: str, w: dict) -> bool:
    """Do two different lines differ only in the weakest parameter, where two are equally weak in MATLAB's result?"""
    names = m7b_common.weakest_names(got, want)
    if names is not None:
        for q in w["models"]:
            se = dict(zip(q["parameters"], ref.vec(q["Sestimate"])))
            if names[0] in se and names[1] in se:
                return abs(se[names[0]] - se[names[1]]) <= 1e-12 * se[names[1]]
    return False


@pytest.mark.parametrize("item", PYTHON, ids=[o1.label(it) for it in PYTHON])
def test_report_of_python_result(item):
    fid, i = item
    want = o1.load(fid)["designs"][i]["report"].split("\n")
    got = report_text(o1.python_result(fid, i)).split("\n")
    w = o1.case_design(fid, i)["result"]
    for a, b in zip(got, want):
        assert a == b or tie(a, b, w), (a, b)
    assert len(got) == len(want)


def test_sprintf_as_matlab():
    """MATLAB's sprintf for the conversions of the report, NaN, Inf and values that %d cannot hold included."""
    pr = o1.index()["probes"]
    vals = ref.vec(pr["values"])
    for fmt, row in zip(pr["formats"], pr["sprintf"]):
        for v, want in zip(vals, row):
            assert sprintf(fmt, v) == want, (fmt, v)
    assert sprintf("%s %d of %d (%.1f%%)", "a", 3, 4.0, 75) == "a 3 of 4 (75.0%)"
    assert sprintf("  %-28s %10s|", "abc", "x") == "  abc                                   x|"


def test_mat2str_as_matlab():
    pr = o1.index()["probes"]
    for m, w4, w6 in zip(pr["matrices"], pr["mat2str4"], pr["mat2str6"]):
        a = ref.arr(m)
        a = a.ravel() if a.shape[0] == 1 else a          # a row vector is a 1-D array in Python
        assert mat2str(a, 4) == w4 and mat2str(a, 6) == w6


def small_result():
    return o1.matlab_result("example_pilot", 0)


def test_correlation_pair_of_an_asymmetric_matrix():
    """numpy's corrcoef is symmetric only to rounding; the pair is still the one MATLAB names (below the diagonal)."""
    r = small_result()
    want = next(ln for ln in report_text(r).split("\n") if ln.startswith("Largest correlation"))
    cr = r["correlations"].copy()
    off = np.abs(cr - np.diag(np.diag(cr)))
    i, j = np.unravel_index(np.argmax(off), off.shape)
    hi, lo = min(i, j), max(i, j)
    cr[hi, lo] = np.nextafter(cr[hi, lo], 2 * np.sign(cr[hi, lo]))     # the element above the diagonal a hair larger
    assert abs(cr[hi, lo]) > abs(cr[lo, hi])
    r["correlations"] = cr
    assert want in report_text(r).split("\n")


def test_report_file(tmp_path, capsys, monkeypatch):
    r = small_result()
    text = report_text(r)
    assert report(r) == text and capsys.readouterr().out == ""
    f = tmp_path / "sub.dir" / "report_only.txt"
    f.parent.mkdir()
    f.write_text("an older report")                     # an existing file is replaced without a question
    assert report(r, str(f)) == text
    assert capsys.readouterr().out == "Report saved to: %s\n" % f
    assert f.read_bytes() == (text + "\n").encode("utf-8")
    monkeypatch.chdir(tmp_path)
    assert report(r, "relative.txt", Verbose=False) == text and capsys.readouterr().out == ""
    assert write_report(r, "relative2.txt") == (text, os.path.join(os.getcwd(), "relative2.txt"))
    assert (tmp_path / "relative.txt").read_bytes() == (text + "\n").encode("utf-8")
    with pytest.raises(DceError) as e:
        report(r, str(tmp_path / "no_such_folder" / "x.txt"))
    assert e.value.identifier == "dce:export:file"
    assert e.value.message == "Cannot write %s." % (tmp_path / "no_such_folder" / "x.txt")
    print_report(r)
    assert capsys.readouterr().out == "\n" + text + "\n\n"


def test_report_outside_ascii(tmp_path):
    """A name with Polish letters: the file is UTF-8 without a byte order mark."""
    r = o1.matlab_result("extra_block_attribute", 0)
    want = o1.load("extra_block_attribute")["designs"][0]["exported"]["report_txt"]
    write_report(r, tmp_path / "r.txt")
    assert (tmp_path / "r.txt").read_bytes() == want.encode("utf-8")
    assert "\u017c\u00f3\u0142w" in want


def test_full_path(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    here = os.getcwd()
    assert full_path("") == ""
    assert full_path("out") == os.path.join(here, "out")
    assert full_path(os.path.join("a", "..", "b")) == os.path.join(here, "a", "..", "b")      # .. is kept, as in MATLAB
    assert full_path(os.path.join(".", "a", ".", "b")) == os.path.join(here, "a", "b")
    assert full_path(tmp_path / "x.txt") == str(tmp_path / "x.txt")
    if os.name == "nt":
        drive = here[:2]
        assert full_path("out/sub") == here + "\\out\\sub"
        assert full_path("C:/x/y.txt") == "C:\\x\\y.txt"
        assert full_path("\\\\server\\share\\x") == "\\\\server\\share\\x"
        assert full_path("\\top\\x") == drive + "\\top\\x"
        assert full_path(drive + "file.txt") == here + "\\file.txt"
        other = "Q:" if drive.upper() != "Q:" else "R:"
        assert full_path(other + "file.txt") == other + "\\file.txt"
    else:
        assert full_path("/abs/x") == "/abs/x"
        monkeypatch.setenv("HOME", "/home/someone")
        assert full_path("~") == "/home/someone" and full_path("~/x") == "/home/someone/x"
        assert full_path("~other/x") == "~other/x"
