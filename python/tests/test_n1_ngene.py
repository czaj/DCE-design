"""dcedesign.ngene against dce_ngene (work package M5-N1).

tests/reference/n1/ngene.json holds, for every script of scripts.json there and with and without
Emulate, what MATLAB's dce_ngene made of it: the specification, its notes, its identification
(dd_spechash), the part of the compiled specification that a script decides (or the error of the
compiler), or identifier and message of the error of the translator. probes.json holds results of
the MATLAB text functions that the translator copies (str2double, the colon operator, ...).
"""
import importlib
import json
import math
import os
import pathlib

import numpy as np
import pytest

import reference as ref
import dcedesign
from dcedesign import DceError
from dcedesign.compile import compile_spec
from dcedesign.spec import read_spec, spec_hash

ng = importlib.import_module("dcedesign.ngene")          # dcedesign.ngene itself is the function
ngd = importlib.import_module("dcedesign.ngd")
ngene = ng.ngene

FILE = os.path.join(ref.REF, "n1", "ngene.json")
PROBES = os.path.join(ref.REF, "n1", "probes.json")
HAVE = os.path.isfile(FILE) and os.path.isfile(PROBES)
pytestmark = pytest.mark.skipif(not HAVE, reason="tests/reference/n1 is missing: run dce_dev_reference('Only', '^n1_ngene$') in MATLAB")


def _load(file):
    with open(file, encoding="utf-8") as f:
        return json.load(f)


RECS = _load(FILE) if HAVE else []
PR = _load(PROBES) if HAVE else {}
RUNS = [(rec, run) for rec in RECS for run in rec["runs"]]


def _ids(runs):
    return ["%s-%s" % (rec["id"], "emulate" if run["emulate"] else "default") for rec, run in runs]


TRANSLATED = [(rec, run) for rec, run in RUNS if "spec" in run]
COMPILED = [(rec, run) for rec, run in TRANSLATED if "compiled" in run or "compileError" in run]      # not the mutated scripts
REFUSED = [(rec, run) for rec, run in RUNS if "error" in run and run["error"]["identifier"].startswith("dce:")]
INTERNAL = [(rec, run) for rec, run in RUNS if "error" in run and not run["error"]["identifier"].startswith("dce:")]

# Scripts of the hand-written corpus for which MATLAB stops with an error of its own (no dce: identifier), and what
# the Python translator does instead. "spec": a specification is returned; "compile": a specification that the
# compiler refuses with this identifier; otherwise the identifier of the error that ngene raises.
# None since MATLAB 0.6.0: the nine scripts of 0.5.0 (an alternative named 1, levels 0:inf:1, ;fact with a nesting
# ;cond, and with Emulate rules on an unknown attribute or with a scenario variable) are errors of the translator
# or are translated there, and Python does the same (test_specification, test_error).
MATLAB_STOPS: dict = {}

# The compiler's message quotes the text of MATLAB's own parser: only the identifier is compared (as in test_errors.py)
COMPILE_MESSAGE_DIFFERS = {"reject_empty_set", "prop_bracket_after_name"}


# ---------------------------------------------------------------------------- helpers
@pytest.fixture
def workdir(tmp_path, monkeypatch):
    """An empty current folder (the files of the corpus are written relative to it, as the dumper wrote them)."""
    monkeypatch.chdir(tmp_path)
    return tmp_path


def _argument(rec, request):
    """What MATLAB gave to dce_ngene: the script, or the file written as the dumper wrote it (relative to the current folder)."""
    if "file" not in rec:
        return rec["script"]
    request.getfixturevalue("workdir")
    folder = rec["folder"].replace("\\", os.sep)
    os.makedirs(folder, exist_ok=True)
    files = [{"name": rec["file"], "text": rec["fileText"], "encoding": rec["encoding"]}]
    files += [{"name": x["name"], "text": x["text"], "encoding": "UTF-8"} for x in rec.get("extra", [])]
    for x in files:
        path = os.path.join(folder, x["name"].replace("/", os.sep))
        os.makedirs(os.path.dirname(path), exist_ok=True)
        raw = {"UTF-8": lambda t: t.encode("utf-8"), "UTF-16LE": lambda t: b"\xff\xfe" + t.encode("utf-16-le"),
               "windows-1252": lambda t: t.encode("cp1252")}[x["encoding"]](x["text"])
        with open(path, "wb") as f:
            f.write(raw)
    return folder + os.sep + rec["file"]


def _native(text):
    """A text that holds a path written by MATLAB on Windows, with the separators of this system."""
    return text if os.sep == "\\" else text.replace("\\", "/")


def _same(a, b, path="spec"):
    """Equal as decoded JSON: the same keys in the same order, the same types, numbers equal (NaN equals NaN)."""
    if isinstance(b, dict):
        assert isinstance(a, dict) and list(a) == list(b), "%s: fields %s, MATLAB %s" % (path, list(a) if isinstance(a, dict) else a, list(b))
        for k in b:
            _same(a[k], b[k], path + "." + k)
    elif isinstance(b, list):
        assert isinstance(a, list) and len(a) == len(b), "%s: %r, MATLAB %r" % (path, a, b)
        for i, (x, y) in enumerate(zip(a, b)):
            _same(x, y, "%s[%d]" % (path, i))
    elif isinstance(b, bool) or isinstance(a, bool) or isinstance(b, str) or isinstance(a, str):
        assert type(a) is type(b) and a == b, "%s: %r, MATLAB %r" % (path, a, b)
    else:
        assert isinstance(a, (int, float)) and isinstance(b, (int, float)), "%s: %r, MATLAB %r" % (path, a, b)
        assert a == b or (math.isnan(a) and math.isnan(b)), "%s: %r, MATLAB %r" % (path, a, b)


def _compile_form(spec):
    """Other design types are compiled as dce_check does (ngCompileSpec in dce_dev_reference.m)."""
    s = dict(spec)
    kind = str(s.get("type") or "efficient").lower()
    if kind != "efficient":
        if "rows" not in s or kind != "full":
            s["rows"] = 1e6
        s["balance"] = "none"
        s.pop("frequency", None)
        s.pop("blocks", None)
    return s


def _exact(a, b):
    assert ref.close(a, b, rtol=0, atol=0), ref.explain(a, b)


# ---------------------------------------------------------------------------- the corpus
@pytest.mark.parametrize("rec, run", TRANSLATED, ids=_ids(TRANSLATED))
def test_specification(rec, run, request):
    """Field by field, the notes word for word, and the identification of the specification."""
    spec = ngene(_argument(rec, request), Emulate=run["emulate"])
    want = run["spec"]
    if "start" in want and os.sep != "\\":
        want = dict(want, start=_native(want["start"]))
    _same(spec, want)
    assert spec["notes"] == run["notes"]
    if "start" not in want or os.sep == "\\":
        assert spec_hash(spec) == run["hash"]


@pytest.mark.parametrize("rec, run", COMPILED, ids=_ids(COMPILED))
def test_compiled(rec, run, request):
    """The translated script as the compiler reads it, or the error of the compiler."""
    spec = ngene(_argument(rec, request), Emulate=run["emulate"])
    if "compileError" in run:
        with pytest.raises(DceError) as got:
            compile_spec(_compile_form(spec))
        assert got.value.identifier == run["compileError"]["identifier"], got.value.message
        if rec["id"] not in COMPILE_MESSAGE_DIFFERS:
            assert got.value.message == run["compileError"]["message"]
        return
    w = run["compiled"]
    C = compile_spec(_compile_form(spec))
    if "start" not in spec or os.sep == "\\":
        assert C.hash == w["hash"]
    for f in ("J", "S", "B", "K", "M", "criterion", "constantsIn", "balance", "panelUnit", "unique", "mirror",
              "notes", "altNames", "colName", "constantNames", "rejectExpr", "requireExpr"):
        assert getattr(C, f) == w[f], f
    assert np.array_equal(C.L, ref.vec(w["L"]))
    _exact(C.w, ref.vec(w["w"]))
    for k in range(C.K):
        _exact(C.levels[k], ref.vec(w["levels"][k]))
        _exact(C.lo[k], ref.vec(w["lo"][k]))
        _exact(C.hi[k], ref.vec(w["hi"][k]))
    assert C.fixed == {a: {k: float(v) for k, v in sub.items()} for a, sub in w["fixed"].items()}
    assert C.base == {k: float(v) for k, v in w["base"].items()}
    pairs = ref.arr(w["dom"]).astype(int).reshape(2, -1, order="F")
    assert [(d.a + 1, d.b + 1) for d in C.dom] == [(int(a), int(b)) for a, b in zip(pairs[0], pairs[1])]
    assert len(C.model) == len(w["model"])
    for Mm, q in zip(C.model, w["model"]):
        for f in ("name", "type", "stat", "isBayes", "exMode", "P", "Pr", "Peff", "parNames", "thNames", "zeroPrior"):
            assert getattr(Mm, f) == q[f], f
        for f in ("b0", "bdist", "ba", "bb", "rdist", "rsign", "s0", "sdist", "sa", "sb"):
            _exact(getattr(Mm, f), ref.vec(q[f]))
        assert np.array_equal(Mm.eff, ref.vec(q["eff"]).astype(bool))


@pytest.mark.parametrize("rec, run", REFUSED, ids=_ids(REFUSED))
def test_error(rec, run, request):
    """Scripts that the translator refuses: the same identifier and the same message."""
    with pytest.raises(DceError) as got:
        ngene(_argument(rec, request), Emulate=run["emulate"])
    assert got.value.identifier == run["error"]["identifier"], got.value.message
    want = _native(run["error"]["message"]) if "file" in rec else run["error"]["message"]
    assert got.value.message == want


@pytest.mark.parametrize("rec, run", INTERNAL, ids=_ids(INTERNAL))
def test_where_matlab_stops(rec, run, request):
    """Scripts on which MATLAB stops with an error of its own: Python answers with a dce: error or a specification."""
    if rec["id"].startswith("fuzz_"):
        try:                                                     # a mutated script: any answer of the package's own
            assert isinstance(ngene(_argument(rec, request), Emulate=run["emulate"]), dict)
        except DceError as err:
            assert err.identifier.startswith("dce:")
        return
    how, ident = MATLAB_STOPS[(rec["id"], run["emulate"])]
    if how == "error":
        with pytest.raises(DceError) as got:
            ngene(_argument(rec, request), Emulate=run["emulate"])
        assert got.value.identifier == ident
        return
    spec = ngene(_argument(rec, request), Emulate=run["emulate"])
    if how == "compile":
        with pytest.raises(DceError) as got:
            compile_spec(_compile_form(spec))
        assert got.value.identifier == ident
    else:
        assert compile_spec(_compile_form(spec)).J == len(spec["alternatives"])


def test_corpus_is_complete():
    """Every script of scripts.json was translated by MATLAB, in both modes; the corpus has the size asked for."""
    scripts = _load(os.path.join(ref.REF, "n1", "scripts.json"))
    assert [s["id"] for s in scripts] == [r["id"] for r in RECS]
    assert all(s["script"] == r["script"] for s, r in zip(scripts, RECS))
    assert all([run["emulate"] for run in r["runs"]] == [False, True] for r in RECS)
    assert len(RECS) >= 100
    assert {(r["id"], run["emulate"]) for r, run in INTERNAL if not r["id"].startswith("fuzz_")} == set(MATLAB_STOPS)
    assert sum(r["id"].startswith("fuzz_") for r in RECS) >= 200


def test_every_note_and_error_occurs():
    """The corpus reaches every note and every error message of the translator (counted by their fixed beginnings)."""
    notes = [n for _, run in TRANSLATED for n in run["notes"]]
    for start in ("Ignored Ngene properties:", ";alts lists an alternative more than once", "Full factorial with ;rows =",
                  "Blocking options of ;block", "No ;eff: of the", "Parameter ", "Model M1-d is evaluated as mnl",
                  "Model MNL has Bayesian priors, but ;eff does not ask for mean or median: as in Ngene",
                  "Model MNL has Bayesian priors, but ;eff does not ask for mean or median. Ngene would",
                  "The weights of ;eff multiply the raw D-errors", "The weights of ;eff multiply the raw values of the measures",
                  "The weights of ;eff (", "No ;con: as in Ngene", "No ;con: Ngene would", "The rule '",
                  ";cond restricts ", ";alg = mfederov does not keep level balance", "The search settings of ;alg", ";bdraws = ", ";rdraws = ",
                  ";cond ties ", "Panel mixed logit: as in Ngene", "Panel mixed logit: a respondent answers one block", "The starting design '"):
        assert any(n.startswith(start) for n in notes), start
    messages = [run["error"]["message"] for _, run in REFUSED]
    for part in ("contains no script.", "Cannot read the property starting with", "Ngene properties not supported", "Unknown Ngene properties",
                 ";alts is missing.", "Grouped alternatives", "The models list different alternatives", ";rows is missing.", "Cannot read ;rows =",
                 "is not supported (give the number of choice situations)", "is not supported (sim and seq are)", "Cannot read the ;eff term",
                 "Cannot read the weight in the ;eff term", "is not supported (use spec.frequency for level balance)", "Model type '",
                 "Efficiency measure '", "Statistic '", "Decision rule '", ";model is missing.", "The brackets of the ;", "Alternative name '",
                 "Cannot match the ;eff term 1", "Cannot match the ;eff term 2", "Attribute fare has no levels.", "so that Ngene lets it vary on its own there",
                 "but has no random parameters.", "Cannot read the ;cond item", "A ;cond item needs if(condition, consequence)", ";alg = ",
                 "Cannot read the utility function", "is not listed in ;alts.", "Cannot read the parameter", "Parameter syntax '", "Parameter name '",
                 "Attribute name '", "Cannot read the attribute", "Attribute modifier in", "Attribute functions (fcn)", "Continuous attribute levels",
                 "copies another attribute", "Cannot read the levels in", "Cannot read the level frequencies in", "must give one count or range per level.",
                 "Error components (parameter", "Sign-only priors (parameter", "Cannot read the random parameter prior", "A uniform random parameter with Bayesian bounds"):
        assert any(part in m for m in messages), part


# ---------------------------------------------------------------------------- MATLAB functions that the translator copies
def test_str2double():
    p = PR["str2double"]
    value = ref.vec(p["value"])
    skip = ref.vec(p["complex"]).astype(bool)
    not_copied = {"0x1F"}                                        # hexadecimal text: a number in MATLAB, not here (PLAN.md, section 11)
    n = 0
    for text, want, cplx in zip(p["text"], value, skip):
        got = ng._str2double(text)
        if cplx or text in not_copied:
            assert math.isnan(got), text
            continue
        n += 1
        assert (math.isnan(got) and math.isnan(want)) or got == want, (text, got, want)
    assert n > 80


def test_sscanf():
    p = PR["sscanf"]
    for text, found, want in zip(p["text"], ref.vec(p["found"]), ref.vec(p["value"])):
        got = ng._leading_number(text)
        if text in ("0x10",):                                    # hexadecimal: 16 in MATLAB, 0 here
            continue
        assert (got is not None) == bool(found), text
        if found:
            assert (math.isnan(got) and math.isnan(want)) or got == want, (text, got, want)


def test_number_formats():
    p = PR["sprintf_d"]
    for value, text in zip(ref.vec(p["value"]), p["text"]):
        assert ng._fmt_d(value) == text, value
    p = PR["sprintf_g"]
    for value, text, text15 in zip(ref.vec(p["value"]), p["text"], p["text15"]):
        assert ng._fmt_g(value) == text, value
        assert ng._fmt_g(value, "%.15g") == text15, value


def test_jsonencode():
    """Numbers as MATLAB's jsonencode writes them, the negative zero included (it decides the identification of a specification)."""
    from dcedesign import _matlab
    for value, text in zip(PR["jsonencode"]["value"], PR["jsonencode"]["text"]):
        assert _matlab.json_number(float(value)) == text, value
    assert spec_hash({"a": -0.0}) != spec_hash({"a": 0.0})


def test_colon():
    """Ranges as the translator builds them, bit for bit."""
    assert len(PR["colon"]) > 500
    for q in PR["colon"]:
        a, b, d = ref.vec(q["range"])
        want = ref.vec(q["levels"])
        got = np.asarray(ng._colon(a, d, b + 1e-9 * d), dtype=float)
        assert got.shape == want.shape and np.array_equal(got, want), ((a, b, d), got, want)


def test_strtrim():
    for text, want in zip(PR["strtrim"]["text"], PR["strtrim"]["trimmed"]):
        assert ng._trim(text) == want, [ord(c) for c in text]


@pytest.mark.skipif(os.sep != "\\", reason="the reference holds Windows paths")
def test_paths():
    for (folder, name), want in zip(PR["fullfile"]["parts"], PR["fullfile"]["result"]):
        assert ng._fullfile(folder, name) == want, (folder, name)
    for file, want in zip(PR["fileparts"]["file"], PR["fileparts"]["parts"]):
        assert list(ng._fileparts(file)) == want, file


# ---------------------------------------------------------------------------- parts on their own
def test_expressions():
    """The expressions that dce_selftest.m expects (section 5 and the test of and / or from left to right)."""
    assert ng._conv_expr("a.x = 1 or a.x = 2 and a.c > 10") == "(a.x == 1 | a.x == 2) & a.c > 10"
    assert ng._conv_expr(" a.x + b.x = [3,4]") == "(a.x + b.x == 3 | a.x + b.x == 4)"
    assert (ng._conv_expr("a.x = 0 and b.x = 0 or a.c <> [20,30] and b.c = 10 or b.c = 30")
            == "(a.x == 0 & b.x == 0 | (a.c ~= 20 & a.c ~= 30)) & b.c == 10 | b.c == 30")
    assert "(%s) & ~(%s)" % (ng._conv_expr("a.x = [1,2]"), ng._conv_expr(" a.cost <> 10")) == "((a.x == 1 | a.x == 2)) & ~(a.cost ~= 10)"
    assert ng._canon_names("A.X == 1 & b.Cost > 2 & q.x == 1", ["a", "b"], ["x", "cost"]) == "a.x == 1 & b.cost > 2 & q.x == 1"


def test_task_t11(workdir):
    """The script of task t11 gives the specification of the reference case, read from a file of that name."""
    c = ref.case("task_t11_ngene_script")
    file = workdir / (c["spec"]["name"] + ".ngs")
    file.write_text(c["ngene"], encoding="utf-8")
    spec = ngene(str(file))
    _same(spec, c["spec"])
    assert spec_hash(spec) == c["compiled"]["hash"] == c["check"]["specHash"]
    by_path = ngene(pathlib.Path(file))
    assert by_path == spec
    # through read_spec, as design, evaluate and check read an .ngs file
    again = read_spec(str(file))
    assert again.pop("source") == str(file) and again == spec
    info = dcedesign.check(str(file))
    w = c["check"]
    for f in ("name", "blocks", "alternatives", "fixed", "reject", "require", "dominancePairs", "notes", "specHash"):
        assert info[f] == w[f], f
    assert [m["reading"] for m in info["models"]] == [m["reading"] for m in w["models"]]


def test_evaluate_with_a_script(workdir):
    """evaluate reads an .ngs file: the reference designs of task t11 get the values MATLAB reported for them."""
    c = ref.case("task_t11_ngene_script")
    file = workdir / (c["spec"]["name"] + ".ngs")
    file.write_text(c["ngene"], encoding="utf-8")
    n = 0
    for d in c["designs"]:
        if "result" not in d:
            continue
        w = d["result"]
        y = ref.vec(d["blocks"])
        r = dcedesign.evaluate(str(file), ref.arr(d["values"]), Verbose=0, **({"Blocks": y} if y.size else {}))
        assert r["specHash"] == w["specHash"]
        assert ref.close(r["objective"], w["objective"]), (r["objective"], w["objective"])
        for mm, q in zip(r["models"], w["models"]):
            assert ref.close(mm["Derror"], q["Derror"]) and ref.close(mm["AerrorFixed"], q["AerrorFixed"])
        n += 1
    assert n >= 1


def test_text_and_file_agree(workdir):
    """A script gives the same specification as text and from a file, apart from the name."""
    script = next(r["script"] for r in RECS if r["id"] == "selftest_composite")
    file = workdir / "composite study.ngs"
    file.write_bytes(script.encode("utf-8"))
    for em in (False, True):
        a = ngene(script, Emulate=em)
        b = ngene(str(file), Emulate=em)
        assert a["name"] == "ngene" and b["name"] == "composite study"
        assert {k: v for k, v in a.items() if k != "name"} == {k: v for k, v in b.items() if k != "name"}
    # a text of 1000 characters or more is never taken for a file name; neither is a text that no file system accepts
    assert ngene(script + " " * 1000)["name"] == "ngene"
    with pytest.raises(DceError) as got:
        ngene("design\0")
    assert got.value.identifier == "dce:ngene:syntax"


def test_ngd_file(tmp_path):
    """An .ngd file is read by read_ngd (package M5-N2); a file without a script is refused with dce:ngene:format."""
    file = tmp_path / "saved.ngd"
    file.write_text("x\ty\n1\t2\n", encoding="utf-8")
    assert ngd.read_ngd(str(file))[1] == ""
    with pytest.raises(DceError) as got:
        ngene(str(file))
    assert got.value.identifier == "dce:ngene:format" and got.value.message == "%s contains no script." % file
    script = "design ;alts = a, b ;rows = 4 ;model: U(a) = b1[0.2] * x[0,1] / U(b) = b1 * x $"
    file.write_text("x\ty\n1\t2\n||||||||||\n" + script + "\n", encoding="utf-8")
    spec = ngene(str(file))
    assert spec["name"] == "saved" and {k: v for k, v in spec.items() if k != "name"} == {k: v for k, v in ngene(script).items() if k != "name"}
    file.write_text("||||||||||\n" + script, encoding="utf-8")       # a script and no table
    assert ngene(pathlib.Path(file)) == spec


def test_options():
    script = next(r["script"] for r in RECS if r["id"] == "selftest_composite")
    plain, emu = ngene(script), ngene(script, Emulate=True)
    assert plain != emu
    assert ngene(script, emulate=1) == emu and ngene(script, EMULATE=np.bool_(True)) == emu and ngene(script, Emulate=[True]) == emu
    assert ngene(script, Emulate=0) == plain and ngene(script, Emulate=False) == plain
    with pytest.raises(DceError) as got:
        ngene(script, Emulat=True)
    assert got.value.identifier == "dce:options:unknown"
    for bad in ("yes", None, float("nan")):
        with pytest.raises(DceError) as got:
            ngene(script, Emulate=bad)
        assert got.value.identifier == "dce:options:value"
    with pytest.raises(DceError) as got:
        ngene(12)
    assert got.value.identifier == "dce:ngene:syntax"
    with pytest.raises(DceError) as got:
        dcedesign.ngene("")
    assert (got.value.identifier, got.value.message) == ("dce:ngene:syntax", ";alts is missing.")


def test_result_is_plain_json():
    """The specification holds only what a JSON file can hold, and translating it does not depend on an earlier call."""
    for rid in ("selftest_composite", "selftest_tied_generic", "attr_range_quarters"):
        script = next(r["script"] for r in RECS if r["id"] == rid)
        for em in (False, True):
            spec = ngene(script, Emulate=em)
            assert json.loads(json.dumps(spec)) == spec
            assert ngene(script, Emulate=em) == spec


def test_one_place_for_measures(monkeypatch):
    """A further measure of ;eff is one entry in one table (MATLAB is being extended by measures at this moment)."""
    script = "design ;alts = a, b ;rows = 12 ;eff = (mnl,zz) ;model: U(a) = b1[0.4] * x[0,1,2] / U(b) = b1 * x $"
    with pytest.raises(DceError) as got:
        ngene(script)
    assert got.value.message == "Efficiency measure 'zz' in ;eff is not supported (d, a, s and wtp(name) are)."
    monkeypatch.setitem(ng._EFF_MEASURES, "zz", "z")
    assert ngene(script)["criterion"] == "z"
