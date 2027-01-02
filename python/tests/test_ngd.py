"""dcedesign.read_ngd against dce_readngd (work package M5-N2).

tests/reference/ngd/files.json holds synthetic .ngd files (invented content; make_files.py there
writes it) and ngd.json what MATLAB made of each: the text as fileread decoded it, the tables and
the script that dce_readngd returned for every second argument listed, or identifier and message
of the error; for some files also the specification that dce_ngene made of the file and the
evaluation of the design by dce_evaluate. probes.json holds results of the MATLAB functions that
the reader copies (sscanf, the pattern of the line of bars, strcmpi).
"""
import base64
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
from dcedesign.spec import read_spec, spec_hash

ngd = importlib.import_module("dcedesign.ngd")
ngene = importlib.import_module("dcedesign.ngene").ngene
read_ngd = ngd.read_ngd

FOLDER = os.path.join(ref.REF, "ngd")
HAVE = all(os.path.isfile(os.path.join(FOLDER, f)) for f in ("files.json", "ngd.json", "probes.json"))
pytestmark = pytest.mark.skipif(not HAVE, reason="tests/reference/ngd is missing: run dce_dev_reference('Only', '^ngd_reader$') in MATLAB")


def _load(name):
    with open(os.path.join(FOLDER, name), encoding="utf-8") as f:
        return json.load(f)


SRC = _load("files.json") if HAVE else {"files": [], "sscanf": [], "bars": [], "names": []}
RECS = _load("ngd.json") if HAVE else []
PR = _load("probes.json") if HAVE else {"sscanf": [], "bars": [], "names": []}
BYTES = {f["id"]: base64.b64decode(f["bytes"]) for f in SRC["files"]}

# Files that MATLAB decodes by guessing (the content and the settings of the computer decide), and Python by rule:
# one byte per character is windows-1252 here (windows-1250 on the computer that wrote the reference);
# a file that is not UTF-8 throughout is read with one byte per character (MATLAB: as UTF-8, the stray byte replaced);
# UTF-16 without a byte order mark is not recognised.
DECODED_OTHERWISE = {"enc_one_byte_differs", "enc_utf8_stray_byte", "enc_utf16le_no_mark"}

CALLS = [(rec, call) for rec in RECS for call in rec["calls"] if rec["id"] not in DECODED_OTHERWISE]
TRANSLATED = [(rec, tr) for rec in RECS for tr in rec.get("ngene", [])]
EVALUATED = [rec for rec in RECS if "evaluate" in rec]

# The second argument of dce_readngd as files.json writes it (MATLAB code) and the same value in Python
WHICH = {"": (), "1": (1,), "2": (2,), "3": (3,), "4": (4,), "5": (5,), "6": (6,), "7": (7,), "0": (0,), "-1": (-1,), "1.5": (1.5,), "2.0": (2.0,),
         "NaN": (math.nan,), "Inf": (math.inf,), "-Inf": (-math.inf,), "true": (True,), "false": (False,), "int8(2)": (np.int8(2),),
         "single(2)": (np.float32(2),), "uint8(3)": (np.uint8(3),), "1e10": (1e10,), "'2'": ("2",), "[]": ([],), "[1 2]": ([1, 2],)}

# Since MATLAB 0.6.0 dce_readngd has an error of its own for every file and every second argument of the corpus
# (a design number that is no whole number from 1 to the number of designs, a column name twice, a name that a table
# cannot have), so every call must end as MATLAB's does: with the same tables or the same identifier and message.


# ---------------------------------------------------------------------------- helpers
def _native(text):
    """A text that holds a path written by MATLAB on Windows, with the separators of this system."""
    return text if os.sep == "\\" else text.replace("\\", "/")


def _codes(x):
    """A text that MATLAB wrote as character codes."""
    return "".join(chr(int(c)) for c in ref.vec(x))


@pytest.fixture
def workdir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    return tmp_path


def _file(rec):
    """The file as the dumper wrote it, at the same path relative to the current folder (it appears in messages)."""
    folder = rec["folder"].replace("\\", os.sep)
    os.makedirs(folder, exist_ok=True)
    path = folder + os.sep + rec["name"]
    with open(path, "wb") as f:
        f.write(BYTES[rec["id"]])
    return path


def _matrix(t):
    """A table of read_ngd as a matrix, column by column."""
    return np.column_stack([t[k] for k in t]) if t else np.zeros((0, 0))


def _assert_table(t, want):
    """The same names in the same order and the same numbers, exactly (NaN equals NaN)."""
    assert list(t) == want["names"]
    data = ref.arr(want["data"])
    if not want["names"]:
        assert t == {}                                          # Python: a table without columns has no rows
        return
    got = _matrix(t)
    assert got.shape == data.shape, (got.shape, data.shape)
    assert np.array_equal(got, data, equal_nan=True)
    assert all(isinstance(v, np.ndarray) and v.dtype == np.float64 and v.ndim == 1 for v in t.values())


def _same(a, b, path="spec"):
    """Equal as decoded JSON: the same keys in the same order, the same types, numbers equal."""
    if isinstance(b, dict):
        assert isinstance(a, dict) and list(a) == list(b), "%s: fields %s, MATLAB %s" % (path, list(a) if isinstance(a, dict) else a, list(b))
        for k in b:
            _same(a[k], b[k], path + "." + k)
    elif isinstance(b, list):
        assert isinstance(a, list) and len(a) == len(b), "%s: %r, MATLAB %r" % (path, a, b)
        for i, (x, y) in enumerate(zip(a, b)):
            _same(x, y, "%s[%d]" % (path, i))
    else:
        assert type(a) is type(b) and a == b, "%s: %r, MATLAB %r" % (path, a, b)


# ---------------------------------------------------------------------------- the corpus
@pytest.mark.parametrize("rec, call", CALLS, ids=["%s-%s" % (r["id"], c["which"] or "default") for r, c in CALLS])
def test_read(rec, call, workdir):
    """Every file with every second argument: the same design, script and table of all designs, or the same error."""
    path = _file(rec)
    args = WHICH[call["which"]]
    if "error" not in call:
        design, script, every = read_ngd(path, *args, All=True)
        _assert_table(design, call["design"])
        _assert_table(every, call["all"])
        assert script == _codes(call["script"])
        assert isinstance(script, str)
        two = read_ngd(path, *args)                             # without All: the design and the script
        assert len(two) == 2 and two[1] == script and list(two[0]) == list(design)
        assert all(np.array_equal(two[0][k], design[k], equal_nan=True) for k in design)
        return
    ident, message = call["error"]["identifier"], _native(call["error"]["message"])
    assert ident.startswith("dce:"), "MATLAB stopped with an error of its own: %s" % ident
    with pytest.raises(DceError) as got:
        read_ngd(path, *args, All=True)
    assert (got.value.identifier, got.value.message) == (ident, message)


@pytest.mark.parametrize("rec", RECS, ids=[r["id"] for r in RECS])
def test_text(rec, workdir):
    """The bytes of the file as text: what MATLAB's fileread returned, character for character."""
    got = ngd._fileread(_file(rec))
    if rec["id"] not in DECODED_OTHERWISE:
        assert got == _codes(rec["text"])
        return
    raw = BYTES[rec["id"]]
    assert got == raw.decode("cp1252") and got != _codes(rec["text"])
    assert len(got) == len(raw)                                 # one byte per character


def test_decoded_by_rule(workdir):
    """The three files whose encoding MATLAB guesses: what Python reads, and what MATLAB read on the computer of the reference."""
    by_id = {r["id"]: r for r in RECS}
    rec = by_id["enc_one_byte_differs"]                         # the bytes 179, 163, 185
    design, script = read_ngd(_file(rec))
    assert script == "script \u00b3 \u00a3 \u00b9" and np.array_equal(design["x"], [1.0])
    assert _codes(rec["calls"][0]["script"]) == "script \u0142 \u0141 \u0105"       # MATLAB: windows-1250
    rec = by_id["enc_utf8_stray_byte"]
    design, script = read_ngd(_file(rec))
    assert script == BYTES[rec["id"]].decode("cp1252").split("||||\n")[1] and "\u00c3\u00a9" in script and list(design) == ["x"]
    assert _codes(rec["calls"][0]["script"]).endswith("caf\u00e9 \u0142\u00f3d\u017a\n;alts = a, b \ufffd")   # MATLAB: UTF-8, the byte replaced
    rec = by_id["enc_utf16le_no_mark"]                          # a character 0 after every letter: no line of bars, no numbers
    with pytest.raises(DceError) as got:
        read_ngd(_file(rec))
    assert got.value.identifier == "dce:ngd:format"
    assert "error" not in rec["calls"][0] and rec["calls"][0]["design"]["names"] == ["x"]      # MATLAB recognises UTF-16


@pytest.mark.parametrize("rec, tr", TRANSLATED, ids=["%s-%s" % (r["id"], "emulate" if t["emulate"] else "default") for r, t in TRANSLATED])
def test_ngene_takes_the_script(rec, tr, workdir):
    """ngene(file.ngd) translates the script inside the file: the specification of MATLAB, its notes and its identification."""
    path = _file(rec)
    if "error" in tr:
        with pytest.raises(DceError) as got:
            ngene(path, Emulate=tr["emulate"])
        assert (got.value.identifier, got.value.message) == (tr["error"]["identifier"], _native(tr["error"]["message"]))
        return
    spec = ngene(path, Emulate=tr["emulate"])
    _same(spec, tr["spec"])
    assert spec["notes"] == tr["notes"]
    assert spec_hash(spec) == tr["hash"]
    assert spec["name"] == os.path.splitext(rec["name"])[0]
    if os.path.splitext(rec["name"])[1].lower() == ".ngd":
        # the script on its own is the same specification under the name 'ngene'
        alone = ngene(read_ngd(path)[1], Emulate=tr["emulate"])
        assert alone["name"] == "ngene" and {k: v for k, v in alone.items() if k != "name"} == {k: v for k, v in spec.items() if k != "name"}


@pytest.mark.parametrize("rec", EVALUATED, ids=[r["id"] for r in EVALUATED])
def test_evaluate_takes_the_design(rec, workdir):
    """evaluate(file.ngd, file.ngd): the script of the file as the specification, its first design as the design."""
    path = _file(rec)
    w = rec["evaluate"]
    if "error" in w:
        with pytest.raises(DceError) as got:
            dcedesign.evaluate(path, path, Verbose=0)
        assert (got.value.identifier, got.value.message) == (w["error"]["identifier"], _native(w["error"]["message"]))
        return
    r = dcedesign.evaluate(path, path, Verbose=0)
    assert r["specHash"] == w["specHash"] and r["rows"] == w["rows"] and r["columns"] == w["columns"]
    assert np.array_equal(r["blocks"], ref.vec(w["blocks"]))
    assert list(r["design"]) == w["table"]["names"]
    assert np.array_equal(_matrix(r["design"]), ref.arr(w["table"]["data"]))
    assert r["notes"] == w["notes"]
    assert r["checks"]["constraintsOK"] == w["constraintsOK"] and r["checks"]["frequenciesOK"] == w["frequenciesOK"]
    assert ref.close(r["objective"], w["objective"]), (r["objective"], w["objective"])
    assert len(r["models"]) == len(w["models"])
    for mm, q in zip(r["models"], w["models"]):
        assert (mm["name"], mm["type"]) == (q["name"], q["type"])
        for f in ("Derror", "DerrorFixed", "AerrorFixed"):
            assert ref.close(mm[f], q[f]), (f, mm[f], q[f])
        assert ref.close(mm["se"], ref.vec(q["se"]), rtol=1e-9), ref.explain(mm["se"], ref.vec(q["se"]))
    # the same design under the specification as a dict, and the table given directly
    spec = ngene(path)
    for design in (path, read_ngd(path)[0], pathlib.Path(path)):
        again = dcedesign.evaluate(spec, design, Verbose=0)
        assert again["objective"] == r["objective"] and np.array_equal(again["blocks"], r["blocks"])


def test_specification_from_a_file(workdir):
    """read_spec and check take an .ngd file as the specification (through ngene)."""
    rec = next(r for r in RECS if r["id"] == "ngene_layout")
    path = _file(rec)
    spec = read_spec(path)
    assert spec.pop("source") == path
    _same(spec, rec["ngene"][0]["spec"])
    info = dcedesign.check(path)
    assert info["specHash"] == rec["ngene"][0]["hash"] and info["name"] == "ngene_layout"


def test_command_line_check(workdir, capsys):
    """python -m dcedesign file.ngd "" Check true: the script inside the file is checked."""
    from dcedesign.cli import main

    def last_line():
        out = capsys.readouterr().out.strip().splitlines()
        assert out[-1].startswith("DCE_RESULT ")
        return json.loads(out[-1][len("DCE_RESULT "):])

    by_id = {r["id"]: r for r in RECS}
    assert main([_file(by_id["ngene_layout"]), "", "Check", "true"]) == 0
    s = last_line()
    assert s["ok"] is True and s["mode"] == "check" and s["rows"] == 12 and s["blocks"] == 2
    assert [c["Column"] for c in s["columns"]] == ["bus.fare", "bus.wait", "tram.fare", "tram.wait"]
    assert main([_file(by_id["part_table_only"]), "", "Check", "true"]) == 1          # a table without a script
    assert last_line()["error"] == "dce:ngene:format"
    assert main([_file(by_id["row_too_few"]), "", "Check", "true"]) == 1              # a file that cannot be read
    assert last_line()["error"] == "dce:ngd:format"


def test_corpus():
    """Every file of files.json was read by MATLAB with every second argument listed, and the corpus reaches every branch of the reader."""
    assert [f["id"] for f in SRC["files"]] == [r["id"] for r in RECS]
    assert all([c["which"] for c in r["calls"]] == f["which"] for f, r in zip(SRC["files"], RECS))
    assert all((f["chain"] != "") == ("ngene" in r) and (f["chain"] == "evaluate") == ("evaluate" in r) for f, r in zip(SRC["files"], RECS))
    assert len(RECS) >= 100 and len(CALLS) >= 200
    errors = [c["error"] for _, c in CALLS if "error" in c]
    own = {e["identifier"] for e in errors if not e["identifier"].startswith("dce:")}
    assert own == set()                                         # MATLAB 0.6.0 stops nowhere with an error of its own
    messages = [e["message"] for e in errors if e["identifier"].startswith("dce:")]
    for part in ("contains neither a design table nor a script.", " of the design has ", " design(s), numbered ", "one design (it has no column Design)",
                 " more than once.", "cannot be used for the columns of a table (", "the text '2' was requested.",
                 "a value of class double and size [1 2] was requested."):
        assert any(part in m for m in messages), part
    read = [c for _, c in CALLS if "error" not in c]
    assert any(not c["design"]["names"] and c["script"]["data"] for c in read)                              # a script and no table
    assert any(c["design"]["names"] and not np.size(c["script"]["data"]) for c in read)                     # a table and no script
    assert any(ref.arr(c["all"]["data"]).shape[0] > ref.arr(c["design"]["data"]).shape[0] > 0 for c in read)   # one design of several
    assert any(c["design"]["names"] and ref.arr(c["design"]["data"]).shape[0] == 0 for c in read)           # a design without rows (NaN as its number)
    assert sum("spec" in t for _, t in TRANSLATED) >= 30 and sum("objective" in r["evaluate"] for r in EVALUATED) >= 10
    assert {r["id"] for r in RECS} >= DECODED_OTHERWISE


# ---------------------------------------------------------------------------- MATLAB functions that the reader copies
def test_scan_numbers():
    """sscanf(text, '%f'): the same numbers bit for bit, for every text of the probes."""
    assert len(PR["sscanf"]) == len(SRC["sscanf"]) >= 400
    for text, q in zip(SRC["sscanf"], PR["sscanf"]):
        assert _codes(q["text"]) == text
        hexes = q["hex"] if isinstance(q["hex"], list) else [q["hex"]]
        want = [np.frombuffer(bytes.fromhex(h)[::-1], dtype="<f8")[0] for h in hexes]
        got = ngd._scan_numbers(text)
        assert len(got) == len(want) == q["count"], (text, got, want)
        for a, b in zip(got, want):
            assert (math.isnan(a) and math.isnan(b)) or (a == b and math.copysign(1, a) == math.copysign(1, b)), (text, got, want)


def test_line_of_bars():
    """The line that ends the table (MATLAB's pattern '^\\|+\\s*$'), and what strtrim takes for a blank line."""
    assert len(PR["bars"]) == len(SRC["bars"]) >= 40
    for text, q in zip(SRC["bars"], PR["bars"]):
        assert _codes(q["text"]) == text
        assert (ngd._BARS.match(text) is not None) == q["bars"], [ord(c) for c in text]
        assert (ngd._trim(text) == "") == q["blank"], [ord(c) for c in text]


def test_column_names_without_regard_to_case():
    """strcmpi with 'Design' and 'Choice situation'."""
    assert len(PR["names"]) == len(SRC["names"]) >= 20
    for text, q in zip(SRC["names"], PR["names"]):
        assert _codes(q["text"]) == text
        assert (ngd._lower(text) == "design") == q["design"], [ord(c) for c in text]
        assert (ngd._lower(text) == "choice situation") == q["situation"], [ord(c) for c in text]


# ---------------------------------------------------------------------------- the interface in Python
def test_interface(workdir):
    rec = next(r for r in RECS if r["id"] == "designs_two")
    path = _file(rec)
    assert dcedesign.read_ngd is read_ngd
    out = read_ngd(path)
    assert isinstance(out, tuple) and len(out) == 2
    design, script = out
    assert list(design) == ["bus.fare", "bus.wait", "tram.fare", "tram.wait", "Block"] and script.startswith("design\n;alts = bus, tram")
    assert all(len(v) == 6 for v in design.values())
    three = read_ngd(path, All=True)
    assert len(three) == 3 and list(three[2])[:2] == ["Design", "Choice situation"] and all(len(v) == 12 for v in three[2].values())
    assert len(read_ngd(path, All=False)) == 2 and len(read_ngd(path, all=1)) == 3 and len(read_ngd(path, ALL=[True])) == 3
    # the second design: by position, by name (without regard to case), as a numpy number, from a Path
    second = read_ngd(path, 2)[0]
    assert np.array_equal(second["bus.fare"], three[2]["bus.fare"][6:]) and not np.array_equal(second["bus.fare"], design["bus.fare"])
    for other in (read_ngd(path, which=2), read_ngd(path, Which=2.0), read_ngd(path, np.int64(2)), read_ngd(path, [2]), read_ngd(pathlib.Path(path), 2)):
        assert other[1] == script and all(np.array_equal(other[0][k], second[k]) for k in second)
    # the tables are the caller's own: changing one changes no other
    design["Block"][:] = 9
    assert np.array_equal(three[2]["Block"], [1, 1, 1, 2, 2, 2] * 2) and np.array_equal(read_ngd(path)[0]["Block"], [1, 1, 1, 2, 2, 2])
    with pytest.raises(DceError) as got:
        read_ngd(path, Wich=2)
    assert (got.value.identifier, got.value.message) == ("dce:options:unknown", "Unknown option 'Wich'. Options: which, All.")
    for bad in ("yes", None, math.nan):
        with pytest.raises(DceError) as got:
            read_ngd(path, All=bad)
        assert (got.value.identifier, got.value.message) == ("dce:options:value", "Option All must be true or false.")
    # a second argument that is no whole number from 1 to the number of designs: MATLAB's error, which says what was asked for
    for bad, asked in ((None, "a value of class double and size [0 0]"), ("2", "the text '2'"), ([1, 2], "a value of class double and size [1 2]"),
                       ({}, "a value of class struct and size [1 1]"), (3, "3"), (0, "0"), (1.5, "1.5"), (False, "false")):
        with pytest.raises(DceError) as got:
            read_ngd(path, bad)
        assert got.value.identifier == "dce:ngd:design"
        assert got.value.message == ("%s holds 2 design(s), numbered 1, 2 in its column Design. The design to read (the second argument) is its "
                                     "position among them, a whole number from 1 to 2; %s was requested." % (path, asked))


def test_file_argument(workdir):
    for missing in ("nothing here.ngd", "", ".", str(workdir)):
        with pytest.raises(DceError) as got:
            read_ngd(missing)
        assert (got.value.identifier, got.value.message) == ("dce:ngd:file", "File not found: %s" % missing)
    with pytest.raises(DceError) as got:
        read_ngd(pathlib.Path("sub") / "nothing.ngd")
    assert got.value.message == "File not found: %s" % os.path.join("sub", "nothing.ngd")
    for bad in (5, None, ["a.ngd"], b"a.ngd"):
        with pytest.raises(DceError) as got:
            read_ngd(bad)
        assert (got.value.identifier, got.value.message) == ("dce:ngd:file", "The name of the .ngd file must be text.")
    with pytest.raises(DceError) as got:
        read_ngd("a\0b.ngd")
    assert got.value.identifier == "dce:ngd:file"


def test_utf16_big_endian_and_utf32(workdir):
    """Marks that the corpus does not hold: UTF-32 with the high byte first is read like the other marked encodings."""
    text = "x\ty\n1\t2\n||||\nscript \u0142"
    for mark, enc in ((b"\x00\x00\xfe\xff", "utf-32-be"), (b"\xff\xfe\x00\x00", "utf-32-le"), (b"\xfe\xff", "utf-16-be"), (b"\xff\xfe", "utf-16-le")):
        with open("marked.ngd", "wb") as f:
            f.write(mark + text.encode(enc))
        design, script, every = read_ngd("marked.ngd", All=True)
        # the byte order mark is no part of the first column name (MATLAB 0.6.0)
        assert list(design) == ["x", "y"] and script == "script \u0142" and np.array_equal(_matrix(every), [[1.0, 2.0]])
