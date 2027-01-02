"""Helpers for the comparison of the command line with MATLAB's dce_cli (work package M1-O2).

``tests/reference/o2/cli.json`` holds runs of ``dce_cli`` (written by
dce_dev_reference.m, refO2): the arguments, the input files, everything it
printed, the ``DCE_RESULT`` line, the error and the files it wrote. ``replay``
makes the same call through ``python -m dcedesign`` (``cli.main``, in this
process) in a folder of its own; the rest of this module compares the two.

Paths differ between the two runs: both sides are brought to the tokens
``<work>`` and ``<root>`` with forward slashes (``norm``) before a comparison.
"""
from __future__ import annotations

import contextlib
import csv
import io
import json
import math
import os
import re
from functools import lru_cache
from typing import Any, Optional

import reference as ref
from advice_reference import mask_speed
from dcedesign import cli

O2 = os.path.join(ref.REF, "o2", "cli.json")
PREFIX = "DCE_RESULT "


def have() -> bool:
    return os.path.isfile(O2)


@lru_cache(maxsize=None)
def load() -> dict:
    with open(O2, encoding="utf-8") as f:
        return json.load(f)


def runs(prefix: str = "") -> list:
    """The ids of the recorded runs whose id starts with prefix (none without the reference file)."""
    if not have():
        return []
    return [r["id"] for r in load()["runs"] if r["id"].startswith(prefix) and "dumpFailed" not in r]


def run(rid: str) -> dict:
    for r in load()["runs"]:
        if r["id"] == rid:
            return r
    raise KeyError(rid)


# ---------------------------------------------------------------------------- the same call in Python
def word(v: Any) -> str:
    """A value of MATLAB's argument list as a word of the command line."""
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (list, tuple)):
        return "[" + " ".join(word(x) for x in v) + "]"
    if isinstance(v, float):
        return "%d" % v if v == int(v) else repr(v)
    return str(v)


class Done:
    """What a run through the Python command line gave."""

    def __init__(self) -> None:
        self.code = 0
        self.out = ""
        self.err = ""
        self.work = ""
        self.files: list = []
        self.texts: dict = {}
        self.stray: list = []

    @property
    def lines(self) -> list:
        return self.out.splitlines()

    @property
    def line(self) -> str:
        """The text after ``DCE_RESULT `` on the last such line ('' when there is none)."""
        hit = [x for x in self.lines if x.startswith(PREFIX)]
        return hit[-1][len(PREFIX):] if hit else ""

    @property
    def summary(self) -> Optional[dict]:
        return json.loads(self.line) if self.line else None


def _read(file: str) -> str:
    with open(file, "r", encoding="utf-8", newline="") as f:
        return f.read()


def replay(rec: dict, tmp: Any, extra: tuple = ()) -> Done:
    """Make the recorded call of dce_cli through the Python command line in ``tmp/<id>``.

    The input files are written as MATLAB had them, the tokens of the
    arguments are replaced by this run's folders, and ``cli.main`` gets the
    arguments as words (a run marked ``typed`` calls ``cli.cli`` with the
    values themselves). extra: further words for the end of the command line.
    """
    done = Done()
    work = os.path.join(str(tmp), rec["id"])
    in_dir, out_dir = os.path.join(work, "in"), os.path.join(work, "out")
    os.makedirs(in_dir)
    for f in rec["inputs"]:
        with open(os.path.join(in_dir, f["name"]), "w", encoding="utf-8", newline="") as h:
            h.write(f["text"])
    if rec["pre"]:
        os.makedirs(out_dir)
        for f in rec["pre"]:
            with open(os.path.join(out_dir, f["name"]), "w", encoding="utf-8", newline="") as h:
                h.write(f["text"])

    def sub(v: Any) -> Any:
        if not isinstance(v, str):
            return v
        v = v.replace("<in>/", in_dir + os.sep).replace("<out>", out_dir).replace("<root>/", ref.ROOT + os.sep)
        return v.replace("/", os.sep) if os.sep in v else v

    spec, folder = sub(rec["spec"]), sub(rec["folder"])
    args = [sub(a) for a in rec["args"]]
    here = os.getcwd()
    out, err = io.StringIO(), io.StringIO()
    try:
        if rec["cd"]:
            os.chdir(work)
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            if rec["typed"]:
                try:
                    cli.cli(spec, folder, *args, *extra)
                except Exception:
                    done.code = 1
            else:
                words = [a if i % 2 == 0 else word(a) for i, a in enumerate(args)]
                done.code = cli.main([spec, folder] + words + list(extra))
    finally:
        os.chdir(here)
    done.out, done.err, done.work = out.getvalue(), err.getvalue(), work
    if os.path.isdir(out_dir):
        done.files = sorted(f for f in os.listdir(out_dir) if os.path.isfile(os.path.join(out_dir, f)))
        for f in done.files:
            if os.path.splitext(f)[1] in (".csv", ".json", ".txt"):
                done.texts[f] = _read(os.path.join(out_dir, f))
    done.stray = sorted(f for f in os.listdir(work) if os.path.isfile(os.path.join(work, f)))
    return done


# ---------------------------------------------------------------------------- bringing the two sides together
def norm(text: str, work: str, root: str) -> str:
    """Text with the folders of a run replaced by tokens and with forward slashes in what follows them."""
    out = text
    for path, token in ((work, "<work>"), (root, "<root>")):
        for p in (path, path.replace("\\", "/"), path.replace("\\", "\\\\")):
            out = re.sub(re.escape(p) + r"[^\s\"',;]*", lambda m: token + m.group(0)[len(p):].replace("\\\\", "/").replace("\\", "/"), out)
    return out


def matlab_text(rec: dict, text: str) -> str:
    return norm(text.replace("\r\n", "\n"), rec["work"], rec["root"])


def python_text(done: Done, text: str) -> str:
    return norm(text.replace("\r\n", "\n"), done.work, ref.ROOT)


def matlab_line(rec: dict) -> str:
    """MATLAB's DCE_RESULT line (the text after these words)."""
    return rec["line"]


def matlab_summary(rec: dict) -> Optional[dict]:
    return json.loads(matlab_line(rec)) if rec["line"] else None


def matlab_printed(rec: dict) -> str:
    """What MATLAB printed."""
    return rec["printed"].replace("\r\n", "\n")


def matlab_texts(rec: dict) -> dict:
    """The text files MATLAB wrote."""
    return {t["name"]: t["text"] for t in rec["texts"]}


def saved_lines(text: str) -> list:
    return [x for x in text.splitlines() if " saved to: " in x]


def table(text: str) -> tuple:
    """A csv file as (header, rows of floats)."""
    rows = [r for r in csv.reader(io.StringIO(text.replace("\r\n", "\n"))) if r]
    return rows[0], [[float(c) if c not in ("", "NaN") else math.nan for c in r] for r in rows[1:]]


def tasks(text: str) -> list:
    """The choice tasks of a design csv file without Task and Block, sorted: the design as a set of tasks."""
    head, rows = table(text)
    keep = [i for i, h in enumerate(head) if h not in ("Task", "Block")]
    return sorted(tuple(r[i] for i in keep) for r in rows)


# ---------------------------------------------------------------------------- comparison of JSON values
_SECONDS = re.compile(r"(, )(\d+(?:\.\d+)?)( s[;,]| s$)")


def mask_text(text: str) -> str:
    """A text without the figures that depend on the speed of the computer: the rate in the advice, seconds of a search."""
    return _SECONDS.sub(r"\1#\3", mask_speed(text))


class Diff(list):
    """The differences found by ``compare``: (path, MATLAB's value, Python's value)."""

    def add(self, path: str, a: Any, b: Any) -> None:
        self.append((path, a, b))

    def __str__(self) -> str:
        return "\n".join("%s: MATLAB %s, Python %s" % (p, json.dumps(a)[:300], json.dumps(b)[:300]) for p, a, b in self[:40])


def kind(v: Any) -> str:
    """The JSON type of a value, for the comparison of shapes (whole and fractional numbers are one type)."""
    if v is None:
        return "null"
    if isinstance(v, bool):
        return "bool"
    if isinstance(v, (int, float)):
        return "number"
    if isinstance(v, str):
        return "text"
    return "list" if isinstance(v, list) else "object"


def compare(a: Any, b: Any, path: str = "", shape: Any = (), rel: float = 1e-9, text=None, diff: Optional[Diff] = None,
            largest: Optional[list] = None) -> Diff:
    """Compare MATLAB's JSON value a with Python's b; returns the differences.

    Objects: the same keys in the same order. Lists: the same length.
    Numbers: relative difference at most rel (absolute 1e-12 near zero).
    Texts: equal after ``text`` (a function) was applied to both.
    shape: paths (regular expressions, matched with ``re.fullmatch`` against
    ``key.key[2].key``) below which only type and shape are compared: keys,
    lengths and JSON types, with null accepted for a number.
    largest: a list of one number that receives the largest relative difference seen.
    """
    diff = Diff() if diff is None else diff
    only_shape = any(re.fullmatch(p, path) for p in shape)
    ka, kb = kind(a), kind(b)
    if ka != kb:
        if not (only_shape and {ka, kb} <= {"number", "null"}):
            diff.add(path, a, b)
        return diff
    if ka == "object":
        if list(a) != list(b):
            diff.add(path + " (keys)", list(a), list(b))
        for k in a:
            if k in b:
                compare(a[k], b[k], path + "." + k if path else k, (".*",) if only_shape else shape, rel, text, diff, largest)
    elif ka == "list":
        if len(a) != len(b):
            if not (only_shape and _varies(path)):
                diff.add(path + " (length)", len(a), len(b))
            return diff
        for i, (x, y) in enumerate(zip(a, b)):
            compare(x, y, "%s[%d]" % (path, i), (".*",) if only_shape else shape, rel, text, diff, largest)
    elif only_shape:
        pass
    elif ka == "number":
        if not math.isclose(a, b, rel_tol=rel, abs_tol=1e-12):
            diff.add(path, a, b)
        elif largest is not None and a != b:
            largest[0] = max(largest[0], abs(a - b) / max(abs(a), abs(b), 1e-300))
    elif ka == "text":
        ta, tb = (text(a), text(b)) if text else (a, b)
        if ta != tb:
            diff.add(path, a, b)
    elif a != b:
        diff.add(path, a, b)
    return diff


def _varies(path: str) -> bool:
    """Lists whose length is not fixed when the numbers behind them differ (remarks, notes)."""
    return bool(re.search(r"(advice|warnings|notes)$", path))
