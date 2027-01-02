"""Designs saved by Ngene. Port of dce_readngd.m.

An ``.ngd`` file is text: a header line with the column names separated by
tabs, one line of numbers per choice situation, a line that holds only bars
(``||||||||||``) and after it the Ngene script that made the design::

    Design  Choice situation  alt1.price  alt1.time  alt2.price  alt2.time  Block
    1       1                 10          5          30          10         1
    1       2                 20          10         10          5          2
    ||||||||||
    design
    ;alts = alt1, alt2
    ...

``read_ngd(file)`` returns the design as a table (a dict of columns, named
as in Ngene: ``'alt.attribute'``, plus ``'Block'`` when present) and the
script. ``evaluate`` and ``design`` (as a start) take the table as it is;
``ngene`` translates the script::

    table, script = read_ngd("my design.ngd")
    r = evaluate(ngene(script), table)          # evaluate Ngene's design

The file is read as MATLAB reads it, line for line (tests/test_ngd.py: a
corpus of synthetic files that MATLAB read, tests/reference/ngd). What is
the same in both languages, also where it surprises:

- a line is a row of the table when it is not blank; the first line that
  consists of bars only ends the table, and everything after it is the
  script (without its empty lines);
- a decimal comma is read as a decimal point, and a row is read number by
  number up to the first text that is no number (MATLAB's ``sscanf``, which
  also reads ``Inf``, ``NaN`` and hexadecimal numbers);
- the designs of a file are the distinct values of the column ``Design`` in
  the order in which they appear; without that column the file holds one
  design. ``which`` is the position of a design among them, a whole number
  from 1 to their number; anything else is ``dce:ngd:design``, and the
  message says which designs the file holds;
- a byte order mark is left out, and line ends can be CR LF (as Ngene
  writes them), LF or CR;
- a column name that occurs twice is ``dce:ngd:format``, and so is a name
  that a MATLAB table cannot have (``Properties``, ``:``, ``Row``,
  ``Variables``, more than 2048 characters), with MATLAB's reason. Python's
  tables could hold such names; the files are refused so that both
  languages read the same files.

Not copied from MATLAB:

- a file that is neither UTF-8 nor marked as UTF-16 or UTF-32 is read with
  one byte per character as windows-1252, as ``ngene`` reads a script file
  (MATLAB guesses the encoding from the content and the computer's
  settings);
- a table without columns has no rows here (a file whose only columns are
  ``Design`` and ``Choice situation``).
"""
from __future__ import annotations

import math
import os
import re
from typing import Any

import numpy as np

from . import _matlab
from .errors import DceError
from .ngene import _fmt_g, _isfile, _trim

# The line that ends the table: MATLAB's '^\|+\s*$'. Its \s is the white space of Unicode
# (measured in R2026b), which is not Python's \s: the separators 28 to 31 do not count.
_BARS = re.compile("\\|+[\t-\r \x85\xa0\u1680\u2000-\u200a\u2028\u2029\u202f\u205f\u3000]*\\Z")

# sscanf(line, '%f'), measured in R2026b. Numbers are separated by the characters 0, 9 to 13
# and 28 to 32; a number is decimal, Inf or NaN without regard to case, or hexadecimal as C
# writes it (with the two rules of _scan_numbers).
_BLANK = "\x00\t\n\x0b\x0c\r\x1c\x1d\x1e\x1f "
_INF_NAN = re.compile(r"[+-]?(?:inf|nan)", re.I)
_DECIMAL = re.compile(r"[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
_HEX = re.compile(r"[+-]?0[xX]([0-9a-fA-F]*)(\.[0-9a-fA-F]*)?")
_HEX_EXPONENT = re.compile(r"[pP][+-]?[0-9]+")


def read_ngd(file: Any, which: Any = 1, **options: Any) -> tuple:
    """Read a design saved by Ngene (dce_readngd).

    ``design, script = read_ngd(file)`` returns the design as a table (a dict
    of columns, each a float array with one entry per choice situation; the
    columns are named as in Ngene, ``'alt.attribute'``, plus ``'Block'`` when
    present) and the Ngene script stored in the same file (``''`` when there
    is none; ``{}`` for a file that holds only a script).

    which   an .ngd file can hold several designs: ``read_ngd(file, 2)``
            returns the second (default 1; a file without the column
            ``Design`` holds one). Another value is the error
            ``dce:ngd:design``, which says how many designs the file holds.
    All     ``True``: a third value is returned, the table of all designs
            with the columns ``Design`` and ``Choice situation`` as the file
            names them (MATLAB's third output):
            ``design, script, every = read_ngd(file, All=True)``.

    Raises ``dce:ngd:file`` (no such file), ``dce:ngd:format`` (neither a
    table nor a script, a row with another number of values than the header
    has columns, a column name twice or one that a table cannot have) and
    ``dce:ngd:design`` (``which`` is not a whole number from 1 to the number
    of designs in the file).
    """
    want_all = False
    for k, v in options.items():
        key = str(k).lower()
        if key == "which":
            which = v
        elif key == "all":
            if isinstance(v, (list, tuple)) and len(v) == 1:
                v = v[0]
            if not (_matlab.is_bool(v) or _matlab.is_number(v)) or (isinstance(v, float) and math.isnan(v)):
                raise DceError("options:value", "Option All must be true or false.")
            want_all = bool(v)
        else:
            raise DceError("options:unknown", "Unknown option '%s'. Options: %s.", k, "which, All")
    if isinstance(file, os.PathLike):
        file = os.fspath(file)
    if not isinstance(file, str):
        raise DceError("ngd:file", "The name of the .ngd file must be text.")
    design, script, every = _read(file, which)
    return (design, script, every) if want_all else (design, script)


def _read(file: str, which: Any) -> tuple[dict, str, dict]:
    """The three outputs of dce_readngd: the design asked for, the script, all designs."""
    if not _isfile(file):
        raise DceError("ngd:file", "File not found: %s", file)
    txt = _fileread(file).replace("\ufeff", "")     # a byte order mark is no part of the first column name
    txt = re.sub("\r\n?", "\n", txt)               # CR LF, and CR alone, end a line as LF does
    lines = re.split("\n+", txt)                    # strsplit takes repeated line ends as one: empty lines disappear
    sep = next((i for i, s in enumerate(lines) if _BARS.match(s)), None)
    if sep is None:
        rows_txt = lines
        script = ""
    else:
        rows_txt = lines[:sep]
        script = _trim("\n".join(lines[sep + 1:]))
    rows_txt = [s for s in rows_txt if _trim(s)]
    if len(rows_txt) < 2:
        if not script:
            raise DceError("ngd:format", "%s contains neither a design table nor a script.", file)
        _must_be_design(which, file, None, False)
        return {}, script, {}
    head = [h for h in (_trim(h) for h in re.split("\t+", _trim(rows_txt[0]))) if h]
    n = len(rows_txt) - 1
    A = np.full((n, len(head)), np.nan)
    for i in range(n):
        v = _scan_numbers(rows_txt[i + 1].replace(",", "."))
        if len(v) != len(head):
            raise DceError("ngd:format", "%s: row %d of the design has %d values, the header has %d columns.", file, i + 1, len(v), len(head))
        A[i, :] = v
    twice = next((h for k, h in enumerate(head) if h in head[:k]), None)
    if twice is not None:
        raise DceError("ngd:format", "%s: the header names the column '%s' more than once.", file, twice)
    why = _no_table_name(head)
    if why:
        # a name that a MATLAB table cannot have, with the reason that MATLAB's array2table gives
        raise DceError("ngd:format", "%s: the header of the design cannot be used for the columns of a table (%s)", file, why)
    every = {h: A[:, k].copy() for k, h in enumerate(head)}
    low = [_lower(h) for h in head]
    i_des = low.index("design") if "design" in low else -1
    i_sit = low.index("choice situation") if "choice situation" in low else -1
    rows = np.ones(n, dtype=bool)
    ids = [1.0]                                     # without the column Design the file holds one design
    if i_des >= 0:
        ids = _in_order(A[:, i_des])
    w = _must_be_design(which, file, ids, i_des >= 0)
    if i_des >= 0:
        rows = A[:, i_des] == ids[w - 1]
    design = {h: A[rows, k] for k, h in enumerate(head) if k not in (i_des, i_sit)}
    return design, script, every


def _no_table_name(head: list) -> str:
    """Why MATLAB's ``array2table`` refuses the column names, in its words (R2026b); '' when it takes them."""
    for h in head:
        if len(h) > 2048:
            return ("'%s' is %d characters long, which is longer than the maximum allowed length for a table variable name, 2048 characters."
                    % (h, len(h)))
    for h in head:
        if h in ("Properties", ":"):
            return "Table variable name conflicts with reserved name '%s'." % h
    for h in head:
        if h in ("Row", "Variables"):               # the names of the two dimensions of a table
            return "Duplicate dimension and variable name: '%s'." % h
    return ""


def _must_be_design(which: Any, file: str, ids: Any, has_column: bool) -> int:
    """``which`` as the position of a design among those of the file, or ``dce:ngd:design`` (mustBeDesign).

    A whole number from 1 to their number. ids: the values of the column
    Design (None when the file has a script only: then only the form of
    which is checked).
    """
    if isinstance(which, np.ndarray) and which.ndim == 0:
        which = which.item()
    if isinstance(which, (list, tuple, np.ndarray)) and np.size(which) == 1:
        which = np.asarray(which).ravel()[0]        # a list with one number is that number, as in a specification
    if isinstance(which, np.generic):
        which = which.item()
    scalar = _matlab.is_bool(which) or _matlab.is_number(which)
    whole = scalar and math.isfinite(which) and which >= 1 and which == math.floor(which)
    if whole and (ids is None or which <= len(ids)):
        return int(which)
    if _matlab.is_bool(which):
        asked = "true" if which else "false"
    elif scalar:
        asked = _fmt_g(float(which))
    elif isinstance(which, str):
        asked = "the text '%s'" % which
    else:
        asked = "a value of class %s and size %s" % _class_and_size(which)
    if ids is None:
        raise DceError("ngd:design", "%s holds a script and no design. The design to read (the second argument) must be a whole number "
                       "of at least 1; %s was requested.", file, asked)
    if has_column:
        held = "%d design(s), numbered %s%s in its column Design" % (len(ids), ", ".join(_fmt_g(v) for v in ids[:12]),
                                                                       ", ..." if len(ids) > 12 else "")
    else:
        held = "one design (it has no column Design)"
    raise DceError("ngd:design", "%s holds %s. The design to read (the second argument) is its position among them, a whole number from "
                   "1 to %d; %s was requested.", file, held, len(ids), asked)


def _class_and_size(v: Any) -> tuple:
    """What MATLAB would call a value that is no single number or text: its class and ``mat2str(size(v))``."""
    if v is None:
        return "double", "[0 0]"
    if isinstance(v, (list, tuple, np.ndarray)):
        a = np.asarray(v) if not isinstance(v, np.ndarray) else v
        if a.size == 0:
            return "double", "[0 0]"
        kind = "logical" if a.dtype == bool else "cell" if a.dtype == object or a.dtype.kind in "US" else "double"
        shape = (1, a.size) if a.ndim <= 1 else a.shape
        return kind, "[" + " ".join("%d" % n for n in shape) + "]"
    if isinstance(v, dict):
        return "struct", "[1 1]"
    return type(v).__name__, "[1 1]"


def _in_order(col: np.ndarray) -> list:
    """``unique(col, 'stable')``: the distinct values in order of appearance; every NaN is a value of its own."""
    ids: list = []
    for x in col:
        if not any(x == q for q in ids):            # NaN equals nothing, also not itself
            ids.append(x)
    return ids


def _lower(s: str) -> str:
    """Lower case as MATLAB's ``strcmpi`` compares: character by character (a capital I with a dot is an i)."""
    return s.replace("\u0130", "i").lower()


def _scan_numbers(s: str) -> list:
    """MATLAB's ``sscanf(s, '%f')``: the numbers at the start of the text, up to the first thing that is no number.

    Numbers are separated by blanks or follow each other directly ('1-2' is
    1 and -2, '1.2.3' is 1.2 and 0.3). 'inf' and 'nan' are read in any case
    and with a sign. An exponent letter without digits is not read, which
    ends the row after the number ('1e 2' is 1). Hexadecimal numbers are read
    as C writes them ('0x1F', '0x1.8p1'), with MATLAB's two rules: a last
    digit e before a blank or the end is not read ('0x1e 2' is 1, '0x1e;' is
    30), and 0x without digits or p without an exponent is no number at all.
    """
    out: list = []
    i, n = 0, len(s)
    while True:
        while i < n and s[i] in _BLANK:
            i += 1
        if i >= n:
            break
        m = _INF_NAN.match(s, i)
        if m is not None:
            t = m.group(0).lower()
            out.append(math.nan if t.endswith("nan") else (-math.inf if t[0] == "-" else math.inf))
            i = m.end()
            continue
        m = _HEX.match(s, i)
        if m is not None:
            whole, frac = m.group(1), m.group(2)
            end = m.end()
            last = whole if frac is None else frac[1:]      # the digits that end the number
            if last[-1:] in ("e", "E") and (end >= n or s[end] in _BLANK):
                end -= 1
                last = last[:-1]
            if not (last if frac is None else whole + last):
                break                                       # 0x without a digit
            if end < n and s[end] in "pP":
                e = _HEX_EXPONENT.match(s, end)
                if e is None:
                    break                                   # p without an exponent
                end = e.end()
            t = s[i:end]
            try:
                out.append(float.fromhex(t))
            except OverflowError:
                out.append(-math.inf if t[0] == "-" else math.inf)
            i = end
            continue
        m = _DECIMAL.match(s, i)
        if m is None:
            break
        out.append(float(m.group(0)))
        i = m.end()
    return out


def _fileread(file: str) -> str:
    """The text of the file as MATLAB's ``fileread`` returns it, where the bytes decide the encoding.

    UTF-8, and UTF-16 or UTF-32 with a byte order mark. The mark stays in the
    text as character 65279, as in MATLAB. Other files are read with one byte
    per character as windows-1252 (see the module text).
    """
    with open(file, "rb") as f:
        raw = f.read()
    for mark, enc in ((b"\xff\xfe\x00\x00", "utf-32-le"), (b"\x00\x00\xfe\xff", "utf-32-be"), (b"\xff\xfe", "utf-16-le"), (b"\xfe\xff", "utf-16-be")):
        if raw.startswith(mark):
            return raw.decode(enc, errors="replace")
    try:
        return raw.decode("utf-8")
    except UnicodeDecodeError:
        return raw.decode("cp1252", errors="replace")
