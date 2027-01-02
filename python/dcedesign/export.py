"""Write a result to files. Port of dce_export.m (with private/dd_checkfree.m).

    files = export(result, "outputs/design_v1")

writes ``<name>_design.csv``, ``<name>_long.csv``, ``<name>_report.txt``,
``<name>.json`` and ``<name>.xlsx`` with the content that ``dce_export``
writes in MATLAB: the csv files and the report are the same text, the JSON
file has the same structure and number format, the workbook the same sheets
and cells.

Two differences from MATLAB, both on purpose (python/PLAN.md, section 7):

* No ``.mat`` file. Python cannot write a MATLAB result struct, so the
  returned files have no ``mat`` entry and ``files.notes`` says so; asking
  for the format ``mat`` is the error ``dce:export:format``.
* The workbook needs the package ``openpyxl``. Without it the other files are
  written and ``files.notes`` says that the workbook is missing; asking for
  ``xlsx`` by name is then the error ``dce:export:format``.

The shape of the JSON file follows MATLAB's ``jsonencode``: an array with one
number is that number, a struct array with one element (``models`` of a
design with one model, ``sampleSize``) is an object, an empty value is ``[]``
and ``NaN`` or ``Inf`` are ``null``. A reader must accept both shapes.
"""
from __future__ import annotations

import dataclasses
import json
import os
import re
from typing import Any, Optional, Sequence

import numpy as np

from . import _matlab
from ._matlab import is_bool, is_number
from .compile import compile_spec
from .errors import DceError
from .mxlcheck import mxltext
from .report import _fullfile, full_path, saved, sprintf, write_report

FORMATS = ("csv", "xlsx", "json", "mat", "txt")        # the formats of dce_export
_TARGETS = (("csv", "_design.csv"), ("csv", "_long.csv"), ("txt", "_report.txt"), ("mat", ".mat"), ("json", ".json"), ("xlsx", ".xlsx"))
_WHAT = {"design": "Design", "long": "Design in long format", "report": "Report", "mat": "Result struct", "json": "Result in JSON",
         "xlsx": "Results"}
_OPTIONS = ("Formats", "Name", "Overwrite", "Verbose")
_EXISTS = "%s already exists. Choose another Name or folder, or set Overwrite to true."

NO_MAT = ("No .mat file: the Python package cannot write a MATLAB result struct. The .json file holds the result "
          "(without levels, maxProbability, correlations and advice, as in MATLAB).")
NO_XLSX = ("No .xlsx file: the workbook needs the package openpyxl (pip install openpyxl). The .csv, .json and report files "
           "hold the same numbers.")


class ExportedFiles(dict):
    """The full paths of the files written (keys design, long, report, json, xlsx, in this order).

    ``notes`` lists what MATLAB's dce_export writes and this call did not
    (the ``.mat`` file; the workbook without openpyxl), for the caller to pass on.
    """

    def __init__(self, *args: Any, **kwargs: Any) -> None:
        super().__init__(*args, **kwargs)
        self.notes: list = []


def have_openpyxl() -> bool:
    try:
        import openpyxl  # noqa: F401
    except ImportError:
        return False
    return True


def default_formats() -> list:
    """The formats that ``export`` writes when none are named: MATLAB's without ``mat``, and ``xlsx`` only with openpyxl."""
    return [f for f in FORMATS if f != "mat" and (f != "xlsx" or have_openpyxl())]


def check_free(folder: str, stem: str, formats: Sequence[str]) -> None:
    """Error if a file that ``export`` would write exists already (dd_checkfree).

    folder is a full path, stem the file name stem and formats the formats
    asked for. ``export`` calls it before it writes the first file, the
    command line before the search. Raises ``dce:export:exists``.
    """
    for fmt, suffix in _TARGETS:
        if fmt in formats:
            f = _fullfile(folder, stem + suffix)
            if os.path.isfile(f):
                raise DceError("export:exists", _EXISTS, f)


def _target(folder: str, name: str, overwrite: bool) -> str:
    f = _fullfile(folder, name)
    if os.path.isfile(f):
        if not overwrite:
            raise DceError("export:exists", _EXISTS, f)
        os.remove(f)
    return f


# ---------------------------------------------------------------------------- tables
def eval_spec(result: dict) -> dict:
    """The specification of a result, compiled as in ``evaluate`` (level frequencies not enforced)."""
    spec = dict(result["spec"])
    spec["rows"] = result["rows"]
    spec.pop("frequency", None)
    spec["balance"] = "none"
    nb = int(np.max(result["blocks"]))
    if nb > 1:
        spec["blocks"] = nb
    else:
        spec.pop("blocks", None)
    return spec


def long_table(C, result: dict) -> tuple:
    """The design in long format: one row per task and alternative.

    Returns (table, L, names): the table as a dict of columns (Task, Block,
    Alternative, one column per attribute), the attribute values [S * J, nA]
    and the names of the attribute columns. An attribute called Task, Block
    or Alternative gets a number, as in the design table. Fixed levels of
    status-quo alternatives are filled in; NaN where an alternative does not
    have the attribute.
    """
    S = int(result["rows"])
    alts = list(result["alternatives"])
    J = len(alts)
    att = list(C.attrNames)
    D = np.asarray(result["levels"]).astype(np.int64).reshape(S, -1)
    L = np.full((S * J, len(att)), np.nan)
    for j in range(J):
        rows = np.arange(S) * J + j
        for a, name in enumerate(att):
            if C.scenCol[a] >= 0:
                k = int(C.scenCol[a])
                L[rows, a] = np.asarray(C.LV[k], dtype=float)[D[:, k]]
            elif C.colIndex[j, a] >= 0:
                k = int(C.colIndex[j, a])
                L[rows, a] = np.asarray(C.LV[k], dtype=float)[D[:, k]]
            elif alts[j] in C.fixed and name in C.fixed[alts[j]]:
                L[rows, a] = C.fixed[alts[j]][name]
    names = _matlab.make_unique_strings(att, ["Task", "Block", "Alternative"])
    table: dict = {"Task": np.repeat(np.arange(1, S + 1), J),
                   "Block": np.repeat(np.asarray(result["blocks"]).astype(np.int64).ravel(), J),
                   "Alternative": alts * S}
    for a, name in enumerate(names):
        table[name] = L[:, a]
    return table, L, names


def _rows(table: dict) -> int:
    for col in table.values():
        return len(col)
    return 0


def _csv_cell(v: Any, quote: bool = False) -> str:
    """One value as MATLAB's writetable writes it into a text file: 15 significant digits, NaN, Inf, logical values as 1 and 0."""
    if isinstance(v, str):
        return '"' + v.replace('"', '""') + '"' if quote else v
    if is_bool(v):
        return "1" if v else "0"
    x = float(v)
    if np.isnan(x):
        return "NaN"
    if np.isinf(x):
        return "Inf" if x > 0 else "-Inf"
    return "%.15g" % x


def csv_text(table: dict) -> str:
    """A table (dict of columns) as the text of a csv file: a header line and one line per row, each ended by a line feed.

    As writetable does, a column of text is written in double quotes, all of
    it, when one of its values holds a comma, a double quote or a line end.
    (The text of an export is alternative names: never quoted.)
    """
    names = list(table)
    cols = [table[n] for n in names]
    quote = [any(isinstance(v, str) and any(ch in v for ch in ',"\r\n') for v in c) for c in cols]
    lines = [",".join(names)]
    for i in range(_rows(table)):
        lines.append(",".join(_csv_cell(c[i], q) for c, q in zip(cols, quote)))
    return "\n".join(lines) + "\n"


def _write_text(file: str, text: str, newline: Optional[str]) -> None:
    try:
        with open(file, "w", encoding="utf-8", newline=newline) as f:
            f.write(text)
    except OSError as err:
        raise DceError("export:write", "Cannot write %s: %s", file, err.strerror or str(err)) from None


# ---------------------------------------------------------------------------- JSON as MATLAB's jsonencode writes it
def struct_array(items: Sequence[dict]) -> Any:
    """A struct array as jsonencode writes it: ``[]`` when empty, the object itself when it has one element."""
    items = list(items)
    return items[0] if len(items) == 1 else items


def _scalar(v: Any) -> Any:
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (int, np.integer)):
        return int(v)
    return float(v)


def _array(a: Any) -> Any:
    """A numeric or logical array: empty is ``[]``, one element is a scalar, a vector is flat, a matrix is a list of its rows."""
    a = np.asarray(a)
    if a.size == 0:
        return []
    if a.size == 1:
        return _scalar(a.ravel()[0])
    if a.ndim == 2 and 1 in a.shape:
        a = a.ravel()

    def nest(x: np.ndarray) -> list:
        return [_scalar(e) for e in x] if x.ndim == 1 else [nest(e) for e in x]

    return nest(a)


def table_rows(table: Any) -> Any:
    """A table (dict of columns) as ``table2struct`` and then jsonencode give it: one object per row."""
    if not isinstance(table, dict):
        return json_value(table)
    names = list(table)
    return struct_array([{n: json_value(table[n][i]) for n in names} for i in range(_rows(table))])


def json_value(v: Any) -> Any:
    """A value of a result as the JSON value that jsonencode writes for the MATLAB value it stands for.

    None is MATLAB's ``[]``; a numpy array or a list of numbers is a numeric
    array; a list of dicts is a struct array; any other list is a cell array
    (always a list); a dict or a dataclass is a struct.
    """
    if v is None:
        return []
    if isinstance(v, (str, bool, int, float)):
        return v
    if isinstance(v, (np.bool_, np.integer, np.floating)):
        return _scalar(v)
    if isinstance(v, np.ndarray):
        return _array(v)
    if dataclasses.is_dataclass(v) and not isinstance(v, type):
        # a field that MATLAB adds only in some cases is None when it is absent (drawsPerSetByBlock of a panel model)
        return {f.name: json_value(getattr(v, f.name)) for f in dataclasses.fields(v)
                if not (f.name == "drawsPerSetByBlock" and getattr(v, f.name) is None)}
    if isinstance(v, dict):
        return {str(k): json_value(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        if len(v) and all(isinstance(x, dict) for x in v):
            return struct_array([json_value(x) for x in v])
        if len(v) and all(is_number(x) or is_bool(x) for x in v):
            return _array(np.asarray(v))
        return [json_value(x) for x in v]
    return str(v)


def json_view(result: dict) -> dict:
    """What the ``.json`` file holds (jsonView in dce_export.m), as plain JSON values in MATLAB's shape.

    Not the whole result: ``levels``, ``maxProbability``, ``correlations`` and
    ``advice`` are left out, as in MATLAB.
    """
    J: dict = {}
    for key in ("name", "toolbox", "created", "specHash", "seed", "rows", "alternatives", "columns", "criterion", "weights",
                "objective", "meanShare", "utilityBalance", "notes"):
        J[key] = json_value(result[key])
    J["design"] = table_rows(result["design"])
    J["blocks"] = _array(np.asarray(result["blocks"]).ravel())
    J["probabilities"] = json_value(result["probabilities"])
    J["levelCounts"] = _array(np.asarray(result["levelCounts"], dtype=float).T)
    J["checks"] = json_value(result["checks"])
    if "sampleSize" in result:
        J["sampleSize"] = struct_array([json_value(q) for q in (result["sampleSize"] or [])])
    if result.get("mxlCheck") is not None:
        J["mxlCheck"] = {k: (table_rows(x) if k == "coefficients" else json_value(x)) for k, x in result["mxlCheck"].items()}
    J["blocking"] = json_value(result.get("blocking"))
    # the willingness to pay is a table: one object per ratio
    J["models"] = struct_array([{k: (table_rows(x) if k == "wtp" else json_value(x)) for k, x in q.items()} for q in result["models"]])
    s = result.get("search")
    if s is not None and not (isinstance(s, (dict, list)) and len(s) == 0):
        if isinstance(s, dict):                         # the candidate designs are a table: one object per row
            J["search"] = {k: (table_rows(x) if k == "candidates" else json_value(x)) for k, x in s.items()}
        else:
            J["search"] = json_value(s)
    sp = result["spec"]
    if isinstance(sp, dict) and "start" in sp and not isinstance(sp["start"], str):
        sp = {k: x for k, x in sp.items() if k != "start"}
    # the specification is written as MATLAB writes a decoded JSON object (one number alone without brackets, ...)
    J["spec"] = json.loads(_matlab.jsonencode(sp))
    return J


def json_text(v: Any, level: int = 0) -> str:
    """``jsonencode(v, 'PrettyPrint', true)``: two spaces per level, one element per line, numbers in MATLAB's format."""
    pad = "  " * (level + 1)
    if v is None:
        return "null"
    if isinstance(v, str):
        return _matlab.json_string(v)
    if isinstance(v, dict):
        if not v:
            return "{}"
        return "{\n" + ",\n".join(pad + _matlab.json_string(str(k)) + ": " + json_text(x, level + 1) for k, x in v.items()) \
            + "\n" + "  " * level + "}"
    if isinstance(v, (list, tuple)):
        if not v:
            return "[]"
        return "[\n" + ",\n".join(pad + json_text(x, level + 1) for x in v) + "\n" + "  " * level + "]"
    return _matlab.json_number(v)


# ---------------------------------------------------------------------------- the workbook
def _number_of(r: dict, name: str) -> float:
    """A criterion of a model as one number for the workbook (NaN when it is not there)."""
    v = r.get(name)
    return float("nan") if v is None else float(v)


def workbook_sheets(C, result: dict, long: Optional[tuple] = None) -> list:
    """The sheets of the workbook as (name, table) pairs, tables as dicts of columns, in the order of dce_export.

    Design, Long, Labels (when spec.labels is given), Models (an infinite
    D-error is an empty cell, explained in Notes, and so is any other infinite
    number on any sheet), WTP (when a cost coefficient is known), MixedLogitCheck (when the check was made),
    Probabilities, LevelCounts, Notes. NaN and empty text are empty cells in the file.
    """
    table, L, names = long if long is not None else long_table(C, result)
    S = int(result["rows"])
    # a workbook has no Inf (MATLAB's writetable would store 65535, also for -Inf): on every sheet such a cell stays
    # empty, and the sheet Notes says where
    emptied: list = []
    sheets = [("Design", _no_inf(result["design"], "Design", emptied)), ("Long", _no_inf(table, "Long", emptied))]
    if C.labels:
        lab = dict(table)
        for a, att in enumerate(C.attrNames):
            if att in C.labels:
                lv = np.asarray(C.globalLevels[att], dtype=float).ravel()
                txt = []
                for v in L[:, a]:
                    hit = np.flatnonzero(lv == v)
                    txt.append(C.labels[att][int(hit[0])] if hit.size else "")
                lab[names[a]] = txt
        sheets.append(("Labels", _no_inf(lab, "Labels", emptied)))
    M: dict = {k: [] for k in ("Model", "Type", "Parameter", "Prior", "SE_N1", "t_N1", "N_for_t196", "InCriterion", "Derror", "Aerror",
                                "Serror", "Cerror", "SerrorAtPriorMeans", "CerrorAtPriorMeans")}
    for r in result["models"]:
        n = len(r["parameters"])
        M["Model"] += [r["name"]] * n
        M["Type"] += [r["type"]] * n
        M["Parameter"] += list(r["parameters"])
        for key, field in (("Prior", "prior"), ("SE_N1", "se"), ("t_N1", "tRatio"), ("N_for_t196", "Sestimate")):
            M[key] += [float(x) for x in np.asarray(r[field], dtype=float).ravel()]
        M["InCriterion"] += [bool(x) for x in np.asarray(r["inCriterion"]).ravel()]
        M["Derror"] += [float(r["Derror"])] * n
        M["Aerror"] += [float(r["Aerror"])] * n
        for key, name in (("Serror", "Serror"), ("Cerror", "Cerror"), ("SerrorAtPriorMeans", "SerrorFixed"), ("CerrorAtPriorMeans", "CerrorFixed")):
            M[key] += [_number_of(r, name)] * n
    sheets.append(("Models", _no_inf(M, "Models", emptied)))
    Wt: dict = {k: [] for k in ("Model", "CostCoefficient", "Ratio", "Parameter", "Value", "SE_N1", "t_N1", "N_for_t196", "SE_at_Serror", "Weight")}
    for r in result["models"]:
        w = r.get("wtp")
        if w:
            n = len(w["Ratio"])
            Wt["Model"] += [r["name"]] * n
            Wt["CostCoefficient"] += [r["costCoefficient"]] * n
            for key, name in (("Ratio", "Ratio"), ("Parameter", "Parameter"), ("Value", "Value"), ("SE_N1", "SE"), ("t_N1", "tRatio"),
                              ("N_for_t196", "Replications"), ("SE_at_Serror", "SEatSerror"), ("Weight", "Weight")):
                Wt[key] += list(w[name])
    if Wt["Model"]:
        sheets.append(("WTP", _no_inf(Wt, "WTP", emptied)))
    mxlLines: list = []
    if result.get("mxlCheck") is not None:
        sheets.append(("MixedLogitCheck", _no_inf(result["mxlCheck"]["coefficients"], "MixedLogitCheck", emptied)))
        mxlLines = [line.strip() for line in mxltext(result["mxlCheck"])]
    P = np.asarray(result["probabilities"], dtype=float).reshape(S, -1)
    Pt: dict = {"Task": np.arange(1, S + 1), "Block": np.asarray(result["blocks"]).astype(np.int64).ravel()}
    for j, alt in enumerate(result["alternatives"]):
        Pt["P_" + alt] = P[:, j]
    sheets.append(("Probabilities", _no_inf(Pt, "Probabilities", emptied)))
    lc = np.asarray(result["levelCounts"], dtype=float).T
    lc = lc.reshape(len(result["columns"]), -1)
    lcT: dict = {"Column": list(result["columns"])}
    for i in range(lc.shape[1]):
        lcT["Level%d" % (i + 1)] = lc[:, i]
    sheets.append(("LevelCounts", _no_inf(lcT, "LevelCounts", emptied)))
    info = [sprintf("Design %s", result["name"]), result["toolbox"], "Created " + result["created"],
            sprintf("Seed %d, specification hash %s", result["seed"], result["specHash"]),
            sprintf("Objective %.8g", result["objective"])] + list(result["notes"]) + mxlLines
    for r in result["models"]:
        if np.isinf(r["Derror"]) or np.isinf(r["Aerror"]):
            when = "for some of the prior draws" if r["identified"] else "at the prior means"
            info.append(sprintf("Model %s is not identified %s: its D-error and A-error are infinite (empty cells on the sheet Models).",
                                r["name"], when))
    # the criteria of a model that is not identified are explained above; whatever else was infinite is listed
    explained = ["Models." + c for c in ("Derror", "Aerror", "Serror", "Cerror", "SerrorAtPriorMeans", "CerrorAtPriorMeans")]
    emptied = [e for e in emptied if e not in explained]
    if emptied:
        info.append(sprintf("Infinite values are empty cells in this workbook, which cannot hold them (sheet and column: %s).",
                            ", ".join(emptied)))
    sheets.append(("Notes", {"Notes": info}))
    return sheets


def _no_inf(table: dict, sheet: str, where: list) -> dict:
    """Infinite numbers of a table as NaN (an empty cell of the workbook); ``where`` collects the columns that had one, as Sheet.Column (noInf)."""
    out = {}
    for name, col in table.items():
        a = np.asarray(col)
        if a.dtype.kind == "f" and np.isinf(a).any():
            a = a.copy()
            a[np.isinf(a)] = np.nan
            where.append(sheet + "." + name)
            col = a
        out[name] = col
    return out


def sheet_cells(table: dict) -> list:
    """A table as the rows of a sheet: the column names, then the values; None for an empty cell (NaN, empty text)."""
    names = list(table)
    rows = [list(names)]
    for i in range(_rows(table)):
        row = []
        for n in names:
            v = table[n][i]
            if isinstance(v, str):
                row.append(v if v != "" else None)
            elif is_bool(v):
                row.append(bool(v))
            else:
                x = float(v)
                if np.isnan(x):
                    row.append(None)
                elif np.isinf(x):
                    row.append(65535)                   # what MATLAB's writetable stores for Inf
                else:
                    row.append(int(x) if x == int(x) and abs(x) < 2 ** 53 else x)
        rows.append(row)
    return rows


def _write_xlsx(file: str, sheets: list) -> None:
    import openpyxl
    from openpyxl.cell.cell import ILLEGAL_CHARACTERS_RE

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    for name, table in sheets:
        ws = wb.create_sheet(title=name)
        for i, row in enumerate(sheet_cells(table), start=1):
            for j, v in enumerate(row, start=1):
                if v is None:
                    continue
                cell = ws.cell(row=i, column=j)
                if isinstance(v, str):
                    cell.value = ILLEGAL_CHARACTERS_RE.sub("", v)
                    cell.data_type = "s"            # text stays text, also when it starts with "=" (else a formula)
                else:
                    cell.value = v
    try:
        wb.save(file)
    except OSError as err:
        raise DceError("export:write", "Cannot write %s: %s", file, err.strerror or str(err)) from None


# ---------------------------------------------------------------------------- export
def _options(options: dict) -> dict:
    opt: dict = {"Formats": None, "Name": "", "Overwrite": False, "Verbose": True}
    for key, v in options.items():
        low = str(key).lower()
        hit = [n for n in _OPTIONS if n.lower() == low] or [n for n in _OPTIONS if low and n.lower().startswith(low)]
        if len(hit) != 1:
            raise DceError("options:unknown", "Unknown option '%s'. Options: %s.", key, ", ".join(_OPTIONS))
        opt[hit[0]] = v
    return opt


def export(result: dict, folder: Any = ".", **options: Any) -> dict:
    """Write a design and its evaluation to files (dce_export).

    files = export(result, folder) writes, into folder (created if needed):
      <name>_design.csv   one row per choice task: Task, Block, and one column
                          per attribute of each alternative, in level values
      <name>_long.csv     one row per task and alternative: Task, Block,
                          Alternative, one column per attribute (fixed levels
                          of status-quo alternatives filled in; NaN, in the
                          workbook an empty cell, where an alternative does
                          not have the attribute)
      <name>.xlsx         sheets Design, Long, Labels (when spec.labels is
                          given), Models (an infinite D-error is an empty cell,
                          explained in Notes), WTP (when a cost coefficient is
                          known), MixedLogitCheck (result['mxlCheck'], when
                          it was made), Probabilities, LevelCounts, Notes;
                          needs the package openpyxl
      <name>.json         everything in machine-readable form, including the
                          specification, so that the design can be reproduced
      <name>_report.txt   the text of ``report``
    <name> is result['name'] with characters other than letters, digits, - and
    _ replaced. MATLAB's ``<name>.mat`` is not written (see the module text).

    files is a dict with the full paths of the files written (keys design,
    long, report, json, xlsx, as far as the formats were asked for);
    ``files.notes`` lists what was left out. A folder given relative to the
    current folder is completed with it. Unless Verbose is false, one line is
    printed for each file, the last one for the workbook:
        Design saved to: <folder>/<name>_design.csv
        Design in long format saved to: <folder>/<name>_long.csv
        Report saved to: <folder>/<name>_report.txt
        Result in JSON saved to: <folder>/<name>.json
        Results saved to: <folder>/<name>.xlsx
    preceded by one line ``Note: ...`` for each entry of ``files.notes``.

    Options (keywords, names without regard to case):
      Formats    list out of 'csv', 'xlsx', 'json', 'txt' (default all)
      Name       file name stem (default from result['name'])
      Overwrite  False (default): an existing file raises an error
      Verbose    True (default): print where each file was saved

    Raises ``dce:export:exists``, ``dce:export:format``, ``dce:export:file``,
    ``dce:export:write``, ``dce:options:value``, ``dce:options:unknown``.
    """
    opt = _options(options)
    overwrite = opt["Overwrite"]
    if not (is_bool(overwrite) or is_number(overwrite)):
        raise DceError("options:value", "Option Overwrite must be true or false.")
    overwrite = bool(overwrite)
    files = ExportedFiles()
    given = opt["Formats"]
    if given is None:
        fmt = default_formats()
        files.notes.append(NO_MAT)
        if "xlsx" not in fmt:
            files.notes.append(NO_XLSX)
    else:
        fmt = [str(f).lower() for f in ([given] if isinstance(given, str) else list(given))]
        unknown = sorted(set(fmt) - set(FORMATS))
        if unknown:
            raise DceError("export:format", "Unknown format '%s'. Formats are csv, xlsx, json, mat and txt.", "', '".join(unknown))
        if "mat" in fmt:
            raise DceError("export:format", "Format 'mat' is not available in the Python package: it cannot write a MATLAB result "
                           "struct. Leave it out; the .json file holds the result.")
        if "xlsx" in fmt and not have_openpyxl():
            raise DceError("export:format", "Format 'xlsx' needs the package openpyxl (pip install openpyxl). Install it or leave "
                           "the format out; the .csv and .json files hold the same numbers.")
    stem = "" if opt["Name"] is None else str(opt["Name"])
    if stem == "":
        stem = re.sub(r"[^A-Za-z0-9_\-]", "_", result["name"])
    folder = full_path(folder)
    if not os.path.isdir(folder):
        try:
            os.makedirs(folder)
        except OSError as err:
            raise DceError("export:write", "Cannot write %s: %s", folder, err.strerror or str(err)) from None
    if not overwrite:
        check_free(folder, stem, fmt)
    blocks = np.asarray(result["blocks"]).astype(np.int64).ravel()
    C = compile_spec(eval_spec(result), True, np.bincount(blocks)[1:])
    long = long_table(C, result)

    if "csv" in fmt:
        # MATLAB's writetable ends the lines with CR LF on Windows (seen in its files); text mode writes the line end of the system
        files["design"] = _target(folder, stem + "_design.csv", overwrite)
        _write_text(files["design"], csv_text(result["design"]), None)
        files["long"] = _target(folder, stem + "_long.csv", overwrite)
        _write_text(files["long"], csv_text(long[0]), None)
    if "txt" in fmt:
        files["report"] = _target(folder, stem + "_report.txt", overwrite)
        write_report(result, files["report"])
    if "json" in fmt:
        files["json"] = _target(folder, stem + ".json", overwrite)
        _write_text(files["json"], json_text(json_view(result)), "\n")
    if "xlsx" in fmt:
        files["xlsx"] = _target(folder, stem + ".xlsx", overwrite)
        _write_xlsx(files["xlsx"], workbook_sheets(C, result, long))
    verbose = opt["Verbose"]
    if not ((is_bool(verbose) and not verbose) or (is_number(verbose) and verbose == 0)):
        for note in files.notes:
            print("Note: " + note)
        for key, path in files.items():
            saved(_WHAT[key], path)
    return files
