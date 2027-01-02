"""The estimates of a pilot: reading them, and matching them to the coefficients of a model.

Port of the local functions of dce_update.m that do this (readEstimates,
fromStruct, fromTable, fromDCE, readMap, modelIndices, matchNames). Used by
``update``. Values are those of a decoded JSON file (dict, list, number, text,
None), numpy arrays, or what ``_load_mat`` makes of a .mat file: a struct is a
dict, a struct array a list of dicts, a cell array a 2-D array of objects, a
number or logical array a 2-D array.
"""
from __future__ import annotations

import csv
import json
import math
import os
import re
import warnings
from dataclasses import dataclass
from typing import Any, Optional, Sequence

import numpy as np

from ._matlab import is_bool, is_number
from .errors import DceError

_BAD = "update:estimates"
_KNOWN = ("names", "estimates", "se", "covariance", "coefficients", "map", "model", "source", "respondents", "notes")
_MAP_FORM = ("Map must be a cell array with the rows {coefficient, estimate} or {coefficient, estimate, scale}, or a list of "
             "structs (JSON objects) with the fields coefficient, estimate and scale.")


@dataclass
class Estimates:
    """Names, values, standard errors and covariance matrix of the estimates (MATLAB: E)."""

    names: list
    b: Any = None                           # [n]
    se: Any = None                          # [n], NaN where there is none; None without standard errors
    V: Any = None                           # [n, n] or None
    map: Any = None
    model: Any = None
    source: str = ""
    respondents: Any = None
    # for a result of the package DCE only: which estimates are the mean or the standard deviation of the logarithm of
    # a lognormal coefficient, and which are standard deviations
    logScale: Optional[np.ndarray] = None
    isSpread: Optional[np.ndarray] = None
    fromJson: bool = False                  # read from a JSON file, in which a list of lists is no map


# ============================================================================= values
def no_value(v: Any) -> bool:
    """MATLAB's ``isempty``: None, '' and what has no elements; a struct never is."""
    if isinstance(v, np.ndarray):
        return v.size == 0
    return v is None or (isinstance(v, (str, list, tuple)) and len(v) == 0)


def _numeric(v: Any) -> Optional[np.ndarray]:
    """The value as the numeric array (at least 2-D) that MATLAB has for it; None when ``isnumeric`` is false there.

    A list of numbers is a column (as jsondecode reads it), a list of lists
    of equal length a matrix by rows, null among numbers NaN; true and false
    are not numbers.
    """
    if is_number(v):
        return np.asarray([[float(v)]])
    if isinstance(v, np.ndarray):
        if v.dtype.kind not in "iuf":
            return None
        v = v.astype(float)
        return v.reshape(-1, 1) if v.ndim < 2 else v
    if v is None:
        return np.zeros((0, 0))
    if isinstance(v, (list, tuple)):
        if len(v) == 0:
            return np.zeros((0, 0))
        if all(is_number(x) or x is None for x in v):
            return np.asarray([[math.nan if x is None else float(x)] for x in v])
        if all(isinstance(x, (list, tuple, np.ndarray)) for x in v):
            rows = [_numeric(x) for x in v]
            if all(r is not None and r.size > 0 and r.shape[1] == 1 and r.shape[0] == rows[0].shape[0] for r in rows):
                return np.concatenate([r.T for r in rows])
    return None


def _flat(a: np.ndarray) -> np.ndarray:
    return a.ravel(order="F")


def _one_number(v: Any) -> Optional[float]:
    """A numeric scalar, or None."""
    a = _numeric(v)
    return float(a.ravel()[0]) if a is not None and a.size == 1 else None


def _cells(v: Any) -> Optional[list]:
    """The elements of a cell array in MATLAB's order (a list, or an array of objects); None for anything else."""
    if isinstance(v, np.ndarray) and v.dtype == object:
        return list(_flat(v))
    return list(v) if isinstance(v, (list, tuple)) else None


def _structs(v: Any) -> Any:
    """A list with one dict as that dict (a struct array with one element)."""
    return v[0] if isinstance(v, (list, tuple)) and len(v) == 1 and isinstance(v[0], dict) else v


def _text_of(v: Any, what: str) -> str:
    if not isinstance(v, str):
        raise DceError(_BAD, "The %s must be text.", what)
    return v


def _number_of(v: Any, what: str) -> float:
    x = _one_number(v)
    if x is None:
        raise DceError(_BAD, "The %s must be one number.", what)
    return x


# ============================================================================= the forms of the estimates
def read_estimates(given: Any, field: str = "") -> Estimates:
    """Names, values, standard errors and covariance matrix from any of the accepted forms (readEstimates)."""
    E = Estimates(names=[])
    table = None
    if isinstance(given, (str, os.PathLike)):
        file = os.fspath(given)
        if not os.path.isfile(file):
            raise DceError(_BAD, "File with the estimates not found: %s", file)
        E.source = os.path.basename(file)
        ext = os.path.splitext(file)[1]
        if ext.lower() == ".json":
            try:
                with open(file, "r", encoding="utf-8-sig") as f:
                    given = json.load(f)
            except (ValueError, OSError) as err:
                raise DceError(_BAD, "Cannot read %s as JSON (%s).", file, str(err)) from None
            E.fromJson = True
        elif ext.lower() == ".mat":
            S = _load_mat(file)
            if "Results" in S:
                given = S["Results"]
            elif len(S) == 1:
                given = next(iter(S.values()))
            else:
                raise DceError(_BAD, "%s holds several variables (%s); save the result of the estimation as Results, or pass the struct itself.",
                               file, ", ".join(S))
            _readable(given, file)
        elif ext.lower() in (".csv", ".xlsx", ".txt"):
            table = _read_table(file)
        elif ext.lower() == ".xls":
            raise DceError(_BAD, "The Python package cannot read the old Excel format of %s. Save the table as .xlsx or .csv.", file)
        else:
            raise DceError(_BAD, "Unknown type of file with estimates '%s'. Use .json, .csv, .xlsx or .mat.", ext)
    elif hasattr(given, "columns") and hasattr(given, "to_dict"):           # a pandas DataFrame
        table = {str(c): list(given[c]) for c in given.columns}
    given = _structs(given)
    if table is not None:
        _from_table(table, E)
    elif isinstance(given, dict) and (_is_dce(given) or any(_is_dce(_structs(v)) for v in given.values())):
        _from_dce(given, field, E)
    elif isinstance(given, dict) or (isinstance(given, (list, tuple)) and len(given) > 0 and all(isinstance(x, dict) and list(x) == list(given[0]) for x in given)):
        _from_struct(given, E)
    else:
        raise DceError(_BAD, "The estimates must be a struct, a table or a file (.json, .csv, .xlsx, .mat); see the help of dce_update.")
    _check(E)
    return E


def _check(E: Estimates) -> None:
    """The checks that hold for every form (the end of readEstimates); changes E to its final types."""
    E.names = [s.strip(" \t\n\v\f\r\x00") for s in E.names]
    n = len(E.names)
    b = _flat(_numeric(E.b))
    if n == 0:
        raise DceError(_BAD, "The estimates are empty.")
    if b.size != n or not np.all(np.isfinite(b)):
        raise DceError(_BAD, "The estimates must hold one finite number for each of the %d names (%d given).", n, b.size)
    E.b = b
    if len(set(E.names)) < n:
        raise DceError(_BAD, "The estimates list %s more than once.", ", ".join(sorted({s for s in E.names if E.names.count(s) > 1})))
    if not no_value(E.se):
        se = _flat(_numeric(E.se))
        if se.size != n or np.any(se < 0) or np.any(np.isinf(se)):
            raise DceError(_BAD, "The standard errors must be one non-negative number for each of the %d estimates (NaN where there is none).", n)
        E.se = se
    else:
        E.se = None
    if no_value(E.V):
        E.V = None
        return
    V = _numeric(E.V)
    if V is None or V.shape != (n, n) or not np.all(np.isfinite(V)):
        raise DceError(_BAD, "The covariance matrix of the estimates must be a %d-by-%d matrix of finite numbers, rows and columns in the "
                       "order of the names. For estimates without a variance give the standard errors (se) instead.", n, n)
    s = np.sqrt(np.maximum(np.diag(V), 0))
    if np.any(np.diag(V) < 0) or np.any(np.abs(V - V.T) > 1e-8 * np.outer(s, s)):
        raise DceError(_BAD, "The covariance matrix of the estimates is not symmetric with a non-negative diagonal. Check that all of it was copied.")
    lone = np.flatnonzero((s == 0) & np.any(V != 0, axis=1))
    if lone.size:
        # looked at before the estimates without a variance are set aside: afterwards the matrix that is left can be valid
        raise DceError(_BAD, "The covariance matrix of the estimates cannot be one: %s has the variance 0 and a covariance with another "
                       "estimate that is not 0. An estimate without a variance has a row and a column of zeros. Check that all of the matrix was copied, "
                       "in the order of the names.", E.names[lone[0]])
    if E.se is not None:
        with np.errstate(invalid="ignore"):
            off = np.flatnonzero((np.abs(E.se - s) > 0.01 * s + 1e-12) & np.isfinite(E.se))
        if off.size:
            k = off[0]
            raise DceError(_BAD, "The standard errors and the covariance matrix of the estimates disagree (%s: se %.6g, square root of its "
                           "variance %.6g). Give one of the two, or check the order of the rows.", E.names[k], E.se[k], s[k])
    E.V = (V + V.T) / 2
    E.se = s


def _from_struct(given: Any, E: Estimates) -> None:
    """{names, estimates, se | covariance}, or coefficients: a list of {name, estimate, se} (fromStruct)."""
    if isinstance(given, (list, tuple)):
        if not all("name" in x and "estimate" in x for x in given):
            raise DceError(_BAD, "The estimates must be one struct (or JSON object) with the fields names and estimates.")
        given = {"coefficients": list(given)}           # a bare list of objects
    extra = sorted(set(given) - set(_KNOWN))
    if extra:
        raise DceError(_BAD, "The estimates have an unknown field '%s'. Known fields: %s.", extra[0], ", ".join(_KNOWN))
    if not no_value(given.get("coefficients")):
        if any(k in given for k in ("names", "estimates", "se")):
            raise DceError(_BAD, "Give the estimates either as names, estimates and se, or as the list coefficients, not both.")
        c = given["coefficients"]
        c = [c] if isinstance(c, dict) else _cells(c)
        c = None if c is None else [_structs(x) for x in c]
        if c is None or not all(isinstance(x, dict) and "name" in x and "estimate" in x for x in c):
            raise DceError(_BAD, "coefficients must be a list of objects with the fields name and estimate (and se).")
        b, se = [], []
        for x in c:
            bad = sorted(set(x) - {"name", "estimate", "se"})
            if bad:
                raise DceError(_BAD, "An entry of coefficients has an unknown field '%s'. Known fields: name, estimate, se.", bad[0])
            E.names.append(_text_of(x["name"], "name in coefficients"))
            b.append(_number_of(x["estimate"], "estimate of %s" % E.names[-1]))
            se.append(math.nan if no_value(x.get("se")) else _number_of(x["se"], "se of %s" % E.names[-1]))
        E.b = np.asarray(b)
        if np.any(np.isfinite(se)):
            E.se = np.asarray(se)
    else:
        if "names" not in given or "estimates" not in given:
            raise DceError(_BAD, "The estimates need the fields names and estimates (and se or covariance); fields given: %s.", ", ".join(given))
        nm = given["names"]
        nm = [nm] if isinstance(nm, str) else _cells(nm)
        if not nm or not all(isinstance(x, str) for x in nm):
            raise DceError(_BAD, "names must be a list of text values, one for each estimate.")
        E.names = nm
        E.b = _numeric(given["estimates"])
        if E.b is None:
            raise DceError(_BAD, "estimates must be numbers, one for each name.")
        if not no_value(given.get("se")):
            E.se = _numeric(given["se"])
            if E.se is None:
                raise DceError(_BAD, "se must be numbers, one for each name.")
    if not no_value(given.get("covariance")):
        E.V = _numeric(given["covariance"])
        if E.V is None:
            raise DceError(_BAD, "covariance must be a square matrix of numbers (in JSON a list of rows of equal length).")
    E.map = given.get("map")
    E.model = given.get("model")
    E.respondents = given.get("respondents")
    if not no_value(given.get("source")):
        E.source = _text_of(given["source"], "source")


# ---------------------------------------------------------------------------- tables
def _read_table(file: str) -> dict:
    """A table with text and numbers (dict of columns, lists) from a .csv, .txt or .xlsx file.

    A column is numbers when every cell is a number or empty (NaN); otherwise it is text.
    """
    if file.lower().endswith(".xlsx"):
        try:
            import openpyxl
        except ImportError:
            raise DceError(_BAD, "Reading %s needs the package openpyxl (pip install openpyxl), or save the table as .csv.", file) from None
        ws = openpyxl.load_workbook(file, read_only=True, data_only=True).worksheets[0]
        rows = [list(r) for r in ws.iter_rows(values_only=True)]
    else:
        with open(file, "r", encoding="utf-8-sig", newline="") as f:
            text = f.read()
        head = text.splitlines()[0] if text.strip() else ""
        delim = max(",;\t", key=head.count)
        if head.count(delim):
            rows = [[c.strip() for c in r] for r in csv.reader(text.splitlines(), delimiter=delim)]
        else:                                           # columns separated by spaces
            rows = [re.split(r"\s+", line.strip()) for line in text.splitlines()]
    rows = [r for r in rows if any(c is not None and str(c).strip() != "" for c in r)]
    out: dict = {}
    for i, h in enumerate(rows[0] if rows else []):
        name = "Var%d" % (i + 1) if h is None or str(h).strip() == "" else str(h).strip()
        cells = [r[i] if i < len(r) else None for r in rows[1:]]
        try:
            col: list = [math.nan if c is None or c == "" else float(c) for c in cells]
            if any(is_bool(c) for c in cells):
                raise ValueError
        except (TypeError, ValueError):
            col = ["" if c is None else str(c) for c in cells]
        while name in out:
            name += "_"
        out[name] = col
    return out


def _from_table(T: dict, E: Estimates) -> None:
    """A column of names, one of estimates and, if there is one, a column of standard errors (fromTable)."""
    vn = [re.sub(r"[^A-Za-z]", "", c).lower() for c in T]
    cols = list(T.values())

    def find(words: Sequence[str]) -> Optional[list]:
        return next((c for v, c in zip(vn, cols) if v in words), None)

    nm = find(("name", "names", "parameter", "parameters", "coefficient", "coefficients", "variable", "var"))
    b = find(("estimate", "estimates", "coef", "coeff", "value", "b", "beta"))
    se = find(("se", "stderr", "sterr", "std", "standarderror", "standarderrors"))
    if nm is None or b is None:
        raise DceError(_BAD, "A table of estimates needs a column of names (name, parameter or coefficient) and a column of values (estimate, "
                       "coef or value), and may have one of standard errors (se); its columns are %s.", ", ".join(T))
    if not all(isinstance(x, str) for x in nm):
        raise DceError(_BAD, "The column of names in the table of estimates must be text.")
    if not all(is_number(x) for x in b) or not (se is None or all(is_number(x) for x in se)):
        raise DceError(_BAD, "The estimates and standard errors in the table must be numbers.")
    E.names = list(nm)
    E.b = np.asarray(b, dtype=float)
    E.se = None if se is None else np.asarray(se, dtype=float)


# ---------------------------------------------------------------------------- .mat files, and results of the package DCE
class _Unreadable:
    """A MATLAB object in a .mat file (a table, a string, a function, ...) that Python cannot read."""


def _load_mat(file: str) -> dict:
    """The variables of a .mat file as plain values (see the module text)."""
    from scipy.io import loadmat
    from scipy.io.matlab import MatlabFunction, MatlabOpaque, mat_struct

    def plain(v: Any) -> Any:
        if isinstance(v, (MatlabFunction, MatlabOpaque)):
            return _Unreadable()
        if isinstance(v, mat_struct):
            return {k: plain(getattr(v, k)) for k in v._fieldnames}
        if not isinstance(v, np.ndarray):
            return v
        if v.dtype.names:
            return _Unreadable()
        if v.dtype.kind in "US":
            rows = [str(x) for x in v.ravel()]
            return "" if not rows else (rows[0] if len(rows) == 1 else rows)
        if v.dtype == object:
            flat = list(v.ravel(order="F"))
            if flat and all(isinstance(x, mat_struct) for x in flat):
                s = [plain(x) for x in flat]                # a struct (array); a cell array of structs reads as the same list
                return s[0] if len(s) == 1 else s
            out = np.empty(len(flat), dtype=object)
            for i, x in enumerate(flat):
                out[i] = plain(x)
            return out.reshape(v.shape, order="F")
        return v

    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            S = loadmat(file, struct_as_record=False, squeeze_me=False, chars_as_strings=True, mat_dtype=True)
            return {k: plain(v) for k, v in S.items() if not k.startswith("__")}
    except NotImplementedError:
        raise DceError(_BAD, "%s was saved in the format of MATLAB 7.3 (HDF5), which the Python package cannot read. Save it in MATLAB with "
                       "save(file, 'Results', '-v7'), or pass names, estimates and covariance in a .json file.", file) from None
    except Exception as err:
        raise DceError(_BAD, "Cannot read %s as a .mat file (%s). Save the results in MATLAB with save(file, 'Results', '-v7'), or pass names, "
                       "estimates and covariance in a .json file.", file, str(err)) from None


def _readable(v: Any, file: str) -> None:
    if isinstance(v, _Unreadable):
        raise DceError(_BAD, "The variable in %s is a MATLAB object (a table, for example), which the Python package cannot read. Save the estimates "
                       "as a struct, a .csv or a .json file.", file)


def _is_dce(s: Any) -> bool:
    return isinstance(s, dict) and "bhat" in s and "EstimOpt" in s


def _is_false(v: Any) -> bool:
    """MATLAB's ``isequal(v, false)``."""
    if is_bool(v) or is_number(v):
        return not v
    return isinstance(v, np.ndarray) and v.size == 1 and v.dtype.kind in "biuf" and not v.ravel()[0]


def _from_dce(R: dict, field: str, E: Estimates) -> None:
    """A result of the estimation package DCE (github.com/czaj/DCE) (fromDCE).

    The first NVarA entries of bhat are the coefficients of the columns of
    Xa, named by EstimOpt.NamesA, and ihess is their covariance matrix. In MXL
    with uncorrelated coefficients (MXL_d) the next NVarA are the standard
    deviations.
    """
    def refuse(text: str, *args: Any) -> None:
        raise DceError("update:results", text, *args)

    if not _is_dce(R):
        cand = [f for f, v in R.items() if _is_dce(_structs(v)) and f != "MNL0"]
        if field:
            if field not in R or not _is_dce(_structs(R[field])):
                refuse("The results have no model '%s'. Models: %s.", field, ", ".join(cand))
        elif len(cand) == 1:
            field = cand[0]
        elif "MNL" in cand:
            field = "MNL"
        else:
            refuse("The results hold several models (%s). Name one with 'Field'.", ", ".join(cand))
        R = _structs(R[field])
        E.source = "%s (%s)" % (E.source or "results of the package DCE", field)
    elif not E.source:
        E.source = "a result of the package DCE"
    O = _structs(R["EstimOpt"])
    O = O if isinstance(O, dict) else {}

    def some(f: str) -> bool:
        """The option is there and not zero."""
        v = O.get(f)
        if no_value(v):
            return False
        if isinstance(v, _Unreadable):
            refuse("EstimOpt.%s of the result is a MATLAB object that the Python package cannot read. Pass names, estimates and covariance matrix "
                   "in a .json file.", f)
        if is_bool(v):
            return bool(v)
        a = np.asarray(v) if isinstance(v, np.ndarray) and v.dtype.kind in "biuf" else _numeric(v)
        return True if a is None else bool(np.any(a != 0))

    if some("WTP_space"):
        refuse("The model was estimated in WTP space: its coefficients are willingness to pay, not utilities, and cannot be priors "
               "of a utility function. Estimate the pilot model in preference space, or convert the estimates and their covariance matrix yourself "
               "(coefficient = WTP x cost coefficient, delta method) and pass them as a struct.")
    for f, what in (("NVarM", "covariates of the means (Xm)"), ("NVarS", "covariates of scale (Xs)"), ("NVarNLT", "transformed attributes (NLTVariables)"),
                    ("Spike", "probability masses (Spike)"), ("ExpB", "exponentiated parameters (ExpB)")):
        if some(f):
            refuse("The model has %s; its coefficients are then not those of the utility functions of a design specification. "
                   "Pass the estimates that are (names, estimates and covariance matrix) as a struct.", what)
    if "NVarA" not in O or "ihess" not in R:
        refuse("The results have no EstimOpt.NVarA or no ihess; they do not look like a model of the package DCE.")
    # An estimation that failed must not become priors, least of all fixed ones that look certain. The package says so
    # in its diagnostics (versions that write them), and a failed Hessian leaves no standard error at all.
    as_struct = "If these estimates are to be used all the same, pass names, estimates and standard errors as a struct."
    dg = _structs(R.get("diagnostics"))
    dg = dg if isinstance(dg, dict) else {}
    hd = _structs(R.get("HessDiagnostics"))
    if "Identified" in dg and _is_false(dg["Identified"]):
        refuse("The package DCE reports that this model is not identified by the data (Results.diagnostics.Identified is false), "
               "so its estimates are no basis for priors. Simplify the model or collect more data. %s", as_struct)
    if isinstance(hd, dict) and "ValidInference" in hd and _is_false(hd["ValidInference"]):
        refuse("The package DCE reports that this model has no valid standard errors (Results.HessDiagnostics.ValidInference is "
               "false: the Hessian at the estimates cannot be inverted to a covariance matrix). Check the estimation before it becomes priors. %s", as_struct)
    step = _one_number(dg.get("MaxNewtonStepSE"))
    if step is not None and step > 0.1:
        refuse("The estimation did not converge: a Newton step at the estimates is %s standard errors long "
               "(Results.diagnostics.MaxNewtonStepSE; the package DCE warns above 0.1). Estimate the model again, starting from these values. %s",
               "Inf" if math.isinf(step) else "%.3g" % step, as_struct)
    if some("RobustStd"):
        refuse("The model was estimated with RobustStd = 1, so ihess holds the robust (sandwich) covariance matrix and not the "
               "inverse of the Hessian. The priors take the covariance of the estimates from the inverse of the observed Hessian: estimate the model "
               "with EstimOpt.RobustStd = 0. If the robust covariance is what the prior should have, pass names, estimates and that covariance "
               "matrix as a struct.")
    # what follows is read as numbers: an object in its place would pass for something else
    nA, b = _one_number(O["NVarA"]), _numeric(R["bhat"])
    if nA is None or b is None or nA != round(nA):
        refuse("The results have no EstimOpt.NVarA or no bhat that the Python package can read as numbers.")
    nA, b = int(nA), _flat(b)
    V = _numeric(R["ihess"])
    nm = _cells(O.get("NamesA"))
    if nm is not None and len(nm) == nA:
        if not all(isinstance(x, str) or _one_number(x) is not None for x in nm):
            refuse("The Python package cannot read the names of the attributes in EstimOpt.NamesA (they must be text, not MATLAB string objects). "
                   "Save them with EstimOpt.NamesA = cellstr(EstimOpt.NamesA), or pass names, estimates and covariance matrix in a .json file.")
        names = [x.strip(" \t\n\v\f\r\x00") if isinstance(x, str) else "%.5g" % _one_number(x) for x in nm]
    else:
        names = ["x%d" % (i + 1) for i in range(nA)]            # no names: the columns of Xa in their order
    dist = _numeric(O.get("Dist")) if "Dist" in O else None
    dist = np.zeros(0) if dist is None else _flat(dist)
    take = np.arange(nA)
    if b.size == nA:
        pass
    elif b.size == 2 * nA and _is_false(O.get("FullCov")) and dist.size == nA and np.all(np.isin(dist, (-1, 0, 1))):
        rnd = np.flatnonzero(dist >= 0)
        take = np.concatenate([take, nA + rnd])
        names = names + ["sd(%s)" % names[i] for i in rnd]
    else:
        refuse("Only two models of the package DCE can be read directly: MNL, and MXL with uncorrelated coefficients (FullCov = 0) "
               "that are fixed, normal or lognormal. This result has %d parameters for %d attributes. With correlated coefficients the parameters "
               "are a Cholesky factor: pass the means, the standard deviations and their covariance matrix as a struct.", b.size, nA)
    E.names = names
    E.b = b[take]
    E.isSpread = take >= nA
    E.logScale = np.zeros(take.size, dtype=bool)
    if b.size == 2 * nA:
        E.logScale = dist[take % nA] == 1                       # mean and standard deviation of the logarithm
    std = _numeric(R["std"]) if "std" in R else None
    std = np.zeros(0) if std is None else _flat(std)
    if V is not None and V.shape == (b.size, b.size) and np.all(np.isfinite(V[np.ix_(take, take)])):
        E.V = V[np.ix_(take, take)]
    elif std.size == b.size and np.any(np.isfinite(std[take]) & (std[take] > 0)):
        E.se = std[take]                                        # some parameters have no standard error (NaN): they get fixed priors
    else:
        refuse("The result has no standard error for any of its coefficients (ihess and std are missing or not finite), as after "
               "an estimation whose Hessian could not be inverted. Check the estimation before it becomes priors. %s", as_struct)
    np_ = _one_number(O.get("NP"))
    if np_ is not None:
        E.respondents = np_


# ============================================================================= map, models, names
def read_map(given: Any, from_json: bool = False) -> list:
    """The map as a list of dicts with coefficient, estimate and scale (readMap).

    Rows (coefficient, estimate[, scale]), one such row, dicts, or the name
    of a .json file with a list of objects. In JSON only objects are a map.
    """
    def bad(text: str, *args: Any) -> None:
        raise DceError("update:map", text, *args)

    if no_value(given):
        return []
    if isinstance(given, (str, os.PathLike)):
        file = os.fspath(given)
        if not os.path.isfile(file):
            bad("Map file not found: %s", file)
        try:
            with open(file, "r", encoding="utf-8-sig") as f:
                given = json.load(f)
        except (ValueError, OSError) as err:
            bad("Cannot read %s as JSON (%s).", file, str(err))
        from_json = True
    if isinstance(given, np.ndarray) and given.dtype == object:
        given = [_structs(x) for x in _flat(given)] if all(isinstance(_structs(x), dict) for x in given.ravel()) else [list(r) for r in np.atleast_2d(given)]
    if isinstance(given, dict):
        rows = [given]
    elif isinstance(given, (list, tuple)) and all(isinstance(r, dict) for r in given):
        rows = list(given)
    else:
        rows = []
        cells = list(given) if isinstance(given, (list, tuple)) else []
        if len(cells) in (2, 3) and isinstance(cells[0], str) and isinstance(cells[1], str):
            cells = [cells]                                     # one row
        if from_json or not cells or not all(isinstance(r, (list, tuple, np.ndarray)) and len(r) == len(cells[0]) and len(r) in (2, 3)
                                             and isinstance(r[0], str) and isinstance(r[1], str) for r in cells):
            bad(_MAP_FORM)
        for r in cells:
            rows.append({"coefficient": r[0], "estimate": r[1], "scale": r[2] if len(r) == 3 else None})
    out = []
    for r in rows:
        if "coefficient" not in r or "estimate" not in r or set(r) - {"coefficient", "estimate", "scale"}:
            bad("An entry of Map needs the fields coefficient and estimate, and may have scale.")
        s = 1.0 if no_value(r.get("scale")) else _one_number(r["scale"])
        if s is None or not math.isfinite(s) or s == 0:
            bad("Map: the scale of %s must be a number other than zero.", r["coefficient"])
        if not isinstance(r["coefficient"], str) or not isinstance(r["estimate"], str):
            bad("Map: coefficient and estimate must be names (text).")
        out.append({"coefficient": r["coefficient"].strip(), "estimate": r["estimate"].strip(), "scale": s})
    if len({r["coefficient"] for r in out}) < len(out):
        bad("Map names a coefficient twice.")
    return out


def model_indices(C, which: Any) -> list:
    """The models (0-based) that ``which`` names: a name, a number (1 for the first) or a list of them (modelIndices)."""
    if isinstance(which, str) or is_number(which):
        which = [which]
    elif isinstance(which, (list, tuple, np.ndarray)):
        which = list(which) if not isinstance(which, np.ndarray) else list(_flat(which))
    else:
        raise DceError("update:model", "Option Model must be the name or the number of a model, or a list of them.")
    names = [Mm.name for Mm in C.model]
    out: list = []
    for w in which:
        if isinstance(w, str):
            hit = [i for i, n in enumerate(names) if n == w]
            if len(hit) > 1:
                raise DceError("update:model", "The specification has %d models called '%s' (models %s). Give Model the number of the one that is meant.",
                               len(hit), w, ", ".join("%d" % (i + 1) for i in hit))
            if not hit:
                raise DceError("update:model", "Model '%s' is not in the specification (%s).", w, ", ".join(names))
            m = hit[0]
        else:
            x = _one_number(w)
            if x is None or not (1 <= x <= C.M) or x != round(x):
                raise DceError("update:model", "Option Model must be the name or the number (1 to %d) of a model.", C.M)
            m = int(x) - 1
        if m not in out:
            out.append(m)
    return out


def _plain_name(s: str) -> str:
    return re.sub(r"[\s_\[\]()]", "", s).lower()


def match_names(Mm, names: Sequence[str], mp: Sequence[dict]) -> tuple:
    """Which estimate every parameter of a model takes (matchNames): (src [Pt], -1 = none; scale [Pt]; used [map rows])."""
    T = list(Mm.thNames)
    src = np.full(Mm.Pt, -1, dtype=int)
    scl = np.ones(Mm.Pt)
    used = np.zeros(len(mp), dtype=bool)
    names = list(names)
    for i, r in enumerate(mp):
        if r["coefficient"] not in T:
            continue                        # a parameter of another model of the list, or of none (checked by the caller)
        t = T.index(r["coefficient"])
        if r["estimate"] not in names:
            raise DceError("update:map", "Map gives %s the estimate '%s', which the estimates do not hold. Estimates given: %s.",
                           r["coefficient"], r["estimate"], ", ".join(names))
        s = names.index(r["estimate"])
        if np.any(src == s):
            raise DceError("update:map", "Map gives the estimate '%s' to two coefficients.", r["estimate"])
        src[t] = s
        scl[t] = r["scale"]
        used[i] = True
    # Names that are equal first, for all parameters, then names that differ in case, then names that differ in
    # spaces, underscores and brackets as well. A weaker rule never takes an estimate that a stronger one gives to
    # another parameter. A minus sign and a decimal point always count: b_q[-1] is not b_q[1], and -cost is not cost.
    for rule in (str, str.lower, _plain_name):
        targets = [int(t) for t in np.flatnonzero(src < 0)]
        free = [s for s in range(len(names)) if s not in src]
        if not free or not targets:
            break
        left = [rule(T[t]) for t in targets]
        right = [rule(names[s]) for s in free]
        for t, name in zip(targets, left):
            hits = [s for s, r in zip(free, right) if r == name]
            if not hits:
                continue
            same = [u for u, n in zip(targets, left) if n == name]
            if len(hits) > 1:
                raise DceError("update:unknown", "The estimates %s could all be %s. Name the estimates as the coefficients, or pass 'Map'.",
                               ", ".join(names[s] for s in hits), T[t])
            if len(same) > 1:
                raise DceError("update:unknown", "The estimate %s could be %s. Name the estimates as the coefficients, or pass 'Map'.",
                               names[hits[0]], " or ".join(T[u] for u in same))
            src[t] = hits[0]
    return src, scl, used
