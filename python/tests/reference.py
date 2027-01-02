"""Access to the reference numbers that MATLAB wrote (tests/reference, see dce_dev_reference.m).

The files are MATLAB-native: an array is {"size": [...], "data": [...]} with
the data in column order, indices are 1-based, 0 means "none". The helpers
here convert to the layout of the Python package:

    arr(x)          numpy array of MATLAB's shape
    idx(x)          the same for indices: minus one (so MATLAB's 0, "none", becomes -1)
    pages_first(x)  MATLAB (rows, cols, page1, page2) -> numpy [page1, page2, rows, cols]
"""
from __future__ import annotations

import json
import os
from functools import lru_cache

import numpy as np


HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))            # the repository
REF = os.path.join(ROOT, "tests", "reference")


def have_reference() -> bool:
    return os.path.isfile(os.path.join(REF, "INDEX.json"))


@lru_cache(maxsize=None)
def index() -> dict:
    with open(os.path.join(REF, "INDEX.json"), encoding="utf-8") as f:
        return json.load(f)


def case_ids() -> list:
    if not have_reference():
        return []
    return [c for c in index()["cases"] if os.path.isfile(os.path.join(REF, "cases", c + ".json"))]


@lru_cache(maxsize=None)
def case(cid: str) -> dict:
    """A case file."""
    with open(os.path.join(REF, "cases", cid + ".json"), encoding="utf-8") as f:
        return json.load(f)


def design_file(cid: str) -> dict:
    """The design that dce_design made for a case (tests/reference/designs/<id>.json), or its error.

    A fresh dict at every call.
    """
    with open(os.path.join(REF, "designs", cid + ".json"), encoding="utf-8") as f:
        return json.load(f)


@lru_cache(maxsize=None)
def corpus() -> dict:
    with open(os.path.join(REF, "corpus.json"), encoding="utf-8") as f:
        return json.load(f)


@lru_cache(maxsize=None)
def errors() -> dict:
    with open(os.path.join(REF, "errors.json"), encoding="utf-8") as f:
        return {e["id"]: e for e in json.load(f)}


def original_spec(cid: str):
    """The specification as a person wrote it (before MATLAB decoded and encoded it), or None for Ngene tasks."""
    for c in corpus()["cases"]:
        if c["id"] == cid:
            return json.loads(json.dumps(c["spec"]))
    if cid == "example_pilot":
        with open(os.path.join(ROOT, "examples", "pilot.json"), encoding="utf-8") as f:
            return json.load(f)
    if cid.startswith("task_"):
        with open(os.path.join(ROOT, "tests", "ai_tasks", "tasks.json"), encoding="utf-8") as f:
            for t in json.load(f):
                if "task_" + t["id"] == cid and t["gold"]:
                    return t["gold"]
    return None


def is_arr(x) -> bool:
    return isinstance(x, dict) and set(x.keys()) == {"size", "data"}


def arr(x) -> np.ndarray:
    """A MATLAB array {size, data} as a numpy array of the same shape (bool, int or float as written)."""
    size = [int(s) for s in np.atleast_1d(x["size"])]
    data = np.atleast_1d(np.asarray(x["data"], dtype=float if x["data"] == [] else None))
    if data.dtype == object:
        data = np.asarray([np.nan if v is None else v for v in data.ravel()], dtype=float)
    return data.reshape(size, order="F")


def vec(x) -> np.ndarray:
    return arr(x).ravel(order="F").astype(float)


def idx(x) -> np.ndarray:
    """Indices: MATLAB 1-based (0 = none) to Python 0-based (-1 = none), as a flat integer array."""
    return arr(x).ravel(order="F").astype(np.int64) - 1


def pages_first(a: np.ndarray, pages: int) -> np.ndarray:
    """MATLAB (r, c, p1, ..., pn) to numpy [p1, ..., pn, r, c]; missing trailing page dimensions have size 1."""
    a = np.asarray(a)
    while a.ndim < 2 + pages:
        a = a[..., None]
    return np.moveaxis(a, [0, 1], [-2, -1]) if pages == 0 else np.transpose(a, list(range(2, 2 + pages)) + [0, 1])


def X_of(x) -> np.ndarray:
    """Regressors MATLAB J-by-P-by-n as numpy [n, J, P]."""
    return pages_first(arr(x), 1)


def all_tasks(L) -> np.ndarray:
    """All tasks in the order of MATLAB's ndgrid: the first column varies fastest; level indices 0-based."""
    L = [int(v) for v in L]
    grids = np.meshgrid(*[np.arange(n) for n in L], indexing="ij")
    return np.column_stack([g.ravel(order="F") for g in grids])


def close(a, b, rtol: float = 1e-10, atol: float = 0.0) -> bool:
    """Equal to rounding: NaN and Inf in the same places, the rest within rtol of the largest element (or atol)."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.shape != b.shape:
        if a.size == b.size:
            a, b = a.ravel(), b.ravel()
        else:
            return False
    if not np.array_equal(np.isnan(a), np.isnan(b)):
        return False
    inf = np.isinf(a) | np.isinf(b)
    if not np.array_equal(a[inf], b[inf]):
        return False
    fin = ~(np.isnan(a) | inf)
    if not fin.any():
        return True
    scale = max(np.max(np.abs(a[fin])), np.max(np.abs(b[fin])))
    return bool(np.max(np.abs(a[fin] - b[fin])) <= rtol * scale + atol)


def explain(a, b) -> str:
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.shape != b.shape:
        return "shapes %s and %s" % (a.shape, b.shape)
    with np.errstate(all="ignore"):
        fin = np.isfinite(a) & np.isfinite(b)
        scale = max(np.max(np.abs(a[fin]), initial=0), np.max(np.abs(b[fin]), initial=0)) or 1.0
        return "largest difference %.3g relative to %.3g (%.3g)" % (np.max(np.abs(a[fin] - b[fin]), initial=0), scale,
                                                                    np.max(np.abs(a[fin] - b[fin]), initial=0) / scale)
