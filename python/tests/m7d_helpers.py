"""Helpers of the tests of work package M7-D: correlated priors (priorCovariance) and the update after a pilot.

``tests/reference/m7d`` is written by ``refM7d`` in dce_dev_reference.m. Specifications and estimates are there as the
texts that MATLAB read (``specText``, the files of a run), so that both languages start from the same characters.
"""
from __future__ import annotations

import base64
import json
import math
import os
from functools import lru_cache
from typing import Any

import numpy as np

import reference as ref
from dcedesign import update

M7D = os.path.join(ref.REF, "m7d")
#: options whose value is a list of numbers that MATLAB holds as a matrix
WANT = ("old", "new", "searched")


def have(name: str) -> bool:
    return os.path.isfile(os.path.join(M7D, name + ".json"))


@lru_cache(maxsize=None)
def load(name: str) -> dict:
    with open(os.path.join(M7D, name + ".json"), encoding="utf-8") as f:
        return json.load(f)


def runs(name: str, key: str = "runs") -> list:
    return load(name)[key] if have(name) else []


def pairs(lst: Any) -> dict:
    """{name, value, ...} of MATLAB, or what simPairs made of it, as a dict."""
    if isinstance(lst, dict):
        return dict(lst)
    return {lst[i]: lst[i + 1] for i in range(0, len(lst or []), 2)}


def call(rec: dict, tmp: Any, **more: Any) -> dict:
    """The recorded call of dce_update through ``dcedesign.update``, with the files of the run in the folder tmp."""
    folder = str(tmp)
    files = rec["files"] if isinstance(rec["files"], list) else [rec["files"]]
    for f in files:
        if f["text"] == "<none>":
            continue
        data = base64.b64decode(f["text"]) if f["base64"] else f["text"].encode("utf-8")
        with open(os.path.join(folder, f["name"]), "wb") as h:
            h.write(data)
    old = None
    if rec["old"]:
        old = os.path.join(folder, "old.csv")
        with open(old, "w", encoding="utf-8", newline="") as h:
            h.write(rec["old"])
    opts = {k: v.replace("<in>/", folder + os.sep) if isinstance(v, str) else v for k, v in pairs(rec["options"]).items()}
    return update(json.loads(rec["specText"]), os.path.join(folder, files[0]["name"]), old, **{"Verbose": 0, **opts, **more})


def differences(a: Any, b: Any, rtol: float = 1e-10, path: str = "", atol: float = 1e-14) -> list:
    """Where MATLAB's decoded JSON value a and Python's b differ: numbers beyond rtol, anything else not equal.

    None and [] are MATLAB's empty value; one number is the array of that number.
    """
    if isinstance(b, np.ndarray):
        b = b.tolist()
    if isinstance(a, list) and len(a) == 0 and (b is None or b == []):
        return []
    if isinstance(a, dict) and isinstance(b, dict):
        if list(a) != list(b):
            return ["%s: keys %s and %s" % (path, list(a), list(b))]
        return [d for k in a for d in differences(a[k], b[k], rtol, path + "." + k, atol)]
    if isinstance(b, (list, tuple)) and len(b) == 1 and not isinstance(a, list):
        return differences(a, b[0], rtol, path, atol)
    if isinstance(a, list) and isinstance(b, (list, tuple)):
        if len(a) != len(b):
            return ["%s: %d and %d elements" % (path, len(a), len(b))]
        return [d for i, (x, y) in enumerate(zip(a, b)) for d in differences(x, y, rtol, "%s[%d]" % (path, i), atol)]
    num = (int, float, np.integer, np.floating)
    if isinstance(a, num) and isinstance(b, num) and not isinstance(a, bool) and not isinstance(b, (bool, np.bool_)):
        x, y = float(a), float(b)
        if x == y or (math.isnan(x) and math.isnan(y)) or abs(x - y) <= rtol * max(abs(x), abs(y)) + atol:
            return []
        return ["%s: %r and %r" % (path, x, y)]
    return [] if a == b else ["%s: %r and %r" % (path, a, b)]
