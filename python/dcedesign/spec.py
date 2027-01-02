"""Reading a specification. Port of private/dd_readspec.m and private/dd_spechash.m.

A specification is a ``dict`` with the fields of SPEC.md (the content of a
JSON file), or the name of a ``.json`` file, an Ngene ``.ngs`` script or an
``.ngd`` file. The JSON conventions of MATLAB hold: a list with one number is
that number, ``null`` and ``[]`` are "not given".
"""
from __future__ import annotations

import json
import os
from typing import Any

import numpy as np

from . import _matlab
from .errors import DceError


def plain(v: Any) -> Any:
    """A specification in plain Python types: tuples and numpy arrays become lists, numpy scalars numbers."""
    if isinstance(v, dict):
        return {str(k): plain(x) for k, x in v.items()}
    if isinstance(v, np.ndarray):
        return plain(v.tolist())
    if isinstance(v, (list, tuple)):
        return [plain(x) for x in v]
    if isinstance(v, np.bool_):
        return bool(v)
    if isinstance(v, np.integer):
        return int(v)
    if isinstance(v, np.floating):
        return float(v)
    return v


def read_spec(spec: Any) -> dict:
    """Accept a specification as a dict, a JSON file or an Ngene script (dd_readspec).

    Returns a new dict (the caller may change it). A specification read from a
    file gets the field ``source`` with the file name.
    Raises ``dce:spec:type``, ``dce:spec:file``, ``dce:spec:json``.
    """
    if isinstance(spec, dict):
        return plain(spec)
    if not isinstance(spec, (str, os.PathLike)):
        raise DceError("spec:type", "The specification must be a struct, a .json file or an .ngs file.")
    file = os.fspath(spec)
    if not os.path.isfile(file):
        raise DceError("spec:file", "Specification file not found: %s", file)
    ext = os.path.splitext(file)[1].lower()
    if ext == ".json":
        try:
            with open(file, "r", encoding="utf-8-sig") as f:
                out = json.load(f)
        except (ValueError, OSError) as err:
            raise DceError("spec:json", "Cannot read %s as JSON (%s).", file, str(err)) from None
        if not isinstance(out, dict):
            raise DceError("spec:json", "%s must contain one JSON object.", file)
    elif ext in (".ngs", ".ngd"):
        from .ngene import ngene

        out = ngene(file)
    else:
        raise DceError("spec:file", "Unknown specification file type '%s'. Use .json, .ngs or .ngd with an embedded script.", ext)
    out = plain(out)
    out["source"] = file
    return out


def spec_hash(spec: dict) -> str:
    """Identify a specification independently of the search options (dd_spechash).

    The first 16 hexadecimal digits of the SHA-256 of the specification as
    MATLAB's ``jsonencode`` writes it, without the fields ``search``, ``notes``
    and ``source``. For a specification that both languages read from the same
    JSON file the value is the same in both (see PLAN.md for the limits).
    """
    try:
        s = {k: v for k, v in spec.items() if k not in ("search", "notes", "source")}
        return _matlab.sha256_16(_matlab.jsonencode(s))
    except Exception:                                           # as in MATLAB: no hash is not an error
        return ""
