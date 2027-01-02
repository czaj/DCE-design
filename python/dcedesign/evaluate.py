"""Evaluate an existing design under a specification. Port of dce_evaluate.m."""
from __future__ import annotations

import csv
import os
from typing import Any, Optional

import numpy as np

from ._matlab import is_number
from .compile import compile_spec
from .errors import DceError
from .evalnoise import evalnoise
from .measures import measures
from .options import make_options
from .regressors import to_levels
from .result import make_result
from .spec import read_spec


def read_table(file: str) -> dict:
    """A design file as a table (dict of numeric columns): ``.csv``, or ``.xlsx`` with openpyxl."""
    ext = os.path.splitext(file)[1].lower()
    if ext == ".xlsx":
        try:
            import openpyxl
        except ImportError:
            raise DceError("design:file", "Reading %s needs the package openpyxl (pip install openpyxl), or save the design as .csv.", file) from None
        ws = openpyxl.load_workbook(file, read_only=True, data_only=True).worksheets[0]
        rows = [list(r) for r in ws.iter_rows(values_only=True)]
    else:
        with open(file, "r", encoding="utf-8-sig", newline="") as f:
            sample = f.read(4096)
            f.seek(0)
            delim = ";" if sample.count(";") > sample.count(",") else ("\t" if sample.count("\t") > sample.count(",") else ",")
            rows = [r for r in csv.reader(f, delimiter=delim) if any(c.strip() for c in r)]
    if not rows:
        return {}
    head = [str(h).strip() if h is not None else "" for h in rows[0]]
    cols: dict = {}
    for i, h in enumerate(head):
        vals = []
        for r in rows[1:]:
            c = r[i] if i < len(r) else None
            try:
                vals.append(float(c))
            except (TypeError, ValueError):
                vals.append(float("nan"))
        cols[h or "Var%d" % (i + 1)] = np.asarray(vals, dtype=float)
    return cols


def evaluate(spec: Any, design: Any, **options: Any) -> dict:
    """Evaluate an existing design under a specification (dce_evaluate).

    Computes for a given design everything that ``design`` reports: D-error,
    A-error, S-error (sample size) and, when a cost coefficient is declared in
    spec['wtp'] or found by its name, C-error and willingness to pay of every
    model (at the prior means and over the prior draws),
    information and covariance matrices, standard errors and S-estimates for
    one replication, predicted choice shares, level counts, correlations, and
    whether the design satisfies the constraints of spec. Nothing is searched.

    spec    a dict, a .json file or an Ngene .ngs script.
    design  level values, one row per choice task:
            - a matrix (array or list of rows) with the columns in the order
              of ``result['columns']`` (scenario variables first, then the
              attributes of each alternative in the order of spec.attributes), or
            - a table (dict of columns) with columns named 'alt_attr' or
              'alt.attr', a scenario variable by its own name; a column
              'Block' is used as the blocking; others are ignored, or
            - a result of ``design`` or ``evaluate``, or a .csv / .xlsx / .ngd file.
    Options (keywords, as in ``design``): Blocks (one label per row), Seed,
    EvalBayesDraws, EvalRandomDraws, EvalPanelDraws, EvalPanelRespondents,
    PanelBayesDraws, PanelIntegration, PanelExactMax, DrawType, EvalNoiseReps,
    MxlCheck, MxlSpread, Verbose (MxlCheck='guard' does here what 'report'
    does). The options of the search are accepted and have no effect here. spec.rows is
    replaced by the number of rows of the design.

    The criterion of a panel mixed logit is simulated.
    ``models[m]['panelIntegration']`` says how much one evaluation moves: se
    is the relative standard deviation of the reported criterion over seeds,
    from EvalNoiseReps (default 2) repetitions with independent draws,
    seInterval its 95% interval (``evalnoise``). With 2 repetitions the figure
    is rough; EvalNoiseReps=9 narrows it, 0 switches it off. To compare two
    designs evaluate both with the same Seed and the same numbers of draws:
    designs that differ in a few levels then share nearly all of this noise,
    designs with little in common much less.

    Raises ``dce:design:*`` and ``dce:spec:*``.
    """
    return _evaluate(spec, design, options, None)


def _is_one(v: Any) -> bool:
    """MATLAB's ``isequal(v, 1)`` for a value of a decoded specification (``[1]`` is 1, and so is ``true``)."""
    if isinstance(v, (list, tuple)) and len(v) == 1:
        v = v[0]
    return isinstance(v, (bool, int, float)) and v == 1


def _evaluate(spec: Any, design: Any, options: dict, draws) -> dict:
    spec = read_spec(spec)
    blocks = None
    opts = {}
    for k, v in options.items():
        if str(k).lower() == "blocks":
            blocks = v
        else:
            opts[k] = v
    if isinstance(design, (str, os.PathLike)):
        file = os.fspath(design)
        if not os.path.isfile(file):
            raise DceError("design:file", "Design file not found: %s", file)
        if os.path.splitext(file)[1].lower() == ".ngd":
            from .ngd import read_ngd

            design = read_ngd(file)[0]
        else:
            design = read_table(file)
    if isinstance(design, dict) and "design" in design and isinstance(design["design"], dict):
        design = design["design"]
    if isinstance(design, dict) and blocks is None:
        hit = [k for k in design if k.lower() == "block"]
        if hit:
            blocks = design[hit[0]]
    if isinstance(design, dict):
        S = len(next(iter(design.values()))) if design else 0
    else:
        arr = np.asarray(design)
        S = arr.shape[0] if arr.ndim == 2 else (1 if arr.ndim == 1 and arr.size else 0)
    spec["rows"] = S
    requested = spec.get("blocks")
    sizes = None
    if blocks is not None and np.size(blocks) > 0:
        try:
            b = np.asarray(blocks, dtype=float)
            ok = not isinstance(blocks, str) and b.ndim <= 1 and bool(np.all(np.isfinite(b)))
        except (TypeError, ValueError):
            ok = False
        if not ok:
            raise DceError("design:blocks", "Block labels must be a vector of finite numeric values.")
        b = b.ravel()
        if b.size != S:
            raise DceError("design:blocks", "Blocks must have one entry per row of the design (%d).", S)
        _, inv = np.unique(b, return_inverse=True)
        blocks = inv.ravel() + 1                    # 1 to B in the order of the labels
        if blocks.max() > 1:
            spec["blocks"] = int(blocks.max())
        elif "blocks" in spec and not _is_one(spec["blocks"]):
            # one block is no blocking: the specification stays what it is without block labels
            # (a Block column of ones, as in an exported design, must not change the specification and its hash)
            del spec["blocks"]
        sizes = np.bincount(blocks)[1:]
    else:
        blocks = None
        spec.pop("blocks", None)
    # Report violations even if the supplied design has too few rows to meet the bounds.
    C = compile_spec(spec, True, sizes)
    panel_by_block = C.panelUnit == "block" and any(Mm.type == "rppanel" for Mm in C.model)
    req = requested[0] if isinstance(requested, list) and len(requested) == 1 else requested
    has_req = req is not None and not (isinstance(req, (list, str)) and len(req) == 0)
    if has_req and is_number(req) and req > 1 and panel_by_block and blocks is None:
        raise DceError("design:blocks", "This panel specification assigns one block per respondent. Supply a Block column or the Blocks vector.")
    o = make_options(C.spec, **opts)
    D = to_levels(C, design, "The design")
    # draws (tests): the pair that measures takes and, as a third element, a function that gives the pair of a repetition's seed
    meas = measures(C, D, blocks, o, None if draws is None else draws[:2])
    meas = evalnoise(C, D, blocks, o, meas, None if draws is None or len(draws) < 3 else draws[2])
    result = make_result(C, D, blocks, o, meas)
    if not result["checks"]["frequenciesOK"]:
        result["notes"].append("Observed level frequencies are outside the specification bounds; compare levelCounts with the specified frequencies.")
    if panel_by_block and blocks is None:
        result["notes"].append("Panel mixed logit: no blocks were given, so a respondent is assumed to answer every row.")
    if blocks is not None and has_req and is_number(req) and req != blocks.max():
        result["notes"].append("The file has %d block(s); the specification requested %d. Evaluation uses the block labels in the file."
                               % (blocks.max(), req))
    from .advice import advice
    from .mxlcheck import mxlcheck

    result["mxlCheck"] = mxlcheck(C, result["levels"], result["blocks"], o)
    result["advice"] = advice(C, result)
    if o.Verbose >= 1:
        from .report import report

        print("\n%s\n" % report(result))           # as dce_report prints: an empty line before and after
    return result
