"""Full factorial designs. Port of dce_full.m. Work package M4-F1 (port_notes/blocking_full_orthogonal.md, section 3)."""
from __future__ import annotations

import math
from typing import Any, Optional, Sequence

import numpy as np

from ._matlab import MatlabMT, is_bool, is_number
from .block import block
from .compile import _scalar, compile_spec, is_empty, spec_int
from .errors import DceError
from .evalnoise import evalnoise
from .feasible import rowok
from .measures import measures
from .options import make_options
from .regressors import lincols, values
from .report import sprintf
from .result import make_result
from .spec import read_spec, spec_hash

#: Largest number of possible tasks that is listed (fixed in dce_full.m).
LIMIT = 5e6
#: Tasks that are checked against the constraints at a time, so that only the feasible ones are kept in memory.
_CHUNK = 1 << 18


def full_factorial(L: Sequence[int], rows: Optional[Sequence[int]] = None) -> np.ndarray:
    """All combinations of the levels of K columns with ``L[k]`` levels: level indices [prod(L), K], 0-based.

    The order is that of MATLAB's ``ndgrid``: the first column varies fastest,
    the last slowest. rows: only these positions of the list (0-based).
    """
    L = [int(v) for v in L]
    r = np.arange(math.prod(L), dtype=np.int64) if rows is None else np.asarray(rows, dtype=np.int64)
    D = np.empty((r.size, len(L)), dtype=np.int64)
    for k, n in enumerate(L):
        r, D[:, k] = np.divmod(r, n)        # the digits of the position in a mixed radix, lowest first
    return D


def full(spec: Any, **options: Any) -> dict:
    """Full factorial design, or a random fraction of it (dce_full).

    Returns every possible choice task of the specification: all combinations
    of the levels of all design columns (the attributes of every alternative,
    and the scenario variables). spec is the specification of ``design``;
    ``spec['rows']`` is not needed and not read (``design`` passes it as
    ``Rows`` when ``spec['type']`` is 'full'). Tasks that break the constraints
    of spec (reject, require, dominance) and repeats of a task with
    interchangeable alternatives exchanged are left out, so the result is the
    set of all distinct feasible tasks, in the order of the list (the first
    design column varies fastest). The design is evaluated like any other
    (D-error under the priors of spec, level counts, correlations) and blocked
    if ``spec['blocks']`` is given.

    Options (keywords; names without regard to case, as in MATLAB):
      Rows         None    size of a random fraction, drawn without replacement,
                           the same one for a given ``Seed``; None = all tasks
      Constraints  True    leave out infeasible and repeated tasks; False
                           returns the raw full factorial
      MaxRows      20000   refuse a larger design (use ``Rows``)
      Block        True    assign blocks when ``spec['blocks']`` > 1; False
                           leaves the tasks in one block
      and the evaluation options of ``design`` (Seed, EvalBayesDraws, ...).

    The result is equal to MATLAB's, also a random fraction: it is drawn as
    MATLAB's ``randperm`` draws it (``_matlab.MatlabMT.randperm``), so a seed
    gives the same tasks in both languages. Blocks come from ``block`` and
    are as good as MATLAB's, not the same.

    Raises ``dce:full:rows``, ``dce:full:size``, ``dce:options:*`` and
    ``dce:spec:*``.
    """
    spec = read_spec(spec)
    n_rows: Any = None
    use_cons: Any = True
    max_rows: Any = 20000
    rest = {}
    for name, value in options.items():
        key = str(name).lower()
        if key in ("rows", "constraints", "maxrows"):
            value = _scalar(value)
            if key == "rows":
                n_rows = value
            elif key == "constraints":
                use_cons = value
            else:
                max_rows = value
        else:
            rest[name] = value
    if not (is_bool(use_cons) or is_number(use_cons)) or (is_number(use_cons) and math.isnan(use_cons)):
        raise DceError("options:value", "Option Constraints must be true or false.")
    use_cons = bool(use_cons)
    if not is_number(max_rows) or not max_rows >= 2:
        raise DceError("options:value", "Option MaxRows must be a number of at least 2.")

    # compile once to learn the columns (rows and blocks are set afterwards)
    with np.errstate(over="ignore"):        # a panel model counts alternatives^rows choice sequences: Inf, as in MATLAB
        C0 = compile_spec(_base_spec(spec, 1e6))
    o = make_options(C0.spec, **rest)
    n_blocks = spec_int(spec, "blocks", 1, 1)       # checked here: it is used before the specification is compiled with its rows
    n_all = math.prod(int(v) for v in C0.L)
    if n_all > LIMIT:
        raise DceError("full:size", "The full factorial has about 10^%.0f choice tasks; too many to list. "
                       "Use dce_design for an efficient fraction.", math.log10(n_all))
    # The tasks that are left are kept as their positions in the list (None: all of them); a row follows from its position.
    pos = None
    n_feas = n_all
    if use_cons:
        parts = []
        for a in range(0, n_all, _CHUNK):
            p = np.arange(a, min(a + _CHUNK, n_all), dtype=np.int64)
            parts.append(p[rowok(C0, full_factorial(C0.L, p))])
        pos = np.concatenate(parts)
        n_feas = pos.size
        pos = pos[~_mirror_images(C0, pos)]
    n_distinct = n_all if pos is None else pos.size
    has_rows = not is_empty(n_rows)
    if has_rows:
        if (not is_number(n_rows) or math.isnan(n_rows) or n_rows < 2
                or (math.isfinite(n_rows) and n_rows != round(n_rows))):
            raise DceError("full:rows", "Rows must be an integer of at least 2.")
        if n_rows > n_distinct and use_cons:
            raise DceError("full:rows", "Rows = %s, but only %d distinct feasible choice tasks exist.", _d(n_rows), n_distinct)
        elif n_rows > n_distinct:
            raise DceError("full:rows", "Rows = %s, but the full factorial has only %d choice tasks.", _d(n_rows), n_distinct)
        n_rows = int(n_rows)
    S = n_rows if has_rows else n_distinct
    if S > max_rows and has_rows:
        raise DceError("full:size", "The random fraction asked for has %d choice tasks (limit MaxRows = %s). Give fewer 'Rows', "
                       "raise 'MaxRows', or use dce_design for an efficient fraction.", S, sprintf("%g", max_rows))
    elif S > max_rows:
        raise DceError("full:size", "The full factorial has %d choice tasks (limit MaxRows = %s). Give 'Rows' for a random fraction, "
                       "raise 'MaxRows', or use dce_design for an efficient fraction.", S, sprintf("%g", max_rows))
    if S < 2:
        raise DceError("full:size", "Fewer than two feasible choice tasks exist.")
    pick = None
    if has_rows:
        # MATLAB's own draw, so that a seed gives the same fraction in both languages (dce_full.m:82-83)
        pick = np.sort(MatlabMT((o.Seed + 31) % (2 ** 32 - 1)).randperm(n_distinct, n_rows)) - 1
    if pos is None:
        D = full_factorial(C0.L, pick)
    else:
        D = full_factorial(C0.L, pos if pick is None else pos[pick])

    # evaluate as an existing design
    s1 = _base_spec(spec, S)
    if n_blocks > 1:
        s1["blocks"] = n_blocks
    if not use_cons:
        s1["unique"] = False
    C = compile_spec(s1)
    y = None
    bout = None
    if C.B > 1 and o.Block:
        lin = np.flatnonzero(lincols(C))
        y, b = block(values(C, D), C.B, Extremes=lin, Names=list(C.colName), Verbose=False, Seed=o.Seed,
                     Restarts=min(o.BlockRestarts, 10), Iterations=max(1000, 5 * S))
        y = np.asarray(y, dtype=np.int64).ravel()
        order = np.argsort(y, kind="stable")
        y = y[order]
        D = D[order]
        bout = _blocking(b, [C.colName[k] for k in lin])
    meas = evalnoise(C, D, y, o, measures(C, D, y, o))
    result = make_result(C, D, y, o, meas)
    spec["type"] = "full"
    if has_rows:
        spec["rows"] = n_rows
    else:
        spec.pop("rows", None)
    result["spec"] = spec
    result["specHash"] = spec_hash(spec)
    result["blocking"] = bout
    if not has_rows:
        txt = "full factorial: %d possible choice tasks" % n_all
        if use_cons:
            txt = "%s, %d feasible, %d distinct (all used)" % (txt, n_feas, n_distinct)
    elif use_cons:
        txt = "random fraction of the full factorial: %d of %d distinct feasible choice tasks (%d possible)" % (S, n_distinct, n_all)
    else:
        txt = "random fraction of the full factorial: %d of %d possible choice tasks (constraints not applied)" % (S, n_all)
    result["search"] = {"construction": txt, "possibleTasks": n_all, "feasibleTasks": n_feas, "distinctTasks": n_distinct,
                        "seed": o.Seed}
    from .advice import advice
    from .mxlcheck import mxlcheck

    result["mxlCheck"] = mxlcheck(C, result["levels"], result["blocks"], o)
    result["advice"] = advice(C, result)
    if o.Verbose >= 1:
        from .report import report

        print(report(result))
    return result


def _mirror_images(C0, pos: np.ndarray) -> np.ndarray:
    """Tasks of the list that repeat an earlier one with two interchangeable alternatives exchanged; bool [n].

    pos: the positions of the tasks in the list of all tasks, increasing. This
    is what ``feasible.dups`` (dd_dups) flags among such tasks, found without
    building the rows: no task is in the list twice, and exchanging the columns
    of two alternatives moves a task to a position that follows from its own.
    As in dd_dups, every pair of alternatives is looked at on its own, against
    the tasks before any is removed.
    """
    dup = np.zeros(pos.size, dtype=bool)
    if not (C0.unique and C0.mirror):
        return dup
    L = [int(v) for v in C0.L]
    w = [math.prod(L[:k]) for k in range(len(L))]           # a step of column k moves a task by w[k] positions
    for mp in C0.mirrorPairs:
        other = pos.copy()
        for ka, kb in zip(mp.ka, mp.kb):                    # the two columns have the same levels
            d = (pos // w[kb]) % L[kb] - (pos // w[ka]) % L[ka]
            other += d * (w[ka] - w[kb])
        earlier = np.flatnonzero(other < pos)
        i = np.searchsorted(pos, other[earlier])            # below pos.size, because other < pos
        dup[earlier[pos[i] == other[earlier]]] = True
    return dup


def _base_spec(spec: dict, rows: Any) -> dict:
    """The specification with a given number of rows and without what a full factorial sets itself (baseSpec)."""
    s = dict(spec)
    s["rows"] = rows
    s["balance"] = "none"
    for f in ("frequency", "blocks", "type", "start"):
        s.pop(f, None)
    return s


def _d(x: Any) -> str:
    """A number as MATLAB's ``sprintf('%d', x)`` writes it: a value that is not whole is written with ``%e``."""
    if math.isinf(x):
        return "Inf" if x > 0 else "-Inf"
    return "%d" % x if x == math.floor(x) else "%e" % x


def _column(table: Any, name: str) -> np.ndarray:
    """A column of a table of ``block``: a dict of columns (the tables of this package), or a list of rows."""
    if table is None:
        return np.zeros(0)
    if isinstance(table, dict):
        return np.asarray(table.get(name, []))
    return np.asarray([row[name] for row in table])


def _height(table: Any) -> int:
    if table is None:
        return 0
    if isinstance(table, dict):
        return max((len(v) for v in table.values()), default=0)
    return len(table)


def _blocking(out: dict, extreme_columns: list) -> dict:
    """``result['blocking']`` from the diagnostics of ``block``, as dce_full builds it (no information shares)."""
    absent = out["absent"]
    ext = out.get("extremes")
    return {"Psi": out["Psi"], "PsiBound": out["PsiBound"], "absentLevels": _height(absent),
            "absentAvoidable": int(np.count_nonzero(_column(absent, "Avoidable"))),
            "blockSizes": out["blockSizes"], "extremeColumns": extreme_columns,
            "extremesOK": _height(ext) == 0 or bool(np.all(_column(ext, "HasLowest").astype(bool)
                                                           & _column(ext, "HasHighest").astype(bool))),
            "informationShare": None, "leaveOneBlockOut": None}
