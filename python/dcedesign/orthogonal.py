"""Orthogonal designs. Port of dce_orthogonal.m. Work package M4-O1 (port_notes/blocking_full_orthogonal.md, section 4)."""
from __future__ import annotations

import copy
import math
from typing import Any, List, Optional, Tuple

import numpy as np

from ._matlab import MatlabMT, is_number
from ._oa import oa
from .block import block, blocking_summary
from .compile import compile_spec, is_empty, spec_int
from .crit import crit
from .draws import Draws
from .errors import DceError
from .evalnoise import evalnoise
from .feasible import dups, rowok
from .info import rowinfo
from .measures import measures
from .options import make_options
from .regressors import X as _X, lincols, values
from .report import sprintf
from .result import make_result
from .spec import read_spec, spec_hash


def oa_rows(Lv: Any, min_rows: float) -> Tuple[int, float]:
    """The row arithmetic of an orthogonal design: ``(step, S0)`` (dce_orthogonal.m:122-130).

    A strength-2 orthogonal array needs a number of rows that is a multiple of
    ``Lv[a] * Lv[b]`` for every pair of its columns: ``step`` is the smallest
    such number, ``S0`` the first multiple of it that is at least ``min_rows``.
    """
    Lv = [int(v) for v in np.asarray(Lv).ravel()]
    step = 1
    for a in range(len(Lv)):
        step = math.lcm(step, Lv[a])
        for b in range(a + 1, len(Lv)):
            step = math.lcm(step, Lv[a] * Lv[b])
    if not math.isfinite(min_rows):
        return step, min_rows
    return step, math.ceil(min_rows / step) * step


def orthogonal(spec: Any, **options: Any) -> dict:
    """Orthogonal design for a choice experiment (dce_orthogonal).

    Builds a design in which the attribute columns are uncorrelated and every
    level appears equally often, without using the priors. spec is the
    specification of ``design``.

    ``Type='simultaneous'`` (default): one orthogonal array holds all design
    columns, so attributes are orthogonal within and between alternatives.
    ``Type='sequential'``: an orthogonal array is built for the attributes of
    one alternative (with the scenario variables); the other alternatives use
    the same array with the rows in another order. Attributes are orthogonal
    within each alternative, not between alternatives. This needs far fewer
    rows. The row orders are chosen among ``Orders`` random ones. When the
    first model is a multinomial logit: first an order that identifies it,
    then the one with the fewest tasks that break the constraints of spec,
    then the lowest D-error under the priors of spec. For another first model
    only the constraints are looked at, and a note of the result says so.

    Rows. A strength-2 orthogonal array needs a number of rows that is a
    multiple of Li*Lj for every pair of columns with Li and Lj levels. If
    ``spec['rows']`` is not such a number, or no array is found with it, the
    next suitable number is used and the result says so. If none is found up
    to ``MaxRows``, the most nearly orthogonal array found is returned, with
    the largest correlation in the notes. The search for an array is random:
    it can miss one that exists, and more ``Tries`` or another ``Seed`` can
    find it.

    Blocks. With ``spec['blocks']``, the block is first tried as one more
    column of the array, which makes the blocks orthogonal to the attributes
    (every level equally often in every block); otherwise ``block`` is used.
    With ``Block=False`` the tasks stay in one block.

    Options (keywords; names without regard to case, as in MATLAB):
      Type     'simultaneous' or 'sequential' ('sim', 'seq')
      Tries    20     attempts to find an orthogonal array for a given size
      Orders   200    row orders tried for the other alternatives (sequential)
                      (both: positive whole numbers, not Inf)
      MaxRows  4 times the smallest number of rows an array for these columns
               can have, or the first suitable number at or above
               ``spec['rows']`` if that is larger
      Seed     1
      Block    True   assign blocks when ``spec['blocks']`` > 1
      and the evaluation options of ``design``.

    Orthogonal designs cannot respect constraints on choice tasks in general;
    ``result['checks']`` lists the tasks that break them (dominated
    alternatives are common in unlabelled orthogonal designs). The design is
    evaluated like any other, so its D-error can be compared with an efficient
    design under the same priors.

    The arrays are found with the J2 algorithm of Xu (2002), "An algorithm for
    constructing orthogonal and nearly-orthogonal arrays with mixed levels and
    small runs", Technometrics 44, 356-368. The search and the row orders use
    MATLAB's random stream (``_matlab.MatlabMT``, seed ``mod(Seed + 53,
    2^32 - 1)``) with MATLAB's calls in MATLAB's order, so a seed gives the
    array and the design that dce_orthogonal returns. Blocks that are not a
    column of the array come from ``block`` and are as good as MATLAB's, not
    the same; among row orders of a sequential design whose D-errors agree to
    rounding, the two languages can keep different ones.

    Raises ``dce:orthogonal:type``, ``dce:orthogonal:rows``,
    ``dce:options:*`` and ``dce:spec:*``.
    """
    spec = read_spec(spec)
    kind: Any = "simultaneous"
    tries: Any = 20
    orders: Any = 200
    max_rows: Any = None
    rest = {}
    for name, value in options.items():
        key = str(name).lower()
        if key in ("type", "tries", "orders", "maxrows") and isinstance(value, (list, tuple)) and len(value) == 1:
            value = value[0]                    # [5] is 5 and ['seq'] is 'seq', as MATLAB reads them
        if key == "type":
            kind = str(value).lower()
        elif key == "tries":
            tries = value
        elif key == "orders":
            orders = value
        elif key == "maxrows":
            max_rows = value
        else:
            rest[name] = value
    if kind in ("sim", "simultaneous"):
        kind = "simultaneous"
    elif kind in ("seq", "sequential"):
        kind = "sequential"
    else:
        raise DceError("orthogonal:type", "Type must be 'simultaneous' or 'sequential'.")
    for v in (tries, orders):
        # Inf: a search without an end
        if not is_number(v) or not math.isfinite(v) or v < 1 or v != math.floor(v):
            raise DceError("options:value", "Options Tries and Orders must be positive integers.")
    tries, orders = int(tries), int(orders)
    rows_given = not is_empty(spec.get("rows"))
    with np.errstate(over="ignore"):            # a panel model counts alternatives^rows choice sequences: Inf, as in MATLAB
        C0 = compile_spec(_base_spec(spec, 1e6))
    o = make_options(C0.spec, **rest)
    # checked here: both are used before the specification is compiled with its final number of rows
    rows_wanted = spec_int(spec, "rows", 2, 2)
    B = spec_int(spec, "blocks", 1, 1)
    blocked = bool(B > 1 and o.Block)
    rs = MatlabMT((o.Seed + 53) % (2 ** 32 - 1))
    K = C0.K
    p_max = max(Mm.Pt for Mm in C0.model)
    min_rows = max(rows_wanted, math.ceil(p_max / (C0.J - 1)))

    # ---- which columns form the array --------------------------------------------
    col_alt = np.asarray(C0.colAlt)
    L = np.asarray(C0.L, dtype=np.int64)
    groups, array_cols = orthcols(C0, kind)
    Lv = L[array_cols]

    # ---- number of rows ---------------------------------------------------------------
    step, S0 = oa_rows(Lv, min_rows)
    if is_empty(max_rows):
        max_rows = max(4 * step, S0)
    elif not is_number(max_rows) or not max_rows >= S0:
        raise DceError("orthogonal:rows", sprintf("MaxRows must be a number of at least %d: an orthogonal array for these columns needs "
                                                 "a multiple of %d rows, and the design at least %d.", S0, step, min_rows))
    elif not math.isfinite(max_rows):
        raise DceError("options:value", "Option MaxRows must be a finite number: without a limit the search for an array may never end.")
    found = False
    A = None
    best_a = None
    best_dev = math.inf
    block_in_array = False
    S = S0
    while S <= max_rows:
        # with blocks: first try the block as one more column of the array
        if blocked and S % B == 0 and np.all(S % (B * Lv) == 0):
            A, is_oa, _ = oa(S, np.append(Lv, int(B)), tries, rs)
            if is_oa:
                found = True
                block_in_array = True
                break
        A, is_oa, dev = oa(S, Lv, tries, rs)
        if is_oa:
            found = True
            break
        if dev < best_dev:
            best_dev = dev
            best_a = A
        S = S + step
    if not found:
        A = best_a
        S = A.shape[0]
    S = int(S)
    y = None
    if block_in_array:
        y = A[:, -1] + 1                        # labels 1..B
        A = A[:, :-1]

    # ---- assemble the design -------------------------------------------------------------
    D = np.zeros((S, K), dtype=np.int64)
    D[:, array_cols] = A
    C = compile_spec(_eval_spec(spec, S, B))
    n_orders = 0
    if kind == "sequential":
        own = A[:, col_alt[array_cols] >= 0]    # the attributes of the first alternative, without the scenario variables
        D = _best_order(C, D, own, groups[1:], y, int(B) if block_in_array else 1, orders, rs)
        n_orders = orders

    # ---- blocks, evaluation ---------------------------------------------------------------
    bout = None
    if blocked:
        V = values(C, D)
        lin = np.flatnonzero(lincols(C))
        names = list(C.colName)
        if y is None:
            y, _ = block(V, C.B, Extremes=lin, Names=names, Verbose=False, Seed=o.Seed, Restarts=o.BlockRestarts,
                         Iterations=max(1000, 20 * S))
        y = np.asarray(y, dtype=np.int64).ravel()
        order = np.argsort(y, kind="stable")
        y = y[order]
        D = D[order]
        V = V[order]
        _, b = block(V, C.B, Evaluate=y, Extremes=lin, Names=names, Verbose=False)
        bout = blocking_summary(b, [C.colName[k] for k in lin])
    meas = evalnoise(C, D, y, o, measures(C, D, y, o))
    result = make_result(C, D, y, o, meas)
    spec["type"] = "orthogonal"
    if kind == "sequential":
        spec["type"] = "orthogonal-sequential"
    result["spec"] = spec
    result["specHash"] = spec_hash(spec)
    result["blocking"] = bout
    cr = np.abs(np.asarray(meas["correlations"], dtype=float))
    within = 0.0
    for g in groups:
        cols = np.arange(K) if kind == "simultaneous" else g
        sub = cr[np.ix_(cols, cols)].copy()
        np.fill_diagonal(sub, 0.0)
        if np.any(~np.isnan(sub)):
            within = max(within, float(np.nanmax(sub)))
    txt = "%s orthogonal design, %d rows" % (kind, S)
    if found:
        txt = "%s; orthogonal array of strength 2 for %d columns (levels %s)" % (txt, Lv.size, " ".join("%d" % v for v in Lv))
    else:
        txt = sprintf("%s; NOT orthogonal: no orthogonal array found up to %d rows, nearest array used", txt, max_rows)
    result["search"] = {"construction": txt, "type": kind, "orthogonal": found, "rows": S, "rowsRequested": rows_wanted,
                        "maxCorrelation": within, "blockInArray": block_in_array, "ordersTried": n_orders, "seed": o.Seed}
    if S != rows_wanted and rows_given:
        why = "is the smallest for which one was found"
        if not found:
            why = "is the size of the nearest array, because none was found"
        result["notes"].append(sprintf("%d rows were asked for; an orthogonal array for these columns needs a multiple of %d rows, "
                                       "and %d %s.", rows_wanted, step, S, why))
    if not found:
        result["notes"].append(sprintf("No orthogonal array was found for %d to %d rows; the design is nearly orthogonal "
                                       "(largest correlation between its columns %.3f). More 'Tries', another 'Seed' or a larger 'MaxRows' "
                                       "may find one: the search for an array is random and can miss one that exists.", S0, max_rows, within))
    if kind == "sequential":
        result["notes"].append("Sequential: attributes are orthogonal within each alternative (largest correlation %.3f), "
                               "not between alternatives. The row order of the other alternatives is the best of %d random orders."
                               % (within, n_orders))
        if C.model[0].type != "mnl" and len(groups) > 1:
            result["notes"].append("The first model (%s) is not a multinomial logit, so the row order was chosen only for the fewest tasks "
                                   "that break the constraints: whether the order identifies the model, and its D-error, were not looked at "
                                   "(see models(1).identified)." % C.model[0].name)
    if block_in_array:
        result["notes"].append("The blocks are a column of the orthogonal array: every level appears equally often in every block.")
    if not result["checks"]["constraintsOK"]:
        result["notes"].append("%d of %d tasks break the constraints of the specification (see checks.violations); "
                               "an orthogonal design cannot avoid them. dce_design can."
                               % (np.asarray(result["checks"]["violations"]).shape[0], S))
    from .advice import advice
    from .mxlcheck import mxlcheck

    result["mxlCheck"] = mxlcheck(C, result["levels"], result["blocks"], o)
    result["advice"] = advice(C, result)
    if o.Verbose >= 1:
        from .report import print_report

        print_report(result)
    return result


def _best_order(C, D: np.ndarray, own: np.ndarray, others: List[np.ndarray], y: Optional[np.ndarray], n_blocks: int, orders: int,
                rs: Any, trace: Optional[list] = None) -> np.ndarray:
    """The best of ``orders`` random row orders for the other alternatives of a sequential design (dce_orthogonal.m:178-216).

    D [S, K]: the design with the array in the columns of the first
    alternative; own [S, n]: its attributes; others: the columns of every
    other alternative, which receive ``own`` with the rows in a random order.
    y: the blocks 1..n_blocks when they are a column of the array, else None.
    An order is better if it identifies the first model (a multinomial logit;
    for another model neither this nor the D-error counts), then if fewer of
    its tasks break the constraints or repeat, then if its D-error at the
    prior means is lower. Only a strictly better order replaces the best so
    far, so among orders whose D-errors agree to rounding the choice can
    differ from MATLAB's. trace: a list that receives the score of every
    order (not identified, tasks that break the constraints, D-error).
    """
    S = D.shape[0]
    Mm = C.model[0]
    Mfix = copy.copy(Mm)
    Mfix.stat = "fixed"
    at_means = Draws(R=1, B=np.asarray(Mm.b0, dtype=float).reshape(1, -1), Sg=np.zeros((1, 0)))
    best_score = [math.inf, math.inf, math.inf]
    d_best = D
    for _ in range(orders):
        Dt = D.copy()
        for cols in others:
            if y is not None:           # whole blocks take the place of whole blocks, so that every block stays balanced in every alternative
                pr = np.zeros(S, dtype=np.int64)
                to = rs.randperm(n_blocks)
                for b in range(1, n_blocks + 1):
                    src = np.flatnonzero(y == to[b - 1])
                    pr[y == b] = src[rs.randperm(S // n_blocks) - 1]
            else:
                pr = rs.randperm(S) - 1
            Dt[:, cols] = own[pr]
        bad = int(np.count_nonzero(~rowok(C, Dt)) + np.count_nonzero(dups(C, Dt)))
        if Mm.type == "mnl":
            It = rowinfo(Mm, _X(Mm, Dt), at_means).sum(axis=0)
            f = float(crit(It[None], Mfix, "d")[0][0])
        else:
            f = 0.0
        # first a design that identifies the model, then few tasks that break the constraints, then the D-error
        score = [float(not math.isfinite(f)), float(bad), f]
        if trace is not None:
            trace.append(score)
        for a, b in zip(score, best_score):
            if a != b:
                if a < b:
                    best_score = score
                    d_best = Dt
                break
    return d_best


def orthcols(C, kind: str) -> Tuple[List[np.ndarray], np.ndarray]:
    """Design columns that form the orthogonal array: ``(groups, array_cols)`` (dd_orthcols).

    simultaneous: one group with all columns; all of them are in the array.
    sequential: one group per alternative with attributes, the first one with
    the scenario variables in front; the array holds the first group, and the
    other alternatives take its columns in another row order. That needs the
    same numbers of levels in every alternative: otherwise
    ``dce:orthogonal:type`` is raised. Used by ``orthogonal``, and by
    ``check`` so that the check refuses what the construction would refuse.
    """
    K = C.K
    if kind == "simultaneous":
        return [np.arange(K)], np.arange(K)
    col_alt = np.asarray(C.colAlt)
    L = np.asarray(C.L, dtype=np.int64)
    # alternatives with attributes; the first one carries the scenario variables
    alts_with: list = []
    for a in col_alt[col_alt >= 0].tolist():
        if a not in alts_with:
            alts_with.append(a)
    if not alts_with:
        raise DceError("orthogonal:type", "A sequential orthogonal design needs alternatives with attributes.")
    groups = [np.flatnonzero(col_alt == a) for a in alts_with]
    groups[0] = np.concatenate([np.flatnonzero(col_alt < 0), groups[0]])
    array_cols = groups[0]
    first = L[groups[0][col_alt[groups[0]] >= 0]]
    for a in range(1, len(groups)):
        if not np.array_equal(L[groups[a]], first):
            raise DceError("orthogonal:type", "A sequential orthogonal design needs the same numbers of levels in every alternative "
                           "(alternative %s differs). Use 'Type', 'simultaneous'.", C.altNames[alts_with[a]])
    return groups, array_cols


def _base_spec(spec: dict, rows: Any) -> dict:
    """The specification with a given number of rows and without what the construction sets itself (baseSpec)."""
    s = dict(spec)
    s["rows"] = rows
    s["balance"] = "none"
    for f in ("frequency", "blocks", "type", "start"):
        s.pop(f, None)
    return s


def _eval_spec(spec: dict, rows: Any, B: Any) -> dict:
    """The specification under which the design is evaluated: its rows, and its blocks when there are several (evalSpec)."""
    s = _base_spec(spec, rows)
    if B > 1:
        s["blocks"] = B
    return s
