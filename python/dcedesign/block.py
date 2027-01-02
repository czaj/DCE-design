"""Blocks of a design. Port of dce_block.m (port_notes/blocking_full_orthogonal.md, section 1).

``block(X, B)`` assigns the S rows (choice tasks) of a design to B blocks of
fixed sizes so that every block shows the levels of every design column as
evenly as possible, and ``block(X, B, Evaluate=y)`` scores a given blocking.
The criterion is that of Bliemer, Hess, Collins & Amaris (2026), "On the
blocking of non-orthogonal experimental designs for choice experiments",
ITLS-WP-26-22: the sum over blocks and column groups of the squared
coefficient of variation of relative level frequencies, h^2, reported as
Psi = (1 - h/hmax)*100.

Conventions of the Python package (python/PLAN.md, section 4.1):

* column indices are 0-based: ``Groups`` (lists of columns), ``Extremes``,
  ``out['grouping']['groups']``, ``out['grouping']['dropped']``; so is
  ``Level`` in ``out['counts']``, an index into ``out['levels'][k]``;
* labels for people are 1-based, as in MATLAB: the blocks in ``y``,
  ``Evaluate`` and the ``Block`` columns, ``Solution`` in the candidates, the
  default names ``X1..XK`` and the column numbers in the group warnings;
* tables are dicts of columns; MATLAB's ``[]`` is ``None``;
* ``Info['X']`` is [S, J, P], the layout of ``regressors.X``.

Error identifiers are MATLAB's, ``dce_block:<what>`` (not ``dce:<area>:<what>``
as in the rest of the toolbox).

A search does not return MATLAB's blocks for the same seed (other random
numbers); it returns blocks that are as good, and the same ones every time
for a seed. Everything else is a deterministic function of the design and the
blocks and agrees with MATLAB to rounding.

``blocking_summary(out, extreme_columns)`` builds ``result['blocking']`` as
dce_design, dce_full and dce_orthogonal do.
"""
from __future__ import annotations

import math
import time
import warnings
from dataclasses import dataclass, field
from typing import Any, Mapping, Optional, Sequence

import numpy as np
from scipy.linalg import lapack

from . import rng as _rng
from ._matlab import is_bool, is_number, make_unique_strings, make_valid_name, mround
from .errors import DceError
from .measures import rcond

_OPTIONS = ("BlockSizes", "Groups", "Names", "RequireAll", "Extremes", "Restarts", "Iterations", "AcceptEqual", "Polish",
            "Info", "Select", "Tolerance", "Evaluate", "Seed", "Verbose")
_DEFAULTS = {"BlockSizes": None, "Groups": None, "Names": None, "RequireAll": True, "Extremes": None, "Restarts": None,
             "Iterations": None, "AcceptEqual": True, "Polish": None, "Info": None, "Select": "", "Tolerance": 1,
             "Evaluate": None, "Seed": 1, "Verbose": True}
_TOL = 1e-9             # a change of h^2 below this is no change (dce_block.m, tol)
_CHUNK = 4096           # random task numbers are drawn in chunks of this size; part of the algorithm: do not change
_CANDIDATES = (("Solution", np.int64), ("Psi", float), ("PsiWithin", float), ("AbsentRequired", np.int64),
               ("WorstLOBOratio", float), ("MaxShareDeviation", float), ("Restarts", np.int64), ("Chosen", bool))


class BlockWarning(UserWarning):
    """A warning of ``block`` with MATLAB's identifier (``dce_block:info``) in ``identifier``."""

    def __init__(self, ident: str, message: str) -> None:
        super().__init__(message)
        self.identifier = ident
        self.message = message


def _err(what: str, message: str, *args: object) -> DceError:
    """An error with MATLAB's identifier of this function: ``dce_block:<what>``."""
    e = DceError("block:" + what, message, *args)
    e.identifier = "dce_block:" + what
    return e


@dataclass
class Grouping:
    """Column groups of a design and the level index of every entry (makeGrouping in dce_block.m)."""

    Z: np.ndarray                   # int [S, K]: level index 0..L-1 in the level set of the column's group; -1 in dropped columns
    colGroup: np.ndarray            # int [K]: group of every column, -1 = dropped (constant)
    cols: list = field(default_factory=list)        # per group: its columns (0-based)
    L: np.ndarray = None            # int [M]: levels of every group
    gsize: np.ndarray = None        # int [M]: columns of every group
    levels: list = field(default_factory=list)      # per group: sorted level values
    dropped: np.ndarray = None      # int: constant columns
    warn: list = field(default_factory=list)
    M: int = 0
    Lmax: int = 1
    active: np.ndarray = None       # int: columns that are not constant


# ============================================================================= the public function
def block(X: Any, B: int, **options: Any):
    """Balanced blocking of a choice-experiment design (dce_block).

    ``y, out = block(X, B)`` assigns the S rows of X to B blocks of (nearly)
    equal size. X is [S, K] in wide format: one column per attribute per
    alternative, plus any scenario variables; entries are level values or
    codes (only their equality matters, and their order for ``Extremes``). X
    can also be a table, a dict from column name to column; a column of text
    is replaced by codes in the sorted order of its distinct values. y [S]
    holds block numbers 1..B (blocks of the same size are numbered in the
    order of their first rows); out holds the diagnostics.

    The search first minimises the number of (block, group, level) cells with
    zero count among cells that the block is large enough to fill, and only
    then h^2. Swaps that leave the objective unchanged are accepted to cross
    plateaus, and the restart solutions are polished by full pairwise sweeps.

    Options (names as in MATLAB, not case sensitive)
      BlockSizes   B block sizes (default: as equal as possible).
      Groups       column groups whose counts are pooled (across-alternative
                   balance for generic attributes): a list of lists of column
                   indices, or K group ids. Default: every column on its own.
      Names        K column names (default: the names of the table, or X1..XK).
      RequireAll   True (default): minimise absent levels first.
      Extremes     indices of numeric columns whose lowest and highest level
                   must appear in every block, in each of these columns also
                   when Groups pools them.
      Restarts     random starts (default 100 for B <= 4, 20 for B <= 20, 5 otherwise).
      Iterations   random swap proposals per start (default keeps a total
                   budget of 100*max(2000, 10*S) proposals).
      AcceptEqual  accept swaps that leave the objective unchanged (default True).
      Polish       sweep all pairs of tasks until no swap improves (default
                   True when S <= 300); all restart solutions when S <= 60,
                   otherwise the 10 best.
      Info         for MNL information diagnostics: a dict with ``X`` [S, J, P]
                   (coded attributes of each task and alternative, as they
                   enter utility), ``beta`` [P] (priors) and optionally
                   ``avail`` [S, J] (availability).
      Select       'balance' (default without Info) or 'info' (default with
                   Info). With 'info', among the distinct restart solutions
                   with the fewest absent levels and Psi within Tolerance of
                   the best, the one whose worst leave-one-block-out D-error
                   is smallest.
      Tolerance    percentage points of Psi that may be traded for
                   information with Select 'info' (default 1).
      Evaluate     an existing blocking [S] with labels 1..B to evaluate
                   without searching. Labels are kept as given.
      Seed         seed of the random streams (default 1).
      Verbose      print a summary (default True).

    Main fields of out (names and order as in MATLAB)
      Psi, h, hmax    balance under Groups
      PsiWithin       balance with every column on its own
      PsiBound        upper bound on the attainable Psi
      absentRequired  number of absent cells the search tried to avoid
      absent          table of (block, column, level) never shown in a block
      counts          level counts by block and level index
      extremes        lowest/highest level present per block (Extremes)
      CramerV         Cramer's V of the block-by-level table of each group
      corrNgene       correlation criterion of Ngene, for comparison only
      designBalanced  True if every column is level balanced overall
      info            MNL diagnostics (with Info), else None
      candidates      distinct restart solutions and their criteria
      search          settings, seed and timing

    Raises ``DceError`` with the identifiers ``dce_block:names``, ``nan``,
    ``B``, ``evaluate``, ``sizes``, ``groups``, ``constant``, ``extremes``,
    ``info``, ``select``, ``options`` (MATLAB's), ``dce_block:X`` for a design
    that is not a matrix or a table, and ``dce:options:unknown``,
    ``dce:options:value``.
    """
    t0 = time.perf_counter()
    o = _options(options)
    if not _empty(o["Restarts"]):
        v = _scalar(o["Restarts"])
        if not _int_like(v) or v < 1:
            raise _err("options", "Restarts must be a whole number of at least 1.")
    if not _empty(o["Iterations"]):
        v = _scalar(o["Iterations"])
        if not _int_like(v) or v < 0:
            raise _err("options", "Iterations must be a whole number of at least 0.")
    if not (is_number(B) and math.isfinite(B) and B >= 2 and B == math.floor(B)):
        raise _err("B", "B must be a whole number of at least 2.")
    B = int(B)

    # ---- design values
    V, names, is_num = _to_values(X, o["Names"])
    S, K = V.shape
    if np.isnan(V).any():
        raise _err("nan", "X contains NaN. Use wide format (one column per attribute per alternative) and drop columns that do not apply.")
    if B > S:
        raise _err("B", "B (%d) exceeds the number of tasks (%d).", B, S)

    # ---- block sizes
    evaluate_only = not _empty(o["Evaluate"])
    if evaluate_only:
        try:
            y0 = np.asarray(o["Evaluate"], dtype=float).ravel(order="F")
        except (TypeError, ValueError):
            y0 = np.zeros(0)
        if y0.size != S or np.any((y0 < 1) | (y0 != np.round(y0))) or y0.max() != B:
            raise _err("evaluate", "Evaluate must be S-by-1 with labels 1..B.")
        y0 = y0.astype(np.int64) - 1
        Sb = np.bincount(y0, minlength=B)
        if np.any(Sb == 0):
            raise _err("evaluate", "Some block in Evaluate is empty.")
    elif _empty(o["BlockSizes"]):
        Sb = np.full(B, S // B, dtype=np.int64)
        Sb[: S - int(Sb.sum())] += 1
    else:
        try:
            sb = np.asarray(o["BlockSizes"], dtype=float).ravel(order="F")
        except (TypeError, ValueError):
            sb = np.zeros(0)
        if sb.size != B or sb.sum() != S or np.any((sb < 1) | (sb != np.round(sb))):
            raise _err("sizes", "BlockSizes must be B positive integers summing to S.")
        Sb = sb.astype(np.int64)

    # ---- groupings
    gid = _parse_groups(o["Groups"], K)
    G = _make_grouping(V, gid)
    Gw = _make_grouping(V, np.arange(K))
    if G.M == 0:
        raise _err("constant", "All design columns are constant.")
    grouped = bool(np.any(G.gsize > 1))

    # ---- cells that must not be empty
    ext = _columns(o["Extremes"], K, "extremes", "Extremes must be column indices.")
    ext = np.unique(ext)
    if np.any(~is_num[ext]):
        raise _err("extremes", "Extremes columns must be numeric (ordered levels).")
    ext_group = np.zeros(G.M, dtype=bool)
    ext_group[G.colGroup[ext[G.colGroup[ext] >= 0]]] = True
    # A column of a pooled group that is named in Extremes is counted once more on
    # its own, with weight 0 in the balance: its lowest and highest level are then
    # required in that column, not just somewhere in its group.
    Gs = G
    own = ext[(G.colGroup[ext] >= 0) & (Gw.colGroup[ext] >= 0)]
    own = own[G.gsize[G.colGroup[own]] > 1]
    if own.size:
        Gs = _make_grouping(np.column_stack([V, V[:, own]]), np.concatenate([gid, gid.max() + 1 + np.arange(own.size)]))
    req = _required_cells(G, Gs, Sb, B, bool(o["RequireAll"]), ext_group)
    W = Gs.L[None, :] / np.outer(Sb.astype(float) ** 2, Gs.gsize.astype(float) ** 2)       # [B, M] weights
    W[:, G.M:] = 0.0

    # ---- MNL information (optional)
    have_info = not _empty(o["Info"])
    Is = Ifull = xs = None
    P = 0
    if have_info:
        Is, Ifull, P, xs = _mnl_info(o["Info"], S)
        if _logdet_pd(Ifull, xs) == -math.inf:
            warnings.warn(BlockWarning("dce_block:info", "The full design does not identify all parameters at these priors; "
                                       "information diagnostics skipped."), stacklevel=2)
            have_info = False
    sel = "" if o["Select"] is None else str(o["Select"]).strip().lower()
    if sel not in ("", "balance", "info"):
        raise _err("select", "Select must be 'balance' or 'info'.")
    if sel == "":
        sel = "info" if have_info else "balance"
    if sel == "info" and not have_info:
        sel = "balance"

    # ---- search
    R, n_iter, do_polish, tolerance, seed = _search_settings(o, S, B)
    cand = {name: np.zeros(0, dtype=kind) for name, kind in _CANDIDATES}        # no search: a table without rows
    restart_psi = np.zeros(0)
    if evaluate_only:
        y = y0
    else:
        finals, fmiss, fh2 = _search(G, Gs, B, Sb, W, req, R, n_iter, bool(o["AcceptEqual"]), do_polish, seed)
        restart_psi = 100 * (1 - np.sqrt(fh2) / math.sqrt(B * int(np.sum(G.L - 1))))

        # distinct solutions, in the order in which the restarts found them
        first: dict = {}
        ic = np.zeros(R, dtype=np.int64)
        for r in range(R):
            ic[r] = first.setdefault(finals[r].tobytes(), len(first))
        nc = len(first)
        ia = np.array([int(np.flatnonzero(ic == j)[0]) for j in range(nc)])
        c_miss = fmiss[ia]
        c_psi = restart_psi[ia]
        c_count = np.bincount(ic, minlength=nc)
        c_worst = np.full(nc, np.nan)
        c_share = np.full(nc, np.nan)
        c_psiw = np.array([_balance_stats(Gw, finals[i], Sb, B)["Psi"] for i in ia])
        in_best = c_miss == c_miss.min()
        best_psi = c_psi[in_best].max()
        if sel == "info":
            pool = np.flatnonzero(in_best & (c_psi >= best_psi - tolerance - 1e-9))
        else:
            pool = np.flatnonzero(in_best & (c_psi >= best_psi - 1e-9))
        if have_info:
            for j in range(nc):
                st = _info_stats(Is, Ifull, finals[ia[j]], B, P, xs)
                c_worst[j] = np.max(st["LOBOratio"])
                c_share[j] = np.max(np.abs(st["share"] - Sb / S))
        # ties are broken by within-alternative balance (matters for pooled groups), then by the order of the restarts
        if sel == "info":
            k = np.lexsort((-c_psiw[pool], -c_psi[pool], c_worst[pool]))
        else:
            k = np.argsort(-c_psiw[pool], kind="stable")
        pick = int(pool[k[0]])
        y = finals[ia[pick]]
        order = np.lexsort((-c_psi, c_miss))
        cand = {"Solution": (np.arange(nc) + 1)[order], "Psi": c_psi[order], "PsiWithin": c_psiw[order],
                "AbsentRequired": c_miss[order], "WorstLOBOratio": c_worst[order], "MaxShareDeviation": c_share[order],
                "Restarts": c_count[order], "Chosen": (np.arange(nc) == pick)[order]}

    # ---- diagnostics
    stG = _balance_stats(G, y, Sb, B)
    stW = _balance_stats(Gw, y, Sb, B)
    out: dict = {}
    out["y"] = y + 1
    out["blockSizes"] = Sb.copy()
    out["Psi"] = stG["Psi"]
    out["h"] = stG["h"]
    out["hmax"] = stG["hmax"]
    out["PsiWithin"] = stW["Psi"]
    out["PsiBound"] = _psi_bound(G, Sb, B)
    out["PsiWithinBound"] = _psi_bound(Gw, Sb, B)
    out["absentRequired"] = int(np.count_nonzero(req & (_count_cells(Gs, y, B) == 0)))
    out["grouping"] = {"groups": [c.copy() for c in G.cols], "levels": [v.copy() for v in G.levels], "dropped": G.dropped.copy()}
    out["names"] = list(names)
    out["levels"] = [Gw.levels[Gw.colGroup[k]].copy() if Gw.colGroup[k] >= 0 else np.zeros(0) for k in range(K)]
    out["CramerV"] = stG["V"]

    # counts by block and level (within-alternative)
    Lw = Gw.Lmax
    cnt = np.full((B * Lw, Gw.active.size), np.nan)
    for j, k in enumerate(Gw.active):
        m = Gw.colGroup[k]
        for b in range(B):
            cnt[b * Lw: b * Lw + Gw.L[m], j] = stW["C"][b, m, : Gw.L[m]]
    vn = make_unique_strings([make_valid_name(names[k]) for k in Gw.active], ["Block", "Level"])
    counts = {"Block": np.repeat(np.arange(1, B + 1), Lw), "Level": np.tile(np.arange(Lw), B)}
    for j, name in enumerate(vn):
        counts[name] = cnt[:, j].copy()
    out["counts"] = counts

    # absent levels (within-alternative)
    ab_block, ab_col, ab_level, ab_avoid = [], [], [], []
    for k in Gw.active:
        m = Gw.colGroup[k]
        Cm = stW["C"][:, m, :]
        large = Sb >= Gw.L[m]                   # blocks that can show every level
        for b in range(B):
            for lv in range(Gw.L[m]):
                if Cm[b, lv] == 0:
                    # a level that occurs in T tasks is absent from all but T of the
                    # large blocks at least: so many absences are not avoidable
                    nth = int(np.count_nonzero((Cm[: b + 1, lv] == 0) & large[: b + 1]))
                    ab_block.append(b + 1)
                    ab_col.append(names[k])
                    ab_level.append(Gw.levels[m][lv])
                    ab_avoid.append(bool(large[b]) and nth > int(np.count_nonzero(large)) - int(Cm[:, lv].sum()))
    out["absent"] = {"Block": np.array(ab_block, dtype=np.int64), "Column": ab_col, "Level": np.array(ab_level, dtype=float),
                     "Avoidable": np.array(ab_avoid, dtype=bool)}

    # extremes
    ex_block, ex_col, ex_low, ex_high = [], [], [], []
    for k in ext:
        m = Gw.colGroup[k]
        if m < 0:
            continue
        for b in range(B):
            z = Gw.Z[y == b, k]
            ex_block.append(b + 1)
            ex_col.append(names[k])
            ex_low.append(bool(np.any(z == 0)))
            ex_high.append(bool(np.any(z == Gw.L[m] - 1)))
    out["extremes"] = {"Block": np.array(ex_block, dtype=np.int64), "Column": ex_col, "HasLowest": np.array(ex_low, dtype=bool),
                       "HasHighest": np.array(ex_high, dtype=bool)}

    # Ngene's correlation criterion (eq. 5 of the paper), for comparison
    r2 = [_corr(Gw.Z[:, k] + 1.0, y + 1.0) ** 2 for k in Gw.active]
    out["corrNgene"] = math.sqrt(float(np.mean(r2)))

    # overall level balance of the design
    bal = True
    for k in Gw.active:
        t = np.bincount(Gw.Z[:, k], minlength=Gw.L[Gw.colGroup[k]])
        bal = bal and bool(np.all(t == t[0]))
    out["designBalanced"] = bal

    out["info"] = _info_stats(Is, Ifull, y, B, P, xs) if have_info else None
    out["candidates"] = cand
    out["search"] = {"evaluateOnly": evaluate_only, "restarts": R, "iterations": n_iter, "polish": do_polish,
                     "acceptEqual": bool(o["AcceptEqual"]), "select": sel, "tolerance": tolerance, "seed": seed,
                     "restartPsi": restart_psi, "groupWarnings": list(G.warn), "seconds": time.perf_counter() - t0}
    if o["Verbose"]:
        _print_summary(out, S, K, B, grouped, G)
    return out["y"].copy(), out


def blocking_summary(out: dict, extreme_columns: Sequence[str] = ()) -> dict:
    """``result['blocking']`` from the diagnostics of ``block``, as dce_design, dce_full and dce_orthogonal build it.

    extreme_columns: the names of the columns that were passed as ``Extremes``.
    ``informationShare`` and ``leaveOneBlockOut`` are None without ``Info``.
    """
    ex = out["extremes"]
    info = out["info"]
    return {"Psi": out["Psi"], "PsiBound": out["PsiBound"], "absentLevels": len(out["absent"]["Block"]),
            "absentAvoidable": int(np.count_nonzero(out["absent"]["Avoidable"])), "blockSizes": out["blockSizes"].copy(),
            "extremeColumns": list(extreme_columns),
            "extremesOK": bool(len(ex["Block"]) == 0 or np.all(ex["HasLowest"] & ex["HasHighest"])),
            "informationShare": None if info is None else info["share"].copy(),
            "leaveOneBlockOut": None if info is None else info["LOBOratio"].copy()}


# ============================================================================= arguments
def _empty(v: Any) -> bool:
    """MATLAB's isempty for an option: not given, or without elements."""
    if v is None:
        return True
    if isinstance(v, (str, bytes, Mapping)):
        return len(v) == 0
    try:
        return np.size(v) == 0
    except Exception:
        return False


def _options(options: Mapping[str, Any]) -> dict:
    o = dict(_DEFAULTS)
    for name, value in options.items():
        hit = [n for n in _OPTIONS if n.lower() == str(name).lower()]
        if not hit:
            raise DceError("options:unknown", "Unknown option '%s'. Options: %s.", name, ", ".join(_OPTIONS))
        o[hit[0]] = value
    return o


def _int_like(v: Any) -> bool:
    return is_number(v) and math.isfinite(v) and v == math.floor(v)


def _search_settings(o: dict, S: int, B: int):
    """Restarts, iterations, polish, tolerance and seed as numbers, with MATLAB's defaults.

    ``Restarts`` and ``Iterations`` were checked when the options were read
    (``dce_block:options``, as in MATLAB); for the others MATLAB has no
    check, and a value that cannot be used is ``dce:options:value`` here.
    """
    R = o["Restarts"]
    if _empty(R):
        R = 100 if B <= 4 else (20 if B <= 20 else 5)
    else:
        R = _scalar(R)
        if not _int_like(R) or R < 1:
            raise DceError("options:value", "Option Restarts must be a positive integer.")
        R = int(R)
    n_iter = o["Iterations"]
    if _empty(n_iter):
        n_iter = int(mround(100 * max(2000, 10 * S) / R))
    else:
        n_iter = _scalar(n_iter)
        if not _int_like(n_iter) or n_iter < 0:
            raise DceError("options:value", "Option Iterations must be a non-negative integer.")
        n_iter = int(n_iter)
    do_polish = S <= 300 if _empty(o["Polish"]) else bool(_scalar(o["Polish"]))
    tolerance = _scalar(o["Tolerance"])
    if not (is_number(tolerance) or is_bool(tolerance)) or math.isnan(tolerance):
        raise DceError("options:value", "Option Tolerance must be a number.")
    seed = _scalar(o["Seed"])
    if not _int_like(seed) or seed < 0:
        raise DceError("options:value", "Option Seed must be a non-negative integer.")
    return R, n_iter, bool(do_polish), float(tolerance), int(seed)


def _scalar(v: Any) -> Any:
    """A list or an array of one element counts as that element (MATLAB has no such difference)."""
    if isinstance(v, np.ndarray) and v.size == 1:
        return v.ravel()[0].item()
    if isinstance(v, (list, tuple)) and len(v) == 1:
        return v[0]
    if isinstance(v, np.generic):
        return v.item()
    return v


def _to_values(X: Any, names: Any):
    """The design as numbers [S, K], the column names and which columns are numeric (toValues)."""
    if isinstance(X, Mapping):
        keys = list(X.keys())
        cols = []
        for key in keys:
            a = np.asarray(X[key])
            if a.ndim != 1:
                a = a.reshape(-1) if a.ndim == 2 and 1 in a.shape else a
            if a.ndim != 1:
                raise _err("X", "Every column of a design table must be a list of values, one per task.")
            cols.append(a)
        if len({a.size for a in cols}) > 1:
            raise _err("X", "The columns of a design table must have the same number of rows.")
        K = len(cols)
        S = cols[0].size if K else 0
        V = np.zeros((S, K))
        is_num = np.zeros(K, dtype=bool)
        if _empty(names):
            names = [str(key) for key in keys]
        for k, a in enumerate(cols):
            if a.dtype.kind in "biuf":
                V[:, k] = a.astype(float)
                is_num[k] = True
            else:
                try:
                    _, code = np.unique(a, return_inverse=True)
                except TypeError:
                    _, code = np.unique(a.astype(str), return_inverse=True)
                V[:, k] = np.asarray(code).ravel() + 1          # codes 1..n in the sorted order of the distinct values
    else:
        try:
            V = np.array(X, dtype=float)
        except (TypeError, ValueError):
            raise _err("X", "X must be a matrix of level values with one row per task, or a table (a dict of columns).") from None
        if V.ndim == 1:
            V = V[:, None]                      # one design column
        if V.ndim != 2:
            raise _err("X", "X must be a matrix of level values with one row per task, or a table (a dict of columns).")
        K = V.shape[1]
        is_num = np.ones(K, dtype=bool)
        if _empty(names):
            names = ["X%d" % (k + 1) for k in range(K)]
    names = [names] if isinstance(names, str) else [str(n) for n in np.asarray(names, dtype=object).ravel()]
    if len(names) != K:
        raise _err("names", "Names must have one entry per column.")
    return V, names, is_num


def _columns(v: Any, K: int, what: str, message: str) -> np.ndarray:
    """Column indices (0-based) from an option; anything else is the error ``dce_block:<what>``."""
    if _empty(v):
        return np.zeros(0, dtype=np.int64)
    try:
        a = np.asarray(v)
        if a.dtype.kind not in "iuf":
            raise TypeError
        a = a.astype(float).ravel(order="F")
    except (TypeError, ValueError):
        raise _err(what, message) from None
    if np.any(~((a >= 0) & (a < K) & (a == np.round(a)))):
        raise _err(what, message)
    return a.astype(np.int64)


def _parse_groups(Gr: Any, K: int) -> np.ndarray:
    """A group id for every column (parseGroups). Columns that no list names get groups of their own."""
    if _empty(Gr):
        return np.arange(K)
    is_cells = not isinstance(Gr, np.ndarray) and any(isinstance(c, (list, tuple, np.ndarray)) for c in Gr)
    if is_cells:
        gid = np.full(K, -1, dtype=np.int64)
        for m, c in enumerate(Gr):
            c = _columns(np.atleast_1d(np.asarray(c)), K, "groups", "Groups must contain column indices.")
            if np.any(gid[c] >= 0):
                raise _err("groups", "A column appears in more than one group.")
            gid[c] = m
        un = np.flatnonzero(gid < 0)
        gid[un] = len(Gr) + np.arange(un.size)
        return gid
    ids = np.asarray(Gr).ravel(order="F")
    if ids.size != K:
        raise _err("groups", "A group-id vector must have one entry per column.")
    _, first, inverse = np.unique(ids, return_index=True, return_inverse=True)
    rank = np.empty(first.size, dtype=np.int64)
    rank[np.argsort(first, kind="stable")] = np.arange(first.size)          # numbered by first appearance
    return rank[np.asarray(inverse).ravel()]


def _make_grouping(V: np.ndarray, gid: np.ndarray) -> Grouping:
    """Level indices of every column within its group; constant groups are dropped (makeGrouping)."""
    S, K = V.shape
    G = Grouping(Z=np.full((S, K), -1, dtype=np.int64), colGroup=np.full(K, -1, dtype=np.int64))
    Ls, gs, dropped = [], [], []
    seen = []
    for g in gid:                           # groups in the order in which their first column appears
        if g not in seen:
            seen.append(g)
    m = 0
    for g in seen:
        cols = np.flatnonzero(gid == g)
        lev = np.unique(V[:, cols])
        if lev.size < 2:
            dropped.extend(cols.tolist())
            continue
        for k in cols:
            G.Z[:, k] = np.searchsorted(lev, V[:, k])
            nk = np.unique(V[:, k]).size
            if cols.size > 1 and nk < lev.size:
                G.warn.append("column %d uses %d of the %d levels of its group" % (k + 1, nk, lev.size))
        G.colGroup[cols] = m
        G.cols.append(cols)
        Ls.append(lev.size)
        gs.append(cols.size)
        G.levels.append(lev)
        m += 1
    G.L = np.array(Ls, dtype=np.int64)
    G.gsize = np.array(gs, dtype=np.int64)
    G.dropped = np.array(dropped, dtype=np.int64)
    G.M = m
    G.Lmax = int(max(Ls + [1]))
    G.active = np.flatnonzero(G.colGroup >= 0)
    return G


def _required_cells(G: Grouping, Gs: Grouping, Sb: np.ndarray, B: int, require_all: bool, ext_group: np.ndarray) -> np.ndarray:
    """Cells (block, group, level) that must not be empty; bool [B, Ms, Lmax]."""
    req = np.zeros((B, Gs.M, Gs.Lmax), dtype=bool)
    for m in range(Gs.M):
        for b in range(B):
            n = Sb[b] * Gs.gsize[m]
            if require_all and m < G.M and n >= Gs.L[m]:
                req[b, m, : Gs.L[m]] = True
            if (m >= G.M or ext_group[m]) and n >= 2:
                req[b, m, [0, Gs.L[m] - 1]] = True
    return req


# ============================================================================= counts and balance
def _count_cells(G: Grouping, y: np.ndarray, B: int) -> np.ndarray:
    """Counts C[b, m, l] of level l of group m in block b (countCells); y holds blocks 0..B-1."""
    C = np.zeros((B, G.M, G.Lmax), dtype=np.int64)
    for k in G.active:
        np.add.at(C, (y, G.colGroup[k], G.Z[:, k]), 1)
    return C


def _h2(G: Grouping, C: np.ndarray, Sb: np.ndarray, M: Optional[int] = None) -> float:
    """h^2 of the counts C over the first M groups: sum over (block, group) of L*sum(C^2)/n^2 - 1.

    MATLAB computes sum(w .* sum(C.^2, 3)) - B*M and cuts the result at 0; the
    difference of two numbers near B*M leaves rounding errors of 1e-15, which
    after the square root are 1e-8 in h. Here every term is formed from whole
    numbers, (L*sum(C^2) - n^2)/n^2, which is zero exactly when the block is
    balanced, and the terms are added exactly (fsum): blockings with the same
    counts have the same h, whatever the order of the blocks and groups.
    """
    M = G.M if M is None else M
    terms = []
    for m in range(M):
        L = int(G.L[m])
        for b in range(C.shape[0]):
            n = int(Sb[b]) * int(G.gsize[m])
            q = int(np.dot(C[b, m], C[b, m]))
            terms.append((L * q - n * n) / (n * n))
    return max(math.fsum(terms), 0.0)


def _balance_stats(G: Grouping, y: np.ndarray, Sb: np.ndarray, B: int) -> dict:
    """h^2, h, hmax, Psi, the counts and Cramer's V of every group (balanceStats)."""
    C = _count_cells(G, y, B)
    st: dict = {}
    st["h2"] = _h2(G, C, Sb)
    st["h"] = math.sqrt(st["h2"])
    st["hmax"] = math.sqrt(B * int(np.sum(G.L - 1)))
    st["Psi"] = 100 * (1 - st["h"] / st["hmax"])
    st["C"] = C
    st["V"] = np.zeros(G.M)
    for m in range(G.M):
        T = C[:, m, : G.L[m]].astype(float)
        N = T.sum()
        E = np.outer(T.sum(axis=1), T.sum(axis=0)) / N
        ok = E > 0
        chi2 = float(np.sum((T[ok] - E[ok]) ** 2 / E[ok]))
        st["V"][m] = math.sqrt(chi2 / (N * (min(B, int(G.L[m])) - 1)))
    return st


def _psi_bound(G: Grouping, Sb: np.ndarray, B: int) -> float:
    """Upper bound on Psi (psiBound).

    Per group, the larger of (a) the most even integer split of each block's
    level slots and (b) the best split of the design's level totals over the
    blocks in real numbers (for equal blocks the proportional one). Both relax
    the problem. The same numbers as in MATLAB, written with whole-number
    numerators so that a bound that is attained is attained exactly (see _h2).
    """
    LB = []
    for m in range(G.M):
        L = int(G.L[m])
        g = int(G.gsize[m])
        n = [int(s) * g for s in Sb]
        lb_int = []
        for nb in n:
            q, r = divmod(nb, L)
            lb_int.append((L * (r * (q + 1) ** 2 + (L - r) * q * q) - nb * nb) / (nb * nb))
        lb_int = math.fsum(lb_int)
        T = np.zeros(L, dtype=np.int64)
        for k in G.cols[m]:
            T += np.bincount(G.Z[:, k], minlength=L)
        tot = int(T.sum())
        num = L * int(np.dot(T, T)) - tot * tot             # L * sum((T - mean(T))^2), a whole number
        if all(nb == n[0] for nb in n):
            lb_cont = B * num / (tot * tot)
        else:           # the split with the smallest h^2: deviations from balance in proportion to n^2, not to n
            lb_cont = num / sum(nb * nb for nb in n)
        LB.append(max(lb_int, lb_cont, 0.0))
    return 100 * (1 - math.sqrt(math.fsum(LB)) / math.sqrt(B * int(np.sum(G.L - 1))))


def _corr(x: np.ndarray, y: np.ndarray) -> float:
    """Pearson correlation of two columns, with the operations of MATLAB's corrcoef."""
    n = x.size
    xc = x - x.sum() / n
    yc = y - y.sum() / n
    c = float(xc @ yc) / (n - 1)
    r = c / math.sqrt(float(xc @ xc) / (n - 1)) / math.sqrt(float(yc @ yc) / (n - 1))
    return max(min(r, 1.0), -1.0)


# ============================================================================= the search
def _search(G: Grouping, Gs: Grouping, B: int, Sb: np.ndarray, W: np.ndarray, req: np.ndarray, R: int, n_iter: int,
            accept_equal: bool, do_polish: bool, seed: int):
    """R random starts, each improved by random exchanges of two tasks of different blocks, then polished.

    Returns finals [R, S] (blocks 0..B-1 with canonical labels), fmiss [R] and
    fh2 [R]. The loops work on Python lists: a proposal touches a handful of
    cells, and calls into numpy would cost more than the arithmetic.
    """
    S = Gs.Z.shape[0]
    Lmax = Gs.Lmax
    ncell = Gs.M * Lmax
    # a cell (group m, level l) has the code m*Lmax + l; a task is the tuple of the codes of its active columns
    code = Gs.colGroup[Gs.active][None, :] * Lmax + Gs.Z[:, Gs.active]
    codes = [tuple(row) for row in code.tolist()]
    Wc = np.repeat(W, Lmax, axis=1).tolist()                    # [B][ncell]
    Rq = req.reshape(B, ncell).tolist()
    dup = bool(np.any(G.gsize > 1))                             # pooled groups: two columns of a task can touch the same cell
    labels = np.repeat(np.arange(B), Sb).tolist()
    const = B * G.M

    finals = []
    start_miss = []
    start_h2 = []
    for r in range(R):
        gen = _rng.stream(seed, _rng.BLOCK, 0, r)
        y = [0] * S
        for i, s in enumerate(gen.permutation(S).tolist()):     # a random start with the exact block sizes
            y[s] = labels[i]
        C = _counts(y, codes, B, ncell)
        h2 = sum(w * c * c for b in range(B) for w, c in zip(Wc[b], C[b])) - const
        miss = sum(1 for b in range(B) for q, c in zip(Rq[b], C[b]) if q and c == 0)
        by, bh2, bmiss = y[:], h2, miss
        draw = _task_numbers(gen, S)
        for _ in range(n_iter):
            s1 = draw()
            b1 = y[s1]
            s2 = draw()
            while y[s2] == b1:                                  # a task of another block
                s2 = draw()
            b2 = y[s2]
            C1 = C[b1]
            C2 = C[b2]
            dm, dh, pairs = _swap_delta(codes[s1], codes[s2], C1, C2, Wc[b1], Wc[b2], Rq[b1], Rq[b2], dup)
            if pairs is None:
                continue
            if dm < 0 or (dm == 0 and (dh < -_TOL or (accept_equal and dh <= _TOL))):
                for a, c in pairs:
                    C1[a] -= 1
                    C1[c] += 1
                    C2[a] += 1
                    C2[c] -= 1
                y[s1] = b2
                y[s2] = b1
                h2 += dh
                miss += dm
                if miss < bmiss or (miss == bmiss and h2 < bh2 - _TOL):
                    by, bh2, bmiss = y[:], h2, miss
        finals.append(by)
        start_miss.append(bmiss)
        start_h2.append(bh2)

    if do_polish:
        if S <= 60:
            to_polish = range(R)
        else:
            to_polish = np.lexsort((start_h2, start_miss))[: min(10, R)].tolist()
        for r in to_polish:
            finals[r] = _polish_swaps(finals[r], codes, B, ncell, Wc, Rq, dup)

    F = np.array(finals, dtype=np.int64).reshape(R, S)
    fmiss = np.zeros(R, dtype=np.int64)
    fh2 = np.zeros(R)
    for r in range(R):
        C = _count_cells(Gs, F[r], B)
        fh2[r] = _h2(Gs, C, Sb, G.M)
        fmiss[r] = np.count_nonzero(req & (C == 0))
        F[r] = _canon_labels(F[r], Sb)
    return F, fmiss, fh2


def _task_numbers(gen: np.random.Generator, S: int):
    """A function that returns the next random task number 0..S-1 of a stream."""
    def chunks():
        while True:
            yield from gen.integers(0, S, size=_CHUNK).tolist()
    return chunks().__next__


def _counts(y: list, codes: list, B: int, ncell: int) -> list:
    C = [[0] * ncell for _ in range(B)]
    for s, b in enumerate(y):
        Cb = C[b]
        for a in codes[s]:
            Cb[a] += 1
    return C


def _swap_delta(c1: tuple, c2: tuple, C1: list, C2: list, W1: list, W2: list, R1: list, R2: list, dup: bool):
    """Change of (absent required cells, h^2) if a task with cells c1 and one with cells c2 exchange blocks (evalSwap).

    C1, W1, R1: counts, weights and required cells of the block of the first
    task; C2, W2, R2 of the second. Returns (dmiss, dh2, pairs); pairs lists,
    for every column in which the tasks differ, the cell of the first and of
    the second task, and is None when no count changes.
    """
    pairs = [(a, c) for a, c in zip(c1, c2) if a != c]
    if not pairs:
        return 0, 0.0, None
    dm = 0
    dh = 0.0
    if not dup:
        # every cell is touched once: (b1, a) and (b2, c) lose a task, (b1, c) and (b2, a) gain one
        for a, c in pairs:
            n1a = C1[a]
            n1c = C1[c]
            n2a = C2[a]
            n2c = C2[c]
            dh += W1[a] * (2 * (n1c - n1a) + 2) + W2[a] * (2 * (n2a - n2c) + 2)
            if R1[a] and n1a == 1:
                dm += 1
            if R1[c] and n1c == 0:
                dm -= 1
            if R2[a] and n2a == 0:
                dm -= 1
            if R2[c] and n2c == 1:
                dm += 1
        return dm, dh, pairs
    d: dict = {}                    # net change of every cell in the first block; the second block changes by the opposite
    for a, c in pairs:
        d[a] = d.get(a, 0) - 1
        d[c] = d.get(c, 0) + 1
    changed = False
    for a, v in d.items():
        if v:
            changed = True
            n1 = C1[a]
            n2 = C2[a]
            dh += W1[a] * ((n1 + v) ** 2 - n1 * n1) + W2[a] * ((n2 - v) ** 2 - n2 * n2)
            if R1[a]:
                dm += (n1 + v == 0) - (n1 == 0)
            if R2[a]:
                dm += (n2 - v == 0) - (n2 == 0)
    if not changed:
        return 0, 0.0, None
    return dm, dh, pairs


def _polish_swaps(y: list, codes: list, B: int, ncell: int, Wc: list, Rq: list, dup: bool, max_sweeps: int = 200) -> list:
    """Sweep all pairs of tasks and apply every exchange that improves, until a sweep finds none (polishSwaps)."""
    y = y[:]
    C = _counts(y, codes, B, ncell)
    S = len(y)
    improved = True
    sweeps = 0
    while improved and sweeps < max_sweeps:
        improved = False
        sweeps += 1
        for s1 in range(S - 1):
            c1 = codes[s1]
            for s2 in range(s1 + 1, S):
                b1 = y[s1]
                b2 = y[s2]
                if b1 == b2:
                    continue
                C1 = C[b1]
                C2 = C[b2]
                dm, dh, pairs = _swap_delta(c1, codes[s2], C1, C2, Wc[b1], Wc[b2], Rq[b1], Rq[b2], dup)
                if pairs is not None and (dm < 0 or (dm == 0 and dh < -_TOL)):
                    for a, c in pairs:
                        C1[a] -= 1
                        C1[c] += 1
                        C2[a] += 1
                        C2[c] -= 1
                    y[s1] = b2
                    y[s2] = b1
                    improved = True
    return y


def _canon_labels(y: np.ndarray, Sb: np.ndarray) -> np.ndarray:
    """Relabel blocks by first appearance, within classes of equal block size (canonLabels)."""
    B = len(Sb)
    new = [-1] * B
    used = [False] * B
    yc = np.empty_like(y)
    for s, b in enumerate(y.tolist()):
        if new[b] < 0:
            c = next(c for c in range(B) if Sb[c] == Sb[b] and not used[c])
            new[b] = c
            used[c] = True
        yc[s] = new[b]
    return yc


# ============================================================================= MNL information
def _mnl_info(Info: Any, S: int):
    """Information of every task Is [S, P, P], their sum, P and the size of every regressor (mnlInfo).

    xs: the largest absolute value of every regressor, so that ranks do not
    depend on the units in which an attribute is measured.
    """
    if not isinstance(Info, Mapping) or "X" not in Info or "beta" not in Info:
        raise _err("info", "Info needs fields X (S-by-J-by-P) and beta (P-by-1).")
    Xi = np.asarray(Info["X"], dtype=float)
    if Xi.ndim < 3:
        Xi = Xi.reshape(Xi.shape + (1,) * (3 - Xi.ndim))
    S2, J = Xi.shape[0], Xi.shape[1]
    Xi = Xi.reshape(S2, J, -1)
    P = Xi.shape[2]
    if S2 != S:
        raise _err("info", "Info.X must have one row per task (%d).", S)
    beta = np.asarray(Info["beta"], dtype=float).ravel(order="F")
    if beta.size != P:
        raise _err("info", "Info.beta must have %d elements.", P)
    if "avail" in Info and not _empty(Info["avail"]):
        avail = np.asarray(Info["avail"]).astype(bool).reshape(S, J)
    else:
        avail = np.ones((S, J), dtype=bool)
    Is = np.zeros((S, P, P))
    with np.errstate(all="ignore"):
        for s in range(S):
            Xs = Xi[s]
            a = avail[s]
            v = Xs @ beta
            e = np.zeros(J)
            if a.any():
                e[a] = np.exp(v[a] - np.max(v[a]))
            pr = e / e.sum()
            Is[s] = Xs.T @ (np.diag(pr) - np.outer(pr, pr)) @ Xs
    Ifull = Is.sum(axis=0)
    xs = np.max(np.abs(Xi.reshape(S * J, P)), axis=0) if S * J else np.zeros(P)
    xs[~(xs > 0)] = 1.0
    return Is, Ifull, P, xs


def _rank(A: np.ndarray) -> int:
    """MATLAB's rank: singular values above max(size)*eps(largest singular value)."""
    if A.size == 0 or not np.all(np.isfinite(A)):
        return 0
    s = np.linalg.svd(A, compute_uv=False)
    return int(np.count_nonzero(s > max(A.shape) * np.spacing(s.max())))


def _logdet_pd(A: np.ndarray, xs: np.ndarray) -> float:
    """Log-determinant of a positive definite matrix, -inf otherwise (logdetPD).

    The rank is judged on the matrix in units of the regressors (xs). A
    regressor that is the same in every alternative leaves only rounding errors
    in its row and column, and these stay small in that scale.
    """
    A = (A + A.T) / 2
    if not np.all(np.isfinite(A)):
        return -math.inf
    c, flag = lapack.dpotrf(A, lower=0)
    if flag != 0 or _rank(A / np.outer(xs, xs)) < A.shape[0]:
        return -math.inf
    return 2 * float(np.sum(np.log(np.diag(c))))


def _info_stats(Is: np.ndarray, Ifull: np.ndarray, y: np.ndarray, B: int, P: int, xs: np.ndarray) -> dict:
    """D-error of the design, the share of every block in the information, and the design without each block (infoStats)."""
    st: dict = {}
    st["I"] = Ifull.copy()
    with np.errstate(all="ignore"):
        st["Derror"] = _exp(-_logdet_pd(Ifull, xs) / P)
        st["share"] = np.zeros(B)
        st["DerrorLOBO"] = np.zeros(B)
        st["blockRank"] = np.zeros(B, dtype=np.int64)
        st["DerrorBlock"] = np.zeros(B)
        u = np.ones((P, P))
        if rcond(Ifull) <= np.finfo(float).eps:     # attributes in very different units: solve in the units of the regressors
            u = np.outer(xs, xs)
        for b in range(B):
            Ib = Is[y == b].sum(axis=0)
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    st["share"][b] = np.trace(np.linalg.solve(Ifull / u, Ib / u)) / P
            except np.linalg.LinAlgError:
                st["share"][b] = np.nan
            st["DerrorLOBO"][b] = _exp(-_logdet_pd(Ifull - Ib, xs) / P)
            st["blockRank"][b] = _rank((Ib + Ib.T) / 2 / np.outer(xs, xs))
            st["DerrorBlock"][b] = _exp(-_logdet_pd(Ib, xs) / P)
        st["LOBOratio"] = st["DerrorLOBO"] / st["Derror"]
    return st


def _exp(x: float) -> float:
    """exp that overflows to inf, as in MATLAB."""
    with np.errstate(over="ignore"):
        return float(np.exp(x))


# ============================================================================= the printed summary
def _num(fmt: str, x: float) -> str:
    """sprintf of one number as MATLAB writes it: Inf and NaN, not inf and nan."""
    if isinstance(x, (float, np.floating)) and not math.isfinite(x):
        return "NaN" if math.isnan(x) else ("Inf" if x > 0 else "-Inf")
    return fmt % x


def _print_summary(out: dict, S: int, K: int, B: int, grouped: bool, G: Grouping) -> None:
    sr = out["search"]
    print("\ndce_block: %d tasks, %d columns, %d blocks (sizes %s)" % (S, K, B, " ".join("%d" % v for v in out["blockSizes"])))
    if sr["evaluateOnly"]:
        print("  Evaluating a given blocking (no search)")
    else:
        print("  Search: %d restarts x %d swaps, polish %d, seed %d, %.1f s"
              % (sr["restarts"], sr["iterations"], sr["polish"], sr["seed"], sr["seconds"]))
    if grouped:
        print("  Block level balance Psi = %.2f%% (pooled groups); within alternatives %.2f%%" % (out["Psi"], out["PsiWithin"]))
        print("  Relaxation bounds: pooled %.2f%%, within %.2f%%" % (out["PsiBound"], out["PsiWithinBound"]))
    else:
        print("  Block level balance Psi = %.2f%% (within alternatives); relaxation bound %.2f%%" % (out["Psi"], out["PsiBound"]))
    if not out["designBalanced"]:
        print("  Note: the design itself is not level balanced, so 100% is unattainable.")
    print("  Absent levels (block x column): %d, of which %d avoidable (room in the block, enough tasks with the level)"
          % (len(out["absent"]["Block"]), int(np.count_nonzero(out["absent"]["Avoidable"]))))
    ex = out["extremes"]
    if len(ex["Block"]) > 0:
        print("  Extremes present in every block: %d of %d checks"
              % (int(np.count_nonzero(ex["HasLowest"] & ex["HasHighest"])), len(ex["Block"])))
    print("  Ngene correlation criterion (for comparison): %.3f" % out["corrNgene"])
    info = out["info"]
    if info is not None:
        print("  MNL D-error (full design) %s; information shares by block: %s"
              % (_num("%.4g", info["Derror"]), " ".join(_num("%.3f", v) for v in info["share"])))
        print("  D-error without one block, relative to full: %s" % " ".join(_num("%.3f", v) for v in info["LOBOratio"]))
    if not sr["evaluateOnly"]:
        c = out["candidates"]
        least = c["AbsentRequired"] == c["AbsentRequired"].min()
        print("  Distinct restart solutions: %d; at best balance: %d; selected by %s"
              % (len(c["Solution"]), int(np.count_nonzero(least & (c["Psi"] >= c["Psi"][least].max() - 1e-9))), sr["select"]))
    for w in G.warn:
        print("  Warning: %s" % w)
