"""Port of private/dd_precheck.m. Work package M1-S1; details in port_notes/search.md."""
from __future__ import annotations

import math

import numpy as np

from .._matlab import MatlabMT
from ..errors import DceError
from ..feasible import rowok
from ..pct import pct
from ..report import sprintf
from ._rows import RowCheck, all_tasks

#: The rules as the messages of the search name them (codes 1 to 5 of ``rowok``).
RULE_TEXT = ["a reject expression", "a require expression", "dominance", "identical alternatives", "maxProb"]


def excluded_by(why: np.ndarray) -> str:
    """Which rule excludes what share of the tasks: 'a reject expression 84%, dominance 3%'; '' when none is excluded.

    ``why``: the codes of ``rowok(..., want_why=True)``. The share of a rule
    is that of the tasks it excludes first, as a whole percentage; a share
    that is not zero is never printed as 0% (``pct``).
    """
    why = np.asarray(why)
    part = []
    for i, rule in enumerate(RULE_TEXT):
        share = float(np.mean(why == i + 1)) if why.size else 0.0
        if share > 0:
            part.append("%s %s" % (rule, pct(share)))
    return ", ".join(part)


def precheck(C, has_start: bool) -> bool:
    """Stop early when the constraints leave too few feasible choice tasks.

    Raises ``dce:search:infeasible`` with a diagnosis (which rule excludes
    what) when (a) no feasible task is found among 4000 random tasks, or (b)
    the tasks can be listed and fewer distinct ones are feasible than the
    design has rows, or (c) they can be listed and the level frequencies of
    one column cannot be met without repeating a task (a level that must
    appear more often than there are feasible tasks with it, or levels that
    together allow too few tasks). ``has_start``: a valid starting design is
    given; then (a) is no error, because feasible tasks exist, and the result
    True says that random starts are pointless.

    The 4000 random tasks are those of MATLAB (``_matlab.MatlabMT(4711)``,
    whatever ``Seed`` is), so the percentages in the messages are the same:
    see ``precheck`` in the files of tests/reference/cases.
    MATLAB: dd_precheck, described in port_notes/search.md, section 2.4.
    """
    rare = False
    n = 4000
    L = [int(v) for v in C.L]
    rs = MatlabMT(4711)
    Dr = np.column_stack([rs.randi(Lk, n) - 1 for Lk in L])
    ok, why = rowok(C, Dr, True)
    txt = excluded_by(why)
    if math.prod(L) <= 2e5:
        Dall = all_tasks(L)
        Dall = Dall[rowok(C, Dall)]
        n_feasible = Dall.shape[0]
        if C.unique and len(C.mirrorPairs) <= 1:
            # One pair of interchangeable alternatives: a task and its mirror image can appear once, and dups
            # counts exactly that. With several pairs it does not: a task repeats another when ONE exchange of two
            # alternatives turns it into the other, so of the six orders of three alternatives the three rotations
            # are no repeats of each other, while dups on the whole list flags five of the six (each is one
            # exchange away from some earlier one). The number of feasible tasks is then used, which is never too
            # small: this check must not refuse a design that exists.
            n_feasible -= int(np.count_nonzero(RowCheck(C).dups(Dall)))
        if n_feasible == 0 or (C.unique and n_feasible < C.S):
            mirror_note = " (mirror images counted once)" if C.unique and C.mirror and len(C.mirrorPairs) == 1 else ""
            if not txt:
                raise DceError("search:infeasible", "The levels give only %d distinct choice tasks%s, but the design needs %d rows. "
                               "Add levels or attributes, reduce spec.rows, or allow repeated tasks with spec.unique = false.",
                               n_feasible, mirror_note, C.S)
            raise DceError("search:infeasible", "Only %d distinct choice tasks satisfy the constraints%s, but the design needs %d rows "
                           "(random tasks are excluded by: %s). Relax the constraints (spec.reject, spec.require, spec.dominance), "
                           "add levels, reduce spec.rows, or allow repeated tasks with spec.unique = false.",
                           n_feasible, mirror_note, C.S, txt)
        if C.unique:
            # Level frequencies that force a repeated task. A design of distinct tasks shows level l of column k
            # at most as often as there are feasible tasks with it, so the counts that the frequencies ask for
            # must fit under those numbers. (Necessary, not sufficient: what it finds is certain.)
            for k in range(C.K):
                have = np.bincount(Dall[:, k], minlength=L[k]).astype(float)
                lo_k = np.asarray(C.lo[k], dtype=float)
                hi_k = np.asarray(C.hi[k], dtype=float)
                most = float(np.sum(np.minimum(hi_k, have)))
                over = np.flatnonzero(lo_k > have)
                if over.size:
                    l = int(over[0])
                    raise DceError("search:infeasible", sprintf(
                        "The level frequencies force a repeated choice task: level %g of %s must appear at least %d times, but only "
                        "%d feasible choice tasks have it, and a task may appear once. Lower that count in spec.frequency (or set "
                        "spec.balance = 'none'), reduce spec.rows, add levels or attributes, or allow repeated tasks with "
                        "spec.unique = false.", C.LV[k][l], C.colName[k], lo_k[l], have[l]))
                if most < C.S:
                    l = int(np.argmax(hi_k - have))
                    raise DceError("search:infeasible", sprintf(
                        "The level frequencies force a repeated choice task: with the counts allowed for %s, at most %d distinct "
                        "feasible choice tasks fit into a design, and it needs %d rows (level %g may appear %d times, but only %d "
                        "feasible tasks have it). Widen spec.frequency for %s (or set spec.balance = 'none'), reduce spec.rows, add "
                        "levels or attributes, or allow repeated tasks with spec.unique = false.",
                        C.colName[k], most, C.S, C.LV[k][l], min(hi_k[l], C.S), have[l], C.colAttr[k]))
    elif not ok.any():
        if not has_start:
            raise DceError("search:infeasible", "None of %d random choice tasks satisfies the constraints (excluded by: %s). "
                           "Check spec.reject, spec.require and spec.dominance.", n, txt)
        rare = True
    return rare
