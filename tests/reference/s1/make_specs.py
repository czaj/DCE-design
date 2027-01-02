"""Writes specs.json next to this file: the constructed specifications of work package M1-S1 (search basics).

Run:  python tests/reference/s1/make_specs.py     (only after editing the list below)
then  matlab -batch "addpath('<repository>'); dce_dev_reference('Only', '^#s1$', 'Out', '<scratch folder>')"
and copy <scratch folder>/s1/*.json here. The file is read by dce_dev_reference.m (local function refS1),
which writes formats.json, built.json and cases.json, and by python/tests/test_s1.py.
"""
import json
import os


def two(rows, **more):
    """Two unlabelled alternatives with two 0/1 attributes: 16 tasks, 10 when mirror images count once."""
    s = {"alternatives": ["a", "b"], "rows": rows, "attributes": {"x": [0, 1], "y": [0, 1]},
         "model": {"type": "mnl", "utility": {"a": "b_x*x + b_y*y", "b": "b_x*x + b_y*y"}, "priors": {"b_x": 0.4, "b_y": -0.3}},
         "dominance": False}
    s.update(more)
    return s


def rules(rows):
    """Every rule of dd_rowok excludes some tasks: reject, require, dominance, identical alternatives, maxProb."""
    u = "b_q*quality + b_acc*access + b_cost*cost"
    return {"alternatives": ["a", "b"], "rows": rows,
            "attributes": {"quality": [0, 1, 2], "access": [0, 1], "cost": [10, 20, 30, 40]},
            "model": {"type": "mnl", "utility": {"a": u, "b": u}, "priors": {"b_q": 0.9, "b_acc": 0.5, "b_cost": -0.08}},
            "reject": ["a.cost == 40 & b.cost == 40 & a.quality ~= b.quality"],
            "require": ["a.quality + b.quality >= 1"], "maxProb": 0.75}


def large(require=None, **more):
    """Two alternatives, four attributes with five levels: 390625 tasks, too many to list."""
    u = "b1*x1 + b2*x2 + b3*x3 + b4*x4"
    lev = [1, 2, 3, 4, 5]
    s = {"alternatives": ["a", "b"], "rows": 20, "attributes": {"x1": lev, "x2": lev, "x3": lev, "x4": lev},
         "model": {"type": "mnl", "utility": {"a": u, "b": u}, "priors": {"b1": 0.3, "b2": 0.2, "b3": -0.2, "b4": -0.1}},
         "reject": ["a.x1 > b.x1"]}
    if require:
        s["require"] = require
    s.update(more)
    return s


def border(s_levels, rows=12):
    """Eight columns with 5*5*5*s (a) and 5*5*4*4 (b) levels: 200000 tasks with s = 4 (listed), 250000 with s = 5 (sampled)."""
    u = "b_p*p + b_q*q + b_r*r + b_s*s"
    s = {"alternatives": ["a", "b"], "rows": rows,
         "attributes": {"p": [1, 2, 3, 4, 5], "q": [1, 2, 3, 4, 5], "r": [1, 2, 3, 4, 5], "s": [1, 2, 3, 4, 5]},
         "altLevels": {"a": {"s": list(range(1, s_levels + 1))}, "b": {"r": [1, 2, 3, 4], "s": [1, 2, 3, 4]}},
         "model": {"type": "mnl", "utility": {"a": u, "b": u}, "priors": {"b_p": 0.2, "b_q": 0.1, "b_r": -0.1, "b_s": -0.2}},
         "dominance": False,
         "require": ["a.p + a.q + a.r + a.s + b.p + b.q + b.r + b.s <= 9"]}
    return s


def one(rows, levels=(0, 10, 20, 30), utility="b_c*cost", priors=None, **more):
    """One design column: alternative a with one attribute against a fixed status quo."""
    s = {"alternatives": ["a", "sq"], "rows": rows, "attributes": {"cost": list(levels)}, "fixed": {"sq": {"cost": levels[0]}},
         "model": {"type": "mnl", "utility": {"a": utility, "sq": "asc_sq"}, "priors": priors or {"b_c": -0.05, "asc_sq": 0.2}}}
    s.update(more)
    return s


def freq(rows, **more):
    """One designed alternative with two 0/1 attributes against a fixed status quo; level counts 3 and 1 force a repeated task."""
    s = {"alternatives": ["a", "sq"], "rows": rows, "attributes": {"x": [0, 1], "y": [0, 1]}, "fixed": {"sq": {"x": 0, "y": 0}},
         "model": {"type": "mnl", "utility": {"a": "b_x*x + b_y*y", "sq": "asc_sq"}, "priors": {"b_x": 0.4, "b_y": -0.3, "asc_sq": 0.1}},
         "dominance": False}
    s.update(more)
    return s


SPECS = [
    # ---- dd_precheck: every message, both values of hasStart
    ("few_levels", "precheck", "no rule excludes a task, 16 tasks, 18 rows: message 'The levels give only'", two(18)),
    ("few_levels_enough", "precheck", "16 tasks, 16 rows: no error", two(16)),
    ("nonunique_many_rows", "precheck", "unique false: 40 rows from 16 tasks is no error", two(40, unique=False)),
    ("nonunique_none", "precheck", "unique false and every task rejected: 0 tasks", two(12, unique=False, reject=["a.x >= 0"])),
    ("dominance_mirror", "precheck", "dominance leaves 2 tasks that are mirror images of each other: 1 distinct task",
     two(12, dominance="auto")),
    ("dominance_nomirror", "precheck", "the same with mirror false: 2 tasks", two(12, dominance="auto", mirror=False)),
    ("mirror_none", "precheck", "every task rejected, with a mirror pair: 0 tasks and the mirror note",
     two(12, dominance="auto", reject=["a.x >= 0"])),
    ("five_rules", "precheck", "each of the five rules excludes tasks; fewer feasible tasks than rows", rules(240)),
    ("five_rules_enough", "precheck", "the same rules with 24 rows: no error", rules(24)),
    ("large_none", "precheck", "390625 tasks, none of 4000 random ones feasible: error without a start, rare with one",
     large(["a.x1 > b.x1 + 100"])),
    ("large_some", "precheck", "390625 tasks, some feasible", large()),
    ("border_listed", "precheck", "exactly 200000 tasks are still listed: 9 feasible, 12 rows", border(4)),
    ("border_sampled", "precheck", "250000 tasks are sampled: the same rule", border(5)),
    # ---- one design column (ndgrid with a single argument)
    ("one_column", "onecolumn", "4 tasks, 4 rows", one(4)),
    ("one_column_short", "onecolumn", "4 tasks, 8 rows: too few", one(8)),
    ("one_column_nonunique", "onecolumn", "4 tasks, 8 rows, unique false", one(8, unique=False)),
    ("one_column_rule", "onecolumn", "a reject expression leaves 3 of 4 tasks for 4 rows", one(4, reject=["a.cost == 20"])),
    ("one_column_collinear", "onecolumn", "two coefficients on the same regressor, levels that are no whole numbers: dd_identify counts the tasks",
     one(3, levels=(0.5, 1.5, 2.5), utility="b_c*cost + b_d*cost", priors={"b_c": -0.05, "b_d": -0.02, "asc_sq": 0.2})),
    ("one_column_integer", "onecolumn", "the same with whole-number levels: the dependency is certain",
     one(3, levels=(0, 1, 2), utility="b_c*cost + b_d*cost", priors={"b_c": -0.05, "b_d": -0.02, "asc_sq": 0.2})),
    ("one_column_guard", "onecolumn", "2 tasks, 3 coefficients: dd_identify skips models with fewer observations than coefficients",
     one(4, levels=(1, 2), utility="b_c*cost + b_d*cost*cost", priors={"b_c": -0.05, "b_d": -0.02, "asc_sq": 0.2}, unique=False)),
    # ---- dd_initial: failures whose message does not depend on the random numbers
    ("initial_frequency", "initial", "all tasks feasible, level counts 3 and 1 in both columns force a repeated task",
     freq(4, frequency={"x": {"exact": [3, 1]}, "y": {"exact": [3, 1]}})),
    ("initial_rejected", "initial", "every task rejected: 0.0% feasible", freq(4, reject=["a.x >= 0"])),
    ("initial_frequency_larger", "initial", "the same idea with 16 rows and 3 columns of 4, 4 and 2 levels (for the time of a failure)",
     {"alternatives": ["a", "sq"], "rows": 16, "attributes": {"x": [0, 1, 2, 3], "y": [0, 1, 2, 3], "z": [0, 1]},
      "fixed": {"sq": {"x": 0, "y": 0, "z": 0}},
      "model": {"type": "mnl", "utility": {"a": "b_x*x + b_y*y + b_z*z", "sq": "asc_sq"},
                "priors": {"b_x": 0.4, "b_y": -0.3, "b_z": 0.2, "asc_sq": 0.1}},
      "dominance": False, "frequency": {"x": {"exact": [13, 1, 1, 1]}, "y": {"exact": [13, 1, 1, 1]}}}),
]

if __name__ == "__main__":
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "specs.json")
    doc = {"about": "Constructed specifications of work package M1-S1 (search basics); written by make_specs.py, read by "
                    "dce_dev_reference.m (refS1) and python/tests/test_s1.py.",
           "specs": [{"id": i, "group": g, "about": a, "spec": dict(s, name=i)} for i, g, a, s in SPECS]}
    with open(out, "w", encoding="utf-8", newline="\n") as f:
        json.dump(doc, f, indent=1)
        f.write("\n")
    print("written", out, len(SPECS))
