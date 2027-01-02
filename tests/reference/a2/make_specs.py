"""Write specs.json: specifications that reach every branch of the identification check (dd_identify).

    python tests/reference/a2/make_specs.py

dce_dev_reference.m (MATLAB, local function refA2) reads specs.json and writes identify.json next
to it: for every entry the messages of dd_identify (msg, stop), the advice of dce_check and, where
the check is certain, the error of dce_design. The Python tests (python/tests/test_a2.py) compare
dcedesign.identify with these. Only the standard library is used. Edit the entries below, run this
file, then run the dumper:

    matlab -batch "addpath('<repository>'); dce_dev_reference('Only', '^a2_identify$', 'Search', false, 'Out', '<a folder>')"

This 'Only' matches no case, so the cases are left alone and the section of this work package runs
(a few seconds). The dumper also writes errors.json and INDEX.json again; 'Out' sends all of it to
another folder, so that the existing reference files keep their content and date: copy
<a folder>/a2/identify.json and rref.json to tests/reference/a2/. A full run of the dumper writes
the files in place. rref.json holds MATLAB's rref (result and pivot columns) for matrices that are
defined in the dumper itself.

An entry has: id, about, spec, and optionally D: choice tasks as level indices (1-based, one row
per task, one column per design column) that are passed to dd_identify instead of the feasible
tasks of the specification.
"""
import copy
import json
import os

UL = "b_q.dummy*quality + b_acc*access + b_cost*cost"


def lake():
    """Two programmes and a status quo (the specification g of dce_selftest.m, section 7): identified."""
    return {
        "alternatives": ["a", "b", "sq"],
        "rows": 24,
        "blocks": 3,
        "attributes": {"quality": [0, 1, 2], "access": [0, 1], "cost": [0, 10, 20, 30, 40]},
        "altLevels": {"a": {"cost": [10, 20, 30, 40]}, "b": {"cost": [10, 20, 30, 40]}},
        "fixed": {"sq": {"quality": 0, "access": 0, "cost": 0}},
        "model": {"type": "mnl", "utility": {"a": UL, "b": UL, "sq": "asc_sq"},
                  "priors": {"b_q": [0.35, 0.6], "b_acc": 0.3, "b_cost": -0.03, "asc_sq": 0.2}},
    }


def lake_sq():
    """The same with programmes that always improve quality: the base level of the dummies is left to the status quo."""
    s = lake()
    s["altLevels"]["a"]["quality"] = [1, 2]
    s["altLevels"]["b"]["quality"] = [1, 2]
    return s


def season():
    """Two alternatives and a scenario variable that enters as a main effect (gs of dce_selftest.m)."""
    u = "b_x*x + b_p*p + b_s*season"
    return {
        "alternatives": ["a", "b"], "rows": 12, "scenario": ["season"],
        "attributes": {"x": [0, 1, 2], "p": [1, 2, 3], "season": [0, 1]},
        "model": {"utility": {"a": u, "b": u}, "priors": {"b_x": 0.4, "b_p": -0.3, "b_s": 0.2}},
    }


def modes(car, **priors):
    """Labelled alternatives; the utility of the car and the priors of its own coefficients are given by the caller."""
    return {
        "alternatives": ["car", "bus", "train"], "rows": 18,
        "attributes": {"time": [20, 30, 40], "cost": [2, 4, 6]},
        "model": {"type": "mnl",
                  "utility": {"car": car, "bus": "b_time*time + b_cost*cost", "train": "asc_train + b_time*time + b_cost*cost"},
                  "priors": dict({"b_time": -0.04, "b_cost": -0.2, "asc_train": 0.1}, **priors)},
    }


def edit(spec, **changes):
    s = copy.deepcopy(spec)
    for k, v in changes.items():
        if v is None:
            s.pop(k, None)
        else:
            s[k] = v
    return s


ENTRIES = []


def entry(id, about, spec, D=None):
    spec = copy.deepcopy(spec)
    spec["name"] = id
    e = dict(id=id, about=about, spec=spec)
    if D is not None:
        e["D"] = D
    ENTRIES.append(e)


# ---------------------------------------------------------------- all feasible tasks listed, certain
entry("identified", "nothing to report: every coefficient is identified", lake())
entry("sq_constant_dummy", "a constant of the status quo next to a dummy coded attribute whose base level only the status "
      "quo has (gn of dce_selftest.m): certain, stops a search", lake_sq())

s = lake_sq()
s["rows"] = 24
s["blocks"] = 4
s["attributes"] = {"quality": [0, 1, 2, 3], "access": [0, 1], "cost": [0, 5, 10, 20, 40]}
s["altLevels"] = {"a": {"quality": [1, 2, 3], "cost": [5, 10, 20, 40]}, "b": {"quality": [1, 2, 3], "cost": [5, 10, 20, 40]}}
s["model"] = {"type": "mnl", "utility": {"a": UL, "b": UL, "sq": "asc_sq + " + UL},
              "priors": {"b_q": [0.3, 0.7, 0.9], "b_acc": 0.4, "b_cost": -0.03, "asc_sq": 0.5}}
entry("t26_as_requested", "task t26 of tests/ai_tasks as the researcher asks for it (with the constant of the current "
      "situation): four coefficients in one dependency", s)

entry("scenario_main", "the main effect of a scenario variable: one coefficient without variation (gs of dce_selftest.m)", season())
entry("scenario_known", "the same coefficient taken as known: not checked (gk of dce_selftest.m)",
      edit(season(), exclude=["b_s"], excludeMode="known"))
entry("scenario_nuisance", "the same coefficient left out of the criterion as a nuisance parameter: still estimated, so reported",
      edit(season(), exclude=["b_s"]))
entry("constant_known", "constants out of the criterion and taken as known: the dependency loses its constant and is gone",
      edit(lake_sq(), constants=False, excludeMode="known"))
entry("constant_nuisance", "constants out of the criterion as nuisance parameters: reported", edit(lake_sq(), constants=False))

s = lake_sq()
s["model"]["type"] = "rppanel"
s["model"]["priors"]["b_cost"] = -3.5
s["model"]["random"] = {"b_cost": "-lognormal(0.5)", "b_acc": "normal(0.3)"}
entry("lognormal_beside", "a panel mixed logit with a lognormal cost coefficient: it is left out, the dependency of the others stays", s)

s = season()
s["model"]["type"] = "rp"
s["model"]["random"] = {"b_s": "lognormal(0.3)"}
entry("lognormal_hidden", "the scenario main effect as a lognormal coefficient: lognormal coefficients are not checked", s)

entry("all_lognormal", "every coefficient lognormal: nothing is left to check", {
    "alternatives": ["a", "b"], "rows": 12, "attributes": {"p": [1, 2, 3]},
    "model": {"type": "rp", "utility": {"a": "b_p*p", "b": "b_p*p"}, "priors": {"b_p": -1},
              "random": {"b_p": "-lognormal(0.4)"}}})

s = lake_sq()
m_bad = s.pop("model")
m_ok = copy.deepcopy(m_bad)
m_ok["utility"]["sq"] = ""
del m_ok["priors"]["asc_sq"]
s["models"] = [m_ok, m_bad]
s["weights"] = [1, 0]
entry("zero_weight", "two models; the one that is not identified has weight 0 and is skipped", s)
entry("second_model", "the same with weight 1: the message names model M2", edit(s, weights=[1, 1]))

s = lake_sq()
m_sq = s.pop("model")
m_sq["name"] = "sq_only"
m_all = copy.deepcopy(m_sq)
m_all["name"] = "all_constants"
m_all["utility"] = {"a": "asc_a + " + UL, "b": "asc_b + " + UL, "sq": "asc_sq"}
m_all["priors"].update({"asc_a": 0.1, "asc_b": 0.1})
s["models"] = [m_all, m_sq]
entry("two_models_both", "two named models, both not identified; the first has two dependencies (a constant in every "
      "alternative, and the constant next to the dummies)", s)

s = modes("asc_car + b_tc*time + b_cost*cost", asc_car=0.2, b_tc=-0.03)
s["fixed"] = {"car": {"time": 30}}
entry("alt_specific", "an alternative-specific coefficient of an attribute that is fixed in that alternative, next to its "
      "constant: weights 30 and -1", s)
s = modes("b_tc*time + asc_car + b_cost*cost", asc_car=0.2, b_tc=-0.03)
s["fixed"] = {"car": {"time": 30}}
entry("alt_specific_reversed", "the same with the coefficient before the constant: the weight is written with the other name", s)
s = modes("asc_car + b_tc*time + b_cost*cost", asc_car=0.2, b_tc=-0.03)
s["attributes"]["time"] = [2.5, 20, 30, 40]
s["altLevels"] = {"bus": {"time": [20, 30, 40]}, "train": {"time": [20, 30, 40]}}
s["fixed"] = {"car": {"time": 2.5}}
entry("alt_specific_decimal", "the same with the fixed level 2.5: regressors that are no whole numbers are never certain", s)
s = modes("asc_car + b_tc*time + b_cc*cost", asc_car=0.2, b_tc=-0.03, b_cc=-0.2)
s["attributes"] = {"time": [2, 20, 30, 40], "cost": [3, 4, 6]}
s["altLevels"] = {"bus": {"time": [20, 30, 40]}, "train": {"time": [20, 30, 40]}}
s["fixed"] = {"car": {"time": 2, "cost": 3}}
entry("both_kinds", "two dependencies in one model: weights 3 and -1 are certain; weights 3 and -2 are scaled to 1.5 and -1, "
      "which are whole numbers when doubled (certain since 0.6.0; only a warning before)", s)
s = modes("asc_car + b_tc*time + b_cc*cost", asc_car=0.2, b_tc=-0.03, b_cc=-0.2)
s["attributes"] = {"time": [31, 20, 30, 40], "cost": [29, 4, 6]}
s["altLevels"] = {"bus": {"time": [20, 30, 40]}, "train": {"time": [20, 30, 40]}}
s["fixed"] = {"car": {"time": 31, "cost": 29}}
entry("both_kinds_far", "two dependencies in one model: weights 29 and -1 are certain; weights 29 and -31 are whole numbers only "
      "when multiplied by 29, beyond the 24 that are tried, so that one is only a warning", s)

s = modes("asc_car + b_time*time + b_cost*cost", asc_car=0.2, asc_bus=-0.1, b_rain=0.1)
s["model"]["utility"]["bus"] = "asc_bus + b_time*time + b_cost*cost"
s["scenario"] = ["rain"]
s["attributes"]["rain"] = [0, 1]
for a in ("car", "bus", "train"):
    s["model"]["utility"][a] += " + b_rain*rain"
entry("two_dependencies", "a constant in every alternative and the main effect of a scenario variable: two parts in one message", s)

u = "b_q.effects*q + b_p*p"
entry("effects_two_levels", "effects coding of three levels of which the alternatives take two: weights 1 and -2", {
    "alternatives": ["a", "b"], "rows": 12,
    "attributes": {"q": [1, 2, 3], "p": [1, 2, 3]},
    "altLevels": {"a": {"q": [1, 2]}, "b": {"q": [1, 2]}},
    "model": {"utility": {"a": u, "b": u}, "priors": {"b_q": [0.2, 0.4], "b_p": -0.3}}})

u = "b_q.dummy*q + b_p*p"
entry("unused_level", "a dummy coded level that no alternative can take", {
    "alternatives": ["a", "b"], "rows": 12,
    "attributes": {"q": [0, 1, 2, 3], "p": [1, 2, 3]},
    "altLevels": {"a": {"q": [0, 1, 2]}, "b": {"q": [0, 1, 2]}},
    "model": {"utility": {"a": u, "b": u}, "priors": {"b_q": [0.2, 0.4, 0.5], "b_p": -0.3}}})

s = lake_sq()
s["scenario"] = ["season"]
s["attributes"]["season"] = [0, 1]
s["attributes"]["tax"] = [5]
u = UL + " + b_s*season"
s["model"]["utility"] = {"a": "asc_a + " + u, "b": "asc_b + " + u, "sq": "asc_sq + b_tax*tax + b_s*season"}
s["model"]["priors"].update({"asc_a": 0.1, "asc_b": 0.1, "b_s": 0.2, "b_tax": -0.05})
MANY = s
entry("many_dependencies", "nine coefficients with four dependencies: a constant in every alternative, the dummies whose base "
      "only the status quo has, a scenario main effect, a coefficient of an attribute that only the status quo has", MANY)

# ---------------------------------------------------------------- all feasible tasks listed, not certain
s = lake_sq()
s["attributes"]["cost"] = [0, 0.5, 1, 1.5, 2]
s["altLevels"]["a"]["cost"] = [0.5, 1, 1.5, 2]
s["altLevels"]["b"]["cost"] = [0.5, 1, 1.5, 2]
s["model"]["priors"]["b_cost"] = -0.6
entry("decimal_soft", "the constant next to the dummies, with decimal cost levels: an exact dependency in whole numbers, "
      "but the regressors are not all whole numbers, so only a warning", s)
s = season()
s["attributes"]["p"] = [0.5, 1, 1.5]
entry("scenario_soft", "the scenario main effect with decimal levels of another attribute: the short text for one coefficient", s)
s = season()
s["attributes"]["p"] = [0, 5e15]
s["model"]["priors"]["b_p"] = -1e-16
entry("huge_levels", "whole-number regressors too large for exact arithmetic (2^52): only a warning", s)

u = "b1*x + b2*x + b2*y"
entry("near_dependency", "two regressors that agree to 11 digits: a dependency for the singular values, not in whole numbers", {
    "alternatives": ["a", "b"], "rows": 12,
    "attributes": {"x": [0, 1e10, 2e10], "y": [0, 1]},
    "model": {"utility": {"a": u, "b": u}, "priors": {"b1": 1e-11, "b2": 1e-11}}})

s = modes("asc_car + b_tc*time + b_cost*cost", asc_car=0.2, b_tc=-1e-8)
s["attributes"]["time"] = [20, 30, 40, 2e7]
s["altLevels"] = {"bus": {"time": [20, 30, 40]}, "train": {"time": [20, 30, 40]}}
s["fixed"] = {"car": {"time": 2e7}}
entry("large_units", "the dependency of alt_specific with a fixed level of 20 million: the weight of the second coefficient, "
      "5e-8, is below the threshold of 1e-7, so the text names one coefficient only and nothing is certain", s)

# ---------------------------------------------------------------- constraints decide what is feasible
pin = ["a.quality == 1", "a.access == 0", "a.cost == 10", "b.quality == 2", "b.access == 1"]
entry("three_feasible", "rules that leave three feasible tasks: dependencies that hold in all of them are certain, one with a minus sign",
      edit(lake_sq(), require=pin + ["b.cost >= 20"]))
entry("two_feasible", "rules that leave two feasible tasks: fewer observations than coefficients, the model is skipped",
      edit(lake_sq(), require=pin + ["b.cost >= 30"]))
entry("none_feasible", "rules that leave no feasible task: skipped", edit(lake_sq(), reject=["a.cost > 0"]))

# ---------------------------------------------------------------- too many tasks to list: a sample
s = lake_sq()
s["attributes"]["time"] = [1, 2, 3, 4, 5]
s["attributes"]["comfort"] = [0, 1, 2, 3]
s["fixed"]["sq"].update({"time": 3, "comfort": 0})
u = UL + " + b_t*time + b_c*comfort"
s["model"]["utility"] = {"a": u, "b": u, "sq": "asc_sq"}
s["model"]["priors"].update({"b_t": -0.1, "b_c": 0.15})
s["rows"] = 40
s["blocks"] = 4
entry("sample_large", "102400 possible tasks: 4000 are drawn (seed 4711), nothing is certain and the message gives their number", s)
u2 = u.replace("b_q.dummy*quality", "b_q*quality")
s2 = copy.deepcopy(s)
s2["model"]["utility"] = {"a": u2, "b": u2, "sq": "asc_sq"}
s2["model"]["priors"]["b_q"] = 0.3
entry("sample_identified", "the same size with quality as a linear attribute: identified in the sample", s2)

s = copy.deepcopy(MANY)
s["attributes"]["time"] = [1, 2, 3, 4, 5]
s["attributes"]["comfort"] = [0, 1, 2, 3]
s["fixed"]["sq"].update({"time": 3, "comfort": 0})
u = UL + " + b_t*time + b_c*comfort + b_s*season"
s["model"]["utility"].update({"a": "asc_a + " + u, "b": "asc_b + " + u})
s["model"]["priors"].update({"b_t": -0.1, "b_c": 0.15})
s["rows"] = 40
s["blocks"] = 4
entry("sample_many", "the four dependencies of many_dependencies in a sample of 204800 possible tasks: one warning with four parts", s)

# ---------------------------------------------------------------- tasks given by the caller
ones = [[1] * 6 for _ in range(8)]
entry("given_same_task", "eight times the same task (dce_selftest.m): four dependencies, none certain", lake_sq(), D=ones)
entry("given_two_rows", "two tasks: fewer observations than coefficients, the model is skipped", lake_sq(), D=[[1, 1, 1, 2, 2, 3], [2, 1, 2, 1, 2, 4]])
allrows = [[q1 + 1, a1 + 1, c1 + 1, q2 + 1, a2 + 1, c2 + 1]
           for c2 in range(4) for a2 in range(2) for q2 in range(2) for c1 in range(4) for a1 in range(2) for q1 in range(2)]
entry("given_all_tasks", "every possible task, given by the caller: the same dependency, but never certain, and called a sample",
      lake_sq(), D=allrows)
noacc = [[1 + (i % 3), 1, 1 + (i % 4), 1 + ((i + 1) % 3), 1, 1 + ((i + 2) % 4)] for i in range(12)]
entry("given_no_access", "tasks of the identified specification in which no programme has access: one coefficient without variation",
      lake(), D=noacc)

# ---------------------------------------------------------------- one design column
one = {
    "alternatives": ["a", "sq"], "rows": 6,
    "attributes": {"x": [0, 1, 2, 3]},
    "altLevels": {"a": {"x": [1, 2, 3]}},
    "fixed": {"sq": {"x": 0}},
    "model": {"utility": {"a": "asc_a + b_x*x", "sq": "asc_sq"}, "priors": {"b_x": 0.3, "asc_a": 0.1, "asc_sq": 0.2}},
}
entry("one_column", "a single design column (three tasks): a constant in both alternatives, certain", one)
s = copy.deepcopy(one)
s["attributes"]["z"] = [0, 0.5]
s["fixed"] = {"sq": {"x": 0, "z": 0}, "a": {"z": 0.5}}
s["model"] = {"utility": {"a": "b_x*x + b_z*z", "sq": "asc_sq"}, "priors": {"b_x": 0.3, "b_z": 0.2, "asc_sq": 0.2}}
entry("one_column_soft", "a single design column and a regressor of 0.5: a warning that gives the number of tasks that "
      "were checked (3: every task is listed once)", s)
s = copy.deepcopy(one)
s["rows"] = 4
s["attributes"] = {"q": [0, 1, 2]}
s["altLevels"] = {"a": {"q": [1, 2]}}
s["fixed"] = {"sq": {"q": 0}}
s["model"] = {"utility": {"a": "b_q.dummy*q", "sq": "asc_sq"}, "priors": {"b_q": [0.3, 0.5], "asc_sq": 0.2}}
entry("one_column_skipped", "a single design column with two levels and three coefficients: two tasks give fewer "
      "observations than coefficients, so the model is skipped although no design can identify it", s)

if __name__ == "__main__":
    ids = [e["id"] for e in ENTRIES]
    assert len(ids) == len(set(ids)), "ids must be unique"
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "specs.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(ENTRIES, f, indent=1, ensure_ascii=True)
        f.write("\n")
    print(f"{len(ENTRIES)} entries written to specs.json")
