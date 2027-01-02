"""Write specs.json: what MATLAB is asked for the reference of the advice (work package M6-A1).

    python tests/reference/a1/make_specs.py
    matlab -batch "addpath('<repository>'); dce_dev_reference('Only', '^a1_', 'Out', '<some folder>')"

The second line runs only the section of this package (adviceReference in dce_dev_reference.m,
which reads specs.json and the case and design files of tests/reference and writes
<Out>/a1/advice.json); without 'Only' and 'Out' the whole reference is written again and
advice.json lands next to this file. The Python tests are in python/tests/test_a1_advice.py.

The cases of tests/reference/cases reach about half of the remarks that dd_advice can make.
This file adds what they do not reach:

  SPECS        specifications for the remarks on rows, blocks, priors, size and identification
               that no case has; MATLAB writes the advice of dce_check, the messages of
               dd_identify and, for the designs asked for ("random": feasible tasks drawn at
               random, "raw": random tasks), the whole result of dce_evaluate.
  EVALUATIONS  designs of the case files evaluated with other options (panel models with
               importance sampling), for the remarks on the simulation noise.
  PATCHES      results of the case files with fields set by hand, for the remarks that no
               evaluation of the reference reaches (a search that ran out of time, starts that
               disagree, a level that is absent from a block, a share of prior draws that is not
               identified, a noisy panel information). "search": true first attaches the
               search and blocking of tests/reference/designs/<case>.json, as dce_design does.
               A path is MATLAB syntax below the result ("models(1).bayes.shareNotIdentified").

The advice of every result of dce_design in tests/reference/designs (its search and blocking
attached to the evaluation of the design) is written without being listed here.
Only the standard library is used.
"""
import copy
import json
import os

U3 = "b_q*quality + b_acc*access + b_cost*cost"


def base3():
    """Two programmes and a status quo with fixed levels and a constant (as in make_corpus.py)."""
    return {
        "alternatives": ["a", "b", "sq"],
        "rows": 12,
        "blocks": 2,
        "attributes": {"quality": [0, 1, 2], "access": [0, 1], "cost": [0, 10, 20, 30, 40]},
        "altLevels": {"a": {"cost": [10, 20, 30, 40]}, "b": {"cost": [10, 20, 30, 40]}},
        "fixed": {"sq": {"quality": 0, "access": 0, "cost": 0}},
        "model": {
            "type": "mnl",
            "utility": {"a": U3, "b": U3, "sq": "asc_sq"},
            "priors": {"b_q": 0.5, "b_acc": 0.4, "b_cost": -0.03, "asc_sq": 0.2},
        },
    }


def base2():
    """Two unlabelled alternatives, three linear attributes (as in make_corpus.py)."""
    u = "b_time*time + b_cost*cost + b_tr*transfers"
    return {
        "alternatives": ["alt1", "alt2"],
        "rows": 12,
        "attributes": {"time": [20, 30, 40, 50], "cost": [4, 6, 8, 10], "transfers": [0, 1, 2]},
        "model": {"type": "mnl", "utility": {"alt1": u, "alt2": u},
                  "priors": {"b_time": -0.045, "b_cost": -0.24, "b_tr": -0.35}},
    }


def guard():
    """The specification g of dce_selftest.m, section 7: dummy coded quality, 24 rows in 3 blocks."""
    s = base3()
    s["rows"] = 24
    s["blocks"] = 3
    u = "b_q.dummy*quality + b_acc*access + b_cost*cost"
    s["model"] = {"utility": {"a": u, "b": u, "sq": "asc_sq"},
                  "priors": {"b_q": [0.35, 0.6], "b_acc": 0.3, "b_cost": -0.03, "asc_sq": 0.2}}
    return s


def small(rows, **changes):
    """Two alternatives, three attributes with three levels: 729 tasks, 324 of them without a dominated or
    identical alternative, 162 when mirror images count once."""
    u = "b1*x1 + b2*x2 + b3*x3"
    s = {"alternatives": ["a", "b"], "rows": rows, "balance": "none",
         "attributes": {"x1": [0, 1, 2], "x2": [0, 1, 2], "x3": [0, 1, 2]},
         "model": {"utility": {"a": u, "b": u}, "priors": {"b1": 0.8, "b2": -0.5, "b3": 0.3}}}
    s.update(changes)
    return s


def many(n_attr, levels, rows, **changes):
    """Two alternatives with n_attr linear attributes: more tasks than can be listed."""
    names = ["x%d" % (i + 1) for i in range(n_attr)]
    u = " + ".join("b%s*%s" % (n, n) for n in names)
    s = {"alternatives": ["a", "b"], "rows": rows, "balance": "none",
         "attributes": {n: list(levels) for n in names},
         "model": {"utility": {"a": u, "b": u},
                   "priors": {"b" + n: round(0.1 * (1 if i % 2 else -1) * (1 + i % 3), 3) for i, n in enumerate(names)}}}
    s.update(changes)
    return s


def edit(spec, **changes):
    s = copy.deepcopy(spec)
    for k, v in changes.items():
        if v is None:
            s.pop(k, None)
        else:
            s[k] = v
    return s


def with_model(spec, **changes):
    s = copy.deepcopy(spec)
    for k, v in changes.items():
        if v is None:
            s["model"].pop(k, None)
        else:
            s["model"][k] = v
    return s


def with_priors(spec, **changes):
    s = copy.deepcopy(spec)
    s["model"].setdefault("priors", {}).update(changes)
    return s


SPECS = []


def spec(id, about, s, designs=()):
    s = copy.deepcopy(s)
    s["name"] = id
    SPECS.append(dict(id=id, about=about, spec=s, designs=[dict(kind=k) for k in designs]))


# ---------------------------------------------------------------- rows
spec("a1_rows_ratio", "fewer than two observations per parameter; 4 rows for attributes with 3 and 4 levels (nearest: one number); "
     "every level fewer than twice", edit(base2(), rows=4), designs=["random"])
spec("a1_rows_nearest", "20 rows cannot balance 3 levels: the two nearest numbers that can", edit(base2(), rows=20))
spec("a1_rows_few", "an attribute with 8 levels in 12 rows: each level fewer than twice", {
    "alternatives": ["a", "b"], "rows": 12,
    "attributes": {"x": [1, 2, 3, 4, 5, 6, 7, 8], "z": [0, 1]},
    "model": {"utility": {"a": "bx*x + bz*z", "b": "bx*x + bz*z"}, "priors": {"bx": -0.2, "bz": 0.5}}})

# ---------------------------------------------------------------- blocks
spec("a1_blocks_uneven", "14 rows in 4 blocks: unequal blocks, a block smaller than the number of levels, few tasks per respondent",
     edit(base3(), rows=14, blocks=4), designs=["random"])
spec("a1_blocks_levels", "blocks of two tasks: more levels than tasks, the three largest numbers of blocks that would do",
     edit(base2(), rows=24, blocks=12))
spec("a1_blocks_none", "a block smaller than the number of levels and no number of blocks helps", {
    "alternatives": ["a", "b"], "rows": 6, "blocks": 2,
    "attributes": {"x": [1, 2, 3, 4, 5, 6, 7, 8], "z": [0, 1]},
    "model": {"utility": {"a": "bx*x + bz*z", "b": "bx*x + bz*z"}, "priors": {"bx": -0.2, "bz": 0.5}}})
spec("a1_blocks_long", "18 tasks per respondent; several numbers of blocks allow balance within blocks",
     edit(base2(), rows=72, blocks=4))
spec("a1_blocks_long_half", "17 tasks per respondent: half of it is not a whole number", edit(base2(), rows=34, blocks=2))
spec("a1_blocks_one_good", "one number of blocks allows balance within blocks", edit(base2(), rows=36, blocks=2))

# ---------------------------------------------------------------- priors
g = guard()
spec("a1_guard_sound", "the sound specification of the self-test: no warning", g, designs=["random", "raw"])
spec("a1_units_sign", "a cost prior per 10 instead of per 1 and with the wrong sign (self-test gw)",
     with_priors(g, b_cost=0.3), designs=["random"])
u = "b_p*price + b_costly*effort + b_q.dummy*q + b_pq*price*q + b_fee.dummy*fee + b_Cena*oplata"
spec("a1_sign_names", "which names count as a cost: the attribute's name, a Polish word under a capital, a constant with a digit; "
     "not an interaction, not a dummy coded attribute, not a word that only contains 'cost'", {
         "alternatives": ["a", "b", "sq"], "rows": 12, "dominance": False,
         "attributes": {"price": [1, 2, 3], "effort": [0, 5, 10], "q": [0, 1, 2], "fee": [0, 1], "oplata": [0, 0.5, 1]},
         "fixed": {"sq": {"price": 1, "effort": 0, "q": 0, "fee": 0, "oplata": 0}},
         "model": {"utility": {"a": u, "b": u, "sq": "asc_tax2"},
                   "priors": {"b_p": 0.123456, "b_costly": 0.1, "b_q": [0.2, 0.4], "b_pq": 0.01, "b_fee": 0.3,
                              "b_Cena": 0.25, "asc_tax2": 0.5}}})
spec("a1_units_large", "priors that move utility by more than 6: number formats of the prior and of the range", {
    "alternatives": ["a", "b"], "rows": 12, "dominance": False,
    "attributes": {"income": [10000, 25000, 40000], "share": [0.125, 0.25, 0.5], "d": [0, 1, 2]},
    "model": {"utility": {"a": "b_inc*income + b_sh*share + b_d.effects*d", "b": "b_inc*income + b_sh*share + b_d.effects*d"},
              "priors": {"b_inc": 0.00123456, "b_sh": -17.5, "b_d": [3.3, -0.2]}}})
spec("a1_priors_tiny", "priors that move utility by less than 0.05 (two digits of the largest effect)", with_priors(
    base2(), b_time=-0.000125, b_cost=0.005208333, b_tr=0))
spec("a1_priors_zero", "no priors: all zero", with_model(base2(), priors=None), designs=["random"])
spec("a1_priors_zero_bayes", "priors centred on zero with a spread: no remark on zero priors, the sign is open",
     with_model(base2(), priors={"b_time": "N(0, 0.01)", "b_cost": "U(-0.2, 0.2)", "b_tr": "N(0, 1)"}))
spec("a1_priors_zero_fixed", "priors centred on zero and used at their means (stat = 'fixed'): all priors are zero",
     with_model(base2(), priors={"b_time": "N(0, 0.01)", "b_cost": "U(-0.2, 0.2)", "b_tr": 0}, stat="fixed"))
spec("a1_bayes_sign", "Bayesian priors that leave the sign open: normal, uniform, one that does not",
     with_model(base2(), priors={"b_time": "N(-0.045, 0.01)", "b_cost": "U(-0.2, 0.6)", "b_tr": "N(-0.35, 0.3)"}))
spec("a1_bayes_sign_uniform", "uniform priors on both sides of zero, one of them wholly positive, a lognormal coefficient left out",
     edit(with_model(base2(), type="rppanel",
                     priors={"b_time": "U(-0.1, 0.02)", "b_cost": "N(-1.4, 2)", "b_tr": "U(0.1, 0.5)"},
                     random={"b_cost": "-lognormal(0.5)"}), rows=12, blocks=2))

# ---------------------------------------------------------------- identification (the messages come from dd_identify)
gn = guard()
gn["altLevels"]["a"]["quality"] = [1, 2]
gn["altLevels"]["b"]["quality"] = [1, 2]
spec("a1_identify_constant", "a constant next to dummies whose base level only the status quo has (self-test gn)", gn, designs=["random"])
spec("a1_identify_scenario", "the main effect of a scenario variable (self-test gs)", {
    "alternatives": ["a", "b"], "rows": 12, "scenario": ["season"],
    "attributes": {"x": [0, 1, 2], "p": [1, 2, 3], "season": [0, 1]},
    "model": {"utility": {"a": "b_x*x + b_p*p + b_s*season", "b": "b_x*x + b_p*p + b_s*season"},
              "priors": {"b_x": 0.4, "b_p": -0.3, "b_s": 0.2}}}, designs=["random"])

# ---------------------------------------------------------------- size of the problem
spec("a1_size_exhaustive", "20 sets with repeats: every design can be evaluated (self-test)", {
    "alternatives": ["a", "b"], "rows": 5, "balance": "none", "dominance": False, "unique": False,
    "attributes": {"x1": [0, 1], "x2": [0, 1]},
    "model": {"utility": {"a": "b1*x1 + b2*x2", "b": "b1*x1 + b2*x2"}, "priors": {"b1": 1.5, "b2": -1}}}, designs=["random", "raw"])
for bd in (20000, 1000000, 100000000):
    spec("a1_size_exhaustive_bayes_%d" % bd, "the same with Bayesian priors and %d draws in the search: seconds, minutes, hours" % bd, {
        "alternatives": ["a", "b"], "rows": 5, "balance": "none", "dominance": False, "unique": False,
        "attributes": {"x1": [0, 1], "x2": [0, 1]},
        "model": {"utility": {"a": "b1*x1 + b2*x2", "b": "b1*x1 + b2*x2"}, "priors": {"b1": "N(1.5, 0.2)", "b2": -1}},
        "search": {"BayesDraws": bd}})
for rows in (3, 4, 5, 6, 7, 8, 9, 12):
    spec("a1_size_small_%d" % rows, "162 distinct tasks, %d rows: from seconds to thousands of years" % rows, small(rows),
         designs=["random"] if rows in (3, 12) else [])
spec("a1_size_limit", "a larger limit for the exhaustive search (ExhaustiveMax in spec.search), which the list with mirror images exceeds",
     small(4, search={"ExhaustiveMax": 3e7}))
spec("a1_size_limit_big", "the same with a list of more than 10^12 sets", small(6, search={"ExhaustiveMax": 1e12}))
spec("a1_size_limit_low", "a low limit: 15504 designs are too many, and evaluating them would take a second", {
    "alternatives": ["a", "b"], "rows": 5, "balance": "none", "dominance": False, "unique": False,
    "attributes": {"x1": [0, 1], "x2": [0, 1]},
    "model": {"utility": {"a": "b1*x1 + b2*x2", "b": "b1*x1 + b2*x2"}, "priors": {"b1": 1.5, "b2": -1}},
    "search": {"ExhaustiveMax": 1000}})
spec("a1_size_thousand", "32 thousand tasks, 16 thousand of them distinct: too many for the efficiency bound", {
    "alternatives": ["a", "b"], "rows": 30, "dominance": False,
    "attributes": {"x1": [0, 1, 2, 3, 4, 5], "x2": [0, 1, 2, 3, 4, 5], "x3": [1, 2, 3, 4, 5]},
    "model": {"utility": {"a": "b1*x1 + b2*x2 + b3*x3", "b": "b1*x1 + b2*x2 + b3*x3"},
              "priors": {"b1": 0.2, "b2": -0.3, "b3": 0.15}}}, designs=["raw"])
spec("a1_size_billion", "4.3 billion tasks, a rule that excludes part of them: the share comes from 4000 random tasks",
     many(8, [0, 1, 2, 3], 16, reject=["a.x1 == 0 & b.x1 == 0", "a.x2 + b.x2 > 5"]), designs=["raw"])
spec("a1_size_huge", "10^19 tasks (self-test): powers of ten everywhere", many(16, [0, 1, 2, 3], 40, dominance=False))
spec("a1_size_million", "1.7 million tasks, few of them feasible", many(
    4, [0, 1, 2, 3, 4, 5], 12, reject=["a.x1 ~= b.x2", "a.x3 < 3", "b.x4 > 1 | a.x4 > 1", "a.x2 > 0 & b.x1 > 0"]))

# ---------------------------------------------------------------- a fixed alternative next to designed ones
spec("a1_dominance_true", "dominance = true: the status quo is still not on the list, so tasks with a programme that is no better are counted",
     edit(base3(), dominance=True), designs=["random", "raw"])
spec("a1_dominance_off", "dominance = 'off' as text", edit(base3(), dominance="off"), designs=["raw"])
go = guard()
go["alternatives"] = ["a", "b", "none"]
go.pop("fixed")
go.pop("altLevels")
go["attributes"]["cost"] = [10, 20, 30, 40]
u = "b_q.dummy*quality + b_acc*access + b_cost*cost"
go["model"] = {"utility": {"a": u, "b": u, "none": "asc_none"},
               "priors": {"b_q": [0.35, 0.6], "b_acc": 0.3, "b_cost": -0.03, "asc_none": 0.2}}
spec("a1_optout", "an opt-out without levels gets no remark on dominated programmes (self-test go)", go, designs=["raw"])
sp = base3()
sp["attributes"]["cost"] = [10, 20, 30, 40]
sp.pop("altLevels")
sp["fixed"] = {"sq": {"quality": 0, "access": 0}}
spec("a1_sq_partial", "a fixed alternative with levels of some attributes only is not compared", sp, designs=["raw"])
s2 = base3()
s2["alternatives"] = ["a", "old", "b", "sq"]
s2["fixed"] = {"sq": {"quality": 0, "access": 0, "cost": 0}, "old": {"quality": 1, "access": 0, "cost": 10}}
s2["model"]["utility"] = {"a": U3, "b": U3, "sq": "asc_sq", "old": "asc_old + " + U3}
s2["model"]["priors"]["asc_old"] = -0.1
s2["rows"] = 24
spec("a1_two_fixed", "two fixed alternatives, one of them between the designed ones", s2, designs=["random", "raw"])
sh = with_priors(base3(), asc_sq=2.5)
spec("a1_share", "a constant that takes most choices", sh, designs=["random"])

# ---------------------------------------------------------------- other evaluations of case designs
MIX = {"EvalRandomDraws": 64, "EvalBayesDraws": 16, "EvalPanelRespondents": 100}
EVALUATIONS = [
    dict(id="panel_blocks_exact_importance", caseId="panel_blocks_exact", tag="search",
         options=dict(MIX, PanelIntegration="importance", EvalPanelDraws=16)),
    dict(id="panel_blocks_exact_importance_more", caseId="panel_blocks_exact", tag="random",
         options=dict(MIX, PanelIntegration="importance", EvalPanelDraws=64)),
    dict(id="panel_simulated_importance", caseId="panel_simulated", tag="random",
         options=dict(MIX, PanelIntegration="importance", EvalPanelDraws=16, PanelExactMax=100)),
    dict(id="panel_simulated_importance_many", caseId="panel_simulated", tag="random",
         options=dict(MIX, PanelIntegration="importance", EvalPanelDraws=32, PanelExactMax=100, EvalPanelRespondents=1000)),
    dict(id="panel_unit_design_blocks", caseId="panel_unit_design", tag="random", blocks=[1, 1, 1, 1, 2, 2, 2, 2],
         options=dict(MIX, PanelIntegration="prior", PanelExactMax=100)),
    dict(id="panel_unit_design_importance", caseId="panel_unit_design", tag="random", blocks=[1, 1, 1, 2, 2, 2, 3, 3],
         options=dict(MIX, PanelIntegration="importance", EvalPanelDraws=16, PanelExactMax=100)),
    dict(id="mnl_plus_panel_importance", caseId="mnl_plus_panel", tag="search",
         options=dict(MIX, PanelIntegration="importance", EvalPanelDraws=16)),
    dict(id="panel_bayes_lognormal_importance", caseId="panel_bayes_lognormal", tag="random",
         options=dict(MIX, PanelIntegration="importance", EvalPanelDraws=16, PanelBayesDraws=3)),
    dict(id="task_t18_importance", caseId="task_t18_lognormal_cost", tag="search",
         options=dict(MIX, PanelIntegration="importance", EvalPanelDraws=16)),
]

# ---------------------------------------------------------------- results with fields set by hand
PATCHES = []


def patch(id, about, case, tag, sets, search=False):
    PATCHES.append(dict(id=id, about=about, caseId=case, tag=tag, search=search,
                        set=[dict(path=p, value=v) if not isinstance(v, dict) or "remove" not in v else dict(path=p, **v)
                             for p, v in sets]))


def remove(name):
    return {"remove": name}


patch("search_timed_out", "the time limit stopped the search", "base3", "search", [("search.timedOut", True)], search=True)
patch("search_developed_agree", "five starts, two of them developed further, which agree", "base3", "search", [
    ("search.starts", 5), ("search.startObjectives", [0.0939, 0.0940, 0.097, 0.0941, 0.1]), ("search.startKicks", [4, 2, 0, 0, 0]),
    ("search.method", "both"), ("search.methodReason", "level frequencies have room, so whole tasks can be replaced as well")], search=True)
patch("search_one_developed", "only one start was developed further: all starts count", "base3", "search", [
    ("search.starts", 5), ("search.startObjectives", [0.0939, 0.0940, 0.097, 0.0941, 0.1]), ("search.startKicks", [4, 0, 0, 0, 0]),
    ("search.method", "rowexchange"), ("search.methodReason", "asked for")], search=True)
patch("search_developed_disagree", "three starts developed further, only one near the best", "base3", "search", [
    ("search.starts", 5), ("search.startObjectives", [0.0939, 0.0960, 0.097, 0.11, 0.1]), ("search.startKicks", [4, 2, 1, 0, 0]),
    ("search.method", "exhaustive"), ("search.methodReason", "asked for")], search=True)
patch("search_no_kicks_field", "a search without the field startKicks, a method that has no name of its own", "base3", "search", [
    ("search", remove("startKicks")), ("search.starts", 3), ("search.startObjectives", [0.2, 0.1, 0.3]),
    ("search.method", "orthogonal array"), ("search.methodReason", "spec.type")], search=True)
patch("search_two_starts", "two starts: nothing on their agreement", "base3", "search", [
    ("search.starts", 2), ("search.startObjectives", [0.0939, 0.2])], search=True)
patch("search_no_method", "a search without the field method", "base3", "search", [
    ("search", remove("method")), ("search.starts", 4), ("search.startObjectives", [0.12345678, 0.12345679, 0.5, 0.1246]),
    ("search.startKicks", [0, 0, 0, 0])], search=True)
patch("search_nan_start", "a start without an objective", "base3", "search", [
    ("search.starts", 3), ("search.startObjectives", [0.1, None, 0.1005]), ("search.startKicks", [0, 0, 0])], search=True)
patch("search_no_objectives", "a search without the objectives of its starts gives no remark", "base3", "search", [
    ("search", remove("startObjectives")), ("search.timedOut", True)], search=True)
patch("blocking_absent", "levels that are absent from a block although they need not be", "base3", "search", [
    ("blocking.absentAvoidable", 2)], search=True)
patch("blocking_only", "a result without a search but with a blocking", "base3", "random", [
    ("blocking.absentAvoidable", 1)])
patch("sample_weakest", "the weakest parameter against the median of the others (self-test)", "base3", "search", [
    ("models(1).Sestimate", [2, 4, 20, 900])])
patch("sample_weakest_even", "the median of an even number of others is a half", "base3", "search", [
    ("models(1).Sestimate", [900, 2, None, 5])])
patch("sample_one_parameter", "one parameter in the criterion", "base3", "search", [
    ("models(1).Sestimate", [2, 4, 20, 900]), ("models(1).inCriterion", [False, True, False, False])])
patch("sample_no_blocks", "the same result without blocks: respondents are replications", "base3", "search", [
    ("blocks", [1] * 12), ("models(1).Sestimate", [2.5, 3.5, 0.5, 1.5])])
patch("second_model_unidentified", "the second model is not identified, the first is", "two_models", "search", [
    ("models(2).identified", False)])
patch("bayes_not_identified", "a share of the prior draws for which the model is not identified", "water_main_bayes", "search", [
    ("models(1).bayes.shareNotIdentified", 0.03125)])
patch("bayes_not_identified_most", "the same, most draws", "water_main_bayes", "random", [
    ("models(1).bayes.shareNotIdentified", 0.9995)])
PG = {"integration": "importance", "tasks": 6, "ess": 812.5, "noise": 0.0849, "pooled": False, "se": 0.004}
patch("panel_noisy", "importance sampling with a noisy information", "panel_blocks_exact", "search", [
    ("models(1).panelIntegration", PG)])
patch("panel_pooled", "the noise-corrected estimate was not positive definite; simulation noise of the D-error above 1%",
      "panel_blocks_exact", "search", [("models(1).panelIntegration", dict(PG, noise=-0.3, pooled=True, se=0.0234))])
patch("panel_quiet", "importance sampling without remark (noise 5% exactly, se 1% exactly)", "panel_blocks_exact", "random", [
    ("models(1).panelIntegration", dict(PG, noise=0.05, se=0.01))])
patch("panel_prior_short", "shared draws with four tasks per respondent: no remark on them; a large simulation noise",
      "panel_blocks_exact", "search", [("models(1).panelIntegration", dict(PG, integration="prior", tasks=4, se=0.5))])
patch("panel_no_se", "a panel diagnostic without the field se (a result of an older version)", "panel_blocks_exact", "search", [
    ("models(1).panelIntegration", {"integration": "importance", "tasks": 6, "ess": 100, "noise": 0.2, "pooled": False})])
patch("panel_second_model", "the panel model is the second model", "mnl_plus_panel", "search", [
    ("models(2).panelIntegration", dict(PG, noise=0.5, se=0.1234))])
patch("probabilities_three", "a predicted share above 70% and near-certain choices set by hand", "base3", "random", [
    ("meanShare", [0.1, 0.19, 0.71]), ("maxProbability", [0.95, 0.91, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.9])])
patch("probabilities_two", "two alternatives: no remark on the share of one of them", "base2", "random", [
    ("meanShare", [0.9, 0.1]), ("maxProbability", [0.95, 0.95, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5])])


if __name__ == "__main__":
    ids = [c["id"] for c in SPECS] + [e["id"] for e in EVALUATIONS] + [p["id"] for p in PATCHES]
    assert len(ids) == len(set(ids)), "ids must be unique"
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "specs.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump({"specs": SPECS, "evaluations": EVALUATIONS, "patches": PATCHES}, f, indent=1, ensure_ascii=True)
        f.write("\n")
    print(f"{len(SPECS)} specifications, {len(EVALUATIONS)} evaluations and {len(PATCHES)} patches written to specs.json")
