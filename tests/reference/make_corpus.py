"""Write corpus.json: the specifications for which MATLAB dumps reference numbers.

    python tests/reference/make_corpus.py

The corpus is data shared by both languages: dce_dev_reference.m (MATLAB) reads corpus.json and
writes cases/<id>.json, errors.json and INDEX.json; the Python tests read those. The gold
specifications of tests/ai_tasks/tasks.json and examples/pilot.json are added by the dumper itself.
Only the standard library is used. Edit the dictionaries below, run this file, then run the dumper.

A case has: id, about, spec, and optionally
  evaluate   options passed to dce_evaluate (small draw counts keep the files small),
  search     options passed to dce_design for the reference design (default: light effort),
  designs    which designs are evaluated: "search" (made by dce_design), "random" (feasible tasks
             drawn at random), "raw" (random tasks, feasible or not). Default: all three.
An error case has: id, spec, call ("check" or "evaluate"), and for "evaluate" a design (matrix of
level values) and optionally blocks.
"""
import copy
import json
import os

U3 = "b_q*quality + b_acc*access + b_cost*cost"


def base3():
    """Two programmes and a status quo with fixed levels and a constant."""
    return {
        "name": "base3",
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
    """Two unlabelled alternatives, three linear attributes."""
    u = "b_time*time + b_cost*cost + b_tr*transfers"
    return {
        "name": "base2",
        "alternatives": ["alt1", "alt2"],
        "rows": 12,
        "attributes": {"time": [20, 30, 40, 50], "cost": [4, 6, 8, 10], "transfers": [0, 1, 2]},
        "model": {"type": "mnl", "utility": {"alt1": u, "alt2": u},
                  "priors": {"b_time": -0.045, "b_cost": -0.24, "b_tr": -0.35}},
    }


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


CASES = []


def case(id, about, spec, **kw):
    spec = copy.deepcopy(spec)
    spec["name"] = id
    CASES.append(dict(id=id, about=about, spec=spec, **kw))


# ---------------------------------------------------------------- multinomial logit, fixed priors
case("base2", "two unlabelled alternatives, linear attributes, dominance and mirror images by default", base2())
case("base3", "status quo with fixed levels and a constant, alternative-specific levels, two blocks", base3())

s = base3()
s["alternatives"] = ["sq", "a", "b"]
s["rows"] = 24
s["blocks"] = 3
s["attributes"]["cost"] = [0, 20, 40, 80, 120]
s["altLevels"] = {"a": {"cost": [20, 40, 80, 120]}, "b": {"cost": [20, 40, 80, 120]}}
u = "b_q.dummy*quality + b_acc*access + b_cost*cost"
s["model"] = {"type": "mnl", "utility": {"sq": "asc_sq + " + u, "a": u, "b": u},
              "priors": {"asc_sq": 0.2, "b_q": [0.35, 0.60], "b_acc": 0.3, "b_cost": -0.012}}
s["reject"] = ["a.quality == 0 & a.access == 0", "b.quality == 0 & b.access == 0"]
case("water_main_fixed", "the example of SPEC.md with fixed priors: dummy coding, status quo first, reject rules", s)

u = "asc + b_brand.effects*brand + b_lab.dummy*label + b_p*price + b_pl.dummy*label*price + b_p2*price*price"
case("coding_mix", "effects coding with a base that is not the first level, dummy coding, a dummy interaction, "
     "a quadratic term, an alternative without utility", {
         "alternatives": ["a", "b", "none"], "rows": 24, "blocks": 2,
         "attributes": {"brand": [1, 2, 3], "label": [0, 1, 2], "price": [1.5, 2, 2.5, 3]},
         "base": {"brand": 2},
         "model": {"type": "MNL", "utility": {"a": u, "b": u},
                   "priors": {"asc": 1.2, "b_brand": [0.3, -0.1], "b_lab": [0.2, 0.45], "b_p": -0.9,
                              "b_pl": [-0.05, -0.1], "b_p2": 0.05}},
         "dominance": False, "criterion": "D"})

u = "b_time*time + b_price*price + b_tb*time*purpose + b_s.dummy*season*price"
case("scenario", "two scenario variables (one dummy coded in an interaction), a rule on a scenario variable", {
    "alternatives": ["opt1", "opt2"], "rows": 18, "blocks": 2,
    "attributes": {"time": [60, 90, 120], "price": [50, 80, 110], "purpose": [0, 1], "season": [1, 2, 3]},
    "scenario": ["purpose", "season"],
    "model": {"utility": {"opt1": u, "opt2": u},
              "priors": {"b_time": -0.02, "b_price": -0.03, "b_tb": -0.015, "b_s": [-0.004, 0.006]}},
    "reject": ["purpose == 1 & season == 3 & opt1.time == 120 & opt2.time == 120"]})

lab = {
    "alternatives": ["car", "bus", "train"], "rows": 18, "blocks": 2,
    "attributes": {"time": [25, 30, 35, 40, 45, 50, 55, 70], "cost": [5, 8, 11, 12, 16, 18, 24],
                   "headway": [10, 20, 30, 60]},
    "altLevels": {"car": {"time": [30, 40, 50], "cost": [12, 18, 24]},
                  "bus": {"time": [40, 55, 70], "cost": [5, 8, 11], "headway": [10, 20, 30]},
                  "train": {"time": [25, 35, 45], "cost": [8, 12, 16], "headway": [30, 60]}},
    "model": {"type": "mnl",
              "utility": {"car": "b_time*time + b_cost*cost",
                          "bus": "asc_bus + b_time*time + b_cost*cost + b_head*headway",
                          "train": "asc_train + b_time*time + b_cost*cost + b_head*headway"},
              "priors": {"b_time": -0.04, "b_cost": -0.09, "b_head": -0.015, "asc_bus": -0.6, "asc_train": -0.2}}}
case("labelled_dominance_list", "labelled alternatives with their own levels; dominance between named alternatives, "
     "one of which lacks an attribute", edit(lab, dominance=["car", "bus", "train"]))

case("dominance_list_sq", "dominance list that names a status quo whose utility is a constant only",
     edit(base3(), dominance=["a", "b", "sq"], rows=16))

s = base2()
s["model"]["priors"]["b_tr"] = 0
case("dominance_zero_prior", "a zero prior: the attribute cannot be ranked in the dominance check", s)
case("dominance_off", "dominance = false: no dominance rule and no mirror pairs", edit(base2(), dominance=False))
case("dominance_text_on", "dominance = 'ON' as text, mirror = false, unique = false",
     edit(base2(), dominance="ON", mirror=False, unique=False))

case("frequency_rules", "exact counts, bounds, a rule for one alternative only, rows that do not divide evenly",
     edit(base2(), rows=14, frequency={
         "time": {"exact": [2, 4, 4, 4]},
         "cost": {"alt1": {"min": 2, "max": [5, 5, 4, 4]}},
         "transfers": {"min": [3, 3, 3]}}))

case("balance_none_maxprob", "balance = 'none', maxProb, require with functions",
     edit(base3(), balance="NONE", maxProb=0.7, rows=14, blocks=None,
          require=["abs(a.cost - b.cost) <= 20", "max(a.quality, b.quality) >= 1"]))

case("constraint_operators", "every operator and function a constraint may use, references to fixed levels",
     edit(base3(), rows=14, dominance=False, reject=[
         "~(a.quality ~= b.quality) & a.access == b.access & a.cost == b.cost",
         "a.cost - sq.cost > 30 & -a.quality + 1 >= 1 | b.cost / 10 * 2 == 8 & b.quality .* b.access ./ 2 >= 1",
         "mod(a.cost + b.cost, 30) == 0 & xor(a.access, b.access) & not(a.quality)",
         "and(a.cost >= 3e1, b.cost <= .5e2) & or(a.quality == 2, false) & true",
         "min(a.cost, b.cost) > 25 & floor(a.cost / 15) == ceil(b.cost / 25) & round(a.quality / 2) == 1",
         "(a.quality > 1) == (b.quality > 1) & a.access + b.access == 2 & a.cost < 20",
         "+a.cost < -b.cost + 30 & ~a.access",
     ]))

u = "b_q.dummy*quality + b_fee*fee"
case("decimal_levels", "levels of a range (0.30000000000000004, 5.5e-17) are read as the decimals they stand for", {
    "alternatives": ["a", "b"], "rows": 12,
    "attributes": {"fee": [0.1, 0.2, 0.30000000000000004, 0.4, 0.5],
                   "quality": [-0.3, -0.19999999999999998, -0.09999999999999998, 5.551115123125783e-17, 0.1]},
    "base": {"quality": 0},
    "model": {"utility": {"a": u, "b": u},
              "priors": {"b_q": [-0.3, -0.2, -0.1, 0.1], "b_fee": -2}},
    "reject": ["a.fee == 0.30000000000000004 & b.fee == 0.3", "a.quality == 0 & b.quality == 0",
               "abs(a.fee - b.fee) > 0.35"]})

u = "b_new*new + b_price*price + b_small*small"
case("units", "attributes in very different units: the test for a singular information matrix must not depend on them", {
    "alternatives": ["a", "b"], "rows": 12,
    "attributes": {"new": [0, 1], "price": [1000000, 2000000, 3000000], "small": [0.001, 0.002, 0.003, 0.004]},
    "model": {"utility": {"a": u, "b": u},
              "priors": {"b_new": 0.4, "b_price": -5e-7, "b_small": 100}}})

case("exclude_nuisance", "a parameter left out of the criterion as a nuisance parameter", edit(base3(), exclude=["b_acc"]))
case("exclude_known", "parameters left out of the criterion and taken as known",
     edit(base3(), exclude=["b_acc", "asc_sq"], excludeMode="known"))
case("constants_false", "constants out of the criterion", edit(base3(), constants=False))
case("criterion_a", "A-error as the criterion", edit(base3(), criterion="a"))

s = base3()
m1 = s.pop("model")
m1["name"] = "main"
m2 = copy.deepcopy(m1)
m2["name"] = "interaction"
u2 = U3 + " + b_qa*quality*access"
m2["utility"] = {"a": u2, "b": u2, "sq": "asc_sq"}
m2["priors"] = {"b_q": 0.4, "b_acc": 0.3, "b_cost": -0.025, "asc_sq": 0.1, "b_qa": 0.15}
s["models"] = [m1, m2]
s["weights"] = [2, 1]
case("two_models", "two multinomial logit models with weights", s)

u = "b_q.dummy[0.3|0.6]*quality + b_acc[ 0.4 ]*access + b_cost[-0.03]*cost"
s = base3()
s["model"] = {"utility": {"a": u, "b": "b_q.d*quality + b_acc*access + b_cost*cost", "sq": "asc_sq[0.2]"}}
case("inline_priors", "priors written in the utility strings, short coding suffix", s)

u = "b_q*quality + b_cost*cost + b_w*warranty"
case("single_level", "an attribute with one level is a constant, except where altLevels gives levels", {
    "alternatives": ["a", "b", "c"], "rows": 12,
    "attributes": {"quality": [1, 2, 3], "cost": [10, 20, 30], "warranty": [2]},
    "altLevels": {"c": {"warranty": [1, 3, 5]}},
    "model": {"utility": {"a": u, "b": u, "c": "asc_c + " + u},
              "priors": {"b_q": 0.4, "b_cost": -0.05, "b_w": 0.1, "asc_c": -0.2}}})

u = "b_x*x*y*z + b_y*y + b_z*z + b_x1*x"
case("three_factors", "a term with three varying factors; logical levels; four alternatives", {
    "alternatives": ["a", "b", "c", "d"], "rows": 16, "blocks": 4,
    "attributes": {"x": [1, 2], "y": [False, True], "z": [1, 2, 4, 8]},
    "model": {"utility": {"a": u, "b": u, "c": u, "d": "asc_d"},
              "priors": {"b_x": 0.02, "b_y": 0.3, "b_z": -0.1, "b_x1": 0.2, "asc_d": -0.5}},
    "balance": "none"})

s = base3()
s["name"] = "x"
s["labels"] = {"quality": ["poor", "moderate", "good"], "access": ["no", "yes"]}
s["notes"] = ["Priors from the pilot of 2025.", "Za\u017c\u00f3\u0142\u0107 g\u0119\u015bl\u0105 ja\u017a\u0144."]
s["search"] = {"Seed": 3, "Restarts": 2, "Kicks": 2}
s["panelUnit"] = "design"
case("labels_notes_search", "labels, notes with characters outside ASCII, a search block", s)

# ---------------------------------------------------------------- Bayesian priors
s = base3()
s["alternatives"] = ["sq", "a", "b"]
s["rows"] = 24
s["blocks"] = 3
s["attributes"]["cost"] = [0, 20, 40, 80, 120]
s["altLevels"] = {"a": {"cost": [20, 40, 80, 120]}, "b": {"cost": [20, 40, 80, 120]}}
u = "b_q.dummy*quality + b_acc*access + b_cost*cost"
s["model"] = {"type": "mnl", "utility": {"sq": "asc_sq + " + u, "a": u, "b": u},
              "priors": {"asc_sq": "N(0.2, 0.25)", "b_q": ["N(0.35, 0.15)", "N(0.60, 0.15)"], "b_acc": 0.3,
                         "b_cost": "N(-0.012, 0.004)"}}
s["reject"] = ["a.quality == 0 & a.access == 0", "b.quality == 0 & b.access == 0"]
BAYES = {"EvalBayesDraws": 64}
case("water_main_bayes", "the example of SPEC.md: Bayesian normal priors, mean over the draws", s,
     evaluate=BAYES, search={"Restarts": 1, "Kicks": 2, "BayesDraws": 32})
s2 = copy.deepcopy(s)
s2["model"]["priors"] = {"asc_sq": "uniform(0, 0.4)", "b_q": "N(0.35,0.15)|0.6", "b_acc": "(u, 0.1, 0.5)",
                         "b_cost": "normal(-0.012, 0.004)"}
s2["model"]["stat"] = "median"
s2["criterion"] = "a"
case("bayes_median_uniform", "uniform and normal priors in every spelling, median over the draws, A-error", s2,
     evaluate=BAYES, search={"Restarts": 1, "Kicks": 2, "BayesDraws": 32})
case("bayes_halton", "Bayesian priors with Halton points: MATLAB's draws can be reproduced exactly (radical inverse "
     "and one shift per dimension from the Mersenne Twister)", s,
     evaluate={"EvalBayesDraws": 64, "DrawType": "halton"}, designs=["random"])
s3 = copy.deepcopy(s)
s3["model"]["stat"] = "fixed"
case("bayes_stat_fixed", "Bayesian priors used at their means (stat = 'fixed')", s3)

# ---------------------------------------------------------------- mixed logit
u = "b_q*quality + b_acc*access + b_cost*cost + b_t*time + b_c*comfort"
RP = {
    "alternatives": ["a", "b", "sq"], "rows": 12, "blocks": 2,
    "attributes": {"quality": [0, 1, 2], "access": [0, 1], "cost": [10, 20, 30, 40], "time": [1, 2, 3],
                   "comfort": [0, 1]},
    "model": {"type": "rp",
              "utility": {"a": u, "b": u, "sq": "asc_sq"},
              "priors": {"b_q": 0.5, "b_acc": 0.4, "b_cost": -3.5, "b_t": -0.2, "b_c": 0.3, "asc_sq": 0.2},
              "random": {"b_q": "normal(0.4)", "b_acc": "uniform(0.3)", "b_cost": "-lognormal(0.5)",
                         "b_t": "triangular(0.15)", "b_c": "fixed"}}}
MIX = {"EvalRandomDraws": 64, "EvalBayesDraws": 16, "EvalPanelRespondents": 100, "PanelIntegration": "prior"}
LIGHT = {"Restarts": 1, "Kicks": 1}
case("rp_four_distributions", "cross-sectional mixed logit: normal, uniform, negative lognormal, triangular, fixed",
     RP, evaluate=MIX, search=LIGHT)
s = copy.deepcopy(RP)
s["model"]["random"]["b_q"] = "normal(U(0.2, 0.6))"
s["model"]["priors"]["b_acc"] = "N(0.4, 0.1)"
case("rp_bayes", "cross-sectional mixed logit with a Bayesian mean and a Bayesian spread", s, evaluate=MIX, search=LIGHT)

u = "b_q*quality + b_acc*access + b_cost*cost"
PANEL = {
    "alternatives": ["a", "b", "sq"], "rows": 12, "blocks": 2,
    "attributes": {"quality": [0, 1, 2], "access": [0, 1], "cost": [10, 20, 30, 40]},
    "model": {"type": "rppanel",
              "utility": {"a": u, "b": u, "sq": "asc_sq"},
              "priors": {"b_q": 0.5, "b_acc": 0.4, "b_cost": -0.03, "asc_sq": 0.2},
              "random": {"b_q": "normal(0.4)", "b_acc": "normal(0.5)"}}}
case("panel_blocks_exact", "panel mixed logit, two blocks of six tasks: all 729 choice sequences are listed",
     PANEL, evaluate=MIX, search=LIGHT)
case("panel_simulated", "panel mixed logit, sequences of simulated respondents (PanelExactMax = 100)",
     PANEL, evaluate=dict(MIX, PanelExactMax=100), search=LIGHT, designs=["random"])
case("panel_unit_design", "panel mixed logit, a respondent answers every row (panelUnit = 'design')",
     edit(PANEL, panelUnit="design", rows=8, blocks=None), evaluate=dict(MIX, PanelExactMax=100), search=LIGHT,
     designs=["random"])
s = copy.deepcopy(PANEL)
s["model"]["type"] = "mxl-panel"
s["model"]["priors"]["b_cost"] = -3.5
s["model"]["random"] = {"b_q": "normal(N(0.4, 0.05))", "b_cost": "-ln(0.5)"}
s["model"]["priors"]["b_acc"] = "U(0.2, 0.6)"
case("panel_bayes_lognormal", "panel mixed logit with a lognormal coefficient, Bayesian mean and spread", s,
     evaluate=dict(MIX, PanelBayesDraws=3), search=LIGHT, designs=["random"])
s = copy.deepcopy(PANEL)
m1 = {"name": "MNL", "type": "mnl", "utility": s["model"]["utility"],
      "priors": {"b_q": 0.4, "b_acc": 0.3, "b_cost": -0.025, "asc_sq": 0.25}}
m2 = dict(s.pop("model"), name="MXL")
s["models"] = [m1, m2]
case("mnl_plus_panel", "a multinomial logit and a panel mixed logit, equal weights", s, evaluate=MIX, search=LIGHT)

# ---------------------------------------------------------------- other design types
u = "b_q*quality + b_p*price"
FULL = {"alternatives": ["left", "right"], "type": "full",
        "attributes": {"quality": [1, 2, 3], "price": [10, 20, 30]},
        "model": {"type": "mnl", "utility": {"left": u, "right": u}, "priors": {"b_q": 0.5, "b_p": -0.05}}}
case("full_factorial", "full factorial without dominated, identical and mirrored tasks", FULL)
case("full_fraction", "random fraction of a full factorial, in blocks", edit(FULL, rows=12, blocks=2))
u = "b_range*range + b_charge*charge + b_price*price"
case("orthogonal", "orthogonal design, all columns in one array, blocks", {
    "alternatives": ["alt1", "alt2"], "rows": 36, "blocks": 3, "type": "orthogonal",
    "attributes": {"range": [300, 400, 500], "charge": [20, 40, 60], "price": [120, 160]},
    "model": {"type": "mnl", "utility": {"alt1": u, "alt2": u}}})

# ============================================================================ errors
ERRORS = []


def err(id, spec, call="check", **kw):
    ERRORS.append(dict(id=id, spec=spec, call=call, **kw))


b3, b2 = base3(), base2()
err("type_not_object", [1, 2])
err("unknown_field", edit(b3, atributes={"x": [1, 2]}))
err("name_not_text", edit(b3, name=5))
err("no_alternatives", edit(b3, alternatives=None))
err("one_alternative", edit(b2, alternatives="alt1"))
err("alternative_name", edit(b2, alternatives=["alt1", "2nd"]))
err("alternatives_repeated", edit(b2, alternatives=["alt1", "alt1"]))
err("alternatives_numbers", edit(b2, alternatives=[1, 2]))
err("rows_missing", edit(b3, rows=None))
err("rows_text", edit(b3, rows="12"))
err("rows_fraction", edit(b3, rows=12.5))
err("rows_one", edit(b3, rows=1))
err("rows_bool", edit(b3, rows=True))
err("blocks_zero", edit(b3, blocks=0))
err("blocks_above_rows", edit(b3, blocks=13))
err("attributes_missing", edit(b3, attributes=None))
err("attributes_list", edit(b3, attributes=[1, 2, 3]))
err("attribute_named_as_alternative", edit(b2, attributes=dict(b2["attributes"], alt1=[1, 2])))
err("levels_text", edit(b2, attributes=dict(b2["attributes"], time="fast")))
err("levels_empty", edit(b2, attributes=dict(b2["attributes"], time=[])))
err("levels_null", edit(b2, attributes=dict(b2["attributes"], time=[20, None])))
err("levels_repeated", edit(b2, attributes=dict(b2["attributes"], time=[20, 30, 20])))
err("altlevels_not_object", edit(b3, altLevels=[1, 2]))
err("altlevels_unknown_alternative", edit(b3, altLevels={"c": {"cost": [10, 20]}}))
err("altlevels_alternative_not_object", edit(b3, altLevels={"a": [10, 20]}))
err("altlevels_unknown_attribute", edit(b3, altLevels={"a": {"price": [10, 20]}}))
err("altlevels_one_level", edit(b3, altLevels={"a": {"cost": [10]}}))
err("scenario_unknown", edit(b2, scenario=["purpose"]))
err("scenario_number", edit(b2, scenario=3))
err("scenario_one_level", edit(b2, attributes=dict(b2["attributes"], transfers=[1]), scenario=["transfers"]))
err("fixed_not_object", edit(b3, fixed="sq"))
err("fixed_unknown_alternative", edit(b3, fixed={"c": {"cost": 0}}))
err("fixed_alternative_not_object", edit(b3, fixed={"sq": 0}))
err("fixed_unknown_attribute", edit(b3, fixed={"sq": {"price": 0}}))
err("fixed_not_scalar", edit(b3, fixed={"sq": {"quality": [0, 1], "access": 0, "cost": 0}}))
err("fixed_text", edit(b3, fixed={"sq": {"quality": "0", "access": 0, "cost": 0}}))
s = edit(b2, scenario=["transfers"], fixed={"alt1": {"transfers": 0}})
err("fixed_scenario", s)
err("base_not_object", edit(b3, base=2))
err("base_unknown_attribute", edit(b3, base={"price": 0}))
err("base_not_scalar", edit(b3, base={"quality": [0, 1]}))
err("base_not_a_level", edit(b3, base={"quality": 5}))
err("model_and_models", edit(b3, models=[b3["model"]]))
err("no_model", edit(b3, model=None))
err("models_empty", edit(b3, model=None, models=[]))
err("models_text", edit(b3, model=None, models="mnl"))
err("model_not_object", edit(b3, model=None, models=[1, 2]))
err("model_unknown_field", with_model(b3, prior={"b_q": 1}))
err("model_unknown_type", with_model(b3, type="probit"))
err("utility_missing", with_model(b3, utility=None))
err("utility_text", with_model(b3, utility="b_q*quality"))
err("utility_unknown_alternative", with_model(b3, utility=dict(b3["model"]["utility"], c="asc_c")))
err("utility_unknown_attribute", with_model(b3, utility=dict(b3["model"]["utility"], a="b_q*quality + b_p*price")))
err("utility_empty_term", with_model(b3, utility=dict(b3["model"]["utility"], a="b_q*quality + + b_cost*cost")))
err("utility_minus", with_model(b3, utility=dict(b3["model"]["utility"], a="b_q*quality - b_cost*cost")))
err("utility_bad_head", with_model(b3, utility=dict(b3["model"]["utility"], a="2*quality")))
err("utility_bad_coding", with_model(b3, utility=dict(b3["model"]["utility"], a="b_q.dumy*quality")))
err("utility_bad_bracket", with_model(b3, utility=dict(b3["model"]["utility"], a="b_q[0.5*quality")))
err("utility_bad_attribute", with_model(b3, utility=dict(b3["model"]["utility"], a="b_q*quality*2")))
err("attribute_unused", edit(b3, attributes=dict(b3["attributes"], extra=[1, 2])))
err("nothing_varies", {"alternatives": ["a", "b"], "rows": 4, "attributes": {"x": [1]},
                       "model": {"utility": {"a": "asc + b*x"}, "priors": {"b": 1}}})
err("coded_constant", with_model(b3, utility=dict(b3["model"]["utility"], sq="asc_sq.dummy")))
err("coded_one_level", {"alternatives": ["a", "b"], "rows": 4, "attributes": {"x": [1], "y": [1, 2]},
                        "model": {"utility": {"a": "b.dummy*x + c*y", "b": "c*y"}}})
err("two_codings", with_model(b3, utility={"a": "b_q.dummy*quality + b_acc*access + b_cost*cost", "b": U3, "sq": "asc_sq"},
                              priors=None))
err("coded_two_attributes", with_model(b3, utility={"a": "b_q.dummy*quality + b_acc*access + b_cost*cost",
                                                    "b": "b_q.dummy*access + b_cost*cost", "sq": "asc_sq"}, priors=None))
err("two_inline_priors", with_model(b3, utility={"a": "b_q[0.5]*quality + b_cost*cost", "b": "b_q[0.6]*quality + b_cost*cost",
                                                 "sq": "asc_sq"}, priors=None))
err("prior_inline_and_field", with_model(b3, utility=dict(b3["model"]["utility"], a="b_q[0.5]*quality + b_acc*access + b_cost*cost")))
err("four_factors", {"alternatives": ["a", "b"], "rows": 8,
                     "attributes": {"w": [1, 2], "x": [1, 2], "y": [1, 2], "z": [1, 2]},
                     "model": {"utility": {"a": "b*w*x*y*z", "b": "b*w*x*y*z"}}})
err("no_parameters", with_model(b3, utility={"a": "", "b": "0", "sq": ""}, priors=None))
err("parameter_never_enters", {"alternatives": ["a", "b", "sq"], "rows": 8,
                               "attributes": {"q": [0, 1, 2], "c": [1, 2]},
                               "fixed": {"sq": {"q": 0, "c": 0}},
                               "model": {"utility": {"a": "b_c*c", "b": "b_c*c", "sq": "b_q.dummy*q"}}})
err("fixed_coded_not_a_level", {"alternatives": ["a", "b", "sq"], "rows": 8,
                                "attributes": {"q": [0, 1, 2], "c": [1, 2]},
                                "fixed": {"sq": {"q": 7, "c": 0}},
                                "model": {"utility": {"a": "b_q.dummy*q + b_c*c", "b": "b_q.dummy*q + b_c*c",
                                                      "sq": "b_q.dummy*q"}}})
err("altlevels_coded_not_a_level", {"alternatives": ["a", "b"], "rows": 8,
                                    "attributes": {"q": [0, 1, 2], "c": [1, 2]},
                                    "altLevels": {"a": {"q": [1, 2, 3]}},
                                    "model": {"utility": {"a": "b_q.dummy*q + b_c*c", "b": "b_q.dummy*q + b_c*c"}}})
err("priors_not_object", with_model(b3, priors=[0.5, 0.4]))
err("priors_unknown_parameter", with_model(b3, priors=dict(b3["model"]["priors"], b_price=1)))
err("priors_wrong_count", with_model(b3, priors=dict(b3["model"]["priors"], b_q=[0.5, 0.6])))
err("priors_bad_text", with_model(b3, priors=dict(b3["model"]["priors"], b_q="about 0.5")))
err("priors_decimal_comma", with_model(b3, priors=dict(b3["model"]["priors"], b_q="0,5")))
err("priors_sd_zero", with_model(b3, priors=dict(b3["model"]["priors"], b_q="N(0.5, 0)")))
err("priors_bounds", with_model(b3, priors=dict(b3["model"]["priors"], b_q="U(0.5, 0.1)")))
err("priors_null", with_model(b3, priors=dict(b3["model"]["priors"], b_q=None)))
err("priors_object", with_model(b3, priors=dict(b3["model"]["priors"], b_q={"mean": 0.5})))
err("random_in_mnl", with_model(b3, random={"b_q": "normal(0.3)"}))
err("rp_without_random", with_model(b3, type="rp"))
err("random_unknown_parameter", with_model(b3, type="rp", random={"b_x": "normal(0.3)"}))
err("random_number", with_model(b3, type="rp", random={"b_q": 0.3}))
err("random_bad_text", with_model(b3, type="rp", random={"b_q": "gamma(0.3)"}))
err("random_minus_normal", with_model(b3, type="rp", random={"b_q": "-normal(0.3)"}))
err("random_spread_zero", with_model(b3, type="rp", random={"b_q": "normal(0)"}))
err("random_spread_negative_bound", with_model(b3, type="rp", random={"b_q": "normal(U(-0.1, 0.3))"}))
err("stat_unknown", with_model(b3, stat="mode"))
err("criterion_unknown", edit(b3, criterion="g"))
err("criterion_number", edit(b3, criterion=1))
err("weights_count", edit(b3, weights=[1, 1]))
err("weights_negative", edit(b3, weights=[-1]))
err("weights_text", edit(b3, weights="1"))
err("weights_all_zero", edit(b3, weights=[0]))
err("exclude_mode", edit(b3, excludeMode="drop"))
err("exclude_unknown", edit(b3, exclude=["b_price"]))
err("exclude_all", edit(b3, exclude=["b_q", "b_acc", "b_cost", "asc_sq"]))
err("constants_text", edit(b3, constants="no"))
err("rows_too_few", edit(b2, rows=2))
s = with_model(b3, type="rppanel", random={"b_q": "normal(0.3)", "b_acc": "normal(0.3)", "b_cost": "normal(0.01)", "asc_sq": "normal(1)"})
err("panel_rows_too_few", edit(s, rows=2, blocks=2))
err("balance_unknown", edit(b3, balance="loose"))
err("frequency_not_object", edit(b2, frequency=[4, 4, 4]))
err("frequency_unknown_attribute", edit(b2, frequency={"price": {"exact": [4, 4, 4]}}))
err("frequency_attribute_not_object", edit(b2, frequency={"time": [3, 3, 3, 3]}))
err("frequency_unknown_field", edit(b2, frequency={"time": {"exactly": [3, 3, 3, 3]}}))
err("frequency_alternative_not_object", edit(b2, frequency={"time": {"alt1": 3}}))
err("frequency_alternative_unknown_field", edit(b2, frequency={"time": {"alt1": {"minimum": 3}}}))
err("frequency_wrong_count", edit(b2, frequency={"time": {"exact": [6, 6]}}))
err("frequency_negative", edit(b2, frequency={"time": {"min": -1}}))
err("frequency_text", edit(b2, frequency={"time": {"min": "2"}}))
err("frequency_cannot_be_met", edit(b2, frequency={"time": {"exact": [3, 3, 3, 4]}}))
err("frequency_min_above_max", edit(b2, frequency={"time": {"min": 4, "max": 2}}))
err("reject_number", edit(b2, reject=5))
err("constraint_unknown_name", edit(b2, reject=["time > 30"]))
err("constraint_not_alt_attr", edit(b2, reject=["alt3.time > 30"]))
err("constraint_no_such_column", edit(b3, reject=["a.quality > sq.price"]))
err("constraint_attribute_not_in_alternative", edit(lab, reject=["car.headway > 10"]))
err("constraint_characters", edit(b2, reject=["alt1.time ^ 2 > 900"]))
err("constraint_no_attribute", edit(b3, reject=["sq.cost > 0"]))
err("constraint_two_comparisons", edit(b2, reject=["20 <= alt1.time <= 40"]))
err("constraint_two_comparisons_nested", edit(b2, require=["(20 <= alt1.time <= 40) & alt2.cost > 4"]))
err("constraint_syntax", edit(b2, reject=["alt1.time > & alt2.time"]))
err("constraint_assignment", edit(b2, reject=["alt1.time = 30"]))
err("constraint_short_circuit", edit(b2, reject=["alt1.time > 30 && alt2.time > 30"]))
err("constraint_not_per_task", edit(b2, reject=["min(alt1.time) > 20"]))
err("constraint_unbalanced", edit(b2, reject=["(alt1.time > 30"]))
err("dominance_unknown_text", edit(b2, dominance="sometimes"))
err("dominance_list_unknown", edit(b2, dominance=["alt1", "alt3"]))
err("dominance_true_no_pairs", edit(lab, dominance=True))
err("dominance_vector", edit(b2, dominance=[1, 0]))
err("maxprob_low", edit(b3, maxProb=0.2))
err("maxprob_high", edit(b3, maxProb=1.5))
err("maxprob_text", edit(b3, maxProb="0.8"))
err("panelunit_unknown", edit(b3, panelUnit="person"))
err("unique_text", edit(b3, unique="yes"))
err("mirror_number", edit(b3, mirror=2))
err("labels_not_object", edit(b3, labels=["low", "high"]))
err("labels_unknown_attribute", edit(b3, labels={"price": ["low", "high"]}))
err("labels_count", edit(b3, labels={"access": ["no", "maybe", "yes"]}))
err("labels_numbers", edit(b3, labels={"access": [0, 1]}))
err("notes_number", edit(b3, notes=5))
err("search_unknown_option", edit(b3, search={"Restart": 3}))
err("search_bad_value", edit(b3, search={"Restarts": 0}))
err("search_not_object", edit(b3, search=[1, 2]))
err("type_unknown", edit(b3, type="random"))

# dce_evaluate
good = [[0, 0, 10, 1, 1, 20], [1, 1, 20, 2, 0, 10], [2, 0, 30, 0, 1, 40], [0, 1, 40, 1, 0, 30],
        [1, 0, 10, 2, 1, 20], [2, 1, 20, 0, 0, 10], [0, 0, 30, 1, 1, 40], [1, 1, 40, 2, 0, 30]]
err("design_too_few_columns", b3, "evaluate", design=[r[:5] for r in good])
bad = copy.deepcopy(good)
bad[2][2] = 35
err("design_level_not_listed", b3, "evaluate", design=bad)
err("design_blocks_length", b3, "evaluate", design=good, blocks=[1, 1, 2, 2])
err("design_blocks_text", b3, "evaluate", design=good, blocks="12121212")
s = with_model(b3, type="rppanel", random={"b_q": "normal(0.3)"})
err("design_panel_blocks_missing", s, "evaluate", design=good)
err("design_too_few_rows", b3, "evaluate", design=good[:1])

if __name__ == "__main__":
    ids = [c["id"] for c in CASES] + [e["id"] for e in ERRORS]
    assert len(ids) == len(set(ids)), "ids must be unique"
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "corpus.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump({"cases": CASES, "errors": ERRORS}, f, indent=1, ensure_ascii=True)
        f.write("\n")
    print(f"{len(CASES)} cases and {len(ERRORS)} error cases written to corpus.json")
