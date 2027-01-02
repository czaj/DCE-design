"""Write specs.json: what dce_dev_reference.m (local function refM7B) evaluates, checks, searches and translates.

    python tests/reference/m7b/make_specs.py

The C-error and the S-error as criteria, a criterion per model, and the willingness to pay (work
package M7-B of the Python port). Every entry starts from a specification of ../corpus.json or of
tests/ai_tasks/tasks.json and changes the criterion, wtp, the statistic or the priors. Only the
standard library is used. Edit the entries below, run this file, then the dumper:

    matlab -batch "addpath('<repository>'); dce_dev_reference('Only', '^m7b', 'Search', false, 'Out', '<a folder>')"

'Only' takes one part as well: 'm7b:evaluate', 'm7b:check', 'm7b:gradient', 'm7b:design', 'm7b:default',
'm7b:panel', 'm7b:ngene', 'm7b:cli'. Copy <a folder>/m7b/*.json to this folder (the dumper also
writes errors.json and INDEX.json of the main dump into <a folder>).

Lists of specs.json:
    evaluate   id, about, spec, options (of dce_evaluate), designs (kinds of design), gradient (true: also
               in gradient.json), sheets (true: the workbook as well)
    check      id, spec: dce_check, its answer or its error
    design     id, spec, options (of dce_design); default: the same at the default effort
    panel      id, spec, options: dce_design for panel models, with the blocks that MATLAB made
    ngene      id, script
    cli        id, spec (the name of an entry of evaluate), args
"""
import copy
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.normpath(os.path.join(HERE, ".."))

with open(os.path.join(REF, "corpus.json"), encoding="utf-8") as f:
    BASE = {c["id"]: c["spec"] for c in json.load(f)["cases"]}
with open(os.path.join(REF, "..", "..", "examples", "pilot.json"), encoding="utf-8") as f:
    BASE["example_pilot"] = json.load(f)
with open(os.path.join(REF, "..", "ai_tasks", "tasks.json"), encoding="utf-8") as f:
    for t in json.load(f):
        if t["gold"]:
            BASE["task_" + t["id"]] = t["gold"]


def spec(base, criterion=None, wtp=None, model=None, **fields):
    """A specification of the corpus with another criterion, wtp, fields of its model, or other fields (None: removed)."""
    s = copy.deepcopy(BASE[base])
    s["name"] = base
    if criterion is not None:
        s["criterion"] = criterion
    if wtp is not None:
        s["wtp"] = wtp
    for k, v in (model or {}).items():
        if k == "priors":
            s["model"]["priors"].update(v)
        else:
            s["model"][k] = v
    for k, v in fields.items():
        if v is None:
            s.pop(k, None)
        else:
            s[k] = v
    return s


def twice(base, criteria, weights=None, wtp=None, model=None, own=None):
    """The model of a specification listed once per criterion; own: fields of single entries {number: {...}}."""
    s = spec(base, wtp=wtp, model=model)
    m = s.pop("model")
    s["models"] = []
    for i, c in enumerate(criteria):
        q = copy.deepcopy(m)
        q["name"] = "M-" + c
        q["criterion"] = c
        q.update((own or {}).get(i, {}))
        s["models"].append(q)
    if weights is not None:
        s["weights"] = weights
    return s


# draws that Python reproduces number for number, and no repetitions of the evaluation (work package M7-C)
HALTON = {"DrawType": "halton", "EvalBayesDraws": 64, "EvalRandomDraws": 64, "EvalPanelRespondents": 100, "PanelIntegration": "prior",
          "PanelBayesDraws": 4, "EvalNoiseReps": 0}
B0 = {"b_cost": "N(-0.03, 0.01)", "b_q": "N(0.5, 0.2)"}
INTER = copy.deepcopy(BASE["two_models"]["models"][1])


def evaluate():
    E = []

    def add(id, about, s, designs=("random", "initial"), **more):
        E.append(dict({"id": id, "about": about, "spec": s, "options": HALTON, "designs": list(designs), "gradient": True, "sheets": False}, **more))

    add("c_fixed", "the C-error, cost coefficient found by its name", spec("base3", "c"), ("random", "initial", "singular"), sheets=True)
    add("s_fixed", "the S-error", spec("base3", "s"), ("random", "initial", "singular"), sheets=True)
    add("d_wtp_text", "the D-error, the cost coefficient declared as text", spec("example_pilot", wtp="b_cost"))
    add("a_wtp", "the A-error, one ratio", spec("example_pilot", "a", {"cost": "b_cost", "parameters": "b_q"}))
    add("c_weights", "numbers as weights, one parameter with two levels", spec("water_main_fixed", "c-error", {"cost": "b_cost", "parameters": ["b_q", "b_acc"], "weights": [2, 0.5]}), sheets=True)
    add("c_one_level", "one level of a dummy coded attribute", spec("water_main_fixed", "C", {"cost": "b_cost", "parameters": ["b_q[2]", "asc_sq"]}))
    add("c_unweighted_sizes", "ratios of very different size without weights: advice", spec("task_t13_sample_size", "c"))
    add("c_relative", "the same with relative weights", spec("task_t13_sample_size", "c", {"cost": "b_rent", "weights": "relative"}), sheets=True)
    add("c_relative_parameters", "relative weights for some of the coefficients", spec("water_main_fixed", "wtp", {"cost": "b_cost", "parameters": ["b_acc", "b_q"], "weights": " Relative "}))
    add("c_effects", "effects coding: a note", spec("task_t15_effects_coding", "c"))
    add("c_interaction", "interactions with the cost attribute are left out: a note", spec("coding_mix", "c"))
    add("s_interaction", "the S-error with 9 parameters", spec("coding_mix", "s"))
    add("c_interaction_named", "a coefficient that also multiplies the cost attribute, named", spec("coding_mix", "c", {"cost": "b_p", "parameters": ["b_pl", "b_p2"]}))
    add("c_known", "known parameters outside the criterion", spec("exclude_known", "c"))
    add("c_known_named", "a known parameter in a numerator: only the cost coefficient has a variance", spec("exclude_known", "c", {"cost": "b_cost", "parameters": ["b_q", "b_acc"]}))
    add("s_known", "the S-error with known parameters", spec("exclude_known", "s"))
    add("c_nuisance", "nuisance parameters", spec("exclude_nuisance", "c"))
    add("s_nuisance", "the S-error with nuisance parameters", spec("exclude_nuisance", "s"))
    add("s_constants_out", "the constants outside the criterion", spec("constants_false", "s"))
    add("s_zero_prior", "a coefficient with the prior zero is left out of the S-error; its ratio is zero", spec("base3", "s", model={"priors": {"b_acc": 0}}))
    add("c_zero_prior", "a ratio of zero: no number of replications", spec("base3", "c", model={"priors": {"b_acc": 0}}))
    add("all_zero", "all priors zero: no S-error, the cost coefficient is not negative", spec("base2", model={"priors": {k: 0 for k in BASE["base2"]["model"]["priors"]}}))
    add("no_cost", "no cost-like name: a note", spec("three_factors"))
    add("s_no_cost", "the S-error without a cost coefficient", spec("three_factors", "s"), sheets=True)
    two = spec("base3", attributes={"quality": [0, 1, 2], "price": [0, 1], "cost": [0, 10, 20, 30, 40]})
    two["model"]["utility"] = {"a": "b_q*quality + b_acc*price + b_cost*cost", "b": "b_q*quality + b_acc*price + b_cost*cost", "sq": "asc_sq"}
    two["model"]["priors"]["b_acc"] = -0.4
    two["fixed"] = {"sq": {"quality": 0, "price": 0, "cost": 0}}
    add("two_costs", "two coefficients look like a cost: a note", two)
    add("sum_dc", "the D-error and the C-error of one model", twice("base3", "dc"), sheets=True)
    add("sum_ds", "the D-error and the S-error, weights", twice("task_t01_basic_sq", "ds", [2, 1]))
    add("sum_asc", "three criteria", twice("water_main_fixed", "asc", [1, 2, 0.5]))
    add("sum_weight_zero", "an entry with the weight zero is reported only", twice("base3", "cs", [1, 0]))
    add("model_wtp", "two models, each with a criterion and wtp of its own", dict(spec("two_models", "s", "b_cost"), models=[
        dict(copy.deepcopy(BASE["two_models"]["models"][0]), criterion="c", wtp={"cost": "b_cost", "parameters": ["b_q"]}),
        dict(copy.deepcopy(INTER), wtp={"cost": "b_cost", "parameters": ["b_qa", "b_acc"], "weights": [1, 0]})]))
    add("bayes_d", "the D-error with Bayesian priors: medians of the S-error and the C-error", spec("water_main_bayes"), sheets=True)
    add("bayes_d_relative", "the same with relative weights", spec("water_main_bayes", wtp={"cost": "b_cost", "weights": "relative"}))
    add("bayes_c", "the C-error with Bayesian priors: the median is the default", spec("water_main_bayes", "c"), sheets=True)
    add("bayes_s", "the S-error with Bayesian priors", spec("water_main_bayes", "s"))
    add("bayes_c_mean", "the mean, as asked for: notes and a warning", spec("water_main_bayes", "c", model={"stat": "mean"}), sheets=True)
    add("bayes_s_mean", "the mean S-error", spec("water_main_bayes", "s", model={"stat": "mean"}))
    add("bayes_c_mean_uniform", "the mean with a uniform prior that stays away from zero", spec("water_main_bayes", "c", model={"stat": "mean", "priors": {"b_cost": "U(-0.02, -0.008)"}}))
    add("bayes_c_mean_fixed_cost", "the mean, Bayesian priors on the numerators only", spec("water_main_bayes", "c", model={"stat": "mean", "priors": {"b_cost": -0.012}}))
    add("bayes_c_cost_fixed", "Bayesian priors on coefficients that the C-error does not use: one set of vectors",
        spec("base3", "c", {"cost": "b_cost", "parameters": ["b_q"]}, model={"priors": {"asc_sq": "N(0.2, 0.3)"}}))
    add("bayes_c_stat_fixed", "stat fixed", spec("water_main_bayes", "c", model={"stat": "fixed"}))
    add("bayes_sum", "a Bayesian weighted sum: the mean D-error and the median C-error", twice("water_main_bayes", "dc"))
    add("bayes_known", "Bayesian priors and known parameters", spec("exclude_known", "c", model={"priors": B0}))
    add("bayes_nuisance_s", "Bayesian priors and nuisance parameters", spec("exclude_nuisance", "s", model={"priors": B0, "stat": "mean"}))
    add("rp_c", "a cross-sectional mixed logit with a lognormal cost coefficient", spec("rp_four_distributions", "c"))
    add("rp_s", "the S-error counts the spreads", spec("rp_four_distributions", "s"))
    add("rp_bayes_c", "Bayesian means and a Bayesian spread", spec("rp_bayes", "c"))
    add("rp_bayes_s", "the same for the S-error", spec("rp_bayes", "s"))
    add("panel_s", "a panel mixed logit on the S-error", spec("panel_blocks_exact", "s"))
    add("panel_c", "a panel mixed logit on the C-error", spec("panel_blocks_exact", "c", {"cost": "b_cost", "weights": "relative"}))
    add("panel_bayes_c", "a lognormal cost coefficient and Bayesian priors", spec("panel_bayes_lognormal", "c"))
    add("panel_bayes_s", "the S-error of a panel mixed logit with a lognormal cost coefficient and Bayesian priors", spec("panel_bayes_lognormal", "s"))
    both = spec("mnl_plus_panel", "c")
    both["models"][1]["criterion"] = "s"
    add("panel_two_models", "the C-error of a multinomial logit and the S-error of a panel model", both)
    return E


def check():
    """Specifications for dce_check: what it says about wtp, and every error of criterion and wtp."""
    L = []

    def add(id, s):
        L.append({"id": id, "spec": s})

    w = "water_main_fixed"
    add("lognormal_mean", spec("panel_bayes_lognormal", "c", model={"stat": "mean", "priors": {"b_cost": "N(-3.5, 0.8)"}}))
    add("lognormal_mean_uniform", spec("panel_bayes_lognormal", "c", model={"stat": "mean", "priors": {"b_cost": "U(-6, -3)"}}))
    add("weights_text", spec(w, wtp={"cost": "b_cost", "parameters": ["b_acc"], "weights": 3}))
    add("empty_wtp", spec(w, wtp=[]))
    add("empty_fields", spec(w, wtp={"cost": "b_cost", "parameters": [], "weights": []}))
    add("model_criterion_empty", spec(w, "s", model={"criterion": "", "wtp": []}))
    add("list_of_one", spec(w, wtp=[{"cost": "b_cost"}]))
    for name, v in (("names", ["D-error", "AERROR", " c ", "Cerror", "wtp", "S-Error", "serror"]), ("bad", ["e", "dd", "c error"])):
        for i, c in enumerate(v):
            add("criterion_%s_%d" % (name, i + 1), spec(w, c))
    add("err_criterion_number", spec(w, 3))
    add("err_model_criterion", spec(w, model={"criterion": "x"}))
    add("err_model_criterion_number", spec(w, model={"criterion": 2}))
    add("err_s_zero", spec("base2", "s", model={"priors": {k: 0 for k in BASE["base2"]["model"]["priors"]}}))
    add("err_s_excluded", spec("base3", "s", exclude=["b_q", "b_cost", "asc_sq"], model={"priors": {"b_acc": 0}}))
    add("err_c_no_cost", spec("three_factors", "c"))
    add("err_c_positive", spec("task_t25_wrong_sign", "c"))
    add("positive_cost", spec("base3", model={"priors": {"b_cost": 0.03}}))
    add("err_declared_positive", spec("base3", wtp="b_cost", model={"priors": {"b_cost": 0.03}}))
    add("err_declared_zero", spec("base3", wtp="b_cost", model={"priors": {"b_cost": 0}}))
    add("err_unknown_cost", spec(w, wtp="b_price"))
    add("err_dummy_cost", spec(w, wtp="b_q"))
    add("err_level_cost", spec(w, wtp="b_q[1]"))
    add("err_constant_cost", spec("base3", wtp="asc_sq", model={"priors": {"asc_sq": -0.2}}))
    add("err_interaction_cost", spec("two_models", wtp="b_qa"))
    add("err_number", spec(w, wtp=4))
    add("err_list", spec(w, wtp=["b_cost"]))
    add("err_struct_array", spec(w, wtp=[{"cost": "b_cost"}, {"cost": "b_acc"}]))
    add("err_struct_cell", spec(w, wtp=[{"cost": "b_cost"}, {"cost": "b_acc", "weights": 1}]))
    add("err_model_struct_array", spec(w, model={"wtp": [{"cost": "b_cost"}, {"cost": "b_acc"}]}))
    add("err_no_cost_field", spec(w, wtp={"parameters": ["b_acc"]}))
    add("err_empty_struct", spec(w, wtp={}))
    add("err_cost_empty", spec(w, wtp={"cost": ""}))
    add("err_cost_number", spec(w, wtp={"cost": 1}))
    add("err_field", spec(w, wtp={"cost": "b_cost", "weight": 1, "numerator": "b_acc"}))
    add("err_parameters_number", spec(w, wtp={"cost": "b_cost", "parameters": [1, 2]}))
    add("err_parameters_mixed", spec(w, wtp={"cost": "b_cost", "parameters": ["b_acc", 2]}))
    add("err_parameters_unknown", spec(w, wtp={"cost": "b_cost", "parameters": ["b_acc", "b_x"]}))
    add("err_parameters_cost", spec(w, wtp={"cost": "b_cost", "parameters": ["b_acc", "b_cost"]}))
    add("err_parameters_twice", spec(w, wtp={"cost": "b_cost", "parameters": ["b_q", "b_q[2]"]}))
    add("err_weights_alone", spec(w, wtp={"cost": "b_cost", "weights": [1, 2]}))
    add("err_weights_count", spec(w, wtp={"cost": "b_cost", "parameters": ["b_q", "b_acc"], "weights": [1, 2, 3]}))
    add("err_weights_negative", spec(w, wtp={"cost": "b_cost", "parameters": ["b_q", "b_acc"], "weights": [1, -2]}))
    add("err_weights_zero", spec(w, wtp={"cost": "b_cost", "parameters": ["b_q", "b_acc"], "weights": [0, 0]}))
    add("err_weights_true", spec(w, wtp={"cost": "b_cost", "parameters": ["b_acc"], "weights": True}))
    add("err_weights_word", spec(w, wtp={"cost": "b_cost", "weights": "equal"}))
    add("err_relative_zero", spec(w, "c", {"cost": "b_cost", "weights": "relative"}, model={"priors": {"b_acc": 0, "b_q": [0, 0.6]}}))
    add("err_nothing_left", spec("base3", "c", exclude=["b_q", "b_acc"]))
    add("nothing_left", spec("base3", exclude=["b_q", "b_acc"]))
    add("err_model_wtp", spec("two_models", model=None, wtp="b_cost", models=[copy.deepcopy(BASE["two_models"]["models"][0]), dict(copy.deepcopy(INTER), wtp="b_zz")]))
    return L


SMALL = {"Restarts": 3, "Kicks": 12}
SEARCHED = ["base3", "example_pilot", "water_main_fixed", "frequency_rules", "balance_none_maxprob", "constraint_operators", "scenario", "units",
            "exclude_known", "exclude_nuisance", "coding_mix", "task_t01_basic_sq", "task_t04_wtp_priors", "task_t13_sample_size",
            "task_t15_effects_coding"]
#: the variants of a search: name, and the specification made from a base
VARIANTS = {"c": lambda b: spec(b, "c"), "s": lambda b: spec(b, "s"), "dc": lambda b: twice(b, "dc"), "ds": lambda b: twice(b, "ds"),
            "rel": lambda b: spec(b, "c", {"cost": "b_rent" if "t13" in b else "b_cost", "weights": "relative"})}


def tiny(criterion, **fields):
    u = "b_q*q + b_p*p"
    s = {"name": "tiny", "alternatives": ["a", "b"], "attributes": {"q": [0, 1, 2], "p": [1, 2, 3]}, "rows": 4, "criterion": criterion, "wtp": "b_p",
         "model": {"type": "mnl", "utility": {"a": u, "b": u}, "priors": {"b_q": 0.4, "b_p": -0.5}}}
    s.update(fields)
    return s


def design():
    L = []
    for base in SEARCHED:
        for v in ("c", "s", "dc", "ds") + (("rel",) if base in ("task_t13_sample_size", "water_main_fixed") else ()):
            for seed in (1, 2, 3):
                L.append({"id": base + "_" + v, "variant": v, "spec": VARIANTS[v](base), "options": dict(SMALL, Seed=seed)})
    L.append({"id": "water_sum_raw", "variant": "raw", "spec": twice("water_main_fixed", "dc", [1, 0.0001]), "options": dict(SMALL, Seed=1, Normalize=False)})
    L.append({"id": "pilot_asc", "variant": "asc", "spec": twice("example_pilot", "asc", [1, 2, 1]), "options": dict(SMALL, Seed=1)})
    for c in "cs":
        L.append({"id": "frequency_rowexchange_" + c, "variant": c, "spec": spec("frequency_rules", c), "options": dict(SMALL, Seed=1, Method="rowexchange")})
        L.append({"id": "tiny_exhaustive_" + c, "variant": "exhaustive", "spec": tiny(c), "options": {"Seed": 1, "Method": "exhaustive"}})
        L.append({"id": "tiny_search_" + c, "variant": "exhaustive", "spec": tiny(c), "options": dict(SMALL, Seed=1)})
    L.append({"id": "tiny_exhaustive_bayes", "variant": "exhaustive", "options": {"Seed": 1, "Method": "exhaustive", "DrawType": "halton", "BayesDraws": 8},
              "spec": tiny("c", model={"type": "mnl", "utility": {"a": "b_q*q + b_p*p", "b": "b_q*q + b_p*p"}, "priors": {"b_q": "N(0.4, 0.2)", "b_p": "U(-0.8, -0.3)"}})})
    # Bayesian priors on Halton points, which Python reproduces
    hb = {"Restarts": 2, "Kicks": 4, "DrawType": "halton", "BayesDraws": 32, "EvalBayesDraws": 128}
    for c in "cs":
        for seed in (1, 2, 3):
            L.append({"id": "bayes_water_" + c, "variant": "bayes", "spec": spec("water_main_bayes", c), "options": dict(hb, Seed=seed)})
            L.append({"id": "bayes_t05_" + c, "variant": "bayes", "spec": spec("task_t05_bayes_from_se", c), "options": dict(hb, Seed=seed)})
        L.append({"id": "bayes_mean_" + c, "variant": "bayes", "options": dict(hb, Seed=1),
                  "spec": spec("water_main_bayes", c, model={"stat": "mean", "priors": {"b_cost": "U(-0.02, -0.008)", "b_q": ["N(0.35, 0.05)", "N(0.6, 0.05)"], "asc_sq": "U(0.1, 0.3)"}})})
        L.append({"id": "bayes_heavy_" + c, "variant": "bayes", "spec": spec("water_main_bayes", c, model={"stat": "mean"}), "options": dict(hb, Seed=1)})
    L.append({"id": "bayes_sum", "variant": "bayes", "spec": twice("water_main_bayes", "dc"), "options": dict(hb, Seed=1)})
    L.append({"id": "bayes_screen", "variant": "bayes", "spec": spec("task_t05_bayes_from_se", "c"),
              "options": dict(hb, Seed=1, BayesDraws=128, ScreenTop=2, ScreenDraws=4)})
    # the cross-sectional mixed logit
    for c in "cs":
        L.append({"id": "rp_" + c, "variant": "rp", "spec": spec("rp_four_distributions", c),
                  "options": {"Restarts": 2, "Kicks": 2, "Seed": 1, "DrawType": "halton", "RandomDraws": 32, "EvalRandomDraws": 64}})
    return L


def default():
    """Searches at the default effort: how often the design is MATLAB's, and the time."""
    return [{"id": b + "_" + v, "variant": v, "spec": VARIANTS[v](b), "options": {"Seed": 1}}
            for b in ("task_t01_basic_sq", "task_t04_wtp_priors", "task_t13_sample_size", "task_t15_effects_coding") for v in ("c", "s", "dc")]


def panel():
    hp = {"Restarts": 2, "Kicks": 4, "DrawType": "halton", "PanelIntegration": "prior", "EvalNoiseReps": 0}
    both = spec("mnl_plus_panel", "c")
    both["models"][1]["criterion"] = "s"
    L = []
    for c in "cs":
        L.append({"id": "unit_" + c, "spec": spec("panel_unit_design", c), "options": dict(hp, Seed=1)})
        L.append({"id": "blocks_" + c, "spec": spec("panel_blocks_exact", c), "options": dict(hp, Seed=3)})
        L.append({"id": "blocks_polish_" + c, "spec": spec("panel_blocks_exact", c), "options": dict(hp, Seed=3, PanelPolish=2)})
        L.append({"id": "blocks_mnl_" + c, "spec": spec("panel_blocks_exact", c), "options": dict(hp, Seed=1, PanelSurrogate="mnl", PanelPolish=1)})
        L.append({"id": "bayes_lognormal_" + c, "spec": spec("panel_bayes_lognormal", c), "options": dict(hp, Seed=1, PanelBayesDraws=3)})
    L.append({"id": "simulated_s", "spec": spec("panel_simulated", "s"),
              "options": dict(hp, Seed=1, PanelSurrogate="mnl", PanelExactMax=100, PanelRespondents=60, EvalPanelRespondents=400)})
    L.append({"id": "two_models", "spec": both, "options": dict(hp, Seed=1)})
    L.append({"id": "two_models_raw", "spec": both, "options": dict(hp, Seed=1, Normalize=False)})
    return L


def ngene():
    head = "design ;alts = a*, b*, sq ;rows = 12 ;block = 2 "
    body = (";model: U(a) = b_t.dummy[0.4|0.7] * Time[1,2,0] + Proc[0.3] * proc[0,1] + B_Cost[-0.05] * cost[10,20,30] "
            "/ U(b) = b_t.dummy * Time + Proc * proc + B_Cost * cost / U(sq) = asc[0.2] ")
    bayes = body.replace("[0.3]", "[(n,0.3,0.1)]").replace("[-0.05]", "[(u,-0.08,-0.02)]")
    rand = body.replace("[0.3]", "[n,0.3,0.2]")
    named = (";model(m1): " + body[len(";model: "):] + ";model(m2): " + body[len(";model: "):].replace("0.3]", "0.25]", 1))
    L = {
        "s": head + ";eff = (mnl,s) " + body,
        "s_t": head + ";eff = (mnl,s(2.58)) " + body,
        "s_t_196": head + ";eff = (mnl, S ( 1.96 )) " + body,
        "s_t_bad": head + ";eff = (mnl,s(1.2.3)) " + body,
        "s_t_zero": head + ";eff = (mnl,s(0)) " + body,
        "s_word": head + ";eff = (mnl,s(two)) " + body,
        "wtp_one": head + ";eff = (mnl,wtp(w1)) ;wtp = w1(Proc/B_Cost) " + body,
        "wtp_case": head + ";eff = (mnl,WTP( W1 )) ;wtp = w1(PROC , B_T/b_cost) " + body,
        "wtp_all": head + ";eff = (mnl,wtp(w1)) ;wtp = w1(*/b_cost) " + body,
        "wtp_two_ratios": head + ";eff = (mnl,wtp(w1)) ;wtp = w1(Proc/B_Cost, asc/B_Cost) " + body,
        "wtp_second_list": head + ";eff = (mnl,wtp(w2)) ;wtp = w1(Proc/B_Cost) ;wtp = w2(b_t/B_Cost) " + body,
        "wtp_unused": head + ";eff = (mnl,d) ;wtp = w1(Proc/B_Cost) " + body,
        "wtp_unused_bad": head + ";eff = (mnl,d) ;wtp = nonsense " + body,
        "wtp_missing": head + ";eff = (mnl,wtp(w1)) " + body,
        "wtp_other_name": head + ";eff = (mnl,wtp(w9)) ;wtp = w1(Proc/B_Cost) " + body,
        "wtp_unreadable": head + ";eff = (mnl,wtp(w1)) ;wtp = Proc/B_Cost " + body,
        "wtp_no_cost": head + ";eff = (mnl,wtp(w1)) ;wtp = w1(Proc) " + body,
        "wtp_two_costs": head + ";eff = (mnl,wtp(w1)) ;wtp = w1(Proc/B_Cost, b_t/asc) " + body,
        "wtp_three_parts": head + ";eff = (mnl,wtp(w1)) ;wtp = w1(Proc/B_Cost/asc) " + body,
        "wtp_empty": head + ";eff = (mnl,wtp(w1)) ;wtp = w1() " + body,
        "wtp_empty_part": head + ";eff = (mnl,wtp(w1)) ;wtp = w1(/B_Cost) " + body,
        "wtp_unknown_parameter": head + ";eff = (mnl,wtp(w1)) ;wtp = w1(speed/B_Cost) " + body,
        "wtp_unknown_cost": head + ";eff = (mnl,wtp(w1)) ;wtp = w1(Proc/price) " + body,
        "wtp_dummy_cost": head + ";eff = (mnl,wtp(w1)) ;wtp = w1(Proc/b_t) " + body,
        "sum_ds": head + ";eff = 50*(mnl,d) + (mnl,s) " + body,
        "sum_ds_t": head + ";eff = 50*(mnl,d) + 2*(mnl,s(2.58)) " + body,
        "sum_dw": head + ";eff = (mnl,d) + 0.1*(mnl,wtp(w1)) ;wtp = w1(*/B_Cost) " + body,
        "sum_wds": head + ";eff = (mnl,wtp(w1)) + (mnl,d) + (mnl,s) ;wtp = w1(Proc/B_Cost) " + body,
        "sum_ss": head + ";eff = (mnl,s) + 2*(mnl,s) " + body,
        "sum_da": head + ";eff = (mnl,d) + 3*(mnl,a) " + body,
        "two_models": head + ";eff = m1(mnl,d) + 2*m2(mnl,wtp(w1)) + m2(mnl,s) ;wtp = w1(Proc/B_Cost) " + named,
        "bayes_s": head + ";eff = (mnl,s) " + bayes,
        "bayes_s_mean": head + ";eff = (mnl,s,mean) " + bayes,
        "bayes_wtp": head + ";eff = (mnl,wtp(w1)) ;wtp = w1(*/B_Cost) " + bayes,
        "bayes_wtp_median": head + ";eff = (mnl,wtp(w1),median) ;wtp = w1(*/B_Cost) " + bayes,
        "bayes_sum": head + ";eff = (mnl,d) + (mnl,s) " + bayes,
        "rp_s": head + ";eff = (rp,s) " + rand,
        "panel_wtp": head + ";eff = (rppanel,wtp(w1)) ;wtp = w1(Proc/B_Cost) " + rand,
        "mnl_and_panel": head + ";eff = (mnl,d) + (rppanel,s) " + rand,
        "measure_bad": head + ";eff = (mnl,b) " + body,
    }
    return [{"id": k, "script": v + "$"} for k, v in L.items()]


def cli():
    """Runs of dce_cli; spec is the id of an entry of evaluate."""
    small = ["Restarts", 2, "Kicks", 4]
    return [
        {"id": "check_relative", "spec": "c_relative", "args": ["Check", True]},
        {"id": "check_sum", "spec": "sum_dc", "args": ["Check", True]},
        {"id": "check_bayes", "spec": "bayes_c_mean", "args": ["Check", True]},
        {"id": "check_no_cost", "spec": "no_cost", "args": ["Check", True]},
        {"id": "generate_c", "spec": "c_weights", "args": small},
        {"id": "generate_s", "spec": "s_fixed", "args": small},
        {"id": "generate_no_cost", "spec": "s_no_cost", "args": small},
        {"id": "generate_sum", "spec": "sum_dc", "args": small},
    ]


if __name__ == "__main__":
    out = {"evaluate": evaluate(), "check": check(), "design": design(), "default": default(), "panel": panel(), "ngene": ngene(), "cli": cli()}
    with open(os.path.join(HERE, "specs.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(out, f, ensure_ascii=False, indent=None, separators=(", ", ": "))
        f.write("\n")
    print({k: len(v) for k, v in out.items()})
