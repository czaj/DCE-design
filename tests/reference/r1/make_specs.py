"""Write specs.json: the specifications of work package M3-R1 (cross-sectional mixed logit).

    python tests/reference/r1/make_specs.py

The corpus of tests/reference holds two mixed logit models of type rp (rp_four_distributions,
rp_bayes), both with a negative lognormal coefficient. This file adds what they leave out. The
section refR1 of dce_dev_reference.m reads specs.json and writes, into this folder,

    cases/<id>.json   the same content as tests/reference/cases/<id>.json, for the entries of "cases"
    direct.json       dd_betas, dd_rowinfo, dd_designinfo and dd_crit called directly, for the
                      entries of "direct"
    manydraws.json    dce_evaluate with very many random-coefficient draws, for the entry
                      "manydraws": what a mixed logit evaluated with other draws must come close to

    matlab -batch "addpath('<repository>'); dce_dev_reference('Only', '^section_r1$', 'Search', false, 'Out', '<folder>')"

writes them to <folder>/r1 without the other cases (give a folder outside the repository and copy
r1/cases and r1/direct.json from it: the call also writes errors.json and INDEX.json).
Only the standard library is used.

A case has id, about, spec, evaluate (options of dce_evaluate) and designs ("random": feasible
tasks drawn at random, "raw": random tasks). A direct entry has id, about, spec, model (1-based),
nBayes, nRand, seed (arguments of dd_draws, Halton points), tasks (random tasks whose informations
are written), scale (the regressors times this number give utilities that underflow) and
optionally rsub (prior draws, 1-based, for dd_designinfo) or slim (true: so many tasks and prior
draws that dd_designinfo adds them up in more than one chunk; only its result is written, as the
criteria of every prior draw and the sum of the information matrices). The entry manydraws has
spec, seed (of the random tasks, as many as spec.rows) and EvalRandomDraws.
"""
import copy
import json
import os

U = "b_q*quality + b_acc*access + b_cost*cost + b_t*time + b_c*comfort"
ATTRIBUTES = {"quality": [0, 1, 2], "access": [0, 1], "cost": [10, 20, 30, 40], "time": [1, 2, 3], "comfort": [0, 1]}


def rp(name, priors, random, **more):
    """Two programmes and a status quo with a constant; one mixed logit model of type rp."""
    s = {
        "name": name,
        "alternatives": ["a", "b", "sq"],
        "rows": 12,
        "blocks": 2,
        "attributes": copy.deepcopy(ATTRIBUTES),
        "model": {"type": "rp", "utility": {"a": U, "b": U, "sq": "asc_sq"}, "priors": priors, "random": random},
    }
    for k, v in more.items():
        if v is None:
            s.pop(k, None)
        else:
            s[k] = v
    return s


# all four distributions; b_q is lognormal with a positive sign (prior: the mean of the underlying normal)
PRIORS = {"b_q": -0.7, "b_acc": 0.4, "b_cost": -3.5, "b_t": -0.2, "b_c": 0.3, "asc_sq": 0.2}
RANDOM = {"b_q": "lognormal(0.4)", "b_acc": "uniform(0.3)", "b_cost": "-lognormal(0.5)", "b_t": "triangular(0.15)",
          "b_c": "normal(0.25)"}

cases = []

cases.append({
    "id": "r1_lognormal_both",
    "about": "normal, uniform and triangular coefficients and a lognormal one of either sign",
    "spec": rp("r1_lognormal_both", PRIORS, RANDOM),
    "evaluate": {"EvalRandomDraws": 64, "EvalBayesDraws": 16},
    "designs": ["random", "raw"],
})

s = rp("r1_bayes_median",
       {"b_q": "N(-0.7, 0.2)", "b_acc": "U(0.2, 0.6)", "b_cost": "N(-3.5, 0.2)", "b_t": -0.2, "b_c": 0.3, "asc_sq": "N(0.2, 0.1)"},
       {"b_q": "lognormal(U(0.2, 0.6))", "b_acc": "uniform(N(0.3, 0.05))", "b_cost": "-lognormal(N(0.5, 0.1))",
        "b_t": "triangular(U(0.1, 0.2))", "b_c": "normal(U(0.15, 0.35))"},
       criterion="a")
s["model"]["stat"] = "median"
cases.append({
    "id": "r1_bayes_median",
    "about": "Bayesian means and spreads of every distribution, median over the prior draws, A-error; "
             "64 prior draws are asked for and a mixed logit of type rp takes 4 x PanelBayesDraws = 12",
    "spec": s,
    "evaluate": {"EvalBayesDraws": 64, "EvalRandomDraws": 32, "PanelBayesDraws": 3},
    "designs": ["random", "raw"],
})

s = rp("r1_rp_then_mnl", None, None, blocks=None, weights=[2, 1], exclude=["b_c"], excludeMode="known")
del s["model"]
s["models"] = [
    {"name": "MXL", "type": "rp", "utility": {"a": U, "b": U, "sq": "asc_sq"},
     "priors": {"b_q": 0.5, "b_acc": 0.4, "b_cost": -3.5, "b_t": -0.2, "b_c": 0.3, "asc_sq": 0.2},
     "random": {"b_q": "normal(0.4)", "b_acc": "uniform(0.3)", "b_cost": "-lognormal(0.5)", "b_t": "triangular(0.15)",
                "b_c": "normal(0.25)"}},
    {"name": "MNL", "type": "mnl", "utility": {"a": U, "b": U, "sq": "asc_sq"},
     "priors": {"b_q": 0.4, "b_acc": 0.3, "b_cost": -0.03, "b_t": -0.15, "b_c": 0.2, "asc_sq": 0.25}},
]
cases.append({
    "id": "r1_rp_then_mnl",
    "about": "two models, the mixed logit first (the choice probabilities are its simulated ones), weights, "
             "a random coefficient left out of the criterion and taken as known, no blocks",
    "spec": s,
    "evaluate": {"EvalRandomDraws": 50},
    "designs": ["random"],
})

s = rp("r1_mnl_then_rp", None, None, blocks=3, constants=False)
del s["model"]
s["models"] = [
    {"name": "MNL", "type": "mnl", "utility": {"a": U, "b": U, "sq": "asc_sq"},
     "priors": {"b_q": "N(0.4, 0.1)", "b_acc": 0.3, "b_cost": "U(-0.04, -0.02)", "b_t": -0.15, "b_c": 0.2, "asc_sq": 0.25}},
    {"name": "MXL", "type": "mxl-cross", "utility": {"a": U, "b": U, "sq": "asc_sq"}, "priors": PRIORS, "random": RANDOM},
]
cases.append({
    "id": "r1_mnl_then_rp",
    "about": "a Bayesian multinomial logit, then a mixed logit with fixed priors; constants out of the criterion "
             "(nuisance parameters); three blocks",
    "spec": s,
    "evaluate": {"EvalBayesDraws": 16, "EvalRandomDraws": 64},
    "designs": ["random"],
})

u = "b_q.dummy*quality + b_acc*access + b_cost*cost + b_t*time + b_qc*quality*comfort"
s = rp("r1_coded_random_constant", None, None)
s["model"] = {
    "type": "rp",
    "utility": {"a": u, "b": u, "sq": "asc_sq"},
    "priors": {"b_q": [0.3, -0.5], "b_acc": 0.4, "b_cost": -0.03, "b_t": -0.2, "b_qc": 0.1, "asc_sq": 0.2},
    "random": {"b_q": ["normal(0.2)", "lognormal(0.3)"], "b_acc": "fixed", "b_qc": "triangular(0.1)", "asc_sq": "normal(0.5)"},
}
cases.append({
    "id": "r1_coded_random_constant",
    "about": "random coefficients of single levels of a dummy coded attribute (one normal, one lognormal), of an "
             "interaction and of the constant; Halton draws",
    "spec": s,
    "evaluate": {"EvalRandomDraws": 64, "DrawType": "halton"},
    "designs": ["random", "raw"],
})

cases.append({
    "id": "r1_all_fixed",
    "about": "a mixed logit in which every entry of random is 'fixed': no spread, the information of a multinomial logit",
    "spec": rp("r1_all_fixed", {"b_q": 0.5, "b_acc": 0.4, "b_cost": -0.03, "b_t": -0.2, "b_c": 0.3, "asc_sq": 0.2},
               {"b_q": "fixed", "b_acc": "fixed"}),
    "evaluate": {"EvalRandomDraws": 8},
    "designs": ["random"],
})

s = rp("r1_underflow", {"b_q": 0.5, "b_acc": 0.4, "b_cost": 0, "b_t": -0.2, "b_c": 0.3, "asc_sq": 0.2},
       {"b_q": "normal(0.4)", "b_cost": "-lognormal(0.5)"})
s["attributes"]["cost"] = [1000, 2000, 3000, 4000]
cases.append({
    "id": "r1_underflow",
    "about": "a cost coefficient near -1 on costs in thousands: the probabilities of both programmes underflow to "
             "zero in every draw, and the information is 0/0 = NaN (dd_rowinfo has no guard)",
    "spec": s,
    "evaluate": {"EvalRandomDraws": 16},
    "designs": ["random"],
})

by_id = {c["id"]: c for c in cases}
panel = rp("r1_panel_additive", {"b_q": "N(0.5, 0.1)", "b_acc": 0.4, "b_cost": -3.5, "b_t": -0.2, "b_c": 0.3, "asc_sq": 0.2},
           {"b_q": "normal(U(0.2, 0.6))", "b_cost": "-lognormal(0.5)", "b_t": "uniform(0.1)"})
panel["model"]["type"] = "rppanel"

direct = [
    {"id": "lognormal_both", "about": "fixed priors: one prior draw",
     "spec": by_id["r1_lognormal_both"]["spec"], "model": 1, "nBayes": 1, "nRand": 16, "seed": 3, "tasks": 7, "scale": 1e4},
    {"id": "bayes", "about": "five prior draws of means and spreads; dd_designinfo also for the prior draws 4 and 2, in this order",
     "spec": by_id["r1_bayes_median"]["spec"], "model": 1, "nBayes": 5, "nRand": 16, "seed": 4, "tasks": 7, "scale": 1e4,
     "rsub": [4, 2]},
    {"id": "second_model", "about": "the mixed logit is the second model",
     "spec": by_id["r1_mnl_then_rp"]["spec"], "model": 2, "nBayes": 3, "nRand": 9, "seed": 5, "tasks": 5, "scale": 1e4},
    {"id": "coded", "about": "random coefficients of coded levels, an interaction and the constant",
     "spec": by_id["r1_coded_random_constant"]["spec"], "model": 1, "nBayes": 1, "nRand": 16, "seed": 6, "tasks": 7, "scale": 1e4},
    {"id": "all_fixed", "about": "no random coefficient: eta is 0-by-nRand",
     "spec": by_id["r1_all_fixed"]["spec"], "model": 1, "nBayes": 1, "nRand": 4, "seed": 7, "tasks": 6, "scale": 1e4},
    {"id": "panel_additive", "about": "a panel model in dd_rowinfo: the same branch (its additive surrogate); dd_designinfo is not called",
     "spec": panel, "model": 1, "nBayes": 3, "nRand": 16, "seed": 8, "tasks": 6, "scale": 1e4},
    {"id": "chunks", "about": "1500 tasks and 120 prior draws: dd_designinfo sums the tasks in two chunks (2e7 / (120 x 11^2) = 1377 tasks)",
     "spec": by_id["r1_bayes_median"]["spec"], "model": 1, "nBayes": 120, "nRand": 8, "seed": 9, "tasks": 1500, "scale": 1,
     "slim": True},
]

manydraws = {"id": "r1_lognormal_both", "spec": by_id["r1_lognormal_both"]["spec"], "seed": 12, "EvalRandomDraws": 16384}

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "specs.json"), "w", encoding="utf-8", newline="\n") as f:
    json.dump({"cases": cases, "direct": direct, "manydraws": manydraws}, f, indent=1)
    f.write("\n")
print("%d cases, %d direct entries" % (len(cases), len(direct)))
