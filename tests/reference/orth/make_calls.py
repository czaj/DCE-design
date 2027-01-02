"""Write calls.json: the calls of dce_orthogonal and dd_oa for which MATLAB dumps reference results (work package M4-O1).

    python tests/reference/orth/make_calls.py
    matlab -batch "addpath('<repository>'); dce_dev_reference('Only', '^orth$', 'Search', false, 'Out', '<a scratch folder>')"

and copy <a scratch folder>/orth/orthogonal.json and oa.json next to this file ('Out' keeps the other
reference files as they are; with 'Only' set to '^orth$' no case of the corpus is written). The function
refOrth of dce_dev_reference.m reads calls.json and writes the two files; python/tests/test_orth*.py read them.

A call has: id, about, via ("orthogonal": dce_orthogonal(spec, options), "design": dce_design(spec, options),
which reads spec.type), spec, options (name-value, as a JSON object), and optionally
  cli    true: the DCE_RESULT summaries of dce_cli for this specification are dumped too;
  plain  the id of the call with the same specification without blocks, when the two take the same random
         numbers (no attempt to make the block a column of the array): its design is this one before
         the rows are sorted by block.
'Verbose', 0 is added by the dumper.

An entry of "arrays" is a sequence of calls of dd_oa on one stream: seed (of RandStream('mt19937ar')), and for
every call rows, levels and tries. Only the standard library is used.
"""
import copy
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.normpath(os.path.join(HERE, ".."))


def corpus(cid):
    with open(os.path.join(REF, "corpus.json"), encoding="utf-8") as f:
        for c in json.load(f)["cases"]:
            if c["id"] == cid:
                return copy.deepcopy(c["spec"])
    raise KeyError(cid)


def gold(tid):
    with open(os.path.join(REF, "..", "ai_tasks", "tasks.json"), encoding="utf-8") as f:
        for t in json.load(f):
            if t["id"] == tid:
                return copy.deepcopy(t["gold"])
    raise KeyError(tid)


def edit(spec, **changes):
    """A copy with fields set; None removes a field."""
    s = copy.deepcopy(spec)
    for k, v in changes.items():
        if v is None:
            s.pop(k, None)
        else:
            s[k] = v
    return s


CALLS = []
ARRAYS = []


def call(cid, about, via, spec, cli=False, plain=None, **options):
    c = {"id": cid, "about": about, "via": via, "spec": spec, "options": options}
    if cli:
        c["cli"] = True
    if plain:
        c["plain"] = plain
    CALLS.append(c)


def arrays(aid, about, seed, *calls):
    ARRAYS.append({"id": aid, "about": about, "seed": seed,
                   "calls": [{"rows": s, "levels": list(lv), "tries": t} for s, lv, t in calls]})


def generic(n_attr, levels, priors=True, **more):
    """Two alternatives a and b with the same attributes x1..xn, all linear."""
    u = " + ".join("b%d*x%d" % (i, i) for i in range(1, n_attr + 1))
    s = {"alternatives": ["a", "b"], "attributes": {"x%d" % i: list(levels) for i in range(1, n_attr + 1)},
         "model": {"utility": {"a": u, "b": u}}}
    if priors:
        s["model"]["priors"] = {"b%d" % i: round(0.1 * i * (-1) ** i, 2) for i in range(1, n_attr + 1)}
    s.update(more)
    return s


O1 = corpus("orthogonal")               # two alternatives, levels 3 3 2, rows 36, blocks 3, no priors
U = "b1*x1 + b2*x2 + b3*x3"
SPO = {"alternatives": ["a", "b"], "rows": 12, "attributes": {"x1": [0, 1, 2], "x2": [1, 2, 3], "x3": [0, 1]}, "dominance": False,
       "model": {"utility": {"a": U, "b": U}, "priors": {"b1": 0.3, "b2": -0.2, "b3": 0.5}}}            # dce_selftest.m:751
E3 = {"alternatives": ["a", "b"], "rows": 8, "attributes": {"x1": [0, 1], "x2": [0, 1], "x3": [0, 1]},
      "model": {"utility": {"a": U, "b": U}, "priors": {"b1": 0.4, "b2": -0.3, "b3": 0.5}}}             # dce_selftest.m:962
G8 = generic(4, [0, 1, 2], rows=20)
G8["model"]["priors"] = {"b1": 0.3, "b2": 0.2, "b3": 0.4, "b4": 0.1}                                    # dce_selftest.m:1093
G5 = {"alternatives": ["a", "b"], "blocks": 5, "dominance": False, "attributes": {"cost": [1, 2, 3, 4], "x": [0, 1]},
      "model": {"utility": {"a": "b_c*cost + b_x*x", "b": "b_c*cost + b_x*x"}, "priors": {"b_c": -0.3, "b_x": 0.6}}}  # dce_selftest.m:1184
WATER = corpus("water_main_fixed")      # status quo first with fixed levels, dummy coding, levels 3 2 4, reject rules, 24 rows, 3 blocks
SCEN = corpus("scenario")               # scenario variables with 2 and 3 levels, two alternatives with levels 3 3, 18 rows, 2 blocks
LAB = {"name": "labelled", "alternatives": ["car", "bus", "train"],
       "attributes": {"time": [25, 30, 40, 45, 50, 70], "cost": [5, 8, 11, 12, 16, 24], "headway": [10, 20, 30, 60]},
       "altLevels": {"car": {"time": [30, 40, 50], "cost": [12, 24]}, "bus": {"time": [40, 70], "cost": [5, 11], "headway": [10, 20, 30]},
                     "train": {"time": [25, 45], "cost": [8, 16], "headway": [30, 60]}},
       "model": {"type": "mnl", "utility": {"car": "b_time*time + b_cost*cost", "bus": "asc_bus + b_time*time + b_cost*cost + b_head*headway",
                                            "train": "asc_train + b_time*time + b_cost*cost + b_head*headway"},
                 "priors": {"b_time": -0.04, "b_cost": -0.09, "b_head": -0.015, "asc_bus": -0.6, "asc_train": -0.2}},
       "dominance": ["car", "bus", "train"]}
LAB2 = {"name": "same_counts", "alternatives": ["car", "bus"], "attributes": {"time": [30, 40, 50, 55, 70], "cost": [5, 11, 12, 24], "seats": [0, 1]},
        "altLevels": {"car": {"time": [30, 40, 50], "cost": [12, 24]}, "bus": {"time": [40, 55, 70], "seats": [0, 1]}},
        "fixed": {"car": {"seats": 1}, "bus": {"cost": 5}},
        "model": {"utility": {"car": "b_time*time + b_cost*cost", "bus": "asc_bus + b_time*time + b_seat*seats"},
                  "priors": {"b_time": -0.04, "b_cost": -0.09, "b_seat": 0.4, "asc_bus": -0.6}}}
SQ = {"name": "status_quo", "alternatives": ["a", "b", "sq"], "attributes": {"q": [0, 1, 2], "acc": [0, 1]},
      "fixed": {"sq": {"q": 0, "acc": 0}},
      "model": {"utility": {"a": "b_q.dummy*q + b_acc*acc", "b": "b_q.dummy*q + b_acc*acc", "sq": "asc_sq"},
                "priors": {"b_q": [0.3, 0.7], "b_acc": 0.4, "asc_sq": 0.2}}}
U3 = "b_q*quality + b_p*price"
A3 = {"name": "three", "alternatives": ["a", "b", "c"], "attributes": {"quality": [1, 2, 3], "price": [10, 20, 30, 40]},
      "model": {"utility": {"a": U3, "b": U3, "c": U3}, "priors": {"b_q": 0.7, "b_p": -0.06}}}
ONE = {"name": "one_column", "alternatives": ["a", "sq"], "attributes": {"price": [0, 1, 2, 3]},
       "altLevels": {"a": {"price": [1, 2, 3]}}, "fixed": {"sq": {"price": 0}},
       "model": {"utility": {"a": "b_p*price", "sq": "asc_sq"}, "priors": {"b_p": -0.4, "asc_sq": 0.3}}}
OWN = {"name": "own_coefficients", "alternatives": ["a", "b"], "attributes": {"x1": [0, 1], "x2": [0, 1], "x3": [0, 1]},
       "model": {"utility": {"a": "asc_a + a1*x1 + a2*x2 + a3*x3", "b": "c1*x1 + c2*x2 + c3*x3"},
                 "priors": {"asc_a": 0.1, "a1": 0.4, "a2": -0.3, "a3": 0.5, "c1": 0.2, "c2": -0.5, "c3": 0.3}}}
ONLY_SCEN = {"name": "only_scenario", "alternatives": ["a", "b"], "attributes": {"season": [1, 2, 3], "x": [0, 1]}, "scenario": ["season", "x"],
             "model": {"utility": {"a": "asc_a + b_s*season + b_x*x", "b": ""}, "priors": {"asc_a": 0.1, "b_s": 0.2, "b_x": 0.3}}}
BAYES = edit(SPO, model={"utility": {"a": U, "b": U}, "priors": {"b1": "N(0.3, 0.1)", "b2": "U(-0.4, 0)", "b3": 0.5}})
RP = edit(SPO, model={"type": "rp", "utility": {"a": U, "b": U}, "priors": {"b1": 0.3, "b2": -0.2, "b3": 0.5},
                      "random": {"b1": "normal(0.2)"}})                                                # dce_selftest.m:765
TWO = edit(corpus("two_models"), blocks=None, rows=None)
S9 = generic(4, [0, 1, 2], rows=9)      # one alternative: 3^4 in 9 rows
PANEL = corpus("panel_blocks_exact")    # panel mixed logit, status quo last, levels 3 2 4, 2 blocks
BOTH = corpus("mnl_plus_panel")
PANEL_EVAL = {"EvalRandomDraws": 64, "EvalBayesDraws": 16, "EvalPanelRespondents": 100, "PanelIntegration": "prior", "DrawType": "halton"}


def sym(n_alt, n_attr, levels, priors=None, **more):
    """n_alt alternatives with the same n_attr linear attributes, no dominance rule; without priors every coefficient is 0."""
    names = ["a", "b", "c", "d"][:n_alt]
    u = " + ".join("b%d*x%d" % (i, i) for i in range(1, n_attr + 1))
    s = {"alternatives": names, "attributes": {"x%d" % i: list(levels) for i in range(1, n_attr + 1)}, "dominance": False,
         "model": {"utility": {a: u for a in names}}}
    if priors:
        s["model"]["priors"] = {"b%d" % i: priors[i - 1] for i in range(1, n_attr + 1)}
    s.update(more)
    return s


P4 = [0.4, -0.3, 0.5, 0.2]
DUMMY = sym(2, 2, [0, 1, 2])
DUMMY["model"]["utility"] = {"a": "b1.dummy*x1 + b2.dummy*x2", "b": "b1.dummy*x1 + b2.dummy*x2"}
MIX = {"alternatives": ["a", "b"], "attributes": {"x1": [0, 1, 2], "x2": [0, 1]}, "dominance": False,
       "model": {"utility": {"a": "b1*x1 + b2*x2", "b": "b1*x1 + b2*x2"}}}
# small symmetric problems, most of them without priors: many row orders have the same D-error
TIES = [("l2x2", "two columns of 2 levels, 4 rows", sym(2, 2, [0, 1])),
        ("l2x2_priors", "the same with priors", sym(2, 2, [0, 1], P4)),
        ("l2x3_rows4", "three columns of 2 levels, 4 rows", sym(2, 3, [0, 1])),
        ("l2x3_rows8", "three columns of 2 levels, 8 rows", sym(2, 3, [0, 1], rows=8)),
        ("l2x3_rows8_priors", "the same with priors", sym(2, 3, [0, 1], P4, rows=8)),
        ("l3x2", "two columns of 3 levels, 9 rows", sym(2, 2, [0, 1, 2])),
        ("l3x2_priors", "the same with priors", sym(2, 2, [0, 1, 2], P4)),
        ("l3x2_dummy", "two columns of 3 levels, dummy coded", DUMMY),
        ("alt3_l2x2", "three alternatives, two columns of 2 levels", sym(3, 2, [0, 1])),
        ("alt3_l3x2", "three alternatives, two columns of 3 levels", sym(3, 2, [0, 1, 2])),
        ("l2x4", "four columns of 2 levels, 8 rows", sym(2, 4, [0, 1])),
        ("l3x4", "four columns of 3 levels, 9 rows", sym(2, 4, [0, 1, 2])),
        ("l4x2", "two columns of 4 levels, 16 rows", sym(2, 2, [1, 2, 3, 4])),
        ("l32_rows6", "levels 3 and 2, 6 rows", MIX),
        ("l32_rows12", "levels 3 and 2, 12 rows", edit(MIX, rows=12))]
S9B = generic(5, [0, 1, 2], rows=9)     # one alternative: 3^5, which no array of 9 rows holds

# ---- simultaneous: one array for all columns ---------------------------------------------------
call("orthogonal", "case orthogonal of the corpus, through dce_design: the blocks are a column of the array", "design", O1, cli=True)
call("task_t16", "gold specification of tests/ai_tasks t16 (no name), through dce_design", "design", gold("t16_orthogonal"), cli=True)
call("selftest_sim", "dce_selftest.m:758: 12 rows asked, 36 needed", "orthogonal", SPO)
call("sim_no_rows", "no rows in the specification: rowsRequested is 2 and there is no note", "orthogonal", edit(SPO, rows=None))
call("type_no_rows", "the same through dce_design and the command line", "design", edit(SPO, rows=None, type="orthogonal"), cli=True)
call("sim_rows_exact", "rows that an array can have", "orthogonal", edit(SPO, rows=36))
call("sim_rows_above", "rows between two suitable numbers", "orthogonal", edit(SPO, rows=40))
call("sim_rows_noninteger", "rows = 12.5 is not validated: a lower bound, written with %d in the note", "orthogonal", edit(SPO, rows=12.5))
call("sim_rows_one", "rows = 1 is not validated", "orthogonal", edit(SPO, rows=1))
call("sim_2level", "six columns of 2 levels in 8 rows", "orthogonal", E3)
call("sim_2level_rows4", "the same with rows = 4: no array of 4 rows, the next size is tried", "orthogonal", edit(E3, rows=4))
call("sim_4level", "four columns of 4 levels in 16 rows", "orthogonal", generic(2, [1, 2, 3, 4]))
call("sim_labelled", "labelled alternatives with unequal numbers of levels (3 2, 2 2 3, 2 2 2), a dominance list, constants", "orthogonal", LAB)
call("sim_status_quo", "a status quo with fixed levels, dummy coding", "orthogonal", SQ)
call("sim_water", "status quo first, levels 3 2 4 twice: 144 rows; reject rules that the design breaks", "orthogonal",
     edit(WATER, blocks=None))
call("sim_water_blocks", "the same in 3 blocks: tried as a column of the array of 144 rows", "orthogonal", WATER)
call("sim_scenario_plain", "two scenario variables in front, no blocks", "orthogonal", edit(SCEN, blocks=None))
call("sim_scenario", "the same in 2 blocks: 18 rows cannot hold the block as a column (dce_block)", "orthogonal", SCEN,
     plain="sim_scenario_plain")
call("sim_min_rows", "seven parameters and one difference of alternatives: at least 7 rows, so 8", "orthogonal", OWN)
call("sim_two_models", "two models with weights; the larger one sets the least number of rows", "orthogonal", TWO)
call("sim_three_alternatives", "three alternatives, levels 3 4 three times: 144 rows", "orthogonal", A3)
call("sim_one_column", "a design with a single column", "orthogonal", ONE)
call("sim_only_scenario", "scenario variables only", "orthogonal", ONLY_SCEN)
call("sim_bayes_halton", "Bayesian priors, evaluated with MATLAB's Halton draws", "orthogonal", BAYES, DrawType="halton", EvalBayesDraws=64)
call("sim_ignored_fields", "frequency, balance and start of the specification are not used, and stay in result.spec", "orthogonal",
     edit(SPO, balance="strict", frequency={"x1": [4, 4, 4]}, start=[[0, 1, 0, 1, 2, 1], [1, 2, 1, 2, 3, 0]]))
call("type_simultaneous", "spec.type = 'orthogonal-simultaneous' through dce_design", "design", edit(SPO, type="orthogonal-simultaneous"))
call("type_upper", "spec.type in upper case through dce_design", "design", edit(SPO, type="ORTHOGONAL"))
call("design_option_wins", "an option Type of the caller wins over spec.type", "design", edit(SPO, type="orthogonal"), Type="sequential")
call("options_case", "names of options without regard to case", "orthogonal", SPO, TYPE="SIM", tries=5, MAXROWS=72, seed=3)
call("sim_seed2", "another seed", "orthogonal", SPO, Seed=2)
call("sim_seed_search", "the seed of spec.search", "orthogonal", edit(SPO, search={"Seed": 9}))
call("sim_seed_large", "a seed near 2^32: the stream has the seed mod(Seed + 53, 2^32 - 1) = 48", "orthogonal", SPO, Seed=4294967290)
call("sim_seed_stream0", "a seed for which the stream has the seed 0", "orthogonal", SPO, Seed=4294967242)
for s in (3, 4, 5, 6):
    call("sim_labelled_seed%d" % s, "eight columns with mixed levels, seed %d" % s, "orthogonal", LAB, Seed=s)

# ---- blocks ------------------------------------------------------------------------------------
call("blocks_in_array", "dce_selftest.m:781: 2 blocks as a column of the array", "design", edit(SPO, blocks=2, type="orthogonal"), cli=True)
call("blocks_fallback", "4 blocks: 36 rows are no multiple of 4 x 2, so dce_block makes them", "orthogonal", edit(SPO, blocks=4),
     plain="selftest_sim")
call("blocks_unequal", "5 blocks of unequal size", "orthogonal", edit(SPO, blocks=5), plain="selftest_sim")
call("blocks_attempt_fails", "4 blocks of 2 rows: the array with the block column is tried and not found, the plain one is", "orthogonal",
     edit(E3, blocks=4))
call("blocks_extremes", "dce_selftest.m:1193: lowest and highest cost in every block where possible", "orthogonal", G5, MaxRows=16)
call("blocks_one", "blocks = 1 is no blocking", "orthogonal", edit(SPO, blocks=1))
call("blocks_half", "blocks = 0.5 is not validated: read as no blocks", "orthogonal", edit(SPO, blocks=0.5))
call("blocks_restarts", "the option BlockRestarts reaches dce_block", "orthogonal", edit(SPO, blocks=4), BlockRestarts=3, plain="selftest_sim")

# ---- no array found ----------------------------------------------------------------------------
call("none_9rows", "eight columns of 3 levels cannot be orthogonal in 9 rows: the nearest array, both notes", "orthogonal",
     edit(G8, rows=5), MaxRows=9)
call("none_tries1", "dce_selftest.m:1098: one try for 27 and for 36 rows", "orthogonal", G8, Tries=1)
call("none_maxrows_noninteger", "MaxRows that is not whole, in the texts", "orthogonal", edit(G8, rows=5), MaxRows=9.5)
call("none_4rows", "six columns of 2 levels in 4 rows: columns that coincide", "orthogonal", edit(E3, rows=4), MaxRows=4)
call("none_blocks", "no array, and 3 blocks from dce_block", "orthogonal", edit(G8, rows=5, blocks=3), MaxRows=9)
call("none_second_size", "one try: the first size fails, the second is found or the better of the two is kept", "orthogonal",
     edit(G8, rows=5), Tries=1, MaxRows=18)

# ---- sequential: one array per alternative, the others in another row order --------------------
call("selftest_seq", "dce_selftest.m:764: 18 rows", "orthogonal", SPO, Type="sequential")
call("seq_type_design", "spec.type = 'orthogonal-sequential' through dce_design", "design", edit(SPO, type="orthogonal-sequential"), cli=True)
call("seq_no_rows", "no rows in the specification", "orthogonal", edit(SPO, rows=None), Type="seq")
call("seq_orders_1", "a single row order", "orthogonal", SPO, Type="sequential", Orders=1)
for s in (2, 3, 4, 5, 6):
    call("seq_seed%d" % s, "seed %d" % s, "orthogonal", SPO, Type="sequential", Seed=s)
call("seq_blocks_in_array", "dce_selftest.m:956: 3 blocks in the array, whole blocks take the place of whole blocks", "design",
     edit(SPO, type="orthogonal-sequential", blocks=3), Orders=20)
call("seq_blocks_in_array_200", "the same with the default number of orders", "design", edit(SPO, type="orthogonal-sequential", blocks=3))
for s in (1, 2, 3, 4, 5):
    call("seq_identify_seed%d" % s, "dce_selftest.m:970: 8 rows in 2 blocks, dominance; identification comes first, seed %d" % s, "design",
         edit(E3, type="orthogonal-sequential", blocks=2), Orders=100, Seed=s)
call("seq_blocks4_in_array", "4 blocks of 2 rows in the array", "orthogonal", edit(E3, blocks=4), Type="sequential")
call("seq_zero_priors", "no priors: every order has the same D-error unless rounding says otherwise; 3 blocks in the array", "design",
     edit(O1, type="orthogonal-sequential"))
call("seq_zero_priors_plain", "no priors, no blocks, 18 rows", "design", edit(O1, type="orthogonal-sequential", blocks=None, rows=None))
call("seq_water_plain", "status quo first with fixed levels: the array is that of alternative a; reject rules count", "orthogonal",
     edit(WATER, blocks=None), Type="sequential")
call("seq_water", "the same in 3 blocks from dce_block", "orthogonal", WATER, Type="sequential", plain="seq_water_plain")
call("seq_scenario_plain", "scenario variables go into the array of the first alternative", "orthogonal", edit(SCEN, blocks=None),
     Type="sequential")
call("seq_scenario", "the same in 2 blocks from dce_block", "orthogonal", SCEN, Type="sequential", plain="seq_scenario_plain")
call("seq_three_alternatives", "three alternatives: two of them get a row order of their own; dominance", "orthogonal", A3, Type="sequential")
call("seq_status_quo", "a status quo last with fixed levels, dummy coding", "orthogonal", SQ, Type="sequential")
call("seq_same_counts", "alternatives with other attributes and the same numbers of levels: columns are copied by position", "orthogonal",
     LAB2, Type="sequential")
call("seq_one_alternative", "one alternative with attributes: nothing to reorder", "orthogonal", ONE, Type="sequential")
call("seq_rp_halton", "dce_selftest.m:768: the first model is a mixed logit, so only the constraints rank the orders", "orthogonal", RP,
     Type="sequential", Orders=20, DrawType="halton")
call("seq_two_models", "two models: the first one ranks the orders", "orthogonal", TWO, Type="sequential")
call("seq_none", "five columns of 3 levels per alternative in 9 rows: no array", "orthogonal", S9B, Type="sequential", MaxRows=9)
call("seq_blocks_attempt_fails", "four columns of 3 levels in 9 rows, 3 blocks: no array with the block column, dce_block", "orthogonal",
     edit(S9, blocks=3), Type="sequential")
call("seq_blocks_unequal", "18 rows in 4 blocks of unequal size from dce_block", "orthogonal", edit(SPO, blocks=4), Type="sequential",
     plain="selftest_seq")
call("seq_panel", "the first model is a panel mixed logit (only the constraints rank the orders); blocks in the array", "orthogonal",
     PANEL, Type="sequential", **PANEL_EVAL)
call("sim_mnl_plus_panel", "a multinomial logit and a panel mixed logit, 144 rows in 2 blocks", "orthogonal", BOTH, **PANEL_EVAL)
for s in (1, 2, 3):
    for name, about, spec in TIES:
        call("tie_%s_seed%d" % (name, s), "%s; seed %d" % (about, s), "orthogonal", spec, Type="sequential", Seed=s)

# ---- errors ------------------------------------------------------------------------------------
call("err_type", "an unknown Type", "orthogonal", SPO, Type="foo")
call("err_type_number", "Type as a number", "orthogonal", SPO, Type=5)
call("err_tries_zero", "Tries = 0 (dce_selftest.m:772)", "orthogonal", SPO, Tries=0)
call("err_tries_noninteger", "Tries not whole", "orthogonal", SPO, Tries=2.5)
call("err_tries_text", "Tries as text", "orthogonal", SPO, Tries="3")
call("err_tries_vector", "Tries as a vector", "orthogonal", SPO, Tries=[2, 3])
call("err_tries_logical", "Tries as a logical value", "orthogonal", SPO, Tries=True)
call("err_orders_zero", "Orders = 0 (dce_selftest.m:773)", "orthogonal", SPO, Type="sequential", Orders=0)
call("err_orders_simultaneous", "Orders is checked also when it is not used", "orthogonal", SPO, Orders=-1)
call("err_type_before_tries", "the type is checked first", "orthogonal", SPO, Tries=0, Type="foo")
call("err_maxrows_small", "MaxRows below the smallest suitable number of rows (dce_selftest.m:770)", "orthogonal", SPO, MaxRows=12)
call("err_maxrows_text", "MaxRows as text", "orthogonal", SPO, MaxRows="x")
call("err_maxrows_vector", "MaxRows as a vector", "orthogonal", SPO, MaxRows=[36, 72])
call("err_maxrows_logical", "MaxRows as a logical value", "orthogonal", SPO, MaxRows=True)
call("err_maxrows_rows_noninteger", "rows that are not whole, in the message", "orthogonal", edit(SPO, rows=12.5), MaxRows=12)
call("err_seq_levels", "sequential with other numbers of levels in the second alternative", "orthogonal", LAB, Type="sequential")
call("err_seq_levels_design", "the same through dce_design", "design", edit(LAB, type="orthogonal-sequential"), cli=True)
call("err_seq_no_attributes", "sequential without an alternative that has attributes", "orthogonal", ONLY_SCEN, Type="sequential")
call("err_unknown_option", "an option that does not exist", "orthogonal", SPO, Foo=1)
call("err_rows_option", "Rows is an option of dce_full, not of dce_orthogonal", "orthogonal", SPO, Rows=36)
call("err_seed", "an impossible value of an option of dd_options", "orthogonal", SPO, Seed=-1)
call("err_unknown_field", "a field that the specification does not have (first compile)", "orthogonal", edit(SPO, colour=1))
call("err_options_before_rows", "an unknown option is reported before MaxRows", "orthogonal", SPO, Foo=1, MaxRows=12)
call("err_blocks_many", "more blocks than rows (second compile)", "orthogonal", edit(SPO, blocks=50))
call("err_blocks_noninteger", "blocks = 2.5 (second compile)", "orthogonal", edit(SPO, blocks=2.5))
call("err_blocks_text", "blocks as text: MATLAB stops with an error of its own", "orthogonal", edit(SPO, blocks="two"))
call("err_rows_text", "rows as text: MATLAB stops with an error of its own", "orthogonal", edit(SPO, rows="12"))
call("err_rows_vector", "rows as a vector: MATLAB stops with an error of its own", "orthogonal", edit(SPO, rows=[12, 24]))

# ---- dd_oa itself ------------------------------------------------------------------------------
arrays("selftest", "the six arrays of dce_selftest.m:741, one stream", 5,
       (8, [2] * 7, 30), (9, [3] * 4, 30), (16, [4] * 5, 30), (12, [2] * 11, 30), (18, [2] + [3] * 7, 30), (36, [3, 3, 3, 3, 2, 2], 30))
arrays("selftest_seed4", "the same six on the stream with seed 4: the third one (4^5 in 16 rows) is not found in 30 tries", 4,
       (8, [2] * 7, 30), (9, [3] * 4, 30), (16, [4] * 5, 30), (12, [2] * 11, 30), (18, [2] + [3] * 7, 30), (36, [3, 3, 3, 3, 2, 2], 30))
for s in (1, 2, 3):
    arrays("mixed_seed%d" % s, "levels in an order that is not descending", s,
           (36, [2, 3, 2, 3, 3], 20), (24, [2, 4, 3], 20), (72, [3, 2, 3, 2, 3, 2, 3], 10), (48, [2, 4, 2, 3, 2], 10), (20, [2, 5, 2], 10))
    arrays("small_seed%d" % s, "small arrays, one column, one row per level", s,
           (4, [2, 2, 2], 20), (2, [2], 20), (3, [3], 20), (6, [3, 2], 20), (6, [6], 5), (8, [4, 2, 2, 2, 2], 20))
    arrays("none_seed%d" % s, "sizes that hold no orthogonal array: the nearest one of a few tries", s,
           (9, [3] * 5, 3), (6, [3, 2, 2], 3), (12, [4, 6], 3), (4, [2] * 6, 5), (8, [2] * 6 + [4], 4), (27, [3] * 8, 1), (12, [3, 2, 2, 2, 2, 2], 2))
arrays("large", "larger arrays", 11, (144, [3, 2, 4, 3, 2, 4], 20), (144, [3, 2, 4, 3, 2, 4, 3], 20), (100, [5, 5, 2, 5], 10), (64, [4] * 6 + [2] * 4, 5))
arrays("stream0", "a stream with seed 0", 0, (18, [3, 3, 2, 3], 20), (36, [3, 3, 2, 3, 3, 2, 3], 20))
arrays("blocks_attempt_fails", "the two calls of the design blocks_attempt_fails (stream seed 1 + 53)", 54, (8, [2] * 6 + [4], 20), (8, [2] * 6, 20))
arrays("none_blocks", "the two calls of the design none_blocks", 54, (9, [3] * 9, 20), (9, [3] * 8, 20))
arrays("err_rows", "rows that are no multiple of a number of levels", 1, (10, [2, 3], 5))
arrays("err_rows_first", "the error leaves the stream untouched", 1, (9, [3, 2], 5))

if __name__ == "__main__":
    ids = [c["id"] for c in CALLS]
    assert len(ids) == len(set(ids))
    assert all(c.get("plain", ids[0]) in ids for c in CALLS)
    with open(os.path.join(HERE, "calls.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump({"calls": CALLS, "arrays": ARRAYS}, f, indent=1)
        f.write("\n")
    print("%d calls and %d sequences of arrays written" % (len(CALLS), len(ARRAYS)))
