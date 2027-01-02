"""Write calls.json: the calls of dce_full for which MATLAB dumps reference results (work package M4-F1).

    python tests/reference/f1/make_calls.py
    matlab -batch "addpath('<repository>'); dce_dev_reference('Only', '^f1$', 'Search', false, 'Out', '<a scratch folder>')"

and copy <a scratch folder>/f1/full.json next to this file ('Out' keeps the other reference files as
they are; with 'Only' set to '^f1$' no case of the corpus is written). The function refFull of
dce_dev_reference.m reads calls.json and writes full.json; python/tests/test_f1.py reads both.

A call has: id, about, via ("full": dce_full(spec, options), "design": dce_design(spec, options), which
passes spec.rows as 'Rows'), spec, options (name-value, as a JSON object), and optionally cli (true: the
DCE_RESULT summaries of dce_cli for this specification are dumped too). 'Verbose', 0 is added by the dumper.
Only the standard library is used.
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


def call(cid, about, via, spec, cli=False, **options):
    c = {"id": cid, "about": about, "via": via, "spec": spec, "options": options}
    if cli:
        c["cli"] = True
    CALLS.append(c)


S1 = corpus("full_factorial")           # two alternatives, quality and price with 3 levels: 81 tasks, 18 feasible, 9 distinct
FR = corpus("full_fraction")            # the same with rows = 12 and blocks = 2
U = "b1*x1 + b2*x2 + b3*x3"
E1 = {"alternatives": ["a", "b"], "rows": 4, "attributes": {"x1": [0, 1], "x2": [0, 1], "x3": [0, 1]},
      "dominance": False, "unique": False,
      "model": {"utility": {"a": U, "b": U}, "priors": {"b1": 0.6, "b2": -0.4, "b3": 0.9}}}       # dce_selftest.m, section 4
E2 = edit(E1, dominance="auto", unique=True)
U3 = "b_q*quality + b_p*price"
A3 = {"name": "three", "alternatives": ["a", "b", "c"], "attributes": {"quality": [1, 2, 3], "price": [10, 20, 30, 40]},
      "model": {"utility": {"a": U3, "b": U3, "c": U3}, "priors": {"b_q": 0.7, "b_p": -0.06}}}
ONE = {"name": "one_column", "alternatives": ["a", "sq"], "attributes": {"price": [0, 1, 2, 3]},
       "altLevels": {"a": {"price": [1, 2, 3]}}, "fixed": {"sq": {"price": 0}},
       "model": {"utility": {"a": "b_p*price", "sq": "asc_sq"}, "priors": {"b_p": -0.4, "asc_sq": 0.3}}}
BIG = {"alternatives": ["a", "b"], "attributes": {"x%d" % i: [1, 2, 3, 4] for i in range(1, 7)},
       "model": {"utility": {"a": " + ".join("b%d*x%d" % (i, i) for i in range(1, 7)),
                             "b": " + ".join("b%d*x%d" % (i, i) for i in range(1, 7))},
                 "priors": {"b%d" % i: 0.1 * i for i in range(1, 7)}}}
G5 = {"alternatives": ["a", "b"], "blocks": 5, "dominance": False, "attributes": {"cost": [1, 2, 3, 4], "x": [0, 1]},
      "model": {"utility": {"a": "b_c*cost + b_x*x", "b": "b_c*cost + b_x*x"}, "priors": {"b_c": -0.3, "b_x": 0.6}}}  # dce_selftest.m:1184

LAB = edit(corpus("labelled_dominance_list"), blocks=None)                # fewer levels: 576 possible tasks instead of 4374
LAB["altLevels"] = {"car": {"time": [30, 40, 50], "cost": [12, 24]}, "bus": {"time": [40, 70], "cost": [5, 11], "headway": [10, 20, 30]},
                    "train": {"time": [25, 45], "cost": [8, 16], "headway": [30, 60]}}

# ---- the full factorial, no random numbers
call("full_factorial", "case full_factorial of the corpus, through dce_design", "design", S1, cli=True)
call("task_t17", "gold specification of tests/ai_tasks t17 (no name), through dce_design", "design", gold("t17_full_factorial"), cli=True)
call("direct_ignores_rows", "dce_full called directly does not read spec.rows", "full", edit(FR, blocks=None))
call("raw64", "the raw full factorial of three 2-level attributes in two alternatives", "full", E1, Constraints=False)
call("feasible_distinct", "the same with dominance and without mirror images", "full", E2)
call("raw_dominance", "Constraints = false with a dominance rule: the checks list what breaks it", "full", S1, Constraints=False)
call("three_alternatives", "three interchangeable alternatives: which mirror images are kept", "full", A3)
call("scenario", "two scenario variables (they vary fastest), a reject rule", "full", edit(corpus("scenario"), blocks=None))
call("water", "status quo first with fixed levels, dummy coding, own level sets, reject rules", "full",
     edit(corpus("water_main_fixed"), blocks=None))
call("labelled", "labelled alternatives with unequal numbers of levels, a dominance list", "full", LAB)
call("three_factors", "four alternatives, logical levels, a term with three factors", "full",
     edit(corpus("three_factors"), blocks=None))
call("single_level", "an attribute with one level that varies in one alternative only", "full", corpus("single_level"))
call("one_column", "a design with a single column", "full", ONE)
call("ignored_fields", "frequency, balance and start of the specification are not used, and stay in result.spec", "full",
     edit(S1, balance="strict", frequency={"quality": [3, 3, 3]}, start=[[1, 10, 2, 20], [2, 20, 1, 10]]))
call("blocks_one", "blocks = 1 is no blocking", "full", edit(S1, blocks=1))
call("blocks_half", "blocks = 0.5 is not validated: read as no blocks", "full", edit(S1, blocks=0.5))

# ---- random fractions (MATLAB draws them with randperm)
call("fraction_6", "random fraction through spec.rows", "design", edit(FR, rows=6, blocks=None), cli=True)
call("fraction_6_option", "the same through the option Rows, which wins over spec.rows", "design", edit(FR, blocks=None), Rows=6)
call("fraction_seed5", "another seed", "full", S1, Rows=5, Seed=5)
call("fraction_search_seed", "the seed of spec.search", "design", edit(S1, rows=4, search={"Seed": 9}))
call("fraction_large_seed", "a seed near 2^32: the stream of the fraction has the seed mod(Seed + 31, 2^32 - 1) = 26", "full", S1,
     Rows=5, Seed=4294967290)
call("fraction_all", "Rows equal to the number of distinct tasks", "full", S1, Rows=9)
call("fraction_selftest", "dce_selftest.m:735", "full", E2, Rows=6)
call("fraction_selftest_type", "dce_selftest.m:736", "design", edit(E2, type="full", rows=6))
call("raw_fraction", "a fraction of the raw full factorial", "full", S1, Constraints=False, Rows=10)
call("labels_search", "labels, notes, a search block with a seed, panelUnit; a fraction of 20", "full",
     edit(corpus("labels_notes_search"), blocks=None), Rows=20)
call("options_case", "names of options without regard to case; Constraints as a number", "full", S1,
     rows=5, CONSTRAINTS=1, maxrows=6, seed=2)

# ---- blocks (dce_block; the Python tests take MATLAB's blocks until package M1-B1 is merged)
call("blocks_all", "all 9 tasks in 2 blocks", "full", FR)
call("blocks_fraction", "a fraction of 6 in 2 blocks", "design", edit(FR, rows=6), cli=True)
call("blocks_three", "a fraction of 8 in 3 blocks of unequal size", "design", edit(FR, rows=8, blocks=3))
call("blocks_scenario", "scenario variables, 2 blocks", "full", corpus("scenario"))
call("blocks_water", "status quo, dummy coding, 3 blocks, a fraction of 24", "full", corpus("water_main_fixed"), Rows=24)
call("blocks_extremes", "lowest and highest cost in every block (dce_selftest.m:1192)", "full", G5, Rows=15)

# ---- errors
call("err_fraction_too_large", "case full_fraction of the corpus: more rows than distinct tasks", "design", FR, cli=True)
call("err_rows_many", "Rows above the number of distinct tasks", "full", S1, Rows=10)
call("err_rows_small", "Rows below 2", "full", S1, Rows=1)
call("err_rows_noninteger", "Rows not an integer", "full", S1, Rows=2.5)
call("err_rows_text", "Rows as text", "full", S1, Rows="6")
call("err_rows_vector", "Rows as a vector", "full", S1, Rows=[3, 4])
call("err_maxrows", "more tasks than MaxRows", "full", S1, Constraints=False, MaxRows=50)
call("err_maxrows_fraction", "MaxRows also limits a fraction", "full", S1, Constraints=False, Rows=60, MaxRows=50)
call("err_maxrows_noninteger", "MaxRows not an integer, in the message", "full", S1, Constraints=False, MaxRows=50.5)
call("err_maxrows_text", "MaxRows as text", "full", S1, MaxRows="x")
call("err_maxrows_small", "MaxRows below 2", "full", S1, MaxRows=1)
call("err_maxrows_logical", "MaxRows as a logical value", "full", S1, MaxRows=True)
call("err_constraints_text", "Constraints as text", "full", S1, Constraints="no")
call("err_constraints_vector", "Constraints as a vector", "full", S1, Constraints=[1, 0])
call("err_size", "more than 5e6 possible tasks", "full", BIG)
call("err_few_tasks", "fewer than two feasible tasks", "full",
     edit(S1, require=["left.quality == 3 & left.price == 30 & right.quality == 2 & right.price == 10"]))
call("err_no_tasks", "no feasible task", "full", edit(S1, require=["left.quality > 3"]))
call("err_unknown_option", "an option that does not exist", "full", S1, Foo=1)
call("err_seed", "an impossible value of an option of dd_options", "full", S1, Seed=-1)
call("err_spec_rows", "a fraction with too few rows for the parameters (second compile)", "full",
     edit(corpus("coding_mix"), blocks=None), Rows=4)
call("err_blocks_many", "more blocks than tasks (second compile)", "full", edit(S1, blocks=20))
call("err_blocks_noninteger", "blocks = 2.5 (second compile)", "full", edit(S1, blocks=2.5))
call("err_blocks_text", "blocks as text: MATLAB stops with an error of its own", "full", edit(S1, blocks="two"))
call("err_unknown_field", "a field that the specification does not have (first compile)", "full", edit(S1, colour=1))

if __name__ == "__main__":
    ids = [c["id"] for c in CALLS]
    assert len(ids) == len(set(ids))
    with open(os.path.join(HERE, "calls.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump({"calls": CALLS}, f, indent=1)
        f.write("\n")
    print("%d calls written" % len(CALLS))
