"""Write scripts.json: the Ngene scripts for which MATLAB dumps what dce_ngene makes of them.

    python tests/reference/n1/make_scripts.py

Work package M5-N1 of the Python port (python/PLAN.md). dce_dev_reference.m (local function
refNgene) reads scripts.json, translates every script with and without 'Emulate' and writes
ngene.json next to it; python/tests/test_n1_ngene.py compares dcedesign.ngene with that file.
Only the standard library is used. Edit the list below, run this file, then run the dumper:

    matlab -batch "addpath('<repository>'); dce_dev_reference('Only', '^n1_ngene$', 'Search', false)"

(about two minutes; it writes ngene.json and probes.json here and, like every run of the dumper,
errors.json and INDEX.json one folder up: give 'Out' another folder and copy n1/ from there to leave
those two as they are).

An entry has: id, about, script, and optionally
  file      the script is given to dce_ngene as a file of this name (in a folder of its own),
  fileText  the content of that file when it is not the script alone (.ngd: a design table, a
            line of bars, the script),
  extra     further files written into the same folder: a list of {name, text}.
  encoding  of that file: 'UTF-8' (default), 'UTF-16LE' (with a byte order mark) or 'windows-1252'.
  compile   false: the specification is not compiled (the mutated scripts at the end).

The scripts of the repository are copied as they are written there (dce_selftest.m,
examples/example_4_ngene.m, tests/ai_tasks/tasks.json). All other scripts are invented for
this corpus: a bus and a tram with fares, waiting times and seats. None is a real study.
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))

S = []


def add(id_, about, script, **more):
    assert all(e["id"] != id_ for e in S), id_
    S.append(dict(id=id_, about=about, script=script, **more))


# ------------------------------------------------------------------ building blocks of the invented scripts
M2 = "U(bus) = b_fare[-0.05] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait"
M3 = ("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] + b_seat[0.3] * seats[0,1,2] / "
      "U(tram) = b_fare * fare + b_wait * wait + b_seat * seats")
MN = M2 + " / U(none) = asc_none[0.2]"


def base(extra="", model=M2, alts="bus, tram", rows="12", eff=";eff = (mnl,d) ", tail=" $"):
    """design ;alts ;rows [;eff] [extra] ;model: ... $"""
    return "design ;alts = %s ;rows = %s %s%s;model: %s%s" % (alts, rows, eff, extra, model, tail)


def model(text, **kw):
    return base(model=text, **kw)


# ================================================================== scripts of the repository
NL = "\n"
hotel = ("design" + NL + ";alts = hotel1*, hotel2*" + NL + ";rows = 18" + NL + ";eff = (mnl,d)" + NL
         + ";cond:" + NL + "if(hotel1.purpose = 0, hotel2.purpose = 0), if(hotel1.purpose = 1, hotel2.purpose = 1)" + NL
         + ";model:" + NL + "U(hotel1) = b1[-0.02] * price[120,180,240] ? price" + NL
         + " + b2.dummy[0.4|0.7] * stars[3,5,1] + b3.dummy[0.3|0.8] * meals[1,2,0] + b4.dummy[0.3] * pool[1,0]" + NL
         + " + b5 * price * purpose[1,0]" + NL + "/" + NL
         + "U(hotel2) = b1 * price + b2.dummy * stars + b3.dummy * meals + b4.dummy * pool + b5 * price * purpose" + NL + "$")
add("selftest_hotel", "dce_selftest.m, ng: comment after ?, dummy coding with the base last, two ;cond rules, starred alternatives", hotel)
ng2 = ("Design ;alts(M1) = a, b, sq ;alts(M2) = a, b, sq ;rows = 24 ;block = 2, minmax ;bdraws = sobol(300) ;rep = 250"
       " ;eff = 2*M1(mnl,d,median) + 0.5*M2(rppanel,d) ;cond: if(a.x = [1,2], a.cost <> 10)"
       " ;model(M1): U(a) = c1.dummy[(n,0.2,0.1)|(u,0.1,0.5)] * x[2,1,0](8,8,8) + c2[(n,-0.03,0.01)] * cost[10,20,30](6-10,6-10,6-10) /"
       " U(b) = c1.dummy * x + c2 * cost / U(sq) = c0[0.5]"
       " ;model(M2): U(a) = c1.dummy[n,0.2,0.3|n,0.4,0.3] * x[2,1,0] + c2[u,-0.05,-0.01] * cost[10,20,30] /"
       " U(b) = c1.dummy * x + c2 * cost / U(sq) = c0[n,0.5,(u,0.5,1.5)] $")
add("selftest_composite", "dce_selftest.m, ng2: two models, weights, median, Bayesian and random priors, frequencies, ;block options, ;bdraws, ;rep, a set in ;cond", ng2)
add("selftest_composite_mnl_d", "dce_selftest.m, ng2 with M1(mnl,d): Bayesian priors without mean or median", ng2.replace("M1(mnl,d,median)", "M1(mnl,d)"))
add("selftest_nested", "dce_selftest.m, s6: an attribute nested by ;cond",
    "design ;alts = a, b ;rows = 12 ;cond: if(a.x = 1, a.z = [0,1]) ;model: U(a) = b1 * x[0,1] + b2 * z[0,1,2] / U(b) = b1 * x + b2 * z $")
add("selftest_tied_constant", "dce_selftest.m, s7: attributes tied by ;cond, the other alternative has a constant only",
    "design ;alts = a, b ;rows = 18 ;eff = (mnl,d) ;cond: if(a.x = 1, a.z = 1), if(a.x = 2, a.z < 3) "
    ";model: U(a) = b1[0.1] * x[1,2,3] + b2[0.1] * z[1,2,3] / U(b) = b0[0.5] $")
add("selftest_tied_generic", "dce_selftest.m, s8: attributes tied by ;cond in one alternative of two",
    "design ;alts = a, b ;rows = 18 ;eff = (mnl,d) ;cond: if(a.x = 1, a.z = 1), if(a.x = 2, a.z < 3) "
    ";model: U(a) = b1[0.1] * x[1,2,3] + b2[0.1] * z[1,2,3] / U(b) = b1 * x + b2 * z $")
add("selftest_orth_ood", "dce_selftest.m: ;orth = ood is refused",
    "design ;alts = a, b ;rows = 8 ;orth = ood ;model: U(a) = b1 * x[0,1] / U(b) = b1 * x $")
add("selftest_ecpanel", "dce_selftest.m: model type ecpanel is refused",
    "design ;alts = a, b ;rows = 8 ;eff = (ecpanel,d) ;model: U(a) = b1 * x[0,1] / U(b) = b1 * x $")
add("selftest_ec_prior", "dce_selftest.m: an error component is refused",
    "design ;alts = a, b ;rows = 8 ;eff = (mnl,d) ;model: U(a) = b1[0.1] * x[0,1] + s1[ec,0.5] / U(b) = b1 * x $")
add("selftest_fact_all", "dce_selftest.m, sF: ;fact with ;rows = all",
    "design ;alts = a, b ;rows = all ;fact ;model: U(a) = b1 * x[0,1] + b2 * z[0,1,2] / U(b) = b1 * x + b2 * z $")
add("selftest_orth_seq", "dce_selftest.m, sO: ;orth = seq",
    "design ;alts = a, b ;rows = 18 ;orth = seq ;model: U(a) = b1 * x[0,1] + b2 * z[0,1,2] / U(b) = b1 * x + b2 * z $")
add("selftest_range_mfederov", "dce_selftest.m: the range x[0:1:0.1] with ;alg = mfederov and a constraint on one of its levels",
    "design ;alts = a, b ;rows = 11 ;alg = mfederov ;reject: a.x = 0.3 ;model: U(a) = b1[0.4] * x[0:1:0.1] / U(b) = b1 * x $")
add("selftest_and_or", "dce_selftest.m: and / or from left to right, a set after a sum",
    "design ;alts = a, b ;rows = 12 ;alg = mfederov ;reject: a.x = 1 or a.x = 2 and a.c > 10, a.x + b.x = [3,4], "
    "a.x = 0 and b.x = 0 or a.c <> [20,30] and b.c = 10 or b.c = 30 ;model: U(a) = b1[0.3] * x[0,1,2] + b2[-0.05] * c[10,20,30] / U(b) = b1 * x + b2 * c $")
add("selftest_random_in_mnl", "dce_selftest.m: random priors in a script for an mnl design",
    "design ;alts = a, b ;rows = 12 ;eff = (mnl,d) ;model: U(a) = b1[n,0.4,0.3] * x[0,1,2] / U(b) = b1 * x $")
add("selftest_two_priors", "dce_selftest.m: a parameter with two priors keeps the first",
    "design ;alts = a, b ;rows = 12 ;eff = (mnl,d) ;model: U(a) = b1[0.6] * x[0,1,2] + b2[-0.5] * c[1,2,3] / U(b) = b1[ 0.6 ] * x + b2[-0.05] * c $")
ng3 = "design ;alts = a, b, c ;rows = 12 ;model: U(a) = b1 * x[0,1] + b2 * s[1,2] * x / U(b) = b1 * x + b2 * s[s] * x / U(c) = b1 * x + b2 * s[s] * x $"
add("selftest_scenario_copy", "dce_selftest.m, ng3: x[x] in every later alternative is a scenario variable", ng3)
add("selftest_scenario_plain", "dce_selftest.m: an alternative that uses the scenario variable without the copy is refused",
    ng3.replace("s[s] * x $", "s * x $"))
add("selftest_prior_decimal_comma", "dce_selftest.m: a prior with a decimal comma passes the translator as text and fails in the compiler",
    "design ;alts = a, b ;rows = 12 ;model: U(a) = b1[0,5] * x[0,1,2] / U(b) = b1 * x $")
add("selftest_weight_decimal_comma", "dce_selftest.m: a weight with a decimal comma is refused",
    "design ;alts = a, b ;rows = 12 ;eff = 0,5*m(mnl,d) ;model(m): U(a) = b1[0.5] * x[0,1,2] / U(b) = b1 * x $")
add("example_4", "examples/example_4_ngene.m",
    "design" + NL + ";alts = hotel1*, hotel2*" + NL + ";rows = 18" + NL + ";block = 3" + NL + ";eff = (mnl,d)" + NL + ";model:" + NL
    + "U(hotel1) = b1[-0.02] * price[120,180,240] + b2.dummy[0.4|0.7] * stars[3,5,1]" + NL
    + "          + b3.dummy[0.3|0.8] * meals[1,2,0] + b4.dummy[0.3] * pool[1,0] /" + NL
    + "U(hotel2) = b1 * price + b2.dummy * stars + b3.dummy * meals + b4.dummy * pool" + NL + "$")
with open(os.path.join(ROOT, "tests", "ai_tasks", "tasks.json"), encoding="utf-8") as f:
    for t in json.load(f):
        if t.get("ngene"):
            add("task_" + t["id"], "tests/ai_tasks/tasks.json, the script of task " + t["id"], t["ngene"])

# ================================================================== cleaning of the text
add("clean_comment_lines", "lines that begin with // are comments, also indented ones and one with a semicolon",
    "// transport study, second wave\n   // another comment line\ndesign\n// between the properties\n;alts = bus, tram\n;rows = 12\n"
    "  // indented ; with a semicolon and a $ sign\n;eff = (mnl,d)\n;model:\nU(bus) = b_fare[-0.05] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] /\n"
    "// inside the model\nU(tram) = b_fare * fare + b_wait * wait\n$")
add("clean_slashes_after_text", "// after other text on a line is no comment", "design\n;alts = bus, tram\n;rows = 12 // twelve tasks\n;model: " + M2 + "\n$")
add("clean_question_marks", "from ? to the end of the line is a comment, whatever it holds",
    "design ? first line\n;alts = bus, tram ? two modes ; not a property\n;rows = 12 ? $ no end here\n;eff = (mnl,d)\n;model:\n"
    "U(bus) = b_fare[-0.05] * fare[10,20,30] ? the fare in zloty\n + b_wait[-0.1] * wait[5,10] /\nU(tram) = b_fare * fare + b_wait * wait ? same\n$")
add("clean_text_after_dollar", "everything from the first $ on is dropped", base() + " ;rows = 99 ;nonsense $ more")
add("clean_no_dollar", "a script without the closing $", base(tail=""))
add("clean_no_design", "a script without the word design", base()[len("design "):])
add("clean_design_upper", "DESIGN in capitals, on a line of its own", "DESIGN\n" + base()[len("design "):])
add("clean_designs", "the word design is cut also from 'designs': the rest is an unknown property", "designs " + base()[len("design "):])
add("clean_crlf_bom", "Windows line ends and a byte order mark in the text",
    "\ufeffdesign\r\n;alts = bus, tram\r\n;rows = 12\r\n;eff = (mnl,d)\r\n;model:\r\nU(bus) = b_fare[-0.05] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] /\r\n"
    "U(tram) = b_fare * fare + b_wait * wait\r\n$\r\n")
add("clean_tabs_blank_lines", "tabs and blank lines everywhere",
    "\n\n\tdesign\n\n;alts\t=\tbus ,\ttram\n\n\n;rows\t= 12\n;eff = ( mnl , d )\n;model :\n\tU( bus )\t= b_fare [ -0.05 ] * fare [ 10 , 20 , 30 ]\n\n\t+ b_wait[-0.1]\t*\twait[5,10]\n/\n"
    "\tU(tram) = b_fare*fare+b_wait*wait\n\n$\n\n")
add("clean_empty", "an empty text", "")
add("clean_only_comment", "nothing but a comment", "// nothing here")
add("clean_only_design", "nothing but the word design", "design")
add("clean_dollar_first", "a $ before everything", "$ " + base())
add("clean_double_semicolons", "empty properties between semicolons are skipped",
    "design ;;alts = bus, tram ; ;rows = 12 ;;;eff = (mnl,d) ; ;model: " + M2 + " ; $")

add("clean_no_break_space", "a no-break space is no white space for strtrim: it stays in the name of the alternative",
    "design ;alts = bus,\u00a0tram ;rows = 12 ;model: " + M2 + " $")
add("clean_no_break_space_model", "inside ;model a no-break space counts as white space",
    "design ;alts = bus, tram ;rows = 12 ;model: U\u00a0(bus)\u00a0= b_fare[-0.05]\u00a0*\u00a0fare[10,20,30] /\u00a0U(tram) = b_fare * fare $")

# ================================================================== properties
add("prop_bad_start", "a property that does not start with a letter", "design ;alts = bus, tram ;12rows = 12 ;model: " + M2 + " $")
add("prop_bad_start_long", "the message quotes the first 30 characters of such a property",
    "design ;alts = bus, tram ;= this property has no name and is rather long ;model: " + M2 + " $")
add("prop_fisher", ";fisher is not supported", base(";fisher(fish1) = design1(bus[0.5], tram[0.5]) "))
add("prop_unsupported_three", "unsupported properties are listed in alphabetical order", base(";gfim ;foldover ;fisher = x "))
add("prop_ignored", "properties that are ignored, with one note",
    base(";store = 5 ;prec = 4 ;bseed = 11 ;rseed = 12 ;trimdist = 0.01 ;wtp = w1(b_wait/b_fare) ;eval = earlier.ngd ;formatTitle = 'Wave 2' ;format = wide "))
add("prop_ignored_one", "one ignored property", base(";rseed = 7 "))
add("prop_unknown", "unknown properties are listed in alphabetical order", base(";zeta = 1 ;abc ;store = 3 "))
add("prop_unknown_and_unsupported", "unsupported properties are reported before unknown ones", base(";zeta = 1 ;gfim "))
add("prop_colons", "a colon or an equals sign after the name of a property",
    "design ;alts: bus, tram ;rows: 12 ;eff: (mnl,d) ;model = " + M2 + " $")
add("prop_no_separator", "neither a colon nor an equals sign", "design ;alts bus, tram ;rows 12 ;eff (mnl,d) ;model: " + M2 + " $")
add("prop_upper", "names of properties without regard to case", "design ;ALTS = bus, tram ;Rows = 12 ;EFF = (MNL, D) ;Model: " + M2 + " $")
add("prop_name_digits", "a name ends at the first character that is no letter", "design ;alts = bus, tram ;rows2 = 12 ;model: " + M2 + " $")
add("prop_label_unbalanced", "a label whose bracket never closes takes the rest of the property", "design ;alts = bus, tram ;rows = 12 ;model(M1: " + M2 + " $")
add("prop_bracket_after_name", "a bracket directly after the name of a property is taken for a label",
    "design ;alts = bus, tram ;rows = 12 ;model: " + M3 + " ;reject (bus.fare = 10 or bus.fare = 20) and tram.wait = 5 $")
add("prop_missing_alts", ";alts is missing", "design ;rows = 12 ;eff = (mnl,d) ;model: " + M2 + " $")
add("prop_missing_rows", ";rows is missing", "design ;alts = bus, tram ;eff = (mnl,d) ;model: " + M2 + " $")
add("prop_missing_model", ";model is missing", "design ;alts = bus, tram ;rows = 12 ;eff = (mnl,d) $")
add("prop_first_wins", "of two ;rows, ;block and ;eff the first is read",
    "design ;alts = bus, tram ;rows = 12 ;rows = 24 ;block = 2 ;block = 3 ;eff = (mnl,d) ;eff = (mnl,a) ;model: " + M2 + " $")
add("prop_con_fact_values", ";con and ;fact count by their presence, whatever follows them", "design ;alts = bus, tram, none ;rows = 12 ;con = no ;model: " + MN + " $")

# ================================================================== ;alts
add("alts_grouped", "grouped alternatives (Ngene Online)", base(alts="(bus, tram), none", model=MN))
add("alts_repeat", "an alternative listed twice (in other letters) is dropped with a note", base(alts="bus, tram, BUS*, tram"))
add("alts_star_spacing", "a star after white space, three alternatives, one without star", base(alts="bus *, tram*, none", model=MN))
add("alts_star_one", "one starred alternative", base(alts="bus*, tram"))
add("alts_star_inside", "stars are removed wherever they stand", base(alts="b*us, tram**"))
add("alts_models_same", "one ;alts per model with the same alternatives",
    "design ;alts(M1) = bus, tram ;alts(M2) = bus, tram ;rows = 12 ;eff = M1(mnl,d) + M2(mnl,d) ;model(M1): " + M2 + " ;model(M2): " + M3 + " $")
add("alts_models_differ", "the models list different alternatives",
    "design ;alts(M1) = bus, tram ;alts(M2) = bus, tram, none ;rows = 12 ;eff = M1(mnl,d) + M2(mnl,d) ;model(M1): " + M2 + " ;model(M2): " + MN + " $")
add("alts_models_case", "the lists of alternatives are compared with regard to case",
    "design ;alts(M1) = bus, tram ;alts(M2) = Bus, tram ;rows = 12 ;eff = M1(mnl,d) + M2(mnl,d) ;model(M1): " + M2 + " ;model(M2): " + M3 + " $")
add("alts_models_order", "the same alternatives in another order; the first list gives the order",
    "design ;alts(M1) = tram, bus ;alts(M2) = bus, tram ;rows = 12 ;eff = M1(mnl,d) + M2(mnl,d) ;model(M1): " + M2 + " ;model(M2): " + M3 + " $")
add("alts_models_star_union", "stars are collected over all ;alts",
    "design ;alts(M1) = bus, tram* ;alts(M2) = bus*, tram ;rows = 12 ;eff = M1(mnl,d) + M2(mnl,d) ;model(M1): " + M2 + " ;model(M2): " + M3 + " $")
add("alts_empty_value", ";alts without a value", "design ;alts ;rows = 12 ;model: " + M2 + " $")
add("alts_empty_name", "an empty name between two commas with a blank", base(alts="bus, , tram"))
add("alts_double_comma", "two commas in a row count as one", base(alts="bus,,tram"))
add("alts_trailing_comma", "a comma at the end leaves an empty name", base(alts="bus, tram,"))
add("alts_one", "one alternative only", "design ;alts = bus ;rows = 12 ;model: U(bus) = b_fare[-0.05] * fare[10,20,30] $")
add("alts_digits", "alternatives named by numbers",
    "design ;alts = 1, 2 ;rows = 12 ;model: U(1) = b_fare[-0.05] * fare[10,20,30] / U(2) = b_fare * fare $")

add("alts_space_in_name", "a name of an alternative with a blank",
    "design ;alts = city bus, tram ;rows = 12 ;model: U(city bus) = b_fare[-0.05] * fare[10,20,30] / U(tram) = b_fare * fare $")

# ================================================================== ;rows, ;fact, ;orth, ;block
add("rows_text", ";rows that is no number", base(rows="many"))
add("rows_empty", ";rows without a value", "design ;alts = bus, tram ;rows ;model: " + M2 + " $")
add("rows_decimal", ";rows with a fraction", base(rows="12.5"))
add("rows_exponent", ";rows written with an exponent", base(rows="1.2e1"))
add("rows_comma", "a comma inside the number is skipped", base(rows="1,2"))
add("rows_inf", ";rows = inf", base(rows="inf"))
add("rows_signed", ";rows with a plus sign and blanks", base(rows="  +24  "))
add("fact_all_upper", ";fact with ;rows = ALL", base(";fact ", rows="ALL", eff=""))
add("rand_all", ";rand alone also means a full factorial", base(";rand ", rows="all", eff=""))
add("fact_rows_number", ";fact with a number of rows: a random fraction", base(";fact ", rows="8", eff=""))
add("fact_rows_fraction", ";fact with a number of rows that is not whole", base(";fact ", rows="4.5", eff=""))
add("fact_rows_text", ";fact with rows that are neither a number nor all", base(";fact ", rows="some", eff=""))
add("fact_rows_empty", ";fact with ;rows without a value", "design ;alts = bus, tram ;rows ;fact ;model: " + M2 + " $")
add("fact_with_eff", ";fact together with ;eff and ;block", base(";fact ;block = 2 ", rows="all"))
add("orth_empty", ";orth without a value", base(";orth ", eff=""))
add("orth_sim", ";orth = sim", base(";orth = sim ", eff=""))
add("orth_seq2", ";orth = seq2", base(";orth = seq2 ", eff="", rows="36"))
add("orth_upper", ";orth = SIM", base(";orth = SIM ", eff=""))
add("orth_and_fact", ";orth after ;fact: the orthogonal design wins", base(";fact ;orth = seq ", rows="all", eff=""))
add("orth_par", ";orth with a value that is not supported", base(";orth = par ", eff=""))
add("block_three", ";block = 3", base(";block = 3 "))
add("block_one", ";block = 1 is no blocking", base(";block = 1 "))
add("block_options", "options after the number of blocks", base(";block = 2, minsum, noimprov(20 secs) "))
add("block_text", ";block without a number", base(";block = minsum "))
add("block_decimal", ";block with a fraction", base(";block = 2.5 "))
add("block_empty", ";block without a value", base(";block "))
add("block_number_text", "text directly after the number", base(";block = 4blocks "))
add("block_exponent", "a number with an exponent", base(";block = 0.2e1 "))
add("block_inf", ";block = inf", base(";block = inf "))
add("block_nan", ";block = NaN", base(";block = NaN "))
add("fact_rows_inf", ";fact with ;rows = inf", base(";fact ", rows="inf", eff=""))

# ================================================================== ;eff
add("eff_none", "no ;eff: one multinomial logit, D-error", base(eff=""))
add("eff_a", "A-error", base(eff=";eff = (mnl,a) "))
add("eff_mean", "statistic mean without Bayesian priors", base(eff=";eff = (mnl,d,mean) "))
add("eff_median", "statistic median without Bayesian priors", base(eff=";eff = (mnl,d,median) "))
add("eff_fixed", "statistic fixed written out", base(eff=";eff = (mnl,d,fixed) "))
add("eff_rum", "decision rule rum", base(eff=";eff = (mnl,d,fixed,rum) "))
add("eff_rrm", "another decision rule", base(eff=";eff = (mnl,d,fixed,rrm) "))
add("eff_upper", "arguments of ;eff without regard to case", base(eff=";eff = (MNL, D, Mean, RUM) "))
add("eff_type_only", "the type alone: D-error", base(eff=";eff = (mnl) "))
add("eff_no_paren", ";eff without brackets", base(eff=";eff = mnl "))
add("eff_no_close", ";eff whose bracket does not close takes the rest of the script", base(eff=";eff = (mnl,d "))
add("eff_empty", ";eff without a value", base(eff=";eff = "))
add("eff_imbalance", "an imbalance term", base(eff=";eff = (mnl,d) + 0.1*(imbalance) "))
add("eff_type_nl", "a model type that is not supported", base(eff=";eff = (nl,d) "))
add("eff_measure_b", "a measure that is not supported", base(eff=";eff = (mnl,b) "))
add("eff_measure_empty", "an empty measure", base(eff=";eff = (mnl, ) "))
add("eff_stat_mode", "a statistic that is not supported", base(eff=";eff = (mnl,d,mode) "))
add("eff_double_comma", "two commas in a row count as one", base(eff=";eff = (mnl,,d) "))
add("eff_spaces", "blanks inside a term", "design ;alts = bus, tram ;rows = 12 ;eff =   2 * M1 ( mnl , d )  ;model(M1): " + M2 + " $")
add("eff_weight_only", "a weight without a model name", base(eff=";eff = 3*(mnl,d) "))
add("eff_weight_text", "a weight that is no number", "design ;alts = bus, tram ;rows = 12 ;eff = x*M1(mnl,d) ;model(M1): " + M2 + " $")
add("eff_weight_exponent", "a weight with a signed exponent is cut at the plus sign", "design ;alts = bus, tram ;rows = 12 ;eff = 1e+2*M1(mnl,d) ;model(M1): " + M2 + " $")
add("eff_named", "a named term and its ;model block", "design ;alts = bus, tram ;rows = 12 ;eff = M1(mnl,d) ;model(M1): " + M2 + " $")
add("eff_named_case", "names of models without regard to case; the spelling of ;eff is kept", "design ;alts = bus, tram ;rows = 12 ;eff = wave1(mnl,d) ;model(Wave1): " + M2 + " $")
add("eff_unnamed_labelled", "a term without a name takes the only ;model block, whatever its label", "design ;alts = bus, tram ;rows = 12 ;eff = (mnl,d) ;model(M1): " + M2 + " $")
add("eff_no_match", "a term whose name no ;model block has", "design ;alts = bus, tram ;rows = 12 ;eff = M2(mnl,d) ;model(M1): " + M2 + " $")
add("eff_second_no_match", "the second term has no ;model block",
    "design ;alts = bus, tram ;rows = 12 ;eff = M1(mnl,d) + M9(mnl,d) ;model(M1): " + M2 + " ;model(M2): " + M3 + " $")
add("eff_two_unlabelled", "two ;model blocks without a label", "design ;alts = bus, tram ;rows = 12 ;eff = (mnl,d) ;model: " + M2 + " ;model: " + M3 + " $")
add("eff_unnamed_two_labelled", "a term without a name and two labelled ;model blocks",
    "design ;alts = bus, tram ;rows = 12 ;eff = (mnl,d) ;model(M1): " + M2 + " ;model(M2): " + M3 + " $")
add("noeff_two_models", "no ;eff and two ;model blocks: the first is used, with a note",
    "design ;alts = bus, tram ;rows = 12 ;model(first): " + M2 + " ;model(second): " + M3 + " $")
add("eff_mix", "D-error and A-error in one ;eff",
    "design ;alts = bus, tram ;rows = 12 ;eff = M1(mnl,d) + M2(mnl,a) ;model(M1): " + M2 + " ;model(M2): " + M3 + " $")
add("eff_two_a", "two models, A-error",
    "design ;alts = bus, tram ;rows = 12 ;eff = M1(mnl,a) + M2(mnl,a) ;model(M1): " + M2 + " ;model(M2): " + M3 + " $")
add("eff_three_models", "three weighted models",
    "design ;alts = bus, tram ;rows = 12 ;eff = M1(mnl,d) + 2*M2(mnl,d) + 0.25*M3(mnl,d,mean) ;model(M1): " + M2 + " ;model(M2): " + M3
    + " ;model(M3): U(bus) = b_fare[(n,-0.05,0.01)] * fare[10,20,30] + b_wait[(u,-0.2,-0.05)] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait $")
add("eff_block_twice", "one ;model block used by two terms, as mnl and as rppanel",
    "design ;alts = bus, tram ;rows = 12 ;block = 2 ;eff = M1(mnl,d) + M1(rppanel,d) "
    ";model(M1): U(bus) = b_fare[n,-0.05,0.02] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait $")

add("eff_two_unnamed", "two terms without a name use the one unlabelled ;model block",
    "design ;alts = bus, tram ;rows = 12 ;block = 2 ;eff = (mnl,d) + (rppanel,d) "
    ";model: U(bus) = b_fare[n,-0.05,0.02] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait $")
add("eff_weight_inf", "a weight written inf",
    "design ;alts = bus, tram ;rows = 12 ;eff = inf*M1(mnl,d) + 0.5*M2(mnl,d) ;model(M1): " + M2 + " ;model(M2): " + M3 + " $")

# ================================================================== ;model: utility functions and parameters
add("model_alt_specific", "alternative-specific parameters",
    model("U(bus) = b_fb[-0.05] * fare[10,20,30] + b_wb[-0.1] * wait[5,10] / U(tram) = b_ft[-0.04] * fare + b_wt[-0.08] * wait"))
add("model_constants_con", "constants with ;con: no note about them", base(";con ", model=MN, alts="bus, tram, none"))
add("model_constants_no_con", "constants without ;con, one with a prior and one without",
    model("U(bus) = asc_bus + b_fare[-0.05] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] / U(tram) = asc_tram[0.15] + b_fare * fare + b_wait * wait",
          alts="bus, tram, none"))
add("model_alt_without_utility", "an alternative without a utility function", base(alts="bus, tram, none"))
add("model_u_lower", "u and the alternative without regard to case; the spelling of ;alts is kept",
    model("u(BUS) = b_fare[-0.05] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] / u ( Tram ) = b_fare * fare + b_wait * wait"))
add("model_alt_unknown", "a utility function for an alternative that ;alts does not list",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] / U(car) = b_fare * fare"))
add("model_bad_utility", "a utility function that does not start with U(alt) =; the message quotes 40 characters",
    model("V(bus) = b_fare[-0.05] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] / U(tram) = b_fare * fare"))
add("model_no_equals", "U(alt) without the equals sign", model("U(bus) b_fare[-0.05] * fare[10,20,30] / U(tram) = b_fare * fare"))
add("model_empty_utility", "a utility function with nothing after the equals sign", model("U(bus) = / U(tram) = b_fare[-0.05] * fare[10,20,30]"))
add("model_trailing_slash", "a slash after the last utility function", model(M2 + " / "))
add("model_same_alt_twice", "two utility functions for one alternative: the second replaces the text, both fill the tables",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] / U(bus) = b_wait[-0.1] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait"))
add("model_param_case", "names of parameters without regard to case: the first spelling is kept",
    model("U(bus) = B_Fare[-0.05] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] / U(tram) = b_fare * fare + B_WAIT * wait"))
add("model_param_dot", "a parameter with a dot that is no coding", model("U(bus) = b.fare[-0.05] * fare[10,20,30] / U(tram) = b.fare * fare"))
add("model_param_minus", "a minus sign in a parameter", model("U(bus) = b-fare * fare[10,20,30] / U(tram) = b-fare * fare"))
add("model_param_underscore", "a parameter that starts with an underscore", model("U(bus) = _b[0.1] * fare[10,20,30] / U(tram) = _b * fare"))
add("model_param_digit", "a parameter that starts with a digit", model("U(bus) = 1b[0.1] * fare[10,20,30] / U(tram) = 1b * fare"))
add("model_param_keyword", "a parameter named like a MATLAB keyword", model("U(bus) = end[0.1] * fare[10,20,30] / U(tram) = end * fare"))
add("model_param_text_after_prior", "text after the closing bracket of a prior", model("U(bus) = b_fare[-0.05]x * fare[10,20,30] / U(tram) = b_fare * fare"))
add("model_param_unclosed", "a prior whose bracket closes only at the end of the term",
    "design ;alts = bus, tram ;rows = 12 ;model: U(tram) = b_wait[-0.1] * wait[5,10] / U(bus) = b_fare[-0.05 * fare[10,20,30] $")
add("model_interaction", "an interaction of two attributes",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] + b_fw[0.002] * fare * wait / U(tram) = b_fare * fare + b_wait * wait + b_fw * fare * wait"))
add("model_quadratic", "a quadratic term", model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_f2[0.001] * fare * fare / U(tram) = b_fare * fare + b_f2 * fare * fare"))
add("model_three_way", "an interaction of three attributes, levels given inside it",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_x[0.001] * fare * wait[5,10] * seats[0,1,2] / U(tram) = b_fare * fare + b_x * fare * wait * seats"))
add("model_no_priors", "no prior at all", model("U(bus) = b_fare * fare[10,20,30] + b_wait * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait"))
add("model_empty_block", ";model without a utility function", "design ;alts = bus, tram ;rows = 12 ;model: $")
add("model_only_constant", "a model with a constant only", model("U(bus) = asc_bus[0.1]"))
add("model_signed_prior", "a plus sign inside a prior does not split the term", model("U(bus) = b_fare[+0.05] * fare[10,20,30] / U(tram) = b_fare * fare"))
add("model_minus_between_terms", "a minus sign between terms is not understood",
    model("U(bus) = b_fare[0.05] * fare[10,20,30] - b_wait[0.1] * wait[5,10] / U(tram) = b_fare * fare"))
add("model_label_spaces", "a label with blanks around it",
    "design ;alts = bus, tram ;rows = 12 ;eff = M1(mnl,d) ;model ( M1 ) : " + M2 + " $")

add("model_param_non_ascii", "a parameter with a letter outside a to z",
    model("U(bus) = b_op\u0142ata[-0.05] * fare[10,20,30] / U(tram) = b_op\u0142ata * fare"))

# ================================================================== dummy and effects coding
SEAT_T = " / U(tram) = b_fare * fare + b_seat * seats"
add("coding_dummy", "dummy coding, the suffix before the prior: the base is the last level",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_seat.dummy[0.2|0.4] * seats[2,1,0] / U(tram) = b_fare * fare + b_seat.dummy * seats"))
add("coding_suffix_after_prior", "the suffix after the prior",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_seat[0.2|0.4].dummy * seats[2,1,0]" + SEAT_T))
add("coding_effects", "effects coding",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_seat.effects[0.2|0.4] * seats[2,1,0]" + SEAT_T))
add("coding_short", "the short suffixes .d and .e",
    model("U(bus) = b_seat.d[0.2|0.4] * seats[2,1,0] + b_wifi.e[0.1] * wifi[1,0] / U(tram) = b_seat.d * seats + b_wifi.e * wifi"))
add("coding_upper", "suffixes without regard to case",
    model("U(bus) = b_seat.DUMMY[0.2|0.4] * seats[2,1,0] + b_wifi[0.1].Effects * wifi[1,0] / U(tram) = b_seat.Dummy * seats + b_wifi.E * wifi"))
add("coding_inherited", "a later use without the suffix inherits the coding",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_seat.dummy[0.2|0.4] * seats[2,1,0]" + SEAT_T))
add("coding_late_suffix", "the suffix only where the parameter appears for the second time",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_seat[0.2|0.4] * seats[2,1,0] / U(tram) = b_fare * fare + b_seat.dummy * seats"))
add("coding_two_codings", "two codings for one parameter",
    model("U(bus) = b_seat.dummy[0.2|0.4] * seats[2,1,0] / U(tram) = b_seat.effects * seats"))
add("coding_interaction", "a coded parameter with two attributes: the first is coded",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_sw.dummy[0.1|0.2] * seats[2,1,0] * wifi[1,0] / U(tram) = b_fare * fare + b_sw.dummy * seats * wifi"))
add("coding_second_attribute", "the coded attribute is the first of the term, here the one whose levels come later",
    model("U(bus) = b_ws.dummy[0.1] * wifi * seats[2,1,0] + b_fare[-0.05] * fare[10,20,30] / U(tram) = b_ws.dummy * wifi[1,0] * seats + b_fare * fare"))
add("coding_other_order", "another alternative lists the levels in another order: the base is the last level of the first list",
    model("U(bus) = b_seat.dummy[0.2|0.4] * seats[2,1,0] / U(tram) = b_seat.dummy * seats[0,1,2]"))
add("coding_single_level", "a coded attribute whose lists all have one level gets no base",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_q.dummy[0.3] * quiet[1] / U(tram) = b_fare * fare + b_q.dummy * quiet[0]"))
add("coding_four_levels", "effects coding of four levels given as a range",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_z.effects[0.1|0.2|0.3] * zone[1:4:1] / U(tram) = b_fare * fare + b_z.effects * zone"))

# ================================================================== priors
add("prior_numbers", "number formats of fixed priors",
    model("U(bus) = b1[.5] * fare[10,20,30] + b2[-1e-2] * wait[5,10] + b3[+0.25] * seats[0,1,2] + b4[5.] * wifi[0,1] / U(tram) = b1 * fare + b2 * wait + b3 * seats + b4 * wifi"))
add("prior_bayes_normal", "Bayesian normal priors, ;eff without mean or median",
    model("U(bus) = b_fare[(n,-0.05,0.01)] * fare[10,20,30] + b_wait[(n,-0.1,0.03)] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait"))
add("prior_bayes_uniform", "Bayesian uniform priors next to a fixed one",
    model("U(bus) = b_fare[(u,-0.08,-0.02)] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait"))
add("prior_bayes_mean", "Bayesian priors with ;eff = (mnl,d,mean)",
    model("U(bus) = b_fare[(n,-0.05,0.01)] * fare[10,20,30] + b_wait[(u,-0.2,-0.05)] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait", eff=";eff = (mnl,d,mean) "))
add("prior_bayes_median", "Bayesian priors with ;eff = (mnl,d,median) and ;bdraws",
    model("U(bus) = b_fare[(n,-0.05,0.01)] * fare[10,20,30] + b_wait[(u,-0.2,-0.05)] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait",
          eff=";eff = (mnl,d,median) ;bdraws = halton(200) "))
add("prior_bayes_dummy_mixed", "a Bayesian and a fixed prior for the two levels of a dummy coded attribute",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_seat.dummy[(n,0.2,0.1)|0.4] * seats[2,1,0]" + SEAT_T))
add("prior_bayes_spaces", "blanks inside a Bayesian prior are kept as written",
    model("U(bus) = b_fare[ ( n , -0.05 , 0.01 ) ] * fare[10,20,30] / U(tram) = b_fare * fare"))
add("prior_bayes_upper", "the letters n and u in capitals",
    model("U(bus) = b_fare[(N,-0.05,0.01)] * fare[10,20,30] + b_wait[(U,-0.2,-0.05)] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait"))
add("prior_bayes_constant", "a Bayesian prior of a constant", model(M2 + " / U(none) = asc_none[(n,0.2,0.1)]", alts="bus, tram, none"))
RP = ";eff = (rp,d) "
add("prior_rp_normal", "normal random parameters, cross-sectional mixed logit",
    model("U(bus) = b_fare[n,-0.05,0.02] * fare[10,20,30] + b_wait[n,-0.1,0.05] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait", eff=RP + ";rdraws = halton(300) "))
add("prior_rp_uniform", "a uniform random parameter: mean and half width",
    model("U(bus) = b_fare[u,-0.08,-0.02] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait", eff=RP))
add("prior_rp_uniform_thirds", "a uniform random parameter whose half width needs fifteen digits",
    model("U(bus) = b_fare[u,-0.1,0.9] * fare[10,20,30] + b_wait[u,0,0.7] * wait[5,10] + b_seat[u,0.1,0.4] * seats[0,1,2] / U(tram) = b_fare * fare + b_wait * wait + b_seat * seats", eff=RP))
add("prior_rp_upper", "the letters of random priors in capitals",
    model("U(bus) = b_fare[N,-0.05,0.02] * fare[10,20,30] + b_wait[U,-0.2,-0.05] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait", eff=RP))
add("prior_rp_bayes_mean", "a random parameter with a Bayesian mean",
    model("U(bus) = b_fare[n,(n,-0.05,0.01),0.02] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait", eff=RP))
add("prior_rp_bayes_spread", "a random parameter with a Bayesian spread, ;eff with mean",
    model("U(bus) = b_fare[n,-0.05,(u,0.01,0.03)] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait", eff=";eff = (rp,d,mean) "))
add("prior_rp_zero_spread_alone", "a spread of zero is a fixed parameter: the model has no random parameter left",
    model("U(bus) = b_fare[n,-0.05,0] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait", eff=RP))
add("prior_rp_zero_spread", "a spread of zero next to a random parameter",
    model("U(bus) = b_fare[n,-0.05,0.0] * fare[10,20,30] + b_wait[n,-0.1,0.05] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait", eff=RP))
add("prior_rp_dummy", "a random and a fixed level of a dummy coded attribute",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_seat.dummy[n,0.2,0.3|0.4] * seats[2,1,0]" + SEAT_T, eff=RP))
add("prior_rp_uniform_bayes", "a uniform random parameter with a Bayesian bound",
    model("U(bus) = b_fare[u,(n,-0.08,0.01),-0.02] * fare[10,20,30] / U(tram) = b_fare * fare", eff=RP))
add("prior_rp_one_part", "a random prior with one number", model("U(bus) = b_fare[n,-0.05] * fare[10,20,30] / U(tram) = b_fare * fare", eff=RP))
add("prior_rp_three_parts", "a random prior with three numbers", model("U(bus) = b_fare[n,-0.05,0.02,0.01] * fare[10,20,30] / U(tram) = b_fare * fare", eff=RP))
add("prior_rp_empty_spread", "a random prior with an empty spread", model("U(bus) = b_fare[n,-0.05,] * fare[10,20,30] / U(tram) = b_fare * fare", eff=RP))
add("prior_rp_none_random", "type rp without a random parameter", base(eff=RP))
add("prior_rppanel_blocks", "panel mixed logit with blocks, ;rep and ;rdraws",
    model("U(bus) = b_fare[n,-0.05,0.02] * fare[10,20,30] + b_wait[u,-0.2,-0.05] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait",
          eff=";eff = (rppanel,d) ;block = 2 ;rep = 20000 ;rdraws = sobol(150) "))
add("prior_rppanel_no_blocks", "panel mixed logit without blocks",
    model("U(bus) = b_fare[n,-0.05,0.02] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait", eff=";eff = (rppanel,d) "))
add("prior_rppanel_bayes", "panel mixed logit with Bayesian means, ;eff without mean or median",
    model("U(bus) = b_fare[n,(n,-0.05,0.01),0.02] * fare[10,20,30] + b_wait[(u,-0.2,-0.05)] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait",
          eff=";eff = (rppanel,d) ;block = 3 "))
add("prior_lognormal_text", "a lognormal prior is not read: the text goes to the compiler",
    model("U(bus) = b_fare[ln,-3,0.5] * fare[10,20,30] / U(tram) = b_fare * fare", eff=RP))
add("prior_triangular_text", "a triangular prior is not read either", model("U(bus) = b_fare[t,-0.05,0.02] * fare[10,20,30] / U(tram) = b_fare * fare", eff=RP))
add("prior_ec_upper", "an error component in capitals", model("U(bus) = b_fare[-0.05] * fare[10,20,30] + sig[EC,0.5] / U(tram) = b_fare * fare"))
add("prior_ec_alone", "the word ec alone", model("U(bus) = b_fare[-0.05] * fare[10,20,30] + sig[ec] / U(tram) = b_fare * fare"))
add("prior_ec_word", "a text that only starts with ec is no error component", model("U(bus) = b_fare[ecu] * fare[10,20,30] / U(tram) = b_fare * fare"))
add("prior_sign_plus", "a prior that is a plus sign", model("U(bus) = b_fare[+] * fare[10,20,30] / U(tram) = b_fare * fare"))
add("prior_sign_minus", "a minus sign for one level", model("U(bus) = b_seat.dummy[0.2|-] * seats[2,1,0] / U(tram) = b_seat * seats"))
add("prior_two_same", "the same prior written twice, with other blanks and letters: no note",
    model("U(bus) = b_fare[(n,-0.05,0.01)] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] / U(tram) = b_fare[ (N, -0.05, 0.01) ] * fare + b_wait[ -0.1 ] * wait"))
add("prior_two_three", "three different priors for one parameter: two notes",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] / U(tram) = b_fare[-0.06] * fare / U(none) = b_fare[-0.07] * fare", alts="bus, tram, none"))
add("prior_later", "the prior where the parameter appears for the second time",
    model("U(bus) = b_fare * fare[10,20,30] + b_wait * wait[5,10] / U(tram) = b_fare[-0.05] * fare + b_wait[-0.1] * wait"))
add("prior_constant_then_prior", "a constant without a prior, then with one: the zero is replaced",
    model("U(bus) = asc + b_fare[-0.05] * fare[10,20,30] / U(tram) = asc[0.3] + b_fare * fare", alts="bus, tram, none"))
add("prior_empty_brackets", "empty brackets are no prior", model("U(bus) = b_fare[] * fare[10,20,30] + asc[] / U(tram) = b_fare * fare"))
add("prior_blank_brackets", "brackets with a blank are an empty text", model("U(bus) = b_fare[ ] * fare[10,20,30] / U(tram) = b_fare * fare"))
add("prior_too_many", "three priors for two levels pass the translator", model("U(bus) = b_seat.dummy[0.1|0.2|0.3] * seats[2,1,0] / U(tram) = b_seat * seats"))
add("prior_bar_empty", "an empty entry after a bar", model("U(bus) = b_seat.dummy[0.1|] * seats[2,1,0] / U(tram) = b_seat * seats"))
add("prior_two_numbers", "two numbers with a comma are neither a number nor a distribution", model("U(bus) = b_fare[0.2,0.3] * fare[10,20,30] / U(tram) = b_fare * fare"))
add("prior_thousands", "a comma as a thousands separator is refused in the same way", model("U(bus) = b_fare[1,000] * fare[10,20,30] / U(tram) = b_fare * fare"))
add("prior_fraction_text", "a fraction is no number", model("U(bus) = b_fare[1/20] * fare[10,20,30] / U(tram) = b_fare * fare"))
add("prior_exponent_d", "an exponent written with d is no number", model("U(bus) = b_fare[1d-2] * fare[10,20,30] / U(tram) = b_fare * fare"))

add("prior_rp_uniform_reversed", "a uniform random parameter with its bounds in the other order",
    model("U(bus) = b_fare[u,-0.02,-0.08] * fare[10,20,30] / U(tram) = b_fare * fare", eff=RP))
add("prior_rp_uniform_inf", "uniform random parameters with infinite bounds",
    model("U(bus) = b_fare[u,-inf,inf] * fare[10,20,30] + b_wait[u,inf,inf] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait", eff=RP))

# ================================================================== attributes and their levels
add("attr_levels_formats", "decimal, negative and exponent levels",
    model("U(bus) = b_a[0.1] * delay[-1.5, 0, 2.5e1] + b_b[0.2] * share[.5,1.] / U(tram) = b_a * delay + b_b * share"))
add("attr_levels_signed", "levels with signs", model("U(bus) = b_s[0.4] * shift[+1,-1,0] / U(tram) = b_s * shift"))
add("attr_levels_double_comma", "two commas in a row count as one", model("U(bus) = b_fare[-0.05] * fare[10,,20,30] / U(tram) = b_fare * fare"))
add("attr_levels_trailing_comma", "a comma at the end of the levels", model("U(bus) = b_fare[-0.05] * fare[10,20,] / U(tram) = b_fare * fare"))
add("attr_levels_text", "a level that is no number", model("U(bus) = b_fare[-0.05] * fare[10,2o,30] / U(tram) = b_fare * fare"))
add("attr_levels_inf", "a level written inf is a number for MATLAB", model("U(bus) = b_fare[-0.05] * fare[10,20,Inf] / U(tram) = b_fare * fare"))
add("attr_levels_empty", "empty brackets after an attribute", model("U(bus) = b_fare[-0.05] * fare[] / U(tram) = b_fare * fare"))
add("attr_levels_repeated", "a level listed twice", model("U(bus) = b_fare[-0.05] * fare[10,20,20] / U(tram) = b_fare * fare"))
add("attr_range_quarters", "a range first:last:step", model("U(bus) = b_s[0.4] * share[0:1:0.25] + b_fare[-0.05] * fare[10:50:10] / U(tram) = b_s * share + b_fare * fare", rows="20"))
add("attr_range_down", "a range that goes down", model("U(bus) = b_r[0.1] * rank[5:1:-1] / U(tram) = b_r * rank", rows="10"))
add("attr_range_fifths", "a range whose levels are no exact binary numbers", model("U(bus) = b_s[0.4] * share[0.1:0.9:0.2] / U(tram) = b_s * share", rows="10"))
add("attr_range_negative", "a range across zero", model("U(bus) = b_s[0.4] * shift[-0.3:0.3:0.1] / U(tram) = b_s * shift", rows="14"))
add("attr_range_sevenths", "the range 0:0.7:0.1", model("U(bus) = b_s[0.4] * share[0:0.7:0.1] / U(tram) = b_s * share", rows="16"))
add("attr_range_not_reached", "a range whose step does not reach the last value", model("U(bus) = b_s[0.4] * share[0:1:0.3] / U(tram) = b_s * share"))
add("attr_range_thirds", "a range with a step of 0.05 from 0.05", model("U(bus) = b_s[0.4] * share[0.05:0.95:0.15] / U(tram) = b_s * share", rows="14"))
add("attr_range_small", "a range of thousandths", model("U(bus) = b_s[40] * rate[0.001:0.005:0.001] / U(tram) = b_s * rate", rows="10"))
add("attr_range_one_level", "a range with a step larger than its width has one level",
    model("U(bus) = b_s[0.4] * share[0:1:5] + b_fare[-0.05] * fare[10,20,30] / U(tram) = b_s * share + b_fare * fare"))
add("attr_range_double_colon", "two colons in a row count as one", model("U(bus) = b_s[0.4] * share[0::1:0.5] / U(tram) = b_s * share"))
add("attr_range_two_parts", "a range with two numbers", model("U(bus) = b_s[0.4] * share[0:1] / U(tram) = b_s * share"))
add("attr_range_four_parts", "a range with four numbers", model("U(bus) = b_s[0.4] * share[0:1:0.5:2] / U(tram) = b_s * share"))
add("attr_range_text", "a range with text", model("U(bus) = b_s[0.4] * share[0:max:0.5] / U(tram) = b_s * share"))
add("attr_range_empty", "a range that holds no value: the attribute has no levels", model("U(bus) = b_s[0.4] * share[1:0:1] / U(tram) = b_s * share"))
add("attr_range_zero_step", "a range with a step of zero", model("U(bus) = b_s[0.4] * share[0:1:0] + b_fare[-0.05] * fare[10,20,30] / U(tram) = b_s * share[0,1] + b_fare * fare"))
add("attr_range_overshoot", "ranges whose last value lies between two steps",
    model("U(bus) = b_s[0.4] * share[0:1:0.4] + b_t[0.2] * part[0:1:0.6] / U(tram) = b_s * share + b_t * part"))
add("attr_range_large", "a range of large numbers, where the slack of 1e-9 steps is lost in rounding",
    model("U(bus) = b_s[0.4] * big[1000000000.5:1000000002.5:1] / U(tram) = b_s * big"))
add("attr_range_inf", "a range without end", model("U(bus) = b_s[0.4] * share[0:inf:1] / U(tram) = b_s * share"))
add("attr_copy_other", "an attribute that copies another one", model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_wait[-0.1] * wait[fare] / U(tram) = b_fare * fare"))
add("attr_fcn", "an attribute function", model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_d[0.1] * double[fcn(fare * 2)] / U(tram) = b_fare * fare"))
add("attr_modifier_dummy", "an attribute modifier .dummy[level]", model("U(bus) = b_seat[0.2] * seats.dummy[1] / U(tram) = b_seat * seats"))
add("attr_modifier_ref", "an attribute modifier .ref", model("U(bus) = b_fare[-0.05] * fare.ref[10,20,30] / U(tram) = b_fare * fare"))
add("attr_round_brackets", "levels in round brackets", model("U(bus) = b_fare[-0.05] * fare(10,20,30) / U(tram) = b_fare * fare"))
add("attr_no_name", "levels without the name of an attribute", model("U(bus) = b_fare[-0.05] * [10,20,30] / U(tram) = b_fare * fare"))
add("attr_no_close", "levels whose bracket does not close take the rest of the block", model("U(bus) = b_fare[-0.05] * fare[10,20,30 / U(tram) = b_fare * fare"))
add("attr_name_digit", "an attribute that starts with a digit", model("U(bus) = b_fare[-0.05] * 2fare[10,20,30] / U(tram) = b_fare * 2fare"))
add("attr_name_underscore", "an attribute that starts with an underscore", model("U(bus) = b_fare[-0.05] * _fare[10,20,30] / U(tram) = b_fare * _fare"))
add("attr_name_non_ascii", "an attribute with a letter outside a to z",
    model("U(bus) = b_fare[-0.05] * op\u0142ata[10,20,30] / U(tram) = b_fare * op\u0142ata"))
add("attr_no_levels", "an attribute that never gets levels", model("U(bus) = b_fare[-0.05] * fare + b_wait[-0.1] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait"))
add("attr_case", "names of attributes without regard to case: the first spelling is kept",
    model("U(bus) = b_fare[-0.05] * Fare[10,20,30] + b_wait[-0.1] * wait[5,10] / U(tram) = b_fare * FARE + b_wait * Wait",
          eff=";eff = (mnl,d) ;reject: BUS.fare = 30 and tram.WAIT = 10 "))
add("attr_status_quo_own", "a status quo with attributes of its own that have one level",
    model(M2 + " / U(none) = asc_none[0.2] + b_fare * fare_sq[0] + b_wait * wait_sq[15]", alts="bus*, tram*, none"))
add("attr_status_quo_fixed", "a status quo that fixes the attributes of the others at one level",
    model(M2 + " / U(none) = b_fare * fare[0] + b_wait * wait[15]", alts="bus*, tram*, none"))
add("attr_status_quo_first", "the status quo comes first: the first list with several levels is the global one",
    model("U(none) = b_fare[-0.05] * fare[0] + b_wait[-0.1] * wait[15] / U(bus) = b_fare * fare[10,20,30] + b_wait * wait[5,10] / U(tram) = b_fare * fare[10,20,30] + b_wait * wait[5,10]",
          alts="none, bus, tram"))
add("attr_single_differ", "an attribute with one level per alternative, different values",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_c[0.2] * comfort[1] / U(tram) = b_fare * fare + b_c * comfort[2] / U(none) = b_c * comfort[1]", alts="bus, tram, none"))
add("attr_single_same", "an attribute with the same single level in two alternatives",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_c[0.2] * comfort[1] / U(tram) = b_fare * fare + b_c * comfort[1]"))
add("attr_alt_levels", "other levels in another alternative",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] / U(tram) = b_fare * fare[15,25,35] + b_wait * wait[5,10]"))
add("attr_alt_levels_subset", "a subset of the levels in another alternative, and a fixed one in a third",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30,40] / U(tram) = b_fare * fare[10,20] / U(none) = b_fare * fare[0]", alts="bus, tram, none"))
add("attr_one_alternative", "an attribute that one alternative has and the other does not",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_wifi[0.2] * wifi[0,1] / U(tram) = b_fare * fare"))
add("attr_freq_exact", "exact level frequencies", model("U(bus) = b_fare[-0.05] * fare[10,20,30](4,4,4) + b_wait[-0.1] * wait[5,10](6,6) / U(tram) = b_fare * fare + b_wait * wait"))
add("attr_freq_range", "ranges of level frequencies", model("U(bus) = b_fare[-0.05] * fare[10,20,30](2-6,2-6,2-6) + b_wait[-0.1] * wait[5,10] / U(tram) = b_fare * fare + b_wait * wait"))
add("attr_freq_range_equal", "ranges whose ends are equal are exact frequencies",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30](4-4,4-4,4-4) / U(tram) = b_fare * fare"))
add("attr_freq_inf", "an open upper end: inf stands for 1e9", model("U(bus) = b_fare[-0.05] * fare[10,20,30](2-inf,3-INF,0-6) / U(tram) = b_fare * fare"))
add("attr_freq_mixed", "counts and ranges mixed, blanks around the minus", model("U(bus) = b_fare[-0.05] * fare[10,20,30]( 4 , 2-6 , 3 - 5 ) / U(tram) = b_fare * fare"))
add("attr_freq_decimal", "frequencies with fractions", model("U(bus) = b_fare[-0.05] * fare[10,20,30](4.5,3.5,4) / U(tram) = b_fare * fare"))
add("attr_freq_square", "frequencies in square brackets", model("U(bus) = b_fare[-0.05] * fare[10,20,30][4,4,4] / U(tram) = b_fare * fare"))
add("attr_freq_count", "fewer frequencies than levels", model("U(bus) = b_fare[-0.05] * fare[10,20,30](6,6) / U(tram) = b_fare * fare"))
add("attr_freq_text", "a frequency that is no number", model("U(bus) = b_fare[-0.05] * fare[10,20,30](4,x,4) / U(tram) = b_fare * fare"))
add("attr_freq_second", "only the first frequency list of an attribute is kept",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30](4,4,4) / U(tram) = b_fare * fare[10,20,30](2-6,2-6,2-6)"))
add("attr_freq_single_level", "frequencies of an attribute with one level are dropped", model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_c[0.2] * comfort[1](12) / U(tram) = b_fare * fare"))
add("attr_freq_on_copy", "frequencies after the copy x[x]",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] * season[0,1] / U(tram) = b_fare * fare * season[season](6,6)"))
add("attr_scenario", "a scenario variable in an interaction",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_sw[-0.02] * season[0,1] * wait[5,10] / U(tram) = b_fare * fare + b_sw * season[season] * wait"))
add("attr_scenario_upper", "the copy written in other letters", model("U(bus) = b_fs[-0.01] * fare[10,20,30] * Season[0,1] / U(tram) = b_fs * fare * SEASON[season]"))
add("attr_scenario_copy_first", "the copy stands before the levels",
    model("U(bus) = b_fs[-0.01] * fare[10,20,30] * season[season] / U(tram) = b_fs * fare * season[0,1]"))
add("attr_scenario_two_lists", "two alternatives give the scenario variable levels",
    model("U(bus) = b_fs[-0.01] * fare[10,20,30] * season[0,1] / U(tram) = b_fs * fare * season[0,1] / U(none) = b_fs * fare * season[season]", alts="bus, tram, none"))
add("attr_scenario_only_copies", "a scenario variable that never gets levels", model("U(bus) = b_fs[-0.01] * fare[10,20,30] * season[season] / U(tram) = b_fs * fare * season[season]"))
add("attr_scenario_coded", "a dummy coded scenario variable with frequencies",
    model("U(bus) = b_fare[-0.05] * fare[10,20,30] + b_s.dummy[0.2] * season[1,0](4-8,4-8) * wait[5,10] / U(tram) = b_fare * fare + b_s.dummy * season[season] * wait"))
add("attr_two_models", "the second model uses the attributes of the first without levels",
    "design ;alts = bus, tram ;rows = 12 ;eff = M1(mnl,d) + M2(mnl,d) ;model(M1): " + M2
    + " ;model(M2): U(bus) = c_fare[-0.04] * FARE + c_seat[0.3] * seats[0,1,2] / U(tram) = c_fare * fare + c_seat * seats $")

add("attr_two_models_redefine", "the second model gives an attribute other levels in the same alternative",
    "design ;alts = bus, tram ;rows = 12 ;eff = M1(mnl,d) + M2(mnl,d) ;model(M1): " + M2
    + " ;model(M2): U(bus) = c_fare[-0.04] * fare[10,20,40] + c_wait[-0.1] * wait / U(tram) = c_fare * fare + c_wait * wait $")

# ================================================================== ;cond
COND = "U(bus) = b_fare[-0.05] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] + b_seat[0.3] * seats[0,1,2] / U(tram) = b_fare * fare + b_wait * wait + b_seat * seats"


def cond(text, rows="12", extra="", mdl=COND):
    return base(";cond: " + text + " " + extra, model=mdl, rows=rows)


add("cond_basic", "one rule; its consequence nests an attribute", cond("if(bus.fare = 30, bus.wait = 5)"))
add("cond_two_properties", "two ;cond properties", base(";cond: if(bus.fare = 30, bus.wait = 5) ;cond: if(tram.fare = 10, tram.seats > 0) ", model=COND))
add("cond_fractional", "fractional = ... is removed from an item", cond("if(bus.fare = 30, bus.wait = 5) fractional = 50%, Fractional=0.25 if(tram.fare = 30, tram.wait = 5)"))
add("cond_only_fractional", "an item that holds nothing else is skipped", cond("fractional = 10 %, if(bus.fare = 30, bus.wait = 5), "))
add("cond_not_if", "an item that is no if(...)", cond("bus.fare = 30"))
add("cond_one_part", "if with one part", cond("if(bus.fare = 30)"))
add("cond_three_parts", "if with three parts", cond("if(bus.fare = 30, bus.wait = 5, tram.wait = 5)"))
add("cond_empty_if", "if without content", cond("if()"))
add("cond_empty_parts", "if with two empty parts", cond("if(,)"))
add("cond_trailing_text", "text after the closing bracket", cond("if(bus.fare = 30, bus.wait = 5) else"))
add("cond_consequence_set", "a set in the condition and in the consequence", cond("if(bus.fare = [10,20], bus.seats = [0,1])"))
add("cond_consequence_not_equal", "consequence with <>", cond("if(bus.fare = 30, bus.seats <> 2)"))
add("cond_consequence_compare", "consequences with <=, >=, < and >",
    cond("if(bus.fare = 30, bus.seats <= 1), if(tram.fare = 30, tram.seats >= 1), if(bus.wait = 5, bus.fare < 30), if(tram.wait = 10, tram.fare > 10)"))
add("cond_consequence_compound", "a consequence with and is no nesting", cond("if(bus.fare = 30, bus.wait = 5 and bus.seats = 0)"))
add("cond_consequence_other_alt", "a consequence on another alternative", cond("if(bus.fare = 30, tram.fare = 10)"))
add("cond_consequence_negative", "a consequence with a negative decimal number",
    cond("if(bus.fare = 30, bus.shift = -0.5)", mdl="U(bus) = b_fare[-0.05] * fare[10,20,30] + b_s[0.3] * shift[-0.5,0,0.5] / U(tram) = b_fare * fare + b_s * shift"))
add("cond_consequence_sum", "a consequence that is a sum is no nesting", cond("if(bus.fare = 30, bus.wait + bus.seats = 5)"))
add("cond_nested_with_frequency", "the nested attribute has frequencies of its own",
    cond("if(bus.fare = 30, bus.wait = 5)", mdl="U(bus) = b_fare[-0.05] * fare[10,20,30] + b_wait[-0.1] * wait[5,10](4-8,4-8) / U(tram) = b_fare * fare + b_wait * wait"))
add("cond_nested_twice", "two rules nest the same attribute: one note", cond("if(bus.fare = 30, bus.wait = 5), if(tram.fare = 30, tram.wait = 5)"))
add("cond_nested_unknown", "the consequence names an attribute that does not exist", cond("if(bus.fare = 30, bus.speed = 1)"))
add("cond_nested_single_level", "the nested attribute has one level",
    cond("if(bus.fare = 30, bus.comfort = 1)", mdl="U(bus) = b_fare[-0.05] * fare[10,20,30] + b_c[0.2] * comfort[1] / U(tram) = b_fare * fare + b_c * comfort[1]"))
add("cond_upper", "IF and the names in other letters: alternative.attribute is written as declared", cond("IF(BUS.FARE = 30, Bus.Wait = 5)"))
add("cond_newline", "a rule over several lines", cond("if(bus.fare = 30,\n     bus.wait = 5),\n   if(tram.fare = 10,\n\ttram.seats > 0)"))
add("cond_semicolon_inside", "a semicolon inside the brackets of a rule does not end the property", cond("if(bus.fare = 30, bus.wait = 5; bus.seats = 0)"))
add("cond_rows_odd", "bounds of a nested attribute when the rows are no multiple of its levels", cond("if(bus.fare = 30, bus.seats = [0,1])", rows="10"))
add("cond_fact_all", "a nesting rule in a full factorial without a number of rows", base(";fact ;cond: if(bus.fare = 30, bus.wait = 5) ", model=COND, rows="all", eff=""))
add("cond_fact_rows", "a nesting rule in a fraction of a full factorial", base(";fact ;cond: if(bus.fare = 30, bus.wait = 5) ", model=COND, rows="6", eff=""))
TIED = "U(bus) = b_fare[-0.05] * fare[10,20,30] + b_wait[-0.1] * wait[5,10,15] + b_seat[0.3] * seats[0,1,2] / U(tram) = b_fare * fare + b_wait * wait + b_seat * seats"
add("emu_chain", "three attributes of one alternative tied by two rules", cond("if(bus.fare = 10, bus.wait = 5), if(bus.wait = 15, bus.seats < 2)", rows="18", mdl=TIED))
add("emu_two_alternatives_same", "the same rules in two alternatives: one note names both",
    cond("if(bus.fare = 10, bus.wait = 5), if(tram.fare = 10, tram.wait = 5)", rows="18", mdl=TIED))
add("emu_two_alternatives_differ", "different rules in two alternatives: one note for each",
    cond("if(bus.fare = 10, bus.wait = 5), if(tram.fare = 10, tram.wait < 15)", rows="18", mdl=TIED))
add("emu_across_alternatives", "a rule across alternatives ties nothing", cond("if(bus.fare = 10, tram.fare > 10)", rows="18", mdl=TIED))
add("emu_given_frequency", "a tied attribute with frequencies of its own keeps them",
    cond("if(bus.fare = 10, bus.wait = 5)", rows="18",
         mdl="U(bus) = b_fare[-0.05] * fare[10,20,30](4-8,4-8,4-8) + b_wait[-0.1] * wait[5,10,15] / U(tram) = b_fare * fare + b_wait * wait"))
add("emu_reject_ties", "with a ;cond in the script, a ;reject on two attributes of one alternative ties them as well",
    cond("if(bus.fare = 10, tram.fare > 10)", rows="18", mdl=TIED, extra=";reject: tram.wait = 15 and tram.seats = 2 "))
add("emu_reject_only", "without a ;cond, rules of ;reject tie nothing", base(";reject: tram.wait = 15 and tram.seats = 2 ", model=TIED, rows="18"))
add("emu_alt_levels", "the levels of the alternative count, not the global ones",
    cond("if(tram.fare = 15, tram.wait = 5)", rows="18",
         mdl="U(bus) = b_fare[-0.05] * fare[10,20,30] + b_wait[-0.1] * wait[5,10,15] / U(tram) = b_fare * fare[15,25,35] + b_wait * wait"))
add("emu_mfederov", "with ;alg = mfederov the counts are not tied", cond("if(bus.fare = 10, bus.wait = 5)", rows="18", mdl=TIED, extra=";alg = mfederov "))
add("emu_counts_not_whole", "counts that are not whole become ranges", cond("if(bus.fare = 10, bus.wait = 5)", rows="10", mdl=TIED))
add("emu_nothing_allowed", "rules that exclude every combination", cond("if(bus.fare > 0, bus.wait > 100)", rows="18", mdl=TIED))
add("emu_three_names", "a rule that names three attributes ties nothing", cond("if(bus.fare = 10 and bus.seats = 0, bus.wait = 5)", rows="18", mdl=TIED))
add("emu_scenario_in_rule", "a rule on two attributes of one alternative that also names a scenario variable",
    cond("if(season = 1 and bus.fare = 30, bus.wait = 5)", rows="12",
         mdl="U(bus) = b_fare[-0.05] * fare[10,20,30] * season[0,1] + b_wait[-0.1] * wait[5,10] / U(tram) = b_fare * fare * season[season] + b_wait * wait"))
add("emu_unknown_attribute", "a rule that ties an attribute that does not exist", cond("if(bus.fare = 10, bus.speed = 5 or bus.fare = 20)", rows="18", mdl=TIED))
add("emu_too_many_combinations", "more than a million combinations of the tied levels are not counted",
    cond("if(bus.fare = 0, bus.wait = 0), if(bus.wait = 100, bus.seats < 50)", rows="101",
         mdl="U(bus) = b_fare[-0.05] * fare[0:100:1] + b_wait[-0.1] * wait[0:100:1] + b_seat[0.3] * seats[0:100:1] / U(tram) = b_fare * fare + b_wait * wait + b_seat * seats"))
add("emu_block_and_frequency", "tied attributes next to a nested one with frequencies, blocks and a constant",
    "design ;alts = bus*, tram*, none ;rows = 18 ;block = 3 ;eff = (mnl,d) ;cond: if(bus.fare = 10, bus.wait = 5), if(bus.seats = 2, bus.wait = [5,10]) "
    ";model: U(bus) = b_fare[-0.05] * fare[10,20,30] + b_wait[-0.1] * wait[5,10,15](3-9,3-9,3-9) + b_seat.dummy[0.3|0.5] * seats[2,1,0] / "
    "U(tram) = b_fare * fare + b_wait * wait + b_seat * seats / U(none) = asc_none[0.4] $")

# ================================================================== ;reject, ;require
REJ3 = M3


def rej(text, extra=""):
    return base(";reject: " + text + " " + extra, model=REJ3)


add("reject_basic", "one rule with and", rej("bus.fare = 30 and tram.fare = 30"))
add("reject_operators", "all comparison operators", rej("bus.fare <> tram.fare, bus.fare <= 10 and tram.fare >= 30, bus.fare < tram.fare or bus.wait > tram.wait, bus.seats == 2"))
add("reject_sets", "sets with = and <>", rej("bus.fare <> [10,20] and tram.wait = [5], bus.seats = [ 0 , 2 ]"))
add("reject_brackets", "brackets, also nested ones", rej("(bus.fare = 10 or bus.fare = 20) and (tram.wait = 5 or (tram.fare = 30 and bus.wait = 10))"))
add("reject_or_and_or", "or, and, or without brackets: read from left to right", rej("bus.fare = 10 or bus.fare = 20 and tram.wait = 5 or tram.fare = 30 and bus.wait = 10"))
add("reject_and_only", "only and: no brackets are added", rej("bus.fare = 10 and tram.fare = 10 and bus.wait = 5"))
add("reject_arithmetic", "sums, differences and products", rej("bus.fare - tram.fare > 15, bus.fare + bus.wait * 2 = 50"))
add("reject_upper", "AND, OR and names in other letters", rej("BUS.FARE = 30 AND Tram.Fare = 30 OR bus.Wait = 5"))
add("reject_empty_items", "empty items are skipped", rej("bus.fare = 30,, tram.fare = 30, "))
add("reject_two_properties", "two ;reject properties and a ;cond: the rules of ;cond come first",
    base(";reject: bus.fare = 30 ;cond: if(tram.fare = 10, tram.wait = 5) ;reject: tram.seats = 2 and bus.seats = 2 ", model=REJ3))
add("reject_scenario", "a scenario variable by its name",
    base(";reject: season = 1 and bus.fare = 30 ",
         model="U(bus) = b_fare[-0.05] * fare[10,20,30] + b_sw[-0.02] * season[0,1] * wait[5,10] / U(tram) = b_fare * fare + b_sw * season[season] * wait"))
add("reject_unbalanced", "a rule whose bracket does not close loses its last character",
    "design ;alts = bus, tram ;rows = 12 ;model: " + REJ3 + " ;reject: (bus.fare = 30 and tram.fare = 30 $")
add("reject_unknown_attribute", "a rule on an attribute that does not exist passes the translator", rej("bus.speed = 1"))
add("reject_bare_attribute", "an attribute without its alternative passes the translator", rej("fare = 30"))
add("reject_set_after_compare", "a set after >= is not understood but translated", rej("bus.fare >= [10,20]"))
add("reject_empty_set", "an empty set", rej("bus.fare = []"))
add("reject_words", "names that contain the words and and or",
    base(";reject: bus.orbit = 1 or bus.brand = 2 and tram.orbit = 1 ",
         model="U(bus) = b_o[0.1] * orbit[0,1] + b_b[0.2] * brand[1,2,3] / U(tram) = b_o * orbit + b_b * brand"))
add("reject_double_equals", "== and ~= as in MATLAB stay as they are", rej("bus.fare == 30 and tram.fare ~= 10"))
add("require_basic", "one ;require rule", base(";require: bus.fare <> tram.fare ", model=REJ3))
add("require_two", "two ;require properties with several rules", base(";require: bus.fare <> tram.fare, bus.wait = [5,10] ;require: bus.seats >= tram.seats or bus.fare < tram.fare ", model=REJ3))
add("require_reject_cond", ";cond, ;reject and ;require together",
    base(";require: bus.fare <> tram.fare ;reject: bus.seats = 2 and tram.seats = 2 ;cond: if(bus.fare = 30, bus.wait = 5) ", model=REJ3, alts="bus*, tram*"))

# ================================================================== ;alg, ;bdraws, ;rdraws, ;rep, ;start
add("alg_swap", "a swap algorithm with a stop rule that is not used", base(";alg = swap(stop = noimprov(5 mins)) "))
add("alg_empty", ";alg without a value", base(";alg "))
add("alg_mfederov_seconds", "mfederov with a time limit in seconds", base(";alg = mfederov(candidates = 2000, stop = total(90 secs)) "))
add("alg_total_minutes", "a time limit in minutes", base(";alg = swap(stop = total(1.5 mins)) "))
add("alg_total_min", "the unit min and sec without s", base(";alg = swap(stop = total( 2 min)) "))
add("alg_total_iterations", "a limit in iterations is not used", base(";alg = swap(stop = total(5000 iterations)) "))
add("alg_upper", "the value of ;alg without regard to case", base(";alg = MFEDEROV(STOP = TOTAL(2 MINS)) "))
add("alg_total_bad_number", "a time limit that is no number", base(";alg = swap(stop = total(1.2.3 secs)) "))
add("alg_neldermead", "the Nelder-Mead algorithm", base(";alg = neldermead "))
add("alg_eval", "evaluation of a design", base(";alg = eval(earlier.ngd) "))
add("alg_all", "the value all", base(";alg = all "))
add("alg_all_backspace", "the value all followed by a backspace character", base(";alg = all\b swap "))
add("bdraws_sobol", "Sobol draws: at most 256 for the search",
    model("U(bus) = b_fare[(n,-0.05,0.01)] * fare[10,20,30] / U(tram) = b_fare * fare", eff=";eff = (mnl,d,mean) ;bdraws = sobol(500) "))
add("bdraws_halton_small", "Halton draws: at least 128", base(";bdraws = halton(50) "))
add("bdraws_gauss", "Gaussian quadrature is replaced, with a note", base(";bdraws = gauss(3) "))
add("bdraws_gauss_two", "two numbers are multiplied", base(";bdraws = gauss(15, 14) "))
add("bdraws_number", "a number alone is not read", base(";bdraws = 200 "))
add("bdraws_upper", "the type in capitals", base(";bdraws = SOBOL( 200 ) "))
add("bdraws_trailing_comma", "a number that cannot be read counts as many draws", base(";bdraws = sobol(200,) "))
add("rdraws_mlhs", "another type of draws, with a note that quotes the value as written", base(";rdraws = MLHS(1000) "))
add("draws_both", ";bdraws and ;rdraws with different types: the last sets the type", base(";bdraws = halton(200) ;rdraws = sobol(100) "))
add("draws_both_random", "two notes", base(";bdraws = random(150) ;rdraws = random(2000) "))
add("rep_small", ";rep below 8000", base(";rep = 500 "))
add("rep_large", ";rep above 8000", base(";rep = 12500 "))
add("rep_text", ";rep that is no number", base(";rep = many "))
add("start_missing", "a starting design that does not exist", base(";start = no_such_design_for_the_tests.csv "))
add("start_empty", ";start without a value", base(";start "))

# ================================================================== scripts in files
add("file_ngs", "an .ngs file: the name of the specification is the name of the file", base(), file="bus_tram.ngs")
add("file_ngs_bom_crlf", "an .ngs file with a byte order mark and Windows line ends",
    "\ufeffdesign\r\n;alts = bus, tram\r\n;rows = 12\r\n;eff = (mnl,d)\r\n;model:\r\nU(bus) = b_fare[-0.05] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] /\r\n"
    "U(tram) = b_fare * fare + b_wait * wait\r\n$\r\n", file="city_lines.ngs")
add("file_ngs_upper", "the extension in capitals", base(), file="CITY.NGS")
add("file_ngs_dots", "a name with dots", base(), file="wave.2.final.ngs")
add("file_txt", "a file with another extension is read as text", base(), file="script.txt")
add("file_no_extension", "a file without an extension", base(), file="script_without_extension")
add("file_ngs_start", "a starting design next to the script", base(";start = first_design.csv "), file="with_start.ngs",
    extra=[{"name": "first_design.csv", "text": "bus.fare,bus.wait,tram.fare,tram.wait\n10,5,20,10\n"}])
add("file_ngs_start_subfolder", "a starting design in a subfolder, written with a slash", base(";start = old/first_design.csv "), file="with_start_sub.ngs",
    extra=[{"name": "old/first_design.csv", "text": "bus.fare,bus.wait,tram.fare,tram.wait\n10,5,20,10\n"}])
add("file_ngs_start_current_folder", "a starting design found from the current folder is kept as written",
    base(";start = n1_ngene_files/file_ngs_start_current_folder/first_design.csv "), file="start_from_here.ngs",
    extra=[{"name": "first_design.csv", "text": "bus.fare,bus.wait,tram.fare,tram.wait\n10,5,20,10\n"}])
add("file_ngs_start_missing", "a starting design that is not there", base(";start = first_design.csv "), file="without_start.ngs")
add("file_ngs_latin1", "an .ngs file in a one-byte encoding with an accented letter",
    base(";start = caf\u00e9_design.csv "), file="latin1.ngs", encoding="windows-1252")
add("file_ngs_utf16", "an .ngs file in UTF-16 with a byte order mark",
    base(";start = caf\u00e9_design.csv "), file="utf16.ngs", encoding="UTF-16LE")
NGD_TABLE = ("Design\tChoice situation\tbus.fare\tbus.wait\ttram.fare\ttram.wait\tBlock\n"
             "1\t1\t10\t5\t30\t10\t1\n1\t2\t20\t10\t10\t5\t1\n1\t3\t30\t5\t20\t10\t2\n1\t4\t10\t10\t30\t5\t2\n")
add("file_ngd", "an .ngd file: a design table, a line of bars, the script", base(";block = 2 "), file="saved_design.ngd",
    fileText=NGD_TABLE + "||||||||||\n" + base(";block = 2 ") + "\n")
add("file_ngd_script_only", "an .ngd file that holds a script and no table", base(), file="script_only.ngd", fileText="||||\n" + base() + "\n")
add("file_ngd_no_script", "an .ngd file without a script", "", file="table_only.ngd", fileText=NGD_TABLE)

# ================================================================== mutated scripts
# Scripts of this corpus with one to three random changes (a character deleted, inserted, replaced
# or exchanged with its neighbour, a piece repeated): what a typing error makes of a script. The
# translator must answer them as MATLAB does: the same specification or the same error.
FUZZ = int(os.environ.get("N1_FUZZ", "200"))
FUZZ_BASES = ["selftest_hotel", "selftest_composite", "selftest_tied_generic", "selftest_and_or", "selftest_scenario_copy", "task_t11_ngene_script",
              "attr_range_quarters", "attr_freq_mixed", "attr_status_quo_fixed", "prior_rppanel_blocks", "prior_bayes_dummy_mixed", "coding_interaction",
              "cond_consequence_compare", "emu_block_and_frequency", "require_reject_cond", "alg_mfederov_seconds", "eff_three_models", "prop_ignored",
              "reject_brackets", "attr_scenario_coded"]
ALPHABET = ";;::==(())[[]]||,,..**++//-<>?$ \n" + "abnux01259_"


def mutate(text, rng):
    for _ in range(rng.randint(1, 3)):
        if not text:
            break
        i = rng.randrange(len(text))
        how = rng.randrange(5)
        if how == 0:
            text = text[:i] + text[i + 1:]
        elif how == 1:
            text = text[:i] + rng.choice(ALPHABET) + text[i:]
        elif how == 2:
            text = text[:i] + rng.choice(ALPHABET) + text[i + 1:]
        elif how == 3 and i + 1 < len(text):
            text = text[:i] + text[i + 1] + text[i] + text[i + 2:]
        else:
            j = min(len(text), i + rng.randint(1, 12))
            text = text[:j] + text[i:j] + text[j:]
    return text


def add_mutants():
    import random
    rng = random.Random(20261231)
    by_id = {e["id"]: e["script"] for e in S}
    seen = set(by_id.values())
    n = 0
    while n < FUZZ:
        base_id = FUZZ_BASES[n % len(FUZZ_BASES)]
        text = mutate(by_id[base_id], rng)
        if text in seen:
            continue
        seen.add(text)
        n += 1
        add("fuzz_%03d" % n, "a random change of " + base_id, text, compile=False)


add_mutants()

if __name__ == "__main__":
    out = os.path.join(HERE, "scripts.json")
    with open(out, "w", encoding="utf-8", newline="\n") as f:
        json.dump(S, f, ensure_ascii=True, indent=1)
        f.write("\n")
    print("%d scripts written to %s" % (len(S), out))
