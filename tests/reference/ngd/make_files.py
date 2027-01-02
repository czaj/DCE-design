"""Write files.json: synthetic .ngd files for which MATLAB dumps what dce_readngd makes of them.

    python tests/reference/ngd/make_files.py

Work package M5-N2 of the Python port (python/PLAN.md). dce_dev_reference.m (local function
refNgd) reads files.json, writes every file into a folder of its own, reads it with dce_readngd
(once for every entry of "which"), translates and evaluates it where "chain" says so, and writes
ngd.json and probes.json next to this file; python/tests/test_ngd.py compares dcedesign.read_ngd
with these. Only the standard library is used. Edit the list below, run this file, then the dumper:

    matlab -batch "addpath('<repository>'); dce_dev_reference('Only', '^ngd_reader$', 'Search', false)"

(it writes ngd.json and probes.json here and, like every run of the dumper, errors.json and
INDEX.json one folder up: give 'Out' another folder and copy ngd/ from there to leave those two
as they are). files.json is the record of the corpus: the designs in it come from Python's
random module with fixed seeds, so write it again only together with a new dump.

No .ngd file of a real study is in the repository, and none may be added. Every file here is
invented: a bus and a tram with fares, waiting times and seats, as in tests/reference/n1. The
layout is the one Ngene writes: a header line with the column names, every name followed by a
tab; one line per choice situation, every number followed by a tab; these lines end with
carriage return and line feed; a line of ten bars; the script with line feeds only, with empty
lines, and no line end after its last line.

files.json holds
  files    a list of {id, about, name, bytes, which, chain}:
           name   the file name (the file is written into a folder of its own),
           bytes  the content of the file, base64 (so that no editor and no version control
                  changes a line end or an encoding),
           which  the calls: "" is dce_readngd(file), any other text is the second argument
                  as MATLAB code ("2", "true", "int8(2)", "[]"),
           chain  "" (the file is only read), "ngene" (dce_ngene(file), with and without
                  Emulate) or "evaluate" (also dce_evaluate(file, file));
  sscanf   texts for sscanf(text, '%f'): how a row of the table is read;
  bars     lines that are, or are not, the line of bars that ends the table;
  names    column names that are, or are not, 'Design' and 'Choice situation' for strcmpi.
"""
import base64
import json
import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))

TAB, CRLF, LF, CR = "\t", "\r\n", "\n", "\r"
BARS = "|" * 10
F = []


def add(id_, about, content, name=None, which=("",), chain="", encoding="utf-8"):
    """One file. content is text (encoded as given) or bytes."""
    assert all(e["id"] != id_ for e in F), id_
    assert chain in ("", "ngene", "evaluate")
    raw = content if isinstance(content, bytes) else content.encode(encoding)
    F.append(dict(id=id_, about=about, name=name or id_ + ".ngd", bytes=base64.b64encode(raw).decode("ascii"),
                  which=list(which), chain=chain))


def cell(v):
    if isinstance(v, str):
        return v
    return "%d" % v if float(v) == int(v) else repr(float(v))


def table(head, rows, eol=CRLF, trail=TAB):
    """The table as Ngene writes it: every name and every number is followed by a tab."""
    lines = [TAB.join(head) + trail] + [TAB.join(cell(v) for v in r) + trail for r in rows]
    return eol.join(lines) + eol


def ngd(head, rows, script, eol=CRLF, trail=TAB, bars=BARS):
    return table(head, rows, eol, trail) + bars + eol + script


def balanced(levels, n, rng):
    col = list(levels) * (n // len(levels))
    rng.shuffle(col)
    return col


def design(columns, n, seed, blocks=0, design_id=1):
    """Rows [Design, Choice situation, levels..., Block]: every level equally often, in an order fixed by the seed."""
    rng = random.Random(seed)
    cols = [balanced(lv, n, rng) for lv in columns]
    rows = []
    for s in range(n):
        r = [design_id, s + 1] + [c[s] for c in cols]
        if blocks:
            r.append(s * blocks // n + 1)
        rows.append(r)
    return rows


# ------------------------------------------------------------------ the invented studies
FARE, WAIT, SEATS = [10, 20, 30], [5, 10], [1, 2, 0]
HEAD2 = ["Design", "Choice situation", "bus.fare", "bus.wait", "tram.fare", "tram.wait"]
ROWS2 = design([FARE, WAIT, FARE, WAIT], 12, 11)
ROWS2B = design([FARE, WAIT, FARE, WAIT], 12, 11, blocks=2)


def script2(extra=""):
    """Two alternatives, two attributes; as a person writes it in Ngene, with empty lines and a comment."""
    return LF.join(["design", ";alts = bus, tram", ";rows = 12"] + ([extra] if extra else []) + [
        ";eff = (mnl,d)", "", "? an invented example", ";model:",
        "U(bus) = b_fare[-0.05] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] /",
        "U(tram) = b_fare * fare + b_wait * wait", "", "$"])


SCRIPT2 = script2()
SCRIPT2B = script2(";block = 2")

# three alternatives, a dummy coded attribute (priors separated by a bar, the base level last), an opt-out with a constant
HEAD3 = ["Design", "Choice situation", "bus.fare", "bus.seats", "tram.fare", "tram.seats", "Block"]
ROWS3 = design([FARE, SEATS, FARE, SEATS], 18, 23, blocks=3)
SCRIPT3 = LF.join(["design", ";alts = bus, tram, none", ";rows = 18", ";block = 3", ";eff = (mnl,d)", ";con", ";model:",
                   "U(bus)  = b_fare[-0.05] * fare[10,20,30] + b_seat.dummy[0.3|0.5] * seats[1,2,0] /",
                   "U(tram) = b_fare * fare + b_seat.dummy * seats /", "U(none) = asc_none[-0.5]", "$"])

# levels with decimals, written with decimal commas
HEADD = ["Design", "Choice situation", "bus.fare", "bus.wait", "tram.fare", "tram.wait", "Block"]
ROWSD = design([[1.5, 2.25, 3], [0.5, 1], [1.5, 2.25, 3], [0.5, 1]], 12, 31, blocks=2)
SCRIPTD = LF.join(["design", ";alts = bus, tram", ";rows = 12", ";block = 2", ";eff = (mnl,d)", ";model:",
                   "U(bus) = b_fare[-0.6] * fare[1.5,2.25,3] + b_wait[-0.9] * wait[0.5,1] /",
                   "U(tram) = b_fare * fare + b_wait * wait", "$"])

# a script that evaluate cannot reproduce number for number (prior draws): only read and translated
SCRIPTP = LF.join(["design", ";alts = bus, tram", ";rows = 12", ";block = 2", ";eff = 2*M1(mnl,d,mean) + M2(rppanel,d)", ";bdraws = sobol(64)",
                   ";rdraws = sobol(50)", ";rep = 200", ";cond:", "if(bus.fare = 30, tram.fare <> 30)", ";model(M1):",
                   "U(bus) = b_fare[(n,-0.05,0.01)] * fare[10,20,30] + b_wait[(u,-0.2,-0.05)] * wait[5,10] /", "U(tram) = b_fare * fare + b_wait * wait",
                   ";model(M2):", "U(bus) = b_fare[n,-0.05,0.02] * fare[10,20,30] + b_wait[-0.1] * wait[5,10] /", "U(tram) = b_fare * fare + b_wait * wait", "$"])

# a larger study in the shape of a script that a person wrote over time: names with digits and underscores, negative levels and
# levels with decimals, continuation lines that are indented, blanks at the ends of the lines, more than 1000 characters
ALT_W = ["route1", "route2"]
ATTR_W = [("fare_2", [10, 15, 20, 25]), ("travel_time", [20, 30, 40]), ("change", [-1.5, 0, 1.5]), ("seats", [1, 2, 0]), ("wifi1", [1, 0])]
HEADW = ["Design", "Choice situation"] + ["%s.%s" % (a, n) for a in ALT_W for n, _ in ATTR_W] + ["Block"]
ROWSW = design([lv for _ in ALT_W for _, lv in ATTR_W], 24, 47, blocks=4)
SCRIPTW = LF.join(line.ljust(96) for line in [
    "design", ";alts = route1, route2, none", ";rows = 24", ";block = 4", ";eff = (mnl,d)", ";con", ";model:",
    "U(route1) = b_fare[-0.04]        * fare_2[10,15,20,25]", "          + b_time[-0.03]        * travel_time[20,30,40]",
    "          + b_delta[0.2]         * change[-1.5,0,1.5]", "          + b_seat.dummy[0.3|0.5] * seats[1,2,0]",
    "          + b_wifi.dummy[0.25]   * wifi1[1,0] /", "",
    "U(route2) = b_fare * fare_2 + b_time * travel_time + b_delta * change", "          + b_seat.dummy * seats + b_wifi.dummy * wifi1 /", "",
    "U(none)   = asc_none[-1.2]"]) + LF + "$"
assert len(SCRIPTW) > 1000

# random priors for the levels of a dummy coded attribute, separated by bars with blanks around them: read and translated only
SCRIPTR = LF.join(["design", ";alts = route1, route2", ";rows = 24", ";block = 4", ";eff = (rppanel,d)", ";rdraws = sobol(100)", ";model:",
                   "U(route1) = b_fare[n,-0.04,0.01] * fare_2[10,15,20,25] + b_seat.dummy[n,0.3,0.1 | n,0.5,0.1] * seats[1,2,0] /",
                   "U(route2) = b_fare * fare_2 + b_seat.dummy * seats", "$"])
HEADR = ["Design", "Choice situation", "route1.fare_2", "route1.seats", "route2.fare_2", "route2.seats", "Block"]
ROWSR = design([[10, 15, 20, 25], [1, 2, 0]] * 2, 24, 53, blocks=4)

ALL_WHICH = ["", "1", "2", "3", "0", "-1", "1.5", "2.0", "NaN", "Inf", "-Inf", "true", "false", "int8(2)", "single(2)", "uint8(3)", "1e10",
             "'2'", "[]", "[1 2]"]

# ================================================================== files as Ngene writes them
add("ngene_layout", "the layout of Ngene: table with carriage returns and a tab after every cell, ten bars, the script with line feeds",
    ngd(HEAD2 + ["Block"], ROWS2B, SCRIPT2B), which=["", "1", "2"], chain="evaluate")
add("ngene_no_block", "the same without the column Block", ngd(HEAD2, ROWS2, SCRIPT2), which=["", "1", "2"], chain="evaluate")
add("ngene_dummy_optout", "three alternatives, bars inside the script (priors of a dummy coded attribute), a constant, three blocks",
    ngd(HEAD3, ROWS3, SCRIPT3), chain="evaluate")
add("ngene_decimal_commas", "levels with decimals, written with decimal commas",
    ngd(HEADD, [[cell(v).replace(".", ",") for v in r] for r in ROWSD], SCRIPTD), chain="evaluate")
add("ngene_decimal_points", "the same design written with decimal points", ngd(HEADD, ROWSD, SCRIPTD), chain="evaluate")
add("ngene_block_not_in_script", "a column Block in the file, no ;block in the script", ngd(HEAD2 + ["Block"], ROWS2B, SCRIPT2), chain="evaluate")
add("ngene_script_block_no_column", ";block in the script, no column Block in the file", ngd(HEAD2, ROWS2, SCRIPT2B), chain="evaluate")
add("ngene_bayes_panel", "two models with Bayesian and random priors, a ;cond rule: read and translated only",
    ngd(HEAD2 + ["Block"], ROWS2B, SCRIPTP), chain="ngene")
add("ngene_long_script", "names with digits and underscores, negative levels and decimals, indented lines with blanks at their ends, a script of more than 1000 characters",
    ngd(HEADW, ROWSW, SCRIPTW), which=["", "1", "2"], chain="evaluate")
add("ngene_random_dummy", "random priors of a dummy coded attribute, separated by bars with blanks around them: read and translated only",
    ngd(HEADR, ROWSR, SCRIPTR), chain="ngene")
add("name_with_spaces", "a file name with spaces", ngd(HEAD2 + ["Block"], ROWS2B, SCRIPT2B), name="my bus design (final).ngd", chain="evaluate")
add("name_upper_case_extension", "the extension in capitals", ngd(HEAD2 + ["Block"], ROWS2B, SCRIPT2B), name="SAVED.NGD", chain="evaluate")
add("name_other_extension", "dce_readngd reads a file of any name; dce_ngene takes it for a script file", ngd(HEAD2, ROWS2, SCRIPT2), name="design.txt", chain="ngene")

# ================================================================== several designs in one file
TWO = design([FARE, WAIT, FARE, WAIT], 6, 5, blocks=2, design_id=1) + design([FARE, WAIT, FARE, WAIT], 6, 6, blocks=2, design_id=2)
add("designs_two", "two designs, and every kind of second argument", ngd(HEAD2 + ["Block"], TWO, SCRIPT2B.replace("rows = 12", "rows = 6")),
    which=ALL_WHICH, chain="evaluate")
ONE = design([FARE, WAIT, FARE, WAIT], 6, 5, blocks=2, design_id=4)
add("designs_one", "one design with the number 4, and every kind of second argument", ngd(HEAD2 + ["Block"], ONE, SCRIPT2B.replace("rows = 12", "rows = 6")),
    which=ALL_WHICH)
add("designs_no_column", "no column Design: the second argument is not looked at",
    ngd(HEAD2[1:] + ["Block"], [r[1:] for r in ROWS2B], SCRIPT2B), which=ALL_WHICH, chain="evaluate")
MIXED = [[7, 1, 10, 5], [3, 1, 20, 10], [7, 2, 30, 5], [5, 1, 10, 10], [3, 2, 20, 5], [7, 3, 30, 10], [5, 2, 10, 5]]
add("designs_mixed_order", "three designs with the numbers 7, 3 and 5, their rows mixed: the order of appearance counts",
    ngd(["Design", "Choice situation", "bus.fare", "bus.wait"], MIXED, "design"), which=["", "1", "2", "3", "4"])
add("designs_special_numbers", "the column Design holds NaN (every NaN is a design of its own, without rows), zero and minus zero (one design) and Inf",
    table(["Design", "x"], [[7, 1], ["NaN", 2], ["-0", 3], [7, 4], [0, 5], ["nan", 6], ["Inf", 7]], LF, ""), which=["", "1", "2", "3", "4", "5", "6", "7"])
add("designs_decimal_numbers", "design numbers with decimals and decimal commas", table(["Design", "x"], [["1,5", 1], ["1.5", 2], ["2,5", 3]], LF, ""),
    which=["", "1", "2", "3"])
add("designs_column_last", "the column Design is the last one", table(["x", "Design"], [[1, 2], [1, 4], [5, 2]], LF, ""), which=["", "1", "2", "3"])

# ================================================================== line ends, empty lines, the parts of a file
T2 = table(HEAD2 + ["Block"], ROWS2B, LF)
add("eol_lf", "line feeds only", ngd(HEAD2 + ["Block"], ROWS2B, SCRIPT2B, LF), chain="ngene")
add("eol_crlf", "carriage return and line feed everywhere, also in the script", ngd(HEAD2 + ["Block"], ROWS2B, SCRIPT2B, CRLF).replace(LF, CRLF).replace(CR + CRLF, CRLF),
    chain="ngene")
add("eol_cr", "carriage returns only: they are removed and one line is left", ngd(HEAD2 + ["Block"], ROWS2B, SCRIPT2B, CR).replace(LF, CR), chain="ngene")
add("eol_cr_inside_numbers", "a carriage return inside a number is removed", "x\ty\n1\r2\t3\n4\t5\r\r\n")
add("eol_final_newlines", "empty lines and blanks after the script", ngd(HEAD2, ROWS2, SCRIPT2, LF) + "\n\n  \n\t\n\n", chain="ngene")
add("eol_no_final_newline_table", "a table without a line end after its last row", T2.rstrip("\n"))
add("blank_lines", "empty lines and lines of blanks before the header, between the rows and around the bars",
    "\n\n  \n" + TAB.join(HEAD2) + "\n\n\t\t\n" + "\n \n".join(TAB.join(cell(v) for v in r) for r in ROWS2) + "\n   \n" + BARS + "\n\n\n  " + SCRIPT2 + "  \n\n",
    chain="ngene")
add("blank_line_other_spaces", "a line of no-break spaces is no blank line for strtrim: it is a row without numbers", "x\ty\n1\t2\n\u00a0\u00a0\n3\t4\n")
add("blank_line_separators", "a line of the separator characters 28 to 31 is a blank line", "x\ty\n1\t2\n\x1c\x1d\x1e\x1f\n3\t4\n")
add("part_script_only", "bars and a script, no table", BARS + CRLF + SCRIPT2, chain="evaluate")
add("part_header_and_script", "a header without rows, and a script", TAB.join(HEAD2) + CRLF + BARS + CRLF + SCRIPT2, chain="ngene")
add("part_table_only", "a table and no bars: no script", T2, chain="evaluate")
add("part_table_and_bars", "a table and bars, nothing after them", T2 + BARS + LF, chain="ngene")
add("part_table_bars_blanks", "a table, bars and blanks", T2 + BARS + "\n  \n\t\n", chain="ngene")
add("part_header_only", "a header and nothing else", TAB.join(HEAD2) + LF)
add("part_one_row_no_header", "one line of numbers: it is taken for the header", "1\t2\t3\n")
add("part_empty", "an empty file", b"")
add("part_newlines", "line ends only", "\n\r\n\n")
add("part_blanks", "blanks only", "  \t \n \n")
add("part_bars_only", "bars only", BARS + LF)
add("part_bars_and_blanks", "bars and blanks", BARS + "\n   \n\t\n")
add("part_text", "a text that is no design", "This is no design.\nIt has two lines.\n")

# ================================================================== the line of bars
SMALL = "x\ty\n1\t2\n3\t4\n"
for id_, about, line in [
        ("bars_one", "one bar is enough", "|"),
        ("bars_four", "four bars", "||||"),
        ("bars_trailing_blanks", "blanks and tabs after the bars", "|||| \t "),
        ("bars_leading_blank", "a blank before the bars: no line of bars, a row without numbers", " ||||"),
        ("bars_text_after", "text after the bars: a row without numbers", "||||x"),
        ("bars_with_gap", "bars with a blank between them: a row without numbers", "|| ||"),
        ("bars_no_break_space", "a no-break space after the bars: white space for the pattern", "||||\u00a0"),
        ("bars_next_line_char", "the character 133 after the bars: white space for the pattern", "||||\u0085"),
        ("bars_wide_spaces", "other spaces of Unicode after the bars", "||||\u1680\u2000\u2007\u200a\u2028\u2029\u202f\u205f\u3000"),
        ("bars_separator_28", "the separator character 28 after the bars: no white space for the pattern", "||||\x1c"),
        ("bars_zero_width_space", "a zero-width space after the bars: no white space", "||||\u200b"),
        ("bars_mongolian_separator", "the character 6158 after the bars: no white space", "||||\u180e"),
        ("bars_mark_after", "a byte order mark after the bars: no white space", "||||\ufeff"),
        ("bars_vertical_tab", "vertical tab and form feed after the bars", "||||\x0b\x0c"),
        ("bars_full_width", "full-width bars are no bars", "\uff5c\uff5c\uff5c\uff5c")]:
    add(id_, about, SMALL + line + "\nscript text\n")
add("bars_twice", "a second line of bars belongs to the script", SMALL + "||||\nfirst\n||||\n\nsecond  \n\n\nthird\n")
add("bars_first_line", "bars in the first line, a table after them: the table is the script", "||||\n" + SMALL)
add("bars_in_table_cell", "a bar inside a row is no line of bars", "x\ty\n1\t2\n3 | 4\n||||\nscript\n")

# ================================================================== rows
for id_, about, rows in [
        ("row_too_few", "a row with too few values", "1\t2\t3\n4\t5\n"),
        ("row_too_many", "a row with too many values", "1\t2\t3\n4\t5\t6\t7\n"),
        ("row_first_wrong", "the first row is the one that is wrong", "1\t2\n4\t5\t6\n"),
        ("row_text", "a word in a row: reading stops there", "1\t2\t3\n4\tfive\t6\n"),
        ("row_text_after_numbers", "text after the last number is not looked at", "1\t2\t3 and more\n4\t5\t6kg\n"),
        ("row_only_text", "a row of words", "one\ttwo\tthree\n"),
        ("row_blanks_as_separators", "blanks, several tabs, vertical tab and form feed separate numbers", "1 2  3\n4\t\t5 \t 6\n7\x0b8\x0c9\n  1\t2\t3  \n"),
        ("row_inf_nan", "Inf and NaN in any case and with a sign", "Inf\t-inf\tNaN\nnan\t+INF\t-NaN\n"),
        ("row_infinity", "the word infinity is Inf and the rest of a word", "1\t2\tinfinity\n"),
        ("row_exponents", "numbers with exponents", "1e2\t-2.5E-1\t+.5e+1\n5.\t.5\t0.5e0\n"),
        ("row_exponent_without_digits", "an exponent letter without digits ends the row", "1\t2e\t3\n"),
        ("row_fortran_exponent", "d is no exponent letter", "1\t2d1\t3\n"),
        ("row_glued_signs", "numbers that follow each other without a blank", "1-2+3\n4\t5\t6\n"),
        ("row_two_points", "two decimal points are two numbers", "1.5.25\t3\n4\t5\t6\n"),
        ("row_thousands", "a comma that groups thousands is read as a decimal point", "1,234.5\t2\n4\t5\t6\n"),
        ("row_comma_list", "numbers separated by commas only", "1,2,3\n4\t5\t6\n"),
        ("row_comma_and_blank", "a comma followed by a blank", "1, 2, 3\n4\t5\t6\n"),
        ("row_semicolons", "numbers separated by semicolons", "1;2;3\n"),
        ("row_hexadecimal", "hexadecimal numbers", "0x10\t0X1f\t-0x1.8p1\n0x.8\t0x10.5\t0x1P-1\n"),
        ("row_hexadecimal_broken", "0x without digits is no number", "1\t0x\t3\n"),
        ("row_no_break_space", "a no-break space separates nothing", "1\u00a02\t3\n"),
        ("row_other_digits", "digits of another script are no numbers", "1\t\u0662\t3\n"),
        ("row_leading_zeros", "leading zeros, minus zero, a plus sign", "007\t-0\t+12\n00.50\t0e5\t-.0\n"),
        ("row_long_numbers", "more digits than a double holds", "0.1000000000000000055511151231257827\t9007199254740993\t123456789012345678901234567890\n"
                             "1e400\t-1e400\t1e-400\n4.9e-324\t2.4703282292062328e-324\t1.7976931348623159e308\n"),
        ("row_nul", "a character 0 in a row ends the reading", "1\t2\x003\n")]:
    add(id_, about, "a\tb\tc\n" + rows)

# ================================================================== the header
for id_, about, head in [
        ("head_blanks_not_tabs", "names separated by blanks are one name", "Design x y"),
        ("head_several_tabs", "several tabs between names, tabs at both ends", "\t\tDesign\t\t\tx\t\ty\t\t"),
        ("head_blanks_around_names", "blanks around the names are removed", "  Design \t x  \t  y y "),
        ("head_capitals", "DESIGN, choice SITUATION and BLOCK in other cases", "DESIGN\tchoice SITUATION\tBLOCK"),
        ("head_design_twice_by_case", "Design and design: the first is the design number, the second stays", "Design\tdesign\tx"),
        ("head_situation_twice_by_case", "Choice situation twice in different cases: the second stays", "Choice situation\tCHOICE SITUATION\tx"),
        ("head_two_blanks_in_situation", "Choice  situation with two blanks is a column like any other", "Design\tChoice  situation\tx"),
        ("head_only_design_and_situation", "no other column than Design and Choice situation", "Design\tChoice situation"),
        ("head_dotted_capital_i", "DES\u0130GN with a dotted capital I is Design for strcmpi", "DES\u0130GN\tx\ty"),
        ("head_long_s", "De\u017fign with a long s is not Design", "De\u017fign\tx\ty"),
        ("head_numbers_as_names", "numbers as names", "1\t2\t3"),
        ("head_no_break_space", "a no-break space at the end of a name stays", "x\u00a0\ty\tz"),
        ("head_names_differ_by_case", "two names that differ in case only", "x\tX\ty"),
        ("head_same_name_twice", "a name twice: MATLAB stops in array2table", "x\ty\tx"),
        ("head_design_twice", "Design twice: MATLAB stops in array2table", "Design\tDesign\tx"),
        ("head_reserved_properties", "a name that a MATLAB table cannot have: Properties", "Properties\tx\ty"),
        ("head_reserved_row", "a name that a MATLAB table cannot have: Row", "Row\tx\ty"),
        ("head_reserved_colon", "a name that a MATLAB table cannot have: a colon", ":\tx\ty"),
        ("head_long_name", "a name of 2049 characters", "n" * 2049 + "\tx\ty"),
        ("head_name_2048", "a name of 2048 characters", "n" * 2048 + "\tx\ty")]:
    n = len([h for h in head.split(TAB) if h.strip()])
    add(id_, about, head + "\n" + "\n".join(TAB.join("%d" % (10 * r + k) for k in range(1, n + 1)) for r in (1, 1, 2)) + "\n", which=["", "2"])

# ================================================================== encodings
ENC = TAB.join(["Design", "x"]) + LF + "1\t2\n" + "||||\n" + "design ? caf\u00e9 \u0142\u00f3d\u017a\n;alts = a, b"
add("enc_utf8_mark", "UTF-8 with a byte order mark: the mark is part of the first name, so Design is not recognised", b"\xef\xbb\xbf" + ENC.encode("utf-8"),
    which=["", "2"])
add("enc_utf8_mark_ngene_layout", "the layout of Ngene behind a byte order mark", b"\xef\xbb\xbf" + ngd(HEAD2 + ["Block"], ROWS2B, SCRIPT2B).encode("utf-8"),
    chain="evaluate")
add("enc_utf8_mark_bars_first", "a byte order mark before the bars: no line of bars", b"\xef\xbb\xbf" + ("||||\n" + SCRIPT2).encode("utf-8"), chain="ngene")
add("enc_utf8_mark_only", "a byte order mark and nothing else", b"\xef\xbb\xbf")
add("enc_utf8", "UTF-8 without a mark, letters outside ASCII in the script", ENC.encode("utf-8"))
add("enc_utf8_name", "UTF-8: letters outside ASCII in a column name", "Design\tpr\u00e9f\u00e9rence\t\u0142\u00f3d\u017a\n1\t2\t3\n")
add("enc_utf16le_mark", "UTF-16, low byte first, with a mark", b"\xff\xfe" + ENC.encode("utf-16-le"))
add("enc_utf16be_mark", "UTF-16, high byte first, with a mark", b"\xfe\xff" + ENC.encode("utf-16-be"))
add("enc_utf32le_mark", "UTF-32, low byte first, with a mark", b"\xff\xfe\x00\x00" + ENC.encode("utf-32-le"))
add("enc_nul_in_script", "a character 0 in the script stays", "x\n1\n||||\nscr\x00ipt")
add("enc_one_byte_same", "one byte per character, a letter that windows-1250 and windows-1252 share (233)", "x\n1\n||||\ncaf\u00e9".encode("cp1252"))
add("enc_one_byte_differs", "one byte per character, bytes that windows-1250 and windows-1252 read differently (179, 163, 185)", b"x\n1\n||||\nscript \xb3 \xa3 \xb9")
add("enc_utf8_stray_byte", "UTF-8 with one byte that is no UTF-8", ENC.encode("utf-8") + b" \xe9")
add("enc_utf16le_no_mark", "UTF-16 without a mark", ENC.encode("utf-16-le"))

# ================================================================== probes of MATLAB functions
SSCANF = [
    "1 2 3", "1.5 2", "1.234.5", "1 2 x 4", "1 2 3abc", "", "   ", "abc", "1e3 2", "1e 2", "1d2 3", "Inf -Inf NaN", "inf nan", "infinity 2", "+1 -2 +.5 -.5",
    ". 1", "1. 2.", "1 . 2", "- 1", "1 -", "0x10 2", "1;2", "1", "1\t2\t3\t", "1\t\t2", " 1 \t 2 ", "1\x0b2\x0c3", "\u00a01 2", "1\u00a02", "1\u20032", "1e5e 2",
    "1e+ 2", "1e+2 3", "1E2 1D2", "nan3 4", "NaN(123) 2", "i 2", "1i 2", "1+2", "1-2", "1 +2", "+ 2", "--1", "+-1", "1..2", ".5.5", "5.e1 2", "1e400 2",
    "-1e400 2", "-0 0", "00012 007", "1_000", "1 2 .", "NAN INF", "Nan iNf", "in 2", "na 2", "infx 2", "nanx 2", "infinit 2", "1 inf2 3", "1e-3 1E+3", "12abc 3",
    "e5", "1 2 3 e", "0b11 1", "1 0x", "1 0x1F 2", "1 0X1f 2", "0x1.8p1 2", "0x1p4 2", "-0x10 2", "+0x10 2", "0xg 2", "0x 1", "00x10 2", "0x10.5 2", "1e0x10",
    "0xFFFFFFFFFFFFFFFFFF 2", "0x1e2 3", "x10", "0xABCDEFG 2", "0x.8 2", "0x1P-1 2", "0x1p 2", "0x1p+ 2", "0x10p1.5 2", "1 0x10x 2", "0x7fffffffffffffff",
    "0x8000000000000000", "0xffffffffffffffff", "0x10000000000000000", "0X10 0x0A", "0x00000010", "0xa.bp0", "0x1.fffffffffffff8p0", "0x1.p1 2", "0x.p1 2",
    "0x1. 2", "0x. 2", "0X 2", "0x1p1p1 2", "0x1p2000 2", "-0x1p2000 2", "0x1p-2000 2", "0x1p-1074 0x1p-1075 0x1.8p-1075", "0x1.fffffffffffffp1023 0x1p1024",
    "0x 0x1", "0x-1 2", "0x+1 2", "- 0x10", "0x1p+1 0x1p-1", "0x1e 2", "0x1e+1 2", "0xp1 2", "0x1.g 2", "0x.g 2", "1 nan(abc) 2", "1 NaN() 2", "1 -nan 2",
    "1 +inf 2", "1 -infinity 2", "1 INFINITY 2", "1 Infinity2", "1e+05 1E-05 1.e5 .1e1", "1.5e+ 2", "1.5e- 2", "1.5e+x", "1.e", "1.e 2", "1e1.5", "1 2e",
    "1 ++2", "1 +-2", "1 2 3 4 5 6 7 8 9 10", "9" * 400 + " 1", "0." + "0" * 400 + "1 2", "0.1e-400 2", "123456789012345678901234567890 2",
    "4.35 0.615 2.675 1.005", "0.1 0.7 0.3 1.1 2.2 3.3", "1e23 8.41e21 5e-324 2.4703282292062328e-324 2.4703282292062327e-324",
    "9007199254740993 9007199254740995 9007199254740992.9999", "1.7976931348623157e308 1.7976931348623158e308 1.7976931348623159e308",
    "2.2250738585072011e-308 2.2250738585072014e-308 2.2250738585072012e-308", "0.30000000000000004 0.1e1 100e-2 1e0",
    "0.500000000000000166533453693773481063544750213623046875 1.00000000000000011102230246251565404236316680908203125",
    "1.00000000000000011102230246251565404236316680908203124 1.00000000000000011102230246251565404236316680908203126",
    "5e-324 4e-324 3e-324 2e-324 1e-324", "1\x1c2", "1\x1f2", "1\u00852", "1\u20282", "1\u30002", "1\u16802", "1\r2", "1\n2", "\x0b\x0c1", "1\x002", "\x001",
    "\u0661 2", "1 \uff11", "+", "-", "1 2 -", "3 4 +5", "1 2 +", "0 -0 +0 0.0 -0.0", "1.0000000000000002 0.99999999999999989", "123.456e-2 0.000123456e4",
    "1e22 1e23 1e24", "9.5e-5 0.000095", "3.14159265358979323846264338327950288", ".e1 2", "+.e1", "1e+-2", "1e-+2", "1E 2", "5e", "5e+", "5e-", "5.e", "5.e+2x",
    "inf-inf", "infnan", "naninf1", "+nan -nan nan", "iNF Inf INF inf", "1,5", ",5 1", "5, 1", "1 2 ,", "1 ,2",
    # hexadecimal numbers whose last digit is e: read unless a blank or the end follows; p needs an exponent
    "0x1e", "0xe 2", "0xee 2", "0x1E 2", "0xae 2", "0x2e 3", "0xfe 2", "0xef 2", "0x1fe 2", "0x1e. 2", "0x1e.5 2", "0x1ep1 2", "0x1eg 2", "0x1e+ 2", "0x1e- 2",
    "0x1e+x", "0x1e-1 2", "0x1e+a 2", "0x1e+f 2", "0x1.e 2", "0x1.e2 2", "0x1.e+1 2", "0x1.8e 2", "0x.e 2", "0x.e1 2", "0xe+1 2", "0xe", "0xE1", "0x1e1e1 2",
    "0x1e1e 2", "0x1e1e+1 2", "0x1ee 2", "0x1e+1e+1 2", "0x1e2e 2", "0x1e1p1 2", "0x1p1e1 2", "0x1p1e 2", "0x1pe 2", "0x1p+1e1 2", "0x1P 2", "0x1p-", "0x1p+-1",
    "0x1pp1", "0x1.p 2", "0x1.8p 2", "0x.8p 2", "0x1p1. 2", "0x1p1 .5", "0x1p 1", "0x1p\t1", "0x1 p1", "0x1e p", "0x1e\t2", "0x1e.2 3", "0x1e5 2", "0x1e+5 2",
    "0x1e-5 2", "0x1ea 2", "0x1eA 2", "0x1eab 2", "0x1eabe 2", "0x1eabe2 2", "0xeeee 2", "0xeee2 2", "0xe2e 2", "0xE 2", "0xEE 2", "0x1E+1 2", "0xe.e 2",
    "0xe.e1 2", "0x1.ee 2", "0x1.ef 2", "1e", "1e+", "1E5 2", "1e5.5 2", "0x1e2p1 2", "0x1ep 2", "0xep1 2", "0xe1p1 2", "0xae1 2", "0xae+1 2", "0x1e+1p1 2",
    "0x12 3", "0x1g 2", "0x1x 2", "0x1; 2", "0x1e; 2", "0x1e2; 2", "0x1e)", "0x1e2)", "0x1e+", "0x1e+1", "0x1e1", "0xa 2", "0xa", "0xae", "0xaE", "0xea 2",
    "0xea", "0x0e 2", "0x0e0 2", "0x00e 2", "0xe0 2", "0x1e00000000 2", "0x1d 2", "0x1D 2", "0x1d2 2", "0x1f 2", "0x1e\x002", "0x1e\x1c2", "0x1e\x1f2", "0x1e\n2",
    "0x1e\x0b2", "0x1e\u00a02", "0x1e\x7f2", "0x1e\x012", "-0xe 2", "-0x1e 2", "+0x.8e 2", "0x1.e", "0x1.E\t", "0xe.", "0xe. 2", "0x.E", "0xee.ee 2", "0xE.Ep1 2",
    "0x1p1e", "0x1e 0x1e 2", "0x1f 0x1e 2", "0x1e;0x1e 2",
] + ["1%s2" % chr(c) for c in list(range(0, 48)) + list(range(58, 65)) + list(range(91, 97)) + list(range(123, 161))
     if chr(c) not in "+-.eE"] + ["%s7" % chr(c) for c in list(range(0, 33)) + [127, 133, 160]]
BARS_PROBE = ["||||", "|", "|||| ", "||||\t", "||||\u00a0", "||||\u0085", "||||\x1c", "||||\x1d", "||||\x1e", "||||\x1f", "||||\u2028", "||||\u2029",
              "||||\u3000", "||||\u200b", "||||\ufeff", " ||||", "||||x", "| |", "||||\x0b\x0c", "||||\u2003", "||||\u1680", "||||\u180e", "||||\u202f",
              "||||\u205f", "||||\x00", "||||\u2007", "||||\u2000", "||||\u200a", "||||\r", "||||\n", "", " ", "\t||||", "||||\u2060", "||||\u00ad", "||||\u200c",
              "||||  \t \u00a0 ", "\uff5c", "||||\u0009\u000a\u000b\u000c\u000d", "||||\u2001\u2002\u2004\u2005\u2006\u2008\u2009"]
NAMES = ["Design", "design", "DESIGN", "dEsIgN", "DES\u0130GN", "des\u0131gn", "De\u017fign", "Design ", " Design", "Designs", "Choice situation",
         "choice situation", "CHOICE SITUATION", "Choice  situation", "Choice\tsituation", "Choice\u00a0situation", "Choicesituation", "Cho\u0130ce s\u0130tuat\u0130on",
         "CHO\u0131CE SITUATION", "\uff24esign", "D\u00e9sign", ""]

if __name__ == "__main__":
    out = dict(files=F, sscanf=SSCANF, bars=BARS_PROBE, names=NAMES)
    with open(os.path.join(HERE, "files.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(out, f, indent=1, ensure_ascii=True)
        f.write("\n")
    print("%d files, %d texts for sscanf, %d lines of bars, %d names" % (len(F), len(SSCANF), len(BARS_PROBE), len(NAMES)))
