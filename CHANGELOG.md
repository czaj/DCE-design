# Changelog

## 0.7.0 (not released)

Results that change for the same specification and seed: none. New are a second
implementation of the toolbox, in Python, and in both languages the check whether a
design made for multinomial logits also serves a mixed logit.

New:

- **Mixed logit check.** For a specification with multinomial logits only, the
  finished design is also evaluated for the panel mixed logit that goes with the model:
  normal coefficients with the spread `max(0.5 * |prior|, 0.25 / range of the regressor)`,
  constants fixed. `result.mxlCheck`, the report, the JSON file, the workbook (sheet
  MixedLogitCheck) and `DCE_RESULT` say whether it is identified and how many respondents
  its means and its spreads need. The advice has a remark when it is not identified or when
  the spreads need many times more respondents than the multinomial logit. Options:
  `'MxlCheck'` (`'report'`, the default; `'off'`; `'guard'`, which returns the best of the
  final designs of the starts that identifies the mixed logit) and `'MxlSpread'`,
  `[0.5 0.25]`. No existing number changes: 50 default searches returned the results of the
  code without the check, all fields compared. It took 0.1 to 0.9 seconds for designs of 12
  to 60 rows, and two seconds for 30 random coefficients with 36 tasks for each respondent.
  In the Python package it gives MATLAB's numbers for a given design and blocks (the
  integration uses fixed points: D-errors within 1.2e-14 in 131 evaluations, all numbers
  of respondents equal) and takes 1.0 to 1.5 times as long.

- **The Python package `dcedesign`** (folder `python/`): the toolbox without MATLAB. It
  needs Python 3.10 or newer with `numpy` and `scipy`, and `openpyxl` for workbooks.
  `python -m pip install "./python[xlsx]"` installs it from a clone. It reads the same
  specifications, takes the same options, raises the same error identifiers and writes the
  same files, except the `.mat` file.
- **What it covers.** Checking a specification, efficient designs (multinomial logit,
  cross-sectional and panel mixed logit, several models, the D-, A-, C- and S-error, fixed,
  Bayesian and correlated priors, every constraint and search method), full factorial and
  orthogonal designs, blocking, evaluation with the noise of a simulated criterion, the
  simulation of the survey with the multinomial and the mixed logit, the update after a
  pilot, Ngene scripts and `.ngd` files, advice, report and export. The functions have the
  MATLAB names without `dce_`.
- **The same command line.** `python -m dcedesign spec.json outputs/design_v1 Seed 3` takes
  the arguments of `dce_cli` as words and prints the same `DCE_RESULT` line.
  `python -m dcedesign spec.json Check true` only checks the specification.
- **A self-test** (`python -m dcedesign selftest`, about a minute) that needs neither
  MATLAB nor the repository, and **the checker of the AI tasks**
  (`python -m dcedesign.ai_tasks`): it gave the verdict of `check_ai_task` in 150 of 150
  deliveries. The reference results of the 26 tasks, made by MATLAB, are in
  `tests/reference/t1/refs`.
- **Developer tool `dce_dev_reference.m` and folder `tests/reference/`**: the numbers that
  MATLAB writes and the Python package is tested with. Not needed to use the toolbox.
- **Documents.** `AGENTS.md` gives every command for both languages, the README has a
  section on the package, `python/README.md` is its short introduction and
  `python/PLAN.md` describes how it is built and tested.

How the package was verified:

- **What does not depend on random numbers is MATLAB's to rounding** (relative 1e-10 in the
  tests, a little more only behind the inverse of a badly conditioned matrix): the reading
  of 65 specifications and the errors of 152 invalid ones, evaluations of all model types
  and criteria, 602 Ngene scripts, reports, exported files and the output of 89 runs of
  `dce_cli`. Texts are equal word for word, except where a message quotes the parser of a
  language or the advice a measured speed.
- **The search returns MATLAB's choice tasks for the same seed in most cases**, because it
  reproduces MATLAB's generator: in 263 of 307 searches on the D-error or the A-error (14
  of the 19 among them with the default effort), and in 198 of 215 searches with little
  effort and 9 of 12 with the default effort on the C-error, the S-error and their sums
  with the D-error. Every other search met two moves that tie to the last digit, where
  rounding decides. The criterion of these other designs lies between 0.8% below and 1.1% above that
  of MATLAB's.
- **Designs that rest on random numbers MATLAB does not disclose are as good, not the
  same.** At the default effort eight designs for a panel mixed logit had a criterion
  between 1.3% below and 0.14% above MATLAB's; a search with one start and one round ended
  2.2% above it. The blocks of a design, designs for Bayesian priors with the default Sobol
  draws and simulated values also differ for the same seed.
- **Speed and quality on the 15 designs of the comparison with Ngene** (default settings,
  seeds 1 to 3, MATLAB 0.6.1 and the package in turn on one thread of one core of a computer
  in use): the package took 0.34 to 0.78 of MATLAB's time, median 0.52, and about one half
  in each group (multinomial logit with fixed priors, with Bayesian priors, specifications
  with a panel model). Both gave a better design than Ngene's in all 45 runs. The package
  returned MATLAB's choice tasks in 19 of the 21 runs for a multinomial logit with fixed
  priors; the other designs differ from MATLAB's by at most 0.02% (fixed and Bayesian
  priors) and by between 1.5% better and 0.6% worse (panel models, mean 0.1% better).
  Earlier timings, taken while the package was written: with version 0.5.0 of both
  languages whole default runs took 0.32 to 0.59 of MATLAB's time (13 specifications);
  importance sampling for a panel model took 1.1 to 1.6 times MATLAB's time. The README has
  the table and the conditions.

What differs from MATLAB: no `.mat` file; starts and replications run one after another
(`Parallel` is accepted); blocks and simulated choices have random numbers of their own; a
`.mat` file with the estimates of a pilot must be saved with `-v7` or `-v6` and hold a
struct without MATLAB strings as names. The package was run only on Windows with Python
3.14.4; Linux, macOS and older Python versions were not tried.

Known, not fixed (found in MATLAB during the port; the Python package does the same unless
the entry says otherwise). None of them gives a wrong D-error:

- **Checker of the AI tasks (`check_ai_task`).** A correct delivery of the task with two
  models fails when it lists the models in the other order, because the choice
  probabilities are compared without that order. A full factorial whose columns are named
  `left.quality` instead of `left_quality` fails, although `dce_evaluate` accepts both. And
  the field `extra` stays true when the old design that it should check is missing; the
  verdict is right.
- **A panel design without blocks.** With `Block = false` and `blocks` above 1 a note says
  that a respondent answers one block. The criterion is that of a respondent who answers
  every row.
- **A time limit that ends the exchanges within blocks of a panel model** (`MaxTime`) is not
  reported in `search.timedOut` and the notes.
- **An empty output folder in `dce_cli`** writes into the current folder, and `files` then
  holds file names without the folder. Python also writes there, with full paths.
- **A `Seed` of 2^32 or more** passes the check of the options, but MATLAB's generator of
  the search refuses such a seed. Python takes it modulo 2^32.
- **`Schedule = 'adaptive'`**: the fourth batch of rounds draws from the same random numbers
  as the final look at the best designs.
- **Ngene scripts.** Two terms of `;eff` with the same measure of one model give two models
  of the same name.
- **`dce_update`.** With `"models"` that is a list of one model, `specHash` of the designs is
  not that of the `_spec.json` written beside them (Python gives that of the file). A bare
  JSON list with one estimate is refused, while two or more are accepted. A `.csv` file with
  decimal commas is refused with a message about missing columns.
- **Messages.** `rows` or `blocks` given as `true` are refused with the words "not text". The
  note on coefficients that also multiply the cost attribute lists those outside the
  criterion as well.
- **`dce_check`.** A dependency between coefficients counts as certain only when its weights
  are whole numbers after multiplication by 1 to 24. With the weights 29 and -31, for
  instance, it is a warning and does not stop the search.

## 0.6.1 (2027-01-02)

Results that change for the same specification and seed: the designs for an Ngene script
that puts a star on an alternative whose utility has no attribute (one of the 248 scripts
of our archive). Nothing else: the values reported for a given design, and the designs
for every specification that is not such a script, are those of 0.6.0.

Fixed:

- **Ngene scripts: a star on an alternative without attributes.** For
  `;alts = sq*, a*, b*` with `U(sq) = c0` the translator put the status quo into the
  `dominance` list. Since 0.5.0 an alternative in that list is compared with the designed
  ones on every attribute, and an attribute that it does not have counts as the base
  level. A programme that is at or below the base level on all of its attributes was
  therefore a dominated alternative, and tasks with such a programme were excluded from
  the design and reported as violations in a design that had them. Ngene compares nothing
  in that case: the design that Ngene made for the archived script has such a programme in
  10 of its 50 tasks. The translator now leaves an alternative without attributes out of
  the list and says so in a note, with and without `'Emulate'`. For the archived script
  the default design of 0.6.0 was 0.60% worse than Ngene's on Ngene's criterion (0.31% to
  0.80% over three seeds and 240 to 960 rounds), where 0.4.0, which never compared a
  status quo, was 1.58% better; with the correction it is 1.88% better (seed 1). A
  `dominance` list written in a specification is read as before: naming a status quo
  there still compares it with the programmes (SPEC.md, Dominance).

## 0.6.0 (2027-01-01)

Results that change for the same specification and seed: **the designs for a multinomial
logit with fixed priors**, which get more rounds, and possibly designs of large problems
(exact row keys). The D-errors and all other values reported for a given design do not
change, and neither do, such large problems apart, the designs for models with Bayesian
priors, `rp` models or a panel model: each feature below was compared with the code before it, bit for bit (eleven
searches for the criteria, eleven results for the noise figure, seven result sets for the
correlated priors, nine calls of `dce_simulate`, 72 and 78 searches for the faster loop),
and the eight such designs of the comparison with Ngene have the values of 0.4.0 at all
three seeds. Two values were wrong and are corrected (see "Fixed", the first two entries):
the criterion of a model in which a coefficient has the name of a constant of another
model, with `constants = false`, and the information of an `rp` model, or of a panel
model evaluated with `PanelIntegration = 'prior'`, for a design with a task in which a
choice probability is below the smallest number (it was `NaN`).

Version 0.6.0 was reviewed independently before its release. The findings that were
confirmed in MATLAB are corrected in the entries below: those of features that are new in
0.6.0 in the entries of these features, the defects that earlier versions had under
"Fixed". Self-test section 14 has one check for each.

- **More rounds by default for a multinomial logit with fixed priors.** `Kicks` is 960
  instead of 240 when every model of the search is a multinomial logit with fixed priors
  (60 with a panel model and 24 with Bayesian priors or `rp` models, as before).
  `dce_design` then finds other, as a rule slightly better designs and takes about three
  times as long; `'Kicks', 240` gives the earlier number of rounds.
  Measured twice: with fixed numbers of rounds and the time each took, and with the same
  seconds for every method (below). The first measurement: 122
  pairs of design and seed on one Linux computer, for each pair the default run first and
  the other variants after it in the same process in random order, against 240 rounds,
  with the default repeated among the variants for the multinomial-logit designs. 480 rounds
  lowered the criterion by 0.16% on average for five designs of the comparison with Ngene
  (ten seeds; better in 31 of 50 runs, worse in 8) and by 0.15% for 16 other
  multinomial-logit designs (three seeds; better in 27 of 48, worse in 7), with 1.8 times
  the evaluated moves and 1.8 to 1.9 times the time; 960 rounds by 0.27% (better in 36,
  worse in 4) and 0.46% (better in 34, worse in 7), with 3.2 to 3.3 times the moves and
  3.3 to 3.4 times the time. The median gain with 960 rounds is 0.05% and 0.03%; most of
  the mean comes from a few designs, and a single run can end worse (by up to 0.8%). For
  12 designs with a panel model (two seeds) twice and four times the rounds changed the
  criterion by +0.08% and -0.05%, which is no measurable gain, so their default stays. 48
  starts instead of 12 (+0.00% and +0.09%) and perturbations of three or five exchanges
  (-0.03% to +0.24%) gave nothing for 1.2 to 1.5 times the moves. `Schedule = 'adaptive'`
  with twice and four times the rounds was at least as good for its time on the 16 other
  designs (-0.44% at 2.2 times the time and -0.67% at 3.6 times, against -0.15% at 1.9
  times and -0.46% at 3.4 times) and about equal on the five (-0.17% at 2.0 times and
  -0.32% at 3.7 times, against -0.16% at 1.8 times and -0.27% at 3.3 times).
  The second measurement gave every method the same seconds: 73 pairs of design and seed
  (the 21 multinomial-logit designs; five seeds for five of them, three for the others) on
  the same computer, for each pair in one process the halving schedule with 240, 480 and
  960 rounds run to its end, then in random order the other methods with `MaxTime` set so
  that they ended when the run with 480 rounds, or with 960, had ended. 960 rounds were
  again better than 480 (-0.25% for 1.8 times the seconds; better for 14 of the 21
  designs, worse for 2; Wilcoxon signed-rank test over the designs, p = 0.001). Given the
  same seconds and the same number of rounds, neither the adaptive schedule (+0.02% and
  +0.00%; p = 0.35 and 0.46) nor 48 starts (+0.01% and -0.01%; p = 0.80 and 0.70) differed
  from the halving schedule, and a plan twice as long cut half way by the clock was not
  better (+0.04%, p = 0.08, and +0.09%, p = 0.32). Run to its end, the adaptive schedule
  with 480 rounds took 1.07 times the seconds of the halving schedule with 480 rounds and
  0.58 of those with 960; its criterion was 0.21% lower than the first (p = 0.048; most of
  it from two designs) and 0.05% higher than the second (p = 0.067). The default stays the
  halving schedule with 960 rounds, which gave the lowest criterion of the plans measured;
  `'Schedule', 'adaptive', 'Kicks', 480` gives most of that gain in about 60% of the time.
  Details in the README, section Search.
  In the comparison with Ngene (README) the seven multinomial-logit designs with fixed
  priors took 1.8 to 3.4 times as long as with 0.4.0 (23 to 362 seconds against 12 to 115,
  seed 1; over the 21 runs of the three seeds 1.8 to 6.0 times, median 2.9, on a computer
  that ran other searches in both series, so the like-for-like figure is the 3.3 to 3.4
  times above). E and O improved by 0.65% and 0.86%, J, K, M and N by 0.03 to 0.06%, I not
  at all; with seed 2 the design K is 0.03% worse than that of 0.4.0.
- **README: the time to the quality of Ngene, measured again.** For the three designs of
  the section "Time to the same D-error on one computer" version 0.6.0 reaches the best
  D-error that Ngene found in an hour after 1.6, 0.67 and 2.1 seconds (medians of three
  seeds; 1.8, 0.79 and 3.0 with version 0.4.0 in the same series), where Ngene needed
  1,403, 1,847 and 3,302 seconds. The whole default call takes 214, 89 and 28 seconds
  (90, 37 and 18 with 0.4.0).
- **The search no longer takes two different choice tasks for the same one.** The search
  recognises a repeated task (and the mirror image of one) by a number computed from its
  levels. Until 0.5.0 that number was a hash value with weights below 2^20, which two
  different tasks shared about once in ten million pairs. A move that would have created a
  task with the hash value of another row of the design was then left out as if it
  repeated that row. It never admitted a repeated task; the search only missed moves that
  it was allowed to make. The number is now exact (`dd_rowkeys`: the task read as a number
  in a mixed radix; two such numbers in one complex value above 2^51 possible tasks), so
  two tasks have the same key only if they are the same task. That holds as long as the
  columns fit into the two numbers, each column as a whole and in their order: 30 columns
  of 10 levels or 14 of 100 do, 15 columns of 100 levels (1e30 tasks) do not, so the limit
  is not a number of possible tasks (two numbers hold at most about 5e30). Beyond it a
  task is recognised by two hash values, a note of the result says so, and the search can
  again miss a move (two different tasks share the values with a probability of about
  1e-15). The same keys serve the row exchange, the exhaustive method and `dd_dups`. Found
  by the Python port of the search, which compares rows by exact codes.
  How much it mattered: in 60,000 looks at a column of designs with 18 to 24 rows no
  collision occurred, and all 84 searches of the comparison set of `tests/bench_speed.m`
  and the seven of its timing set return the same designs as before, bit for bit. For 60
  rows in 15 columns one look in about 530 met a collision. Of 24 searches of that size (4
  starts, 60 rounds, seeds 1 to 24) all met some (1 to 92 looks of about 8,400), 7 took
  another path, 6 of these returned the same design and 1 another one (objective 0.14%
  higher than that of the old search; which of the two is better is chance). Designs of
  that size made with earlier versions are valid and as good; a search repeated with the
  same seed can return another design of the same quality.
- **`models(m).panelIntegration.se`, and `simulationSE` in `DCE_RESULT`,** hold another
  figure: the noise of the reported panel criterion, measured by repeating the evaluation
  (see below), in place of the delta-method diagnostic of 0.5.0.
- **Runs with a panel mixed logit take longer**, by two repetitions of the final
  evaluation: default design runs of the panel test specifications took 4 to 19% longer
  where the choice sequences are listed, 29% longer for a small design with 8000 simulated
  respondents (a second run of that design, with four repetitions, took 106% longer, which
  is 53% when scaled to two repetitions: an estimate, not a measurement) and 18 to 24%
  longer with Bayesian priors (on one or two threads).
  `dce_evaluate` of a panel model takes about three times as long (one evaluation and two
  repetitions). `EvalNoiseReps = 0` switches the repetitions off.
- **Reports, workbooks and `DCE_RESULT` have more lines and fields** (S-error, C-error,
  willingness to pay, simulation noise), and the result of a specification without a
  recognisable cost coefficient has one more note.

Faster:

- **The inner loop of the search is faster and returns the same designs.** The loop
  (`dd_localsearch`, `dd_rowexchange`, `dd_kick`) does the same arithmetic with far fewer
  statements. How much that gives depends on the problem, so here are both measurements.
  On the timing set of `tests/bench_speed.m` (one performance core of an Intel Core
  i9-13900KS, one thread, medians of six interleaved runs, second run of a session) the
  search itself for a multinomial logit with fixed priors takes about half the time (2.3
  times faster for 24 rows and two designed alternatives, 2.2 times with constraints, 2.1
  times for 60 rows and three designed alternatives, 1.8 times for 18 rows and three
  labelled alternatives); with Bayesian priors it is 1.3 times faster, with a panel mixed
  logit 1.2 times. Whole runs of `dce_design` gain less where blocking and the evaluation
  of the final design take a large part of the time (60 rows in 10 blocks: 1.5 times;
  panel models: no measurable change). Whole runs on the C-error or S-error with fixed
  priors are 1.3 to 1.7 times faster.
  On five specifications of real studies under Ngene's conventions (E, I, K, N and O of
  the comparison in the README; 960 rounds, the old and the new loop in turn in one
  process with the same seed, one thread of a performance core of the same computer) the
  whole run was 1.19 to 1.98 times faster (K 1.19, E 1.35, I 1.41, O 1.89, N 1.98), with
  the same objective and the same number of evaluated moves; on a Linux computer (Intel
  Xeon W-2245) 1.22 to 2.02 for the same five, and on a third computer 1.4 for the two
  largest such designs (J and M). The documents therefore do
  not promise "twice as fast" in general. Together with the 960 rounds a default run for a
  multinomial logit with fixed priors takes longer than in 0.4.0, not shorter (see above).
  Designs, objectives and numbers of evaluated moves are identical to those of the code
  before the change in 72 of 72 searches compared (24 specifications, three seeds each).
  Searches on the A-error, the C-error, the S-error and with the Laplace surrogate use the
  same loop with the general criterion functions: 78 of 78 searches on the C-error, the
  S-error, their sums with the D-error and with correlated priors (26 specifications,
  three seeds) return the designs of the code without the faster loop.
  What changed inside: for problems with at most 100,000 possible choice tasks all tasks
  are evaluated once, and the search reads their feasibility and information from that
  table (`dd_fastplan`); the D-error and its gradient have versions without the overhead
  of the general functions (`dd_dfast`, `dd_dgrad`, `dd_ldfast`), which return the same
  numbers bit for bit and are used only for a model whose own criterion is the D-error and
  that is not the Laplace surrogate of a panel model; moves are tested against the
  constraints only once their bound says they could improve the design; the dominance
  rules are read from tables of level pairs (`dd_domtab`); the coded regressors of
  single-attribute terms are filled in at once (`dd_xplan`). The tables hold five bytes
  for every pair of levels of an attribute, so they are limited to two million pairs in
  all; for an attribute with more levels (about 1,400 in each of two alternatives) the
  rules are worked out task by task as before 0.6.0, with the same answers.

New:

- **C-error and S-error as criteria.** `criterion = 'c'` minimises the C-error: the sum of
  the variances of the willingness-to-pay ratios `-b / b_cost` for one replication of the
  design, by the delta method. `criterion = 's'` minimises the S-error: the number of
  replications of the design that gives every parameter of the criterion with a non-zero
  prior a t-ratio of 1.96 (the largest S-estimate). Both work with Bayesian priors, with
  parameters that are known or nuisance, with all three model types and the surrogates of
  a panel model, and with every search method. Both are convex in the information matrix,
  so with fixed priors, and for the mean over prior draws, the search prunes moves with
  the same lower bound as for the D-error. For a median over prior draws (the default for
  these two criteria, next entry but one) the search minimises a stand-in for which the
  first-order value is no bound, so pruning is then a heuristic, as it is for the Laplace
  approximation of a panel model.
  What they cost: on four test specifications (multinomial logit, 24 rows, seed 1) the
  C-error fell by 8.5 to 19.9% and the S-error by 13.3 to 28.8% when they were the
  criterion, and the D-error rose by 10.5 to 26.6%. Each also pays for the other: the
  design for the C-error had an S-error 18% and 34% above that of the design for the
  D-error in two of the four specifications (8.6% and 4.8% below it in the other two), and
  the design for the S-error a C-error 5 to 16% above it. The search on the C-error
  evaluates two to four times as many moves as the search on the D-error, because the
  bound prunes fewer, and took 10 to 35% longer; the search on the S-error took up to 50%
  longer. The S-error is a maximum, so several designs share nearly the same S-error with
  different D-errors. For a panel model both are searched on the Laplace approximation and
  reported from the simulated panel information; one panel specification was tried.
- **`wtp`** (in the specification, or in one model): the cost coefficient, and optionally
  the coefficients in the numerators and their weights. Without it the cost coefficient is
  the only linear coefficient with a cost-like name (cost, price, fee, tax, ...) and a
  negative prior. The unweighted C-error is in squared units of the cost attribute and is
  not free of units: a ratio with a large value dominates the sum. In a test with ratios
  of 125 and 0.15 the design for it raised the relative standard error of the small ratio
  by 58%. `wtp.weights = 'relative'` weights every ratio by `1 / value^2`, with its value
  at the prior means: the C-error is then the sum of the squared relative standard errors
  of the ratios. In the same test both ratios improved by 8%, for a D-error 13.1% above
  that of the design for the D-error (26.6% unweighted) and an S-error of 117 against 52.
  The advice suggests `'relative'` when the criterion is `'c'`, no weights are given and
  the ratios differ by more than a factor of 10 in absolute size.
- **Bayesian priors: the median for these two criteria.** The variance of a ratio grows as
  `1 / b_cost^4` and the sample size as `1 / b^2` near zero, so their means do not exist
  when the prior of a coefficient they divide by (the cost coefficient for the C-error,
  any coefficient of the criterion for the S-error) has a positive density at zero, as a
  normal prior has. A model whose criterion
  is `'c'` or `'s'` is therefore summarised by the median over the prior draws unless its
  `stat` says otherwise, and a note says so; an explicit `stat = 'mean'` is used, with a
  note and, when the mean rests on the largest 1% of the draws, a warning in the advice.
  The search itself does not minimise the median of its draws but, as for every median
  since 0.4.0, the geometric mean of the middle half of them, which is harder to fit to a
  sample; the reported value is the median over the evaluation draws. The two can rank
  two designs differently (draw values 1, 1, 1, 1, 81, 81, 81, 81 have a median of 41 and
  a stand-in of 9; eight values of 20 have 20 and 20), so a design found for a median,
  also by `Method = 'exhaustive'`, is the best one for the stand-in on the search draws,
  not a proven minimum of the reported median.
  For models with criterion `'d'` or `'a'` nothing changes, and the S-error and C-error
  that they report are medians over the prior draws whatever `stat` is. In a test with a
  cost coefficient `N(-0.011, 0.004)` the mean C-error of one design was 2.0e10, 1.1e9 and
  1.4e10 for three sets of 2048 draws (medians 14,108, 14,246 and 14,355) and its mean
  S-error 34,841, 2,186,000 and 108,870 (medians 54.0, 54.5 and 54.8). The design made for
  the mean C-error had a median C-error 41% above that of the design for the D-error, and
  the design made for the mean S-error a D-error 28% above it; the designs made for the
  medians had a median C-error 13% and a median S-error 11% below it, for D-errors 8.6%
  and 10.2% above.
- **A criterion per model** (`model.criterion`). The same model listed twice in `models`
  with two criteria gives a weighted sum of them, each scaled by its own optimum like any
  two models (`weights`, `search.evaluationReference`). In the four test specifications
  the sum of the D-error and the C-error or S-error with equal weights kept 60 to 98% of
  the gain in that criterion for a D-error 1.7 to 7.8% above that of the design for the
  D-error alone. It takes about twice as long (two reference searches, two evaluations of
  the model for every move), and the report and the workbook show the model twice.
- **The S-error and the willingness to pay are always reported**, whatever the criterion
  of the search: `models(m).Serror` with `Sweakest`, and, when a cost coefficient is
  known, `models(m).Cerror` and the table `models(m).wtp` (ratio, value at the prior
  means, standard error for one replication, replications for t = 1.96 on the ratio,
  standard error with the replications of the S-error). With Bayesian priors `SerrorFixed`
  and `CerrorFixed` hold the values at the prior means, `SerrorStat` and `CerrorStat` the
  statistic over the draws. They are in the report, in `DCE_RESULT`, in the exported JSON
  and in the workbook (columns `Serror`, `Cerror`, `SerrorAtPriorMeans` and
  `CerrorAtPriorMeans` of the sheet Models, new sheet WTP). `dce_check` shows the
  criterion and the willingness to pay that the priors imply. When no cost coefficient is
  found, or more than one, a note says so. `result.criterion` is `'d+c'` and the like when
  the models have criteria of their own.
- **Ngene scripts** with `;eff = (mnl,s)`, `(mnl,s(2.58))`, `(mnl,wtp(name))` and `;wtp =
  name(a, b / cost)` or `name(* / cost)` are translated, also weighted sums of measures of
  one model such as `;eff = 50*(mnl,d) + (mnl,s)` (mixing measures in one `;eff` was an
  error). A `;wtp` that no measure uses is ignored as before. Nothing was compared with
  values from Ngene: its manual gives no formula for the C-error, and its Bayesian S-error
  is the largest of the mean S-estimates, not the median used here.
- **Noise of a simulated panel criterion, measured by repeating the evaluation.** The
  criterion of a panel mixed logit is simulated, so it moves with the seed. After the
  final evaluation `dce_design` and `dce_evaluate` (also `dce_full` and `dce_orthogonal`)
  repeat the evaluation of the finished design `EvalNoiseReps` times (default 2) with
  independent draws: the same computation and numbers of draws with the seeds `Seed + k *
  1000003`, so that a repetition is exactly what `dce_evaluate` returns for that seed.
  `models(m).panelIntegration.se` is the standard deviation of these evaluations (the
  reported one included) relative to their mean: the noise of one evaluation of the
  criterion of the model as it is reported, also when the priors are Bayesian. `seFixed`
  is the same at the prior means, `seInterval` and `seFixedInterval` are the 95% intervals
  that the number of evaluations allows (0.52 to 6.3 times the figure with the default,
  0.60 to 2.9 with 4 repetitions, 0.69 to 1.8 with 9), `repetitions` holds the values. The
  report has a line "Simulation noise", `DCE_RESULT` has `simulationSE`,
  `simulationSEInterval`, `simulationSEAtPriorMeans` and `simulationSEEvaluations`, and
  above 1% the advice warns and says what to do. The reported values stay those of `Seed`.
  When a repetition is not finite (with its draws the design does not identify the model)
  there is no figure: `se` and its interval are `NaN`, `simulationSE` is empty,
  `simulationSEEvaluations` and `repetitions` say how many evaluations were made, the
  advice has a warning and the report the line "Simulation noise: not given". The figure
  is not computed from the other repetitions, which
  would make the criterion look exact (for the values 1, 1 and Inf it would be 0).
  What it is worth: with the default of two repetitions the figure is rough (it is below
  half the true value in about one run of five). Checked against the standard deviation of
  `dce_evaluate` over 60 seeds in ten cases, the interval contained it in 95% of 200
  groups of three evaluations (92% of 120 groups of five, 95% of 60 groups of ten). The
  interval assumes roughly normal evaluations: in the case with 8000 simulated
  respondents, whose evaluations have heavier tails, it covered in 84% of 76 groups, so it
  is too narrow there.
- **Comparing panel designs on the same seed.** Two designs evaluated with the same seed
  share this noise only if they are close: for designs that differ in one exchange of two
  levels, 4 to 14% of the noise of a comparison on independent seeds remained; for
  unrelated designs 46 to 87%. Rank unrelated designs with more draws or on the mean over
  several seeds.
- **`dce_simulate(..., 'Estimate', 'mxl')`**: the simulated surveys can be analysed with
  the mixed logit that generated the choices, cross-sectional (`rp`) or panel (`rppanel`),
  with normal, lognormal, uniform and triangular coefficients. Every replication is
  estimated by maximum simulated likelihood (analytic gradient, BFGS and Newton steps
  written in the toolbox, no Optimization Toolbox; quasi-random draws that stay fixed,
  `'Draws'`; starting values at the truth or, with `'StartValues', 'mnl'`, at the
  multinomial logit). The tables keep their columns: truth, mean estimate, bias, empirical
  standard deviation, mean standard error (inverse of the observed Hessian, computed at
  the estimates themselves: where the last Newton steps used the Hessian of an earlier
  point it is computed again at the final one), predicted
  standard error (information matrix of the same model, as `dce_evaluate` computes it,
  with the integration settings of the result that was passed, `result.evaluationOptions`,
  also where they were options of the call that made it),
  power and coverage, now for the means and the spreads `sd(.)`. A spread is reported as
  its absolute value: the estimation can end at either sign, which is the same model,
  although the simulated likelihood of a finite set of draws differs slightly between the
  two. With `'StartValues', 'mnl'` a replication whose multinomial logit cannot be
  estimated starts at the true values all the same, and so does a lognormal coefficient
  whose multinomial logit estimate has the wrong sign. With `'Cost'` and a fixed
  cost coefficient the willingness to pay is the median (for normal, uniform and
  triangular coefficients also the mean) in the population; a random cost coefficient is
  an error. `out.estimation` says what was done: draws, starting values, why replications
  were not estimated, how often a spread came out at zero, the effective number of draws,
  and the estimates and standard errors of every replication. `'Estimate', 'auto'` takes
  the type of the model. `'Parallel'` estimates the replications on a parallel pool. The
  default stays `'mnl'`: results of existing calls do not change.
  What to expect: one hundred replications of 300 respondents who answer 8 tasks, with two
  random coefficients, took 46 seconds on one core (the multinomial logit on the same
  choices 0.4 seconds); 200 replications of 1200 respondents 235 seconds, and of 1500
  respondents with four random coefficients and 2000 draws 701 seconds (measured before
  the Hessian was taken again at the estimates: in a test with six parameters that made
  30 instead of 19 evaluations of the likelihood for a replication and a third more time
  in the estimation, for the same estimates and standard errors that differed by at most
  0.002%). In small samples
  spreads come out at zero: with spreads of 0.3 and 0.4 and 30 respondents in 18% and 34%
  of the replications (1% and 10% with 120 respondents). Weakly identified models lose
  replications: a cross-sectional mixed logit with four random coefficients and 400
  respondents lost 3 of 40, and three of its spreads were at zero in 11% to 32%.
- **`dce_cli(..., 'Simulate', true, 'Estimate', 'mxl')`** passes `Estimate`, `Draws` and
  `StartValues` to the simulation; `simulation.estimated` in `DCE_RESULT` says which model
  was estimated (`"mnl"` or `"mxl"`), and `simulation.estimation` holds the draws, the
  failures and the spreads at zero.
- **Correlated Bayesian priors: `model.priorCovariance`.** A model may hold the covariance
  matrix of some of its parameters, `"priorCovariance": {"names": ["b_q[1]", "b_q[2]",
  "b_cost"], "matrix": [[...], ...]}`. These parameters then have a multivariate normal
  prior around their entries in `priors` (a spread `sd(name)` around its entry in
  `random`). The draws are the quasi-random normal points that independent priors use,
  multiplied by the Cholesky factor of the matrix, so a diagonal matrix gives the draws
  and the D-error of independent `N(mean, sd)` priors bit for bit. The matrix must be
  symmetric and positive semidefinite, which is tested on the whole matrix: a parameter
  with a variance of zero and a covariance that is not zero is an error, as is every other
  matrix that cannot be a covariance matrix. One that is indefinite by a rounding error
  (smallest eigenvalue of its correlation matrix between -1e-6 and -1e-12) is replaced by
  a valid one next to it (the negative eigenvalues of the correlation matrix are set to
  zero and the variances restored; this is not the nearest such matrix in a strict
  sense), and a note says so. `dce_check` shows the
  standard deviations in the table of coefficients and returns the correlations in
  `models{m}.priorCorrelation`.
- **`dce_update(spec, estimates, oldDesign)`: update of a design after a pilot.** The
  estimates of the pilot (a struct, a `.json`, `.csv` or `.xlsx` file, a table, or a
  result of the estimation package DCE) become the priors of the specification: by default
  a Bayesian prior with the sampling distribution of the estimates (with their covariance
  matrix a correlated prior, with standard errors independent normals; `'SEMultiplier'`
  widens them, `'Priors', 'fixed'` uses the estimates alone). The old design is evaluated
  under the new priors, a new design is searched with the old cards as one of the starts,
  and the old cards are kept when the search finds nothing better. The comparison gives
  D-error, standard errors and respondents needed for both designs, at the estimates and
  over the prior draws, with the share of draws in which the new design has the lower
  D-error. Estimates are matched to the coefficients by name (`'Map'` for other names and
  for other units); a name that fits nothing, a coefficient without an estimate and an
  estimate that moves utility by more than 20 over the range of its attribute are errors
  (`dce:update:*`).
  What the review before the release changed here:
  the old cards are kept only with the blocks that the specification asks for (on a tie,
  an old design in one block was returned where two blocks were asked for; it is now a
  start, and a note compares the criteria), and `startUsed` is false with `Method =
  'exhaustive'`, which has no starts.
  Names are matched in three passes over all coefficients, equal names first, then names
  that differ in case, then names that differ in spaces, underscores and brackets; a minus
  sign and a decimal point always count. Before, the estimate `b_q[1]` could go to the
  coefficient `b_q[-1]` and the estimate `-cost` to the coefficient `cost` without a
  change of sign; names that differ in other characters (`b.cost`, `b-cost`) now need a
  `'Map'`, and two candidates for one name are an error.
  A result of the package DCE is refused (`dce:update:results`) when the package marks it
  as not identified, without valid standard errors or not converged (a Newton step above
  0.1 standard errors), when it has no standard error at all, or when it was estimated
  with `RobustStd = 1`, whose `ihess` is the sandwich covariance and not the inverse of
  the Hessian; such results became fixed priors with a note, or priors with the robust
  covariance. A coefficient that DCE estimated in levels is no prior for the mean of the
  logarithm of a lognormal coefficient, nor the reverse (an estimate of -0.02 became a
  median coefficient of -0.98); a lognormal coefficient of DCE, which is positive, needs a
  negative scale in the map for a negative lognormal coefficient; a normal mean and its
  standard deviation need the same scale (`dce:update:map`).
  A covariance matrix of the estimates with a variance of zero and a covariance in its
  row is an error (`dce:update:estimates`).
  With `'Partial', true` the parameters without an estimate keep the covariances of a
  correlated prior among themselves (they became independent priors); their covariances
  with the updated parameters are set to zero, with a note.
  A model name that two models share is an error in `'Model'` (the first was taken), and
  the comparison gives each of two models with one name its own respondents. `draws` has
  `nComparableRespondents`, the draws behind `shareNewFewerRespondents`, and the quantiles
  of the ratio are numbers when draws are `Inf` (the median of 1, 2 and Inf was `NaN`).
  What an update was worth in the worked example (`examples/pilot.json`: 12 cards, four
  coefficients, exact level balance): little. A design made for the true coefficients has
  a D-error 1.7% below that of a pilot design made from one start with rough priors (0.5%
  below one made by the default search). Over twenty simulated pilots the updated design
  gained, at the true coefficients, 1.0 to 1.2% (median) after a pilot of 30 respondents
  and 1.5% after one of 90; after the small pilot it was worse than the pilot design in
  three to five of the twenty cases, by at most 1.5%. Correlated, independent and fixed
  priors gave the same result within this noise, the gain that `dce_update` predicted for
  one pilot was not correlated with the gain at the true coefficients (correlations
  between -0.58 and 0.20 over the pilots), and from a pilot design made with zero priors
  the updated designs needed 3 to 11% more respondents for the weakest coefficient
  although their D-error was lower. After a zero-prior pilot an update can be worse
  because of the dominance rule: such a design had no dominance check, so under the new
  priors it holds dominated alternatives, is not used as a start, and can have a lower
  D-error than any design that keeps the rule. With true coefficients 2.5 times as large
  the updated design was worse than the zero-prior pilot design in 15 of 15 simulated
  pilots (median 1.2 to 1.8%, at most 4.6%); with `dominance = false` it was better in 7
  of the 8 that were run again. `dce_update` says when the old cards break the rules.
  Where level frequencies are free and preferences strong, a design made for the true
  coefficients is worth more: in variants of the example without level balance and
  dominance check, a design made with zero or rough priors had a D-error 29% to 123% above
  that of a design made for the true coefficients (no pilots were simulated there).
- **`dce_cli(spec, folder, 'Update', estimatesFile, 'Start', oldDesignFile)`** does the
  same from the command line. It writes the files of the design to field (the new one, or
  the old cards when they were kept), `<name>_spec.json` (the updated specification) and
  `<name>_update.txt` (the summary), and `DCE_RESULT` has the field `update` with the
  priors before and after and the comparison.
- New example `examples/example_6_update_after_pilot.m` with
  `examples/pilot_estimates.json`. New internal functions: `dd_critvec`, `dd_wtp`,
  `dd_costnames` (criteria), `dd_evalnoise` (noise), `dd_mxlsetup`, `dd_mxlloglik`,
  `dd_mxlfit` (simulated log-likelihood of the mixed logit with its gradient, and the
  estimator), `dd_quant` (quantiles of the comparison after a pilot). Self-test sections 8
  to 11, and section 14 for the corrections after the review of this version.
- `result.search.schedule.seconds`: the seconds spent in the main search (all its stages),
  next to `result.search.seconds` for the whole of `dce_design`.
- `tests/bench_speed.m`: a timing set of seven specifications with fixed starts and
  rounds, and a set of 28 quick searches that covers every branch of the search, to
  compare the designs before and after a change of the search. Self-test section 12,
  "speed of the search": the quick paths against the general functions bit for bit, the
  local search with and without them, exact row keys, and four fixed searches whose
  designs are pinned, so that a change of the inner loop cannot alter designs unnoticed.
  The pinned check passes for the pinned search bit for bit (design, number of evaluations
  and objective: the pinned design with another objective fails), for another path to the
  pinned objective, and for another design that is at most 1% worse; in the last two cases
  its detail says that the search differs, which can happen on another processor or
  numerical library.
- **`dce_cli`**: `Truth`, `Data` and `Model` (or `SimModel`, next to `Update`) reach the
  simulation, and a `Seed` given in the call is also the seed of the simulation. With
  `'Data', true` the simulated choices are written to `<name>_simulated.csv`
  (`files.simulated`). `Data`, like `Simulate` and `Check`, takes `true`, `false`, 1 or 0;
  other numbers were taken for `true` and are now `dce:options:value`. Every model in
  `DCE_RESULT` has `stat`, the statistic over the prior draws that its values are.
- `result.evaluationOptions`: the integration settings behind the reported values
  (`DrawType`, `EvalRandomDraws`, `EvalPanelDraws`, `EvalPanelRespondents`,
  `PanelIntegration`, `PanelExactMax`), for `dce_simulate`.
- Documentation: `README.md` lists the options of `dce_simulate`, `dce_update` and
  `dce_cli`; `SPEC.md` has the criteria, correlated priors, the file with the estimates of
  a pilot and the results of `dce_simulate` and `dce_update`; `AGENTS.md` has the choice
  of the criterion, the willingness to pay, the noise figure, the simulation with the
  mixed logit, the update after a pilot as step 9 and the new error identifiers.

Fixed:

Most of these defects were found when the toolbox was ported to Python, the first six
entries by the review of 0.6.0 before its release. No design, D-error or other number of a
specification that worked changes, except in the first two entries, where a value was
wrong; what changes otherwise are errors, messages, notes and the cases named here.
Self-test sections 13 and 14 have one check for each correction.

- **Several models and `constants = false`: what is a constant is decided model by model**
  (since 0.4.0 or earlier). The constants of all models were one list of names, so a name
  that is a constant in one model was also taken out of the criterion of a model in which
  it is the coefficient of an attribute. The D-error of that model was then computed over
  its other coefficients only: for a model with `bx*x + bp*p`, next to a model in which
  `bp` is a constant, 4.7063 (the variance of `bx`) instead of 1.2013, which is what the
  model gives on its own and what the information matrix gives by hand. The same name
  could not be the cost coefficient (`wtp`, `'Cost'` of `dce_simulate`). Affected: only
  specifications with `constants = false` (also Ngene scripts translated with `'Emulate',
  true`, and without `;con`) and a name that is a constant in one model and not in
  another; the criterion of every other specification is computed from the same
  parameters as before.
- **A choice probability below the smallest number no longer wipes out the information of
  the design** (since 0.4.0 or earlier; `rp` models, and panel models evaluated with
  `PanelIntegration = 'prior'`, which includes every panel model without random
  coefficients). A task in which an alternative is all but certain not to be chosen
  (utilities more than about 745 apart) made the information matrix `NaN` through 0/0, and
  the whole design "not identified", although the other tasks identify the model. Such a
  task now adds what it is worth, nothing: a design with one coefficient of -1 and the
  levels 1, 1000 and 1001 against an alternative with utility 0 has the D-error 5.0862 (e
  + 2 + 1/e, the information of its first task) in all three model types, and a design of
  six tasks with two coefficients, two of the tasks of this kind, has the D-error of the
  multinomial logit and of its other four tasks, 1.9361, where `rp` and `rppanel` gave
  `Inf`. Nothing changes for a design whose information was a number. When every task is of this kind the design is
  still not identified, with the note on certain choices.
- **Three or more interchangeable alternatives: the check before the search refused
  designs that exist** (since 0.4.0 or earlier). A task repeats another when one exchange
  of two alternatives turns it into the other, so the three rotations of a task are no
  repeats of each other (SPEC.md, `mirror`). The check counted the feasible tasks as if
  every order of the alternatives were a repeat, and stopped with `dce:search:infeasible`
  ("Only 1 distinct choice tasks ...") for a design that the search would have found. With
  more than one pair of interchangeable alternatives it now counts every feasible task,
  which is never too few; the count in the advice is the same. One pair is counted as
  before.
- **Options that are counts** (`Restarts`, `Kicks`, `PanelPolish`, `Extend`,
  `CandidateMax`, `Seed`, the numbers of draws) refuse `Inf`, which passed the test and
  ended in an error of MATLAB or a search without end; `PanelRespondents` and
  `EvalPanelRespondents` must be whole numbers (since 0.4.0 or earlier).
- **`dce_simulate`**: a model name that two models share is an error in `'Model'`; the
  first of them was taken (since 0.5.0).
- **A mixed logit without random coefficients**: `dce_evaluate` of an `rp` or `rppanel`
  model with one coefficient and none random stopped with an error of MATLAB (since 0.4.0
  or earlier), and `dce_simulate(..., 'Estimate', 'mxl')` of a panel model without random
  coefficients did (0.6.0); both work and give the values of the multinomial logit.

- **Ngene scripts: a bracket that is not closed no longer changes a rule.** `;reject: (a.x
  = 30 and b.x = 30` was translated as `(a.x == 30 & b.x == 3)`: the last character was
  dropped and the script compiled to another rule. A `(` or `[` without its closing
  bracket, a closing bracket without an opening one and brackets closed in the wrong order
  are now `dce:ngene:syntax`, in every property, with the text of the rule or property.
  This also stops `;model(M1: ...` (a label that is not closed) and `b[-0.05 * x[1,2,3]`
  (a prior that is not closed), which were translated to a model without attributes.
- **Ngene scripts**: `;alg = all` is refused as intended (the test never matched); `;fact
  ;rows = all` with a nesting `;cond` translates instead of stopping in MATLAB; with
  `'Emulate', true` a rule on two attributes of one alternative that also names a scenario
  variable, or an attribute that does not exist, is translated with a note instead of a
  MATLAB error, an attribute with one level gets no level counts (the compiler refused
  them), and rules that allow nothing give no `NaN` counts. `;rows = 1,2` was read as 12
  rows and is now an error; levels `x[0:inf:1]` and an alternative named `1` are errors of
  the translator, not of MATLAB. A script with line ends of CR alone is read (a `?`
  comment used to swallow the rest of it).
- **`dce_simulate(..., 'Data', true)`** returned a table error when a block had one
  respondent or one task; it returns the choices.
- **Coefficients that no design can tell apart** (`dce_check`, `dce_design`): an exact
  dependency whose weights are whole numbers only after multiplication (3 and -2) now
  stops the search like any other; a dependency between regressors of very different size
  (a level of 20 million next to a constant) names all its coefficients and stops the
  search, where it named one coefficient and was a warning; regressors of the order 1e17
  no longer stop the check with a MATLAB error; a model whose feasible tasks give fewer
  observations than it has coefficients is reported in the advice.
- **Panel model without random coefficients**: choice sequences that must be simulated
  raised `dce:panel:draws` although the respondents were there. A note says that
  `PanelIntegration` has no effect for such a model, and the advice no longer warns about
  draws that are not used.
- **Priors that make a choice certain** (a utility difference above about 700, as a rule a
  prior in the wrong unit) gave an information matrix of `NaN` and "not identified"
  without a reason. The numbers are unchanged; a note of the result and the advice now say
  in which task the utilities differ by how much, also when the difference is smaller and
  the matrix is merely singular (above 36).
- **`dce_full`**: `spec.blocks` is checked before it is used (text stopped MATLAB, 0 and
  0.5 silently meant no blocks); the option `Block` is honoured; the messages for a
  fraction above `MaxRows`, for a fraction of the raw factorial and for `MaxRows` that is
  not whole fit the case; `'Constraints', NaN` is `dce:options:value`.
- **`dce_orthogonal`**: `spec.rows` and `spec.blocks` are checked before they are used
  (`dce:spec:rows`, `dce:spec:blocks`; negative, fractional and `NaN` rows were accepted);
  `Tries`, `Orders` and `MaxRows` of `Inf` are refused, because the search then has no
  end; the option `Block` is honoured; notes say that a first model other than a
  multinomial logit ranks the row orders by the constraints only, and that another `Seed`
  can find an array that a search missed. `dce_check` and the check mode of `dce_cli`
  refuse a sequential orthogonal design whose alternatives differ in their numbers of
  levels, as the construction does.
- **`dce_block`**: the table of candidates and `search.restartPsi` show the Psi that
  `out.Psi` reports (99.9999988 stood next to 100 for the same blocks); `Restarts` and
  `Iterations` that are no whole numbers are `dce_block:options`.
- **Advice**: `dominance = 'off'` counts as `false`; the measured speed behind the
  predicted time of an exhaustive search is the fastest of five timings after a first
  call, so that it no longer jumps by powers of ten on a busy computer; a share that is
  not exactly 0 or 100 per cent is never printed as such ("2939 of them feasible (0.2%)",
  "under 0.1%", "over 99.9%"), also in `dce_check`, the report and the messages of the
  search.
- **Report**: with all correlations zero the line reads "0.00 (no two columns are
  correlated)" instead of naming one column twice.
- **Export**: an infinite number on any sheet of the workbook is an empty cell, and the
  sheet Notes lists the columns (`writetable` stores 65535 for `Inf` and `-Inf`; only the
  criteria of the sheet Models were guarded).
- **`dce_evaluate`**: a `Block` column of ones no longer adds `blocks = 1` to the
  specification, so an exported design without blocks that is evaluated again from its
  file keeps its `specHash`.
- **Search**: level frequencies that force a repeated task are named as the cause, with
  what to change; the message used to read "100.0% are feasible (excluded by: )". `Method
  = 'exhaustive'` no longer raises the `MaxTime` error when the limit passes while the
  last designs are evaluated. A design with a single design column is searched: without
  the table of all tasks the local search computed no row of such a design and made no
  move (the case needs level frequencies with room, where the row exchange made up for it
  in `dce_design`; `Method = 'swap'` returned the start).
- **`dce_cli`** with `'Simulate', true` refused `Truth` and `Data`, took `Model` for an
  option of the update, and always simulated with seed 1 (see "New").
- **`dce_readngd`**: a byte order mark no longer hides the column `Design`; the number of
  the design is checked, also for a file without that column, and the error says which
  designs the file holds; a column name twice or a name that a table cannot have is
  `dce:ngd:format`; line ends of CR alone are line ends.
- Four sentences of the documents that were wrong: the row `Restarts` of the options table
  and the paragraph on blocks in `README.md`, the paragraph on the full factorial in
  `SPEC.md`, and the identifiers of `dce_block` in `AGENTS.md`, which were missing.

Removed:

- The delta-method figure that 0.5.0 put into `panelIntegration.se`. Against the spread
  over 60 seeds it was 0.4 to 1.2 times the true figure where the choice sequences are
  listed (it left out the noise of the sequence weights, and it halved when one block was
  listed four times, although the relative noise is then the same), 1.1 to 1.4 times where
  respondents are simulated, and for a Bayesian value it described the wrong quantity
  (0.15 and 0.74 times its noise in two cases).

## 0.5.0 (2026-12-31; not released on its own, part of the release of 0.6.0)

Results that change for the same specification and seed:

- **Panel integration by importance sampling.** When all sequences are listed,
  evaluation automatically raises the draw count to use available points, up
  to 2,048 per set for the automatic increase. Larger requested counts stand.
  In a 16-sequence example the relative range across six row orders fell from
  1.20% to 0.20%. One estimate changed from 0.33684 to 0.33942 against a
  20,000-draw reference of 0.33949. Effects depend on the design. This can
  change information, criteria, precision, candidate rankings and chosen cards.
- **`altLevels` for an attribute with one level in `attributes`** are used. They were
  ignored without a word: the attribute stayed a constant in every alternative.
- **A status quo named in a `dominance` list** is compared with the designed
  alternatives: both directions of dominance and identical profiles are excluded.
  Such a list had no effect on alternatives without designed columns.

New:

- **`dce_check` reads every coefficient back in one sentence** (level, base level, prior,
  and by how much the prior moves utility over the range of the attribute; field
  `reading`), and the advice warns about a prior that moves utility by more than 6 over
  its range (units), a positive prior of a cost-like coefficient (sign), constants that
  are kept out of the criterion, and coefficients that no design can tell apart. The
  last are named with the combination of regressors that is the same in every
  alternative. `dce_design` stops with that message before it searches where all feasible
  tasks were listed and the dependency is exact; otherwise it is a warning. Coefficients
  taken as known and models with zero weight are left out.
- **`dce_cli(spec, '', 'Check', true)`**: the same as JSON (`mode`, `models.reading`,
  `warnings`), without a search and without files. `DCE_RESULT` of a design run has
  `warnings`, `sampleSize` and, for panel models, `simulationSE`.
- **`result.sampleSize`**: respondents for a t-ratio of 1.96 on every parameter with a
  non-zero prior (replications of the design times the blocks), with the weakest
  parameter; also a line of the report.
- **`dce_simulate`** and `dce_cli(..., 'Simulate', true)`: simulated respondents answer
  the design and a multinomial logit is estimated on their choices: bias, standard
  errors, power and coverage for a number of respondents, the distribution of the
  willingness to pay (`'Cost'`), true coefficients other than the priors (`'Truth'`),
  and the simulated choices as data (`'Data'`), also drawn from a mixed logit.
- **Simulation error of a panel D-error**: `models(m).panelIntegration.se`, a rough noise
  diagnostic for the D-error at the prior means relative to its value, in the report, in
  `DCE_RESULT` and, above 1%, in the advice. It can miss error from simulated
  sequence weights and dependence from shared draws. Check close comparisons
  across paired seeds and increased effective draw counts.
- **Advice** flags dominance in either direction and identical profiles against
  a fully specified fixed alternative under default settings.
- **`tests/ai_tasks`**: 26 requests as a researcher writes them, each with a gold
  specification, and a checker for what an AI agent delivers.
- **Option `Schedule = 'adaptive'`** (with `Extend`): the rounds of the search go to the
  four best starts in batches, and the search ends when two chains have reached the same
  objective (`result.search.schedule.agreed`). The default remains `'halving'`, the
  search of version 0.4.0: for the 15 designs of the comparison with Ngene and seeds 1
  to 3 the cards were the same as with version 0.4.0. This does not cover all
  specifications (see the first item for panel models with few choice sequences). In the
  comparisons, made with an earlier version of the option and without equal budgets, the
  adaptive schedule gave designs of similar quality and evaluated 1.2 times as many moves
  at the median of 28 designs. Tried on five designs and ten seeds and not taken, because
  they gave no better designs while evaluating a fifth to two fifths more moves: 48 starts
  instead of 12, and perturbations of three or five exchanges. Tried on fewer designs and
  not taken: perturbations that grow while a chain does not improve, moves to designs that
  are exactly as good, and perturbations that replace whole tasks. More rounds (`Kicks`)
  do help where the search has not converged.

Fixed:

- Values of the wrong type in a specification (`"blocks": "3"`, `"fixed": {"sq": 0}`,
  `"unique": "false"`, `"dominance": [1, 2]` and others) are `dce:spec:*` errors that
  name the field. They were MATLAB errors without an identifier, or were read as
  something else (`"weights": "1"` as 49, a numeric dominance list as "no dominance
  check").
- An attribute may have the name of a MATLAB keyword (`end`).
- `dce:search:infeasible` without any constraint says that the levels give too few
  distinct tasks; it said "excluded by: )".
- The AI guide (`AGENTS.md`) describes the route from a description of the study to the
  cards and lists the mistakes that pass without an error.
## 0.4.0 (2026-12-30)

Results that change for the same specification and seed: **`dce_design` finds other,
as a rule better designs**. The D-errors reported for a given design are the same as in
0.3.0, except those of panel models with simulated respondents (more respondents, see below).

- **Search.** The best random starts are now developed further by iterated local search:
  two random exchanges, a new local optimisation, and the better design is kept
  (`Kicks`, default 240 rounds for the best start, 60 with a panel model, 24 with Bayesian priors or
  cross-sectional mixed logit; `KickSize` 2). Until 0.3.0 every start got only 3 (1) rounds, and a longer search
  meant new starts.
- **Faster local search.** The gradient of the criterion ranks all moves of a column in one
  matrix product, and only promising ones are evaluated in full. For the D-error and the
  A-error it is also a lower bound, which tells at the end of the search which moves could
  still help. The information of tasks that have not changed is kept between rounds.
- **Panel mixed logit.** The search uses a Laplace approximation of the panel information
  (`PanelSurrogate = 'laplace'`, new default; `LaplaceDraws`). The multinomial logit at the
  prior means, used until 0.3.0, can order designs very differently from the panel criterion
  when the coefficients vary widely between respondents. The best designs are improved by
  exchanges within blocks and compared on the same approximation, which has no simulation
  noise. The second stage on the simulated panel criterion (`PanelPolish`) is off by default
  with the new surrogate. `'PanelSurrogate', 'mnl'` restores the old panel search.
- **Bayesian priors.** The search replaces a median over prior draws by the geometric mean of
  the middle half of the draws; the median of a few hundred draws is easily lowered for these
  draws only. The best design is optimised once more on a larger sample of prior draws, and
  the choice among the final designs is made on draws that the search has not used. Where a
  few draws dominate the mean D-error (wide priors), a longer search runs on 4096 draws.
- **Ngene scripts with `'Emulate', true`.** Attributes tied together by `;cond` get, as in
  Ngene, the level counts that follow when their allowed combinations occur equally often,
  instead of bounds of 0.5 to 1.5 times the balanced count. The comparison with Ngene in the README of
  0.3.0 used those bounds, which let the new designs E and K depart further from level
  balance than Ngene's and kept design G closer to it.
- **Reported panel D-errors** use 8000 simulated respondents instead of 2000 (2000 for each
  prior draw of a Bayesian model) where the choice sequences cannot all be listed. Their
  simulation noise was larger than the differences between good designs.
- **Level counts for one alternative.** `frequency` accepts a struct under the name of an
  alternative, for example `"price": {"altB": {"exact": [4, 6, 8]}}`.

New: `result.search.startKicks` and `result.search.laplaceStage`; the advice on the search
compares the starts that were developed further; more self-test checks (the gradient and its
bound, the local optimum, the Laplace approximation against the exact panel criterion).

## 0.3.0 (2026-12-26)

Results that change for the same specification and seed:

- **Lognormal random coefficients.** The dominance check, `maxProb`, the search for
  panel models and the blocking information used `m`, the mean of the underlying
  normal, as if it were the coefficient. They now use the coefficient at the prior
  mean, ±exp(m). Designs generated for such specifications can change; the D-errors
  reported for a given design do not. Some specifications that stopped with
  `dce:search:notIdentified` now work.
- **Attributes in large units** (levels from about 1e6 next to 0/1 attributes) are no
  longer reported as not identified, and panel D-errors with prices in units of about
  1e8 are right (they were up to 1.8 times too large). A model that is not identified is
  still reported as such, whatever the units.
- A dummy or effects coded attribute whose `altLevels` contain a level that is not in
  `attributes` is an error (`dce:spec:altLevels`); it was coded like the base level.
- **Constraints that were not applied as written.** Designs made with them can hold
  tasks that the rule excludes, with `constraintsOK` true: check them with
  `dce_evaluate`, or generate them again. This concerns `reject` / `require` with a
  product or ratio of two attributes (`a.cost / a.size`; most of them were refused);
  rules that name a level of a range such as `0.1:0.1:0.5` or `x[0:1:0.1]`, where 0.3
  was 0.30000000000000004 (without such a rule these ranges give the same tasks as before);
  and constraints of Ngene scripts that mix `or` and `and`
  (Ngene reads them from left to right) or compare a sum with a set.
- **Dominance check and fixed levels.** An attribute that is fixed at different levels in
  two compared alternatives, or fixed in one of them, now counts. So does an attribute that
  only one of two alternatives in a `dominance` list (starred ones in an Ngene script) has:
  it adds nothing to the utility of the other, and a note names it. Before, such attributes
  were ignored: tasks that are genuine trade-offs were excluded, and a dominated task was
  accepted where the ignored attribute alone decides (two levels of another attribute with
  equal priors).
- **Ngene scripts with two different priors for one parameter** use the first one, as
  Ngene does. The last one was used, without a note.
- **Blocks.** Sequential orthogonal designs with blocks are balanced in every
  alternative, not only in the first. Sequential designs, with or without blocks, no
  longer take a row order that does not identify the model because it has fewer dominated
  tasks. Full factorial and orthogonal designs whose blocks
  have fewer tasks than the cost has levels get the lowest and highest cost in every
  block where that is possible, like efficient designs; so does `dce_block` with
  `'Extremes'` together with `'Groups'`.
- **`Method = 'exhaustive'` with `unique = false`** also evaluates designs with repeated
  tasks.
- **Reported numbers** (the design and its D-error are the same): standard errors,
  t-ratios and sample sizes with `excludeMode = 'known'`, which were too large; the number
  of respondents of panel models with `panelUnit = 'design'` and blocks, which must not be
  multiplied by the blocks; information shares and D-errors without one block after the
  second stage for panel models; the upper bound on Psi for blocks of unequal sizes; the
  number of avoidable absent levels.

Everything else gives the same designs and numbers as 0.2.1.

Fixed:

- `dce_design` runs without the Parallel Computing Toolbox.
- Sequential orthogonal designs with a mixed logit as the first model.
- Evaluating a design table or an exported csv: levels such as 1/3, names that differ
  only in case, a missing column (now an error), scenario variables as Ngene lists them,
  attributes called `Block`, `Task` or `Alternative`.
- Checks and error identifiers for `Parallel`, `Verbose`, `Tries`, `Orders`, `MaxRows`,
  `Constraints`, `Formats` and for design files that do not exist.
- Without the Statistics and Machine Learning Toolbox the result says that Halton draws
  were used.
- A random start that cannot be built under tight constraints is left out and counted in
  the notes; it ended the whole search. The search gives up when the first third of the
  starts, at least four, all fail. A valid starting design is always used, also
  when feasible tasks are too rare to be found at random.
- Panel models with few rows (four parameters from three binary choices per respondent)
  are no longer refused: rows x (alternatives - 1) limits the means only, and all
  parameters together the number of possible choice sequences, given the sizes of the
  blocks. A panel model with a single coefficient no longer crashes.
- Errors instead of a silent misreading: two comparisons in a row in a constraint
  (`20 <= a.cost <= 40` excluded nothing), priors with a decimal comma ('0,3' was read as
  3), an empty `'Evaluate'` or an `'Overwrite'` given as text in `dce_cli` and
  `dce_export`, an unknown `'Select'` in `dce_block`, a `Checkpoint` in a folder that does
  not exist, and Ngene scripts in which only some alternatives copy an attribute (`x[x]`).
- Random parameters in an Ngene script for an mnl design enter with their means; the note
  that says so is now written.
- The workbook leaves the D-error of a model that is not identified empty (it showed
  65535) and explains it on the sheet Notes.
- A search that `MaxTime` ends between two kicks says so.
- Advice: the number of possible designs of large problems, when an exhaustive search is
  recommended and how long it takes, the median of the other parameters, blocks with
  fewer tasks than levels, priors that leave the sign open. `dce_advise` accepts
  specifications for full factorial and orthogonal designs.
- Notes on dominated tasks and on the number of rows in orthogonal designs.

New:

- `dce_export` and `dce_report` return full paths and print one line per file,
  `<what> saved to: <path>` (last: `Results saved to: <...>.xlsx`); `'Verbose', false`
  silences `dce_export`.
- `dce_cli`: `'Verbose', 1` or `2` shows the report and the progress; existing output
  files are reported before the search; the line `DCE_RESULT` is plain ASCII.
- More self-test checks; `tests/run_tests.m` leaves the caller's workspace alone.
- `AGENTS.md` says how an AI agent gives the user links to the files, and `CLAUDE.md`
  points to it.

## 0.2.1 (2026-11-21)

The state described in [FEATURES.md](FEATURES.md).
