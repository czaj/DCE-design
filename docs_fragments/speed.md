# Work stream `speed`: text for the documentation

Numbers: one performance core of an Intel Core i9-13900KS, MATLAB R2026b, one thread, medians of
six interleaved runs of `tests/bench_speed.m` (cases and options are in that file) with the code
before and after. The factors below are for a second run in the same MATLAB session; a first run
gives 2.7, 2.1, 2.0 and 2.0 for the four cases with fixed priors.

## CHANGELOG

Under "New" of 0.5.0 (no results change):

- **The search is faster and returns the same designs.** The inner loop of the search
  (`dd_localsearch`, `dd_rowexchange`, `dd_kick`) does the same arithmetic with far fewer
  statements. For a multinomial logit with fixed priors the search itself takes about
  half the time (2.3 times faster for 24 rows and two designed alternatives, 2.2 times with
  constraints, 2.1 times for 60 rows and three designed alternatives, 1.8 times for 18 rows
  and three labelled alternatives); with Bayesian priors it is 1.3 times faster, with a panel
  mixed logit 1.2 times. Whole runs of `dce_design` gain less where blocking and the
  evaluation of the final design take a large part of the time (60 rows in 10 blocks: 1.5
  times; panel models: no measurable change). Designs, objectives and numbers of evaluated moves
  are identical to those of the code before the change in 72 of 72 searches compared (24
  specifications, three seeds each). Searches on the A-error, the C-error, the S-error and with
  the Laplace surrogate use the same loop with the general criterion functions: 78 of 78
  searches on the C-error, the S-error, their sums with the D-error and with correlated priors
  (26 specifications, three seeds) return the designs of the code without the faster loop, and
  whole runs on the C-error or S-error with fixed priors are 1.3 to 1.7 times faster.
  What changed inside: for problems with at most 100,000 possible choice tasks all tasks are
  evaluated once, and the search reads their feasibility and information from that table
  (`dd_fastplan`); the D-error and its gradient have versions without the overhead of the
  general functions (`dd_dfast`, `dd_dgrad`, `dd_ldfast`), which return the same numbers bit
  for bit and are used only for a model whose own criterion is the D-error and that is not the
  Laplace surrogate of a panel model (the A-error, the C-error, the S-error and the surrogate go
  through the general functions, also next to a D-error model in the same search); moves are tested
  against the constraints only once their bound says they could improve the design; the
  dominance rules are read from tables of level pairs (`dd_domtab`); repeated tasks are found
  from hash values first (`dd_dups`); the coded regressors of single-attribute terms are
  filled in at once (`dd_xplan`).
- `result.search.schedule.seconds`: the seconds spent in the main search (all its stages),
  next to `result.search.seconds` for the whole of `dce_design`.
- `tests/bench_speed.m`: a timing set of seven specifications with fixed starts and rounds,
  and a set of 28 quick searches that covers every branch of the search, to compare the
  designs before and after a change of the search.
- Self-test, section "speed of the search": the quick paths against the general functions
  bit for bit, the local search with and without them, and four fixed searches whose designs
  are pinned, so that a change of the inner loop cannot alter designs unnoticed. The pinned
  check passes for the pinned search bit for bit, for another path to the pinned objective, and
  for another design that is at most 1% worse; in the last two cases its detail says that the
  search differs, which can happen on another processor or numerical library.

## README

### Paragraph for "How it was checked" (after the sentence on `dce_selftest`)

The search has quick paths for what it does most often: a table of all choice tasks for small
problems, and versions of the D-error and its gradient without the overhead of the general
functions. `dce_selftest` checks on every computer that they return the numbers of the general
functions bit for bit and that the local search makes the same moves with and without them, and
it compares four fixed searches with the designs that version 0.5.0 returned before the quick
paths existed (a design that differs but is as good passes with a remark, because another
processor or numerical library can round a sum differently). `tests/bench_speed.m` times seven specifications with fixed starts and rounds
(`bench_speed()`), and runs 28 quick searches through every branch of the search
(`bench_speed('Set', 'designs')`); run the latter before and after any change of the search and
compare the `Levels`, `Objective` and `Evaluations` columns of the two tables.

### Row of the files table (replaces the row of `tests/`)

| `tests/` | `run_tests.m` (all tests), `bench_speed.m` (timing set of the search, and a set of searches to check that a change leaves the designs as they were), `bench_ngene_designs.m` (compare with designs saved by Ngene), `validate_panel_se.py` (optional check of panel standard errors; needs Python) |

### Options table

No new options and no changed defaults.

## SPEC

Row `search` of the result table, addition to the description of `schedule`:

`schedule.seconds` is the time of the main search (all its stages, without the reference
searches of several models, blocking and evaluation); `search.seconds` is the time of the whole
of `dce_design`.

## AGENTS

### Typical run times (one core of a desktop computer)

The table was not measured again for its classes of problems (that needs the studies behind
it). Until it is, add under the table:

These times were measured before the faster search of version 0.5.0. A multinomial logit with
fixed priors now takes between half and three quarters of them (24 rows, 12 starts, 240 rounds:
8.4 s before, 4.1 s now; 60 rows in 10 blocks, 4 starts, 60 rounds: 19.8 s before, 13.7 s now,
of which blocking takes about half); Bayesian priors and panel models take about as long as before.

### Checking the installation (addition)

One check of `dce_selftest` compares four fixed searches with pinned results ("Four fixed
searches return the designs of version 0.5.0, or designs as good"). A search follows the last
digit of sums, so another processor or numerical library can lead it to another design of the same
quality. The check passes when a search is the pinned one bit for bit, when it reaches the pinned
objective by another path (within 1e-9), and when its design is at most 1% worse; in the last two
cases the detail of the check says "this can happen on another processor or numerical library".
On a new computer that text needs no action as long as the seven `speed` checks before it pass.
On the computer on which the search was changed it means that the change alters designs: say so in
the changelog under "Results that change", or undo it. The check fails only for a design more
than 1% worse than the pinned one.

### What an agent that changes the search must do

- Run `bench_speed('Set', 'designs')` (in `tests/`) before and after the change and compare the
  tables: `isequal(T1.Levels, T2.Levels)`, `isequal(T1.Objective, T2.Objective)`,
  `isequal(T1.Evaluations, T2.Evaluations)`. A change that is meant to keep the designs must
  pass all three. The pinned check of the self-test is not enough for this: it also passes for
  a design that differs and is as good, and says so only in its detail.
- A quick path may be used only where it is exact. Today that is a model with criterion `'d'`
  and without the Laplace surrogate (`C.fast.crit{m}` of `dd_fastplan` is empty for every other
  model, which then goes through `dd_crit` and `dd_critgrad` with the criterion of the model and
  its draws).
- Any value that decides a move (the criterion of a candidate, its bound, the sums of the
  information matrices) must come from the same floating-point operations in the same order.
  A sum taken in another order differs in the last bit, and with tied or nearly tied moves
  that changes the design. Calls of `dd_rowinfo` with one task and several prior draws do not
  return the numbers of a call with that task among others (another path of `pagemtimes`),
  and the mean over prior draws of one design does not equal the mean of that design in a
  batch; both are kept as they were.
- No new error identifiers.
