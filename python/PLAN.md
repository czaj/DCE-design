# dcedesign: how the Python package is built

This file describes the package `dcedesign` for those who change it or compare it with the MATLAB toolbox: the decisions behind it, which Python module holds which MATLAB file, the data structures, the random numbers, the tests, and where the two languages differ. How to use the package is in the README of the repository (section "Without MATLAB: the Python package") and in `AGENTS.md`.

Why it exists: an AI agent in a cloud sandbox has no MATLAB, and neither do many researchers. The package needs only `numpy` and `scipy`, reads the same specification, prints the same `DCE_RESULT` line and writes the same files, so that one set of documents serves both languages.

## 1. Decisions

| Decision | Reason |
|---|---|
| Same repository: `python/` holds the package; `SPEC.md`, `examples/`, `tests/ai_tasks/` and `tests/reference/` are shared. One version number for both languages (`dcedesign/_version.py` and `private/dd_version.m`). | A change of the specification format or of a convention is one commit for both languages. |
| Dependencies: `numpy` and `scipy`; `openpyxl` only for workbooks (optional). Python 3.10 or newer. No compiled code. | It installs wherever Python runs. The search in numpy turned out to be fast enough (README, "Speed"). |
| Same interface: `python -m dcedesign spec.json folder [Name value ...]` with the option names, error identifiers (`dce:spec:rows`) and messages of MATLAB. | One `AGENTS.md`, one `search` block in a specification. |
| Public functions have the MATLAB name without `dce_`: `check`, `design`, `evaluate`, `update`, `simulate`, `export`, `report`, `block`, `full`, `orthogonal`, `ngene`, `read_ngd` (`dce_readngd`), `advise`, `selftest`. Options are keyword arguments with MATLAB's names: `dcedesign.design(spec, Seed=3, Restarts=8)`. | Whoever knows one language knows the other. |
| Results are plain dicts with the field names of the MATLAB result struct, in the same order; tables are dicts of columns; no pandas. | The exported JSON has the same structure. |
| Messages are MATLAB's texts, word for word, also where they say "struct" for a JSON object. | One table of errors, and tests that compare messages. |
| Deterministic values must equal MATLAB's to rounding (relative 1e-10 in the tests). A search follows MATLAB's path for the same seed wherever its random numbers can be reproduced. Everything else is compared statistically or by the quality of the design. | A difference that is not one of the known kinds (section 7) is then a defect. |
| No `.mat` file is written; the `.json` file holds the result. | Python cannot write a MATLAB struct usefully. |
| Standard errors of the mixed logit in `simulate` come from the inverse of the observed Hessian at the estimates, as in MATLAB. | The same definition in both languages. |

## 2. History

The package was ported from MATLAB 0.5.0 between 31 December 2026 and 2 January 2027 and then brought to 0.6.0 (960 rounds by default, criteria for the willingness to pay and the sample size, the noise of a simulated criterion, simulation with the mixed logit, correlated priors, the update after a pilot) and to the one correction of 0.6.1. Its version number is that of the toolbox (`private/dd_version.m`), 0.7.0 for the first version that includes it. The files in `port_notes/` were written from the MATLAB source before the port. They describe the MATLAB algorithms, tolerances and messages line by line and are still useful for that; where they propose names or random numbers that differ from this file, this file and the code hold.

## 3. Map from MATLAB to Python

| MATLAB file | Python module | Functions |
|---|---|---|
| `dce_cli.m`, `private/dd_asciijson.m` | `cli.py`, `__main__.py` | `main(argv)`, `cli(spec, folder, *pairs)`, `convert(name, word)`, `check_summary`, `design_summary`, `model_summary`, `update_summary`, `result_line` |
| `dce_check.m` | `check.py` | `check(spec, Verbose=False)` |
| `dce_design.m` | `design.py` | `design(spec, **options)`; `default_effort`, `choose_method`, `block_design`, `laplace_model`, `laplace_criterion` |
| `dce_evaluate.m` | `evaluate.py` | `evaluate(spec, design, **options)`, `read_table(file)` |
| `dce_simulate.m` | `simulate.py` | `simulate(result, design=None, **options)` |
| `private/dd_mxlsetup.m`, `dd_mxlloglik.m`, `dd_mxlfit.m` | `mxl.py` | `mxlsetup`, `mxlloglik`, `mxlfit` |
| `dce_update.m` | `update.py`, `pilot.py` | `update(spec, estimates, old_design=None, **options)`; reading the estimates and matching names: `read_estimates`, `read_map`, `model_indices`, `match_names` |
| `dce_full.m` | `full.py` | `full(spec, **options)`, `full_factorial(L, rows=None)` |
| `dce_orthogonal.m`, `private/dd_orthcols.m`, `dd_oa.m` | `orthogonal.py`, `_oa.py` | `orthogonal(spec, **options)`, `oa_rows`, `orthcols`; `oa(S, Lv, tries, rng)` |
| `dce_block.m` | `block.py` | `block(X, B, **options) -> (y, out)`, `blocking_summary` |
| `dce_ngene.m` | `ngene.py` | `ngene(script, **options)` |
| `dce_readngd.m` | `ngd.py` | `read_ngd(file, which=1, **options) -> (design, script)` |
| `dce_report.m`, `private/dd_saved.m`, `dd_fullpath.m` | `report.py` | `report(result, file=None, Verbose=True)`, `report_text`, `write_report`, `print_report`, `full_path`, `saved`, `sprintf` |
| `dce_export.m`, `private/dd_checkfree.m` | `export.py` | `export(result, folder, **options)`, `check_free`, `default_formats`, `json_value`, `json_text`, `struct_array`, `workbook_sheets` |
| `dce_advise.m`, `private/dd_advice.m` | `advice.py` | `advise(x, **options)`, `advice(C, result=None)` |
| `private/dd_readspec.m`, `dd_spechash.m` | `spec.py` | `read_spec(spec)`, `spec_hash(spec)`, `plain(v)` |
| `private/dd_compile.m`, `dd_specint.m` | `compile.py`, `expr.py` | `compile_spec(spec, evaluating=False, blockSizes=None) -> Compiled`, `spec_int`, `parse_utility`; `compile_expr`, `as_decimal` |
| `private/dd_parseprior.m` | `priors.py` | `parse_prior(v, n, where, is_random=False) -> Prior` |
| `private/dd_wtp.m`, `dd_costnames.m` | `wtp.py` | `wtp_ratios`, `Wtp`, `COST_NAMES`, `looks_like_cost` |
| `private/dd_options.m` | `options.py` | `Options`, `make_options(spec=None, **name_value)` |
| `private/dd_X.m`, `dd_tolevels.m`, `dd_lincols.m`, `dd_regrange.m` | `regressors.py` | `X(model, Dr, tl=None)`, `to_levels`, `values`, `table_names`, `lincols`, `regrange` |
| `private/dd_rowok.m`, `dd_dups.m`, `dd_rowkeys.m`, `dd_iskey.m` | `feasible.py`, `search/_rows.py`, `search/localsearch.py` | `rowok(C, Dr, want_why=False)`, `dups(C, D)`; `RowCheck`, `all_tasks`; `RowCodes` |
| `private/dd_beta0.m`, `dd_betas.m` | `betas.py` | `beta0(model, B=None)`, `betas(model, mu, sg, eta)` |
| `private/dd_draws.m` | `draws.py` | `Draws`, `draws(C, nBayes, nRand, seed, method, nSim, nIS)`, `uniform_points`, `sub_draws`, `draws_from_matlab` |
| `private/dd_logdet.m`, `dd_crit.m`, `dd_critvec.m`, `dd_critgrad.m` | `crit.py` | `logdet`, `logdet_fast`, `crit(It, model, criterion, d, rsub) -> (f, fr)`, `critvec`, `critgrad` |
| `private/dd_rowinfo.m`, `dd_designinfo.m` | `info.py` | `rowinfo(model, X, d)`, `designinfo(C, m, D, y, d, o, rsub=None) -> (It, how, pdg)`, `PanelDiag` |
| `private/dd_panelinfo.m`, `dd_panelis.m` | `panel.py`, `_panelis.py` | `panelinfo`, `all_sequences`, `simulated_sequences`; `panelis`, `split_draws`, `chunk_size` |
| `private/dd_lapinfo.m`, `dd_lapdesign.m` | `laplace.py` | `Lap`, `lapinfo`, `lapdesign` |
| `private/dd_panelpolish.m` | `panelpolish.py` | `panelpolish` |
| `private/dd_evalnoise.m` | `evalnoise.py` | `evalnoise`, `relative_sd`, `criterion_name` |
| `private/dd_mxlcheck.m`, `dd_mxlcompanion.m`, `dd_mxltext.m`, `dd_people.m` | `mxlcheck.py` | `mxlcheck(C, D, y, o)` for `result['mxlCheck']`, `companion(C, spread) -> (model, rule, range)`, `mxltext`, `mxladvice` (the remark of `dd_advice.m`), `people`; the guard is in `design.py` |
| `private/dd_measures.m`, `dd_quant.m` | `measures.py` | `measures(C, D, y, o, draws=None, only=None)`, `rcond`, `quant` |
| `private/dd_result.m`, `dd_certain.m`, `dd_pct.m` | `result.py`, `certain.py`, `pct.py` | `make_result(C, D, y, o, meas)`, `certain`, `pct` |
| `private/dd_identify.m` | `identify.py` | `identify(C, D=None) -> (msg, stop)`, `require_identified`, `rref`, `rat` |
| `private/dd_searchmodel.m` | `search/model.py` | `search_model(C, o)` |
| `private/dd_precheck.m`, `dd_initial.m`, `dd_kick.m` | `search/precheck.py`, `initial.py`, `kick.py` | `precheck(C, has_start)`, `initial_design(C, rng)`, `kick(C, D, rng, n)` |
| `private/dd_localsearch.m` | `search/localsearch.py`, `kernel.py`, `tasks.py` | `local_search`, `SearchCache`, `TaskTable`; the arithmetic on information matrices (`plan`, `criterion`, `moved`, `first_order`, `gradient`); table-based versions of regressors, informations and rules |
| `private/dd_candidates.m`, `dd_rowexchange.m`, `dd_exhaustive.m` | `search/candidates.py`, `rowexchange.py`, `exhaustive.py` | `candidate_pool`, `row_exchange`, `exhaustive_search` |
| `private/dd_search.m` | `search/multistart.py` | `multistart_search(C, o, start=None, *, DR, n_restarts, pool, streams, cache)`, `matlab_streams`, `numpy_streams` |
| `private/dd_err.m`, `dd_version.m` | `errors.py`, `_version.py` | `DceError(ident, message, *args)` with `.identifier` and `.message`; `__version__` |
| `dce_selftest.m` | `selftest.py`, `_selftest_data.py` | `selftest(**options)`; MATLAB's numbers for it, generated by `tests/t1_pins.py` |
| `tests/ai_tasks/check_ai_task.m`, `grade_ai_run.m`, `make_ai_refs.m` | `ai_tasks.py` | `check_task`, `grade_run`, `make_refs`; `python -m dcedesign.ai_tasks` |
| `test_dce_block.m` | `tests/test_b1_block.py` | |
| MATLAB's own functions | `_matlab.py`, `_mrg.py` | `num2str`, `mat2str`, `jsonencode`, `mround`, `make_valid_name`, `MatlabMT`, `halton_points`; `MatlabMRG`, `matlab_generator` |
| (none) | `rng.py` | `stream(seed, purpose, stage, index)` |
| `private/dd_fastplan.m`, `dd_dfast.m`, `dd_dgrad.m`, `dd_ldfast.m`, `dd_xplan.m`, `dd_domtab.m` | none | quick paths of the MATLAB loop that change no number; Python has its own in `kernel.py` and `tasks.py` |
| `dce_dev_reference.m` | none | a MATLAB program that writes `tests/reference/` (section 6) |

A public function has the name of its module: `dcedesign.design` is the function. Inside the package and in the tests import from the module path (`from dcedesign.design import design`, `from .report import report`); `from dcedesign import design` gives the function, not the module.

## 4. Data structures

### 4.1 Conventions

* **Indices are 0-based**: design columns, alternatives, coefficients, levels, terms, prior draws. A design `D` is an integer array `[S, K]` with values `0 .. L_k - 1`. Where MATLAB writes 0 for "none" (`colIndex`, `scenCol`, `colAlt`, `tCol`, `dom.ka`), Python writes **-1**.
* **Labels for people stay 1-based**, as in MATLAB and in the files: `Task`, `Block`, `blocks`, the task numbers and rule codes in `checks['violations']` and `checks['duplicateTasks']`, the codes of `rowok(..., want_why=True)` (0 none, 1 to 5 the rules), and the numbers of models in messages and in the option `Model`. `result['levels']` holds level indices and is 0-based (it is not exported).
* **In `block` the column numbers are 0-based** (`Groups`, `Extremes`, `out['grouping']`, `Level` of `out['counts']`), the labels of the blocks 1-based.
* **Array layout: MATLAB page dimensions move to the front, in the same order.**

  | MATLAB | Python |
  |---|---|
  | regressors `X(J, P, n)` | `X[n, J, P]` |
  | information `I(Pt, Pt, n, R)` | `I[n, R, Pt, Pt]` |
  | prior draws `B(P, R)`, spreads `Sg(Pr, R)` | `B[R, P]`, `Sg[R, Pr]` |
  | random draws `eta(Pr, Rr)`, `etaSim(Pr, nSim)` | `eta[Rr, Pr]`, `etaSim[nSim, Pr]` |
  | `Beta{r}(P, Rr)` (cell over prior draws) | `Beta[R, Rr, P]` |
  | `zIS(Pr, M, 2)` | `zIS[2, M, Pr]` |
  | criterion per draw `fr(n, R)` | `fr[n, R]` |
  | `estimation.estimates`, `standardErrors` of a simulation (parameters by replications) | one row per replication |
  | column vectors `P-by-1` | 1-D arrays `[P]` |

* **JSON conventions of MATLAB hold when a specification is read**: `[5]` is `5`; `null`, `[]` and `""` mean "not given"; an object is never empty in that sense (`compile.is_empty`, `_scalar`).
* **`DCE_RESULT` and the exported `.json` have the shape that MATLAB's `jsonencode` gives**: a list of records with one element is written as that record, so `"models"` is an object for one model and a list for two; the same for `sampleSize`, `columns` and `coefficients`. A reader must accept both.
* MATLAB's `round` rounds halves away from zero (`_matlab.mround`); numpy rounds to even.
* Text formats that appear in names and messages: `_matlab.num2str` (coefficient names such as `b_q[0.5]`), `_matlab.mat2str`, `'%g' % x` (the same as MATLAB's `sprintf('%g')` for finite numbers; `report.sprintf` also writes `NaN` and `Inf` as MATLAB does).
* Options keep their MATLAB names and spelling; they are matched without regard to case.

### 4.2 `Compiled` (MATLAB `C`), `compile.py`

`J` alternatives, `S` rows, `B` blocks, `K` design columns, `M` models, `nA` attributes.

| Field | Type, shape | Content |
|---|---|---|
| `version`, `name` | str | toolbox version; `spec.name` or `'design'` |
| `notes` | list[str] | notes of the specification, then those of the compiler, in MATLAB's order |
| `J`, `altNames` | int, list[str] | |
| `S`, `B` | int | rows, blocks |
| `K`, `colName`, `colAlt`, `colAttr` | int, list[str] `[K]`, int `[K]`, list[str] | design columns: scenario columns first (`colAlt = -1`, name = attribute), then for every alternative its attributes in the order of `spec.attributes` (`'alt.attr'`) |
| `levels`, `LV` | list `[K]` of float arrays `[L_k]` | level values of every column (`LV` is the same list) |
| `L` | int `[K]` | number of levels |
| `attrNames` | list[str] `[nA]` | |
| `colIndex` | int `[J, nA]` | design column of an attribute in an alternative, -1 = none |
| `scenCol` | int `[nA]` | column of a scenario variable, -1 = none |
| `fixed` | dict alt -> attr -> float | fixed levels, also of single-level attributes |
| `base` | dict attr -> float | base level of every attribute |
| `model` | list[`Model`] `[M]` | below |
| `criterion` | str | the criterion of the specification; each model has its own (4.3) |
| `w` | float `[M]` | weights |
| `constantNames`, `constantsIn` | list[str], bool | |
| `balance` | `'strict'` or `'none'` | |
| `lo`, `hi` | list `[K]` of float `[L_k]` | smallest and largest count of every level |
| `rejectExpr`, `requireExpr` | list[str] | |
| `rejectFun`, `requireFun` | list[`expr.Expression`] | `f(D, LV) -> bool [n]` |
| `dom` | list[`Dom`] | pairs for the dominance check: `a`, `b`; per compared attribute `ka`, `kb` (column or -1), `va`, `vb` (fixed level or NaN), `ua`, `ub` (partial utility per level `[L]`, or a scalar for a fixed level), `comp` (bool: the priors rank it) |
| `maxProb` | float or None | |
| `panelUnit` | `'block'` or `'design'` | |
| `unique`, `mirror` | bool | |
| `mirrorPairs` | list[`MirrorPair`] | `ka`, `kb`: columns to exchange |
| `labels`, `globalLevels` | dict | |
| `spec`, `hash` | dict, str | the specification as compiled, its identification |

MATLAB's weights of the row key (`C.hashW`, `C.mirrorW`) have no counterpart: the search compares rows by exact integer codes of several words, for a problem of any size.

### 4.3 `Model` (MATLAB `C.model(m)`)

`P` coefficients, `Pr` random ones, `Pt = P + Pr` parameters (coefficients, then spreads), `T` terms.

| Field | Type, shape | Content |
|---|---|---|
| `name`, `type` | str | `type`: `'mnl'`, `'rp'`, `'rppanel'` |
| `J`, `P`, `Pr`, `Pt`, `T`, `Peff` | int | `Peff`: parameters in the criterion |
| `parNames`, `parBase` | list[str] `[P]` | `'b_q[1]'` and the parameter it belongs to |
| `thNames`, `thBase` | list[str] `[Pt]` | with `'sd(name)'` for the spreads |
| `constantNames` | list[str] | the constants of this model (parameters that multiply no attribute) |
| `tAlt`, `tPar` | int `[T]` | alternative and coefficient of every term |
| `tConst` | float `[T]` | product of the fixed factors |
| `tNF` | int `[T]` | number of varying factors, 0 to 3 |
| `tCol` | int `[T, 3]` | design column of every varying factor, -1 = none |
| `tTab` | list `[T][3]` of float `[L_k]` or None | value of the factor for every level of that column |
| `colTerms` | list `[K]` of int arrays | terms that use the column |
| `b0`, `bdist`, `ba`, `bb` | `[P]` | prior mean; 0 fixed, 1 normal, 2 uniform; its two numbers |
| `rdist`, `rsign` | `[P]` | 0 not random, 1 normal, 2 lognormal, 3 uniform, 4 triangular; -1 for `-lognormal` |
| `s0`, `sdist`, `sa`, `sb` | `[P]` | prior of the spread |
| `ridx` | int `[Pr]` | the random coefficients |
| `isBayes`, `stat`, `statGiven` | bool, str, bool | `stat`: `'mean'`, `'median'`, `'fixed'` (`'midmean'` inside the search); whether the specification gave it |
| `pcov`, `pcovNote` | `Pcov` or None, str | correlated normal prior (`priorCovariance`): `names`, `par`, `spread`, `V`, `sd`, `L` |
| `crit`, `wtp` | str, `Wtp` or None | the criterion of this model; its cost coefficient and willingness-to-pay ratios |
| `reg` | list[`Reg`] | per parameter: `name`, `coding`, `attr`, `idx` (its coefficients), `nb` (non-base levels), `inline` |
| `zeroPrior`, `zeroPriorLn` | list[str] | |
| `eff`, `exMode` | bool `[Pt]`, str | in the criterion; `'nuisance'` or `'known'` |
| `xs` | float `[Pt]` | size of the regressor behind every parameter (for `logdet`) |
| `lap` | None or `laplace.Lap` | Laplace surrogate, set by the search |

The utility of alternative `j` in task `s` is `sum over terms t with tAlt[t] == j of beta[tPar[t]] * tConst[t] * prod_f tTab[t][f][D[s, tCol[t, f]]]`.

### 4.4 `Draws`, `Options`, the result

* `draws.Draws` holds the draws of one model, in the layout of 4.1: `R`, `B`, `Sg`, `Beta`, `dmu`, `dsig`, `eta`, `etaSim`, `uSim`, `zIS`, `nIS`, `fill`, and `Bm`, `Sm`, `cv`, the prior draws that the C-error and the S-error need.
* `options.Options` has one attribute per MATLAB option, with the same defaults.
* The result dict is made by `result.make_result`: the fields of MATLAB's result in MATLAB's order (`SPEC.md`, "Results"). `models` is a list of dicts; `sampleSize` and `advice` are lists of dicts; `blocking` and `search` are `None` where MATLAB has none. `models[m]['panelIntegration']` is an `info.PanelDiag` (a dataclass) or `None`.

## 5. Random numbers

MATLAB's `rand`, `randi` and `randperm` can be reproduced number for number, its `randn` and its scrambled Sobol points cannot. None of this is documented by MATLAB; it was found by probing R2026b.

| What draws | MATLAB's generator | In Python | The numbers are |
|---|---|---|---|
| random starts, order of columns and rows, perturbations, order of the panel stage | `mrg32k3a` with substreams | `_mrg.MatlabMRG` | MATLAB's |
| fixed samples of 4000 tasks (`check`, `precheck`, `identify`), the sample of candidate tasks, the fraction of a full factorial, orthogonal arrays and row orders, uniforms that decide the choices of simulated panel respondents (`uSim`) | `mt19937ar` with `rand`, `randi`, `randperm` | `_matlab.MatlabMT` | MATLAB's |
| prior and random-coefficient draws with `DrawType = 'halton'` | Halton points with one shift per dimension | `_matlab.halton_points` | MATLAB's |
| the same with `DrawType = 'sobol'`, the default | scrambled Sobol points | `scipy.stats.qmc.Sobol`, seeded from `rng.stream` | other points of the same kind |
| pools of normal numbers for importance sampling, the default integration of panel models (`zIS`) | `mt19937ar` with `randn` | `rng.stream` | the package's own |
| the points of the mixed logit check (`mxlCheck`) | none: a Kronecker sequence (multiples of the square roots of the primes, modulo one) | `mxlcheck._points` | MATLAB's |
| the search for blocks (`block`) | `mt19937ar` | `rng.stream`, one stream per restart | the package's own, by decision |
| simulated choices (`simulate`) | `mt19937ar`, one stream for the call | `rng.stream`, one stream per replication | the package's own, by decision |

`rng.stream(seed, purpose, stage, index)` returns `numpy.random.Generator(PCG64(SeedSequence([seed, purpose, stage, index])))`. The purposes are listed in `rng.py`; add new ones at the end. Every start, stage and replication has its own stream, so results do not depend on the order of the work.

What follows for a whole run:

* **Multinomial logit with fixed priors**: the search makes MATLAB's moves until two moves tie. Where two moves have the same objective to the last digits, rounding decides, and the two languages round differently (another order of sums, another numerical library). From there the paths differ; they often end in the same design, otherwise in one of the same quality. The README has the counts.
* **Blocks**: the choice tasks are MATLAB's, their assignment to blocks is the package's own.
* **Mixed logit check**: for a given design and blocks the numbers are MATLAB's (131 evaluations: D-errors within 1.2e-14, the respondents, whole numbers, equal; the tests allow 1e-10). For a blocked design that the package made they belong to its own blocks, and with `MxlCheck = 'guard'` another design of the search can be the first one that passes. On one thread the check takes 1.0 to 1.5 times as long as in MATLAB on two (0.16 to 1.2 seconds for 11 designs of 12 to 60 rows, 3.4 for 30 random coefficients and 36 tasks for each respondent). Nearly all of it is `panelis`, so a faster importance sampling would make it, and every panel evaluation, cheaper.
* **Bayesian priors**: with Halton draws as for fixed priors; with the default Sobol draws another sample of the prior, so as a rule another design of the same quality.
* **Panel models**: the candidates are blocked before they are compared, and the default integration uses normal numbers. The design is another one. Given MATLAB's blocks, Halton draws and `PanelIntegration = 'prior'`, the stages after the search make MATLAB's exchanges.
* A seed of 2^32 or more is taken modulo 2^32 by the search; MATLAB stops with an error of its own.

To run a search on numpy's generators instead, set `multistart.default_streams = multistart.numpy_streams`.

## 6. Tests and reference numbers

Run the tests from this folder (`pytest` is needed; `openpyxl` for the tests of the workbook):

```
python -m pytest                                  # all but the slow tests
python -m pytest tests/test_evaluate.py           # one file
```

With the environment variable `DCE_SLOW=1`, or with `-m slow`, the slow tests run: searches at the default effort, the 26 gold specifications of `tests/ai_tasks`, long simulations. The tests read `tests/reference/` in the root of the repository; without it they are skipped, not failed. MATLAB is not needed.

### 6.1 Reference numbers

`dce_dev_reference.m` in the root of the repository is the MATLAB program that writes `tests/reference/`. It is a developer tool, not part of the toolbox for users. When a change in MATLAB alters a result, run it and commit the changed files, then change Python until the tests pass:

```
python tests/reference/make_corpus.py                                     # from the root; only after editing the corpus
matlab -batch "addpath('<repository>'); dce_dev_reference()"               # everything: more than an hour of MATLAB
matlab -batch "addpath('<repository>'); dce_dev_reference('Only', '^m7d', 'Search', false, 'Out', '<folder>')"   # one part
```

`'Only'` takes a regular expression for the cases or the name of a part (the comment next to each call in the file gives it). Every run also writes `errors.json` and `INDEX.json`, so run a single part with `'Out'` in another folder and copy the part. Every reference design in `designs/` is kept from run to run; delete the file to search again. In the files, arrays are `{size, data}` in MATLAB's column order and indices are 1-based; `tests/reference.py` converts them.

| Folder or file of `tests/reference/` | Content | Read by |
|---|---|---|
| `corpus.json`, `make_corpus.py` | 38 specifications that exercise the fields, and 152 invalid ones | |
| `cases/` | 65 specifications (the corpus, the 26 gold specifications of `tests/ai_tasks`, `examples/pilot.json`): how each is checked and compiled, which tasks its rules allow, regressors and informations, and the evaluation of reference designs with the draws used | `test_compile.py`, `test_feasible.py`, `test_check.py`, `test_evaluate.py`, `test_draws_halton.py` and others |
| `designs/` | the designs that `dce_design` made for these specifications | `test_s4_design.py`, `test_l2_quality.py` |
| `errors.json`, `INDEX.json` | identifier and message of the invalid specifications; versions and probes of MATLAB functions | `test_errors.py`, `test_matlab_helpers.py` |
| `a1`, `a2` | advice; the identification check | `test_a1_advice.py`, `test_a2.py` |
| `b1` | blocking: given blocks, errors, searches | `test_b1_*.py` |
| `d1`, `r1`, `p1`, `p2` | draws; the cross-sectional mixed logit; panel information; importance sampling | `test_d1_*.py`, `test_r1.py`, `test_p1.py`, `test_p2.py` |
| `f1`, `orth` | full factorial and `randperm`; orthogonal designs and arrays | `test_f1*.py`, `test_orth*.py` |
| `l1`, `l2` | the Laplace approximation; the stages of a panel search | `test_l1_*.py`, `test_l2_*.py` |
| `m7b` | the C-error, the S-error, willingness to pay, a criterion per model | `test_m7b_*.py` |
| `m7c` | the noise of a simulated criterion; simulation with the mixed logit | `test_m7c_*.py` |
| `m7d` | correlated priors; the update after a pilot | `test_m7d_*.py` |
| `mxl` | the mixed logit check: the companion model, given designs with given blocks, the guard, the command line, report and files | `test_mxlcheck.py` |
| `n1`, `ngd` | 602 Ngene scripts; 119 synthetic `.ngd` files | `test_n1_ngene.py`, `test_ngd.py` |
| `o1`, `o2` | report and export; 89 runs of the command line | `test_o1_*.py`, `test_o2_*.py` |
| `s1`, `s2`, `s3`, `s4` | starts and perturbations; local search and gradients; candidates, row exchange, exhaustive search; the generator, `dd_search` and whole searches | `test_s1.py`, `test_s2_*.py`, `test_s3_*.py`, `test_s4_*.py` |
| `sim` | simulation with the multinomial logit | `test_sim.py`, `test_sim_statistics.py` |
| `t1` | reference results for the AI tasks (`refs/`), 150 graded deliveries, the numbers of the self-test | `test_t1_*.py` |

### 6.2 Rules of comparison

* Deterministic values: relative 1e-10. Covariances and standard errors come from an inverse; their tolerance is `max(1e-10, 50 * eps * cond)` of the information matrix in scaled units. Texts are compared with `==`.
* The mixed logit check of a run whose blocks are the package's own is not compared with MATLAB's run; MATLAB's design with MATLAB's blocks is evaluated instead and must give MATLAB's numbers and lines (`check_with_matlabs_blocks` in `test_o2_cli.py`, `advice_for_matlabs_blocks` in `mxl_common.py`). The guard is given MATLAB's designs and blocks (`test_mxlcheck.py`).
* Simulated values: MATLAB's draws are fed in, or Halton draws are used, and then 1e-10 is demanded; with the package's own draws the comparison is statistical.
* Searches: the same design by the same path, or a tie that explains the difference, and then an objective as good. The tests fail for another design without a tie.
* Where a search cannot be MATLAB's (other random numbers), the objective of both designs is computed by the same function: the median ratio over the cases is at most 1.01 and no ratio is above 1.05 (1.08 for panel models). Constraints, level counts and repeated tasks are checked exactly.
* Where two coefficients need the same sample to 1e-12, rounding decides which one is named as the weakest; the tests accept either.
* The speed figure that the advice quotes is measured anew in each language and is masked.

The self-test (`python -m dcedesign selftest`) needs neither the repository nor MATLAB: the numbers it compares with are in `_selftest_data.py`. That file is generated: after a change of `tests/reference/` run `python tests/t1_pins.py` from this folder.

## 7. What differs from MATLAB on purpose

Files and command line:

* No `.mat` file, no `mat` under `files`, and a line `Note: No .mat file: ...` before the `saved to:` lines. Without `openpyxl` no workbook either; `notes` of `DCE_RESULT` then says so.
* `python -m dcedesign spec.json Check true` needs no folder. A call without a folder and without `Check` is `dce:export:file`. With an empty folder name the files go to the current folder, as in MATLAB, but `files` holds full paths.
* An error of the package itself has the identifier `python:<name of the exception>` and its traceback on the error stream.
* `Checkpoint` writes a `.json` file per start instead of a `.mat` file.
* `check` and `simulate` print tables of their own; MATLAB prints them with `disp`.

Computation:

* `Parallel` is accepted and checked; the starts of a search and the replications of a simulation run one after another.
* Blocks and simulated choices have random numbers of their own (section 5).
* In `block` the balance of two blockings with equal counts is equal to the last digit, because the criterion is summed from whole numbers; in MATLAB it can differ by rounding. A design whose specification has more possible tasks than MATLAB's exact row keys can hold gets no note, because Python's codes are always exact.

Input:

* A `.mat` file with the estimates of a pilot is refused when it was saved with `-v7.3`, when the variable is a MATLAB table or another object (both `dce:update:estimates`), and when the names are MATLAB strings (`dce:update:results`). The message says what to do. The old `.xls` format is refused as well.
* A key of a specification that is no valid identifier: MATLAB's `jsondecode` renames it silently; Python raises an error. Levels given as a matrix are `dce:spec:levels`; MATLAB flattens them.
* Constraints are read by a parser of the package, not by `eval`. A constraint that MATLAB cannot parse has the same identifier and another explanation. One that gives NaN for a task (0/0) is `dce:spec:constraint`. Of the functions only `abs`, `floor`, `ceil`, `round`, `min`, `max`, `mod`, `not`, `and`, `or` and `xor` are known, so `round(x, n)` and `true(...)` are not accepted.
* Prior text such as `'0x10'` is no number in Python.
* A `.csv` or `.xlsx` file of estimates in which a column of numbers holds any text stops the update; MATLAB's guesses about such tables are not copied.
* An `.ngd` file that is not UTF-8 and has no byte order mark is read as windows-1252; MATLAB guesses the encoding.
* Options of `block` are not matched by their first letters, and a text column of a table is numbered in sorted order.

## 8. Open points

* **Everything ran on Windows with Python 3.14.4, numpy 2.6.0 and scipy 1.18.1.** Linux, macOS, older Python versions and other numerical libraries were not tried. On another computer a tie can fall the other way, and then a comparison of a single search in the tests can fail although nothing is wrong.
* **The version stamp** in `_version.py` and in `private/dd_version.m` must be the same: many tests compare it with the stamp of the reference files, so after a change of the number all of `tests/reference/` is written again (6.1).
* **Parallel starts** would be possible, because every start has a stream of its own.
* **Ties**: if both languages ordered moves by rounded values and then by index, they would agree on more designs. That is a change of the MATLAB search.
* **Blocks and simulated choices on MATLAB's generator** would make more results identical. For a multinomial logit, and for uniform and triangular coefficients, the simulation is MATLAB's to rounding when the tests give it MATLAB's uniform numbers.
* **Not compared with MATLAB**: searches with Bayesian priors and the default Sobol draws for the criteria `'c'` and `'s'` (with Halton draws they follow MATLAB's path); how good the panel designs for these two criteria are with the default draws and the package's own blocks, beyond one specification (three seeds each, the criterion equal to that of MATLAB's design to four digits); importance sampling with MATLAB's own random numbers, also with a correlated prior; two reasons for a failed mixed logit estimation (`linesearch`, `diverged`), which no reference fit reached; the estimates of a real pilot saved by the package DCE (all tested files are synthetic); the S-error and the C-error that Ngene itself reports.
* **The shape of lists with one record** in `DCE_RESULT` (4.1): writing lists always would be cleaner and would break readers of the present form.
