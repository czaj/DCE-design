# Port notes: the search engine for efficient designs

Area covered: `dce_design.m` and, in `private/`, `dd_options.m`, `dd_search.m`, `dd_localsearch.m`, `dd_rowexchange.m`, `dd_initial.m`, `dd_candidates.m`, `dd_exhaustive.m`, `dd_kick.m`, `dd_searchmodel.m`, `dd_critgrad.m`, `dd_precheck.m`.

These notes were written from a line-by-line reading of the MATLAB source of toolbox version 0.5.0 (`private/dd_version.m`). MATLAB was not run. A reference such as `dd_search.m:99` means line 99 of that file in this clone.

Symbols used throughout:

| Symbol | Meaning |
|---|---|
| S | rows of the design (choice tasks), `C.S` |
| K | design columns (one per attribute of each alternative that varies, plus scenario variables), `C.K` |
| L(k) | number of levels of column k, `C.L` |
| J | alternatives |
| M | models, `C.M`; `act` = the models with weight `C.w(m) > 0` |
| P | coefficients of a model; Pr random coefficients; Pt = P + Pr parameters |
| R | draws on the last page dimension of an information array, `DR(m).R` |
| D | design in level indices, S x K (MATLAB 1..L, Python 0..L-1) |

Array layouts (MATLAB to numpy, page dimensions move to the front in the same order):

| MATLAB | numpy |
|---|---|
| `Is{m}` Pt x Pt x S x R (information of every row) | `Is[m]` `[S, R, Pt, Pt]` |
| `It{m}` Pt x Pt x 1 x R (information of the design) | `It[m]` `[R, Pt, Pt]` (add a leading axis of 1 when a function expects `[n, R, Pt, Pt]`) |
| `Q.I{m}` Pt x Pt x (S*Lk) x R, page `s + (l-1)*S` | `QI[m]` `[Lk, S, R, Pt, Pt]` (flat index `l*S + s`, the same order) |
| `cand.I{m}` Pt x Pt x nCand x Rc | `pool.I[m]` `[nCand, Rc, Pt, Pt]` |
| `cand.X{m}` J x P x nCand | `pool.X[m]` `[nCand, J, P]` |
| `G` P x P x R (gradient) | `G` `[R, P, P]` |
| `DR(m).B` P x R | `DR[m].B` `[R, P]` |

Functions of other areas that this area calls (their notes are elsewhere; the interface assumed here):

| MATLAB | Returns |
|---|---|
| `dd_X(Mm, D)` | coded regressors J x P x n of n design rows |
| `dd_rowinfo(Mm, X, d)` | information of single tasks, Pt x Pt x n x R (P x P for a model of type `mnl`, which includes the Laplace surrogate) |
| `dd_crit(It, Mm, crit)` | criterion of n designs, n x 1, from Pt x Pt x n x R; `Inf` when a parameter is not identified |
| `dd_logdet(A, xs)` | log-determinants of a stack, `-Inf` for pages that are not positive definite |
| `dd_rowok(C, Dr)` | n x 1 logical: the task satisfies reject, require, dominance, maxProb; second output `why` 0..5 |
| `dd_dups(C, D)` | S x 1 logical: the row repeats an earlier row (or the mirror image of an earlier row) |
| `dd_draws(C, nBayes, nRand, seed, method, nSim)` | draws per model `DR(m)` with fields `R`, `B`, `Sg`, `Beta`, `dmu`, `dsig`; second output: C with `lap.nOut` and `lap.t` filled |
| `dd_lapinfo(H, Mm)` | Laplace surrogate information from summed MNL informations; also `W`, `K`, `t`, `ct` for the gradient |
| `dd_measures`, `dd_result`, `dd_advice`, `dce_block`, `dd_panelpolish`, `dd_lapdesign`, `dd_designinfo`, `dd_identify`, `dd_tolevels` | evaluation, result assembly, advice, blocking, panel stages, identification check, conversion of level values to indices |

Fields of the compiled specification that this area reads: `C.S`, `C.K`, `C.M`, `C.B`, `C.L`, `C.LV`, `C.lo`, `C.hi` (per column, L x 1 lowest and highest allowed count of every level), `C.w` (M x 1 weights), `C.criterion` (`'d'` or `'a'`), `C.unique`, `C.mirror`, `C.mirrorPairs(i).ka/.kb`, `C.hashW` (K x 1), `C.panelUnit`, `C.notes`, `C.colName`, `C.spec`, and of every model `type`, `stat`, `lap`, `P`, `Pt`, `Pr`, `ridx`, `rdist`, `sdist`, `bdist`, `eff`, `exMode`, `Peff`, `xs`, `colTerms`, `name`, `parNames`, `parBase`, `thNames`, `thBase`, `isBayes`.

---

## 1. Overview

### 1.1 Control flow of `dce_design`, from specification to result

1. Start a timer `t0` (`dce_design.m:70`) and read the specification with `dd_readspec` (struct, JSON file or Ngene script; `dce_design.m:71`).
2. Dispatch on `spec.type` (section 1.2). Only `'efficient'` (or no `type`) continues below.
3. `C = dd_compile(spec)` (`dce_design.m:92`).
4. `o = dd_options(C.spec, varargin{:})` (`dce_design.m:93`). This also fixes the deadline `o.deadline = now + o.MaxTime`, so the time limit runs from this point.
5. `[~, idn] = dd_identify(C)`. If `idn` is not empty: error `dce:search:notIdentified` whose message is the strings of `idn` joined by one space (`dce_design.m:94-97`).
6. Starting design `D0` (section 1.3). `D0` is empty or an S x K matrix of level indices that satisfies all rules.
7. `dd_precheck(C, hasStart)` (`dce_design.m:136`). It raises `dce:search:infeasible` when too few feasible tasks exist. If it returns true (no feasible task among 4000 random ones, but a valid start exists), `o.Restarts = 1` and a note is added.
8. `Cs = dd_searchmodel(C, o)`: the specification as the search sees it (panel models replaced by a surrogate, `median` replaced by `midmean`). `[DR, Cs] = dd_draws(Cs, o.BayesDraws, o.RandomDraws, o.Seed, o.DrawType, 0)`: the draws of the search (`dce_design.m:143-144`).
9. Default effort: `Restarts`, `PanelPolish`, `Kicks` where the user left them empty (section 1.5).
10. Method: `'swap'`, `'rowexchange'`, `'both'` or `'exhaustive'` and the sentence `methodReason` (section 1.5). The effective method is stored in `o.method` (lower case m; `o.Method` keeps what was requested).
11. Candidate pool: `pool = dd_candidates(Cs, DR, o)` unless the method is `'swap'` (`dce_design.m:186-190`).
12. Scaling of several models (`dce_design.m:191-249`):
    - `normalize = o.Normalize`, or `numel(act) > 1` when it is empty; in any case false with one active model.
    - With `normalize`: for every active model m a single-model search with weights `Cm.w = e_m` gives the reference `ref(m)` (search objective) and a design `Dm`. The search is `dd_exhaustive(Cm, DR, o, pool)` when the method is exhaustive, otherwise `dd_search(Cm, DR, oRef, D0, max(2, ceil(o.Restarts/3)), pool)` with `oRef = o`, `oRef.Kicks = ceil(o.Kicks/6)`, `oRef.Checkpoint = ''`. `Dm` is blocked (only if a panel model is active) and evaluated with `dd_measures(C, Dm, ym, oV)`; `scale(m)` is its criterion of model m. If `scale(m)` or `ref(m)` is not finite and positive: error `dce:search:notIdentified`. Then `Cs.w = C.w ./ ref`.
    - Without `normalize`, with more than one active model, at least one of them a panel model, and a method other than exhaustive: a short search `c0 = dd_search(Cs, DR, oRef, D0, max(1, ceil(o.Restarts/4)), pool)`; its best design is blocked and evaluated (`dd_measures` with `o`); for every panel model `kappa(m) = panel criterion / surrogate criterion` of that design (surrogate criterion: `dd_crit(dd_designinfo(Cs, m, Dk, [], DR(m), o), Cs.model(m), C.criterion)`). Then `Cs.w = C.w .* kappa` and **`D0 = c0(1).D`** (the best design of this short search becomes the starting design of the main search).
13. Main search (`dce_design.m:250-266`):
    - exhaustive: `[Dx, fx, nTried, nValid] = dd_exhaustive(Cs, DR, o, pool)`; one candidate; a log entry with `evaluations = nValid`.
    - otherwise: `[cand, slog, nLeftOut, sinfo] = dd_search(Cs, DR, o, D0, [], pool)`.
    - `nDistinct = numel(cand)`; the list is cut to the first `nc = min(o.Candidates, numel(cand))` candidates; each is labelled with the method.
14. Bayesian priors in a multinomial logit (`bayes` not empty, method not exhaustive; `dce_design.m:268-308`): the best candidate on a larger sample of prior draws is optimised once more on that sample and, if the design changed, put in front of the candidate list (section 2.1).
15. Panel model, method `'both'` chosen by `'auto'`, surrogate not `'laplace'` (`dce_design.m:309-326`): a second complete search with `o2.method = 'swap'` and no pool; its best `min(o.Candidates, numel(cand2))` designs are appended to the candidates.
16. Every candidate is blocked (only with a panel model) and evaluated with the validation options `oV` (`dce_design.m:337-350`).
17. Panel model with the Laplace surrogate (`dce_design.m:353-390`): the candidates are compared on the Laplace criterion with 8 times as many coefficient draws and another seed, after exchanges within blocks (`dd_panelpolish` with the Laplace model) where a respondent answers one block.
18. Score of candidate i: `sum(C.w(act)' .* scored(i, act) ./ scale(act))`; the smallest wins, the first one on ties (`dce_design.m:391-394`).
19. Final blocking and evaluation with the reporting options `o` (`dce_design.m:395-431`): without a panel model the chosen design is blocked now (`blockDesign`) and evaluated; with a panel model it is evaluated again with `o` (not the validation sample), and if `o.PanelPolish > 0` the second stage `dd_panelpolish(C, D, y, o, scale(:))` runs and its result is kept only if it is also better on the validation sample.
20. `result = dd_result(C, D, y, o, meas)`; `result.blocking = bout`; the search record `result.search` and the notes are written (sections 1.8, 1.9).
21. If the final design fails `result.checks` (constraints, duplicates, frequencies): error `dce:internal:check` (`dce_design.m:515-517`).
22. `result.advice = dd_advice(C, result)`; with `o.Verbose >= 1` the report is printed by `dce_report(result)`.

### 1.2 Dispatch on `spec.type` (`dce_design.m:72-91`)

Evaluated on `lower(char(spec.type))`, before `dd_compile`, only when the field exists and is not empty:

| Value | Action |
|---|---|
| `'efficient'` | continue with the search |
| `'full'` | `result = dce_full(spec, args{:})` and return; `args` is the name-value list of the call, with `{'Rows', spec.rows}` put in front when `spec.rows` exists and is not empty (so a `'Rows'` given by the caller, which comes later, wins) |
| `'orthogonal'`, `'orthogonal-simultaneous'` | `result = dce_orthogonal(spec, 'Type', 'simultaneous', varargin{:})` and return |
| `'orthogonal-sequential'` | `result = dce_orthogonal(spec, 'Type', 'sequential', varargin{:})` and return |
| anything else | error `dce:spec:type`, message `spec.type must be 'efficient', 'full', 'orthogonal' or 'orthogonal-sequential'.` |

### 1.3 Starting design (`dce_design.m:100-135`)

1. `start = o.Start`; if that is empty and `spec.start` exists and is not empty, `start = spec.start`. The option therefore has priority over the field of the specification.
2. If `start` is a struct with a field `design` (an earlier result), `start = start.design`.
3. Else if it is text: the file must exist (`exist(file, 'file') == 2`), otherwise error `dce:design:file`, message `Starting design file not found: %s`. Extension `.ngd` (any case): `dce_readngd(file)` (a table); any other extension: `readtable(file, 'VariableNamingRule', 'preserve')`.
4. `D0 = dd_tolevels(C, start, 'The starting design')` converts level values (numeric S x K in the order of `C.colName`, or a table with named columns) to level indices.
5. `size(D0, 1) ~= C.S`: error `dce:design:rows`, message `The starting design has %d rows; spec.rows is %d.` (rows of the start, `C.S`).
6. Check: `bad = ~dd_rowok(C, D0) | dd_dups(C, D0)`; `okFreq` = every level count of every column lies within `C.lo{k}` and `C.hi{k}`. If any row is bad or `okFreq` is false, the start is dropped (`D0 = []`) and this note is added to `C.notes`: `The starting design breaks the constraints or level frequencies (%d tasks), so it was not used as a start.` with `nnz(bad)`.

How `D0` is used: it is start number 1 of every call of `dd_search` that receives it (reference searches, the main search, the second swap-only search). It replaces the random design of start 1; the other starts are random.

### 1.4 Options: sources and precedence

`dd_options(spec, name, value, ...)`: defaults, then every field of `spec.search` in field order, then the name-value arguments in call order; a later value replaces an earlier one. Names match without regard to case (`strcmpi`) and are stored under the canonical spelling. Unknown names are errors. After merging, the values are validated (section 2.2). Three options are resolved later, in `dce_design`, when they are still empty: `Restarts`, `Kicks`, `PanelPolish`.

### 1.5 Default effort and choice of method (`dce_design.m:145-185`)

With `act = find(C.w > 0)'`:

```
costly = any(DR(act).R > 1)                    % Bayesian priors; also every Laplace surrogate (its R counts coefficient draws)
      or any(Cs.model(act).type == 'rp')
      or max(Cs.model(act).Pt) >= 25
      or C.S * C.K >= 600
Restarts    = 4 if costly else 12              (only if empty; a value of 1 set by step 7 stays)
PanelPolish = 0 if PanelSurrogate == 'laplace' else 3      (only if empty)
noLap       = active models with empty .lap
Kicks       = 24   if any(DR(noLap).R > 1) or any(Cs.model(act).type == 'rp')
            = 60   elif some active model has a Laplace surrogate
            = 240  otherwise                                  (only if empty)
freedom     = any column k has a level l with C.hi{k}(l) > C.lo{k}(l)
```

Method and `methodReason` (exact strings):

| Requested `o.Method` | Condition | Effective method | `methodReason` |
|---|---|---|---|
| `'exhaustive'` | any | `'exhaustive'` | `every design is evaluated, as requested` |
| `'auto'` | `freedom` | `'both'` | `level frequencies have room, so whole tasks are replaced from the feasible candidates (row exchange) in turn with exchanges within columns` |
| `'auto'` | not `freedom` | `'swap'` | `level frequencies are fixed exactly, so the design can only change by exchanges within columns` |
| `'rowexchange'` or `'both'` | not `freedom` | `'swap'` | `Method '%s' was requested, but the level frequencies are fixed exactly, so only exchanges within columns can change the design` (requested method) |
| `'swap'`, or `'rowexchange'`/`'both'` with `freedom` | | as requested | `as requested` |

When step 15 of 1.1 runs, this text is appended to `methodReason`: `; because of the panel model the search was also run with exchanges within columns only, and the designs of both were compared on the panel criterion`.

### 1.6 Schedule of starts, rounds and kicks (details in section 2.7)

One call of `dd_search` with `n` starts does three things:

1. **Starts.** Start r = 1..n: a random feasible design from `dd_initial` (start 1 is `D0` when given), then one local optimisation without the final wide look (`quick = true`). A start for which `dd_initial` finds no design is left out and counted in `nLeftOut`.
2. **Rounds on the best starts** (iterated local search). One round = perturb the design by `o.KickSize` random feasible swaps (`dd_kick`), optimise again (`quick = true`), keep the new design if its objective is below `f * (1 - o.Tol)`.
   - `Schedule = 'halving'` (default): three stages with `stage = diff(round(Kicks * [0 0.25 0.5 1]))` rounds per chain. Stage 1 runs on the 4 best distinct designs, stage 2 on the 2 that are then best, stage 3 on the best one. A chain ends its stage early after `max(15, stage/2)` rounds in a row without a gain. `Kicks` is therefore the number of rounds that the best start can receive; all chains together receive at most `4*stage1 + 2*stage2 + stage3`, about `2 * Kicks`.
   - `Schedule = 'adaptive'`: chains from the 4 best distinct designs run in batches of `batch = max(4, ceil(Kicks/12))` rounds, with a total budget of `2 * Kicks` rounds. After every batch: stop when the two best chains have the same objective (relative difference at most 1e-9) and both have been idle for at least `batch` rounds (`info.agreed = true`); every third batch drop the worst chain while more than two remain; a chain idle for `3 * batch` rounds rests; when the budget is used up and the best chain is not yet idle for `3 * batch` rounds, the budget grows by `Kicks`, at most `o.Extend` times.
3. **Final look.** The `o.Candidates` best distinct designs are optimised once more with `quick = false`, which adds a pass that looks at every move that could still improve the design.

The result is the list of all distinct designs (distinct after sorting their rows), best first. `dce_design` then keeps the first `o.Candidates` of them (plus one design from step 14 and up to `o.Candidates` from step 15 of 1.1).

### 1.7 `Parallel` and `MaxTime`

`Parallel` (`dd_search.m:33-50`): the number of workers `nW` is the size of the pool that `gcp()` opens (`Parallel` true or `'on'`; without the Parallel Computing Toolbox error `dce:options:parallel`), the size of an already open pool (`'auto'`; errors are swallowed), or 0 (false, `'off'`, or no pool). The four loops over starts or chains are `parfor (i = 1:n, nW)`; with `nW = 0` they run in the calling process. Every start and every chain in every stage creates its own random stream from `(Seed, substream number)`, so the result does not depend on the number of workers or on the order of execution.

`MaxTime` (seconds, default `Inf`): `o.deadline = posixtime(datetime('now')) + o.MaxTime` is set in `dd_options` (`dd_options.m:148`). The deadline is tested at these places only:

| Place | Effect |
|---|---|
| `dd_localsearch.m:263`, after a pass that improved the design | `st.timedOut = true`, the local search ends |
| `dd_rowexchange.m:182`, after a pass that improved the design | `st.timedOut = true`, the row exchange ends |
| `dd_search.m:263`, before every round of `kickRounds` | `s.timedOut = true`, the remaining rounds of that chain are dropped |
| `dd_search.m:173`, adaptive schedule, after a batch | the loop over batches ends when any chain timed out |
| `dd_exhaustive.m:79`, after every chunk of 20000 designs | error `dce:search:exhaustive` (an exhaustive search cannot be cut short) |
| `dd_panelpolish` (other area) | `polish.timedOut`, copied to `result.search.timedOut` |

The deadline is not tested before a start begins, during `dd_initial`, after a pass without improvement (the wide pass that follows always runs) or in the final look. Every start therefore still makes at least one pass, and the call takes longer than `MaxTime`. The best design so far is then blocked, evaluated and returned, with a note (section 1.9).

### 1.8 `result.search` (`dce_design.m:435-514`)

| Field | Content |
|---|---|
| `options` | the options struct `o` without `deadline` and `Start`; contains the resolved `Restarts`, `Kicks`, `PanelPolish`, the requested `Method` and the effective `method` |
| `seconds` | `toc(t0)` at this point (before advice and report) |
| `starts` | number of log entries: starts that were built, of the main search plus the second search of step 15 |
| `evaluations` | sum of `evaluations` over the log entries (moves evaluated, including screening evaluations; for an exhaustive search the number of valid designs) |
| `startObjectives` | final search objective of every start, 1 x starts |
| `startKicks` | rounds every start received |
| `schedule` | the `info` struct of the main `dd_search` call: `schedule` (`'halving'` or `'adaptive'`), `rounds` (stages or batches run), `kickRounds` (rounds over all chains), `agreed`, `extended`, `chains` (set only by the adaptive schedule); `[]` for an exhaustive search |
| `timedOut` | any log entry timed out (or the panel stage did) |
| `distinctOptima` | distinct designs returned by the main search (plus those of the second search) |
| `method`, `methodReason` | effective method and the sentence of 1.5 |
| `moves`, `rowMoves` | accepted moves over all starts; those made by row exchange |
| `candidatePool` | number of candidate tasks, 0 without a pool |
| `exhaustive` | `[]`, or `struct('sets', nTried, 'designs', nValid)` |
| `normalized` | logical |
| `reference` | `ref'`, 1 x M: search objective of the single-model reference designs (1 where not used) |
| `evaluationReference` | `scale`, 1 x M: evaluated criterion of the reference designs (1 where not used) |
| `evaluatedScore` | `sum(C.w(act)' .* criterion(act) ./ scale(act))` of the final design on the reporting draws |
| `surrogateScale` | `kappa'`, 1 x M |
| `candidates` | table with one row per candidate: `Candidate` (1..nc), `Method`, `SearchObjective`, `Score`, `Criterion` (nc x M), `Chosen` |
| `chosenMethod` | method label of the chosen candidate (`'swap'`, `'both'`, `'rowexchange'`, `'exhaustive'` or `'swap, more prior draws'`) |
| `panelSurrogate` | `''`, or `o.PanelSurrogate` with a panel model |
| `panelStage` | `[]` or the struct of the PanelPolish stage with `accepted`, `evalBefore`, `evalAfter` added |
| `laplaceStage` | `[]` or `struct('moves', 1 x nc, 'before', ..., 'after', ...)` |

### 1.9 Notes written by `dce_design` (exact text)

Notes 1 and 2 go to `C.notes` before the search and reach `result.notes` through `dd_result`; the others are appended to `result.notes` in this order.

1. `The starting design breaks the constraints or level frequencies (%d tasks), so it was not used as a start.` (`dce_design.m:131`)
2. `None of 4000 random choice tasks satisfies the constraints, so the search starts from the given design only (no random starts).` (`dce_design.m:138`)
3. Exhaustive search: `Stage 1 enumerated %d designs that satisfy the constraints and level frequencies (%d sets of feasible tasks) and selected its minimum search criterion.` with `exhaustive.designs`, `exhaustive.sets` (`dce_design.m:456`).
4. Panel model (`unitTxt` is `every row` when `C.panelUnit` is `'design'` or `C.B < 2`, otherwise `one block`); exactly one of:
   - Laplace stage ran and no PanelPolish stage: `Panel mixed logit (a respondent answers %s): the search used a Laplace approximation of the panel information. The best designs (%d) were %s on the same approximation with more draws. The reported values use the panel model itself.` with `unitTxt`, `nc`, and `compared` or `improved by exchanges within blocks (%d in the chosen design) and compared` (`lapStage.moves(best)`; the second form when `lapStage.before` is not empty).
   - neither stage: `Panel mixed logit (a respondent answers %s): the search used the %s surrogate; the reported values and the choice among the %d best designs use the panel model itself.` with `unitTxt`, `upper(o.PanelSurrogate)`, `nc`.
   - PanelPolish stage ran: base text `Panel mixed logit (a respondent answers %s): stage 1 searched with the %s surrogate and the best of %d designs was chosen on the panel criterion; stage 2 optimised the objective with the panel model itself by exchanges within blocks`, followed by
     - accepted: `: %d exchange(s), %s.` where the last part joins, with `, `, one `%s %.4g -> %.4g` per active model (name, criterion before, after);
     - moves made but not accepted: `, but its %d exchange(s) did not improve the objective on the validation sample, so the stage-1 design was kept. More PanelRespondents or PanelDraws make stage 2 more reliable.`;
     - no moves: ` and found nothing to improve.`
5. `%d of %d starts were left out: no random design was found for them that satisfies the constraints together with the level frequencies.` with `nLeftOut`, `nLeftOut + numel(slog)` (`dce_design.m:504`).
6. `MaxTime (%g s) was reached; the design is the best found so far.` with `o.MaxTime` (`dce_design.m:508`).
7. `The search score scales each active model by its single-model reference design. A panel reference is generated with the stage-1 surrogate and scored on the panel model.` when `normalized` (`dce_design.m:511`).

Progress lines printed with `Verbose >= 2` (`fprintf`, not part of the result): `Row exchange: %d candidate tasks%s\n` (suffix ` (all feasible tasks)` or ` (a random sample of the feasible tasks)`), `Reference optimum of each model:\n`, `  %-12s %.6g\n`, `Surrogate scale of the panel model(s): %s\n`, `Search (%s): %d starts, %d distinct local optima, best search objective %.6g\n`, `Prior draws: best design optimised again on %d draws, objective %.6g -> %.6g\n`, `Exchanges within blocks (Laplace approximation): %s\n`, `Panel stage: %d moves in %d pass(es), %d evaluations\n`.

---

## 2. File by file

### 2.1 `dce_design.m`

**Purpose.** Public entry point; orchestrates everything in section 1.1.

**Signature.** `result = dce_design(spec, Name, Value, ...)`. `spec`: struct, or text naming a `.json` or `.ngs` file. Output: the result struct of `dd_result` with `blocking`, `search`, `advice` filled.

**Details not covered in section 1.**

Validation options `oV` (`dce_design.m:200-205`, `301`): `oV = o`. `bayes` = the active models with `Cs.model(m).type == 'mnl'`, empty `lap` and `DR(m).R > 1`. If a panel model is active or `bayes` is not empty: `oV.Seed = o.Seed + 7331` and `oV.EvalPanelRespondents = min(o.EvalPanelRespondents, 2000)`. After the step below, `oV.EvalBayesDraws = max(o.EvalBayesDraws, 8192)`. Candidates are chosen with `oV`; the reported values use `o`.

Second optimisation on more prior draws (`dce_design.m:268-308`), only when `bayes` is not empty and the method is not exhaustive:

1. `nBig = max(1024, 4 * o.BayesDraws)`. `big = dd_draws(Cs, nBig, 1, o.Seed + 5437, o.DrawType, 0)`; `DRb = DR` with `DRb(bayes) = big(bayes)`.
2. `fb(i) = searchObjective(Cs, cand(i).D, DRb)`; `ib` = first minimum.
3. `heavy = tailShare(Cs, cand(ib).D, DRb, bayes) > 0.2`.
4. If `heavy`: draws again with `4 * nBig` (same seed), `fb` and `ib` again. Then a search on those draws: `oB = o` with `method = 'swap'`, `Checkpoint = ''`, `Candidates = 1`, `Kicks = ceil(o.Kicks/3)`; `cb = dd_search(Cs, DRb, oB, cand(ib).D, 1, [])`; `Db = cb(1).D`.
5. Else one local search: stream `mrg32k3a`, seed `o.Seed`, substream `5e6`; `Db = dd_localsearch(Cs, cand(ib).D, DRb, o, rs, {}, true)`.
6. If `Db` differs from `cand(ib).D`: a new candidate `struct('D', Db, 'f', searchObjective(Cs, Db, DR))` is put **in front** of the list with the label `'swap, more prior draws'`, and `nc = nc + 1`.

Local functions:

- `blockDesign(C, D, o, y0)` (`dce_design.m:525-560`). Returns `[D, y, bout]`. If `C.B < 2` or `o.Block` is false: `y = ones(S, 1)`, `bout = []`, `D` unchanged. Otherwise it calls `dce_block(V, C.B, 'Names', C.colName, 'Verbose', false, 'Seed', o.Seed, ['Extremes', find(lin)], ['Evaluate', y0], 'Info', info, 'Restarts', o.BlockRestarts, 'Iterations', max(1000, 20 * S))` where `V` are the level values (`V(:, k) = C.LV{k}(D(:, k))`), `lin = dd_lincols(C)` (the `'Extremes'` pair is passed only when `any(lin)`), `info.X = permute(dd_X(C.model(1), D), [3 1 2])` (S x J x P) and `info.beta = dd_beta0(C.model(1))`. With `y0` the given blocks are only evaluated. Then `[y, ord] = sort(y, 'ascend')` (stable) and `D = D(ord, :)`: rows sorted by block. `bout` has the fields `Psi`, `PsiBound`, `absentLevels` (`height(b.absent)`), `absentAvoidable` (`nnz(b.absent.Avoidable)`), `blockSizes`, `extremeColumns` (`C.colName(lin)`), `extremesOK` (`isempty(b.extremes) || all(b.extremes.HasLowest & b.extremes.HasHighest)`), `informationShare` (`b.info.share`), `leaveOneBlockOut` (`b.info.LOBOratio`); the last two are `[]` when `b.info` is empty.
- `searchObjective(Cs, D, DR)` (`dce_design.m:562-569`): `sum over m with Cs.w(m) > 0 of Cs.w(m) * dd_crit(sum(dd_rowinfo(Mm, dd_X(Mm, D), DR(m)), 3), Mm, Cs.criterion)`.
- `tailShare(Cs, D, DR, bayes)` (`dce_design.m:571-581`): for every model in `bayes` with `stat == 'mean'`, `fr` = criterion per draw (second output of `dd_crit`, 1 x R); share = sum of the `ceil(0.01 * R)` largest `fr` divided by `sum(fr)`. Returns the largest share over those models, 0 when none qualifies (a model with `midmean` never does).
- `laplaceCriterion(C, CL, DRL, D, y, panelIdx)` (`dce_design.m:583-597`): `groups` = the row sets of the blocks (`find(y == b)` for every distinct value of `y`, in ascending order) when `C.panelUnit == 'block'` and `y` is not empty, else one group with all rows. For every panel model: `I = dd_lapdesign(Mm, dd_X(Mm, D), DRL(m), groups)`, then `Mm.lap = []` and `f = dd_crit(I, Mm, C.criterion)`.
- `printIf`, `ternaryText`: helpers for the progress lines.

Laplace comparison stage (`dce_design.m:353-390`): `oL = o`, `oL.LaplaceDraws = 8 * o.LaplaceDraws`, `oL.Seed = o.Seed + 7331`; `CL = dd_searchmodel(C, oL)`; `[DRL, CL] = dd_draws(CL, o.BayesDraws, o.RandomDraws, oL.Seed, o.DrawType, 0)`. `lc(i, panelIdx)` = Laplace criterion of candidate i. `toPanel(panelIdx) = exp(mean(log(crit(:, panelIdx) ./ lc(:, panelIdx)), 1))` (geometric mean over candidates of panel criterion over Laplace criterion), set to 1 where not finite. If `C.panelUnit == 'block'`, `C.B > 1` and `o.Block`: `lapStage.before = lc .* toPanel`; every candidate goes through `dd_panelpolish(C, D, y, o, scale(:) ./ toPanel(:), CL, DRL)`; where moves were made the candidate is re-evaluated (`dd_measures` with `oV`, and the Laplace criterion); `lapStage.after = lc .* toPanel`. Finally `scored = crit` with the panel columns replaced by `lc(:, panelIdx) .* toPanel(panelIdx)`.

PanelPolish stage (`dce_design.m:410-431`): `[Dp, polish] = dd_panelpolish(C, D, y, o, scale(:))`; `polish.accepted = false`, `polish.evalBefore = polish.evalAfter = [meas.models.criterion]`. If `polish.moves > 0`: evaluate `Dp` with `oV`; accept only if `sum(C.w(act)' .* ca(act) ./ scale(act)) < sum(C.w(act)' .* cb(act) ./ scale(act))` where `cb` are the criteria of the chosen design on the validation sample (`measV`); then `D = Dp`, re-evaluate with `o`, re-evaluate the blocks (`blockDesign(C, D, o, y)`), `accepted = true`, `evalAfter` updated.

**Options read.** `Verbose`, `Start`, `BayesDraws`, `RandomDraws`, `Seed`, `DrawType`, `Restarts`, `PanelPolish`, `PanelSurrogate`, `Kicks`, `Method`, `Normalize`, `EvalPanelRespondents`, `EvalBayesDraws`, `Candidates`, `LaplaceDraws`, `Block`, `BlockRestarts`, `MaxTime` (for the note), `Checkpoint` (cleared for reference searches).

**Random numbers.** One stream of its own: `RandStream('mrg32k3a', 'Seed', o.Seed)` with `Substream = 5e6` for the local search of step 5 above (calls: one `randperm(rs, K)` per pass of `dd_localsearch`). Seeds passed on: `o.Seed` (search draws, blocking), `o.Seed + 5437` (larger sample of prior draws), `o.Seed + 7331` (validation sample and Laplace comparison).

**Errors.**

| Identifier | Condition | Message |
|---|---|---|
| `dce:spec:type` | unknown `spec.type` | see 1.2 |
| `dce:search:notIdentified` | `dd_identify` reports certain dependencies | its messages joined by a space |
| `dce:design:file` | start is text and no such file | `Starting design file not found: %s` |
| `dce:design:rows` | start has the wrong number of rows | `The starting design has %d rows; spec.rows is %d.` |
| `dce:search:notIdentified` | reference of a model not finite or not positive (`dce_design.m:230`) | `No finite positive reference criterion was found for model %s.` (`C.model(m).name`) |
| `dce:internal:check` | final design fails its checks | `The final design fails its own checks. Please report this specification.` |

### 2.2 `dd_options.m`

**Purpose.** Defaults, merge, validation of all options. **Signature.** `o = dd_options(spec, Name, Value, ...)`; `spec` is the raw specification (only `spec.search` is read).

**Algorithm.**

1. `o` = struct of defaults (table below, in this field order).
2. If `spec.search` exists and is not empty: it must be a struct, else `dce:options:type`, message `spec.search must be a struct of options.`. Each field is applied with `setOne`.
3. An odd number of name-value arguments: `dce:options:type`, message `Options must be name-value pairs.`. Each pair is applied with `setOne(o, names, char(name), value)`.
4. `setOne`: `hit = find(strcmpi(name, names))`; no hit: `dce:options:unknown`, message `Unknown option '%s'. Options: %s.` (the name as given; all option names joined with `, ` in the order of the table). The value is stored unchanged under the canonical name.
5. Validation in exactly the order of the column "Check order" below; the first failure raises `dce:options:value`.
6. `o.method = o.Method` (`dd_options.m:111`; added field, lower case).
7. `o.deadline = posixtime(datetime('now')) + o.MaxTime` (`dd_options.m:148`; added field).

"Positive integer" below means: numeric, scalar, `>= 1`, equal to its rounded value (a logical value fails `isnumeric`; `Inf` passes).

| Option | Default | Allowed values and normalisation | Message on failure | Check order |
|---|---|---|---|---|
| `Seed` | 1 | numeric scalar, integer, `>= 0` | `Option Seed must be a non-negative integer.` | 6 |
| `Restarts` | `[]` | empty or positive integer | `Option Restarts must be a positive integer.` | 1 |
| `Kicks` | `[]` | empty or integer `>= 0` | `Option Kicks must be a non-negative integer.` | 3 |
| `Method` | `'auto'` | lower-cased; `auto`, `swap`, `rowexchange`, `both`, `exhaustive` | `Option Method must be 'auto', 'swap', 'rowexchange', 'both' or 'exhaustive'.` | 10 |
| `CandidateMax` | 3000 | integer `>= 10` | `Option CandidateMax must be an integer of at least 10.` | 11 |
| `ExhaustiveMax` | 2e6 | not validated | | |
| `KickSize` | 2 | positive integer | `Option %s must be a positive integer.` | 2 |
| `Schedule` | `'halving'` | lower-cased; `adaptive`, `halving` | `Option Schedule must be 'adaptive' or 'halving'.` | 8 |
| `Extend` | 2 | integer `>= 0` | `Option Extend must be a non-negative integer.` | 9 |
| `MaxPasses` | 200 | positive integer | `Option %s must be a positive integer.` | 2 |
| `Tol` | 1e-9 | not validated | | |
| `MaxTime` | `Inf` | numeric scalar `> 0` (`Inf` allowed) | `Option MaxTime must be a positive number of seconds.` | 15 |
| `Parallel` | `'auto'` | text: lower-cased, one of `auto`, `on`, `off`; or logical or numeric scalar, converted to logical | `Option Parallel must be 'auto', true or false.` | 16 |
| `BayesDraws` | 128 | positive integer | `Option %s must be a positive integer.` | 2 |
| `EvalBayesDraws` | 2048 | positive integer | same | 2 |
| `ScreenDraws` | 8 | positive integer | same | 2 |
| `ScreenTop` | 4 | positive integer | same | 2 |
| `FullCheck` | false | not validated | | |
| `RandomDraws` | 128 | positive integer | same | 2 |
| `EvalRandomDraws` | 1000 | positive integer | same | 2 |
| `DrawType` | `'sobol'` | lower-cased; `sobol`, `halton`. In MATLAB `sobol` silently becomes `halton` without the Statistics toolbox (`dd_options.m:92-96`) | `Option DrawType must be 'sobol' or 'halton'.` | 7 |
| `PanelSurrogate` | `'laplace'` | lower-cased; `laplace`, `mnl`, `rp` | `Option PanelSurrogate must be 'laplace', 'mnl' or 'rp'.` | 14 |
| `LaplaceDraws` | 32 | positive integer | `Option %s must be a positive integer.` | 2 |
| `PanelPolish` | `[]` | empty or integer `>= 0` | `Option PanelPolish must be a non-negative integer.` | 4 |
| `PanelIntegration` | `'importance'` | lower-cased; `importance`, `prior` | `Option PanelIntegration must be 'importance' or 'prior'.` | 12 |
| `PanelDraws` | 32 | positive integer, then `>= 16` | `Option %s must be a positive integer.`, then `Options PanelDraws and EvalPanelDraws must be at least 16.` | 2, 13 |
| `EvalPanelDraws` | 128 | as `PanelDraws` | same | 2, 13 |
| `PanelExactMax` | 5000 | positive integer | `Option %s must be a positive integer.` | 2 |
| `PanelRespondents` | 500 | numeric scalar `>= 0` (not tested for being an integer) | `Options PanelRespondents and EvalPanelRespondents must be non-negative integers.` | 5 |
| `EvalPanelRespondents` | 8000 | as `PanelRespondents` | same | 5 |
| `PanelBayesDraws` | 16 | positive integer | `Option %s must be a positive integer.` | 2 |
| `Normalize` | `[]` | not validated (empty = automatic) | | |
| `Candidates` | 3 | positive integer | `Option %s must be a positive integer.` | 2 |
| `Block` | true | not validated | | |
| `BlockRestarts` | 30 | positive integer | same | 2 |
| `Start` | `[]` | not validated here | | |
| `Checkpoint` | `''` | if not empty and it has a folder part, that folder must exist | `Option Checkpoint: the folder %s does not exist.` | 18 |
| `Verbose` | 1 | numeric or logical scalar | `Option Verbose must be 0 (silent), 1 (summary) or 2 (progress).` | 17 |

Check 2 runs over the names in this order: `KickSize`, `MaxPasses`, `BayesDraws`, `EvalBayesDraws`, `RandomDraws`, `EvalRandomDraws`, `PanelExactMax`, `PanelBayesDraws`, `Candidates`, `BlockRestarts`, `ScreenDraws`, `ScreenTop`, `PanelDraws`, `EvalPanelDraws`, `LaplaceDraws` (`dd_options.m:66-68`).

**Random numbers.** None. **Notes.** None.

### 2.3 `dd_searchmodel.m`

**Purpose.** Version of the compiled specification whose models add up over tasks. **Signature.** `Cs = dd_searchmodel(C, o)`. Reads `o.PanelSurrogate`, `o.LaplaceDraws`, `o.PanelBayesDraws`.

**Algorithm**, for every model m (`dd_searchmodel.m:14-59`):

1. If `stat == 'median'`, set `stat = 'midmean'` (for models of every type). The search then minimises the geometric mean of the middle half of the per-draw criteria.
2. If the type is not `rppanel`, nothing else changes.
3. `PanelSurrogate == 'laplace'`: `type = 'mnl'` and
   `lap = struct('units', units, 'c', c(rdist(ridx)) as a column, 't', [], 'nOut', 1, 'nIn', o.LaplaceDraws, 'nOutMax', o.PanelBayesDraws)` with `units = C.B` if `C.panelUnit == 'block'` and `C.B > 1`, else 1, and `c = [1, 1, 1/sqrt(3), 1/sqrt(6)]` indexed by the distribution code of each random coefficient (1 normal, 2 lognormal, 3 uniform, 4 triangular). `Pt`, `eff`, `xs`, `ridx`, `Pr` stay those of the panel model. `lap.t` and `lap.nOut` are filled later by `dd_draws`.
4. `PanelSurrogate == 'rp'`: `type = 'rp'`, nothing else.
5. `PanelSurrogate == 'mnl'`: `type = 'mnl'`; `eff = eff(1:P)` and, if no element is true, all true; `Peff = nnz(eff)`; `Pt = P`; `thNames = parNames`; `thBase = parBase`; `ridx` = empty 1 x 0; `Pr = 0`; `rdist(rdist ~= 2) = 0` (lognormal coefficients stay marked); `sdist(:) = 0`; `xs = xs(1:P)`; `isBayes = any(bdist > 0)`; if not `isBayes`, `stat = 'fixed'`.

No random numbers, no errors, no notes.

### 2.4 `dd_precheck.m`

**Purpose.** Stop before the search when the constraints leave too few feasible tasks. **Signature.** `rare = dd_precheck(C, hasStart)`; `hasStart` logical; `rare` logical.

**Algorithm.**

1. `rs = RandStream('mt19937ar', 'Seed', 4711)` (fixed, independent of `o.Seed`). `n = 4000` random tasks: for k = 1..K in order, `Dr(:, k) = randi(rs, C.L(k), n, 1)`.
2. `[ok, why] = dd_rowok(C, Dr)`. `share(i) = mean(why == i)` for i = 1..5 with the rule names `a reject expression`, `a require expression`, `dominance`, `identical alternatives`, `maxProb`. `txt` joins, with `, `, one `%s %.0f%%` (name, `100 * share`) for every rule with `share > 0`; it is empty when no random task was excluded.
3. If `prod(C.L) <= 2e5`: list all tasks (first column varies fastest), keep the feasible ones; `nFeasible` = their number, minus `nnz(dd_dups(C, Dall))` when `C.unique` (mirror images counted once). If `nFeasible == 0` or (`C.unique` and `nFeasible < C.S`): error (below). `mirrorNote` is ` (mirror images counted once)` when `C.unique`, `C.mirror` and `C.mirrorPairs` is not empty, else empty.
4. Else (too many tasks to list) if no random task is feasible: without a start, error; with a start, `rare = true`.

**Errors**, all `dce:search:infeasible`:

| Condition | Message |
|---|---|
| step 3, `txt` empty | `The levels give only %d distinct choice tasks%s, but the design needs %d rows. Add levels or attributes, reduce spec.rows, or allow repeated tasks with spec.unique = false.` (`nFeasible`, `mirrorNote`, `C.S`) |
| step 3, `txt` not empty | `Only %d distinct choice tasks satisfy the constraints%s, but the design needs %d rows (random tasks are excluded by: %s). Relax the constraints (spec.reject, spec.require, spec.dominance), add levels, reduce spec.rows, or allow repeated tasks with spec.unique = false.` (`nFeasible`, `mirrorNote`, `C.S`, `txt`) |
| step 4, no start | `None of %d random choice tasks satisfies the constraints (excluded by: %s). Check spec.reject, spec.require and spec.dominance.` (4000, `txt`) |

It reads no options and writes no notes itself (note 2 of section 1.9 is written by `dce_design` when it returns true). In the enumerable case (step 3) the error is raised whether or not a start was given.

### 2.5 `dd_initial.m`

**Purpose.** Random feasible starting design. **Signature.** `D = dd_initial(C, rs)`; `rs` a random stream; `D` S x K level indices that satisfy the row rules, have no repeated rows and keep every level count within its bounds. Reads no options.

**Algorithm.** Up to 8 attempts (`dd_initial.m:10`):

1. For k = 1..K: `cnt = C.lo{k}`; `left = S - sum(cnt)`; while `left > 0`: `room = find(cnt < C.hi{k})`, `l = room(randi(rs, numel(room)))`, `cnt(l) += 1`, `left -= 1`. Then `col = repelem((1:L(k))', cnt)` (levels in ascending order, each repeated `cnt` times) and `D(:, k) = col(randperm(rs, S))`.
2. `okRow = dd_rowok(C, D)`, `dup = dd_dups(C, D)`, `bad = ~okRow | dup`; level counts `cnt{k}`.
3. Repair loop with `it = 0`, `lastGain = 0`, `maxIt = 400 * S * K`: while `any(bad)` and `it < maxIt` and `it - lastGain < 60 * S * K`:
   - `it += 1`; `s` = a random bad row: `ib = find(bad)`, `s = ib(randi(rs, numel(ib)))`; `k = randi(rs, K)`; `cur = D(s, k)`.
   - `free = find(cnt{k} + 1 <= C.hi{k} & (1:L(k))' ~= cur)` (levels that may gain one).
   - Level change if `free` is not empty **and** `cnt{k}(cur) - 1 >= C.lo{k}(cur)` **and** `rand(rs) < 0.5`. The three conditions are short-circuited in this order: `rand` is drawn only when the first two hold. Then `l = free(randi(rs, numel(free)))`; the new row is row s with level l in column k.
   - Otherwise a swap: `cand = find(D(:, k) ~= cur)`; if empty, next iteration; `s2 = cand(randi(rs, numel(cand)))`; rows s and s2 exchange their levels in column k.
   - `okNew = dd_rowok(C, newRows)`. If the changed rows now have more rule violations than before (`nnz(~okNew) > nnz(~okRow(rows))`), next iteration.
   - Build the changed design `Dn`, `dupN = dd_dups(C, Dn)` on the whole design, `badN = ~okN | dupN`. Accept if `nnz(badN) <= nnz(bad)` (ties are accepted); `lastGain = it` only if strictly fewer. On acceptance of a level change the counts are updated.
4. If no row is bad: return `D`.

After 8 failed attempts (`dd_initial.m:86-97`): 4000 random tasks from the same stream (`randi(rs, C.L(k), 4000, 1)` per column), `[ok, why] = dd_rowok`, shares and `txt` as in 2.4, then error `dce:search:infeasible`:
`No design was found that satisfies the constraints together with the level frequencies. Of random choice tasks, %.1f%% are feasible (excluded by: %s). Relax the constraints, use spec.balance = 'none' or spec.frequency bounds, or increase the number of rows.` (`100 * mean(ok)`, `txt`).

**Random numbers** (stream given by the caller), in order per attempt: per column, `left` scalar `randi` calls then one `randperm(S)`; per repair iteration `randi(numel(ib))`, `randi(K)`, possibly `rand`, then `randi(numel(free))` or `randi(numel(cand))`.

### 2.6 `dd_candidates.m`

**Purpose.** Candidate tasks for row exchange (and for the exhaustive search), with their regressors and information. **Signature.** `cand = dd_candidates(C, DR, o)`; `C` is the search specification `Cs`.

**Output** (struct): `D` nCand x K level indices; `all` (true if every feasible task is a candidate); `hash` nCand x 1 (`D * C.hashW`); `X{m}` J x P x nCand; `I{m}` Pt x Pt x nCand x numel(rsub{m}); `rsub{m}` (indices of the prior draws that `I{m}` covers); `full(m)` logical. The cells of inactive models are empty and their `full` is true.

**Algorithm.**

1. `rs = RandStream('mt19937ar', 'Seed', mod(o.Seed + 7001, 2^32 - 1))`.
2. If `prod(C.L) <= 20 * o.CandidateMax`: list all tasks with `ndgrid` (first column varies fastest), keep the rows with `dd_rowok`. `all = (number kept <= o.CandidateMax)`. If not all: keep the rows `sort(randperm(rs, nKept, o.CandidateMax))` (a random subset in the original order).
3. Else: start with no rows; up to 200 tries while fewer than `CandidateMax` rows: draw `4 * CandidateMax` random tasks (per column k in order `randi(rs, C.L(k), 4 * CandidateMax, 1)`), append the feasible ones, `unique(..., 'rows', 'stable')` (first occurrences, order of appearance). Keep the first `CandidateMax` rows. `all = false`.
4. For every active model: `X{m} = dd_X(Mm, D)`; `R = DR(m).R`. If `nCand * R * Mm.Pt^2 <= 2.5e7`: `rsub{m} = 1:R`, `I{m} = dd_rowinfo(Mm, X{m}, DR(m))`. Else `full(m) = false`, `rsub{m} = 1:min(R, max(o.ScreenDraws, floor(2.5e7 / (nCand * Mm.Pt^2))))` and `I{m}` is computed on the first draws only (`subDraws`: `R`, `B(:, rsub)`, `Sg(:, rsub)`, `Beta(rsub)`, `dmu(rsub)`, `dsig(rsub)`).

**Options read.** `Seed`, `CandidateMax`, `ScreenDraws`. **Errors.** None. **Random numbers.** As in steps 2 and 3.

### 2.7 `dd_search.m`

**Purpose.** Multi-start search with iterated local search on the best starts.

**Signature.** `[cand, log, nLeftOut, info] = dd_search(C, DR, o, D0, nRestarts, pool)`

| Argument | Meaning |
|---|---|
| `C` | search specification (`Cs`, possibly with changed weights) |
| `DR` | draws per model |
| `o` | options; `o.method` is the effective method |
| `D0` | `[]` or S x K starting design (used as start 1) |
| `nRestarts` | number of starts; empty or missing = `o.Restarts` |
| `pool` | candidate pool or `[]` |
| `cand` | 1 x n struct array, fields `D` (S x K) and `f` (objective), distinct designs, best first |
| `log` | struct array, one entry per start that was built, in start order; fields `passes`, `evaluations`, `moves`, `timedOut`, `rowMoves`, `kicks`, `seconds`, `objective` |
| `nLeftOut` | starts for which no random design was found |
| `info` | `schedule`, `rounds`, `kickRounds`, `agreed`, `extended`, `chains` |

**Algorithm.**

1. Workers `nW` (section 1.7).
2. `Dall = cell(n, 1)`, `fall = inf(n, 1)`, `st = cell(n, 1)`, `notBuilt = cell(n, 1)`.
3. Early feasibility test, only when `D0` is empty (`dd_search.m:56-66`): for r = 1..`min(o.Restarts, max(4, ceil(o.Restarts / 3)))` build the random design of start r (`randomStart`) and stop at the first success. If none succeeds, rethrow the last error (`dce:search:infeasible` from `dd_initial`). The designs built here are discarded; the same ones are built again in step 4. Note that the bound uses `o.Restarts`, not `nRestarts`.
4. Starts, r = 1..n (parallel loop): `rs` = stream of start r. If r is 1 and `D0` is given, `D = D0` (nothing is drawn from the stream before the optimisation); else `D = dd_initial(C, rs)`, and on `dce:search:infeasible` the start is recorded in `notBuilt{r}` and skipped. Then `[D, f, s] = optimise(C, D, DR, o, rs, pool, {}, true)`; `s.kicks = 0`; `s.seconds` = time of this start; `s.objective = f`. Checkpoint if requested.
5. `nLeftOut` = number of skipped starts. If all were skipped: when `nRestarts < o.Restarts` the function calls itself with `o.Restarts` starts and returns that result; otherwise it rethrows the error of start 1.
6. `info = struct('schedule', o.Schedule, 'rounds', 0, 'kickRounds', 0, 'agreed', false, 'extended', 0, 'chains', 0)`.
7. Rounds, halving schedule (`dd_search.m:97-123`):

```
stage = diff(round(Kicks * [0, 0.25, 0.5, 1]))      # MATLAB round: halves away from zero
for q in 1, 2, 3:
    if stage[q] == 0: continue
    go = distinctBest(Dall, fall, 2^(3 - q))         # 4, 2, 1 chains
    for each g in go (parallel):
        rs = mrg32k3a(Seed), Substream = 1e6 * q + g
        Dall[g], fall[g], st[g] = kickRounds(..., n = stage[q], idle = 0, idleMax = max(15, stage[q] / 2))
    info.rounds += 1
    checkpoint for each g
info.kickRounds = sum of st[r].kicks over the starts that were built
```

   Examples of `stage`: Kicks 240 gives (60, 60, 120); 60 gives (15, 15, 30); 24 gives (6, 6, 12); 10 gives (3, 2, 5); 50 gives (13, 12, 25); 6 gives (2, 1, 3); 2 gives (1, 0, 1); 1 gives (0, 1, 0); 0 gives (0, 0, 0). `idleMax` is not rounded (for a stage of 45 rounds it is 22.5, so the chain stops at 23 idle rounds).

8. Rounds, adaptive schedule (`dd_search.m:124-194`), only when `Kicks > 0`:

```
go      = distinctBest(Dall, fall, 4);  info.chains = len(go)
batch   = max(4, ceil(Kicks / 12));  idleMax = 3 * batch;  budget = 2 * Kicks
idle    = zeros(n)                                   # per start
while go not empty:
    active = [g in go if idle[g] < idleMax]          # order of go
    if active empty: break
    left = budget - info.kickRounds
    if left <= 0: break
    active = active[: min(len(active), left)]
    nBatch = min(batch, floor(left / len(active)))
    info.rounds += 1
    for each g in active (parallel):
        rs = mrg32k3a(Seed), Substream = 1e6 * info.rounds + g
        Dall[g], fall[g], st[g], idle[g] = kickRounds(..., n = nBatch, idle = idle[g], idleMax)
    info.kickRounds += rounds actually made in this batch
    checkpoint for each g in active
    if any chain of this batch timed out: break
    sort go by fall[go] ascending (stable)
    if len(go) >= 2 and fall[go[1]] - fall[go[0]] <= 1e-9 * abs(fall[go[0]])
                    and idle[go[0]] >= batch and idle[go[1]] >= batch:
        info.agreed = True; break
    if info.rounds % 3 == 0 and len(go) > 2: drop the last (worst) element of go
    if info.kickRounds >= budget:
        if info.extended < Extend and idle[go[0]] < idleMax:
            info.extended += 1; budget += Kicks
        else: break
```

9. Final look (`dd_search.m:195-209`): `go = distinctBest(Dall, fall, o.Candidates)`; for each g (parallel): stream with `Substream = 4e6 + g`; `[D, f, s] = optimise(C, Dall{g}, DR, o, rs, pool, {}, false)`; the counts of `s` are added to `st{g}` (`addUp`), `st{g}.objective = f`. `seconds` and `kicks` are not changed here.
10. `log = [st{:}]`; `ord = distinctBest(Dall, fall, n)`; `cand` = the designs `Dall(ord)` with `f = fall(ord)`. If `cand` is empty (no start has a finite objective): error `dce:search:notIdentified`.

**Local functions.**

- `randomStart(C, seed, r, streamOnly)` (`dd_search.m:220-237`): `rs = RandStream('mrg32k3a', 'Seed', seed)`, `rs.Substream = r`. With `streamOnly` only the stream is returned. Otherwise `D = dd_initial(C, rs)`; an error with identifier `dce:search:infeasible` is returned in `err`, any other error is rethrown.
- `distinctBest(Dall, fall, n)` (`dd_search.m:239-254`): `[fs, order] = sort(fall)` (ascending, stable, so equal objectives keep the lower start number first; `Inf` last). Walk through `order`; stop at the first objective that is not finite or when n starts are collected. A start is taken when `sortrows(Dall{start})` (rows sorted lexicographically, ascending) is not equal to the sorted design of a start already taken. Returns the start numbers as a column, best first.
- `kickRounds(C, D, f, s, DR, o, rs, pool, n, idle, idleMax)` (`dd_search.m:256-281`):

```
cache = {}
for q in 1..n:
    if now > o.deadline: s.timedOut = True; break
    D2, f2, s2, cache = optimise(C, dd_kick(C, D, rs, o.KickSize), DR, o, rs, pool, cache, quick=True)
    s = addUp(s, s2);  s.kicks += 1;  idle += 1
    if f2 < f * (1 - o.Tol):  D, f = D2, f2;  idle = 0
    elif idle >= idleMax:     break
s.seconds += elapsed;  s.objective = f
```

  The column cache of `dd_localsearch` is carried from round to round within one call.
- `optimise(C, D, DR, o, rs, pool, cache, quick)` (`dd_search.m:282-305`): `s = {passes 0, evaluations 0, moves 0, timedOut false, rowMoves 0}`; `useSwap = (o.method != 'rowexchange')`; `useRow = (pool not empty) and (o.method != 'swap')`; `f = Inf`.

```
if useSwap:  D, f, a, cache = dd_localsearch(C, D, DR, o, rs, cache, quick);  accumulate(a)
if useRow:
    for round in 1..25:
        D, f, b = dd_rowexchange(C, D, DR, o, rs, pool);  accumulate(b, isRow=True)
        if b.moves == 0 or not useSwap or s.timedOut: break
        D, f, a, cache = dd_localsearch(C, D, DR, o, rs, cache, quick);  accumulate(a)
        if a.moves == 0 or s.timedOut: break
```

  `accumulate` adds `passes`, `evaluations`, `moves`, ors `timedOut`, and adds the moves of a row exchange to `rowMoves` as well.
- `addUp(s, s2)`: adds `evaluations`, `passes`, `moves`, `rowMoves`, ors `timedOut`.
- `saveCheckpoint(file, r, D, f)` (`dd_search.m:325-330`): `[p, n, e] = fileparts(file)`; extension `.mat` if none; file name `sprintf('%s_start%03d%s', n, r, e)` in folder `p`; saves the variables `D`, `f`, `r` (MAT format). Written after every start and after every stage or batch for the chains that ran.

**Options read.** `Restarts`, `Parallel`, `Checkpoint`, `Seed`, `Schedule`, `Kicks`, `Extend`, `Candidates`, `KickSize`, `Tol`, `deadline`, `method`.

**Random numbers.** All streams are `RandStream('mrg32k3a', 'Seed', o.Seed)` with a substream number:

| Substream | Used for | Calls, in order |
|---|---|---|
| `r` (1..n) | start r | `dd_initial` (2.5), then the calls of `optimise` (one `randperm(K)` per pass of `dd_localsearch`, one `randperm(S)` per pass of `dd_rowexchange`) |
| `1e6 * q + g` | halving stage q, chain of start g | per round: `dd_kick` (2.10), then `optimise` |
| `1e6 * rounds + g` | adaptive batch number `rounds`, chain of start g | same |
| `4e6 + g` | final look at start g | `optimise` |

**Errors.**

| Identifier | Condition | Message |
|---|---|---|
| `dce:options:parallel` | `Parallel` true or `'on'` and no function `gcp` | `Parallel = true needs the Parallel Computing Toolbox. Leave Parallel at 'auto' or set it to false.` |
| `dce:search:infeasible` | rethrown from `dd_initial` (steps 3 and 5) | see 2.5 |
| `dce:search:notIdentified` | no start with a finite objective | `No start produced a design that identifies all parameters. Check for parameters without variation across alternatives (for example a main effect of a scenario variable), for attributes that are perfectly related by the constraints, or increase the number of rows.` |

### 2.8 `dd_localsearch.m`

**Purpose.** Improve a design by exchanges of two levels within a column (swaps) and, where the level frequencies have room, by single level changes; first-order screening with the gradient of the criterion; incremental update of the information.

**Signature.** `[D, obj, st, cache] = dd_localsearch(C, D, DR, o, rs, cache, quick)`

| Argument | Meaning |
|---|---|
| `D` | S x K level indices (must be feasible) |
| `rs` | random stream |
| `cache` | `{}` or a 1 x K cell with the column information of an earlier call with the same model and draws |
| `quick` | logical, default false: leave out the final wide pass |
| `obj` | `sum over act of w(m) * criterion_m` of the returned design |
| `st` | `passes` (passes run, including a wide one), `evaluations` (moves whose objective was computed, screening included), `moves` (moves applied), `timedOut` |

**Setup** (`dd_localsearch.m:32-78`).

- For every active model: `Is{m} = dd_rowinfo(model, dd_X(model, D), DR(m))`, `It{m} = sum(Is{m}, 3)`, `fm(m) = dd_crit(It{m}, model, crit)`.
- `Rmax = max(1, max over act of DR(m).R)`.
- `exact` = every active model has an empty `lap` and a `stat` other than `median` and `midmean`. Then the first-order value is a lower bound of the objective after a move (the D-error and the A-error are convex in the information, also with nuisance parameters).
- `keepCache = (sum over act of size(Is{m}, 1)^2 * S * sum(C.L) * DR(m).R) <= 6e7`.
- `nTop = 4 * o.ScreenTop`; `batch = max(8, floor(4000 / Rmax))`; `nScreen = min(Rmax, o.ScreenDraws)`; `wide = false`.
- `cnt{k}` = level counts of column k. `h = D * C.hashW` = one number per row; equal rows have equal numbers.
- Mirror weights, only if `C.unique` and `C.mirror`: for mirror pair i, `pm = 1:K` with the positions `ka` and `kb` exchanged, `mw{i} = hashW(pm)`. Then `D * mw{i}` is the hash of the mirror image of every row.
- `[P1, P2] = find(triu(true(S), 1))`: all pairs of rows with `P1 < P2`, ordered by `P2` first, then `P1`: (1,2), (1,3), (2,3), (1,4), (2,4), (3,4), ...

**Column information** `columnInfo` (`dd_localsearch.m:305-348`). For column k it returns `Q` with: `Q.ok` S x Lk (row s with level l in column k is a feasible task), `Q.h` S x Lk (its hash), `Q.hm{i}` S x Lk (hash of its mirror image), `Q.I{m}` (its information, page `s + (l-1)*S`; empty for a model with `colTerms{k}` empty, that is a model in which column k does not appear), `Q.D` (the design rows for which this was computed). Only the rows whose other columns differ from `Q.D` are computed again: `s = find(any(Q.D(:, other) ~= D(:, other), 2))`, with `Q.D` initialised to NaN so that the first call computes all rows. For those n rows: `Ds = repmat(D(s, :), Lk, 1)` with `Ds(:, k) = repelem((1:Lk)', n)` (level-major order), then `dd_rowok`, hashes, and `dd_rowinfo(Mm, dd_X(Mm, Ds), DR(m))` written to the pages `s + ((1:Lk) - 1) * S`. `cache{k}` is emptied on entry and set to `Q` on exit only when `keepCache`.

**Main loop.**

```
for pass in 1..o.MaxPasses:
    improved = False
    for k in randperm(rs, K):                       # one call per pass
        if L(k) < 2: continue
        Q = columnInfo(k);  col = D[:, k]
        ok1 = Q.ok
        if C.unique:
            ok1 &= Q.h not in h                     # every element of the S x Lk table against all current rows
            for each mirror pair i: ok1 &= Q.hm[i] not in h
        # swaps: pairs of rows with different levels
        v = col[P1] != col[P2];  sa, sb = P1[v], P2[v]
        pa = (sa, level col[sb]);  pb = (sb, level col[sa])        # positions in the S x Lk tables
        keep the pairs with ok1[pa] and ok1[pb]
            and, for every mirror pair, Q.hm[i][pa] != Q.h[pb] and Q.hm[i][pb] != Q.h[pa]
        nS = number of swaps
        # level changes allowed by the frequency bounds
        canLeave[s] = cnt[col[s]] - 1 >= lo[col[s]]
        canEnter[l] = cnt[l] + 1 <= hi[l]
        (ca, cl) = all (s, l) with canLeave[s] and canEnter[l] and l != col[s] and ok1[s, l],
                   ordered by l first, then s
        moves: rowA = [sa; ca], rowB = [sb; 0...], posA = [pa; (ca, cl)], posB = [pb; unused]
        if no moves: continue
        isSwap = first nS moves;  alive = all True
        repeat:
            idx = alive moves (original order);  if none: break
            lb = None
            if obj is finite:
                lb = obj for every move
                for m in act with Q.I[m] not empty:
                    if G[m] is empty: G[m] = dd_critgrad(It[m], model, crit)
                    if G[m] is empty: lb = None; break        # not identified for some draw
                    gN[s, l] = <G[m], Q.I[m][s, l]>;  gO[s] = <G[m], Is[m][s]>     # summed over draws
                    d = gN[posA] - gO[rowA]  (+ gN[posB] - gO[rowB] for swaps)
                    lb += w[m] * d
            if lb is not None:
                sort the moves by lb ascending (stable)
                if exact:
                    n = number of moves with lb < obj * (1 - o.Tol)       # none: break (leave the column)
                    if not wide:                         n = min(n, nTop)
                    elif Rmax > 1 and not o.FullCheck:   n = min(n, 16 * nTop)
                elif wide and o.FullCheck: n = all
                else: n = min(number of moves, nTop * (1 + 3 * wide))     # nTop, or 4 * nTop in a wide pass
                keep the first n moves
                if n > batch and nScreen < Rmax:
                    fs = moveValues(moves, draws 1..nScreen); sort the moves by fs (stable); lb = None
            # objective of the moves on all draws, in chunks of 16, 64, 256, ... (first chunk min(16, batch), each at most batch)
            fb = Inf
            for each chunk ii (positions c0..c1 of the list):
                if fb is finite and (lb is None or lb[c0] >= fb): break
                f = moveValues(ii, all draws)
                fc, ic = first minimum of f
                if fc < fb and (fc < obj * (1 - o.Tol) or (obj not finite and fc finite)):
                    fb = fc;  ib = ii[ic]
            if fb is not finite: break                  # no improving move in this column
            apply move ib (see below);  improved = True;  st.moves += 1
            update alive (see below)
    st.passes = pass
    for m in act: It[m] = sum of Is[m];  fm[m] = crit(It[m]);  G[m] = empty      # removes accumulated rounding
    obj = sum of w * fm
    if not improved:
        if wide or quick: break
        wide = True;  continue                          # the next pass looks wider; no deadline test here
    wide = False
    if now > o.deadline: st.timedOut = True; break
```

`moveValues(ii, rsub)` (`dd_localsearch.m:269-291`): for every active model, if `Q.I{m}` is empty add `w(m) * fm(m)`; otherwise, with `rr` = all draws or `rsub(rsub <= DR(m).R)`,
`In = It(:, :, 1, rr) + Q.I(:, :, posA(ii), rr) - Is(:, :, rowA(ii), rr)`, plus `Q.I(:, :, posB, rr) - Is(:, :, rowB, rr)` for the swaps, and add `w(m) * dd_crit(In, model, crit)`. `st.evaluations += numel(ii)` on every call, screening included.

`inner(G, I)` (`dd_localsearch.m:295-303`): for every page i, `sum over draws r of sum(G(:, :, r) .* I(:, :, i, r), 'all')`.

Applying move `ib` (`dd_localsearch.m:202-231`): `s1 = rowA(ib)`, `s2 = rowB(ib)`, `newLevel` = level of `posA(ib)`.
- Swap (`s2 > 0`): exchange `D(s1, k)` and `D(s2, k)`. Level change: counts of the old and new level updated, `D(s1, k) = newLevel`.
- For every active model with `Q.I{m}` not empty: `It += Q.I(posA) - Is(s1)`, `Is(s1) = Q.I(posA)`, and for a swap the same with `posB` and `s2`; `fm(m) = dd_crit(It{m}, ...)`; `G{m} = []`.
- `obj = sum(w .* fm)`; hashes of the changed rows recomputed.

Moves that stay alive (`dd_localsearch.m:233-244`): a move dies if it touches a changed row (as `rowA` or `rowB`); after a level change all remaining level changes die (the counts they were built on have changed; swaps that do not touch `s1` stay alive); with `C.unique` a move also dies if the task it would create at `posA` (or, for a swap, at `posB`), or its mirror image, has the hash of one of the rows just changed.

Summary of what a pass evaluates in full:

| Criterion | Normal pass | Wide pass |
|---|---|---|
| exact, `Rmax == 1` | the `4 * ScreenTop` moves with the lowest bound, among those whose bound is below the threshold | all moves whose bound is below the threshold, in order of the bound, until the bound of the next one is not below the best value found |
| exact, `Rmax > 1` | same | at most `64 * ScreenTop` of them (all with `FullCheck`); ranked on `ScreenDraws` draws first when more than `batch` |
| not exact (`midmean`, Laplace) | the `4 * ScreenTop` moves with the lowest first-order value | `16 * ScreenTop` of them (all with `FullCheck`) |

**Options read.** `ScreenTop`, `ScreenDraws`, `FullCheck`, `MaxPasses`, `Tol`, `deadline`. **Random numbers.** `randperm(rs, K)` once per pass, nothing else. **Errors, notes.** None.

### 2.9 `dd_rowexchange.m`

**Purpose.** Improve a design by replacing whole tasks with candidate tasks (modified Fedorov exchange).

**Signature.** `[D, obj, st] = dd_rowexchange(C, D, DR, o, rs, cand)`; `cand` is the pool of 2.6; `st` as in 2.8.

**Setup.** `Is`, `It`, `fm`, `obj`, `cnt`, `h`, `mw` as in 2.8. `candM{i} = cand.D * mw{i}` (mirror hashes of the candidates). `screen = ~all(cand.full(act))` (some model has its candidate information on a subset of the draws only). `nTop = 2 * o.ScreenTop`. `exact` as in 2.8. `gC = []`, `gO = zeros(S, 1)`.

**Algorithm.**

```
for pass in 1..o.MaxPasses:
    improved = False
    for s in randperm(rs, S):
        ok = all candidates
        for k in 1..K:  cur = D[s, k];  ck = cand.D[:, k]
            ok &= (ck == cur) or (cnt[k][ck] + 1 <= hi[k][ck] and cnt[k][cur] - 1 >= lo[k][cur])
        ok &= cand.hash != h[s]                         # not the task that is already there
        if C.unique:
            ok &= cand.hash not in h[other rows]
            for each mirror pair i: ok &= candM[i] not in h[other rows]
        if gC is empty and obj is finite: gC, gO = gradients()
        if gC is not empty:
            d = gC - gO[s]                              # first-order change of the objective per candidate
            if exact and not screen:   ok &= d < -obj * o.Tol
            elif count(ok) > 16 * o.ScreenTop:
                ok = the 16 * o.ScreenTop candidates of ok with the smallest d (ties: lower index)
        idx = indices of ok;  if none: continue
        if screen and len(idx) > nTop:
            fs = sum over m of w[m] * crit(It[m][draws rsub[m]] - Is[m][s][draws rsub[m]] + cand.I[m][idx])
            st.evaluations += len(idx)
            idx = the nTop candidates with the smallest fs (stable sort)
        lb = None
        if gC is not empty and exact and not screen:
            lb = obj + gC[idx] - gO[s];  sort idx by lb ascending (stable)
        fb = Inf;  position c1 = 0;  nb = 16
        while c1 < len(idx):
            c0 = c1 + 1
            if lb is not None:
                if lb[c0] >= fb: break
                c1 = min(len(idx), c1 + nb);  nb = 4 * nb          # chunks of 16, 64, 256, ... without a cap
            else: c1 = len(idx)                                    # everything at once
            ii = idx[c0..c1]
            for m in act: Ii[m] = cand.I[m][ii] if cand.full[m] else dd_rowinfo(model, cand.X[m][ii], DR[m])
            f = sum over m of w[m] * crit(It[m] - Is[m][s] + Ii[m])
            st.evaluations += len(ii)
            if min(f) < fb: fb = min(f); remember the candidate c (first minimum) and its information
        if fb < obj * (1 - o.Tol) or (obj not finite and fb finite):
            update cnt for every column; D[s, :] = cand.D[c, :]; h[s] = cand.hash[c]
            for m in act: It[m] += Ii_c[m] - Is[m][s];  Is[m][s] = Ii_c[m];  fm[m] = crit(It[m])
            obj = sum of w * fm;  improved = True;  st.moves += 1;  gC = empty
    st.passes = pass
    recompute It[m] = sum of Is[m], fm, obj;  gC = empty
    if not improved: break
    if now > o.deadline: st.timedOut = True; break
```

`gradients()` (`dd_rowexchange.m:188-204`): for every active model `Gm = dd_critgrad(It{m}, model, crit)`; if it is empty the function returns `gC = []` (no screening for this row). Otherwise `gO[s] += w(m) * <Gm, Is{m}[s]>` (all draws) and `gC[c] += w(m) * (R / Rc) * sum over the draws rr = cand.rsub{m} of <Gm(:, :, rr), cand.I{m}[c]>`, with R = all draws and Rc = `numel(rr)` (the partial sum is scaled up).

**Options read.** `ScreenTop`, `MaxPasses`, `Tol`, `deadline`. **Random numbers.** `randperm(rs, S)` once per pass. **Errors, notes.** None.

### 2.10 `dd_kick.m`

**Purpose.** Perturb a design by n random feasible swaps within columns. **Signature.** `D = dd_kick(C, D, rs, n)`.

```
done = 0;  tries = 0
while done < n and tries < 200 * n:
    tries += 1
    k = randi(rs, K)
    (i, j) = randperm(rs, S, 2)                 # two different rows
    if D[i, k] == D[j, k]: continue
    Dn = D with the levels of rows i and j exchanged in column k
    if both changed rows pass dd_rowok and dd_dups(C, Dn) flags no row:
        D = Dn;  done += 1
```

The design can come back with fewer than n swaps (even unchanged) when 200 n tries were not enough. Level counts never change. Random calls per try: `randi(K)`, then `randperm(S, 2)`. It reads no options itself (the caller passes `o.KickSize` as n), raises no errors and writes no notes.

### 2.11 `dd_critgrad.m`

**Purpose.** Gradient of the criterion of one design with respect to its information matrix.

**Signature.** `[G, exact] = dd_critgrad(It, Mm, crit)`. `It`: P0 x P0 x 1 x R0 (R0 prior draws, or the stacked coefficient draws of a Laplace surrogate). `G`: P0 x P0 x R0 such that a change `dI` of the information changes the criterion by `sum(G .* dI, 'all')` to first order; `[]` when a parameter is not identified for some draw. `exact`: `lap` empty and `stat` not `median` or `midmean` (no caller uses this output).

**Algorithm.**

1. With a Laplace surrogate: `[I, W, K, t, ct] = dd_lapinfo(It, Mm)`; `I` is Pt x Pt x 1 x nOut. Otherwise `I = It`. `R = size(I, 4)`; `I` reshaped to n0 x n0 x R.
2. `eff = Mm.eff`; `keep` = all indices. If not all `eff` and `Mm.exMode == 'known'`: `keep = find(eff)`, `I = I(keep, keep, :)`, `eff` = all true.
3. `lds = dd_logdet(I, Mm.xs(keep))`; if any is not finite return `G = []`.
4. For every draw r, with `A = I(:, :, r)`: `d = 1 ./ sqrt(diag(A))`; `Om = d .* inv(A .* (d * d')) .* d'` (inverse through the correlation form); `Om = (Om + Om') / 2`.
   - Criterion `'d'`: if not all `eff` (nuisance parameters): `An = A(~eff, ~eff)`; `ldn = dd_logdet(An, xs(keep(~eff)))` (not finite: return `[]`); `ld = lds(r) - ldn`; `Om(~eff, ~eff) -= inv(An)` (computed the same scaled way). Then `fr(r) = exp(-ld / Pe)` and `Gk(:, :, r) = -(fr(r) / Pe) * Om`, with `Pe = Mm.Peff`.
   - Criterion `'a'`: `fr(r) = trace(Om(eff, eff)) / Pe`; `Gk(:, :, r) = -(Om(:, eff) * Om(eff, :)) / Pe`.
5. Weights of the draws:
   - `stat == 'median'` and `R > 1`: `[~, ord] = sort(fr)`; the draws `ord(max(1, ceil(0.35 R)) : min(R, ceil(0.65 R)))` get equal weights that sum to 1.
   - `stat == 'midmean'`: `mid = ord(floor(R / 4) + 1 : ceil(3 R / 4))`; `wt(mid) = exp(mean(log(fr(mid)))) ./ (numel(mid) * fr(mid))` (gradient of the geometric mean of the middle half); 0 elsewhere.
   - otherwise `wt = 1 / R` for every draw.
   `Gk = Gk .* wt` per draw.
6. Without a Laplace surrogate: `G = zeros(P0, P0, R0)` with `G(keep, keep, :) = Gk`.
7. With a Laplace surrogate (chain rule through `dd_lapinfo`; `dd_critgrad.m:86-102`): `P = P0`, `ri = Mm.ridx`, `Pr = numel(ri)`; `Gf` = `Gk` embedded in (P + Pr) x (P + Pr) x R; `out(r) = mod(r - 1, R) + 1`; `nIn = R0 / R`. For r = 1..R0:

```
g   = Gf(:, :, out(r))
Q   = g(1:P, 1:P)
ctr = ct(:, out(r)) * ct(:, out(r))'
Q(ri, ri) = Q(ri, ri) + 4 * ctr .* W(ri, ri, r) .* g(P+1:end, P+1:end)
G(:, :, r) = K(:, :, r) * Q * K(:, :, r)' / nIn
```

It reads no options, uses no random numbers, raises no errors and writes no notes. Callers: `dd_localsearch.m:139` and `dd_rowexchange.m:192` (and `dd_designinfo`, outside this area).

Sizes with a Laplace surrogate: `It` is P x P x 1 x R0 with R0 = nOut x (coefficient draws per prior draw), prior draws varying fastest; the surrogate information `I` has nOut pages; `W` and `K` are P x P x R0; `ct` is Pr x nOut. `dd_critgrad` is always called with all draws, so R0 is a multiple of R.

### 2.12 `dd_exhaustive.m`

**Purpose.** Evaluate every design and return the best. **Signature.** `[D, f, nTried, nValid] = dd_exhaustive(C, DR, o, pool)`.

**Algorithm.**

1. `nF` = number of candidates; `nE = nF + (S - 1)` when `C.unique` is false, else `nF`; `total = log10 of nchoosek(nE, S)` computed with `gammaln`: `(gammaln(nE + 1) - gammaln(S + 1) - gammaln(max(nE - S, 0) + 1)) / log(10)`.
2. Errors in this order (table below): pool incomplete; `nE < S`; `total > log10(o.ExhaustiveMax)`.
3. `combos = nchoosek(1:nE, S)`: all sets of S indices, rows in lexicographic order, each row ascending. When `C.unique` is false: `combos = combos - (0:S-1)`, which turns the sets into all multisets of S candidates (non-decreasing rows). `nTried` = number of rows.
4. Level frequencies: keep a row if, for every column k and level l, the number of its tasks with level l lies within `C.lo{k}(l)` and `C.hi{k}(l)`.
5. If `C.unique` and `C.mirror`: for every mirror pair drop the rows in which the mirror image of one task equals another task of the same set (compared by hash, positions a != b).
6. `nValid` = rows left; 0: error.
7. In chunks of 20000 rows: `fc = sum over act of C.w(m) * dd_crit(sum over the S tasks of pool.I{m}, Mm, C.criterion)`; keep the smallest value and its row (first minimum within a chunk, strict `<` between chunks, so the earliest row wins ties). After every chunk the deadline is tested; if passed: error.
8. `f` not finite: error. `D = pool.D(combos(best, :), :)` (rows in ascending candidate order).

**Errors.**

| Identifier | Condition | Message |
|---|---|---|
| `dce:search:exhaustive` | `~pool.all` or some active model without full candidate information | `Method 'exhaustive' needs every feasible choice task in the candidate pool, with its information for all prior draws; this problem has too many. Use the default method.` |
| `dce:search:exhaustive` | `nE < S` | `Only %d feasible choice tasks exist for %d rows.` (`nF`, `S`) |
| `dce:search:exhaustive` | too many sets | `Method 'exhaustive' would have to evaluate about 10^%.0f designs (%d feasible tasks, %d rows); the limit is %g (option ExhaustiveMax). Use the default method.` (`total`, `nF`, `S`, `o.ExhaustiveMax`) |
| `dce:search:infeasible` | `nValid == 0` | `No set of %d feasible tasks keeps the level frequencies within their bounds.` (`S`) |
| `dce:search:exhaustive` | deadline passed after a chunk | `MaxTime was reached after %d of %d designs; an exhaustive search cannot be cut short.` (last row of the chunk, `nValid`) |
| `dce:search:notIdentified` | best value not finite | `None of the %d designs identifies all parameters.` (`nValid`) |

**Options read.** `ExhaustiveMax`, `deadline`. No random numbers.

### 2.13 All random streams of this area

| Where | Generator and seed | Calls |
|---|---|---|
| `dd_compile.m:519-520` (context) | `mt19937ar`, seed 12345 | `C.hashW = randi(2^20, K, 1)` |
| `dd_precheck.m:10` | `mt19937ar`, seed 4711 | per column `randi(L(k), 4000, 1)` |
| `dd_candidates.m:19` | `mt19937ar`, seed `mod(Seed + 7001, 2^32 - 1)` | `randperm(n, CandidateMax)`, or per try and column `randi(L(k), 4 * CandidateMax, 1)` |
| `dd_search.m:223-224` | `mrg32k3a`, seed `Seed`, substream r | `dd_initial`, `dd_localsearch`, `dd_rowexchange` |
| `dd_search.m:109-110`, `159-160` | `mrg32k3a`, seed `Seed`, substream `1e6 * stage + start` | `dd_kick`, `dd_localsearch`, `dd_rowexchange` |
| `dd_search.m:201-202` | `mrg32k3a`, seed `Seed`, substream `4e6 + start` | `dd_localsearch`, `dd_rowexchange` |
| `dce_design.m:297-298` | `mrg32k3a`, seed `Seed`, substream `5e6` | `dd_localsearch` |

Every call of `dd_search` within one run of `dce_design` uses the same seed and the same substream numbers. The reference searches, the main search and the second (swap-only) search therefore start from the same random designs for start r (start 1 excepted when `D0` is given), and differ only through the weights or the method.

---

## 3. MATLAB behaviours a port must watch

**Indices.**
- Level indices are 1-based and are used directly as subscripts: `cnt{k}(D(s, k))`, `C.lo{k}(col)`, the lookup tables in `dd_X`. In Python everything shifts by one; `accumarray(D(:, k), 1, [L 1])` becomes `np.bincount(D[:, k], minlength=L)` (`dce_design.m:127`, `dd_localsearch.m:62`, `dd_rowexchange.m:38`, `dd_initial.m:29`).
- Position of (row s, level l) in an S x Lk table: MATLAB linear index `s + (l - 1) * S` (`dd_localsearch.m:100-101`, `116`, `330`); the level is recovered with `floor((pos - 1) / S) + 1` (`dd_localsearch.m:206`). In Python either keep the pair `(s, l)` or use `l * S + s` on arrays stored level-major.
- `rowB = 0` marks "no second row" for level changes (`dd_localsearch.m:115`, `207`, `233`). With 0-based rows use -1.
- Start numbers, stage numbers and block numbers in results stay 1-based.

**Column-major order.**
- `[P1, P2] = find(triu(true(S), 1))` (`dd_localsearch.m:75`) lists pairs by the larger row first: (1,2), (1,3), (2,3), (1,4), ... `np.triu_indices(S, 1)` gives another order. The same order comes from `P2, P1 = np.tril_indices(S, -1)`. The order decides ties (first minimum).
- `[ca, cl] = find(mask)` (`dd_localsearch.m:111`) runs through levels first, then rows. `np.nonzero(mask.T)` gives `(cl, ca)` in that order.
- `reshape(dd_rowok(C, Ds), n, Lk)` and `repelem((1:Lk)', n)` (`dd_localsearch.m:323-330`): the rows of `Ds` are ordered level by level.
- All tasks listed with `ndgrid` and `v(:)` (`dd_candidates.m:21-26`, `dd_precheck.m:23-28`): the first column varies fastest. `itertools.product` and `np.indices(...).reshape(K, -1).T` vary the last column fastest; use `np.stack([g.ravel(order='F') for g in np.meshgrid(*levels, indexing='ij')], axis=1)`.
- `pool.D(combos, k)` with a matrix index, then `reshape(..., nTried, S)` (`dd_exhaustive.m:34`, `46-47`): in numpy `pool.D[combos, k]` already has shape `[nTried, S]`.
- `reshape(I, p * p, n, R)` (`dd_localsearch.m:299-301`, `dd_rowexchange.m:199-202`): the two matrix dimensions are flattened together. G and the informations are symmetric, so the order within a matrix does not matter, but the page order does.

**Implicit expansion.**
- `canLeave & canEnter & (1:Lk) ~= col & ok1` (`dd_localsearch.m:111`): S x 1 with 1 x Lk gives S x Lk. `~=` binds before `&`.
- `s + ((1:Lk) - 1) * S` (`dd_localsearch.m:330`): column plus row gives n x Lk.
- `combos - (0:S - 1)` (`dd_exhaustive.m:28`); `It(:, :, 1, rr) + Q.I(:, :, posA(ii), rr) - ...` (`dd_localsearch.m:284`): one page expanded over the moves; `d .* inv(A .* (d * d')) .* d'` (`dd_critgrad.m:46`): column times matrix times row; `Gk .* reshape(wt, 1, 1, R)`.
- `w(act) .* fm(act)`: both are columns (indexing a column vector with a row index gives a column). `C.w(act)' .* scored(i, act) ./ scale(act)` (`dce_design.m:392`): all rows. In numpy keep these 1-D.

**Order and ties.**
- `sort` is stable; use `np.argsort(kind='stable')` at `dd_localsearch.m:153`, `175`, `dd_rowexchange.m:109`, `116`, `dd_search.m:176`, `241`, `dce_design.m:550`. `Inf` sorts last, NaN after it.
- `min` returns the first minimum (`dd_localsearch.m:193`, `dd_rowexchange.m:145`, `dd_exhaustive.m:74`, `dce_design.m:280`, `394`); `np.argmin` does too. MATLAB `min`, `max` and `sort` skip or postpone NaN, numpy does not: replace NaN by `inf` before `argmin` or `argsort`.
- `mink(d, n)` (`dd_rowexchange.m:93`): the n smallest, equal values in order of index; `np.argsort(d, kind='stable')[:n]`. `maxk` in `dce_design.m:578` only feeds a sum.
- `find(x, 1, 'last')` (`dd_localsearch.m:156`) returns `[]` when nothing is found, and `min([], nTop)` is `[]`; the following `isempty(n)` test (`dd_localsearch.m:167`) relies on it.
- `unique(A, 'rows', 'stable')` (`dd_candidates.m:41`; inside `dd_dups`) keeps first occurrences in order of appearance. `np.unique(axis=0)` sorts: take `return_index=True` and sort the indices.
- `ismember(x, h)` on hashes (`dd_localsearch.m:91-93`, `239-241`, `dd_rowexchange.m:79-81`): `np.isin`. A row is taken out of the comparison by `hOther(s) = NaN` (`dd_rowexchange.m:78`); with integer codes use a value that cannot occur.
- `sortrows` (`dd_search.m:248`): lexicographic by columns from the left; `D[np.lexsort(D.T[::-1])]`.
- `nchoosek(1:n, k)` (`dd_exhaustive.m:26`): lexicographic, as `itertools.combinations(range(n), k)`.

**Rounding.**
- `round(Kicks * [0 0.25 0.5 1])` (`dd_search.m:99`) rounds halves away from zero. Python `round` and `np.round` round halves to even: Kicks 2, 10 and 50 give other stages. Use `math.floor(x + 0.5)`.
- `ceil` and `floor` on quotients: `ceil(Kicks/6)`, `ceil(Kicks/3)`, `ceil(Kicks/12)`, `ceil(Restarts/3)`, `ceil(Restarts/4)`, `floor(4000/Rmax)`, `floor(left/numel(active))`, `floor(R/4) + 1 : ceil(3R/4)`.
- `stage(q) / 2` (`dd_search.m:111`) is not rounded.
- `mod(Seed + 7001, 2^32 - 1)` (`dd_candidates.m:19`): the modulus is 2^32 - 1.

**Paged products.** `pagemtimes(reshape(G, 1, p*p, R), reshape(I, p*p, n, R))` then `sum(..., 3)` (`dd_localsearch.m:301`, `dd_rowexchange.m:199`, `202`) is, in the numpy layouts, `np.einsum('rab,nrab->n', G, I)` or `I.reshape(n, -1) @ G.ravel()`.

**Logical indexing and assignment.** `d(iS) = d(iS) + gN(posB(idx(iS))) - ...` (`dd_localsearch.m:148`), `In(:, :, sw, :) = In(:, :, sw, :) + ...` (`dd_localsearch.m:286`), `alive(nS + 1:end) = false`, `ok(od) = true`. With numpy, `x[mask] += y` is fine; `np.add.at` is only needed for repeated integer indices, which do not occur here.

**Arrays that grow.** `seen{end + 1}`, `ord(end + 1, 1)` (`dd_search.m:250-251`), `mw{i}`, `C.notes{end + 1}`, `cand = [struct(...), cand]` (a new candidate in front, `dce_design.m:303`), `slog = [slog slog2]`. `log = [st{:}]` (`dd_search.m:210`) silently drops the empty cells of the starts that were left out.

**Empty values.** `[]` means "not set" for `Restarts`, `Kicks`, `PanelPolish`, `Normalize`, `Start`, `Checkpoint`, and "no bound" for `lb`, `gC`, `G{m}`, `Q.I{m}`, `pool`. Use `None`.

**Short-circuit evaluation.** `~isempty(free) && cnt{k}(cur) - 1 >= C.lo{k}(cur) && rand(rs) < 0.5` (`dd_initial.m:41`): the random number is drawn only when the first two conditions hold. Keep that order so that the number of draws, and with it the reproducibility for a seed across code versions, is well defined.

**Parallel loops.** `parfor (r = 1:n, nW)` (`dd_search.m:67`, `108`, `158`, `200`): iterations are independent, each creates its own stream, results are written to sliced variables (`Dall{r}`, `fall(r)`, `st{r}`, `notBuilt{r}`), `continue` leaves the slices of that start at their initial values. Nothing depends on the order of the iterations. Checkpoint files are written from inside the loop.

**Time.** `posixtime(datetime('now'))` is wall-clock time. Use `time.monotonic()`.

**Struct arrays.** `[slog.evaluations]`, `[cand.f]`, `{Cs.model(act).type}` collect one field over an array of structs; `arrayfun(@(c) ..., cand)` maps over it.

---

## 4. Proposed Python API

Modules (package `dcedesign`):

| Module | Content |
|---|---|
| `options.py` | `Options`, `make_options` |
| `rng.py` | `stream` (one generator per start, stage and purpose) |
| `search/model.py` | `search_model` |
| `search/precheck.py` | `precheck` |
| `search/initial.py` | `initial_design` |
| `search/kick.py` | `kick` |
| `search/candidates.py` | `CandidatePool`, `candidate_pool` |
| `search/critgrad.py` | `crit_grad` |
| `search/localsearch.py` | `ColumnInfo`, `SearchStats`, `column_info`, `local_search`, `swap_moves`, `level_moves` |
| `search/rowexchange.py` | `row_exchange` |
| `search/exhaustive.py` | `exhaustive_search` |
| `search/multistart.py` | `Candidate`, `ScheduleInfo`, `multistart_search`, `optimise`, `kick_rounds`, `distinct_best`, `halving_stages`, `adaptive_constants` |
| `design.py` | `dce_design`, `block_design`, `search_objective`, `tail_share`, `laplace_criterion`, `default_effort`, `choose_method` |

```python
# options.py
@dataclass
class Options:
    Seed: int = 1
    Restarts: int | None = None
    Kicks: int | None = None
    Method: str = "auto"
    CandidateMax: int = 3000
    ExhaustiveMax: float = 2e6
    KickSize: int = 2
    Schedule: str = "halving"
    Extend: int = 2
    MaxPasses: int = 200
    Tol: float = 1e-9
    MaxTime: float = math.inf
    Parallel: str | bool = "auto"
    BayesDraws: int = 128
    EvalBayesDraws: int = 2048
    ScreenDraws: int = 8
    ScreenTop: int = 4
    FullCheck: bool = False
    RandomDraws: int = 128
    EvalRandomDraws: int = 1000
    DrawType: str = "sobol"
    PanelSurrogate: str = "laplace"
    LaplaceDraws: int = 32
    PanelPolish: int | None = None
    PanelIntegration: str = "importance"
    PanelDraws: int = 32
    EvalPanelDraws: int = 128
    PanelExactMax: int = 5000
    PanelRespondents: int = 500
    EvalPanelRespondents: int = 8000
    PanelBayesDraws: int = 16
    Normalize: bool | None = None
    Candidates: int = 3
    Block: bool = True
    BlockRestarts: int = 30
    Start: object = None
    Checkpoint: str = ""
    Verbose: int = 1
    method: str = "auto"          # effective method, set by dce_design
    deadline: float = math.inf    # value of time.monotonic() at which MaxTime is reached

def make_options(spec: Mapping[str, Any] | None = None, /, **name_value: Any) -> Options:
    """Defaults, then spec['search'], then keyword arguments; names without regard to case.
    Raises DceError('options:unknown' | 'options:type' | 'options:value', ...)."""

# rng.py
START, KICK, FINAL, MORE_DRAWS, POOL, PRECHECK = 0, 1, 2, 3, 4, 5
def stream(seed: int, purpose: int, stage: int = 0, index: int = 0) -> np.random.Generator:
    """np.random.Generator(np.random.PCG64(np.random.SeedSequence([seed, purpose, stage, index])))."""

# search/model.py
def search_model(C: Compiled, o: Options) -> Compiled: ...

# search/precheck.py
def precheck(C: Compiled, has_start: bool) -> bool:
    """True: random starts are pointless. Raises DceError('search:infeasible', ...)."""

# search/initial.py
def initial_design(C: Compiled, rng: np.random.Generator) -> NDArray[np.int64]:
    """[S, K] level indices (0-based). Raises DceError('search:infeasible', ...)."""

# search/kick.py
def kick(C: Compiled, D: NDArray[np.int64], rng: np.random.Generator, n: int) -> NDArray[np.int64]: ...

# search/candidates.py
@dataclass
class CandidatePool:
    D: NDArray[np.int64]                 # [nCand, K]
    all: bool
    code: NDArray[np.int64]              # [nCand] row codes (MATLAB: hash)
    X: list[NDArray[np.float64] | None]  # per model [nCand, J, P]
    I: list[NDArray[np.float64] | None]  # per model [nCand, Rc, Pt, Pt]
    rsub: list[NDArray[np.int64] | None] # per model: draws covered by I (0-based)
    full: NDArray[np.bool_]              # [M]
def candidate_pool(C: Compiled, DR: Sequence[Draws], o: Options) -> CandidatePool: ...

# search/critgrad.py
def crit_grad(It: NDArray[np.float64], Mm: Model, crit: str) -> NDArray[np.float64] | None:
    """It [R0, P0, P0] -> G [R0, P0, P0]; None when a parameter is not identified for some draw."""

# search/localsearch.py
@dataclass
class SearchStats:
    passes: int = 0
    evaluations: int = 0
    moves: int = 0
    timedOut: bool = False
    rowMoves: int = 0
    kicks: int = 0
    seconds: float = 0.0
    objective: float = math.inf

@dataclass
class ColumnInfo:
    D: NDArray[np.int64]                 # [S, K] rows this was computed for (-1 = never)
    ok: NDArray[np.bool_]                # [Lk, S]
    code: NDArray[np.int64]              # [Lk, S]
    mirror_code: list[NDArray[np.int64]] # per mirror pair [Lk, S]
    I: list[NDArray[np.float64] | None]  # per model [Lk, S, R, Pt, Pt]

def column_info(C: Compiled, D: NDArray[np.int64], DR: Sequence[Draws], act: Sequence[int], k: int,
                cached: ColumnInfo | None, mirror_weights: Sequence[NDArray[np.int64]]) -> ColumnInfo: ...
def swap_moves(col: NDArray[np.int64], ok: NDArray[np.bool_], code, mirror_code
               ) -> tuple[NDArray[np.int64], NDArray[np.int64]]:
    """Rows (a, b), a < b, in the MATLAB order (by b, then a)."""
def level_moves(col, cnt, lo, hi, ok) -> tuple[NDArray[np.int64], NDArray[np.int64]]:
    """(row, new level), ordered by level, then row."""
def local_search(C: Compiled, D: NDArray[np.int64], DR: Sequence[Draws], o: Options,
                 rng: np.random.Generator, cache: list[ColumnInfo | None] | None = None,
                 quick: bool = False
                 ) -> tuple[NDArray[np.int64], float, SearchStats, list[ColumnInfo | None]]: ...

# search/rowexchange.py
def row_exchange(C: Compiled, D: NDArray[np.int64], DR: Sequence[Draws], o: Options,
                 rng: np.random.Generator, pool: CandidatePool
                 ) -> tuple[NDArray[np.int64], float, SearchStats]: ...

# search/exhaustive.py
def exhaustive_search(C: Compiled, DR: Sequence[Draws], o: Options, pool: CandidatePool
                      ) -> tuple[NDArray[np.int64], float, int, int]:
    """(D, f, nTried, nValid)."""

# search/multistart.py
@dataclass
class Candidate:
    D: NDArray[np.int64]
    f: float

@dataclass
class ScheduleInfo:
    schedule: str
    rounds: int = 0
    kickRounds: int = 0
    agreed: bool = False
    extended: int = 0
    chains: int = 0

def halving_stages(kicks: int) -> tuple[int, int, int]: ...
def adaptive_constants(kicks: int) -> tuple[int, int, int]:
    """(batch, idleMax, budget)."""
def distinct_best(Dall: Sequence[NDArray[np.int64] | None], fall: NDArray[np.float64], n: int) -> list[int]: ...
def optimise(C, D, DR, o, rng, pool, cache, quick
             ) -> tuple[NDArray[np.int64], float, SearchStats, list[ColumnInfo | None]]: ...
def kick_rounds(C, D, f, stats, DR, o, rng, pool, n: int, idle: int, idle_max: float
                ) -> tuple[NDArray[np.int64], float, SearchStats, int]: ...
def multistart_search(C: Compiled, DR: Sequence[Draws], o: Options,
                      D0: NDArray[np.int64] | None = None, n_restarts: int | None = None,
                      pool: CandidatePool | None = None
                      ) -> tuple[list[Candidate], list[SearchStats], int, ScheduleInfo]:
    """(cand, log, nLeftOut, info); raises DceError('search:infeasible' | 'search:notIdentified', ...)."""

# design.py
def default_effort(C: Compiled, Cs: Compiled, DR: Sequence[Draws], o: Options) -> Options:
    """Fills Restarts, PanelPolish, Kicks where they are None."""
def choose_method(C: Compiled, o: Options) -> tuple[str, str]:
    """(effective method, methodReason)."""
def dce_design(spec: Mapping[str, Any] | str | os.PathLike, /, **options: Any) -> Result: ...
```

**Random streams.** One generator per (seed, purpose, stage, start), as in the table of 2.13, with separate purposes for the adaptive batches and the final look so that no two uses share a stream. Equivalents: `randi(rs, n)` is `rng.integers(n)` (0-based); `randperm(rs, K)` is `rng.permutation(K)`; `randperm(rs, S, 2)` is `rng.choice(S, 2, replace=False)`; `rand(rs)` is `rng.random()`.

**Row codes instead of hashes.** Use an exact code: `code = D @ weights` with `weights[k] = prod(L[:k])` (int64) while `prod(L) < 2**62`; the code of the mirror image of a row is `D @ weights[pm]` with `pm` the identity permutation with `ka` and `kb` exchanged (mirror pairs have equal numbers of levels, so this is the code of a valid row). For larger problems compare rows through a structured view of the `int16` rows or through 64-bit random weights confirmed by a comparison of the rows. This removes the false matches that the MATLAB hash allows (section 6).

**Vectorising the hot loop.** The MATLAB code is already organised around whole columns; the same structure works in numpy.

1. Store `QI[m]` level-major and C-contiguous, `[Lk, S, R, Pt, Pt]`, and `Is[m]` as `[S, R, Pt, Pt]`. The first-order value of every (row, level) of a column is then one matrix-vector product:
   ```python
   g = G.ravel()                                            # [R * Pt * Pt]
   gN = (QI.reshape(Lk * S, -1) @ g).reshape(Lk, S)         # all rows with all levels
   gO = Is.reshape(S, -1) @ g                               # all current rows
   d = gN[levA, rowA] - gO[rowA]                            # all moves
   d[:nS] += gN[levB, rowB[:nS]] - gO[rowB[:nS]]            # second half of the swaps
   lb = obj + w[m] * d
   ```
   This costs `S * Lk * R * Pt^2` multiplications per column and model and no Python loop over moves.
2. Evaluate the selected moves in one stacked call, in the chunk sizes of the MATLAB code (16, 64, 256, ... up to `batch`):
   ```python
   In = It[None] + QI[levA[ii], rowA[ii]] - Is[rowA[ii]]    # [n, R, Pt, Pt]
   sw = is_swap[ii]
   In[sw] += QI[levB[ii[sw]], rowB[ii[sw]]] - Is[rowB[ii[sw]]]
   f = crit(In, Mm, crit_name)                              # [n]
   ```
   `crit` should rest on a port of `dd_logdet` that loops over the Pt pivots and is vectorised over all leading axes (`A[..., j+1:, j+1:] -= v[..., :, None] * v[..., None, :] / d[..., None, None]`). The cost in interpreted code is then Pt steps per call whatever the number of moves, so many moves per call are cheap and single-move calls are expensive. Do not evaluate moves one by one.
3. `crit_grad`: invert all draws at once, `np.linalg.inv(A * (d[:, :, None] * d[:, None, :]))` on `[R, n0, n0]`, after the same `dd_logdet` test for singular pages.
4. Updating after a move is two in-place additions on `It[m]` and two row assignments in `Is[m]`; recompute `It[m] = Is[m].sum(0)` once per pass as MATLAB does.
5. `column_info`: recompute only the rows whose other columns changed, in one call of the row-information function for `n * Lk` tasks. A further saving that keeps the result: the regressors of a row with another level in column k differ from the present ones only in the terms of `colTerms[k]` (the third argument of `dd_X` exists for this and is not used by the MATLAB search).
6. Row exchange: the gradient scoring of all candidates is one product `pool.I[m].reshape(nCand, -1) @ G[rsub].ravel() * (R / Rc)`, computed only after an accepted move; per row the feasibility mask over candidates is K vector comparisons and two `np.isin` calls.
7. `initial_design` and `kick` are interpreted loops. Keep them cheap: test only the changed rows with the row rules, and find repeated rows through sorted codes (`np.unique(code, return_index=True)`); the rule "a row is bad when it repeats an earlier row" must be kept, because it decides which rows are repaired.
8. Starts and chains are independent; `concurrent.futures.ProcessPoolExecutor` over starts gives the same result as the serial loop because every task builds its own generator.
9. Possible later step, to be validated against `crit`: for the D-error with one draw, the change of the log-determinant by a swap is a low-rank update (each task contributes `Z'Z` with `Z` of J rows), so all moves of a column can be evaluated exactly from one factorisation of `It`. The values agree only to rounding, so ties and the test for singular matrices can come out differently; keep the plain version as the reference.

---

## 5. What can and cannot be identical to MATLAB

### Cannot be identical, only equivalent

Everything that depends on MATLAB's random streams (`mrg32k3a` with substreams, `mt19937ar`, the internal algorithms of `randi` and `randperm`):

- every random starting design (`dd_initial`), every perturbation (`dd_kick`), the order of columns and rows in every pass; therefore the local optima reached, the final design, and all counts in `result.search` (`evaluations`, `moves`, `rowMoves`, `startObjectives`, `startKicks`, `schedule`, `distinctOptima`, `seconds`);
- which starts are left out (`nLeftOut`) and the corresponding note;
- the candidate pool when it is a random sample (more than `CandidateMax` feasible tasks, or more than `20 * CandidateMax` tasks in all), and with it row exchange on such problems;
- the percentages in the messages of `dce:search:infeasible` (shares of 4000 random tasks), and in borderline cases the outcome of the test "none of 4000 random tasks is feasible";
- the prior and coefficient draws (scrambled Sobol or randomised Halton points of MATLAB): search objectives of Bayesian, `rp` and Laplace models agree only to the accuracy of the integration; reference values for these models need the draws passed in from MATLAB;
- which moves the `ScreenDraws` screening lets through, for the same reason;
- everything cut short by `MaxTime`.

Equivalence to test instead: over several seeds the final objective of the Python search is as good as MATLAB's within a tolerance (for fixed-prior multinomial logit designs evaluate both designs with the same deterministic criterion); on problems small enough to enumerate, the default search reaches the optimum of `exhaustive_search`; every returned design passes the checks; the running objective equals a fresh evaluation of the design.

### Can be tested exactly

Deterministic functions, with inputs worth storing in reference files written from MATLAB:

1. **Options.** Defaults; precedence (defaults, `spec.search`, arguments); names in any case; every error identifier and message of 2.2 (for example `Kicks = -1`, `Method = 'x'`, `PanelDraws = 8`, an odd number of arguments, an unknown name).
2. **Schedule arithmetic.** `halving_stages` for Kicks 0, 1, 2, 3, 6, 10, 24, 50, 60, 240, 480, 960 (values in 2.7); `idleMax = max(15, stage / 2)`; `adaptive_constants` (Kicks 240: 20, 60, 480; Kicks 24: 4, 12, 48; Kicks 60: 5, 15, 120); the adaptive loop with a stub in place of `kick_rounds` (scripted objectives and idle counts) for `agreed`, the dropping of chains, `extended` and the budget.
3. **Defaults of the effort and the method.** `default_effort` and `choose_method` on small compiled specifications: fixed priors, Bayesian priors, an `rp` model, a panel model with each surrogate, 25 parameters, `S * K >= 600`; exact and loose level frequencies with every requested method; the `methodReason` strings.
4. **`search_model`.** Field by field for each surrogate and for `stat = 'median'`.
5. **`distinct_best`.** Lists with equal objectives, with `Inf`, and with designs that differ only in row order.
6. **Move lists.** For a given design and column: the swap list (pairs and their order), the level-change list, `ok` and the duplicate exclusions, with and without mirror pairs.
7. **Criterion change of a given move.** For a given design, column and move: the first-order value `lb` and the exact objective after the move (`moveValues`), for the D-error and the A-error, with nuisance and with known parameters, with fixed priors and with draws passed in. Also: after applying the move, the updated `It` equals the sum of the row informations of the new design.
8. **`crit_grad`.** Against MATLAB for given `It` (mean, `midmean`, both criteria, both `exMode`, a Laplace surrogate), and against central finite differences of the criterion along random symmetric directions. `None` for a singular page.
9. **Candidate pool, enumerated case.** For a small specification with constraints: `D` (order included), `all`, `full`, `rsub`, `X`, `I`. With fixed priors nothing depends on random numbers.
10. **`exhaustive_search`.** `D`, `f`, `nTried`, `nValid` on a small problem, with `unique` true and false, with a mirror pair, and the three size errors.
11. **`precheck`,** enumerable case: the counts in the messages and which message is raised; `True` with a start on a constructed large problem without feasible tasks.
12. **Fixed points.** A design that the MATLAB search returned after its final look (`quick = false`, fixed priors, no time limit reached, fewer than `MaxPasses` passes) must come back unchanged from `local_search(..., quick=False)` with zero moves, for any column order; likewise from `row_exchange` when the method was `'both'` and all feasible tasks are candidates. This tests the whole move generation and the bounds without matching random numbers. It holds only if the Python code excludes the same moves as MATLAB (item 16 of section 6); the order of the rows does not matter.
13. **Starting design handling.** A start that breaks a rule or a frequency gives the note of 1.9 and is not used; a valid start is start 1 (with `Restarts = 1`, `Kicks = 0` and a locally optimal start the result is that design).
14. **Property tests** for the random parts: `initial_design` returns feasible designs within the frequency bounds and without repeats; `kick` keeps feasibility and level counts and changes at most `2 * n` cells of the design; the same seed gives the same result twice, with and without parallel workers.

---

## 6. Surprises, ambiguities and things not to copy

1. **Laplace surrogate counts as "costly"** (`dce_design.m:147`). `DR(m).R` of a Laplace surrogate is the number of stacked coefficient draws (at least 2), so `any(DR(act).R > 1)` is always true with a panel model and the default surrogate, and `Restarts` defaults to 4. The option comment and the README name only Bayesian priors, `rp` models, 25 parameters and `S * K >= 600`. The neighbouring tests (`dce_design.m:155`, `201`) exclude Laplace models on purpose. Whether this one is meant is not clear from the code. Copy the behaviour so that the defaults agree, and document it.
2. **`Kicks` default with `PanelSurrogate = 'mnl'`** is 240 (or 24 with Bayesian priors), not 60: the value 60 applies only to Laplace surrogates (`dce_design.m:154-163`), although the option comment says "60 with a panel model".
3. **Note about a rejected start counts tasks only** (`dce_design.m:131`). When the start fails on level frequencies alone, the note says "(0 tasks)".
4. **`D0` is replaced** by the best design of the short pre-search in the branch for several models with a panel model and `Normalize = false` (`dce_design.m:247`).
5. **Checkpoints are overwritten.** The reference searches clear `Checkpoint`, the second (swap-only) search does not (`dce_design.m:314-316`): it writes the same file names as the main search.
6. **The candidate from more prior draws is put first** with an objective computed on the search draws (`dce_design.m:302-305`), so `result.search.candidates.SearchObjective` is not sorted and candidate 1 need not have the best search objective.
7. **Reference searches can use more starts than the main search**: `max(2, ceil(Restarts / 3))` is 2 when `Restarts` is 1 (`dce_design.m:220`). After `dd_precheck` returned true (`Restarts = 1`), the second start of each reference search fails in `dd_initial` after 8 long attempts and is left out.
8. **The early feasibility test builds designs twice** (`dd_search.m:56-66`): the designs of the first starts are built, discarded and built again in the main loop. It also uses `o.Restarts` where the loop uses `nRestarts`. In Python build each start once and keep it.
9. **Reused substreams.** In the adaptive schedule, batch 4 uses substream `4e6 + start`, the same as the final look (`dd_search.m:160`, `202`); stage and batch numbers share the formula `1e6 * q + start`. Harmless for correctness, but the random numbers are not independent. Use separate purposes in `stream`.
10. **`info.chains` stays 0 with the halving schedule**, and `info.rounds` counts stages there but batches in the adaptive schedule (`dd_search.m:96`, `116`, `137`, `151`).
11. **"Agreed" means equal objectives, not equal designs** (`dd_search.m:178`). Two different designs with the same objective (for example designs that differ by relabelling) end the adaptive search once both are idle for `batch` rounds.
12. **Distinct designs are compared after sorting rows only** (`dd_search.m:248-249`): mirror images and relabelled designs count as distinct optima.
13. **The final look does not add its time** to `seconds` (`dd_search.m:203-205`).
14. **`dd_localsearch` does nothing when K is 1** (`dd_localsearch.m:319-320`): with a single design column, `other` is empty, no row is ever marked for computation, `Q.ok` stays false and no move is generated. Swaps would not change such a design, but level changes would. Row exchange covers the case when the method is `'both'`; with `Method = 'swap'` it is a defect. In Python compute all rows on first use regardless of K.
15. **Hash collisions.** `C.hashW` holds random integers up to 2^20 and the hash is the linear form `D * hashW`. Two different rows can share a hash. Hashes are used only to exclude moves (`dd_localsearch.m:91-93`, `104`, `239-243`; `dd_rowexchange.m:75-82`; `dd_exhaustive.m:45-52`), so a collision can hide a valid move or a valid design from the exhaustive search, never admit a repeated row. Use exact codes.
16. **Own row in the duplicate test** (`dd_localsearch.m:91-93`): the table of new tasks is compared with all current rows, including the row that is being changed. A level change or swap that would turn a row into the mirror image of its own old self is therefore excluded. `dd_rowexchange.m:77-78` removes the row from the comparison. The exclusion in the local search only loses a move (one that matters when the two alternatives of the mirror pair differ in a constant or an alternative-specific coefficient). Copy it at first, so that the fixed-point tests of section 5 agree with MATLAB, and state in the code which rule is used.
17. **The first-order value is used as a bound also when it is none** (`dd_localsearch.m:189`): for `midmean` and Laplace models `lb(c0) >= fb` still ends the evaluation of the remaining moves. It is a heuristic there.
18. **Deadline tests are sparse** (section 1.7): none after a pass without improvement, so the wide pass always runs; none before a start begins. `MaxTime` is a soft limit.
19. **`dd_exhaustive` raises the MaxTime error even after the last chunk** (`dd_exhaustive.m:79-81`): if the deadline passes during the final chunk, all designs have been evaluated and the error is still raised. Test the deadline only when chunks remain.
20. **Dead code and unused values.** `X{m}` in `dd_rowexchange.m:25`, `30`, `163` is updated and never read. The second output `exact` of `dd_critgrad` is used by no caller (the local searches compute their own, `dd_localsearch.m:50`, `dd_rowexchange.m:58-61`). `L = Mm.lap` in `dd_critgrad.m:87` is unused. The `median` branch of `dd_critgrad.m:66-71` cannot be reached from the search, because `dd_searchmodel` turns `median` into `midmean`.
21. **Repeated gradient attempts** (`dd_rowexchange.m:84-86`, `192-196`): when the gradient is not available (a model not identified for some draw while the objective is finite, possible with `midmean`), `gradients()` is called again for every row of the pass.
22. **Row exchange evaluates all feasible candidates at once** when there is no gradient (`dd_rowexchange.m:130-131`), which can be several thousand information matrices per draw in one call. Chunk it in Python.
23. **Memory tests use `Pt` of the panel model** for a Laplace surrogate (`dd_candidates.m:57`, `62`), although its row informations are P x P. The limits are therefore reached earlier than necessary; `dd_localsearch.m:51` uses the actual size.
24. **Options that are not validated**: `Tol`, `ExhaustiveMax`, `FullCheck`, `Normalize`, `Block`, `Start`. `PanelRespondents` and `EvalPanelRespondents` are not tested for being integers although the message says so (`dd_options.m:81-84`). `Parallel` also accepts `'on'` and `'off'`, which the message does not mention. `MaxPasses = Inf` passes the integer test.
25. **Error identifier for an odd number of arguments** is `dce:options:type` in `dd_options.m:56-58`; `AGENTS.md` also lists `dce:options:pairs`, which only `dce_cli.m` raises.
26. **`DrawType` changes silently** to `'halton'` when MATLAB has no Sobol generator (`dd_options.m:92-96`); `result.search.options.DrawType` then shows `'halton'`. Not needed in Python (`scipy.stats.qmc`).
27. **Two fields for the method.** `o.Method` is what was requested, `o.method` what is used (`dd_options.m:111`, `dce_design.m:185`). Both end up in `result.search.options`.
28. **`dd_precheck` uses the fixed seed 4711** and the note in `dce_design.m:138` has the number 4000 written into its text.
29. **`dd_initial` can report "(excluded by: )"** with nothing after the colon when all random tasks are feasible and the failure came from level frequencies or repeated rows (`dd_initial.m:94-97`).
30. **`dd_kick` only swaps**, also where level frequencies have room, and may return the design unchanged after `200 * n` failed tries (`dd_kick.m:7`); the round then optimises the same design again with another column order.
31. **Validation settings differ from reporting settings** (`dce_design.m:200-205`, `301`): candidates are chosen with seed `Seed + 7331`, at most 2000 panel respondents and at least 8192 prior draws; the reported values use `Seed`, `EvalPanelRespondents` and `EvalBayesDraws`. The reported score of the chosen design is therefore not the score it was chosen on. This is intended (no selection on the reporting sample) and must be kept.
32. **`spec.type` is dispatched before compilation** (`dce_design.m:72-92`), so for `'full'` and `'orthogonal'` the specification is validated by those functions, and the options of `dce_design` are passed to them unchecked.
33. **Wall-clock deadline** (`dd_options.m:148`): `datetime('now')` is local time and jumps with clock changes. Use a monotonic clock.

Not worked out from the source alone: whether item 1 is intended; the exact behaviour of MATLAB `mink` on ties and of `save` with a non-`.mat` extension were taken from the documented behaviour, not tested; `dd_tolevels`, `dce_readngd`, `dd_measures`, `dd_panelpolish` and `dce_block` were read only as far as their interfaces.
