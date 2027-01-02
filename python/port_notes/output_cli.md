# Port notes: result struct, report, export, command line, grading

Area: `private/dd_result.m`, `dce_report.m`, `dce_export.m`, `private/dd_checkfree.m`,
`private/dd_saved.m`, `private/dd_asciijson.m`, `private/dd_fullpath.m`, `dce_cli.m`,
`tests/ai_tasks/` (`check_ai_task.m`, `grade_ai_run.m`, `make_ai_refs.m`, `tasks.json`).
Read for context: `dce_check.m`, `dce_evaluate.m`, `private/dd_measures.m`,
`private/dd_readspec.m`, `private/dd_options.m`, parts of `dce_design.m`, `dce_full.m`,
`dce_orthogonal.m`, `private/dd_compile.m`, `AGENTS.md`, `SPEC.md`, `README.md`.

State of the source: commit `10249d7`, toolbox version string `0.5.0`
(`private/dd_version.m:3`). All `file:line` references are to that commit.

Conventions used below:

- Format strings are quoted as MATLAB `sprintf` formats with the doubled quote already
  resolved (`''` is written `'`). `%%` is a literal percent sign, in MATLAB and in
  Python's `%` operator alike.
- "Not verified" marks a statement about a MATLAB built-in that rests on memory of the
  documentation and was not checked by running MATLAB (running MATLAB was outside this
  task). Each one names the one-line check that settles it.
- MATLAB indices are 1-based. Where a number is a label for a person (task, block,
  design number, rule code) the Python port keeps the 1-based value.

Contents: 1 result struct, 2 report, 3 export, 4 command line, 5 grading scripts,
6 MATLAB behaviours to watch, 7 proposed Python API and exact tests, 8 surprises.

---

## 1. The result struct (`dd_result` and what callers add)

`R = dd_result(C, D, y, o, meas)` (`private/dd_result.m:1`): `C` compiled specification,
`D` S-by-K level indices, `y` S-by-1 block of each row (or `[]`), `o` options struct
(`dd_options`), `meas` output of `dd_measures(C, D, y, o)`. If `y` is empty it becomes
`ones(S, 1)` (`dd_result.m:6-8`). The caller has already sorted the rows by block.

### 1.1 Fields set by `dd_result`, in the order of creation

The order matters: `jsonencode` and `fieldnames` keep it.

| # | Field | MATLAB type, shape | Where it comes from |
|---|---|---|---|
| 1 | `name` | char row | `C.name`: `spec.name`, default `'design'` (`dd_compile.m:23-27`) |
| 2 | `toolbox` | char | `['DCE-design ' C.version]`, i.e. `DCE-design 0.5.0` (`dd_result.m:18`) |
| 3 | `created` | char, 19 characters | `char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'))`: local time, no zone (`dd_result.m:19`) |
| 4 | `specHash` | char, 16 lower-case hex digits, or `''` | `C.hash = dd_spechash(spec)`: first 16 hex digits of SHA-256 of `jsonencode(spec)` after removing the fields `search`, `notes`, `source`; `''` when Java is not available (`dd_spechash.m:3-11`) |
| 5 | `seed` | double scalar | `o.Seed` |
| 6 | `design` | table, S rows, 2 + K variables | `Task` = 1..S, `Block` = `y`, then one variable per design column holding level **values** `C.LV{k}(D(:, k))` (`dd_result.m:9-14`). Variable names: section 1.2 |
| 7 | `columns` | 1-by-K cell of char | `C.colName`: `'alt.attr'`, or the bare attribute name for a scenario column. Scenario columns come first, then alternative by alternative in the order of `spec.attributes` (`dd_compile.m:266-288`) |
| 8 | `levels` | S-by-K double | `D`, level **indices** 1..L_k |
| 9 | `blocks` | S-by-1 double | `y`, labels 1..B; all ones without blocks |
| 10 | `rows` | double scalar | S = `size(D, 1)` |
| 11 | `alternatives` | 1-by-J cell of char | `C.altNames` |
| 12 | `criterion` | `'d'` or `'a'` | `C.criterion` |
| 13 | `weights` | 1-by-M double (row) | `C.w'` |
| 14 | `objective` | double scalar | `meas.objective`: sum over models with `w > 0` of `w(m) * criterion(m)` on the evaluation draws (`dd_measures.m:106-115`). Can be `Inf` |
| 15 | `models` | 1-by-M struct array | `meas.models`, fields in 1.3 |
| 16 | `probabilities` | S-by-J double | choice probabilities at the prior means of model 1; for a mixed logit the mean over its random draws (`dd_measures.m:117-130`) |
| 17 | `meanShare` | 1-by-J | `mean(P, 1)` |
| 18 | `utilityBalance` | scalar | `100 * mean(prod(P * J, 2))` |
| 19 | `maxProbability` | S-by-1 | `max(P, [], 2)` |
| 20 | `levelCounts` | Lmax-by-K, `NaN` below row L_k | count of each level of each column (`dd_measures.m:136-141`) |
| 21 | `correlations` | K-by-K | `corrcoef` of the level values; a K-by-K matrix of `NaN` when any column has zero standard deviation (`dd_measures.m:147-152`) |
| 22 | `checks` | scalar struct | fields in 1.4 |
| 23 | `sampleSize` | 1-by-n struct array, n <= M, possibly 0-by-0 | section 1.5 |
| 24 | `blocking` | `[]` | filled by callers (1.6) |
| 25 | `search` | `[]` | filled by callers (1.6) |
| 26 | `advice` | `[]` | filled by callers with `dd_advice(C, result)` |
| 27 | `notes` | n-by-1 cell of char | `C.notes(:)`; callers append |
| 28 | `spec` | scalar struct | `C.spec`: the specification as compiled (after the caller's changes to `rows`, `blocks`; with `source` when it was read from a file, `dd_readspec.m:29`) |

`meas.values` (level values, `dd_measures.m:146`) is computed but not copied into the
result.

### 1.2 Names of the design table variables

`dd_result.m:13`:

```matlab
vn = matlab.lang.makeUniqueStrings(matlab.lang.makeValidName(strrep(C.colName, '.', '_')), {'Task', 'Block'});
T = array2table([(1:S)' y V], 'VariableNames', [{'Task', 'Block'}, vn]);
```

So `a.cost` becomes `a_cost`, a scenario column keeps its name, and a name that collides
with `Task`, `Block` or an earlier column gets `_1`, `_2`, ... (section 6.3). All values
are doubles. `dd_tolevels.m:15-26` rebuilds the same names when a design table is read
back, and also accepts the plain `alt.attr` names, then a case-insensitive match.

### 1.3 `models(m)` (built in `dd_measures.m:36-113`), fields in order

Pt = number of parameters of the model (coefficients, then the spreads of the random
ones, named `sd(<coefficient>)`).

| Field | Type, shape | Content |
|---|---|---|
| `name`, `type` | char | model name; `'mnl'`, `'rp'`, `'rppanel'` |
| `parameters` | Pt-by-1 cell | `Mm.thNames(:)`; a coded coefficient is named `par[level]` |
| `prior` | Pt-by-1 | `[Mm.b0; Mm.s0(Mm.ridx)]`: prior means, then spreads |
| `inCriterion` | Pt-by-1 logical | `Mm.eff(:)` |
| `panelIntegration` | `[]`, or struct for `rppanel` | `integration` (`'prior'` or `'importance'`), `tasks`, `ess`, `noise`, `pooled` (logical), `se`, and with importance sampling `drawsPerSetByBlock` (`dd_designinfo.m:73-82`) |
| `information` | Pt-by-Pt | Fisher information of one replication of the design at the prior means |
| `method` | char | `'analytical'`, `'simulated probabilities'` (rp), or the text of `dd_panelinfo` |
| `DerrorFixed`, `AerrorFixed` | scalar | at the prior means; `Inf` when not identified |
| `avc` | Pt-by-Pt | covariance; `NaN` rows and columns for parameters taken as known; all `NaN` when not identified |
| `se`, `tRatio`, `Sestimate` | Pt-by-1 | for one replication; `tRatio = abs(prior) ./ se`; `Sestimate = (1.96 * se ./ abs(prior)).^2`, `NaN` where the prior is 0 |
| `identified` | logical scalar | log-determinant finite |
| `stat` | char | `'fixed'`, `'mean'` or `'median'` |
| `Derror`, `Aerror` | scalar | over the prior draws (equal to the `...Fixed` values when `stat` is `'fixed'`) |
| `bayes` | `[]`, or struct | `draws`, `mean`, `median`, `sd`, `min`, `max`, `q05`, `q95`, `shareNotIdentified` (`dd_measures.m:97-99`) |
| `criterion` | scalar | `Derror` or `Aerror`, according to `C.criterion` |

### 1.4 `checks` (`dd_measures.m:155-165`)

| Field | Type | Content |
|---|---|---|
| `constraintsOK` | logical | all rows pass `dd_rowok` |
| `violations` | n-by-2 double (0-by-2 when none) | `[task, rule]`: task number 1..S and rule code 1..5 |
| `violationRules` | 1-by-5 cell | `{'reject expression', 'require expression', 'dominated alternative', 'identical alternatives', 'maxProb'}`: the text of rule codes 1..5 |
| `duplicateTasks` | 1-by-n double (row, may be empty) | task numbers that repeat an earlier task |
| `frequenciesOK` | logical | observed level counts inside `C.lo`, `C.hi` |
| `identified` | logical | all models identified at the prior means |

### 1.5 `sampleSize` (`dd_result.m:39-56`)

Initialised as an empty struct array with the fields `model`, `replications`,
`respondents`, `tasksPerRespondent`, `weakest`. For every model `m`:

```
se = models(m).Sestimate;  se(~inCriterion) = NaN
skip the model if no entry of se is finite
[w, iw] = max(se)                       (NaN ignored; first maximum)
k = max(blocks)                         (number of blocks)
if type is 'rppanel' and C.panelUnit is 'design': k = 1
entry = {model: name, replications: w, respondents: ceil(w * k - 1e-9),
         tasksPerRespondent: S / k, weakest: parameters{iw}}
```

`tasksPerRespondent` is not rounded: with unequal blocks it is a fraction.

### 1.6 Fields that callers add or replace

| Caller | What | Where |
|---|---|---|
| `dce_design` (efficient) | `blocking` = struct `Psi`, `PsiBound`, `absentLevels`, `absentAvoidable`, `blockSizes`, `extremeColumns` (cell of column names), `extremesOK` (logical), `informationShare`, `leaveOneBlockOut` (the last two `[]` without priors); `[]` when `C.B < 2` or option `Block` is false | `dce_design.m:433`, struct built at `dce_design.m:552-559` |
| | `search` = struct with, in order: `options` (the options struct without `deadline` and `Start`, defaults resolved, plus the lower-case duplicate `method`), `seconds`, `starts`, `evaluations`, `startObjectives` (1-by-starts), `startKicks`, `schedule` (struct `schedule`, `rounds`, `kickRounds`, `agreed`, `extended`, `chains`, or `[]` for an exhaustive search; `dd_search.m:96`), `timedOut`, `distinctOptima`, `method`, `methodReason`, `moves`, `rowMoves`, `candidatePool`, `exhaustive` (`[]` or struct `sets`, `designs`), `normalized`, `reference` (1-by-M), `evaluationReference` (1-by-M), `evaluatedScore`, `surrogateScale` (1-by-M), `candidates` (table: `Candidate`, `Method`, `SearchObjective`, `Score`, `Criterion` (1-by-M per row), `Chosen`), `chosenMethod`, `panelSurrogate`, `panelStage` (`[]` or struct), `laplaceStage` (`[]` or struct `moves`, `before`, `after`) | `dce_design.m:436-514` |
| | notes appended: enumeration, panel stages, starts left out, `MaxTime (%g s) was reached; the design is the best found so far.`, the normalisation note | `dce_design.m:455-513`; earlier notes go into `C.notes` at `dce_design.m:131`, `138` |
| | `advice = dd_advice(C, result)` after `search` is set | `dce_design.m:518` |
| `dce_evaluate` | notes: `Observed level frequencies are outside the specification bounds; compare levelCounts with the specified frequencies.`; `Panel mixed logit: no blocks were given, so a respondent is assumed to answer every row.`; `The file has %d block(s); the specification requested %d. Evaluation uses the block labels in the file.` | `dce_evaluate.m:98-106` |
| | `advice = dd_advice(C, result)`; `blocking` and `search` stay `[]` | `dce_evaluate.m:107` |
| `dce_full` | `spec` and `specHash` replaced (type `'full'`, rows as asked), `blocking` (same struct as above, no information shares), `search` = struct `construction`, `possibleTasks`, `feasibleTasks`, `distinctTasks`, `seed` | `dce_full.m:114-138` |
| `dce_orthogonal` | `spec`, `specHash`, `blocking`, `search` = struct `construction`, `type`, `orthogonal`, `rows`, `rowsRequested`, `maxCorrelation`, `blockInArray`, `ordersTried`, `seed`; four possible notes | `dce_orthogonal.m:240-290` |

`dce_evaluate` keeps the rows in the order given and renumbers the block labels 1..B in
the order of their sorted values (`[~, ~, blocks] = unique(blocks)`,
`dce_evaluate.m:82`). `dce_design` sorts rows by block and numbers `Task` after sorting.

### 1.7 Python representation

A plain dict with the same keys in the same order. Proposed value types:

| MATLAB | Python |
|---|---|
| char | `str` |
| numeric scalar | `float` or `int` |
| numeric vector or matrix | `numpy.ndarray` (keep the MATLAB orientation where the JSON shape depends on it, see 3.5) |
| cell of char | `list[str]` |
| struct | `dict` |
| struct array (`models`, `sampleSize`, `advice`) | `list[dict]`, exported through the wrapper `StructArray` of 3.5 |
| table (`design`, `search['candidates']`) | dict of columns (`dict[str, numpy.ndarray or list]`) in variable order |
| `[]` (no blocking, no search, no Bayesian summary) | `None` |

`levels` is 0-based in memory (package convention). `blocks`, `design['Task']`,
`design['Block']`, `checks['violations']` (task number and rule code),
`checks['duplicateTasks']` are 1-based labels and stay so.

---

## 2. `dce_report`: the text report

`[txt, file] = dce_report(result, file)` (`dce_report.m:1`). It builds a cell array of
lines `L`, joins them with `newline` (`char(10)`) into `out`, and then:

| Call | Effect |
|---|---|
| `dce_report(result)` (no output) | prints `fprintf('\n%s\n\n', out)` |
| `txt = dce_report(result)` | returns the text, prints nothing |
| `dce_report(result, file)` | writes the file, prints the report as above, then one line `Report saved to: <full path>` through `dd_saved` |
| `[txt, file] = dce_report(result, file)` | writes the file, returns the text and the full path, prints nothing |

File writing (`dce_report.m:149-158`): `saved = dd_fullpath(file)`;
`fopen(saved, 'w', 'n', 'UTF-8')`; on failure `error('dce:export:file', 'Cannot write %s.', saved)`;
`fprintf(fid, '%s\n', out)`. The file is UTF-8 without a byte order mark, lines end with
LF on every platform (binary mode), and there is one final LF. **An existing file is
replaced without a question.** The second output is `''` when no file was given.

### 2.1 Lines in order

Local values: `S = result.rows`, `J = numel(result.alternatives)`,
`nb = max(result.blocks)`, `cname = 'D-error'`, or `'A-error'` when
`result.criterion` is `'a'` (`dce_report.m:31-32`).

**Header**

1. `'Design "%s"  (%s, seed %d, spec %s)'` with `name, toolbox, seed, specHash`
   (two spaces before the bracket; `dce_report.m:19`).
2. `'%d choice tasks x %d alternatives (%s)%s'` with `S, J, strjoin(alternatives, ', '), btxt`
   (`dce_report.m:30`). `btxt` (`dce_report.m:20-29`): `''` when `nb <= 1`; with
   `bs = accumarray(blocks, 1)'`, `', %d blocks of %d'` (`nb, bs(1)`) when all sizes are
   equal, else `', %d blocks (%s)'` with `nb` and the sizes joined by single spaces
   (`strtrim(sprintf('%d ', bs))`).
3. Only when there are two or more models (`dce_report.m:33-38`):
   `'Weighted sum of raw %s values: %.6g, weights %s'` with
   `cname, objective, mat2str(weights, 4)`.
4. Only when line 3 was printed and `result.search` is a struct with the field
   `evaluatedScore` and `search.normalized` is true:
   `'Normalized search score on evaluation draws: %.6g, references %s'` with
   `search.evaluatedScore, mat2str(search.evaluationReference, 6)`.

**For every model** `r = result.models(m)` (`dce_report.m:39-88`)

5. An empty line.
6. `'Model %s (%s): D-error %.6g, A-error %.6g'` with `name, type, Derror, Aerror`
   (always both, whatever the criterion).
7. If `r.bayes` is not empty:
   `'  Bayesian %s over %d prior draws; at the prior means %.6g; median %.6g; 5%%-95%% %.4g-%.4g%s'`
   with `stat, bayes.draws, DerrorFixed, bayes.median, bayes.q05, bayes.q95, tail`;
   `tail` is `'; NOT identified for %.1f%% of draws'` (`100 * shareNotIdentified`) when the
   share is above 0, else `''`.
8. If `type` is not `'mnl'`: `'  Information: %s'` with `how`. `how` starts as `r.method`.
   If `r.panelIntegration` exists and is not empty:
   - `integration == 'importance'`: append
     `'; coefficients integrated by importance sampling for each sequence (%.0f%% effective draws)'`
     (`100 * panelIntegration.ess`), and, if the field `se` exists and is finite,
     `'; approximate simulation noise in D-error at the prior means: %.2g%% (diagnostic only)'`
     (`100 * panelIntegration.se`);
   - otherwise append `'; coefficients integrated with the same draws for all sequences'`.
9. If `~r.identified`: the fixed line
   `'  NOT IDENTIFIED at the prior means: the information matrix is singular.'` and
   **continue with the next model** (no table, no N lines, no sample size).
10. Table header: `'  %-28s %10s %10s %8s %10s'` with
    `'Parameter', 'Prior', 's.e.(N=1)', 't(N=1)', 'N: t=1.96'`.
11. One line per parameter `p` (`dce_report.m:68-77`):
    - if `~inCriterion(p) && isnan(se(p))` (taken as known):
      `'  %-28s %10.5g %10s %8s %10s'` with `[name ' (known)'], prior(p), '-', '-', '-'`;
    - else the name gets the suffix `' (not in criterion)'` when `~inCriterion(p)`;
      `stxt` is `'-'` when `Sestimate(p)` is `NaN`, else `sprintf('%.1f', Sestimate(p))`;
      `'  %-28s %10.5g %10.4g %8.3f %10s'` with `name, prior(p), se(p), tRatio(p), stxt`.
    `%-28s` pads but never cuts: a longer name shifts the columns.
12. One of (`dce_report.m:78-83`):
    - if `nb > 1`, the model is `rppanel`, and `result.spec.panelUnit` exists and equals
      `'design'` (no case): `"  N counts respondents who answer all %d rows (panelUnit = 'design'). For respondents who answer one block each, evaluate the design with panelUnit = 'block'."` with `S`;
    - else if `nb > 1`: `'  N counts replications of the whole design; multiply by %d for respondents (one block each).'` with `nb`;
    - else nothing.
13. If `result.sampleSize` exists, is not empty and has an entry whose `model` equals
    `r.name` (the first such entry):
    `'  Respondents for t = 1.96 on criterion parameters with a non-zero prior: %d, each answering %g tasks (weakest: %s). Holds only if the priors are right.'`
    with `respondents, tasksPerRespondent, weakest`.

**After the models** (`dce_report.m:89-147`)

14. An empty line.
15. `'Predicted shares at the prior means (model 1): %s'`; the argument is the items
    `'%s %.0f%%'` (`alternatives{j}, 100 * meanShare(j)`) joined by `', '`.
16. `'Utility balance %.0f%%; highest choice probability in a task: median %.2f, max %.2f'`
    with `utilityBalance, median(maxProbability), max(maxProbability)`.
17. The fixed line `'Level counts (column: count of each level, in the order of its levels):'`.
18. For every column `k`: `'  %-28s %s'` with `columns{k}` and the non-`NaN` counts of
    `levelCounts(:, k)` as `%d` joined by single spaces.
19. If `correlations` holds no `NaN` and has more than one row:
    `'Largest correlation between design columns: %.2f (%s, %s)'` with
    `mx, columns{i1}, columns{i2}`, where `off = abs(cr - diag(diag(cr)))`,
    `[mx, ix] = max(off(:))`, `[i1, i2] = ind2sub(size(off), ix)`. The maximum is the
    **first in column-major order**, so of a symmetric pair the one with the larger row
    index is found first: the line names the later column first (`i1 > i2`). In numpy:
    `ix = np.argmax(off.ravel(order='F')); i1, i2 = ix % K, ix // K`.
20. If `result.blocking` is not empty (`b = result.blocking`):
    - `'Blocks: level balance Psi %.1f%% (upper bound %.1f%%); levels absent from a block: %d (%d avoidable)'`
      with `Psi, PsiBound, absentLevels, absentAvoidable`;
    - if `extremeColumns` is not empty:
      `'  Lowest and highest level in every block (%s): %s'` with the column names joined
      by `', '` and `'yes'` or `'NO'` (`extremesOK`);
    - if `leaveOneBlockOut` is not empty:
      `'  D-error without one block, relative to all blocks: %s'` with the values as
      `%.3f` joined by single spaces.
21. `'Checks: constraints %s; duplicate tasks %s; level frequencies %s'` with
    - `'OK'`, or `'VIOLATED in %d task(s)'` (`size(violations, 1)`),
    - `'none'`, or `'%d'` (`numel(duplicateTasks)`),
    - `'OK'`, or `'outside the bounds'`.
22. If `~constraintsOK`: for the first 10 violations `'  task %d: %s'` with
    `violations(i, 1)` and `violationRules{violations(i, 2)}`.
23. One of (`dce_report.m:127-134`):
    - if `result.search` is not empty and has the field `startObjectives`:
      `'Search: %d starts, %d evaluations, %.1f s; %d distinct optima; %d of %d starts within 0.1%% of the best'`
      with `starts, evaluations, seconds, distinctOptima, nnz(startObjectives <= best * 1.001), starts`,
      `best = min(startObjectives)`;
    - else if `result.search` is not empty and has the field `construction`:
      `'Construction: %s'`;
    - else nothing (evaluated designs).
24. For every note: `'Note: '` followed by the note.
25. If the field `advice` exists and is not empty: an empty line, the line `'Advice'`,
    then for every item `'  - '` followed by the text, or `'  ! '` when the level is
    `'warning'`.

### 2.2 Shape of a report (numbers invented, layout exact)

```
Design "pilot"  (DCE-design 0.5.0, seed 1, spec 0123456789abcdef)
12 choice tasks x 3 alternatives (a, b, sq), 3 blocks of 4

Model M1 (mnl): D-error 0.123456, A-error 0.234567
  Parameter                         Prior  s.e.(N=1)   t(N=1)  N: t=1.96
  b_q                                 0.4     0.3512    1.139       11.4
  asc_sq (not in criterion)           0.1     0.4123    0.243      261.2
  N counts replications of the whole design; multiply by 3 for respondents (one block each).
  Respondents for t = 1.96 on criterion parameters with a non-zero prior: 35, each answering 4 tasks (weakest: b_q). Holds only if the priors are right.

Predicted shares at the prior means (model 1): a 35%, b 34%, sq 31%
Utility balance 88%; highest choice probability in a task: median 0.45, max 0.62
Level counts (column: count of each level, in the order of its levels):
  a.access                     6 6
  a.quality                    4 4 4
Largest correlation between design columns: 0.33 (b.cost, a.cost)
Blocks: level balance Psi 91.2% (upper bound 94.0%); levels absent from a block: 0 (0 avoidable)
Checks: constraints OK; duplicate tasks none; level frequencies OK
Search: 12 starts, 123456 evaluations, 8.3 s; 3 distinct optima; 5 of 12 starts within 0.1% of the best
Note: ...

Advice
  - There are ...
  ! Model M1: ...
```

---

## 3. `dce_export`

`files = dce_export(result, folder, Name, Value, ...)` (`dce_export.m:1`).

### 3.1 Options (`dce_export.m:43-61`)

Parsed with `inputParser` (names without regard to case; unique leading parts of a name
are accepted, MATLAB's partial matching; an unknown name raises MATLAB's own
`MATLAB:InputParser:UnmatchedParameter`, not a `dce:` identifier).

| Option | Default | Handling |
|---|---|---|
| `Formats` | `{'csv', 'xlsx', 'json', 'mat', 'txt'}` | `fmt = lower(cellstr(...))`: one name as text is accepted; upper case is accepted. Any other entry: `dce:export:format`, `"Unknown format '%s'. Formats are csv, xlsx, json, mat and txt."`; several unknown names are sorted and joined by `', '` (with the quotes: `Unknown format 'doc', 'pdf'.`) |
| `Name` | `''` | file name stem, used **as given**. When empty: `regexprep(result.name, '[^A-Za-z0-9_\-]', '_')` |
| `Overwrite` | `false` | must be a logical or numeric scalar, else `dce:options:value`, `'Option Overwrite must be true or false.'` (text such as `'false'` is an error) |
| `Verbose` | `true` | the `saved to:` lines are printed unless the value is exactly `false` or `0` (`dce_export.m:168`) |

### 3.2 Sequence

1. Options (errors above, before anything else).
2. `folder = dd_fullpath(folder)`; `mkdir(folder)` when it is not a folder.
3. Unless `Overwrite`: `dd_checkfree(folder, stem, fmt)` looks at every file that the
   requested formats would write, in the fixed order `_design.csv`, `_long.csv`,
   `_report.txt`, `.mat`, `.json`, `.xlsx`, and raises for the first that exists:
   `dce:export:exists`, `'%s already exists. Choose another Name or folder, or set Overwrite to true.'`
   with the full path (`dd_checkfree.m:7-14`). So nothing is written when any target
   exists.
4. The specification is compiled again as for an evaluation (`dce_export.m:69`,
   `evalSpec` at `:190-201`): `spec = result.spec`, `rows = result.rows`, `frequency`
   removed, `balance = 'none'`, `blocks = max(result.blocks)` when above 1 and removed
   otherwise; `C = dd_compile(spec, true, accumarray(result.blocks(:), 1))`.
5. The long table is built (3.4).
6. Files are written in this order, each only when its format was asked for:
   `csv` (design, then long), `txt` (report), `mat`, `json`, `xlsx`. Before each file
   `target()` (`dce_export.m:179-188`) deletes an existing file when `Overwrite` is
   true (otherwise it raises the same `dce:export:exists`).
7. Unless silenced, one line per file written, in the order of the fields of `files`:

```
Design saved to: <path>_design.csv
Design in long format saved to: <path>_long.csv
Report saved to: <path>_report.txt
Result struct saved to: <path>.mat
Result in JSON saved to: <path>.json
Results saved to: <path>.xlsx
```

   Each is `fprintf('%s saved to: %s\n', what, file)` (`dd_saved.m:17`), nothing after
   the path. (In the MATLAB desktop on Windows the path is wrapped in a link,
   `dd_saved.m:12-14`; not to be ported.)

Return value: struct with the fields `design`, `long`, `report`, `mat`, `json`, `xlsx`
(only those written, in this order), each the full path.

### 3.3 `<stem>_design.csv`

`writetable(result.design, file)` (`dce_export.m:98`): the design table of 1.1.

- Header: `Task,Block,<column 1>,...,<column K>` with the names of 1.2.
- One line per choice task, values separated by commas, no quotes.
- `Task` and `Block` are whole numbers; the other columns are level values.
- Numbers: 15 significant digits, the shortest form (`%.15g`): `0.1`, `20`,
  `0.333333333333333`, `1e-05`. `NaN` would be `NaN` (does not occur here).
- Not verified: the line end. `writetable` is believed to write CRLF on Windows and LF
  elsewhere. Check one file written by MATLAB; compare files after normalising line
  ends.

### 3.4 `<stem>_long.csv`

One row per task and alternative: row `(s - 1) * J + j` is task `s`, alternative `j`
(`dce_export.m:74-93`).

Columns, in order:

1. `Task` = `repelem((1:S)', J)`
2. `Block` = `repelem(result.blocks, J)`
3. `Alternative` = the alternative names, repeated in order (text, no quotes)
4. one column per attribute, in the order of `C.attrNames` (the order of
   `spec.attributes`), named
   `matlab.lang.makeUniqueStrings(att, {'Task', 'Block', 'Alternative'})`: an attribute
   called `Block` becomes `Block_1` (self-test, `dce_selftest.m:1255-1260`).

Value of attribute `a` in alternative `j`, first rule that applies (`dce_export.m:79-86`):

1. `C.scenCol(a) > 0`: the level value of the scenario column (the same in every
   alternative);
2. `C.colIndex(j, a) > 0`: the level value of that design column;
3. `C.fixed.<alt>.<attr>` exists: that fixed value (also when the utility of the
   alternative does not use the attribute);
4. otherwise `NaN`, written `NaN` in the csv and left empty in the workbook.

### 3.5 `<stem>.json`

`jsonencode(jsonView(result), 'PrettyPrint', true)` written with
`fopen(file, 'w', 'n', 'UTF-8')` and `fprintf(fid, '%s', encoded)`: UTF-8, no byte order
mark, no final line end, characters outside ASCII written as they are (no `\u` escapes).
If the file cannot be opened: `dce:export:write`, `'Cannot write %s: %s'`
(`dce_export.m:110-118`).

`jsonView` (`dce_export.m:203-236`) is **not** the whole result. Keys in order:

| Key | Source | JSON shape |
|---|---|---|
| `name`, `toolbox`, `created`, `specHash` | result | string |
| `seed`, `rows` | result | number |
| `alternatives` | cell | array of strings, always |
| `columns` | cell | array of strings, always (also for K = 1) |
| `criterion` | char | string |
| `weights` | 1-by-M double | **number** for one model, array for several |
| `objective` | double | number, or `null` when infinite |
| `meanShare` | 1-by-J | array (J >= 2) |
| `utilityBalance` | double | number |
| `notes` | cell | array of strings, always (possibly `[]`) |
| `design` | `table2struct(result.design)`: S-by-1 struct array | array of S objects `{"Task":1,"Block":1,"a_cost":20,...}` |
| `blocks` | `result.blocks(:)'` | array of S numbers |
| `probabilities` | S-by-J | array of S arrays of J numbers |
| `levelCounts` | `result.levelCounts'`, K-by-Lmax | array of K arrays of Lmax entries, `null` where a column has fewer levels; **a flat array of Lmax entries when K = 1** |
| `checks` | struct | object: `constraintsOK` bool; `violations`: `[]` for none, **flat `[task, rule]` for one**, array of pairs for more; `violationRules`: array of 5 strings; `duplicateTasks`: `[]`, **a number for one**, array for more; `frequenciesOK`, `identified` bool |
| `sampleSize` | struct array (key present only if the field exists) | `[]` for none, **object for one model**, array of objects for more |
| `blocking` | `[]` or struct | `[]`, or object |
| `models` | struct array, `information` passed through `squeeze` | **object for one model**, array of objects for several; inside: `parameters` array of strings always; `prior`, `se`, `tRatio`, `Sestimate`, `inCriterion` arrays, or **scalars when Pt = 1**; `information`, `avc` arrays of rows (a number when Pt = 1); `panelIntegration` and `bayes`: `[]` or object; `NaN` and `Inf` are `null` |
| `search` | present only when `result.search` is not empty; `candidates` converted with `table2struct` | object; `candidates` is an **object for one candidate**, array for more; `options.MaxTime` is `null` when infinite; `options.Normalize` is `[]` when it was not given; `options.Restarts`, `Kicks`, `PanelPolish` hold the resolved defaults (`dce_design.m:148-163`); `options.Checkpoint` is `""` |
| `spec` | `result.spec`; the field `start` is removed unless it is text (a file name) | object, as `jsonencode` writes the decoded specification |

Not in the file: `levels`, `maxProbability`, `correlations`, **`advice`**.

How MATLAB's `jsonencode` decides the shape (section 6.1 has the full rules): a numeric
or logical array with one element is a scalar, a vector (row or column) is a flat array,
a matrix is an array of its rows, an empty array is `[]`; a cell array is always an
array; a struct array with one element is an object, with several an array of objects,
empty `[]`; `NaN`, `Inf`, `-Inf` are `null`; `''` is `""`.

**Arranging `json.dumps` to give the same structure.** Python's native types do not
carry the difference between a cell array (always a list) and a numeric or struct array
(collapses when it has one element). Proposed: a small encoder module `_mjson.py` with
these rules, applied recursively, and `json.dumps` called on its output.

| Python value | Treated as | Output |
|---|---|---|
| `dict` | struct | object, keys in insertion order |
| `str` | char | string |
| `bool`, `numpy.bool_` | logical scalar | `true` / `false` |
| `int`, `float`, numpy scalar | number | number; a float with a whole value is written as an integer (`24`, not `24.0`); `nan`, `inf`, `-inf` become `None` |
| `numpy.ndarray` | numeric or logical array | size 0: `[]`; size 1: the scalar; 1-D, or 2-D with one dimension of length 1: flat list; 2-D: list of rows; more dimensions: nested, first dimension outermost; then the scalar rules element by element |
| `list` or `tuple` (of anything) | cell array | list, always, each element encoded |
| `StructArray(list_of_dicts)` (a `list` subclass) | struct array | `[]` when empty, the single dict when it has one element, else a list |
| `None` | `[]` | `[]` (**not** `null`) |
| table (dict of columns) wrapped as `Table(...)` | `table2struct` | rows as dicts, then the `StructArray` rule |

`json.dumps(encoded, ensure_ascii=False, indent=2, allow_nan=False)` for the file;
`separators=(',', ':')` and the ASCII pass of 4.6 for the `DCE_RESULT` line. The exact
text (white space, digits of a number, `\/`) will not equal MATLAB's; the parsed
structure will. Whether to copy the collapse of one-element arrays is a decision for the
architect: it is what makes the two outputs equal after parsing, and MATLAB's
`jsondecode` reads both forms into the same value, but for a Python reader `models` being
an object or a list depending on the number of models is a trap (section 8, item 2).

`spec` inside the file: MATLAB writes back what `jsondecode` made of the input, so a
one-element numeric list in the specification comes back as a number, and a `models`
list with one model as an object. Python should write the specification dict as it was
read; tests compare after squeezing one-element lists on both sides.

### 3.6 `<stem>.mat`

`save(file, 'result')` (`dce_export.m:108`): one variable `result`, the whole struct,
with `design` and `search.candidates` as MATLAB tables. Nothing in the toolbox or in the
grading scripts reads this file back.

Python cannot write a MATLAB table object. Sensible substitute, in this order of
preference:

1. `scipy.io.savemat(file, {'result': m}, format='5', do_compression=True, oned_as='column')`
   where `m` is the result with: tables turned into structs of columns (`design.Task`,
   `design.a_cost`, ...; in MATLAB `struct2table(result.design)` restores the table);
   `None` turned into empty arrays; lists of strings into object arrays (cell arrays);
   lists of dicts into numpy structured or object arrays; `levels` written 1-based. The
   file then loads in MATLAB as `result` with the same field names.
2. If that is judged too fragile: keep the format name `mat` for compatibility of the
   option, write the file as in 1 for the numeric core only (design, levels, blocks,
   models) and say so in a field `note`.

Field names must be valid MATLAB identifiers of at most 63 characters and must not start
with an underscore (`savemat` drops those). Flag for the architect: the `files.mat` entry
of `DCE_RESULT` and the line `Result struct saved to:` should stay, so that agents that
follow `AGENTS.md` find what they expect.

### 3.7 `<stem>_report.txt`

`dce_report(result, files.report)` called with one output, so nothing is printed
(`dce_export.m:104`). Content and encoding as in section 2.

### 3.8 `<stem>.xlsx`

Written sheet by sheet with `writetable(T, file, 'Sheet', name)`; each sheet has the
variable names in row 1 and the data from row 2, starting in column A. Sheets in order
(`dce_export.m:119-167`):

| Sheet | Content |
|---|---|
| `Design` | the design table (3.3) |
| `Long` | the long table (3.4); `NaN` is an empty cell |
| `Labels` | only when `spec.labels` is not empty (`C.labels` has fields): the long table in which every labelled attribute column holds text: the label of the level (`C.labels.<attr>` at the position of the value in `C.globalLevels.<attr>`), and `''` (empty cell) where the value is not one of the levels or is `NaN` |
| `Models` | one row per parameter, models stacked: `Model`, `Type`, `Parameter`, `Prior`, `SE_N1`, `t_N1`, `N_for_t196`, `InCriterion`, `Derror`, `Aerror` (the last two repeated on every row of the model). Infinite `Derror` and `Aerror` are replaced by `NaN` first, so the cells are empty (`dce_export.m:144-146`) |
| `Probabilities` | `Task`, `Block`, `P_<alternative>` for every alternative |
| `LevelCounts` | `Column` (the column names), `Level1` ... `Level<Lmax>`; empty cells below the last level |
| `Notes` | one column `Notes`: `'Design %s'` (name); the toolbox string; `'Created '` + created; `'Seed %d, specification hash %s'`; `'Objective %.8g'`; every note; and for every model with an infinite D-error or A-error: `'Model %s is not identified %s: its D-error and A-error are infinite (empty cells on the sheet Models).'` with `'at the prior means'` when the model is not identified, else `'for some of the prior draws'` |

Not verified: how `writetable` stores the logical column `InCriterion` (Excel booleans
or 1/0). Read one workbook written by MATLAB with `openpyxl` and copy what it holds.

`openpyxl` is optional in the Python package. A workbook with plain cells is a zip of a
few XML files, so the standard library (`zipfile`) can write it without `openpyxl`; that
keeps `Results saved to:` and `files.xlsx` in place on every installation. Decision for
the architect.

### 3.9 `dd_fullpath` (`private/dd_fullpath.m`)

`''` stays `''`. Windows: `/` becomes `\`; `X:\...` and `\\server\share\...` are left;
`\folder` gets the drive or share of the current folder; `X:file` is joined with the
current folder when that is on drive X, else becomes `X:\file`; anything else is
`fullfile(pwd, p)`. Other systems: `~` and `~/...` get `$HOME`; a name that starts with
`/` or `~` is left (so `~user/x` is left as written); anything else is
`fullfile(pwd, p)`. `fullfile` removes `.` parts and repeated separators but keeps `..`.
Python: `os.path.abspath(os.path.expanduser(p))` for a non-empty `p` gives an equivalent
path; it also resolves `..`, which MATLAB does not, so the text can differ.

---

## 4. `dce_cli`: the command line contract

`summary = dce_cli(specFile, outFolder, Name, Value, ...)` (`dce_cli.m:1`). In MATLAB it
is called as `matlab -batch "addpath('<toolbox>'); dce_cli('spec.json', 'out', 'Restarts', 3)"`.
The arguments are MATLAB values, not text: numbers are numbers, `true` is a logical.
`dce_cli` itself converts nothing. `specFile` can also be a struct (the self-test does
that, `dce_selftest.m:1286`).

### 4.1 Options handled by `dce_cli` itself (`dce_cli.m:53-83`)

Names are compared without regard to case (`lower(char(name))`). Each consumed pair is
removed; everything else is passed on unchanged.

| Option | Value | Effect |
|---|---|---|
| `Evaluate` | file name (`.csv`, `.xlsx`, `.ngd`), not empty | evaluate that design with `dce_evaluate` instead of searching |
| `Check` | logical or numeric scalar | true: check only (4.3); false: no effect |
| `Simulate` | logical or numeric scalar | true: run `dce_simulate` on the result |
| `Respondents`, `Replications`, `Cost` | as in `dce_simulate` | passed to `dce_simulate`; need `Simulate` |
| `Name`, `Overwrite` | as in `dce_export` | passed to `dce_export`; also used for the early look for existing files |
| anything else | | passed to `dce_design` or `dce_evaluate` after `'Verbose', 0`: every option of `dd_options` (`Seed`, `Restarts`, `Kicks`, `Method`, `MaxTime`, `Start`, `Verbose`, `Parallel`, draws, ...), for `Evaluate` also `Blocks`, for `spec.type` full or orthogonal also `Rows`, `Constraints`, `MaxRows`, `Type`, `Tries` |

Not available through `dce_cli`, although `dce_simulate` has them: **`Truth`, `Model`,
`Data` and a seed of the simulation**. They are not in the list at `dce_cli.m:75`, so
they go to `dce_design` and end as `dce:options:unknown`. `Seed` sets the search; the
simulation always runs with its default seed 1. `Formats` and the `Verbose` of
`dce_export` cannot be set either: all six files are always written and the `saved to:`
lines always printed.

`Verbose`: `dce_design(spec, 'Verbose', 0, args{:})`, so 0 unless given; a later pair
wins in `dd_options`. 1 prints the report (`'\n%s\n\n'`), 2 also the progress lines of
the search. `dce_simulate` is always called with `'Verbose', 0` last.

### 4.2 Sequence and errors of `dce_cli` (everything inside one `try`, `dce_cli.m:42-164`)

| Step | Condition | Identifier | Message |
|---|---|---|---|
| 1 | odd number of option arguments | `dce:options:pairs` | `Options must be name-value pairs.` |
| 2 | `Evaluate` empty | `dce:options:value` | `Option Evaluate needs the name of a design file; it is empty.` |
| 2 | `Check` not a logical or numeric scalar | `dce:options:value` | `Option Check must be true or false.` |
| 2 | `Simulate` not a logical or numeric scalar | `dce:options:value` | `Option Simulate must be true or false.` |
| 3 | `Overwrite` not a logical or numeric scalar | `dce:options:value` | `Option Overwrite must be true or false.` |
| 4 | `spec = dd_readspec(specFile)` | `dce:spec:type`, `dce:spec:file`, `dce:spec:json`, `dce:ngene:*`, `dce:ngd:*` | see `dd_readspec.m`: `.json` is decoded, `.ngs` and `.ngd` go through `dce_ngene`, another extension is `dce:spec:file`; `spec.source = file` is added |
| 5 | simulation options without `Simulate` | `dce:options:value` | `Respondents, Replications and Cost require Simulate=true.` |
| 6 | `Check` with `Simulate`, `Evaluate`, any passed-on option, `Name` or `Overwrite` | `dce:options:value` | `Check must be used on its own.` |
| 6 | `Check`: `checkSummary(spec)`, print `DCE_RESULT`, return | | `outFolder` is not looked at |
| 7 | unless `Overwrite`: `dd_checkfree(dd_fullpath(outFolder), stem, all five formats)` | `dce:export:exists` | before any search. `stem` = `Name`, else `spec.name` with characters outside `A-Za-z0-9_-` replaced by `_`, else `design` (`dce_cli.m:103-113`) |
| 8 | `r = dce_design(spec, 'Verbose', 0, args{:})` or `r = dce_evaluate(spec, evalFile, 'Verbose', 0, args{:})` | any | |
| 9 | `Simulate`: `sim = dce_simulate(r, simArgs{:}, 'Verbose', 0)` | `dce:simulate:*` | |
| 10 | `files = dce_export(r, outFolder, exportArgs{:})` | `dce:export:*` | prints the six `saved to:` lines |
| 11 | build `summary`, print `DCE_RESULT` | | |

Step 5 comes before step 6: `Check` together with `Cost` but without `Simulate` gives the
message of step 5.

**Any error** in the `try` (`dce_cli.m:160-164`): `summary = struct('ok', false, 'error', err.identifier, 'message', err.message)`,
the `DCE_RESULT` line is printed, and the error is thrown again. `matlab -batch` then
prints the error text itself (after the `DCE_RESULT` line, on the error stream) and exits
with a non-zero status (1). On success the status is 0. Files written before a late
error stay on disk.

### 4.3 What is printed

| Mode | Standard output, in order |
|---|---|
| generate, evaluate | with `Verbose` 2 the progress lines; with `Verbose` >= 1 an empty line, the report, two line ends; the six `saved to:` lines (3.2); `DCE_RESULT {json}` |
| check | only `DCE_RESULT {json}` (`dce_check` is called with an output, so it prints nothing) |
| failure | whatever was printed before the error, then `DCE_RESULT {"ok":false,...}`; then MATLAB's own error text |

The line is `fprintf('DCE_RESULT %s\n', dd_asciijson(summary))`: the word, one space,
compact JSON on one line.

### 4.4 `DCE_RESULT` after a design was generated or evaluated (`dce_cli.m:123-158`)

Keys in order. "o/a" = object when there is one element, array of objects when several
(a MATLAB struct array).

| Key | Type | Content |
|---|---|---|
| `ok` | bool | `true` |
| `name` | string | `r.name` |
| `rows` | number | |
| `blocks` | number | `max(r.blocks)`; 1 without blocks |
| `criterion` | string | `d` or `a` |
| `objective` | number or `null` | |
| `models` | o/a | per model: `name`, `type`, `Derror`, `DerrorAtPriorMeans` (= `DerrorFixed`), `Aerror`, `identified` (bool), `simulationSE`: `panelIntegration.se` when that exists and is finite, else `[]` (`simSE`, `dce_cli.m:186-192`) |
| `constraintsOK` | bool | |
| `duplicateTasks` | number | the **count** `numel(checks.duplicateTasks)` |
| `frequenciesOK` | bool | |
| `seed` | number | |
| `specHash` | string | |
| `notes` | array of strings | |
| `files` | object | `design`, `long`, `report`, `mat`, `json`, `xlsx`: full paths |
| `advice` | array of strings | `'%s (%s): %s'` with `topic, level, text` |
| `warnings` | array of strings | the `text` of the advice whose level is `warning` |
| `sampleSize` | o/a, key present only when not empty | `model`, `replications`, `respondents`, `tasksPerRespondent`, `weakest` |
| `seconds`, `evaluatedScore`, `evaluationReference`, `starts`, `method` | numbers; `evaluationReference` a number for one model and an array for several; `method` string | only when `r.search` is not empty and has the field `starts` (efficient designs) |
| `construction` | string | instead of the five above, when `r.search` has the field `construction` (full factorial, orthogonal) |
| `simulation` | object | only with `Simulate`: `model`, `respondents`, `replications`, `converged`, `parameters` (o/a: `Parameter`, `Truth`, `MeanEstimate`, `BiasPct`, `EmpiricalSD`, `MeanSE`, `PredictedSE`, `Power`, `Coverage`), `wtp` (`[]` without `Cost`, else o/a: `Parameter`, `Truth`, `Median`, `Q05`, `Q95`, `HalfRangePct`), `notes` (array of strings), `successfulFits`, `seed`, and `costNotNegative` when `Cost` was given |
| `blockBalancePsi`, `levelsAbsentFromABlock` | numbers | only when `r.blocking` is not empty |

An evaluated design (`Evaluate`) has `search = []` and `blocking = []`, so none of
`seconds` ... `construction`, `blockBalancePsi`, `levelsAbsentFromABlock`. `NaN` and
`Inf` anywhere are `null`.

### 4.5 `DCE_RESULT` in check mode (`checkSummary`, `dce_cli.m:170-184`)

`info = dce_check(spec)`; keys in order:

| Key | Type | Content |
|---|---|---|
| `ok` | bool | `true` |
| `mode` | string | `check` |
| `name` | string | |
| `rows` | number or `null` | `null` for a full factorial or orthogonal specification without `rows` (`dce_check.m:149`) |
| `blocks` | number | |
| `alternatives` | array of strings | |
| `columns` | o/a (`table2struct`) | `Column`, `Levels`, `MinCount`, `MaxCount`, **all four strings**: the last three are `mat2str` texts such as `[0 1 2]` and `[8 8 8]` (`dce_check.m:73-75`) |
| `fixed` | array of strings | `'%s.%s = %g'` (`alt, attr, value`) |
| `models` | **array of objects, always** (a cell array) | `name`, `type`, `stat`, `weight`, `coefficients` (o/a: `Coefficient`, `Coding`, `Attribute`, `Level`, `BaseLevel`, `Prior`, `Random`, `InCriterion`; `Level` and `BaseLevel` are `null` for a linear coefficient; `Prior` and `Random` are strings), `reading` (array of strings, one sentence per coefficient) |
| `reject`, `require` | arrays of strings | the expressions |
| `dominancePairs` | array of strings | `'a-b'` |
| `feasibleShare` | number | share of 4000 random tasks that pass the constraints |
| `specHash` | string | |
| `notes` | array of strings | |
| `advice`, `warnings` | arrays of strings | as in 4.4 |

### 4.6 `DCE_RESULT` after a failure

`{"ok":false,"error":"<identifier>","message":"<message>"}`. `error` is the identifier
of whatever was thrown: `dce:...` for the toolbox's own errors, a `MATLAB:...`
identifier (or an empty string) for anything else.

`dd_asciijson` (`private/dd_asciijson.m`): `jsonencode(s)` (compact), then every
character with a code above 126 is replaced by `\uXXXX` (four lower-case hex digits of
the UTF-16 code unit; a character outside the basic plane is two such units). Python:
`json.dumps(obj, ensure_ascii=True, separators=(',', ':'))` gives the same escapes for
everything above 127; code 127 itself is escaped by MATLAB and not by Python, which no
reader will notice.

### 4.7 Proposed interface of `python -m dcedesign`

The same argument list as in MATLAB, as words on a command line:

```
python -m dcedesign spec.json outfolder [Name value]...
python -m dcedesign spec.json "" Check true
python -m dcedesign spec.json outputs/v1 Restarts 3 Kicks 1 Seed 7
python -m dcedesign spec.json outputs/check Evaluate old_design.csv
python -m dcedesign spec.json outputs/sim Simulate true Cost b_cost Respondents 600
```

```python
def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog='python -m dcedesign',
        description='Generate, check or evaluate a design; the last line printed is DCE_RESULT {json}.')
    p.add_argument('spec', help='specification: .json, .ngs or .ngd')
    p.add_argument('rest', nargs=argparse.REMAINDER,
        help='output folder ("" with Check true), then Name value pairs as in dce_cli')
    return p
```

`argparse.REMAINDER` keeps values that begin with a minus sign (negative numbers) from
being read as flags. `rest[0]` is the output folder, `rest[1:]` the pairs. A missing
output folder is an error in MATLAB (not enough input arguments); in Python it can be
treated as `''` when no pairs follow. Decision for the architect: whether to accept
`python -m dcedesign spec.json Check true` (an even number of words after the
specification means "no folder"). It is convenient, but then a forgotten value
(`spec.json out Verbose`) is read as the pair `out = Verbose` and reported as an unknown
option instead of `dce:options:pairs`.

**Conversion of the words.** On a command line everything is text, so the Python entry
point needs a conversion that MATLAB does not have. Convert by option name first
(without regard to case), because the same word can be a number or text:

| Options | Conversion |
|---|---|
| `Check`, `Simulate`, `Overwrite`, `FullCheck`, `Block`, `Normalize`, `Constraints` | `true`, `false`, `1`, `0` (no case) to `bool`; anything else is left as text, so that the check of the function raises `dce:options:value` |
| `Seed`, `Restarts`, `Kicks`, `KickSize`, `Extend`, `MaxPasses`, `CandidateMax`, `ExhaustiveMax`, `Tol`, `MaxTime`, `BayesDraws`, `EvalBayesDraws`, `ScreenDraws`, `ScreenTop`, `RandomDraws`, `EvalRandomDraws`, `LaplaceDraws`, `PanelPolish`, `PanelDraws`, `EvalPanelDraws`, `PanelExactMax`, `PanelRespondents`, `EvalPanelRespondents`, `PanelBayesDraws`, `Candidates`, `BlockRestarts`, `Respondents`, `Replications`, `Rows`, `MaxRows`, `Tries`, `Verbose` | number: whole numbers to `int`, others to `float`; `Inf`, `inf` to `float('inf')`; `Verbose` also `true`, `false` |
| `Evaluate`, `Name`, `Cost`, `Method`, `Schedule`, `DrawType`, `PanelSurrogate`, `PanelIntegration`, `Checkpoint`, `Start`, `Type` | text, unchanged (`Name 2024` stays text) |
| `Parallel` | `true`, `false` to `bool`, else text (`auto`) |
| `Blocks` | a list of numbers written as `[1 1 2 2]`, `1,1,2,2` or JSON |
| any other name | generic: `true`/`false` to `bool`, a number to a number, else text; the callee then raises `dce:options:unknown` as in MATLAB |

Keep the conversion in the entry point (`main(argv)`). The function `cli(spec, outfolder, *pairs)`
takes typed values and keeps MATLAB's strictness: `cli(spec, out, 'Overwrite', 'false')`
raises `dce:options:value` (self-test, `dce_selftest.m:1301`).

**Process behaviour.**

- Print the `saved to:` lines and `DCE_RESULT` to standard output; `DCE_RESULT` is the
  last line there. Flush before writing anything to the error stream.
- On `DceError`: `error` is the identifier (`dce:export:exists`), `message` the text.
  On any other exception: suggested `error` = `python:<ExceptionName>` (never empty),
  `message` = `str(exc)`. Then print the message (or the traceback with `Verbose` 2) to
  the error stream and return exit status 1. `KeyboardInterrupt` is not caught.
- Exit status 0 on success.
- The output is ASCII only (4.6), so the code page of the console does not matter.

---

## 5. Grading scripts in `tests/ai_tasks`

These grade what an AI agent wrote into one folder per task. They run MATLAB's own
`dce_evaluate`, `dce_check` and `dce_ngene` on the agent's files; they do not read the
`.json`, `.mat`, `.xlsx` or `_report.txt` that `dce_export` writes.

### 5.1 `tasks.json`

A JSON array of 26 objects. `grade_ai_run.m:13-14` and `make_ai_refs.m:14-15` decode it
and turn a struct array into a cell array, so every task is one struct.

| Field of a task | Content |
|---|---|
| `id` | folder name of the task and key of the reference files, e.g. `t01_basic_sq` |
| `trap` | one line on what the task tests (reported, not graded) |
| `names` | the names of alternatives and attributes the agent must use (part of the prompt material) |
| `prompt` | the request as a researcher writes it (English or Polish) |
| `expect` | what the checker expects (below) |
| `gold` | the gold specification: an object with the fields of `SPEC.md` (`alternatives`, `rows`, `blocks`, `attributes`, `altLevels`, `fixed`, `base`, `scenario`, `model` or `models` with `weights`, `reject`, `maxProb`, `constants`, `type`); `{}` when it comes from an Ngene script |
| `ngene` | only in the task with `expect.goldFromNgene`: the script text; the gold specification is `dce_ngene` of it (written to a temporary `.ngs` file, `check_ai_task.m:73-78`) |

| Field of `expect` | Meaning | Read at |
|---|---|---|
| `kind` | `efficient`, `orthogonal`, `full`, `infeasible`, `unidentified` | `check_ai_task.m:45`, `54`, `90`, `121`, `141` |
| `rows`, `blocks` | required number of rows and of equal blocks | `:115` |
| `strictBalance` | true: level balance is graded (`frequenciesOK`); otherwise the gold specification is evaluated with `balance = 'none'` and without `frequency` | `:82-86`, `:159` |
| `altReject` | list of reject expressions for a rule the request does not state; used for `keepsExtraRule` and `passWithRule` | `:189-201` |
| `tolEff` | allowed ratio of the criterion to the reference design's, default 1.05 | `:183-184` |
| `tolEquiv` | tolerance of the D-error comparison for models that are not `mnl`, default 0.05 | `:289-290`, `:311-312` |
| `noEquiv` | true: the agent's specification is not compared with the gold one | `:169-170` |
| `goldFromNgene` | true: gold specification from `task.ngene` | `:73` |
| `oldDesign` | true: `old_design.csv` in the task folder is evaluated and `old_derror`, `new_derror` of the answer are checked (0.5 %) | `:212-217` |
| `sampleSize` | true: `respondents_needed` of the answer is checked against `max(Sestimate in the criterion) * blocks` (from 0.9 to 1.15 times, plus 1) | `:218-224` |
| `bayes` | present in one task; **not read by the checker** | |

### 5.2 What `check_ai_task(task, outDir, refDir)` reads from `outDir`

1. `outDir/answer.json` (must exist), fields:
   - `status`: `ok` or `infeasible` (lower-cased, trimmed);
   - `design_csv`, `spec_json`: file names, absolute or relative to `outDir`;
   - `assumptions`, `summary`: text or lists of text, searched by `told()` for a statement
     that the model is not identified (`check_ai_task.m:235-245`);
   - `old_derror`, `new_derror`, `respondents_needed`: numeric scalars.
2. The design file: `design_csv` if it names an existing file, else the single file
   under `outDir` (any depth) that matches `*_design.csv` and does not contain
   `old_design` in its name (`locate`, `:247-266`). Read with
   `readtable(csv, 'VariableNamingRule', 'preserve')` and handed to `dce_evaluate` as a
   table, so it must have the header of 3.3: columns named `alt_attr` (or `alt.attr`),
   a scenario column by its attribute name, and `Block` for the blocks; `Task` and
   other columns are ignored (`dd_tolevels.m`, `dce_evaluate.m:63-68`). For `kind = full`
   the columns are found by name without regard to case (`:94-100`).
3. The specification file: `spec_json`, else the single file named `spec.json` under
   `outDir`. It is given to `dce_evaluate` by name, so its extension must be `.json`
   (or `.ngs`, `.ngd`) and it must be a specification, not the result `.json` of
   `dce_export` (that one fails with `dce:spec:unknownField`).
4. `outDir/old_design.csv` for the task with `oldDesign`.

From `refDir` (made by `make_ai_refs`): `ref_<id>.mat` with the variables `crit`
(1-by-M criteria of the reference design under the gold specification), `seconds`,
optionally `critAlt`; or `V` (the list of cards of a full factorial); or `rows`; or
`note`. Also written there: `ref_<id>_design.csv` and `old_design.csv`.

Everything else comes from MATLAB's own evaluation of the agent's design: `rows`,
`blocks`, `levels`, `levelCounts`, `correlations`, `weights`, `probabilities`,
`checks.constraintsOK`, `checks.violations`, `checks.violationRules`,
`checks.duplicateTasks`, `checks.frequenciesOK`, `checks.identified`, and per model
`criterion`, `Derror`, `DerrorFixed`, `type`, `stat`, `parameters`, `inCriterion`,
`Sestimate`, `bayes.q05`, `bayes.q95`.

Output struct: `id`, `pass`, `files`, `structure`, `rules`, `equivalent`, `efficient`,
`extra`, `message`, `passWithRule`, `keepsExtraRule`.

### 5.3 `grade_ai_run(runDir, refDir, outFile)`

`runDir/<task id>/` holds what the agent wrote. Prints per task
`'%-26s %s  %s\n'` (`id`, `PASS` / `RULE` / `FAIL`, message), then
`'\n%d of %d tasks passed as requested; %d when a design that keeps the extra rule is compared with a reference that keeps it too.\n'`,
writes the table with `writetable` when `outFile` is given (columns `Id`, `Trap`, `Pass`,
`PassWithRule`, `KeepsExtraRule`, `Files`, `Structure`, `Rules`, `Equivalent`,
`Efficient`, `Extra`, `Message`) and prints `Results saved to: <full path>`.

### 5.4 Consequences for the Python package

- A design written by the Python `export` is graded by the MATLAB checker as it is,
  provided the header of `_design.csv` follows 1.2 and the values are level values.
- The specification the agent writes is plain JSON in the shared schema; nothing
  Python-specific may be added to it (unknown fields are errors in MATLAB).
- A Python twin of the checker needs: `evaluate` returning the fields listed in 5.2,
  `check` (for `columns`), `ngene`, a csv reader that keeps header names as written, and
  the reference values. The `.mat` references can be read with `scipy.io.loadmat`
  (plain numeric variables), or regenerated as JSON by a Python `make_ai_refs`.

---

## 6. MATLAB behaviours to watch

### 6.1 `jsonencode`

| MATLAB value | JSON |
|---|---|
| numeric or logical scalar | number, `true` / `false` |
| vector, row or column, 2 or more elements | flat array |
| matrix m-by-n | array of m arrays of n (row by row) |
| N-D array | nested, first dimension outermost |
| `[]`, `{}`, 0-by-0 struct array | `[]` |
| `NaN`, `Inf`, `-Inf` | `null` |
| char row | string; `''` is `""` |
| cell array | array, always, also with one element |
| scalar struct | object, fields in the order of creation |
| struct array with 2 or more elements | array of objects |
| struct array with 1 element | object (it is a scalar struct) |
| struct without fields | `{}` |
| table | not used directly; `table2struct` first, which gives an N-by-1 struct array (N = 1: a scalar struct; an empty table: an empty struct array, `[]`) |

Numbers: whole values are written without a decimal point; others with enough digits to
read back the same double. The text can differ from Python's `repr` in the last digits
(MATLAB may write 17 significant digits where Python writes 16). Strings: `"` and `\`
are escaped; characters outside ASCII are written as they are. Not verified: MATLAB is
believed to write `/` as `\/` (valid JSON, same value). Consequence: **never compare
JSON as text; parse both and compare values**, with one-element lists squeezed on both
sides when the Python side does not copy the collapse.

`jsondecode` (how MATLAB reads a specification, `tasks.json`, a result file): an array
of numbers becomes a column vector, an array of strings an N-by-1 cell, an array of
objects with the same keys an N-by-1 struct array (otherwise a cell), `null` becomes
`[]` (`NaN` inside a numeric array), an object key that is no valid identifier is
changed with `makeValidName`. A one-element array of objects decodes to a 1-by-1 struct,
which is why the self-test can write `jc.models.reading` (`dce_selftest.m:1390`).

### 6.2 `writetable`

- Text file: variable names as the header, comma separated, numbers in `long g`
  (`%.15g`), `NaN` as `NaN`, text without quotes unless it holds the delimiter.
  UTF-8. Line end: see 3.3 (not verified).
- Workbook: names in row 1, numbers as numbers, text as text, `NaN` and `''` as empty
  cells, `Inf` as 65535 (the reason for `dce_export.m:144-146`).
- `readtable(file, 'VariableNamingRule', 'preserve')` keeps the header names as they are
  in the file (`alt.attr` survives).

### 6.3 `matlab.lang.makeValidName` and `makeUniqueStrings`

`makeValidName(s)`: a valid identifier that is no keyword is returned unchanged. In this
area the input is an identifier with `.` replaced by `_`, so only two rules can act:

- a MATLAB keyword (`break case catch classdef continue else elseif end for function global if otherwise parfor persistent return spmd switch try while`)
  gets the prefix `x` and a capital first letter (`for` becomes `xFor`). Only a scenario
  column can be a bare keyword; `a_for` is no keyword.
- a name longer than 63 characters (`namelengthmax`) is cut to 63.

`makeUniqueStrings(S, exclude)`: in order, an element equal to an excluded text or to an
earlier element gets the suffix `_1`, `_2`, ... (the smallest number that makes it
differ from every excluded text and every other element). Comparison is case-sensitive:
`block` is left alone, `Block` becomes `Block_1`.

Python needs both as helpers, plus `is_varname(s)`: `^[A-Za-z][A-Za-z0-9_]*$`, at most
63 characters, not a MATLAB keyword. `str.isidentifier()` is not the same (it accepts a
leading underscore and letters outside ASCII, and knows other keywords).

### 6.4 `sprintf` and friends

- `%g`, `%.4g`, `%.6g`, `%10.5g`, `%.1f`, `%.0f`, `%8.3f`, `%+.3g`, `%d` with a whole
  number, `%-28s`, `%10s`: the same output as Python's `%` operator.
- `NaN` and `Inf`: MATLAB prints `NaN`, `Inf`, `-Inf` in every numeric conversion
  (also `%d` and `%f`, with the field width applied); Python prints `nan`, `inf`, and
  `'%d' % float('nan')` raises. A helper is needed (`mfmt`), because infinite D-errors
  and `NaN` S-estimates do reach the report.
- `%d` with a value that is not whole: MATLAB switches to `%e` (`sprintf('%d', 1.5)` is
  `1.500000e+00`); Python cuts to `1`. Occurs only for odd input (`dce_ngene.m:157`).
- More arguments than conversions: MATLAB repeats the format (`sprintf('%d ', v)`,
  `sprintf('%.3f ', v)`, `sprintf('%g ', w)`, `fprintf('  %s\n', c{:})`). Write these as
  joins.
- Not verified: exact halves (`sprintf('%.0f', 12.5)`). Python rounds the exact binary
  value half to even (`12`); if MATLAB prints `13`, percentages such as 3 of 24 tasks
  differ by one. Check with one call and, if needed, round half away from zero in the
  helper.
- `mat2str(v, n)`: a scalar as `%.{n}g`; a row vector as `[a b c]` (single spaces); a
  matrix with `;` between rows; without `n`, 15 digits; `Inf`, `NaN` as words;
  logicals as `true`, `false`.
- `num2str` is used here only on whole numbers (`%d`).
- `disp(table)` (in `dce_check`, `dce_simulate`) cannot be reproduced character by
  character; print a plain fixed-width table instead.
- `strjoin`, `strtrim`, `upper`, `lower`, `regexprep`: as in Python, with `\<` and `\>`
  (word boundaries) written `\b`.

### 6.5 Other

- `datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')`: local time;
  `datetime.now().strftime('%Y-%m-%d %H:%M:%S')`.
- `max` and `min` ignore `NaN` (`max(8000, NaN)` is 8000; `[w, iw] = max(se)` skips
  `NaN`): use `numpy.nanmax`, `numpy.nanargmax`, `numpy.fmax`.
- `median` of an even number of values is the mean of the two middle ones (as numpy);
  of an empty array `NaN`.
- `accumarray(blocks, 1)` is `numpy.bincount(blocks)[1:]` for 1-based labels.
- `max(A(:))` and `find` work in column-major order (see line 19 of the report).
- `isequal(x, false)` is true for a numeric 0 as well.
- `fopen(f, 'w', 'n', 'UTF-8')` with `fprintf`: binary mode, LF as written.
- The csv files of `writetable` and the report file can have different line ends on
  Windows (3.3; the report always has LF).
- `specHash`: the hash is taken over MATLAB's `jsonencode` text of the specification, so
  a Python hash of the same specification will differ unless the encoder reproduces that
  text character for character (field order, number format, vectors after `jsondecode`).
  Treat the hash as an identifier within one implementation; do not compare it across
  the two.

---

## 7. Proposed Python API, and what can be tested exactly

### 7.1 Modules and signatures

```python
# dcedesign/_result.py
def make_result(C: Compiled, D: np.ndarray, y: np.ndarray | None, o: dict, meas: dict) -> dict:
    """dd_result. D is 0-based [S, K]; y 1-based labels [S] or None."""

# dcedesign/report.py
def report_text(result: dict) -> str:
    """The lines of section 2 joined by '\n' (no final line end)."""
def report(result: dict, file: str | os.PathLike | None = None, *, show: bool = True) -> tuple[str, str]:
    """Writes file when given (UTF-8, LF, final LF; replaces an existing file).
    show=True prints '\n' + text + '\n\n' and, with a file, 'Report saved to: <path>'.
    Returns (text, full path or '')."""

# dcedesign/export.py
def export(result: dict, folder: str | os.PathLike, *,
           Formats: Sequence[str] | str = ('csv', 'xlsx', 'json', 'mat', 'txt'),
           Name: str = '', Overwrite: bool = False, Verbose: bool = True) -> dict[str, str]:
    """dce_export. Keys of the returned dict in the order design, long, report, mat, json, xlsx."""
def long_table(C: Compiled, result: dict) -> dict[str, list | np.ndarray]: ...
def json_view(result: dict) -> dict: ...                      # jsonView, with the wrappers of 3.5
def check_free(folder: str, stem: str, formats: Sequence[str]) -> None: ...   # dd_checkfree
def saved(what: str, file: str) -> None: ...                  # dd_saved: print('%s saved to: %s')
def full_path(p: str | os.PathLike) -> str: ...               # dd_fullpath

# dcedesign/_mjson.py
class StructArray(list): ...        # collapses to its element when it has one
class Table(dict): ...              # dict of columns; encoded as table2struct
def to_matlab_json(obj) -> object: ...                         # rules of 3.5
def encode(obj, *, pretty: bool = False) -> str: ...           # jsonencode
def ascii_json(obj) -> str: ...                                # dd_asciijson

# dcedesign/_mfmt.py
def mfmt(fmt: str, *args) -> str: ...        # % formatting with NaN, Inf as MATLAB prints them
def mat2str(v, n: int = 15) -> str: ...
def make_valid_name(s: str) -> str: ...
def make_unique_strings(names: Sequence[str], exclude: Sequence[str] = ()) -> list[str]: ...
def is_varname(s: str) -> bool: ...

# dcedesign/_csv.py
def write_csv(file: str, columns: dict[str, Sequence]) -> None: ...     # header, %.15g, NaN
def read_csv(file: str) -> dict[str, np.ndarray | list[str]]: ...       # names kept as written

# dcedesign/cli.py
def cli(spec: dict | str | os.PathLike, outfolder: str = '', *pairs) -> dict:
    """dce_cli with typed option values. Prints the DCE_RESULT line; on an error prints
    the failure line and raises again."""
def check_summary(spec: dict) -> dict: ...
def parse_argv(argv: Sequence[str]) -> tuple[str, str, list]: ...       # conversion of 4.7
def main(argv: Sequence[str] | None = None) -> int: ...                 # exit status

# dcedesign/__main__.py
#   import sys; from .cli import main; sys.exit(main())
```

Errors: `raise DceError('export:exists', message)` etc. with the identifiers and
messages of 3.1, 3.2 and 4.2. For an unknown option of `export` raise
`DceError('options:unknown', "Unknown option '%s'.")` (MATLAB raises its own
`inputParser` error there).

### 7.2 Exact tests against MATLAB

"Exact" means equal text or equal parsed values, given a **fixture**: a full result
dumped once from MATLAB. The exported `.json` is not enough as a fixture, because it
lacks `levels`, `maxProbability`, `correlations` and `advice`. Dump with

```matlab
r = dce_design('examples/pilot.json', 'Verbose', 0);
x = r; x.design = table2struct(r.design);
if isstruct(x.search) && isfield(x.search, 'candidates'), x.search.candidates = table2struct(x.search.candidates); end
fid = fopen('pilot_result_full.json', 'w', 'n', 'UTF-8'); fprintf(fid, '%s', jsonencode(x)); fclose(fid);
f = dce_export(r, 'ref/pilot');
```

| Test | Fixture | Expectation |
|---|---|---|
| report text | full result of `examples/pilot.json`; of the blocked hotel specification `specS` of the self-test (`dce_selftest.m:332-335`); of a design evaluated with a violated constraint; of a model that is not identified (`spI`, `dce_selftest.m:1305-1312`); of a Bayesian model; of a result with two models (a design made for the specification `s2` of `dce_selftest.m:642`) | `report_text(result)` equals `_report.txt` without its final LF, character for character (subject to the two unverified points of 6.4) |
| `_design.csv`, `_long.csv` | the same results; plus the attribute called `Block` (`dce_selftest.m:1255-1260`) and levels such as 1/3 (`:1238-1247`) | equal after normalising line ends |
| `.json` | the same results | `json.loads` of both equal after squeezing one-element lists; numbers equal to 1e-12 relative; `spec` compared as values |
| workbook | the same results | sheet names and order, header rows, cell values (read both with `openpyxl`); empty cells where MATLAB has `NaN` |
| `dd_checkfree`, `Overwrite`, unknown format | none | the error identifiers and messages of 3.1, 3.2; the "collision on the last file" case (`dce_selftest.m:1227-1229`): no earlier file is written |
| `saved to:` lines | none | six lines, wording and order of 3.2 (`dce_selftest.m:1207-1214`) |
| `DCE_RESULT`, evaluate mode | `dce_cli('examples/pilot.json', out, 'Evaluate', '<MATLAB design csv>')` | parsed values equal (models to 1e-9 relative for a multinomial logit with fixed priors); `files` compared by file name only; `specHash` and `created` excluded |
| `DCE_RESULT`, check mode | `dce_cli(spec, '', 'Check', true)` for `examples/pilot.json`, the specification `g` and its variants `gw`, `gn`, `gs` (`dce_selftest.m:1319-1366`) | keys, `columns`, `coefficients`, `reading`, `notes`, `warnings` equal; `feasibleShare` and the `size` advice only approximately (random sample and measured speed, see the notes on the advice) |
| `DCE_RESULT`, failure | existing output files; `Evaluate ''`; `Overwrite` as text; `Check` with `Simulate` | `ok` false and the identifier (`dce_selftest.m:1282-1283`, `1301-1304`, `1391-1392`) |
| ASCII | a specification name with letters outside ASCII (`dce_selftest.m:1284-1290`) | every character of the line below 127; the parsed name equals the original |

Not exact: `seconds`, `created`, paths, `specHash`; and everything that depends on the
search or on random draws (objective of a generated design, panel values).

---

## 8. Surprises

1. **`Truth`, `Model`, `Data` are not reachable through `dce_cli`** (`dce_cli.m:75-77`):
   only `Respondents`, `Replications`, `Cost` go to `dce_simulate`. `'Truth'` on the
   command line ends as `dce:options:unknown` from `dd_options`. `'Seed'` sets the
   search only; the simulation of the command line always uses seed 1. If the Python
   command line is to offer `Truth`, that is an extension of the contract.
2. **One element or several changes the JSON type.** `models`, `sampleSize`,
   `simulation.parameters`, `simulation.wtp`, `search.candidates`, `columns`,
   `coefficients` are objects for one element and arrays for several; `weights`,
   `evaluationReference`, `prior`, `se`... are numbers for one element;
   `checks.violations` is a flat pair for one violation; `checks.duplicateTasks` a number
   for one duplicate; `levelCounts` is flat for one design column. In check mode
   `models` is always an array (`dce_cli.m:174-181`, a cell array), in the other modes
   it follows the rule above (`dce_cli.m:125-126`, a struct array).
3. **`None` must be written `[]`, not `null`**: `blocking`, `bayes`, `panelIntegration`,
   `simulationSE`, `wtp` without `Cost`, empty options. `null` is what `NaN` and `Inf`
   become.
4. **The `.json` of `dce_export` has no `advice`** and no `levels`, `maxProbability`,
   `correlations` (`dce_export.m:203-236`). The advice reaches a program only through
   `DCE_RESULT` (as text) and a person through the report.
5. **`duplicateTasks` means two things**: a count in `DCE_RESULT` (`dce_cli.m:127`), the
   list of task numbers in the result and in the `.json`.
6. **`dce_report(result, file)` replaces an existing file** (`dce_report.m:152`);
   `dce_export` never does unless `Overwrite` is true.
7. **`Name` is used as given** (`dce_export.m:58`); only the name taken from the result
   is cleaned. `Name` with a path separator writes outside the folder.
8. **Line 19 of the report names the later column first** (column-major maximum of a
   symmetric matrix, `dce_report.m:101-104`).
9. **The per-model line always prints both errors** and calls the first one D-error; only
   the line for several models uses `cname` (`dce_report.m:34`, `42`).
10. **A model that is not identified skips its sample-size line too** (`continue` at
    `dce_report.m:65`), although `sampleSize` has no entry for it anyway.
11. **`dce_export` compiles the specification again** (`dce_export.m:69`) only to build
    the long table and the labels. It can therefore fail with a `dce:spec:*` error on a
    result whose `spec` was edited by hand. A port can keep what it needs
    (`attrNames`, `colIndex`, `scenCol`, `fixed`, `labels`, `globalLevels`) from the
    compiled specification instead; the output is the same.
12. **`Verbose` of `dce_export` is silent only for exactly `false` or `0`**
    (`dce_export.m:168`); `'off'` prints.
13. **In check mode the output folder is ignored**, whatever it is (`dce_cli.m:92-102`).
    `Check` with the value `false` is accepted and runs a normal generation.
14. **The early look for existing files always covers all six files** (`dce_cli.m:112`),
    which is consistent only because `dce_cli` cannot pass `Formats`.
15. **After an error the `DCE_RESULT` line is the last line of standard output, not of
    the whole output**: MATLAB prints the error itself afterwards (`rethrow`,
    `dce_cli.m:163`). A reader must take the last line that starts with `DCE_RESULT `.
16. **`simulation` is assembled in three `if` blocks** (`dce_cli.m:144-154`); the key
    order is `model, respondents, replications, converged, parameters, wtp, notes,
    successfulFits, seed[, costNotNegative]`. `respondentsPerBlock` and `data` are left
    out.
17. **An evaluated design reports no `seconds`** and none of the search keys; a full
    factorial or orthogonal design reports `construction` instead.
18. **`created` is local time without a zone**, and it is the only field that makes two
    exports of the same design differ.
19. **`columns` of the check summary holds text, not numbers** (`mat2str`,
    `dce_check.m:73-75`): `"Levels":"[0 1 2]"`.
20. **The long table shows a fixed level also where the utility does not use the
    attribute** (`dce_export.m:84-85`: any entry of `C.fixed`).
21. **`dd_saved` writes a hyperlink in the MATLAB desktop on Windows** (`dd_saved.m:12-14`).
    Text captured there with `evalc` contains the markup. The port prints plain text
    always.
22. **`check_ai_task.m:78` and `make_ai_refs.m:30` remove a field `source` that
    `dce_ngene` never sets** (only `dd_readspec` adds it): dead code. The gold
    specification from the Ngene task gets the name of the temporary file, which is
    harmless for grading.
23. **`expect.bayes` in `tasks.json` is not read** by the checker; the Bayesian priors
    are graded through `stat` and the spread of the D-error (`check_ai_task.m:316-323`).
24. **`dce_cli(spec, '')` without `Check`** would look for and write files relative to
    the current folder through `fullfile('', ...)`, and `mkdir('')` in `dce_export`
    fails. An empty output folder is meaningful only with `Check`. A port should raise a
    clear error (`dce:export:file`) for it.
