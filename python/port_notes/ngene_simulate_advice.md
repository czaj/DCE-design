# Port notes: Ngene translator, .ngd reader, simulator, advice, identification check

Area: `dce_ngene.m`, `dce_readngd.m`, `dce_simulate.m`, `private/dd_advice.m`,
`dce_advise.m`, `private/dd_identify.m`. Read for context: `private/dd_compile.m` (the
compiled specification `C` and its model structs), `private/dd_measures.m`,
`private/dd_rowok.m`, `private/dd_dups.m`, `private/dd_regrange.m`, `private/dd_beta0.m`,
`private/dd_betas.m`, `private/dd_X.m`, `private/dd_parseprior.m`, `dce_check.m`,
`dce_selftest.m`, `examples/`, `SPEC.md` ("Ngene scripts").

State of the source: commit `10249d7`, version string `0.5.0`. All `file:line`
references are to that commit. Format strings are quoted with MATLAB's doubled quote
resolved (`''` written `'`); `%%` is a literal percent sign. "Not verified" marks a
statement about a MATLAB built-in that was not checked by running MATLAB.

Contents: 1 `dce_ngene`, 2 `dce_readngd`, 3 `dce_simulate`, 4 advice, 5 identification
check, 6 proposed Python API, 7 exact and statistical tests, 8 surprises.

Fields of the compiled specification used below (from `dd_compile.m`): `C.S` rows,
`C.J` alternatives, `C.K` design columns, `C.B` blocks, `C.M` models, `C.L(k)` number of
levels of column k, `C.LV{k}` its level values, `C.colAttr{k}` its attribute name,
`C.colIndex(j, a)` column of attribute a in alternative j (0 = none), `C.scenCol(a)`,
`C.fixed.<alt>.<attr>`, `C.lo{k}`, `C.hi{k}` frequency bounds per level, `C.w(m)`,
`C.unique`, `C.constantsIn`, `C.constantNames`, `C.panelUnit`, `C.criterion`, `C.spec`.
Model `Mm = C.model(m)`: `P` coefficients, `Pr` random ones, `Pt = P + Pr` parameters,
`parNames`, `parBase` (name without the level suffix), `thNames`, `b0` prior means,
`bdist` (0 fixed, 1 normal, 2 uniform Bayesian prior) with `ba`, `bb`, `rdist` (0 fixed,
1 normal, 2 lognormal, 3 uniform, 4 triangular), `rsign`, `s0` spreads, `ridx` indices of
the random coefficients, `eff` (in the criterion), `exMode` (`'nuisance'` or `'known'`),
`stat`, `isBayes`, `reg(i)` (`name`, `coding`, `attr`, `idx`, `nb`), and the terms
`tAlt`, `tPar`, `tConst`, `tNF` (number of varying factors), `tCol`, `tTab`.
`dd_X(Mm, D)` is the J-by-P-by-n array of regressors; `dd_beta0(Mm)` the coefficients at
the prior means, with a lognormal coefficient at its median `rsign * exp(b0)`.

---

## 1. `dce_ngene`: Ngene script to specification

`[spec, notes] = dce_ngene(src, 'Emulate', tf)` (`dce_ngene.m:1`). `Emulate` (default
false) must be logical or numeric. `spec.notes` holds the same notes as a column cell.

### 1.1 Input and cleaning (`dce_ngene.m:44-69`)

1. `src` is a file name when it is one row, shorter than 1000 characters and an existing
   file. Extension `.ngd` (no case): the script is the second output of `dce_readngd`;
   empty script: `dce:ngene:format`, `'%s contains no script.'`. Any other file is read
   as text. `spec.name` is then the file name without folder and extension. Otherwise
   `src` is the script itself and `spec.name = 'ngene'`.
2. Carriage returns (code 13) and byte order marks (code 65279) are removed.
3. Lines that begin (after white space) with `//` are removed:
   `regexprep(txt, '(^|\n)\s*//[^\n]*', '$1')`. `//` after other text on a line is not a
   comment.
4. From every `?` to the end of its line is removed: `regexprep(txt, '\?[^\n]*', '')`.
5. Everything from the first `$` on is dropped.
6. The text is trimmed and one leading `design` (no case, with the white space after it)
   is removed.

### 1.2 Properties (`dce_ngene.m:72-111`)

The text is split at every `;` that is outside brackets (`splitTop`, `dce_ngene.m:957-973`:
one depth counter, `[` and `(` add one, `]` and `)` subtract one; no quotes). For each
non-empty part:

```
name   = leading letters  ^[A-Za-z]+           (lower-cased)
label  = optional (text) directly after the name, e.g. model(M1), alts(M1)
value  = the rest; one leading '=' or ':' is removed; trimmed
```

A part that does not start with a letter: `dce:ngene:syntax`,
`'Cannot read the property starting with '%s'.'` (its first 30 characters). Missing
required properties, each `dce:ngene:syntax`: `';alts is missing.'`,
`';rows is missing.'`, `';model is missing.'`.

| Group | Names | Handling |
|---|---|---|
| not supported | `fisher`, `foldover`, `gfim` | `dce:ngene:unsupported`, `'Ngene properties not supported by this toolbox: %s.'` (names sorted, each with `;`, joined by `', '`) |
| ignored | `store`, `prec`, `bseed`, `rseed`, `trimdist`, `wtp`, `eval`, and every name that starts with `format` | one note (1.9, note 1) |
| known | `alts`, `rows`, `block`, `eff`, `alg`, `model`, `cond`, `reject`, `require`, `con`, `bdraws`, `rdraws`, `rep`, `start`, `fact`, `rand`, `orth` | below |
| anything else | | `dce:ngene:unsupported`, `'Unknown Ngene properties: %s.'` |

Which occurrence is read: **all** of `alts`, `model`, `cond`, `reject`, `require`; only
the **first** of `rows`, `block`, `eff`, `alg`, `orth`, `rep`, `start`, `bdraws`,
`rdraws`; `con`, `fact`, `rand` only by their presence.

### 1.3 `;alts`, `;rows`, `;orth`, `;block`

- `;alts = a*, b*, sq` (`dce_ngene.m:117-144`). A value with `(` is
  `dce:ngene:unsupported`,
  `'Grouped alternatives in ;alts (Ngene Online syntax) are not supported; mark them with *.'`.
  Split at commas, trimmed. An alternative with `*` at its end is "starred"; all `*`
  are removed. Repeats (no case) are dropped with note 2. The first `;alts` sets
  `spec.alternatives` (in the spelling and order written). Every further `;alts` (one
  per model) must list the same names (compared after sorting, **with** regard to
  case), else `dce:ngene:unsupported`,
  `'The models list different alternatives in ;alts; this is not supported.'`. The
  starred names are collected over all `;alts`.
- `;rows = n` (`:147-166`), required (`';rows is missing.'`). `rv = str2double(value)`.
  With `;fact` or `;rand` present: `spec.type = 'full'`; a number gives `spec.rows` and
  note 3; `all` (no case) gives no `rows` field; anything else is `dce:ngene:syntax`,
  `'Cannot read ;rows = %s.'`. Without them: not a number is `dce:ngene:unsupported`,
  `';rows = %s is not supported (give the number of choice situations).'`; else
  `spec.rows = rv`.
- `;orth` (`:167-177`): value empty or `sim` gives `spec.type = 'orthogonal'`; `seq` or
  `seq2` gives `'orthogonal-sequential'`; anything else `dce:ngene:unsupported`,
  `';orth = %s is not supported (sim and seq are).'`. It overrides the type set by
  `;fact`.
- `;block = n[, options]` (`:178-187`): the leading number (`sscanf(value, '%f', 1)`);
  above 1 it becomes `spec.blocks`. A comma in the value gives note 4.

### 1.4 `;eff` (`dce_ngene.m:189-244`)

Without `;eff`: one entry, weight 1, no name, type `mnl`, measure `d`, statistic
`fixed`. Otherwise the value is split at top-level `+`; each term is

```
[weight *] [modelname] ( type [, measure [, statistic [, rule]]] )
```

| Part | Rule | Error |
|---|---|---|
| shape | must contain `(` and end with `)` | `dce:ngene:syntax`, `'Cannot read the ;eff term '%s'.'` |
| weight | text before the first `*` of the part before `(`; `str2double`; a comma in it is refused (`0,5`) | `dce:ngene:syntax`, `'Cannot read the weight in the ;eff term '%s'.'` |
| model name | the rest before `(` (may be empty) | |
| type | `mnl`, `rp`, `rppanel` (lower-cased) | `imbalance`: `dce:ngene:unsupported`, `'The ;eff term '%s' is not supported (use spec.frequency for level balance).'`; other: `'Model type '%s' in ;eff is not supported (mnl, rp and rppanel are).'` |
| measure | `d` (default) or `a` | `'Efficiency measure '%s' in ;eff is not supported (d and a are).'` |
| statistic | `fixed` (default), `mean`, `median` | `'Statistic '%s' in ;eff is not supported (fixed, mean and median are).'` |
| rule | only `rum` (no case) | `'Decision rule '%s' in ;eff is not supported.'` |

Terms with different measures: `'Mixing D- and A-error in one ;eff is not supported.'`.
`spec.criterion` is the measure of the first term. The arguments are split with
`strsplit`, which merges repeated commas (section 6.3).

### 1.5 `;model` and the utility functions

Matching `;eff` terms to `;model` blocks (`dce_ngene.m:254-280`): a term with a name
takes the block whose label equals it (no case). A term without a name takes the block
without a label; if there is none and there is exactly one block, that block; if there
is none and no `;eff` was given, the first block (with note 5 when there are several).
Not exactly one match: `dce:ngene:syntax`,
`'Cannot match the ;eff term %d to exactly one ;model block.'`. The name of the model in
the specification is the name in `;eff`, or the type in upper case (`MNL`, `RP`,
`RPPANEL`) when there is none.

`parseModel` (`dce_ngene.m:506-630`): all white space in the block is reduced to single
spaces, the block is split at top-level `/` into utility functions:

```
utility   :=  U ( alt ) = term + term + ...           'U' without regard to case
term      :=  parameter [ * attribute ]...
parameter :=  name [ . coding ] [ '[' prior ']' ]   |   name '[' prior ']' . coding
coding    :=  dummy | d | effects | e                  (no case; d* = dummy, e* = effects)
attribute :=  name
           |  name '[' levels ']' [ '(' frequencies ')' ]
           |  name '[' name ']'                         (the same name: scenario copy)
levels    :=  v1 , v2 , ...   |   first : last : step
frequencies := item , item , ...        item := n | n - m | n - inf
prior     :=  entry | entry | ...                      one entry per non-base level
entry     :=  number | (n, mean, sd) | (u, lo, hi)     fixed or Bayesian prior
           |  n , mean , spread | u , lo , hi          random parameter
```

Details, in the order of the code:

- `alt` must be one of `;alts` (no case; the declared spelling is used), else
  `dce:ngene:syntax`, `'U(%s): %s is not listed in ;alts.'`. A utility that does not
  match the pattern: `'Cannot read the utility function '%s'.'` (first 40 characters).
  An alternative without a utility function has no entry in `utility` (utility zero).
- Terms are split at top-level `+`, factors at top-level `*`. The first factor is the
  parameter, the others are attributes. A term with one factor is a **constant**.
- Parameter (`:533-559`): `b[0.1|0.2].dummy` and `b.dummy[0.1|0.2]` are both read. A
  `[` without a closing `]` at the end: `dce:ngene:syntax`,
  `'Cannot read the parameter '%s'.'`. Anything that is not `name` or `name.coding`:
  `dce:ngene:unsupported`, `'Parameter syntax '%s' is not supported.'`.
- Names without regard to case (`:560-570`): the first spelling of a parameter is kept
  for the whole model, and a later use without a coding suffix inherits the coding of
  the first. A new name must pass `isvarname`, else `dce:ngene:unsupported`,
  `'Parameter name '%s' is not a valid identifier here (start it with a letter).'`.
  The table of parameters is **per model**.
- Prior (`:571-587`): the first prior written for a parameter is used. A later,
  different prior (compared without spaces and case) gives note 6 and is ignored. A
  parameter that never gets a prior is left out of `priors` (the compiler then takes 0
  and says so), except a constant: its first use without a prior sets `priors.<par> = 0`.
- Utility text: `par` or `par.dummy` / `par.effects`, then `*attr` for every attribute,
  terms joined by `' + '`. Priors, levels and frequencies are not repeated in the text.
- Attribute (`parseAttr`, `:632-695`), stored in one table **shared by all models**,
  names without regard to case, first spelling kept, `isvarname` required
  (`'Attribute name '%s' is not a valid identifier here (start it with a letter).'`):
  - `x` alone: the alternative is recorded as a plain user of `x`;
  - `x[x]`: scenario copy; the attribute is marked as a scenario variable;
  - `x[v1,v2,...]`: a level list for this alternative, `str2double` of each entry; an
    entry that is no number: `dce:ngene:syntax`, `'Cannot read the levels in '%s'.'`;
  - `x[first:last:step]`: **start, end, step in this order**;
    `lev = first:step:last + 1e-9 * step`. Not three numbers:
    `dce:ngene:unsupported`, `'Continuous attribute levels '%s' are not supported.'`;
  - `x[other]` (another name): `dce:ngene:unsupported`,
    `'Attribute '%s' copies another attribute; only the form x[x] (scenario variable) is supported.'`;
  - `fcn(` inside the brackets: `'Attribute functions (fcn) are not supported: '%s'.'`;
  - `x.something`: `'Attribute modifier in '%s' (.dummy[level], .ref, .piv, .covar) is not supported.'`;
  - other text after the name: `dce:ngene:syntax`, `'Cannot read the attribute '%s'.'`;
  - frequencies `(8,8,8)` or `(2-4,2-4)` after the levels: one count or range per level
    (`n-inf` gives a maximum of 1e9); wrong shape:
    `'Cannot read the level frequencies in '%s'.'`; wrong number or not numbers:
    `'The level frequencies in '%s' must give one count or range per level.'`. Only the
    first frequency list written for an attribute is kept.
  - If the parameter has a coding suffix, the **first** attribute of the term is marked
    as coded.

Priors (`convPrior`, `dce_ngene.m:697-753`), entries separated by top-level `|`:

| Entry | `priors` value | `random` value |
|---|---|---|
| `0.4` | 0.4 | `fixed` |
| `(n,0.2,0.1)`, `(u,0.1,0.5)` | the text as written (the compiler reads this form) | `fixed`; the model is Bayesian |
| `n,mean,spread` | `mean` as a number, or as text when it is a Bayesian prior in brackets | `normal(<spread as written>)`; when `str2double(spread)` is 0: `fixed`. Bayesian when mean or spread holds `(` |
| `u,lo,hi` | `(lo + hi) / 2` | `sprintf('uniform(%.15g)', (hi - lo) / 2)`; bounds that are no numbers: `dce:ngene:unsupported`, `'A uniform random parameter with Bayesian bounds (%s) is not supported.'` |
| `ec...` (the word `ec`) | | `dce:ngene:unsupported`, `'Error components (parameter %s) are not supported.'` |
| `+` or `-` alone | | `dce:ngene:unsupported`, `'Sign-only priors (parameter %s) are not supported; give a small value with that sign.'` |
| `n,...` or `u,...` without exactly two parts after the letter | | `dce:ngene:syntax`, `'Cannot read the random parameter prior '%s' of %s.'` |

A number with a comma (`0,5`) is kept as text (`oneValue`, `:755-762`), so the compiler
refuses it (`dce:spec:priors`) instead of reading 5. After all entries: `priors.<par>`
is a numeric row when every entry is a number, else a list of numbers and texts;
`random.<par>` exists only when at least one entry is random, as one text for a single
entry and as a list (with `fixed` for the others) for several.

### 1.6 From the attribute table to the specification (`dce_ngene.m:282-334`)

For every attribute, with its level lists in the order they were written:

- No list at all (the attribute was only ever used plain): `dce:ngene:syntax`,
  `'Attribute %s has no levels.'`.
- Every list has one level (a status-quo attribute such as `cost_sq[0]`):
  `attributes.<x>` = the first value; each later, different value goes to
  `fixed.<alt>.<x>`.
- Otherwise: `attributes.<x>` = the **first list with more than one level**, in the order
  written. For every list: one level goes to `fixed.<alt>.<x>`; a list that differs from
  the global one goes to `altLevels.<alt>.<x>`. If the attribute is coded:
  `base.<x>` = the **last** level of the global list. Frequencies: `frequency.<x>.exact`
  when minimum and maximum are equal, else `frequency.<x>.min` and `.max`.
- Scenario variable (`x[x]` was used): every alternative that gives `x` levels after the
  first one, or uses `x` plain, must be the first definer or use the copy. Otherwise
  `dce:ngene:unsupported`:
  `'%s[%s] gives %s the same level in the alternatives that carry it, but %s uses %s without the copy, so that Ngene lets it vary on its own there. Write %s[%s] in every alternative, or give the attribute another name where it differs.'`
  (arguments: name, name, name, the offending alternatives joined by `', '`, name, name,
  name). The names go to `spec.scenario`.

### 1.7 Models, weights, constants (`dce_ngene.m:336-385`)

Each model is `{name, type, stat, utility, priors, random}`:

- no random parameter and type `rp` or `rppanel`: `dce:ngene:syntax`,
  `'Model %s is of type %s but has no random parameters.'`; type `mnl`: `random` is
  removed;
- random parameters and type `mnl`: `random` is removed (the means stay in `priors`),
  note 7;
- Bayesian priors and statistic `fixed`: default `stat = 'mean'` with note 9; with
  `Emulate` the statistic stays `fixed`, note 8.

One model: `spec.model`. Several: `spec.models` (a list) and `spec.weights`: all ones
with note 11, or with `Emulate` the weights of `;eff`, `spec.search.Normalize = false`
and note 10.

Constants: when there is no `;con` and the models have constants: note 13, or with
`Emulate` `spec.constants = false` and note 12.

### 1.8 Constraints, dominance, algorithm, draws, start (`dce_ngene.m:387-503`)

- `;cond` (`:393-417`): split at top-level commas. In each item a fragment
  `fractional = <number>[%]` is deleted. The item must be `if( condition , consequence )`
  (no case), else `dce:ngene:syntax`, `'Cannot read the ;cond item '%s'.'`; not two parts:
  `'A ;cond item needs if(condition, consequence): '%s'.'`. It becomes the reject
  expression `(<condition>) & ~(<consequence>)`, both sides through `convExpr`. If the
  consequence has the form `alt.attr <op> value-or-[set]` (regular expression at `:412`),
  the attribute is "nested": `nestedBounds` (`:923-935`) gives it, unless it already has
  a frequency or fewer than two levels, `frequency.<attr> = {min: floor(0.5 * bal), max: ceil(1.5 * bal)}`
  with `bal = spec.rows / number of levels`, and note 14.
- `;reject`, `;require`: split at top-level commas, each item through `convExpr`.
- Expressions (`convExpr`, `convComparison`, `:764-812`): white space reduced; split at
  the words `and`, `or` (no case) outside round brackets. Ngene evaluates from left to
  right, so whatever stands before an `and` is put in brackets when it contains an `or`:
  `A or B and C` becomes `(A | B) & C`. A part wholly in brackets is converted
  recursively. `x = [a,b]` becomes `(x == a | x == b)`, `x <> [a,b]` becomes
  `(x ~= a & x ~= b)`; the left side may be a sum. Otherwise `<>` becomes `~=` and a
  single `=` (not part of `<=`, `>=`, `==`, `~=`) becomes `==`.
- Names (`canonNames`, `:814-825`): every `alt.attr` whose two parts are a known
  alternative and attribute (no case) is rewritten in the declared spelling.
- Dominance (`:442-449`): starred alternatives: `spec.dominance` = their list. None
  starred: `spec.dominance = false`, and with `Emulate` also `spec.mirror = false`.
- `;alg` (`:452-471`): `neldermead`, a value that starts with the word `all`, or
  `eval(`: `dce:ngene:unsupported`, `';alg = %s is not supported.'`. A value containing
  `mfed`: `spec.balance = 'none'`, note 15. `total(<n> secs|mins...)` sets
  `spec.search.MaxTime` in seconds (iterations are ignored). Always note 16.
- `;bdraws`, `;rdraws` (`drawsOption`, `:937-955`): value of the form
  `type(n[, n...])`; `spec.search.BayesDraws` or `.RandomDraws` =
  `max(128, min(prod(n), 256))`; type `sobol` or `halton` sets `spec.search.DrawType`,
  any other type gives note 17. A value of another form is ignored without a note.
- `;rep` (`:474-478`): `spec.search.EvalPanelRespondents = max(8000, str2double(value))`.
- `Emulate` with reject expressions, a `;cond` property and `balance` not `'none'`:
  `jointBalance` (1.10).
- A model of type `rppanel`: with `Emulate` `spec.panelUnit = 'design'` and note 19;
  otherwise note 20 when the specification has blocks.
- `;start = file` (`:491-501`): the file as written, or in the folder of the script;
  found: `spec.start`; not found: note 21.

### 1.9 The notes, in the order in which they can appear

| # | Text | Line |
|---|---|---|
| 1 | `Ignored Ngene properties: %s (seeds are set with the Seed option; an existing design is evaluated with dce_evaluate).` | 103 |
| 2 | `;alts lists an alternative more than once (%s); the repeats are dropped.` | 133 |
| 3 | `Full factorial with ;rows = %d: a random fraction of that size.` | 157 |
| 4 | `Blocking options of ;block are replaced by the balanced blocking of dce_block.` | 185 |
| 5 | `No ;eff: of the %d ;model blocks the first (%s) is used.` | 263 |
| 6 | `Parameter %s has two priors, [%s] and [%s]; as in Ngene, the first one is used.` | 574 |
| 7 | `Model %s is evaluated as mnl: random parameters enter with their means.` | 347 |
| 8 | `Model %s has Bayesian priors, but ;eff does not ask for mean or median: as in Ngene, the design is evaluated at the prior means only.` (Emulate) | 351 |
| 9 | `Model %s has Bayesian priors, but ;eff does not ask for mean or median. Ngene would then use only the prior means; here the D-error is averaged over the prior distributions.` | 355 |
| 10 | `The weights of ;eff multiply the raw D-errors, as in Ngene.` (Emulate) | 368 |
| 11 | `The weights of ;eff (%s) multiply raw D-errors in Ngene. Here each model is scaled by its own optimum and the models are weighted equally; set spec.weights for another balance.` (weights as `%g` joined by spaces) | 371 |
| 12 | `No ;con: as in Ngene, the constants (%s) are estimated but left out of the efficiency measure.` (Emulate) | 380 |
| 13 | `No ;con: Ngene would leave the constants (%s) out of the efficiency measure; here they are part of it (set spec.constants = false to leave them out).` | 382 |
| 14 | `;cond restricts %s to some of its levels depending on another attribute; its level counts may vary between %d and %d instead of being exactly balanced.` | 414, 933 |
| 15 | `;alg = mfederov does not keep level balance: spec.balance is set to 'none'. Add spec.frequency bounds if needed.` | 460 |
| 16 | `The search settings of ;alg are replaced by the multi-start swap search of this toolbox (it stops by itself).` | 470 |
| 17 | `;%s = %s: scrambled Sobol draws are used instead.` (property, value as written) | 953 |
| 18 | `;cond ties %s to another attribute in %s. As in Ngene, the allowed combinations of their levels occur equally often, so its levels occur %s times there.` (Emulate) | 901 |
| 19 | `Panel mixed logit: as in Ngene, a respondent is assumed to answer every row. Set spec.panelUnit = 'block' to evaluate what respondents actually see.` (Emulate) | 485 |
| 20 | `Panel mixed logit: a respondent answers one block (Ngene assumes that a respondent answers every row).` | 488 |
| 21 | `The starting design '%s' was not found and is not used.` | 497 |

Notes 5 and 6 come model by model (5 before the notes of that model's block), then 7 to
9 model by model.

### 1.10 `Emulate`: every difference

| Topic | Default | `Emulate = true` |
|---|---|---|
| Bayesian priors, `;eff` without `mean` or `median` | `stat = 'mean'`, note 9 | `stat = 'fixed'`, note 8 |
| several models | `weights` all 1, note 11 | `weights` from `;eff`, `search.Normalize = false`, note 10 |
| constants without `;con` | in the criterion, note 13 | `constants = false`, note 12 |
| no starred alternative | `dominance = false` | `dominance = false` and `mirror = false` |
| attributes tied by `;cond` | bounds of 0.5 to 1.5 times the balanced count for the nested attribute (note 14) | additionally `jointBalance`: counts per alternative (note 18), which replace the bounds of note 14 for the attributes it covers; note 14 stays in the list |
| `rppanel` | a respondent answers one block (note 20 with blocks) | `panelUnit = 'design'`, note 19 |

`jointBalance` (`dce_ngene.m:827-905`): for every reject expression that names exactly
two different `alt.attr` of the **same** alternative, the two attributes are linked. Per
alternative the linked attributes form groups (connected through rules). For a group all
combinations of its levels (levels of that alternative, `altLevels` first) are listed
(skipped above 1e6 combinations), the combinations that any rule of the group rejects
are removed, and for every attribute and level
`n = rows * (allowed combinations with this level) / (allowed combinations)`,
`lo = floor(n + 1e-9)`, `hi = ceil(n - 1e-9)`. For every attribute that the script gave
no frequencies of its own: `spec.frequency.<attr> = {<alt>: {min: lo, max: hi}}` for
every alternative with a rule (the other alternatives keep the general balance). Note 18
is written once per distinct list of counts; a count is printed as `n` or `lo-hi`.
The expressions are evaluated with the alternative's name bound to a struct of attribute
value vectors (`str2func`, `:879`); the port must use the package's own expression
evaluator, not `eval`.

### 1.11 Name matching and tokens: summary

Without regard to case: property names, model labels, the `U` and the alternative in
`U(alt)`, parameter names, attribute names, coding suffixes, `;eff` arguments, `and`,
`or`, `if`, `fractional`, `design`, `all`, `inf`, the letters `n`, `u`, `ec` of priors,
and `alt.attr` in constraints. With regard to case: the comparison of the `;alts` lists
of different models, and a scenario variable written by its bare name in a constraint
(it is not rewritten). `\w` in MATLAB is `[A-Za-z0-9_]` only.

---

## 2. `dce_readngd`: designs saved by Ngene

`[design, script, all] = dce_readngd(file, which)` (`dce_readngd.m:1`), `which` default 1.

The file is read **as text** (`fileread`), not as a binary format:

```
<header line: column names separated by tabs>
<one line per choice situation: numbers separated by white space>
...
||||||||||            a line that consists only of '|' characters (and white space)
<the Ngene script>
```

Steps:

1. File missing: `dce:ngd:file`, `'File not found: %s'`.
2. Carriage returns removed; split into lines. The first line that matches `^\|+\s*$` is
   the separator. Without one, every line belongs to the table and the script is `''`.
   The script is the text after the separator, trimmed.
3. Table lines that are empty or blank are dropped. Fewer than two left: when the script
   is empty too, `dce:ngd:format`, `'%s contains neither a design table nor a script.'`;
   otherwise both tables are returned empty together with the script.
4. Header: first line, trimmed, split at tabs, each name trimmed, empty names dropped.
   Typical names: `Design`, `Choice situation`, `alt1.price`, ..., `Block`.
5. Every further line: commas are replaced by dots (decimal commas), then all numbers
   are read (`sscanf(line, '%f')`, which stops at the first thing that is no number). A
   count different from the header: `dce:ngd:format`,
   `'%s: row %d of the design has %d values, the header has %d columns.'`.
6. `all`: the table of all rows with the header names as they are.
7. If there is a column `Design` (no case): the distinct values in order of appearance
   are the designs; `which` larger than their number: `dce:ngd:design`,
   `'%s holds %d design(s); design %d was requested.'`; the rows of design `which` are
   kept. `design` is `all` restricted to these rows, without the columns `Design` and
   `Choice situation` (no case).

`dce_evaluate` and `dce_design` (as a start) hand the table to `dd_tolevels`, which
finds the columns by `alt.attr` and takes `Block` as the blocking; a scenario variable
may be listed as `alt.attr` in every alternative (`dd_tolevels.m:27-33`). `dce_ngene`
uses only the script (`dce_ngene.m:49-53`).

Not handled: `which` below 1, two header names that are equal. Encoding: `fileread`
detects it; in Python read bytes and decode as UTF-8 (with or without a byte order
mark), falling back to cp1252.

---

## 3. `dce_simulate`: simulated surveys

Purpose: N simulated respondents answer the design, a multinomial logit with the same
utility functions is estimated, and this is repeated R times. Nothing is searched.

### 3.1 Calling forms and options

- `dce_simulate(result, Name, Value, ...)`: `result` is a struct with the fields
  `design` and `spec` (`dce_simulate.m:60-66`).
- `dce_simulate(spec, design, Name, Value, ...)`: `spec` through `dd_readspec` (struct,
  `.json`, `.ngs`, `.ngd`); the result is `dce_evaluate(spec, design, 'Verbose', 0)`
  (`:67-85`).

| Option | Default | Check, error |
|---|---|---|
| `Respondents` | `[]`: `N = max(100, B)`; with `result.sampleSize`: `N = max(N, min(max of its respondents over all models, 1e5))` | whole, finite, real, `N >= B`: else `dce:simulate:respondents`, `'Option Respondents must be a whole number of at least one respondent per block (%d).'` |
| `Replications` | 300 | whole number of at least 2: else `dce:simulate:replications`, `'Option Replications must be a whole number of at least 2.'` |
| `Model` | 1 | a name (exact, with case): `dce:simulate:model`, `'Model '%s' is not in the specification (%s).'`; or a whole number 1..M: `'Option Model must be the name or the number (1 to %d) of a model.'` |
| `Truth` | `[]` | a second specification (struct or file), 3.3 |
| `Cost` | `''` | name of a coefficient, 3.4 |
| `Seed` | 1 | not checked |
| `Data` | false | true: `out.data` holds the choices of the first replication |
| `Verbose` | 1 | 0 silent |

Options are parsed with `inputParser`: names without regard to case, unique beginnings
accepted, an unknown name is MATLAB's own error (no `dce:` identifier).

### 3.2 Set-up (`dce_simulate.m:86-147`)

```
blocks = result.blocks(:);  S = result.rows;  B = max(blocks)
es = result.spec with rows = S, balance = 'none', frequency removed,
     blocks = B when B > 1 and removed otherwise
C  = dd_compile(es, true, accumarray(blocks, 1));   D = result.levels
Mm = C.model(m)                 the model of the design's specification
Mt = Mm, or the same model of the Truth specification
```

Coefficients taken as known cannot be simulated: if `exMode` is `'known'` and some
coefficient is outside the criterion (in `Mm` or `Mt`): `dce:simulate:known`,
`'Fitting with known coefficients requires a constrained estimator.'`.

A panel model with `panelUnit = 'design'` (`allRows`, `:120-124`): every respondent
answers every row; `blocks(:) = 1`, `B = 1` for the simulation (the block labels in
`out.data` stay the original ones).

Respondents per block: `nPer = floor(N / B) + ((1:B)' <= mod(N, B))` (the first blocks
get the extra respondents); `nTask = nPer(blocks)` is the number of respondents who
answer each task. `X = dd_X(Mm, D)` (J-by-P-by-S); `truth = dd_beta0(Mt)` (a lognormal
coefficient at its median).

### 3.3 `Truth`

The second specification is prepared exactly like the first (rows, balance, frequency,
blocks) and compiled with the same block sizes. It must agree with the design's
specification in all of the following (`dce_simulate.m:107-113`), else
`dce:simulate:truth`,
`'The specification in 'Truth' must have the same alternatives, attributes and coefficients as the design's (model %d: %s).'`
(model number, coefficient names joined by `', '`):

- it has a model number m, with the same `parNames` and the same `type`;
- same design columns (`colName`), alternatives, level values (`LV`), `fixed`, `base`,
  `panelUnit`;
- `dd_X(Ct.model(m), D)` equals `dd_X(Mm, D)` exactly (the same regressors on this
  design; a different utility under the same names is refused,
  `dce_selftest.m:1421-1424`).

What may differ: the priors (they become the true values), the Bayesian form of a prior
(only its mean is used), the spreads and distributions of random coefficients. The
choices come from `Mt`; the design, the regressors and the fitted model stay those of
`Mm`.

### 3.4 `Cost`

`ic` = position of the name in `Mm.parNames`; not found: `dce:simulate:cost`,
`'Option Cost names '%s', which is not a coefficient of model %s (%s).'`.

The coefficient must be (`dce_simulate.m:168-175`): not a constant; linear coding; in at
least one term with exactly one varying factor and in no term with more; all those
terms on the same attribute; all with a constant factor of 1; and negative at the true
values. Otherwise `dce:simulate:cost`:
`'Option Cost must name the linear coefficient of one cost attribute that is negative at the true values and is not part of an interaction; %s is not. A willingness to pay from another specification needs its own contrast.'`

Notes added with `Cost`:

- always: `WTP here is minus the ratio of a coefficient to the cost coefficient, per unit of its regressor (for a dummy coded level: against the base level). The quantiles describe the estimates across simulated surveys, not the distribution of individual WTP.`
- when the model has a term with more than one varying factor, a coefficient in several
  terms of one alternative, or effects coding:
  `The model has interactions, effects coding or a coefficient in several terms. The ratio of an effects coded level is relative to the mean of the levels; the ratio of a main effect is the WTP where the interacting variable is zero; the ratio of an interaction term is the change of that WTP. If the cost attribute itself enters an interaction with another coefficient, the cost coefficient is not the whole marginal utility of cost and the ratios are not WTP.`

### 3.5 Simulating the choices (`simulate`, `dce_simulate.m:292-327`)

One stream for the whole call: `rs = RandStream('mt19937ar', 'Seed', Seed)`. For every
replication r = 1..R, for every block b = 1..B (rows of the block in design order,
`T` tasks, `n = nPer(b)` respondents):

1. Coefficients, P-by-(n T), columns ordered respondent by respondent, tasks within:
   - `mnl`: `dd_beta0(Mt)` in every column, no random numbers;
   - `rppanel`: standardised draws `eta` (Pr-by-n), one column per respondent, each
     repeated T times;
   - `rp`: `eta` Pr-by-(n T), a new draw for every choice;
   - `eta` (`draws`, `:329-342`), row by row for the random coefficients in the order of
     `ridx`: normal and lognormal `randn(rs, 1, n)`; uniform `2 * rand(rs, 1, n) - 1`;
     triangular `rand(rs, 1, n) - rand(rs, 1, n)` (two calls, first minus second);
   - `beta = dd_betas(Mt, Mt.b0, Mt.s0(Mt.ridx), eta)`: `mean + spread * eta`, or
     `rsign * exp(mean + spread * eta)` for a lognormal coefficient.
2. Utilities `V = X(:, :, task) * beta` (J values per choice), minus their maximum;
   probabilities; cumulative sums over the alternatives.
3. One uniform number per choice, `u = rand(rs, 1, n * T)`, after the draws of step 1;
   the chosen alternative is `1 + (number of the first J - 1 cumulative probabilities below u)`.
4. `cnt(j, task)` = number of respondents who chose alternative j in the task. With
   `Data` and r = 1 the T-by-n matrix of choices of the block is kept.

Python: `rng = numpy.random.default_rng(Seed)`; keep the same order of consumption
(replication, block, random coefficients in turn, then the choice uniforms) so that a
run is reproducible for a seed. The numbers differ from MATLAB's.

### 3.6 Estimating the multinomial logit (`mnl`, `dce_simulate.m:364-411`)

No toolbox optimiser: Newton steps with step halving on the grouped data (counts per
task and alternative). With `Xt` = regressors P-by-J-by-S, `p` = probabilities J-by-S,
`n_s = nTask(s)`:

```
loglik(b) = sum over s, j of cnt(j, s) * log(max(p(j, s), realmin))
g(b)      = sum over s, j of x(j, s) * (cnt(j, s) - n_s * p(j, s))
H(b)      = sum over s of n_s * sum over j of p(j, s) * (x(j, s) - xbar_s)(x(j, s) - xbar_s)'
            with xbar_s = sum over j of p(j, s) * x(j, s)        (minus the Hessian)

b = truth                                       starting values: the true coefficients
repeat at most 60 times:
    if H has a non-finite entry or rcond(H) < 1e-13: fail
    step = H \ g
    t = 1; try at most 25 times: bn = b + t * step;
        accept if loglik(bn) is finite and >= loglik(b) - 1e-12 * (1 + |loglik(b)|); else t = t / 2
    not accepted: fail
    done = |g' * step| < 1e-8  and  all(|step| <= 1e-6 * (1 + |b|))     (full step, b before the update)
    b = bn
    if done:
        ok = all(|b| < 1e3 * (1 + |truth|))
        H at b; singular as above: fail
        V = inv(H);  ok = ok and all entries of V finite and all diag(V) > 0
        return b, V, ok
fail (also after 60 iterations): ok = false, V = NaN
```

For a converged replication the estimates are `b` and the standard errors
`sqrt(max(diag(V), 0))`.

### 3.7 Reported quantities (`dce_simulate.m:186-258`)

`okc` = replications that converged and have finite estimates and finite, positive
standard errors for every coefficient. `E`, `SEs` = their estimates and standard errors
(P-by-nOK). `mixed` = the generating model is not `mnl`.

| Quantity | Formula |
|---|---|
| `converged` | `mean(okc)` (share of all R) |
| `successfulFits` | `nnz(okc)` |
| `Truth` | `dd_beta0(Mt)` |
| `MeanEstimate` | `mean(E, 2)` |
| `BiasPct` | `100 * (mean(E, 2) - truth) ./ abs(truth)`; `NaN` where the truth is 0; all `NaN` when `mixed` |
| `EmpiricalSD` | `std(E, 0, 2)` (divisor nOK - 1); `NaN` with fewer than 2 fits |
| `MeanSE` | `mean(SEs, 2)` |
| `PredictedSE` | `sqrt(diag(inv(Hs)))`, `Hs = H(truth)` with the same `nTask` (so it is the standard error for N respondents, not for one); `NaN` when `rcond(Hs) <= 1e-14`; all `NaN` when `mixed` |
| `Power` | `mean(abs(E ./ SEs) > 1.96, 2)` |
| `Coverage` | `mean(abs(E - truth) <= 1.96 * SEs, 2)`; all `NaN` when `mixed` |
| WTP (with `Cost`), for every coefficient that is no constant and not the cost coefficient | `W = -E(i, :) ./ E(ic, :)`; `Truth = -truth(i) / truth(ic)`; `Median`, `Q05`, `Q95` = quantiles 0.5, 0.05, 0.95 of the finite values of `W`; `HalfRangePct = 100 * (Q95 - Q05) / 2 / abs(Truth)`, `NaN` when the truth is 0 |
| `costNotNegative` | `mean(E(ic, :) >= 0)` |

Quantile (`qtile`, `:452-460`): sorted values `x(1..n)`, `h = (n - 1) * p + 1`,
`x(floor(h)) + (h - floor(h)) * (x(min(n, floor(h) + 1)) - x(floor(h)))`; `NaN` for no
values. This is numpy's default (`numpy.quantile(x, p)`, linear).

With no successful fit every mean is `NaN` (MATLAB's mean of an empty set), also
`Power` (`dce_selftest.m:1425-1432`).

### 3.8 The output struct, fields in order

| Field | Content |
|---|---|
| `model` | name of the model |
| `respondents` | N |
| `respondentsPerBlock` | 1-by-B |
| `replications` | R |
| `converged`, `successfulFits`, `seed` | as above |
| `parameters` | table, P rows: `Parameter`, `Truth`, `MeanEstimate`, `BiasPct`, `EmpiricalSD`, `MeanSE`, `PredictedSE`, `Power`, `Coverage` |
| `wtp` | empty table without `Cost`; else `Parameter`, `Truth`, `Median`, `Q05`, `Q95`, `HalfRangePct` |
| `costNotNegative` | only with `Cost` |
| `notes` | column cell |
| `data` | `[]`, or with `Data` the long table of the first replication |

`data` (`longData`, `:413-450`): one row per respondent, task and alternative; columns
`Respondent` (numbered through the blocks: block 1 first), `Block` (the label of the
task in the result), `Task` (row number in the design), `Alternative` (name), `Chosen`
(0 or 1), then one column per attribute as in the long table of `dce_export`, named
`makeUniqueStrings(attributes, {'Respondent', 'Block', 'Task', 'Alternative', 'Chosen'})`.
Rows are ordered by block, respondent, task, alternative.

Notes, in order:

1. `mixed`: `The choices come from the %s model %s (random coefficients drawn %s); the estimated model is the multinomial logit with the same utility functions. Truth is then a reference point (the median for a lognormal coefficient), power is the rejection rate of the multinomial logit, and bias, coverage and predicted standard errors for the parameters of the mixed logit are not reported. out.data (option Data) lets you estimate the mixed logit itself.`
   (type, name, `once per respondent` for `rppanel` or `for every choice`).
2. Default respondents and some `sampleSize.respondents` above 1e5:
   `The automatic respondent count was capped at 100000. Set Respondents explicitly to increase it.`
3. The two notes of `Cost` (3.4).
4. `converged < 1`: `Reported rates and quantiles condition on successful fits. Check the convergence rate.`
   and
   `In %.0f%% of the replications the multinomial logit could not be estimated (a coefficient not identified by the choices of %d respondents, as a rule because an alternative or a level was hardly ever chosen).`
   (`100 * (1 - converged)`, N).
5. Not `mixed` and some coefficient with a non-zero truth has `Power < 0.8`:
   `With %d respondents the power is below 80%% for %s.` (N, names joined by `', '`).

### 3.9 What is printed (`Verbose >= 1`, `dce_simulate.m:259-271`)

```
'\nSimulation of design "%s": model %s, %d respondents (%s per block), %d replications, %.0f%% estimated\n'
    result.name, model name, N, the entries of nPer as %d joined by spaces, R, 100 * converged
disp(out.parameters)
with Cost:
'Willingness to pay, -b / %s (5%%, 50%% and 95%% of the estimates); cost coefficient not negative in %.1f%% of the replications:\n'
    cost coefficient name, 100 * costNotNegative
disp(out.wtp)
for every note: 'Note: %s\n'
```

`disp` of a table is MATLAB's own layout; the port prints a plain table.

---

## 4. Advice: `dd_advice` and `dce_advise`

`adv = dd_advice(C, result)` (`private/dd_advice.m:1`) returns a struct array with the
fields `topic`, `level`, `text`. Topics: `size`, `rows`, `blocks`, `priors`,
`parameters`, `constraints`, `efficiency`, `search`. Levels: `info`, `suggestion`,
`warning`. Without `result` only the items of 4.2 are produced; with it also 4.3.
`dce_check` calls it without a result, `dce_design`, `dce_evaluate`, `dce_full`,
`dce_orthogonal` with one.

`dce_advise(x)` (`dce_advise.m`): for a result (a struct with `design` and `advice`) it
takes `x.advice`; otherwise `dce_check(x).advice` (empty for full factorial and
orthogonal specifications). With an output it returns a table `topic`, `level`, `text`;
without, it prints `No remarks.` or one line per item, `'%-12s %-11s %s\n'`.

### 4.1 Quantities computed first (`dd_advice.m:16-64`)

```
S, J, K, B from C;  M1 = C.model(1);  Pmax = max of Pt over the models
nTasks = prod(C.L)
enumerable = nTasks <= 2e5
if enumerable:
    Dall  = all combinations of the level indices, first column fastest (ndgrid)
    ok    = dd_rowok(C, Dall);  feasShare = mean(ok);  Dfeas = Dall(ok, :)
    nFeas = number of rows of Dfeas, minus nnz(dd_dups(C, Dfeas)) when C.unique
else:
    rs = RandStream('mt19937ar', 'Seed', 4711)
    Dr(:, k) = randi(rs, C.L(k), 4000, 1) for k = 1..K in turn
    feasShare = mean(dd_rowok(C, Dr));  nFeas = feasShare * nTasks;  Dfeas = []
o = dd_options(C.spec)                         (options of spec.search only)
again = (S - 1) when tasks may repeat (not C.unique), else 0
log10designs = log10sets(nFeas + again, S)
log10listed  = log10sets(rows of Dfeas + again, S) when enumerable, else Inf
rate = evaluationRate(C);  divided by o.BayesDraws when M1 is Bayesian and its stat is not 'fixed'
log10years = log10designs - log10(rate) - log10(3600 * 24 * 365)
```

`log10sets(n, S)` (`:406-413`): `-Inf` when `n < S`, else
`sum(log10(n - (0:S-1))) - gammaln(S + 1) / log(10)` (log10 of the number of sets of S
out of n).

`evaluationRate` (`:441-463`): 20000 when model 1 is not `mnl`. Otherwise it builds 2000
random tasks (its own stream, seed 1), **times** five evaluations of the D-criterion of
2000 information matrices and returns `10^round(log10(max(2000 / seconds, 1)))`: a power
of ten that depends on the speed of the computer.

Text helpers:

- `big(x)` (`:383-395`): below 1e4 `%.0f`; below 1e6 `'%.0f thousand'` (x / 1e3); below
  1e9 `'%.1f million'`; below 1e12 `'%.1f billion'`; else `'10^%.0f'` (log10 x).
- `big10(l)`: `big(10^l)` for l < 12, else `'10^%.0f'` (l).
- `duration(sec)` (`:415-423`): below 90 `'%.0f s'` (at least 1); below 5400
  `'%.0f min'`; else `'%.1f h'`.
- `longDuration(l)` (`:425-439`), `years = 10^l`: below one hour `'about '` +
  `duration(seconds)`; below one day `'about %.0f hours'`; below one year
  `'about %.0f days'`; below 1000 years `'about %.0f years'`; else
  `'about 10^%.0f years'` (l).

### 4.2 Items from the specification alone, in order

| # | Topic, level | Condition | Text and arguments |
|---|---|---|---|
| 1 | size, warning | `log10designs` not finite (fewer feasible tasks than rows) | `%s possible choice tasks, %s of them feasible and distinct: fewer than the %d rows of the design.` big(nTasks), big(nFeas), S |
| 2 | size, suggestion | else `log10listed <= log10(o.ExhaustiveMax)` | `There are %s feasible choice tasks and about %s possible designs. That is few enough to evaluate every one (about %s): dce_design(spec, 'Method', 'exhaustive') returns the global optimum.` big(nFeas), big(10^log10designs), duration(10^log10listed / rate) |
| 3 | size, info | else `log10designs <= log10(o.ExhaustiveMax)` | `There are %s feasible choice tasks and about %s possible designs. Method 'exhaustive' counts both mirror images of a task and would have to list about %s sets of tasks, more than its limit (option ExhaustiveMax, %s), so the search improves designs step by step from several random starts.` big(nFeas), big(10^log10designs), big10(log10listed), big(o.ExhaustiveMax) |
| 4 | size, info | else | `%s possible choice tasks, %s of them feasible (%.0f%%); about 10^%.0f possible designs. Evaluating every design at about %s per second would take %s, so the search improves designs step by step from several random starts.` big(nTasks), big(nFeas), 100 * feasShare, log10designs, big(rate), longDuration(log10years) |
| 5 | rows, suggestion | `obs = S * (J - 1) < 2 * Pmax` | `%d rows with %d alternatives give %d independent choice observations for %d parameters (ratio %.1f). With a ratio below 2 the design depends strongly on the priors; %d rows or more would give a ratio of 2.` S, J, obs, Pmax, obs / Pmax, ceil(2 * Pmax / (J - 1)) |
| 6 | rows, suggestion | some column k with `mod(S, L(k)) ~= 0` whose bounds are strict (`all(hi{k} - lo{k} <= 1)`) | `%d rows cannot balance attributes with %s levels exactly (%s): their levels appear unequally often. Exact balance of all attributes needs a multiple of %d rows%s.` S; the distinct numbers of levels of those columns joined by `' and '`; their attribute names (distinct, in column order) joined by `', '`; `lcmAll` = least common multiple of all `C.L`; `' (nearest: %s)'` with the multiples of `lcmAll` just below and above S that are positive and at least `ceil(Pmax / (J - 1))`, joined by `' or '`, or `''` when there is none |
| 7 | rows, warning | some column with `S / L(k) < 2` | `Each level of %s appears fewer than twice in %d rows; its effects rest on single choice tasks.` attribute names joined by `', '`, S |
| 8 | blocks, suggestion | `B > 1` and `T = S / B` not whole | `%d rows do not divide into %d equal blocks; respondents will answer %d or %d tasks.` S, B, floor(T), ceil(T) |
| 9 | blocks, warning | `B > 1` and some `L(k) > Tf = floor(T)` | `A block has %d tasks, but %s has more levels than that (%s): no block can show all of them in one alternative. Fewer blocks (%s) would allow it.` Tf; attribute names `', '`; their numbers of levels `', '`; `blockOptions`: the largest three b < B with `mod(S, b) == 0` and `S / b >= max(C.L)`, joined by `' or '`, or `none with this number of rows` |
| 10 | blocks, suggestion | `B > 1`, item 9 not raised, T whole, some `mod(Tf, L(k)) ~= 0` | `Blocks of %d tasks cannot show the levels of %s equally often (%s levels). %s` Tf; attribute names `', '`; numbers of levels `' and '`; then `With %s block(s) every block could be perfectly balanced.` (all b from 2 to S with `mod(S, b) == 0` and `S / b` a multiple of every `L(k)`, joined by `' or '`) or, when there is none, `No number of blocks of this design allows perfect balance within blocks; a different number of rows would.` |
| 11 | blocks, suggestion | `B > 1` and `T > 16` | `Each respondent answers %g choice tasks; more blocks would shorten the task (%d blocks: %g tasks each).` T, 2 * B, T / 2 |
| 12 | blocks, suggestion | `B > 1` and `T < 4` (and not 11) | `Each respondent answers only %g choice tasks. Fewer blocks would give more choices per respondent, so fewer respondents for the same precision, and more information on preference heterogeneity in panel models.` T |
| 13 | priors, warning | per model: `all(dd_beta0(Mm) == 0)` and (`stat` is `'fixed'` or no Bayesian prior) | `Model %s: all priors are zero. The design is then optimal only if no attribute matters (all alternatives equally likely), and dominated alternatives cannot be detected. Even rough priors with the right signs help.` |
| 14 | priors, info | per model: a Bayesian prior of a coefficient that is not lognormal puts more than 0.10 on the other sign. Normal(a, b): `0.5 * erfc(abs(a) / b / sqrt(2))`; uniform(a, b): `max(0, min(-a, b)) / (b - a)` | `Model %s: the Bayesian priors put more than 10%% probability on the opposite sign for %s. The design then hedges between both directions for these coefficients, at some cost if the sign is in fact known.` items `'%s (%.0f%%)'` joined by `', '` |
| 15 | priors, warning | per model: `eff(p) = abs(b(p)) * (hi(p) - lo(p)) > 6`, `b = dd_beta0(Mm)`, `[lo, hi] = dd_regrange(C, Mm)` | `Model %s: the prior of %s moves utility by more than 6 between the lowest and the highest value of its regressor considered in isolation. Constraints and other terms may offset it. Check the units: is the prior per unit of the attribute as it is coded here (per 1, not per 10 or 100; per zloty, not per thousand)?` items `'%s (prior %.4g x range %.4g to %.4g = %.1f)'` (name, b, lo, hi, eff) joined by `', '` |
| 16 | priors, suggestion | per model: among the coefficients with `b ~= 0` and `hi > lo` (at least one) the largest `eff` is below 0.05 | `Model %s: no prior moves utility by more than %.2g over the whole range of its attribute, so all alternatives are almost equally likely and the design is close to one for zero priors. If the coefficients are expected to be larger, check their units (per unit of the attribute as coded here).` |
| 17 | priors, warning | per model: a coefficient with linear coding, in no term with more than one varying factor, with `b > 0` and `hi > lo`, whose name has a cost-like word | `Model %s: the prior of %s is positive, so a higher cost would make an alternative more attractive (unless an interaction offsets it). A cost coefficient is normally negative: check the pilot estimates and the coding before changing it. If it is a sign error, the dominance check and the design are wrong with it.` items `'%s (%.4g)'` joined by `', '` |
| 18 | parameters, warning | every message of `dd_identify(C)` (section 5) | the message |
| 19 | parameters, info | `~C.constantsIn` and there are constants | `The constants (%s) are estimated but do not count in the criterion (spec.constants = false). The design then pays no attention to how precisely they are estimated; this is Ngene's default, not this toolbox's.` |
| 20 | constraints, info | `feasShare < 0.25` | `The constraints exclude %.0f%% of all possible choice tasks. Exact level balance is then hard to combine with efficiency; spec.frequency with a minimum and a maximum count gives the search room.` 100 * (1 - feasShare) |
| 21 | constraints, warning | `nFeas < 3 * S` | `Only about %s distinct feasible choice tasks exist for a design of %d rows, so the design uses a large part of them and has little to choose from.` big(nFeas), S |

Items 13 to 17 are produced model by model (all five for model 1, then model 2, ...).

Cost-like words of item 17 (`dd_advice.m:187-193`): the name tested is the coefficient's
base name followed by the names of the attributes it multiplies (`dd_regrange`, third
output), lower-cased and cut into runs of letters `[a-z]+` (so `b_cost` gives `b` and
`cost`). The list: `cost costs price prices fee fees tax taxes fare fares rent bill
payment toll koszt koszty cena ceny oplata oplaty podatek czynsz bid`.

### 4.3 Items that need the result, in order (`dd_advice.m:228-363`)

For every model `r = result.models(m)`:

| # | Topic, level | Condition | Text and arguments |
|---|---|---|---|
| 22 | parameters, warning | `~r.identified`; then the other items of this model are skipped | `Model %s is not identified by this design at the prior means.` |
| 23 | parameters, warning | `r.bayes` not empty and `shareNotIdentified > 0` | `Model %s is not identified for %.1f%% of the prior draws.` |
| 24 | parameters, warning | `panelIntegration.integration` is `'prior'` and `tasks > 4` | `Model %s: the panel information was simulated with the same draws for all choice sequences (PanelIntegration = 'prior'). With %d tasks per respondent this overstates the information, so the D-error and the sample sizes are too low unless the number of draws is very large. The default, 'importance', does not have this problem.` |
| 25 | parameters, suggestion | else `integration` is `'importance'` and (`pooled` or `noise > 0.05`) | `Model %s: the simulated panel information is noisy for this design (simulation noise %.0f%% of the information%s). More EvalPanelDraws would make the reported D-error more exact.` name, 100 * max(noise, 0), `'; the noise-corrected estimate was not positive definite'` when `pooled` else `''` |
| 26 | parameters, info | some finite S-estimate among the criterion parameters, and `worst > 5 * med` and `worst > 30` | `Model %s: %s is the weakest parameter. A t-ratio of 1.96 needs about %.0f replications of the design (%.0f respondents%s), against a median of %.0f for the other parameters. A wider range of its attribute, or a larger prior if it was set cautiously, would change this.` name, weakest, worst, worst * nb, each, median of the others |
| 27 | parameters, info | the same, otherwise | `Model %s: a t-ratio of 1.96 for every parameter with a non-zero prior needs about %.0f replications of the design, i.e. %.0f respondents%s (weakest: %s). This holds only if the priors are right.` name, worst, worst * nb, each, weakest |
| 28 | parameters, warning | `panelIntegration.se > 0.01` | `Model %s: the reported panel D-error is simulated; its approximate relative simulation noise at the prior means is %.1f%% (a diagnostic: it leaves out the noise in the weights of the choice sequences and the dependence from shared draws). Differences between designs or seeds of that order say nothing. To rank close designs, evaluate both with the same seeds and more draws (EvalPanelRespondents where choice sequences are simulated, EvalPanelDraws where all of them are listed; panelIntegration.drawsPerSetByBlock shows what was used).` name, 100 * se |

For 26 and 27 (`:250-271`): `sest = r.Sestimate` with the parameters outside the
criterion set to `NaN`; `[worst, iw] = max(sest)`; `med` = median of the finite values;
`nb = max(result.blocks)`; `each = ' answering %g tasks each'` (`result.rows / nb`) when
`nb > 1`, else `''`. For a panel model with `panelUnit = 'design'` and `nb > 1`:
`nb = 1` and `each = ' answering all %d rows'`.

After the models:

| # | Topic, level | Condition | Text and arguments |
|---|---|---|---|
| 29 | constraints, suggestion | see below; `nDom > 0` | `In %d of the %d tasks a designed alternative and %s are identical or one of them is at least as good as the other on every attribute by the signs of the priors (as a rule a programme that only costs more). Whether such tasks belong in the survey is for the researcher to decide: excluding them costs efficiency. spec.dominance = {%s} excludes them (it compares all pairs on the list in both directions; for one direction only use reject). The constant of %s is not part of the comparison.` nDom, rows of the design, the fixed alternatives joined by `' or '`, the list of names each in single quotes joined by `', '`, the fixed alternatives joined by `', '` |
| 30 | priors, suggestion | `mean(result.maxProbability > 0.9) > 0.1` | `In %.0f%% of the tasks one alternative is chosen with probability above 0.9 at the prior means. Such tasks tell little; spec.maxProb = 0.9 excludes them.` |
| 31 | priors, warning | `max(result.meanShare) > 0.7` and more than two alternatives | `%s is predicted to be chosen in %.0f%% of all tasks. If that is not expected in the survey, check its constant's prior; if it is, most choices will carry little information on trade-offs.` |
| 32 | efficiency, info | enumerable, at most 5000 feasible tasks, model 1 is `mnl` with every parameter in the criterion, criterion `d`, model 1 identified; and `eff = bound / DerrorFixed` is finite, positive and at most `1 + 1e-6` | `Model %s at the prior means: no design of %d feasible tasks can have a D-error below %.5g, even without level balance or whole numbers of tasks. This design has %.5g, i.e. at least %.1f%% of the highest possible D-efficiency.` name, S, bound, DerrorFixed, 100 * min(eff, 1) |
| 33 | search, info | `result.search` has `startObjectives` and `method` | `Search method: %s (%s).` method in words, `methodReason` |
| 34 | search, suggestion | `starts >= 3` and fewer than 2 ends within 1 % of the best | `Of the %d %s only one came within 1%% of the best objective (range %.4g to %.4g). More rounds ('Kicks') or starts ('Restarts') may still find a better design.` nEnds, what, best, max(ends) |
| 35 | search, info | `starts >= 3` otherwise | `%d of the %d %s ended within 1%% of the best objective (range %.4g to %.4g), so a longer search is unlikely to change the result much.` near, nEnds, what, best, max(ends) |
| 36 | search, warning | `search.timedOut` | `The time limit stopped the search; the design is the best found until then.` |
| 37 | blocks, warning | `result.blocking.absentAvoidable > 0` | `%d attribute level(s) never appear in some block although the block is large enough and the level occurs often enough.` |

Item 29 (`:280-310`): the fixed alternatives are those without a design column that
have a fixed level of **every** attribute that is designed somewhere (a status quo, not
an opt-out). It is skipped when there is none, when no alternative is designed, or when
`spec.dominance` is a list or false. Otherwise the specification is compiled once more
with `dominance` = all designed alternatives plus the fixed ones (in the order of the
alternatives), `rows` = rows of the design, `balance = 'none'`, no `frequency`, blocks
as in the design; of the resulting dominance pairs only those with a fixed alternative
are kept; `nDom` = number of tasks of the design that `dd_rowok` rejects with code 3
(dominated) or 4 (identical) under these pairs alone. Any error in this block is
swallowed (`try ... catch end`).

Item 32 (`dBound`, `:498-525`): lower bound from the D-optimal approximate design on the
feasible tasks. `I_i` = information of task i for model 1 at `b0`; weights `w = 1/n`;
up to 2000 times: `M = sum w_i I_i`; Cholesky of `(M + M') / 2` (failure: bound `NaN`);
`d_i = trace(inv(M) I_i)`; stop when `max(d) <= P * (1 + 1e-5)`; `w = w .* d / P`,
normalised. Then `ld = log det M + (max(d) - P)` and `bound = exp(-ld / P) / S`.

Items 33 to 35 (`:335-360`): `ends = search.startObjectives`, `what = 'starts'`; when
`startKicks` exists and at least two starts have rounds, `ends` are the objectives of
those starts and `what = 'best starts, which were developed further,'`. `best = min(ends)`,
`near = nnz(ends <= best * 1.01)`, `nEnds = numel(ends)`. Method in words
(`methodName`): `swap` = `exchanges within columns`, `rowexchange` = `row exchange`,
`both` = `row exchange and exchanges within columns`, `exhaustive` =
`all designs evaluated`.

### 4.4 Random numbers and timing

- Only when the tasks cannot be listed (`prod(C.L) > 2e5`): 4000 random tasks from a
  Mersenne Twister stream with seed 4711, column by column. `feasShare` and `nFeas` are
  then estimates, and the texts of items 4, 20, 21 depend on the sample.
- `evaluationRate` uses its own stream (seed 1) only to build tasks for timing. The rate
  itself is measured, so the figures in items 2 and 4 that come from it differ between
  computers and can differ between runs.
- Everything else is deterministic.

---

## 5. `dd_identify`: coefficients that no design can tell apart

`[msg, stop] = dd_identify(C)` or `dd_identify(C, D)` (`private/dd_identify.m:1`).
`msg`: warnings for the advice (item 18). `stop`: the subset that is certain;
`dce_design` raises `dce:search:notIdentified` with these, joined by a space, before it
searches (`dce_design.m:94-97`).

### 5.1 Algorithm

1. Tasks. Without `D`: if `prod(C.L) <= 2e4` all combinations of levels (first column
   fastest), `complete = true`; else 4000 random tasks (stream seed 4711,
   `randi(rs, C.L(k), 4000, 1)` column by column), `complete = false`. Then only the
   rows that pass `dd_rowok`. With `D` given: those rows as they are, `complete = false`.
2. For every model with `C.w(m) ~= 0`:
   - `keep` = coefficients that are not lognormal (`rdist ~= 2`) and, when `exMode` is
     `'known'`, are in the criterion. `P = nnz(keep)`. Skip the model when `P == 0` or
     when `rows * (J - 1) < P`.
   - `X = dd_X(Mm, D)` restricted to `keep`; `Xd` = differences of the regressors of
     alternatives 2..J from alternative 1, one row per task and alternative,
     `(J - 1) n`-by-`P`.
   - Scale every column by its largest absolute value `sc` (1 for a zero column):
     `Xs = Xd ./ sc`.
   - `[~, Sg, V] = svd(Xs, 0)`; null space `N` = columns of `V` whose singular value is
     `<= 1e-9 * max(s(1), realmin)`. No such column: the model is fine.
   - `Bm = rref((N ./ sc')')`: one dependency per row, in the units of the regressors.
3. For every row of `Bm`:
   ```
   c   = row / max(abs(row))
   idx = positions with abs(c) > 1e-7
   zz  = c / min(abs(c(idx)));  zz(abs(c) <= 1e-7) = 0;  z = round(zz)
   certified = complete
               and max(abs(zz - z)) < 1e-6          (whole-number weights)
               and every entry of Xd is a whole number
               and max(abs(Xd)) * sum(abs(z)) < 2^53 / 2
               and Xd * z == 0 exactly
   ```
   Text of the dependency:
   - one coefficient: strict
     `%s has no variation between the alternatives of any feasible choice task (its regressor is the same in all of them), so no design can estimate it`;
     soft `%s has no variation between the alternatives`;
   - several: `c = c / c(idx(1))`; terms in the order of `idx`, joined by spaces: the
     first without a sign when positive, the others with `+` or `-`; a weight that is
     not 1 (to 1e-9) is written `%.4g x ` before the name (`term`, `:104-114`).
     Strict:
     `%s cannot be told apart: the regressors of %s add up to the same value in every alternative of every feasible choice task`
     (the names joined by `', '`, the terms); soft:
     `the regressors of %s add up to (nearly) the same value in every alternative`.
4. Per model:
   - some row certified: one message, added to both `stop` and `msg`:
     `Model %s is not identified by any design: %s. Drop one of these coefficients or change the levels. The usual cause is a constant next to a dummy coded attribute whose base level only that alternative takes, or an effect of a scenario variable that is not interacted with an attribute.`
     (the strict texts joined by `'; '`);
   - some row not certified: one message in `msg` only:
     `Model %s may not be identified: in the %d feasible choice tasks that were checked (%s) %s. If that holds for every task, no design can tell these coefficients apart. Check the coding; the information matrix of the design decides.`
     (number of tasks, `all of them` or `a sample`, the soft texts joined by `'; '`).

Example from the self-test (`dce_selftest.m:1349-1361`): a status-quo constant next to
dummies whose base level only the status quo has gives the term text
`b_q[1] + b_q[2] + asc_sq`.

Only the coefficients are checked, not the spreads; empty outputs do not prove that a
given design identifies the model.

### 5.2 `rref` for the port

numpy has no reduced row echelon form. MATLAB's is Gauss-Jordan elimination with partial
pivoting and the tolerance `max(m, n) * eps * norm(A, inf)`:

```python
def rref(A: np.ndarray, tol: float | None = None) -> np.ndarray:
    A = np.array(A, dtype=float)
    m, n = A.shape
    if tol is None:
        tol = max(m, n) * np.finfo(float).eps * np.linalg.norm(A, np.inf)
    i = j = 0
    while i < m and j < n:
        k = i + int(np.argmax(np.abs(A[i:, j])))
        if abs(A[k, j]) <= tol:
            A[i:, j] = 0.0
            j += 1
            continue
        A[[i, k], j:] = A[[k, i], j:]
        A[i, j:] = A[i, j:] / A[i, j]
        for r in range(m):
            if r != i:
                A[r, j:] = A[r, j:] - A[r, j] * A[i, j:]
        i += 1
        j += 1
    return A
```

`numpy.linalg.svd(Xs, full_matrices=False)` returns `Vh`; the columns of `V` are its
rows. The null-space basis can differ from MATLAB's by sign and rotation; `rref` removes
that difference up to rounding, and the thresholds (1e-7, 1e-6, 1e-9) absorb the rest.

---

## 6. Proposed Python API

### 6.1 Modules and signatures

```python
# dcedesign/ngene.py
def ngene(src: str | os.PathLike, *, Emulate: bool = False) -> dict:
    """Specification as a plain dict (lists for levels, priors, constraints);
    spec['notes'] is the list of notes. MATLAB's second output is spec['notes']."""
# internal, one per MATLAB subfunction, so that each can be tested on its own:
def _split_top(s: str, delim: str) -> list[str]: ...
def _match_paren(s: str, open_: int) -> int: ...
def _parse_model(body: str, alts: list[str], attrs: list[_Attr]) -> tuple[dict, list[str], list[str]]: ...
def _parse_attr(s: str) -> tuple[str, list[float] | None, dict | None, bool]: ...
def _conv_prior(txt: str, par: str) -> tuple[object, object, bool]: ...
def _conv_expr(s: str) -> str: ...
def _conv_comparison(s: str) -> str: ...
def _canon_names(expr: str, alts: list[str], attrs: list[str]) -> str: ...
def _nested_bounds(spec: dict, notes: list[str], name: str, why: str) -> None: ...
def _joint_balance(spec: dict, notes: list[str], given: list[str]) -> None: ...
def _draws_option(spec: dict, notes: list[str], props: list[_Prop], prop: str, opt: str) -> None: ...

# dcedesign/ngd.py
def read_ngd(file: str | os.PathLike, which: int = 1) -> tuple[dict[str, np.ndarray], str, dict[str, np.ndarray]]:
    """(design, script, all). Tables are dicts of columns keyed by the header names
    as written ('alt1.price', 'Block'). which is 1-based."""

# dcedesign/simulate.py
def simulate(spec_or_result: dict | str | os.PathLike, design=None, *,
             Respondents: int | None = None, Replications: int = 300,
             Model: int | str = 1, Truth: dict | str | os.PathLike | None = None,
             Cost: str = '', Seed: int = 1, Data: bool = False, Verbose: int = 1) -> dict:
    """Keys as in 3.8; 'parameters', 'wtp', 'data' are dicts of columns ({} for an
    empty table, None for no data). Model as a number is 1-based."""
def _simulate_choices(Mt, X, blocks, n_per, rng, keep: bool) -> tuple[np.ndarray, list[np.ndarray]]: ...
def _mnl_fit(Xt, cnt, n_task, start) -> tuple[np.ndarray, np.ndarray, bool]: ...
def _probs(Xt, b) -> np.ndarray: ...
def _derivatives(Xt, p, cnt, n_task) -> tuple[np.ndarray, np.ndarray]: ...
def _long_data(C, result, chosen, n_per, groups) -> dict: ...

# dcedesign/advice.py
def advice(C: Compiled, result: dict | None = None) -> list[dict]:
    """dd_advice: [{'topic': ..., 'level': ..., 'text': ...}, ...]"""
def advise(x: dict | str | os.PathLike, *, show: bool | None = None) -> list[dict]:
    """dce_advise. Not in the list of public functions given so far; worth adding."""
def _d_bound(Mm, Dfeas: np.ndarray, S: int) -> float: ...
def _evaluation_rate(C: Compiled) -> float: ...
def _big(x: float) -> str: ...            # and _big10, _duration, _long_duration

# dcedesign/identify.py
def identify(C: Compiled, D: np.ndarray | None = None) -> tuple[list[str], list[str]]:
    """(msg, stop)."""

# dcedesign/_linalg.py
def rref(A: np.ndarray, tol: float | None = None) -> np.ndarray: ...
def rcond(A: np.ndarray) -> float: ...
```

Errors: `DceError('ngene:syntax', ...)`, `'ngene:unsupported'`, `'ngene:format'`,
`'ngd:file'`, `'ngd:format'`, `'ngd:design'`, `'simulate:respondents'`,
`'simulate:replications'`, `'simulate:model'`, `'simulate:cost'`, `'simulate:truth'`,
`'simulate:known'`, with the messages quoted above. For an unknown option of `simulate`
raise `DceError('options:unknown', "Unknown option '%s'.")`.

### 6.2 MATLAB functions without a direct numpy equivalent

| MATLAB | In the port |
|---|---|
| `rref` | the function of 5.2 |
| `rcond(H)` | LAPACK's estimate of the reciprocal condition number in the 1-norm: `lu, piv, info = scipy.linalg.lapack.dgetrf(H)`, then `scipy.linalg.lapack.dgecon(lu, numpy.linalg.norm(H, 1))`. `1 / numpy.linalg.cond(H, 1)` is the exact value, which can differ near the thresholds 1e-13 and 1e-14 |
| `H \ g` | `numpy.linalg.solve` |
| `chol` with a failure flag | `numpy.linalg.cholesky` in a `try`; `log det = 2 * sum(log(diag(L)))` |
| `gammaln`, `erfc`, `lcm` | `scipy.special.gammaln`, `math.erfc`, `math.lcm` |
| `ndgrid` enumeration | `numpy.indices(L).reshape(K, -1, order='F').T`: the first column varies fastest. Keep this order: `dd_dups` flags the later of two equal tasks |
| `accumarray(y, 1, [J 1])` | `numpy.bincount(y, minlength=J)` |
| `pagemtimes` | `numpy.matmul` on stacked arrays, or `numpy.einsum` |
| `repelem`, `repmat` | `numpy.repeat`, `numpy.tile` (mind the order: respondents in turn, tasks within) |
| `std(E, 0, 2)` | `numpy.std(E, axis=1, ddof=1)` |
| `mean` of nothing | `NaN` in MATLAB; numpy warns: handle the empty case first |
| `max` with `NaN` | `numpy.nanmax`, `numpy.nanargmax`, `numpy.fmax` |
| `RandStream('mt19937ar', 'Seed', s)` | `numpy.random.default_rng(s)` by the package convention (different numbers) |
| `str2func` on an expression (`jointBalance`) | the package's constraint evaluator |
| `isvarname` | `^[A-Za-z][A-Za-z0-9_]*$`, at most 63 characters, not a MATLAB keyword; `str.isidentifier()` is not the same |

### 6.3 Text functions that behave differently

- Regular expressions: in MATLAB `.` also matches a line end, `^` and `$` are the start
  and end of the whole text, and `\w`, `\d`, `\s` are ASCII. In Python use `re.DOTALL`
  and `re.ASCII`, `\A` and `\Z` (or `re.fullmatch`), `\b` for `\<` and `\>`. The
  look-behind of `convComparison` (`(?<![<>=~])=(?!=)`) works unchanged. A `;cond` item
  can contain a line end inside `if(...)`.
- `strsplit(s, d)` **merges repeated delimiters** by default: `strsplit('1,,2', ',')`
  gives two parts. It is used for level lists, range parts, set values, `;alts`, `;eff`
  arguments, frequencies, draw counts, and for lines and tabs in `dce_readngd`. Use
  `re.split(',+', s)`; a leading or trailing delimiter still gives an empty part.
  `splitTop` (the toolbox's own) does not merge.
- `str2double`: one number or `NaN`. It accepts `1e3`, `1d3`, `Inf`, `-inf`, `.5`, `5.`,
  surrounding white space, and skips commas between digits (`'0,5'` is 5, `'1,200'` is
  1200: the reason for the comma guards at `dce_ngene.m:209` and `:757`); it rejects
  `'1 2'` and `'1_000'` and returns a complex number for `'2i'`. Write a strict helper
  that returns `nan` for anything that is not one real number, and keep the two comma
  guards.
- `sscanf(s, '%f', 1)` (`;block`): the leading number or nothing.
  `sscanf(s, '%f')` (`.ngd` rows): all numbers separated by white space up to the first
  text that is no number.
- `intersect`, `setdiff`, `unique` sort their result (by character code, capitals
  first) unless `'stable'` is given: the order of names in the "ignored" and
  "unsupported" messages, of alternatives and attributes in `jointBalance`.
- `first:step:last` builds its values from both ends to limit rounding; numpy's
  `arange` accumulates differently. Build `first + k * step` for whole k and let the
  compiler's rounding of levels to short decimals (`dd_compile.m:1243-1256`) do the
  rest; compare with MATLAB to 1e-12, not bit for bit.
- `sprintf('%d', x)` with a value that is not whole prints in `%e` form in MATLAB
  (note 3 with `;rows = 12.5`).

---

## 7. What can be tested exactly, and what only statistically

### 7.1 Exact (equal values, or equal text for messages)

Reference files are made once in MATLAB, for instance
`fprintf(fid, '%s', jsonencode(dce_ngene(script)))`, and compared after parsing, with
one-element lists squeezed and the order of keys ignored.

| What | Reference cases |
|---|---|
| specification from `dce_ngene`, default and `Emulate` | the hotel script `ng` (`dce_selftest.m:598-603`: comment after `?`, dummy coding with the base last, two `;cond` rules, starred alternatives); the composite script `ng2` (`:616-621`: two models, weights, `median`, Bayesian and random priors, frequencies `(8,8,8)` and `(6-10,...)`, `;block = 2, minmax`, `;bdraws`, `;rep`, a set in `;cond`), in both modes and with `M1(mnl,d)` (`:626-627`); the nested attribute `s6` (`:630`); the tied attributes `s7`, `s8` with `Emulate` (`:633-638`: counts 3, 6, 9 and 9, 6, 3 in 18 rows); `;fact` with `;rows = all` and `;orth = seq` (`:794-795`); the range `x[0:1:0.1]` with `;alg = mfederov` (`:914`); `and` / `or` from left to right and a set after a sum (`:919-922`, expected texts given there); random priors in an `mnl` script (`:1059`); two priors for one parameter (`:1064`); the scenario copy `s[s]` (`:1069-1070`); the script of `examples/example_4_ngene.m`; the script of task `t11_ngene_script` in `tests/ai_tasks/tasks.json` |
| errors of `dce_ngene` | `;orth = ood`, `(ecpanel,d)`, an `ec` prior (`:651-654`); a plain `s` next to `s[s]` (`:1072`); a weight with a decimal comma (`:1082`); a prior with a decimal comma passes the translator and fails in the compiler with `dce:spec:priors` (`:1081`) |
| the notes | their texts for the cases above (number and wording) |
| `convExpr` on its own | every expression of `:919-922` and of `ng2` (`'((a.x == 1 | a.x == 2)) & ~(a.cost ~= 10)'`, `:646`) |
| `read_ngd` | a small file written for the test: header with `Design`, `Choice situation`, `alt.attr` columns and `Block`, two designs, decimal commas, the separator line, a script; plus the three error cases. No `.ngd` file is in the repository; `tests/bench_ngene_designs.m` shows how the archive files are used |
| identification messages | `gn` (constant next to dummies, certified: `stop` not empty, term text `b_q[1] + b_q[2] + asc_sq`), `gs` (main effect of a scenario variable: `b_s has no variation between the alternatives`), `gk` (the same taken as known: `stop` empty), `gn` with a given `D` (never certified) (`dce_selftest.m:1349-1375`) |
| advice from the specification | hotel specification with 20 rows (item 6: `multiple of 6`, `18 or 24`), with 18 rows in 9 blocks (items 9 and 12), without priors (item 13) (`:798-818`); `gw` (items 15 and 17: `b_cost (prior 0.3 x range 0 to 40 = 12.0)`, `:1335-1341`); every item's text for a problem whose tasks can be listed, **except** the figures that come from the measured rate (items 2 and 4): compare those two items with the rate and the duration masked |
| advice with a result | fed with a full result dumped from MATLAB (see the notes on the output layer): items 22 to 37 are functions of the result and of `C`; exact when the tasks can be listed |
| parts of `simulate` that use no random number | `nPer` for given N and B; `PredictedSE` for a design and true values (1e-10); `_mnl_fit` on a table of counts exported from MATLAB (estimates and standard errors to 1e-8; the separated sample of `:1425-1432` must fail to converge); `qtile`; the layout of `data` for given choices (`:1411-1415`, `:1453-1458`); every error identifier and message (`:1416-1417`, `:1421-1424`) |

Two further things could be made exact, if wanted. Both rest on a property that is
widely reported but was not verified here: `numpy.random.RandomState(s).random_sample(n)`
returns the same doubles as `rand(RandStream('mt19937ar', 'Seed', s), 1, n)` for a
positive seed (both are the 53-bit output of the Mersenne Twister), and MATLAB's
`randi(L)` is `1 + floor(L * rand)`.

- The random tasks of seed 4711 (advice for large problems, the sample of
  `dd_identify`, `feasibleShare` of `dce_check`) would then be the same tasks, filled
  column by column, and those texts exact.
- A simulation whose generating model is `mnl` uses only `rand`: with that stream the
  simulated choices, and so the whole output of `simulate`, would equal MATLAB's to
  rounding. Mixed logit draws use `randn`, whose algorithm differs.

This would be a test-only stream beside the package's `default_rng`; decision for the
architect.

### 7.2 Statistical only

| What | Criterion (taken from the self-test) |
|---|---|
| `simulate` on the specification `g` (`dce_selftest.m:1319-1328`), design from `dce_design(g, 'Restarts', 2, 'Kicks', 12)`, 600 respondents, 200 replications, `Cost = 'b_cost'` | `converged == 1`; every `EmpiricalSD / PredictedSE` between 0.8 and 1.25; `abs(MeanEstimate - Truth) / (EmpiricalSD / sqrt(200)) < 4`; `abs(Coverage - 0.95) < 0.06`; power of the cost coefficient above 0.99; every WTP median within 10 % of its truth; `costNotNegative == 0`; three WTP rows (`:1401-1408`) |
| `Truth` with `b_acc = 0.6`, 60 replications, `Data` | `Truth(3) == 0.6`; `abs(MeanEstimate(3) - 0.6) < 0.05`; 600 x 8 x 3 data rows; one chosen alternative per respondent and task (`:1409-1415`) |
| panel model with `panelUnit = 'design'`, 20 respondents, 3 replications, `Data` | 20 x 12 x 2 data rows; three block labels kept; every respondent has 12 choices; `Coverage` all `NaN` (`:1453-1458`) |
| advice for problems whose tasks cannot be listed | the same items appear; percentages and task counts within sampling error |
| the `size` item | the rate is a power of ten measured on the machine: test the wording, not the figure |

---

## 8. Surprises

**Ngene translator**

1. **A range is `first:last:step`** (`dce_ngene.m:659-664`), not MATLAB's order:
   `x[0:1:0.1]` is 0, 0.1, ..., 1.
2. **With `Emulate`, the note of `nestedBounds` stays although `jointBalance` replaces
   its bounds** (`dce_ngene.m:414`, `479-481`, `891-897`): `given` is taken before the
   `;cond` loop (`:388-391`), so a frequency that `nestedBounds` creates is overwritten.
   The notes then say "may vary between 3 and 9" and "occur 9, 6, 3 times" for the same
   attribute. The port should drop the first note when the second is written; that is a
   change of the list of notes, to be agreed.
3. **`jointBalance` reads every reject expression**, also those from `;reject`, although
   it runs only when a `;cond` exists (`:479`, `:837-847`). A `;reject` rule on two
   attributes of one alternative changes the level counts in the same way.
4. **`nestedBounds` needs `spec.rows`** (`:931`). A full factorial with `;rows = all` and
   a nesting `;cond` stops with MATLAB's "reference to non-existent field", not with a
   `dce:` error. The port should skip the bounds when there is no `rows`.
5. **`;rows` is required also with `;fact`** (`:147-150`).
6. **Only the first `;rows`, `;block`, `;eff`, `;alg`, `;orth`, `;rep`, `;start`,
   `;bdraws`, `;rdraws` is read**; a second one is ignored without a note.
7. **The `;alts` lists of several models are compared with regard to case**
   (`:139`, `sort` and `isequal`), everything else is not.
8. **The comment in the code says "fewer than 1000 simulated respondents" but the floor
   is 8000** (`:476-477`); `SPEC.md` says 8000.
9. **The search draws are clipped to 128..256** whatever `;bdraws` and `;rdraws` say
   (`:949`); a value that is not `type(n)` is dropped without a note (`:942-945`).
10. **`max(8000, str2double(value))` relies on `max` ignoring `NaN`** (`:477`); in
    Python `max(8000, nan)` and `max(nan, 8000)` differ.
11. **A weight such as `1e+2*M(...)` would be cut at the `+`** (`:195`), and
    `0,5*m(...)` is refused only because of the explicit comma test (`:209`).
12. **A parameter that first appears without a coding suffix and later with one** keeps
    the suffix only in the later utility (`:562-565`); the compiler then reports "two
    codings". Ngene's rule (coding where the parameter appears first) is followed only
    in the other direction.
13. **A constant without a prior gets `priors.<par> = 0`** (`:585-587`), other
    parameters without a prior get no entry. The compiler's note on zero priors
    therefore lists only the others.
14. **Only the first frequency list of an attribute is kept** (`:616-618`), and it is
    stored for the attribute as a whole, not for the alternative where it was written.
15. **`base` is the last level of the first list with several levels** (`:299`, `:309`),
    also when another alternative lists the levels in another order.
16. **An attribute whose lists all have one level** takes the first value as its global
    level and puts every different value under `fixed` (`:288-297`).
17. **Two `U(a) = ...` for the same alternative**: the second replaces the utility text,
    while its attributes and priors are added to the tables (`:627`).
18. **`^design\s*` has no word boundary** (`:69`): a script that starts with `designs`
    loses the first six letters. Harmless in practice.
19. **Depth counting does not tell `(` from `[`** (`splitTop`), and unbalanced brackets
    are not reported; they surface as a later syntax error.
20. **`rand` is in the list of known properties** and only means "full factorial"
    together with `;fact` (`:106-107`, `:152`). The variable `folder` is used only for
    `;start`. The label of an `;alts(M)` property is read and never used.
21. **`mirror = false` with `Emulate`** (`:445`) has no effect: with
    `dominance = false` no mirror images are detected anyway (`SPEC.md`, field `mirror`).

**.ngd reader**

22. **The file is text**: a tab-separated header, numbers, a line of `|`, the script.
    `strsplit` drops empty lines, so the script loses its blank lines (harmless).
23. **`which` is not checked from below**, and equal header names fail inside
    `array2table` with MATLAB's own error.

**Simulator**

24. **The convergence test uses the full Newton step and the coefficients before the
    update** (`dce_simulate.m:390`), also when the step was halved. Copy it as it is;
    the comment at `:389` explains why (separation).
25. **The fit starts at the true values** (`:195`, `:366`) and is refused when a
    coefficient leaves `1e3 * (1 + |truth|)` (`:394`). The simulation therefore measures
    the estimator around the truth, not the search for it.
26. **`PredictedSE` is for N respondents** (it uses `nTask`, `:203-208`), while
    `models.se` in the result is for one replication of the design.
27. **`Cost` is checked on the structure of the design's model but on the sign of the
    true value** (`:169-175`).
28. **`Model` by name is exact with regard to case** (`:280`).
29. **The default N looks at the sample sizes of all models**, not only of the one that
    is simulated (`:128-130`).
30. **`dce_simulate(result, x, ...)`**: a second positional argument after a result is
    taken as the first option name (`:62-64`). **`spec` and `design` assigned at
    `:65-66` are not used afterwards.**
31. **Unknown options raise MATLAB's `inputParser` error**, the only place in this area
    without a `dce:` identifier (also in `dce_ngene` and `dce_export`).
32. **`Seed` is not validated.**
33. **Two thresholds for a singular matrix**: 1e-13 inside the fit, 1e-14 for the
    predicted standard errors (`:206`, `:373`, `:397`).

**Advice**

34. **The evaluation rate is measured with `tic` and `toc`** (`dd_advice.m:457-462`), so
    the `size` item is not reproducible to the digit, in MATLAB either. A port can
    measure its own rate in the same way (honest for its own speed) or use a constant;
    tests must mask the figure.
35. **`dd_options(C.spec)` sees only `spec.search`** (`:52`): `ExhaustiveMax` or
    `BayesDraws` given as arguments of `dce_design` do not reach the advice.
36. **Three places draw 4000 random tasks with seed 4711** (`dd_advice.m:25`, `:42-46`,
    `dd_identify.m:36-40`, `dce_check.m:134-139`) with **different limits for listing
    all tasks**: 2e5 in the advice, 2e4 in the identification check, never in
    `dce_check` (its `feasibleShare` is always a sample).
37. **The check against a status quo swallows every error** (`:285`, `:308-309`).
38. **A constant with a cost-like name** (`asc_fee`, `asc_bid`) and a positive prior
    raises the sign warning: a constant counts as linear with a range of 0 to 1
    (`:190-195`, `dd_regrange`).
39. **The list of cost-like words includes Polish words and `bid`**, and the name is cut
    at every character that is not a letter, digits included (`:187-192`).
40. **Item 26 with a single criterion parameter** prints `NaN` for the median of the
    others (`:262`).
41. **The efficiency bound is given only for model 1**, a multinomial logit, D-error,
    every parameter in the criterion, at most 5000 feasible tasks (`:324`).
42. **`ternary(c, a, b)` evaluates both texts** before choosing; in Python use
    conditional expressions so that a `sprintf` on an empty list is not evaluated.

**Identification check**

43. **A dependency is certified only when every regressor difference is a whole
    number** (`dd_identify.m:76-77`). Dummy and effects coding and whole-number levels
    qualify; decimal levels give a warning at most, never a stop.
44. **With a given `D` the message says "a sample"**, whatever `D` is (`:99`).
45. **A row of `rref` that is all zero** (possible only through its tolerance) would
    make `c` `NaN` and `min` of nothing fail (`:71-73`). Guard it in the port.
46. **Lognormal coefficients are left out** (`:47`), and so are models with weight 0.

**Could not be worked out from the source**

- The exact layout that Ngene itself writes into an `.ngd` file beyond what the reader
  needs (encoding, whether further sections exist): no such file is in the repository.
- Whether MATLAB's `randi` and `rand` match numpy's legacy generator as assumed in 7.1.
- How MATLAB's `sprintf('%.0f', x)` rounds exact halves (it decides one digit in a few
  percentages of the advice).
