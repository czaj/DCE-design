# Design specification

A specification is a MATLAB struct or a JSON file with the same fields. `dce_check(spec)` validates it and prints how it is read (`dce_cli(file, '', 'Check', true)` gives the same as JSON); `dce_design(spec)` searches for the design; `dce_evaluate(spec, design)` evaluates an existing one. An Ngene script can be used instead (see [Ngene scripts](#ngene-scripts)).

Unknown fields are errors, so a typo cannot be ignored silently. The checker also validates field types. Use JSON numbers for numeric levels and booleans for flags. Inspect the decoded specification before searching.

## Minimal example

```matlab
spec.name         = 'water_main';
spec.alternatives = {'sq', 'a', 'b'};
spec.rows         = 24;
spec.blocks       = 3;

spec.attributes.quality = [0 1 2];           % level values, in any order
spec.attributes.access  = [0 1];
spec.attributes.cost    = [0 20 40 80 120];

spec.altLevels.a.cost = [20 40 80 120];      % the programmes never cost 0
spec.altLevels.b.cost = [20 40 80 120];
spec.fixed.sq = struct('quality', 0, 'access', 0, 'cost', 0);   % status quo

u = 'b_q.dummy*quality + b_acc*access + b_cost*cost';
spec.model.type       = 'mnl';
spec.model.utility.sq = ['asc_sq + ' u];
spec.model.utility.a  = u;
spec.model.utility.b  = u;
spec.model.priors.asc_sq = 'N(0.2, 0.25)';
spec.model.priors.b_q    = {'N(0.35, 0.15)', 'N(0.60, 0.15)'};   % levels 1 and 2; base 0
spec.model.priors.b_acc  = 0.3;
spec.model.priors.b_cost = 'N(-0.012, 0.004)';

spec.reject = {'a.quality == 0 & a.access == 0', 'b.quality == 0 & b.access == 0'};
```

The same as JSON:

```json
{
  "name": "water_main",
  "alternatives": ["sq", "a", "b"],
  "rows": 24,
  "blocks": 3,
  "attributes": {"quality": [0, 1, 2], "access": [0, 1], "cost": [0, 20, 40, 80, 120]},
  "altLevels": {"a": {"cost": [20, 40, 80, 120]}, "b": {"cost": [20, 40, 80, 120]}},
  "fixed": {"sq": {"quality": 0, "access": 0, "cost": 0}},
  "model": {
    "type": "mnl",
    "utility": {
      "sq": "asc_sq + b_q.dummy*quality + b_acc*access + b_cost*cost",
      "a": "b_q.dummy*quality + b_acc*access + b_cost*cost",
      "b": "b_q.dummy*quality + b_acc*access + b_cost*cost"
    },
    "priors": {"asc_sq": "N(0.2, 0.25)", "b_q": ["N(0.35, 0.15)", "N(0.60, 0.15)"], "b_acc": 0.3, "b_cost": "N(-0.012, 0.004)"}
  },
  "reject": ["a.quality == 0 & a.access == 0", "b.quality == 0 & b.access == 0"]
}
```

## Fields

| Field | Required | Meaning |
|---|---|---|
| `name` | no | Used in reports and file names. |
| `type` | no | `'efficient'` (default), `'full'` (all feasible choice tasks; with `rows`, a random fraction of that size), `'orthogonal'` or `'orthogonal-sequential'`. See [Other design types](#other-design-types). |
| `alternatives` | yes | Names of the alternatives (valid identifiers). |
| `rows` | yes | Number of choice tasks in the design. Not needed for `type = 'full'`; a lower bound for orthogonal designs. |
| `blocks` | no | Number of blocks; each respondent answers one. Default 1. |
| `attributes` | yes | `name -> vector of levels` (numbers). An attribute with one level is a constant. A level of a range such as `0.1:0.1:0.5` is read as the decimal it stands for (0.3, not 0.30000000000000004), so that constraints on it hold. |
| `altLevels` | no | `alternative -> attribute -> levels`, when an alternative uses other levels than `attributes`. For a dummy or effects coded attribute they must be among the levels in `attributes` (the coefficients belong to those). An attribute with one level in `attributes` varies in the alternatives that `altLevels` gives levels of their own. |
| `fixed` | no | `alternative -> attribute -> value`: the attribute is constant in that alternative (status quo, opt-out). |
| `scenario` | no | Attributes that describe the choice context: one design column shared by all alternatives. |
| `base` | no | `attribute -> level`: base level for dummy and effects coding. Default: the **first** level listed. |
| `labels` | no | `attribute -> list of labels`, one per level; used in the exported labelled sheet. |
| `model` / `models` | yes | One model, or a list of models to average over (see below). |
| `weights` | no | One weight per model. Default 1 each. |
| `criterion` | no | `'d'` (D-error, default) or `'a'` (A-error). |
| `constants` | no | `true` (default): constants (parameters that multiply no attribute, such as a status-quo constant) are part of the criterion. `false`: they stay in the model but are left out of the criterion. |
| `exclude` | no | Other parameters left out of the criterion (they are still in the model). |
| `excludeMode` | no | `'nuisance'` (default): excluded parameters are estimated, the criterion uses the covariance block of the others. `'known'`: they are treated as known, so they have no standard error, and the standard errors and sample sizes of the others are smaller than when they are estimated. |
| `reject` | no | Expressions; a task is infeasible if any is true. |
| `require` | no | Expressions; a task is infeasible unless all are true. |
| `dominance` | no | `'auto'` (default), `true`, `false`, or a list of alternatives, which may include a status quo. See [Dominance](#dominance-identical-alternatives-repeated-tasks). |
| `maxProb` | no | Reject tasks in which one alternative's choice probability exceeds this. The probability is that of the first model, computed as a multinomial logit at the prior means of its coefficients. For a mixed logit this is as a rule more extreme than the reported `maxProbability`, which averages over the random coefficients; the wider the spreads, the larger the difference. |
| `balance` | no | `'strict'` (default): every level of a column appears equally often (as equally as the number of rows allows). `'none'`: no restriction. |
| `frequency` | no | `attribute -> struct` with `exact`, or `min` and/or `max` (one number, or one per level): overrides `balance` for that attribute. A struct under the name of an alternative, `"price": {"altB": {"exact": [4, 6, 8]}}`, holds for that alternative only. |
| `unique` | no | `true` (default): no choice task may be repeated. |
| `mirror` | no | `true` (default): a task that equals another after exchanging two interchangeable alternatives counts as a repeat. The interchangeable pairs are those that the dominance check compares and that have the same levels, designed and fixed, so with `dominance = false` no mirror images are detected; with three or more such alternatives only exchanges of two of them are detected, not rotations. |
| `panelUnit` | no | `'block'` (default): in panel models a respondent answers one block. `'design'`: every row (Ngene's convention). |
| `start` | no | Starting design: a table, a matrix of level values, a result struct, or a `.csv` / `.xlsx` / `.ngd` file. |
| `search` | no | Options of `dce_design` (see README), e.g. `{"Seed": 3, "Restarts": 8}`. |
| `notes` | no | Free text carried into the result. |

## Models

```matlab
spec.model.name    = 'MNL';          % optional
spec.model.type    = 'mnl';          % 'mnl', 'rp' (cross-sectional mixed logit), 'rppanel' (panel mixed logit)
spec.model.utility = struct(...);    % alternative -> utility string
spec.model.priors  = struct(...);    % parameter -> prior
spec.model.random  = struct(...);    % parameter -> distribution (rp, rppanel)
spec.model.stat    = 'mean';         % how Bayesian prior draws are summarised: 'mean' (default), 'median', 'fixed'
```

### Utility strings

A utility is a sum of terms `parameter[.coding] * attribute * attribute ...`.

- A parameter with no attribute is a constant: `asc_sq`.
- The same parameter name in several alternatives makes it generic; different names make it alternative-specific.
- `.dummy` or `.effects` after the parameter codes the **first** attribute of the term: one coefficient per non-base level, named `par[level]`. Write the suffix wherever the parameter appears.
- More than one attribute is an interaction: `b_x*price*purpose`. With `.dummy`, the first attribute is coded and the others multiply it.
- A quadratic term is `b_q2*price*price`.
- Negative effects are written as negative priors; there is no minus sign in a utility string.
- An alternative with no utility (omitted or `''`) has utility zero.
- A prior may be written inline, `b_cost[-0.02]*cost` or `b_q.dummy[0.3|0.6]*quality`, instead of in `priors`.

### Priors

| Form | Meaning |
|---|---|
| `0.3` | fixed prior |
| `'N(0.3, 0.1)'` or `'normal(0.3, 0.1)'` | Bayesian prior, normal with mean 0.3 and standard deviation 0.1 |
| `'U(0.1, 0.5)'` or `'uniform(0.1, 0.5)'` | Bayesian prior, uniform |
| `[0.3 0.6]`, `{'N(0.3,0.1)', 0.6}`, `'0.3|0.6'` | one entry per non-base level of a dummy or effects coded attribute, **in the order of the levels as listed** |

A parameter without a prior gets 0, and the result says so. A design optimised with zero priors treats the attribute as irrelevant to choice; a dominance check cannot rank its levels. (Not so for a lognormal random coefficient: its prior is the mean of the underlying normal, and 0 stands for a coefficient of ± 1.)

`dce_check` prints the table coefficient / level / base / prior and, below it, one sentence per coefficient (the field `reading` of its output): what the coefficient multiplies, against which base level, its prior and by how much the prior moves utility between the lowest and the highest value of the attribute. Read it once for every new specification: a prior attached to the wrong level or given in the wrong unit is the most common error in design work. A prior that moves utility by more than 6 over the range of its attribute and a positive prior of a coefficient with a cost-like name (cost, price, fee, tax, ...) are warnings. A prior is per unit of the attribute as its levels are written in the specification.

### Random coefficients (`rp`, `rppanel`)

`random` lists the random coefficients; the others stay fixed.

| Form | Coefficient |
|---|---|
| `'normal(0.4)'` | mean (from `priors`) + 0.4 × standard normal |
| `'lognormal(0.5)'`, `'-lognormal(0.5)'` | ± exp(m + 0.5 × standard normal), where the prior m is the mean of the underlying normal |
| `'uniform(0.3)'` | mean ± 0.3, uniform |
| `'triangular(0.3)'` | mean ± 0.3, symmetric triangular |
| `'normal(U(0.2, 0.6))'` | Bayesian prior on the spread. Keep it above zero: a draw at or below zero is a model without heterogeneity, in which the spread is not identified, and one such draw makes the mean D-error infinite. `N(0.5, 0.25)` puts 2% there; `U(0, 1)` is fine |
| `'fixed'` | not random (useful for single levels of a coded attribute) |

The model's parameters are the means and the spreads; the D-error covers both. Where one value of a coefficient is needed (the ranking of levels in the dominance check, `maxProb`, the search for a panel model with `PanelSurrogate = 'mnl'`, the information used in blocking), a lognormal coefficient enters with its value at the prior mean m, ± exp(m), which is its median. (Its mean, ± exp(m + s²/2), is not used: with a wide spread it lies far in the tail.)

**Panel mixed logit and blocks.** In an `rppanel` model the choices of one respondent share that respondent's coefficients, so the information depends on which tasks one person answers. With `blocks > 1` a respondent answers one block, and the information of the design is the sum over blocks of the information of one respondent per block (`panelUnit = 'block'`, the default). The information of a block is a sum over all possible choice sequences when their number is at most `PanelExactMax`, otherwise an average over simulated respondents (`PanelRespondents` in the search, `EvalPanelRespondents` for the reported values). The integral over the random coefficients is computed for each sequence by importance sampling around the mode of that sequence (`PanelDraws`, `EvalPanelDraws` draws per sequence). `PanelIntegration = 'prior'` uses the same `EvalRandomDraws` draws for all sequences instead; the documented long-panel test cases gave lower D-errors with small samples of shared draws. `dce_design` searches on a Laplace approximation of this information (`PanelSurrogate = 'laplace'`), which can be updated task by task and has no simulation noise. In stage 1 every block is approximated by the average block. The best designs (`Candidates`) are then blocked, improved by exchanges within blocks, every block with its own tasks, and compared on the approximation with eight times as many coefficient draws. The reported values come from the panel model itself, on simulated respondents that played no part in the search. With `PanelSurrogate = 'mnl'` (multinomial logit at the prior means) or `'rp'`, and whenever `PanelPolish` is above 0, a further stage uses the simulated panel criterion at the prior means: an exchange found on `PanelRespondents` respondents is confirmed on up to four times as many others before it is applied, and the stage's design is kept only if it is also better on a validation sample.

### Several models

```matlab
m1 = struct('name', 'MNL', 'type', 'mnl',     'utility', U, 'priors', P1);
m2 = struct('name', 'MXL', 'type', 'rppanel', 'utility', U, 'priors', P2, 'random', R2);
spec.models  = {m1, m2};
spec.weights = [1 1];
```

For multiple active models, the default search divides each criterion by the corresponding single-model reference. Stage 1 uses surrogate references. Candidate selection, the panel stages and validation use the same per-model scales stored in `search.evaluationReference`. To compare an existing design, apply those same scales to its evaluated model criteria: `sum(w(active).*criterion(active)./scale(active))`. With `Normalize=false`, each scale is one.

## Constraints

Expressions use MATLAB operators (`& | ~ == ~= < <= > >= + - * /`) and refer to attributes as `alternative.attribute` (scenario variables by name alone). Fixed levels can be referred to in the same way. Every operator works task by task, also `*` and `/` between two attributes (`a.cost / a.size > 20`; `.*` and `./` mean the same). Two comparisons in a row (`20 <= a.cost <= 40`) are an error; write `20 <= a.cost & a.cost <= 40`.

```matlab
spec.reject  = {'a.cost > 0 & a.quality == 0 & a.access == 0', ...     % a costly programme must improve something
                'a.quality >= b.quality & a.access >= b.access & a.cost <= b.cost'};
spec.require = {'abs(a.cost - b.cost) <= 80'};
```

Sums and differences of decimal levels carry rounding errors: `0.4 - 0.3` is slightly more than `0.1`, so `abs(a.fee - b.fee) > 0.1` is also true for the pair 0.3 and 0.4. Leave room for that (`> 0.15`), or use whole numbers as levels.

Constraints and level frequencies are both hard. If they cannot be met together, `dce_design` stops with an error that says which rule excludes how many tasks, and how many distinct feasible tasks exist. Under tight constraints a random start may fail to find a design that meets them; such starts are left out and counted in the notes. It is an error only if none of the first third of the starts (at least four) succeeds. A valid starting design (`start`) is always used.

`dce_evaluate` checks observed counts against the supplied frequency rules, even if an existing design violates them. For a blocked panel, pass the actual block column or `Blocks` vector.

### Dominance, identical alternatives, repeated tasks

With `dominance = 'auto'`, alternatives with the same utility structure and the same attributes are compared: a task is excluded if one of them is at least as good on every attribute and better on one, or if two are identical. An attribute that is fixed (in `fixed`, or by having one level) counts like the others: two alternatives with different fixed levels are never identical, and one is dominated only if it is no better on that attribute either. With a list of alternatives (labelled ones, say), an attribute may also vary in one and be fixed in the other, or be there in only one of the two. An attribute that an alternative does not have adds nothing to its utility: it counts as the level 0, or the base level with dummy coding. So a bus that is slower and dearer than the car is dominated whatever its waiting time (negative prior), while the car is not dominated by a faster and cheaper bus that has one. Alternatives without any attribute that varies in the design, such as a status quo with fixed levels, are not compared with the others unless they are named in a list: `"dominance": ["a", "b", "sq"]` also excludes a task in which a programme is no better than the status quo on any attribute and worse on one (as a rule it only costs more). The status quo is compared at its `fixed` levels, also where its utility function holds a constant only; such a level is valued with the coefficients of the other alternative. The constant of the status quo is not part of that comparison. The list is symmetric and excludes identical profiles too. It can remove a programme that dominates the status quo. To impose only a one-way rule, use `reject`. With default dominance, advice counts tasks in either direction and identical profiles against a fully specified fixed alternative. The ranking of levels comes from the prior means of the first model (main effects only). An attribute with zero priors cannot be ranked; tasks that differ on it are never treated as dominated. To state only a direction, use a small prior with the right sign.

## Search methods

`dce_design` chooses the method from the level-frequency rules (`Method = 'auto'`), and `result.search.method` with `methodReason` says what it chose.

| Method | Moves | Used by `'auto'` when |
|---|---|---|
| `'swap'` | Two tasks exchange their levels in one column; where frequency bounds leave room, one task changes a level. | Every level frequency is fixed exactly (strict balance with a number of rows that divides evenly, or `frequency.exact`). Nothing else can change such a design without breaking the frequencies. |
| `'both'` | The moves of `'swap'`, in turn with row exchange: a whole task is replaced by the best task from the feasible candidates (a modified Fedorov exchange). | Some level frequency has room (`balance = 'none'`, `frequency` with `min`/`max`, or a number of rows that does not divide evenly). Row exchange changes several attributes of a task at once, which matters when constraints tie attributes together. |
| `'rowexchange'` | Row exchange only. | Never chosen automatically. |
| `'exhaustive'` | Every set of `rows` feasible tasks that keeps the level frequencies is evaluated (distinct tasks, unless `unique = false`). | Never chosen automatically; `dce_advise` says when a problem is small enough (at most `ExhaustiveMax` designs, 2 million by default). Exhaustiveness applies to the enumerated stage-1 criterion and its search draws. A panel surrogate or a fresh evaluation sample can give a different ranking. |

Constraints (`reject`, `require`, dominance, no repeated tasks) are respected by every method: a move that would break one is not considered. The candidates for row exchange are all feasible tasks when there are at most `CandidateMax` (3000), otherwise a random sample of that size.

With Bayesian priors, moves are first ranked on a few prior draws and the best are confirmed on all draws. Panel mixed logit models are searched in two stages (see [Models](#models)).

## Other design types

```matlab
spec.type = 'full';                    r = dce_design(spec);      % or dce_full(spec)
spec.type = 'orthogonal';              r = dce_design(spec);      % or dce_orthogonal(spec)
spec.type = 'orthogonal-sequential';   r = dce_design(spec);      % or dce_orthogonal(spec, 'Type', 'sequential')
```

**Full factorial.** All combinations of the levels of all design columns, without the tasks that break the constraints and without repeats of a task with interchangeable alternatives exchanged. `rows` (or `dce_full(spec, 'Rows', n)`) draws a random fraction. `dce_full(spec, 'Constraints', false)` returns the raw full factorial.

**Orthogonal.** The design columns form an orthogonal array of strength 2: every level equally often, every pair of levels of two columns equally often, so all columns are uncorrelated. Priors are not used. *Simultaneous* puts all columns of all alternatives in one array; *sequential* builds an array for one alternative and gives the others the same array in another row order (orthogonal within alternatives only, with far fewer rows). An array needs a number of rows that is a multiple of Li·Lj for every pair of columns; `rows` is raised to the first such number for which an array is found, and the result says so. With `blocks`, the block is tried as one more column of the array, which balances every block perfectly. Orthogonal designs cannot respect constraints on tasks in general; `result.checks` lists the tasks that break them.

All three types return the same result structure as an efficient design, evaluated under the priors of the specification, so their D-errors can be compared directly.

## Results

`dce_design` and `dce_evaluate` return one struct; the main fields:

| Field | Content |
|---|---|
| `design` | table: `Task`, `Block`, one variable per design column (`alt_attribute`), level values, sorted by block (`dce_evaluate` keeps the rows in the order given and numbers the blocks 1 to B in the order of their labels) |
| `columns`, `levels`, `blocks` | column names, level indices, block of each row |
| `objective` | weighted sum of the raw model criteria, for both generation and evaluation |
| `search.evaluatedScore`, `search.evaluationReference` | search score on reporting draws and its per-model scales (efficient designs) |
| `models(m)` | `Derror`, `Aerror` (over the prior draws), `DerrorFixed` (at the prior means), `bayes` (mean, median, quantiles, share of draws not identified), `parameters`, `prior`, `information`, `avc`, `se`, `tRatio`, `Sestimate` (all for one replication of the design), `method`; for a panel model `panelIntegration`, whose `se` is a relative noise diagnostic at the prior means. It can miss error from sequence weights and shared draws. `drawsPerSetByBlock` gives the actual draw count per draw set and block under importance sampling |
| `probabilities`, `meanShare`, `utilityBalance` | predicted choice shares at the prior means of model 1 |
| `levelCounts`, `correlations` | per design column |
| `checks` | `constraintsOK`, `violations` (task, rule), `duplicateTasks`, `frequenciesOK`, `identified` |
| `sampleSize` | per model: `replications` of the design for a t-ratio of 1.96 on every parameter of the criterion with a non-zero prior, `respondents` (replications times blocks; not multiplied for a panel model with `panelUnit = 'design'`), `tasksPerRespondent` and the `weakest` parameter. It holds only if the priors are right; `dce_simulate` checks it by simulation |
| `blocking` | block balance Psi, absent levels, extremes, leave-one-block-out D-error |
| `search` | options, the method used and why, starts, time, objective of every start, candidates considered, `schedule` (how the rounds were shared: batches, rounds, and `agreed`, true when two chains ended at the same objective); for full and orthogonal designs how the design was constructed |
| `advice` | remarks on the specification and the design, each with a topic, a level (`info`, `suggestion`, `warning`) and a text (see `dce_advise`) |
| `notes` | assumptions and warnings |
| `spec`, `specHash`, `seed`, `toolbox` | design specification and provenance; retain any starting file, command-line overrides and the draw method |

Conventions: the D-error is `det(Omega)^(1/K)` where `Omega` is the covariance matrix for **one respondent who answers every row** (or, with blocks, one respondent per block) and `K` the number of parameters in the criterion. With Bayesian priors it is the mean (or median) of the D-errors over the prior draws. S-estimates count replications of the whole design; multiply by the number of blocks to get respondents. The exception is a panel model with `panelUnit = 'design'`: one replication is then one respondent who answers every row, so the S-estimates count such respondents. They say nothing about respondents who answer one block each, because panel information does not add up over tasks; evaluate the design with `panelUnit = 'block'` for that.

## Ngene scripts

`dce_ngene(script)` translates an Ngene script; `dce_design('file.ngs')` and `dce_evaluate('file.ngs', design)` do so implicitly. Names are matched without regard to case, as in Ngene.

Taken over as written:

| Ngene | Here |
|---|---|
| base level = last level listed | `base` set to that level |
| `*` after an alternative | `dominance` lists those alternatives |
| `;cond: if(a, b)` | `reject: (a) & ~(b)` |
| `;reject`, `;require` | `reject`, `require` |
| `x[1,2,3](4,4,4)`, `(2-6,2-6)` | `frequency` |
| `x[x]` in every later utility that uses `x` | `scenario` (an alternative that uses `x` without the copy is an error: Ngene would let it vary there on its own) |
| an attribute with one level, e.g. `cost_sq[0]` | a constant |
| `;start = file` | `start` |

Where Ngene's conventions differ from the toolbox, the translation uses the toolbox's and writes a note for each case. `dce_ngene(script, 'Emulate', true)` keeps Ngene's instead, which is how a value reported by Ngene is reproduced.

| | Ngene | Default translation | `'Emulate', true` |
|---|---|---|---|
| Constants | left out of the efficiency measure unless `;con` | part of the criterion | `constants = false` |
| Bayesian priors | used at their means unless `;eff` says `mean` or `median`; a script with `(n,…)` priors and `;eff = (mnl,d)` is therefore not optimised over the prior distribution | D-error averaged over the prior distribution | `stat = 'fixed'` |
| Panel mixed logit | a respondent answers every row | a respondent answers one block | `panelUnit = 'design'` |
| Several models | the weights of `;eff` multiply raw D-errors | single-model reference scales, equal weights | raw weights, `Normalize = false` |

In both modes:

- The prior of a parameter is the one given where the parameter appears first, as in Ngene. A different prior in a later utility function is not used, and a note names both.
- `and` and `or` in a constraint are evaluated from left to right, as in Ngene ("compound comparisons are evaluated strictly from left to right"): `A or B and C` means `(A | B) & C`. In a constraint of this toolbox `&` binds tighter than `|`, as in MATLAB; the translation adds the parentheses.
- An attribute that a `;cond` restricts to some of its levels (`if(a.x = 1, a.z = [0,1])`) cannot stay exactly balanced. By default its level counts may vary between half and one and a half times the balanced count. With `'Emulate', true` the attributes that such rules tie together get, in the alternatives that the rules name, the level counts that follow when the allowed combinations of their levels occur equally often. This is how Ngene balances them: of 114 archived Ngene designs with such rules, 62 have exactly these counts and another 19 differ by one task.With three levels each, `if(a.x = 1, a.z = 1)` and `if(a.x = 2, a.z < 3)`, the levels of `x` occur 3, 6 and 9 times in 18 rows and those of `z` 9, 6 and 3 times.
- The numbers of draws in `;bdraws` and `;rdraws` set the search draws, between 128 and 256; the reported values always use the toolbox's evaluation draws. `;rep` sets the simulated respondents for the reported values of panel models, at least 8000.
- The search settings of `;alg` are not used, except a `stop = total(...)` time limit.

- `;fact` gives `type = 'full'` (with `;rows = n`, a random fraction), `;orth = sim` gives `type = 'orthogonal'`, `;orth = seq` gives `type = 'orthogonal-sequential'`.

Unsupported features (error components, `;fisher`, `;orth = ood`, pivot and covariate modifiers, continuous levels, sign-only priors) raise an error that names them. So does an attribute that is used but never given levels. Five archived files contained a misspelt attribute name in this position.
