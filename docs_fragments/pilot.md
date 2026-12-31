# Update of a design after a pilot (branch f/pilot)

Text for the documentation files, ready to paste. Nothing here changes a result of an existing specification.

## CHANGELOG

Under "New":

- **Correlated Bayesian priors: `model.priorCovariance`.** A model may hold the covariance matrix of some of its
  parameters, `"priorCovariance": {"names": ["b_q[1]", "b_q[2]", "b_cost"], "matrix": [[...], ...]}`. These parameters
  then have a multivariate normal prior around their entries in `priors` (a spread `sd(name)` around its entry in
  `random`). The draws are the quasi-random normal points that independent priors use, multiplied by the Cholesky
  factor of the matrix, so a diagonal matrix gives the draws and the D-error of independent `N(mean, sd)` priors bit
  for bit. The matrix must be symmetric and positive semidefinite; one that is indefinite by a rounding error (smallest
  eigenvalue of its correlation matrix between -1e-6 and 0) is replaced by the nearest valid one with the same
  variances, and a note says so. `dce_check` shows the standard deviations in the table of coefficients and the
  correlations in `models{m}.priorCorrelation`. A specification without the field gives exactly the draws and results
  of 0.5.0.
- **`dce_update(spec, estimates, oldDesign)`: update of a design after a pilot.** The estimates of the pilot (a struct,
  a `.json`, `.csv` or `.xlsx` file, a table, or a result of the estimation package DCE) become the priors of the
  specification: by default a Bayesian prior with the sampling distribution of the estimates (with their covariance
  matrix a correlated prior, with standard errors independent normals; `'SEMultiplier'` widens them, `'Priors',
  'fixed'` uses the estimates alone). The old design is evaluated under the new priors, a new design is searched with
  the old cards as one of the starts, and the old cards are kept when the search finds nothing better. The comparison
  gives D-error, standard errors and respondents needed for both designs, at the estimates and over the prior draws,
  with the share of draws in which the new design has the lower D-error. Estimates are matched to the coefficients by
  name (`'Map'` for other names and for other units); a name that fits nothing, a coefficient without an estimate and
  an estimate that moves utility by more than 20 over the range of its attribute are errors (`dce:update:*`).
- **`dce_cli(spec, folder, 'Update', estimatesFile, 'Start', oldDesignFile)`** does the same from the command line. It
  writes the files of the new design, `<name>_spec.json` (the updated specification) and `<name>_update.txt` (the
  summary), and `DCE_RESULT` has the field `update` with the priors before and after and the comparison.

## README

### Row for the table "Functions"

| `dce_update(spec, estimates, oldDesign, ...)` | Update a design after a pilot: the estimates become the priors (Bayesian, with their covariance matrix), the old design is evaluated under them, a new design is searched from the old cards, and the two are compared. |

In the row of `dce_cli`, add at the end: `'Update', estimatesFile, 'Start', oldDesignFile` updates a design after a pilot.

### Paragraph for "What the toolbox does" (after "Simulation")

**Update after a pilot.** `dce_update(spec, estimates, oldDesign)` takes the specification of the pilot, the estimates
of the pilot and the cards that were fielded. It writes the estimates into the specification as priors, by default as a
Bayesian prior with the sampling distribution of the estimates: normal around the estimates, with their covariance
matrix where it is given (`model.priorCovariance`, see SPEC.md), otherwise independent with their standard errors.
It then evaluates the old design under the new priors, searches a new design with the old cards as one of the starts,
and compares the two: D-error, standard errors and respondents needed, at the estimates and over the prior draws, and
the share of draws in which the new design has the lower D-error. If the search finds nothing better, the old cards are
kept and the result says so. Estimates are matched to the coefficients by name; `'Map'` renames them and converts
units (`{'b_cost', '-cost (10 EUR)', -0.1}`). An estimate that fits no coefficient, a coefficient without an estimate
and an estimate in a unit that cannot be right are errors, not warnings. A result of the estimation package
[DCE](https://github.com/czaj/DCE) can be passed as it is (`Results.MNL`, or `Results.MXL_d` for uncorrelated normal
and lognormal coefficients, in preference space and without covariates), with a map from the names in
`EstimOpt.NamesA` to the coefficients of the specification.

```matlab
est = struct('names', {{'b_q', 'b_access', 'b_cost', 'asc_sq'}}, ...
    'estimates', [0.58 0.21 -0.066 0.31], 'se', [0.11 0.16 0.012 0.19]);     % or 'covariance', V
out = dce_update('examples/pilot.json', est, 'outputs/pilot_v1/pilot_design.csv');
out.spec           % the updated specification; jsonencode(out.spec) is the file to keep
out.new.design     % the new cards (the old ones, with out.kept true, if nothing better was found)
out.comparison     % old against new
```

What an update is worth depends on how far the pilot moves the priors and on how much room the design has. In the
example of `examples/pilot.json` (12 cards, four coefficients, exact level balance) it is little. A design made for the
true coefficients has a D-error 1.7% below that of a pilot design made from one start with rough priors. Over twenty
simulated pilots the updated design gained, at the true coefficients, 1.0 to 1.2% (median) after a pilot of 30
respondents and 1.5% after one of 90; after the small pilot it was worse than the pilot design in three to five of the
twenty cases, by at most 1.5%. Bayesian priors with the covariance matrix, independent Bayesian priors and fixed
priors gave the same result within this noise. The rules of the specification matter more than the priors there: the
dominance check ranks the levels by the priors, so a pilot design made with zero priors, which has no such check, can
have a lower D-error than any design that keeps the rule. `dce_update` says when the old cards break the rules under
the new priors; their D-error is then not comparable with that of the new design. A coefficient that is not
significant in the pilot gets a prior that spans both signs, and the number of respondents computed at the estimates
is then of little use: read the median over the draws, which `dce_update` reports next to it.

### Table "Options of `dce_update`" (new section after "Options of `dce_design`")

Name-value pairs. All other options are passed to `dce_design` and `dce_evaluate` (`Seed`, `Restarts`, `Kicks`,
`MaxTime`, `EvalBayesDraws`, ...).

| Option | Default | Meaning |
|---|---|---|
| `Model` | 1 | the model of the specification that the estimates belong to, by name or number, or a list of them; the others keep their priors |
| `Priors` | `'bayesian'` with standard errors or a covariance matrix, else `'fixed'` | `'bayesian'`: normal priors around the estimates; `'fixed'`: the estimates as fixed priors (the comparison over draws still uses the distribution of the estimates) |
| `SEMultiplier` | 1 | the standard deviations of the priors are the standard errors times this number; 1 is the sampling distribution of the estimates, 2 allows for a main survey that differs from the pilot |
| `Correlated` | true with a covariance matrix | false: independent priors with the standard errors, also when the covariance matrix is given |
| `Map` | none | `{coefficient, estimate, scale}` in rows, or a list of structs (JSON objects) with these fields, or a `.json` file with one: which estimate a coefficient takes, and a multiplier for another unit or sign. For a lognormal coefficient `log(abs(scale))` is added to the mean of its logarithm |
| `Partial` | false | true: coefficients without an estimate keep their priors, and estimates that fit no coefficient are left out; both are listed in `out.notes` |
| `MaxEffect` | 20 | largest change of utility over the range of an attribute that an estimate may imply; more is the error `dce:update:unit` |
| `Field` | the only model, or `MNL` | for results of the package DCE: the field that holds the model, e.g. `'MXL_d'` |
| `Search` | true | false: no new design; the priors are updated and the old design is evaluated |
| `Blocks` | none | blocks of the old design when it has no variable `Block` |
| `Verbose` | 1 | 0 silent, 1 summary, 2 also the progress of the search |

### "Getting started", after the command that evaluates the pilot design

```
matlab -batch "dce_cli('examples/pilot.json','outputs/main_v1','Update','examples/pilot_estimates.json','Start','outputs/pilot_v1/pilot_design.csv')"
```
updates the design after a pilot: `examples/pilot_estimates.json` holds the estimates of a (simulated) pilot with their
covariance matrix.

### Sentence on `examples/` (one more script)

`examples/example_update_after_pilot.m` updates the design of `examples/pilot.json` with the estimates in
`examples/pilot_estimates.json`. (The file has no number, so that it does not collide with examples of other branches;
give it the next one.)

## SPEC

### In "Models", the list of the fields of a model

```matlab
spec.model.priorCovariance = struct('names', {{...}}, 'matrix', V);   % optional: correlated normal prior (see below)
```

### New subsection after "Priors": "Correlated priors (`priorCovariance`)"

Estimates of a pilot are correlated: the coefficients of two levels of one attribute share the base level, a constant
moves with the cost coefficient. `priorCovariance` gives the model a multivariate normal prior with these
correlations.

```json
"priors": {"b_q": [0.41, 0.72], "b_acc": 0.22, "b_cost": -0.036, "asc_sq": 0.31},
"priorCovariance": {
  "names":  ["b_q[1]", "b_q[2]", "b_cost"],
  "matrix": [[0.0121, 0.0090, -0.00014],
             [0.0090, 0.0188, -0.00011],
             [-0.00014, -0.00011, 0.000017]]
}
```

- `names` lists parameters of the model as `dce_check` names them: `par` for a linear coefficient or a constant,
  `par[level]` for a level of a dummy or effects coded attribute, `sd(par)` for the spread of a random coefficient.
  `matrix` is their covariance matrix, rows and columns in the order of `names`.
- The means of the prior are the entries of `priors` (for a spread, of `random`), which must be plain numbers for the
  parameters named: a parameter has one prior distribution, and `N(...)` or `U(...)` next to an entry of the matrix is an
  error. Parameters that are not named keep their own priors, fixed or Bayesian, and are independent of the rest.
- The matrix must be symmetric and positive semidefinite (`dce:spec:priorCovariance` otherwise; the test is made on the
  correlations, so the units of the attributes do not matter). A matrix that is indefinite only by rounding, for
  instance one copied with few digits (smallest eigenvalue of the correlation matrix between -1e-6 and 0), is replaced
  by the nearest positive semidefinite matrix with the same variances, and a note in the result says so. A parameter
  with variance zero stays fixed.
- The draws are the quasi-random standard normal points that independent normal priors use, multiplied by the Cholesky
  factor of the matrix (parameters in the order of the model). A diagonal matrix therefore gives exactly the draws, and
  the D-error, of independent priors `N(mean, sd)`. Everything else is as for other Bayesian priors: `stat`, the
  numbers of draws, `models(m).bayes`.
- The prior of a lognormal coefficient is that of the mean of its logarithm, as in `priors`. The draw of a spread is
  kept above zero, as for an independent prior on a spread; a matrix that puts a spread within two standard deviations
  of zero describes a model that is barely identified there.
- `dce_check` prints the standard deviations as `N(mean, sd)` in the column `Prior`, says in the reading of each
  coefficient that its prior is correlated, and returns the correlation matrix in `models{m}.priorCorrelation`
  (`names`, `matrix`).

`dce_update` writes this field from the covariance matrix of the estimates of a pilot.

### In "Results": no new field of the result of `dce_design` and `dce_evaluate`

`dce_update` returns its own struct (see its help): `spec` (the updated specification), `coefficients` (table: prior
before, estimate, standard error, new prior), `old` and `new` (results as above), `kept`, `startUsed`, `searched`,
`comparison` (per model: `DerrorOld`, `DerrorNew`, `DerrorAtEstimatesOld`, `DerrorAtEstimatesNew`, `seOld`, `seNew`,
`respondentsOld`, `respondentsNew`, `weakestOld`, `weakestNew`, and `draws` with `n`, `DerrorMeanOld`, `DerrorMeanNew`,
`shareNewBetter`, `ratioMedian`, `ratioQ05`, `ratioQ95`, `seMeanOld`, `seMeanNew`, `respondentsMedianOld`,
`respondentsMedianNew`, `shareNewFewerRespondents`), `notes` and `text`.

### File with the estimates of a pilot (for `dce_update` and `dce_cli(..., 'Update', file)`)

```json
{
  "source": "pilot of May 2027, 120 respondents, multinomial logit",
  "names": ["b_q[1]", "b_q[2]", "b_acc", "-cost (10 EUR)", "asc_sq"],
  "estimates": [0.41, 0.72, 0.22, 0.36, 0.31],
  "se": [0.11, 0.137, 0.09, 0.041, 0.21],
  "map": [{"coefficient": "b_cost", "estimate": "-cost (10 EUR)", "scale": -0.1}]
}
```

| Field | Required | Meaning |
|---|---|---|
| `names` | yes | names of the estimates. An estimate belongs to the coefficient of the same name (upper and lower case and punctuation may differ: `b_q_1` is `b_q[1]`); other names need `map` |
| `estimates` | yes | their values, per unit of the attribute as the model that produced them coded it |
| `se` | one of the two, for Bayesian priors | standard errors (`null` where there is none: that coefficient gets a fixed prior) |
| `covariance` | | covariance matrix of the estimates, a list of rows in the order of `names`; gives a correlated prior |
| `coefficients` | instead of the three lists | a list of objects `{"name": ..., "estimate": ..., "se": ...}` |
| `map` | no | list of `{"coefficient": ..., "estimate": ..., "scale": ...}`: the coefficient of the specification is `scale` times the estimate (`scale` 1 if left out) |
| `model` | no | the model of the specification that the estimates belong to (name or number; default 1) |
| `source`, `respondents`, `notes` | no | where the estimates come from; `source` goes into the notes of the updated specification |

A `.csv` or `.xlsx` file works too: a column of names (`name`, `parameter` or `coefficient`), a column of values
(`estimate`, `coef` or `value`) and, optionally, a column of standard errors (`se`).

## AGENTS

### Step 2, first bullet (replace)

   - estimates of a pilot or an earlier wave: `dce_update` (step 8) writes them into the specification, with their
     standard errors or covariance matrix as a Bayesian prior. By hand: the estimate as the prior; with standard
     errors, `N(estimate, 1 to 2 standard errors)`;

### Step 8 (replace)

8. **Compare** with an existing design under the same specification:
   ```
   matlab -batch "addpath('<toolbox>'); dce_cli('spec.json', 'outputs/old_design_check', 'Evaluate', 'old_design.csv')"
   ```
   Designs are comparable only under the same priors, coding and parameters.

   **Update a design after a pilot** with one command. Write the estimates of the pilot into a JSON file (see SPEC.md,
   "File with the estimates of a pilot"): `names`, `estimates` and `se` or, better, `covariance`, as the estimation
   reported them, with `source` saying which model and sample they come from. Do not convert anything by hand: where a
   name differs from the coefficient of the specification (`dce_cli(spec, '', 'Check', true)` lists them; dummy coded
   levels are `b_q[1]`, `b_q[2]`) or the unit or sign differs (cost in tens, minus cost), add a line to `map` with a
   `scale`. Then
   ```
   matlab -batch "addpath('<toolbox>'); dce_cli('pilot_spec.json', 'outputs/main_v1', 'Update', 'pilot_estimates.json', 'Start', 'pilot_design.csv')"
   ```
   - The estimates become Bayesian priors with the sampling distribution of the estimates (`'SEMultiplier', 2` for
     wider priors, `'Priors', 'fixed'` for the estimates alone, `'Model'` if the specification has several models).
   - The files in the folder are those of the design to field: the new one, or the old cards when the search found
     nothing better (`update.oldDesignKept`). `files.spec` is the updated specification, the record of the new priors;
     `files.update` the summary to show to the researcher.
   - `DCE_RESULT.update` holds `coefficients` (prior before, estimate, standard error, new prior: check every row
     against the output of the estimation) and `comparison`: `DerrorOld` and `DerrorNew`, the same at the estimates,
     `respondentsOld` and `respondentsNew`, and under `draws` the share of prior draws in which the new design has the
     lower D-error (`shareNewBetter`), the ratio of the D-errors (`ratioMedian`, `ratioQ05`, `ratioQ95`) and the median
     respondents needed. Report these numbers, and `update.notes`.
   - Read the notes. An estimate less than one standard error from zero makes the respondents "at the estimates"
     meaningless (use the median over the draws). An estimate with the opposite sign of the old prior changes the
     ranking of levels in the dominance check, and a pilot design made with zero priors had no dominance check at all:
     the old cards then break the constraints of the updated specification, are not used as a start, and their D-error
     is not comparable with that of the new design (it can be lower, because a design that may show dominated
     alternatives has more to choose from). Report that; do not switch the rule off on your own.
   - A small gain is a result too. In the toolbox's own example the update was worth 1 to 1.5% of the D-error, and
     after a pilot of 30 respondents it made the design slightly worse in about one case in five. Say what the
     comparison shows, and that keeping the pilot design avoids mixing two designs in one data set.
   - If the main survey changes attributes, levels or the number of cards, write the new specification first and pass
     it instead of the pilot's; the old design is then evaluated only if it still fits (otherwise leave `'Start'` out).

   Within MATLAB: `out = dce_update(spec, estimates, oldDesign)`; a result of the estimation package DCE
   (`Results.MNL`, `Results.MXL_d`) can be passed as `estimates` with a `'Map'` from its names to the coefficients.

### "Mistakes that pass without an error" (add)

- Pilot estimates typed into `priors` by hand in another unit or order than the specification's. Use `dce_update` with a
  `map`; it stops when a name does not fit and when an estimate would move utility by more than 20 over the range of
  its attribute. A unit error that makes an effect too small passes: compare the column "prior before" with the
  estimates (a note names coefficients that changed by more than a factor of 10 or changed sign).
- Standard errors of a pilot used as independent priors although the covariance matrix is at hand: the coefficients of
  the levels of one attribute and the constants are correlated. Pass `covariance`.

### Rows for the table "Error identifiers"

| `dce:spec:priorCovariance` | `priorCovariance` of a model is not `{names, matrix}`, names a parameter that the model does not have or one that has a `N(...)` or `U(...)` prior of its own, or the matrix has the wrong size, is not symmetric or not positive semidefinite | name the parameters as `dce_check` lists them (`b_q[1]`, `sd(b_x)`); copy the whole matrix with enough digits |
| `dce:update:estimates` | the estimates cannot be read: file not found, unknown field, names and values of different length, a covariance matrix that is not square, symmetric and finite, or standard errors that disagree with it | see "File with the estimates of a pilot" in SPEC.md |
| `dce:update:missing`, `dce:update:unknown` | a coefficient of the model has no estimate; an estimate fits no coefficient (the message lists both sides) | rename, or add a `map`; `'Partial', true` only when a coefficient is meant to keep its prior |
| `dce:update:unit` | an estimate moves utility by more than `MaxEffect` (20) over the range of its attribute | convert the unit with `scale` in the `map`; never by editing the estimate |
| `dce:update:se` | Bayesian or correlated priors asked for, but the estimates have no standard errors or no covariance matrix | add them, or `'Priors', 'fixed'` |
| `dce:update:map`, `dce:update:model` | the map names a coefficient or an estimate that does not exist, or a coefficient twice; the model is not in the specification | the message lists the names |
| `dce:update:results` | a result of the package DCE that cannot be used directly: WTP space, covariates of means or scale, transformed attributes, correlated random coefficients | pass names, estimates and covariance matrix of the utility coefficients as a struct |
| `dce:update:type` | the specification asks for a full factorial or orthogonal design | such designs do not depend on priors; evaluate with `'Evaluate'` |
