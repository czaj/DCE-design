# Noise of simulated panel criteria (work stream `noise`)

Text for the documentation files. It replaces what version 0.5.0 (unreleased) said about
`panelIntegration.se` and `simulationSE`; the places are named under each heading.

## CHANGELOG

Under "New" of 0.5.0, in place of the entry "Simulation error of a panel D-error":

- **Noise of a simulated panel criterion, measured by repeating the evaluation.** The
  D-error of a panel mixed logit is simulated, so it moves with the seed. After the final
  evaluation `dce_design` and `dce_evaluate` (also `dce_full` and `dce_orthogonal`) repeat
  the evaluation of the finished design `EvalNoiseReps` times (default 2) with
  independent draws: the same computation and numbers of draws with the seeds
  `Seed + k * 1000003`, so that a repetition is exactly what `dce_evaluate` returns for
  that seed. `models(m).panelIntegration.se` is the standard deviation of these
  evaluations (the reported one included) relative to their mean: the noise of one
  evaluation of the criterion as it is reported, also when the priors are Bayesian.
  `seFixed` is the same at the prior means, `seInterval` and `seFixedInterval` are the 95%
  intervals that the number of evaluations allows (0.52 to 6.3 times the figure with the
  default, 0.60 to 2.9 with 4 repetitions, 0.69 to 1.8 with 9), `repetitions` holds the
  values. The report has a line "Simulation noise", `DCE_RESULT` has `simulationSE`,
  `simulationSEInterval`, `simulationSEAtPriorMeans` and `simulationSEEvaluations`, and
  above 1% the advice warns and says what to do: compare designs on the same seed.
  Checked against the standard deviation of `dce_evaluate` over 60 seeds in ten cases:
  the interval contained it in 95% of 200 groups of three evaluations (92% of 120 groups
  of five, 95% of 60 groups of ten); in the case with 8000 simulated respondents, whose
  evaluations have heavier tails than a normal distribution, in 84% of 76 groups.
- The reported D-errors, designs and all other results are unchanged: they stay those of
  `Seed`. Every repetition costs one more evaluation of the panel models; with the
  default of two, default design runs of the panel test specifications took 4 to 19% longer
  where the choice sequences are listed, 29 to 53% longer for a small design with 8000
  simulated respondents and 18 to 24% longer with Bayesian priors (on one or two threads),
  and `dce_evaluate` takes about three times as long. `EvalNoiseReps = 0` switches the
  repetitions off.
- Two designs evaluated with the same seed share this noise if they are close: for
  designs that differ in one exchange of two levels, 4 to 14% of the noise of a
  comparison on independent seeds remained; for unrelated designs 46 to 87%.
- Removed: the delta-method figure that 0.5.0 development versions put into
  `panelIntegration.se`. Against the spread over 60 seeds it was 0.4 to 1.2 times the true
  figure where the choice sequences are listed (it left out the noise of the sequence
  weights, and it halved when one block was listed four times, although the relative
  noise is then the same), 1.1 to 1.4 times where respondents are simulated, and for a
  Bayesian value it described the wrong quantity (0.15 and 0.74 times its noise in two
  cases).

## README

Section "What the toolbox does", paragraph **Evaluation**: replace the last two sentences
("For importance sampling, `models(m).panelIntegration.se` is a relative noise
diagnostic ... Compare close alternatives over paired evaluation seeds.") by:

> The criterion of a panel mixed logit is simulated, so the reported value moves with the
> seed. To show by how much, the finished design is evaluated `EvalNoiseReps` more times
> with independent draws, and `models(m).panelIntegration.se` is the relative standard
> deviation of one evaluation (with its 95% interval, `seInterval`; the report prints
> both). The reported values stay those of `Seed`. Differences of that order between two
> seeds say nothing. To compare designs, evaluate them with the same seed and the same
> numbers of draws: designs that differ in a few levels then share nearly all of this
> noise; designs with little in common share much less, and ranking them needs more
> draws or the mean over several seeds.

Section "Options of `dce_design`", new row after `PanelBayesDraws`:

| `EvalNoiseReps` | 2 | panel models: repetitions of the final evaluation with independent draws, from which the noise of the reported criterion is estimated (`panelIntegration.se`, `simulationSE`). Each costs one more evaluation of the panel models. With 2 the 95% interval of the figure reaches from 0.52 to 6.3 times the estimate, with 4 from 0.60 to 2.9, with 9 from 0.69 to 1.8; for a sharper figure of a finished design call `dce_evaluate(spec, design, 'EvalNoiseReps', 9)`. 0 switches the repetitions off. Also an option of `dce_evaluate` |

Same table, row `PanelRespondents`, `EvalPanelRespondents`: the sentence "In the designs
we checked, the simulation noise ... several seeds" can become:

> The noise of the reported value is estimated for every design (`panelIntegration.se`,
> see `EvalNoiseReps`); in one design of 24 tasks in two blocks its standard deviation
> over 60 seeds was 1.3% with 2000 respondents and 0.5% with 8000.

Section "How it was checked", new item:

> - **Noise of a simulated panel D-error.** In ten cases (choice sequences listed or
>   simulated respondents, 2000 and 8000 of them, wide spreads, a lognormal coefficient,
>   Bayesian priors, one block listed four times) the figure from repetitions of the
>   evaluation was compared with the standard deviation of `dce_evaluate` over 60 seeds:
>   its 95% interval contained that standard deviation in 95% of the groups of three
>   evaluations (the default), 92% of the groups of five and 95% of the groups of ten.
>   The interval assumes roughly normal evaluations: with 8000 simulated respondents
>   their tails were heavier and it covered in 84% of 76 groups.
>   Sixty evaluations on the seeds that the repetitions use had the same spread as sixty
>   on the seeds 1 to 60.

Section "Files": no new public file (`private/dd_evalnoise.m` belongs to the engine).

## SPEC

Section "Results", row `models(m)`: replace "for a panel model `panelIntegration`, whose
`se` is a relative noise diagnostic at the prior means. It can miss error from sequence
weights and shared draws. `drawsPerSetByBlock` gives the actual draw count per draw set
and block under importance sampling" by:

> for a panel model `panelIntegration`: how the information was integrated
> (`integration`, `tasks`, `ess`, `noise`, `pooled`, and `drawsPerSetByBlock`, the actual
> draw count per draw set and block under importance sampling) and how much the reported
> criterion moves with the seed: `se`, the relative standard deviation of one evaluation
> of `models(m).criterion` (the D-error unless `criterion` is `'a'`; the Bayesian value
> when the priors are Bayesian), `seInterval` (its 95% interval), `seFixed` and
> `seFixedInterval` (the same at the prior means), `seMethod` (`'repetitions'`, or
> `'none'` when `EvalNoiseReps` is 0 or the criterion is not finite) and `repetitions`:
> `count` (repetitions), `evaluations` (repetitions + 1), `df`, `factor95` (the interval
> is the figure times these two numbers), `seeds`, the values of `criterion`,
> `criterionFixed`, `Derror`, `DerrorFixed`, `Aerror`, `AerrorFixed` in every evaluation
> (the reported one first), `relSD` (their relative standard deviations) and `seconds`.
> The mean of `repetitions.criterion` is a more exact value of the criterion than the
> reported one (its noise is `se` divided by the square root of `evaluations`)

Section "Random coefficients", paragraph "Panel mixed logit and blocks", add at the end:

> The reported value is one evaluation with the draws of `Seed`. How much one evaluation
> moves with the seed is estimated by repeating it (`search.EvalNoiseReps`, default 2) and
> reported as `models(m).panelIntegration.se`.

`spec.search` accepts `EvalNoiseReps` like every other option.

## AGENTS

Step 5 (Generate), the list of what `DCE_RESULT` holds: replace "(and `simulationSE` for a
simulated panel criterion)" by:

> (and for a panel model `simulationSE`, the relative standard deviation of one
> evaluation of its simulated criterion, with `simulationSEInterval`, its 95% interval,
> `simulationSEAtPriorMeans` and `simulationSEEvaluations`, the number of evaluations it
> rests on)

Step 6 (Verify the design), bullet "One run is enough": replace the two sentences from
"For a panel model `simulationSE` is a rough diagnostic ..." to "... with the same seeds
and more draws." by:

> For a panel model the reported D-error is simulated: `simulationSE` says by how much one
> evaluation moves with the seed (relative standard deviation), and
> `simulationSEInterval` how well that is known (with the default of 2 repetitions only
> roughly; `dce_evaluate(spec, design, 'EvalNoiseReps', 9)` narrows it). Differences of
> that order between runs with different seeds say nothing. To rank two designs, evaluate
> both with the same `Seed` and the same numbers of draws: designs that differ in a few
> levels then share nearly all of the noise. Designs with little in common share much
> less; rank those with more draws or on the mean over several seeds.

Section "Rules", bullet **Panel mixed logit**: replace "the reported D-error comes from
the panel model itself, with its simulation error (`simulationSE`)" by:

> the reported D-error comes from the panel model itself and is one simulated evaluation;
> `simulationSE` is the relative standard deviation of such an evaluation

and "Compare designs with the same integration settings." by "Compare designs with the
same seed and the same integration settings."

Section "Typical run times": the panel rows grow by two evaluations of the panel models
(4 to 19% where the choice sequences are listed, about 30 to 50% for a small design with
simulated respondents, 18 to 24% with Bayesian priors; `'EvalNoiseReps', 0` avoids it).

Error identifiers: no new one. An `EvalNoiseReps` that is not a non-negative integer
raises `dce:options:value`.
