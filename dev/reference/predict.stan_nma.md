# Predictions of absolute effects from NMA models

Obtain predictions of absolute effects from NMA models fitted with
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md).
For example, if a model is fitted to binary data with a logit link,
predicted outcome probabilities or log odds can be produced. For
survival models, predictions can be made for survival probabilities,
(cumulative) hazards, (restricted) mean survival times, and quantiles
including median survival times. When an IPD NMA or ML-NMR model has
been fitted, predictions can be produced either at an individual level
or at an aggregate level. Aggregate-level predictions are
population-average absolute effects; these are marginalised or
standardised over a population. For example, average event probabilities
from a logistic regression, or marginal (standardised) survival
probabilities from a survival model.

## Usage

``` r
# S3 method for class 'stan_nma'
predict(
  object,
  ...,
  baseline = NULL,
  newdata = NULL,
  study = NULL,
  type = c("link", "response"),
  level = c("aggregate", "individual"),
  baseline_trt = NULL,
  baseline_type = c("link", "response"),
  baseline_level = c("individual", "aggregate"),
  probs = c(0.025, 0.25, 0.5, 0.75, 0.975),
  predictive_distribution = FALSE,
  expand = TRUE,
  summary = TRUE,
  progress = FALSE,
  trt_ref = NULL
)

# S3 method for class 'stan_nma_surv'
predict(
  object,
  times = NULL,
  ...,
  baseline_trt = NULL,
  baseline = NULL,
  aux = NULL,
  newdata = NULL,
  study = NULL,
  type = c("survival", "hazard", "cumhaz", "mean", "median", "quantile", "rmst", "link"),
  quantiles = c(0.25, 0.5, 0.75),
  level = c("aggregate", "individual"),
  times_seq = NULL,
  probs = c(0.025, 0.25, 0.5, 0.75, 0.975),
  predictive_distribution = FALSE,
  expand = TRUE,
  summary = TRUE,
  progress = interactive(),
  trt_ref = NULL
)
```

## Arguments

- object:

  A `stan_nma` object created by
  [`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md).

- ...:

  Additional arguments, passed to
  [`uniroot()`](https://rdrr.io/r/stats/uniroot.html) for regression
  models if `baseline_level = "aggregate"`.

- baseline:

  An optional
  [`distr()`](https://dmphillippo.github.io/multinma/dev/reference/distr.md)
  distribution for the baseline response (i.e. intercept), about which
  to produce absolute effects. Can also be a character string naming a
  study in the network to take the estimated baseline response
  distribution from. If `NULL`, predictions are produced using the
  baseline response for each study in the network with IPD or arm-based
  AgD.

  For regression models, this may be a list of
  [`distr()`](https://dmphillippo.github.io/multinma/dev/reference/distr.md)
  distributions (or study names in the network to use the baseline
  distributions from) of the same length as the number of studies in
  `newdata`, possibly named by the studies in `newdata` or otherwise in
  order of appearance in `newdata`.

  Use the `baseline_type` and `baseline_level` arguments to specify
  whether this distribution is on the response or linear predictor
  scale, and (for ML-NMR or models including IPD) whether this applies
  to an individual at the reference level of the covariates or over the
  entire `newdata` population, respectively. For example, in a model
  with a logit link with `baseline_type = "link"`, this would be a
  distribution for the baseline log odds of an event. For survival
  models, `baseline` always corresponds to the intercept parameters in
  the linear predictor (i.e. `baseline_type` is always `"link"`, and
  `baseline_level` is `"individual"` for IPD NMA or ML-NMR, and
  `"aggregate"` for AgD NMA).

  Use the `baseline_trt` argument to specify which treatment this
  distribution applies to.

- newdata:

  Only required if a regression model is fitted and `baseline` is
  specified. A data frame of covariate details, for which to produce
  predictions. Column names must match variables in the regression
  model.

  If `level = "aggregate"` this should either be a data frame with
  integration points as produced by
  [`add_integration()`](https://dmphillippo.github.io/multinma/dev/reference/add_integration.md)
  (one row per study), or a data frame with individual covariate values
  (one row per individual) which are summarised over.

  If `level = "individual"` this should be a data frame of individual
  covariate values, one row per individual.

  If `NULL`, predictions are produced for all studies with IPD and/or
  arm-based AgD in the network, depending on the value of `level`.

- study:

  Column of `newdata` which specifies study names or IDs. When not
  specified: if `newdata` contains integration points produced by
  [`add_integration()`](https://dmphillippo.github.io/multinma/dev/reference/add_integration.md),
  studies will be labelled sequentially by row; otherwise data will be
  assumed to come from a single study.

- type:

  Whether to produce predictions on the `"link"` scale (the default,
  e.g. log odds) or `"response"` scale (e.g. probabilities).

  For survival models, the options are `"survival"` for survival
  probabilities (the default), `"hazard"` for hazards, `"cumhaz"` for
  cumulative hazards, `"mean"` for mean survival times, `"quantile"` for
  quantiles of the survival time distribution, `"median"` for median
  survival times (equivalent to `type = "quantile"` with
  `quantiles = 0.5`), `"rmst"` for restricted mean survival times, or
  `"link"` for the linear predictor. For `type = "survival"`, `"hazard"`
  or `"cumhaz"`, predictions are given at the times specified by `times`
  or at the event/censoring times in the network if `times = NULL`. For
  `type = "rmst"`, the restricted time horizon is specified by `times`,
  or if `times = NULL` the earliest last follow-up time amongst the
  studies in the network is used. When `level = "aggregate"`, these all
  correspond to the standardised survival function (see details).

- level:

  The level at which predictions are produced, either `"aggregate"` (the
  default), or `"individual"`. If `baseline` is not specified,
  predictions are produced for all IPD studies in the network if `level`
  is `"individual"` or `"aggregate"`, and for all arm-based AgD studies
  in the network if `level` is `"aggregate"`.

- baseline_trt:

  Treatment to which the `baseline` response distribution refers, if
  `baseline` is specified. By default, the baseline response
  distribution will refer to the network reference treatment. Coerced to
  character string.

- baseline_type:

  When a `baseline` distribution is given, specifies whether this
  corresponds to the `"link"` scale (the default, e.g. log odds) or
  `"response"` scale (e.g. probabilities). For survival models,
  `baseline` always corresponds to the intercept parameters in the
  linear predictor (i.e. `baseline_type` is always `"link"`).

- baseline_level:

  When a `baseline` distribution is given, specifies whether this
  corresponds to an individual at the reference level of the covariates
  (`"individual"`, the default), or from an (unadjusted) average outcome
  on the reference treatment in the `newdata` population
  (`"aggregate"`). Ignored for AgD NMA, since the only option is
  `"aggregate"` in this instance. For survival models, `baseline` always
  corresponds to the intercept parameters in the linear predictor (i.e.
  `baseline_level` is `"individual"` for IPD NMA or ML-NMR, and
  `"aggregate"` for AgD NMA).

- probs:

  Numeric vector of quantiles of interest to present in computed
  summary, default `c(0.025, 0.25, 0.5, 0.75, 0.975)`

- predictive_distribution:

  Logical, when a random effects model has been fitted, should the
  predictive distribution for absolute effects in a new study be
  returned? Default `FALSE`.

- expand:

  Logical, expand out predictions for every treatment (`TRUE`), or only
  produce predictions for observed treatments (`FALSE`). Default `TRUE`.

- summary:

  Logical, calculate posterior summaries? Default `TRUE`.

- progress:

  Logical, display progress for potentially long-running calculations?
  Population-average predictions from ML-NMR models are computationally
  intensive, especially for survival outcomes. Currently the default is
  to display progress only when running interactively and producing
  predictions for a survival ML-NMR model.

- trt_ref:

  Deprecated, renamed to `baseline_trt`.

- times:

  A numeric vector of times to evaluate predictions at. Alternatively,
  if `newdata` is specified, `times` can be the name of a column in
  `newdata` which contains the times. If `NULL` (the default) then
  predictions are made at the event/censoring times from the studies
  included in the network (or according to `times_seq`). Only used if
  `type` is `"survival"`, `"hazard"`, `"cumhaz"` or `"rmst"`.

- aux:

  An optional
  [`distr()`](https://dmphillippo.github.io/multinma/dev/reference/distr.md)
  distribution for the auxiliary parameter(s) in the baseline hazard
  (e.g. shapes). Can also be a character string naming a study in the
  network to take the estimated auxiliary parameter distribution from.
  If `NULL`, predictions are produced using the parameter estimates for
  each study in the network with IPD or arm-based AgD.

  For regression models, this may be a list of
  [`distr()`](https://dmphillippo.github.io/multinma/dev/reference/distr.md)
  distributions (or study names in the network to use the auxiliary
  parameters from) of the same length as the number of studies in
  `newdata`, possibly named by the study names or otherwise in order of
  appearance in `newdata`.

- quantiles:

  A numeric vector of quantiles of the survival time distribution to
  produce estimates for when `type = "quantile"`.

- times_seq:

  A positive integer, when specified evaluate predictions at this many
  evenly-spaced event times between 0 and the latest follow-up time in
  each study, instead of every observed event/censoring time. Only used
  if `newdata = NULL` and `type` is `"survival"`, `"hazard"` or
  `"cumhaz"`. This can be useful for plotting survival or (cumulative)
  hazard curves, where prediction at every observed even/censoring time
  is unnecessary and can be slow. When a call from within
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) is detected,
  e.g. like `plot(predict(fit, type = "survival"))`, `times_seq` will
  default to 50.

## Value

A
[nma_summary](https://dmphillippo.github.io/multinma/dev/reference/nma_summary-class.md)
object if `summary = TRUE`, otherwise a list containing a 3D MCMC array
of samples and (for regression models) a data frame of study
information.

## Aggregate-level predictions from IPD NMA and ML-NMR models

Population-average absolute effects can be produced from IPD NMA and
ML-NMR models with `level = "aggregate"`. Predictions are averaged over
the target population (i.e. standardised/marginalised), either by
(numerical) integration over the joint covariate distribution (for AgD
studies in the network for ML-NMR, or AgD `newdata` with integration
points created by
[`add_integration()`](https://dmphillippo.github.io/multinma/dev/reference/add_integration.md)),
or by averaging predictions for a sample of individuals (for IPD studies
in the network for IPD NMA/ML-NMR, or IPD `newdata`).

For example, with a binary outcome, the population-average event
probabilities on treatment \\k\\ in study/population \\j\\ are
\$\$\bar{p}\_{jk} = \int\_\mathfrak{X} p\_{jk}(\mathbf{x})
f\_{jk}(\mathbf{x}) d\mathbf{x}\$\$ for a joint covariate distribution
\\f\_{jk}(\mathbf{x})\\ with support \\\mathfrak{X}\\ or
\$\$\bar{p}\_{jk} = \sum_i p\_{jk}(\mathbf{x}\_i)\$\$ for a sample of
individuals with covariates \\\mathbf{x}\_i\\.

Population-average absolute predictions follow similarly for other types
of outcomes, however for survival outcomes there are specific
considerations.

### Standardised survival predictions

Different types of population-average survival predictions, often called
standardised survival predictions, follow from the **standardised
survival function** created by integrating (or equivalently averaging)
the individual-level survival functions at each time \\t\\:
\$\$\bar{S}\_{jk}(t) = \int\_\mathfrak{X} S\_{jk}(t \| \mathbf{x})
f\_{jk}(\mathbf{x}) d\mathbf{x}\$\$ which is itself produced using
`type = "survival"`.

The **standardised hazard function** corresponding to this standardised
survival function is a weighted average of the individual-level hazard
functions \$\$\bar{h}\_{jk}(t) = \frac{\int\_\mathfrak{X} S\_{jk}(t \|
\mathbf{x}) h\_{jk}(t \| \mathbf{x}) f\_{jk}(\mathbf{x}) d\mathbf{x}
}{\bar{S}\_{jk}(t)}\$\$ weighted by the probability of surviving to time
\\t\\. This is produced using `type = "hazard"`.

The corresponding **standardised cumulative hazard function** is
\$\$\bar{H}\_{jk}(t) = -\log(\bar{S}\_{jk}(t))\$\$ and is produced using
`type = "cumhaz"`.

**Quantiles and medians** of the standardised survival times are found
by solving \$\$\bar{S}\_{jk}(t) = 1-\alpha\$\$ for the \\\alpha\\\\
quantile, using numerical root finding. These are produced using
`type = "quantile"` or `"median"`.

**(Restricted) means** of the standardised survival times are found by
integrating \$\$\mathrm{RMST}\_{jk}(t^\*) = \int_0^{t^\*}
\bar{S}\_{jk}(t) dt\$\$ up to the restricted time horizon \\t^\*\\, with
\\t^\*=\infty\\ for mean standardised survival time. These are produced
using `type = "rmst"` or `"mean"`.

## See also

[`plot.nma_summary()`](https://dmphillippo.github.io/multinma/dev/reference/plot.nma_summary.md)
for plotting the predictions.

## Examples

``` r
## Smoking cessation
# \donttest{
# Run smoking RE NMA example if not already available
if (!exists("smk_fit_RE")) example("example_smk_re", run.donttest = TRUE)
# }
# \donttest{
# Predicted log odds of success in each study in the network
predict(smk_fit_RE)
#> ---------------------------------------------------------------------- Study: 1 ---- 
#> 
#>                                  mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[1: No intervention]        -2.79 0.33 -3.48 -3.00 -2.78 -2.55 -2.18
#> pred[1: Group counselling]      -1.69 0.52 -2.69 -2.04 -1.70 -1.34 -0.65
#> pred[1: Individual counselling] -1.94 0.39 -2.73 -2.18 -1.93 -1.68 -1.20
#> pred[1: Self-help]              -2.29 0.50 -3.31 -2.62 -2.30 -1.96 -1.30
#>                                 Bulk_ESS Tail_ESS Rhat
#> pred[1: No intervention]            5459     3062    1
#> pred[1: Group counselling]          2716     2750    1
#> pred[1: Individual counselling]     3184     3174    1
#> pred[1: Self-help]                  3101     2815    1
#> 
#> ---------------------------------------------------------------------- Study: 2 ---- 
#> 
#>                                  mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[2: No intervention]        -2.60 0.77 -4.15 -3.09 -2.59 -2.10 -1.14
#> pred[2: Group counselling]      -1.50 0.76 -3.00 -1.98 -1.51 -1.01  0.02
#> pred[2: Individual counselling] -1.75 0.75 -3.26 -2.22 -1.76 -1.27 -0.30
#> pred[2: Self-help]              -2.11 0.77 -3.68 -2.59 -2.11 -1.60 -0.56
#>                                 Bulk_ESS Tail_ESS Rhat
#> pred[2: No intervention]            3119     2737    1
#> pred[2: Group counselling]          4038     2879    1
#> pred[2: Individual counselling]     3585     2946    1
#> pred[2: Self-help]                  3796     2963    1
#> 
#> ---------------------------------------------------------------------- Study: 3 ---- 
#> 
#>                                  mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[3: No intervention]        -2.14 0.12 -2.38 -2.22 -2.14 -2.06 -1.91
#> pred[3: Group counselling]      -1.04 0.46 -1.92 -1.36 -1.05 -0.74 -0.12
#> pred[3: Individual counselling] -1.29 0.26 -1.80 -1.46 -1.29 -1.12 -0.80
#> pred[3: Self-help]              -1.65 0.42 -2.45 -1.93 -1.65 -1.38 -0.82
#>                                 Bulk_ESS Tail_ESS Rhat
#> pred[3: No intervention]            7110     2889    1
#> pred[3: Group counselling]          2399     2829    1
#> pred[3: Individual counselling]     1816     2470    1
#> pred[3: Self-help]                  2296     2359    1
#> 
#> ---------------------------------------------------------------------- Study: 4 ---- 
#> 
#>                                  mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[4: No intervention]        -4.04 0.57 -5.26 -4.40 -4.01 -3.64 -3.04
#> pred[4: Group counselling]      -2.94 0.71 -4.35 -3.40 -2.93 -2.47 -1.57
#> pred[4: Individual counselling] -3.19 0.58 -4.41 -3.56 -3.16 -2.78 -2.13
#> pred[4: Self-help]              -3.54 0.67 -4.92 -3.98 -3.53 -3.09 -2.27
#>                                 Bulk_ESS Tail_ESS Rhat
#> pred[4: No intervention]            4603     3085    1
#> pred[4: Group counselling]          3843     3196    1
#> pred[4: Individual counselling]     4775     3069    1
#> pred[4: Self-help]                  3809     3018    1
#> 
#> ---------------------------------------------------------------------- Study: 5 ---- 
#> 
#>                                  mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[5: No intervention]        -2.16 0.14 -2.43 -2.25 -2.15 -2.06 -1.89
#> pred[5: Group counselling]      -1.06 0.46 -1.93 -1.38 -1.07 -0.74 -0.13
#> pred[5: Individual counselling] -1.31 0.27 -1.83 -1.49 -1.31 -1.13 -0.78
#> pred[5: Self-help]              -1.66 0.42 -2.48 -1.94 -1.66 -1.39 -0.80
#>                                 Bulk_ESS Tail_ESS Rhat
#> pred[5: No intervention]            7616     2897    1
#> pred[5: Group counselling]          2390     2917    1
#> pred[5: Individual counselling]     1848     2331    1
#> pred[5: Self-help]                  2358     2443    1
#> 
#> ---------------------------------------------------------------------- Study: 6 ---- 
#> 
#>                                  mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[6: No intervention]        -3.42 0.73 -5.16 -3.84 -3.34 -2.91 -2.20
#> pred[6: Group counselling]      -2.32 0.81 -4.16 -2.81 -2.26 -1.76 -0.90
#> pred[6: Individual counselling] -2.57 0.72 -4.26 -2.99 -2.51 -2.07 -1.34
#> pred[6: Self-help]              -2.93 0.80 -4.77 -3.39 -2.86 -2.39 -1.54
#>                                 Bulk_ESS Tail_ESS Rhat
#> pred[6: No intervention]            3186     2389    1
#> pred[6: Group counselling]          3732     2271    1
#> pred[6: Individual counselling]     3636     2062    1
#> pred[6: Self-help]                  3389     2579    1
#> 
#> ---------------------------------------------------------------------- Study: 7 ---- 
#> 
#>                                  mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[7: No intervention]        -3.02 0.45 -4.01 -3.29 -2.99 -2.70 -2.23
#> pred[7: Group counselling]      -1.92 0.60 -3.18 -2.31 -1.90 -1.51 -0.80
#> pred[7: Individual counselling] -2.17 0.47 -3.16 -2.47 -2.14 -1.85 -1.32
#> pred[7: Self-help]              -2.52 0.59 -3.75 -2.91 -2.50 -2.12 -1.45
#>                                 Bulk_ESS Tail_ESS Rhat
#> pred[7: No intervention]            4277     2474    1
#> pred[7: Group counselling]          3663     3034    1
#> pred[7: Individual counselling]     4041     2835    1
#> pred[7: Self-help]                  3428     2822    1
#> 
#> ---------------------------------------------------------------------- Study: 8 ---- 
#> 
#>                                  mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[8: No intervention]        -2.70 0.60 -4.01 -3.06 -2.66 -2.31 -1.65
#> pred[8: Group counselling]      -1.61 0.71 -3.06 -2.08 -1.59 -1.10 -0.27
#> pred[8: Individual counselling] -1.86 0.60 -3.17 -2.22 -1.81 -1.45 -0.78
#> pred[8: Self-help]              -2.21 0.71 -3.74 -2.64 -2.18 -1.71 -0.94
#>                                 Bulk_ESS Tail_ESS Rhat
#> pred[8: No intervention]            3259     2393    1
#> pred[8: Group counselling]          3530     2545    1
#> pred[8: Individual counselling]     3569     2674    1
#> pred[8: Self-help]                  3278     2353    1
#> 
#> ---------------------------------------------------------------------- Study: 9 ---- 
#> 
#>                                  mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[9: No intervention]        -1.84 0.41 -2.69 -2.12 -1.83 -1.55 -1.08
#> pred[9: Group counselling]      -0.75 0.59 -1.89 -1.15 -0.76 -0.35  0.46
#> pred[9: Individual counselling] -1.00 0.45 -1.88 -1.29 -1.00 -0.69 -0.15
#> pred[9: Self-help]              -1.35 0.58 -2.46 -1.73 -1.35 -0.96 -0.24
#>                                 Bulk_ESS Tail_ESS Rhat
#> pred[9: No intervention]            4987     2966    1
#> pred[9: Group counselling]          3072     3111    1
#> pred[9: Individual counselling]     3661     3075    1
#> pred[9: Self-help]                  3430     3078    1
#> 
#> --------------------------------------------------------------------- Study: 10 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[10: No intervention]        -2.08 0.12 -2.33 -2.16 -2.08 -2.00 -1.85
#> pred[10: Group counselling]      -0.98 0.46 -1.85 -1.29 -1.00 -0.68 -0.09
#> pred[10: Individual counselling] -1.23 0.26 -1.74 -1.41 -1.23 -1.06 -0.72
#> pred[10: Self-help]              -1.59 0.41 -2.38 -1.86 -1.59 -1.32 -0.75
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[10: No intervention]           10047     2876    1
#> pred[10: Group counselling]          2317     2700    1
#> pred[10: Individual counselling]     1783     2349    1
#> pred[10: Self-help]                  2167     2500    1
#> 
#> --------------------------------------------------------------------- Study: 11 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[11: No intervention]        -3.62 0.24 -4.11 -3.78 -3.61 -3.46 -3.17
#> pred[11: Group counselling]      -2.53 0.49 -3.47 -2.86 -2.53 -2.21 -1.55
#> pred[11: Individual counselling] -2.78 0.33 -3.44 -2.99 -2.77 -2.56 -2.13
#> pred[11: Self-help]              -3.13 0.44 -3.99 -3.43 -3.13 -2.84 -2.27
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[11: No intervention]            7508     2858    1
#> pred[11: Group counselling]          2672     2831    1
#> pred[11: Individual counselling]     2835     2942    1
#> pred[11: Self-help]                  2565     2537    1
#> 
#> --------------------------------------------------------------------- Study: 12 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[12: No intervention]        -2.22 0.13 -2.49 -2.31 -2.22 -2.13 -1.96
#> pred[12: Group counselling]      -1.12 0.46 -2.00 -1.43 -1.13 -0.82 -0.17
#> pred[12: Individual counselling] -1.37 0.26 -1.88 -1.54 -1.38 -1.20 -0.84
#> pred[12: Self-help]              -1.73 0.42 -2.57 -2.00 -1.74 -1.46 -0.87
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[12: No intervention]            7199     2335    1
#> pred[12: Group counselling]          2348     2620    1
#> pred[12: Individual counselling]     1775     2447    1
#> pred[12: Self-help]                  2268     2530    1
#> 
#> --------------------------------------------------------------------- Study: 13 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[13: No intervention]        -2.67 0.44 -3.60 -2.95 -2.66 -2.36 -1.86
#> pred[13: Group counselling]      -1.57 0.62 -2.79 -1.99 -1.57 -1.16 -0.35
#> pred[13: Individual counselling] -1.82 0.48 -2.81 -2.13 -1.80 -1.48 -0.93
#> pred[13: Self-help]              -2.18 0.60 -3.38 -2.56 -2.16 -1.77 -1.02
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[13: No intervention]            5330     3090    1
#> pred[13: Group counselling]          3021     3139    1
#> pred[13: Individual counselling]     3193     3270    1
#> pred[13: Self-help]                  2969     2784    1
#> 
#> --------------------------------------------------------------------- Study: 14 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[14: No intervention]        -2.41 0.23 -2.89 -2.56 -2.41 -2.26 -1.98
#> pred[14: Group counselling]      -1.32 0.50 -2.30 -1.65 -1.32 -0.98 -0.36
#> pred[14: Individual counselling] -1.57 0.32 -2.20 -1.78 -1.57 -1.35 -0.94
#> pred[14: Self-help]              -1.92 0.46 -2.82 -2.22 -1.92 -1.62 -1.00
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[14: No intervention]            6185     2365    1
#> pred[14: Group counselling]          2502     2851    1
#> pred[14: Individual counselling]     2332     2532    1
#> pred[14: Self-help]                  2418     2654    1
#> 
#> --------------------------------------------------------------------- Study: 15 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[15: No intervention]        -2.69 0.76 -4.35 -3.12 -2.60 -2.16 -1.42
#> pred[15: Group counselling]      -1.59 0.74 -3.18 -2.04 -1.53 -1.09 -0.28
#> pred[15: Individual counselling] -1.84 0.76 -3.48 -2.29 -1.78 -1.33 -0.55
#> pred[15: Self-help]              -2.20 0.80 -3.92 -2.67 -2.13 -1.65 -0.81
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[15: No intervention]            3171     2049    1
#> pred[15: Group counselling]          3559     2069    1
#> pred[15: Individual counselling]     3453     2093    1
#> pred[15: Self-help]                  3343     2338    1
#> 
#> --------------------------------------------------------------------- Study: 16 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[16: No intervention]        -2.61 0.34 -3.29 -2.82 -2.59 -2.37 -2.00
#> pred[16: Group counselling]      -1.51 0.54 -2.56 -1.87 -1.51 -1.14 -0.45
#> pred[16: Individual counselling] -1.76 0.40 -2.54 -2.02 -1.75 -1.49 -1.00
#> pred[16: Self-help]              -2.11 0.48 -3.06 -2.43 -2.12 -1.79 -1.18
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[16: No intervention]            5527     2630    1
#> pred[16: Group counselling]          3100     3195    1
#> pred[16: Individual counselling]     3122     2972    1
#> pred[16: Self-help]                  3030     2806    1
#> 
#> --------------------------------------------------------------------- Study: 17 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[17: No intervention]        -2.38 0.11 -2.59 -2.45 -2.37 -2.30 -2.17
#> pred[17: Group counselling]      -1.28 0.45 -2.15 -1.59 -1.28 -0.98 -0.38
#> pred[17: Individual counselling] -1.53 0.25 -2.02 -1.70 -1.53 -1.36 -1.04
#> pred[17: Self-help]              -1.88 0.42 -2.70 -2.16 -1.88 -1.62 -1.04
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[17: No intervention]            9007     3072    1
#> pred[17: Group counselling]          2266     2884    1
#> pred[17: Individual counselling]     1662     2164    1
#> pred[17: Self-help]                  2195     2457    1
#> 
#> --------------------------------------------------------------------- Study: 18 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[18: No intervention]        -2.57 0.27 -3.13 -2.75 -2.56 -2.38 -2.06
#> pred[18: Group counselling]      -1.47 0.51 -2.50 -1.82 -1.47 -1.13 -0.46
#> pred[18: Individual counselling] -1.72 0.34 -2.41 -1.94 -1.72 -1.49 -1.06
#> pred[18: Self-help]              -2.08 0.49 -3.01 -2.40 -2.08 -1.76 -1.08
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[18: No intervention]            5688     2706    1
#> pred[18: Group counselling]          2717     3035    1
#> pred[18: Individual counselling]     2587     2872    1
#> pred[18: Self-help]                  2743     2830    1
#> 
#> --------------------------------------------------------------------- Study: 19 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[19: No intervention]        -1.90 0.12 -2.15 -1.98 -1.90 -1.82 -1.66
#> pred[19: Group counselling]      -0.80 0.46 -1.68 -1.11 -0.82 -0.50  0.13
#> pred[19: Individual counselling] -1.05 0.26 -1.54 -1.22 -1.06 -0.88 -0.52
#> pred[19: Self-help]              -1.41 0.42 -2.23 -1.69 -1.41 -1.14 -0.55
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[19: No intervention]            7815     2343    1
#> pred[19: Group counselling]          2428     2810    1
#> pred[19: Individual counselling]     1861     2688    1
#> pred[19: Self-help]                  2345     2502    1
#> 
#> --------------------------------------------------------------------- Study: 20 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[20: No intervention]        -2.81 0.12 -3.06 -2.88 -2.80 -2.72 -2.57
#> pred[20: Group counselling]      -1.71 0.46 -2.58 -2.03 -1.72 -1.40 -0.79
#> pred[20: Individual counselling] -1.96 0.26 -2.45 -2.13 -1.96 -1.79 -1.43
#> pred[20: Self-help]              -2.31 0.42 -3.14 -2.60 -2.31 -2.04 -1.46
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[20: No intervention]            5919     2929    1
#> pred[20: Group counselling]          2332     2955    1
#> pred[20: Individual counselling]     1731     2481    1
#> pred[20: Self-help]                  2287     2680    1
#> 
#> --------------------------------------------------------------------- Study: 21 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[21: No intervention]        -1.11 0.81 -2.73 -1.63 -1.11 -0.59  0.48
#> pred[21: Group counselling]      -0.02 0.87 -1.69 -0.57 -0.02  0.52  1.75
#> pred[21: Individual counselling] -0.27 0.80 -1.84 -0.78 -0.27  0.24  1.33
#> pred[21: Self-help]              -0.62 0.77 -2.15 -1.12 -0.61 -0.12  0.92
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[21: No intervention]            3187     2845    1
#> pred[21: Group counselling]          3713     2941    1
#> pred[21: Individual counselling]     3631     2896    1
#> pred[21: Self-help]                  3921     3016    1
#> 
#> --------------------------------------------------------------------- Study: 22 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[22: No intervention]        -2.40 0.86 -4.19 -2.94 -2.36 -1.83 -0.77
#> pred[22: Group counselling]      -1.30 0.79 -2.91 -1.82 -1.28 -0.76  0.22
#> pred[22: Individual counselling] -1.55 0.84 -3.24 -2.08 -1.52 -0.99  0.06
#> pred[22: Self-help]              -1.90 0.82 -3.55 -2.43 -1.90 -1.36 -0.33
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[22: No intervention]            3242     2826    1
#> pred[22: Group counselling]          4086     2832    1
#> pred[22: Individual counselling]     3843     2846    1
#> pred[22: Self-help]                  4192     3037    1
#> 
#> --------------------------------------------------------------------- Study: 23 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[23: No intervention]        -2.29 0.82 -3.89 -2.82 -2.28 -1.75 -0.73
#> pred[23: Group counselling]      -1.19 0.80 -2.71 -1.71 -1.21 -0.69  0.44
#> pred[23: Individual counselling] -1.44 0.79 -3.00 -1.94 -1.45 -0.92  0.13
#> pred[23: Self-help]              -1.80 0.86 -3.52 -2.34 -1.80 -1.27 -0.07
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[23: No intervention]            3481     2966    1
#> pred[23: Group counselling]          4422     2874    1
#> pred[23: Individual counselling]     4121     3155    1
#> pred[23: Self-help]                  3866     2757    1
#> 
#> --------------------------------------------------------------------- Study: 24 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[24: No intervention]        -2.82 0.85 -4.54 -3.37 -2.80 -2.27 -1.12
#> pred[24: Group counselling]      -1.72 0.84 -3.37 -2.27 -1.74 -1.16 -0.09
#> pred[24: Individual counselling] -1.97 0.83 -3.62 -2.50 -1.97 -1.44 -0.34
#> pred[24: Self-help]              -2.33 0.89 -4.12 -2.89 -2.32 -1.76 -0.58
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[24: No intervention]            3051     2304    1
#> pred[24: Group counselling]          3976     2725    1
#> pred[24: Individual counselling]     3611     2463    1
#> pred[24: Self-help]                  3634     2528    1
#> 

# Predicted probabilities of success in each study in the network
predict(smk_fit_RE, type = "response")
#> ---------------------------------------------------------------------- Study: 1 ---- 
#> 
#>                                 mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[1: No intervention]        0.06 0.02 0.03 0.05 0.06 0.07  0.10     5459
#> pred[1: Group counselling]      0.17 0.07 0.06 0.11 0.15 0.21  0.34     2716
#> pred[1: Individual counselling] 0.13 0.04 0.06 0.10 0.13 0.16  0.23     3184
#> pred[1: Self-help]              0.10 0.05 0.04 0.07 0.09 0.12  0.21     3101
#>                                 Tail_ESS Rhat
#> pred[1: No intervention]            3062    1
#> pred[1: Group counselling]          2750    1
#> pred[1: Individual counselling]     3174    1
#> pred[1: Self-help]                  2815    1
#> 
#> ---------------------------------------------------------------------- Study: 2 ---- 
#> 
#>                                 mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[2: No intervention]        0.09 0.06 0.02 0.04 0.07 0.11  0.24     3119
#> pred[2: Group counselling]      0.21 0.12 0.05 0.12 0.18 0.27  0.50     4038
#> pred[2: Individual counselling] 0.17 0.10 0.04 0.10 0.15 0.22  0.43     3585
#> pred[2: Self-help]              0.13 0.09 0.02 0.07 0.11 0.17  0.36     3796
#>                                 Tail_ESS Rhat
#> pred[2: No intervention]            2737    1
#> pred[2: Group counselling]          2879    1
#> pred[2: Individual counselling]     2946    1
#> pred[2: Self-help]                  2963    1
#> 
#> ---------------------------------------------------------------------- Study: 3 ---- 
#> 
#>                                 mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[3: No intervention]        0.11 0.01 0.08 0.10 0.11 0.11  0.13     7110
#> pred[3: Group counselling]      0.27 0.09 0.13 0.20 0.26 0.32  0.47     2399
#> pred[3: Individual counselling] 0.22 0.04 0.14 0.19 0.22 0.25  0.31     1816
#> pred[3: Self-help]              0.17 0.06 0.08 0.13 0.16 0.20  0.30     2296
#>                                 Tail_ESS Rhat
#> pred[3: No intervention]            2889    1
#> pred[3: Group counselling]          2829    1
#> pred[3: Individual counselling]     2470    1
#> pred[3: Self-help]                  2359    1
#> 
#> ---------------------------------------------------------------------- Study: 4 ---- 
#> 
#>                                 mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[4: No intervention]        0.02 0.01 0.01 0.01 0.02 0.03  0.05     4603
#> pred[4: Group counselling]      0.06 0.04 0.01 0.03 0.05 0.08  0.17     3843
#> pred[4: Individual counselling] 0.05 0.02 0.01 0.03 0.04 0.06  0.11     4775
#> pred[4: Self-help]              0.03 0.02 0.01 0.02 0.03 0.04  0.09     3809
#>                                 Tail_ESS Rhat
#> pred[4: No intervention]            3085    1
#> pred[4: Group counselling]          3196    1
#> pred[4: Individual counselling]     3069    1
#> pred[4: Self-help]                  3018    1
#> 
#> ---------------------------------------------------------------------- Study: 5 ---- 
#> 
#>                                 mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[5: No intervention]        0.10 0.01 0.08 0.10 0.10 0.11  0.13     7616
#> pred[5: Group counselling]      0.27 0.09 0.13 0.20 0.25 0.32  0.47     2390
#> pred[5: Individual counselling] 0.22 0.04 0.14 0.18 0.21 0.24  0.31     1848
#> pred[5: Self-help]              0.17 0.06 0.08 0.13 0.16 0.20  0.31     2358
#>                                 Tail_ESS Rhat
#> pred[5: No intervention]            2897    1
#> pred[5: Group counselling]          2917    1
#> pred[5: Individual counselling]     2331    1
#> pred[5: Self-help]                  2443    1
#> 
#> ---------------------------------------------------------------------- Study: 6 ---- 
#> 
#>                                 mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[6: No intervention]        0.04 0.02 0.01 0.02 0.03 0.05  0.10     3186
#> pred[6: Group counselling]      0.11 0.07 0.02 0.06 0.09 0.15  0.29     3732
#> pred[6: Individual counselling] 0.08 0.05 0.01 0.05 0.08 0.11  0.21     3636
#> pred[6: Self-help]              0.06 0.04 0.01 0.03 0.05 0.08  0.18     3389
#>                                 Tail_ESS Rhat
#> pred[6: No intervention]            2389    1
#> pred[6: Group counselling]          2271    1
#> pred[6: Individual counselling]     2062    1
#> pred[6: Self-help]                  2579    1
#> 
#> ---------------------------------------------------------------------- Study: 7 ---- 
#> 
#>                                 mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[7: No intervention]        0.05 0.02 0.02 0.04 0.05 0.06  0.10     4277
#> pred[7: Group counselling]      0.14 0.07 0.04 0.09 0.13 0.18  0.31     3663
#> pred[7: Individual counselling] 0.11 0.04 0.04 0.08 0.10 0.14  0.21     4041
#> pred[7: Self-help]              0.08 0.04 0.02 0.05 0.08 0.11  0.19     3428
#>                                 Tail_ESS Rhat
#> pred[7: No intervention]            2474    1
#> pred[7: Group counselling]          3034    1
#> pred[7: Individual counselling]     2835    1
#> pred[7: Self-help]                  2822    1
#> 
#> ---------------------------------------------------------------------- Study: 8 ---- 
#> 
#>                                 mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[8: No intervention]        0.07 0.04 0.02 0.04 0.07 0.09  0.16     3259
#> pred[8: Group counselling]      0.19 0.10 0.04 0.11 0.17 0.25  0.43     3530
#> pred[8: Individual counselling] 0.15 0.07 0.04 0.10 0.14 0.19  0.32     3569
#> pred[8: Self-help]              0.12 0.07 0.02 0.07 0.10 0.15  0.28     3278
#>                                 Tail_ESS Rhat
#> pred[8: No intervention]            2393    1
#> pred[8: Group counselling]          2545    1
#> pred[8: Individual counselling]     2674    1
#> pred[8: Self-help]                  2353    1
#> 
#> ---------------------------------------------------------------------- Study: 9 ---- 
#> 
#>                                 mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[9: No intervention]        0.14 0.05 0.06 0.11 0.14 0.17  0.25     4987
#> pred[9: Group counselling]      0.33 0.12 0.13 0.24 0.32 0.41  0.61     3072
#> pred[9: Individual counselling] 0.28 0.09 0.13 0.22 0.27 0.33  0.46     3661
#> pred[9: Self-help]              0.22 0.10 0.08 0.15 0.21 0.28  0.44     3430
#>                                 Tail_ESS Rhat
#> pred[9: No intervention]            2966    1
#> pred[9: Group counselling]          3111    1
#> pred[9: Individual counselling]     3075    1
#> pred[9: Self-help]                  3078    1
#> 
#> --------------------------------------------------------------------- Study: 10 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[10: No intervention]        0.11 0.01 0.09 0.10 0.11 0.12  0.14    10047
#> pred[10: Group counselling]      0.28 0.09 0.14 0.22 0.27 0.34  0.48     2317
#> pred[10: Individual counselling] 0.23 0.05 0.15 0.20 0.23 0.26  0.33     1783
#> pred[10: Self-help]              0.18 0.06 0.08 0.14 0.17 0.21  0.32     2167
#>                                  Tail_ESS Rhat
#> pred[10: No intervention]            2876    1
#> pred[10: Group counselling]          2700    1
#> pred[10: Individual counselling]     2349    1
#> pred[10: Self-help]                  2500    1
#> 
#> --------------------------------------------------------------------- Study: 11 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[11: No intervention]        0.03 0.01 0.02 0.02 0.03 0.03  0.04     7508
#> pred[11: Group counselling]      0.08 0.04 0.03 0.05 0.07 0.10  0.17     2672
#> pred[11: Individual counselling] 0.06 0.02 0.03 0.05 0.06 0.07  0.11     2835
#> pred[11: Self-help]              0.05 0.02 0.02 0.03 0.04 0.06  0.09     2565
#>                                  Tail_ESS Rhat
#> pred[11: No intervention]            2858    1
#> pred[11: Group counselling]          2831    1
#> pred[11: Individual counselling]     2942    1
#> pred[11: Self-help]                  2537    1
#> 
#> --------------------------------------------------------------------- Study: 12 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[12: No intervention]        0.10 0.01 0.08 0.09 0.10 0.11  0.12     7199
#> pred[12: Group counselling]      0.25 0.09 0.12 0.19 0.24 0.31  0.46     2348
#> pred[12: Individual counselling] 0.21 0.04 0.13 0.18 0.20 0.23  0.30     1775
#> pred[12: Self-help]              0.16 0.06 0.07 0.12 0.15 0.19  0.30     2268
#>                                  Tail_ESS Rhat
#> pred[12: No intervention]            2335    1
#> pred[12: Group counselling]          2620    1
#> pred[12: Individual counselling]     2447    1
#> pred[12: Self-help]                  2530    1
#> 
#> --------------------------------------------------------------------- Study: 13 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[13: No intervention]        0.07 0.03 0.03 0.05 0.07 0.09  0.13     5330
#> pred[13: Group counselling]      0.19 0.09 0.06 0.12 0.17 0.24  0.41     3021
#> pred[13: Individual counselling] 0.15 0.06 0.06 0.11 0.14 0.18  0.28     3193
#> pred[13: Self-help]              0.11 0.06 0.03 0.07 0.10 0.15  0.27     2969
#>                                  Tail_ESS Rhat
#> pred[13: No intervention]            3090    1
#> pred[13: Group counselling]          3139    1
#> pred[13: Individual counselling]     3270    1
#> pred[13: Self-help]                  2784    1
#> 
#> --------------------------------------------------------------------- Study: 14 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[14: No intervention]        0.08 0.02 0.05 0.07 0.08 0.09  0.12     6185
#> pred[14: Group counselling]      0.22 0.08 0.09 0.16 0.21 0.27  0.41     2502
#> pred[14: Individual counselling] 0.18 0.05 0.10 0.14 0.17 0.21  0.28     2332
#> pred[14: Self-help]              0.14 0.05 0.06 0.10 0.13 0.16  0.27     2418
#>                                  Tail_ESS Rhat
#> pred[14: No intervention]            2365    1
#> pred[14: Group counselling]          2851    1
#> pred[14: Individual counselling]     2532    1
#> pred[14: Self-help]                  2654    1
#> 
#> --------------------------------------------------------------------- Study: 15 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[15: No intervention]        0.08 0.05 0.01 0.04 0.07 0.10  0.19     3171
#> pred[15: Group counselling]      0.19 0.10 0.04 0.12 0.18 0.25  0.43     3559
#> pred[15: Individual counselling] 0.16 0.09 0.03 0.09 0.14 0.21  0.37     3453
#> pred[15: Self-help]              0.12 0.08 0.02 0.06 0.11 0.16  0.31     3343
#>                                  Tail_ESS Rhat
#> pred[15: No intervention]            2049    1
#> pred[15: Group counselling]          2069    1
#> pred[15: Individual counselling]     2093    1
#> pred[15: Self-help]                  2338    1
#> 
#> --------------------------------------------------------------------- Study: 16 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[16: No intervention]        0.07 0.02 0.04 0.06 0.07 0.09  0.12     5527
#> pred[16: Group counselling]      0.19 0.08 0.07 0.13 0.18 0.24  0.39     3100
#> pred[16: Individual counselling] 0.15 0.05 0.07 0.12 0.15 0.18  0.27     3122
#> pred[16: Self-help]              0.12 0.05 0.04 0.08 0.11 0.14  0.23     3030
#>                                  Tail_ESS Rhat
#> pred[16: No intervention]            2630    1
#> pred[16: Group counselling]          3195    1
#> pred[16: Individual counselling]     2972    1
#> pred[16: Self-help]                  2806    1
#> 
#> --------------------------------------------------------------------- Study: 17 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[17: No intervention]        0.09 0.01 0.07 0.08 0.09 0.09  0.10     9007
#> pred[17: Group counselling]      0.23 0.08 0.10 0.17 0.22 0.27  0.41     2266
#> pred[17: Individual counselling] 0.18 0.04 0.12 0.15 0.18 0.20  0.26     1662
#> pred[17: Self-help]              0.14 0.05 0.06 0.10 0.13 0.17  0.26     2195
#>                                  Tail_ESS Rhat
#> pred[17: No intervention]            3072    1
#> pred[17: Group counselling]          2884    1
#> pred[17: Individual counselling]     2164    1
#> pred[17: Self-help]                  2457    1
#> 
#> --------------------------------------------------------------------- Study: 18 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[18: No intervention]        0.07 0.02 0.04 0.06 0.07 0.08  0.11     5688
#> pred[18: Group counselling]      0.20 0.08 0.08 0.14 0.19 0.24  0.39     2717
#> pred[18: Individual counselling] 0.16 0.04 0.08 0.13 0.15 0.18  0.26     2587
#> pred[18: Self-help]              0.12 0.05 0.05 0.08 0.11 0.15  0.25     2743
#>                                  Tail_ESS Rhat
#> pred[18: No intervention]            2706    1
#> pred[18: Group counselling]          3035    1
#> pred[18: Individual counselling]     2872    1
#> pred[18: Self-help]                  2830    1
#> 
#> --------------------------------------------------------------------- Study: 19 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[19: No intervention]        0.13 0.01 0.10 0.12 0.13 0.14  0.16     7815
#> pred[19: Group counselling]      0.32 0.10 0.16 0.25 0.31 0.38  0.53     2428
#> pred[19: Individual counselling] 0.26 0.05 0.18 0.23 0.26 0.29  0.37     1861
#> pred[19: Self-help]              0.20 0.07 0.10 0.16 0.20 0.24  0.36     2345
#>                                  Tail_ESS Rhat
#> pred[19: No intervention]            2343    1
#> pred[19: Group counselling]          2810    1
#> pred[19: Individual counselling]     2688    1
#> pred[19: Self-help]                  2502    1
#> 
#> --------------------------------------------------------------------- Study: 20 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[20: No intervention]        0.06 0.01 0.04 0.05 0.06 0.06  0.07     5919
#> pred[20: Group counselling]      0.16 0.06 0.07 0.12 0.15 0.20  0.31     2332
#> pred[20: Individual counselling] 0.13 0.03 0.08 0.11 0.12 0.14  0.19     1731
#> pred[20: Self-help]              0.10 0.04 0.04 0.07 0.09 0.11  0.19     2287
#>                                  Tail_ESS Rhat
#> pred[20: No intervention]            2929    1
#> pred[20: Group counselling]          2955    1
#> pred[20: Individual counselling]     2481    1
#> pred[20: Self-help]                  2680    1
#> 
#> --------------------------------------------------------------------- Study: 21 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[21: No intervention]        0.27 0.14 0.06 0.16 0.25 0.36  0.62     3187
#> pred[21: Group counselling]      0.50 0.18 0.16 0.36 0.49 0.63  0.85     3713
#> pred[21: Individual counselling] 0.44 0.17 0.14 0.31 0.43 0.56  0.79     3631
#> pred[21: Self-help]              0.37 0.16 0.10 0.25 0.35 0.47  0.71     3921
#>                                  Tail_ESS Rhat
#> pred[21: No intervention]            2845    1
#> pred[21: Group counselling]          2941    1
#> pred[21: Individual counselling]     2896    1
#> pred[21: Self-help]                  3016    1
#> 
#> --------------------------------------------------------------------- Study: 22 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[22: No intervention]        0.11 0.08 0.01 0.05 0.09 0.14  0.32     3242
#> pred[22: Group counselling]      0.24 0.13 0.05 0.14 0.22 0.32  0.56     4086
#> pred[22: Individual counselling] 0.20 0.13 0.04 0.11 0.18 0.27  0.51     3843
#> pred[22: Self-help]              0.16 0.10 0.03 0.08 0.13 0.20  0.42     4192
#>                                  Tail_ESS Rhat
#> pred[22: No intervention]            2826    1
#> pred[22: Group counselling]          2832    1
#> pred[22: Individual counselling]     2846    1
#> pred[22: Self-help]                  3037    1
#> 
#> --------------------------------------------------------------------- Study: 23 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[23: No intervention]        0.11 0.08 0.02 0.06 0.09 0.15  0.33     3481
#> pred[23: Group counselling]      0.26 0.14 0.06 0.15 0.23 0.33  0.61     4422
#> pred[23: Individual counselling] 0.22 0.13 0.05 0.13 0.19 0.28  0.53     4121
#> pred[23: Self-help]              0.17 0.12 0.03 0.09 0.14 0.22  0.48     3866
#>                                  Tail_ESS Rhat
#> pred[23: No intervention]            2966    1
#> pred[23: Group counselling]          2874    1
#> pred[23: Individual counselling]     3155    1
#> pred[23: Self-help]                  2757    1
#> 
#> --------------------------------------------------------------------- Study: 24 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[24: No intervention]        0.07 0.06 0.01 0.03 0.06 0.09  0.25     3051
#> pred[24: Group counselling]      0.18 0.12 0.03 0.09 0.15 0.24  0.48     3976
#> pred[24: Individual counselling] 0.15 0.10 0.03 0.08 0.12 0.19  0.42     3611
#> pred[24: Self-help]              0.11 0.09 0.02 0.05 0.09 0.15  0.36     3634
#>                                  Tail_ESS Rhat
#> pred[24: No intervention]            2304    1
#> pred[24: Group counselling]          2725    1
#> pred[24: Individual counselling]     2463    1
#> pred[24: Self-help]                  2528    1
#> 

# Predicted probabilities in a population with 67 observed events out of 566
# individuals on No Intervention, corresponding to a Beta(67, 566 - 67)
# distribution on the baseline probability of response, using
# `baseline_type = "response"`
(smk_pred_RE <- predict(smk_fit_RE,
                        baseline = distr(qbeta, 67, 566 - 67),
                        baseline_type = "response",
                        type = "response"))
#>                              mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[No intervention]        0.12 0.01 0.09 0.11 0.12 0.13  0.15     4260
#> pred[Group counselling]      0.29 0.09 0.14 0.23 0.28 0.35  0.50     2372
#> pred[Individual counselling] 0.24 0.05 0.16 0.21 0.24 0.27  0.35     1763
#> pred[Self-help]              0.19 0.06 0.09 0.14 0.18 0.22  0.34     2209
#>                              Tail_ESS Rhat
#> pred[No intervention]            4099    1
#> pred[Group counselling]          2511    1
#> pred[Individual counselling]     2384    1
#> pred[Self-help]                  2502    1
plot(smk_pred_RE, ref_line = c(0, 1))


# Predicted probabilities in a population with a baseline log odds of
# response on No Intervention given a Normal distribution with mean -2
# and SD 0.13, using `baseline_type = "link"` (the default)
# Note: this is approximately equivalent to the above Beta distribution on
# the baseline probability
(smk_pred_RE2 <- predict(smk_fit_RE,
                         baseline = distr(qnorm, mean = -2, sd = 0.13),
                         type = "response"))
#>                              mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[No intervention]        0.12 0.01 0.10 0.11 0.12 0.13  0.15     3990
#> pred[Group counselling]      0.30 0.09 0.14 0.23 0.29 0.35  0.51     2286
#> pred[Individual counselling] 0.24 0.05 0.16 0.21 0.24 0.27  0.35     1716
#> pred[Self-help]              0.19 0.06 0.09 0.14 0.18 0.22  0.34     2134
#>                              Tail_ESS Rhat
#> pred[No intervention]            3834    1
#> pred[Group counselling]          2811    1
#> pred[Individual counselling]     2417    1
#> pred[Self-help]                  2495    1
plot(smk_pred_RE2, ref_line = c(0, 1))

# }

## Plaque psoriasis ML-NMR
# \donttest{
# Run plaque psoriasis ML-NMR example if not already available
if (!exists("pso_fit")) example("example_pso_mlnmr", run.donttest = TRUE)
# }
# \donttest{
# Predicted probabilities of response in each study in the network
(pso_pred <- predict(pso_fit, type = "response"))
#> ---------------------------------------------------------------- Study: FIXTURE ---- 
#> 
#>                        mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> pred[FIXTURE: PBO]     0.04 0.01 0.03 0.04 0.04 0.05  0.06     4677     3441
#> pred[FIXTURE: ETN]     0.46 0.03 0.41 0.44 0.46 0.47  0.51     9490     3363
#> pred[FIXTURE: IXE_Q2W] 0.89 0.02 0.85 0.88 0.89 0.90  0.92     6830     3624
#> pred[FIXTURE: IXE_Q4W] 0.80 0.03 0.74 0.78 0.80 0.81  0.84     8124     3327
#> pred[FIXTURE: SEC_150] 0.67 0.03 0.62 0.65 0.67 0.69  0.72     9185     2925
#> pred[FIXTURE: SEC_300] 0.77 0.02 0.72 0.75 0.77 0.79  0.81     8407     3040
#>                        Rhat
#> pred[FIXTURE: PBO]        1
#> pred[FIXTURE: ETN]        1
#> pred[FIXTURE: IXE_Q2W]    1
#> pred[FIXTURE: IXE_Q4W]    1
#> pred[FIXTURE: SEC_150]    1
#> pred[FIXTURE: SEC_300]    1
#> 
#> -------------------------------------------------------------- Study: UNCOVER-1 ---- 
#> 
#>                          mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> pred[UNCOVER-1: PBO]     0.06 0.01 0.04 0.05 0.06 0.06  0.07     5876     2979
#> pred[UNCOVER-1: ETN]     0.46 0.03 0.41 0.44 0.46 0.48  0.52     7760     2962
#> pred[UNCOVER-1: IXE_Q2W] 0.90 0.01 0.88 0.89 0.90 0.91  0.92     8093     2960
#> pred[UNCOVER-1: IXE_Q4W] 0.81 0.01 0.78 0.80 0.81 0.82  0.84     9685     3373
#> pred[UNCOVER-1: SEC_150] 0.69 0.04 0.60 0.66 0.69 0.72  0.76     7486     3650
#> pred[UNCOVER-1: SEC_300] 0.78 0.03 0.71 0.76 0.79 0.81  0.85     8262     3302
#>                          Rhat
#> pred[UNCOVER-1: PBO]        1
#> pred[UNCOVER-1: ETN]        1
#> pred[UNCOVER-1: IXE_Q2W]    1
#> pred[UNCOVER-1: IXE_Q4W]    1
#> pred[UNCOVER-1: SEC_150]    1
#> pred[UNCOVER-1: SEC_300]    1
#> 
#> -------------------------------------------------------------- Study: UNCOVER-2 ---- 
#> 
#>                          mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> pred[UNCOVER-2: PBO]     0.05 0.01 0.03 0.04 0.05 0.05  0.06     5391     3642
#> pred[UNCOVER-2: ETN]     0.42 0.02 0.38 0.41 0.42 0.43  0.46     8566     3122
#> pred[UNCOVER-2: IXE_Q2W] 0.88 0.01 0.86 0.87 0.88 0.89  0.91     7080     3089
#> pred[UNCOVER-2: IXE_Q4W] 0.78 0.02 0.75 0.77 0.78 0.79  0.81     9073     3084
#> pred[UNCOVER-2: SEC_150] 0.65 0.04 0.57 0.62 0.65 0.68  0.73     8323     3412
#> pred[UNCOVER-2: SEC_300] 0.75 0.04 0.67 0.73 0.75 0.78  0.82     8105     3358
#>                          Rhat
#> pred[UNCOVER-2: PBO]        1
#> pred[UNCOVER-2: ETN]        1
#> pred[UNCOVER-2: IXE_Q2W]    1
#> pred[UNCOVER-2: IXE_Q4W]    1
#> pred[UNCOVER-2: SEC_150]    1
#> pred[UNCOVER-2: SEC_300]    1
#> 
#> -------------------------------------------------------------- Study: UNCOVER-3 ---- 
#> 
#>                          mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> pred[UNCOVER-3: PBO]     0.08 0.01 0.06 0.07 0.08 0.08  0.10     6426     3541
#> pred[UNCOVER-3: ETN]     0.53 0.02 0.49 0.51 0.53 0.54  0.57    10582     2662
#> pred[UNCOVER-3: IXE_Q2W] 0.93 0.01 0.91 0.92 0.93 0.93  0.94     7502     3363
#> pred[UNCOVER-3: IXE_Q4W] 0.85 0.01 0.83 0.85 0.85 0.86  0.88     9545     3480
#> pred[UNCOVER-3: SEC_150] 0.75 0.04 0.67 0.72 0.75 0.77  0.81     8232     3410
#> pred[UNCOVER-3: SEC_300] 0.83 0.03 0.77 0.81 0.83 0.85  0.88     8617     3078
#>                          Rhat
#> pred[UNCOVER-3: PBO]        1
#> pred[UNCOVER-3: ETN]        1
#> pred[UNCOVER-3: IXE_Q2W]    1
#> pred[UNCOVER-3: IXE_Q4W]    1
#> pred[UNCOVER-3: SEC_150]    1
#> pred[UNCOVER-3: SEC_300]    1
#> 
plot(pso_pred, ref_line = c(0, 1))


# Predicted probabilites of response in a new target population, with means
# and SDs or proportions given by
new_agd_int <- data.frame(
  bsa_mean = 0.6,
  bsa_sd = 0.3,
  prevsys = 0.1,
  psa = 0.2,
  weight_mean = 10,
  weight_sd = 1,
  durnpso_mean = 3,
  durnpso_sd = 1
)

# We need to add integration points to this data frame of new data
# We use the weighted mean correlation matrix computed from the IPD studies
new_agd_int <- add_integration(new_agd_int,
                               durnpso = distr(qgamma, mean = durnpso_mean, sd = durnpso_sd),
                               prevsys = distr(qbern, prob = prevsys),
                               bsa = distr(qlogitnorm, mean = bsa_mean, sd = bsa_sd),
                               weight = distr(qgamma, mean = weight_mean, sd = weight_sd),
                               psa = distr(qbern, prob = psa),
                               cor = pso_net$int_cor,
                               n_int = 64)

# Predicted probabilities of achieving PASI 75 in this target population, given
# a Normal(-1.75, 0.08^2) distribution on the baseline probit-probability of
# response on Placebo (at the reference levels of the covariates), are given by
(pso_pred_new <- predict(pso_fit,
                         type = "response",
                         newdata = new_agd_int,
                         baseline = distr(qnorm, -1.75, 0.08)))
#> ------------------------------------------------------------------ Study: New 1 ---- 
#> 
#>                      mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[New 1: PBO]     0.06 0.02 0.02 0.04 0.06 0.07  0.12     5311     3264    1
#> pred[New 1: ETN]     0.37 0.06 0.26 0.33 0.37 0.41  0.49     6464     3988    1
#> pred[New 1: IXE_Q2W] 0.90 0.03 0.84 0.88 0.90 0.91  0.94     5267     3557    1
#> pred[New 1: IXE_Q4W] 0.81 0.04 0.72 0.78 0.81 0.83  0.87     5391     3340    1
#> pred[New 1: SEC_150] 0.68 0.06 0.56 0.64 0.68 0.72  0.78     5060     3272    1
#> pred[New 1: SEC_300] 0.78 0.05 0.68 0.75 0.78 0.81  0.86     5442     3721    1
#> 
plot(pso_pred_new, ref_line = c(0, 1))

# }

## Progression free survival with newly-diagnosed multiple myeloma
# \donttest{
# Run newly-diagnosed multiple myeloma example if not already available
if (!exists("ndmm_fit")) example("example_ndmm", run.donttest = TRUE)
# }
# \donttest{
# We can produce a range of predictions from models with survival outcomes,
# chosen with the type argument to predict

# Predicted survival probabilities at 5 years
predict(ndmm_fit, type = "survival", times = 5)
#> -------------------------------------------------------------- Study: Attal2012 ---- 
#> 
#>                          .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Attal2012: Pbo, 1]      5 0.19 0.02 0.15 0.18 0.19 0.20  0.23     4999
#> pred[Attal2012: Len, 1]      5 0.38 0.02 0.33 0.36 0.38 0.40  0.43     4774
#> pred[Attal2012: Thal, 1]     5 0.23 0.04 0.16 0.20 0.23 0.25  0.30     4973
#>                          Tail_ESS Rhat
#> pred[Attal2012: Pbo, 1]      3294    1
#> pred[Attal2012: Len, 1]      3079    1
#> pred[Attal2012: Thal, 1]     3596    1
#> 
#> ------------------------------------------------------------ Study: Jackson2019 ---- 
#> 
#>                            .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Jackson2019: Pbo, 1]      5 0.25 0.01 0.23 0.24 0.25 0.26  0.28     4827
#> pred[Jackson2019: Len, 1]      5 0.45 0.01 0.42 0.44 0.45 0.45  0.47     4811
#> pred[Jackson2019: Thal, 1]     5 0.29 0.03 0.23 0.27 0.29 0.31  0.36     5031
#>                            Tail_ESS Rhat
#> pred[Jackson2019: Pbo, 1]      3482    1
#> pred[Jackson2019: Len, 1]      3390    1
#> pred[Jackson2019: Thal, 1]     3328    1
#> 
#> ----------------------------------------------------------- Study: McCarthy2012 ---- 
#> 
#>                             .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[McCarthy2012: Pbo, 1]      5 0.27 0.02 0.22 0.25 0.27 0.28  0.31     4615
#> pred[McCarthy2012: Len, 1]      5 0.46 0.02 0.41 0.44 0.46 0.48  0.51     4491
#> pred[McCarthy2012: Thal, 1]     5 0.31 0.04 0.23 0.28 0.30 0.33  0.38     4514
#>                             Tail_ESS Rhat
#> pred[McCarthy2012: Pbo, 1]      3197    1
#> pred[McCarthy2012: Len, 1]      2917    1
#> pred[McCarthy2012: Thal, 1]     3538    1
#> 
#> ------------------------------------------------------------- Study: Morgan2012 ---- 
#> 
#>                           .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Morgan2012: Pbo, 1]      5 0.24 0.02 0.20 0.22 0.24 0.25  0.28     5264
#> pred[Morgan2012: Len, 1]      5 0.43 0.03 0.38 0.41 0.43 0.45  0.49     5645
#> pred[Morgan2012: Thal, 1]     5 0.28 0.02 0.24 0.26 0.28 0.29  0.32     4485
#>                           Tail_ESS Rhat
#> pred[Morgan2012: Pbo, 1]      3410    1
#> pred[Morgan2012: Len, 1]      3708    1
#> pred[Morgan2012: Thal, 1]     3348    1
#> 
#> ------------------------------------------------------------ Study: Palumbo2014 ---- 
#> 
#>                            .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Palumbo2014: Pbo, 1]      5 0.20 0.03 0.14 0.18 0.20 0.22  0.26     5738
#> pred[Palumbo2014: Len, 1]      5 0.39 0.03 0.32 0.36 0.38 0.41  0.46     5639
#> pred[Palumbo2014: Thal, 1]     5 0.23 0.04 0.16 0.20 0.23 0.26  0.32     5773
#>                            Tail_ESS Rhat
#> pred[Palumbo2014: Pbo, 1]      3225    1
#> pred[Palumbo2014: Len, 1]      2974    1
#> pred[Palumbo2014: Thal, 1]     3825    1
#> 

# Survival curves
plot(predict(ndmm_fit, type = "survival"))


# Hazard curves
# Here we specify a vector of times to avoid attempting to plot infinite
# hazards for some studies at t=0
plot(predict(ndmm_fit, type = "hazard", times = seq(0.001, 6, length.out = 50)))


# Cumulative hazard curves
plot(predict(ndmm_fit, type = "cumhaz"))


# Survival time quantiles and median survival
predict(ndmm_fit, type = "quantile", quantiles = c(0.2, 0.5, 0.8))
#> -------------------------------------------------------------- Study: Attal2012 ---- 
#> 
#>                            mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Attal2012: Pbo, 0.2]  1.07 0.07 0.93 1.02 1.07 1.12  1.21     4954
#> pred[Attal2012: Pbo, 0.5]  2.56 0.12 2.34 2.48 2.55 2.63  2.79     4899
#> pred[Attal2012: Pbo, 0.8]  4.90 0.25 4.45 4.72 4.88 5.05  5.42     5027
#> pred[Attal2012: Len, 0.2]  1.61 0.09 1.44 1.55 1.61 1.67  1.80     5248
#> pred[Attal2012: Len, 0.5]  3.87 0.19 3.53 3.74 3.86 3.99  4.25     4867
#> pred[Attal2012: Len, 0.8]  7.41 0.46 6.60 7.09 7.38 7.70  8.42     4882
#> pred[Attal2012: Thal, 0.2] 1.17 0.11 0.97 1.09 1.16 1.24  1.39     5202
#> pred[Attal2012: Thal, 0.5] 2.79 0.22 2.39 2.64 2.77 2.94  3.27     4842
#> pred[Attal2012: Thal, 0.8] 5.35 0.45 4.54 5.03 5.31 5.64  6.32     4981
#>                            Tail_ESS Rhat
#> pred[Attal2012: Pbo, 0.2]      3292    1
#> pred[Attal2012: Pbo, 0.5]      3596    1
#> pred[Attal2012: Pbo, 0.8]      3246    1
#> pred[Attal2012: Len, 0.2]      3576    1
#> pred[Attal2012: Len, 0.5]      2894    1
#> pred[Attal2012: Len, 0.8]      3326    1
#> pred[Attal2012: Thal, 0.2]     3401    1
#> pred[Attal2012: Thal, 0.5]     3535    1
#> pred[Attal2012: Thal, 0.8]     3596    1
#> 
#> ------------------------------------------------------------ Study: Jackson2019 ---- 
#> 
#>                               mean   sd 2.5%   25%   50%   75% 97.5% Bulk_ESS
#> pred[Jackson2019: Pbo, 0.2]   0.71 0.04 0.63  0.68  0.71  0.73  0.79     4694
#> pred[Jackson2019: Pbo, 0.5]   2.39 0.10 2.20  2.32  2.38  2.45  2.58     4603
#> pred[Jackson2019: Pbo, 0.8]   5.89 0.24 5.43  5.72  5.88  6.04  6.38     4886
#> pred[Jackson2019: Len, 0.2]   1.26 0.06 1.14  1.22  1.26  1.30  1.38     5558
#> pred[Jackson2019: Len, 0.5]   4.24 0.16 3.94  4.13  4.24  4.35  4.57     4941
#> pred[Jackson2019: Len, 0.8]  10.46 0.45 9.65 10.14 10.45 10.76 11.41     4479
#> pred[Jackson2019: Thal, 0.2]  0.80 0.09 0.65  0.74  0.80  0.86  0.98     4968
#> pred[Jackson2019: Thal, 0.5]  2.70 0.27 2.22  2.51  2.68  2.87  3.28     4984
#> pred[Jackson2019: Thal, 0.8]  6.66 0.68 5.47  6.17  6.61  7.09  8.12     5067
#>                              Tail_ESS Rhat
#> pred[Jackson2019: Pbo, 0.2]      2833    1
#> pred[Jackson2019: Pbo, 0.5]      3175    1
#> pred[Jackson2019: Pbo, 0.8]      3461    1
#> pred[Jackson2019: Len, 0.2]      3267    1
#> pred[Jackson2019: Len, 0.5]      3382    1
#> pred[Jackson2019: Len, 0.8]      3465    1
#> pred[Jackson2019: Thal, 0.2]     3265    1
#> pred[Jackson2019: Thal, 0.5]     3252    1
#> pred[Jackson2019: Thal, 0.8]     3299    1
#> 
#> ----------------------------------------------------------- Study: McCarthy2012 ---- 
#> 
#>                               mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[McCarthy2012: Pbo, 0.2]  1.26 0.10 1.07 1.19 1.26 1.32  1.46     4641
#> pred[McCarthy2012: Pbo, 0.5]  3.03 0.16 2.73 2.92 3.02 3.13  3.34     4610
#> pred[McCarthy2012: Pbo, 0.8]  5.82 0.32 5.27 5.60 5.80 6.03  6.50     4631
#> pred[McCarthy2012: Len, 0.2]  1.91 0.12 1.67 1.82 1.91 1.99  2.15     4876
#> pred[McCarthy2012: Len, 0.5]  4.59 0.24 4.16 4.43 4.58 4.75  5.07     4498
#> pred[McCarthy2012: Len, 0.8]  8.83 0.58 7.81 8.42 8.80 9.20 10.10     4493
#> pred[McCarthy2012: Thal, 0.2] 1.38 0.14 1.12 1.28 1.37 1.46  1.66     4789
#> pred[McCarthy2012: Thal, 0.5] 3.31 0.28 2.81 3.12 3.30 3.49  3.88     4643
#> pred[McCarthy2012: Thal, 0.8] 6.36 0.56 5.39 5.98 6.31 6.72  7.56     4400
#>                               Tail_ESS Rhat
#> pred[McCarthy2012: Pbo, 0.2]      2628    1
#> pred[McCarthy2012: Pbo, 0.5]      3018    1
#> pred[McCarthy2012: Pbo, 0.8]      3040    1
#> pred[McCarthy2012: Len, 0.2]      3479    1
#> pred[McCarthy2012: Len, 0.5]      2917    1
#> pred[McCarthy2012: Len, 0.8]      3047    1
#> pred[McCarthy2012: Thal, 0.2]     2734    1
#> pred[McCarthy2012: Thal, 0.5]     3336    1
#> pred[McCarthy2012: Thal, 0.8]     3542    1
#> 
#> ------------------------------------------------------------- Study: Morgan2012 ---- 
#> 
#>                              mean   sd 2.5%  25%   50%   75% 97.5% Bulk_ESS
#> pred[Morgan2012: Pbo, 0.2]   0.61 0.05 0.51 0.57  0.60  0.64  0.72     4854
#> pred[Morgan2012: Pbo, 0.5]   2.20 0.15 1.91 2.09  2.19  2.30  2.50     4824
#> pred[Morgan2012: Pbo, 0.8]   5.73 0.42 4.97 5.43  5.71  5.99  6.61     5305
#> pred[Morgan2012: Len, 0.2]   1.12 0.10 0.93 1.05  1.11  1.18  1.33     5002
#> pred[Morgan2012: Len, 0.5]   4.05 0.36 3.41 3.80  4.03  4.27  4.81     5631
#> pred[Morgan2012: Len, 0.8]  10.57 1.05 8.72 9.83 10.49 11.22 12.85     5898
#> pred[Morgan2012: Thal, 0.2]  0.69 0.06 0.57 0.65  0.69  0.73  0.81     5187
#> pred[Morgan2012: Thal, 0.5]  2.49 0.18 2.17 2.37  2.49  2.61  2.84     4500
#> pred[Morgan2012: Thal, 0.8]  6.50 0.48 5.65 6.17  6.47  6.82  7.52     4509
#>                             Tail_ESS Rhat
#> pred[Morgan2012: Pbo, 0.2]      3061    1
#> pred[Morgan2012: Pbo, 0.5]      3444    1
#> pred[Morgan2012: Pbo, 0.8]      3374    1
#> pred[Morgan2012: Len, 0.2]      3653    1
#> pred[Morgan2012: Len, 0.5]      3633    1
#> pred[Morgan2012: Len, 0.8]      3547    1
#> pred[Morgan2012: Thal, 0.2]     3405    1
#> pred[Morgan2012: Thal, 0.5]     3641    1
#> pred[Morgan2012: Thal, 0.8]     3328    1
#> 
#> ------------------------------------------------------------ Study: Palumbo2014 ---- 
#> 
#>                              mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Palumbo2014: Pbo, 0.2]  0.71 0.09 0.53 0.65 0.71 0.77  0.90     5097
#> pred[Palumbo2014: Pbo, 0.5]  2.16 0.19 1.81 2.03 2.15 2.29  2.56     5566
#> pred[Palumbo2014: Pbo, 0.8]  4.97 0.47 4.15 4.64 4.93 5.27  6.04     5767
#> pred[Palumbo2014: Len, 0.2]  1.20 0.13 0.95 1.11 1.20 1.29  1.47     5446
#> pred[Palumbo2014: Len, 0.5]  3.68 0.33 3.10 3.44 3.65 3.88  4.39     5753
#> pred[Palumbo2014: Len, 0.8]  8.47 1.00 6.83 7.76 8.37 9.04 10.78     5549
#> pred[Palumbo2014: Thal, 0.2] 0.80 0.12 0.58 0.71 0.79 0.87  1.04     5070
#> pred[Palumbo2014: Thal, 0.5] 2.42 0.29 1.90 2.21 2.41 2.62  3.03     4800
#> pred[Palumbo2014: Thal, 0.8] 5.57 0.73 4.36 5.05 5.51 6.04  7.19     5792
#>                              Tail_ESS Rhat
#> pred[Palumbo2014: Pbo, 0.2]      2587    1
#> pred[Palumbo2014: Pbo, 0.5]      3504    1
#> pred[Palumbo2014: Pbo, 0.8]      3093    1
#> pred[Palumbo2014: Len, 0.2]      3303    1
#> pred[Palumbo2014: Len, 0.5]      3293    1
#> pred[Palumbo2014: Len, 0.8]      2947    1
#> pred[Palumbo2014: Thal, 0.2]     2837    1
#> pred[Palumbo2014: Thal, 0.5]     3698    1
#> pred[Palumbo2014: Thal, 0.8]     3633    1
#> 
plot(predict(ndmm_fit, type = "median"))


# Mean survival time
predict(ndmm_fit, type = "mean")
#> -------------------------------------------------------------- Study: Attal2012 ---- 
#> 
#>                       mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> pred[Attal2012: Pbo]  3.14 0.15 2.87 3.03 3.13 3.23  3.45     4984     3312
#> pred[Attal2012: Len]  4.75 0.27 4.26 4.55 4.73 4.92  5.34     4860     3216
#> pred[Attal2012: Thal] 3.43 0.28 2.92 3.23 3.40 3.61  4.03     4990     3692
#>                       Rhat
#> pred[Attal2012: Pbo]     1
#> pred[Attal2012: Len]     1
#> pred[Attal2012: Thal]    1
#> 
#> ------------------------------------------------------------ Study: Jackson2019 ---- 
#> 
#>                         mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> pred[Jackson2019: Pbo]  3.65 0.15 3.36 3.55 3.65 3.75  3.96     4885     3460
#> pred[Jackson2019: Len]  6.49 0.28 5.98 6.29 6.48 6.67  7.07     4480     3497
#> pred[Jackson2019: Thal] 4.13 0.42 3.39 3.83 4.10 4.40  5.03     5062     3299
#>                         Rhat
#> pred[Jackson2019: Pbo]     1
#> pred[Jackson2019: Len]     1
#> pred[Jackson2019: Thal]    1
#> 
#> ----------------------------------------------------------- Study: McCarthy2012 ---- 
#> 
#>                          mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> pred[McCarthy2012: Pbo]  3.73 0.19 3.38 3.59 3.71 3.85  4.13     4611     3175
#> pred[McCarthy2012: Len]  5.65 0.34 5.05 5.41 5.63 5.87  6.39     4462     2907
#> pred[McCarthy2012: Thal] 4.07 0.35 3.47 3.83 4.04 4.29  4.81     4389     3427
#>                          Rhat
#> pred[McCarthy2012: Pbo]     1
#> pred[McCarthy2012: Len]     1
#> pred[McCarthy2012: Thal]    1
#> 
#> ------------------------------------------------------------- Study: Morgan2012 ---- 
#> 
#>                        mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> pred[Morgan2012: Pbo]  3.55 0.26 3.08 3.37 3.54 3.72  4.11     5319     3345
#> pred[Morgan2012: Len]  6.56 0.66 5.41 6.10 6.51 6.97  7.99     5919     3615
#> pred[Morgan2012: Thal] 4.04 0.30 3.50 3.83 4.02 4.23  4.67     4523     3389
#>                        Rhat
#> pred[Morgan2012: Pbo]     1
#> pred[Morgan2012: Len]     1
#> pred[Morgan2012: Thal]    1
#> 
#> ------------------------------------------------------------ Study: Palumbo2014 ---- 
#> 
#>                         mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> pred[Palumbo2014: Pbo]  3.10 0.29 2.59 2.89 3.07 3.28  3.75     5813     3069
#> pred[Palumbo2014: Len]  5.27 0.61 4.28 4.84 5.21 5.62  6.70     5637     2903
#> pred[Palumbo2014: Thal] 3.47 0.45 2.72 3.15 3.43 3.76  4.47     5783     3696
#>                         Rhat
#> pred[Palumbo2014: Pbo]     1
#> pred[Palumbo2014: Len]     1
#> pred[Palumbo2014: Thal]    1
#> 

# Restricted mean survival time
# By default, the time horizon is the shortest follow-up time in the network
predict(ndmm_fit, type = "rmst")
#> -------------------------------------------------------------- Study: Attal2012 ---- 
#> 
#>                       .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Attal2012: Pbo]   4.01 2.49 0.06 2.37 2.45 2.49 2.53  2.62     4893
#> pred[Attal2012: Len]   4.01 2.99 0.05 2.89 2.96 2.99 3.03  3.09     4979
#> pred[Attal2012: Thal]  4.01 2.60 0.10 2.40 2.54 2.60 2.68  2.81     4776
#>                       Tail_ESS Rhat
#> pred[Attal2012: Pbo]      3692    1
#> pred[Attal2012: Len]      3500    1
#> pred[Attal2012: Thal]     3471    1
#> 
#> ------------------------------------------------------------ Study: Jackson2019 ---- 
#> 
#>                         .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Jackson2019: Pbo]   4.01 2.36 0.04 2.27 2.33 2.36 2.39  2.44     4612
#> pred[Jackson2019: Len]   4.01 2.91 0.03 2.84 2.88 2.91 2.93  2.97     5385
#> pred[Jackson2019: Thal]  4.01 2.48 0.10 2.28 2.41 2.48 2.55  2.68     5057
#>                         Tail_ESS Rhat
#> pred[Jackson2019: Pbo]      3123    1
#> pred[Jackson2019: Len]      3644    1
#> pred[Jackson2019: Thal]     3226    1
#> 
#> ----------------------------------------------------------- Study: McCarthy2012 ---- 
#> 
#>                          .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[McCarthy2012: Pbo]   4.01 2.71 0.07 2.57 2.66 2.71 2.76  2.84     4595
#> pred[McCarthy2012: Len]   4.01 3.16 0.05 3.05 3.12 3.16 3.19  3.26     4849
#> pred[McCarthy2012: Thal]  4.01 2.81 0.10 2.61 2.75 2.81 2.88  3.01     4782
#>                          Tail_ESS Rhat
#> pred[McCarthy2012: Pbo]      3137    1
#> pred[McCarthy2012: Len]      3643    1
#> pred[McCarthy2012: Thal]     3036    1
#> 
#> ------------------------------------------------------------- Study: Morgan2012 ---- 
#> 
#>                        .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Morgan2012: Pbo]   4.01 2.26 0.07 2.12 2.21 2.26 2.31  2.40     4832
#> pred[Morgan2012: Len]   4.01 2.83 0.07 2.69 2.79 2.83 2.88  2.97     5362
#> pred[Morgan2012: Thal]  4.01 2.39 0.07 2.25 2.34 2.39 2.44  2.53     4573
#>                        Tail_ESS Rhat
#> pred[Morgan2012: Pbo]      3400    1
#> pred[Morgan2012: Len]      3526    1
#> pred[Morgan2012: Thal]     3609    1
#> 
#> ------------------------------------------------------------ Study: Palumbo2014 ---- 
#> 
#>                         .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Palumbo2014: Pbo]   4.01 2.25 0.10 2.05 2.19 2.25 2.32  2.46     5612
#> pred[Palumbo2014: Len]   4.01 2.82 0.08 2.65 2.76 2.82 2.87  2.98     5752
#> pred[Palumbo2014: Thal]  4.01 2.38 0.14 2.11 2.28 2.38 2.48  2.64     4851
#>                         Tail_ESS Rhat
#> pred[Palumbo2014: Pbo]      3350    1
#> pred[Palumbo2014: Len]      3505    1
#> pred[Palumbo2014: Thal]     3895    1
#> 

# An alternative restriction time can be set using the times argument
predict(ndmm_fit, type = "rmst", times = 5)  # 5-year RMST
#> -------------------------------------------------------------- Study: Attal2012 ---- 
#> 
#>                       .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Attal2012: Pbo]      5 2.73 0.08 2.57 2.67 2.72 2.78  2.89     4958
#> pred[Attal2012: Len]      5 3.41 0.07 3.27 3.36 3.41 3.46  3.55     4850
#> pred[Attal2012: Thal]     5 2.88 0.14 2.61 2.78 2.87 2.97  3.15     4859
#>                       Tail_ESS Rhat
#> pred[Attal2012: Pbo]      3534    1
#> pred[Attal2012: Len]      3265    1
#> pred[Attal2012: Thal]     3619    1
#> 
#> ------------------------------------------------------------ Study: Jackson2019 ---- 
#> 
#>                         .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Jackson2019: Pbo]      5 2.64 0.06 2.53 2.60 2.64 2.68  2.75     4617
#> pred[Jackson2019: Len]      5 3.38 0.05 3.29 3.35 3.38 3.41  3.47     5277
#> pred[Jackson2019: Thal]     5 2.80 0.14 2.54 2.71 2.80 2.90  3.07     4984
#>                         Tail_ESS Rhat
#> pred[Jackson2019: Pbo]      3190    1
#> pred[Jackson2019: Len]      3512    1
#> pred[Jackson2019: Thal]     3297    1
#> 
#> ----------------------------------------------------------- Study: McCarthy2012 ---- 
#> 
#>                          .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[McCarthy2012: Pbo]      5 3.02 0.09 2.85 2.96 3.02 3.08  3.19     4608
#> pred[McCarthy2012: Len]      5 3.66 0.07 3.52 3.61 3.66 3.71  3.79     4787
#> pred[McCarthy2012: Thal]     5 3.16 0.14 2.89 3.07 3.16 3.26  3.43     4720
#>                          Tail_ESS Rhat
#> pred[McCarthy2012: Pbo]      3204    1
#> pred[McCarthy2012: Len]      3735    1
#> pred[McCarthy2012: Thal]     3270    1
#> 
#> ------------------------------------------------------------- Study: Morgan2012 ---- 
#> 
#>                        .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Morgan2012: Pbo]      5 2.53 0.09 2.35 2.47 2.53 2.59  2.71     4885
#> pred[Morgan2012: Len]      5 3.29 0.10 3.10 3.23 3.29 3.36  3.48     5451
#> pred[Morgan2012: Thal]     5 2.70 0.09 2.52 2.63 2.70 2.76  2.87     4518
#>                        Tail_ESS Rhat
#> pred[Morgan2012: Pbo]      3476    1
#> pred[Morgan2012: Len]      3616    1
#> pred[Morgan2012: Thal]     3750    1
#> 
#> ------------------------------------------------------------ Study: Palumbo2014 ---- 
#> 
#>                         .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Palumbo2014: Pbo]      5 2.48 0.13 2.23 2.40 2.48 2.57  2.74     5701
#> pred[Palumbo2014: Len]      5 3.24 0.11 3.01 3.16 3.24 3.31  3.46     5777
#> pred[Palumbo2014: Thal]     5 2.65 0.18 2.30 2.52 2.65 2.77  2.99     4927
#>                         Tail_ESS Rhat
#> pred[Palumbo2014: Pbo]      3489    1
#> pred[Palumbo2014: Len]      3300    1
#> pred[Palumbo2014: Thal]     3611    1
#> 
# }
```
