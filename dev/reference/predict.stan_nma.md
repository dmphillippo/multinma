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
#> pred[1: No intervention]        -2.78 0.32 -3.44 -2.99 -2.78 -2.56 -2.20
#> pred[1: Group counselling]      -1.68 0.51 -2.68 -2.02 -1.69 -1.34 -0.65
#> pred[1: Individual counselling] -1.95 0.38 -2.70 -2.20 -1.94 -1.70 -1.19
#> pred[1: Self-help]              -2.28 0.49 -3.22 -2.60 -2.28 -1.95 -1.31
#>                                 Bulk_ESS Tail_ESS Rhat
#> pred[1: No intervention]            4313     2948    1
#> pred[1: Group counselling]          2289     2361    1
#> pred[1: Individual counselling]     2327     2898    1
#> pred[1: Self-help]                  2622     2884    1
#> 
#> ---------------------------------------------------------------------- Study: 2 ---- 
#> 
#>                                  mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[2: No intervention]        -2.62 0.79 -4.21 -3.14 -2.61 -2.10 -1.09
#> pred[2: Group counselling]      -1.52 0.78 -3.04 -2.02 -1.52 -1.03  0.06
#> pred[2: Individual counselling] -1.78 0.76 -3.30 -2.28 -1.77 -1.28 -0.30
#> pred[2: Self-help]              -2.11 0.78 -3.69 -2.61 -2.11 -1.60 -0.60
#>                                 Bulk_ESS Tail_ESS Rhat
#> pred[2: No intervention]            2500     2388    1
#> pred[2: Group counselling]          2969     2221    1
#> pred[2: Individual counselling]     2950     2284    1
#> pred[2: Self-help]                  3038     2304    1
#> 
#> ---------------------------------------------------------------------- Study: 3 ---- 
#> 
#>                                  mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[3: No intervention]        -2.14 0.12 -2.38 -2.22 -2.14 -2.06 -1.91
#> pred[3: Group counselling]      -1.04 0.45 -1.93 -1.34 -1.05 -0.75 -0.12
#> pred[3: Individual counselling] -1.31 0.26 -1.82 -1.48 -1.30 -1.14 -0.77
#> pred[3: Self-help]              -1.64 0.41 -2.44 -1.90 -1.64 -1.37 -0.80
#>                                 Bulk_ESS Tail_ESS Rhat
#> pred[3: No intervention]            7864     2900    1
#> pred[3: Group counselling]          2026     2286    1
#> pred[3: Individual counselling]     1527     2217    1
#> pred[3: Self-help]                  2099     2483    1
#> 
#> ---------------------------------------------------------------------- Study: 4 ---- 
#> 
#>                                  mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[4: No intervention]        -4.05 0.57 -5.22 -4.41 -4.01 -3.65 -3.07
#> pred[4: Group counselling]      -2.95 0.70 -4.36 -3.41 -2.93 -2.46 -1.66
#> pred[4: Individual counselling] -3.22 0.58 -4.39 -3.59 -3.18 -2.82 -2.17
#> pred[4: Self-help]              -3.55 0.68 -4.95 -3.98 -3.52 -3.08 -2.29
#>                                 Bulk_ESS Tail_ESS Rhat
#> pred[4: No intervention]            4151     3104    1
#> pred[4: Group counselling]          3284     2997    1
#> pred[4: Individual counselling]     3849     3098    1
#> pred[4: Self-help]                  3333     2765    1
#> 
#> ---------------------------------------------------------------------- Study: 5 ---- 
#> 
#>                                  mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[5: No intervention]        -2.16 0.14 -2.43 -2.25 -2.15 -2.06 -1.89
#> pred[5: Group counselling]      -1.05 0.45 -1.94 -1.35 -1.06 -0.77 -0.11
#> pred[5: Individual counselling] -1.32 0.27 -1.85 -1.50 -1.32 -1.14 -0.78
#> pred[5: Self-help]              -1.65 0.41 -2.43 -1.92 -1.65 -1.38 -0.78
#>                                 Bulk_ESS Tail_ESS Rhat
#> pred[5: No intervention]            6306     2650    1
#> pred[5: Group counselling]          2049     2448    1
#> pred[5: Individual counselling]     1578     2537    1
#> pred[5: Self-help]                  2164     2435    1
#> 
#> ---------------------------------------------------------------------- Study: 6 ---- 
#> 
#>                                  mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[6: No intervention]        -3.38 0.72 -4.92 -3.84 -3.33 -2.87 -2.14
#> pred[6: Group counselling]      -2.28 0.79 -3.92 -2.80 -2.25 -1.73 -0.80
#> pred[6: Individual counselling] -2.55 0.71 -4.06 -3.00 -2.50 -2.04 -1.28
#> pred[6: Self-help]              -2.87 0.79 -4.55 -3.37 -2.82 -2.34 -1.50
#>                                 Bulk_ESS Tail_ESS Rhat
#> pred[6: No intervention]            3361     2926    1
#> pred[6: Group counselling]          3550     2843    1
#> pred[6: Individual counselling]     3770     3164    1
#> pred[6: Self-help]                  3101     2944    1
#> 
#> ---------------------------------------------------------------------- Study: 7 ---- 
#> 
#>                                  mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[7: No intervention]        -3.01 0.45 -3.99 -3.28 -2.98 -2.70 -2.23
#> pred[7: Group counselling]      -1.91 0.60 -3.13 -2.29 -1.89 -1.51 -0.78
#> pred[7: Individual counselling] -2.18 0.47 -3.20 -2.47 -2.15 -1.85 -1.32
#> pred[7: Self-help]              -2.50 0.58 -3.74 -2.86 -2.47 -2.12 -1.42
#>                                 Bulk_ESS Tail_ESS Rhat
#> pred[7: No intervention]            3286     1879    1
#> pred[7: Group counselling]          2747     2522    1
#> pred[7: Individual counselling]     2454     2070    1
#> pred[7: Self-help]                  2471     2343    1
#> 
#> ---------------------------------------------------------------------- Study: 8 ---- 
#> 
#>                                  mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[8: No intervention]        -2.68 0.58 -3.94 -3.03 -2.63 -2.28 -1.68
#> pred[8: Group counselling]      -1.58 0.68 -3.01 -2.01 -1.54 -1.13 -0.27
#> pred[8: Individual counselling] -1.85 0.58 -3.08 -2.20 -1.81 -1.45 -0.79
#> pred[8: Self-help]              -2.17 0.68 -3.57 -2.60 -2.14 -1.71 -0.92
#>                                 Bulk_ESS Tail_ESS Rhat
#> pred[8: No intervention]            3183     2640    1
#> pred[8: Group counselling]          3238     2602    1
#> pred[8: Individual counselling]     2916     2196    1
#> pred[8: Self-help]                  2729     2618    1
#> 
#> ---------------------------------------------------------------------- Study: 9 ---- 
#> 
#>                                  mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[9: No intervention]        -1.85 0.42 -2.73 -2.12 -1.83 -1.56 -1.06
#> pred[9: Group counselling]      -0.74 0.59 -1.90 -1.13 -0.74 -0.34  0.41
#> pred[9: Individual counselling] -1.01 0.46 -1.92 -1.31 -1.00 -0.70 -0.14
#> pred[9: Self-help]              -1.34 0.57 -2.47 -1.71 -1.33 -0.96 -0.21
#>                                 Bulk_ESS Tail_ESS Rhat
#> pred[9: No intervention]            5758     2917    1
#> pred[9: Group counselling]          2926     3110    1
#> pred[9: Individual counselling]     3406     2799    1
#> pred[9: Self-help]                  3102     3159    1
#> 
#> --------------------------------------------------------------------- Study: 10 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[10: No intervention]        -2.08 0.12 -2.32 -2.17 -2.08 -2.00 -1.85
#> pred[10: Group counselling]      -0.98 0.45 -1.85 -1.28 -0.98 -0.69 -0.04
#> pred[10: Individual counselling] -1.25 0.26 -1.76 -1.42 -1.25 -1.07 -0.74
#> pred[10: Self-help]              -1.57 0.40 -2.36 -1.83 -1.58 -1.32 -0.72
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[10: No intervention]            8137     2711    1
#> pred[10: Group counselling]          2029     2183    1
#> pred[10: Individual counselling]     1505     2337    1
#> pred[10: Self-help]                  2040     2391    1
#> 
#> --------------------------------------------------------------------- Study: 11 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[11: No intervention]        -3.63 0.24 -4.11 -3.79 -3.62 -3.46 -3.19
#> pred[11: Group counselling]      -2.52 0.49 -3.49 -2.85 -2.52 -2.20 -1.54
#> pred[11: Individual counselling] -2.79 0.33 -3.44 -3.01 -2.79 -2.57 -2.16
#> pred[11: Self-help]              -3.12 0.43 -3.97 -3.41 -3.12 -2.83 -2.26
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[11: No intervention]            6340     2449    1
#> pred[11: Group counselling]          2395     2615    1
#> pred[11: Individual counselling]     2299     2486    1
#> pred[11: Self-help]                  2264     2713    1
#> 
#> --------------------------------------------------------------------- Study: 12 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[12: No intervention]        -2.22 0.13 -2.48 -2.31 -2.22 -2.13 -1.97
#> pred[12: Group counselling]      -1.12 0.45 -2.00 -1.42 -1.13 -0.82 -0.18
#> pred[12: Individual counselling] -1.38 0.27 -1.89 -1.56 -1.38 -1.21 -0.85
#> pred[12: Self-help]              -1.71 0.41 -2.52 -1.98 -1.72 -1.45 -0.85
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[12: No intervention]            7477     3000    1
#> pred[12: Group counselling]          1970     2482    1
#> pred[12: Individual counselling]     1396     2114    1
#> pred[12: Self-help]                  2105     2464    1
#> 
#> --------------------------------------------------------------------- Study: 13 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[13: No intervention]        -2.67 0.44 -3.59 -2.95 -2.64 -2.36 -1.87
#> pred[13: Group counselling]      -1.57 0.61 -2.75 -1.98 -1.57 -1.17 -0.36
#> pred[13: Individual counselling] -1.83 0.47 -2.78 -2.15 -1.83 -1.51 -0.95
#> pred[13: Self-help]              -2.16 0.58 -3.28 -2.56 -2.15 -1.78 -1.05
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[13: No intervention]            4315     3450    1
#> pred[13: Group counselling]          2840     2814    1
#> pred[13: Individual counselling]     3243     3096    1
#> pred[13: Self-help]                  3052     2895    1
#> 
#> --------------------------------------------------------------------- Study: 14 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[14: No intervention]        -2.41 0.23 -2.88 -2.57 -2.40 -2.25 -1.98
#> pred[14: Group counselling]      -1.31 0.48 -2.24 -1.63 -1.31 -0.99 -0.34
#> pred[14: Individual counselling] -1.57 0.32 -2.22 -1.78 -1.57 -1.36 -0.94
#> pred[14: Self-help]              -1.90 0.46 -2.78 -2.20 -1.91 -1.61 -0.98
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[14: No intervention]            6299     3163    1
#> pred[14: Group counselling]          2168     2340    1
#> pred[14: Individual counselling]     2052     2502    1
#> pred[14: Self-help]                  2291     2671    1
#> 
#> --------------------------------------------------------------------- Study: 15 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[15: No intervention]        -2.68 0.74 -4.30 -3.11 -2.61 -2.16 -1.44
#> pred[15: Group counselling]      -1.57 0.72 -3.14 -2.01 -1.52 -1.08 -0.29
#> pred[15: Individual counselling] -1.84 0.75 -3.47 -2.28 -1.78 -1.33 -0.58
#> pred[15: Self-help]              -2.17 0.80 -3.88 -2.66 -2.12 -1.63 -0.77
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[15: No intervention]            2625     2978    1
#> pred[15: Group counselling]          3258     2814    1
#> pred[15: Individual counselling]     2632     2916    1
#> pred[15: Self-help]                  2503     2589    1
#> 
#> --------------------------------------------------------------------- Study: 16 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[16: No intervention]        -2.62 0.34 -3.34 -2.83 -2.60 -2.38 -1.98
#> pred[16: Group counselling]      -1.51 0.54 -2.54 -1.87 -1.52 -1.15 -0.45
#> pred[16: Individual counselling] -1.78 0.42 -2.62 -2.05 -1.77 -1.50 -0.99
#> pred[16: Self-help]              -2.11 0.47 -3.03 -2.42 -2.10 -1.79 -1.19
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[16: No intervention]            5605     3062    1
#> pred[16: Group counselling]          2636     2733    1
#> pred[16: Individual counselling]     2719     2767    1
#> pred[16: Self-help]                  2765     2782    1
#> 
#> --------------------------------------------------------------------- Study: 17 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[17: No intervention]        -2.38 0.11 -2.60 -2.45 -2.37 -2.30 -2.17
#> pred[17: Group counselling]      -1.27 0.45 -2.17 -1.57 -1.28 -1.00 -0.38
#> pred[17: Individual counselling] -1.54 0.26 -2.03 -1.71 -1.54 -1.38 -1.03
#> pred[17: Self-help]              -1.87 0.40 -2.64 -2.12 -1.88 -1.61 -1.03
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[17: No intervention]            6628     3144    1
#> pred[17: Group counselling]          1926     2416    1
#> pred[17: Individual counselling]     1303     2088    1
#> pred[17: Self-help]                  2037     2422    1
#> 
#> --------------------------------------------------------------------- Study: 18 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[18: No intervention]        -2.57 0.27 -3.13 -2.74 -2.56 -2.38 -2.05
#> pred[18: Group counselling]      -1.46 0.52 -2.45 -1.81 -1.48 -1.13 -0.40
#> pred[18: Individual counselling] -1.73 0.35 -2.42 -1.96 -1.74 -1.51 -1.04
#> pred[18: Self-help]              -2.06 0.49 -2.98 -2.37 -2.06 -1.75 -1.07
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[18: No intervention]            5418     2832    1
#> pred[18: Group counselling]          2389     2674    1
#> pred[18: Individual counselling]     2147     2855    1
#> pred[18: Self-help]                  2530     2817    1
#> 
#> --------------------------------------------------------------------- Study: 19 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[19: No intervention]        -1.90 0.13 -2.16 -1.98 -1.90 -1.82 -1.66
#> pred[19: Group counselling]      -0.80 0.45 -1.66 -1.10 -0.81 -0.51  0.15
#> pred[19: Individual counselling] -1.07 0.26 -1.57 -1.24 -1.07 -0.89 -0.55
#> pred[19: Self-help]              -1.39 0.41 -2.20 -1.66 -1.40 -1.13 -0.55
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[19: No intervention]            7447     2687 1.01
#> pred[19: Group counselling]          1991     2244 1.00
#> pred[19: Individual counselling]     1446     2402 1.00
#> pred[19: Self-help]                  2108     2436 1.00
#> 
#> --------------------------------------------------------------------- Study: 20 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[20: No intervention]        -2.80 0.12 -3.05 -2.88 -2.80 -2.71 -2.56
#> pred[20: Group counselling]      -1.70 0.46 -2.58 -2.00 -1.71 -1.41 -0.75
#> pred[20: Individual counselling] -1.96 0.27 -2.49 -2.14 -1.96 -1.79 -1.43
#> pred[20: Self-help]              -2.29 0.41 -3.07 -2.57 -2.30 -2.03 -1.41
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[20: No intervention]            6545     2938    1
#> pred[20: Group counselling]          2008     2302    1
#> pred[20: Individual counselling]     1398     2218    1
#> pred[20: Self-help]                  2078     2465    1
#> 
#> --------------------------------------------------------------------- Study: 21 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[21: No intervention]        -1.13 0.80 -2.79 -1.62 -1.11 -0.61  0.43
#> pred[21: Group counselling]      -0.02 0.85 -1.77 -0.57 -0.02  0.53  1.70
#> pred[21: Individual counselling] -0.29 0.78 -1.91 -0.79 -0.28  0.21  1.25
#> pred[21: Self-help]              -0.62 0.78 -2.19 -1.11 -0.62 -0.12  0.96
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[21: No intervention]            2750     2512    1
#> pred[21: Group counselling]          3259     2640    1
#> pred[21: Individual counselling]     2999     2551    1
#> pred[21: Self-help]                  3608     2639    1
#> 
#> --------------------------------------------------------------------- Study: 22 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[22: No intervention]        -2.43 0.84 -4.10 -2.97 -2.43 -1.88 -0.82
#> pred[22: Group counselling]      -1.33 0.78 -2.85 -1.85 -1.34 -0.82  0.23
#> pred[22: Individual counselling] -1.60 0.83 -3.25 -2.14 -1.59 -1.04  0.02
#> pred[22: Self-help]              -1.92 0.81 -3.53 -2.45 -1.93 -1.39 -0.31
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[22: No intervention]            2535     2416    1
#> pred[22: Group counselling]          3199     2736    1
#> pred[22: Individual counselling]     2714     2544    1
#> pred[22: Self-help]                  3084     2745    1
#> 
#> --------------------------------------------------------------------- Study: 23 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[23: No intervention]        -2.31 0.82 -3.94 -2.84 -2.31 -1.78 -0.70
#> pred[23: Group counselling]      -1.21 0.81 -2.86 -1.73 -1.22 -0.69  0.43
#> pred[23: Individual counselling] -1.48 0.80 -3.07 -1.99 -1.49 -0.96  0.10
#> pred[23: Self-help]              -1.81 0.86 -3.50 -2.38 -1.81 -1.25 -0.13
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[23: No intervention]            2796     2453    1
#> pred[23: Group counselling]          3167     2630    1
#> pred[23: Individual counselling]     3288     2870    1
#> pred[23: Self-help]                  2877     2781    1
#> 
#> --------------------------------------------------------------------- Study: 24 ---- 
#> 
#>                                   mean   sd  2.5%   25%   50%   75% 97.5%
#> pred[24: No intervention]        -2.82 0.86 -4.48 -3.38 -2.79 -2.26 -1.19
#> pred[24: Group counselling]      -1.71 0.84 -3.34 -2.27 -1.72 -1.18 -0.03
#> pred[24: Individual counselling] -1.98 0.84 -3.60 -2.54 -1.98 -1.43 -0.35
#> pred[24: Self-help]              -2.31 0.90 -4.11 -2.91 -2.31 -1.71 -0.55
#>                                  Bulk_ESS Tail_ESS Rhat
#> pred[24: No intervention]            3166     3300    1
#> pred[24: Group counselling]          3842     3185    1
#> pred[24: Individual counselling]     3557     2962    1
#> pred[24: Self-help]                  3386     2660    1
#> 

# Predicted probabilities of success in each study in the network
predict(smk_fit_RE, type = "response")
#> ---------------------------------------------------------------------- Study: 1 ---- 
#> 
#>                                 mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[1: No intervention]        0.06 0.02 0.03 0.05 0.06 0.07  0.10     4313
#> pred[1: Group counselling]      0.17 0.07 0.06 0.12 0.16 0.21  0.34     2289
#> pred[1: Individual counselling] 0.13 0.04 0.06 0.10 0.13 0.15  0.23     2327
#> pred[1: Self-help]              0.10 0.05 0.04 0.07 0.09 0.12  0.21     2622
#>                                 Tail_ESS Rhat
#> pred[1: No intervention]            2948    1
#> pred[1: Group counselling]          2361    1
#> pred[1: Individual counselling]     2898    1
#> pred[1: Self-help]                  2884    1
#> 
#> ---------------------------------------------------------------------- Study: 2 ---- 
#> 
#>                                 mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[2: No intervention]        0.08 0.06 0.01 0.04 0.07 0.11  0.25     2500
#> pred[2: Group counselling]      0.20 0.12 0.05 0.12 0.18 0.26  0.52     2969
#> pred[2: Individual counselling] 0.17 0.10 0.04 0.09 0.14 0.22  0.43     2950
#> pred[2: Self-help]              0.13 0.09 0.02 0.07 0.11 0.17  0.35     3038
#>                                 Tail_ESS Rhat
#> pred[2: No intervention]            2388    1
#> pred[2: Group counselling]          2221    1
#> pred[2: Individual counselling]     2284    1
#> pred[2: Self-help]                  2304    1
#> 
#> ---------------------------------------------------------------------- Study: 3 ---- 
#> 
#>                                 mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[3: No intervention]        0.11 0.01 0.08 0.10 0.11 0.11  0.13     7864
#> pred[3: Group counselling]      0.27 0.09 0.13 0.21 0.26 0.32  0.47     2026
#> pred[3: Individual counselling] 0.22 0.04 0.14 0.19 0.21 0.24  0.32     1527
#> pred[3: Self-help]              0.17 0.06 0.08 0.13 0.16 0.20  0.31     2099
#>                                 Tail_ESS Rhat
#> pred[3: No intervention]            2900    1
#> pred[3: Group counselling]          2286    1
#> pred[3: Individual counselling]     2217    1
#> pred[3: Self-help]                  2483    1
#> 
#> ---------------------------------------------------------------------- Study: 4 ---- 
#> 
#>                                 mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[4: No intervention]        0.02 0.01 0.01 0.01 0.02 0.03  0.04     4151
#> pred[4: Group counselling]      0.06 0.04 0.01 0.03 0.05 0.08  0.16     3284
#> pred[4: Individual counselling] 0.04 0.02 0.01 0.03 0.04 0.06  0.10     3849
#> pred[4: Self-help]              0.03 0.02 0.01 0.02 0.03 0.04  0.09     3333
#>                                 Tail_ESS Rhat
#> pred[4: No intervention]            3104    1
#> pred[4: Group counselling]          2997    1
#> pred[4: Individual counselling]     3098    1
#> pred[4: Self-help]                  2765    1
#> 
#> ---------------------------------------------------------------------- Study: 5 ---- 
#> 
#>                                 mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[5: No intervention]        0.10 0.01 0.08 0.10 0.10 0.11  0.13     6306
#> pred[5: Group counselling]      0.27 0.09 0.13 0.21 0.26 0.32  0.47     2049
#> pred[5: Individual counselling] 0.21 0.04 0.14 0.18 0.21 0.24  0.31     1578
#> pred[5: Self-help]              0.17 0.06 0.08 0.13 0.16 0.20  0.32     2164
#>                                 Tail_ESS Rhat
#> pred[5: No intervention]            2650    1
#> pred[5: Group counselling]          2448    1
#> pred[5: Individual counselling]     2537    1
#> pred[5: Self-help]                  2435    1
#> 
#> ---------------------------------------------------------------------- Study: 6 ---- 
#> 
#>                                 mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[6: No intervention]        0.04 0.03 0.01 0.02 0.03 0.05  0.11     3361
#> pred[6: Group counselling]      0.11 0.08 0.02 0.06 0.10 0.15  0.31     3550
#> pred[6: Individual counselling] 0.09 0.05 0.02 0.05 0.08 0.12  0.22     3770
#> pred[6: Self-help]              0.07 0.05 0.01 0.03 0.06 0.09  0.18     3101
#>                                 Tail_ESS Rhat
#> pred[6: No intervention]            2926    1
#> pred[6: Group counselling]          2843    1
#> pred[6: Individual counselling]     3164    1
#> pred[6: Self-help]                  2944    1
#> 
#> ---------------------------------------------------------------------- Study: 7 ---- 
#> 
#>                                 mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[7: No intervention]        0.05 0.02 0.02 0.04 0.05 0.06  0.10     3286
#> pred[7: Group counselling]      0.14 0.07 0.04 0.09 0.13 0.18  0.31     2747
#> pred[7: Individual counselling] 0.11 0.04 0.04 0.08 0.10 0.14  0.21     2454
#> pred[7: Self-help]              0.09 0.04 0.02 0.05 0.08 0.11  0.19     2471
#>                                 Tail_ESS Rhat
#> pred[7: No intervention]            1879    1
#> pred[7: Group counselling]          2522    1
#> pred[7: Individual counselling]     2070    1
#> pred[7: Self-help]                  2343    1
#> 
#> ---------------------------------------------------------------------- Study: 8 ---- 
#> 
#>                                 mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[8: No intervention]        0.07 0.04 0.02 0.05 0.07 0.09  0.16     3183
#> pred[8: Group counselling]      0.19 0.10 0.05 0.12 0.18 0.24  0.43     3238
#> pred[8: Individual counselling] 0.15 0.07 0.04 0.10 0.14 0.19  0.31     2916
#> pred[8: Self-help]              0.12 0.07 0.03 0.07 0.11 0.15  0.28     2729
#>                                 Tail_ESS Rhat
#> pred[8: No intervention]            2640    1
#> pred[8: Group counselling]          2602    1
#> pred[8: Individual counselling]     2196    1
#> pred[8: Self-help]                  2618    1
#> 
#> ---------------------------------------------------------------------- Study: 9 ---- 
#> 
#>                                 mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[9: No intervention]        0.14 0.05 0.06 0.11 0.14 0.17  0.26     5758
#> pred[9: Group counselling]      0.33 0.12 0.13 0.24 0.32 0.42  0.60     2926
#> pred[9: Individual counselling] 0.28 0.09 0.13 0.21 0.27 0.33  0.47     3406
#> pred[9: Self-help]              0.22 0.09 0.08 0.15 0.21 0.28  0.45     3102
#>                                 Tail_ESS Rhat
#> pred[9: No intervention]            2917    1
#> pred[9: Group counselling]          3110    1
#> pred[9: Individual counselling]     2799    1
#> pred[9: Self-help]                  3159    1
#> 
#> --------------------------------------------------------------------- Study: 10 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[10: No intervention]        0.11 0.01 0.09 0.10 0.11 0.12  0.14     8137
#> pred[10: Group counselling]      0.28 0.09 0.14 0.22 0.27 0.33  0.49     2029
#> pred[10: Individual counselling] 0.23 0.05 0.15 0.19 0.22 0.25  0.32     1505
#> pred[10: Self-help]              0.18 0.06 0.09 0.14 0.17 0.21  0.33     2040
#>                                  Tail_ESS Rhat
#> pred[10: No intervention]            2711    1
#> pred[10: Group counselling]          2183    1
#> pred[10: Individual counselling]     2337    1
#> pred[10: Self-help]                  2391    1
#> 
#> --------------------------------------------------------------------- Study: 11 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[11: No intervention]        0.03 0.01 0.02 0.02 0.03 0.03  0.04     6340
#> pred[11: Group counselling]      0.08 0.04 0.03 0.05 0.07 0.10  0.18     2395
#> pred[11: Individual counselling] 0.06 0.02 0.03 0.05 0.06 0.07  0.10     2299
#> pred[11: Self-help]              0.05 0.02 0.02 0.03 0.04 0.06  0.09     2264
#>                                  Tail_ESS Rhat
#> pred[11: No intervention]            2449    1
#> pred[11: Group counselling]          2615    1
#> pred[11: Individual counselling]     2486    1
#> pred[11: Self-help]                  2713    1
#> 
#> --------------------------------------------------------------------- Study: 12 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[12: No intervention]        0.10 0.01 0.08 0.09 0.10 0.11  0.12     7477
#> pred[12: Group counselling]      0.26 0.08 0.12 0.20 0.25 0.31  0.45     1970
#> pred[12: Individual counselling] 0.20 0.04 0.13 0.17 0.20 0.23  0.30     1396
#> pred[12: Self-help]              0.16 0.06 0.07 0.12 0.15 0.19  0.30     2105
#>                                  Tail_ESS Rhat
#> pred[12: No intervention]            3000    1
#> pred[12: Group counselling]          2482    1
#> pred[12: Individual counselling]     2114    1
#> pred[12: Self-help]                  2464    1
#> 
#> --------------------------------------------------------------------- Study: 13 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[13: No intervention]        0.07 0.03 0.03 0.05 0.07 0.09  0.13     4315
#> pred[13: Group counselling]      0.19 0.09 0.06 0.12 0.17 0.24  0.41     2840
#> pred[13: Individual counselling] 0.15 0.06 0.06 0.10 0.14 0.18  0.28     3243
#> pred[13: Self-help]              0.12 0.06 0.04 0.07 0.10 0.14  0.26     3052
#>                                  Tail_ESS Rhat
#> pred[13: No intervention]            3450    1
#> pred[13: Group counselling]          2814    1
#> pred[13: Individual counselling]     3096    1
#> pred[13: Self-help]                  2895    1
#> 
#> --------------------------------------------------------------------- Study: 14 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[14: No intervention]        0.08 0.02 0.05 0.07 0.08 0.10  0.12     6299
#> pred[14: Group counselling]      0.22 0.08 0.10 0.16 0.21 0.27  0.42     2168
#> pred[14: Individual counselling] 0.18 0.05 0.10 0.14 0.17 0.20  0.28     2052
#> pred[14: Self-help]              0.14 0.06 0.06 0.10 0.13 0.17  0.27     2291
#>                                  Tail_ESS Rhat
#> pred[14: No intervention]            3163    1
#> pred[14: Group counselling]          2340    1
#> pred[14: Individual counselling]     2502    1
#> pred[14: Self-help]                  2671    1
#> 
#> --------------------------------------------------------------------- Study: 15 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[15: No intervention]        0.08 0.05 0.01 0.04 0.07 0.10  0.19     2625
#> pred[15: Group counselling]      0.19 0.10 0.04 0.12 0.18 0.25  0.43     3258
#> pred[15: Individual counselling] 0.16 0.09 0.03 0.09 0.14 0.21  0.36     2632
#> pred[15: Self-help]              0.12 0.08 0.02 0.07 0.11 0.16  0.32     2503
#>                                  Tail_ESS Rhat
#> pred[15: No intervention]            2978    1
#> pred[15: Group counselling]          2814    1
#> pred[15: Individual counselling]     2916    1
#> pred[15: Self-help]                  2589    1
#> 
#> --------------------------------------------------------------------- Study: 16 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[16: No intervention]        0.07 0.02 0.03 0.06 0.07 0.08  0.12     5605
#> pred[16: Group counselling]      0.19 0.08 0.07 0.13 0.18 0.24  0.39     2636
#> pred[16: Individual counselling] 0.15 0.05 0.07 0.11 0.15 0.18  0.27     2719
#> pred[16: Self-help]              0.12 0.05 0.05 0.08 0.11 0.14  0.23     2765
#>                                  Tail_ESS Rhat
#> pred[16: No intervention]            3062    1
#> pred[16: Group counselling]          2733    1
#> pred[16: Individual counselling]     2767    1
#> pred[16: Self-help]                  2782    1
#> 
#> --------------------------------------------------------------------- Study: 17 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[17: No intervention]        0.09 0.01 0.07 0.08 0.09 0.09  0.10     6628
#> pred[17: Group counselling]      0.23 0.08 0.10 0.17 0.22 0.27  0.41     1926
#> pred[17: Individual counselling] 0.18 0.04 0.12 0.15 0.18 0.20  0.26     1303
#> pred[17: Self-help]              0.14 0.05 0.07 0.11 0.13 0.17  0.26     2037
#>                                  Tail_ESS Rhat
#> pred[17: No intervention]            3144    1
#> pred[17: Group counselling]          2416    1
#> pred[17: Individual counselling]     2088    1
#> pred[17: Self-help]                  2422    1
#> 
#> --------------------------------------------------------------------- Study: 18 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[18: No intervention]        0.07 0.02 0.04 0.06 0.07 0.08  0.11     5418
#> pred[18: Group counselling]      0.20 0.08 0.08 0.14 0.19 0.24  0.40     2389
#> pred[18: Individual counselling] 0.16 0.05 0.08 0.12 0.15 0.18  0.26     2147
#> pred[18: Self-help]              0.12 0.05 0.05 0.09 0.11 0.15  0.26     2530
#>                                  Tail_ESS Rhat
#> pred[18: No intervention]            2832    1
#> pred[18: Group counselling]          2674    1
#> pred[18: Individual counselling]     2855    1
#> pred[18: Self-help]                  2817    1
#> 
#> --------------------------------------------------------------------- Study: 19 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[19: No intervention]        0.13 0.01 0.10 0.12 0.13 0.14  0.16     7447
#> pred[19: Group counselling]      0.32 0.10 0.16 0.25 0.31 0.38  0.54     1991
#> pred[19: Individual counselling] 0.26 0.05 0.17 0.22 0.26 0.29  0.37     1446
#> pred[19: Self-help]              0.21 0.07 0.10 0.16 0.20 0.24  0.37     2108
#>                                  Tail_ESS Rhat
#> pred[19: No intervention]            2687 1.01
#> pred[19: Group counselling]          2244 1.00
#> pred[19: Individual counselling]     2402 1.00
#> pred[19: Self-help]                  2436 1.00
#> 
#> --------------------------------------------------------------------- Study: 20 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[20: No intervention]        0.06 0.01 0.05 0.05 0.06 0.06  0.07     6545
#> pred[20: Group counselling]      0.16 0.06 0.07 0.12 0.15 0.20  0.32     2008
#> pred[20: Individual counselling] 0.13 0.03 0.08 0.11 0.12 0.14  0.19     1398
#> pred[20: Self-help]              0.10 0.04 0.04 0.07 0.09 0.12  0.20     2078
#>                                  Tail_ESS Rhat
#> pred[20: No intervention]            2938    1
#> pred[20: Group counselling]          2302    1
#> pred[20: Individual counselling]     2218    1
#> pred[20: Self-help]                  2465    1
#> 
#> --------------------------------------------------------------------- Study: 21 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[21: No intervention]        0.27 0.14 0.06 0.16 0.25 0.35  0.61     2750
#> pred[21: Group counselling]      0.50 0.18 0.15 0.36 0.50 0.63  0.85     3259
#> pred[21: Individual counselling] 0.44 0.17 0.13 0.31 0.43 0.55  0.78     2999
#> pred[21: Self-help]              0.37 0.16 0.10 0.25 0.35 0.47  0.72     3608
#>                                  Tail_ESS Rhat
#> pred[21: No intervention]            2512    1
#> pred[21: Group counselling]          2640    1
#> pred[21: Individual counselling]     2551    1
#> pred[21: Self-help]                  2639    1
#> 
#> --------------------------------------------------------------------- Study: 22 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[22: No intervention]        0.10 0.08 0.02 0.05 0.08 0.13  0.31     2535
#> pred[22: Group counselling]      0.23 0.13 0.05 0.14 0.21 0.31  0.56     3199
#> pred[22: Individual counselling] 0.20 0.12 0.04 0.11 0.17 0.26  0.50     2714
#> pred[22: Self-help]              0.15 0.10 0.03 0.08 0.13 0.20  0.42     3084
#>                                  Tail_ESS Rhat
#> pred[22: No intervention]            2416    1
#> pred[22: Group counselling]          2736    1
#> pred[22: Individual counselling]     2544    1
#> pred[22: Self-help]                  2745    1
#> 
#> --------------------------------------------------------------------- Study: 23 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[23: No intervention]        0.11 0.08 0.02 0.06 0.09 0.14  0.33     2796
#> pred[23: Group counselling]      0.26 0.14 0.05 0.15 0.23 0.33  0.61     3167
#> pred[23: Individual counselling] 0.21 0.13 0.04 0.12 0.18 0.28  0.53     3288
#> pred[23: Self-help]              0.17 0.12 0.03 0.09 0.14 0.22  0.47     2877
#>                                  Tail_ESS Rhat
#> pred[23: No intervention]            2453    1
#> pred[23: Group counselling]          2630    1
#> pred[23: Individual counselling]     2870    1
#> pred[23: Self-help]                  2781    1
#> 
#> --------------------------------------------------------------------- Study: 24 ---- 
#> 
#>                                  mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[24: No intervention]        0.07 0.06 0.01 0.03 0.06 0.09  0.23     3166
#> pred[24: Group counselling]      0.18 0.12 0.03 0.09 0.15 0.24  0.49     3842
#> pred[24: Individual counselling] 0.15 0.10 0.03 0.07 0.12 0.19  0.41     3557
#> pred[24: Self-help]              0.12 0.09 0.02 0.05 0.09 0.15  0.37     3386
#>                                  Tail_ESS Rhat
#> pred[24: No intervention]            3300    1
#> pred[24: Group counselling]          3185    1
#> pred[24: Individual counselling]     2962    1
#> pred[24: Self-help]                  2660    1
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
#> pred[Group counselling]      0.29 0.09 0.14 0.23 0.28 0.35  0.51     1987
#> pred[Individual counselling] 0.24 0.05 0.15 0.21 0.24 0.27  0.34     1429
#> pred[Self-help]              0.19 0.06 0.09 0.14 0.18 0.22  0.34     2051
#>                              Tail_ESS Rhat
#> pred[No intervention]            4099    1
#> pred[Group counselling]          2372    1
#> pred[Individual counselling]     2428    1
#> pred[Self-help]                  2428    1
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
#> pred[Group counselling]      0.30 0.09 0.14 0.23 0.29 0.35  0.51     1972
#> pred[Individual counselling] 0.24 0.05 0.15 0.21 0.24 0.27  0.35     1469
#> pred[Self-help]              0.19 0.06 0.09 0.15 0.18 0.23  0.35     2055
#>                              Tail_ESS Rhat
#> pred[No intervention]            3834    1
#> pred[Group counselling]          2461    1
#> pred[Individual counselling]     2509    1
#> pred[Self-help]                  2467    1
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
#> pred[FIXTURE: PBO]     0.04 0.01 0.03 0.04 0.04 0.05  0.06     4215     3234
#> pred[FIXTURE: ETN]     0.46 0.03 0.41 0.44 0.46 0.47  0.51     8249     3336
#> pred[FIXTURE: IXE_Q2W] 0.89 0.02 0.85 0.88 0.89 0.90  0.92     7183     3135
#> pred[FIXTURE: IXE_Q4W] 0.80 0.03 0.74 0.78 0.80 0.81  0.84     7315     2848
#> pred[FIXTURE: SEC_150] 0.67 0.03 0.62 0.65 0.67 0.69  0.72     8438     3206
#> pred[FIXTURE: SEC_300] 0.77 0.02 0.72 0.75 0.77 0.79  0.81     9282     3341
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
#> pred[UNCOVER-1: PBO]     0.06 0.01 0.04 0.05 0.06 0.06  0.08     5754     3331
#> pred[UNCOVER-1: ETN]     0.46 0.03 0.41 0.44 0.46 0.48  0.52     7098     3000
#> pred[UNCOVER-1: IXE_Q2W] 0.90 0.01 0.88 0.89 0.90 0.91  0.92     8277     3012
#> pred[UNCOVER-1: IXE_Q4W] 0.81 0.02 0.78 0.80 0.81 0.82  0.84     9671     3072
#> pred[UNCOVER-1: SEC_150] 0.69 0.04 0.60 0.66 0.69 0.72  0.76     6700     3365
#> pred[UNCOVER-1: SEC_300] 0.78 0.04 0.71 0.76 0.79 0.81  0.85     8182     3447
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
#> pred[UNCOVER-2: PBO]     0.05 0.01 0.03 0.04 0.05 0.05  0.06     5471     3222
#> pred[UNCOVER-2: ETN]     0.42 0.02 0.38 0.41 0.42 0.43  0.46     8208     2900
#> pred[UNCOVER-2: IXE_Q2W] 0.88 0.01 0.86 0.87 0.88 0.89  0.90     7546     3038
#> pred[UNCOVER-2: IXE_Q4W] 0.78 0.02 0.75 0.77 0.78 0.79  0.81     8682     2886
#> pred[UNCOVER-2: SEC_150] 0.65 0.04 0.57 0.62 0.65 0.68  0.73     7382     3191
#> pred[UNCOVER-2: SEC_300] 0.75 0.04 0.68 0.73 0.75 0.78  0.82     8831     2996
#>                          Rhat
#> pred[UNCOVER-2: PBO]     1.00
#> pred[UNCOVER-2: ETN]     1.00
#> pred[UNCOVER-2: IXE_Q2W] 1.00
#> pred[UNCOVER-2: IXE_Q4W] 1.01
#> pred[UNCOVER-2: SEC_150] 1.00
#> pred[UNCOVER-2: SEC_300] 1.00
#> 
#> -------------------------------------------------------------- Study: UNCOVER-3 ---- 
#> 
#>                          mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> pred[UNCOVER-3: PBO]     0.08 0.01 0.06 0.07 0.08 0.08  0.10     5299     3193
#> pred[UNCOVER-3: ETN]     0.53 0.02 0.49 0.51 0.53 0.54  0.57     9923     3302
#> pred[UNCOVER-3: IXE_Q2W] 0.93 0.01 0.91 0.92 0.93 0.93  0.94     7629     3070
#> pred[UNCOVER-3: IXE_Q4W] 0.85 0.01 0.83 0.85 0.85 0.86  0.88     8546     3060
#> pred[UNCOVER-3: SEC_150] 0.75 0.03 0.67 0.72 0.75 0.77  0.81     8546     2895
#> pred[UNCOVER-3: SEC_300] 0.83 0.03 0.77 0.81 0.83 0.85  0.88     9262     3106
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
#> pred[New 1: PBO]     0.06 0.03 0.03 0.04 0.06 0.08  0.12     5194     3555    1
#> pred[New 1: ETN]     0.37 0.06 0.26 0.33 0.37 0.41  0.49     6378     3722    1
#> pred[New 1: IXE_Q2W] 0.90 0.03 0.84 0.88 0.90 0.92  0.94     5022     3723    1
#> pred[New 1: IXE_Q4W] 0.81 0.04 0.73 0.78 0.81 0.83  0.87     5262     3751    1
#> pred[New 1: SEC_150] 0.68 0.06 0.57 0.65 0.68 0.72  0.79     4832     3497    1
#> pred[New 1: SEC_300] 0.78 0.05 0.68 0.75 0.78 0.81  0.86     5503     3375    1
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
#> pred[Attal2012: Pbo, 1]      5 0.19 0.02 0.15 0.18 0.19 0.21  0.23     4907
#> pred[Attal2012: Len, 1]      5 0.38 0.02 0.33 0.36 0.38 0.40  0.43     4651
#> pred[Attal2012: Thal, 1]     5 0.23 0.04 0.16 0.20 0.23 0.25  0.30     5367
#>                          Tail_ESS Rhat
#> pred[Attal2012: Pbo, 1]      3094    1
#> pred[Attal2012: Len, 1]      3084    1
#> pred[Attal2012: Thal, 1]     3381    1
#> 
#> ------------------------------------------------------------ Study: Jackson2019 ---- 
#> 
#>                            .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Jackson2019: Pbo, 1]      5 0.25 0.01 0.23 0.24 0.25 0.26  0.28     4110
#> pred[Jackson2019: Len, 1]      5 0.45 0.01 0.42 0.44 0.45 0.45  0.47     4878
#> pred[Jackson2019: Thal, 1]     5 0.29 0.03 0.22 0.27 0.29 0.31  0.36     5088
#>                            Tail_ESS Rhat
#> pred[Jackson2019: Pbo, 1]      2934    1
#> pred[Jackson2019: Len, 1]      3206    1
#> pred[Jackson2019: Thal, 1]     3065    1
#> 
#> ----------------------------------------------------------- Study: McCarthy2012 ---- 
#> 
#>                             .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[McCarthy2012: Pbo, 1]      5 0.27 0.02 0.22 0.25 0.27 0.28  0.31     4390
#> pred[McCarthy2012: Len, 1]      5 0.46 0.02 0.41 0.45 0.46 0.48  0.51     4731
#> pred[McCarthy2012: Thal, 1]     5 0.31 0.04 0.23 0.28 0.31 0.33  0.39     4683
#>                             Tail_ESS Rhat
#> pred[McCarthy2012: Pbo, 1]      2943    1
#> pred[McCarthy2012: Len, 1]      2465    1
#> pred[McCarthy2012: Thal, 1]     3451    1
#> 
#> ------------------------------------------------------------- Study: Morgan2012 ---- 
#> 
#>                           .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Morgan2012: Pbo, 1]      5 0.24 0.02 0.20 0.22 0.24 0.25  0.28     5411
#> pred[Morgan2012: Len, 1]      5 0.43 0.03 0.38 0.41 0.43 0.45  0.49     5247
#> pred[Morgan2012: Thal, 1]     5 0.28 0.02 0.24 0.26 0.28 0.29  0.33     4980
#>                           Tail_ESS Rhat
#> pred[Morgan2012: Pbo, 1]      3390    1
#> pred[Morgan2012: Len, 1]      3354    1
#> pred[Morgan2012: Thal, 1]     2984    1
#> 
#> ------------------------------------------------------------ Study: Palumbo2014 ---- 
#> 
#>                            .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Palumbo2014: Pbo, 1]      5 0.20 0.03 0.14 0.17 0.20 0.22  0.26     5399
#> pred[Palumbo2014: Len, 1]      5 0.39 0.04 0.32 0.36 0.38 0.41  0.46     5219
#> pred[Palumbo2014: Thal, 1]     5 0.23 0.04 0.15 0.20 0.23 0.26  0.32     5399
#>                            Tail_ESS Rhat
#> pred[Palumbo2014: Pbo, 1]      2665    1
#> pred[Palumbo2014: Len, 1]      2963    1
#> pred[Palumbo2014: Thal, 1]     3554    1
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
#> pred[Attal2012: Pbo, 0.2]  1.07 0.07 0.92 1.02 1.07 1.12  1.21     4527
#> pred[Attal2012: Pbo, 0.5]  2.56 0.12 2.32 2.47 2.55 2.64  2.80     4618
#> pred[Attal2012: Pbo, 0.8]  4.90 0.25 4.45 4.73 4.88 5.06  5.42     4930
#> pred[Attal2012: Len, 0.2]  1.61 0.09 1.43 1.55 1.62 1.68  1.79     4500
#> pred[Attal2012: Len, 0.5]  3.87 0.18 3.53 3.75 3.87 3.99  4.24     4716
#> pred[Attal2012: Len, 0.8]  7.43 0.47 6.58 7.10 7.40 7.72  8.40     4919
#> pred[Attal2012: Thal, 0.2] 1.17 0.11 0.95 1.09 1.16 1.24  1.39     4559
#> pred[Attal2012: Thal, 0.5] 2.79 0.23 2.36 2.63 2.79 2.95  3.26     4969
#> pred[Attal2012: Thal, 0.8] 5.36 0.46 4.52 5.04 5.34 5.65  6.30     5356
#>                            Tail_ESS Rhat
#> pred[Attal2012: Pbo, 0.2]      2945    1
#> pred[Attal2012: Pbo, 0.5]      3224    1
#> pred[Attal2012: Pbo, 0.8]      3077    1
#> pred[Attal2012: Len, 0.2]      3115    1
#> pred[Attal2012: Len, 0.5]      2990    1
#> pred[Attal2012: Len, 0.8]      3297    1
#> pred[Attal2012: Thal, 0.2]     2934    1
#> pred[Attal2012: Thal, 0.5]     3252    1
#> pred[Attal2012: Thal, 0.8]     3351    1
#> 
#> ------------------------------------------------------------ Study: Jackson2019 ---- 
#> 
#>                               mean   sd 2.5%   25%   50%   75% 97.5% Bulk_ESS
#> pred[Jackson2019: Pbo, 0.2]   0.71 0.04 0.63  0.68  0.71  0.74  0.79     4675
#> pred[Jackson2019: Pbo, 0.5]   2.39 0.09 2.21  2.32  2.39  2.45  2.58     4133
#> pred[Jackson2019: Pbo, 0.8]   5.89 0.24 5.43  5.72  5.88  6.04  6.37     4150
#> pred[Jackson2019: Len, 0.2]   1.26 0.06 1.15  1.22  1.26  1.30  1.38     5388
#> pred[Jackson2019: Len, 0.5]   4.24 0.16 3.94  4.13  4.24  4.35  4.57     4955
#> pred[Jackson2019: Len, 0.8]  10.47 0.46 9.62 10.15 10.45 10.77 11.40     4689
#> pred[Jackson2019: Thal, 0.2]  0.80 0.09 0.65  0.74  0.80  0.86  0.98     5082
#> pred[Jackson2019: Thal, 0.5]  2.70 0.28 2.19  2.51  2.69  2.88  3.29     5086
#> pred[Jackson2019: Thal, 0.8]  6.67 0.69 5.40  6.19  6.63  7.10  8.13     5103
#>                              Tail_ESS Rhat
#> pred[Jackson2019: Pbo, 0.2]      2826    1
#> pred[Jackson2019: Pbo, 0.5]      2894    1
#> pred[Jackson2019: Pbo, 0.8]      2950    1
#> pred[Jackson2019: Len, 0.2]      2753    1
#> pred[Jackson2019: Len, 0.5]      3583    1
#> pred[Jackson2019: Len, 0.8]      3393    1
#> pred[Jackson2019: Thal, 0.2]     2986    1
#> pred[Jackson2019: Thal, 0.5]     3181    1
#> pred[Jackson2019: Thal, 0.8]     3115    1
#> 
#> ----------------------------------------------------------- Study: McCarthy2012 ---- 
#> 
#>                               mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[McCarthy2012: Pbo, 0.2]  1.26 0.09 1.07 1.20 1.26 1.32  1.45     4958
#> pred[McCarthy2012: Pbo, 0.5]  3.03 0.15 2.74 2.93 3.03 3.13  3.34     4569
#> pred[McCarthy2012: Pbo, 0.8]  5.82 0.31 5.25 5.61 5.80 6.01  6.48     4344
#> pred[McCarthy2012: Len, 0.2]  1.91 0.12 1.67 1.83 1.91 1.99  2.15     4915
#> pred[McCarthy2012: Len, 0.5]  4.60 0.23 4.16 4.43 4.59 4.75  5.08     4814
#> pred[McCarthy2012: Len, 0.8]  8.84 0.58 7.81 8.44 8.80 9.19 10.09     4700
#> pred[McCarthy2012: Thal, 0.2] 1.38 0.14 1.12 1.28 1.38 1.47  1.66     5391
#> pred[McCarthy2012: Thal, 0.5] 3.31 0.28 2.79 3.12 3.30 3.49  3.91     5061
#> pred[McCarthy2012: Thal, 0.8] 6.37 0.56 5.36 5.97 6.33 6.73  7.57     4534
#>                               Tail_ESS Rhat
#> pred[McCarthy2012: Pbo, 0.2]      2739    1
#> pred[McCarthy2012: Pbo, 0.5]      3258    1
#> pred[McCarthy2012: Pbo, 0.8]      3242    1
#> pred[McCarthy2012: Len, 0.2]      2854    1
#> pred[McCarthy2012: Len, 0.5]      2465    1
#> pred[McCarthy2012: Len, 0.8]      3034    1
#> pred[McCarthy2012: Thal, 0.2]     2682    1
#> pred[McCarthy2012: Thal, 0.5]     3074    1
#> pred[McCarthy2012: Thal, 0.8]     3513    1
#> 
#> ------------------------------------------------------------- Study: Morgan2012 ---- 
#> 
#>                              mean   sd 2.5%  25%   50%   75% 97.5% Bulk_ESS
#> pred[Morgan2012: Pbo, 0.2]   0.61 0.06 0.50 0.57  0.60  0.64  0.72     4498
#> pred[Morgan2012: Pbo, 0.5]   2.20 0.16 1.90 2.08  2.19  2.30  2.53     4968
#> pred[Morgan2012: Pbo, 0.8]   5.73 0.44 4.95 5.42  5.70  6.00  6.65     5462
#> pred[Morgan2012: Len, 0.2]   1.12 0.10 0.92 1.05  1.11  1.18  1.33     4620
#> pred[Morgan2012: Len, 0.5]   4.05 0.36 3.41 3.81  4.04  4.27  4.82     5151
#> pred[Morgan2012: Len, 0.8]  10.58 1.05 8.74 9.83 10.51 11.25 12.85     5489
#> pred[Morgan2012: Thal, 0.2]  0.69 0.06 0.57 0.65  0.69  0.73  0.81     4645
#> pred[Morgan2012: Thal, 0.5]  2.49 0.18 2.16 2.37  2.48  2.61  2.86     4913
#> pred[Morgan2012: Thal, 0.8]  6.51 0.50 5.63 6.15  6.46  6.81  7.61     5046
#>                             Tail_ESS Rhat
#> pred[Morgan2012: Pbo, 0.2]      2953    1
#> pred[Morgan2012: Pbo, 0.5]      3212    1
#> pred[Morgan2012: Pbo, 0.8]      3421    1
#> pred[Morgan2012: Len, 0.2]      3083    1
#> pred[Morgan2012: Len, 0.5]      3208    1
#> pred[Morgan2012: Len, 0.8]      3232    1
#> pred[Morgan2012: Thal, 0.2]     2925    1
#> pred[Morgan2012: Thal, 0.5]     3072    1
#> pred[Morgan2012: Thal, 0.8]     3166    1
#> 
#> ------------------------------------------------------------ Study: Palumbo2014 ---- 
#> 
#>                              mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Palumbo2014: Pbo, 0.2]  0.70 0.09 0.53 0.64 0.70 0.77  0.89     4697
#> pred[Palumbo2014: Pbo, 0.5]  2.15 0.19 1.80 2.02 2.15 2.28  2.56     4859
#> pred[Palumbo2014: Pbo, 0.8]  4.97 0.49 4.14 4.63 4.93 5.26  6.03     5311
#> pred[Palumbo2014: Len, 0.2]  1.20 0.13 0.95 1.10 1.19 1.28  1.45     4927
#> pred[Palumbo2014: Len, 0.5]  3.67 0.34 3.08 3.44 3.64 3.87  4.39     5206
#> pred[Palumbo2014: Len, 0.8]  8.48 1.03 6.78 7.74 8.36 9.07 10.75     5062
#> pred[Palumbo2014: Thal, 0.2] 0.79 0.12 0.57 0.70 0.78 0.87  1.05     4723
#> pred[Palumbo2014: Thal, 0.5] 2.42 0.30 1.87 2.20 2.40 2.61  3.03     5080
#> pred[Palumbo2014: Thal, 0.8] 5.57 0.75 4.30 5.03 5.50 6.02  7.20     5340
#>                              Tail_ESS Rhat
#> pred[Palumbo2014: Pbo, 0.2]      2916    1
#> pred[Palumbo2014: Pbo, 0.5]      3140    1
#> pred[Palumbo2014: Pbo, 0.8]      2717    1
#> pred[Palumbo2014: Len, 0.2]      3242    1
#> pred[Palumbo2014: Len, 0.5]      3061    1
#> pred[Palumbo2014: Len, 0.8]      3042    1
#> pred[Palumbo2014: Thal, 0.2]     2864    1
#> pred[Palumbo2014: Thal, 0.5]     3335    1
#> pred[Palumbo2014: Thal, 0.8]     3518    1
#> 
plot(predict(ndmm_fit, type = "median"))


# Mean survival time
predict(ndmm_fit, type = "mean")
#> -------------------------------------------------------------- Study: Attal2012 ---- 
#> 
#>                       mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> pred[Attal2012: Pbo]  3.14 0.15 2.87 3.04 3.13 3.24  3.44     4863     3100
#> pred[Attal2012: Len]  4.75 0.27 4.26 4.56 4.74 4.93  5.32     4874     3490
#> pred[Attal2012: Thal] 3.43 0.29 2.90 3.23 3.42 3.61  4.02     5286     3470
#>                       Rhat
#> pred[Attal2012: Pbo]     1
#> pred[Attal2012: Len]     1
#> pred[Attal2012: Thal]    1
#> 
#> ------------------------------------------------------------ Study: Jackson2019 ---- 
#> 
#>                         mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> pred[Jackson2019: Pbo]  3.65 0.15 3.37 3.55 3.65 3.75  3.95     4147     2952
#> pred[Jackson2019: Len]  6.49 0.28 5.97 6.29 6.48 6.68  7.07     4682     3360
#> pred[Jackson2019: Thal] 4.13 0.43 3.35 3.84 4.11 4.40  5.04     5102     3115
#>                         Rhat
#> pred[Jackson2019: Pbo]     1
#> pred[Jackson2019: Len]     1
#> pred[Jackson2019: Thal]    1
#> 
#> ----------------------------------------------------------- Study: McCarthy2012 ---- 
#> 
#>                          mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> pred[McCarthy2012: Pbo]  3.73 0.19 3.37 3.60 3.72 3.84  4.14     4430     2982
#> pred[McCarthy2012: Len]  5.65 0.34 5.05 5.42 5.64 5.86  6.39     4696     3033
#> pred[McCarthy2012: Thal] 4.07 0.35 3.43 3.83 4.05 4.30  4.82     4631     3550
#>                          Rhat
#> pred[McCarthy2012: Pbo]     1
#> pred[McCarthy2012: Len]     1
#> pred[McCarthy2012: Thal]    1
#> 
#> ------------------------------------------------------------- Study: Morgan2012 ---- 
#> 
#>                        mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> pred[Morgan2012: Pbo]  3.56 0.27 3.07 3.36 3.54 3.72  4.13     5472     3396
#> pred[Morgan2012: Len]  6.57 0.66 5.42 6.10 6.53 6.99  8.00     5496     3235
#> pred[Morgan2012: Thal] 4.04 0.31 3.50 3.81 4.01 4.22  4.74     5024     3093
#>                        Rhat
#> pred[Morgan2012: Pbo]     1
#> pred[Morgan2012: Len]     1
#> pred[Morgan2012: Thal]    1
#> 
#> ------------------------------------------------------------ Study: Palumbo2014 ---- 
#> 
#>                         mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> pred[Palumbo2014: Pbo]  3.09 0.30 2.58 2.88 3.07 3.27  3.74     5287     2718
#> pred[Palumbo2014: Len]  5.28 0.63 4.25 4.83 5.20 5.64  6.67     5047     3018
#> pred[Palumbo2014: Thal] 3.47 0.47 2.68 3.13 3.43 3.74  4.47     5318     3551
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
#> pred[Attal2012: Pbo]   4.01 2.49 0.06 2.36 2.45 2.49 2.54  2.62     4552
#> pred[Attal2012: Len]   4.01 2.99 0.05 2.89 2.96 2.99 3.03  3.09     4530
#> pred[Attal2012: Thal]  4.01 2.60 0.11 2.38 2.53 2.61 2.68  2.80     4860
#>                       Tail_ESS Rhat
#> pred[Attal2012: Pbo]      3180    1
#> pred[Attal2012: Len]      3541    1
#> pred[Attal2012: Thal]     3172    1
#> 
#> ------------------------------------------------------------ Study: Jackson2019 ---- 
#> 
#>                         .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Jackson2019: Pbo]   4.01 2.36 0.04 2.27 2.33 2.36 2.39  2.44     4180
#> pred[Jackson2019: Len]   4.01 2.91 0.03 2.84 2.88 2.91 2.93  2.97     5255
#> pred[Jackson2019: Thal]  4.01 2.48 0.10 2.27 2.41 2.48 2.56  2.68     5077
#>                         Tail_ESS Rhat
#> pred[Jackson2019: Pbo]      2961    1
#> pred[Jackson2019: Len]      3069    1
#> pred[Jackson2019: Thal]     3207    1
#> 
#> ----------------------------------------------------------- Study: McCarthy2012 ---- 
#> 
#>                          .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[McCarthy2012: Pbo]   4.01 2.71 0.07 2.57 2.67 2.71 2.76  2.84     4677
#> pred[McCarthy2012: Len]   4.01 3.16 0.05 3.05 3.12 3.16 3.19  3.26     4850
#> pred[McCarthy2012: Thal]  4.01 2.81 0.10 2.60 2.74 2.82 2.88  3.01     5176
#>                          Tail_ESS Rhat
#> pred[McCarthy2012: Pbo]      3332    1
#> pred[McCarthy2012: Len]      2789    1
#> pred[McCarthy2012: Thal]     2949    1
#> 
#> ------------------------------------------------------------- Study: Morgan2012 ---- 
#> 
#>                        .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Morgan2012: Pbo]   4.01 2.26 0.07 2.12 2.21 2.26 2.31  2.41     4950
#> pred[Morgan2012: Len]   4.01 2.83 0.07 2.69 2.79 2.83 2.88  2.97     4874
#> pred[Morgan2012: Thal]  4.01 2.39 0.07 2.25 2.34 2.39 2.44  2.53     4832
#>                        Tail_ESS Rhat
#> pred[Morgan2012: Pbo]      3085    1
#> pred[Morgan2012: Len]      3160    1
#> pred[Morgan2012: Thal]     3178    1
#> 
#> ------------------------------------------------------------ Study: Palumbo2014 ---- 
#> 
#>                         .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Palumbo2014: Pbo]   4.01 2.25 0.10 2.05 2.18 2.25 2.32  2.46     4862
#> pred[Palumbo2014: Len]   4.01 2.81 0.08 2.65 2.76 2.81 2.87  2.97     5008
#> pred[Palumbo2014: Thal]  4.01 2.37 0.14 2.09 2.28 2.38 2.47  2.64     5070
#>                         Tail_ESS Rhat
#> pred[Palumbo2014: Pbo]      3275    1
#> pred[Palumbo2014: Len]      3485    1
#> pred[Palumbo2014: Thal]     3035    1
#> 

# An alternative restriction time can be set using the times argument
predict(ndmm_fit, type = "rmst", times = 5)  # 5-year RMST
#> -------------------------------------------------------------- Study: Attal2012 ---- 
#> 
#>                       .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Attal2012: Pbo]      5 2.73 0.08 2.56 2.67 2.73 2.78  2.88     4590
#> pred[Attal2012: Len]      5 3.41 0.07 3.27 3.37 3.42 3.46  3.55     4594
#> pred[Attal2012: Thal]     5 2.88 0.14 2.59 2.78 2.88 2.98  3.15     4965
#>                       Tail_ESS Rhat
#> pred[Attal2012: Pbo]      3144    1
#> pred[Attal2012: Len]      3360    1
#> pred[Attal2012: Thal]     3310    1
#> 
#> ------------------------------------------------------------ Study: Jackson2019 ---- 
#> 
#>                         .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Jackson2019: Pbo]      5 2.64 0.05 2.53 2.60 2.64 2.68  2.75     4141
#> pred[Jackson2019: Len]      5 3.38 0.04 3.29 3.35 3.38 3.41  3.47     5177
#> pred[Jackson2019: Thal]     5 2.80 0.14 2.53 2.71 2.81 2.90  3.07     5074
#>                         Tail_ESS Rhat
#> pred[Jackson2019: Pbo]      2883    1
#> pred[Jackson2019: Len]      3439    1
#> pred[Jackson2019: Thal]     3217    1
#> 
#> ----------------------------------------------------------- Study: McCarthy2012 ---- 
#> 
#>                          .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[McCarthy2012: Pbo]      5 3.02 0.09 2.85 2.96 3.02 3.08  3.19     4596
#> pred[McCarthy2012: Len]      5 3.66 0.07 3.51 3.61 3.66 3.71  3.79     4795
#> pred[McCarthy2012: Thal]     5 3.16 0.14 2.88 3.07 3.17 3.26  3.44     5078
#>                          Tail_ESS Rhat
#> pred[McCarthy2012: Pbo]      3200    1
#> pred[McCarthy2012: Len]      3166    1
#> pred[McCarthy2012: Thal]     3093    1
#> 
#> ------------------------------------------------------------- Study: Morgan2012 ---- 
#> 
#>                        .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Morgan2012: Pbo]      5 2.53 0.10 2.34 2.46 2.53 2.59  2.72     5036
#> pred[Morgan2012: Len]      5 3.29 0.10 3.10 3.23 3.29 3.36  3.48     4831
#> pred[Morgan2012: Thal]     5 2.70 0.09 2.51 2.64 2.70 2.76  2.88     4876
#>                        Tail_ESS Rhat
#> pred[Morgan2012: Pbo]      3240    1
#> pred[Morgan2012: Len]      3187    1
#> pred[Morgan2012: Thal]     3053    1
#> 
#> ------------------------------------------------------------ Study: Palumbo2014 ---- 
#> 
#>                         .time mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> pred[Palumbo2014: Pbo]      5 2.48 0.13 2.23 2.39 2.48 2.56  2.74     4958
#> pred[Palumbo2014: Len]      5 3.23 0.11 3.00 3.15 3.23 3.31  3.45     5083
#> pred[Palumbo2014: Thal]     5 2.64 0.18 2.28 2.51 2.64 2.77  2.98     5146
#>                         Tail_ESS Rhat
#> pred[Palumbo2014: Pbo]      3136    1
#> pred[Palumbo2014: Len]      3216    1
#> pred[Palumbo2014: Thal]     3268    1
#> 
# }
```
