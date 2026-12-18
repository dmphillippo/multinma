# Marginal treatment effects

Generate population-average marginal treatment effects. These are formed
from population-average absolute predictions, so this function is a
wrapper around
[`predict.stan_nma()`](https://dmphillippo.github.io/multinma/dev/reference/predict.stan_nma.md).

## Usage

``` r
marginal_effects(
  object,
  ...,
  mtype = c("difference", "ratio", "link"),
  all_contrasts = FALSE,
  trt_ref = NULL,
  probs = c(0.025, 0.25, 0.5, 0.75, 0.975),
  predictive_distribution = FALSE,
  summary = TRUE
)
```

## Arguments

- object:

  A `stan_nma` object created by
  [`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md).

- ...:

  Arguments passed to
  [`predict.stan_nma()`](https://dmphillippo.github.io/multinma/dev/reference/predict.stan_nma.md),
  for example to specify the covariate distribution and baseline risk
  for a target population, e.g. `newdata`, `baseline`, and related
  arguments. For survival outcomes, `type` can also be specified to
  determine the quantity from which to form a marginal effect. For
  example, `type = "hazard"` with `mtype = "ratio"` produces marginal
  hazard ratios, `type = "median"` with `mtype = "difference"` produces
  marginal median survival time differences, and so on.

- mtype:

  The type of marginal effect to construct from the average absolute
  effects, either `"difference"` (the default) for a difference of
  absolute effects such as a risk difference, `"ratio"` for a ratio of
  absolute effects such as a risk ratio, or `"link"` for a difference on
  the scale of the link function used in fitting the model such as a
  marginal log odds ratio.

- all_contrasts:

  Logical, generate estimates for all contrasts (`TRUE`), or just the
  "basic" contrasts against the network reference treatment (`FALSE`)?
  Default `FALSE`.

- trt_ref:

  Reference treatment to construct relative effects against, if
  `all_contrasts = FALSE`. By default, relative effects will be against
  the network reference treatment. Coerced to character string.

- probs:

  Numeric vector of quantiles of interest to present in computed
  summary, default `c(0.025, 0.25, 0.5, 0.75, 0.975)`

- predictive_distribution:

  Logical, when a random effects model has been fitted, should the
  predictive distribution for marginal effects in a new study be
  returned? Default `FALSE`.

- summary:

  Logical, calculate posterior summaries? Default `TRUE`.

## Value

A
[nma_summary](https://dmphillippo.github.io/multinma/dev/reference/nma_summary-class.md)
object if `summary = TRUE`, otherwise a list containing a 3D MCMC array
of samples and (for regression models) a data frame of study
information.

## Examples

``` r
## Smoking cessation
# \donttest{
# Run smoking RE NMA example if not already available
if (!exists("smk_fit_RE")) example("example_smk_re", run.donttest = TRUE)
# }
# \donttest{
# Marginal risk difference in each study population in the network
marginal_effects(smk_fit_RE, mtype = "difference")
#> ---------------------------------------------------------------------- Study: 1 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[1: Group counselling]      0.11 0.06  0.01 0.06 0.09 0.14  0.26     2374
#> marg[1: Individual counselling] 0.07 0.03  0.02 0.05 0.07 0.09  0.15     2003
#> marg[1: Self-help]              0.04 0.04 -0.02 0.01 0.03 0.06  0.14     2316
#>                                 Tail_ESS Rhat
#> marg[1: Group counselling]          2750    1
#> marg[1: Individual counselling]     2777    1
#> marg[1: Self-help]                  2601    1
#> 
#> ---------------------------------------------------------------------- Study: 2 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[2: Group counselling]      0.12 0.08  0.02 0.06 0.10 0.16  0.32     3422
#> marg[2: Individual counselling] 0.09 0.05  0.02 0.05 0.07 0.11  0.21     3215
#> marg[2: Self-help]              0.04 0.05 -0.02 0.01 0.03 0.06  0.17     2770
#>                                 Tail_ESS Rhat
#> marg[2: Group counselling]          3133    1
#> marg[2: Individual counselling]     2927    1
#> marg[2: Self-help]                  2801    1
#> 
#> ---------------------------------------------------------------------- Study: 3 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[3: Group counselling]      0.16 0.09  0.03 0.10 0.15 0.21  0.36     2290
#> marg[3: Individual counselling] 0.11 0.04  0.04 0.08 0.11 0.14  0.20     1552
#> marg[3: Self-help]              0.06 0.06 -0.02 0.02 0.06 0.09  0.20     2165
#>                                 Tail_ESS Rhat
#> marg[3: Group counselling]          2653    1
#> marg[3: Individual counselling]     2236    1
#> marg[3: Self-help]                  2450    1
#> 
#> ---------------------------------------------------------------------- Study: 4 ---- 
#> 
#>                                 mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[4: Group counselling]      0.04 0.04 0.00 0.02 0.03 0.05  0.14     3172
#> marg[4: Individual counselling] 0.03 0.02 0.01 0.01 0.02 0.03  0.07     3448
#> marg[4: Self-help]              0.01 0.02 0.00 0.00 0.01 0.02  0.06     2625
#>                                 Tail_ESS Rhat
#> marg[4: Group counselling]          2930    1
#> marg[4: Individual counselling]     3127    1
#> marg[4: Self-help]                  2702    1
#> 
#> ---------------------------------------------------------------------- Study: 5 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[5: Group counselling]      0.16 0.09  0.03 0.10 0.15 0.21  0.36     2270
#> marg[5: Individual counselling] 0.11 0.04  0.04 0.08 0.11 0.14  0.20     1549
#> marg[5: Self-help]              0.06 0.06 -0.02 0.02 0.05 0.09  0.20     2175
#>                                 Tail_ESS Rhat
#> marg[5: Group counselling]          2715    1
#> marg[5: Individual counselling]     2268    1
#> marg[5: Self-help]                  2535    1
#> 
#> ---------------------------------------------------------------------- Study: 6 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[6: Group counselling]      0.07 0.05  0.01 0.03 0.06 0.10  0.21     3272
#> marg[6: Individual counselling] 0.05 0.03  0.01 0.02 0.04 0.06  0.12     2960
#> marg[6: Self-help]              0.03 0.03 -0.01 0.01 0.02 0.04  0.10     2539
#>                                 Tail_ESS Rhat
#> marg[6: Group counselling]          2834    1
#> marg[6: Individual counselling]     2191    1
#> marg[6: Self-help]                  2916    1
#> 
#> ---------------------------------------------------------------------- Study: 7 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[7: Group counselling]      0.09 0.06  0.01 0.05 0.08 0.12  0.23     2926
#> marg[7: Individual counselling] 0.06 0.03  0.02 0.04 0.06 0.08  0.13     2544
#> marg[7: Self-help]              0.03 0.03 -0.01 0.01 0.03 0.05  0.11     2441
#>                                 Tail_ESS Rhat
#> marg[7: Group counselling]          2968    1
#> marg[7: Individual counselling]     2813    1
#> marg[7: Self-help]                  2705    1
#> 
#> ---------------------------------------------------------------------- Study: 8 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[8: Group counselling]      0.12 0.08  0.01 0.06 0.10 0.16  0.31     2936
#> marg[8: Individual counselling] 0.08 0.04  0.02 0.05 0.07 0.10  0.17     2682
#> marg[8: Self-help]              0.04 0.04 -0.02 0.01 0.04 0.06  0.16     2522
#>                                 Tail_ESS Rhat
#> marg[8: Group counselling]          2348    1
#> marg[8: Individual counselling]     2608    1
#> marg[8: Self-help]                  2913    1
#> 
#> ---------------------------------------------------------------------- Study: 9 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[9: Group counselling]      0.19 0.10  0.03 0.12 0.18 0.25  0.41     2462
#> marg[9: Individual counselling] 0.13 0.05  0.05 0.10 0.13 0.17  0.25     1995
#> marg[9: Self-help]              0.08 0.07 -0.03 0.03 0.07 0.12  0.25     2355
#>                                 Tail_ESS Rhat
#> marg[9: Group counselling]          2640    1
#> marg[9: Individual counselling]     2423    1
#> marg[9: Self-help]                  2759    1
#> 
#> --------------------------------------------------------------------- Study: 10 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[10: Group counselling]      0.17 0.09  0.03 0.11 0.16 0.22  0.37     2249
#> marg[10: Individual counselling] 0.12 0.04  0.05 0.09 0.11 0.14  0.21     1541
#> marg[10: Self-help]              0.07 0.06 -0.03 0.02 0.06 0.10  0.21     2121
#>                                  Tail_ESS Rhat
#> marg[10: Group counselling]          2612    1
#> marg[10: Individual counselling]     2071    1
#> marg[10: Self-help]                  2362    1
#> 
#> --------------------------------------------------------------------- Study: 11 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[11: Group counselling]      0.05 0.04  0.01 0.03 0.05 0.07  0.14     2390
#> marg[11: Individual counselling] 0.03 0.02  0.01 0.02 0.03 0.04  0.07     1954
#> marg[11: Self-help]              0.02 0.02 -0.01 0.01 0.02 0.03  0.07     2125
#>                                  Tail_ESS Rhat
#> marg[11: Group counselling]          2659    1
#> marg[11: Individual counselling]     2666    1
#> marg[11: Self-help]                  2291    1
#> 
#> --------------------------------------------------------------------- Study: 12 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[12: Group counselling]      0.16 0.08  0.02 0.10 0.15 0.21  0.35     2249
#> marg[12: Individual counselling] 0.11 0.04  0.04 0.08 0.10 0.13  0.20     1524
#> marg[12: Self-help]              0.06 0.05 -0.02 0.02 0.05 0.09  0.19     2155
#>                                  Tail_ESS Rhat
#> marg[12: Group counselling]          2705    1
#> marg[12: Individual counselling]     2113    1
#> marg[12: Self-help]                  2587    1
#> 
#> --------------------------------------------------------------------- Study: 13 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[13: Group counselling]      0.12 0.08  0.02 0.06 0.10 0.16  0.31     2482
#> marg[13: Individual counselling] 0.08 0.04  0.02 0.05 0.07 0.10  0.17     1951
#> marg[13: Self-help]              0.04 0.05 -0.02 0.01 0.04 0.07  0.16     2205
#>                                  Tail_ESS Rhat
#> marg[13: Group counselling]          3023    1
#> marg[13: Individual counselling]     2719    1
#> marg[13: Self-help]                  2661    1
#> 
#> --------------------------------------------------------------------- Study: 14 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[14: Group counselling]      0.14 0.08  0.02 0.08 0.13 0.18  0.32     2301
#> marg[14: Individual counselling] 0.09 0.04  0.03 0.07 0.09 0.12  0.18     1691
#> marg[14: Self-help]              0.05 0.05 -0.02 0.02 0.04 0.08  0.17     2159
#>                                  Tail_ESS Rhat
#> marg[14: Group counselling]          2769    1
#> marg[14: Individual counselling]     2284    1
#> marg[14: Self-help]                  2491    1
#> 
#> --------------------------------------------------------------------- Study: 15 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[15: Group counselling]      0.11 0.07  0.01 0.06 0.10 0.15  0.28     3074
#> marg[15: Individual counselling] 0.08 0.05  0.01 0.05 0.07 0.11  0.19     2765
#> marg[15: Self-help]              0.04 0.05 -0.02 0.01 0.03 0.07  0.16     2577
#>                                  Tail_ESS Rhat
#> marg[15: Group counselling]          2166    1
#> marg[15: Individual counselling]     2381    1
#> marg[15: Self-help]                  2797    1
#> 
#> --------------------------------------------------------------------- Study: 16 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[16: Group counselling]      0.12 0.07  0.02 0.07 0.11 0.16  0.30     2548
#> marg[16: Individual counselling] 0.08 0.04  0.03 0.06 0.08 0.10  0.17     1992
#> marg[16: Self-help]              0.04 0.04 -0.02 0.02 0.04 0.06  0.15     2255
#>                                  Tail_ESS Rhat
#> marg[16: Group counselling]          2892    1
#> marg[16: Individual counselling]     2776    1
#> marg[16: Self-help]                  2213    1
#> 
#> --------------------------------------------------------------------- Study: 17 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[17: Group counselling]      0.14 0.08  0.02 0.09 0.13 0.19  0.32     2233
#> marg[17: Individual counselling] 0.10 0.04  0.04 0.07 0.09 0.12  0.17     1515
#> marg[17: Self-help]              0.05 0.05 -0.02 0.02 0.05 0.08  0.17     2139
#>                                  Tail_ESS Rhat
#> marg[17: Group counselling]          2675    1
#> marg[17: Individual counselling]     2139    1
#> marg[17: Self-help]                  2549    1
#> 
#> --------------------------------------------------------------------- Study: 18 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[18: Group counselling]      0.13 0.07  0.02 0.07 0.11 0.17  0.31     2389
#> marg[18: Individual counselling] 0.08 0.03  0.03 0.06 0.08 0.10  0.16     1764
#> marg[18: Self-help]              0.05 0.05 -0.02 0.02 0.04 0.07  0.17     2233
#>                                  Tail_ESS Rhat
#> marg[18: Group counselling]          2907    1
#> marg[18: Individual counselling]     2516    1
#> marg[18: Self-help]                  2706    1
#> 
#> --------------------------------------------------------------------- Study: 19 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[19: Group counselling]      0.19 0.09  0.03 0.12 0.18 0.24  0.39     2288
#> marg[19: Individual counselling] 0.13 0.05  0.05 0.10 0.13 0.16  0.23     1572
#> marg[19: Self-help]              0.07 0.07 -0.03 0.03 0.07 0.11  0.23     2179
#>                                  Tail_ESS Rhat
#> marg[19: Group counselling]          2693    1
#> marg[19: Individual counselling]     2332    1
#> marg[19: Self-help]                  2578    1
#> 
#> --------------------------------------------------------------------- Study: 20 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[20: Group counselling]      0.11 0.06  0.02 0.06 0.10 0.14  0.25     2262
#> marg[20: Individual counselling] 0.07 0.03  0.03 0.05 0.07 0.08  0.13     1541
#> marg[20: Self-help]              0.04 0.04 -0.01 0.01 0.03 0.06  0.13     2163
#>                                  Tail_ESS Rhat
#> marg[20: Group counselling]          2837    1
#> marg[20: Individual counselling]     2341    1
#> marg[20: Self-help]                  2561    1
#> 
#> --------------------------------------------------------------------- Study: 21 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[21: Group counselling]      0.22 0.10  0.04 0.15 0.22 0.29  0.42     2706
#> marg[21: Individual counselling] 0.17 0.06  0.06 0.13 0.17 0.21  0.29     2306
#> marg[21: Self-help]              0.09 0.08 -0.06 0.04 0.09 0.14  0.27     2499
#>                                  Tail_ESS Rhat
#> marg[21: Group counselling]          2921    1
#> marg[21: Individual counselling]     2833    1
#> marg[21: Self-help]                  2844    1
#> 
#> --------------------------------------------------------------------- Study: 22 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[22: Group counselling]      0.13 0.08  0.02 0.07 0.12 0.18  0.33     3447
#> marg[22: Individual counselling] 0.10 0.06  0.02 0.06 0.09 0.13  0.23     3510
#> marg[22: Self-help]              0.05 0.05 -0.03 0.02 0.04 0.07  0.18     2801
#>                                  Tail_ESS Rhat
#> marg[22: Group counselling]          2835    1
#> marg[22: Individual counselling]     3012    1
#> marg[22: Self-help]                  2633    1
#> 
#> --------------------------------------------------------------------- Study: 23 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[23: Group counselling]      0.14 0.09  0.02 0.08 0.13 0.19  0.35     3602
#> marg[23: Individual counselling] 0.10 0.06  0.02 0.06 0.09 0.14  0.23     3332
#> marg[23: Self-help]              0.06 0.06 -0.03 0.02 0.04 0.08  0.21     2611
#>                                  Tail_ESS Rhat
#> marg[23: Group counselling]          2604    1
#> marg[23: Individual counselling]     2686    1
#> marg[23: Self-help]                  2552    1
#> 
#> --------------------------------------------------------------------- Study: 24 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[24: Group counselling]      0.11 0.08  0.01 0.05 0.09 0.14  0.30     3608
#> marg[24: Individual counselling] 0.07 0.05  0.01 0.04 0.06 0.10  0.20     3240
#> marg[24: Self-help]              0.04 0.05 -0.02 0.01 0.03 0.06  0.17     2810
#>                                  Tail_ESS Rhat
#> marg[24: Group counselling]          2649    1
#> marg[24: Individual counselling]     2578    1
#> marg[24: Self-help]                  2889    1
#> 

# Since there are no covariates in the model, the marginal and conditional
# (log) odds ratios here coincide
marginal_effects(smk_fit_RE, mtype = "link")
#> ---------------------------------------------------------------------- Study: 1 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[1: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[1: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[1: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                 Tail_ESS Rhat
#> marg[1: Group counselling]          2677    1
#> marg[1: Individual counselling]     2133    1
#> marg[1: Self-help]                  2525    1
#> 
#> ---------------------------------------------------------------------- Study: 2 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[2: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[2: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[2: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                 Tail_ESS Rhat
#> marg[2: Group counselling]          2677    1
#> marg[2: Individual counselling]     2133    1
#> marg[2: Self-help]                  2525    1
#> 
#> ---------------------------------------------------------------------- Study: 3 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[3: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[3: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[3: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                 Tail_ESS Rhat
#> marg[3: Group counselling]          2677    1
#> marg[3: Individual counselling]     2133    1
#> marg[3: Self-help]                  2525    1
#> 
#> ---------------------------------------------------------------------- Study: 4 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[4: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[4: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[4: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                 Tail_ESS Rhat
#> marg[4: Group counselling]          2677    1
#> marg[4: Individual counselling]     2133    1
#> marg[4: Self-help]                  2525    1
#> 
#> ---------------------------------------------------------------------- Study: 5 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[5: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[5: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[5: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                 Tail_ESS Rhat
#> marg[5: Group counselling]          2677    1
#> marg[5: Individual counselling]     2133    1
#> marg[5: Self-help]                  2525    1
#> 
#> ---------------------------------------------------------------------- Study: 6 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[6: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[6: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[6: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                 Tail_ESS Rhat
#> marg[6: Group counselling]          2677    1
#> marg[6: Individual counselling]     2133    1
#> marg[6: Self-help]                  2525    1
#> 
#> ---------------------------------------------------------------------- Study: 7 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[7: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[7: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[7: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                 Tail_ESS Rhat
#> marg[7: Group counselling]          2677    1
#> marg[7: Individual counselling]     2133    1
#> marg[7: Self-help]                  2525    1
#> 
#> ---------------------------------------------------------------------- Study: 8 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[8: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[8: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[8: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                 Tail_ESS Rhat
#> marg[8: Group counselling]          2677    1
#> marg[8: Individual counselling]     2133    1
#> marg[8: Self-help]                  2525    1
#> 
#> ---------------------------------------------------------------------- Study: 9 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[9: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[9: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[9: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                 Tail_ESS Rhat
#> marg[9: Group counselling]          2677    1
#> marg[9: Individual counselling]     2133    1
#> marg[9: Self-help]                  2525    1
#> 
#> --------------------------------------------------------------------- Study: 10 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[10: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[10: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[10: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                  Tail_ESS Rhat
#> marg[10: Group counselling]          2677    1
#> marg[10: Individual counselling]     2133    1
#> marg[10: Self-help]                  2525    1
#> 
#> --------------------------------------------------------------------- Study: 11 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[11: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[11: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[11: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                  Tail_ESS Rhat
#> marg[11: Group counselling]          2677    1
#> marg[11: Individual counselling]     2133    1
#> marg[11: Self-help]                  2525    1
#> 
#> --------------------------------------------------------------------- Study: 12 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[12: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[12: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[12: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                  Tail_ESS Rhat
#> marg[12: Group counselling]          2677    1
#> marg[12: Individual counselling]     2133    1
#> marg[12: Self-help]                  2525    1
#> 
#> --------------------------------------------------------------------- Study: 13 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[13: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[13: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[13: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                  Tail_ESS Rhat
#> marg[13: Group counselling]          2677    1
#> marg[13: Individual counselling]     2133    1
#> marg[13: Self-help]                  2525    1
#> 
#> --------------------------------------------------------------------- Study: 14 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[14: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[14: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[14: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                  Tail_ESS Rhat
#> marg[14: Group counselling]          2677    1
#> marg[14: Individual counselling]     2133    1
#> marg[14: Self-help]                  2525    1
#> 
#> --------------------------------------------------------------------- Study: 15 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[15: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[15: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[15: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                  Tail_ESS Rhat
#> marg[15: Group counselling]          2677    1
#> marg[15: Individual counselling]     2133    1
#> marg[15: Self-help]                  2525    1
#> 
#> --------------------------------------------------------------------- Study: 16 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[16: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[16: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[16: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                  Tail_ESS Rhat
#> marg[16: Group counselling]          2677    1
#> marg[16: Individual counselling]     2133    1
#> marg[16: Self-help]                  2525    1
#> 
#> --------------------------------------------------------------------- Study: 17 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[17: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[17: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[17: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                  Tail_ESS Rhat
#> marg[17: Group counselling]          2677    1
#> marg[17: Individual counselling]     2133    1
#> marg[17: Self-help]                  2525    1
#> 
#> --------------------------------------------------------------------- Study: 18 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[18: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[18: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[18: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                  Tail_ESS Rhat
#> marg[18: Group counselling]          2677    1
#> marg[18: Individual counselling]     2133    1
#> marg[18: Self-help]                  2525    1
#> 
#> --------------------------------------------------------------------- Study: 19 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[19: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[19: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[19: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                  Tail_ESS Rhat
#> marg[19: Group counselling]          2677    1
#> marg[19: Individual counselling]     2133    1
#> marg[19: Self-help]                  2525    1
#> 
#> --------------------------------------------------------------------- Study: 20 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[20: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[20: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[20: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                  Tail_ESS Rhat
#> marg[20: Group counselling]          2677    1
#> marg[20: Individual counselling]     2133    1
#> marg[20: Self-help]                  2525    1
#> 
#> --------------------------------------------------------------------- Study: 21 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[21: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[21: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[21: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                  Tail_ESS Rhat
#> marg[21: Group counselling]          2677    1
#> marg[21: Individual counselling]     2133    1
#> marg[21: Self-help]                  2525    1
#> 
#> --------------------------------------------------------------------- Study: 22 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[22: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[22: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[22: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                  Tail_ESS Rhat
#> marg[22: Group counselling]          2677    1
#> marg[22: Individual counselling]     2133    1
#> marg[22: Self-help]                  2525    1
#> 
#> --------------------------------------------------------------------- Study: 23 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[23: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[23: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[23: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                  Tail_ESS Rhat
#> marg[23: Group counselling]          2677    1
#> marg[23: Individual counselling]     2133    1
#> marg[23: Self-help]                  2525    1
#> 
#> --------------------------------------------------------------------- Study: 24 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[24: Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> marg[24: Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> marg[24: Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                                  Tail_ESS Rhat
#> marg[24: Group counselling]          2677    1
#> marg[24: Individual counselling]     2133    1
#> marg[24: Self-help]                  2525    1
#> 
relative_effects(smk_fit_RE)
#>                           mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> d[Group counselling]      1.10 0.44  0.26 0.80 1.09 1.39  1.98     2237
#> d[Individual counselling] 0.85 0.23  0.40 0.69 0.84 1.00  1.32     1500
#> d[Self-help]              0.49 0.40 -0.29 0.23 0.49 0.75  1.33     2150
#>                           Tail_ESS Rhat
#> d[Group counselling]          2677    1
#> d[Individual counselling]     2133    1
#> d[Self-help]                  2525    1

# Marginal risk differences in a population with 67 observed events out of
# 566 individuals on No Intervention, corresponding to a Beta(67, 566 - 67)
# distribution on the baseline probability of response
(smk_rd_RE <- marginal_effects(smk_fit_RE,
                               baseline = distr(qbeta, 67, 566 - 67),
                               baseline_type = "response",
                               mtype = "difference"))
#>                              mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[Group counselling]      0.18 0.09  0.03 0.11 0.17 0.23  0.38     2253
#> marg[Individual counselling] 0.12 0.04  0.05 0.09 0.12 0.15  0.22     1578
#> marg[Self-help]              0.07 0.06 -0.03 0.03 0.06 0.10  0.22     2162
#>                              Tail_ESS Rhat
#> marg[Group counselling]          2620    1
#> marg[Individual counselling]     2215    1
#> marg[Self-help]                  2469    1
plot(smk_rd_RE)

# }

## Plaque psoriasis ML-NMR
# \donttest{
# Run plaque psoriasis ML-NMR example if not already available
if (!exists("pso_fit")) example("example_pso_mlnmr", run.donttest = TRUE)
# }
# \donttest{
# Population-average marginal probit differences in each study in the network
(pso_marg <- marginal_effects(pso_fit, mtype = "link"))
#> ---------------------------------------------------------------- Study: FIXTURE ---- 
#> 
#>                        mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> marg[FIXTURE: ETN]     1.63 0.09 1.46 1.57 1.63 1.69  1.80     5656     3524
#> marg[FIXTURE: IXE_Q2W] 2.98 0.09 2.80 2.92 2.98 3.05  3.17     6059     3225
#> marg[FIXTURE: IXE_Q4W] 2.58 0.09 2.40 2.52 2.58 2.64  2.75     6089     3054
#> marg[FIXTURE: SEC_150] 2.18 0.11 1.96 2.10 2.18 2.26  2.40     5583     3689
#> marg[FIXTURE: SEC_300] 2.48 0.12 2.25 2.40 2.48 2.56  2.71     6025     3632
#>                        Rhat
#> marg[FIXTURE: ETN]        1
#> marg[FIXTURE: IXE_Q2W]    1
#> marg[FIXTURE: IXE_Q4W]    1
#> marg[FIXTURE: SEC_150]    1
#> marg[FIXTURE: SEC_300]    1
#> 
#> -------------------------------------------------------------- Study: UNCOVER-1 ---- 
#> 
#>                          mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> marg[UNCOVER-1: ETN]     1.48 0.08 1.33 1.43 1.48 1.54  1.64     5708     3566
#> marg[UNCOVER-1: IXE_Q2W] 2.87 0.08 2.70 2.81 2.87 2.93  3.04     6109     3200
#> marg[UNCOVER-1: IXE_Q4W] 2.46 0.08 2.32 2.41 2.46 2.52  2.62     5886     2982
#> marg[UNCOVER-1: SEC_150] 2.07 0.12 1.84 1.99 2.07 2.15  2.30     5961     3490
#> marg[UNCOVER-1: SEC_300] 2.37 0.12 2.13 2.29 2.37 2.46  2.62     6519     3328
#>                          Rhat
#> marg[UNCOVER-1: ETN]        1
#> marg[UNCOVER-1: IXE_Q2W]    1
#> marg[UNCOVER-1: IXE_Q4W]    1
#> marg[UNCOVER-1: SEC_150]    1
#> marg[UNCOVER-1: SEC_300]    1
#> 
#> -------------------------------------------------------------- Study: UNCOVER-2 ---- 
#> 
#>                          mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> marg[UNCOVER-2: ETN]     1.48 0.08 1.33 1.43 1.48 1.54  1.64     5907     3513
#> marg[UNCOVER-2: IXE_Q2W] 2.87 0.08 2.71 2.82 2.87 2.93  3.04     6326     3517
#> marg[UNCOVER-2: IXE_Q4W] 2.47 0.08 2.32 2.41 2.47 2.52  2.62     6295     3354
#> marg[UNCOVER-2: SEC_150] 2.07 0.12 1.85 1.99 2.07 2.15  2.30     6156     3481
#> marg[UNCOVER-2: SEC_300] 2.37 0.12 2.14 2.29 2.38 2.46  2.61     6796     3616
#>                          Rhat
#> marg[UNCOVER-2: ETN]        1
#> marg[UNCOVER-2: IXE_Q2W]    1
#> marg[UNCOVER-2: IXE_Q4W]    1
#> marg[UNCOVER-2: SEC_150]    1
#> marg[UNCOVER-2: SEC_300]    1
#> 
#> -------------------------------------------------------------- Study: UNCOVER-3 ---- 
#> 
#>                          mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> marg[UNCOVER-3: ETN]     1.50 0.08 1.35 1.45 1.50 1.55  1.66     5965     3475
#> marg[UNCOVER-3: IXE_Q2W] 2.89 0.08 2.73 2.84 2.89 2.95  3.06     6298     3498
#> marg[UNCOVER-3: IXE_Q4W] 2.48 0.08 2.33 2.43 2.48 2.54  2.64     6374     3070
#> marg[UNCOVER-3: SEC_150] 2.09 0.11 1.87 2.01 2.09 2.17  2.32     6045     3416
#> marg[UNCOVER-3: SEC_300] 2.39 0.12 2.16 2.31 2.39 2.47  2.63     6642     3756
#>                          Rhat
#> marg[UNCOVER-3: ETN]        1
#> marg[UNCOVER-3: IXE_Q2W]    1
#> marg[UNCOVER-3: IXE_Q4W]    1
#> marg[UNCOVER-3: SEC_150]    1
#> marg[UNCOVER-3: SEC_300]    1
#> 
plot(pso_marg, ref_line = c(0, 1))


# Population-average marginal probit differences in a new target population,
# with means and SDs or proportions given by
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

# Population-average marginal probit differences of achieving PASI 75 in this
# target population, given a Normal(-1.75, 0.08^2) distribution on the
# baseline probit-probability of response on Placebo (at the reference levels
# of the covariates), are given by
(pso_marg_new <- marginal_effects(pso_fit,
                                  mtype = "link",
                                  newdata = new_agd_int,
                                  baseline = distr(qnorm, -1.75, 0.08)))
#> ------------------------------------------------------------------ Study: New 1 ---- 
#> 
#>                      mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> marg[New 1: ETN]     1.24 0.22 0.79 1.09 1.24 1.39  1.67     6757     3076    1
#> marg[New 1: IXE_Q2W] 2.85 0.21 2.44 2.71 2.85 3.00  3.26     7507     2981    1
#> marg[New 1: IXE_Q4W] 2.44 0.21 2.02 2.31 2.45 2.59  2.85     7890     3154    1
#> marg[New 1: SEC_150] 2.05 0.22 1.63 1.90 2.05 2.20  2.46     6978     2857    1
#> marg[New 1: SEC_300] 2.35 0.21 1.93 2.21 2.35 2.50  2.76     6945     2871    1
#> 
plot(pso_marg_new)

# }

## Progression free survival with newly-diagnosed multiple myeloma
# \donttest{
# Run newly-diagnosed multiple myeloma example if not already available
if (!exists("ndmm_fit")) example("example_ndmm", run.donttest = TRUE)
# }
# \donttest{
# We can produce a range of marginal effects from models with survival
# outcomes, specified with the mtype and type arguments. For example:

# Marginal survival probability difference at 5 years, all contrasts
marginal_effects(ndmm_fit, type = "survival", mtype = "difference",
                 times = 5, all_contrasts = TRUE)
#> -------------------------------------------------------------- Study: Attal2012 ---- 
#> 
#>                                  .time  mean   sd  2.5%   25%   50%   75% 97.5%
#> marg[Attal2012: Len vs. Pbo, 1]      5  0.19 0.02  0.16  0.18  0.19  0.20  0.22
#> marg[Attal2012: Thal vs. Pbo, 1]     5  0.04 0.03 -0.02  0.02  0.04  0.06  0.10
#> marg[Attal2012: Thal vs. Len, 1]     5 -0.15 0.03 -0.21 -0.17 -0.15 -0.13 -0.09
#>                                  Bulk_ESS Tail_ESS Rhat
#> marg[Attal2012: Len vs. Pbo, 1]      5614     3220    1
#> marg[Attal2012: Thal vs. Pbo, 1]     4872     3297    1
#> marg[Attal2012: Thal vs. Len, 1]     5303     3254    1
#> 
#> ------------------------------------------------------------ Study: Jackson2019 ---- 
#> 
#>                                    .time  mean   sd  2.5%   25%   50%   75%
#> marg[Jackson2019: Len vs. Pbo, 1]      5  0.19 0.02  0.16  0.18  0.19  0.21
#> marg[Jackson2019: Thal vs. Pbo, 1]     5  0.04 0.03 -0.02  0.02  0.04  0.06
#> marg[Jackson2019: Thal vs. Len, 1]     5 -0.15 0.03 -0.22 -0.18 -0.16 -0.13
#>                                    97.5% Bulk_ESS Tail_ESS Rhat
#> marg[Jackson2019: Len vs. Pbo, 1]   0.23     5735     3014    1
#> marg[Jackson2019: Thal vs. Pbo, 1]  0.10     4854     3316    1
#> marg[Jackson2019: Thal vs. Len, 1] -0.09     5319     3165    1
#> 
#> ----------------------------------------------------------- Study: McCarthy2012 ---- 
#> 
#>                                     .time  mean   sd  2.5%   25%   50%   75%
#> marg[McCarthy2012: Len vs. Pbo, 1]      5  0.19 0.02  0.16  0.18  0.19  0.21
#> marg[McCarthy2012: Thal vs. Pbo, 1]     5  0.04 0.03 -0.02  0.02  0.04  0.06
#> marg[McCarthy2012: Thal vs. Len, 1]     5 -0.15 0.03 -0.22 -0.18 -0.16 -0.13
#>                                     97.5% Bulk_ESS Tail_ESS Rhat
#> marg[McCarthy2012: Len vs. Pbo, 1]   0.23     5715     3064    1
#> marg[McCarthy2012: Thal vs. Pbo, 1]  0.10     4850     3269    1
#> marg[McCarthy2012: Thal vs. Len, 1] -0.08     5303     3198    1
#> 
#> ------------------------------------------------------------- Study: Morgan2012 ---- 
#> 
#>                                   .time  mean   sd  2.5%   25%   50%   75%
#> marg[Morgan2012: Len vs. Pbo, 1]      5  0.19 0.02  0.16  0.18  0.19  0.20
#> marg[Morgan2012: Thal vs. Pbo, 1]     5  0.04 0.03 -0.02  0.02  0.04  0.06
#> marg[Morgan2012: Thal vs. Len, 1]     5 -0.15 0.03 -0.22 -0.18 -0.16 -0.13
#>                                   97.5% Bulk_ESS Tail_ESS Rhat
#> marg[Morgan2012: Len vs. Pbo, 1]   0.23     5775     3040    1
#> marg[Morgan2012: Thal vs. Pbo, 1]  0.10     4876     3269    1
#> marg[Morgan2012: Thal vs. Len, 1] -0.09     5315     3142    1
#> 
#> ------------------------------------------------------------ Study: Palumbo2014 ---- 
#> 
#>                                    .time  mean   sd  2.5%   25%   50%   75%
#> marg[Palumbo2014: Len vs. Pbo, 1]      5  0.19 0.02  0.16  0.18  0.19  0.20
#> marg[Palumbo2014: Thal vs. Pbo, 1]     5  0.04 0.03 -0.02  0.02  0.04  0.06
#> marg[Palumbo2014: Thal vs. Len, 1]     5 -0.15 0.03 -0.21 -0.17 -0.15 -0.13
#>                                    97.5% Bulk_ESS Tail_ESS Rhat
#> marg[Palumbo2014: Len vs. Pbo, 1]   0.22     5619     3423    1
#> marg[Palumbo2014: Thal vs. Pbo, 1]  0.09     5030     3379    1
#> marg[Palumbo2014: Thal vs. Len, 1] -0.08     5293     3416    1
#> 

# Marginal difference in RMST up to 5 years
marginal_effects(ndmm_fit, type = "rmst", mtype = "difference", times = 5)
#> -------------------------------------------------------------- Study: Attal2012 ---- 
#> 
#>                          .time mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[Attal2012: Len, 1]      5 0.69 0.06  0.57 0.65 0.69 0.73  0.81     5627
#> marg[Attal2012: Thal, 1]     5 0.15 0.11 -0.07 0.07 0.15 0.23  0.37     4927
#>                          Tail_ESS Rhat
#> marg[Attal2012: Len, 1]      2857    1
#> marg[Attal2012: Thal, 1]     3269    1
#> 
#> ------------------------------------------------------------ Study: Jackson2019 ---- 
#> 
#>                            .time mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[Jackson2019: Len, 1]      5 0.74 0.06  0.62 0.70 0.74 0.78  0.86     5556
#> marg[Jackson2019: Thal, 1]     5 0.16 0.12 -0.08 0.08 0.16 0.25  0.40     4940
#>                            Tail_ESS Rhat
#> marg[Jackson2019: Len, 1]      2933    1
#> marg[Jackson2019: Thal, 1]     3297    1
#> 
#> ----------------------------------------------------------- Study: McCarthy2012 ---- 
#> 
#>                             .time mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[McCarthy2012: Len, 1]      5 0.64 0.06  0.53 0.60 0.64 0.67  0.75     5403
#> marg[McCarthy2012: Thal, 1]     5 0.14 0.11 -0.07 0.07 0.14 0.22  0.35     4915
#>                             Tail_ESS Rhat
#> marg[McCarthy2012: Len, 1]      2961    1
#> marg[McCarthy2012: Thal, 1]     3291    1
#> 
#> ------------------------------------------------------------- Study: Morgan2012 ---- 
#> 
#>                           .time mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[Morgan2012: Len, 1]      5 0.76 0.06  0.64 0.72 0.76 0.80  0.88     5441
#> marg[Morgan2012: Thal, 1]     5 0.17 0.13 -0.08 0.08 0.17 0.25  0.42     4868
#>                           Tail_ESS Rhat
#> marg[Morgan2012: Len, 1]      2936    1
#> marg[Morgan2012: Thal, 1]     3297    1
#> 
#> ------------------------------------------------------------ Study: Palumbo2014 ---- 
#> 
#>                            .time mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[Palumbo2014: Len, 1]      5 0.75 0.06  0.63 0.71 0.75 0.79  0.88     5524
#> marg[Palumbo2014: Thal, 1]     5 0.16 0.12 -0.08 0.08 0.16 0.25  0.41     4860
#>                            Tail_ESS Rhat
#> marg[Palumbo2014: Len, 1]      2815    1
#> marg[Palumbo2014: Thal, 1]     3269    1
#> 

# Marginal median survival time ratios
marginal_effects(ndmm_fit, type = "median", mtype = "ratio")
#> -------------------------------------------------------------- Study: Attal2012 ---- 
#> 
#>                       mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> marg[Attal2012: Len]  1.51 0.06 1.40 1.47 1.51 1.55  1.63     5326     3083
#> marg[Attal2012: Thal] 1.09 0.07 0.96 1.04 1.09 1.14  1.24     4940     3283
#>                       Rhat
#> marg[Attal2012: Len]     1
#> marg[Attal2012: Thal]    1
#> 
#> ------------------------------------------------------------ Study: Jackson2019 ---- 
#> 
#>                         mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> marg[Jackson2019: Len]  1.78 0.09 1.62 1.72 1.78 1.83  1.96     5306     3060
#> marg[Jackson2019: Thal] 1.13 0.10 0.94 1.06 1.13 1.20  1.35     4918     3269
#>                         Rhat
#> marg[Jackson2019: Len]     1
#> marg[Jackson2019: Thal]    1
#> 
#> ----------------------------------------------------------- Study: McCarthy2012 ---- 
#> 
#>                          mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> marg[McCarthy2012: Len]  1.52 0.06 1.40 1.48 1.51 1.56  1.65     5011     2740
#> marg[McCarthy2012: Thal] 1.09 0.07 0.96 1.04 1.09 1.14  1.25     4692     3252
#>                          Rhat
#> marg[McCarthy2012: Len]     1
#> marg[McCarthy2012: Thal]    1
#> 
#> ------------------------------------------------------------- Study: Morgan2012 ---- 
#> 
#>                        mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> marg[Morgan2012: Len]  1.84 0.10 1.65 1.77 1.84 1.91  2.06     5872     2969
#> marg[Morgan2012: Thal] 1.14 0.11 0.94 1.06 1.13 1.21  1.37     4806     3137
#>                        Rhat
#> marg[Morgan2012: Len]     1
#> marg[Morgan2012: Thal]    1
#> 
#> ------------------------------------------------------------ Study: Palumbo2014 ---- 
#> 
#>                         mean  sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> marg[Palumbo2014: Len]  1.70 0.1 1.53 1.64 1.70 1.76  1.92     4943     3232
#> marg[Palumbo2014: Thal] 1.12 0.1 0.95 1.05 1.11 1.18  1.32     4960     3073
#>                         Rhat
#> marg[Palumbo2014: Len]     1
#> marg[Palumbo2014: Thal]    1
#> 

# Marginal log hazard ratios
# With no covariates in the model, these are constant over time and study
# populations, and are equal to the log hazard ratios from relative_effects()
plot(marginal_effects(ndmm_fit, type = "hazard", mtype = "link"),
     # The hazard is infinite at t=0 in some studies, giving undefined logHRs at t=0
     na.rm = TRUE)


# The NDMM vignette demonstrates the production of time-varying marginal
# hazard ratios from a ML-NMR model that includes covariates, see
# `vignette("example_ndmm")`

# Marginal survival difference over time
plot(marginal_effects(ndmm_fit, type = "survival", mtype = "difference"))

# }
```
