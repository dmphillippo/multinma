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
#> marg[1: Group counselling]      0.11 0.06  0.01 0.06 0.10 0.14  0.27     2051
#> marg[1: Individual counselling] 0.07 0.03  0.02 0.05 0.06 0.09  0.15     1439
#> marg[1: Self-help]              0.04 0.04 -0.01 0.02 0.03 0.06  0.14     2076
#>                                 Tail_ESS Rhat
#> marg[1: Group counselling]          2383    1
#> marg[1: Individual counselling]     2343    1
#> marg[1: Self-help]                  2677    1
#> 
#> ---------------------------------------------------------------------- Study: 2 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[2: Group counselling]      0.12 0.08  0.02 0.06 0.11 0.16  0.32     2782
#> marg[2: Individual counselling] 0.08 0.05  0.02 0.05 0.07 0.11  0.20     2744
#> marg[2: Self-help]              0.04 0.05 -0.02 0.02 0.04 0.06  0.16     2420
#>                                 Tail_ESS Rhat
#> marg[2: Group counselling]          2691    1
#> marg[2: Individual counselling]     2397    1
#> marg[2: Self-help]                  2675    1
#> 
#> ---------------------------------------------------------------------- Study: 3 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[3: Group counselling]      0.16 0.08  0.03 0.10 0.15 0.21  0.36     1930
#> marg[3: Individual counselling] 0.11 0.04  0.04 0.08 0.11 0.13  0.20     1259
#> marg[3: Self-help]              0.06 0.06 -0.02 0.03 0.06 0.09  0.20     1980
#>                                 Tail_ESS Rhat
#> marg[3: Group counselling]          2220    1
#> marg[3: Individual counselling]     2100    1
#> marg[3: Self-help]                  2316    1
#> 
#> ---------------------------------------------------------------------- Study: 4 ---- 
#> 
#>                                 mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[4: Group counselling]      0.04 0.03 0.00 0.02 0.03 0.05  0.13     2689
#> marg[4: Individual counselling] 0.02 0.02 0.01 0.01 0.02 0.03  0.06     2501
#> marg[4: Self-help]              0.01 0.02 0.00 0.00 0.01 0.02  0.06     2299
#>                                 Tail_ESS Rhat
#> marg[4: Group counselling]          2966    1
#> marg[4: Individual counselling]     2646    1
#> marg[4: Self-help]                  2639    1
#> 
#> ---------------------------------------------------------------------- Study: 5 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[5: Group counselling]      0.16 0.08  0.03 0.10 0.15 0.21  0.36     1925
#> marg[5: Individual counselling] 0.11 0.04  0.04 0.08 0.11 0.13  0.20     1275
#> marg[5: Self-help]              0.06 0.06 -0.02 0.03 0.06 0.09  0.20     1998
#>                                 Tail_ESS Rhat
#> marg[5: Group counselling]          2273    1
#> marg[5: Individual counselling]     2097    1
#> marg[5: Self-help]                  2146    1
#> 
#> ---------------------------------------------------------------------- Study: 6 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[6: Group counselling]      0.07 0.06  0.01 0.03 0.06 0.10  0.22     2861
#> marg[6: Individual counselling] 0.05 0.03  0.01 0.02 0.04 0.06  0.12     2867
#> marg[6: Self-help]              0.03 0.03 -0.01 0.01 0.02 0.04  0.10     2333
#>                                 Tail_ESS Rhat
#> marg[6: Group counselling]          2963    1
#> marg[6: Individual counselling]     2809    1
#> marg[6: Self-help]                  2634    1
#> 
#> ---------------------------------------------------------------------- Study: 7 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[7: Group counselling]      0.09 0.06  0.01 0.05 0.08 0.12  0.24     2284
#> marg[7: Individual counselling] 0.06 0.03  0.02 0.04 0.06 0.07  0.13     1639
#> marg[7: Self-help]              0.03 0.03 -0.01 0.01 0.03 0.05  0.12     2144
#>                                 Tail_ESS Rhat
#> marg[7: Group counselling]          2719    1
#> marg[7: Individual counselling]     2091    1
#> marg[7: Self-help]                  2690    1
#> 
#> ---------------------------------------------------------------------- Study: 8 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[8: Group counselling]      0.12 0.08  0.01 0.06 0.10 0.16  0.31     2597
#> marg[8: Individual counselling] 0.08 0.04  0.02 0.05 0.07 0.10  0.17     1897
#> marg[8: Self-help]              0.05 0.04 -0.01 0.02 0.04 0.07  0.16     2175
#>                                 Tail_ESS Rhat
#> marg[8: Group counselling]          2592    1
#> marg[8: Individual counselling]     2453    1
#> marg[8: Self-help]                  2853    1
#> 
#> ---------------------------------------------------------------------- Study: 9 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[9: Group counselling]      0.19 0.10  0.03 0.12 0.18 0.25  0.41     2101
#> marg[9: Individual counselling] 0.13 0.05  0.05 0.09 0.13 0.16  0.25     1540
#> marg[9: Self-help]              0.08 0.07 -0.02 0.03 0.07 0.11  0.25     2082
#>                                 Tail_ESS Rhat
#> marg[9: Group counselling]          2584    1
#> marg[9: Individual counselling]     2092    1
#> marg[9: Self-help]                  2584    1
#> 
#> --------------------------------------------------------------------- Study: 10 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[10: Group counselling]      0.17 0.09  0.03 0.11 0.16 0.22  0.38     1925
#> marg[10: Individual counselling] 0.12 0.04  0.04 0.09 0.11 0.14  0.20     1243
#> marg[10: Self-help]              0.07 0.06 -0.02 0.03 0.06 0.10  0.21     1960
#>                                  Tail_ESS Rhat
#> marg[10: Group counselling]          2076    1
#> marg[10: Individual counselling]     2196    1
#> marg[10: Self-help]                  2249    1
#> 
#> --------------------------------------------------------------------- Study: 11 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[11: Group counselling]      0.05 0.04  0.01 0.03 0.05 0.07  0.15     2080
#> marg[11: Individual counselling] 0.03 0.02  0.01 0.02 0.03 0.04  0.07     1552
#> marg[11: Self-help]              0.02 0.02 -0.01 0.01 0.02 0.03  0.06     1974
#>                                  Tail_ESS Rhat
#> marg[11: Group counselling]          2511    1
#> marg[11: Individual counselling]     2240    1
#> marg[11: Self-help]                  2250    1
#> 
#> --------------------------------------------------------------------- Study: 12 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[12: Group counselling]      0.16 0.08  0.02 0.10 0.15 0.20  0.35     1900
#> marg[12: Individual counselling] 0.11 0.04  0.04 0.08 0.10 0.13  0.19     1206
#> marg[12: Self-help]              0.06 0.05 -0.02 0.02 0.05 0.09  0.20     1975
#>                                  Tail_ESS Rhat
#> marg[12: Group counselling]          2416    1
#> marg[12: Individual counselling]     1894    1
#> marg[12: Self-help]                  2276    1
#> 
#> --------------------------------------------------------------------- Study: 13 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[13: Group counselling]      0.12 0.08  0.02 0.06 0.10 0.16  0.31     2265
#> marg[13: Individual counselling] 0.08 0.04  0.02 0.05 0.07 0.10  0.17     1898
#> marg[13: Self-help]              0.05 0.04 -0.01 0.02 0.04 0.07  0.16     2149
#>                                  Tail_ESS Rhat
#> marg[13: Group counselling]          2461    1
#> marg[13: Individual counselling]     2127    1
#> marg[13: Self-help]                  2858    1
#> 
#> --------------------------------------------------------------------- Study: 14 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[14: Group counselling]      0.14 0.08  0.02 0.08 0.13 0.18  0.32     1961
#> marg[14: Individual counselling] 0.09 0.04  0.03 0.07 0.09 0.11  0.18     1356
#> marg[14: Self-help]              0.05 0.05 -0.02 0.02 0.05 0.08  0.18     1995
#>                                  Tail_ESS Rhat
#> marg[14: Group counselling]          2248    1
#> marg[14: Individual counselling]     1914    1
#> marg[14: Self-help]                  2418    1
#> 
#> --------------------------------------------------------------------- Study: 15 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[15: Group counselling]      0.12 0.07  0.01 0.06 0.10 0.16  0.29     2739
#> marg[15: Individual counselling] 0.08 0.05  0.01 0.05 0.07 0.11  0.19     2000
#> marg[15: Self-help]              0.05 0.05 -0.02 0.01 0.03 0.07  0.17     2381
#>                                  Tail_ESS Rhat
#> marg[15: Group counselling]          2831    1
#> marg[15: Individual counselling]     2613    1
#> marg[15: Self-help]                  2711    1
#> 
#> --------------------------------------------------------------------- Study: 16 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[16: Group counselling]      0.12 0.07  0.02 0.07 0.11 0.16  0.30     2135
#> marg[16: Individual counselling] 0.08 0.04  0.02 0.05 0.07 0.10  0.17     1622
#> marg[16: Self-help]              0.05 0.04 -0.01 0.02 0.04 0.06  0.15     2017
#>                                  Tail_ESS Rhat
#> marg[16: Group counselling]          2594    1
#> marg[16: Individual counselling]     2400    1
#> marg[16: Self-help]                  2332    1
#> 
#> --------------------------------------------------------------------- Study: 17 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[17: Group counselling]      0.14 0.08  0.02 0.09 0.13 0.18  0.32     1887
#> marg[17: Individual counselling] 0.09 0.04  0.03 0.07 0.09 0.11  0.17     1183
#> marg[17: Self-help]              0.06 0.05 -0.02 0.02 0.05 0.08  0.18     1976
#>                                  Tail_ESS Rhat
#> marg[17: Group counselling]          2341    1
#> marg[17: Individual counselling]     2046    1
#> marg[17: Self-help]                  2302    1
#> 
#> --------------------------------------------------------------------- Study: 18 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[18: Group counselling]      0.13 0.07  0.02 0.07 0.11 0.17  0.31     2057
#> marg[18: Individual counselling] 0.08 0.03  0.03 0.06 0.08 0.10  0.16     1346
#> marg[18: Self-help]              0.05 0.05 -0.01 0.02 0.04 0.07  0.16     2036
#>                                  Tail_ESS Rhat
#> marg[18: Group counselling]          2358    1
#> marg[18: Individual counselling]     2255    1
#> marg[18: Self-help]                  2235    1
#> 
#> --------------------------------------------------------------------- Study: 19 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[19: Group counselling]      0.19 0.09  0.03 0.12 0.18 0.24  0.40     1902
#> marg[19: Individual counselling] 0.13 0.05  0.05 0.10 0.13 0.16  0.23     1209
#> marg[19: Self-help]              0.08 0.06 -0.03 0.03 0.07 0.11  0.23     1961
#>                                  Tail_ESS Rhat
#> marg[19: Group counselling]          2218    1
#> marg[19: Individual counselling]     2033    1
#> marg[19: Self-help]                  2179    1
#> 
#> --------------------------------------------------------------------- Study: 20 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[20: Group counselling]      0.11 0.06  0.01 0.06 0.10 0.14  0.26     1920
#> marg[20: Individual counselling] 0.07 0.03  0.02 0.05 0.07 0.08  0.13     1209
#> marg[20: Self-help]              0.04 0.04 -0.01 0.01 0.03 0.06  0.13     1973
#>                                  Tail_ESS Rhat
#> marg[20: Group counselling]          2195    1
#> marg[20: Individual counselling]     1952    1
#> marg[20: Self-help]                  2330    1
#> 
#> --------------------------------------------------------------------- Study: 21 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[21: Group counselling]      0.23 0.10  0.04 0.16 0.22 0.29  0.43     2293
#> marg[21: Individual counselling] 0.17 0.06  0.05 0.13 0.17 0.21  0.28     1681
#> marg[21: Self-help]              0.10 0.08 -0.05 0.04 0.09 0.14  0.27     2269
#>                                  Tail_ESS Rhat
#> marg[21: Group counselling]          2616    1
#> marg[21: Individual counselling]     2260    1
#> marg[21: Self-help]                  2749    1
#> 
#> --------------------------------------------------------------------- Study: 22 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[22: Group counselling]      0.13 0.08  0.02 0.07 0.12 0.18  0.33     2946
#> marg[22: Individual counselling] 0.09 0.06  0.02 0.05 0.08 0.13  0.23     2331
#> marg[22: Self-help]              0.05 0.05 -0.02 0.02 0.04 0.07  0.17     2545
#>                                  Tail_ESS Rhat
#> marg[22: Group counselling]          2743    1
#> marg[22: Individual counselling]     2186    1
#> marg[22: Self-help]                  2916    1
#> 
#> --------------------------------------------------------------------- Study: 23 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[23: Group counselling]      0.14 0.09  0.02 0.08 0.13 0.19  0.36     2677
#> marg[23: Individual counselling] 0.10 0.06  0.02 0.06 0.09 0.13  0.23     2605
#> marg[23: Self-help]              0.06 0.06 -0.02 0.02 0.04 0.08  0.21     2183
#>                                  Tail_ESS Rhat
#> marg[23: Group counselling]          2183    1
#> marg[23: Individual counselling]     2608    1
#> marg[23: Self-help]                  2482    1
#> 
#> --------------------------------------------------------------------- Study: 24 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[24: Group counselling]      0.11 0.08  0.01 0.05 0.09 0.14  0.30     3094
#> marg[24: Individual counselling] 0.07 0.05  0.01 0.04 0.06 0.10  0.19     2744
#> marg[24: Self-help]              0.04 0.05 -0.01 0.01 0.03 0.06  0.17     2470
#>                                  Tail_ESS Rhat
#> marg[24: Group counselling]          2425    1
#> marg[24: Individual counselling]     2804    1
#> marg[24: Self-help]                  2839    1
#> 

# Since there are no covariates in the model, the marginal and conditional
# (log) odds ratios here coincide
marginal_effects(smk_fit_RE, mtype = "link")
#> ---------------------------------------------------------------------- Study: 1 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[1: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[1: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[1: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                 Tail_ESS Rhat
#> marg[1: Group counselling]          2195    1
#> marg[1: Individual counselling]     2093    1
#> marg[1: Self-help]                  2198    1
#> 
#> ---------------------------------------------------------------------- Study: 2 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[2: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[2: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[2: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                 Tail_ESS Rhat
#> marg[2: Group counselling]          2195    1
#> marg[2: Individual counselling]     2093    1
#> marg[2: Self-help]                  2198    1
#> 
#> ---------------------------------------------------------------------- Study: 3 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[3: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[3: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[3: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                 Tail_ESS Rhat
#> marg[3: Group counselling]          2195    1
#> marg[3: Individual counselling]     2093    1
#> marg[3: Self-help]                  2198    1
#> 
#> ---------------------------------------------------------------------- Study: 4 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[4: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[4: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[4: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                 Tail_ESS Rhat
#> marg[4: Group counselling]          2195    1
#> marg[4: Individual counselling]     2093    1
#> marg[4: Self-help]                  2198    1
#> 
#> ---------------------------------------------------------------------- Study: 5 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[5: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[5: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[5: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                 Tail_ESS Rhat
#> marg[5: Group counselling]          2195    1
#> marg[5: Individual counselling]     2093    1
#> marg[5: Self-help]                  2198    1
#> 
#> ---------------------------------------------------------------------- Study: 6 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[6: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[6: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[6: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                 Tail_ESS Rhat
#> marg[6: Group counselling]          2195    1
#> marg[6: Individual counselling]     2093    1
#> marg[6: Self-help]                  2198    1
#> 
#> ---------------------------------------------------------------------- Study: 7 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[7: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[7: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[7: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                 Tail_ESS Rhat
#> marg[7: Group counselling]          2195    1
#> marg[7: Individual counselling]     2093    1
#> marg[7: Self-help]                  2198    1
#> 
#> ---------------------------------------------------------------------- Study: 8 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[8: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[8: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[8: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                 Tail_ESS Rhat
#> marg[8: Group counselling]          2195    1
#> marg[8: Individual counselling]     2093    1
#> marg[8: Self-help]                  2198    1
#> 
#> ---------------------------------------------------------------------- Study: 9 ---- 
#> 
#>                                 mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[9: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[9: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[9: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                 Tail_ESS Rhat
#> marg[9: Group counselling]          2195    1
#> marg[9: Individual counselling]     2093    1
#> marg[9: Self-help]                  2198    1
#> 
#> --------------------------------------------------------------------- Study: 10 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[10: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[10: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[10: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                  Tail_ESS Rhat
#> marg[10: Group counselling]          2195    1
#> marg[10: Individual counselling]     2093    1
#> marg[10: Self-help]                  2198    1
#> 
#> --------------------------------------------------------------------- Study: 11 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[11: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[11: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[11: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                  Tail_ESS Rhat
#> marg[11: Group counselling]          2195    1
#> marg[11: Individual counselling]     2093    1
#> marg[11: Self-help]                  2198    1
#> 
#> --------------------------------------------------------------------- Study: 12 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[12: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[12: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[12: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                  Tail_ESS Rhat
#> marg[12: Group counselling]          2195    1
#> marg[12: Individual counselling]     2093    1
#> marg[12: Self-help]                  2198    1
#> 
#> --------------------------------------------------------------------- Study: 13 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[13: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[13: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[13: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                  Tail_ESS Rhat
#> marg[13: Group counselling]          2195    1
#> marg[13: Individual counselling]     2093    1
#> marg[13: Self-help]                  2198    1
#> 
#> --------------------------------------------------------------------- Study: 14 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[14: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[14: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[14: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                  Tail_ESS Rhat
#> marg[14: Group counselling]          2195    1
#> marg[14: Individual counselling]     2093    1
#> marg[14: Self-help]                  2198    1
#> 
#> --------------------------------------------------------------------- Study: 15 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[15: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[15: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[15: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                  Tail_ESS Rhat
#> marg[15: Group counselling]          2195    1
#> marg[15: Individual counselling]     2093    1
#> marg[15: Self-help]                  2198    1
#> 
#> --------------------------------------------------------------------- Study: 16 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[16: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[16: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[16: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                  Tail_ESS Rhat
#> marg[16: Group counselling]          2195    1
#> marg[16: Individual counselling]     2093    1
#> marg[16: Self-help]                  2198    1
#> 
#> --------------------------------------------------------------------- Study: 17 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[17: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[17: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[17: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                  Tail_ESS Rhat
#> marg[17: Group counselling]          2195    1
#> marg[17: Individual counselling]     2093    1
#> marg[17: Self-help]                  2198    1
#> 
#> --------------------------------------------------------------------- Study: 18 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[18: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[18: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[18: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                  Tail_ESS Rhat
#> marg[18: Group counselling]          2195    1
#> marg[18: Individual counselling]     2093    1
#> marg[18: Self-help]                  2198    1
#> 
#> --------------------------------------------------------------------- Study: 19 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[19: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[19: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[19: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                  Tail_ESS Rhat
#> marg[19: Group counselling]          2195    1
#> marg[19: Individual counselling]     2093    1
#> marg[19: Self-help]                  2198    1
#> 
#> --------------------------------------------------------------------- Study: 20 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[20: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[20: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[20: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                  Tail_ESS Rhat
#> marg[20: Group counselling]          2195    1
#> marg[20: Individual counselling]     2093    1
#> marg[20: Self-help]                  2198    1
#> 
#> --------------------------------------------------------------------- Study: 21 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[21: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[21: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[21: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                  Tail_ESS Rhat
#> marg[21: Group counselling]          2195    1
#> marg[21: Individual counselling]     2093    1
#> marg[21: Self-help]                  2198    1
#> 
#> --------------------------------------------------------------------- Study: 22 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[22: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[22: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[22: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                  Tail_ESS Rhat
#> marg[22: Group counselling]          2195    1
#> marg[22: Individual counselling]     2093    1
#> marg[22: Self-help]                  2198    1
#> 
#> --------------------------------------------------------------------- Study: 23 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[23: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[23: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[23: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                  Tail_ESS Rhat
#> marg[23: Group counselling]          2195    1
#> marg[23: Individual counselling]     2093    1
#> marg[23: Self-help]                  2198    1
#> 
#> --------------------------------------------------------------------- Study: 24 ---- 
#> 
#>                                  mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[24: Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> marg[24: Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> marg[24: Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                                  Tail_ESS Rhat
#> marg[24: Group counselling]          2195    1
#> marg[24: Individual counselling]     2093    1
#> marg[24: Self-help]                  2198    1
#> 
relative_effects(smk_fit_RE)
#>                           mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> d[Group counselling]      1.10 0.44  0.25 0.82 1.09 1.37  2.02     1888
#> d[Individual counselling] 0.84 0.24  0.38 0.68 0.83 0.99  1.31     1184
#> d[Self-help]              0.51 0.39 -0.24 0.25 0.50 0.75  1.34     1962
#>                           Tail_ESS Rhat
#> d[Group counselling]          2195    1
#> d[Individual counselling]     2093    1
#> d[Self-help]                  2198    1

# Marginal risk differences in a population with 67 observed events out of
# 566 individuals on No Intervention, corresponding to a Beta(67, 566 - 67)
# distribution on the baseline probability of response
(smk_rd_RE <- marginal_effects(smk_fit_RE,
                               baseline = distr(qbeta, 67, 566 - 67),
                               baseline_type = "response",
                               mtype = "difference"))
#>                              mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[Group counselling]      0.18 0.09  0.03 0.11 0.17 0.23  0.38     1893
#> marg[Individual counselling] 0.12 0.04  0.04 0.09 0.12 0.15  0.22     1219
#> marg[Self-help]              0.07 0.06 -0.02 0.03 0.06 0.10  0.22     1961
#>                              Tail_ESS Rhat
#> marg[Group counselling]          2206    1
#> marg[Individual counselling]     2157    1
#> marg[Self-help]                  2169    1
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
#> marg[FIXTURE: ETN]     1.63 0.09 1.47 1.58 1.63 1.69  1.80     4985     3520
#> marg[FIXTURE: IXE_Q2W] 2.98 0.09 2.81 2.92 2.99 3.05  3.16     5914     3397
#> marg[FIXTURE: IXE_Q4W] 2.58 0.09 2.41 2.52 2.57 2.64  2.75     6153     3140
#> marg[FIXTURE: SEC_150] 2.18 0.11 1.96 2.11 2.18 2.26  2.41     4736     3411
#> marg[FIXTURE: SEC_300] 2.49 0.12 2.25 2.41 2.48 2.57  2.72     5447     3446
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
#> marg[UNCOVER-1: ETN]     1.48 0.08 1.33 1.43 1.48 1.54  1.65     5009     3661
#> marg[UNCOVER-1: IXE_Q2W] 2.87 0.08 2.71 2.82 2.87 2.93  3.04     5669     2992
#> marg[UNCOVER-1: IXE_Q4W] 2.46 0.08 2.31 2.41 2.46 2.52  2.62     6169     3338
#> marg[UNCOVER-1: SEC_150] 2.07 0.12 1.85 2.00 2.08 2.15  2.30     5333     3439
#> marg[UNCOVER-1: SEC_300] 2.37 0.12 2.14 2.29 2.38 2.46  2.61     6298     3597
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
#> marg[UNCOVER-2: ETN]     1.49 0.08 1.33 1.43 1.48 1.54  1.64     5221     3567
#> marg[UNCOVER-2: IXE_Q2W] 2.87 0.08 2.71 2.82 2.87 2.93  3.04     5826     2883
#> marg[UNCOVER-2: IXE_Q4W] 2.47 0.08 2.32 2.41 2.46 2.52  2.62     6339     3470
#> marg[UNCOVER-2: SEC_150] 2.08 0.11 1.85 2.00 2.08 2.15  2.30     5436     3446
#> marg[UNCOVER-2: SEC_300] 2.38 0.12 2.14 2.29 2.38 2.46  2.61     6572     3434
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
#> marg[UNCOVER-3: ETN]     1.50 0.08 1.35 1.45 1.50 1.55  1.66     5255     3653
#> marg[UNCOVER-3: IXE_Q2W] 2.89 0.08 2.73 2.84 2.89 2.95  3.06     5985     2955
#> marg[UNCOVER-3: IXE_Q4W] 2.48 0.08 2.34 2.43 2.48 2.54  2.64     6477     3174
#> marg[UNCOVER-3: SEC_150] 2.09 0.11 1.88 2.02 2.09 2.17  2.32     5332     3330
#> marg[UNCOVER-3: SEC_300] 2.40 0.12 2.17 2.31 2.39 2.48  2.63     6364     3380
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
#> marg[New 1: ETN]     1.23 0.22 0.82 1.08 1.23 1.38  1.66     6236     3277    1
#> marg[New 1: IXE_Q2W] 2.85 0.21 2.43 2.71 2.86 3.00  3.27     7537     3120    1
#> marg[New 1: IXE_Q4W] 2.44 0.21 2.03 2.30 2.45 2.59  2.85     7817     3451    1
#> marg[New 1: SEC_150] 2.05 0.22 1.62 1.90 2.05 2.20  2.49     7287     3454    1
#> marg[New 1: SEC_300] 2.35 0.22 1.91 2.20 2.36 2.51  2.79     7358     3414    1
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
#> marg[Attal2012: Thal vs. Len, 1]     5 -0.15 0.03 -0.22 -0.17 -0.15 -0.13 -0.09
#>                                  Bulk_ESS Tail_ESS Rhat
#> marg[Attal2012: Len vs. Pbo, 1]      5103     3114    1
#> marg[Attal2012: Thal vs. Pbo, 1]     5528     2991    1
#> marg[Attal2012: Thal vs. Len, 1]     5051     3211    1
#> 
#> ------------------------------------------------------------ Study: Jackson2019 ---- 
#> 
#>                                    .time  mean   sd  2.5%   25%   50%   75%
#> marg[Jackson2019: Len vs. Pbo, 1]      5  0.19 0.02  0.16  0.18  0.20  0.21
#> marg[Jackson2019: Thal vs. Pbo, 1]     5  0.04 0.03 -0.02  0.02  0.04  0.06
#> marg[Jackson2019: Thal vs. Len, 1]     5 -0.15 0.04 -0.22 -0.18 -0.16 -0.13
#>                                    97.5% Bulk_ESS Tail_ESS Rhat
#> marg[Jackson2019: Len vs. Pbo, 1]   0.22     5212     3064    1
#> marg[Jackson2019: Thal vs. Pbo, 1]  0.10     5538     2980    1
#> marg[Jackson2019: Thal vs. Len, 1] -0.09     5092     3068    1
#> 
#> ----------------------------------------------------------- Study: McCarthy2012 ---- 
#> 
#>                                     .time  mean   sd  2.5%   25%   50%   75%
#> marg[McCarthy2012: Len vs. Pbo, 1]      5  0.19 0.02  0.16  0.18  0.20  0.21
#> marg[McCarthy2012: Thal vs. Pbo, 1]     5  0.04 0.03 -0.02  0.02  0.04  0.06
#> marg[McCarthy2012: Thal vs. Len, 1]     5 -0.15 0.04 -0.23 -0.18 -0.15 -0.13
#>                                     97.5% Bulk_ESS Tail_ESS Rhat
#> marg[McCarthy2012: Len vs. Pbo, 1]   0.22     5193     3139    1
#> marg[McCarthy2012: Thal vs. Pbo, 1]  0.10     5539     3039    1
#> marg[McCarthy2012: Thal vs. Len, 1] -0.09     5076     3056    1
#> 
#> ------------------------------------------------------------- Study: Morgan2012 ---- 
#> 
#>                                   .time  mean   sd  2.5%   25%   50%   75%
#> marg[Morgan2012: Len vs. Pbo, 1]      5  0.19 0.02  0.16  0.18  0.19  0.21
#> marg[Morgan2012: Thal vs. Pbo, 1]     5  0.04 0.03 -0.02  0.02  0.04  0.06
#> marg[Morgan2012: Thal vs. Len, 1]     5 -0.15 0.04 -0.23 -0.18 -0.15 -0.13
#>                                   97.5% Bulk_ESS Tail_ESS Rhat
#> marg[Morgan2012: Len vs. Pbo, 1]   0.22     5177     2879    1
#> marg[Morgan2012: Thal vs. Pbo, 1]  0.10     5550     3058    1
#> marg[Morgan2012: Thal vs. Len, 1] -0.09     5084     3044    1
#> 
#> ------------------------------------------------------------ Study: Palumbo2014 ---- 
#> 
#>                                    .time  mean   sd  2.5%   25%   50%   75%
#> marg[Palumbo2014: Len vs. Pbo, 1]      5  0.19 0.02  0.16  0.18  0.19  0.20
#> marg[Palumbo2014: Thal vs. Pbo, 1]     5  0.04 0.03 -0.02  0.02  0.04  0.06
#> marg[Palumbo2014: Thal vs. Len, 1]     5 -0.15 0.03 -0.22 -0.17 -0.15 -0.13
#>                                    97.5% Bulk_ESS Tail_ESS Rhat
#> marg[Palumbo2014: Len vs. Pbo, 1]   0.22     5094     3164    1
#> marg[Palumbo2014: Thal vs. Pbo, 1]  0.10     5497     3094    1
#> marg[Palumbo2014: Thal vs. Len, 1] -0.09     5045     3255    1
#> 

# Marginal difference in RMST up to 5 years
marginal_effects(ndmm_fit, type = "rmst", mtype = "difference", times = 5)
#> -------------------------------------------------------------- Study: Attal2012 ---- 
#> 
#>                          .time mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[Attal2012: Len, 1]      5 0.69 0.06  0.58 0.65 0.69 0.73  0.80     5175
#> marg[Attal2012: Thal, 1]     5 0.15 0.12 -0.09 0.07 0.15 0.23  0.38     5560
#>                          Tail_ESS Rhat
#> marg[Attal2012: Len, 1]      2965    1
#> marg[Attal2012: Thal, 1]     2957    1
#> 
#> ------------------------------------------------------------ Study: Jackson2019 ---- 
#> 
#>                            .time mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[Jackson2019: Len, 1]      5 0.74 0.06  0.62 0.70 0.74 0.78  0.86     5064
#> marg[Jackson2019: Thal, 1]     5 0.16 0.13 -0.10 0.08 0.16 0.25  0.40     5546
#>                            Tail_ESS Rhat
#> marg[Jackson2019: Len, 1]      3001    1
#> marg[Jackson2019: Thal, 1]     3003    1
#> 
#> ----------------------------------------------------------- Study: McCarthy2012 ---- 
#> 
#>                             .time mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[McCarthy2012: Len, 1]      5 0.64 0.05  0.54 0.60 0.64 0.68  0.74     5082
#> marg[McCarthy2012: Thal, 1]     5 0.14 0.11 -0.09 0.07 0.14 0.22  0.36     5547
#>                             Tail_ESS Rhat
#> marg[McCarthy2012: Len, 1]      3112    1
#> marg[McCarthy2012: Thal, 1]     2963    1
#> 
#> ------------------------------------------------------------- Study: Morgan2012 ---- 
#> 
#>                           .time mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[Morgan2012: Len, 1]      5 0.76 0.06  0.65 0.72 0.76 0.80  0.87     5295
#> marg[Morgan2012: Thal, 1]     5 0.17 0.13 -0.10 0.08 0.17 0.26  0.43     5529
#>                           Tail_ESS Rhat
#> marg[Morgan2012: Len, 1]      3109    1
#> marg[Morgan2012: Thal, 1]     2934    1
#> 
#> ------------------------------------------------------------ Study: Palumbo2014 ---- 
#> 
#>                            .time mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS
#> marg[Palumbo2014: Len, 1]      5 0.75 0.06  0.63 0.71 0.75 0.80  0.87     4987
#> marg[Palumbo2014: Thal, 1]     5 0.16 0.13 -0.10 0.08 0.16 0.25  0.41     5546
#>                            Tail_ESS Rhat
#> marg[Palumbo2014: Len, 1]      2992    1
#> marg[Palumbo2014: Thal, 1]     3003    1
#> 

# Marginal median survival time ratios
marginal_effects(ndmm_fit, type = "median", mtype = "ratio")
#> -------------------------------------------------------------- Study: Attal2012 ---- 
#> 
#>                       mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> marg[Attal2012: Len]  1.52 0.06 1.40 1.47 1.51 1.56  1.64     4978     2964
#> marg[Attal2012: Thal] 1.09 0.08 0.95 1.04 1.09 1.14  1.24     5579     2933
#>                       Rhat
#> marg[Attal2012: Len]     1
#> marg[Attal2012: Thal]    1
#> 
#> ------------------------------------------------------------ Study: Jackson2019 ---- 
#> 
#>                         mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> marg[Jackson2019: Len]  1.78 0.08 1.62 1.72 1.78 1.84  1.95     4978     2747
#> marg[Jackson2019: Thal] 1.13 0.11 0.93 1.06 1.13 1.20  1.35     5563     2980
#>                         Rhat
#> marg[Jackson2019: Len]     1
#> marg[Jackson2019: Thal]    1
#> 
#> ----------------------------------------------------------- Study: McCarthy2012 ---- 
#> 
#>                          mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> marg[McCarthy2012: Len]  1.52 0.06 1.41 1.48 1.52 1.56  1.65     5272     3135
#> marg[McCarthy2012: Thal] 1.09 0.08 0.95 1.04 1.09 1.15  1.25     5506     3033
#>                          Rhat
#> marg[McCarthy2012: Len]     1
#> marg[McCarthy2012: Thal]    1
#> 
#> ------------------------------------------------------------- Study: Morgan2012 ---- 
#> 
#>                        mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> marg[Morgan2012: Len]  1.85 0.10 1.66 1.78 1.84 1.91  2.06     5265     3269
#> marg[Morgan2012: Thal] 1.14 0.12 0.93 1.06 1.14 1.22  1.38     5494     3058
#>                        Rhat
#> marg[Morgan2012: Len]     1
#> marg[Morgan2012: Thal]    1
#> 
#> ------------------------------------------------------------ Study: Palumbo2014 ---- 
#> 
#>                         mean  sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS
#> marg[Palumbo2014: Len]  1.71 0.1 1.53 1.64 1.70 1.77  1.91     4530     3032
#> marg[Palumbo2014: Thal] 1.12 0.1 0.94 1.05 1.12 1.19  1.33     5476     2971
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
