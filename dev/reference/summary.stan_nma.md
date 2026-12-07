# Posterior summaries from `stan_nma` objects

Posterior summaries of model parameters in `stan_nma` objects may be
produced using the [`summary()`](https://rdrr.io/r/base/summary.html)
method and plotted with the
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method. NOTE:
To produce relative effects, absolute predictions, or posterior ranks,
see
[`relative_effects()`](https://dmphillippo.github.io/multinma/dev/reference/relative_effects.md),
[`predict.stan_nma()`](https://dmphillippo.github.io/multinma/dev/reference/predict.stan_nma.md),
[`posterior_ranks()`](https://dmphillippo.github.io/multinma/dev/reference/posterior_ranks.md),
[`posterior_rank_probs()`](https://dmphillippo.github.io/multinma/dev/reference/posterior_ranks.md).

## Usage

``` r
# S3 method for class 'stan_nma'
summary(object, ..., pars, include, probs = c(0.025, 0.25, 0.5, 0.75, 0.975))

# S3 method for class 'stan_nma'
plot(
  x,
  ...,
  pars,
  include,
  stat = "pointinterval",
  orientation = c("horizontal", "vertical", "y", "x"),
  ref_line = NA_real_
)
```

## Arguments

- ...:

  Additional arguments passed on to other methods

- pars, include:

  See
  [`rstan::extract()`](https://mc-stan.org/rstan/reference/stanfit-method-extract.html)

- probs:

  Numeric vector of specifying quantiles of interest, default
  `c(0.025, 0.25, 0.5, 0.75, 0.975)`

- x, object:

  A `stan_nma` object

- stat:

  Character string specifying the `ggdist` plot stat to use, default
  `"pointinterval"`

- orientation:

  Whether the `ggdist` geom is drawn horizontally (`"horizontal"`) or
  vertically (`"vertical"`), default `"horizontal"`

- ref_line:

  Numeric vector of positions for reference lines, by default no
  reference lines are drawn

- summary:

  Logical, calculate posterior summaries? Default `TRUE`.

## Value

A
[nma_summary](https://dmphillippo.github.io/multinma/dev/reference/nma_summary-class.md)
object

## Details

The [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method is a
shortcut for `plot(summary(stan_nma))`. For details of plotting options,
see
[`plot.nma_summary()`](https://dmphillippo.github.io/multinma/dev/reference/plot.nma_summary.md).

## See also

[`plot.nma_summary()`](https://dmphillippo.github.io/multinma/dev/reference/plot.nma_summary.md),
[`relative_effects()`](https://dmphillippo.github.io/multinma/dev/reference/relative_effects.md),
[`predict.stan_nma()`](https://dmphillippo.github.io/multinma/dev/reference/predict.stan_nma.md),
[`posterior_ranks()`](https://dmphillippo.github.io/multinma/dev/reference/posterior_ranks.md),
[`posterior_rank_probs()`](https://dmphillippo.github.io/multinma/dev/reference/posterior_ranks.md)

## Examples

``` r
## Smoking cessation
# \donttest{
# Run smoking RE NMA example if not already available
if (!exists("smk_fit_RE")) example("example_smk_re", run.donttest = TRUE)
# }
# \donttest{
# Summary and plot of all model parameters
summary(smk_fit_RE)
#>                                    mean   sd  2.5%   25%   50%   75% 97.5%
#> mu[1]                             -2.78 0.32 -3.44 -2.99 -2.78 -2.56 -2.20
#> mu[2]                             -2.62 0.79 -4.21 -3.14 -2.61 -2.10 -1.09
#> mu[3]                             -2.14 0.12 -2.38 -2.22 -2.14 -2.06 -1.91
#> mu[4]                             -4.05 0.57 -5.22 -4.41 -4.01 -3.65 -3.07
#> mu[5]                             -2.16 0.14 -2.43 -2.25 -2.15 -2.06 -1.89
#> mu[6]                             -3.38 0.72 -4.92 -3.84 -3.33 -2.87 -2.14
#> mu[7]                             -3.01 0.45 -3.99 -3.28 -2.98 -2.70 -2.23
#> mu[8]                             -2.68 0.58 -3.94 -3.03 -2.63 -2.28 -1.68
#> mu[9]                             -1.85 0.42 -2.73 -2.12 -1.83 -1.56 -1.06
#> mu[10]                            -2.08 0.12 -2.32 -2.17 -2.08 -2.00 -1.85
#> mu[11]                            -3.63 0.24 -4.11 -3.79 -3.62 -3.46 -3.19
#> mu[12]                            -2.22 0.13 -2.48 -2.31 -2.22 -2.13 -1.97
#> mu[13]                            -2.67 0.44 -3.59 -2.95 -2.64 -2.36 -1.87
#> mu[14]                            -2.41 0.23 -2.88 -2.57 -2.40 -2.25 -1.98
#> mu[15]                            -2.68 0.74 -4.30 -3.11 -2.61 -2.16 -1.44
#> mu[16]                            -2.62 0.34 -3.34 -2.83 -2.60 -2.38 -1.98
#> mu[17]                            -2.38 0.11 -2.60 -2.45 -2.37 -2.30 -2.17
#> mu[18]                            -2.57 0.27 -3.13 -2.74 -2.56 -2.38 -2.05
#> mu[19]                            -1.90 0.13 -2.16 -1.98 -1.90 -1.82 -1.66
#> mu[20]                            -2.80 0.12 -3.05 -2.88 -2.80 -2.71 -2.56
#> mu[21]                            -1.13 0.80 -2.79 -1.62 -1.11 -0.61  0.43
#> mu[22]                            -2.43 0.84 -4.10 -2.97 -2.43 -1.88 -0.82
#> mu[23]                            -2.31 0.82 -3.94 -2.84 -2.31 -1.78 -0.70
#> mu[24]                            -2.82 0.86 -4.48 -3.38 -2.79 -2.26 -1.19
#> d[Group counselling]               1.10 0.44  0.25  0.82  1.09  1.37  2.02
#> d[Individual counselling]          0.84 0.24  0.38  0.68  0.83  0.99  1.31
#> d[Self-help]                       0.51 0.39 -0.24  0.25  0.50  0.75  1.34
#> tau                                0.83 0.18  0.54  0.70  0.81  0.93  1.25
#> delta[1: Individual counselling]   1.07 0.37  0.36  0.82  1.07  1.32  1.82
#> delta[1: Group counselling]        0.37 0.42 -0.46  0.09  0.38  0.66  1.17
#> delta[2: Self-help]                0.72 0.81 -0.86  0.19  0.71  1.23  2.35
#> delta[2: Individual counselling]   0.81 0.79 -0.74  0.30  0.80  1.32  2.38
#> delta[2: Group counselling]        1.04 0.80 -0.50  0.51  1.03  1.56  2.68
#> delta[3: Individual counselling]   2.17 0.14  1.89  2.07  2.16  2.26  2.45
#> delta[4: Individual counselling]   0.90 0.59 -0.18  0.50  0.88  1.27  2.08
#> delta[5: Individual counselling]   0.44 0.16  0.14  0.33  0.43  0.54  0.75
#> delta[6: Individual counselling]   1.69 0.71  0.43  1.20  1.63  2.13  3.22
#> delta[7: Individual counselling]   2.13 0.49  1.23  1.81  2.10  2.43  3.17
#> delta[8: Individual counselling]   1.63 0.59  0.60  1.23  1.58  1.99  2.87
#> delta[9: Individual counselling]   0.59 0.46 -0.30  0.28  0.58  0.90  1.50
#> delta[10: Self-help]               0.01 0.17 -0.33 -0.11  0.01  0.12  0.34
#> delta[11: Self-help]               0.41 0.31 -0.18  0.20  0.41  0.62  1.02
#> delta[12: Individual counselling]  0.41 0.16  0.09  0.30  0.41  0.52  0.74
#> delta[13: Individual counselling]  0.39 0.49 -0.54  0.06  0.39  0.70  1.36
#> delta[14: Individual counselling]  0.63 0.28  0.09  0.44  0.62  0.81  1.19
#> delta[15: Group counselling]       2.13 0.77  0.79  1.61  2.08  2.58  3.78
#> delta[16: Self-help]               0.65 0.40 -0.12  0.37  0.63  0.91  1.47
#> delta[17: Individual counselling]  0.55 0.14  0.29  0.46  0.55  0.65  0.83
#> delta[18: Individual counselling]  0.03 0.31 -0.58 -0.18  0.02  0.24  0.65
#> delta[19: Individual counselling] -0.19 0.17 -0.53 -0.31 -0.19 -0.08  0.17
#> delta[20: Individual counselling]  0.08 0.19 -0.29 -0.05  0.08  0.21  0.44
#> delta[21: Self-help]               0.70 0.80 -0.84  0.18  0.67  1.19  2.40
#> delta[21: Individual counselling]  0.65 0.78 -0.88  0.16  0.64  1.13  2.23
#> delta[22: Self-help]               0.35 0.83 -1.24 -0.20  0.35  0.88  1.94
#> delta[22: Group counselling]       1.31 0.84 -0.27  0.76  1.31  1.85  3.00
#> delta[23: Individual counselling]  0.67 0.81 -0.93  0.13  0.67  1.18  2.27
#> delta[23: Group counselling]       1.26 0.83 -0.33  0.72  1.25  1.80  2.98
#> delta[24: Individual counselling]  1.06 0.82 -0.55  0.51  1.03  1.59  2.71
#> delta[24: Group counselling]       0.91 0.86 -0.79  0.34  0.90  1.48  2.61
#>                                   Bulk_ESS Tail_ESS Rhat
#> mu[1]                                 4313     2948 1.00
#> mu[2]                                 2500     2388 1.00
#> mu[3]                                 7864     2900 1.00
#> mu[4]                                 4151     3104 1.00
#> mu[5]                                 6306     2650 1.00
#> mu[6]                                 3361     2926 1.00
#> mu[7]                                 3286     1879 1.00
#> mu[8]                                 3183     2640 1.00
#> mu[9]                                 5758     2917 1.00
#> mu[10]                                8137     2711 1.00
#> mu[11]                                6340     2449 1.00
#> mu[12]                                7477     3000 1.00
#> mu[13]                                4315     3450 1.00
#> mu[14]                                6299     3163 1.00
#> mu[15]                                2625     2978 1.00
#> mu[16]                                5605     3062 1.00
#> mu[17]                                6628     3144 1.00
#> mu[18]                                5418     2832 1.00
#> mu[19]                                7447     2687 1.01
#> mu[20]                                6545     2938 1.00
#> mu[21]                                2750     2512 1.00
#> mu[22]                                2535     2416 1.00
#> mu[23]                                2796     2453 1.00
#> mu[24]                                3166     3300 1.00
#> d[Group counselling]                  1888     2195 1.00
#> d[Individual counselling]             1184     2093 1.00
#> d[Self-help]                          1962     2198 1.00
#> tau                                   1109     2004 1.00
#> delta[1: Individual counselling]      4612     3472 1.00
#> delta[1: Group counselling]           4439     3630 1.00
#> delta[2: Self-help]                   2660     2741 1.00
#> delta[2: Individual counselling]      2507     2304 1.00
#> delta[2: Group counselling]           2528     2421 1.00
#> delta[3: Individual counselling]      6192     3304 1.00
#> delta[4: Individual counselling]      4286     3337 1.00
#> delta[5: Individual counselling]      6071     2798 1.00
#> delta[6: Individual counselling]      2975     2703 1.00
#> delta[7: Individual counselling]      3165     2490 1.00
#> delta[8: Individual counselling]      2978     2657 1.00
#> delta[9: Individual counselling]      5342     3026 1.00
#> delta[10: Self-help]                  5816     3461 1.00
#> delta[11: Self-help]                  5531     3283 1.00
#> delta[12: Individual counselling]     5738     3543 1.00
#> delta[13: Individual counselling]     4135     3388 1.00
#> delta[14: Individual counselling]     4877     3489 1.00
#> delta[15: Group counselling]          2536     2811 1.00
#> delta[16: Self-help]                  5047     3296 1.00
#> delta[17: Individual counselling]     6163     3286 1.00
#> delta[18: Individual counselling]     5047     3106 1.00
#> delta[19: Individual counselling]     5427     3208 1.00
#> delta[20: Individual counselling]     4874     3453 1.00
#> delta[21: Self-help]                  2755     2660 1.00
#> delta[21: Individual counselling]     2722     2507 1.00
#> delta[22: Self-help]                  2675     2867 1.00
#> delta[22: Group counselling]          2548     2461 1.00
#> delta[23: Individual counselling]     3002     2989 1.00
#> delta[23: Group counselling]          2828     2763 1.00
#> delta[24: Individual counselling]     3355     3107 1.00
#> delta[24: Group counselling]          3351     2984 1.00
plot(smk_fit_RE)


# Summary and plot of heterogeneity tau only
summary(smk_fit_RE, pars = "tau")
#>     mean   sd 2.5% 25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> tau 0.83 0.18 0.54 0.7 0.81 0.93  1.25     1109     2004    1
plot(smk_fit_RE, pars = "tau")


# Customising plot output
plot(smk_fit_RE,
     pars = c("d", "tau"),
     stat = "halfeye",
     ref_line = 0)

# }
```
