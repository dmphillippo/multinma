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
#> mu[1]                             -2.79 0.33 -3.48 -3.00 -2.78 -2.55 -2.18
#> mu[2]                             -2.60 0.77 -4.15 -3.09 -2.59 -2.10 -1.14
#> mu[3]                             -2.14 0.12 -2.38 -2.22 -2.14 -2.06 -1.91
#> mu[4]                             -4.04 0.57 -5.26 -4.40 -4.01 -3.64 -3.04
#> mu[5]                             -2.16 0.14 -2.43 -2.25 -2.15 -2.06 -1.89
#> mu[6]                             -3.42 0.73 -5.16 -3.84 -3.34 -2.91 -2.20
#> mu[7]                             -3.02 0.45 -4.01 -3.29 -2.99 -2.70 -2.23
#> mu[8]                             -2.70 0.60 -4.01 -3.06 -2.66 -2.31 -1.65
#> mu[9]                             -1.84 0.41 -2.69 -2.12 -1.83 -1.55 -1.08
#> mu[10]                            -2.08 0.12 -2.33 -2.16 -2.08 -2.00 -1.85
#> mu[11]                            -3.62 0.24 -4.11 -3.78 -3.61 -3.46 -3.17
#> mu[12]                            -2.22 0.13 -2.49 -2.31 -2.22 -2.13 -1.96
#> mu[13]                            -2.67 0.44 -3.60 -2.95 -2.66 -2.36 -1.86
#> mu[14]                            -2.41 0.23 -2.89 -2.56 -2.41 -2.26 -1.98
#> mu[15]                            -2.69 0.76 -4.35 -3.12 -2.60 -2.16 -1.42
#> mu[16]                            -2.61 0.34 -3.29 -2.82 -2.59 -2.37 -2.00
#> mu[17]                            -2.38 0.11 -2.59 -2.45 -2.37 -2.30 -2.17
#> mu[18]                            -2.57 0.27 -3.13 -2.75 -2.56 -2.38 -2.06
#> mu[19]                            -1.90 0.12 -2.15 -1.98 -1.90 -1.82 -1.66
#> mu[20]                            -2.81 0.12 -3.06 -2.88 -2.80 -2.72 -2.57
#> mu[21]                            -1.11 0.81 -2.73 -1.63 -1.11 -0.59  0.48
#> mu[22]                            -2.40 0.86 -4.19 -2.94 -2.36 -1.83 -0.77
#> mu[23]                            -2.29 0.82 -3.89 -2.82 -2.28 -1.75 -0.73
#> mu[24]                            -2.82 0.85 -4.54 -3.37 -2.80 -2.27 -1.12
#> d[Group counselling]               1.10 0.44  0.26  0.80  1.09  1.39  1.98
#> d[Individual counselling]          0.85 0.23  0.40  0.69  0.84  1.00  1.32
#> d[Self-help]                       0.49 0.40 -0.29  0.23  0.49  0.75  1.33
#> tau                                0.84 0.19  0.54  0.71  0.81  0.94  1.25
#> delta[1: Individual counselling]   1.08 0.39  0.34  0.81  1.07  1.34  1.87
#> delta[1: Group counselling]        0.38 0.43 -0.47  0.10  0.38  0.67  1.24
#> delta[2: Self-help]                0.70 0.80 -0.84  0.16  0.68  1.22  2.29
#> delta[2: Individual counselling]   0.79 0.77 -0.70  0.29  0.78  1.30  2.34
#> delta[2: Group counselling]        1.02 0.78 -0.47  0.51  1.01  1.52  2.62
#> delta[3: Individual counselling]   2.16 0.14  1.89  2.07  2.16  2.26  2.45
#> delta[4: Individual counselling]   0.90 0.58 -0.19  0.50  0.88  1.28  2.11
#> delta[5: Individual counselling]   0.44 0.15  0.14  0.33  0.43  0.54  0.75
#> delta[6: Individual counselling]   1.73 0.74  0.45  1.22  1.65  2.15  3.44
#> delta[7: Individual counselling]   2.14 0.49  1.24  1.81  2.12  2.44  3.22
#> delta[8: Individual counselling]   1.65 0.60  0.60  1.24  1.61  2.00  2.98
#> delta[9: Individual counselling]   0.59 0.46 -0.29  0.28  0.58  0.91  1.47
#> delta[10: Self-help]               0.01 0.17 -0.32 -0.11  0.01  0.13  0.34
#> delta[11: Self-help]               0.41 0.31 -0.21  0.20  0.41  0.61  1.05
#> delta[12: Individual counselling]  0.41 0.17  0.08  0.30  0.41  0.53  0.73
#> delta[13: Individual counselling]  0.39 0.50 -0.58  0.05  0.38  0.71  1.39
#> delta[14: Individual counselling]  0.63 0.29  0.08  0.43  0.62  0.82  1.21
#> delta[15: Group counselling]       2.15 0.78  0.81  1.62  2.08  2.59  3.84
#> delta[16: Self-help]               0.65 0.40 -0.09  0.38  0.64  0.91  1.46
#> delta[17: Individual counselling]  0.55 0.14  0.28  0.46  0.55  0.64  0.82
#> delta[18: Individual counselling]  0.03 0.31 -0.56 -0.18  0.02  0.23  0.66
#> delta[19: Individual counselling] -0.19 0.17 -0.53 -0.31 -0.19 -0.08  0.14
#> delta[20: Individual counselling]  0.08 0.18 -0.28 -0.05  0.08  0.20  0.44
#> delta[21: Self-help]               0.68 0.81 -0.90  0.14  0.68  1.20  2.35
#> delta[21: Individual counselling]  0.64 0.80 -0.93  0.13  0.64  1.14  2.20
#> delta[22: Self-help]               0.31 0.84 -1.32 -0.25  0.29  0.84  2.05
#> delta[22: Group counselling]       1.28 0.85 -0.33  0.72  1.23  1.82  3.04
#> delta[23: Individual counselling]  0.64 0.81 -0.93  0.12  0.63  1.16  2.28
#> delta[23: Group counselling]       1.24 0.82 -0.30  0.69  1.21  1.76  2.87
#> delta[24: Individual counselling]  1.05 0.83 -0.56  0.51  1.02  1.58  2.73
#> delta[24: Group counselling]       0.89 0.86 -0.78  0.34  0.89  1.45  2.59
#>                                   Bulk_ESS Tail_ESS Rhat
#> mu[1]                                 5459     3062    1
#> mu[2]                                 3119     2737    1
#> mu[3]                                 7110     2889    1
#> mu[4]                                 4603     3085    1
#> mu[5]                                 7616     2897    1
#> mu[6]                                 3186     2389    1
#> mu[7]                                 4277     2474    1
#> mu[8]                                 3259     2393    1
#> mu[9]                                 4987     2966    1
#> mu[10]                               10047     2876    1
#> mu[11]                                7508     2858    1
#> mu[12]                                7199     2335    1
#> mu[13]                                5330     3090    1
#> mu[14]                                6185     2365    1
#> mu[15]                                3171     2049    1
#> mu[16]                                5527     2630    1
#> mu[17]                                9007     3072    1
#> mu[18]                                5688     2706    1
#> mu[19]                                7815     2343    1
#> mu[20]                                5919     2929    1
#> mu[21]                                3187     2845    1
#> mu[22]                                3242     2826    1
#> mu[23]                                3481     2966    1
#> mu[24]                                3051     2304    1
#> d[Group counselling]                  2237     2677    1
#> d[Individual counselling]             1500     2133    1
#> d[Self-help]                          2150     2525    1
#> tau                                   1241     1601    1
#> delta[1: Individual counselling]      5287     3305    1
#> delta[1: Group counselling]           5095     3727    1
#> delta[2: Self-help]                   3313     2776    1
#> delta[2: Individual counselling]      3258     2903    1
#> delta[2: Group counselling]           3092     2880    1
#> delta[3: Individual counselling]      5936     3464    1
#> delta[4: Individual counselling]      4394     2913    1
#> delta[5: Individual counselling]      7283     2645    1
#> delta[6: Individual counselling]      3119     2284    1
#> delta[7: Individual counselling]      3636     2596    1
#> delta[8: Individual counselling]      3309     2250    1
#> delta[9: Individual counselling]      5032     2944    1
#> delta[10: Self-help]                  5577     3757    1
#> delta[11: Self-help]                  6295     3225    1
#> delta[12: Individual counselling]     6570     3028    1
#> delta[13: Individual counselling]     5354     3167    1
#> delta[14: Individual counselling]     5782     3075    1
#> delta[15: Group counselling]          2979     2258    1
#> delta[16: Self-help]                  5494     2897    1
#> delta[17: Individual counselling]     6773     3614    1
#> delta[18: Individual counselling]     5800     3232    1
#> delta[19: Individual counselling]     5666     3360    1
#> delta[20: Individual counselling]     4859     3619    1
#> delta[21: Self-help]                  3238     3016    1
#> delta[21: Individual counselling]     3053     2441    1
#> delta[22: Self-help]                  3305     2653    1
#> delta[22: Group counselling]          3208     2823    1
#> delta[23: Individual counselling]     3444     2995    1
#> delta[23: Group counselling]          3544     2944    1
#> delta[24: Individual counselling]     3098     2507    1
#> delta[24: Group counselling]          3201     2714    1
plot(smk_fit_RE)


# Summary and plot of heterogeneity tau only
summary(smk_fit_RE, pars = "tau")
#>     mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> tau 0.84 0.19 0.54 0.71 0.81 0.94  1.25     1241     1601    1
plot(smk_fit_RE, pars = "tau")


# Customising plot output
plot(smk_fit_RE,
     pars = c("d", "tau"),
     stat = "halfeye",
     ref_line = 0)

# }
```
