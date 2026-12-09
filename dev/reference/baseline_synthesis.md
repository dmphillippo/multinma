# Baseline synthesis models

Runs a baseline synthesis model, placing a random effect on the
study-specific intercepts to obtain a pooled estimate of the absolute
outcomes on the network reference treatment (or the baseline treatment
specified by `baseline_trt`). This can be combined with a regression
model to obtain an adjusted estimate. Estimates of both the overall mean
and standard deviation (`baseline_mean` and `baseline_sd`) as well as
the predictive distribution (`baseline_new`) are returned.

## Usage

``` r
baseline_synthesis(
  network,
  baseline_trt = NULL,
  prior_intercept = .default(normal(scale = 100)),
  prior_intercept_sd = .default(half_normal(scale = 5)),
  ...
)
```

## Arguments

- network:

  A `multinma` network object.

- baseline_trt:

  Baseline treatment on which to place the random effect for baseline
  synthesis. If not specified, the network reference treatment will be
  used.

- prior_intercept:

  Prior for the mean of the random effects distribution on the
  study-specific intercepts.

- prior_intercept_sd:

  Prior for standard deviation of the random effects distribution on the
  study-specific intercepts.

- ...:

  Additional arguments passed directly to
  [`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md).

## Value

A `stan_baseline` object, inheriting from
[stan_nma](https://dmphillippo.github.io/multinma/dev/reference/stan_nma-class.md).

## Details

The baseline synthesis model places a random effect on the
study-specific intercept parameters of the NMA or ML-NMR model fitted by
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md):
\$\$\mu_j \sim \mathrm{N}(m, \tau\_\mu)\$\$ The prior distribution on
the mean \\m\\ is specified by the `prior_intercept` argument, and the
prior for \\\tau\_\mu\\ by `prior_intercept_sd`.

## Examples

``` r
## Smoking cessation baseline synthesis
# Set up network of smoking cessation data
head(smoking)
#>   studyn trtn                   trtc  r   n
#> 1      1    1        No intervention  9 140
#> 2      1    3 Individual counselling 23 140
#> 3      1    4      Group counselling 10 138
#> 4      2    2              Self-help 11  78
#> 5      2    3 Individual counselling 12  85
#> 6      2    4      Group counselling 29 170

smk_net <- set_agd_arm(smoking,
                       study = studyn,
                       trt = trtc,
                       r = r,
                       n = n,
                       trt_ref = "No intervention")

# Print details
smk_net
#> A network with 24 AgD studies (arm-based).
#> 
#> ------------------------------------------------------- AgD studies (arm-based) ---- 
#>  Study Treatment arms                                                 
#>  1     3: No intervention | Group counselling | Individual counselling
#>  2     3: Group counselling | Individual counselling | Self-help      
#>  3     2: No intervention | Individual counselling                    
#>  4     2: No intervention | Individual counselling                    
#>  5     2: No intervention | Individual counselling                    
#>  6     2: No intervention | Individual counselling                    
#>  7     2: No intervention | Individual counselling                    
#>  8     2: No intervention | Individual counselling                    
#>  9     2: No intervention | Individual counselling                    
#>  10    2: No intervention | Self-help                                 
#>  ... plus 14 more studies
#> 
#>  Outcome type: count
#> ------------------------------------------------------------------------------------
#> Total number of treatments: 4
#> Total number of studies: 24
#> Reference treatment is: No intervention
#> Network is connected

# \donttest{
# Fit baseline synthesis model on network reference treatment (placebo)
baseline_synthesis(smknet,
                   trt_effects = "random",
                   prior_trt = normal(scale = 100),
                   prior_het = normal(scale = 5),
                   prior_intercept = normal(scale = 100),
                   prior_intercept_sd = half_normal(2.5))
#> Error: object 'smknet' not found

# Change the treatment on which the baseline random effect is placed with baseline_trt
baseline_synthesis(smknet,
                   trt_effects = "random",
                   baseline_trt = "Individual counselling",
                   prior_trt = normal(scale = 100),
                   prior_het = normal(scale = 5),
                   prior_intercept = normal(scale = 100),
                   prior_intercept_sd = half_normal(2.5))
#> Error: object 'smknet' not found
# }
```
