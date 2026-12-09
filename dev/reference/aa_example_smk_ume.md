# Example smoking UME NMA

Calling `example("example_smk_ume")` will run an unrelated mean effects
(inconsistency) NMA model with the smoking cessation data, using the
code in the Examples section below. The resulting `stan_nma` object
`smk_fit_RE_UME` will then be available in the global environment.

## Details

Smoking UME NMA for use in examples.

## Examples

``` r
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
# Fitting an unrelated mean effects (inconsistency) model
smk_fit_RE_UME <- nma(smk_net, 
                      consistency = "ume",
                      trt_effects = "random",
                      prior_intercept = normal(scale = 100),
                      prior_trt = normal(scale = 100),
                      prior_het = normal(scale = 5))

smk_fit_RE_UME
#> A random effects NMA with a binomial likelihood (logit link).
#> An inconsistency model ('ume') was fitted.
#> Inference for Stan model: binomial_1par.
#> 4 chains, each with iter=2000; warmup=1000; thin=1; 
#> post-warmup draws per chain=1000, total post-warmup draws=4000.
#> 
#>                                                     mean se_mean   sd     2.5%
#> d[Group counselling vs. No intervention]            1.14    0.01 0.79    -0.36
#> d[Individual counselling vs. No intervention]       0.91    0.01 0.29     0.37
#> d[Self-help vs. No intervention]                    0.32    0.01 0.59    -0.85
#> d[Individual counselling vs. Group counselling]    -0.29    0.01 0.63    -1.53
#> d[Self-help vs. Group counselling]                 -0.63    0.01 0.73    -2.02
#> d[Self-help vs. Individual counselling]             0.16    0.02 1.09    -1.98
#> lp__                                            -5765.02    0.21 6.35 -5778.02
#> tau                                                 0.94    0.01 0.23     0.59
#>                                                      25%      50%      75%
#> d[Group counselling vs. No intervention]            0.62     1.12     1.64
#> d[Individual counselling vs. No intervention]       0.71     0.90     1.08
#> d[Self-help vs. No intervention]                   -0.04     0.33     0.69
#> d[Individual counselling vs. Group counselling]    -0.70    -0.30     0.11
#> d[Self-help vs. Group counselling]                 -1.11    -0.62    -0.17
#> d[Self-help vs. Individual counselling]            -0.54     0.16     0.85
#> lp__                                            -5768.97 -5764.85 -5760.64
#> tau                                                 0.78     0.90     1.07
#>                                                    97.5% n_eff Rhat
#> d[Group counselling vs. No intervention]            2.82  2927    1
#> d[Individual counselling vs. No intervention]       1.52  1069    1
#> d[Self-help vs. No intervention]                    1.51  1960    1
#> d[Individual counselling vs. Group counselling]     0.96  2639    1
#> d[Self-help vs. Group counselling]                  0.81  2534    1
#> d[Self-help vs. Individual counselling]             2.30  2811    1
#> lp__                                            -5753.14   938    1
#> tau                                                 1.48   910    1
#> 
#> Samples were drawn using NUTS(diag_e) at Wed Dec  9 16:26:42 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
# }
```
