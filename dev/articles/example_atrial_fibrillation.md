# Example: Atrial fibrillation

``` r

library(multinma)
options(mc.cores = parallel::detectCores())
```

    #> For execution on a local, multicore CPU with excess RAM we recommend calling
    #> options(mc.cores = parallel::detectCores())
    #> 
    #> Attaching package: 'multinma'
    #> The following objects are masked from 'package:stats':
    #> 
    #>     dgamma, pgamma, qgamma

This vignette describes the analysis of 26 trials comparing 17
treatments in 4 classes for the prevention of stroke in patients with
atrial fibrillation ([Cooper et al. 2009](#ref-Cooper2009)). The data
are available in this package as `atrial_fibrillation`:

``` r

head(atrial_fibrillation)
#>     studyc studyn                                  trtc trtn      trt_class   r    n    E
#> 1 ACTIVE-W      1 Standard adjusted dose anti-coagulant    3 Anti-coagulant  65 3371 4200
#> 2 ACTIVE-W      1         Low dose aspirin + copidogrel   16  Anti-platelet 106 3335 4180
#> 3 AFASAK 1      2                 Placebo/Standard care    1        Control  19  336  398
#> 4 AFASAK 1      2 Standard adjusted dose anti-coagulant    3 Anti-coagulant   9  335  413
#> 5 AFASAK 1      2                      Low dose aspirin    5  Anti-platelet  16  336  409
#> 6 AFASAK 2      3 Standard adjusted dose anti-coagulant    3 Anti-coagulant  11  170  355
#>   stroke year followup
#> 1   0.15 2006      1.3
#> 2   0.15 2006      1.3
#> 3   0.06 1989      1.2
#> 4   0.06 1989      1.2
#> 5   0.06 1989      1.2
#> 6   0.10 1998      2.2
```

Cooper et al. ([2009](#ref-Cooper2009)) used this data to demonstrate
meta-regression models, which we recreate here.

## Setting up the network

Whilst we have data on the patient-years at risk in each study (`E`), we
ignore this here to follow the analysis of Cooper et al.
([2009](#ref-Cooper2009)), instead analysing the number of patients with
stroke (`r`) out of the total (`n`) in each arm. We use the function
[`set_agd_arm()`](https://dmphillippo.github.io/multinma/dev/reference/set_agd_arm.md)
to set up the network, making sure to specify the treatment classes
`trt_class`. We remove the WASPO study from the network as both arms had
zero events, and this study therefore contributes no information.

``` r

af_net <- set_agd_arm(atrial_fibrillation[atrial_fibrillation$studyc != "WASPO", ], 
                      study = studyc,
                      trt = trtc,
                      r = r, 
                      n = n,
                      trt_class = trt_class)
af_net
#> A network with 25 AgD studies (arm-based).
#> 
#> ------------------------------------------------------- AgD studies (arm-based) ---- 
#>  Study         Treatment arms                                                                 
#>  ACTIVE-W      2: Standard adjusted dose anti-coagulant | Low dose aspirin + copidogrel       
#>  AFASAK 1      3: Standard adjusted dose anti-coagulant | Low dose aspirin | Placebo/Standa...
#>  AFASAK 2      4: Standard adjusted dose anti-coagulant | Fixed dose warfarin | Fixed dose ...
#>  BAATAF        2: Low adjusted dose anti-coagulant | Placebo/Standard care                    
#>  BAFTA         2: Standard adjusted dose anti-coagulant | Low dose aspirin                    
#>  CAFA          2: Standard adjusted dose anti-coagulant | Placebo/Standard care               
#>  Chinese ATAFS 2: Standard adjusted dose anti-coagulant | Low dose aspirin                    
#>  EAFT          3: Standard adjusted dose anti-coagulant | Medium dose aspirin | Placebo/Sta...
#>  ESPS 2        4: Dipyridamole | Low dose aspirin | Low dose aspirin + dipyridamole | Place...
#>  JAST          2: Low dose aspirin | Placebo/Standard care                                    
#>  ... plus 15 more studies
#> 
#>  Outcome type: count
#> ------------------------------------------------------------------------------------
#> Total number of treatments: 17, in 4 classes
#> Total number of studies: 25
#> Reference treatment is: Standard adjusted dose anti-coagulant
#> Network is connected
```

(A better analysis, accounting for differences in the patient-years at
risk between studies, can be performed by specifying a rate outcome with
`r` and `E` in
[`set_agd_arm()`](https://dmphillippo.github.io/multinma/dev/reference/set_agd_arm.md)
above. The following code remains identical.)

Plot the network with the
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method:

``` r

plot(af_net, weight_nodes = TRUE, weight_edges = TRUE, show_trt_class = TRUE) + 
  ggplot2::theme(legend.position = "bottom", legend.box = "vertical")
```

![](example_atrial_fibrillation_files/figure-html/af_network_plot-1.png)

## Meta-analysis models

We fit two (random effects) models:

1.  A standard NMA model without any covariates (model 1 of Cooper et
    al. ([2009](#ref-Cooper2009)));
2.  A meta-regression model adjusting for the proportion of individuals
    in each study with prior stroke, with shared interaction
    coefficients by treatment class (model 4b of Cooper et al.
    ([2009](#ref-Cooper2009))).

### NMA with no covariates

We fit a random effects model using the
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md)
function with `trt_effects = "random"`. We use \mathrm{N}(0, 100^2)
prior distributions for the treatment effects d_k and study-specific
intercepts \mu_j, and a \textrm{half-N}(5^2) prior for the heterogeneity
standard deviation \tau. We can examine the range of parameter values
implied by these prior distributions with the
[`summary()`](https://rdrr.io/r/base/summary.html) method:

``` r

summary(normal(scale = 100))
#> A Normal prior distribution: location = 0, scale = 100.
#> 50% of the prior density lies between -67.45 and 67.45.
#> 95% of the prior density lies between -196 and 196.
summary(half_normal(scale = 5))
#> A half-Normal prior distribution: scale = 5.
#> 50% of the prior density lies between 0 and 3.37.
#> 95% of the prior density lies between 0 and 9.8.
```

Fitting the model with the
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md)
function. We increase the target acceptance rate `adapt_delta = 0.99` to
minimise divergent transition warnings.

``` r

af_fit_1 <- nma(af_net, 
                trt_effects = "random",
                prior_intercept = normal(scale = 100),
                prior_trt = normal(scale = 100),
                prior_het = half_normal(scale = 5),
                adapt_delta = 0.99)
```

    #> Note: Setting "Standard adjusted dose anti-coagulant" as the network reference treatment.

Basic parameter summaries are given by the
[`print()`](https://rdrr.io/r/base/print.html) method:

``` r

af_fit_1
#> A random effects NMA with a binomial likelihood (logit link).
#> Inference for Stan model: binomial_1par.
#> 4 chains, each with iter=5000; warmup=2500; thin=1; 
#> post-warmup draws per chain=2500, total post-warmup draws=10000.
#> 
#>                                                  mean se_mean   sd     2.5%      25%      50%
#> d[Acenocoumarol]                                -0.80    0.01 0.83    -2.53    -1.31    -0.76
#> d[Alternate day aspirin]                        -1.03    0.02 1.44    -4.37    -1.78    -0.85
#> d[Dipyridamole]                                  0.59    0.01 0.44    -0.29     0.31     0.60
#> d[Fixed dose warfarin]                           0.93    0.00 0.41     0.13     0.67     0.93
#> d[Fixed dose warfarin + low dose aspirin]        0.47    0.01 0.44    -0.43     0.20     0.48
#> d[Fixed dose warfarin + medium dose aspirin]     0.88    0.00 0.32     0.22     0.68     0.88
#> d[High dose aspirin]                             0.52    0.01 0.76    -0.98     0.01     0.52
#> d[Indobufen]                                     0.25    0.00 0.47    -0.69    -0.05     0.24
#> d[Low adjusted dose anti-coagulant]             -0.30    0.00 0.38    -1.06    -0.55    -0.29
#> d[Low dose aspirin]                              0.62    0.00 0.22     0.18     0.48     0.62
#> d[Low dose aspirin + copidogrel]                 0.51    0.00 0.35    -0.21     0.31     0.52
#> d[Low dose aspirin + dipyridamole]               0.27    0.01 0.47    -0.68    -0.03     0.28
#> d[Medium dose aspirin]                           0.39    0.00 0.19    -0.01     0.27     0.40
#> d[Placebo/Standard care]                         0.76    0.00 0.20     0.36     0.63     0.76
#> d[Triflusal]                                     0.64    0.01 0.62    -0.51     0.23     0.63
#> d[Ximelagatran]                                 -0.08    0.00 0.26    -0.62    -0.24    -0.08
#> lp__                                         -4771.83    0.16 7.45 -4787.90 -4776.48 -4771.44
#> tau                                              0.28    0.00 0.14     0.03     0.18     0.27
#>                                                   75%    97.5% n_eff Rhat
#> d[Acenocoumarol]                                -0.25     0.73  9493    1
#> d[Alternate day aspirin]                        -0.05     1.22  7570    1
#> d[Dipyridamole]                                  0.88     1.45  7126    1
#> d[Fixed dose warfarin]                           1.20     1.73 10191    1
#> d[Fixed dose warfarin + low dose aspirin]        0.75     1.36  6806    1
#> d[Fixed dose warfarin + medium dose aspirin]     1.09     1.51  8653    1
#> d[High dose aspirin]                             1.03     2.02 11031    1
#> d[Indobufen]                                     0.54     1.18 10091    1
#> d[Low adjusted dose anti-coagulant]             -0.04     0.44  7633    1
#> d[Low dose aspirin]                              0.76     1.05  5901    1
#> d[Low dose aspirin + copidogrel]                 0.71     1.20 10681    1
#> d[Low dose aspirin + dipyridamole]               0.57     1.16  8523    1
#> d[Medium dose aspirin]                           0.52     0.75  6194    1
#> d[Placebo/Standard care]                         0.89     1.15  4045    1
#> d[Triflusal]                                     1.04     1.87 10111    1
#> d[Ximelagatran]                                  0.08     0.45  8618    1
#> lp__                                         -4766.66 -4758.38  2188    1
#> tau                                              0.36     0.57  1399    1
#> 
#> Samples were drawn using NUTS(diag_e) at Fri Dec 18 15:59:31 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
```

By default, summaries of the study-specific intercepts \mu_j and
study-specific relative effects \delta\_{jk} are hidden, but could be
examined by changing the `pars` argument:

``` r

# Not run
print(af_fit_1, pars = c("d", "mu", "delta"))
```

The prior and posterior distributions can be compared visually using the
[`plot_prior_posterior()`](https://dmphillippo.github.io/multinma/dev/reference/plot_prior_posterior.md)
function:

``` r

plot_prior_posterior(af_fit_1, prior = c("trt", "het"))
```

![](example_atrial_fibrillation_files/figure-html/af_1_pp_plot-1.png)

We can compute relative effects against placebo/standard care with the
[`relative_effects()`](https://dmphillippo.github.io/multinma/dev/reference/relative_effects.md)
function with the `trt_ref` argument:

``` r

(af_1_releff <- relative_effects(af_fit_1, trt_ref = "Placebo/Standard care"))
#>                                               mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS
#> d[Standard adjusted dose anti-coagulant]     -0.76 0.20 -1.15 -0.89 -0.76 -0.63 -0.36     4106
#> d[Acenocoumarol]                             -1.55 0.86 -3.33 -2.08 -1.51 -0.99  0.04     9064
#> d[Alternate day aspirin]                     -1.79 1.43 -5.16 -2.54 -1.60 -0.81  0.44    10819
#> d[Dipyridamole]                              -0.16 0.42 -1.00 -0.44 -0.16  0.11  0.64    11977
#> d[Fixed dose warfarin]                        0.18 0.44 -0.69 -0.11  0.18  0.46  1.04     8978
#> d[Fixed dose warfarin + low dose aspirin]    -0.28 0.39 -1.07 -0.53 -0.28 -0.03  0.49    10453
#> d[Fixed dose warfarin + medium dose aspirin]  0.12 0.37 -0.60 -0.11  0.12  0.37  0.85     7640
#> d[High dose aspirin]                         -0.23 0.75 -1.73 -0.74 -0.23  0.27  1.23    12764
#> d[Indobufen]                                 -0.51 0.51 -1.51 -0.84 -0.52 -0.19  0.52     8955
#> d[Low adjusted dose anti-coagulant]          -1.05 0.36 -1.77 -1.29 -1.05 -0.82 -0.36    12333
#> d[Low dose aspirin]                          -0.14 0.21 -0.57 -0.28 -0.14  0.00  0.29    11343
#> d[Low dose aspirin + copidogrel]             -0.25 0.40 -1.05 -0.49 -0.24 -0.01  0.57     8061
#> d[Low dose aspirin + dipyridamole]           -0.49 0.45 -1.39 -0.77 -0.48 -0.19  0.37    12192
#> d[Medium dose aspirin]                       -0.37 0.22 -0.82 -0.51 -0.37 -0.22  0.06     7730
#> d[Triflusal]                                 -0.11 0.65 -1.33 -0.55 -0.13  0.30  1.19     8937
#> d[Ximelagatran]                              -0.84 0.33 -1.49 -1.05 -0.84 -0.63 -0.16     5811
#>                                              Tail_ESS Rhat
#> d[Standard adjusted dose anti-coagulant]         5743    1
#> d[Acenocoumarol]                                 7384    1
#> d[Alternate day aspirin]                         5695    1
#> d[Dipyridamole]                                  7464    1
#> d[Fixed dose warfarin]                           6253    1
#> d[Fixed dose warfarin + low dose aspirin]        6910    1
#> d[Fixed dose warfarin + medium dose aspirin]     7437    1
#> d[High dose aspirin]                             8233    1
#> d[Indobufen]                                     5878    1
#> d[Low adjusted dose anti-coagulant]              8446    1
#> d[Low dose aspirin]                              7194    1
#> d[Low dose aspirin + copidogrel]                 6296    1
#> d[Low dose aspirin + dipyridamole]               7532    1
#> d[Medium dose aspirin]                           6782    1
#> d[Triflusal]                                     6181    1
#> d[Ximelagatran]                                  6074    1
```

These estimates can easily be plotted with the
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method:

``` r

plot(af_1_releff, ref_line = 0)
```

![](example_atrial_fibrillation_files/figure-html/af_1_releff_plot-1.png)

We can also produce treatment rankings, rank probabilities, and
cumulative rank probabilities.

``` r

(af_1_ranks <- posterior_ranks(af_fit_1))
#>                                                  mean   sd 2.5% 25% 50% 75% 97.5% Bulk_ESS
#> rank[Standard adjusted dose anti-coagulant]      5.31 1.45    3   4   5   6     8     5934
#> rank[Acenocoumarol]                              2.97 2.97    1   1   2   3    13     9312
#> rank[Alternate day aspirin]                      3.74 4.29    1   1   2   5    16    12735
#> rank[Dipyridamole]                              11.31 3.76    4   8  12  14    17    10194
#> rank[Fixed dose warfarin]                       14.15 3.02    7  13  15  17    17     9471
#> rank[Fixed dose warfarin + low dose aspirin]    10.11 3.82    3   7  10  13    17     9027
#> rank[Fixed dose warfarin + medium dose aspirin] 14.03 2.67    7  13  15  16    17     7317
#> rank[High dose aspirin]                         10.34 5.25    1   6  11  16    17    11769
#> rank[Indobufen]                                  8.05 4.03    2   5   8  11    16     9885
#> rank[Low adjusted dose anti-coagulant]           3.75 2.19    1   2   3   5     9     8358
#> rank[Low dose aspirin]                          11.74 2.28    7  10  12  13    16    10500
#> rank[Low dose aspirin + copidogrel]             10.50 3.43    4   8  10  13    17     9087
#> rank[Low dose aspirin + dipyridamole]            8.19 3.83    2   5   8  11    16    11034
#> rank[Medium dose aspirin]                        9.15 2.15    5   8   9  11    14     9710
#> rank[Placebo/Standard care]                     13.42 1.83   10  12  14  15    17     7979
#> rank[Triflusal]                                 11.38 4.60    3   8  12  16    17     9226
#> rank[Ximelagatran]                               4.88 2.30    2   3   4   6    10     6690
#>                                                 Tail_ESS Rhat
#> rank[Standard adjusted dose anti-coagulant]         7230    1
#> rank[Acenocoumarol]                                 8779    1
#> rank[Alternate day aspirin]                         9240    1
#> rank[Dipyridamole]                                    NA    1
#> rank[Fixed dose warfarin]                             NA    1
#> rank[Fixed dose warfarin + low dose aspirin]        6762    1
#> rank[Fixed dose warfarin + medium dose aspirin]       NA    1
#> rank[High dose aspirin]                               NA    1
#> rank[Indobufen]                                     6858    1
#> rank[Low adjusted dose anti-coagulant]              8073    1
#> rank[Low dose aspirin]                              8291    1
#> rank[Low dose aspirin + copidogrel]                 7004    1
#> rank[Low dose aspirin + dipyridamole]               8213    1
#> rank[Medium dose aspirin]                           8391    1
#> rank[Placebo/Standard care]                         8280    1
#> rank[Triflusal]                                       NA    1
#> rank[Ximelagatran]                                  6126    1
plot(af_1_ranks)
```

![](example_atrial_fibrillation_files/figure-html/af_1_ranks-1.png)

``` r

(af_1_rankprobs <- posterior_rank_probs(af_fit_1))
#>                                              p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5]
#> d[Standard adjusted dose anti-coagulant]          0.00      0.02      0.07      0.20      0.29
#> d[Acenocoumarol]                                  0.37      0.30      0.10      0.05      0.03
#> d[Alternate day aspirin]                          0.47      0.17      0.07      0.04      0.03
#> d[Dipyridamole]                                   0.00      0.01      0.01      0.02      0.03
#> d[Fixed dose warfarin]                            0.00      0.00      0.00      0.00      0.01
#> d[Fixed dose warfarin + low dose aspirin]         0.00      0.01      0.02      0.04      0.05
#> d[Fixed dose warfarin + medium dose aspirin]      0.00      0.00      0.00      0.00      0.00
#> d[High dose aspirin]                              0.03      0.05      0.06      0.05      0.05
#> d[Indobufen]                                      0.01      0.05      0.08      0.08      0.08
#> d[Low adjusted dose anti-coagulant]               0.08      0.25      0.26      0.14      0.09
#> d[Low dose aspirin]                               0.00      0.00      0.00      0.00      0.00
#> d[Low dose aspirin + copidogrel]                  0.00      0.01      0.02      0.02      0.03
#> d[Low dose aspirin + dipyridamole]                0.01      0.03      0.07      0.08      0.08
#> d[Medium dose aspirin]                            0.00      0.00      0.00      0.01      0.02
#> d[Placebo/Standard care]                          0.00      0.00      0.00      0.00      0.00
#> d[Triflusal]                                      0.00      0.02      0.04      0.04      0.04
#> d[Ximelagatran]                                   0.02      0.09      0.19      0.21      0.16
#>                                              p_rank[6] p_rank[7] p_rank[8] p_rank[9]
#> d[Standard adjusted dose anti-coagulant]          0.22      0.12      0.05      0.02
#> d[Acenocoumarol]                                  0.03      0.03      0.02      0.02
#> d[Alternate day aspirin]                          0.03      0.03      0.02      0.02
#> d[Dipyridamole]                                   0.04      0.06      0.07      0.07
#> d[Fixed dose warfarin]                            0.01      0.02      0.03      0.03
#> d[Fixed dose warfarin + low dose aspirin]         0.06      0.08      0.09      0.09
#> d[Fixed dose warfarin + medium dose aspirin]      0.01      0.01      0.02      0.03
#> d[High dose aspirin]                              0.05      0.05      0.05      0.05
#> d[Indobufen]                                      0.10      0.10      0.09      0.08
#> d[Low adjusted dose anti-coagulant]               0.07      0.04      0.03      0.02
#> d[Low dose aspirin]                               0.01      0.02      0.05      0.08
#> d[Low dose aspirin + copidogrel]                  0.05      0.07      0.09      0.11
#> d[Low dose aspirin + dipyridamole]                0.09      0.10      0.10      0.09
#> d[Medium dose aspirin]                            0.06      0.12      0.18      0.19
#> d[Placebo/Standard care]                          0.00      0.00      0.01      0.02
#> d[Triflusal]                                      0.05      0.06      0.06      0.06
#> d[Ximelagatran]                                   0.12      0.08      0.05      0.03
#>                                              p_rank[10] p_rank[11] p_rank[12] p_rank[13]
#> d[Standard adjusted dose anti-coagulant]           0.00       0.00       0.00       0.00
#> d[Acenocoumarol]                                   0.01       0.01       0.01       0.01
#> d[Alternate day aspirin]                           0.02       0.02       0.01       0.01
#> d[Dipyridamole]                                    0.08       0.09       0.09       0.08
#> d[Fixed dose warfarin]                             0.04       0.05       0.06       0.07
#> d[Fixed dose warfarin + low dose aspirin]          0.10       0.09       0.07       0.07
#> d[Fixed dose warfarin + medium dose aspirin]       0.04       0.06       0.07       0.09
#> d[High dose aspirin]                               0.05       0.04       0.04       0.04
#> d[Indobufen]                                       0.06       0.05       0.04       0.04
#> d[Low adjusted dose anti-coagulant]                0.01       0.01       0.00       0.00
#> d[Low dose aspirin]                                0.13       0.16       0.17       0.14
#> d[Low dose aspirin + copidogrel]                   0.11       0.10       0.09       0.09
#> d[Low dose aspirin + dipyridamole]                 0.07       0.07       0.05       0.05
#> d[Medium dose aspirin]                             0.16       0.11       0.08       0.04
#> d[Placebo/Standard care]                           0.04       0.08       0.14       0.20
#> d[Triflusal]                                       0.06       0.06       0.05       0.06
#> d[Ximelagatran]                                    0.02       0.01       0.01       0.00
#>                                              p_rank[14] p_rank[15] p_rank[16] p_rank[17]
#> d[Standard adjusted dose anti-coagulant]           0.00       0.00       0.00       0.00
#> d[Acenocoumarol]                                   0.01       0.00       0.01       0.00
#> d[Alternate day aspirin]                           0.01       0.01       0.02       0.02
#> d[Dipyridamole]                                    0.09       0.09       0.09       0.07
#> d[Fixed dose warfarin]                             0.10       0.13       0.21       0.25
#> d[Fixed dose warfarin + low dose aspirin]          0.07       0.06       0.05       0.04
#> d[Fixed dose warfarin + medium dose aspirin]       0.11       0.17       0.22       0.16
#> d[High dose aspirin]                               0.05       0.07       0.09       0.17
#> d[Indobufen]                                       0.04       0.04       0.03       0.02
#> d[Low adjusted dose anti-coagulant]                0.00       0.00       0.00       0.00
#> d[Low dose aspirin]                                0.11       0.07       0.04       0.01
#> d[Low dose aspirin + copidogrel]                   0.07       0.07       0.05       0.03
#> d[Low dose aspirin + dipyridamole]                 0.04       0.03       0.02       0.02
#> d[Medium dose aspirin]                             0.02       0.01       0.00       0.00
#> d[Placebo/Standard care]                           0.22       0.17       0.09       0.03
#> d[Triflusal]                                       0.06       0.08       0.10       0.17
#> d[Ximelagatran]                                    0.00       0.00       0.00       0.00
plot(af_1_rankprobs)
```

![](example_atrial_fibrillation_files/figure-html/af_1_rankprobs-1.png)

``` r

(af_1_cumrankprobs <- posterior_rank_probs(af_fit_1, cumulative = TRUE))
#>                                              p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5]
#> d[Standard adjusted dose anti-coagulant]          0.00      0.02      0.09      0.29      0.58
#> d[Acenocoumarol]                                  0.37      0.67      0.77      0.82      0.86
#> d[Alternate day aspirin]                          0.47      0.64      0.71      0.75      0.78
#> d[Dipyridamole]                                   0.00      0.01      0.02      0.05      0.08
#> d[Fixed dose warfarin]                            0.00      0.00      0.00      0.01      0.01
#> d[Fixed dose warfarin + low dose aspirin]         0.00      0.02      0.04      0.08      0.13
#> d[Fixed dose warfarin + medium dose aspirin]      0.00      0.00      0.00      0.00      0.00
#> d[High dose aspirin]                              0.03      0.08      0.14      0.19      0.24
#> d[Indobufen]                                      0.01      0.06      0.14      0.22      0.30
#> d[Low adjusted dose anti-coagulant]               0.08      0.32      0.59      0.73      0.82
#> d[Low dose aspirin]                               0.00      0.00      0.00      0.00      0.00
#> d[Low dose aspirin + copidogrel]                  0.00      0.01      0.02      0.04      0.07
#> d[Low dose aspirin + dipyridamole]                0.01      0.05      0.11      0.19      0.28
#> d[Medium dose aspirin]                            0.00      0.00      0.00      0.01      0.03
#> d[Placebo/Standard care]                          0.00      0.00      0.00      0.00      0.00
#> d[Triflusal]                                      0.00      0.02      0.06      0.10      0.14
#> d[Ximelagatran]                                   0.02      0.11      0.30      0.51      0.68
#>                                              p_rank[6] p_rank[7] p_rank[8] p_rank[9]
#> d[Standard adjusted dose anti-coagulant]          0.81      0.93      0.98      1.00
#> d[Acenocoumarol]                                  0.89      0.91      0.93      0.95
#> d[Alternate day aspirin]                          0.81      0.83      0.86      0.88
#> d[Dipyridamole]                                   0.12      0.18      0.25      0.32
#> d[Fixed dose warfarin]                            0.02      0.04      0.07      0.10
#> d[Fixed dose warfarin + low dose aspirin]         0.19      0.27      0.36      0.45
#> d[Fixed dose warfarin + medium dose aspirin]      0.01      0.03      0.05      0.08
#> d[High dose aspirin]                              0.29      0.35      0.40      0.45
#> d[Indobufen]                                      0.40      0.50      0.59      0.67
#> d[Low adjusted dose anti-coagulant]               0.88      0.93      0.96      0.98
#> d[Low dose aspirin]                               0.01      0.03      0.08      0.16
#> d[Low dose aspirin + copidogrel]                  0.12      0.20      0.29      0.40
#> d[Low dose aspirin + dipyridamole]                0.37      0.47      0.57      0.65
#> d[Medium dose aspirin]                            0.10      0.22      0.40      0.58
#> d[Placebo/Standard care]                          0.00      0.00      0.01      0.02
#> d[Triflusal]                                      0.18      0.24      0.30      0.36
#> d[Ximelagatran]                                   0.80      0.88      0.93      0.96
#>                                              p_rank[10] p_rank[11] p_rank[12] p_rank[13]
#> d[Standard adjusted dose anti-coagulant]           1.00       1.00       1.00       1.00
#> d[Acenocoumarol]                                   0.96       0.97       0.97       0.98
#> d[Alternate day aspirin]                           0.89       0.91       0.92       0.94
#> d[Dipyridamole]                                    0.41       0.49       0.58       0.67
#> d[Fixed dose warfarin]                             0.14       0.19       0.25       0.32
#> d[Fixed dose warfarin + low dose aspirin]          0.54       0.63       0.70       0.78
#> d[Fixed dose warfarin + medium dose aspirin]       0.12       0.17       0.25       0.34
#> d[High dose aspirin]                               0.50       0.54       0.58       0.63
#> d[Indobufen]                                       0.73       0.79       0.83       0.87
#> d[Low adjusted dose anti-coagulant]                0.99       0.99       1.00       1.00
#> d[Low dose aspirin]                                0.29       0.45       0.63       0.77
#> d[Low dose aspirin + copidogrel]                   0.51       0.61       0.70       0.79
#> d[Low dose aspirin + dipyridamole]                 0.73       0.79       0.84       0.89
#> d[Medium dose aspirin]                             0.74       0.86       0.93       0.97
#> d[Placebo/Standard care]                           0.06       0.15       0.29       0.49
#> d[Triflusal]                                       0.42       0.48       0.53       0.58
#> d[Ximelagatran]                                    0.98       0.99       0.99       1.00
#>                                              p_rank[14] p_rank[15] p_rank[16] p_rank[17]
#> d[Standard adjusted dose anti-coagulant]           1.00       1.00       1.00          1
#> d[Acenocoumarol]                                   0.99       0.99       1.00          1
#> d[Alternate day aspirin]                           0.95       0.96       0.98          1
#> d[Dipyridamole]                                    0.75       0.84       0.93          1
#> d[Fixed dose warfarin]                             0.41       0.54       0.75          1
#> d[Fixed dose warfarin + low dose aspirin]          0.84       0.91       0.96          1
#> d[Fixed dose warfarin + medium dose aspirin]       0.46       0.62       0.84          1
#> d[High dose aspirin]                               0.68       0.74       0.83          1
#> d[Indobufen]                                       0.91       0.95       0.98          1
#> d[Low adjusted dose anti-coagulant]                1.00       1.00       1.00          1
#> d[Low dose aspirin]                                0.88       0.95       0.99          1
#> d[Low dose aspirin + copidogrel]                   0.85       0.92       0.97          1
#> d[Low dose aspirin + dipyridamole]                 0.93       0.96       0.98          1
#> d[Medium dose aspirin]                             0.99       1.00       1.00          1
#> d[Placebo/Standard care]                           0.71       0.88       0.97          1
#> d[Triflusal]                                       0.65       0.73       0.83          1
#> d[Ximelagatran]                                    1.00       1.00       1.00          1
plot(af_1_cumrankprobs)
```

![](example_atrial_fibrillation_files/figure-html/af_1_cumrankprobs-1.png)

### Network meta-regression adjusting for proportion of prior stroke

We now consider a meta-regression model adjusting for the proportion of
individuals in each study with prior stroke, with shared interaction
coefficients by treatment class. The regression model is specified in
the
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md)
function using a formula in the `regression` argument. The formula
`~ .trt:stroke` means that interactions of prior stroke with treatment
will be included; the `.trt` special variable indicates treatment, and
`stroke` is in the original data set. We specify
`class_interactions = "common"` to denote that the interaction
parameters are to be common (i.e. shared) between treatments within each
class. (Setting `class_interactions = "independent"` would fit model 2
of Cooper et al. ([2009](#ref-Cooper2009)) with separate interactions
for each treatment, data permitting.) We use the same prior
distributions as above, but additionally require a prior distribution
for the regression coefficients `prior_reg`; we use a \mathrm{N}(0,
100^2) prior distribution. The [QR
decomposition](https://mc-stan.org/users/documentation/case-studies/qr_regression.html)
can greatly improve the efficiency of sampling for regression models by
decorrelating the sampling space; we specify that this should be used
with `QR = TRUE`, and increase the target acceptance rate
`adapt_delta = 0.99` to minimise divergent transition warnings.

``` r

af_fit_4b <- nma(af_net, 
                 trt_effects = "random",
                 regression = ~ .trt:stroke,
                 class_interactions = "common",
                 QR = TRUE,
                 prior_intercept = normal(scale = 100),
                 prior_trt = normal(scale = 100),
                 prior_reg = normal(scale = 100),
                 prior_het = half_normal(scale = 5),
                 adapt_delta = 0.99)
```

    #> Note: Setting "Standard adjusted dose anti-coagulant" as the network reference treatment.
    #> Warning: There were 2 divergent transitions after warmup. See
    #> https://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
    #> to find out why this is a problem and how to eliminate them.
    #> Warning: Examine the pairs() plot to diagnose sampling problems

Basic parameter summaries are given by the
[`print()`](https://rdrr.io/r/base/print.html) method:

``` r

af_fit_4b
#> A random effects NMA with a binomial likelihood (logit link).
#> Regression model: ~.trt:stroke.
#> Centred covariates at the following overall mean values:
#>    stroke 
#> 0.2957377 
#> Inference for Stan model: binomial_1par.
#> 4 chains, each with iter=2000; warmup=1000; thin=1; 
#> post-warmup draws per chain=1000, total post-warmup draws=4000.
#> 
#>                                                  mean se_mean   sd     2.5%      25%      50%
#> beta[.trtclassControl:stroke]                    0.72    0.01 0.47    -0.19     0.42     0.72
#> beta[.trtclassAnti-platelet:stroke]              0.94    0.01 0.42     0.14     0.68     0.94
#> beta[.trtclassMixed:stroke]                      3.91    0.03 2.13    -0.29     2.51     3.89
#> d[Acenocoumarol]                                 0.39    0.02 1.00    -1.57    -0.28     0.40
#> d[Alternate day aspirin]                        -0.95    0.03 1.48    -4.32    -1.77    -0.75
#> d[Dipyridamole]                                  0.58    0.01 0.41    -0.23     0.31     0.58
#> d[Fixed dose warfarin]                           0.64    0.01 0.39    -0.08     0.38     0.63
#> d[Fixed dose warfarin + low dose aspirin]        1.45    0.01 0.74    -0.07     0.96     1.45
#> d[Fixed dose warfarin + medium dose aspirin]     1.00    0.00 0.30     0.43     0.81     0.99
#> d[High dose aspirin]                             0.43    0.01 0.74    -1.00    -0.08     0.43
#> d[Indobufen]                                    -0.42    0.01 0.49    -1.37    -0.73    -0.42
#> d[Low adjusted dose anti-coagulant]             -0.43    0.01 0.38    -1.22    -0.68    -0.43
#> d[Low dose aspirin]                              0.72    0.00 0.20     0.33     0.59     0.72
#> d[Low dose aspirin + copidogrel]                 0.65    0.01 0.28     0.10     0.49     0.65
#> d[Low dose aspirin + dipyridamole]               0.26    0.01 0.45    -0.60    -0.04     0.27
#> d[Medium dose aspirin]                           0.35    0.00 0.18     0.00     0.23     0.35
#> d[Placebo/Standard care]                         0.79    0.00 0.20     0.41     0.66     0.79
#> d[Triflusal]                                     0.93    0.01 0.60    -0.24     0.53     0.92
#> d[Ximelagatran]                                 -0.09    0.00 0.22    -0.52    -0.22    -0.09
#> lp__                                         -4771.36    0.20 6.89 -4785.45 -4775.88 -4771.19
#> tau                                              0.19    0.01 0.12     0.01     0.09     0.17
#>                                                   75%    97.5% n_eff Rhat
#> beta[.trtclassControl:stroke]                    1.02     1.65  4909 1.00
#> beta[.trtclassAnti-platelet:stroke]              1.21     1.79  4698 1.00
#> beta[.trtclassMixed:stroke]                      5.29     8.03  5707 1.00
#> d[Acenocoumarol]                                 1.05     2.27  4206 1.00
#> d[Alternate day aspirin]                         0.08     1.37  2525 1.00
#> d[Dipyridamole]                                  0.85     1.39  5528 1.00
#> d[Fixed dose warfarin]                           0.90     1.43  5244 1.00
#> d[Fixed dose warfarin + low dose aspirin]        1.93     2.91  5815 1.00
#> d[Fixed dose warfarin + medium dose aspirin]     1.19     1.59  5652 1.00
#> d[High dose aspirin]                             0.92     1.87  6450 1.00
#> d[Indobufen]                                    -0.11     0.53  4324 1.00
#> d[Low adjusted dose anti-coagulant]             -0.18     0.32  5177 1.00
#> d[Low dose aspirin]                              0.85     1.11  4853 1.00
#> d[Low dose aspirin + copidogrel]                 0.81     1.23  3073 1.00
#> d[Low dose aspirin + dipyridamole]               0.55     1.14  5236 1.00
#> d[Medium dose aspirin]                           0.46     0.69  4960 1.00
#> d[Placebo/Standard care]                         0.92     1.18  5032 1.00
#> d[Triflusal]                                     1.32     2.13  5754 1.00
#> d[Ximelagatran]                                  0.04     0.35  2805 1.00
#> lp__                                         -4766.65 -4758.83  1171 1.01
#> tau                                              0.26     0.47   439 1.01
#> 
#> Samples were drawn using NUTS(diag_e) at Fri Dec 18 15:59:47 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
```

The estimated treatment effects `d[]` shown here correspond to relative
effects at the reference level of the covariate, here proportion of
prior stroke centered at the network mean value 0.296.

By default, summaries of the study-specific intercepts \mu_j and
study-specific relative effects \delta\_{jk} are hidden, but could be
examined by changing the `pars` argument:

``` r

# Not run
print(af_fit_4b, pars = c("d", "mu", "delta"))
```

The prior and posterior distributions can be compared visually using the
[`plot_prior_posterior()`](https://dmphillippo.github.io/multinma/dev/reference/plot_prior_posterior.md)
function:

``` r

plot_prior_posterior(af_fit_4b, prior = c("reg", "het"))
```

![](example_atrial_fibrillation_files/figure-html/af_4b_pp_plot-1.png)

We can compute relative effects against placebo/standard care with the
[`relative_effects()`](https://dmphillippo.github.io/multinma/dev/reference/relative_effects.md)
function with the `trt_ref` argument, which by default produces relative
effects for the observed proportions of prior stroke in each study:

``` r

# Not run
(af_4b_releff <- relative_effects(af_fit_4b, trt_ref = "Placebo/Standard care"))
plot(af_4b_releff, ref_line = 0)
```

We can produce estimated treatment effects for particular covariate
values using the `newdata` argument. For example, treatment effects when
no individuals or all individuals have prior stroke are produced by

``` r

(af_4b_releff_01 <- relative_effects(af_fit_4b, 
                                     trt_ref = "Placebo/Standard care",
                                     newdata = data.frame(stroke = c(0, 1), 
                                                          label = c("stroke = 0", "stroke = 1")),
                                     study = label))
#> ------------------------------------------------------------- Study: stroke = 0 ---- 
#> 
#> Covariate values:
#>  stroke
#>       0
#> 
#>                                                           mean   sd  2.5%   25%   50%   75%
#> d[stroke = 0: Standard adjusted dose anti-coagulant]     -0.58 0.25 -1.07 -0.74 -0.58 -0.41
#> d[stroke = 0: Acenocoumarol]                             -1.35 0.81 -3.04 -1.87 -1.33 -0.80
#> d[stroke = 0: Alternate day aspirin]                     -1.81 1.47 -5.16 -2.58 -1.61 -0.80
#> d[stroke = 0: Dipyridamole]                              -0.28 0.45 -1.14 -0.58 -0.29  0.01
#> d[stroke = 0: Fixed dose warfarin]                        0.06 0.44 -0.76 -0.24  0.05  0.35
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]    -0.29 0.34 -0.98 -0.51 -0.28 -0.07
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin] -0.74 0.66 -2.04 -1.18 -0.73 -0.29
#> d[stroke = 0: High dose aspirin]                         -0.43 0.78 -1.95 -0.96 -0.44  0.09
#> d[stroke = 0: Indobufen]                                 -1.28 0.58 -2.42 -1.66 -1.27 -0.92
#> d[stroke = 0: Low adjusted dose anti-coagulant]          -1.01 0.34 -1.67 -1.23 -1.01 -0.79
#> d[stroke = 0: Low dose aspirin]                          -0.14 0.23 -0.58 -0.29 -0.14  0.01
#> d[stroke = 0: Low dose aspirin + copidogrel]             -0.21 0.36 -0.92 -0.44 -0.21  0.01
#> d[stroke = 0: Low dose aspirin + dipyridamole]           -0.60 0.48 -1.53 -0.91 -0.60 -0.29
#> d[stroke = 0: Medium dose aspirin]                       -0.51 0.27 -1.04 -0.69 -0.51 -0.33
#> d[stroke = 0: Triflusal]                                  0.07 0.63 -1.20 -0.36  0.07  0.49
#> d[stroke = 0: Ximelagatran]                              -0.67 0.33 -1.29 -0.88 -0.66 -0.46
#>                                                          97.5% Bulk_ESS Tail_ESS Rhat
#> d[stroke = 0: Standard adjusted dose anti-coagulant]     -0.09     4781     3463 1.00
#> d[stroke = 0: Acenocoumarol]                              0.17     3885     2736 1.00
#> d[stroke = 0: Alternate day aspirin]                      0.44     3200     1974 1.00
#> d[stroke = 0: Dipyridamole]                               0.62     5322     2896 1.00
#> d[stroke = 0: Fixed dose warfarin]                        0.93     5201     3016 1.00
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]     0.38     5295     2753 1.01
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]  0.56     5276     2827 1.00
#> d[stroke = 0: High dose aspirin]                          1.07     6232     2480 1.00
#> d[stroke = 0: Indobufen]                                 -0.14     4805     2734 1.00
#> d[stroke = 0: Low adjusted dose anti-coagulant]          -0.38     5433     3303 1.00
#> d[stroke = 0: Low dose aspirin]                           0.32     5478     3216 1.00
#> d[stroke = 0: Low dose aspirin + copidogrel]              0.53     3648     2335 1.00
#> d[stroke = 0: Low dose aspirin + dipyridamole]            0.34     5554     3215 1.00
#> d[stroke = 0: Medium dose aspirin]                        0.03     5592     3365 1.00
#> d[stroke = 0: Triflusal]                                  1.34     5570     3156 1.00
#> d[stroke = 0: Ximelagatran]                               0.00     3880     2404 1.00
#> 
#> ------------------------------------------------------------- Study: stroke = 1 ---- 
#> 
#> Covariate values:
#>  stroke
#>       1
#> 
#>                                                           mean   sd  2.5%   25%   50%   75%
#> d[stroke = 1: Standard adjusted dose anti-coagulant]     -1.30 0.37 -2.03 -1.52 -1.30 -1.05
#> d[stroke = 1: Acenocoumarol]                              1.84 2.30 -2.77  0.34  1.80  3.38
#> d[stroke = 1: Alternate day aspirin]                     -1.59 1.50 -5.03 -2.39 -1.39 -0.52
#> d[stroke = 1: Dipyridamole]                              -0.06 0.40 -0.87 -0.31 -0.05  0.21
#> d[stroke = 1: Fixed dose warfarin]                       -0.66 0.53 -1.70 -1.01 -0.66 -0.31
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]     2.90 2.20 -1.40  1.47  2.89  4.38
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]  2.45 1.65 -0.75  1.38  2.43  3.54
#> d[stroke = 1: High dose aspirin]                         -0.21 0.73 -1.66 -0.69 -0.21  0.29
#> d[stroke = 1: Indobufen]                                 -1.06 0.53 -2.14 -1.40 -1.05 -0.72
#> d[stroke = 1: Low adjusted dose anti-coagulant]          -1.73 0.53 -2.80 -2.07 -1.72 -1.39
#> d[stroke = 1: Low dose aspirin]                           0.08 0.29 -0.51 -0.10  0.09  0.27
#> d[stroke = 1: Low dose aspirin + copidogrel]              0.02 0.38 -0.76 -0.22  0.02  0.25
#> d[stroke = 1: Low dose aspirin + dipyridamole]           -0.37 0.42 -1.20 -0.65 -0.38 -0.09
#> d[stroke = 1: Medium dose aspirin]                       -0.29 0.25 -0.82 -0.43 -0.28 -0.13
#> d[stroke = 1: Triflusal]                                  0.29 0.65 -0.98 -0.15  0.29  0.73
#> d[stroke = 1: Ximelagatran]                              -1.39 0.43 -2.26 -1.66 -1.39 -1.11
#>                                                          97.5% Bulk_ESS Tail_ESS Rhat
#> d[stroke = 1: Standard adjusted dose anti-coagulant]     -0.62     5115     2735    1
#> d[stroke = 1: Acenocoumarol]                              6.29     5231     2741    1
#> d[stroke = 1: Alternate day aspirin]                      0.77     3294     2271    1
#> d[stroke = 1: Dipyridamole]                               0.72     5519     2528    1
#> d[stroke = 1: Fixed dose warfarin]                        0.37     5388     2804    1
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]     7.19     5737     2807    1
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]  5.74     5822     2828    1
#> d[stroke = 1: High dose aspirin]                          1.21     6385     2622    1
#> d[stroke = 1: Indobufen]                                 -0.02     4746     2870    1
#> d[stroke = 1: Low adjusted dose anti-coagulant]          -0.70     5144     2617    1
#> d[stroke = 1: Low dose aspirin]                           0.63     4788     2827    1
#> d[stroke = 1: Low dose aspirin + copidogrel]              0.76     3788     2447    1
#> d[stroke = 1: Low dose aspirin + dipyridamole]            0.45     5788     2439    1
#> d[stroke = 1: Medium dose aspirin]                        0.19     4600     2430    1
#> d[stroke = 1: Triflusal]                                  1.57     5663     3212    1
#> d[stroke = 1: Ximelagatran]                              -0.56     3876     2342    1
plot(af_4b_releff_01, ref_line = 0)
```

![](example_atrial_fibrillation_files/figure-html/af_4b_releff_01_plot-1.png)

The estimated class interactions (against the reference “Mixed” class)
are very uncertain.

``` r

plot(af_fit_4b, pars = "beta", stat = "halfeye", ref_line = 0)
```

![](example_atrial_fibrillation_files/figure-html/af_4b_betas-1.png)

The interactions are more straightforward to interpret if we transform
the interaction coefficients (using the consistency equations) so that
they are against the control class:

``` r

af_4b_beta <- as.array(af_fit_4b, pars = "beta")

# Subtract beta[Control:stroke] from the other class interactions
af_4b_beta[ , , 2:3] <- sweep(af_4b_beta[ , , 2:3], 1:2, 
                              af_4b_beta[ , , "beta[.trtclassControl:stroke]"], FUN = "-")

# Set beta[Anti-coagulant:stroke] = -beta[Control:stroke]
af_4b_beta[ , , "beta[.trtclassControl:stroke]"] <- -af_4b_beta[ , , "beta[.trtclassControl:stroke]"]
names(af_4b_beta)[1] <- "beta[.trtclassAnti-coagulant:stroke]"

# Summarise
summary(af_4b_beta)
#>                                       mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS
#> beta[.trtclassAnti-coagulant:stroke] -0.72 0.47 -1.65 -1.02 -0.72 -0.42  0.19     4767
#> beta[.trtclassAnti-platelet:stroke]   0.22 0.35 -0.48  0.01  0.23  0.45  0.88     4854
#> beta[.trtclassMixed:stroke]           3.19 2.18 -1.01  1.78  3.17  4.63  7.42     5690
#>                                      Tail_ESS Rhat
#> beta[.trtclassAnti-coagulant:stroke]     2638    1
#> beta[.trtclassAnti-platelet:stroke]      3139    1
#> beta[.trtclassMixed:stroke]              2750    1
plot(summary(af_4b_beta), stat = "halfeye", ref_line = 0)
```

![](example_atrial_fibrillation_files/figure-html/af_4b_betas_transformed-1.png)

There is some evidence that the effect of anti-coagulants increases
(compared to control) with prior stroke. There is little evidence the
effect of anti-platelets reduces with prior stroke, although the point
estimate represents a substantial reduction in effectiveness, and the
95% Credible Interval includes values that correspond to substantial
increases in treatment effect. The interaction effect of stroke on mixed
treatments is very uncertain, but potentially indicates a substantial
reduction in treatment effects with prior stroke.

We can also produce treatment rankings, rank probabilities, and
cumulative rank probabilities. By default (without the `newdata`
argument specified), these are produced at the value of `stroke` for
each study in the network in turn. To instead produce rankings for when
no individuals or all individuals have prior stroke, we specify the
`newdata` argument.

``` r

(af_4b_ranks <- posterior_ranks(af_fit_4b,
                                newdata = data.frame(stroke = c(0, 1), 
                                                     label = c("stroke = 0", "stroke = 1")), 
                                study = label))
#> ------------------------------------------------------------- Study: stroke = 0 ---- 
#> 
#> Covariate values:
#>  stroke
#>       0
#> 
#>                                                              mean   sd 2.5% 25% 50% 75% 97.5%
#> rank[stroke = 0: Standard adjusted dose anti-coagulant]      7.73 1.87    4   6   8   9    11
#> rank[stroke = 0: Acenocoumarol]                              4.04 3.67    1   2   3   5    15
#> rank[stroke = 0: Alternate day aspirin]                      4.16 4.64    1   1   2   5    17
#> rank[stroke = 0: Dipyridamole]                              11.09 3.67    4   8  11  14    17
#> rank[stroke = 0: Fixed dose warfarin]                       14.13 2.86    7  12  15  16    17
#> rank[stroke = 0: Fixed dose warfarin + low dose aspirin]    10.95 3.69    4   8  11  14    17
#> rank[stroke = 0: Fixed dose warfarin + medium dose aspirin]  7.19 4.52    1   3   6  11    16
#> rank[stroke = 0: High dose aspirin]                          9.60 5.29    1   5   9  15    17
#> rank[stroke = 0: Indobufen]                                  3.56 2.68    1   2   3   4    11
#> rank[stroke = 0: Low adjusted dose anti-coagulant]           4.52 2.42    1   3   4   6    11
#> rank[stroke = 0: Low dose aspirin]                          12.89 1.93    9  12  13  14    16
#> rank[stroke = 0: Low dose aspirin + copidogrel]             12.01 2.90    5  10  12  14    17
#> rank[stroke = 0: Low dose aspirin + dipyridamole]            7.94 3.83    2   5   7  11    16
#> rank[stroke = 0: Medium dose aspirin]                        8.62 2.18    5   7   9  10    13
#> rank[stroke = 0: Placebo/Standard care]                     14.21 1.97   10  13  15  16    17
#> rank[stroke = 0: Triflusal]                                 13.45 4.00    4  11  15  17    17
#> rank[stroke = 0: Ximelagatran]                               6.91 2.67    3   5   7   8    13
#>                                                             Bulk_ESS Tail_ESS Rhat
#> rank[stroke = 0: Standard adjusted dose anti-coagulant]         4166     3245    1
#> rank[stroke = 0: Acenocoumarol]                                 4501     3215    1
#> rank[stroke = 0: Alternate day aspirin]                         4715     3582    1
#> rank[stroke = 0: Dipyridamole]                                  5052       NA    1
#> rank[stroke = 0: Fixed dose warfarin]                           4896       NA    1
#> rank[stroke = 0: Fixed dose warfarin + low dose aspirin]        4880     2698    1
#> rank[stroke = 0: Fixed dose warfarin + medium dose aspirin]     4710     2928    1
#> rank[stroke = 0: High dose aspirin]                             5982       NA    1
#> rank[stroke = 0: Indobufen]                                     3963     2738    1
#> rank[stroke = 0: Low adjusted dose anti-coagulant]              4551     3510    1
#> rank[stroke = 0: Low dose aspirin]                              4213     2777    1
#> rank[stroke = 0: Low dose aspirin + copidogrel]                 3335     2214    1
#> rank[stroke = 0: Low dose aspirin + dipyridamole]               5117     2938    1
#> rank[stroke = 0: Medium dose aspirin]                           4606     3534    1
#> rank[stroke = 0: Placebo/Standard care]                         3482       NA    1
#> rank[stroke = 0: Triflusal]                                     5199       NA    1
#> rank[stroke = 0: Ximelagatran]                                  3738     2513    1
#> 
#> ------------------------------------------------------------- Study: stroke = 1 ---- 
#> 
#> Covariate values:
#>  stroke
#>       1
#> 
#>                                                              mean   sd 2.5% 25% 50% 75% 97.5%
#> rank[stroke = 1: Standard adjusted dose anti-coagulant]      3.63 1.09    2   3   4   4     6
#> rank[stroke = 1: Acenocoumarol]                             13.23 4.39    1  14  15  16    17
#> rank[stroke = 1: Alternate day aspirin]                      4.58 4.16    1   1   3   7    14
#> rank[stroke = 1: Dipyridamole]                              10.56 2.70    5   9  11  13    16
#> rank[stroke = 1: Fixed dose warfarin]                        7.07 2.70    3   5   6   8    14
#> rank[stroke = 1: Fixed dose warfarin + low dose aspirin]    15.72 3.05    4  16  17  17    17
#> rank[stroke = 1: Fixed dose warfarin + medium dose aspirin] 15.35 2.05    8  15  16  16    17
#> rank[stroke = 1: High dose aspirin]                          9.45 3.94    2   6   9  13    16
#> rank[stroke = 1: Indobufen]                                  4.94 2.13    1   4   5   6    10
#> rank[stroke = 1: Low adjusted dose anti-coagulant]           2.05 1.32    1   1   2   2     6
#> rank[stroke = 1: Low dose aspirin]                          11.87 1.84    8  11  12  13    15
#> rank[stroke = 1: Low dose aspirin + copidogrel]             11.15 2.35    6  10  11  13    15
#> rank[stroke = 1: Low dose aspirin + dipyridamole]            8.27 2.73    3   6   8  10    14
#> rank[stroke = 1: Medium dose aspirin]                        8.65 1.69    6   8   8  10    12
#> rank[stroke = 1: Placebo/Standard care]                     11.16 1.99    7  10  11  13    15
#> rank[stroke = 1: Triflusal]                                 12.18 3.09    5  10  13  14    17
#> rank[stroke = 1: Ximelagatran]                               3.14 1.42    1   2   3   4     6
#>                                                             Bulk_ESS Tail_ESS Rhat
#> rank[stroke = 1: Standard adjusted dose anti-coagulant]         3150     2940    1
#> rank[stroke = 1: Acenocoumarol]                                 4373       NA    1
#> rank[stroke = 1: Alternate day aspirin]                         4779     3198    1
#> rank[stroke = 1: Dipyridamole]                                  4535     3619    1
#> rank[stroke = 1: Fixed dose warfarin]                           4610     3387    1
#> rank[stroke = 1: Fixed dose warfarin + low dose aspirin]        3182       NA    1
#> rank[stroke = 1: Fixed dose warfarin + medium dose aspirin]     3002       NA    1
#> rank[stroke = 1: High dose aspirin]                             5705     2869    1
#> rank[stroke = 1: Indobufen]                                     4442     2950    1
#> rank[stroke = 1: Low adjusted dose anti-coagulant]              3158     2794    1
#> rank[stroke = 1: Low dose aspirin]                              3731     3193    1
#> rank[stroke = 1: Low dose aspirin + copidogrel]                 3750     2612    1
#> rank[stroke = 1: Low dose aspirin + dipyridamole]               5047     2908    1
#> rank[stroke = 1: Medium dose aspirin]                           4040     3082    1
#> rank[stroke = 1: Placebo/Standard care]                         4186     3380    1
#> rank[stroke = 1: Triflusal]                                     4570       NA    1
#> rank[stroke = 1: Ximelagatran]                                  3133     2624    1
plot(af_4b_ranks)
```

![](example_atrial_fibrillation_files/figure-html/af_4b_ranks-1.png)

``` r

(af_4b_rankprobs <- posterior_rank_probs(af_fit_4b,
                                         newdata = data.frame(stroke = c(0, 1), 
                                                              label = c("stroke = 0", "stroke = 1")), 
                                         study = label))
#> ------------------------------------------------------------- Study: stroke = 0 ---- 
#> 
#> Covariate values:
#>  stroke
#>       0
#> 
#>                                                          p_rank[1] p_rank[2] p_rank[3]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]          0.00      0.00      0.00
#> d[stroke = 0: Acenocoumarol]                                  0.25      0.23      0.15
#> d[stroke = 0: Alternate day aspirin]                          0.45      0.13      0.08
#> d[stroke = 0: Dipyridamole]                                   0.00      0.00      0.01
#> d[stroke = 0: Fixed dose warfarin]                            0.00      0.00      0.00
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]         0.00      0.00      0.02
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]      0.05      0.10      0.11
#> d[stroke = 0: High dose aspirin]                              0.03      0.06      0.07
#> d[stroke = 0: Indobufen]                                      0.16      0.28      0.20
#> d[stroke = 0: Low adjusted dose anti-coagulant]               0.04      0.15      0.20
#> d[stroke = 0: Low dose aspirin]                               0.00      0.00      0.00
#> d[stroke = 0: Low dose aspirin + copidogrel]                  0.00      0.00      0.00
#> d[stroke = 0: Low dose aspirin + dipyridamole]                0.01      0.03      0.07
#> d[stroke = 0: Medium dose aspirin]                            0.00      0.00      0.01
#> d[stroke = 0: Placebo/Standard care]                          0.00      0.00      0.00
#> d[stroke = 0: Triflusal]                                      0.00      0.01      0.01
#> d[stroke = 0: Ximelagatran]                                   0.01      0.01      0.05
#>                                                          p_rank[4] p_rank[5] p_rank[6]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]          0.03      0.08      0.14
#> d[stroke = 0: Acenocoumarol]                                  0.09      0.06      0.05
#> d[stroke = 0: Alternate day aspirin]                          0.05      0.04      0.03
#> d[stroke = 0: Dipyridamole]                                   0.02      0.04      0.05
#> d[stroke = 0: Fixed dose warfarin]                            0.00      0.01      0.01
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]         0.03      0.04      0.06
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]      0.11      0.10      0.07
#> d[stroke = 0: High dose aspirin]                              0.08      0.07      0.06
#> d[stroke = 0: Indobufen]                                      0.13      0.07      0.04
#> d[stroke = 0: Low adjusted dose anti-coagulant]               0.21      0.15      0.08
#> d[stroke = 0: Low dose aspirin]                               0.00      0.00      0.00
#> d[stroke = 0: Low dose aspirin + copidogrel]                  0.01      0.01      0.02
#> d[stroke = 0: Low dose aspirin + dipyridamole]                0.09      0.11      0.11
#> d[stroke = 0: Medium dose aspirin]                            0.02      0.05      0.09
#> d[stroke = 0: Placebo/Standard care]                          0.00      0.00      0.00
#> d[stroke = 0: Triflusal]                                      0.02      0.03      0.03
#> d[stroke = 0: Ximelagatran]                                   0.12      0.14      0.16
#>                                                          p_rank[7] p_rank[8] p_rank[9]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]          0.21      0.20      0.15
#> d[stroke = 0: Acenocoumarol]                                  0.03      0.02      0.02
#> d[stroke = 0: Alternate day aspirin]                          0.02      0.02      0.02
#> d[stroke = 0: Dipyridamole]                                   0.06      0.07      0.08
#> d[stroke = 0: Fixed dose warfarin]                            0.01      0.02      0.03
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]         0.06      0.06      0.07
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]      0.06      0.05      0.05
#> d[stroke = 0: High dose aspirin]                              0.05      0.04      0.05
#> d[stroke = 0: Indobufen]                                      0.03      0.02      0.02
#> d[stroke = 0: Low adjusted dose anti-coagulant]               0.05      0.04      0.03
#> d[stroke = 0: Low dose aspirin]                               0.00      0.01      0.03
#> d[stroke = 0: Low dose aspirin + copidogrel]                  0.03      0.04      0.06
#> d[stroke = 0: Low dose aspirin + dipyridamole]                0.08      0.08      0.07
#> d[stroke = 0: Medium dose aspirin]                            0.14      0.18      0.18
#> d[stroke = 0: Placebo/Standard care]                          0.00      0.01      0.01
#> d[stroke = 0: Triflusal]                                      0.02      0.03      0.04
#> d[stroke = 0: Ximelagatran]                                   0.14      0.12      0.08
#>                                                          p_rank[10] p_rank[11] p_rank[12]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]           0.10       0.05       0.02
#> d[stroke = 0: Acenocoumarol]                                   0.02       0.02       0.02
#> d[stroke = 0: Alternate day aspirin]                           0.02       0.02       0.02
#> d[stroke = 0: Dipyridamole]                                    0.08       0.09       0.10
#> d[stroke = 0: Fixed dose warfarin]                             0.04       0.06       0.07
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]          0.08       0.10       0.10
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]       0.05       0.05       0.05
#> d[stroke = 0: High dose aspirin]                               0.04       0.05       0.04
#> d[stroke = 0: Indobufen]                                       0.01       0.01       0.01
#> d[stroke = 0: Low adjusted dose anti-coagulant]                0.02       0.01       0.01
#> d[stroke = 0: Low dose aspirin]                                0.06       0.12       0.16
#> d[stroke = 0: Low dose aspirin + copidogrel]                   0.10       0.13       0.14
#> d[stroke = 0: Low dose aspirin + dipyridamole]                 0.08       0.06       0.06
#> d[stroke = 0: Medium dose aspirin]                             0.15       0.10       0.05
#> d[stroke = 0: Placebo/Standard care]                           0.03       0.05       0.09
#> d[stroke = 0: Triflusal]                                       0.04       0.05       0.06
#> d[stroke = 0: Ximelagatran]                                    0.06       0.04       0.02
#>                                                          p_rank[13] p_rank[14] p_rank[15]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]           0.00       0.00       0.00
#> d[stroke = 0: Acenocoumarol]                                   0.01       0.01       0.01
#> d[stroke = 0: Alternate day aspirin]                           0.01       0.01       0.02
#> d[stroke = 0: Dipyridamole]                                    0.09       0.09       0.08
#> d[stroke = 0: Fixed dose warfarin]                             0.08       0.10       0.13
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]          0.09       0.09       0.09
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]       0.04       0.04       0.03
#> d[stroke = 0: High dose aspirin]                               0.04       0.05       0.06
#> d[stroke = 0: Indobufen]                                       0.00       0.00       0.00
#> d[stroke = 0: Low adjusted dose anti-coagulant]                0.00       0.00       0.00
#> d[stroke = 0: Low dose aspirin]                                0.21       0.19       0.13
#> d[stroke = 0: Low dose aspirin + copidogrel]                   0.13       0.12       0.11
#> d[stroke = 0: Low dose aspirin + dipyridamole]                 0.04       0.03       0.03
#> d[stroke = 0: Medium dose aspirin]                             0.02       0.01       0.00
#> d[stroke = 0: Placebo/Standard care]                           0.13       0.17       0.22
#> d[stroke = 0: Triflusal]                                       0.06       0.06       0.08
#> d[stroke = 0: Ximelagatran]                                    0.02       0.01       0.00
#>                                                          p_rank[16] p_rank[17]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]           0.00       0.00
#> d[stroke = 0: Acenocoumarol]                                   0.01       0.00
#> d[stroke = 0: Alternate day aspirin]                           0.02       0.03
#> d[stroke = 0: Dipyridamole]                                    0.08       0.05
#> d[stroke = 0: Fixed dose warfarin]                             0.21       0.23
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]          0.07       0.04
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]       0.03       0.02
#> d[stroke = 0: High dose aspirin]                               0.08       0.14
#> d[stroke = 0: Indobufen]                                       0.00       0.00
#> d[stroke = 0: Low adjusted dose anti-coagulant]                0.00       0.00
#> d[stroke = 0: Low dose aspirin]                                0.06       0.02
#> d[stroke = 0: Low dose aspirin + copidogrel]                   0.07       0.04
#> d[stroke = 0: Low dose aspirin + dipyridamole]                 0.02       0.01
#> d[stroke = 0: Medium dose aspirin]                             0.00       0.00
#> d[stroke = 0: Placebo/Standard care]                           0.20       0.09
#> d[stroke = 0: Triflusal]                                       0.14       0.32
#> d[stroke = 0: Ximelagatran]                                    0.00       0.00
#> 
#> ------------------------------------------------------------- Study: stroke = 1 ---- 
#> 
#> Covariate values:
#>  stroke
#>       1
#> 
#>                                                          p_rank[1] p_rank[2] p_rank[3]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]          0.01      0.11      0.34
#> d[stroke = 1: Acenocoumarol]                                  0.04      0.02      0.01
#> d[stroke = 1: Alternate day aspirin]                          0.38      0.10      0.04
#> d[stroke = 1: Dipyridamole]                                   0.00      0.00      0.00
#> d[stroke = 1: Fixed dose warfarin]                            0.00      0.01      0.02
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]         0.00      0.01      0.01
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]      0.00      0.00      0.00
#> d[stroke = 1: High dose aspirin]                              0.02      0.02      0.03
#> d[stroke = 1: Indobufen]                                      0.04      0.08      0.10
#> d[stroke = 1: Low adjusted dose anti-coagulant]               0.42      0.34      0.12
#> d[stroke = 1: Low dose aspirin]                               0.00      0.00      0.00
#> d[stroke = 1: Low dose aspirin + copidogrel]                  0.00      0.00      0.00
#> d[stroke = 1: Low dose aspirin + dipyridamole]                0.00      0.01      0.02
#> d[stroke = 1: Medium dose aspirin]                            0.00      0.00      0.00
#> d[stroke = 1: Placebo/Standard care]                          0.00      0.00      0.00
#> d[stroke = 1: Triflusal]                                      0.00      0.00      0.01
#> d[stroke = 1: Ximelagatran]                                   0.08      0.28      0.30
#>                                                          p_rank[4] p_rank[5] p_rank[6]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]          0.36      0.13      0.03
#> d[stroke = 1: Acenocoumarol]                                  0.01      0.02      0.03
#> d[stroke = 1: Alternate day aspirin]                          0.06      0.08      0.08
#> d[stroke = 1: Dipyridamole]                                   0.00      0.02      0.03
#> d[stroke = 1: Fixed dose warfarin]                            0.07      0.18      0.25
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]         0.01      0.01      0.01
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]      0.00      0.00      0.00
#> d[stroke = 1: High dose aspirin]                              0.03      0.06      0.10
#> d[stroke = 1: Indobufen]                                      0.19      0.27      0.16
#> d[stroke = 1: Low adjusted dose anti-coagulant]               0.06      0.03      0.02
#> d[stroke = 1: Low dose aspirin]                               0.00      0.00      0.00
#> d[stroke = 1: Low dose aspirin + copidogrel]                  0.00      0.01      0.02
#> d[stroke = 1: Low dose aspirin + dipyridamole]                0.03      0.07      0.14
#> d[stroke = 1: Medium dose aspirin]                            0.00      0.01      0.06
#> d[stroke = 1: Placebo/Standard care]                          0.00      0.00      0.01
#> d[stroke = 1: Triflusal]                                      0.01      0.01      0.03
#> d[stroke = 1: Ximelagatran]                                   0.18      0.10      0.03
#>                                                          p_rank[7] p_rank[8] p_rank[9]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]          0.01      0.00      0.00
#> d[stroke = 1: Acenocoumarol]                                  0.02      0.02      0.01
#> d[stroke = 1: Alternate day aspirin]                          0.05      0.04      0.03
#> d[stroke = 1: Dipyridamole]                                   0.08      0.11      0.12
#> d[stroke = 1: Fixed dose warfarin]                            0.15      0.09      0.06
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]         0.01      0.01      0.01
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]      0.01      0.01      0.01
#> d[stroke = 1: High dose aspirin]                              0.11      0.08      0.06
#> d[stroke = 1: Indobufen]                                      0.07      0.04      0.02
#> d[stroke = 1: Low adjusted dose anti-coagulant]               0.01      0.00      0.00
#> d[stroke = 1: Low dose aspirin]                               0.01      0.03      0.06
#> d[stroke = 1: Low dose aspirin + copidogrel]                  0.04      0.07      0.10
#> d[stroke = 1: Low dose aspirin + dipyridamole]                0.18      0.15      0.11
#> d[stroke = 1: Medium dose aspirin]                            0.17      0.26      0.22
#> d[stroke = 1: Placebo/Standard care]                          0.02      0.06      0.12
#> d[stroke = 1: Triflusal]                                      0.04      0.05      0.05
#> d[stroke = 1: Ximelagatran]                                   0.01      0.01      0.00
#>                                                          p_rank[10] p_rank[11] p_rank[12]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]           0.00       0.00       0.00
#> d[stroke = 1: Acenocoumarol]                                   0.01       0.01       0.01
#> d[stroke = 1: Alternate day aspirin]                           0.02       0.02       0.02
#> d[stroke = 1: Dipyridamole]                                    0.12       0.12       0.12
#> d[stroke = 1: Fixed dose warfarin]                             0.04       0.04       0.03
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]          0.01       0.01       0.01
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]       0.01       0.01       0.01
#> d[stroke = 1: High dose aspirin]                               0.06       0.06       0.06
#> d[stroke = 1: Indobufen]                                       0.01       0.01       0.01
#> d[stroke = 1: Low adjusted dose anti-coagulant]                0.00       0.00       0.00
#> d[stroke = 1: Low dose aspirin]                                0.11       0.18       0.24
#> d[stroke = 1: Low dose aspirin + copidogrel]                   0.14       0.14       0.16
#> d[stroke = 1: Low dose aspirin + dipyridamole]                 0.09       0.07       0.05
#> d[stroke = 1: Medium dose aspirin]                             0.14       0.08       0.03
#> d[stroke = 1: Placebo/Standard care]                           0.17       0.19       0.17
#> d[stroke = 1: Triflusal]                                       0.06       0.07       0.08
#> d[stroke = 1: Ximelagatran]                                    0.00       0.00       0.00
#>                                                          p_rank[13] p_rank[14] p_rank[15]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]           0.00       0.00       0.00
#> d[stroke = 1: Acenocoumarol]                                   0.02       0.04       0.44
#> d[stroke = 1: Alternate day aspirin]                           0.03       0.04       0.01
#> d[stroke = 1: Dipyridamole]                                    0.12       0.09       0.03
#> d[stroke = 1: Fixed dose warfarin]                             0.02       0.02       0.01
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]          0.01       0.02       0.05
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]       0.01       0.01       0.26
#> d[stroke = 1: High dose aspirin]                               0.09       0.13       0.04
#> d[stroke = 1: Indobufen]                                       0.00       0.00       0.00
#> d[stroke = 1: Low adjusted dose anti-coagulant]                0.00       0.00       0.00
#> d[stroke = 1: Low dose aspirin]                                0.20       0.11       0.04
#> d[stroke = 1: Low dose aspirin + copidogrel]                   0.17       0.10       0.03
#> d[stroke = 1: Low dose aspirin + dipyridamole]                 0.04       0.03       0.01
#> d[stroke = 1: Medium dose aspirin]                             0.01       0.01       0.00
#> d[stroke = 1: Placebo/Standard care]                           0.14       0.08       0.03
#> d[stroke = 1: Triflusal]                                       0.12       0.32       0.06
#> d[stroke = 1: Ximelagatran]                                    0.00       0.00       0.00
#>                                                          p_rank[16] p_rank[17]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]           0.00       0.00
#> d[stroke = 1: Acenocoumarol]                                   0.20       0.07
#> d[stroke = 1: Alternate day aspirin]                           0.01       0.00
#> d[stroke = 1: Dipyridamole]                                    0.02       0.01
#> d[stroke = 1: Fixed dose warfarin]                             0.00       0.00
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]          0.18       0.65
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]       0.49       0.16
#> d[stroke = 1: High dose aspirin]                               0.02       0.02
#> d[stroke = 1: Indobufen]                                       0.00       0.00
#> d[stroke = 1: Low adjusted dose anti-coagulant]                0.00       0.00
#> d[stroke = 1: Low dose aspirin]                                0.02       0.01
#> d[stroke = 1: Low dose aspirin + copidogrel]                   0.01       0.01
#> d[stroke = 1: Low dose aspirin + dipyridamole]                 0.00       0.00
#> d[stroke = 1: Medium dose aspirin]                             0.00       0.00
#> d[stroke = 1: Placebo/Standard care]                           0.01       0.00
#> d[stroke = 1: Triflusal]                                       0.03       0.06
#> d[stroke = 1: Ximelagatran]                                    0.00       0.00

# Modify the default output with ggplot2 functionality
library(ggplot2)
plot(af_4b_rankprobs) + 
  facet_grid(Treatment~Study, labeller = label_wrap_gen(20)) + 
  theme(strip.text.y = element_text(angle = 0))
```

![](example_atrial_fibrillation_files/figure-html/af_4b_rankprobs-1.png)

``` r

(af_4b_cumrankprobs <- posterior_rank_probs(af_fit_4b, cumulative = TRUE,
                                            newdata = data.frame(stroke = c(0, 1), 
                                                                 label = c("stroke = 0", "stroke = 1")), 
                                            study = label))
#> ------------------------------------------------------------- Study: stroke = 0 ---- 
#> 
#> Covariate values:
#>  stroke
#>       0
#> 
#>                                                          p_rank[1] p_rank[2] p_rank[3]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]          0.00      0.00      0.01
#> d[stroke = 0: Acenocoumarol]                                  0.25      0.47      0.62
#> d[stroke = 0: Alternate day aspirin]                          0.45      0.58      0.66
#> d[stroke = 0: Dipyridamole]                                   0.00      0.01      0.02
#> d[stroke = 0: Fixed dose warfarin]                            0.00      0.00      0.00
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]         0.00      0.01      0.02
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]      0.05      0.15      0.26
#> d[stroke = 0: High dose aspirin]                              0.03      0.09      0.16
#> d[stroke = 0: Indobufen]                                      0.16      0.44      0.64
#> d[stroke = 0: Low adjusted dose anti-coagulant]               0.04      0.19      0.39
#> d[stroke = 0: Low dose aspirin]                               0.00      0.00      0.00
#> d[stroke = 0: Low dose aspirin + copidogrel]                  0.00      0.00      0.00
#> d[stroke = 0: Low dose aspirin + dipyridamole]                0.01      0.04      0.11
#> d[stroke = 0: Medium dose aspirin]                            0.00      0.00      0.01
#> d[stroke = 0: Placebo/Standard care]                          0.00      0.00      0.00
#> d[stroke = 0: Triflusal]                                      0.00      0.01      0.02
#> d[stroke = 0: Ximelagatran]                                   0.01      0.02      0.07
#>                                                          p_rank[4] p_rank[5] p_rank[6]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]          0.04      0.12      0.26
#> d[stroke = 0: Acenocoumarol]                                  0.72      0.78      0.82
#> d[stroke = 0: Alternate day aspirin]                          0.72      0.76      0.79
#> d[stroke = 0: Dipyridamole]                                   0.04      0.08      0.13
#> d[stroke = 0: Fixed dose warfarin]                            0.00      0.01      0.02
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]         0.05      0.09      0.15
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]      0.37      0.46      0.53
#> d[stroke = 0: High dose aspirin]                              0.24      0.31      0.37
#> d[stroke = 0: Indobufen]                                      0.77      0.84      0.88
#> d[stroke = 0: Low adjusted dose anti-coagulant]               0.59      0.75      0.83
#> d[stroke = 0: Low dose aspirin]                               0.00      0.00      0.00
#> d[stroke = 0: Low dose aspirin + copidogrel]                  0.01      0.03      0.05
#> d[stroke = 0: Low dose aspirin + dipyridamole]                0.21      0.32      0.43
#> d[stroke = 0: Medium dose aspirin]                            0.02      0.07      0.17
#> d[stroke = 0: Placebo/Standard care]                          0.00      0.00      0.00
#> d[stroke = 0: Triflusal]                                      0.04      0.07      0.09
#> d[stroke = 0: Ximelagatran]                                   0.19      0.33      0.49
#>                                                          p_rank[7] p_rank[8] p_rank[9]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]          0.47      0.67      0.82
#> d[stroke = 0: Acenocoumarol]                                  0.85      0.87      0.89
#> d[stroke = 0: Alternate day aspirin]                          0.81      0.82      0.85
#> d[stroke = 0: Dipyridamole]                                   0.19      0.26      0.34
#> d[stroke = 0: Fixed dose warfarin]                            0.03      0.05      0.08
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]         0.21      0.27      0.34
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]      0.59      0.64      0.69
#> d[stroke = 0: High dose aspirin]                              0.41      0.46      0.50
#> d[stroke = 0: Indobufen]                                      0.91      0.94      0.95
#> d[stroke = 0: Low adjusted dose anti-coagulant]               0.88      0.92      0.95
#> d[stroke = 0: Low dose aspirin]                               0.01      0.02      0.05
#> d[stroke = 0: Low dose aspirin + copidogrel]                  0.07      0.11      0.18
#> d[stroke = 0: Low dose aspirin + dipyridamole]                0.51      0.59      0.66
#> d[stroke = 0: Medium dose aspirin]                            0.31      0.49      0.66
#> d[stroke = 0: Placebo/Standard care]                          0.00      0.01      0.02
#> d[stroke = 0: Triflusal]                                      0.11      0.14      0.18
#> d[stroke = 0: Ximelagatran]                                   0.63      0.75      0.84
#>                                                          p_rank[10] p_rank[11] p_rank[12]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]           0.93       0.98       1.00
#> d[stroke = 0: Acenocoumarol]                                   0.91       0.93       0.94
#> d[stroke = 0: Alternate day aspirin]                           0.86       0.88       0.90
#> d[stroke = 0: Dipyridamole]                                    0.42       0.51       0.61
#> d[stroke = 0: Fixed dose warfarin]                             0.13       0.18       0.25
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]          0.42       0.52       0.62
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]       0.74       0.79       0.83
#> d[stroke = 0: High dose aspirin]                               0.55       0.60       0.64
#> d[stroke = 0: Indobufen]                                       0.97       0.98       0.98
#> d[stroke = 0: Low adjusted dose anti-coagulant]                0.97       0.98       0.99
#> d[stroke = 0: Low dose aspirin]                                0.11       0.23       0.39
#> d[stroke = 0: Low dose aspirin + copidogrel]                   0.28       0.40       0.54
#> d[stroke = 0: Low dose aspirin + dipyridamole]                 0.74       0.80       0.86
#> d[stroke = 0: Medium dose aspirin]                             0.81       0.91       0.96
#> d[stroke = 0: Placebo/Standard care]                           0.05       0.10       0.18
#> d[stroke = 0: Triflusal]                                       0.22       0.27       0.33
#> d[stroke = 0: Ximelagatran]                                    0.90       0.94       0.96
#>                                                          p_rank[13] p_rank[14] p_rank[15]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]           1.00       1.00       1.00
#> d[stroke = 0: Acenocoumarol]                                   0.96       0.97       0.99
#> d[stroke = 0: Alternate day aspirin]                           0.92       0.93       0.95
#> d[stroke = 0: Dipyridamole]                                    0.70       0.79       0.86
#> d[stroke = 0: Fixed dose warfarin]                             0.33       0.44       0.56
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]          0.71       0.80       0.89
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]       0.87       0.91       0.94
#> d[stroke = 0: High dose aspirin]                               0.68       0.73       0.79
#> d[stroke = 0: Indobufen]                                       0.99       0.99       1.00
#> d[stroke = 0: Low adjusted dose anti-coagulant]                1.00       1.00       1.00
#> d[stroke = 0: Low dose aspirin]                                0.60       0.79       0.92
#> d[stroke = 0: Low dose aspirin + copidogrel]                   0.67       0.78       0.89
#> d[stroke = 0: Low dose aspirin + dipyridamole]                 0.90       0.93       0.96
#> d[stroke = 0: Medium dose aspirin]                             0.98       1.00       1.00
#> d[stroke = 0: Placebo/Standard care]                           0.32       0.49       0.71
#> d[stroke = 0: Triflusal]                                       0.39       0.46       0.54
#> d[stroke = 0: Ximelagatran]                                    0.98       0.99       1.00
#>                                                          p_rank[16] p_rank[17]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]           1.00          1
#> d[stroke = 0: Acenocoumarol]                                   1.00          1
#> d[stroke = 0: Alternate day aspirin]                           0.97          1
#> d[stroke = 0: Dipyridamole]                                    0.95          1
#> d[stroke = 0: Fixed dose warfarin]                             0.77          1
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]          0.96          1
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]       0.98          1
#> d[stroke = 0: High dose aspirin]                               0.86          1
#> d[stroke = 0: Indobufen]                                       1.00          1
#> d[stroke = 0: Low adjusted dose anti-coagulant]                1.00          1
#> d[stroke = 0: Low dose aspirin]                                0.98          1
#> d[stroke = 0: Low dose aspirin + copidogrel]                   0.96          1
#> d[stroke = 0: Low dose aspirin + dipyridamole]                 0.99          1
#> d[stroke = 0: Medium dose aspirin]                             1.00          1
#> d[stroke = 0: Placebo/Standard care]                           0.91          1
#> d[stroke = 0: Triflusal]                                       0.68          1
#> d[stroke = 0: Ximelagatran]                                    1.00          1
#> 
#> ------------------------------------------------------------- Study: stroke = 1 ---- 
#> 
#> Covariate values:
#>  stroke
#>       1
#> 
#>                                                          p_rank[1] p_rank[2] p_rank[3]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]          0.01      0.13      0.47
#> d[stroke = 1: Acenocoumarol]                                  0.04      0.06      0.07
#> d[stroke = 1: Alternate day aspirin]                          0.38      0.48      0.52
#> d[stroke = 1: Dipyridamole]                                   0.00      0.00      0.00
#> d[stroke = 1: Fixed dose warfarin]                            0.00      0.02      0.04
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]         0.00      0.01      0.02
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]      0.00      0.00      0.00
#> d[stroke = 1: High dose aspirin]                              0.02      0.04      0.07
#> d[stroke = 1: Indobufen]                                      0.04      0.12      0.22
#> d[stroke = 1: Low adjusted dose anti-coagulant]               0.42      0.76      0.88
#> d[stroke = 1: Low dose aspirin]                               0.00      0.00      0.00
#> d[stroke = 1: Low dose aspirin + copidogrel]                  0.00      0.00      0.00
#> d[stroke = 1: Low dose aspirin + dipyridamole]                0.00      0.01      0.03
#> d[stroke = 1: Medium dose aspirin]                            0.00      0.00      0.00
#> d[stroke = 1: Placebo/Standard care]                          0.00      0.00      0.00
#> d[stroke = 1: Triflusal]                                      0.00      0.01      0.01
#> d[stroke = 1: Ximelagatran]                                   0.08      0.36      0.67
#>                                                          p_rank[4] p_rank[5] p_rank[6]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]          0.82      0.96      0.99
#> d[stroke = 1: Acenocoumarol]                                  0.08      0.10      0.13
#> d[stroke = 1: Alternate day aspirin]                          0.58      0.65      0.74
#> d[stroke = 1: Dipyridamole]                                   0.01      0.03      0.06
#> d[stroke = 1: Fixed dose warfarin]                            0.10      0.28      0.53
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]         0.03      0.03      0.04
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]      0.01      0.01      0.01
#> d[stroke = 1: High dose aspirin]                              0.10      0.16      0.26
#> d[stroke = 1: Indobufen]                                      0.41      0.67      0.83
#> d[stroke = 1: Low adjusted dose anti-coagulant]               0.94      0.97      0.99
#> d[stroke = 1: Low dose aspirin]                               0.00      0.00      0.00
#> d[stroke = 1: Low dose aspirin + copidogrel]                  0.00      0.01      0.03
#> d[stroke = 1: Low dose aspirin + dipyridamole]                0.06      0.12      0.26
#> d[stroke = 1: Medium dose aspirin]                            0.00      0.02      0.08
#> d[stroke = 1: Placebo/Standard care]                          0.00      0.00      0.01
#> d[stroke = 1: Triflusal]                                      0.02      0.03      0.06
#> d[stroke = 1: Ximelagatran]                                   0.85      0.95      0.98
#>                                                          p_rank[7] p_rank[8] p_rank[9]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]          1.00      1.00      1.00
#> d[stroke = 1: Acenocoumarol]                                  0.15      0.17      0.18
#> d[stroke = 1: Alternate day aspirin]                          0.79      0.82      0.85
#> d[stroke = 1: Dipyridamole]                                   0.14      0.24      0.36
#> d[stroke = 1: Fixed dose warfarin]                            0.68      0.77      0.84
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]         0.05      0.06      0.07
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]      0.02      0.03      0.04
#> d[stroke = 1: High dose aspirin]                              0.37      0.45      0.52
#> d[stroke = 1: Indobufen]                                      0.91      0.95      0.97
#> d[stroke = 1: Low adjusted dose anti-coagulant]               0.99      1.00      1.00
#> d[stroke = 1: Low dose aspirin]                               0.01      0.04      0.10
#> d[stroke = 1: Low dose aspirin + copidogrel]                  0.07      0.14      0.24
#> d[stroke = 1: Low dose aspirin + dipyridamole]                0.45      0.59      0.70
#> d[stroke = 1: Medium dose aspirin]                            0.25      0.50      0.73
#> d[stroke = 1: Placebo/Standard care]                          0.03      0.09      0.21
#> d[stroke = 1: Triflusal]                                      0.10      0.15      0.20
#> d[stroke = 1: Ximelagatran]                                   0.99      1.00      1.00
#>                                                          p_rank[10] p_rank[11] p_rank[12]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]           1.00       1.00       1.00
#> d[stroke = 1: Acenocoumarol]                                   0.19       0.21       0.22
#> d[stroke = 1: Alternate day aspirin]                           0.88       0.90       0.92
#> d[stroke = 1: Dipyridamole]                                    0.49       0.61       0.73
#> d[stroke = 1: Fixed dose warfarin]                             0.88       0.91       0.94
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]          0.07       0.08       0.09
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]       0.05       0.06       0.06
#> d[stroke = 1: High dose aspirin]                               0.58       0.63       0.70
#> d[stroke = 1: Indobufen]                                       0.98       0.99       0.99
#> d[stroke = 1: Low adjusted dose anti-coagulant]                1.00       1.00       1.00
#> d[stroke = 1: Low dose aspirin]                                0.21       0.39       0.63
#> d[stroke = 1: Low dose aspirin + copidogrel]                   0.38       0.52       0.68
#> d[stroke = 1: Low dose aspirin + dipyridamole]                 0.79       0.86       0.91
#> d[stroke = 1: Medium dose aspirin]                             0.87       0.95       0.98
#> d[stroke = 1: Placebo/Standard care]                           0.38       0.57       0.74
#> d[stroke = 1: Triflusal]                                       0.26       0.33       0.41
#> d[stroke = 1: Ximelagatran]                                    1.00       1.00       1.00
#>                                                          p_rank[13] p_rank[14] p_rank[15]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]           1.00       1.00       1.00
#> d[stroke = 1: Acenocoumarol]                                   0.24       0.28       0.72
#> d[stroke = 1: Alternate day aspirin]                           0.95       0.98       0.99
#> d[stroke = 1: Dipyridamole]                                    0.85       0.94       0.97
#> d[stroke = 1: Fixed dose warfarin]                             0.96       0.98       0.99
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]          0.10       0.11       0.16
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]       0.07       0.09       0.35
#> d[stroke = 1: High dose aspirin]                               0.79       0.92       0.96
#> d[stroke = 1: Indobufen]                                       1.00       1.00       1.00
#> d[stroke = 1: Low adjusted dose anti-coagulant]                1.00       1.00       1.00
#> d[stroke = 1: Low dose aspirin]                                0.83       0.94       0.98
#> d[stroke = 1: Low dose aspirin + copidogrel]                   0.85       0.95       0.98
#> d[stroke = 1: Low dose aspirin + dipyridamole]                 0.96       0.98       0.99
#> d[stroke = 1: Medium dose aspirin]                             0.99       1.00       1.00
#> d[stroke = 1: Placebo/Standard care]                           0.88       0.96       0.98
#> d[stroke = 1: Triflusal]                                       0.53       0.85       0.91
#> d[stroke = 1: Ximelagatran]                                    1.00       1.00       1.00
#>                                                          p_rank[16] p_rank[17]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]           1.00          1
#> d[stroke = 1: Acenocoumarol]                                   0.93          1
#> d[stroke = 1: Alternate day aspirin]                           1.00          1
#> d[stroke = 1: Dipyridamole]                                    0.99          1
#> d[stroke = 1: Fixed dose warfarin]                             1.00          1
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]          0.35          1
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]       0.84          1
#> d[stroke = 1: High dose aspirin]                               0.98          1
#> d[stroke = 1: Indobufen]                                       1.00          1
#> d[stroke = 1: Low adjusted dose anti-coagulant]                1.00          1
#> d[stroke = 1: Low dose aspirin]                                0.99          1
#> d[stroke = 1: Low dose aspirin + copidogrel]                   0.99          1
#> d[stroke = 1: Low dose aspirin + dipyridamole]                 1.00          1
#> d[stroke = 1: Medium dose aspirin]                             1.00          1
#> d[stroke = 1: Placebo/Standard care]                           1.00          1
#> d[stroke = 1: Triflusal]                                       0.94          1
#> d[stroke = 1: Ximelagatran]                                    1.00          1

plot(af_4b_cumrankprobs) + 
  facet_grid(Treatment~Study, labeller = label_wrap_gen(20)) + 
  theme(strip.text.y = element_text(angle = 0))
```

![](example_atrial_fibrillation_files/figure-html/af_4b_cumrankprobs-1.png)

## Model fit and comparison

Model fit can be checked using the
[`dic()`](https://dmphillippo.github.io/multinma/dev/reference/dic.md)
function:

``` r

(af_dic_1 <- dic(af_fit_1))
#> Residual deviance: 60.3 (on 61 data points)
#>                pD: 48.5
#>               DIC: 108.8
```

``` r

(af_dic_4b <- dic(af_fit_4b))
#> Residual deviance: 58.4 (on 61 data points)
#>                pD: 48.4
#>               DIC: 106.8
```

Both models fit the data well, having posterior mean residual deviance
close to the number of data points. The DIC is slightly lower for the
meta-regression model, although only by a couple of points (substantial
differences are usually considered 3-5 points). The estimated
heterogeneity standard deviation is much lower for the meta-regression
model, suggesting that adjusting for the proportion of patients with
prior stroke is explaining some of the heterogeneity in the data.

We can also examine the residual deviance contributions with the
corresponding [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
method.

``` r

plot(af_dic_1)
```

![](example_atrial_fibrillation_files/figure-html/af_1_resdev_plot-1.png)

``` r

plot(af_dic_4b)
```

![](example_atrial_fibrillation_files/figure-html/af_4b_resdev_plot-1.png)

## References

Cooper, N. J., A. J. Sutton, D. Morris, A. E. Ades, and N. J. Welton.
2009. “Addressing Between-Study Heterogeneity and Inconsistency in Mixed
Treatment Comparisons: Application to Stroke Prevention Treatments in
Individuals with Non-Rheumatic Atrial Fibrillation.” *Statistics in
Medicine* 28 (14): 1861–81. <https://doi.org/10.1002/sim.3594>.
