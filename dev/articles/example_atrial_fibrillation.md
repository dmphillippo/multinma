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
#> d[Acenocoumarol]                                -0.79    0.01 0.82    -2.47    -1.32    -0.77
#> d[Alternate day aspirin]                        -1.04    0.02 1.42    -4.44    -1.79    -0.83
#> d[Dipyridamole]                                  0.59    0.01 0.44    -0.32     0.31     0.60
#> d[Fixed dose warfarin]                           0.92    0.00 0.41     0.11     0.66     0.92
#> d[Fixed dose warfarin + low dose aspirin]        0.48    0.01 0.46    -0.45     0.19     0.48
#> d[Fixed dose warfarin + medium dose aspirin]     0.89    0.00 0.33     0.21     0.68     0.89
#> d[High dose aspirin]                             0.50    0.01 0.77    -1.05    -0.01     0.52
#> d[Indobufen]                                     0.26    0.00 0.45    -0.62    -0.04     0.25
#> d[Low adjusted dose anti-coagulant]             -0.30    0.00 0.39    -1.07    -0.55    -0.29
#> d[Low dose aspirin]                              0.62    0.00 0.22     0.17     0.48     0.62
#> d[Low dose aspirin + copidogrel]                 0.52    0.00 0.35    -0.20     0.31     0.52
#> d[Low dose aspirin + dipyridamole]               0.27    0.01 0.48    -0.71    -0.04     0.27
#> d[Medium dose aspirin]                           0.38    0.00 0.20    -0.01     0.26     0.39
#> d[Placebo/Standard care]                         0.75    0.00 0.20     0.35     0.63     0.75
#> d[Triflusal]                                     0.65    0.01 0.61    -0.52     0.24     0.64
#> d[Ximelagatran]                                 -0.08    0.00 0.27    -0.63    -0.25    -0.08
#> lp__                                         -4771.69    0.14 7.20 -4787.08 -4776.25 -4771.33
#> tau                                              0.28    0.00 0.13     0.04     0.19     0.28
#>                                                   75%    97.5% n_eff Rhat
#> d[Acenocoumarol]                                -0.23     0.74  6833    1
#> d[Alternate day aspirin]                        -0.05     1.22  7293    1
#> d[Dipyridamole]                                  0.88     1.46  6610    1
#> d[Fixed dose warfarin]                           1.19     1.72  8139    1
#> d[Fixed dose warfarin + low dose aspirin]        0.77     1.38  5734    1
#> d[Fixed dose warfarin + medium dose aspirin]     1.10     1.51  7483    1
#> d[High dose aspirin]                             1.01     1.95  9244    1
#> d[Indobufen]                                     0.54     1.15  8314    1
#> d[Low adjusted dose anti-coagulant]             -0.04     0.44  6724    1
#> d[Low dose aspirin]                              0.76     1.05  4422    1
#> d[Low dose aspirin + copidogrel]                 0.72     1.22  7832    1
#> d[Low dose aspirin + dipyridamole]               0.58     1.20  7159    1
#> d[Medium dose aspirin]                           0.51     0.76  5531    1
#> d[Placebo/Standard care]                         0.89     1.15  3644    1
#> d[Triflusal]                                     1.04     1.85  6522    1
#> d[Ximelagatran]                                  0.08     0.47  6909    1
#> lp__                                         -4766.69 -4758.62  2670    1
#> tau                                              0.37     0.57  1448    1
#> 
#> Samples were drawn using NUTS(diag_e) at Fri Dec 11 11:08:04 2026.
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
#> d[Standard adjusted dose anti-coagulant]     -0.75 0.20 -1.15 -0.89 -0.75 -0.63 -0.35     3670
#> d[Acenocoumarol]                             -1.55 0.84 -3.26 -2.10 -1.52 -0.97  0.04     7043
#> d[Alternate day aspirin]                     -1.79 1.41 -5.19 -2.55 -1.60 -0.82  0.43     9983
#> d[Dipyridamole]                              -0.16 0.42 -1.00 -0.43 -0.16  0.11  0.65    10005
#> d[Fixed dose warfarin]                        0.17 0.45 -0.72 -0.13  0.17  0.46  1.06     6772
#> d[Fixed dose warfarin + low dose aspirin]    -0.28 0.40 -1.08 -0.53 -0.27 -0.03  0.54     8820
#> d[Fixed dose warfarin + medium dose aspirin]  0.13 0.37 -0.62 -0.10  0.13  0.37  0.88     6634
#> d[High dose aspirin]                         -0.25 0.76 -1.79 -0.75 -0.24  0.26  1.19    11262
#> d[Indobufen]                                 -0.50 0.49 -1.47 -0.82 -0.50 -0.19  0.49     7114
#> d[Low adjusted dose anti-coagulant]          -1.05 0.36 -1.77 -1.29 -1.04 -0.81 -0.36    11718
#> d[Low dose aspirin]                          -0.14 0.21 -0.56 -0.28 -0.13  0.00  0.28    10479
#> d[Low dose aspirin + copidogrel]             -0.24 0.41 -1.04 -0.49 -0.24  0.01  0.60     6190
#> d[Low dose aspirin + dipyridamole]           -0.49 0.45 -1.41 -0.79 -0.48 -0.19  0.39    10869
#> d[Medium dose aspirin]                       -0.37 0.22 -0.82 -0.51 -0.37 -0.22  0.07     6833
#> d[Triflusal]                                 -0.11 0.64 -1.34 -0.53 -0.12  0.30  1.15     6303
#> d[Ximelagatran]                              -0.84 0.34 -1.50 -1.05 -0.84 -0.63 -0.14     5131
#>                                              Tail_ESS Rhat
#> d[Standard adjusted dose anti-coagulant]         4590    1
#> d[Acenocoumarol]                                 6412    1
#> d[Alternate day aspirin]                         5256    1
#> d[Dipyridamole]                                  7649    1
#> d[Fixed dose warfarin]                           6143    1
#> d[Fixed dose warfarin + low dose aspirin]        6352    1
#> d[Fixed dose warfarin + medium dose aspirin]     6405    1
#> d[High dose aspirin]                             8093    1
#> d[Indobufen]                                     6773    1
#> d[Low adjusted dose anti-coagulant]              8050    1
#> d[Low dose aspirin]                              7815    1
#> d[Low dose aspirin + copidogrel]                 5316    1
#> d[Low dose aspirin + dipyridamole]               7715    1
#> d[Medium dose aspirin]                           6777    1
#> d[Triflusal]                                     6703    1
#> d[Ximelagatran]                                  5449    1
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
#> rank[Standard adjusted dose anti-coagulant]      5.29 1.46    3   4   5   6     8     5013
#> rank[Acenocoumarol]                              2.99 2.99    1   1   2   3    13     7878
#> rank[Alternate day aspirin]                      3.71 4.25    1   1   2   4    16    12864
#> rank[Dipyridamole]                              11.29 3.78    4   9  12  14    17     8698
#> rank[Fixed dose warfarin]                       14.04 3.09    6  12  15  16    17     7774
#> rank[Fixed dose warfarin + low dose aspirin]    10.15 3.88    3   7  10  13    17     7287
#> rank[Fixed dose warfarin + medium dose aspirin] 14.04 2.71    7  13  15  16    17     6449
#> rank[High dose aspirin]                         10.26 5.28    1   6  11  16    17    10639
#> rank[Indobufen]                                  8.13 3.99    2   5   8  11    16     7816
#> rank[Low adjusted dose anti-coagulant]           3.75 2.17    1   2   3   5     9     7821
#> rank[Low dose aspirin]                          11.74 2.24    7  10  12  13    16     8367
#> rank[Low dose aspirin + copidogrel]             10.61 3.45    4   8  11  13    17     7006
#> rank[Low dose aspirin + dipyridamole]            8.19 3.91    2   5   8  11    16     8989
#> rank[Medium dose aspirin]                        9.11 2.14    5   8   9  10    13     8218
#> rank[Placebo/Standard care]                     13.39 1.84   10  12  14  15    17     7384
#> rank[Triflusal]                                 11.43 4.55    3   8  12  16    17     7049
#> rank[Ximelagatran]                               4.89 2.34    2   3   4   6    11     5732
#>                                                 Tail_ESS Rhat
#> rank[Standard adjusted dose anti-coagulant]         6100    1
#> rank[Acenocoumarol]                                 7217    1
#> rank[Alternate day aspirin]                         8868    1
#> rank[Dipyridamole]                                    NA    1
#> rank[Fixed dose warfarin]                             NA    1
#> rank[Fixed dose warfarin + low dose aspirin]        6745    1
#> rank[Fixed dose warfarin + medium dose aspirin]       NA    1
#> rank[High dose aspirin]                               NA    1
#> rank[Indobufen]                                     7750    1
#> rank[Low adjusted dose anti-coagulant]              8565    1
#> rank[Low dose aspirin]                              8147    1
#> rank[Low dose aspirin + copidogrel]                 6412    1
#> rank[Low dose aspirin + dipyridamole]               7327    1
#> rank[Medium dose aspirin]                           7705    1
#> rank[Placebo/Standard care]                         8101    1
#> rank[Triflusal]                                       NA    1
#> rank[Ximelagatran]                                  5262    1
plot(af_1_ranks)
```

![](example_atrial_fibrillation_files/figure-html/af_1_ranks-1.png)

``` r

(af_1_rankprobs <- posterior_rank_probs(af_fit_1))
#>                                              p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5]
#> d[Standard adjusted dose anti-coagulant]          0.00      0.02      0.08      0.20      0.28
#> d[Acenocoumarol]                                  0.37      0.30      0.09      0.05      0.04
#> d[Alternate day aspirin]                          0.46      0.17      0.07      0.05      0.03
#> d[Dipyridamole]                                   0.00      0.01      0.02      0.02      0.03
#> d[Fixed dose warfarin]                            0.00      0.00      0.00      0.00      0.01
#> d[Fixed dose warfarin + low dose aspirin]         0.00      0.01      0.03      0.04      0.05
#> d[Fixed dose warfarin + medium dose aspirin]      0.00      0.00      0.00      0.00      0.00
#> d[High dose aspirin]                              0.03      0.05      0.07      0.05      0.05
#> d[Indobufen]                                      0.01      0.04      0.07      0.08      0.08
#> d[Low adjusted dose anti-coagulant]               0.08      0.23      0.26      0.15      0.09
#> d[Low dose aspirin]                               0.00      0.00      0.00      0.00      0.00
#> d[Low dose aspirin + copidogrel]                  0.00      0.01      0.01      0.02      0.03
#> d[Low dose aspirin + dipyridamole]                0.01      0.04      0.07      0.08      0.08
#> d[Medium dose aspirin]                            0.00      0.00      0.00      0.01      0.02
#> d[Placebo/Standard care]                          0.00      0.00      0.00      0.00      0.00
#> d[Triflusal]                                      0.00      0.02      0.03      0.04      0.04
#> d[Ximelagatran]                                   0.02      0.10      0.19      0.21      0.16
#>                                              p_rank[6] p_rank[7] p_rank[8] p_rank[9]
#> d[Standard adjusted dose anti-coagulant]          0.23      0.12      0.05      0.01
#> d[Acenocoumarol]                                  0.03      0.03      0.02      0.02
#> d[Alternate day aspirin]                          0.03      0.03      0.02      0.02
#> d[Dipyridamole]                                   0.04      0.05      0.07      0.08
#> d[Fixed dose warfarin]                            0.01      0.02      0.03      0.03
#> d[Fixed dose warfarin + low dose aspirin]         0.06      0.08      0.09      0.09
#> d[Fixed dose warfarin + medium dose aspirin]      0.01      0.01      0.02      0.03
#> d[High dose aspirin]                              0.05      0.05      0.06      0.05
#> d[Indobufen]                                      0.10      0.10      0.09      0.08
#> d[Low adjusted dose anti-coagulant]               0.07      0.04      0.03      0.02
#> d[Low dose aspirin]                               0.01      0.02      0.05      0.08
#> d[Low dose aspirin + copidogrel]                  0.05      0.07      0.09      0.11
#> d[Low dose aspirin + dipyridamole]                0.09      0.10      0.09      0.09
#> d[Medium dose aspirin]                            0.06      0.13      0.18      0.19
#> d[Placebo/Standard care]                          0.00      0.00      0.00      0.02
#> d[Triflusal]                                      0.05      0.06      0.06      0.06
#> d[Ximelagatran]                                   0.11      0.08      0.06      0.03
#>                                              p_rank[10] p_rank[11] p_rank[12] p_rank[13]
#> d[Standard adjusted dose anti-coagulant]           0.00       0.00       0.00       0.00
#> d[Acenocoumarol]                                   0.01       0.01       0.01       0.01
#> d[Alternate day aspirin]                           0.02       0.01       0.01       0.01
#> d[Dipyridamole]                                    0.09       0.09       0.08       0.08
#> d[Fixed dose warfarin]                             0.04       0.05       0.06       0.07
#> d[Fixed dose warfarin + low dose aspirin]          0.09       0.08       0.08       0.07
#> d[Fixed dose warfarin + medium dose aspirin]       0.05       0.06       0.07       0.08
#> d[High dose aspirin]                               0.05       0.05       0.04       0.04
#> d[Indobufen]                                       0.07       0.05       0.05       0.04
#> d[Low adjusted dose anti-coagulant]                0.01       0.01       0.00       0.00
#> d[Low dose aspirin]                                0.13       0.16       0.17       0.15
#> d[Low dose aspirin + copidogrel]                   0.11       0.09       0.09       0.08
#> d[Low dose aspirin + dipyridamole]                 0.07       0.06       0.05       0.05
#> d[Medium dose aspirin]                             0.16       0.12       0.07       0.04
#> d[Placebo/Standard care]                           0.04       0.09       0.14       0.20
#> d[Triflusal]                                       0.06       0.06       0.05       0.05
#> d[Ximelagatran]                                    0.02       0.01       0.01       0.00
#>                                              p_rank[14] p_rank[15] p_rank[16] p_rank[17]
#> d[Standard adjusted dose anti-coagulant]           0.00       0.00       0.00       0.00
#> d[Acenocoumarol]                                   0.01       0.01       0.00       0.00
#> d[Alternate day aspirin]                           0.01       0.01       0.02       0.02
#> d[Dipyridamole]                                    0.09       0.09       0.09       0.07
#> d[Fixed dose warfarin]                             0.09       0.14       0.20       0.24
#> d[Fixed dose warfarin + low dose aspirin]          0.06       0.07       0.05       0.05
#> d[Fixed dose warfarin + medium dose aspirin]       0.12       0.17       0.22       0.16
#> d[High dose aspirin]                               0.05       0.06       0.08       0.17
#> d[Indobufen]                                       0.04       0.04       0.03       0.02
#> d[Low adjusted dose anti-coagulant]                0.00       0.00       0.00       0.00
#> d[Low dose aspirin]                                0.12       0.06       0.03       0.01
#> d[Low dose aspirin + copidogrel]                   0.07       0.07       0.05       0.04
#> d[Low dose aspirin + dipyridamole]                 0.04       0.04       0.03       0.02
#> d[Medium dose aspirin]                             0.02       0.01       0.00       0.00
#> d[Placebo/Standard care]                           0.22       0.17       0.09       0.03
#> d[Triflusal]                                       0.07       0.08       0.10       0.17
#> d[Ximelagatran]                                    0.00       0.00       0.00       0.00
plot(af_1_rankprobs)
```

![](example_atrial_fibrillation_files/figure-html/af_1_rankprobs-1.png)

``` r

(af_1_cumrankprobs <- posterior_rank_probs(af_fit_1, cumulative = TRUE))
#>                                              p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5]
#> d[Standard adjusted dose anti-coagulant]          0.00      0.02      0.10      0.30      0.58
#> d[Acenocoumarol]                                  0.37      0.67      0.76      0.82      0.85
#> d[Alternate day aspirin]                          0.46      0.63      0.70      0.75      0.78
#> d[Dipyridamole]                                   0.00      0.01      0.02      0.05      0.08
#> d[Fixed dose warfarin]                            0.00      0.00      0.00      0.01      0.01
#> d[Fixed dose warfarin + low dose aspirin]         0.00      0.02      0.04      0.08      0.13
#> d[Fixed dose warfarin + medium dose aspirin]      0.00      0.00      0.00      0.00      0.01
#> d[High dose aspirin]                              0.03      0.08      0.15      0.20      0.25
#> d[Indobufen]                                      0.01      0.06      0.13      0.21      0.29
#> d[Low adjusted dose anti-coagulant]               0.08      0.32      0.57      0.73      0.82
#> d[Low dose aspirin]                               0.00      0.00      0.00      0.00      0.00
#> d[Low dose aspirin + copidogrel]                  0.00      0.01      0.02      0.04      0.07
#> d[Low dose aspirin + dipyridamole]                0.01      0.05      0.12      0.20      0.28
#> d[Medium dose aspirin]                            0.00      0.00      0.00      0.01      0.04
#> d[Placebo/Standard care]                          0.00      0.00      0.00      0.00      0.00
#> d[Triflusal]                                      0.00      0.02      0.05      0.09      0.13
#> d[Ximelagatran]                                   0.02      0.12      0.31      0.51      0.68
#>                                              p_rank[6] p_rank[7] p_rank[8] p_rank[9]
#> d[Standard adjusted dose anti-coagulant]          0.81      0.93      0.98      0.99
#> d[Acenocoumarol]                                  0.89      0.91      0.93      0.95
#> d[Alternate day aspirin]                          0.82      0.84      0.86      0.88
#> d[Dipyridamole]                                   0.12      0.18      0.25      0.32
#> d[Fixed dose warfarin]                            0.03      0.04      0.07      0.11
#> d[Fixed dose warfarin + low dose aspirin]         0.19      0.27      0.36      0.45
#> d[Fixed dose warfarin + medium dose aspirin]      0.02      0.03      0.05      0.07
#> d[High dose aspirin]                              0.29      0.34      0.40      0.45
#> d[Indobufen]                                      0.39      0.49      0.58      0.66
#> d[Low adjusted dose anti-coagulant]               0.89      0.93      0.96      0.98
#> d[Low dose aspirin]                               0.01      0.03      0.08      0.16
#> d[Low dose aspirin + copidogrel]                  0.12      0.19      0.28      0.39
#> d[Low dose aspirin + dipyridamole]                0.37      0.47      0.56      0.65
#> d[Medium dose aspirin]                            0.10      0.22      0.40      0.59
#> d[Placebo/Standard care]                          0.00      0.00      0.01      0.02
#> d[Triflusal]                                      0.18      0.24      0.30      0.36
#> d[Ximelagatran]                                   0.79      0.87      0.93      0.96
#>                                              p_rank[10] p_rank[11] p_rank[12] p_rank[13]
#> d[Standard adjusted dose anti-coagulant]           1.00       1.00       1.00       1.00
#> d[Acenocoumarol]                                   0.96       0.97       0.97       0.98
#> d[Alternate day aspirin]                           0.90       0.91       0.92       0.94
#> d[Dipyridamole]                                    0.41       0.50       0.58       0.67
#> d[Fixed dose warfarin]                             0.15       0.20       0.26       0.33
#> d[Fixed dose warfarin + low dose aspirin]          0.54       0.62       0.70       0.77
#> d[Fixed dose warfarin + medium dose aspirin]       0.12       0.18       0.25       0.33
#> d[High dose aspirin]                               0.49       0.54       0.59       0.63
#> d[Indobufen]                                       0.73       0.78       0.83       0.88
#> d[Low adjusted dose anti-coagulant]                0.99       0.99       1.00       1.00
#> d[Low dose aspirin]                                0.29       0.45       0.62       0.78
#> d[Low dose aspirin + copidogrel]                   0.50       0.59       0.69       0.77
#> d[Low dose aspirin + dipyridamole]                 0.72       0.78       0.84       0.88
#> d[Medium dose aspirin]                             0.75       0.87       0.94       0.98
#> d[Placebo/Standard care]                           0.07       0.15       0.29       0.50
#> d[Triflusal]                                       0.42       0.47       0.53       0.58
#> d[Ximelagatran]                                    0.97       0.98       0.99       0.99
#>                                              p_rank[14] p_rank[15] p_rank[16] p_rank[17]
#> d[Standard adjusted dose anti-coagulant]           1.00       1.00       1.00          1
#> d[Acenocoumarol]                                   0.99       0.99       1.00          1
#> d[Alternate day aspirin]                           0.95       0.96       0.98          1
#> d[Dipyridamole]                                    0.75       0.84       0.93          1
#> d[Fixed dose warfarin]                             0.42       0.56       0.76          1
#> d[Fixed dose warfarin + low dose aspirin]          0.83       0.90       0.95          1
#> d[Fixed dose warfarin + medium dose aspirin]       0.45       0.62       0.84          1
#> d[High dose aspirin]                               0.69       0.75       0.83          1
#> d[Indobufen]                                       0.91       0.95       0.98          1
#> d[Low adjusted dose anti-coagulant]                1.00       1.00       1.00          1
#> d[Low dose aspirin]                                0.89       0.96       0.99          1
#> d[Low dose aspirin + copidogrel]                   0.84       0.91       0.96          1
#> d[Low dose aspirin + dipyridamole]                 0.92       0.96       0.98          1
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
#> beta[.trtclassControl:stroke]                    0.71    0.01 0.42    -0.10     0.43     0.70
#> beta[.trtclassAnti-platelet:stroke]              0.94    0.01 0.39     0.17     0.67     0.94
#> beta[.trtclassMixed:stroke]                      3.91    0.03 2.09    -0.16     2.54     3.87
#> d[Acenocoumarol]                                 0.36    0.01 1.02    -1.68    -0.30     0.36
#> d[Alternate day aspirin]                        -0.94    0.03 1.43    -4.36    -1.67    -0.73
#> d[Dipyridamole]                                  0.57    0.01 0.39    -0.22     0.31     0.58
#> d[Fixed dose warfarin]                           0.65    0.01 0.38    -0.09     0.39     0.64
#> d[Fixed dose warfarin + low dose aspirin]        1.45    0.01 0.72     0.05     0.97     1.45
#> d[Fixed dose warfarin + medium dose aspirin]     1.00    0.00 0.30     0.43     0.81     1.00
#> d[High dose aspirin]                             0.43    0.01 0.74    -1.06    -0.09     0.45
#> d[Indobufen]                                    -0.43    0.01 0.47    -1.34    -0.73    -0.43
#> d[Low adjusted dose anti-coagulant]             -0.43    0.01 0.36    -1.14    -0.69    -0.42
#> d[Low dose aspirin]                              0.72    0.00 0.19     0.34     0.59     0.72
#> d[Low dose aspirin + copidogrel]                 0.65    0.00 0.27     0.09     0.48     0.65
#> d[Low dose aspirin + dipyridamole]               0.26    0.01 0.43    -0.60    -0.02     0.27
#> d[Medium dose aspirin]                           0.35    0.00 0.17     0.00     0.24     0.35
#> d[Placebo/Standard care]                         0.79    0.00 0.18     0.45     0.67     0.79
#> d[Triflusal]                                     0.91    0.01 0.58    -0.24     0.52     0.91
#> d[Ximelagatran]                                 -0.08    0.00 0.21    -0.49    -0.21    -0.08
#> lp__                                         -4771.53    0.19 7.03 -4786.36 -4776.05 -4771.16
#> tau                                              0.17    0.01 0.12     0.01     0.08     0.16
#>                                                   75%    97.5% n_eff Rhat
#> beta[.trtclassControl:stroke]                    0.98     1.53  4527    1
#> beta[.trtclassAnti-platelet:stroke]              1.21     1.73  4698    1
#> beta[.trtclassMixed:stroke]                      5.27     8.11  5641    1
#> d[Acenocoumarol]                                 1.05     2.33  5138    1
#> d[Alternate day aspirin]                         0.04     1.34  2383    1
#> d[Dipyridamole]                                  0.83     1.32  6083    1
#> d[Fixed dose warfarin]                           0.90     1.39  5032    1
#> d[Fixed dose warfarin + low dose aspirin]        1.93     2.90  5620    1
#> d[Fixed dose warfarin + medium dose aspirin]     1.20     1.60  5187    1
#> d[High dose aspirin]                             0.92     1.85  6452    1
#> d[Indobufen]                                    -0.12     0.51  4913    1
#> d[Low adjusted dose anti-coagulant]             -0.18     0.27  4900    1
#> d[Low dose aspirin]                              0.84     1.09  5117    1
#> d[Low dose aspirin + copidogrel]                 0.81     1.19  3492    1
#> d[Low dose aspirin + dipyridamole]               0.55     1.07  6294    1
#> d[Medium dose aspirin]                           0.45     0.68  4757    1
#> d[Placebo/Standard care]                         0.90     1.13  4910    1
#> d[Triflusal]                                     1.29     2.12  5824    1
#> d[Ximelagatran]                                  0.05     0.35  3007    1
#> lp__                                         -4766.66 -4758.76  1318    1
#> tau                                              0.24     0.44   533    1
#> 
#> Samples were drawn using NUTS(diag_e) at Fri Dec 11 11:08:26 2026.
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
#> d[stroke = 0: Standard adjusted dose anti-coagulant]     -0.58 0.22 -1.02 -0.73 -0.58 -0.42
#> d[stroke = 0: Acenocoumarol]                             -1.38 0.83 -3.09 -1.92 -1.34 -0.82
#> d[stroke = 0: Alternate day aspirin]                     -1.80 1.42 -5.16 -2.53 -1.59 -0.83
#> d[stroke = 0: Dipyridamole]                              -0.29 0.42 -1.09 -0.58 -0.28  0.00
#> d[stroke = 0: Fixed dose warfarin]                        0.07 0.43 -0.77 -0.22  0.06  0.35
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]    -0.28 0.34 -0.96 -0.49 -0.28 -0.07
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin] -0.73 0.64 -2.01 -1.14 -0.72 -0.31
#> d[stroke = 0: High dose aspirin]                         -0.43 0.77 -1.95 -0.95 -0.42  0.09
#> d[stroke = 0: Indobufen]                                 -1.28 0.55 -2.37 -1.66 -1.29 -0.93
#> d[stroke = 0: Low adjusted dose anti-coagulant]          -1.01 0.34 -1.68 -1.23 -1.00 -0.78
#> d[stroke = 0: Low dose aspirin]                          -0.14 0.21 -0.56 -0.28 -0.14  0.00
#> d[stroke = 0: Low dose aspirin + copidogrel]             -0.21 0.34 -0.87 -0.43 -0.22  0.00
#> d[stroke = 0: Low dose aspirin + dipyridamole]           -0.60 0.46 -1.48 -0.89 -0.60 -0.28
#> d[stroke = 0: Medium dose aspirin]                       -0.51 0.25 -1.00 -0.68 -0.51 -0.35
#> d[stroke = 0: Triflusal]                                  0.05 0.61 -1.13 -0.36  0.05  0.46
#> d[stroke = 0: Ximelagatran]                              -0.66 0.31 -1.25 -0.87 -0.66 -0.46
#>                                                          97.5% Bulk_ESS Tail_ESS Rhat
#> d[stroke = 0: Standard adjusted dose anti-coagulant]     -0.15     4830     3271    1
#> d[stroke = 0: Acenocoumarol]                              0.15     4485     2315    1
#> d[stroke = 0: Alternate day aspirin]                      0.42     3244     1731    1
#> d[stroke = 0: Dipyridamole]                               0.52     6074     2476    1
#> d[stroke = 0: Fixed dose warfarin]                        0.93     4868     2773    1
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]     0.36     5673     2728    1
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]  0.55     5215     2870    1
#> d[stroke = 0: High dose aspirin]                          1.05     6179     3192    1
#> d[stroke = 0: Indobufen]                                 -0.20     4942     3139    1
#> d[stroke = 0: Low adjusted dose anti-coagulant]          -0.34     5857     2972    1
#> d[stroke = 0: Low dose aspirin]                           0.29     5265     2781    1
#> d[stroke = 0: Low dose aspirin + copidogrel]              0.48     3925     2386    1
#> d[stroke = 0: Low dose aspirin + dipyridamole]            0.27     6167     2750    1
#> d[stroke = 0: Medium dose aspirin]                        0.00     5286     3160    1
#> d[stroke = 0: Triflusal]                                  1.27     5804     3088    1
#> d[stroke = 0: Ximelagatran]                              -0.05     3692     2684    1
#> 
#> ------------------------------------------------------------- Study: stroke = 1 ---- 
#> 
#> Covariate values:
#>  stroke
#>       1
#> 
#>                                                           mean   sd  2.5%   25%   50%   75%
#> d[stroke = 1: Standard adjusted dose anti-coagulant]     -1.29 0.33 -1.92 -1.50 -1.29 -1.07
#> d[stroke = 1: Acenocoumarol]                              1.82 2.28 -2.73  0.35  1.84  3.28
#> d[stroke = 1: Alternate day aspirin]                     -1.56 1.45 -4.95 -2.33 -1.36 -0.58
#> d[stroke = 1: Dipyridamole]                              -0.05 0.38 -0.83 -0.30 -0.05  0.20
#> d[stroke = 1: Fixed dose warfarin]                       -0.64 0.50 -1.60 -0.97 -0.65 -0.32
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]     2.92 2.14 -1.21  1.52  2.89  4.32
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]  2.47 1.61 -0.71  1.41  2.45  3.53
#> d[stroke = 1: High dose aspirin]                         -0.20 0.72 -1.66 -0.67 -0.17  0.27
#> d[stroke = 1: Indobufen]                                 -1.05 0.50 -2.06 -1.37 -1.04 -0.73
#> d[stroke = 1: Low adjusted dose anti-coagulant]          -1.72 0.49 -2.69 -2.04 -1.72 -1.39
#> d[stroke = 1: Low dose aspirin]                           0.10 0.28 -0.47 -0.08  0.10  0.28
#> d[stroke = 1: Low dose aspirin + copidogrel]              0.02 0.37 -0.72 -0.22  0.03  0.27
#> d[stroke = 1: Low dose aspirin + dipyridamole]           -0.36 0.42 -1.20 -0.63 -0.35 -0.08
#> d[stroke = 1: Medium dose aspirin]                       -0.28 0.24 -0.77 -0.43 -0.27 -0.12
#> d[stroke = 1: Triflusal]                                  0.29 0.64 -0.98 -0.13  0.29  0.70
#> d[stroke = 1: Ximelagatran]                              -1.37 0.39 -2.15 -1.62 -1.36 -1.12
#>                                                          97.5% Bulk_ESS Tail_ESS Rhat
#> d[stroke = 1: Standard adjusted dose anti-coagulant]     -0.65     4568     3105    1
#> d[stroke = 1: Acenocoumarol]                              6.37     5593     3374    1
#> d[stroke = 1: Alternate day aspirin]                      0.75     3222     1965    1
#> d[stroke = 1: Dipyridamole]                               0.70     5863     2901    1
#> d[stroke = 1: Fixed dose warfarin]                        0.36     5071     2685    1
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]     7.23     5405     3153    1
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]  5.70     5361     3208    1
#> d[stroke = 1: High dose aspirin]                          1.19     6066     3198    1
#> d[stroke = 1: Indobufen]                                 -0.08     4913     2747    1
#> d[stroke = 1: Low adjusted dose anti-coagulant]          -0.77     4830     3378    1
#> d[stroke = 1: Low dose aspirin]                           0.62     5654     3154    1
#> d[stroke = 1: Low dose aspirin + copidogrel]              0.76     4114     3166    1
#> d[stroke = 1: Low dose aspirin + dipyridamole]            0.43     6265     2968    1
#> d[stroke = 1: Medium dose aspirin]                        0.19     5000     2427    1
#> d[stroke = 1: Triflusal]                                  1.58     5790     3259    1
#> d[stroke = 1: Ximelagatran]                              -0.59     4515     2973    1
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
#> beta[.trtclassAnti-coagulant:stroke] -0.71 0.42 -1.53 -0.98 -0.70 -0.43  0.10     4463
#> beta[.trtclassAnti-platelet:stroke]   0.23 0.32 -0.40  0.02  0.24  0.45  0.85     5715
#> beta[.trtclassMixed:stroke]           3.20 2.12 -0.91  1.79  3.15  4.59  7.49     5370
#>                                      Tail_ESS Rhat
#> beta[.trtclassAnti-coagulant:stroke]     2967    1
#> beta[.trtclassAnti-platelet:stroke]      3154    1
#> beta[.trtclassMixed:stroke]              3234    1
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
#>                                                              mean   sd 2.5% 25% 50%   75%
#> rank[stroke = 0: Standard adjusted dose anti-coagulant]      7.74 1.84    4   6   8  9.00
#> rank[stroke = 0: Acenocoumarol]                              3.97 3.72    1   1   2  5.00
#> rank[stroke = 0: Alternate day aspirin]                      4.00 4.45    1   1   2  5.00
#> rank[stroke = 0: Dipyridamole]                              11.10 3.67    4   8  11 14.00
#> rank[stroke = 0: Fixed dose warfarin]                       14.17 2.89    7  13  15 16.00
#> rank[stroke = 0: Fixed dose warfarin + low dose aspirin]    11.03 3.67    4   8  11 14.00
#> rank[stroke = 0: Fixed dose warfarin + medium dose aspirin]  7.21 4.43    1   4   6 10.25
#> rank[stroke = 0: High dose aspirin]                          9.66 5.28    1   5  10 15.00
#> rank[stroke = 0: Indobufen]                                  3.51 2.64    1   2   3  4.00
#> rank[stroke = 0: Low adjusted dose anti-coagulant]           4.49 2.39    1   3   4  5.00
#> rank[stroke = 0: Low dose aspirin]                          12.90 1.94    9  12  13 14.00
#> rank[stroke = 0: Low dose aspirin + copidogrel]             11.98 2.88    6  10  12 14.00
#> rank[stroke = 0: Low dose aspirin + dipyridamole]            7.99 3.76    2   5   7 11.00
#> rank[stroke = 0: Medium dose aspirin]                        8.58 2.18    5   7   9 10.00
#> rank[stroke = 0: Placebo/Standard care]                     14.30 1.85   10  13  15 16.00
#> rank[stroke = 0: Triflusal]                                 13.43 4.00    4  11  15 17.00
#> rank[stroke = 0: Ximelagatran]                               6.96 2.63    3   5   7  9.00
#>                                                             97.5% Bulk_ESS Tail_ESS Rhat
#> rank[stroke = 0: Standard adjusted dose anti-coagulant]        11     4916     3141    1
#> rank[stroke = 0: Acenocoumarol]                                15     4950     3427    1
#> rank[stroke = 0: Alternate day aspirin]                        17     4826     3440    1
#> rank[stroke = 0: Dipyridamole]                                 17     5936       NA    1
#> rank[stroke = 0: Fixed dose warfarin]                          17     4725       NA    1
#> rank[stroke = 0: Fixed dose warfarin + low dose aspirin]       17     5384     3255    1
#> rank[stroke = 0: Fixed dose warfarin + medium dose aspirin]    16     5416     3818    1
#> rank[stroke = 0: High dose aspirin]                            17     6287       NA    1
#> rank[stroke = 0: Indobufen]                                    11     4503     3413    1
#> rank[stroke = 0: Low adjusted dose anti-coagulant]             11     4764     3314    1
#> rank[stroke = 0: Low dose aspirin]                             16     4078     3180    1
#> rank[stroke = 0: Low dose aspirin + copidogrel]                17     3850     2847    1
#> rank[stroke = 0: Low dose aspirin + dipyridamole]              16     6294     2664    1
#> rank[stroke = 0: Medium dose aspirin]                          13     4326     2869    1
#> rank[stroke = 0: Placebo/Standard care]                        17     3902       NA    1
#> rank[stroke = 0: Triflusal]                                    17     5190       NA    1
#> rank[stroke = 0: Ximelagatran]                                 13     3591     2810    1
#> 
#> ------------------------------------------------------------- Study: stroke = 1 ---- 
#> 
#> Covariate values:
#>  stroke
#>       1
#> 
#>                                                              mean   sd 2.5% 25% 50% 75% 97.5%
#> rank[stroke = 1: Standard adjusted dose anti-coagulant]      3.64 1.08 2.00   3   4   4     6
#> rank[stroke = 1: Acenocoumarol]                             13.22 4.40 1.00  14  15  16    17
#> rank[stroke = 1: Alternate day aspirin]                      4.45 3.99 1.00   1   3   6    14
#> rank[stroke = 1: Dipyridamole]                              10.58 2.67 6.00   9  11  13    16
#> rank[stroke = 1: Fixed dose warfarin]                        7.07 2.68 3.00   5   6   8    14
#> rank[stroke = 1: Fixed dose warfarin + low dose aspirin]    15.81 2.89 5.00  16  17  17    17
#> rank[stroke = 1: Fixed dose warfarin + medium dose aspirin] 15.41 2.00 8.00  15  16  16    17
#> rank[stroke = 1: High dose aspirin]                          9.50 3.94 2.00   6   9  13    16
#> rank[stroke = 1: Indobufen]                                  4.88 2.13 1.00   4   5   6    10
#> rank[stroke = 1: Low adjusted dose anti-coagulant]           2.01 1.24 1.00   1   2   2     5
#> rank[stroke = 1: Low dose aspirin]                          11.90 1.84 8.00  11  12  13    16
#> rank[stroke = 1: Low dose aspirin + copidogrel]             11.14 2.38 6.00  10  11  13    15
#> rank[stroke = 1: Low dose aspirin + dipyridamole]            8.32 2.67 3.00   7   8  10    14
#> rank[stroke = 1: Medium dose aspirin]                        8.62 1.70 6.00   7   8  10    12
#> rank[stroke = 1: Placebo/Standard care]                     11.11 1.93 7.98  10  11  12    15
#> rank[stroke = 1: Triflusal]                                 12.18 3.04 5.00  10  13  14    17
#> rank[stroke = 1: Ximelagatran]                               3.16 1.41 1.00   2   3   4     6
#>                                                             Bulk_ESS Tail_ESS Rhat
#> rank[stroke = 1: Standard adjusted dose anti-coagulant]         4078     3375    1
#> rank[stroke = 1: Acenocoumarol]                                 4721       NA    1
#> rank[stroke = 1: Alternate day aspirin]                         4723     2924    1
#> rank[stroke = 1: Dipyridamole]                                  5125     3287    1
#> rank[stroke = 1: Fixed dose warfarin]                           4100     3043    1
#> rank[stroke = 1: Fixed dose warfarin + low dose aspirin]        3265       NA    1
#> rank[stroke = 1: Fixed dose warfarin + medium dose aspirin]     3836       NA    1
#> rank[stroke = 1: High dose aspirin]                             5611     3143    1
#> rank[stroke = 1: Indobufen]                                     4107     3361    1
#> rank[stroke = 1: Low adjusted dose anti-coagulant]              3492     3213    1
#> rank[stroke = 1: Low dose aspirin]                              4515     3378    1
#> rank[stroke = 1: Low dose aspirin + copidogrel]                 4048     2835    1
#> rank[stroke = 1: Low dose aspirin + dipyridamole]               4997     2749    1
#> rank[stroke = 1: Medium dose aspirin]                           4486     3292    1
#> rank[stroke = 1: Placebo/Standard care]                         4789     3453    1
#> rank[stroke = 1: Triflusal]                                     4918     3383    1
#> rank[stroke = 1: Ximelagatran]                                  3470     2488    1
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
#> d[stroke = 0: Standard adjusted dose anti-coagulant]          0.00      0.00      0.01
#> d[stroke = 0: Acenocoumarol]                                  0.26      0.25      0.13
#> d[stroke = 0: Alternate day aspirin]                          0.45      0.14      0.09
#> d[stroke = 0: Dipyridamole]                                   0.00      0.00      0.01
#> d[stroke = 0: Fixed dose warfarin]                            0.00      0.00      0.00
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]         0.00      0.01      0.01
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]      0.05      0.09      0.11
#> d[stroke = 0: High dose aspirin]                              0.03      0.06      0.07
#> d[stroke = 0: Indobufen]                                      0.17      0.26      0.21
#> d[stroke = 0: Low adjusted dose anti-coagulant]               0.04      0.14      0.22
#> d[stroke = 0: Low dose aspirin]                               0.00      0.00      0.00
#> d[stroke = 0: Low dose aspirin + copidogrel]                  0.00      0.00      0.00
#> d[stroke = 0: Low dose aspirin + dipyridamole]                0.01      0.03      0.06
#> d[stroke = 0: Medium dose aspirin]                            0.00      0.00      0.01
#> d[stroke = 0: Placebo/Standard care]                          0.00      0.00      0.00
#> d[stroke = 0: Triflusal]                                      0.00      0.00      0.01
#> d[stroke = 0: Ximelagatran]                                   0.00      0.01      0.05
#>                                                          p_rank[4] p_rank[5] p_rank[6]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]          0.03      0.07      0.15
#> d[stroke = 0: Acenocoumarol]                                  0.09      0.06      0.04
#> d[stroke = 0: Alternate day aspirin]                          0.06      0.04      0.03
#> d[stroke = 0: Dipyridamole]                                   0.02      0.04      0.05
#> d[stroke = 0: Fixed dose warfarin]                            0.01      0.01      0.01
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]         0.03      0.04      0.05
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]      0.11      0.10      0.07
#> d[stroke = 0: High dose aspirin]                              0.07      0.07      0.04
#> d[stroke = 0: Indobufen]                                      0.13      0.08      0.04
#> d[stroke = 0: Low adjusted dose anti-coagulant]               0.21      0.15      0.08
#> d[stroke = 0: Low dose aspirin]                               0.00      0.00      0.00
#> d[stroke = 0: Low dose aspirin + copidogrel]                  0.01      0.01      0.02
#> d[stroke = 0: Low dose aspirin + dipyridamole]                0.10      0.11      0.10
#> d[stroke = 0: Medium dose aspirin]                            0.02      0.05      0.10
#> d[stroke = 0: Placebo/Standard care]                          0.00      0.00      0.00
#> d[stroke = 0: Triflusal]                                      0.02      0.02      0.03
#> d[stroke = 0: Ximelagatran]                                   0.10      0.16      0.17
#>                                                          p_rank[7] p_rank[8] p_rank[9]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]          0.21      0.21      0.16
#> d[stroke = 0: Acenocoumarol]                                  0.03      0.02      0.02
#> d[stroke = 0: Alternate day aspirin]                          0.02      0.02      0.02
#> d[stroke = 0: Dipyridamole]                                   0.05      0.07      0.07
#> d[stroke = 0: Fixed dose warfarin]                            0.01      0.02      0.03
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]         0.05      0.06      0.08
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]      0.06      0.06      0.06
#> d[stroke = 0: High dose aspirin]                              0.05      0.04      0.05
#> d[stroke = 0: Indobufen]                                      0.03      0.02      0.01
#> d[stroke = 0: Low adjusted dose anti-coagulant]               0.06      0.03      0.03
#> d[stroke = 0: Low dose aspirin]                               0.00      0.01      0.03
#> d[stroke = 0: Low dose aspirin + copidogrel]                  0.03      0.04      0.07
#> d[stroke = 0: Low dose aspirin + dipyridamole]                0.09      0.07      0.08
#> d[stroke = 0: Medium dose aspirin]                            0.13      0.19      0.17
#> d[stroke = 0: Placebo/Standard care]                          0.00      0.00      0.01
#> d[stroke = 0: Triflusal]                                      0.03      0.03      0.04
#> d[stroke = 0: Ximelagatran]                                   0.15      0.11      0.08
#>                                                          p_rank[10] p_rank[11] p_rank[12]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]           0.10       0.05       0.02
#> d[stroke = 0: Acenocoumarol]                                   0.02       0.02       0.02
#> d[stroke = 0: Alternate day aspirin]                           0.02       0.02       0.01
#> d[stroke = 0: Dipyridamole]                                    0.09       0.10       0.10
#> d[stroke = 0: Fixed dose warfarin]                             0.04       0.05       0.07
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]          0.09       0.09       0.10
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]       0.05       0.05       0.04
#> d[stroke = 0: High dose aspirin]                               0.05       0.05       0.05
#> d[stroke = 0: Indobufen]                                       0.01       0.01       0.01
#> d[stroke = 0: Low adjusted dose anti-coagulant]                0.02       0.01       0.01
#> d[stroke = 0: Low dose aspirin]                                0.07       0.12       0.17
#> d[stroke = 0: Low dose aspirin + copidogrel]                   0.09       0.12       0.15
#> d[stroke = 0: Low dose aspirin + dipyridamole]                 0.08       0.08       0.05
#> d[stroke = 0: Medium dose aspirin]                             0.15       0.10       0.05
#> d[stroke = 0: Placebo/Standard care]                           0.02       0.04       0.08
#> d[stroke = 0: Triflusal]                                       0.04       0.04       0.05
#> d[stroke = 0: Ximelagatran]                                    0.07       0.05       0.03
#>                                                          p_rank[13] p_rank[14] p_rank[15]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]           0.00       0.00       0.00
#> d[stroke = 0: Acenocoumarol]                                   0.01       0.01       0.02
#> d[stroke = 0: Alternate day aspirin]                           0.02       0.01       0.01
#> d[stroke = 0: Dipyridamole]                                    0.10       0.08       0.09
#> d[stroke = 0: Fixed dose warfarin]                             0.08       0.09       0.14
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]          0.09       0.09       0.08
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]       0.04       0.03       0.03
#> d[stroke = 0: High dose aspirin]                               0.04       0.06       0.05
#> d[stroke = 0: Indobufen]                                       0.01       0.00       0.00
#> d[stroke = 0: Low adjusted dose anti-coagulant]                0.00       0.00       0.00
#> d[stroke = 0: Low dose aspirin]                                0.19       0.20       0.13
#> d[stroke = 0: Low dose aspirin + copidogrel]                   0.12       0.12       0.09
#> d[stroke = 0: Low dose aspirin + dipyridamole]                 0.05       0.04       0.03
#> d[stroke = 0: Medium dose aspirin]                             0.02       0.01       0.01
#> d[stroke = 0: Placebo/Standard care]                           0.14       0.18       0.23
#> d[stroke = 0: Triflusal]                                       0.06       0.07       0.08
#> d[stroke = 0: Ximelagatran]                                    0.02       0.01       0.01
#>                                                          p_rank[16] p_rank[17]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]           0.00       0.00
#> d[stroke = 0: Acenocoumarol]                                   0.01       0.00
#> d[stroke = 0: Alternate day aspirin]                           0.02       0.03
#> d[stroke = 0: Dipyridamole]                                    0.07       0.05
#> d[stroke = 0: Fixed dose warfarin]                             0.20       0.24
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]          0.08       0.05
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]       0.04       0.02
#> d[stroke = 0: High dose aspirin]                               0.08       0.13
#> d[stroke = 0: Indobufen]                                       0.00       0.00
#> d[stroke = 0: Low adjusted dose anti-coagulant]                0.00       0.00
#> d[stroke = 0: Low dose aspirin]                                0.06       0.02
#> d[stroke = 0: Low dose aspirin + copidogrel]                   0.07       0.04
#> d[stroke = 0: Low dose aspirin + dipyridamole]                 0.02       0.01
#> d[stroke = 0: Medium dose aspirin]                             0.00       0.00
#> d[stroke = 0: Placebo/Standard care]                           0.19       0.10
#> d[stroke = 0: Triflusal]                                       0.14       0.31
#> d[stroke = 0: Ximelagatran]                                    0.00       0.00
#> 
#> ------------------------------------------------------------- Study: stroke = 1 ---- 
#> 
#> Covariate values:
#>  stroke
#>       1
#> 
#>                                                          p_rank[1] p_rank[2] p_rank[3]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]          0.01      0.12      0.34
#> d[stroke = 1: Acenocoumarol]                                  0.04      0.02      0.01
#> d[stroke = 1: Alternate day aspirin]                          0.37      0.11      0.05
#> d[stroke = 1: Dipyridamole]                                   0.00      0.00      0.00
#> d[stroke = 1: Fixed dose warfarin]                            0.00      0.01      0.02
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]         0.00      0.01      0.01
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]      0.00      0.00      0.00
#> d[stroke = 1: High dose aspirin]                              0.01      0.03      0.03
#> d[stroke = 1: Indobufen]                                      0.04      0.09      0.10
#> d[stroke = 1: Low adjusted dose anti-coagulant]               0.43      0.34      0.11
#> d[stroke = 1: Low dose aspirin]                               0.00      0.00      0.00
#> d[stroke = 1: Low dose aspirin + copidogrel]                  0.00      0.00      0.00
#> d[stroke = 1: Low dose aspirin + dipyridamole]                0.00      0.01      0.02
#> d[stroke = 1: Medium dose aspirin]                            0.00      0.00      0.00
#> d[stroke = 1: Placebo/Standard care]                          0.00      0.00      0.00
#> d[stroke = 1: Triflusal]                                      0.00      0.00      0.00
#> d[stroke = 1: Ximelagatran]                                   0.09      0.26      0.31
#>                                                          p_rank[4] p_rank[5] p_rank[6]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]          0.36      0.13      0.03
#> d[stroke = 1: Acenocoumarol]                                  0.01      0.02      0.02
#> d[stroke = 1: Alternate day aspirin]                          0.06      0.08      0.09
#> d[stroke = 1: Dipyridamole]                                   0.00      0.01      0.04
#> d[stroke = 1: Fixed dose warfarin]                            0.06      0.18      0.25
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]         0.00      0.00      0.01
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]      0.00      0.00      0.00
#> d[stroke = 1: High dose aspirin]                              0.03      0.06      0.10
#> d[stroke = 1: Indobufen]                                      0.20      0.25      0.17
#> d[stroke = 1: Low adjusted dose anti-coagulant]               0.06      0.04      0.01
#> d[stroke = 1: Low dose aspirin]                               0.00      0.00      0.00
#> d[stroke = 1: Low dose aspirin + copidogrel]                  0.00      0.01      0.02
#> d[stroke = 1: Low dose aspirin + dipyridamole]                0.02      0.07      0.13
#> d[stroke = 1: Medium dose aspirin]                            0.00      0.01      0.07
#> d[stroke = 1: Placebo/Standard care]                          0.00      0.00      0.00
#> d[stroke = 1: Triflusal]                                      0.01      0.01      0.03
#> d[stroke = 1: Ximelagatran]                                   0.18      0.10      0.03
#>                                                          p_rank[7] p_rank[8] p_rank[9]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]          0.01      0.00      0.00
#> d[stroke = 1: Acenocoumarol]                                  0.02      0.01      0.01
#> d[stroke = 1: Alternate day aspirin]                          0.05      0.03      0.02
#> d[stroke = 1: Dipyridamole]                                   0.08      0.10      0.11
#> d[stroke = 1: Fixed dose warfarin]                            0.15      0.09      0.06
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]         0.01      0.01      0.01
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]      0.01      0.01      0.01
#> d[stroke = 1: High dose aspirin]                              0.10      0.08      0.07
#> d[stroke = 1: Indobufen]                                      0.07      0.03      0.02
#> d[stroke = 1: Low adjusted dose anti-coagulant]               0.00      0.00      0.00
#> d[stroke = 1: Low dose aspirin]                               0.01      0.03      0.06
#> d[stroke = 1: Low dose aspirin + copidogrel]                  0.04      0.07      0.10
#> d[stroke = 1: Low dose aspirin + dipyridamole]                0.18      0.15      0.12
#> d[stroke = 1: Medium dose aspirin]                            0.18      0.25      0.23
#> d[stroke = 1: Placebo/Standard care]                          0.02      0.06      0.12
#> d[stroke = 1: Triflusal]                                      0.04      0.05      0.05
#> d[stroke = 1: Ximelagatran]                                   0.01      0.01      0.00
#>                                                          p_rank[10] p_rank[11] p_rank[12]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]           0.00       0.00       0.00
#> d[stroke = 1: Acenocoumarol]                                   0.01       0.02       0.01
#> d[stroke = 1: Alternate day aspirin]                           0.03       0.02       0.02
#> d[stroke = 1: Dipyridamole]                                    0.13       0.13       0.12
#> d[stroke = 1: Fixed dose warfarin]                             0.04       0.03       0.03
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]          0.01       0.01       0.01
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]       0.01       0.01       0.01
#> d[stroke = 1: High dose aspirin]                               0.06       0.06       0.06
#> d[stroke = 1: Indobufen]                                       0.01       0.01       0.01
#> d[stroke = 1: Low adjusted dose anti-coagulant]                0.00       0.00       0.00
#> d[stroke = 1: Low dose aspirin]                                0.11       0.17       0.23
#> d[stroke = 1: Low dose aspirin + copidogrel]                   0.13       0.15       0.15
#> d[stroke = 1: Low dose aspirin + dipyridamole]                 0.10       0.07       0.05
#> d[stroke = 1: Medium dose aspirin]                             0.13       0.07       0.04
#> d[stroke = 1: Placebo/Standard care]                           0.18       0.21       0.17
#> d[stroke = 1: Triflusal]                                       0.05       0.06       0.08
#> d[stroke = 1: Ximelagatran]                                    0.00       0.00       0.00
#>                                                          p_rank[13] p_rank[14] p_rank[15]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]           0.00       0.00       0.00
#> d[stroke = 1: Acenocoumarol]                                   0.02       0.04       0.45
#> d[stroke = 1: Alternate day aspirin]                           0.02       0.03       0.01
#> d[stroke = 1: Dipyridamole]                                    0.12       0.09       0.03
#> d[stroke = 1: Fixed dose warfarin]                             0.02       0.02       0.01
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]          0.01       0.01       0.05
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]       0.01       0.01       0.26
#> d[stroke = 1: High dose aspirin]                               0.10       0.13       0.04
#> d[stroke = 1: Indobufen]                                       0.00       0.00       0.00
#> d[stroke = 1: Low adjusted dose anti-coagulant]                0.00       0.00       0.00
#> d[stroke = 1: Low dose aspirin]                                0.22       0.11       0.03
#> d[stroke = 1: Low dose aspirin + copidogrel]                   0.17       0.10       0.03
#> d[stroke = 1: Low dose aspirin + dipyridamole]                 0.04       0.02       0.01
#> d[stroke = 1: Medium dose aspirin]                             0.02       0.01       0.00
#> d[stroke = 1: Placebo/Standard care]                           0.13       0.07       0.03
#> d[stroke = 1: Triflusal]                                       0.12       0.35       0.05
#> d[stroke = 1: Ximelagatran]                                    0.00       0.00       0.00
#>                                                          p_rank[16] p_rank[17]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]           0.00       0.00
#> d[stroke = 1: Acenocoumarol]                                   0.19       0.08
#> d[stroke = 1: Alternate day aspirin]                           0.00       0.01
#> d[stroke = 1: Dipyridamole]                                    0.01       0.01
#> d[stroke = 1: Fixed dose warfarin]                             0.00       0.00
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]          0.20       0.65
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]       0.49       0.16
#> d[stroke = 1: High dose aspirin]                               0.02       0.02
#> d[stroke = 1: Indobufen]                                       0.00       0.00
#> d[stroke = 1: Low adjusted dose anti-coagulant]                0.00       0.00
#> d[stroke = 1: Low dose aspirin]                                0.02       0.01
#> d[stroke = 1: Low dose aspirin + copidogrel]                   0.01       0.01
#> d[stroke = 1: Low dose aspirin + dipyridamole]                 0.00       0.00
#> d[stroke = 1: Medium dose aspirin]                             0.00       0.00
#> d[stroke = 1: Placebo/Standard care]                           0.01       0.00
#> d[stroke = 1: Triflusal]                                       0.03       0.05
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
#> d[stroke = 0: Acenocoumarol]                                  0.26      0.50      0.64
#> d[stroke = 0: Alternate day aspirin]                          0.45      0.58      0.67
#> d[stroke = 0: Dipyridamole]                                   0.00      0.00      0.02
#> d[stroke = 0: Fixed dose warfarin]                            0.00      0.00      0.00
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]         0.00      0.01      0.02
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]      0.05      0.13      0.25
#> d[stroke = 0: High dose aspirin]                              0.03      0.09      0.17
#> d[stroke = 0: Indobufen]                                      0.17      0.43      0.64
#> d[stroke = 0: Low adjusted dose anti-coagulant]               0.04      0.18      0.40
#> d[stroke = 0: Low dose aspirin]                               0.00      0.00      0.00
#> d[stroke = 0: Low dose aspirin + copidogrel]                  0.00      0.00      0.00
#> d[stroke = 0: Low dose aspirin + dipyridamole]                0.01      0.04      0.10
#> d[stroke = 0: Medium dose aspirin]                            0.00      0.00      0.01
#> d[stroke = 0: Placebo/Standard care]                          0.00      0.00      0.00
#> d[stroke = 0: Triflusal]                                      0.00      0.00      0.02
#> d[stroke = 0: Ximelagatran]                                   0.00      0.02      0.07
#>                                                          p_rank[4] p_rank[5] p_rank[6]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]          0.03      0.10      0.26
#> d[stroke = 0: Acenocoumarol]                                  0.73      0.78      0.83
#> d[stroke = 0: Alternate day aspirin]                          0.73      0.77      0.80
#> d[stroke = 0: Dipyridamole]                                   0.04      0.08      0.14
#> d[stroke = 0: Fixed dose warfarin]                            0.01      0.01      0.02
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]         0.05      0.09      0.14
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]      0.36      0.46      0.53
#> d[stroke = 0: High dose aspirin]                              0.24      0.31      0.35
#> d[stroke = 0: Indobufen]                                      0.77      0.85      0.89
#> d[stroke = 0: Low adjusted dose anti-coagulant]               0.61      0.75      0.83
#> d[stroke = 0: Low dose aspirin]                               0.00      0.00      0.00
#> d[stroke = 0: Low dose aspirin + copidogrel]                  0.01      0.02      0.04
#> d[stroke = 0: Low dose aspirin + dipyridamole]                0.20      0.31      0.42
#> d[stroke = 0: Medium dose aspirin]                            0.02      0.08      0.17
#> d[stroke = 0: Placebo/Standard care]                          0.00      0.00      0.00
#> d[stroke = 0: Triflusal]                                      0.04      0.06      0.09
#> d[stroke = 0: Ximelagatran]                                   0.16      0.32      0.49
#>                                                          p_rank[7] p_rank[8] p_rank[9]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]          0.46      0.67      0.83
#> d[stroke = 0: Acenocoumarol]                                  0.85      0.87      0.89
#> d[stroke = 0: Alternate day aspirin]                          0.82      0.84      0.86
#> d[stroke = 0: Dipyridamole]                                   0.19      0.26      0.33
#> d[stroke = 0: Fixed dose warfarin]                            0.03      0.05      0.08
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]         0.19      0.25      0.33
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]      0.59      0.64      0.70
#> d[stroke = 0: High dose aspirin]                              0.40      0.44      0.49
#> d[stroke = 0: Indobufen]                                      0.92      0.94      0.96
#> d[stroke = 0: Low adjusted dose anti-coagulant]               0.89      0.92      0.95
#> d[stroke = 0: Low dose aspirin]                               0.01      0.02      0.05
#> d[stroke = 0: Low dose aspirin + copidogrel]                  0.07      0.12      0.19
#> d[stroke = 0: Low dose aspirin + dipyridamole]                0.50      0.57      0.65
#> d[stroke = 0: Medium dose aspirin]                            0.31      0.50      0.67
#> d[stroke = 0: Placebo/Standard care]                          0.00      0.00      0.02
#> d[stroke = 0: Triflusal]                                      0.12      0.15      0.19
#> d[stroke = 0: Ximelagatran]                                   0.64      0.75      0.83
#>                                                          p_rank[10] p_rank[11] p_rank[12]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]           0.93       0.98       1.00
#> d[stroke = 0: Acenocoumarol]                                   0.91       0.93       0.94
#> d[stroke = 0: Alternate day aspirin]                           0.88       0.90       0.91
#> d[stroke = 0: Dipyridamole]                                    0.41       0.51       0.61
#> d[stroke = 0: Fixed dose warfarin]                             0.12       0.17       0.24
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]          0.42       0.51       0.62
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]       0.75       0.80       0.84
#> d[stroke = 0: High dose aspirin]                               0.54       0.59       0.63
#> d[stroke = 0: Indobufen]                                       0.97       0.98       0.98
#> d[stroke = 0: Low adjusted dose anti-coagulant]                0.97       0.99       0.99
#> d[stroke = 0: Low dose aspirin]                                0.11       0.23       0.40
#> d[stroke = 0: Low dose aspirin + copidogrel]                   0.28       0.41       0.55
#> d[stroke = 0: Low dose aspirin + dipyridamole]                 0.73       0.81       0.86
#> d[stroke = 0: Medium dose aspirin]                             0.81       0.92       0.96
#> d[stroke = 0: Placebo/Standard care]                           0.04       0.08       0.16
#> d[stroke = 0: Triflusal]                                       0.23       0.27       0.33
#> d[stroke = 0: Ximelagatran]                                    0.89       0.94       0.97
#>                                                          p_rank[13] p_rank[14] p_rank[15]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]           1.00       1.00       1.00
#> d[stroke = 0: Acenocoumarol]                                   0.96       0.97       0.98
#> d[stroke = 0: Alternate day aspirin]                           0.93       0.94       0.96
#> d[stroke = 0: Dipyridamole]                                    0.71       0.79       0.87
#> d[stroke = 0: Fixed dose warfarin]                             0.33       0.42       0.56
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]          0.71       0.79       0.88
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]       0.88       0.91       0.94
#> d[stroke = 0: High dose aspirin]                               0.68       0.73       0.79
#> d[stroke = 0: Indobufen]                                       0.99       0.99       1.00
#> d[stroke = 0: Low adjusted dose anti-coagulant]                1.00       1.00       1.00
#> d[stroke = 0: Low dose aspirin]                                0.59       0.79       0.92
#> d[stroke = 0: Low dose aspirin + copidogrel]                   0.68       0.80       0.89
#> d[stroke = 0: Low dose aspirin + dipyridamole]                 0.91       0.94       0.97
#> d[stroke = 0: Medium dose aspirin]                             0.99       0.99       1.00
#> d[stroke = 0: Placebo/Standard care]                           0.30       0.48       0.71
#> d[stroke = 0: Triflusal]                                       0.38       0.46       0.54
#> d[stroke = 0: Ximelagatran]                                    0.98       0.99       1.00
#>                                                          p_rank[16] p_rank[17]
#> d[stroke = 0: Standard adjusted dose anti-coagulant]           1.00          1
#> d[stroke = 0: Acenocoumarol]                                   1.00          1
#> d[stroke = 0: Alternate day aspirin]                           0.97          1
#> d[stroke = 0: Dipyridamole]                                    0.95          1
#> d[stroke = 0: Fixed dose warfarin]                             0.76          1
#> d[stroke = 0: Fixed dose warfarin + low dose aspirin]          0.95          1
#> d[stroke = 0: Fixed dose warfarin + medium dose aspirin]       0.98          1
#> d[stroke = 0: High dose aspirin]                               0.87          1
#> d[stroke = 0: Indobufen]                                       1.00          1
#> d[stroke = 0: Low adjusted dose anti-coagulant]                1.00          1
#> d[stroke = 0: Low dose aspirin]                                0.98          1
#> d[stroke = 0: Low dose aspirin + copidogrel]                   0.96          1
#> d[stroke = 0: Low dose aspirin + dipyridamole]                 0.99          1
#> d[stroke = 0: Medium dose aspirin]                             1.00          1
#> d[stroke = 0: Placebo/Standard care]                           0.90          1
#> d[stroke = 0: Triflusal]                                       0.69          1
#> d[stroke = 0: Ximelagatran]                                    1.00          1
#> 
#> ------------------------------------------------------------- Study: stroke = 1 ---- 
#> 
#> Covariate values:
#>  stroke
#>       1
#> 
#>                                                          p_rank[1] p_rank[2] p_rank[3]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]          0.01      0.13      0.46
#> d[stroke = 1: Acenocoumarol]                                  0.04      0.06      0.08
#> d[stroke = 1: Alternate day aspirin]                          0.37      0.48      0.53
#> d[stroke = 1: Dipyridamole]                                   0.00      0.00      0.00
#> d[stroke = 1: Fixed dose warfarin]                            0.00      0.02      0.04
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]         0.00      0.01      0.02
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]      0.00      0.00      0.00
#> d[stroke = 1: High dose aspirin]                              0.01      0.04      0.07
#> d[stroke = 1: Indobufen]                                      0.04      0.13      0.23
#> d[stroke = 1: Low adjusted dose anti-coagulant]               0.43      0.77      0.88
#> d[stroke = 1: Low dose aspirin]                               0.00      0.00      0.00
#> d[stroke = 1: Low dose aspirin + copidogrel]                  0.00      0.00      0.00
#> d[stroke = 1: Low dose aspirin + dipyridamole]                0.00      0.01      0.03
#> d[stroke = 1: Medium dose aspirin]                            0.00      0.00      0.00
#> d[stroke = 1: Placebo/Standard care]                          0.00      0.00      0.00
#> d[stroke = 1: Triflusal]                                      0.00      0.00      0.01
#> d[stroke = 1: Ximelagatran]                                   0.09      0.35      0.66
#>                                                          p_rank[4] p_rank[5] p_rank[6]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]          0.82      0.96      0.99
#> d[stroke = 1: Acenocoumarol]                                  0.09      0.11      0.13
#> d[stroke = 1: Alternate day aspirin]                          0.58      0.67      0.75
#> d[stroke = 1: Dipyridamole]                                   0.01      0.02      0.06
#> d[stroke = 1: Fixed dose warfarin]                            0.10      0.28      0.53
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]         0.02      0.03      0.03
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]      0.01      0.01      0.01
#> d[stroke = 1: High dose aspirin]                              0.10      0.16      0.26
#> d[stroke = 1: Indobufen]                                      0.43      0.68      0.84
#> d[stroke = 1: Low adjusted dose anti-coagulant]               0.94      0.98      0.99
#> d[stroke = 1: Low dose aspirin]                               0.00      0.00      0.00
#> d[stroke = 1: Low dose aspirin + copidogrel]                  0.00      0.01      0.03
#> d[stroke = 1: Low dose aspirin + dipyridamole]                0.05      0.12      0.24
#> d[stroke = 1: Medium dose aspirin]                            0.00      0.01      0.08
#> d[stroke = 1: Placebo/Standard care]                          0.00      0.00      0.00
#> d[stroke = 1: Triflusal]                                      0.01      0.03      0.06
#> d[stroke = 1: Ximelagatran]                                   0.84      0.94      0.98
#>                                                          p_rank[7] p_rank[8] p_rank[9]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]          1.00      1.00      1.00
#> d[stroke = 1: Acenocoumarol]                                  0.15      0.16      0.18
#> d[stroke = 1: Alternate day aspirin]                          0.80      0.84      0.86
#> d[stroke = 1: Dipyridamole]                                   0.14      0.25      0.36
#> d[stroke = 1: Fixed dose warfarin]                            0.68      0.78      0.84
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]         0.04      0.05      0.06
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]      0.02      0.03      0.04
#> d[stroke = 1: High dose aspirin]                              0.36      0.44      0.51
#> d[stroke = 1: Indobufen]                                      0.92      0.95      0.97
#> d[stroke = 1: Low adjusted dose anti-coagulant]               1.00      1.00      1.00
#> d[stroke = 1: Low dose aspirin]                               0.01      0.04      0.10
#> d[stroke = 1: Low dose aspirin + copidogrel]                  0.08      0.15      0.25
#> d[stroke = 1: Low dose aspirin + dipyridamole]                0.43      0.58      0.70
#> d[stroke = 1: Medium dose aspirin]                            0.26      0.51      0.74
#> d[stroke = 1: Placebo/Standard care]                          0.03      0.08      0.21
#> d[stroke = 1: Triflusal]                                      0.10      0.16      0.21
#> d[stroke = 1: Ximelagatran]                                   0.99      1.00      1.00
#>                                                          p_rank[10] p_rank[11] p_rank[12]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]           1.00       1.00       1.00
#> d[stroke = 1: Acenocoumarol]                                   0.19       0.21       0.22
#> d[stroke = 1: Alternate day aspirin]                           0.89       0.91       0.93
#> d[stroke = 1: Dipyridamole]                                    0.48       0.61       0.73
#> d[stroke = 1: Fixed dose warfarin]                             0.88       0.91       0.94
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]          0.07       0.07       0.08
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]       0.04       0.05       0.06
#> d[stroke = 1: High dose aspirin]                               0.57       0.63       0.69
#> d[stroke = 1: Indobufen]                                       0.98       0.99       0.99
#> d[stroke = 1: Low adjusted dose anti-coagulant]                1.00       1.00       1.00
#> d[stroke = 1: Low dose aspirin]                                0.21       0.39       0.62
#> d[stroke = 1: Low dose aspirin + copidogrel]                   0.38       0.53       0.68
#> d[stroke = 1: Low dose aspirin + dipyridamole]                 0.80       0.87       0.92
#> d[stroke = 1: Medium dose aspirin]                             0.87       0.94       0.98
#> d[stroke = 1: Placebo/Standard care]                           0.38       0.59       0.76
#> d[stroke = 1: Triflusal]                                       0.26       0.32       0.40
#> d[stroke = 1: Ximelagatran]                                    1.00       1.00       1.00
#>                                                          p_rank[13] p_rank[14] p_rank[15]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]           1.00       1.00       1.00
#> d[stroke = 1: Acenocoumarol]                                   0.24       0.28       0.73
#> d[stroke = 1: Alternate day aspirin]                           0.96       0.99       0.99
#> d[stroke = 1: Dipyridamole]                                    0.85       0.95       0.97
#> d[stroke = 1: Fixed dose warfarin]                             0.97       0.99       0.99
#> d[stroke = 1: Fixed dose warfarin + low dose aspirin]          0.09       0.10       0.15
#> d[stroke = 1: Fixed dose warfarin + medium dose aspirin]       0.07       0.08       0.34
#> d[stroke = 1: High dose aspirin]                               0.79       0.92       0.96
#> d[stroke = 1: Indobufen]                                       1.00       1.00       1.00
#> d[stroke = 1: Low adjusted dose anti-coagulant]                1.00       1.00       1.00
#> d[stroke = 1: Low dose aspirin]                                0.83       0.94       0.97
#> d[stroke = 1: Low dose aspirin + copidogrel]                   0.85       0.95       0.98
#> d[stroke = 1: Low dose aspirin + dipyridamole]                 0.96       0.98       0.99
#> d[stroke = 1: Medium dose aspirin]                             0.99       1.00       1.00
#> d[stroke = 1: Placebo/Standard care]                           0.89       0.96       0.99
#> d[stroke = 1: Triflusal]                                       0.52       0.87       0.92
#> d[stroke = 1: Ximelagatran]                                    1.00       1.00       1.00
#>                                                          p_rank[16] p_rank[17]
#> d[stroke = 1: Standard adjusted dose anti-coagulant]           1.00          1
#> d[stroke = 1: Acenocoumarol]                                   0.92          1
#> d[stroke = 1: Alternate day aspirin]                           0.99          1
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
#> d[stroke = 1: Triflusal]                                       0.95          1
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
#> Residual deviance: 60.2 (on 61 data points)
#>                pD: 48.6
#>               DIC: 108.8
```

``` r

(af_dic_4b <- dic(af_fit_4b))
#> Residual deviance: 58.6 (on 61 data points)
#>                pD: 48.1
#>               DIC: 106.7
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
