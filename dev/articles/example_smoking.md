# Example: Smoking cessation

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

This vignette describes the analysis of smoking cessation data
([Hasselblad 1998](#ref-Hasselblad1998)), replicating the analysis in
NICE Technical Support Document 4 ([Dias et al. 2011](#ref-TSD4)). The
data are available in this package as `smoking`:

``` r

head(smoking)
#>   studyn trtn                   trtc  r   n
#> 1      1    1        No intervention  9 140
#> 2      1    3 Individual counselling 23 140
#> 3      1    4      Group counselling 10 138
#> 4      2    2              Self-help 11  78
#> 5      2    3 Individual counselling 12  85
#> 6      2    4      Group counselling 29 170
```

## Setting up the network

We begin by setting up the network. We have arm-level count data giving
the number quitting smoking (`r`) out of the total (`n`) in each arm, so
we use the function
[`set_agd_arm()`](https://dmphillippo.github.io/multinma/dev/reference/set_agd_arm.md).
Treatment “No intervention” is set as the network reference treatment.

``` r

smknet <- set_agd_arm(smoking, 
                      study = studyn,
                      trt = trtc,
                      r = r, 
                      n = n,
                      trt_ref = "No intervention")
smknet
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
```

Plot the network structure.

``` r

plot(smknet, weight_edges = TRUE, weight_nodes = TRUE)
```

![](example_smoking_files/figure-html/smoking_network_plot-1.png)

## Random effects NMA

Following TSD 4, we fit a random effects NMA model, using the
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md)
function with `trt_effects = "random"`. We use \mathrm{N}(0, 100^2)
prior distributions for the treatment effects d_k and study-specific
intercepts \mu_j, and a \textrm{half-N}(5^2) prior distribution for the
between-study heterogeneity standard deviation \tau. We can examine the
range of parameter values implied by these prior distributions with the
[`summary()`](https://rdrr.io/r/base/summary.html) method:

``` r

summary(normal(scale = 100))
#> A Normal prior distribution: location = 0, scale = 100.
#> 50% of the prior density lies between -67.45 and 67.45.
#> 95% of the prior density lies between -196 and 196.
```

``` r

summary(half_normal(scale = 5))
#> A half-Normal prior distribution: scale = 5.
#> 50% of the prior density lies between 0 and 3.37.
#> 95% of the prior density lies between 0 and 9.8.
```

The model is fitted using the
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md)
function. By default, this will use a Binomial likelihood and a logit
link function, auto-detected from the data.

``` r

smkfit <- nma(smknet, 
              trt_effects = "random",
              prior_intercept = normal(scale = 100),
              prior_trt = normal(scale = 100),
              prior_het = normal(scale = 5))
```

Basic parameter summaries are given by the
[`print()`](https://rdrr.io/r/base/print.html) method:

``` r

smkfit
#> A random effects NMA with a binomial likelihood (logit link).
#> Inference for Stan model: binomial_1par.
#> 4 chains, each with iter=2000; warmup=1000; thin=1; 
#> post-warmup draws per chain=1000, total post-warmup draws=4000.
#> 
#>                               mean se_mean   sd     2.5%      25%      50%      75%    97.5%
#> d[Group counselling]          1.09    0.01 0.43     0.30     0.80     1.09     1.37     1.98
#> d[Individual counselling]     0.84    0.01 0.23     0.38     0.69     0.83     0.99     1.32
#> d[Self-help]                  0.48    0.01 0.40    -0.27     0.22     0.48     0.74     1.29
#> lp__                      -5768.06    0.20 6.50 -5781.60 -5772.25 -5767.72 -5763.51 -5756.35
#> tau                           0.84    0.00 0.18     0.54     0.71     0.81     0.94     1.26
#>                           n_eff Rhat
#> d[Group counselling]       2144 1.00
#> d[Individual counselling]  1438 1.00
#> d[Self-help]               1761 1.00
#> lp__                       1047 1.01
#> tau                        1412 1.00
#> 
#> Samples were drawn using NUTS(diag_e) at Mon Dec  7 17:12:53 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
```

By default, summaries of the study-specific intercepts \mu_j and
study-specific relative effects \delta\_{jk} are hidden, but could be
examined by changing the `pars` argument:

``` r

# Not run
print(smkfit, pars = c("d", "tau", "mu", "delta"))
```

The prior and posterior distributions can be compared visually using the
[`plot_prior_posterior()`](https://dmphillippo.github.io/multinma/dev/reference/plot_prior_posterior.md)
function:

``` r

plot_prior_posterior(smkfit)
```

![](example_smoking_files/figure-html/smoking_pp_plot-1.png)

By default, this displays all model parameters given prior distributions
(in this case d_k, \mu_j, and \tau), but this may be changed using the
`prior` argument:

``` r

plot_prior_posterior(smkfit, prior = "het")
```

![](example_smoking_files/figure-html/smoking_pp_plot_tau-1.png)

Model fit can be checked using the
[`dic()`](https://dmphillippo.github.io/multinma/dev/reference/dic.md)
function

``` r

(dic_consistency <- dic(smkfit))
#> Residual deviance: 54.2 (on 50 data points)
#>                pD: 43.9
#>               DIC: 98.1
```

and the residual deviance contributions examined with the corresponding
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method

``` r

plot(dic_consistency)
```

![](example_smoking_files/figure-html/smoking_resdev_plot-1.png)

Overall model fit seems to be adequate, with almost all points showing
good fit (mean residual deviance contribution of 1). The only two points
with higher residual deviance (i.e. worse fit) correspond to the two
zero counts in the data:

``` r

smoking[smoking$r == 0, ]
#>    studyn trtn            trtc r  n
#> 13      6    1 No intervention 0 33
#> 31     15    1 No intervention 0 20
```

## Checking for inconsistency

> **Note:** The results of the inconsistency models here are slightly
> different to those of Dias et al. ([2010](#ref-Dias2010),
> [2011](#ref-TSD4)), although the overall conclusions are the same.
> This is due to the presence of multi-arm trials and a different
> ordering of treatments, meaning that inconsistency is parameterised
> differently within the multi-arm trials. The same results as Dias et
> al. are obtained if the network is instead set up with `trtn` as the
> treatment variable.

### Unrelated mean effects

We first fit an unrelated mean effects (UME) model ([Dias et al.
2011](#ref-TSD4)) to assess the consistency assumption. Again, we use
the function
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md),
but now with the argument `consistency = "ume"`.

``` r

smkfit_ume <- nma(smknet, 
                  consistency = "ume",
                  trt_effects = "random",
                  prior_intercept = normal(scale = 100),
                  prior_trt = normal(scale = 100),
                  prior_het = normal(scale = 5))
smkfit_ume
#> A random effects NMA with a binomial likelihood (logit link).
#> An inconsistency model ('ume') was fitted.
#> Inference for Stan model: binomial_1par.
#> 4 chains, each with iter=2000; warmup=1000; thin=1; 
#> post-warmup draws per chain=1000, total post-warmup draws=4000.
#> 
#>                                                     mean se_mean   sd     2.5%      25%
#> d[Group counselling vs. No intervention]            1.10    0.01 0.78    -0.39     0.59
#> d[Individual counselling vs. No intervention]       0.91    0.01 0.28     0.37     0.73
#> d[Self-help vs. No intervention]                    0.33    0.01 0.58    -0.81    -0.04
#> d[Individual counselling vs. Group counselling]    -0.30    0.01 0.62    -1.52    -0.69
#> d[Self-help vs. Group counselling]                 -0.61    0.01 0.71    -1.99    -1.07
#> d[Self-help vs. Individual counselling]             0.17    0.02 1.08    -1.92    -0.55
#> lp__                                            -5765.05    0.21 6.40 -5778.69 -5769.13
#> tau                                                 0.94    0.01 0.23     0.60     0.78
#>                                                      50%      75%    97.5% n_eff Rhat
#> d[Group counselling vs. No intervention]            1.08     1.57     2.70  2884    1
#> d[Individual counselling vs. No intervention]       0.90     1.08     1.49  1096    1
#> d[Self-help vs. No intervention]                    0.33     0.71     1.47  2314    1
#> d[Individual counselling vs. Group counselling]    -0.31     0.09     0.93  2011    1
#> d[Self-help vs. Group counselling]                 -0.61    -0.15     0.80  2533    1
#> d[Self-help vs. Individual counselling]             0.17     0.86     2.36  3355    1
#> lp__                                            -5764.73 -5760.52 -5753.53   894    1
#> tau                                                 0.91     1.07     1.49  1107    1
#> 
#> Samples were drawn using NUTS(diag_e) at Mon Dec  7 17:13:00 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
```

Comparing the model fit statistics

``` r

dic_consistency
#> Residual deviance: 54.2 (on 50 data points)
#>                pD: 43.9
#>               DIC: 98.1
(dic_ume <- dic(smkfit_ume))
#> Residual deviance: 53.6 (on 50 data points)
#>                pD: 45
#>               DIC: 98.6
```

We see that there is little to choose between the two models. However,
it is also important to examine the individual contributions to model
fit of each data point under the two models (a so-called “dev-dev”
plot). Passing two `nma_dic` objects produced by the
[`dic()`](https://dmphillippo.github.io/multinma/dev/reference/dic.md)
function to the [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
method produces this dev-dev plot:

``` r

plot(dic_consistency, dic_ume, point_alpha = 0.5, interval_alpha = 0.2)
```

![](example_smoking_files/figure-html/smoking_devdev_plot-1.png)

All points lie roughly on the line of equality, so there is no evidence
for inconsistency here.

### Node-splitting

Another method for assessing inconsistency is node-splitting ([Dias et
al. 2011](#ref-TSD4), [2010](#ref-Dias2010)). Whereas the UME model
assesses inconsistency globally, node-splitting assesses inconsistency
locally for each potentially inconsistent comparison (those with both
direct and indirect evidence) in turn.

Node-splitting can be performed using the
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md)
function with the argument `consistency = "nodesplit"`. By default, all
possible comparisons will be split (as determined by the
[`get_nodesplits()`](https://dmphillippo.github.io/multinma/dev/reference/get_nodesplits.md)
function). Alternatively, a specific comparison or comparisons to split
can be provided to the `nodesplit` argument.

``` r

smk_nodesplit <- nma(smknet, 
                     consistency = "nodesplit",
                     trt_effects = "random",
                     prior_intercept = normal(scale = 100),
                     prior_trt = normal(scale = 100),
                     prior_het = normal(scale = 5))
#> Fitting model 1 of 7, node-split: Group counselling vs. No intervention
#> Fitting model 2 of 7, node-split: Individual counselling vs. No intervention
#> Fitting model 3 of 7, node-split: Self-help vs. No intervention
#> Fitting model 4 of 7, node-split: Individual counselling vs. Group counselling
#> Fitting model 5 of 7, node-split: Self-help vs. Group counselling
#> Fitting model 6 of 7, node-split: Self-help vs. Individual counselling
#> Fitting model 7 of 7, consistency model
```

The [`summary()`](https://rdrr.io/r/base/summary.html) method summarises
the node-splitting results, displaying the direct and indirect estimates
d\_\mathrm{dir} and d\_\mathrm{ind} from each node-split model, the
network estimate d\_\mathrm{net} from the consistency model, the
inconsistency factor \omega = d\_\mathrm{dir} - d\_\mathrm{ind}, and a
Bayesian p-value for inconsistency on each comparison. Since random
effects models are fitted, the heterogeneity standard deviation \tau
under each node-split model and under the consistency model is also
displayed. The DIC model fit statistics are also provided.

``` r

summary(smk_nodesplit)
#> Node-splitting models fitted for 6 comparisons.
#> 
#> ------------------------------ Node-split Group counselling vs. No intervention ---- 
#> 
#>                  mean   sd  2.5%   25%   50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net            1.10 0.44  0.26  0.82  1.09 1.38  2.02     1899     2026    1
#> d_dir            1.06 0.73 -0.37  0.56  1.03 1.52  2.59     3440     2956    1
#> d_ind            1.16 0.54  0.08  0.80  1.16 1.51  2.25     2156     2492    1
#> omega           -0.10 0.89 -1.79 -0.69 -0.12 0.49  1.64     2651     2747    1
#> tau              0.86 0.19  0.55  0.72  0.84 0.97  1.31     1369     2332    1
#> tau_consistency  0.83 0.19  0.54  0.70  0.81 0.94  1.26     1187     1886    1
#> 
#> Residual deviance: 54.2 (on 50 data points)
#>                pD: 44.1
#>               DIC: 98.4
#> 
#> Bayesian p-value: 0.89
#> 
#> ------------------------- Node-split Individual counselling vs. No intervention ---- 
#> 
#>                 mean   sd  2.5%   25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net           0.84 0.24  0.39  0.68 0.83 0.99  1.33     1259     2053    1
#> d_dir           0.89 0.26  0.40  0.72 0.88 1.05  1.42     1581     1975    1
#> d_ind           0.59 0.68 -0.76  0.15 0.58 1.00  1.99     1213     1680    1
#> omega           0.30 0.71 -1.09 -0.15 0.29 0.74  1.74     1328     1738    1
#> tau             0.87 0.21  0.55  0.73 0.85 0.99  1.39     1066     1482    1
#> tau_consistency 0.83 0.19  0.54  0.70 0.81 0.94  1.26     1187     1886    1
#> 
#> Residual deviance: 53.8 (on 50 data points)
#>                pD: 44.1
#>               DIC: 97.9
#> 
#> Bayesian p-value: 0.66
#> 
#> -------------------------------------- Node-split Self-help vs. No intervention ---- 
#> 
#>                  mean   sd  2.5%   25%   50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net            0.49 0.41 -0.29  0.22  0.48 0.74  1.31     1910     1995 1.00
#> d_dir            0.33 0.55 -0.75 -0.03  0.33 0.69  1.39     3064     2431 1.00
#> d_ind            0.73 0.63 -0.49  0.31  0.72 1.15  1.98     1900     2306 1.00
#> omega           -0.40 0.84 -2.06 -0.96 -0.38 0.16  1.20     2037     1938 1.00
#> tau              0.88 0.20  0.56  0.74  0.84 0.98  1.35     1080     1920 1.01
#> tau_consistency  0.83 0.19  0.54  0.70  0.81 0.94  1.26     1187     1886 1.00
#> 
#> Residual deviance: 53.8 (on 50 data points)
#>                pD: 44.2
#>               DIC: 98
#> 
#> Bayesian p-value: 0.63
#> 
#> ----------------------- Node-split Individual counselling vs. Group counselling ---- 
#> 
#>                  mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net           -0.26 0.42 -1.12 -0.53 -0.25  0.01  0.53     2594     2326    1
#> d_dir           -0.11 0.49 -1.10 -0.42 -0.11  0.20  0.86     3250     3017    1
#> d_ind           -0.53 0.60 -1.73 -0.91 -0.52 -0.14  0.65     1576     1972    1
#> omega            0.42 0.67 -0.91  0.00  0.40  0.82  1.79     1680     2089    1
#> tau              0.86 0.20  0.55  0.72  0.84  0.97  1.31     1116     2011    1
#> tau_consistency  0.83 0.19  0.54  0.70  0.81  0.94  1.26     1187     1886    1
#> 
#> Residual deviance: 54.1 (on 50 data points)
#>                pD: 44.5
#>               DIC: 98.6
#> 
#> Bayesian p-value: 0.5
#> 
#> ------------------------------------ Node-split Self-help vs. Group counselling ---- 
#> 
#>                  mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net           -0.61 0.48 -1.63 -0.91 -0.61 -0.32  0.35     2721     2643    1
#> d_dir           -0.61 0.66 -1.91 -1.05 -0.62 -0.17  0.66     3295     3012    1
#> d_ind           -0.63 0.67 -2.00 -1.05 -0.62 -0.21  0.65     1589     2195    1
#> omega            0.02 0.88 -1.67 -0.56  0.00  0.58  1.81     1657     2050    1
#> tau              0.87 0.20  0.56  0.73  0.84  0.98  1.34     1055     1878    1
#> tau_consistency  0.83 0.19  0.54  0.70  0.81  0.94  1.26     1187     1886    1
#> 
#> Residual deviance: 53.9 (on 50 data points)
#>                pD: 44.2
#>               DIC: 98.1
#> 
#> Bayesian p-value: 1
#> 
#> ------------------------------- Node-split Self-help vs. Individual counselling ---- 
#> 
#>                  mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net           -0.35 0.42 -1.19 -0.62 -0.35 -0.08  0.47     2098     2133    1
#> d_dir            0.08 0.63 -1.16 -0.33  0.06  0.49  1.35     3461     3032    1
#> d_ind           -0.60 0.51 -1.61 -0.93 -0.60 -0.28  0.40     1882     2526    1
#> omega            0.68 0.79 -0.84  0.15  0.67  1.18  2.24     2418     2300    1
#> tau              0.84 0.19  0.54  0.71  0.82  0.95  1.27     1214     2020    1
#> tau_consistency  0.83 0.19  0.54  0.70  0.81  0.94  1.26     1187     1886    1
#> 
#> Residual deviance: 54.1 (on 50 data points)
#>                pD: 44.2
#>               DIC: 98.3
#> 
#> Bayesian p-value: 0.39
```

The DIC of each inconsistency model is unchanged from the consistency
model, no node-splits result in reduced heterogeneity standard deviation
\tau compared to the consistency model, and the Bayesian p-values are
all large. There is no evidence of inconsistency.

We can visually compare the posterior distributions of the direct,
indirect, and network estimates using the
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method. These
are all in agreement; the posterior densities of the direct and indirect
estimates overlap. Notice that there is not much indirect information
for the Individual counselling vs. No intervention comparison, so the
network (consistency) estimate is very similar to the direct estimate
for this comparison.

``` r

plot(smk_nodesplit) +
  ggplot2::theme(legend.position = "bottom", legend.direction = "horizontal")
```

![](example_smoking_files/figure-html/smk_nodesplit-1.png)

## Further results

Pairwise relative effects, for all pairwise contrasts with
`all_contrasts = TRUE`.

``` r

(smk_releff <- relative_effects(smkfit, all_contrasts = TRUE))
#>                                                  mean   sd  2.5%   25%   50%   75% 97.5%
#> d[Group counselling vs. No intervention]         1.09 0.43  0.30  0.80  1.09  1.37  1.98
#> d[Individual counselling vs. No intervention]    0.84 0.23  0.38  0.69  0.83  0.99  1.32
#> d[Self-help vs. No intervention]                 0.48 0.40 -0.27  0.22  0.48  0.74  1.29
#> d[Individual counselling vs. Group counselling] -0.26 0.41 -1.07 -0.52 -0.25  0.02  0.54
#> d[Self-help vs. Group counselling]              -0.61 0.48 -1.59 -0.92 -0.60 -0.30  0.32
#> d[Self-help vs. Individual counselling]         -0.35 0.41 -1.16 -0.63 -0.34 -0.09  0.47
#>                                                 Bulk_ESS Tail_ESS Rhat
#> d[Group counselling vs. No intervention]            2177     2460    1
#> d[Individual counselling vs. No intervention]       1443     1859    1
#> d[Self-help vs. No intervention]                    1779     2406    1
#> d[Individual counselling vs. Group counselling]     2546     2692    1
#> d[Self-help vs. Group counselling]                  2773     2956    1
#> d[Self-help vs. Individual counselling]             1988     2592    1
plot(smk_releff, ref_line = 0)
```

![](example_smoking_files/figure-html/smoking_releff-1.png)

Treatment rankings, rank probabilities, and cumulative rank
probabilities. We set `lower_better = FALSE` since a higher log odds of
cessation is better (the outcome is positive).

``` r

(smk_ranks <- posterior_ranks(smkfit, lower_better = FALSE))
#>                              mean   sd 2.5% 25% 50% 75% 97.5% Bulk_ESS Tail_ESS Rhat
#> rank[No intervention]        3.89 0.31    3   4   4   4     4     2654       NA    1
#> rank[Group counselling]      1.37 0.61    1   1   1   2     3     3052     3063    1
#> rank[Individual counselling] 1.92 0.63    1   2   2   2     3     2327     2879    1
#> rank[Self-help]              2.82 0.68    1   3   3   3     4     2351       NA    1
plot(smk_ranks)
```

![](example_smoking_files/figure-html/smoking_ranks-1.png)

``` r

(smk_rankprobs <- posterior_rank_probs(smkfit, lower_better = FALSE))
#>                           p_rank[1] p_rank[2] p_rank[3] p_rank[4]
#> d[No intervention]             0.00      0.00      0.10       0.9
#> d[Group counselling]           0.70      0.23      0.06       0.0
#> d[Individual counselling]      0.24      0.60      0.16       0.0
#> d[Self-help]                   0.06      0.17      0.67       0.1
plot(smk_rankprobs)
```

![](example_smoking_files/figure-html/smoking_rankprobs-1.png)

``` r

(smk_cumrankprobs <- posterior_rank_probs(smkfit, lower_better = FALSE, cumulative = TRUE))
#>                           p_rank[1] p_rank[2] p_rank[3] p_rank[4]
#> d[No intervention]             0.00      0.00       0.1         1
#> d[Group counselling]           0.70      0.94       1.0         1
#> d[Individual counselling]      0.24      0.84       1.0         1
#> d[Self-help]                   0.06      0.23       0.9         1
plot(smk_cumrankprobs)
```

![](example_smoking_files/figure-html/smoking_cumrankprobs-1.png)

## References

Dias, S., N. J. Welton, D. M. Caldwell, and A. E. Ades. 2010. “Checking
Consistency in Mixed Treatment Comparison Meta-Analysis.” *Statistics in
Medicine* 29 (7-8): 932–44. <https://doi.org/10.1002/sim.3767>.

Dias, S., N. J. Welton, A. J. Sutton, D. M. Caldwell, G. Lu, and A. E.
Ades. 2011. *NICE DSU Technical Support Document 4: Inconsistency in
Networks of Evidence Based on Randomised Controlled Trials*. National
Institute for Health and Care Excellence.
<https://sheffield.ac.uk/nice-dsu>.

Hasselblad, V. 1998. “Meta-Analysis of Multitreatment Studies.” *Medical
Decision Making* 18 (1): 37–43.
<https://doi.org/10.1177/0272989x9801800110>.
