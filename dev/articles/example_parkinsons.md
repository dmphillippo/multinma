# Example: Parkinson's disease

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

This vignette describes the analysis of data on the mean off-time
reduction in patients given dopamine agonists as adjunct therapy in
Parkinson’s disease, in a network of 7 trials of 4 active drugs plus
placebo ([Dias et al. 2011](#ref-TSD2)). The data are available in this
package as `parkinsons`:

``` r

head(parkinsons)
#>   studyn trtn     y    se   n  diff se_diff
#> 1      1    1 -1.22 0.504  54    NA   0.504
#> 2      1    3 -1.53 0.439  95 -0.31   0.668
#> 3      2    1 -0.70 0.282 172    NA   0.282
#> 4      2    2 -2.40 0.258 173 -1.70   0.382
#> 5      3    1 -0.30 0.505  76    NA   0.505
#> 6      3    2 -2.60 0.510  71 -2.30   0.718
```

We consider analysing these data in three separate ways:

1.  Using arm-based data (means `y` and corresponding standard errors
    `se`);
2.  Using contrast-based data (mean differences `diff` and corresponding
    standard errors `se_diff`);
3.  A combination of the two, where some studies contribute arm-based
    data, and other contribute contrast-based data.

> **Note:** In this case, with Normal likelihoods for both arms and
> contrasts, we will see that the three analyses give identical results.
> In general, unless the arm-based likelihood is Normal, results from a
> model using a contrast-based likelihood will not exactly match those
> from a model using an arm-based likelihood, since the contrast-based
> Normal likelihood is only an approximation. Similarity of results
> depends on the suitability of the Normal approximation, which may not
> always be appropriate - e.g. with a small number of events or small
> sample size for a binary outcome. The use of an arm-based likelihood
> (sometimes called an “exact” likelihood) is therefore preferable where
> possible in general.

## Analysis of arm-based data

We begin with an analysis of the arm-based data - means and standard
errors.

### Setting up the network

We have arm-level continuous data giving the mean off-time reduction
(`y`) and standard error (`se`) in each arm. We use the function
[`set_agd_arm()`](https://dmphillippo.github.io/multinma/dev/reference/set_agd_arm.md)
to set up the network.

``` r

arm_net <- set_agd_arm(parkinsons, 
                      study = studyn,
                      trt = trtn,
                      y = y, 
                      se = se,
                      sample_size = n)
arm_net
#> A network with 7 AgD studies (arm-based).
#> 
#> ------------------------------------------------------- AgD studies (arm-based) ---- 
#>  Study Treatment arms
#>  1     2: 1 | 3      
#>  2     2: 1 | 2      
#>  3     3: 4 | 1 | 2  
#>  4     2: 4 | 3      
#>  5     2: 4 | 3      
#>  6     2: 4 | 5      
#>  7     2: 4 | 5      
#> 
#>  Outcome type: continuous
#> ------------------------------------------------------------------------------------
#> Total number of treatments: 5
#> Total number of studies: 7
#> Reference treatment is: 4
#> Network is connected
```

We let treatment 4 be set by default as the network reference treatment,
since this results in considerably improved sampling efficiency over
choosing treatment 1 as the network reference. The `sample_size`
argument is optional, but enables the nodes to be weighted by sample
size in the network plot.

Plot the network structure.

``` r

plot(arm_net, weight_edges = TRUE, weight_nodes = TRUE)
```

![](example_parkinsons_files/figure-html/parkinsons_arm_network_plot-1.png)

### Meta-analysis models

We fit both fixed effect (FE) and random effects (RE) models.

#### Fixed effect meta-analysis

First, we fit a fixed effect model using the
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md)
function with `trt_effects = "fixed"`. We use \mathrm{N}(0, 100^2) prior
distributions for the treatment effects d_k and study-specific
intercepts \mu_j. We can examine the range of parameter values implied
by these prior distributions with the
[`summary()`](https://rdrr.io/r/base/summary.html) method:

``` r

summary(normal(scale = 100))
#> A Normal prior distribution: location = 0, scale = 100.
#> 50% of the prior density lies between -67.45 and 67.45.
#> 95% of the prior density lies between -196 and 196.
```

The model is fitted using the
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md)
function.

``` r

arm_fit_FE <- nma(arm_net, 
                  trt_effects = "fixed",
                  prior_intercept = normal(scale = 100),
                  prior_trt = normal(scale = 10))
#> Note: Setting "4" as the network reference treatment.
```

Basic parameter summaries are given by the
[`print()`](https://rdrr.io/r/base/print.html) method:

``` r

arm_fit_FE
#> A fixed effects NMA with a normal likelihood (identity link).
#> Inference for Stan model: normal.
#> 4 chains, each with iter=2000; warmup=1000; thin=1; 
#> post-warmup draws per chain=1000, total post-warmup draws=4000.
#> 
#>       mean se_mean   sd   2.5%   25%   50%   75% 97.5% n_eff Rhat
#> d[1]  0.50    0.01 0.47  -0.43  0.19  0.49  0.82  1.45  1579    1
#> d[2] -1.32    0.01 0.52  -2.33 -1.66 -1.30 -0.97 -0.31  1700    1
#> d[3]  0.04    0.01 0.33  -0.62 -0.17  0.04  0.26  0.67  2201    1
#> d[5] -0.30    0.00 0.21  -0.72 -0.44 -0.30 -0.15  0.11  3120    1
#> lp__ -6.70    0.05 2.31 -12.09 -8.01 -6.44 -5.03 -3.09  1931    1
#> 
#> Samples were drawn using NUTS(diag_e) at Fri Dec 18 16:04:18 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
```

By default, summaries of the study-specific intercepts \mu_j are hidden,
but could be examined by changing the `pars` argument:

``` r

# Not run
print(arm_fit_FE, pars = c("d", "mu"))
```

The prior and posterior distributions can be compared visually using the
[`plot_prior_posterior()`](https://dmphillippo.github.io/multinma/dev/reference/plot_prior_posterior.md)
function:

``` r

plot_prior_posterior(arm_fit_FE)
```

![](example_parkinsons_files/figure-html/arm_FE_pp_plot-1.png)

#### Random effects meta-analysis

We now fit a random effects model using the
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md)
function with `trt_effects = "random"`. Again, we use \mathrm{N}(0,
100^2) prior distributions for the treatment effects d_k and
study-specific intercepts \mu_j, and we additionally use a
\textrm{half-N}(5^2) prior for the heterogeneity standard deviation
\tau. We can examine the range of parameter values implied by these
prior distributions with the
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

Fitting the RE model

``` r

arm_fit_RE <- nma(arm_net, 
                  seed = 379394727,
                  trt_effects = "random",
                  prior_intercept = normal(scale = 100),
                  prior_trt = normal(scale = 100),
                  prior_het = half_normal(scale = 5),
                  adapt_delta = 0.99)
#> Note: Setting "4" as the network reference treatment.
#> Warning: There were 3 divergent transitions after warmup. See
#> https://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
#> to find out why this is a problem and how to eliminate them.
#> Warning: Examine the pairs() plot to diagnose sampling problems
```

We do see a small number of divergent transition errors, which cannot
simply be removed by increasing the value of the `adapt_delta` argument
(by default set to `0.95` for RE models). To diagnose, we use the
[`pairs()`](https://rdrr.io/r/graphics/pairs.html) method to investigate
where in the posterior distribution these divergences are happening
(indicated by red crosses):

``` r

pairs(arm_fit_RE, pars = c("mu[4]", "d[3]", "delta[4: 3]", "tau"))
```

![](example_parkinsons_files/figure-html/plot_arm_RE_pairs-1.png)

The divergent transitions occur in the upper tail of the heterogeneity
standard deviation. In this case, with only a small number of studies,
there is not very much information to estimate the heterogeneity
standard deviation and the prior distribution may be too heavy-tailed.
We could consider a more informative prior distribution for the
heterogeneity variance to aid estimation.

Basic parameter summaries are given by the
[`print()`](https://rdrr.io/r/base/print.html) method:

``` r

arm_fit_RE
#> A random effects NMA with a normal likelihood (identity link).
#> Inference for Stan model: normal.
#> 4 chains, each with iter=2000; warmup=1000; thin=1; 
#> post-warmup draws per chain=1000, total post-warmup draws=4000.
#> 
#>        mean se_mean   sd   2.5%    25%    50%    75% 97.5% n_eff Rhat
#> d[1]   0.50    0.02 0.65  -0.74   0.14   0.51   0.88  1.68  1694 1.00
#> d[2]  -1.35    0.02 0.72  -2.76  -1.76  -1.32  -0.91 -0.05  2005 1.00
#> d[3]   0.01    0.01 0.48  -0.95  -0.25   0.03   0.30  0.88  2220 1.00
#> d[5]  -0.29    0.01 0.42  -1.09  -0.50  -0.30  -0.09  0.59  2510 1.00
#> lp__ -12.89    0.10 3.55 -20.57 -15.17 -12.71 -10.43 -6.55  1296 1.00
#> tau    0.38    0.02 0.40   0.01   0.12   0.27   0.51  1.49   695 1.01
#> 
#> Samples were drawn using NUTS(diag_e) at Fri Dec 18 16:04:25 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
```

By default, summaries of the study-specific intercepts \mu_j and
study-specific relative effects \delta\_{jk} are hidden, but could be
examined by changing the `pars` argument:

``` r

# Not run
print(arm_fit_RE, pars = c("d", "mu", "delta"))
```

The prior and posterior distributions can be compared visually using the
[`plot_prior_posterior()`](https://dmphillippo.github.io/multinma/dev/reference/plot_prior_posterior.md)
function:

``` r

plot_prior_posterior(arm_fit_RE)
```

![](example_parkinsons_files/figure-html/arm_RE_pp_plot-1.png)

#### Model comparison

Model fit can be checked using the
[`dic()`](https://dmphillippo.github.io/multinma/dev/reference/dic.md)
function:

``` r

(arm_dic_FE <- dic(arm_fit_FE))
#> Residual deviance: 13.4 (on 15 data points)
#>                pD: 11.1
#>               DIC: 24.5
```

``` r

(arm_dic_RE <- dic(arm_fit_RE))
#> Residual deviance: 13.6 (on 15 data points)
#>                pD: 12.4
#>               DIC: 25.9
```

Both models fit the data well, having posterior mean residual deviance
close to the number of data points. The DIC is similar between models,
so we choose the FE model based on parsimony.

We can also examine the residual deviance contributions with the
corresponding [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
method.

``` r

plot(arm_dic_FE)
```

![](example_parkinsons_files/figure-html/arm_FE_resdev_plot-1.png)

``` r

plot(arm_dic_RE)
```

![](example_parkinsons_files/figure-html/arm_RE_resdev_plot-1.png)

### Further results

For comparison with Dias et al. ([2011](#ref-TSD2)), we can produce
relative effects against placebo using the
[`relative_effects()`](https://dmphillippo.github.io/multinma/dev/reference/relative_effects.md)
function with `trt_ref = 1`:

``` r

(arm_releff_FE <- relative_effects(arm_fit_FE, trt_ref = 1))
#>       mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[4] -0.50 0.47 -1.45 -0.82 -0.49 -0.19  0.43     1593     2377    1
#> d[2] -1.82 0.33 -2.46 -2.04 -1.82 -1.59 -1.17     6586     3159    1
#> d[3] -0.46 0.48 -1.39 -0.79 -0.46 -0.13  0.46     2577     2863    1
#> d[5] -0.80 0.52 -1.82 -1.14 -0.80 -0.46  0.24     1607     2329    1
plot(arm_releff_FE, ref_line = 0)
```

![](example_parkinsons_files/figure-html/arm_releff_FE-1.png)

``` r

(arm_releff_RE <- relative_effects(arm_fit_RE, trt_ref = 1))
#>       mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[4] -0.50 0.65 -1.68 -0.88 -0.51 -0.14  0.74     2189     1930    1
#> d[2] -1.85 0.54 -2.88 -2.14 -1.85 -1.56 -0.80     3556     2584    1
#> d[3] -0.49 0.66 -1.76 -0.87 -0.49 -0.11  0.71     3037     2100    1
#> d[5] -0.79 0.79 -2.17 -1.23 -0.81 -0.39  0.78     2437     1860    1
plot(arm_releff_RE, ref_line = 0)
```

![](example_parkinsons_files/figure-html/arm_releff_RE-1.png)

Following Dias et al. ([2011](#ref-TSD2)), we produce absolute
predictions of the mean off-time reduction on each treatment assuming a
Normal distribution for the outcomes on treatment 1 (placebo) with mean
-0.73 and precision 21. We use the
[`predict()`](https://rdrr.io/r/stats/predict.html) method, where the
`baseline` argument takes a
[`distr()`](https://dmphillippo.github.io/multinma/dev/reference/distr.md)
distribution object with which we specify the corresponding Normal
distribution, and we specify `baseline_trt = 1` to indicate that the
baseline distribution corresponds to treatment 1. (Strictly speaking,
`type = "response"` is unnecessary here, since the identity link
function was used.)

``` r

arm_pred_FE <- predict(arm_fit_FE, 
                       baseline = distr(qnorm, mean = -0.73, sd = 21^-0.5),
                       type = "response",
                       baseline_trt = 1)
arm_pred_FE
#>          mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[4] -1.23 0.52 -2.26 -1.57 -1.22 -0.89 -0.22     1721     2719    1
#> pred[1] -0.73 0.22 -1.16 -0.88 -0.73 -0.58 -0.29     3910     3936    1
#> pred[2] -2.55 0.40 -3.33 -2.82 -2.54 -2.28 -1.77     5222     3866    1
#> pred[3] -1.19 0.53 -2.23 -1.54 -1.18 -0.83 -0.17     2673     2944    1
#> pred[5] -1.53 0.57 -2.62 -1.89 -1.53 -1.16 -0.41     1707     2382    1
plot(arm_pred_FE)
```

![](example_parkinsons_files/figure-html/arm_pred_FE-1.png)

``` r

arm_pred_RE <- predict(arm_fit_RE, 
                       baseline = distr(qnorm, mean = -0.73, sd = 21^-0.5),
                       type = "response",
                       baseline_trt = 1)
arm_pred_RE
#>          mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[4] -1.23 0.69 -2.51 -1.64 -1.25 -0.84  0.12     2327     1624    1
#> pred[1] -0.73 0.22 -1.16 -0.87 -0.73 -0.58 -0.30     3976     3867    1
#> pred[2] -2.58 0.59 -3.71 -2.91 -2.57 -2.25 -1.47     3861     2429    1
#> pred[3] -1.22 0.70 -2.55 -1.63 -1.22 -0.79  0.07     3136     2347    1
#> pred[5] -1.52 0.82 -2.96 -1.99 -1.55 -1.09  0.11     2494     1883    1
plot(arm_pred_RE)
```

![](example_parkinsons_files/figure-html/arm_pred_RE-1.png)

If the `baseline` argument is omitted, predictions of mean off-time
reduction will be produced for every study in the network based on their
estimated baseline response \mu_j:

``` r

arm_pred_FE_studies <- predict(arm_fit_FE, type = "response")
arm_pred_FE_studies
#> ---------------------------------------------------------------------- Study: 1 ---- 
#> 
#>             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[1: 4] -1.64 0.47 -2.56 -1.95 -1.64 -1.33 -0.71     2057     2872    1
#> pred[1: 1] -1.13 0.43 -1.99 -1.42 -1.14 -0.85 -0.30     3888     3166    1
#> pred[1: 2] -2.95 0.52 -3.98 -3.30 -2.95 -2.61 -1.93     3628     3086    1
#> pred[1: 3] -1.59 0.41 -2.38 -1.87 -1.59 -1.32 -0.78     4070     3296    1
#> pred[1: 5] -1.93 0.51 -2.94 -2.28 -1.94 -1.59 -0.91     1984     2474    1
#> 
#> ---------------------------------------------------------------------- Study: 2 ---- 
#> 
#>             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[2: 4] -1.14 0.51 -2.14 -1.48 -1.14 -0.79 -0.16     1607     2131    1
#> pred[2: 1] -0.64 0.26 -1.13 -0.81 -0.64 -0.47 -0.14     5117     3971    1
#> pred[2: 2] -2.45 0.24 -2.91 -2.62 -2.45 -2.29 -2.00     4717     3323    1
#> pred[2: 3] -1.10 0.52 -2.12 -1.45 -1.10 -0.75 -0.10     2417     2956    1
#> pred[2: 5] -1.44 0.55 -2.53 -1.82 -1.45 -1.07 -0.33     1602     2450    1
#> 
#> ---------------------------------------------------------------------- Study: 3 ---- 
#> 
#>             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[3: 4] -1.10 0.41 -1.90 -1.37 -1.10 -0.82 -0.30     2053     2557    1
#> pred[3: 1] -0.60 0.36 -1.32 -0.84 -0.60 -0.36  0.09     4610     3430    1
#> pred[3: 2] -2.42 0.38 -3.15 -2.68 -2.41 -2.16 -1.66     4380     2985    1
#> pred[3: 3] -1.06 0.46 -1.99 -1.36 -1.06 -0.76 -0.16     3052     2985    1
#> pred[3: 5] -1.40 0.47 -2.30 -1.72 -1.40 -1.09 -0.46     2033     2720    1
#> 
#> ---------------------------------------------------------------------- Study: 4 ---- 
#> 
#>             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[4: 4] -0.39 0.30 -0.97 -0.59 -0.39 -0.19  0.19     2651     2663    1
#> pred[4: 1]  0.11 0.50 -0.85 -0.22  0.11  0.45  1.09     2432     2793    1
#> pred[4: 2] -1.71 0.55 -2.78 -2.08 -1.71 -1.32 -0.67     2459     2915    1
#> pred[4: 3] -0.35 0.25 -0.83 -0.51 -0.35 -0.18  0.13     5161     3397    1
#> pred[4: 5] -0.69 0.36 -1.40 -0.93 -0.69 -0.44  0.02     2639     2917    1
#> 
#> ---------------------------------------------------------------------- Study: 5 ---- 
#> 
#>             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[5: 4] -0.56 0.33 -1.23 -0.78 -0.54 -0.33  0.08     2828     3004    1
#> pred[5: 1] -0.06 0.52 -1.08 -0.41 -0.07  0.29  0.97     2499     2895    1
#> pred[5: 2] -1.87 0.57 -2.98 -2.27 -1.87 -1.48 -0.77     2583     3146    1
#> pred[5: 3] -0.52 0.29 -1.09 -0.71 -0.52 -0.32  0.05     5495     3375    1
#> pred[5: 5] -0.86 0.39 -1.64 -1.12 -0.85 -0.59 -0.07     2737     2510    1
#> 
#> ---------------------------------------------------------------------- Study: 6 ---- 
#> 
#>             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[6: 4] -2.21 0.18 -2.54 -2.33 -2.20 -2.09 -1.85     3238     2805    1
#> pred[6: 1] -1.70 0.51 -2.70 -2.03 -1.71 -1.36 -0.68     1607     2563    1
#> pred[6: 2] -3.52 0.55 -4.59 -3.89 -3.52 -3.15 -2.43     1724     2234    1
#> pred[6: 3] -2.16 0.37 -2.88 -2.41 -2.17 -1.91 -1.46     2219     2432    1
#> pred[6: 5] -2.50 0.17 -2.85 -2.62 -2.50 -2.38 -2.16     5386     2950    1
#> 
#> ---------------------------------------------------------------------- Study: 7 ---- 
#> 
#>             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[7: 4] -1.80 0.18 -2.15 -1.92 -1.79 -1.68 -1.44     3203     2790    1
#> pred[7: 1] -1.29 0.51 -2.31 -1.63 -1.29 -0.96 -0.30     1641     2202    1
#> pred[7: 2] -3.11 0.55 -4.21 -3.48 -3.10 -2.74 -2.04     1781     2129    1
#> pred[7: 3] -1.76 0.37 -2.50 -2.00 -1.75 -1.50 -1.04     2283     2780    1
#> pred[7: 5] -2.09 0.21 -2.50 -2.23 -2.10 -1.95 -1.69     4384     3232    1
plot(arm_pred_FE_studies)
```

![](example_parkinsons_files/figure-html/arm_pred_RE_all-1.png)

We can also produce treatment rankings, rank probabilities, and
cumulative rank probabilities.

``` r

(arm_ranks <- posterior_ranks(arm_fit_FE))
#>         mean   sd 2.5% 25% 50% 75% 97.5% Bulk_ESS Tail_ESS Rhat
#> rank[4] 3.50 0.71    2   3   3   4     5     2198       NA    1
#> rank[1] 4.62 0.79    2   5   5   5     5     2340       NA    1
#> rank[2] 1.05 0.27    1   1   1   1     2     2361     2384    1
#> rank[3] 3.53 0.92    2   3   4   4     5     2907       NA    1
#> rank[5] 2.30 0.69    1   2   2   2     4     2156     2462    1
plot(arm_ranks)
```

![](example_parkinsons_files/figure-html/parkinsons_arm_ranks-1.png)

``` r

(arm_rankprobs <- posterior_rank_probs(arm_fit_FE))
#>      p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5]
#> d[4]      0.00      0.04      0.50      0.37      0.09
#> d[1]      0.00      0.04      0.06      0.12      0.77
#> d[2]      0.96      0.03      0.00      0.00      0.00
#> d[3]      0.00      0.17      0.25      0.45      0.13
#> d[5]      0.04      0.72      0.18      0.06      0.02
plot(arm_rankprobs)
```

![](example_parkinsons_files/figure-html/parkinson_arm_rankprobs-1.png)

``` r

(arm_cumrankprobs <- posterior_rank_probs(arm_fit_FE, cumulative = TRUE))
#>      p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5]
#> d[4]      0.00      0.04      0.54      0.91         1
#> d[1]      0.00      0.04      0.11      0.23         1
#> d[2]      0.96      0.99      1.00      1.00         1
#> d[3]      0.00      0.17      0.42      0.87         1
#> d[5]      0.04      0.75      0.93      0.98         1
plot(arm_cumrankprobs)
```

![](example_parkinsons_files/figure-html/parkinsons_cumrankprobs-1.png)

## Analysis of contrast-based data

We now perform an analysis using the contrast-based data (mean
differences and standard errors).

### Setting up the network

With contrast-level data giving the mean difference in off-time
reduction (`diff`) and standard error (`se_diff`), we use the function
[`set_agd_contrast()`](https://dmphillippo.github.io/multinma/dev/reference/set_agd_contrast.md)
to set up the network.

``` r

contr_net <- set_agd_contrast(parkinsons, 
                              study = studyn,
                              trt = trtn,
                              y = diff, 
                              se = se_diff,
                              sample_size = n)
contr_net
#> A network with 7 AgD studies (contrast-based).
#> 
#> -------------------------------------------------- AgD studies (contrast-based) ---- 
#>  Study Treatment arms
#>  1     2: 1 | 3      
#>  2     2: 1 | 2      
#>  3     3: 4 | 1 | 2  
#>  4     2: 4 | 3      
#>  5     2: 4 | 3      
#>  6     2: 4 | 5      
#>  7     2: 4 | 5      
#> 
#>  Outcome type: continuous
#> ------------------------------------------------------------------------------------
#> Total number of treatments: 5
#> Total number of studies: 7
#> Reference treatment is: 4
#> Network is connected
```

The `sample_size` argument is optional, but enables the nodes to be
weighted by sample size in the network plot.

Plot the network structure.

``` r

plot(contr_net, weight_edges = TRUE, weight_nodes = TRUE)
```

![](example_parkinsons_files/figure-html/parkinsons_contr_network_plot-1.png)

### Meta-analysis models

We fit both fixed effect (FE) and random effects (RE) models.

#### Fixed effect meta-analysis

First, we fit a fixed effect model using the
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md)
function with `trt_effects = "fixed"`. We use \mathrm{N}(0, 100^2) prior
distributions for the treatment effects d_k. We can examine the range of
parameter values implied by these prior distributions with the
[`summary()`](https://rdrr.io/r/base/summary.html) method:

``` r

summary(normal(scale = 100))
#> A Normal prior distribution: location = 0, scale = 100.
#> 50% of the prior density lies between -67.45 and 67.45.
#> 95% of the prior density lies between -196 and 196.
```

The model is fitted using the
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md)
function.

``` r

contr_fit_FE <- nma(contr_net, 
                    trt_effects = "fixed",
                    prior_trt = normal(scale = 100))
#> Note: Setting "4" as the network reference treatment.
```

Basic parameter summaries are given by the
[`print()`](https://rdrr.io/r/base/print.html) method:

``` r

contr_fit_FE
#> A fixed effects NMA with a normal likelihood (identity link).
#> Inference for Stan model: normal.
#> 4 chains, each with iter=2000; warmup=1000; thin=1; 
#> post-warmup draws per chain=1000, total post-warmup draws=4000.
#> 
#>       mean se_mean   sd  2.5%   25%   50%   75% 97.5% n_eff Rhat
#> d[1]  0.53    0.01 0.48 -0.40  0.20  0.53  0.86  1.44  2010    1
#> d[2] -1.28    0.01 0.52 -2.31 -1.63 -1.27 -0.93 -0.27  2169    1
#> d[3]  0.05    0.01 0.32 -0.58 -0.16  0.04  0.26  0.70  3203    1
#> d[5] -0.30    0.00 0.20 -0.69 -0.44 -0.31 -0.17  0.11  3600    1
#> lp__ -3.12    0.03 1.36 -6.58 -3.80 -2.82 -2.11 -1.37  1639    1
#> 
#> Samples were drawn using NUTS(diag_e) at Fri Dec 18 16:04:36 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
```

The prior and posterior distributions can be compared visually using the
[`plot_prior_posterior()`](https://dmphillippo.github.io/multinma/dev/reference/plot_prior_posterior.md)
function:

``` r

plot_prior_posterior(contr_fit_FE)
```

![](example_parkinsons_files/figure-html/contr_FE_pp_plot-1.png)

#### Random effects meta-analysis

We now fit a random effects model using the
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md)
function with `trt_effects = "random"`. Again, we use \mathrm{N}(0,
100^2) prior distributions for the treatment effects d_k, and we
additionally use a \textrm{half-N}(5^2) prior for the heterogeneity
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

Fitting the RE model

``` r

contr_fit_RE <- nma(contr_net, 
                    seed = 1150676438,
                    trt_effects = "random",
                    prior_trt = normal(scale = 100),
                    prior_het = half_normal(scale = 5),
                    adapt_delta = 0.99)
#> Note: Setting "4" as the network reference treatment.
#> Warning: There were 4 divergent transitions after warmup. See
#> https://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
#> to find out why this is a problem and how to eliminate them.
#> Warning: Examine the pairs() plot to diagnose sampling problems
```

We do see a small number of divergent transition errors, which cannot
simply be removed by increasing the value of the `adapt_delta` argument
(by default set to `0.95` for RE models). To diagnose, we use the
[`pairs()`](https://rdrr.io/r/graphics/pairs.html) method to investigate
where in the posterior distribution these divergences are happening
(indicated by red crosses):

``` r

pairs(contr_fit_RE, pars = c("d[3]", "delta[4: 4 vs. 3]", "tau"))
```

![](example_parkinsons_files/figure-html/plot_contr_RE_pairs-1.png)

The divergent transitions occur in the upper tail of the heterogeneity
standard deviation. In this case, with only a small number of studies,
there is not very much information to estimate the heterogeneity
standard deviation and the prior distribution may be too heavy-tailed.
We could consider a more informative prior distribution for the
heterogeneity variance to aid estimation.

Basic parameter summaries are given by the
[`print()`](https://rdrr.io/r/base/print.html) method:

``` r

contr_fit_RE
#> A random effects NMA with a normal likelihood (identity link).
#> Inference for Stan model: normal.
#> 4 chains, each with iter=2000; warmup=1000; thin=1; 
#> post-warmup draws per chain=1000, total post-warmup draws=4000.
#> 
#>       mean se_mean   sd   2.5%   25%   50%   75% 97.5% n_eff Rhat
#> d[1]  0.52    0.01 0.62  -0.70  0.14  0.52  0.90  1.73  2165    1
#> d[2] -1.34    0.01 0.69  -2.70 -1.76 -1.33 -0.91 -0.03  2289    1
#> d[3]  0.02    0.01 0.47  -0.92 -0.26  0.02  0.30  0.93  2811    1
#> d[5] -0.31    0.01 0.44  -1.19 -0.51 -0.30 -0.09  0.54  1635    1
#> lp__ -8.22    0.08 2.84 -14.59 -9.91 -7.91 -6.24 -3.45  1225    1
#> tau   0.39    0.02 0.41   0.01  0.12  0.27  0.52  1.53   652    1
#> 
#> Samples were drawn using NUTS(diag_e) at Fri Dec 18 16:04:38 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
```

By default, summaries of the study-specific relative effects
\delta\_{jk} are hidden, but could be examined by changing the `pars`
argument:

``` r

# Not run
print(contr_fit_RE, pars = c("d", "delta"))
```

The prior and posterior distributions can be compared visually using the
[`plot_prior_posterior()`](https://dmphillippo.github.io/multinma/dev/reference/plot_prior_posterior.md)
function:

``` r

plot_prior_posterior(contr_fit_RE)
```

![](example_parkinsons_files/figure-html/contr_RE_pp_plot-1.png)

#### Model comparison

Model fit can be checked using the
[`dic()`](https://dmphillippo.github.io/multinma/dev/reference/dic.md)
function:

``` r

(contr_dic_FE <- dic(contr_fit_FE))
#> Residual deviance: 6.2 (on 8 data points)
#>                pD: 4
#>               DIC: 10.2
```

``` r

(contr_dic_RE <- dic(contr_fit_RE))
#> Residual deviance: 6.5 (on 8 data points)
#>                pD: 5.3
#>               DIC: 11.9
```

Both models fit the data well, having posterior mean residual deviance
close to the number of data points. The DIC is similar between models,
so we choose the FE model based on parsimony.

We can also examine the residual deviance contributions with the
corresponding [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
method.

``` r

plot(contr_dic_FE)
```

![](example_parkinsons_files/figure-html/contr_FE_resdev_plot-1.png)

``` r

plot(contr_dic_RE)
```

![](example_parkinsons_files/figure-html/contr_RE_resdev_plot-1.png)

### Further results

For comparison with Dias et al. ([2011](#ref-TSD2)), we can produce
relative effects against placebo using the
[`relative_effects()`](https://dmphillippo.github.io/multinma/dev/reference/relative_effects.md)
function with `trt_ref = 1`:

``` r

(contr_releff_FE <- relative_effects(contr_fit_FE, trt_ref = 1))
#>       mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[4] -0.53 0.48 -1.44 -0.86 -0.53 -0.20  0.40     2021     2487    1
#> d[2] -1.81 0.33 -2.43 -2.04 -1.81 -1.58 -1.16     5206     3090    1
#> d[3] -0.48 0.49 -1.46 -0.81 -0.47 -0.15  0.45     2999     2648    1
#> d[5] -0.83 0.51 -1.83 -1.18 -0.84 -0.46  0.15     2184     2673    1
plot(contr_releff_FE, ref_line = 0)
```

![](example_parkinsons_files/figure-html/contr_releff_FE-1.png)

``` r

(contr_releff_RE <- relative_effects(contr_fit_RE, trt_ref = 1))
#>       mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[4] -0.52 0.62 -1.73 -0.90 -0.52 -0.14  0.70     2322     1644    1
#> d[2] -1.86 0.53 -2.90 -2.15 -1.85 -1.55 -0.90     3328     2248    1
#> d[3] -0.50 0.63 -1.73 -0.90 -0.51 -0.11  0.73     2936     2004    1
#> d[5] -0.83 0.77 -2.37 -1.27 -0.82 -0.39  0.63     2041     1326    1
plot(contr_releff_RE, ref_line = 0)
```

![](example_parkinsons_files/figure-html/contr_releff_RE-1.png)

Following Dias et al. ([2011](#ref-TSD2)), we produce absolute
predictions of the mean off-time reduction on each treatment assuming a
Normal distribution for the outcomes on treatment 1 (placebo) with mean
-0.73 and precision 21. We use the
[`predict()`](https://rdrr.io/r/stats/predict.html) method, where the
`baseline` argument takes a
[`distr()`](https://dmphillippo.github.io/multinma/dev/reference/distr.md)
distribution object with which we specify the corresponding Normal
distribution, and we specify `baseline_trt = 1` to indicate that the
baseline distribution corresponds to treatment 1. (Strictly speaking,
`type = "response"` is unnecessary here, since the identity link
function was used.)

``` r

contr_pred_FE <- predict(contr_fit_FE, 
                       baseline = distr(qnorm, mean = -0.73, sd = 21^-0.5),
                       type = "response",
                       baseline_trt = 1)
contr_pred_FE
#>          mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[4] -1.26 0.52 -2.26 -1.61 -1.26 -0.90 -0.21     2239     2745    1
#> pred[1] -0.73 0.22 -1.16 -0.88 -0.73 -0.58 -0.30     3988     3629    1
#> pred[2] -2.54 0.40 -3.33 -2.80 -2.55 -2.26 -1.76     4688     3554    1
#> pred[3] -1.21 0.53 -2.26 -1.57 -1.20 -0.85 -0.19     3148     3362    1
#> pred[5] -1.56 0.55 -2.64 -1.95 -1.56 -1.18 -0.49     2317     2720    1
plot(contr_pred_FE)
```

![](example_parkinsons_files/figure-html/contr_pred_FE-1.png)

``` r

contr_pred_RE <- predict(contr_fit_RE, 
                       baseline = distr(qnorm, mean = -0.73, sd = 21^-0.5),
                       type = "response",
                       baseline_trt = 1)
contr_pred_RE
#>          mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[4] -1.25 0.66 -2.55 -1.66 -1.25 -0.84  0.05     2450     1771    1
#> pred[1] -0.73 0.22 -1.16 -0.88 -0.73 -0.59 -0.31     3715     3592    1
#> pred[2] -2.60 0.57 -3.75 -2.92 -2.58 -2.26 -1.54     3383     2056    1
#> pred[3] -1.23 0.67 -2.55 -1.67 -1.23 -0.82  0.10     3105     2207    1
#> pred[5] -1.56 0.80 -3.17 -2.02 -1.55 -1.09 -0.09     2100     1457    1
plot(contr_pred_RE)
```

![](example_parkinsons_files/figure-html/contr_pred_RE-1.png)

If the `baseline` argument is omitted an error will be raised, as there
are no study baselines estimated in this network.

``` r

# Not run
predict(contr_fit_FE, type = "response")
```

We can also produce treatment rankings, rank probabilities, and
cumulative rank probabilities.

``` r

(contr_ranks <- posterior_ranks(contr_fit_FE))
#>         mean   sd 2.5% 25% 50% 75% 97.5% Bulk_ESS Tail_ESS Rhat
#> rank[4] 3.50 0.70    2   3   3   4     5     2832       NA    1
#> rank[1] 4.65 0.76    2   5   5   5     5     2561       NA    1
#> rank[2] 1.06 0.29    1   1   1   1     2     2346     2453    1
#> rank[3] 3.52 0.93    2   3   4   4     5     3788       NA    1
#> rank[5] 2.26 0.64    1   2   2   2     4     2737     2869    1
plot(contr_ranks)
```

![](example_parkinsons_files/figure-html/parkinsons_contr_ranks-1.png)

``` r

(contr_rankprobs <- posterior_rank_probs(contr_fit_FE))
#>      p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5]
#> d[4]      0.00      0.04      0.50      0.38      0.08
#> d[1]      0.00      0.04      0.06      0.11      0.79
#> d[2]      0.96      0.04      0.01      0.00      0.00
#> d[3]      0.01      0.16      0.26      0.45      0.12
#> d[5]      0.04      0.72      0.18      0.05      0.01
plot(contr_rankprobs)
```

![](example_parkinsons_files/figure-html/parkinsons_contr_rankprobs-1.png)

``` r

(contr_cumrankprobs <- posterior_rank_probs(contr_fit_FE, cumulative = TRUE))
#>      p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5]
#> d[4]      0.00      0.04      0.54      0.92         1
#> d[1]      0.00      0.04      0.10      0.21         1
#> d[2]      0.96      0.99      1.00      1.00         1
#> d[3]      0.01      0.17      0.43      0.88         1
#> d[5]      0.04      0.76      0.94      0.99         1
plot(contr_cumrankprobs)
```

![](example_parkinsons_files/figure-html/parkinsons_contr_cumrankprobs-1.png)

## Analysis of mixed arm-based and contrast-based data

We now perform an analysis where some studies contribute arm-based data,
and other contribute contrast-based data. Replicating Dias et al.
([2011](#ref-TSD2)), we consider arm-based data from studies 1-3, and
contrast-based data from studies 4-7.

``` r

studies <- parkinsons$studyn
(parkinsons_arm <- parkinsons[studies %in% 1:3, ])
#>   studyn trtn     y    se   n  diff se_diff
#> 1      1    1 -1.22 0.504  54    NA   0.504
#> 2      1    3 -1.53 0.439  95 -0.31   0.668
#> 3      2    1 -0.70 0.282 172    NA   0.282
#> 4      2    2 -2.40 0.258 173 -1.70   0.382
#> 5      3    1 -0.30 0.505  76    NA   0.505
#> 6      3    2 -2.60 0.510  71 -2.30   0.718
#> 7      3    4 -1.20 0.478  81 -0.90   0.695
(parkinsons_contr <- parkinsons[studies %in% 4:7, ])
#>    studyn trtn     y    se   n  diff se_diff
#> 8       4    3 -0.24 0.265 128    NA   0.265
#> 9       4    4 -0.59 0.354  72 -0.35   0.442
#> 10      5    3 -0.73 0.335  80    NA   0.335
#> 11      5    4 -0.18 0.442  46  0.55   0.555
#> 12      6    4 -2.20 0.197 137    NA   0.197
#> 13      6    5 -2.50 0.190 131 -0.30   0.274
#> 14      7    4 -1.80 0.200 154    NA   0.200
#> 15      7    5 -2.10 0.250 143 -0.30   0.320
```

### Setting up the network

We use the functions
[`set_agd_arm()`](https://dmphillippo.github.io/multinma/dev/reference/set_agd_arm.md)
and
[`set_agd_contrast()`](https://dmphillippo.github.io/multinma/dev/reference/set_agd_contrast.md)
to set up the respective data sources within the network, and then
combine together with
[`combine_network()`](https://dmphillippo.github.io/multinma/dev/reference/combine_network.md).

``` r

mix_arm_net <- set_agd_arm(parkinsons_arm, 
                           study = studyn,
                           trt = trtn,
                           y = y, 
                           se = se,
                           sample_size = n)

mix_contr_net <- set_agd_contrast(parkinsons_contr, 
                                  study = studyn,
                                  trt = trtn,
                                  y = diff, 
                                  se = se_diff,
                                  sample_size = n)

mix_net <- combine_network(mix_arm_net, mix_contr_net)
mix_net
#> A network with 3 AgD studies (arm-based), and 4 AgD studies (contrast-based).
#> 
#> ------------------------------------------------------- AgD studies (arm-based) ---- 
#>  Study Treatment arms
#>  1     2: 1 | 3      
#>  2     2: 1 | 2      
#>  3     3: 4 | 1 | 2  
#> 
#>  Outcome type: continuous
#> -------------------------------------------------- AgD studies (contrast-based) ---- 
#>  Study Treatment arms
#>  4     2: 4 | 3      
#>  5     2: 4 | 3      
#>  6     2: 4 | 5      
#>  7     2: 4 | 5      
#> 
#>  Outcome type: continuous
#> ------------------------------------------------------------------------------------
#> Total number of treatments: 5
#> Total number of studies: 7
#> Reference treatment is: 4
#> Network is connected
```

The `sample_size` argument is optional, but enables the nodes to be
weighted by sample size in the network plot.

Plot the network structure.

``` r

plot(mix_net, weight_edges = TRUE, weight_nodes = TRUE)
```

![](example_parkinsons_files/figure-html/parkinsons_mix_network_plot-1.png)

### Meta-analysis models

We fit both fixed effect (FE) and random effects (RE) models.

#### Fixed effect meta-analysis

First, we fit a fixed effect model using the
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md)
function with `trt_effects = "fixed"`. We use \mathrm{N}(0, 100^2) prior
distributions for the treatment effects d_k and study-specific
intercepts \mu_j. We can examine the range of parameter values implied
by these prior distributions with the
[`summary()`](https://rdrr.io/r/base/summary.html) method:

``` r

summary(normal(scale = 100))
#> A Normal prior distribution: location = 0, scale = 100.
#> 50% of the prior density lies between -67.45 and 67.45.
#> 95% of the prior density lies between -196 and 196.
```

The model is fitted using the
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md)
function.

``` r

mix_fit_FE <- nma(mix_net, 
                  trt_effects = "fixed",
                  prior_intercept = normal(scale = 100),
                  prior_trt = normal(scale = 100))
#> Note: Setting "4" as the network reference treatment.
```

Basic parameter summaries are given by the
[`print()`](https://rdrr.io/r/base/print.html) method:

``` r

mix_fit_FE
#> A fixed effects NMA with a normal likelihood (identity link).
#> Inference for Stan model: normal.
#> 4 chains, each with iter=2000; warmup=1000; thin=1; 
#> post-warmup draws per chain=1000, total post-warmup draws=4000.
#> 
#>       mean se_mean   sd  2.5%   25%   50%   75% 97.5% n_eff Rhat
#> d[1]  0.53    0.01 0.49 -0.42  0.21  0.53  0.86  1.48  1518    1
#> d[2] -1.28    0.01 0.53 -2.32 -1.65 -1.27 -0.93 -0.24  1581    1
#> d[3]  0.04    0.01 0.32 -0.59 -0.16  0.04  0.26  0.65  2566    1
#> d[5] -0.30    0.00 0.21 -0.71 -0.43 -0.30 -0.16  0.11  3184    1
#> lp__ -4.60    0.05 1.84 -8.99 -5.62 -4.26 -3.23 -2.01  1421    1
#> 
#> Samples were drawn using NUTS(diag_e) at Fri Dec 18 16:04:49 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
```

By default, summaries of the study-specific intercepts \mu_j are hidden,
but could be examined by changing the `pars` argument:

``` r

# Not run
print(mix_fit_FE, pars = c("d", "mu"))
```

The prior and posterior distributions can be compared visually using the
[`plot_prior_posterior()`](https://dmphillippo.github.io/multinma/dev/reference/plot_prior_posterior.md)
function:

``` r

plot_prior_posterior(mix_fit_FE)
```

![](example_parkinsons_files/figure-html/mix_FE_pp_plot-1.png)

#### Random effects meta-analysis

We now fit a random effects model using the
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md)
function with `trt_effects = "random"`. Again, we use \mathrm{N}(0,
100^2) prior distributions for the treatment effects d_k and
study-specific intercepts \mu_j, and we additionally use a
\textrm{half-N}(5^2) prior for the heterogeneity standard deviation
\tau. We can examine the range of parameter values implied by these
prior distributions with the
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

Fitting the RE model

``` r

mix_fit_RE <- nma(mix_net, 
                  seed = 437219664,
                  trt_effects = "random",
                  prior_intercept = normal(scale = 100),
                  prior_trt = normal(scale = 100),
                  prior_het = half_normal(scale = 5),
                  adapt_delta = 0.99)
#> Note: Setting "4" as the network reference treatment.
#> Warning: There were 3 divergent transitions after warmup. See
#> https://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
#> to find out why this is a problem and how to eliminate them.
#> Warning: Examine the pairs() plot to diagnose sampling problems
```

We do see a small number of divergent transition errors, which cannot
simply be removed by increasing the value of the `adapt_delta` argument
(by default set to `0.95` for RE models). To diagnose, we use the
[`pairs()`](https://rdrr.io/r/graphics/pairs.html) method to investigate
where in the posterior distribution these divergences are happening
(indicated by red crosses):

``` r

pairs(mix_fit_RE, pars = c("d[3]", "delta[4: 4 vs. 3]", "tau"))
```

![](example_parkinsons_files/figure-html/plot_mix_RE_pairs-1.png)

The divergent transitions occur in the upper tail of the heterogeneity
standard deviation. In this case, with only a small number of studies,
there is not very much information to estimate the heterogeneity
standard deviation and the prior distribution may be too heavy-tailed.
We could consider a more informative prior distribution for the
heterogeneity variance to aid estimation.

Basic parameter summaries are given by the
[`print()`](https://rdrr.io/r/base/print.html) method:

``` r

mix_fit_RE
#> A random effects NMA with a normal likelihood (identity link).
#> Inference for Stan model: normal.
#> 4 chains, each with iter=2000; warmup=1000; thin=1; 
#> post-warmup draws per chain=1000, total post-warmup draws=4000.
#> 
#>        mean se_mean   sd   2.5%    25%    50%   75% 97.5% n_eff Rhat
#> d[1]   0.55    0.02 0.62  -0.65   0.16   0.55  0.94  1.77  1545    1
#> d[2]  -1.30    0.02 0.69  -2.67  -1.73  -1.30 -0.86  0.04  1455    1
#> d[3]   0.04    0.01 0.46  -0.83  -0.23   0.03  0.31  1.00  2263    1
#> d[5]  -0.30    0.01 0.41  -1.16  -0.51  -0.30 -0.10  0.56  2434    1
#> lp__ -10.78    0.08 3.17 -17.59 -12.72 -10.57 -8.50 -5.26  1439    1
#> tau    0.38    0.01 0.36   0.01   0.13   0.27  0.52  1.36   866    1
#> 
#> Samples were drawn using NUTS(diag_e) at Fri Dec 18 16:04:56 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
```

By default, summaries of the study-specific intercepts \mu_j and
study-specific relative effects \delta\_{jk} are hidden, but could be
examined by changing the `pars` argument:

``` r

# Not run
print(mix_fit_RE, pars = c("d", "mu", "delta"))
```

The prior and posterior distributions can be compared visually using the
[`plot_prior_posterior()`](https://dmphillippo.github.io/multinma/dev/reference/plot_prior_posterior.md)
function:

``` r

plot_prior_posterior(mix_fit_RE)
```

![](example_parkinsons_files/figure-html/mix_RE_pp_plot-1.png)

#### Model comparison

Model fit can be checked using the
[`dic()`](https://dmphillippo.github.io/multinma/dev/reference/dic.md)
function:

``` r

(mix_dic_FE <- dic(mix_fit_FE))
#> Residual deviance: 9.2 (on 11 data points)
#>                pD: 6.9
#>               DIC: 16.1
```

``` r

(mix_dic_RE <- dic(mix_fit_RE))
#> Residual deviance: 9.7 (on 11 data points)
#>                pD: 8.5
#>               DIC: 18.3
```

Both models fit the data well, having posterior mean residual deviance
close to the number of data points. The DIC is similar between models,
so we choose the FE model based on parsimony.

We can also examine the residual deviance contributions with the
corresponding [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
method.

``` r

plot(mix_dic_FE)
```

![](example_parkinsons_files/figure-html/mix_FE_resdev_plot-1.png)

``` r

plot(mix_dic_RE)
```

![](example_parkinsons_files/figure-html/mix_RE_resdev_plot-1.png)

### Further results

For comparison with Dias et al. ([2011](#ref-TSD2)), we can produce
relative effects against placebo using the
[`relative_effects()`](https://dmphillippo.github.io/multinma/dev/reference/relative_effects.md)
function with `trt_ref = 1`:

``` r

(mix_releff_FE <- relative_effects(mix_fit_FE, trt_ref = 1))
#>       mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[4] -0.53 0.49 -1.48 -0.86 -0.53 -0.21  0.42     1528     1984    1
#> d[2] -1.81 0.33 -2.46 -2.03 -1.81 -1.58 -1.15     5347     3128    1
#> d[3] -0.49 0.48 -1.43 -0.82 -0.49 -0.17  0.48     2166     2409    1
#> d[5] -0.83 0.53 -1.88 -1.19 -0.83 -0.48  0.19     1675     2047    1
plot(mix_releff_FE, ref_line = 0)
```

![](example_parkinsons_files/figure-html/mix_releff_FE-1.png)

``` r

(mix_releff_RE <- relative_effects(mix_fit_RE, trt_ref = 1))
#>       mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[4] -0.55 0.62 -1.77 -0.94 -0.55 -0.16  0.65     1578     1823    1
#> d[2] -1.85 0.49 -2.82 -2.14 -1.84 -1.56 -0.90     3671     2546    1
#> d[3] -0.51 0.64 -1.83 -0.90 -0.51 -0.12  0.74     2422     2535    1
#> d[5] -0.85 0.74 -2.24 -1.30 -0.86 -0.41  0.58     1710     1864    1
plot(mix_releff_RE, ref_line = 0)
```

![](example_parkinsons_files/figure-html/mix_releff_RE-1.png)

Following Dias et al. ([2011](#ref-TSD2)), we produce absolute
predictions of the mean off-time reduction on each treatment assuming a
Normal distribution for the outcomes on treatment 1 (placebo) with mean
-0.73 and precision 21. We use the
[`predict()`](https://rdrr.io/r/stats/predict.html) method, where the
`baseline` argument takes a
[`distr()`](https://dmphillippo.github.io/multinma/dev/reference/distr.md)
distribution object with which we specify the corresponding Normal
distribution, and we specify `baseline_trt = 1` to indicate that the
baseline distribution corresponds to treatment 1. (Strictly speaking,
`type = "response"` is unnecessary here, since the identity link
function was used.)

``` r

mix_pred_FE <- predict(mix_fit_FE, 
                       baseline = distr(qnorm, mean = -0.73, sd = 21^-0.5),
                       type = "response",
                       baseline_trt = 1)
mix_pred_FE
#>          mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[4] -1.25 0.54 -2.31 -1.60 -1.25 -0.89 -0.18     1708     2379    1
#> pred[1] -0.72 0.22 -1.14 -0.87 -0.72 -0.58 -0.29     3556     3638    1
#> pred[2] -2.53 0.39 -3.29 -2.81 -2.53 -2.27 -1.75     4558     3138    1
#> pred[3] -1.21 0.53 -2.25 -1.57 -1.22 -0.85 -0.13     2244     2664    1
#> pred[5] -1.55 0.57 -2.66 -1.94 -1.55 -1.17 -0.43     1839     2307    1
plot(mix_pred_FE)
```

![](example_parkinsons_files/figure-html/mix_pred_FE-1.png)

``` r

mix_pred_RE <- predict(mix_fit_RE, 
                       baseline = distr(qnorm, mean = -0.73, sd = 21^-0.5),
                       type = "response",
                       baseline_trt = 1)
mix_pred_RE
#>          mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[4] -1.28 0.66 -2.57 -1.70 -1.29 -0.87 -0.02     1634     2306    1
#> pred[1] -0.73 0.22 -1.17 -0.88 -0.73 -0.58 -0.31     4051     3817    1
#> pred[2] -2.58 0.54 -3.65 -2.91 -2.57 -2.25 -1.54     3391     2846    1
#> pred[3] -1.24 0.68 -2.62 -1.67 -1.24 -0.83  0.08     2311     2665    1
#> pred[5] -1.58 0.77 -3.02 -2.05 -1.58 -1.11 -0.07     1741     2032    1
plot(mix_pred_RE)
```

![](example_parkinsons_files/figure-html/mix_pred_RE-1.png)

If the `baseline` argument is omitted, predictions of mean off-time
reduction will be produced for every *arm-based* study in the network
based on their estimated baseline response \mu_j:

``` r

mix_pred_FE_studies <- predict(mix_fit_FE, type = "response")
mix_pred_FE_studies
#> ---------------------------------------------------------------------- Study: 1 ---- 
#> 
#>             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[1: 4] -1.65 0.46 -2.56 -1.96 -1.66 -1.34 -0.72     2024     2462    1
#> pred[1: 1] -1.12 0.43 -1.96 -1.41 -1.12 -0.83 -0.29     3522     3453    1
#> pred[1: 2] -2.93 0.52 -3.94 -3.28 -2.93 -2.57 -1.95     3377     3014    1
#> pred[1: 3] -1.61 0.40 -2.39 -1.87 -1.61 -1.34 -0.84     3172     2860    1
#> pred[1: 5] -1.95 0.51 -2.95 -2.30 -1.94 -1.61 -0.96     2217     2266    1
#> 
#> ---------------------------------------------------------------------- Study: 2 ---- 
#> 
#>             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[2: 4] -1.17 0.52 -2.19 -1.52 -1.18 -0.82 -0.16     1450     2081    1
#> pred[2: 1] -0.64 0.26 -1.16 -0.82 -0.64 -0.46 -0.13     4508     3416    1
#> pred[2: 2] -2.45 0.24 -2.92 -2.62 -2.45 -2.28 -1.99     5052     3688    1
#> pred[2: 3] -1.13 0.52 -2.15 -1.48 -1.13 -0.78 -0.11     1998     2651    1
#> pred[2: 5] -1.47 0.56 -2.57 -1.84 -1.47 -1.09 -0.41     1590     2090    1
#> 
#> ---------------------------------------------------------------------- Study: 3 ---- 
#> 
#>             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[3: 4] -1.11 0.41 -1.91 -1.40 -1.11 -0.84 -0.30     1853     2294    1
#> pred[3: 1] -0.58 0.36 -1.29 -0.82 -0.58 -0.35  0.11     3844     3295    1
#> pred[3: 2] -2.39 0.38 -3.14 -2.66 -2.39 -2.13 -1.66     4060     3388    1
#> pred[3: 3] -1.07 0.45 -1.95 -1.37 -1.07 -0.78 -0.17     2790     2967    1
#> pred[3: 5] -1.41 0.46 -2.28 -1.73 -1.42 -1.11 -0.52     2107     2606    1
plot(mix_pred_FE_studies)
```

![](example_parkinsons_files/figure-html/mix_pred_FE_all-1.png)

We can also produce treatment rankings, rank probabilities, and
cumulative rank probabilities.

``` r

(mix_ranks <- posterior_ranks(mix_fit_FE))
#>         mean   sd 2.5% 25% 50% 75% 97.5% Bulk_ESS Tail_ESS Rhat
#> rank[4] 3.50 0.71    2   3   3   4     5     2112       NA    1
#> rank[1] 4.65 0.78    2   5   5   5     5     1992       NA    1
#> rank[2] 1.05 0.28    1   1   1   1     2     2685     2782    1
#> rank[3] 3.52 0.90    2   3   4   4     5     3420       NA    1
#> rank[5] 2.28 0.66    1   2   2   2     4     2616     2521    1
plot(mix_ranks)
```

![](example_parkinsons_files/figure-html/parkinsons_mix_ranks-1.png)

``` r

(mix_rankprobs <- posterior_rank_probs(mix_fit_FE))
#>      p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5]
#> d[4]      0.00      0.05      0.49      0.38      0.08
#> d[1]      0.00      0.04      0.06      0.11      0.79
#> d[2]      0.96      0.03      0.01      0.00      0.00
#> d[3]      0.00      0.16      0.27      0.46      0.12
#> d[5]      0.04      0.72      0.18      0.05      0.01
plot(mix_rankprobs)
```

![](example_parkinsons_files/figure-html/parkinsons_mix_rankprobs-1.png)

``` r

(mix_cumrankprobs <- posterior_rank_probs(mix_fit_FE, cumulative = TRUE))
#>      p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5]
#> d[4]      0.00      0.05      0.54      0.92         1
#> d[1]      0.00      0.04      0.10      0.21         1
#> d[2]      0.96      0.99      1.00      1.00         1
#> d[3]      0.00      0.16      0.43      0.88         1
#> d[5]      0.04      0.76      0.94      0.99         1
plot(mix_cumrankprobs)
```

![](example_parkinsons_files/figure-html/parkinsons_mix_cumrankprobs-1.png)

## References

Dias, S., N. J. Welton, A. J. Sutton, and A. E. Ades. 2011. *NICE DSU
Technical Support Document 2: A Generalised Linear Modelling Framework
for Pair-Wise and Network Meta-Analysis of Randomised Controlled
Trials*. National Institute for Health and Care Excellence.
<https://sheffield.ac.uk/nice-dsu>.
