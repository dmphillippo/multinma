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
#> d[1]  0.53    0.01 0.47  -0.39  0.21  0.53  0.85  1.46  1478    1
#> d[2] -1.29    0.01 0.52  -2.31 -1.63 -1.29 -0.93 -0.27  1396    1
#> d[3]  0.06    0.01 0.33  -0.58 -0.17  0.06  0.28  0.71  2001    1
#> d[5] -0.30    0.00 0.21  -0.70 -0.44 -0.30 -0.16  0.11  3058    1
#> lp__ -6.69    0.05 2.30 -12.08 -8.07 -6.36 -5.01 -3.05  1757    1
#> 
#> Samples were drawn using NUTS(diag_e) at Mon Dec  7 17:09:12 2026.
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
#> d[1]   0.54    0.01 0.61  -0.60   0.14   0.53   0.91  1.75  1775    1
#> d[2]  -1.32    0.02 0.68  -2.63  -1.73  -1.32  -0.89 -0.02  1845    1
#> d[3]   0.04    0.01 0.45  -0.80  -0.25   0.04   0.30  0.96  2297    1
#> d[5]  -0.31    0.01 0.41  -1.12  -0.51  -0.31  -0.11  0.50  1763    1
#> lp__ -12.89    0.11 3.61 -20.73 -15.21 -12.58 -10.29 -6.65  1145    1
#> tau    0.37    0.01 0.38   0.01   0.11   0.25   0.49  1.40   665    1
#> 
#> Samples were drawn using NUTS(diag_e) at Mon Dec  7 17:09:15 2026.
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
#> Residual deviance: 13.3 (on 15 data points)
#>                pD: 11.1
#>               DIC: 24.4
```

``` r

(arm_dic_RE <- dic(arm_fit_RE))
#> Residual deviance: 13.7 (on 15 data points)
#>                pD: 12.4
#>               DIC: 26.1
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
#> d[4] -0.53 0.47 -1.46 -0.85 -0.53 -0.21  0.39     1482     1832    1
#> d[2] -1.82 0.33 -2.46 -2.04 -1.81 -1.59 -1.19     5443     3477    1
#> d[3] -0.47 0.49 -1.42 -0.81 -0.48 -0.14  0.46     2042     2883    1
#> d[5] -0.83 0.51 -1.80 -1.18 -0.82 -0.48  0.19     1593     1972    1
plot(arm_releff_FE, ref_line = 0)
```

![](example_parkinsons_files/figure-html/arm_releff_FE-1.png)

``` r

(arm_releff_RE <- relative_effects(arm_fit_RE, trt_ref = 1))
#>       mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[4] -0.54 0.61 -1.75 -0.91 -0.53 -0.14  0.60     1941     1876    1
#> d[2] -1.85 0.50 -2.89 -2.14 -1.84 -1.57 -0.88     4114     2347    1
#> d[3] -0.50 0.61 -1.70 -0.90 -0.50 -0.11  0.68     2817     2581    1
#> d[5] -0.85 0.74 -2.32 -1.25 -0.83 -0.40  0.54     1881     1938    1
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
#> pred[4] -1.26 0.52 -2.26 -1.61 -1.26 -0.91 -0.24     1651     1932    1
#> pred[1] -0.73 0.22 -1.16 -0.88 -0.73 -0.58 -0.29     3910     3936    1
#> pred[2] -2.55 0.40 -3.35 -2.81 -2.54 -2.28 -1.77     4754     3478    1
#> pred[3] -1.20 0.53 -2.23 -1.57 -1.20 -0.84 -0.16     2241     2739    1
#> pred[5] -1.56 0.56 -2.63 -1.94 -1.55 -1.17 -0.47     1770     2131    1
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
#> pred[4] -1.27 0.64 -2.56 -1.68 -1.24 -0.84 -0.06     2097     2213    1
#> pred[1] -0.73 0.22 -1.16 -0.87 -0.73 -0.58 -0.30     3976     3867    1
#> pred[2] -2.58 0.54 -3.66 -2.90 -2.57 -2.26 -1.56     3939     2476    1
#> pred[3] -1.23 0.64 -2.49 -1.64 -1.23 -0.80  0.01     3127     2606    1
#> pred[5] -1.58 0.77 -3.11 -2.01 -1.56 -1.10 -0.14     1984     2170    1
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
#> pred[1: 4] -1.66 0.46 -2.54 -1.97 -1.66 -1.34 -0.77     1838     1913    1
#> pred[1: 1] -1.13 0.43 -1.96 -1.42 -1.12 -0.84 -0.28     3684     3580    1
#> pred[1: 2] -2.94 0.52 -3.93 -3.30 -2.94 -2.60 -1.93     3437     3298    1
#> pred[1: 3] -1.60 0.39 -2.38 -1.87 -1.59 -1.33 -0.82     3285     3010    1
#> pred[1: 5] -1.96 0.51 -2.94 -2.29 -1.97 -1.61 -0.98     2019     2041    1
#> 
#> ---------------------------------------------------------------------- Study: 2 ---- 
#> 
#>             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[2: 4] -1.17 0.51 -2.15 -1.51 -1.17 -0.84 -0.16     1365     1663    1
#> pred[2: 1] -0.64 0.26 -1.15 -0.82 -0.63 -0.47 -0.13     4554     3650    1
#> pred[2: 2] -2.45 0.25 -2.93 -2.62 -2.46 -2.28 -1.98     5515     3452    1
#> pred[2: 3] -1.11 0.53 -2.12 -1.47 -1.12 -0.76 -0.07     1911     2952    1
#> pred[2: 5] -1.47 0.55 -2.53 -1.85 -1.46 -1.10 -0.39     1457     1889    1
#> 
#> ---------------------------------------------------------------------- Study: 3 ---- 
#> 
#>             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[3: 4] -1.12 0.41 -1.91 -1.40 -1.12 -0.84 -0.32     1684     2335    1
#> pred[3: 1] -0.59 0.36 -1.30 -0.83 -0.58 -0.34  0.12     4594     3384    1
#> pred[3: 2] -2.41 0.38 -3.16 -2.66 -2.41 -2.15 -1.66     3965     3066    1
#> pred[3: 3] -1.06 0.48 -1.97 -1.38 -1.08 -0.74 -0.07     2461     2922    1
#> pred[3: 5] -1.42 0.46 -2.30 -1.73 -1.42 -1.10 -0.50     1805     2248    1
#> 
#> ---------------------------------------------------------------------- Study: 4 ---- 
#> 
#>             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[4: 4] -0.40 0.30 -0.99 -0.60 -0.40 -0.21  0.19     2317     2540    1
#> pred[4: 1]  0.13 0.51 -0.88 -0.22  0.14  0.48  1.11     1820     2486    1
#> pred[4: 2] -1.69 0.56 -2.79 -2.06 -1.68 -1.31 -0.60     1798     2370    1
#> pred[4: 3] -0.35 0.25 -0.83 -0.52 -0.34 -0.19  0.14     4792     3192    1
#> pred[4: 5] -0.70 0.36 -1.42 -0.94 -0.70 -0.46 -0.01     2519     2358    1
#> 
#> ---------------------------------------------------------------------- Study: 5 ---- 
#> 
#>             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[5: 4] -0.57 0.34 -1.23 -0.79 -0.57 -0.34  0.10     2614     2613    1
#> pred[5: 1] -0.04 0.53 -1.10 -0.39 -0.03  0.32  0.97     2002     2604    1
#> pred[5: 2] -1.85 0.58 -2.99 -2.24 -1.85 -1.46 -0.70     1985     2376    1
#> pred[5: 3] -0.51 0.29 -1.08 -0.70 -0.51 -0.31  0.05     4967     3353    1
#> pred[5: 5] -0.86 0.40 -1.64 -1.14 -0.87 -0.59 -0.08     2924     2966    1
#> 
#> ---------------------------------------------------------------------- Study: 6 ---- 
#> 
#>             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[6: 4] -2.20 0.18 -2.54 -2.32 -2.20 -2.08 -1.85     3316     3104    1
#> pred[6: 1] -1.67 0.50 -2.63 -2.02 -1.68 -1.32 -0.71     1518     2197    1
#> pred[6: 2] -3.49 0.54 -4.59 -3.85 -3.49 -3.11 -2.42     1424     1812    1
#> pred[6: 3] -2.14 0.37 -2.86 -2.39 -2.13 -1.90 -1.41     2228     2671    1
#> pred[6: 5] -2.50 0.17 -2.84 -2.61 -2.50 -2.38 -2.16     5233     2978    1
#> 
#> ---------------------------------------------------------------------- Study: 7 ---- 
#> 
#>             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[7: 4] -1.80 0.17 -2.13 -1.92 -1.80 -1.68 -1.46     3580     2558    1
#> pred[7: 1] -1.27 0.50 -2.27 -1.60 -1.26 -0.92 -0.29     1619     1777    1
#> pred[7: 2] -3.09 0.55 -4.20 -3.45 -3.08 -2.72 -2.03     1530     1838    1
#> pred[7: 3] -1.74 0.37 -2.45 -1.99 -1.74 -1.49 -1.02     2245     2544    1
#> pred[7: 5] -2.10 0.20 -2.49 -2.23 -2.10 -1.96 -1.72     4670     3596    1
plot(arm_pred_FE_studies)
```

![](example_parkinsons_files/figure-html/arm_pred_RE_all-1.png)

We can also produce treatment rankings, rank probabilities, and
cumulative rank probabilities.

``` r

(arm_ranks <- posterior_ranks(arm_fit_FE))
#>         mean   sd 2.5% 25% 50% 75% 97.5% Bulk_ESS Tail_ESS Rhat
#> rank[4] 3.48 0.69    2   3   3   4     5     2228       NA    1
#> rank[1] 4.65 0.76    2   5   5   5     5     1900       NA    1
#> rank[2] 1.05 0.29    1   1   1   1     2     2598     2614    1
#> rank[3] 3.55 0.93    2   3   4   4     5     2772       NA    1
#> rank[5] 2.27 0.66    1   2   2   2     4     2250     2429    1
plot(arm_ranks)
```

![](example_parkinsons_files/figure-html/parkinsons_arm_ranks-1.png)

``` r

(arm_rankprobs <- posterior_rank_probs(arm_fit_FE))
#>      p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5]
#> d[4]      0.00      0.04      0.52      0.37      0.08
#> d[1]      0.00      0.04      0.07      0.12      0.78
#> d[2]      0.96      0.03      0.01      0.00      0.00
#> d[3]      0.00      0.17      0.24      0.46      0.13
#> d[5]      0.04      0.73      0.17      0.05      0.01
plot(arm_rankprobs)
```

![](example_parkinsons_files/figure-html/parkinson_arm_rankprobs-1.png)

``` r

(arm_cumrankprobs <- posterior_rank_probs(arm_fit_FE, cumulative = TRUE))
#>      p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5]
#> d[4]      0.00      0.04      0.56      0.92         1
#> d[1]      0.00      0.04      0.10      0.22         1
#> d[2]      0.96      0.99      1.00      1.00         1
#> d[3]      0.00      0.17      0.41      0.87         1
#> d[5]      0.04      0.77      0.94      0.99         1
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
#> d[1]  0.54    0.01 0.49 -0.44  0.22  0.54  0.86  1.50  2018    1
#> d[2] -1.27    0.01 0.54 -2.31 -1.63 -1.26 -0.90 -0.22  2062    1
#> d[3]  0.04    0.01 0.32 -0.59 -0.17  0.04  0.26  0.68  2786    1
#> d[5] -0.30    0.00 0.21 -0.71 -0.44 -0.30 -0.16  0.10  3989    1
#> lp__ -3.16    0.03 1.41 -6.79 -3.87 -2.83 -2.11 -1.42  1922    1
#> 
#> Samples were drawn using NUTS(diag_e) at Mon Dec  7 17:09:24 2026.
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
#> d[1]  0.57    0.05 0.86  -0.71  0.14  0.53  0.92  1.85   357 1.01
#> d[2] -1.28    0.05 0.90  -2.72 -1.73 -1.30 -0.88  0.15   325 1.01
#> d[3]  0.04    0.03 0.60  -1.02 -0.24  0.03  0.30  1.05   557 1.01
#> d[5] -0.31    0.01 0.47  -1.27 -0.52 -0.30 -0.08  0.65  1303 1.00
#> lp__ -8.10    0.08 2.83 -14.50 -9.84 -7.82 -6.08 -3.44  1156 1.00
#> tau   0.44    0.03 0.54   0.01  0.14  0.30  0.57  1.65   240 1.01
#> 
#> Samples were drawn using NUTS(diag_e) at Mon Dec  7 17:09:25 2026.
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
#> Residual deviance: 6.3 (on 8 data points)
#>                pD: 4
#>               DIC: 10.4
```

``` r

(contr_dic_RE <- dic(contr_fit_RE))
#> Residual deviance: 6.5 (on 8 data points)
#>                pD: 5.4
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
#> d[4] -0.54 0.49 -1.50 -0.86 -0.54 -0.22  0.44     2035     2412    1
#> d[2] -1.81 0.33 -2.44 -2.03 -1.81 -1.59 -1.15     5022     3417    1
#> d[3] -0.50 0.49 -1.44 -0.84 -0.50 -0.18  0.47     2838     3035    1
#> d[5] -0.84 0.53 -1.86 -1.18 -0.85 -0.48  0.22     2133     2106    1
plot(contr_releff_FE, ref_line = 0)
```

![](example_parkinsons_files/figure-html/contr_releff_FE-1.png)

``` r

(contr_releff_RE <- relative_effects(contr_fit_RE, trt_ref = 1))
#>       mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[4] -0.57 0.86 -1.85 -0.92 -0.53 -0.14  0.71     1346      846 1.00
#> d[2] -1.85 0.55 -2.93 -2.13 -1.84 -1.56 -0.83     2782     1925 1.00
#> d[3] -0.53 0.74 -1.82 -0.91 -0.52 -0.11  0.77     2476      876 1.01
#> d[5] -0.88 1.06 -2.46 -1.31 -0.83 -0.37  0.78     1288      785 1.00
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
#> pred[4] -1.27 0.53 -2.30 -1.63 -1.27 -0.91 -0.23     2278     2630    1
#> pred[1] -0.73 0.22 -1.16 -0.88 -0.73 -0.58 -0.30     3988     3629    1
#> pred[2] -2.54 0.40 -3.33 -2.80 -2.54 -2.27 -1.74     4414     3554    1
#> pred[3] -1.23 0.54 -2.27 -1.59 -1.23 -0.87 -0.18     3205     3201    1
#> pred[5] -1.57 0.57 -2.70 -1.97 -1.57 -1.17 -0.44     2373     2853    1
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
#> pred[4] -1.30 0.89 -2.67 -1.69 -1.27 -0.85  0.03     1370      915 1.00
#> pred[1] -0.73 0.22 -1.16 -0.88 -0.73 -0.59 -0.31     3715     3592 1.00
#> pred[2] -2.58 0.59 -3.73 -2.90 -2.58 -2.26 -1.49     2853     2051 1.00
#> pred[3] -1.26 0.77 -2.65 -1.67 -1.25 -0.82  0.09     2192      872 1.01
#> pred[5] -1.61 1.08 -3.26 -2.07 -1.57 -1.09  0.12     1236      924 1.00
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
#> rank[4] 3.49 0.70    2   3   3   4     5     2563       NA    1
#> rank[1] 4.65 0.77    2   5   5   5     5     2550       NA    1
#> rank[2] 1.06 0.31    1   1   1   1     2     2600     2617    1
#> rank[3] 3.52 0.91    2   3   4   4     5     3490       NA    1
#> rank[5] 2.28 0.68    1   2   2   2     4     2683     2880    1
plot(contr_ranks)
```

![](example_parkinsons_files/figure-html/parkinsons_contr_ranks-1.png)

``` r

(contr_rankprobs <- posterior_rank_probs(contr_fit_FE))
#>      p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5]
#> d[4]      0.00      0.04      0.50      0.38      0.08
#> d[1]      0.00      0.04      0.06      0.10      0.80
#> d[2]      0.95      0.03      0.01      0.00      0.00
#> d[3]      0.00      0.17      0.26      0.46      0.11
#> d[5]      0.04      0.72      0.18      0.05      0.01
plot(contr_rankprobs)
```

![](example_parkinsons_files/figure-html/parkinsons_contr_rankprobs-1.png)

``` r

(contr_cumrankprobs <- posterior_rank_probs(contr_fit_FE, cumulative = TRUE))
#>      p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5]
#> d[4]      0.00      0.04      0.54      0.92         1
#> d[1]      0.00      0.04      0.10      0.20         1
#> d[2]      0.95      0.99      1.00      1.00         1
#> d[3]      0.00      0.17      0.43      0.89         1
#> d[5]      0.04      0.76      0.93      0.99         1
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
#> d[1]  0.52    0.01 0.48 -0.44  0.20  0.53  0.86  1.44  1399    1
#> d[2] -1.29    0.01 0.52 -2.33 -1.65 -1.28 -0.92 -0.29  1442    1
#> d[3]  0.05    0.01 0.33 -0.60 -0.18  0.05  0.27  0.67  2210    1
#> d[5] -0.30    0.00 0.22 -0.71 -0.45 -0.30 -0.15  0.12  3191    1
#> lp__ -4.70    0.05 1.91 -9.45 -5.65 -4.37 -3.34 -2.03  1576    1
#> 
#> Samples were drawn using NUTS(diag_e) at Mon Dec  7 17:09:31 2026.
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
#> d[1]   0.54    0.01 0.61  -0.58   0.16   0.52  0.89  1.76  1662    1
#> d[2]  -1.30    0.02 0.70  -2.55  -1.72  -1.32 -0.90  0.04  1870    1
#> d[3]   0.04    0.01 0.47  -0.86  -0.23   0.03  0.30  0.98  2525    1
#> d[5]  -0.29    0.01 0.42  -1.09  -0.50  -0.30 -0.10  0.61  2474    1
#> lp__ -10.83    0.09 3.27 -17.69 -12.87 -10.53 -8.48 -5.23  1266    1
#> tau    0.37    0.02 0.39   0.01   0.11   0.26  0.50  1.35   613    1
#> 
#> Samples were drawn using NUTS(diag_e) at Mon Dec  7 17:09:34 2026.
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
#> Residual deviance: 9.4 (on 11 data points)
#>                pD: 7.1
#>               DIC: 16.5
```

``` r

(mix_dic_RE <- dic(mix_fit_RE))
#> Residual deviance: 9.7 (on 11 data points)
#>                pD: 8.5
#>               DIC: 18.2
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
#> d[4] -0.52 0.48 -1.44 -0.86 -0.53 -0.20  0.44     1440     2000    1
#> d[2] -1.81 0.33 -2.45 -2.03 -1.80 -1.59 -1.17     5249     3149    1
#> d[3] -0.48 0.49 -1.44 -0.80 -0.48 -0.16  0.48     2147     2621    1
#> d[5] -0.82 0.54 -1.85 -1.19 -0.83 -0.46  0.21     1641     2279    1
plot(mix_releff_FE, ref_line = 0)
```

![](example_parkinsons_files/figure-html/mix_releff_FE-1.png)

``` r

(mix_releff_RE <- relative_effects(mix_fit_RE, trt_ref = 1))
#>       mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[4] -0.54 0.61 -1.76 -0.89 -0.52 -0.16  0.58     1799     1302    1
#> d[2] -1.84 0.52 -2.85 -2.11 -1.83 -1.56 -0.86     3923     2455    1
#> d[3] -0.50 0.61 -1.70 -0.86 -0.49 -0.10  0.62     3193     2665    1
#> d[5] -0.83 0.71 -2.23 -1.23 -0.82 -0.39  0.52     2346     2216    1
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
#> pred[4] -1.25 0.52 -2.26 -1.59 -1.24 -0.89 -0.24     1580     2058    1
#> pred[1] -0.72 0.22 -1.14 -0.87 -0.72 -0.58 -0.29     3556     3638    1
#> pred[2] -2.53 0.39 -3.32 -2.79 -2.53 -2.27 -1.77     4673     3361    1
#> pred[3] -1.20 0.53 -2.24 -1.56 -1.20 -0.85 -0.15     2267     2725    1
#> pred[5] -1.54 0.58 -2.66 -1.94 -1.53 -1.16 -0.42     1767     2533    1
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
#> pred[4] -1.27 0.65 -2.58 -1.66 -1.24 -0.86 -0.04     1872     1341    1
#> pred[1] -0.73 0.22 -1.17 -0.88 -0.73 -0.58 -0.31     4051     3817    1
#> pred[2] -2.56 0.57 -3.65 -2.89 -2.55 -2.25 -1.49     4065     2462    1
#> pred[3] -1.23 0.65 -2.49 -1.62 -1.21 -0.81 -0.04     3303     2419    1
#> pred[5] -1.56 0.74 -3.02 -2.00 -1.56 -1.09 -0.15     2435     2397    1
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
#> pred[1: 4] -1.64 0.46 -2.52 -1.96 -1.64 -1.34 -0.74     1854     2529    1
#> pred[1: 1] -1.12 0.44 -1.99 -1.41 -1.11 -0.82 -0.28     3440     3343    1
#> pred[1: 2] -2.93 0.52 -3.94 -3.27 -2.93 -2.57 -1.94     3307     3167    1
#> pred[1: 3] -1.60 0.40 -2.37 -1.87 -1.59 -1.32 -0.82     3285     2876    1
#> pred[1: 5] -1.94 0.52 -2.96 -2.29 -1.94 -1.60 -0.93     2189     2872    1
#> 
#> ---------------------------------------------------------------------- Study: 2 ---- 
#> 
#>             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[2: 4] -1.17 0.52 -2.17 -1.52 -1.17 -0.83 -0.15     1389     1893    1
#> pred[2: 1] -0.65 0.26 -1.16 -0.82 -0.65 -0.47 -0.14     4556     3497    1
#> pred[2: 2] -2.45 0.24 -2.93 -2.61 -2.46 -2.29 -1.99     5231     3712    1
#> pred[2: 3] -1.12 0.53 -2.15 -1.47 -1.14 -0.78 -0.08     2008     2369    1
#> pred[2: 5] -1.47 0.57 -2.57 -1.86 -1.47 -1.08 -0.37     1564     1951    1
#> 
#> ---------------------------------------------------------------------- Study: 3 ---- 
#> 
#>             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[3: 4] -1.12 0.42 -1.91 -1.40 -1.12 -0.83 -0.30     1666     2090    1
#> pred[3: 1] -0.59 0.36 -1.32 -0.84 -0.59 -0.35  0.11     4555     3261    1
#> pred[3: 2] -2.40 0.38 -3.15 -2.66 -2.40 -2.14 -1.65     4212     2974    1
#> pred[3: 3] -1.07 0.47 -2.01 -1.38 -1.07 -0.76 -0.15     2621     2314    1
#> pred[3: 5] -1.41 0.48 -2.35 -1.73 -1.42 -1.10 -0.49     1930     1980    1
plot(mix_pred_FE_studies)
```

![](example_parkinsons_files/figure-html/mix_pred_FE_all-1.png)

We can also produce treatment rankings, rank probabilities, and
cumulative rank probabilities.

``` r

(mix_ranks <- posterior_ranks(mix_fit_FE))
#>         mean   sd 2.5% 25% 50% 75% 97.5% Bulk_ESS Tail_ESS Rhat
#> rank[4] 3.50 0.70    2   3   3   4     5     1865       NA    1
#> rank[1] 4.64 0.79    2   5   5   5     5     1828       NA    1
#> rank[2] 1.05 0.28    1   1   1   1     2     2011     2030    1
#> rank[3] 3.51 0.93    2   3   4   4     5     3016       NA    1
#> rank[5] 2.30 0.70    1   2   2   3     4     2302     2497    1
plot(mix_ranks)
```

![](example_parkinsons_files/figure-html/parkinsons_mix_ranks-1.png)

``` r

(mix_rankprobs <- posterior_rank_probs(mix_fit_FE))
#>      p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5]
#> d[4]      0.00      0.04      0.50      0.38      0.08
#> d[1]      0.00      0.04      0.06      0.11      0.79
#> d[2]      0.96      0.04      0.01      0.00      0.00
#> d[3]      0.00      0.17      0.25      0.45      0.12
#> d[5]      0.04      0.71      0.18      0.06      0.01
plot(mix_rankprobs)
```

![](example_parkinsons_files/figure-html/parkinsons_mix_rankprobs-1.png)

``` r

(mix_cumrankprobs <- posterior_rank_probs(mix_fit_FE, cumulative = TRUE))
#>      p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5]
#> d[4]      0.00      0.04      0.54      0.92         1
#> d[1]      0.00      0.04      0.11      0.21         1
#> d[2]      0.96      0.99      1.00      1.00         1
#> d[3]      0.00      0.18      0.43      0.88         1
#> d[5]      0.04      0.75      0.92      0.99         1
plot(mix_cumrankprobs)
```

![](example_parkinsons_files/figure-html/parkinsons_mix_cumrankprobs-1.png)

## References

Dias, S., N. J. Welton, A. J. Sutton, and A. E. Ades. 2011. *NICE DSU
Technical Support Document 2: A Generalised Linear Modelling Framework
for Pair-Wise and Network Meta-Analysis of Randomised Controlled
Trials*. National Institute for Health and Care Excellence.
<https://sheffield.ac.uk/nice-dsu>.
