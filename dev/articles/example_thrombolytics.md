# Example: Thrombolytic treatments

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

This vignette describes the analysis of 50 trials of 8 thrombolytic
drugs (streptokinase, SK; alteplase, t-PA; accelerated alteplase, Acc
t-PA; streptokinase plus alteplase, SK+tPA; reteplase, r-PA;
tenocteplase, TNK; urokinase, UK; anistreptilase, ASPAC) plus
per-cutaneous transluminal coronary angioplasty (PTCA) ([Boland et al.
2003](#ref-Boland2003); [Lu and Ades 2006](#ref-Lu2006); [Dias et al.
2011](#ref-TSD4), [2010](#ref-Dias2010)). The number of deaths in 30 or
35 days following acute myocardial infarction are recorded. The data are
available in this package as `thrombolytics`:

``` r

head(thrombolytics)
#>   studyn trtn      trtc    r     n
#> 1      1    1        SK 1472 20251
#> 2      1    3  Acc t-PA  652 10396
#> 3      1    4 SK + t-PA  723 10374
#> 4      2    1        SK    9   130
#> 5      2    2      t-PA    6   123
#> 6      3    1        SK    5    63
```

## Setting up the network

We begin by setting up the network. We have arm-level count data giving
the number of deaths (`r`) out of the total (`n`) in each arm, so we use
the function
[`set_agd_arm()`](https://dmphillippo.github.io/multinma/dev/reference/set_agd_arm.md).
By default, SK is set as the network reference treatment.

``` r

thrombo_net <- set_agd_arm(thrombolytics, 
                           study = studyn,
                           trt = trtc,
                           r = r, 
                           n = n)
thrombo_net
#> A network with 50 AgD studies (arm-based).
#> 
#> ------------------------------------------------------- AgD studies (arm-based) ---- 
#>  Study Treatment arms              
#>  1     3: SK | Acc t-PA | SK + t-PA
#>  2     2: SK | t-PA                
#>  3     2: SK | t-PA                
#>  4     2: SK | t-PA                
#>  5     2: SK | t-PA                
#>  6     3: SK | ASPAC | t-PA        
#>  7     2: SK | t-PA                
#>  8     2: SK | t-PA                
#>  9     2: SK | t-PA                
#>  10    2: SK | SK + t-PA           
#>  ... plus 40 more studies
#> 
#>  Outcome type: count
#> ------------------------------------------------------------------------------------
#> Total number of treatments: 9
#> Total number of studies: 50
#> Reference treatment is: SK
#> Network is connected
```

Plot the network structure.

``` r

plot(thrombo_net, weight_edges = TRUE, weight_nodes = TRUE)
```

![](example_thrombolytics_files/figure-html/thrombo_net_plot-1.png)

## Fixed effects NMA

Following TSD 4 ([Dias et al. 2011](#ref-TSD4)), we fit a fixed effects
NMA model, using the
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
function. By default, this will use a Binomial likelihood and a logit
link function, auto-detected from the data.

``` r

thrombo_fit <- nma(thrombo_net, 
                   trt_effects = "fixed",
                   prior_intercept = normal(scale = 100),
                   prior_trt = normal(scale = 100))
#> Note: Setting "SK" as the network reference treatment.
```

Basic parameter summaries are given by the
[`print()`](https://rdrr.io/r/base/print.html) method:

``` r

thrombo_fit
#> A fixed effects NMA with a binomial likelihood (logit link).
#> Inference for Stan model: binomial_1par.
#> 4 chains, each with iter=2000; warmup=1000; thin=1; 
#> post-warmup draws per chain=1000, total post-warmup draws=4000.
#> 
#>                   mean se_mean   sd      2.5%       25%       50%       75%     97.5% n_eff
#> d[Acc t-PA]      -0.18    0.00 0.04     -0.27     -0.21     -0.18     -0.15     -0.09  2800
#> d[ASPAC]          0.02    0.00 0.04     -0.06     -0.01      0.01      0.04      0.09  6240
#> d[PTCA]          -0.48    0.00 0.10     -0.67     -0.54     -0.48     -0.41     -0.28  4577
#> d[r-PA]          -0.12    0.00 0.06     -0.25     -0.16     -0.12     -0.08     -0.01  3602
#> d[SK + t-PA]     -0.05    0.00 0.05     -0.14     -0.08     -0.05     -0.02      0.04  5683
#> d[t-PA]           0.00    0.00 0.03     -0.06     -0.02      0.00      0.02      0.06  4984
#> d[TNK]           -0.17    0.00 0.08     -0.32     -0.22     -0.17     -0.12     -0.02  4037
#> d[UK]            -0.21    0.00 0.22     -0.63     -0.37     -0.21     -0.06      0.23  4786
#> lp__         -43042.89    0.13 5.32 -43053.75 -43046.38 -43042.60 -43039.14 -43033.25  1693
#>              Rhat
#> d[Acc t-PA]     1
#> d[ASPAC]        1
#> d[PTCA]         1
#> d[r-PA]         1
#> d[SK + t-PA]    1
#> d[t-PA]         1
#> d[TNK]          1
#> d[UK]           1
#> lp__            1
#> 
#> Samples were drawn using NUTS(diag_e) at Fri Dec 18 16:26:37 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
```

By default, summaries of the study-specific intercepts \mu_j are hidden,
but could be examined by changing the `pars` argument:

``` r

# Not run
print(thrombo_fit, pars = c("d", "mu"))
```

The prior and posterior distributions can be compared visually using the
[`plot_prior_posterior()`](https://dmphillippo.github.io/multinma/dev/reference/plot_prior_posterior.md)
function:

``` r

plot_prior_posterior(thrombo_fit, prior = "trt")
```

![](example_thrombolytics_files/figure-html/thrombo_pp_plot-1.png)

Model fit can be checked using the
[`dic()`](https://dmphillippo.github.io/multinma/dev/reference/dic.md)
function

``` r

(dic_consistency <- dic(thrombo_fit))
#> Residual deviance: 105.9 (on 102 data points)
#>                pD: 58.8
#>               DIC: 164.7
```

and the residual deviance contributions examined with the corresponding
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method.

``` r

plot(dic_consistency)
```

![](example_thrombolytics_files/figure-html/thrombo_resdev_plot-1.png)

There are a number of points which are not very well fit by the model,
having posterior mean residual deviance contributions greater than 1.

## Checking for inconsistency

> **Note:** The results of the inconsistency models here are slightly
> different to those of Dias et al. ([2010](#ref-Dias2010),
> [2011](#ref-TSD4)), although the overall conclusions are the same.
> This is due to the presence of multi-arm trials and a different
> ordering of treatments, meaning that inconsistency is parameterised
> differently within the multi-arm trials. The same results as Dias et
> al. are obtained if the network is instead set up with `trtn` as the
> treatment variable.

### Unrelated mean effects model

We first fit an unrelated mean effects (UME) model ([Dias et al.
2011](#ref-TSD4)) to assess the consistency assumption. Again, we use
the function
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md),
but now with the argument `consistency = "ume"`.

``` r

thrombo_fit_ume <- nma(thrombo_net, 
                       consistency = "ume",
                       trt_effects = "fixed",
                       prior_intercept = normal(scale = 100),
                       prior_trt = normal(scale = 100))
#> Note: Setting "SK" as the network reference treatment.
thrombo_fit_ume
#> A fixed effects NMA with a binomial likelihood (logit link).
#> An inconsistency model ('ume') was fitted.
#> Inference for Stan model: binomial_1par.
#> 4 chains, each with iter=2000; warmup=1000; thin=1; 
#> post-warmup draws per chain=1000, total post-warmup draws=4000.
#> 
#>                            mean se_mean   sd      2.5%       25%       50%       75%     97.5%
#> d[Acc t-PA vs. SK]        -0.16    0.00 0.05     -0.26     -0.19     -0.16     -0.12     -0.06
#> d[ASPAC vs. SK]            0.01    0.00 0.04     -0.07     -0.02      0.01      0.03      0.08
#> d[PTCA vs. SK]            -0.66    0.00 0.19     -1.04     -0.79     -0.66     -0.54     -0.31
#> d[r-PA vs. SK]            -0.06    0.00 0.09     -0.23     -0.12     -0.06      0.00      0.11
#> d[SK + t-PA vs. SK]       -0.04    0.00 0.05     -0.13     -0.08     -0.04     -0.01      0.05
#> d[t-PA vs. SK]             0.00    0.00 0.03     -0.06     -0.02      0.00      0.02      0.06
#> d[UK vs. SK]              -0.38    0.01 0.52     -1.41     -0.73     -0.38     -0.02      0.63
#> d[ASPAC vs. Acc t-PA]      1.40    0.01 0.41      0.64      1.12      1.39      1.67      2.26
#> d[PTCA vs. Acc t-PA]      -0.22    0.00 0.12     -0.45     -0.30     -0.22     -0.14      0.02
#> d[r-PA vs. Acc t-PA]       0.02    0.00 0.07     -0.11     -0.02      0.02      0.06      0.15
#> d[TNK vs. Acc t-PA]        0.00    0.00 0.06     -0.12     -0.04      0.00      0.05      0.13
#> d[UK vs. Acc t-PA]         0.14    0.01 0.36     -0.55     -0.09      0.14      0.38      0.86
#> d[t-PA vs. ASPAC]          0.30    0.01 0.36     -0.40      0.06      0.30      0.53      1.01
#> d[t-PA vs. PTCA]           0.54    0.01 0.42     -0.28      0.26      0.53      0.81      1.41
#> d[UK vs. t-PA]            -0.30    0.00 0.34     -0.97     -0.53     -0.30     -0.07      0.36
#> lp__                  -43039.79    0.16 5.87 -43052.42 -43043.50 -43039.44 -43035.58 -43029.47
#>                       n_eff Rhat
#> d[Acc t-PA vs. SK]     6019    1
#> d[ASPAC vs. SK]        5280    1
#> d[PTCA vs. SK]         5673    1
#> d[r-PA vs. SK]         6231    1
#> d[SK + t-PA vs. SK]    4918    1
#> d[t-PA vs. SK]         4661    1
#> d[UK vs. SK]           6069    1
#> d[ASPAC vs. Acc t-PA]  3852    1
#> d[PTCA vs. Acc t-PA]   4883    1
#> d[r-PA vs. Acc t-PA]   5910    1
#> d[TNK vs. Acc t-PA]    6662    1
#> d[UK vs. Acc t-PA]     4880    1
#> d[t-PA vs. ASPAC]      4060    1
#> d[t-PA vs. PTCA]       3867    1
#> d[UK vs. t-PA]         5254    1
#> lp__                   1405    1
#> 
#> Samples were drawn using NUTS(diag_e) at Fri Dec 18 16:26:49 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
```

Comparing the model fit statistics

``` r

dic_consistency
#> Residual deviance: 105.9 (on 102 data points)
#>                pD: 58.8
#>               DIC: 164.7
(dic_ume <- dic(thrombo_fit_ume))
#> Residual deviance: 99.7 (on 102 data points)
#>                pD: 66
#>               DIC: 165.7
```

Whilst the UME model fits the data better, having a lower residual
deviance, the additional parameters in the UME model mean that the DIC
is very similar between both models. However, it is also important to
examine the individual contributions to model fit of each data point
under the two models (a so-called “dev-dev” plot). Passing two `nma_dic`
objects produced by the
[`dic()`](https://dmphillippo.github.io/multinma/dev/reference/dic.md)
function to the [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
method produces this dev-dev plot:

``` r

plot(dic_consistency, dic_ume, show_uncertainty = FALSE)
```

![](example_thrombolytics_files/figure-html/thrombo_devdev_plot-1.png)

The four points lying in the lower right corner of the plot have much
lower posterior mean residual deviance under the UME model, indicating
that these data are potentially inconsistent. These points correspond to
trials 44 and 45, the only two trials comparing Acc t-PA to ASPAC. The
ASPAC vs. Acc t-PA estimates are very different under the consistency
model and inconsistency (UME) model, suggesting that these two trials
may be systematically different from the others in the network.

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

thrombo_nodesplit <- nma(thrombo_net, 
                         consistency = "nodesplit",
                         trt_effects = "fixed",
                         prior_intercept = normal(scale = 100),
                         prior_trt = normal(scale = 100))
#> Fitting model 1 of 15, node-split: Acc t-PA vs. SK
#> Note: Setting "SK" as the network reference treatment.
#> Fitting model 2 of 15, node-split: ASPAC vs. SK
#> Note: Setting "SK" as the network reference treatment.
#> Fitting model 3 of 15, node-split: PTCA vs. SK
#> Note: Setting "SK" as the network reference treatment.
#> Fitting model 4 of 15, node-split: r-PA vs. SK
#> Note: Setting "SK" as the network reference treatment.
#> Fitting model 5 of 15, node-split: t-PA vs. SK
#> Note: Setting "SK" as the network reference treatment.
#> Fitting model 6 of 15, node-split: UK vs. SK
#> Note: Setting "SK" as the network reference treatment.
#> Fitting model 7 of 15, node-split: ASPAC vs. Acc t-PA
#> Note: Setting "SK" as the network reference treatment.
#> Fitting model 8 of 15, node-split: PTCA vs. Acc t-PA
#> Note: Setting "SK" as the network reference treatment.
#> Fitting model 9 of 15, node-split: r-PA vs. Acc t-PA
#> Note: Setting "SK" as the network reference treatment.
#> Fitting model 10 of 15, node-split: SK + t-PA vs. Acc t-PA
#> Note: Setting "SK" as the network reference treatment.
#> Fitting model 11 of 15, node-split: UK vs. Acc t-PA
#> Note: Setting "SK" as the network reference treatment.
#> Fitting model 12 of 15, node-split: t-PA vs. ASPAC
#> Note: Setting "SK" as the network reference treatment.
#> Fitting model 13 of 15, node-split: t-PA vs. PTCA
#> Note: Setting "SK" as the network reference treatment.
#> Fitting model 14 of 15, node-split: UK vs. t-PA
#> Note: Setting "SK" as the network reference treatment.
#> Fitting model 15 of 15, consistency model
#> Note: Setting "SK" as the network reference treatment.
```

The [`summary()`](https://rdrr.io/r/base/summary.html) method summarises
the node-splitting results, displaying the direct and indirect estimates
d\_\mathrm{dir} and d\_\mathrm{ind} from each node-split model, the
network estimate d\_\mathrm{net} from the consistency model, the
inconsistency factor \omega = d\_\mathrm{dir} - d\_\mathrm{ind}, and a
Bayesian p-value for inconsistency on each comparison. The DIC model fit
statistics are also provided. (If a random effects model was fitted, the
heterogeneity standard deviation \tau under each node-split model and
under the consistency model would also be displayed.)

``` r

summary(thrombo_nodesplit)
#> Node-splitting models fitted for 14 comparisons.
#> 
#> ---------------------------------------------------- Node-split Acc t-PA vs. SK ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net -0.18 0.04 -0.26 -0.21 -0.18 -0.15 -0.09     2899     3104    1
#> d_dir -0.16 0.05 -0.25 -0.19 -0.16 -0.13 -0.07     3538     3569    1
#> d_ind -0.25 0.09 -0.43 -0.31 -0.25 -0.18 -0.07      732     1314    1
#> omega  0.09 0.10 -0.12  0.02  0.09  0.16  0.30      820     1574    1
#> 
#> Residual deviance: 106 (on 102 data points)
#>                pD: 59.5
#>               DIC: 165.5
#> 
#> Bayesian p-value: 0.4
#> 
#> ------------------------------------------------------- Node-split ASPAC vs. SK ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net  0.02 0.04 -0.06 -0.01  0.02  0.04  0.08     4892     3241    1
#> d_dir  0.01 0.04 -0.07 -0.02  0.01  0.03  0.08     4684     3247    1
#> d_ind  0.42 0.25 -0.08  0.25  0.42  0.60  0.92     2264     2281    1
#> omega -0.42 0.26 -0.92 -0.59 -0.42 -0.24  0.08     2318     2350    1
#> 
#> Residual deviance: 104.1 (on 102 data points)
#>                pD: 59.6
#>               DIC: 163.7
#> 
#> Bayesian p-value: 0.1
#> 
#> -------------------------------------------------------- Node-split PTCA vs. SK ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net -0.47 0.10 -0.67 -0.54 -0.47 -0.40 -0.28     3910     3227    1
#> d_dir -0.67 0.19 -1.03 -0.80 -0.67 -0.54 -0.30     5466     3338    1
#> d_ind -0.39 0.12 -0.63 -0.47 -0.39 -0.31 -0.15     3093     3390    1
#> omega -0.28 0.22 -0.71 -0.42 -0.28 -0.13  0.16     4185     3282    1
#> 
#> Residual deviance: 105.7 (on 102 data points)
#>                pD: 60
#>               DIC: 165.6
#> 
#> Bayesian p-value: 0.23
#> 
#> -------------------------------------------------------- Node-split r-PA vs. SK ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net -0.12 0.06 -0.24 -0.16 -0.12 -0.08 -0.01     3649     3259    1
#> d_dir -0.06 0.09 -0.23 -0.12 -0.06  0.00  0.11     5905     3196    1
#> d_ind -0.18 0.08 -0.33 -0.23 -0.18 -0.12 -0.02     2581     2877    1
#> omega  0.12 0.12 -0.11  0.04  0.12  0.20  0.34     2990     2956    1
#> 
#> Residual deviance: 106.3 (on 102 data points)
#>                pD: 60
#>               DIC: 166.4
#> 
#> Bayesian p-value: 0.32
#> 
#> -------------------------------------------------------- Node-split t-PA vs. SK ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net  0.00 0.03 -0.06 -0.02  0.00  0.02  0.06     4550     3300    1
#> d_dir  0.00 0.03 -0.06 -0.02  0.00  0.02  0.06     4000     3161    1
#> d_ind  0.19 0.24 -0.27  0.03  0.19  0.35  0.66     1342     2401    1
#> omega -0.19 0.24 -0.66 -0.35 -0.20 -0.03  0.27     1357     2377    1
#> 
#> Residual deviance: 106.5 (on 102 data points)
#>                pD: 60
#>               DIC: 166.5
#> 
#> Bayesian p-value: 0.43
#> 
#> ---------------------------------------------------------- Node-split UK vs. SK ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net -0.20 0.22 -0.63 -0.34 -0.20 -0.05  0.21     4148     2909    1
#> d_dir -0.37 0.52 -1.39 -0.72 -0.37 -0.02  0.60     5506     3283    1
#> d_ind -0.17 0.25 -0.67 -0.34 -0.17 -0.01  0.30     4012     3329    1
#> omega -0.20 0.57 -1.31 -0.58 -0.20  0.17  0.92     5199     3758    1
#> 
#> Residual deviance: 106.9 (on 102 data points)
#>                pD: 59.8
#>               DIC: 166.8
#> 
#> Bayesian p-value: 0.73
#> 
#> ------------------------------------------------- Node-split ASPAC vs. Acc t-PA ---- 
#> 
#>       mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net 0.19 0.05 0.09 0.16 0.19 0.23  0.30     3658     3210    1
#> d_dir 1.40 0.41 0.64 1.12 1.38 1.68  2.27     4153     2791    1
#> d_ind 0.17 0.06 0.06 0.13 0.17 0.20  0.27     3031     3125    1
#> omega 1.24 0.42 0.46 0.95 1.22 1.52  2.10     3924     2983    1
#> 
#> Residual deviance: 96.8 (on 102 data points)
#>                pD: 59.7
#>               DIC: 156.4
#> 
#> Bayesian p-value: <0.01
#> 
#> -------------------------------------------------- Node-split PTCA vs. Acc t-PA ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net -0.30 0.10 -0.49 -0.36 -0.29 -0.23 -0.11     5066     3357    1
#> d_dir -0.22 0.12 -0.45 -0.30 -0.22 -0.14  0.01     4358     3086    1
#> d_ind -0.48 0.18 -0.82 -0.60 -0.48 -0.36 -0.13     3158     3249    1
#> omega  0.26 0.22 -0.17  0.12  0.26  0.41  0.68     2931     2776    1
#> 
#> Residual deviance: 105.3 (on 102 data points)
#>                pD: 59.6
#>               DIC: 164.9
#> 
#> Bayesian p-value: 0.23
#> 
#> -------------------------------------------------- Node-split r-PA vs. Acc t-PA ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net  0.05 0.06 -0.05  0.01  0.06  0.09  0.16     5566     3648    1
#> d_dir  0.02 0.07 -0.11 -0.02  0.02  0.06  0.15     5149     3334    1
#> d_ind  0.13 0.10 -0.06  0.07  0.13  0.20  0.32     1827     2507    1
#> omega -0.11 0.12 -0.34 -0.19 -0.11 -0.03  0.12     1814     2204    1
#> 
#> Residual deviance: 105.9 (on 102 data points)
#>                pD: 59.6
#>               DIC: 165.5
#> 
#> Bayesian p-value: 0.33
#> 
#> --------------------------------------------- Node-split SK + t-PA vs. Acc t-PA ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net  0.13 0.05  0.02  0.09  0.13  0.16  0.24     5541     3437    1
#> d_dir  0.13 0.05  0.02  0.09  0.13  0.16  0.23     3650     3298    1
#> d_ind  0.63 0.70 -0.65  0.15  0.62  1.07  2.05     2580     2268    1
#> omega -0.50 0.70 -1.92 -0.95 -0.49 -0.03  0.79     2581     2235    1
#> 
#> Residual deviance: 106.8 (on 102 data points)
#>                pD: 60.1
#>               DIC: 167
#> 
#> Bayesian p-value: 0.48
#> 
#> ---------------------------------------------------- Node-split UK vs. Acc t-PA ---- 
#> 
#>        mean   sd  2.5%   25%   50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net -0.02 0.22 -0.46 -0.16 -0.02 0.13  0.40     4256     3009    1
#> d_dir  0.15 0.36 -0.53 -0.10  0.15 0.39  0.86     4501     3136    1
#> d_ind -0.14 0.29 -0.70 -0.33 -0.14 0.05  0.44     3573     3424    1
#> omega  0.29 0.46 -0.62 -0.03  0.29 0.60  1.21     3278     3147    1
#> 
#> Residual deviance: 106.5 (on 102 data points)
#>                pD: 59.6
#>               DIC: 166.1
#> 
#> Bayesian p-value: 0.53
#> 
#> ----------------------------------------------------- Node-split t-PA vs. ASPAC ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net -0.01 0.04 -0.09 -0.04 -0.01  0.01  0.06     6447     3305    1
#> d_dir -0.02 0.04 -0.10 -0.05 -0.02  0.00  0.05     4847     3169    1
#> d_ind  0.02 0.06 -0.10 -0.02  0.02  0.07  0.14     3528     3358    1
#> omega -0.05 0.06 -0.16 -0.09 -0.05 -0.01  0.07     3380     2990    1
#> 
#> Residual deviance: 105.9 (on 102 data points)
#>                pD: 59.4
#>               DIC: 165.4
#> 
#> Bayesian p-value: 0.43
#> 
#> ------------------------------------------------------ Node-split t-PA vs. PTCA ---- 
#> 
#>       mean   sd  2.5%   25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net 0.48 0.11  0.27  0.40 0.47 0.55  0.69     3920     3253    1
#> d_dir 0.53 0.41 -0.27  0.26 0.52 0.80  1.35     4723     3520    1
#> d_ind 0.48 0.11  0.27  0.40 0.47 0.55  0.69     3609     2928    1
#> omega 0.05 0.43 -0.76 -0.22 0.04 0.33  0.88     4228     3440    1
#> 
#> Residual deviance: 106.3 (on 102 data points)
#>                pD: 59.1
#>               DIC: 165.4
#> 
#> Bayesian p-value: 0.93
#> 
#> -------------------------------------------------------- Node-split UK vs. t-PA ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net -0.20 0.21 -0.64 -0.34 -0.20 -0.05  0.22     4258     2773    1
#> d_dir -0.30 0.34 -0.96 -0.53 -0.30 -0.06  0.37     5405     3159    1
#> d_ind -0.14 0.29 -0.69 -0.33 -0.15  0.05  0.42     4195     3088    1
#> omega -0.16 0.44 -1.03 -0.45 -0.16  0.14  0.68     4391     3476    1
#> 
#> Residual deviance: 107.2 (on 102 data points)
#>                pD: 60.1
#>               DIC: 167.2
#> 
#> Bayesian p-value: 0.72
```

Node-splitting the ASPAC vs. Acc t-PA comparison results the lowest DIC,
and this is lower than the consistency model. The posterior distribution
for the inconsistency factor \omega for this comparison lies far from 0
and the Bayesian p-value for inconsistency is small (\< 0.01), meaning
that there is substantial disagreement between the direct and indirect
evidence on this comparison.

We can visually compare the direct, indirect, and network estimates
using the [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
method.

``` r

plot(thrombo_nodesplit)
```

![](example_thrombolytics_files/figure-html/thrombo_nodesplit-1.png)

We can also plot the posterior distributions of the inconsistency
factors \omega, again using the
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method. Here,
we specify a “halfeye” plot of the posterior density with median and
credible intervals, and customise the plot layout with standard
`ggplot2` functions.

``` r

plot(thrombo_nodesplit, pars = "omega", stat = "halfeye", ref_line = 0) +
  ggplot2::aes(y = comparison) +
  ggplot2::facet_null()
```

![](example_thrombolytics_files/figure-html/thrombo_nodesplit_omega-1.png)

Notice again that the posterior distribution of the inconsistency factor
for the ASPAC vs. Acc t-PA comparison lies far from 0, indicating
substantial inconsistency between the direct and indirect evidence on
this comparison.

## Further results

Relative effects for all pairwise contrasts between treatments can be
produced using the
[`relative_effects()`](https://dmphillippo.github.io/multinma/dev/reference/relative_effects.md)
function, with `all_contrasts = TRUE`.

``` r

(thrombo_releff <- relative_effects(thrombo_fit, all_contrasts = TRUE))
#>                            mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[Acc t-PA vs. SK]        -0.18 0.04 -0.27 -0.21 -0.18 -0.15 -0.09     2846     2853    1
#> d[ASPAC vs. SK]            0.02 0.04 -0.06 -0.01  0.01  0.04  0.09     6126     3870    1
#> d[PTCA vs. SK]            -0.48 0.10 -0.67 -0.54 -0.48 -0.41 -0.28     4600     3269    1
#> d[r-PA vs. SK]            -0.12 0.06 -0.25 -0.16 -0.12 -0.08 -0.01     3628     3046    1
#> d[SK + t-PA vs. SK]       -0.05 0.05 -0.14 -0.08 -0.05 -0.02  0.04     5779     3620    1
#> d[t-PA vs. SK]             0.00 0.03 -0.06 -0.02  0.00  0.02  0.06     4831     3513    1
#> d[TNK vs. SK]             -0.17 0.08 -0.32 -0.22 -0.17 -0.12 -0.02     4079     2896    1
#> d[UK vs. SK]              -0.21 0.22 -0.63 -0.37 -0.21 -0.06  0.23     4819     3582    1
#> d[ASPAC vs. Acc t-PA]      0.19 0.06  0.08  0.16  0.19  0.23  0.30     3854     3439    1
#> d[PTCA vs. Acc t-PA]      -0.30 0.10 -0.49 -0.36 -0.30 -0.23 -0.11     6336     2927    1
#> d[r-PA vs. Acc t-PA]       0.05 0.06 -0.06  0.02  0.05  0.09  0.16     5644     3427    1
#> d[SK + t-PA vs. Acc t-PA]  0.13 0.05  0.02  0.09  0.13  0.16  0.23     5462     3586    1
#> d[t-PA vs. Acc t-PA]       0.18 0.05  0.08  0.15  0.18  0.21  0.28     3512     3267    1
#> d[TNK vs. Acc t-PA]        0.01 0.06 -0.12 -0.04  0.01  0.05  0.13     5843     3434    1
#> d[UK vs. Acc t-PA]        -0.03 0.22 -0.46 -0.19 -0.03  0.12  0.41     5031     3585    1
#> d[PTCA vs. ASPAC]         -0.49 0.11 -0.70 -0.56 -0.49 -0.42 -0.29     4883     3237    1
#> d[r-PA vs. ASPAC]         -0.14 0.07 -0.28 -0.19 -0.14 -0.09  0.00     4426     3470    1
#> d[SK + t-PA vs. ASPAC]    -0.06 0.06 -0.18 -0.10 -0.06 -0.03  0.05     6589     3529    1
#> d[t-PA vs. ASPAC]         -0.01 0.04 -0.09 -0.04 -0.01  0.01  0.06     6371     3238    1
#> d[TNK vs. ASPAC]          -0.19 0.08 -0.35 -0.24 -0.19 -0.13 -0.03     4604     3036    1
#> d[UK vs. ASPAC]           -0.22 0.22 -0.64 -0.38 -0.22 -0.07  0.22     4840     3796    1
#> d[r-PA vs. PTCA]           0.35 0.11  0.14  0.28  0.35  0.43  0.57     6208     2895    1
#> d[SK + t-PA vs. PTCA]      0.43 0.10  0.23  0.35  0.43  0.49  0.63     5842     3288    1
#> d[t-PA vs. PTCA]           0.48 0.10  0.27  0.41  0.48  0.55  0.68     4719     3374    1
#> d[TNK vs. PTCA]            0.30 0.12  0.08  0.22  0.30  0.38  0.54     5949     3307    1
#> d[UK vs. PTCA]             0.27 0.24 -0.20  0.10  0.27  0.44  0.73     5336     3800    1
#> d[SK + t-PA vs. r-PA]      0.07 0.07 -0.07  0.03  0.07  0.12  0.21     6176     2963    1
#> d[t-PA vs. r-PA]           0.13 0.07 -0.01  0.08  0.12  0.17  0.26     3962     2490    1
#> d[TNK vs. r-PA]           -0.05 0.08 -0.21 -0.10 -0.05  0.01  0.12     7811     3100    1
#> d[UK vs. r-PA]            -0.08 0.23 -0.52 -0.24 -0.09  0.08  0.38     4978     3548    1
#> d[t-PA vs. SK + t-PA]      0.05 0.05 -0.06  0.01  0.05  0.09  0.16     5792     3262    1
#> d[TNK vs. SK + t-PA]      -0.12 0.08 -0.28 -0.18 -0.12 -0.07  0.04     5897     3293    1
#> d[UK vs. SK + t-PA]       -0.16 0.23 -0.59 -0.32 -0.16  0.00  0.29     5039     3717    1
#> d[TNK vs. t-PA]           -0.17 0.08 -0.33 -0.23 -0.17 -0.12 -0.01     4215     3130    1
#> d[UK vs. t-PA]            -0.21 0.22 -0.63 -0.37 -0.21 -0.06  0.22     4842     3738    1
#> d[UK vs. TNK]             -0.04 0.23 -0.48 -0.19 -0.04  0.12  0.41     5037     3418    1
plot(thrombo_releff, ref_line = 0)
```

![](example_thrombolytics_files/figure-html/thrombo_releff-1.png)

Treatment rankings, rank probabilities, and cumulative rank
probabilities.

``` r

(thrombo_ranks <- posterior_ranks(thrombo_fit))
#>                 mean   sd 2.5% 25% 50% 75% 97.5% Bulk_ESS Tail_ESS Rhat
#> rank[SK]        7.47 0.97    6   7   7   8     9     3992       NA    1
#> rank[Acc t-PA]  3.18 0.81    2   3   3   4     5     4300     2680    1
#> rank[ASPAC]     7.95 1.13    5   7   8   9     9     4826       NA    1
#> rank[PTCA]      1.14 0.36    1   1   1   1     2     4165     4040    1
#> rank[r-PA]      4.40 1.18    2   4   4   5     7     4832     3497    1
#> rank[SK + t-PA] 5.98 1.20    4   5   6   6     9     4960       NA    1
#> rank[t-PA]      7.50 1.10    5   7   8   8     9     4613       NA    1
#> rank[TNK]       3.49 1.24    2   3   3   4     6     5829     3463    1
#> rank[UK]        3.88 2.70    1   2   2   5     9     4866       NA    1
plot(thrombo_ranks)
```

![](example_thrombolytics_files/figure-html/thrombo_ranks-1.png)

``` r

(thrombo_rankprobs <- posterior_rank_probs(thrombo_fit))
#>              p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5] p_rank[6] p_rank[7] p_rank[8]
#> d[SK]             0.00      0.00      0.00      0.00      0.01      0.14      0.37      0.31
#> d[Acc t-PA]       0.00      0.21      0.45      0.29      0.04      0.00      0.00      0.00
#> d[ASPAC]          0.00      0.00      0.00      0.00      0.02      0.10      0.19      0.27
#> d[PTCA]           0.86      0.13      0.00      0.00      0.00      0.00      0.00      0.00
#> d[r-PA]           0.00      0.06      0.14      0.31      0.38      0.09      0.01      0.01
#> d[SK + t-PA]      0.00      0.00      0.01      0.06      0.26      0.45      0.10      0.07
#> d[t-PA]           0.00      0.00      0.00      0.00      0.03      0.15      0.30      0.31
#> d[TNK]            0.00      0.23      0.32      0.25      0.15      0.03      0.01      0.01
#> d[UK]             0.13      0.37      0.07      0.08      0.10      0.05      0.02      0.03
#>              p_rank[9]
#> d[SK]             0.16
#> d[Acc t-PA]       0.00
#> d[ASPAC]          0.42
#> d[PTCA]           0.00
#> d[r-PA]           0.01
#> d[SK + t-PA]      0.05
#> d[t-PA]           0.21
#> d[TNK]            0.00
#> d[UK]             0.15
plot(thrombo_rankprobs)
```

![](example_thrombolytics_files/figure-html/thrombo_rankprobs-1.png)

``` r

(thrombo_cumrankprobs <- posterior_rank_probs(thrombo_fit, cumulative = TRUE))
#>              p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5] p_rank[6] p_rank[7] p_rank[8]
#> d[SK]             0.00      0.00      0.00      0.00      0.01      0.15      0.53      0.84
#> d[Acc t-PA]       0.00      0.21      0.66      0.95      1.00      1.00      1.00      1.00
#> d[ASPAC]          0.00      0.00      0.00      0.00      0.03      0.12      0.31      0.58
#> d[PTCA]           0.86      1.00      1.00      1.00      1.00      1.00      1.00      1.00
#> d[r-PA]           0.00      0.06      0.20      0.51      0.88      0.97      0.98      0.99
#> d[SK + t-PA]      0.00      0.00      0.01      0.07      0.33      0.78      0.88      0.95
#> d[t-PA]           0.00      0.00      0.00      0.00      0.04      0.18      0.48      0.79
#> d[TNK]            0.00      0.23      0.55      0.80      0.95      0.98      0.99      1.00
#> d[UK]             0.13      0.51      0.58      0.66      0.76      0.81      0.83      0.85
#>              p_rank[9]
#> d[SK]                1
#> d[Acc t-PA]          1
#> d[ASPAC]             1
#> d[PTCA]              1
#> d[r-PA]              1
#> d[SK + t-PA]         1
#> d[t-PA]              1
#> d[TNK]               1
#> d[UK]                1
plot(thrombo_cumrankprobs)
```

![](example_thrombolytics_files/figure-html/thrombo_cumrankprobs-1.png)

## References

Boland, A., Y. Dundar, A. Bagust, et al. 2003. “Early Thrombolysis for
the Treatment of Acute Myocardial Infarction: A Systematic Review and
Economic Evaluation.” *Health Technology Assessment* 7 (15).
<https://doi.org/10.3310/hta7150>.

Dias, S., N. J. Welton, D. M. Caldwell, and A. E. Ades. 2010. “Checking
Consistency in Mixed Treatment Comparison Meta-Analysis.” *Statistics in
Medicine* 29 (7-8): 932–44. <https://doi.org/10.1002/sim.3767>.

Dias, S., N. J. Welton, A. J. Sutton, D. M. Caldwell, G. Lu, and A. E.
Ades. 2011. *NICE DSU Technical Support Document 4: Inconsistency in
Networks of Evidence Based on Randomised Controlled Trials*. National
Institute for Health and Care Excellence.
<https://sheffield.ac.uk/nice-dsu>.

Lu, G. B., and A. E. Ades. 2006. “Assessing Evidence Inconsistency in
Mixed Treatment Comparisons.” *Journal of the American Statistical
Association* 101 (474): 447–59.
<https://doi.org/10.1198/016214505000001302>.
