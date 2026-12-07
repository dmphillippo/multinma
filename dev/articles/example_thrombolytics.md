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
#> d[Acc t-PA]      -0.18    0.00 0.04     -0.26     -0.20     -0.18     -0.15     -0.09  2973
#> d[ASPAC]          0.02    0.00 0.04     -0.06     -0.01      0.02      0.04      0.09  5057
#> d[PTCA]          -0.47    0.00 0.10     -0.67     -0.54     -0.47     -0.41     -0.28  4343
#> d[r-PA]          -0.12    0.00 0.06     -0.24     -0.16     -0.12     -0.08      0.00  3952
#> d[SK + t-PA]     -0.05    0.00 0.05     -0.14     -0.08     -0.05     -0.02      0.04  5021
#> d[t-PA]           0.00    0.00 0.03     -0.06     -0.02      0.00      0.02      0.06  4563
#> d[TNK]           -0.17    0.00 0.08     -0.32     -0.22     -0.17     -0.12     -0.02  3848
#> d[UK]            -0.20    0.00 0.22     -0.63     -0.35     -0.20     -0.06      0.23  4419
#> lp__         -43042.60    0.14 5.38 -43053.79 -43046.08 -43042.37 -43038.80 -43032.85  1568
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
#> Samples were drawn using NUTS(diag_e) at Mon Dec  7 17:17:28 2026.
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
#> Residual deviance: 105.4 (on 102 data points)
#>                pD: 58.2
#>               DIC: 163.5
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
#> d[Acc t-PA vs. SK]        -0.16    0.00 0.05     -0.25     -0.19     -0.16     -0.12     -0.07
#> d[ASPAC vs. SK]            0.01    0.00 0.04     -0.07     -0.02      0.01      0.03      0.08
#> d[PTCA vs. SK]            -0.67    0.00 0.18     -1.03     -0.79     -0.67     -0.54     -0.31
#> d[r-PA vs. SK]            -0.06    0.00 0.09     -0.24     -0.12     -0.06      0.00      0.11
#> d[SK + t-PA vs. SK]       -0.04    0.00 0.05     -0.14     -0.08     -0.04     -0.01      0.05
#> d[t-PA vs. SK]             0.00    0.00 0.03     -0.06     -0.02      0.00      0.02      0.06
#> d[UK vs. SK]              -0.36    0.01 0.52     -1.42     -0.70     -0.36     -0.01      0.64
#> d[ASPAC vs. Acc t-PA]      1.41    0.01 0.42      0.63      1.12      1.39      1.68      2.27
#> d[PTCA vs. Acc t-PA]      -0.21    0.00 0.12     -0.45     -0.29     -0.21     -0.14      0.01
#> d[r-PA vs. Acc t-PA]       0.02    0.00 0.07     -0.11     -0.03      0.02      0.06      0.15
#> d[TNK vs. Acc t-PA]        0.00    0.00 0.07     -0.13     -0.04      0.00      0.05      0.13
#> d[UK vs. Acc t-PA]         0.14    0.01 0.36     -0.55     -0.11      0.13      0.38      0.88
#> d[t-PA vs. ASPAC]          0.29    0.01 0.35     -0.40      0.04      0.29      0.52      0.98
#> d[t-PA vs. PTCA]           0.53    0.01 0.41     -0.27      0.25      0.53      0.81      1.35
#> d[UK vs. t-PA]            -0.30    0.00 0.35     -0.99     -0.53     -0.29     -0.06      0.37
#> lp__                  -43039.87    0.14 5.66 -43051.88 -43043.51 -43039.50 -43035.91 -43029.67
#>                       n_eff Rhat
#> d[Acc t-PA vs. SK]     5646    1
#> d[ASPAC vs. SK]        5116    1
#> d[PTCA vs. SK]         4621    1
#> d[r-PA vs. SK]         4796    1
#> d[SK + t-PA vs. SK]    4964    1
#> d[t-PA vs. SK]         4982    1
#> d[UK vs. SK]           4956    1
#> d[ASPAC vs. Acc t-PA]  3438    1
#> d[PTCA vs. Acc t-PA]   4924    1
#> d[r-PA vs. Acc t-PA]   5423    1
#> d[TNK vs. Acc t-PA]    5493    1
#> d[UK vs. Acc t-PA]     4331    1
#> d[t-PA vs. ASPAC]      3748    1
#> d[t-PA vs. PTCA]       3862    1
#> d[UK vs. t-PA]         5175    1
#> lp__                   1711    1
#> 
#> Samples were drawn using NUTS(diag_e) at Mon Dec  7 17:17:35 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
```

Comparing the model fit statistics

``` r

dic_consistency
#> Residual deviance: 105.4 (on 102 data points)
#>                pD: 58.2
#>               DIC: 163.5
(dic_ume <- dic(thrombo_fit_ume))
#> Residual deviance: 99.9 (on 102 data points)
#>                pD: 66.2
#>               DIC: 166.1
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
#> d_net -0.18 0.04 -0.27 -0.21 -0.18 -0.15 -0.09     2460     2738 1.00
#> d_dir -0.16 0.05 -0.25 -0.19 -0.16 -0.12 -0.07     4057     3623 1.00
#> d_ind -0.25 0.09 -0.43 -0.31 -0.25 -0.18 -0.06      614      917 1.01
#> omega  0.09 0.11 -0.12  0.02  0.09  0.16  0.30      644     1237 1.01
#> 
#> Residual deviance: 106.1 (on 102 data points)
#>                pD: 59.6
#>               DIC: 165.7
#> 
#> Bayesian p-value: 0.4
#> 
#> ------------------------------------------------------- Node-split ASPAC vs. SK ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net  0.02 0.04 -0.06 -0.01  0.02  0.04  0.09     5475     3555    1
#> d_dir  0.01 0.04 -0.07 -0.02  0.01  0.03  0.08     4293     3136    1
#> d_ind  0.43 0.25 -0.07  0.26  0.42  0.59  0.92     2439     2915    1
#> omega -0.42 0.25 -0.92 -0.59 -0.42 -0.25  0.09     2552     2880    1
#> 
#> Residual deviance: 104.4 (on 102 data points)
#>                pD: 59.8
#>               DIC: 164.2
#> 
#> Bayesian p-value: 0.1
#> 
#> -------------------------------------------------------- Node-split PTCA vs. SK ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net -0.48 0.10 -0.67 -0.54 -0.47 -0.41 -0.28     4070     3487    1
#> d_dir -0.67 0.19 -1.04 -0.79 -0.67 -0.54 -0.29     5438     3640    1
#> d_ind -0.40 0.12 -0.63 -0.48 -0.40 -0.32 -0.16     3398     3400    1
#> omega -0.27 0.22 -0.71 -0.42 -0.28 -0.12  0.14     4674     3819    1
#> 
#> Residual deviance: 105.4 (on 102 data points)
#>                pD: 59.8
#>               DIC: 165.2
#> 
#> Bayesian p-value: 0.21
#> 
#> -------------------------------------------------------- Node-split r-PA vs. SK ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net -0.12 0.06 -0.24 -0.17 -0.12 -0.08  0.00     3152     2624    1
#> d_dir -0.06 0.09 -0.23 -0.12 -0.06  0.00  0.12     5033     3259    1
#> d_ind -0.18 0.08 -0.34 -0.23 -0.17 -0.12 -0.02     2090     2756    1
#> omega  0.11 0.12 -0.12  0.03  0.11  0.20  0.35     2788     2954    1
#> 
#> Residual deviance: 105.4 (on 102 data points)
#>                pD: 59.2
#>               DIC: 164.6
#> 
#> Bayesian p-value: 0.35
#> 
#> -------------------------------------------------------- Node-split t-PA vs. SK ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net  0.00 0.03 -0.06 -0.02  0.00  0.02  0.06     4756     3495    1
#> d_dir  0.00 0.03 -0.06 -0.02  0.00  0.02  0.06     3699     3390    1
#> d_ind  0.19 0.24 -0.26  0.03  0.19  0.35  0.65     1142     1613    1
#> omega -0.19 0.24 -0.66 -0.35 -0.19 -0.04  0.26     1163     1723    1
#> 
#> Residual deviance: 106.2 (on 102 data points)
#>                pD: 59.7
#>               DIC: 165.9
#> 
#> Bayesian p-value: 0.41
#> 
#> ---------------------------------------------------------- Node-split UK vs. SK ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net -0.20 0.22 -0.63 -0.35 -0.20 -0.06  0.22     4353     3464    1
#> d_dir -0.38 0.52 -1.43 -0.73 -0.36 -0.03  0.61     5640     3286    1
#> d_ind -0.17 0.25 -0.65 -0.34 -0.16  0.00  0.33     3601     3193    1
#> omega -0.21 0.57 -1.37 -0.58 -0.20  0.18  0.89     4684     3294    1
#> 
#> Residual deviance: 107.1 (on 102 data points)
#>                pD: 60
#>               DIC: 167
#> 
#> Bayesian p-value: 0.72
#> 
#> ------------------------------------------------- Node-split ASPAC vs. Acc t-PA ---- 
#> 
#>       mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net 0.19 0.06 0.08 0.16 0.19 0.23  0.30     3215     3237    1
#> d_dir 1.40 0.41 0.63 1.12 1.39 1.67  2.24     3774     3111    1
#> d_ind 0.16 0.06 0.05 0.13 0.16 0.20  0.27     2992     3106    1
#> omega 1.24 0.41 0.46 0.95 1.22 1.50  2.06     3683     3189    1
#> 
#> Residual deviance: 96.2 (on 102 data points)
#>                pD: 59.2
#>               DIC: 155.4
#> 
#> Bayesian p-value: <0.01
#> 
#> -------------------------------------------------- Node-split PTCA vs. Acc t-PA ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net -0.30 0.10 -0.49 -0.36 -0.30 -0.23 -0.12     5615     3552    1
#> d_dir -0.21 0.12 -0.45 -0.29 -0.21 -0.14  0.02     4203     3514    1
#> d_ind -0.48 0.17 -0.82 -0.59 -0.47 -0.36 -0.15     3215     2953    1
#> omega  0.26 0.21 -0.14  0.13  0.26  0.40  0.68     2989     3015    1
#> 
#> Residual deviance: 105.9 (on 102 data points)
#>                pD: 60.2
#>               DIC: 166.1
#> 
#> Bayesian p-value: 0.21
#> 
#> -------------------------------------------------- Node-split r-PA vs. Acc t-PA ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net  0.05 0.06 -0.06  0.02  0.05  0.09  0.16     5755     3098    1
#> d_dir  0.02 0.06 -0.11 -0.03  0.02  0.06  0.14     4900     3802    1
#> d_ind  0.14 0.10 -0.06  0.07  0.14  0.20  0.33     1560     2730    1
#> omega -0.12 0.12 -0.35 -0.20 -0.12 -0.04  0.11     1588     2499    1
#> 
#> Residual deviance: 106 (on 102 data points)
#>                pD: 59.7
#>               DIC: 165.8
#> 
#> Bayesian p-value: 0.31
#> 
#> --------------------------------------------- Node-split SK + t-PA vs. Acc t-PA ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net  0.13 0.05  0.03  0.09  0.13  0.17  0.24     5752     3437    1
#> d_dir  0.13 0.05  0.02  0.09  0.13  0.16  0.23     2795     2817    1
#> d_ind  0.63 0.71 -0.70  0.13  0.62  1.09  2.09     2323     2084    1
#> omega -0.50 0.71 -1.97 -0.97 -0.48 -0.01  0.81     2335     1995    1
#> 
#> Residual deviance: 106.8 (on 102 data points)
#>                pD: 60.1
#>               DIC: 166.9
#> 
#> Bayesian p-value: 0.49
#> 
#> ---------------------------------------------------- Node-split UK vs. Acc t-PA ---- 
#> 
#>        mean   sd  2.5%   25%   50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net -0.02 0.22 -0.45 -0.17 -0.03 0.12  0.41     4401     3350    1
#> d_dir  0.14 0.36 -0.55 -0.10  0.14 0.38  0.87     4963     3335    1
#> d_ind -0.13 0.28 -0.70 -0.32 -0.13 0.06  0.43     3928     3170    1
#> omega  0.27 0.45 -0.59 -0.03  0.27 0.58  1.17     3453     3275    1
#> 
#> Residual deviance: 106.8 (on 102 data points)
#>                pD: 59.9
#>               DIC: 166.7
#> 
#> Bayesian p-value: 0.55
#> 
#> ----------------------------------------------------- Node-split t-PA vs. ASPAC ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net -0.01 0.04 -0.08 -0.04 -0.01  0.01  0.06     6386     3376    1
#> d_dir -0.02 0.04 -0.10 -0.05 -0.02  0.00  0.05     4802     3542    1
#> d_ind  0.03 0.06 -0.09 -0.01  0.03  0.07  0.15     3348     3117    1
#> omega -0.05 0.06 -0.17 -0.09 -0.05 -0.01  0.07     3484     3398    1
#> 
#> Residual deviance: 106.4 (on 102 data points)
#>                pD: 59.8
#>               DIC: 166.2
#> 
#> Bayesian p-value: 0.42
#> 
#> ------------------------------------------------------ Node-split t-PA vs. PTCA ---- 
#> 
#>       mean   sd  2.5%   25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net 0.48 0.10  0.28  0.41 0.48 0.55  0.68     4157     3345    1
#> d_dir 0.54 0.42 -0.27  0.25 0.53 0.80  1.39     4448     3537    1
#> d_ind 0.48 0.11  0.27  0.40 0.48 0.55  0.69     3633     3498    1
#> omega 0.06 0.43 -0.77 -0.24 0.05 0.34  0.95     3938     3353    1
#> 
#> Residual deviance: 106.7 (on 102 data points)
#>                pD: 59.6
#>               DIC: 166.3
#> 
#> Bayesian p-value: 0.9
#> 
#> -------------------------------------------------------- Node-split UK vs. t-PA ---- 
#> 
#>        mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d_net -0.20 0.22 -0.63 -0.35 -0.20 -0.06  0.22     4284     3216    1
#> d_dir -0.29 0.34 -0.97 -0.51 -0.28 -0.06  0.38     5315     3689    1
#> d_ind -0.13 0.29 -0.69 -0.32 -0.13  0.06  0.44     4412     3520    1
#> omega -0.15 0.44 -1.01 -0.45 -0.15  0.14  0.70     4505     3263    1
#> 
#> Residual deviance: 106.9 (on 102 data points)
#>                pD: 59.8
#>               DIC: 166.6
#> 
#> Bayesian p-value: 0.73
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
#> d[Acc t-PA vs. SK]        -0.18 0.04 -0.26 -0.20 -0.18 -0.15 -0.09     2995     2900    1
#> d[ASPAC vs. SK]            0.02 0.04 -0.06 -0.01  0.02  0.04  0.09     5116     3384    1
#> d[PTCA vs. SK]            -0.47 0.10 -0.67 -0.54 -0.47 -0.41 -0.28     4368     3328    1
#> d[r-PA vs. SK]            -0.12 0.06 -0.24 -0.16 -0.12 -0.08  0.00     3965     3271    1
#> d[SK + t-PA vs. SK]       -0.05 0.05 -0.14 -0.08 -0.05 -0.02  0.04     5099     3138    1
#> d[t-PA vs. SK]             0.00 0.03 -0.06 -0.02  0.00  0.02  0.06     4593     3070    1
#> d[TNK vs. SK]             -0.17 0.08 -0.32 -0.22 -0.17 -0.12 -0.02     3823     2966    1
#> d[UK vs. SK]              -0.20 0.22 -0.63 -0.35 -0.20 -0.06  0.23     4450     3291    1
#> d[ASPAC vs. Acc t-PA]      0.19 0.06  0.08  0.15  0.19  0.23  0.30     3405     3621    1
#> d[PTCA vs. Acc t-PA]      -0.30 0.10 -0.49 -0.36 -0.30 -0.23 -0.11     5676     3148    1
#> d[r-PA vs. Acc t-PA]       0.05 0.05 -0.05  0.02  0.05  0.09  0.16     6527     3722    1
#> d[SK + t-PA vs. Acc t-PA]  0.13 0.05  0.02  0.09  0.13  0.16  0.24     5653     3189    1
#> d[t-PA vs. Acc t-PA]       0.18 0.05  0.08  0.14  0.18  0.21  0.28     3331     3008    1
#> d[TNK vs. Acc t-PA]        0.01 0.06 -0.12 -0.04  0.01  0.05  0.13     6041     3510    1
#> d[UK vs. Acc t-PA]        -0.03 0.22 -0.46 -0.17 -0.03  0.12  0.40     4531     3070    1
#> d[PTCA vs. ASPAC]         -0.49 0.11 -0.70 -0.56 -0.49 -0.42 -0.28     4483     3511    1
#> d[r-PA vs. ASPAC]         -0.14 0.07 -0.27 -0.19 -0.14 -0.09  0.00     4226     3299    1
#> d[SK + t-PA vs. ASPAC]    -0.07 0.06 -0.18 -0.11 -0.07 -0.03  0.05     5484     2968    1
#> d[t-PA vs. ASPAC]         -0.01 0.04 -0.09 -0.04 -0.01  0.01  0.06     7125     3507    1
#> d[TNK vs. ASPAC]          -0.19 0.08 -0.35 -0.24 -0.19 -0.13 -0.01     4034     2641    1
#> d[UK vs. ASPAC]           -0.22 0.22 -0.65 -0.36 -0.22 -0.08  0.22     4481     3131    1
#> d[r-PA vs. PTCA]           0.35 0.11  0.14  0.28  0.35  0.42  0.56     5717     3254    1
#> d[SK + t-PA vs. PTCA]      0.43 0.11  0.21  0.35  0.42  0.50  0.64     5186     3280    1
#> d[t-PA vs. PTCA]           0.48 0.10  0.28  0.41  0.48  0.55  0.68     4337     3548    1
#> d[TNK vs. PTCA]            0.30 0.12  0.07  0.22  0.30  0.38  0.54     6700     3374    1
#> d[UK vs. PTCA]             0.27 0.24 -0.20  0.11  0.27  0.43  0.75     4607     3234    1
#> d[SK + t-PA vs. r-PA]      0.07 0.07 -0.07  0.03  0.07  0.12  0.21     6283     3241    1
#> d[t-PA vs. r-PA]           0.13 0.07  0.00  0.08  0.13  0.17  0.25     4089     3421    1
#> d[TNK vs. r-PA]           -0.05 0.08 -0.21 -0.10 -0.05  0.01  0.12     7697     2974    1
#> d[UK vs. r-PA]            -0.08 0.22 -0.51 -0.23 -0.08  0.07  0.37     4770     2997    1
#> d[t-PA vs. SK + t-PA]      0.05 0.06 -0.06  0.01  0.05  0.09  0.16     5379     2970    1
#> d[TNK vs. SK + t-PA]      -0.12 0.09 -0.28 -0.18 -0.12 -0.06  0.04     5851     2980    1
#> d[UK vs. SK + t-PA]       -0.15 0.22 -0.59 -0.30 -0.15 -0.01  0.28     4795     3457    1
#> d[TNK vs. t-PA]           -0.17 0.08 -0.33 -0.23 -0.17 -0.12 -0.01     3955     2930    1
#> d[UK vs. t-PA]            -0.21 0.22 -0.63 -0.35 -0.20 -0.06  0.22     4583     3375    1
#> d[UK vs. TNK]             -0.03 0.23 -0.48 -0.19 -0.03  0.13  0.42     4640     3181    1
plot(thrombo_releff, ref_line = 0)
```

![](example_thrombolytics_files/figure-html/thrombo_releff-1.png)

Treatment rankings, rank probabilities, and cumulative rank
probabilities.

``` r

(thrombo_ranks <- posterior_ranks(thrombo_fit))
#>                 mean   sd 2.5% 25% 50% 75% 97.5% Bulk_ESS Tail_ESS Rhat
#> rank[SK]        7.43 0.97    6   7   7   8     9     3409       NA    1
#> rank[Acc t-PA]  3.18 0.80    2   3   3   4     5     4583     3645    1
#> rank[ASPAC]     8.00 1.12    5   7   8   9     9     4783       NA    1
#> rank[PTCA]      1.13 0.36    1   1   1   1     2     3716     3402    1
#> rank[r-PA]      4.42 1.17    2   4   4   5     7     5097     3496    1
#> rank[SK + t-PA] 5.97 1.24    4   5   6   6     9     4587       NA    1
#> rank[t-PA]      7.50 1.08    5   7   8   8     9     4732       NA    1
#> rank[TNK]       3.50 1.30    2   3   3   4     6     5187     3128    1
#> rank[UK]        3.87 2.65    1   2   3   5     9     4422       NA    1
plot(thrombo_ranks)
```

![](example_thrombolytics_files/figure-html/thrombo_ranks-1.png)

``` r

(thrombo_rankprobs <- posterior_rank_probs(thrombo_fit))
#>              p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5] p_rank[6] p_rank[7] p_rank[8]
#> d[SK]             0.00      0.00      0.00      0.00      0.02      0.13      0.38      0.32
#> d[Acc t-PA]       0.00      0.20      0.46      0.30      0.04      0.00      0.00      0.00
#> d[ASPAC]          0.00      0.00      0.00      0.00      0.03      0.09      0.18      0.25
#> d[PTCA]           0.87      0.13      0.00      0.00      0.00      0.00      0.00      0.00
#> d[r-PA]           0.00      0.06      0.13      0.31      0.38      0.09      0.01      0.01
#> d[SK + t-PA]      0.00      0.00      0.01      0.06      0.26      0.45      0.10      0.06
#> d[t-PA]           0.00      0.00      0.00      0.00      0.03      0.15      0.30      0.33
#> d[TNK]            0.00      0.24      0.32      0.23      0.15      0.03      0.01      0.01
#> d[UK]             0.12      0.38      0.07      0.09      0.10      0.06      0.02      0.02
#>              p_rank[9]
#> d[SK]             0.14
#> d[Acc t-PA]       0.00
#> d[ASPAC]          0.45
#> d[PTCA]           0.00
#> d[r-PA]           0.01
#> d[SK + t-PA]      0.06
#> d[t-PA]           0.20
#> d[TNK]            0.01
#> d[UK]             0.14
plot(thrombo_rankprobs)
```

![](example_thrombolytics_files/figure-html/thrombo_rankprobs-1.png)

``` r

(thrombo_cumrankprobs <- posterior_rank_probs(thrombo_fit, cumulative = TRUE))
#>              p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5] p_rank[6] p_rank[7] p_rank[8]
#> d[SK]             0.00      0.00      0.00      0.00      0.02      0.15      0.54      0.86
#> d[Acc t-PA]       0.00      0.20      0.66      0.96      1.00      1.00      1.00      1.00
#> d[ASPAC]          0.00      0.00      0.00      0.00      0.03      0.12      0.30      0.55
#> d[PTCA]           0.87      1.00      1.00      1.00      1.00      1.00      1.00      1.00
#> d[r-PA]           0.00      0.06      0.19      0.50      0.88      0.97      0.98      0.99
#> d[SK + t-PA]      0.00      0.00      0.02      0.08      0.33      0.78      0.88      0.94
#> d[t-PA]           0.00      0.00      0.00      0.00      0.03      0.18      0.48      0.80
#> d[TNK]            0.00      0.24      0.56      0.79      0.94      0.98      0.99      0.99
#> d[UK]             0.12      0.50      0.57      0.66      0.76      0.82      0.84      0.86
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
