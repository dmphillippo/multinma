# Example: Plaque psoriasis HTA report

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

This vignette describes the analysis of treatments for
moderate-to-severe plaque psoriasis from an HTA report ([Woolacott et
al. 2006](#ref-Woolacott2006)), replicating the analysis in NICE
Technical Support Document 2 ([Dias et al. 2011](#ref-TSD2)). The data
are available in this package as `hta_psoriasis`:

``` r

head(hta_psoriasis)
#>   studyn   studyc year trtn             trtc sample_size PASI50 PASI75 PASI90
#> 1      1  Elewski 2004    1  Supportive care         193     12      5      1
#> 2      1  Elewski 2004    2 Etanercept 25 mg         196     59     46     21
#> 3      1  Elewski 2004    3 Etanercept 50 mg         194     54     56     40
#> 4      2 Gottlieb 2003    1  Supportive care          55      5      1      0
#> 5      2 Gottlieb 2003    2 Etanercept 25 mg          57     23     11      6
#> 6      3  Lebwohl 2003    1  Supportive care         122     13      5      1
```

Outcomes are ordered multinomial success/failure to achieve 50%, 75%, or
90% reduction in symptoms on the Psoriasis Area and Severity Index
(PASI) scale. Some studies report ordered outcomes at all three
cutpoints, others only one or two:

``` r

dplyr::filter(hta_psoriasis, studyc %in% c("Elewski", "Gordon", "ACD2058g", "Altmeyer"))
#>   studyn   studyc year trtn             trtc sample_size PASI50 PASI75 PASI90
#> 1      1  Elewski 2004    1  Supportive care         193     12      5      1
#> 2      1  Elewski 2004    2 Etanercept 25 mg         196     59     46     21
#> 3      1  Elewski 2004    3 Etanercept 50 mg         194     54     56     40
#> 4      5   Gordon 2003    1  Supportive care         187     18      8     NA
#> 5      5   Gordon 2003    4       Efalizumab         369    118     98     NA
#> 6      6 ACD2058g 2004    1  Supportive care         170     25     NA     NA
#> 7      6 ACD2058g 2004    4       Efalizumab         162     99     NA     NA
#> 8     10 Altmeyer 1994    1  Supportive care          51     NA      1     NA
#> 9     10 Altmeyer 1994    6         Fumaderm          49     NA     12     NA
```

Here, the outcome counts are given as “exclusive” counts. That is, for a
study reporting all outcomes (e.g. Elewski), the counts represent the
categories 50 \< PASI \< 75, 75 \< PASI \< 90, and 90 \< PASI \< 100,
and the corresponding columns are named by the lower end of the
interval. Missing values are used where studies only report a subset of
the outcomes. For a study reporting only two outcomes, say PASI50 and
PASI75 as in Gordon, the counts represent the categories 50 \< PASI \<
75 and 75 \< PASI \< 100. For a study reporting only one outcome, say
PASI70 as in Altmeyer, the count represents 70 \< PASI \< 100. We also
need the count for the lowest category (i.e. no higher outcomes
achieved), which is equal to the sample size minus the counts in the
other observed categories.

## Setting up the network

We begin by setting up the network. We have arm-level ordered
multinomial count data, so we use the function
[`set_agd_arm()`](https://dmphillippo.github.io/multinma/dev/reference/set_agd_arm.md).
The function
[`multi()`](https://dmphillippo.github.io/multinma/dev/reference/multi.md)
helps us to specify the ordered outcomes correctly.

``` r

pso_net <- set_agd_arm(hta_psoriasis, 
                       study = paste(studyc, year), 
                       trt = trtc, 
                       r = multi(r0 = sample_size - rowSums(cbind(PASI50, PASI75, PASI90), na.rm = TRUE), 
                                 PASI50, PASI75, PASI90,
                                 inclusive = FALSE, 
                                 type = "ordered"))
pso_net
#> A network with 16 AgD studies (arm-based).
#> 
#> ------------------------------------------------------- AgD studies (arm-based) ---- 
#>  Study         Treatment arms                                          
#>  ACD2058g 2004 2: Supportive care | Efalizumab                         
#>  ACD2600g 2004 2: Supportive care | Efalizumab                         
#>  Altmeyer 1994 2: Supportive care | Fumaderm                           
#>  Chaudari 2001 2: Supportive care | Infliximab                         
#>  Elewski 2004  3: Supportive care | Etanercept 25 mg | Etanercept 50 mg
#>  Ellis 1991    3: Supportive care | Ciclosporin | Ciclosporin          
#>  Gordon 2003   2: Supportive care | Efalizumab                         
#>  Gottlieb 2003 2: Supportive care | Etanercept 25 mg                   
#>  Gottlieb 2004 3: Supportive care | Infliximab | Infliximab            
#>  Guenther 1991 2: Supportive care | Ciclosporin                        
#>  ... plus 6 more studies
#> 
#>  Outcome type: ordered (4 categories)
#> ------------------------------------------------------------------------------------
#> Total number of treatments: 8
#> Total number of studies: 16
#> Reference treatment is: Supportive care
#> Network is connected
```

Plot the network structure.

``` r

plot(pso_net, weight_edges = TRUE, weight_nodes = TRUE) + 
  # Nudge the legend over
  ggplot2::theme(legend.box.spacing = ggplot2::unit(0.75, "in"),
                 plot.margin = ggplot2::margin(0.1, 0, 0.1, 0.75, "in"))
```

![](example_hta_psoriasis_files/figure-html/hta_psoriasis_network_plot-1.png)

## Meta-analysis models

We fit both fixed effect (FE) and random effects (RE) models.

### Fixed effect meta-analysis

First, we fit a fixed effect model using the
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md)
function with `trt_effects = "fixed"`, using a probit link function
`link = "probit"`. We use \mathrm{N}(0, 10^2) prior distributions for
the treatment effects d_k, and \mathrm{N}(0, 100^2) prior distributions
for the study-specific intercepts \mu_j. We can examine the range of
parameter values implied by these prior distributions with the
[`summary()`](https://rdrr.io/r/base/summary.html) method:

``` r

summary(normal(scale = 10))
#> A Normal prior distribution: location = 0, scale = 10.
#> 50% of the prior density lies between -6.74 and 6.74.
#> 95% of the prior density lies between -19.6 and 19.6.
summary(normal(scale = 100))
#> A Normal prior distribution: location = 0, scale = 100.
#> 50% of the prior density lies between -67.45 and 67.45.
#> 95% of the prior density lies between -196 and 196.
```

We also need to specify prior distributions for the latent cutpoints
c\_\textrm{PASI75} and c\_\textrm{PASI90} on the underlying scale - here
the PASI standardised mean difference due to the probit link (the
cutpoint c\_\textrm{PASI50}=0). To make these easier to reason about, we
actually specify priors on the *differences* between adjacent cutpoints,
e.g. c\_\textrm{PASI90} - c\_\textrm{PASI75} and c\_\textrm{PASI75} -
c\_\textrm{PASI50}. These can be given any positive-valued prior
distribution, and Stan will automatically impose the necessary ordering
constraints behind the scenes. We choose to give these implicit flat
priors
[`flat()`](https://dmphillippo.github.io/multinma/dev/reference/priors.md).

The model is fitted using the
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md)
function.

``` r

pso_fit_FE <- nma(pso_net, 
                  trt_effects = "fixed",
                  link = "probit",
                  prior_intercept = normal(scale = 100),
                  prior_trt = normal(scale = 10),
                  prior_aux = flat())
#> Note: Setting "Supportive care" as the network reference treatment.
```

Basic parameter summaries are given by the
[`print()`](https://rdrr.io/r/base/print.html) method:

``` r

pso_fit_FE
#> A fixed effects NMA with a ordered likelihood (probit link).
#> Inference for Stan model: ordered_multinomial.
#> 4 chains, each with iter=2000; warmup=1000; thin=1; 
#> post-warmup draws per chain=1000, total post-warmup draws=4000.
#> 
#>                         mean se_mean   sd     2.5%      25%      50%      75%    97.5% n_eff
#> d[Ciclosporin]          1.92    0.01 0.34     1.31     1.68     1.90     2.13     2.62  1414
#> d[Efalizumab]           1.19    0.00 0.06     1.08     1.15     1.19     1.23     1.30  2191
#> d[Etanercept 25 mg]     1.51    0.00 0.10     1.32     1.45     1.51     1.58     1.70  2186
#> d[Etanercept 50 mg]     1.92    0.00 0.10     1.73     1.86     1.92     1.99     2.12  2188
#> d[Fumaderm]             1.50    0.01 0.50     0.63     1.15     1.47     1.81     2.58  2502
#> d[Infliximab]           2.34    0.01 0.27     1.81     2.15     2.34     2.52     2.91  2413
#> d[Methotrexate]         1.62    0.01 0.43     0.79     1.32     1.61     1.90     2.48  1686
#> lp__                -3405.07    0.09 3.49 -3412.83 -3407.23 -3404.77 -3402.57 -3399.20  1604
#> cc[PASI50]              0.00     NaN 0.00     0.00     0.00     0.00     0.00     0.00   NaN
#> cc[PASI75]              0.76    0.00 0.03     0.70     0.74     0.76     0.78     0.82  5256
#> cc[PASI90]              1.56    0.00 0.05     1.47     1.53     1.56     1.60     1.67  6281
#>                     Rhat
#> d[Ciclosporin]         1
#> d[Efalizumab]          1
#> d[Etanercept 25 mg]    1
#> d[Etanercept 50 mg]    1
#> d[Fumaderm]            1
#> d[Infliximab]          1
#> d[Methotrexate]        1
#> lp__                   1
#> cc[PASI50]           NaN
#> cc[PASI75]             1
#> cc[PASI90]             1
#> 
#> Samples were drawn using NUTS(diag_e) at Fri Dec 18 16:03:12 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
```

> **Note:** the treatment effects are the *opposite sign* to those in
> TSD 2 ([Dias et al. 2011](#ref-TSD2)). This is because we parameterise
> the linear predictor as \mu_j + d_k + c_m, rather than \mu_j + d_k -
> c_m. The interpretation here thus follows that of a standard binomial
> probit (or logit) regression; SMDs (or log ORs) greater than zero mean
> that the treatment increases the probability of an event compared to
> the comparator (and less than zero mean a reduction in probability).
> Here higher outcomes are positive, and all of the active treatments
> are estimated to increase the response (i.e. a greater reduction) on
> the PASI scale compared to the network reference (supportive care).

By default, summaries of the study-specific intercepts \mu_j are hidden,
but could be examined by changing the `pars` argument:

``` r

# Not run
print(pso_fit_FE, pars = c("d", "mu", "cc"))
```

The prior and posterior distributions can be compared visually using the
[`plot_prior_posterior()`](https://dmphillippo.github.io/multinma/dev/reference/plot_prior_posterior.md)
function:

``` r

plot_prior_posterior(pso_fit_FE)
```

![](example_hta_psoriasis_files/figure-html/pso_FE_pp_plot-1.png)

Focusing specifically on the cutpoints we see that these are highly
identified by the data, which is why the implicit flat priors work for
these parameters.

``` r

plot_prior_posterior(pso_fit_FE, prior = "aux")
```

![](example_hta_psoriasis_files/figure-html/pso_FE_pp_cutpoint_plot-1.png)

### Random effects meta-analysis

We now fit a random effects model using the
[`nma()`](https://dmphillippo.github.io/multinma/dev/reference/nma.md)
function with `trt_effects = "random"`. Again, we use \mathrm{N}(0,
10^2) prior distributions for the treatment effects d_k, \mathrm{N}(0,
100^2) prior distributions for the study-specific intercepts \mu_j,
implicit flat prior distributions for the latent cutpoints, and we
additionally use a \textrm{half-N}(2.5^2) prior for the heterogeneity
standard deviation \tau. We can examine the range of parameter values
implied by these prior distributions with the
[`summary()`](https://rdrr.io/r/base/summary.html) method:

``` r

summary(normal(scale = 10))
#> A Normal prior distribution: location = 0, scale = 10.
#> 50% of the prior density lies between -6.74 and 6.74.
#> 95% of the prior density lies between -19.6 and 19.6.
summary(normal(scale = 100))
#> A Normal prior distribution: location = 0, scale = 100.
#> 50% of the prior density lies between -67.45 and 67.45.
#> 95% of the prior density lies between -196 and 196.
summary(half_normal(scale = 2.5))
#> A half-Normal prior distribution: scale = 2.5.
#> 50% of the prior density lies between 0 and 1.69.
#> 95% of the prior density lies between 0 and 4.9.
```

Fitting the RE model

``` r

pso_fit_RE <- nma(pso_net, 
                  trt_effects = "random",
                  link = "probit",
                  prior_intercept = normal(scale = 100),
                  prior_trt = normal(scale = 10),
                  prior_aux = flat(),
                  prior_het = half_normal(scale = 2.5),
                  adapt_delta = 0.99)
```

    #> Note: Setting "Supportive care" as the network reference treatment.

Basic parameter summaries are given by the
[`print()`](https://rdrr.io/r/base/print.html) method:

``` r

pso_fit_RE
#> A random effects NMA with a ordered likelihood (probit link).
#> Inference for Stan model: ordered_multinomial.
#> 4 chains, each with iter=5000; warmup=2500; thin=1; 
#> post-warmup draws per chain=2500, total post-warmup draws=10000.
#> 
#>                         mean se_mean   sd     2.5%      25%      50%      75%    97.5% n_eff
#> d[Ciclosporin]          2.03    0.01 0.44     1.29     1.74     1.99     2.29     3.01  3252
#> d[Efalizumab]           1.19    0.00 0.18     0.81     1.10     1.19     1.27     1.58  4687
#> d[Etanercept 25 mg]     1.52    0.00 0.25     1.01     1.39     1.52     1.64     2.05  4587
#> d[Etanercept 50 mg]     1.92    0.00 0.29     1.27     1.79     1.92     2.06     2.49  4435
#> d[Fumaderm]             1.49    0.01 0.62     0.35     1.09     1.46     1.86     2.82  7678
#> d[Infliximab]           2.32    0.00 0.38     1.57     2.08     2.31     2.55     3.08  7224
#> d[Methotrexate]         1.73    0.01 0.65     0.59     1.32     1.69     2.10     3.14  4149
#> lp__                -3410.61    0.21 6.81 -3424.68 -3415.07 -3410.43 -3405.84 -3398.02  1003
#> tau                     0.31    0.01 0.23     0.02     0.15     0.27     0.43     0.86   769
#> cc[PASI50]              0.00     NaN 0.00     0.00     0.00     0.00     0.00     0.00   NaN
#> cc[PASI75]              0.76    0.00 0.03     0.70     0.74     0.76     0.78     0.82 15982
#> cc[PASI90]              1.56    0.00 0.05     1.46     1.53     1.56     1.60     1.67 18440
#>                     Rhat
#> d[Ciclosporin]         1
#> d[Efalizumab]          1
#> d[Etanercept 25 mg]    1
#> d[Etanercept 50 mg]    1
#> d[Fumaderm]            1
#> d[Infliximab]          1
#> d[Methotrexate]        1
#> lp__                   1
#> tau                    1
#> cc[PASI50]           NaN
#> cc[PASI75]             1
#> cc[PASI90]             1
#> 
#> Samples were drawn using NUTS(diag_e) at Fri Dec 18 16:03:46 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
```

By default, summaries of the study-specific intercepts \mu_j and
study-specific relative effects \delta\_{jk} are hidden, but could be
examined by changing the `pars` argument:

``` r

# Not run
print(pso_fit_RE, pars = c("d", "cc", "mu", "delta"))
```

The prior and posterior distributions can be compared visually using the
[`plot_prior_posterior()`](https://dmphillippo.github.io/multinma/dev/reference/plot_prior_posterior.md)
function:

``` r

plot_prior_posterior(pso_fit_RE, prior = c("trt", "aux", "het"))
```

![](example_hta_psoriasis_files/figure-html/pso_RE_pp_plot-1.png)

### Model comparison

Model fit can be checked using the
[`dic()`](https://dmphillippo.github.io/multinma/dev/reference/dic.md)
function:

``` r

(dic_FE <- dic(pso_fit_FE))
#> Residual deviance: 74.8 (on 58 data points)
#>                pD: 25.3
#>               DIC: 100
```

``` r

(dic_RE <- dic(pso_fit_RE))
#> Residual deviance: 62.9 (on 58 data points)
#>                pD: 33.5
#>               DIC: 96.4
```

The random effects model has a lower DIC and the residual deviance is
closer to the number of data points, so is preferred in this case.

We can also examine the residual deviance contributions with the
corresponding [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
method.

``` r

plot(dic_FE)
```

![](example_hta_psoriasis_files/figure-html/pso_FE_resdev_plot-1.png)

``` r

plot(dic_RE)
```

![](example_hta_psoriasis_files/figure-html/pso_RE_resdev_plot-1.png)

Most data points are fit well, with posterior mean residual deviances
close to the degrees of freedom. The Meffert 1997 study has a
substantially higher residual deviance contribution, which could be
investigated further to see why this study appears to be an outlier.

## Further results

### Predicted probabilities of response

Dias et al. ([2011](#ref-TSD2)) produce absolute predictions of
probability of achieving responses at each PASI cutoff, assuming a
Normal distribution for the baseline probit probability of PASI50
response on supportive care with mean -1.097 and precision 123. We can
replicate these results using the
[`predict()`](https://rdrr.io/r/stats/predict.html) method. The
`baseline` argument takes a
[`distr()`](https://dmphillippo.github.io/multinma/dev/reference/distr.md)
distribution object, with which we specify the corresponding Normal
distribution. We set `type = "response"` to produce predicted
probabilities (`type = "link"` would produce predicted probit
probabilities).

``` r

pred_FE <- predict(pso_fit_FE, 
                   baseline = distr(qnorm, mean = -1.097, sd = 123^-0.5), 
                   type = "response")
pred_FE
#>                                mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[Supportive care, PASI50]  0.14 0.02 0.10 0.12 0.14 0.15  0.18     3631     3432    1
#> pred[Supportive care, PASI75]  0.03 0.01 0.02 0.03 0.03 0.04  0.05     3754     3946    1
#> pred[Supportive care, PASI90]  0.00 0.00 0.00 0.00 0.00 0.00  0.01     4107     3758    1
#> pred[Ciclosporin, PASI50]      0.78 0.10 0.57 0.72 0.79 0.85  0.94     1464     1918    1
#> pred[Ciclosporin, PASI75]      0.52 0.13 0.28 0.43 0.52 0.61  0.79     1482     1901    1
#> pred[Ciclosporin, PASI90]      0.24 0.11 0.08 0.16 0.22 0.30  0.51     1481     1995    1
#> pred[Efalizumab, PASI50]       0.54 0.04 0.45 0.51 0.54 0.57  0.62     3000     3602    1
#> pred[Efalizumab, PASI75]       0.25 0.04 0.19 0.23 0.25 0.28  0.33     3082     3812    1
#> pred[Efalizumab, PASI90]       0.07 0.02 0.04 0.06 0.07 0.08  0.11     3260     3615    1
#> pred[Etanercept 25 mg, PASI50] 0.66 0.05 0.56 0.63 0.66 0.69  0.75     2521     3128    1
#> pred[Etanercept 25 mg, PASI75] 0.37 0.05 0.27 0.33 0.37 0.40  0.47     2605     3238    1
#> pred[Etanercept 25 mg, PASI90] 0.13 0.03 0.08 0.11 0.13 0.15  0.19     2868     3219    1
#> pred[Etanercept 50 mg, PASI50] 0.79 0.04 0.71 0.77 0.80 0.82  0.86     2609     3161    1
#> pred[Etanercept 50 mg, PASI75] 0.53 0.05 0.42 0.49 0.53 0.56  0.63     2661     3174    1
#> pred[Etanercept 50 mg, PASI90] 0.23 0.04 0.16 0.20 0.23 0.26  0.32     2850     3569    1
#> pred[Fumaderm, PASI50]         0.64 0.17 0.31 0.52 0.65 0.77  0.93     2769     1938    1
#> pred[Fumaderm, PASI75]         0.37 0.18 0.10 0.24 0.35 0.49  0.78     2758     1939    1
#> pred[Fumaderm, PASI90]         0.15 0.12 0.02 0.06 0.12 0.20  0.48     2770     1963    1
#> pred[Infliximab, PASI50]       0.88 0.05 0.75 0.85 0.89 0.92  0.97     2548     2566    1
#> pred[Infliximab, PASI75]       0.68 0.10 0.47 0.61 0.68 0.75  0.86     2517     2406    1
#> pred[Infliximab, PASI90]       0.38 0.11 0.19 0.30 0.37 0.45  0.61     2526     2759    1
#> pred[Methotrexate, PASI50]     0.68 0.14 0.38 0.59 0.70 0.79  0.92     1704     1849    1
#> pred[Methotrexate, PASI75]     0.41 0.16 0.14 0.29 0.40 0.52  0.74     1712     1835    1
#> pred[Methotrexate, PASI90]     0.17 0.11 0.03 0.09 0.15 0.23  0.44     1711     2042    1
plot(pred_FE)
```

![](example_hta_psoriasis_files/figure-html/pso_pred_FE-1.png)

``` r

pred_RE <- predict(pso_fit_RE, 
                   baseline = distr(qnorm, mean = -1.097, sd = 123^-0.5), 
                   type = "response")
pred_RE
#>                                mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[Supportive care, PASI50]  0.14 0.02 0.10 0.12 0.14 0.15  0.18     9886     9993    1
#> pred[Supportive care, PASI75]  0.03 0.01 0.02 0.03 0.03 0.04  0.05    10312    10070    1
#> pred[Supportive care, PASI90]  0.00 0.00 0.00 0.00 0.00 0.00  0.01    11202     9968    1
#> pred[Ciclosporin, PASI50]      0.80 0.11 0.57 0.74 0.82 0.88  0.97     3742     3654    1
#> pred[Ciclosporin, PASI75]      0.56 0.16 0.28 0.45 0.56 0.67  0.88     3746     3713    1
#> pred[Ciclosporin, PASI90]      0.28 0.14 0.08 0.18 0.25 0.36  0.64     3744     3633    1
#> pred[Efalizumab, PASI50]       0.54 0.08 0.37 0.49 0.54 0.58  0.70     5427     3611    1
#> pred[Efalizumab, PASI75]       0.26 0.07 0.14 0.22 0.25 0.29  0.41     5452     3916    1
#> pred[Efalizumab, PASI90]       0.07 0.03 0.03 0.06 0.07 0.09  0.15     5580     3722    1
#> pred[Etanercept 25 mg, PASI50] 0.66 0.09 0.45 0.61 0.66 0.71  0.83     5510     3146    1
#> pred[Etanercept 25 mg, PASI75] 0.37 0.10 0.19 0.32 0.37 0.42  0.59     5543     3294    1
#> pred[Etanercept 25 mg, PASI90] 0.13 0.06 0.05 0.10 0.13 0.16  0.28     5528     3251    1
#> pred[Etanercept 50 mg, PASI50] 0.78 0.09 0.56 0.75 0.80 0.84  0.92     5415     2899    1
#> pred[Etanercept 50 mg, PASI75] 0.52 0.11 0.27 0.47 0.53 0.59  0.74     5432     2905    1
#> pred[Etanercept 50 mg, PASI90] 0.24 0.09 0.08 0.19 0.23 0.28  0.44     5444     3018    1
#> pred[Fumaderm, PASI50]         0.63 0.20 0.22 0.49 0.64 0.78  0.96     8035     5777    1
#> pred[Fumaderm, PASI75]         0.38 0.20 0.06 0.22 0.34 0.51  0.83     8014     5694    1
#> pred[Fumaderm, PASI90]         0.16 0.15 0.01 0.06 0.11 0.21  0.56     8013     5665    1
#> pred[Infliximab, PASI50]       0.87 0.08 0.67 0.84 0.89 0.93  0.98     7723     6237    1
#> pred[Infliximab, PASI75]       0.67 0.13 0.38 0.59 0.68 0.76  0.89     7677     6268    1
#> pred[Infliximab, PASI90]       0.37 0.14 0.13 0.28 0.36 0.46  0.67     7756     6388    1
#> pred[Methotrexate, PASI50]     0.70 0.18 0.30 0.59 0.72 0.84  0.98     4692     3536    1
#> pred[Methotrexate, PASI75]     0.45 0.21 0.10 0.30 0.43 0.60  0.90     4681     3465    1
#> pred[Methotrexate, PASI90]     0.21 0.17 0.02 0.09 0.17 0.29  0.68     4675     3433    1
plot(pred_RE)
```

![](example_hta_psoriasis_files/figure-html/pso_pred_RE-1.png)

If instead of information on the baseline PASI 50 response probit
probability we have PASI 50 event counts, we can use these to construct
a Beta distribution for the baseline probability of PASI 50 response.
For example, if 56 out of 408 individuals achieved PASI 50 response on
supportive care in the target population of interest, the appropriate
Beta distribution for the response probability would be
\textrm{Beta}(56, 408-56). We can specify this Beta distribution for the
baseline response using the `baseline_type = "reponse"` argument (the
default is `"link"`, used above for the baseline probit probability).

``` r

pred_FE_beta <- predict(pso_fit_FE, 
                        baseline = distr(qbeta, 56, 408-56),
                        baseline_type = "response",
                        type = "response")
pred_FE_beta
#>                                mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[Supportive care, PASI50]  0.14 0.02 0.10 0.12 0.14 0.15  0.17     3940     4002    1
#> pred[Supportive care, PASI75]  0.03 0.01 0.02 0.03 0.03 0.04  0.05     4062     3914    1
#> pred[Supportive care, PASI90]  0.00 0.00 0.00 0.00 0.00 0.00  0.01     4432     3983    1
#> pred[Ciclosporin, PASI50]      0.78 0.10 0.57 0.72 0.79 0.85  0.94     1496     1958    1
#> pred[Ciclosporin, PASI75]      0.52 0.13 0.28 0.43 0.52 0.61  0.78     1514     1948    1
#> pred[Ciclosporin, PASI90]      0.24 0.11 0.08 0.16 0.22 0.30  0.49     1518     1817    1
#> pred[Efalizumab, PASI50]       0.54 0.04 0.46 0.51 0.54 0.56  0.61     3319     3729    1
#> pred[Efalizumab, PASI75]       0.25 0.03 0.19 0.23 0.25 0.27  0.32     3412     3642    1
#> pred[Efalizumab, PASI90]       0.07 0.01 0.05 0.06 0.07 0.08  0.10     3616     3270    1
#> pred[Etanercept 25 mg, PASI50] 0.66 0.05 0.57 0.63 0.66 0.69  0.75     2863     3276    1
#> pred[Etanercept 25 mg, PASI75] 0.37 0.05 0.28 0.34 0.37 0.40  0.46     2877     3497    1
#> pred[Etanercept 25 mg, PASI90] 0.13 0.03 0.08 0.11 0.13 0.14  0.19     3041     3247    1
#> pred[Etanercept 50 mg, PASI50] 0.79 0.04 0.72 0.77 0.79 0.82  0.86     2838     3194    1
#> pred[Etanercept 50 mg, PASI75] 0.53 0.05 0.43 0.49 0.53 0.56  0.63     2876     3065    1
#> pred[Etanercept 50 mg, PASI90] 0.23 0.04 0.16 0.20 0.23 0.26  0.31     3021     3584    1
#> pred[Fumaderm, PASI50]         0.64 0.17 0.30 0.52 0.64 0.77  0.93     2770     2004    1
#> pred[Fumaderm, PASI75]         0.37 0.18 0.10 0.24 0.35 0.49  0.77     2763     1984    1
#> pred[Fumaderm, PASI90]         0.15 0.12 0.02 0.06 0.12 0.20  0.47     2784     2106    1
#> pred[Infliximab, PASI50]       0.88 0.05 0.76 0.85 0.89 0.92  0.97     2545     2374    1
#> pred[Infliximab, PASI75]       0.68 0.10 0.48 0.62 0.69 0.75  0.86     2517     2256    1
#> pred[Infliximab, PASI90]       0.38 0.11 0.19 0.30 0.37 0.45  0.61     2519     2398    1
#> pred[Methotrexate, PASI50]     0.68 0.14 0.37 0.59 0.70 0.79  0.92     1743     2138    1
#> pred[Methotrexate, PASI75]     0.41 0.16 0.14 0.29 0.40 0.52  0.74     1752     2142    1
#> pred[Methotrexate, PASI90]     0.17 0.11 0.03 0.09 0.15 0.23  0.44     1752     2091    1
plot(pred_FE_beta)
```

![](example_hta_psoriasis_files/figure-html/pso_pred_FE_beta-1.png)

``` r

pred_RE_beta <- predict(pso_fit_RE, 
                        baseline = distr(qbeta, 56, 408-56),
                        baseline_type = "response",
                        type = "response")
pred_RE_beta
#>                                mean   sd 2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[Supportive care, PASI50]  0.14 0.02 0.11 0.13 0.14 0.15  0.17     9843     9606    1
#> pred[Supportive care, PASI75]  0.03 0.01 0.02 0.03 0.03 0.04  0.05    10205     9686    1
#> pred[Supportive care, PASI90]  0.00 0.00 0.00 0.00 0.00 0.00  0.01    11569    10188    1
#> pred[Ciclosporin, PASI50]      0.80 0.11 0.57 0.74 0.82 0.88  0.97     3650     3631    1
#> pred[Ciclosporin, PASI75]      0.56 0.15 0.28 0.45 0.56 0.67  0.88     3654     3691    1
#> pred[Ciclosporin, PASI90]      0.28 0.14 0.08 0.18 0.25 0.36  0.64     3653     3679    1
#> pred[Efalizumab, PASI50]       0.54 0.08 0.37 0.49 0.54 0.58  0.69     5489     4252    1
#> pred[Efalizumab, PASI75]       0.26 0.06 0.14 0.22 0.25 0.29  0.40     5544     4092    1
#> pred[Efalizumab, PASI90]       0.07 0.03 0.03 0.06 0.07 0.09  0.15     5724     3905    1
#> pred[Etanercept 25 mg, PASI50] 0.66 0.09 0.46 0.61 0.66 0.71  0.83     5257     3208    1
#> pred[Etanercept 25 mg, PASI75] 0.37 0.09 0.20 0.32 0.37 0.42  0.58     5297     3242    1
#> pred[Etanercept 25 mg, PASI90] 0.13 0.06 0.05 0.10 0.13 0.16  0.27     5273     3271    1
#> pred[Etanercept 50 mg, PASI50] 0.78 0.09 0.57 0.75 0.80 0.84  0.92     5338     2715    1
#> pred[Etanercept 50 mg, PASI75] 0.52 0.11 0.28 0.47 0.53 0.59  0.74     5360     2752    1
#> pred[Etanercept 50 mg, PASI90] 0.24 0.09 0.08 0.19 0.23 0.28  0.44     5420     2894    1
#> pred[Fumaderm, PASI50]         0.63 0.19 0.22 0.49 0.64 0.78  0.96     7985     5332    1
#> pred[Fumaderm, PASI75]         0.37 0.20 0.07 0.22 0.35 0.51  0.84     7967     5494    1
#> pred[Fumaderm, PASI90]         0.16 0.15 0.01 0.06 0.11 0.21  0.57     7970     5506    1
#> pred[Infliximab, PASI50]       0.87 0.08 0.68 0.84 0.89 0.93  0.98     7726     6039    1
#> pred[Infliximab, PASI75]       0.67 0.13 0.38 0.59 0.68 0.76  0.89     7674     5889    1
#> pred[Infliximab, PASI90]       0.37 0.14 0.14 0.28 0.36 0.46  0.67     7750     6272    1
#> pred[Methotrexate, PASI50]     0.70 0.18 0.30 0.59 0.72 0.84  0.98     4597     3404    1
#> pred[Methotrexate, PASI75]     0.45 0.21 0.10 0.30 0.43 0.60  0.90     4590     3408    1
#> pred[Methotrexate, PASI90]     0.21 0.17 0.02 0.09 0.17 0.29  0.68     4586     3440    1
plot(pred_RE_beta)
```

![](example_hta_psoriasis_files/figure-html/pso_pred_RE_beta-1.png)
(Notice that these results are equivalent to those calculated above
using the Normal distribution for the baseline probit probability, since
these event counts correspond to the same probit probability.)

We can modify the plots using standard `ggplot2` functions. For example,
to plot the cutpoints together with a colour coding (instead of split
into facets):

``` r

library(ggplot2)
plot(pred_RE, position = position_dodge(width = 0.75)) +
  facet_null() +
  aes(colour = Category) +
  scale_colour_brewer(palette = "Blues")
```

![](example_hta_psoriasis_files/figure-html/pso_pred_RE_colour-1.png)

If the `baseline` argument is omitted, predicted probabilities will be
produced for every study in the network based on their estimated
baseline probit probability \mu_j.

### Ranks and rank probabilities

Treatment rankings, rank probabilities, and cumulative rank
probabilities can also be produced. We set `lower_better = FALSE` since
higher outcome categories are better (the outcomes are positive).

``` r

(pso_ranks <- posterior_ranks(pso_fit_RE, lower_better = FALSE))
#>                        mean   sd 2.5% 25% 50% 75% 97.5% Bulk_ESS Tail_ESS Rhat
#> rank[Supportive care]  7.99 0.12    8   8   8   8     8     4436       NA    1
#> rank[Ciclosporin]      2.75 1.27    1   2   3   4     5     6351     6608    1
#> rank[Efalizumab]       6.33 0.82    4   6   7   7     7     5318     4952    1
#> rank[Etanercept 25 mg] 4.95 1.08    3   4   5   6     7     6026     6543    1
#> rank[Etanercept 50 mg] 3.06 1.22    1   2   3   4     6     4323     4203    1
#> rank[Fumaderm]         4.91 1.94    1   3   5   7     7     8046     5325    1
#> rank[Infliximab]       1.81 1.18    1   1   1   2     5     3662     4261    1
#> rank[Methotrexate]     4.20 1.88    1   3   4   6     7     5455     5819    1
plot(pso_ranks)
```

![](example_hta_psoriasis_files/figure-html/hta_psoriasis_ranks-1.png)

``` r

(pso_rankprobs <- posterior_rank_probs(pso_fit_RE, lower_better = FALSE))
#>                     p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5] p_rank[6] p_rank[7]
#> d[Supportive care]       0.00      0.00      0.00      0.00      0.00      0.00      0.01
#> d[Ciclosporin]           0.17      0.29      0.27      0.17      0.07      0.02      0.00
#> d[Efalizumab]            0.00      0.00      0.01      0.03      0.10      0.35      0.51
#> d[Etanercept 25 mg]      0.00      0.01      0.09      0.20      0.38      0.27      0.05
#> d[Etanercept 50 mg]      0.07      0.30      0.26      0.24      0.09      0.02      0.01
#> d[Fumaderm]              0.07      0.08      0.10      0.12      0.16      0.19      0.27
#> d[Infliximab]            0.58      0.19      0.13      0.07      0.03      0.01      0.00
#> d[Methotrexate]          0.10      0.13      0.15      0.18      0.17      0.14      0.14
#>                     p_rank[8]
#> d[Supportive care]       0.99
#> d[Ciclosporin]           0.00
#> d[Efalizumab]            0.00
#> d[Etanercept 25 mg]      0.00
#> d[Etanercept 50 mg]      0.00
#> d[Fumaderm]              0.01
#> d[Infliximab]            0.00
#> d[Methotrexate]          0.00
plot(pso_rankprobs)
```

![](example_hta_psoriasis_files/figure-html/hta_psoriasis_rankprobs-1.png)

``` r

(pso_cumrankprobs <- posterior_rank_probs(pso_fit_RE, lower_better = FALSE, cumulative = TRUE))
#>                     p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5] p_rank[6] p_rank[7]
#> d[Supportive care]       0.00      0.00      0.00      0.00      0.00      0.00      0.01
#> d[Ciclosporin]           0.17      0.46      0.74      0.90      0.98      1.00      1.00
#> d[Efalizumab]            0.00      0.00      0.01      0.03      0.14      0.49      1.00
#> d[Etanercept 25 mg]      0.00      0.01      0.10      0.30      0.68      0.95      1.00
#> d[Etanercept 50 mg]      0.07      0.38      0.64      0.88      0.97      0.99      1.00
#> d[Fumaderm]              0.07      0.15      0.25      0.37      0.53      0.72      0.99
#> d[Infliximab]            0.58      0.77      0.90      0.96      0.99      1.00      1.00
#> d[Methotrexate]          0.10      0.22      0.37      0.55      0.71      0.86      1.00
#>                     p_rank[8]
#> d[Supportive care]          1
#> d[Ciclosporin]              1
#> d[Efalizumab]               1
#> d[Etanercept 25 mg]         1
#> d[Etanercept 50 mg]         1
#> d[Fumaderm]                 1
#> d[Infliximab]               1
#> d[Methotrexate]             1
plot(pso_cumrankprobs)
```

![](example_hta_psoriasis_files/figure-html/hta_psoriasis_cumrankprobs-1.png)

## References

Dias, S., N. J. Welton, A. J. Sutton, and A. E. Ades. 2011. *NICE DSU
Technical Support Document 2: A Generalised Linear Modelling Framework
for Pair-Wise and Network Meta-Analysis of Randomised Controlled
Trials*. National Institute for Health and Care Excellence.
<https://sheffield.ac.uk/nice-dsu>.

Woolacott, N., N. Hawkins, A. Mason, et al. 2006. “Etanercept and
Efalizumab for the Treatment of Psoriasis: A Systematic Review.” *Health
Technology Assessment* 10 (46). <https://doi.org/10.3310/hta10460>.
