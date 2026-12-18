# Example: Certolizumab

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

``` r

library(dplyr)
#> 
#> Attaching package: 'dplyr'
#> The following objects are masked from 'package:stats':
#> 
#>     filter, lag
#> The following objects are masked from 'package:base':
#> 
#>     intersect, setdiff, setequal, union
library(ggplot2)
```

This vignette describes the analysis of 12 trials comparing 6 treatments
against placebo for “the treatment of rheumatoid arthritis (RA) in
patients who had failed on disease-modifying anti-rheumatic drugs
(DMARDs)” ([Dias et al. 2011](#ref-TSD3)). The data are available in
this package as `certolizumab`:

``` r

head(certolizumab)
#>      study        trt   r   n disease_duration
#> 1  RAPID 1    Placebo  15 199             6.15
#> 2  RAPID 1        CZP 146 393             6.15
#> 3  RAPID 2    Placebo   4 127             5.85
#> 4  RAPID 2        CZP  80 246             5.85
#> 5 Kim 2007    Placebo   9  63             6.85
#> 6 Kim 2007 Adalimumab  28  65             6.85
```

Dias et al. ([2011](#ref-TSD3)) used this data to demonstrate baseline
risk meta-regression models. Plotting the baseline risk against the
treatment effect, we suspect there might be an effect of the baseline
risk on the treatment effect. Specifically, the log baseline odds
(placebo in this case) seem to be negatively linearly correlated with
the odds ratio. For purposes of plotting only, we apply a continuity
correction to the Abe 2006 study, in which no events were observed on
placebo.

``` r

certolizumab <-
  certolizumab %>%
  group_by(study) %>% 
  mutate(
    cc = any(r == 0),
    probability = if_else(cc, (r + 0.5) / (n + 0.5), r / n),
    odds = probability / (1 - probability),
    log_odds = log(odds)
  )

p_baseline_risk <-
  left_join(
    filter(certolizumab, trt != "Placebo"),
    filter(certolizumab, trt == "Placebo"),
    by = "study",
    suffix = c("", "_baseline")
  ) %>%
  mutate(log_odds_ratio = log_odds - log_odds_baseline, n_total = n + n_baseline) %>%
  ggplot(aes(log_odds_baseline)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = "Placebo log odds", y = "log Odds Ratio", size = "Sample Size") +
  theme_multinma()

p_baseline_risk +
  geom_point(aes(y = log_odds_ratio, size = n_total))
```

![](example_certolizumab_files/figure-html/certolizumab_baseline_risk_plot-1.png)

## Setting up the network

We begin by setting up the network.

``` r

cert_net <- set_agd_arm(certolizumab,
                        study = study, trt = trt, n = n, r = r,
                        trt_class = if_else(trt == "Placebo", "Placebo", "Treatment"))
cert_net
#> A network with 12 AgD studies (arm-based).
#> 
#> ------------------------------------------------------- AgD studies (arm-based) ---- 
#>  Study    Treatment arms          
#>  Abe 2006 2: Placebo | Infliximab 
#>  ARMADA   2: Placebo | Adalimumab 
#>  ATTEST   2: Placebo | Infliximab 
#>  CHARISMA 2: Placebo | Tocilizumab
#>  DE019    2: Placebo | Adalimumab 
#>  Kim 2007 2: Placebo | Adalimumab 
#>  OPTION   2: Placebo | Tocilizumab
#>  RAPID 1  2: Placebo | CZP        
#>  RAPID 2  2: Placebo | CZP        
#>  START    2: Placebo | Infliximab 
#>  ... plus 2 more studies
#> 
#>  Outcome type: count
#> ------------------------------------------------------------------------------------
#> Total number of treatments: 7, in 2 classes
#> Total number of studies: 12
#> Reference treatment is: Placebo
#> Network is connected
```

Plot the network structure.

``` r

plot(cert_net, weight_edges = TRUE, weight_nodes = TRUE)
```

![](example_certolizumab_files/figure-html/certolizumab_network_plot-1.png)

## Meta-analysis models

We fit both fixed effect (FE) and random effects (RE) models. The
special variable `.mu` is used in the `regression` formula to specify a
baseline risk meta-regression model.

### Fixed effect meta-analysis

``` r

cert_fit_FE <- nma(cert_net,
                   trt_effects = "fixed",
                   regression = ~.mu:.trt,
                   prior_intercept = normal(scale = sqrt(1000)),
                   prior_trt = normal(scale = 100),
                   prior_reg = normal(scale = 100),
                   adapt_delta = 0.95)
#> Note: Setting "Placebo" as the network reference treatment.
#> Warning: There were 9 divergent transitions after warmup. See
#> https://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
#> to find out why this is a problem and how to eliminate them.
#> Warning: Examine the pairs() plot to diagnose sampling problems
```

We may see a few divergent transitions due to the zero on placebo in Abe
2006; increasing `adapt_delta` to 0.95 here helps to minimise these.

Basic parameter summaries are given by the
[`print()`](https://rdrr.io/r/base/print.html) method:

``` r

cert_fit_FE
#> A fixed effects NMA with a binomial likelihood (logit link).
#> Regression model: ~.mu:.trt.
#> Centred covariates at the following overall mean values:
#>      .mu 
#> -2.41557 
#> Inference for Stan model: binomial_1par.
#> 4 chains, each with iter=2000; warmup=1000; thin=1; 
#> post-warmup draws per chain=1000, total post-warmup draws=4000.
#> 
#>                                  mean se_mean   sd     2.5%      25%      50%      75%
#> beta[.mu:.trtclassTreatment]    -0.92    0.00 0.09    -1.04    -0.99    -0.95    -0.88
#> d[Adalimumab]                    2.12    0.00 0.11     1.90     2.04     2.12     2.20
#> d[CZP]                           1.85    0.00 0.10     1.67     1.79     1.85     1.92
#> d[Etanercept]                    2.09    0.01 0.36     1.44     1.87     2.06     2.28
#> d[Infliximab]                    1.68    0.00 0.09     1.48     1.61     1.68     1.74
#> d[Rituximab]                     0.34    0.01 0.50    -0.67     0.01     0.36     0.70
#> d[Tocilizumab]                   2.19    0.00 0.13     1.92     2.10     2.19     2.28
#> lp__                         -1708.65    0.07 3.01 -1715.47 -1710.48 -1708.39 -1706.48
#>                                 97.5% n_eff Rhat
#> beta[.mu:.trtclassTreatment]    -0.70   738    1
#> d[Adalimumab]                    2.34  3705    1
#> d[CZP]                           2.06  1739    1
#> d[Etanercept]                    2.87  1097    1
#> d[Infliximab]                    1.85  2942    1
#> d[Rituximab]                     1.25  3590    1
#> d[Tocilizumab]                   2.45  2103    1
#> lp__                         -1703.55  1743    1
#> 
#> Samples were drawn using NUTS(diag_e) at Fri Dec 18 16:01:17 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
```

### Random effects meta-analysis

``` r

cert_fit_RE <- nma(cert_net,
                   trt_effects = "random",
                   regression = ~.mu:.trt,
                   prior_intercept = normal(scale = sqrt(1000)),
                   prior_trt = normal(scale = 100),
                   prior_reg = normal(scale = 100),
                   prior_het = half_normal(2.5),
                   adapt_delta = 0.95)
#> Note: Setting "Placebo" as the network reference treatment.
#> Warning: There were 3 divergent transitions after warmup. See
#> https://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
#> to find out why this is a problem and how to eliminate them.
#> Warning: Examine the pairs() plot to diagnose sampling problems
```

Basic parameter summaries are given by the
[`print()`](https://rdrr.io/r/base/print.html) method:

``` r

cert_fit_RE
#> A random effects NMA with a binomial likelihood (logit link).
#> Regression model: ~.mu:.trt.
#> Centred covariates at the following overall mean values:
#>      .mu 
#> -2.41557 
#> Inference for Stan model: binomial_1par.
#> 4 chains, each with iter=2000; warmup=1000; thin=1; 
#> post-warmup draws per chain=1000, total post-warmup draws=4000.
#> 
#>                                  mean se_mean   sd     2.5%      25%      50%      75%
#> beta[.mu:.trtclassTreatment]    -0.95    0.00 0.10    -1.10    -1.00    -0.98    -0.92
#> d[Adalimumab]                    2.18    0.00 0.21     1.77     2.06     2.17     2.28
#> d[CZP]                           1.81    0.01 0.23     1.31     1.70     1.82     1.93
#> d[Etanercept]                    2.02    0.01 0.43     1.17     1.76     2.02     2.27
#> d[Infliximab]                    1.70    0.00 0.20     1.31     1.59     1.69     1.80
#> d[Rituximab]                     0.37    0.01 0.58    -0.80     0.03     0.39     0.73
#> d[Tocilizumab]                   2.24    0.01 0.25     1.77     2.10     2.24     2.38
#> lp__                         -1714.43    0.15 4.59 -1724.31 -1717.35 -1714.16 -1711.25
#> tau                              0.22    0.01 0.17     0.01     0.10     0.19     0.29
#>                                 97.5% n_eff Rhat
#> beta[.mu:.trtclassTreatment]    -0.71   931    1
#> d[Adalimumab]                    2.61  1933    1
#> d[CZP]                           2.27  1547    1
#> d[Etanercept]                    2.86  1980    1
#> d[Infliximab]                    2.11  2453    1
#> d[Rituximab]                     1.45  4144    1
#> d[Tocilizumab]                   2.78  1855    1
#> lp__                         -1706.33   930    1
#> tau                              0.64   635    1
#> 
#> Samples were drawn using NUTS(diag_e) at Fri Dec 18 16:01:21 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
```

### Model comparison

Model fit can be checked using the
[`dic()`](https://dmphillippo.github.io/multinma/dev/reference/dic.md)
function:

``` r

(dic_FE <- dic(cert_fit_FE))
#> Residual deviance: 27.4 (on 24 data points)
#>                pD: 19
#>               DIC: 46.4
(dic_RE <- dic(cert_fit_RE))
#> Residual deviance: 24 (on 24 data points)
#>                pD: 21.3
#>               DIC: 45.3
```

We can also examine the residual deviance contributions with the
corresponding [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
method.

``` r

plot(dic_FE)
```

![](example_certolizumab_files/figure-html/unnamed-chunk-15-1.png)

``` r

plot(dic_RE)
```

![](example_certolizumab_files/figure-html/unnamed-chunk-16-1.png)

### Baseline risk meta-regression

Plotting the estimated baseline risk effect (fixed effect model)
together with the crude odds ratios.

``` r

cert_mu_reg <-
  cert_fit_FE %>%
  relative_effects(
    newdata = tibble(.mu = seq(log(0.01), log(0.5), length.out = 20)),
    study = .mu
  ) %>%
  as_tibble() %>%
  mutate(
    trt = .trtb,
    log_odds_baseline = as.numeric(as.character(.study))
  )

p_baseline_risk +
  facet_wrap(vars(trt)) +
  geom_ribbon(aes(ymin = `2.5%`, ymax = `97.5%`), data = cert_mu_reg,
              fill = "darkred", alpha = 0.3) +
  geom_line(aes(y = mean), data = cert_mu_reg,
            colour = "darkred") +
  geom_point(aes(y = log_odds_ratio, size = n_total), alpha = 0.6)
```

![](example_certolizumab_files/figure-html/certolizumab_reg_plot-1.png)

## Further results

For comparison with Dias et al. ([2011](#ref-TSD3)), we can produce
relative effects against placebo at the average observed log odds, using
the
[`relative_effects()`](https://dmphillippo.github.io/multinma/dev/reference/relative_effects.md)
function:

``` r

newdata <- data.frame(.mu = cert_fit_FE$xbar[[".mu"]])
(cert_releff_FE <- relative_effects(cert_fit_FE, newdata = newdata))
#> ------------------------------------------------------------------ Study: New 1 ---- 
#> 
#> Covariate values:
#>    .mu
#>  -2.42
#> 
#>                       mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[New 1: Adalimumab]  2.12 0.11  1.90 2.04 2.12 2.20  2.34     3770     2673    1
#> d[New 1: CZP]         1.85 0.10  1.67 1.79 1.85 1.92  2.06     1865     1718    1
#> d[New 1: Etanercept]  2.09 0.36  1.44 1.87 2.06 2.28  2.87     1779      916    1
#> d[New 1: Infliximab]  1.68 0.09  1.48 1.61 1.68 1.74  1.85     3108     2415    1
#> d[New 1: Rituximab]   0.34 0.50 -0.67 0.01 0.36 0.70  1.25     3788     2446    1
#> d[New 1: Tocilizumab] 2.19 0.13  1.92 2.10 2.19 2.28  2.45     2159     2299    1
plot(cert_releff_FE, ref_line = 0)
```

![](example_certolizumab_files/figure-html/certolizumab_releff_FE-1.png)

``` r

(cert_releff_RE <- relative_effects(cert_fit_RE, newdata = newdata))
#> ------------------------------------------------------------------ Study: New 1 ---- 
#> 
#> Covariate values:
#>    .mu
#>  -2.42
#> 
#>                       mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[New 1: Adalimumab]  2.18 0.21  1.77 2.06 2.17 2.28  2.61     2221     1878    1
#> d[New 1: CZP]         1.81 0.23  1.31 1.70 1.82 1.93  2.27     1813     1141    1
#> d[New 1: Etanercept]  2.02 0.43  1.17 1.76 2.02 2.27  2.86     2296     1824    1
#> d[New 1: Infliximab]  1.70 0.20  1.31 1.59 1.69 1.80  2.11     2633     2244    1
#> d[New 1: Rituximab]   0.37 0.58 -0.80 0.03 0.39 0.73  1.45     4467     2315    1
#> d[New 1: Tocilizumab] 2.24 0.25  1.77 2.10 2.24 2.38  2.78     2004     1578    1
plot(cert_releff_RE, ref_line = 0)
```

![](example_certolizumab_files/figure-html/certolizumab_releff_RE-1.png)

Without providing `newdata`,
[`relative_effects()`](https://dmphillippo.github.io/multinma/dev/reference/relative_effects.md)
will produce relative effects per study. Note that the estimated
study-specific intercepts are used.

``` r

(cert_releff_study_RE <- relative_effects(cert_fit_RE))
#> --------------------------------------------------------------- Study: Abe 2006 ---- 
#> 
#> Covariate values:
#>     .mu
#>  -14.45
#> 
#>                           mean    sd 2.5%  25%  50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[Abe 2006: Adalimumab]  14.00 12.57 2.90 5.50 9.23 18.27 50.21     1216     1459    1
#> d[Abe 2006: CZP]         13.64 12.55 2.64 5.15 8.89 17.89 49.73     1277     1443    1
#> d[Abe 2006: Etanercept]  13.84 12.51 2.86 5.39 9.08 18.03 49.66     1342     1454    1
#> d[Abe 2006: Infliximab]  13.53 12.56 2.46 5.04 8.75 17.83 49.44     1226     1438    1
#> d[Abe 2006: Rituximab]   12.20 12.57 0.92 3.73 7.51 16.59 48.28     1272     1454    1
#> d[Abe 2006: Tocilizumab] 14.07 12.58 2.97 5.56 9.32 18.43 50.28     1220     1432    1
#> 
#> ----------------------------------------------------------------- Study: ARMADA ---- 
#> 
#> Covariate values:
#>    .mu
#>  -2.46
#> 
#>                        mean   sd  2.5%   25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[ARMADA: Adalimumab]  2.23 0.52  1.32  1.87 2.19 2.56  3.38     3553     2401 1.00
#> d[ARMADA: CZP]         1.87 0.50  0.96  1.53 1.84 2.16  2.98     4099     2240 1.01
#> d[ARMADA: Etanercept]  2.07 0.60  0.95  1.68 2.05 2.46  3.25     3824     2623 1.00
#> d[ARMADA: Infliximab]  1.75 0.50  0.87  1.41 1.72 2.07  2.80     3886     2477 1.00
#> d[ARMADA: Rituximab]   0.42 0.74 -1.02 -0.05 0.42 0.88  1.96     4312     2453 1.00
#> d[ARMADA: Tocilizumab] 2.30 0.54  1.39  1.91 2.25 2.63  3.49     3128     2205 1.01
#> 
#> ----------------------------------------------------------------- Study: ATTEST ---- 
#> 
#> Covariate values:
#>   .mu
#>  -1.4
#> 
#>                         mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[ATTEST: Adalimumab]   1.21 0.31  0.62  1.00  1.20  1.41  1.83     3176     2196    1
#> d[ATTEST: CZP]          0.85 0.35  0.12  0.64  0.85  1.06  1.54     1815     1540    1
#> d[ATTEST: Etanercept]   1.05 0.53  0.03  0.71  1.04  1.38  2.09     1849     1875    1
#> d[ATTEST: Infliximab]   0.73 0.32  0.08  0.52  0.73  0.93  1.36     2966     2500    1
#> d[ATTEST: Rituximab]   -0.60 0.63 -1.87 -0.99 -0.60 -0.19  0.62     4378     2456    1
#> d[ATTEST: Tocilizumab]  1.28 0.33  0.64  1.06  1.27  1.49  1.93     3001     2251    1
#> 
#> --------------------------------------------------------------- Study: CHARISMA ---- 
#> 
#> Covariate values:
#>    .mu
#>  -0.94
#> 
#>                           mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[CHARISMA: Adalimumab]   0.77 0.39 -0.01  0.51  0.77  1.02  1.55     3447     2670    1
#> d[CHARISMA: CZP]          0.40 0.43 -0.44  0.13  0.40  0.68  1.25     2294     1753    1
#> d[CHARISMA: Etanercept]   0.60 0.58 -0.51  0.25  0.59  0.96  1.75     2140     1819    1
#> d[CHARISMA: Infliximab]   0.29 0.39 -0.47  0.03  0.29  0.53  1.06     3343     2665    1
#> d[CHARISMA: Rituximab]   -1.04 0.66 -2.38 -1.46 -1.02 -0.62  0.20     4322     2462    1
#> d[CHARISMA: Tocilizumab]  0.83 0.40  0.04  0.57  0.83  1.10  1.63     3569     2733    1
#> 
#> ------------------------------------------------------------------ Study: DE019 ---- 
#> 
#> Covariate values:
#>    .mu
#>  -2.29
#> 
#>                       mean   sd  2.5%   25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[DE019: Adalimumab]  2.06 0.32  1.45  1.84 2.05 2.25  2.74     3509     2396 1.00
#> d[DE019: CZP]         1.69 0.33  1.04  1.48 1.69 1.91  2.34     2631     1606 1.00
#> d[DE019: Etanercept]  1.89 0.49  0.96  1.59 1.89 2.21  2.85     2538     2127 1.00
#> d[DE019: Infliximab]  1.58 0.31  0.97  1.38 1.58 1.77  2.21     3792     2889 1.00
#> d[DE019: Rituximab]   0.25 0.61 -0.99 -0.13 0.26 0.65  1.39     5072     2455 1.00
#> d[DE019: Tocilizumab] 2.12 0.34  1.47  1.90 2.11 2.33  2.84     2846     2369 1.01
#> 
#> --------------------------------------------------------------- Study: Kim 2007 ---- 
#> 
#> Covariate values:
#>    .mu
#>  -1.85
#> 
#>                           mean   sd  2.5%   25%   50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[Kim 2007: Adalimumab]   1.63 0.41  0.84  1.37  1.63 1.90  2.48     4697     2327    1
#> d[Kim 2007: CZP]          1.27 0.43  0.41  0.99  1.27 1.55  2.11     2755     1944    1
#> d[Kim 2007: Etanercept]   1.47 0.58  0.31  1.10  1.47 1.84  2.63     2425     2236    1
#> d[Kim 2007: Infliximab]   1.16 0.41  0.37  0.89  1.15 1.41  2.03     4436     2951    1
#> d[Kim 2007: Rituximab]   -0.17 0.69 -1.55 -0.60 -0.15 0.27  1.12     5122     2481    1
#> d[Kim 2007: Tocilizumab]  1.70 0.43  0.88  1.42  1.68 1.97  2.59     4358     2459    1
#> 
#> ----------------------------------------------------------------- Study: OPTION ---- 
#> 
#> Covariate values:
#>    .mu
#>  -2.13
#> 
#>                        mean   sd  2.5%   25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[OPTION: Adalimumab]  1.91 0.30  1.35  1.71 1.91 2.10  2.51     3521     2354    1
#> d[OPTION: CZP]         1.54 0.32  0.90  1.35 1.55 1.75  2.15     2327     1691    1
#> d[OPTION: Etanercept]  1.75 0.49  0.79  1.43 1.74 2.06  2.69     2325     2009    1
#> d[OPTION: Infliximab]  1.43 0.30  0.86  1.24 1.42 1.62  2.03     3398     2185    1
#> d[OPTION: Rituximab]   0.10 0.61 -1.12 -0.28 0.11 0.50  1.25     4361     2373    1
#> d[OPTION: Tocilizumab] 1.98 0.33  1.35  1.76 1.97 2.19  2.64     2718     2270    1
#> 
#> ---------------------------------------------------------------- Study: RAPID 1 ---- 
#> 
#> Covariate values:
#>    .mu
#>  -2.54
#> 
#>                         mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[RAPID 1: Adalimumab]  2.29 0.34  1.68 2.06 2.28 2.51  2.99     3531     2438    1
#> d[RAPID 1: CZP]         1.93 0.35  1.25 1.70 1.93 2.14  2.64     2772     1721    1
#> d[RAPID 1: Etanercept]  2.13 0.50  1.17 1.82 2.12 2.45  3.09     2606     2258    1
#> d[RAPID 1: Infliximab]  1.81 0.32  1.21 1.60 1.81 2.02  2.48     3478     2772    1
#> d[RAPID 1: Rituximab]   0.49 0.64 -0.76 0.08 0.51 0.90  1.66     4479     2563    1
#> d[RAPID 1: Tocilizumab] 2.36 0.37  1.68 2.11 2.35 2.59  3.13     2995     1920    1
#> 
#> ---------------------------------------------------------------- Study: RAPID 2 ---- 
#> 
#> Covariate values:
#>    .mu
#>  -3.55
#> 
#>                         mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[RAPID 2: Adalimumab]  3.26 0.58  2.27 2.86 3.21 3.61  4.53     3346     2614    1
#> d[RAPID 2: CZP]         2.90 0.58  1.87 2.50 2.86 3.25  4.21     3973     2675    1
#> d[RAPID 2: Etanercept]  3.10 0.66  1.87 2.65 3.09 3.52  4.46     3572     2761    1
#> d[RAPID 2: Infliximab]  2.78 0.57  1.81 2.40 2.73 3.11  4.05     3832     2588    1
#> d[RAPID 2: Rituximab]   1.46 0.80 -0.05 0.94 1.43 1.97  3.09     3922     2424    1
#> d[RAPID 2: Tocilizumab] 3.33 0.60  2.29 2.91 3.28 3.69  4.65     2967     2374    1
#> 
#> ------------------------------------------------------------------ Study: START ---- 
#> 
#> Covariate values:
#>    .mu
#>  -2.32
#> 
#>                       mean   sd  2.5%   25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[START: Adalimumab]  2.08 0.27  1.57  1.92 2.08 2.24  2.65     3268     2156    1
#> d[START: CZP]         1.72 0.29  1.12  1.55 1.73 1.89  2.29     2129     1603    1
#> d[START: Etanercept]  1.92 0.46  1.02  1.64 1.92 2.20  2.81     2369     1996    1
#> d[START: Infliximab]  1.61 0.26  1.11  1.44 1.61 1.76  2.14     3516     2503    1
#> d[START: Rituximab]   0.28 0.60 -0.94 -0.09 0.30 0.65  1.41     4586     2072    1
#> d[START: Tocilizumab] 2.15 0.30  1.57  1.96 2.14 2.33  2.79     2678     1788    1
#> 
#> ------------------------------------------------------------ Study: Strand 2006 ---- 
#> 
#> Covariate values:
#>    .mu
#>  -2.04
#> 
#>                             mean   sd  2.5%   25%   50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[Strand 2006: Adalimumab]  1.82 0.52  0.86  1.47  1.80 2.15  2.89     4620     2455    1
#> d[Strand 2006: CZP]         1.45 0.53  0.42  1.11  1.44 1.79  2.53     3358     2263    1
#> d[Strand 2006: Etanercept]  1.66 0.66  0.36  1.23  1.65 2.08  2.96     2945     2198    1
#> d[Strand 2006: Infliximab]  1.34 0.51  0.39  0.99  1.32 1.65  2.41     4658     2528    1
#> d[Strand 2006: Rituximab]   0.01 0.77 -1.44 -0.49 -0.01 0.52  1.56     5112     2534    1
#> d[Strand 2006: Tocilizumab] 1.89 0.53  0.92  1.53  1.86 2.21  3.02     4876     2636    1
#> 
#> --------------------------------------------------------- Study: Weinblatt 1999 ---- 
#> 
#> Covariate values:
#>    .mu
#>  -3.91
#> 
#>                                mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[Weinblatt 1999: Adalimumab]  3.60 1.25  1.73 2.72 3.40 4.28  6.62     3569     1803    1
#> d[Weinblatt 1999: CZP]         3.24 1.24  1.35 2.36 3.07 3.94  6.19     3474     1854    1
#> d[Weinblatt 1999: Etanercept]  3.44 1.32  1.36 2.52 3.27 4.18  6.59     3091     2084    1
#> d[Weinblatt 1999: Infliximab]  3.12 1.24  1.25 2.23 2.94 3.81  6.10     3758     1872    1
#> d[Weinblatt 1999: Rituximab]   1.80 1.35 -0.45 0.87 1.64 2.58  4.93     3544     2029    1
#> d[Weinblatt 1999: Tocilizumab] 3.67 1.26  1.79 2.78 3.47 4.36  6.78     3347     1811    1
```

To produce predictions against a reference baseline risk distribution,
[`predict()`](https://rdrr.io/r/stats/predict.html) will use the `.mu`
values sampled from the `baseline` distribution, for example:

``` r

predict(cert_fit_RE, baseline = distr(qnorm, mean = cert_fit_RE$xbar[[".mu"]], sd = 0.5))
#> ------------------------------------------------------------------ Study: New 1 ---- 
#> 
#>                           mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[New 1: Placebo]     -2.42 0.51 -3.43 -2.76 -2.43 -2.08 -1.43     4032     3972    1
#> pred[New 1: Adalimumab]  -0.24 0.22 -0.66 -0.36 -0.24 -0.12  0.21     2076     1693    1
#> pred[New 1: CZP]         -0.60 0.23 -1.10 -0.72 -0.60 -0.49 -0.13     1895     1228    1
#> pred[New 1: Etanercept]  -0.40 0.43 -1.24 -0.66 -0.40 -0.15  0.45     2311     1923    1
#> pred[New 1: Infliximab]  -0.72 0.20 -1.11 -0.83 -0.72 -0.61 -0.29     2709     2365    1
#> pred[New 1: Rituximab]   -2.05 0.58 -3.22 -2.39 -2.03 -1.68 -0.97     4469     2338    1
#> pred[New 1: Tocilizumab] -0.17 0.26 -0.67 -0.32 -0.18 -0.03  0.38     2105     1504    1
```

When not passing a `baseline` distribution, predictions will be produced
per study. The estimated study-specific intercepts are used in the
baseline risk meta-regression.

``` r

predict(cert_fit_RE)
#> --------------------------------------------------------------- Study: Abe 2006 ---- 
#> 
#>                               mean    sd   2.5%    25%   50%   75% 97.5% Bulk_ESS Tail_ESS
#> pred[Abe 2006: Placebo]     -14.45 12.53 -50.58 -18.75 -9.76 -6.02 -3.41     1310     1460
#> pred[Abe 2006: Adalimumab]   -0.44  0.49  -1.42  -0.73 -0.44 -0.16  0.54     2123     1756
#> pred[Abe 2006: CZP]          -0.81  0.43  -1.67  -1.05 -0.80 -0.56  0.07     3095     2288
#> pred[Abe 2006: Etanercept]   -0.60  0.53  -1.67  -0.92 -0.60 -0.28  0.45     3556     2528
#> pred[Abe 2006: Infliximab]   -0.92  0.41  -1.70  -1.17 -0.93 -0.67 -0.11     2556     2510
#> pred[Abe 2006: Rituximab]    -2.25  0.72  -3.68  -2.70 -2.24 -1.79 -0.84     3449     2165
#> pred[Abe 2006: Tocilizumab]  -0.37  0.53  -1.38  -0.69 -0.39 -0.07  0.75     2100     1494
#>                             Rhat
#> pred[Abe 2006: Placebo]        1
#> pred[Abe 2006: Adalimumab]     1
#> pred[Abe 2006: CZP]            1
#> pred[Abe 2006: Etanercept]     1
#> pred[Abe 2006: Infliximab]     1
#> pred[Abe 2006: Rituximab]      1
#> pred[Abe 2006: Tocilizumab]    1
#> 
#> ----------------------------------------------------------------- Study: ARMADA ---- 
#> 
#>                            mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[ARMADA: Placebo]     -2.46 0.48 -3.49 -2.76 -2.43 -2.13 -1.63     4707     2210    1
#> pred[ARMADA: Adalimumab]  -0.23 0.21 -0.63 -0.35 -0.24 -0.12  0.21     2179     1816    1
#> pred[ARMADA: CZP]         -0.60 0.23 -1.11 -0.71 -0.59 -0.48 -0.11     1770     1186    1
#> pred[ARMADA: Etanercept]  -0.39 0.43 -1.26 -0.65 -0.40 -0.14  0.49     2202     1760    1
#> pred[ARMADA: Infliximab]  -0.71 0.20 -1.09 -0.82 -0.71 -0.61 -0.30     2706     2192    1
#> pred[ARMADA: Rituximab]   -2.04 0.58 -3.21 -2.39 -2.02 -1.68 -0.97     4464     2315    1
#> pred[ARMADA: Tocilizumab] -0.16 0.25 -0.66 -0.31 -0.17 -0.03  0.38     2140     1727    1
#> 
#> ----------------------------------------------------------------- Study: ATTEST ---- 
#> 
#>                            mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[ATTEST: Placebo]     -1.40 0.24 -1.87 -1.56 -1.40 -1.24 -0.95     5837     2749    1
#> pred[ATTEST: Adalimumab]  -0.19 0.22 -0.62 -0.32 -0.20 -0.07  0.26     2456     1746    1
#> pred[ATTEST: CZP]         -0.56 0.27 -1.12 -0.70 -0.56 -0.42  0.01     1474     1039    1
#> pred[ATTEST: Etanercept]  -0.35 0.47 -1.27 -0.63 -0.36 -0.08  0.60     1843     1561    1
#> pred[ATTEST: Infliximab]  -0.67 0.23 -1.12 -0.79 -0.67 -0.55 -0.22     2141     1932    1
#> pred[ATTEST: Rituximab]   -2.00 0.58 -3.17 -2.35 -1.99 -1.62 -0.92     4337     2220    1
#> pred[ATTEST: Tocilizumab] -0.12 0.24 -0.60 -0.27 -0.13  0.01  0.37     2388     1862    1
#> 
#> --------------------------------------------------------------- Study: CHARISMA ---- 
#> 
#>                              mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[CHARISMA: Placebo]     -0.94 0.31 -1.58 -1.14 -0.93 -0.71 -0.34     5569     2764    1
#> pred[CHARISMA: Adalimumab]  -0.17 0.24 -0.63 -0.31 -0.18 -0.04  0.31     2246     1650    1
#> pred[CHARISMA: CZP]         -0.53 0.30 -1.13 -0.69 -0.55 -0.38  0.12     1382     1109    1
#> pred[CHARISMA: Etanercept]  -0.33 0.49 -1.28 -0.62 -0.35 -0.06  0.69     1673     1461    1
#> pred[CHARISMA: Infliximab]  -0.65 0.25 -1.16 -0.79 -0.66 -0.52 -0.14     1902     1747    1
#> pred[CHARISMA: Rituximab]   -1.98 0.59 -3.16 -2.34 -1.96 -1.59 -0.88     4074     2267    1
#> pred[CHARISMA: Tocilizumab] -0.10 0.25 -0.60 -0.25 -0.11  0.04  0.39     2358     1768    1
#> 
#> ------------------------------------------------------------------ Study: DE019 ---- 
#> 
#>                           mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[DE019: Placebo]     -2.29 0.25 -2.80 -2.45 -2.28 -2.12 -1.83     5587     2643    1
#> pred[DE019: Adalimumab]  -0.23 0.21 -0.64 -0.35 -0.24 -0.13  0.20     2377     1971    1
#> pred[DE019: CZP]         -0.60 0.23 -1.10 -0.71 -0.59 -0.48 -0.14     1742     1146    1
#> pred[DE019: Etanercept]  -0.40 0.43 -1.26 -0.65 -0.40 -0.14  0.45     2247     1786    1
#> pred[DE019: Infliximab]  -0.71 0.20 -1.11 -0.82 -0.71 -0.61 -0.30     2619     2074    1
#> pred[DE019: Rituximab]   -2.04 0.58 -3.21 -2.38 -2.03 -1.68 -0.96     4479     2426    1
#> pred[DE019: Tocilizumab] -0.17 0.25 -0.65 -0.31 -0.17 -0.03  0.36     2111     1718    1
#> 
#> --------------------------------------------------------------- Study: Kim 2007 ---- 
#> 
#>                              mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[Kim 2007: Placebo]     -1.85 0.37 -2.62 -2.08 -1.83 -1.61 -1.17     6934     2548    1
#> pred[Kim 2007: Adalimumab]  -0.21 0.21 -0.62 -0.33 -0.22 -0.10  0.22     2583     2069    1
#> pred[Kim 2007: CZP]         -0.58 0.25 -1.11 -0.70 -0.58 -0.45 -0.05     1616     1027    1
#> pred[Kim 2007: Etanercept]  -0.37 0.45 -1.26 -0.64 -0.38 -0.11  0.54     2036     1700    1
#> pred[Kim 2007: Infliximab]  -0.69 0.21 -1.10 -0.80 -0.70 -0.58 -0.26     2508     2131    1
#> pred[Kim 2007: Rituximab]   -2.02 0.58 -3.19 -2.36 -2.01 -1.65 -0.95     4483     2316    1
#> pred[Kim 2007: Tocilizumab] -0.14 0.24 -0.61 -0.29 -0.15 -0.01  0.37     2240     1824    1
#> 
#> ----------------------------------------------------------------- Study: OPTION ---- 
#> 
#>                            mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[OPTION: Placebo]     -2.13 0.23 -2.59 -2.28 -2.13 -1.98 -1.71     5208     2700    1
#> pred[OPTION: Adalimumab]  -0.23 0.21 -0.63 -0.34 -0.23 -0.12  0.21     2414     1915    1
#> pred[OPTION: CZP]         -0.59 0.24 -1.10 -0.70 -0.59 -0.47 -0.11     1692     1135    1
#> pred[OPTION: Etanercept]  -0.39 0.44 -1.25 -0.65 -0.39 -0.13  0.49     2150     1708    1
#> pred[OPTION: Infliximab]  -0.70 0.20 -1.10 -0.81 -0.71 -0.60 -0.29     2626     2015    1
#> pred[OPTION: Rituximab]   -2.03 0.58 -3.19 -2.37 -2.02 -1.67 -0.95     4491     2403    1
#> pred[OPTION: Tocilizumab] -0.16 0.24 -0.63 -0.30 -0.17 -0.02  0.35     2190     1733    1
#> 
#> ---------------------------------------------------------------- Study: RAPID 1 ---- 
#> 
#>                             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[RAPID 1: Placebo]     -2.54 0.27 -3.11 -2.71 -2.53 -2.35 -2.03     5127     2795    1
#> pred[RAPID 1: Adalimumab]  -0.24 0.21 -0.67 -0.36 -0.25 -0.13  0.20     2140     1925    1
#> pred[RAPID 1: CZP]         -0.61 0.22 -1.10 -0.71 -0.60 -0.49 -0.14     1901     1225    1
#> pred[RAPID 1: Etanercept]  -0.41 0.43 -1.25 -0.66 -0.41 -0.15  0.44     2383     1888    1
#> pred[RAPID 1: Infliximab]  -0.72 0.20 -1.11 -0.83 -0.73 -0.62 -0.31     2588     2292    1
#> pred[RAPID 1: Rituximab]   -2.05 0.58 -3.22 -2.40 -2.04 -1.69 -0.98     4429     2336    1
#> pred[RAPID 1: Tocilizumab] -0.18 0.25 -0.67 -0.32 -0.18 -0.04  0.38     1947     1587    1
#> 
#> ---------------------------------------------------------------- Study: RAPID 2 ---- 
#> 
#>                             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[RAPID 2: Placebo]     -3.55 0.55 -4.79 -3.88 -3.51 -3.17 -2.62     4913     2349    1
#> pred[RAPID 2: Adalimumab]  -0.29 0.25 -0.81 -0.43 -0.29 -0.15  0.21     1426     1472    1
#> pred[RAPID 2: CZP]         -0.65 0.22 -1.12 -0.77 -0.65 -0.54 -0.22     2280     1464    1
#> pred[RAPID 2: Etanercept]  -0.45 0.41 -1.28 -0.70 -0.45 -0.20  0.35     3034     2272    1
#> pred[RAPID 2: Infliximab]  -0.77 0.22 -1.23 -0.88 -0.76 -0.65 -0.33     1838     1628    1
#> pred[RAPID 2: Rituximab]   -2.10 0.59 -3.29 -2.46 -2.08 -1.72 -1.01     3916     2251    1
#> pred[RAPID 2: Tocilizumab] -0.22 0.30 -0.83 -0.39 -0.22 -0.06  0.42     1607     1455    1
#> 
#> ------------------------------------------------------------------ Study: START ---- 
#> 
#>                           mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[START: Placebo]     -2.32 0.18 -2.67 -2.43 -2.32 -2.20 -1.98     5690     2690    1
#> pred[START: Adalimumab]  -0.24 0.21 -0.64 -0.35 -0.24 -0.13  0.19     2372     1895    1
#> pred[START: CZP]         -0.60 0.23 -1.10 -0.71 -0.59 -0.48 -0.13     1789     1144    1
#> pred[START: Etanercept]  -0.40 0.43 -1.25 -0.65 -0.40 -0.14  0.46     2253     1813    1
#> pred[START: Infliximab]  -0.71 0.20 -1.10 -0.82 -0.72 -0.61 -0.29     2626     2169    1
#> pred[START: Rituximab]   -2.04 0.58 -3.20 -2.38 -2.03 -1.68 -0.97     4480     2142    1
#> pred[START: Tocilizumab] -0.17 0.25 -0.64 -0.31 -0.18 -0.03  0.36     2054     1594    1
#> 
#> ------------------------------------------------------------ Study: Strand 2006 ---- 
#> 
#>                                 mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[Strand 2006: Placebo]     -2.04 0.49 -3.06 -2.34 -2.01 -1.70 -1.16     5986     2743    1
#> pred[Strand 2006: Adalimumab]  -0.22 0.21 -0.64 -0.34 -0.23 -0.11  0.22     2598     1961    1
#> pred[Strand 2006: CZP]         -0.59 0.24 -1.11 -0.71 -0.59 -0.47 -0.08     1683     1119    1
#> pred[Strand 2006: Etanercept]  -0.39 0.44 -1.26 -0.64 -0.39 -0.13  0.52     2137     1749    1
#> pred[Strand 2006: Infliximab]  -0.70 0.21 -1.13 -0.81 -0.71 -0.60 -0.26     2691     2107    1
#> pred[Strand 2006: Rituximab]   -2.03 0.58 -3.20 -2.37 -2.01 -1.66 -0.97     4526     2256    1
#> pred[Strand 2006: Tocilizumab] -0.16 0.25 -0.64 -0.30 -0.16 -0.02  0.35     2265     1896    1
#> 
#> --------------------------------------------------------- Study: Weinblatt 1999 ---- 
#> 
#>                                    mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS
#> pred[Weinblatt 1999: Placebo]     -3.91 1.27 -6.95 -4.61 -3.72 -3.00 -1.96     3506     1906
#> pred[Weinblatt 1999: Adalimumab]  -0.30 0.30 -0.97 -0.44 -0.29 -0.15  0.23     1221     1525
#> pred[Weinblatt 1999: CZP]         -0.67 0.26 -1.25 -0.79 -0.65 -0.53 -0.16     1969     1566
#> pred[Weinblatt 1999: Etanercept]  -0.47 0.38 -1.23 -0.69 -0.46 -0.23  0.27     3918     2262
#> pred[Weinblatt 1999: Infliximab]  -0.78 0.26 -1.37 -0.90 -0.76 -0.64 -0.32     1568     1343
#> pred[Weinblatt 1999: Rituximab]   -2.11 0.61 -3.36 -2.47 -2.08 -1.74 -1.00     3259     2039
#> pred[Weinblatt 1999: Tocilizumab] -0.24 0.34 -0.97 -0.41 -0.23 -0.05  0.43     1475     1304
#>                                   Rhat
#> pred[Weinblatt 1999: Placebo]        1
#> pred[Weinblatt 1999: Adalimumab]     1
#> pred[Weinblatt 1999: CZP]            1
#> pred[Weinblatt 1999: Etanercept]     1
#> pred[Weinblatt 1999: Infliximab]     1
#> pred[Weinblatt 1999: Rituximab]      1
#> pred[Weinblatt 1999: Tocilizumab]    1
```

We can also produce treatment rankings, rank probabilities, and
cumulative rank probabilities.

``` r

(cert_ranks <- posterior_ranks(cert_fit_RE, newdata = newdata,
                               lower_better = FALSE))
#> ------------------------------------------------------------------ Study: New 1 ---- 
#> 
#> Covariate values:
#>    .mu
#>  -2.42
#> 
#>                          mean   sd 2.5% 25% 50% 75% 97.5% Bulk_ESS Tail_ESS Rhat
#> rank[New 1: Placebo]     6.76 0.43    6   7   7   7     7     3324       NA    1
#> rank[New 1: Adalimumab]  2.08 0.89    1   1   2   3     4     2661     1989    1
#> rank[New 1: CZP]         3.83 0.90    2   3   4   4     5     2836     2166    1
#> rank[New 1: Etanercept]  2.89 1.41    1   2   3   4     5     2548     1871    1
#> rank[New 1: Infliximab]  4.43 0.82    2   4   5   5     5     2292     2342    1
#> rank[New 1: Rituximab]   6.19 0.56    5   6   6   6     7     3099       NA    1
#> rank[New 1: Tocilizumab] 1.82 0.96    1   1   2   2     4     1848     2146    1
plot(cert_ranks)
```

![](example_certolizumab_files/figure-html/certolizumab_ranks-1.png)

``` r

(cert_rankprobs <- posterior_rank_probs(cert_fit_RE, newdata = newdata,
                                        lower_better = FALSE))
#> ------------------------------------------------------------------ Study: New 1 ---- 
#> 
#> Covariate values:
#>    .mu
#>  -2.42
#> 
#>                       p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5] p_rank[6] p_rank[7]
#> d[New 1: Placebo]          0.00      0.00      0.00      0.00      0.00      0.24      0.76
#> d[New 1: Adalimumab]       0.27      0.45      0.22      0.05      0.01      0.00      0.00
#> d[New 1: CZP]              0.02      0.05      0.25      0.46      0.22      0.01      0.00
#> d[New 1: Etanercept]       0.23      0.16      0.27      0.16      0.16      0.01      0.00
#> d[New 1: Infliximab]       0.01      0.02      0.11      0.28      0.58      0.01      0.00
#> d[New 1: Rituximab]        0.00      0.00      0.00      0.00      0.02      0.74      0.24
#> d[New 1: Tocilizumab]      0.47      0.32      0.15      0.04      0.02      0.00      0.00
plot(cert_rankprobs)
```

![](example_certolizumab_files/figure-html/certolizumab_rankprobs-1.png)

``` r

(cert_cumrankprobs <- posterior_rank_probs(cert_fit_RE, cumulative = TRUE,
                                           newdata = newdata, lower_better = FALSE))
#> ------------------------------------------------------------------ Study: New 1 ---- 
#> 
#> Covariate values:
#>    .mu
#>  -2.42
#> 
#>                       p_rank[1] p_rank[2] p_rank[3] p_rank[4] p_rank[5] p_rank[6] p_rank[7]
#> d[New 1: Placebo]          0.00      0.00      0.00      0.00      0.00      0.24         1
#> d[New 1: Adalimumab]       0.27      0.72      0.94      0.99      1.00      1.00         1
#> d[New 1: CZP]              0.02      0.06      0.31      0.78      0.99      1.00         1
#> d[New 1: Etanercept]       0.23      0.39      0.67      0.82      0.99      1.00         1
#> d[New 1: Infliximab]       0.01      0.03      0.13      0.42      0.99      1.00         1
#> d[New 1: Rituximab]        0.00      0.00      0.01      0.01      0.03      0.76         1
#> d[New 1: Tocilizumab]      0.47      0.79      0.94      0.98      1.00      1.00         1
plot(cert_cumrankprobs)
```

![](example_certolizumab_files/figure-html/certolizumab_cumrankprobs-1.png)

It is also possible to combine baseline risk meta-regression with
regular meta-regression. For example, we can add `disease_duration` to
the regression formula.

``` r

nma(cert_net,
    trt_effects = "fixed",
    regression = ~(disease_duration + .mu):.trt,
    prior_intercept = normal(scale = sqrt(1000)),
    prior_trt = normal(scale = 100),
    prior_reg = normal(scale = 100),
    adapt_delta = 0.95)
#> Note: Setting "Placebo" as the network reference treatment.
#> Warning: There were 11 divergent transitions after warmup. See
#> https://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
#> to find out why this is a problem and how to eliminate them.
#> Warning: Examine the pairs() plot to diagnose sampling problems
#> A fixed effects NMA with a binomial likelihood (logit link).
#> Regression model: ~(disease_duration + .mu):.trt.
#> Centred covariates at the following overall mean values:
#> disease_duration              .mu 
#>         8.209583        -2.415570 
#> Inference for Stan model: binomial_1par.
#> 4 chains, each with iter=2000; warmup=1000; thin=1; 
#> post-warmup draws per chain=1000, total post-warmup draws=4000.
#> 
#>                                               mean se_mean   sd     2.5%      25%      50%
#> beta[disease_duration:.trtclassTreatment]    -0.01    0.00 0.04    -0.09    -0.04    -0.01
#> beta[.trtclassTreatment:.mu]                 -0.92    0.01 0.11    -1.04    -0.99    -0.96
#> d[Adalimumab]                                 2.15    0.00 0.15     1.85     2.05     2.15
#> d[CZP]                                        1.82    0.00 0.15     1.56     1.72     1.81
#> d[Etanercept]                                 2.15    0.02 0.42     1.40     1.89     2.13
#> d[Infliximab]                                 1.67    0.00 0.10     1.47     1.60     1.67
#> d[Rituximab]                                  0.39    0.01 0.52    -0.72     0.06     0.42
#> d[Tocilizumab]                                2.17    0.00 0.15     1.88     2.07     2.17
#> lp__                                      -1709.14    0.08 3.13 -1716.30 -1711.04 -1708.82
#>                                                75%    97.5% n_eff Rhat
#> beta[disease_duration:.trtclassTreatment]     0.02     0.08  1137 1.00
#> beta[.trtclassTreatment:.mu]                 -0.88    -0.63   423 1.01
#> d[Adalimumab]                                 2.25     2.42  1344 1.00
#> d[CZP]                                        1.91     2.16  1049 1.00
#> d[Etanercept]                                 2.38     3.03   595 1.00
#> d[Infliximab]                                 1.74     1.85  1806 1.00
#> d[Rituximab]                                  0.74     1.32  2899 1.00
#> d[Tocilizumab]                                2.28     2.48  3220 1.00
#> lp__                                      -1706.94 -1703.82  1414 1.00
#> 
#> Samples were drawn using NUTS(diag_e) at Fri Dec 18 16:01:31 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
```

## References

Dias, S., A. J. Sutton, N. J. Welton, and A. E. Ades. 2011. *NICE DSU
Technical Support Document 3: Heterogeneity: Subgroups, Meta-Regression,
Bias and Bias-Adjustment*. National Institute for Health and Care
Excellence. <https://sheffield.ac.uk/nice-dsu>.
