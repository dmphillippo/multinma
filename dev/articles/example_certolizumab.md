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
#> Warning: There were 1 divergent transitions after warmup. See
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
#> beta[.mu:.trtclassTreatment]    -0.93    0.00 0.09    -1.04    -0.99    -0.95    -0.89
#> d[Adalimumab]                    2.12    0.00 0.11     1.91     2.05     2.12     2.20
#> d[CZP]                           1.85    0.00 0.10     1.67     1.78     1.84     1.91
#> d[Etanercept]                    2.07    0.01 0.33     1.48     1.85     2.06     2.27
#> d[Infliximab]                    1.67    0.00 0.09     1.48     1.61     1.68     1.74
#> d[Rituximab]                     0.35    0.01 0.50    -0.74     0.01     0.38     0.71
#> d[Tocilizumab]                   2.20    0.00 0.13     1.93     2.11     2.20     2.29
#> lp__                         -1708.59    0.07 3.04 -1715.50 -1710.47 -1708.23 -1706.41
#>                                 97.5% n_eff Rhat
#> beta[.mu:.trtclassTreatment]    -0.68   721    1
#> d[Adalimumab]                    2.33  3730    1
#> d[CZP]                           2.06  1730    1
#> d[Etanercept]                    2.77  1731    1
#> d[Infliximab]                    1.85  3534    1
#> d[Rituximab]                     1.24  4599    1
#> d[Tocilizumab]                   2.45  3227    1
#> lp__                         -1703.65  1811    1
#> 
#> Samples were drawn using NUTS(diag_e) at Fri Dec 11 11:09:35 2026.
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
#> Warning: There were 5 divergent transitions after warmup. See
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
#> beta[.mu:.trtclassTreatment]    -0.96    0.00 0.09    -1.11    -1.00    -0.98    -0.92
#> d[Adalimumab]                    2.19    0.01 0.24     1.81     2.06     2.17     2.30
#> d[CZP]                           1.81    0.01 0.23     1.34     1.70     1.82     1.93
#> d[Etanercept]                    2.00    0.01 0.44     1.13     1.74     2.00     2.26
#> d[Infliximab]                    1.70    0.01 0.25     1.28     1.60     1.70     1.81
#> d[Rituximab]                     0.37    0.01 0.58    -0.84     0.00     0.39     0.76
#> d[Tocilizumab]                   2.25    0.01 0.26     1.75     2.10     2.24     2.38
#> lp__                         -1714.78    0.12 4.41 -1723.83 -1717.69 -1714.49 -1711.64
#> tau                              0.23    0.01 0.19     0.01     0.10     0.19     0.30
#>                                 97.5% n_eff Rhat
#> beta[.mu:.trtclassTreatment]    -0.75  1244 1.00
#> d[Adalimumab]                    2.66   752 1.00
#> d[CZP]                           2.27  1126 1.00
#> d[Etanercept]                    2.86  2585 1.00
#> d[Infliximab]                    2.17   652 1.01
#> d[Rituximab]                     1.41  3722 1.00
#> d[Tocilizumab]                   2.80  1997 1.00
#> lp__                         -1706.99  1270 1.00
#> tau                              0.69   434 1.01
#> 
#> Samples were drawn using NUTS(diag_e) at Fri Dec 11 11:09:39 2026.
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
#> Residual deviance: 27.2 (on 24 data points)
#>                pD: 18.8
#>               DIC: 46
(dic_RE <- dic(cert_fit_RE))
#> Residual deviance: 24.5 (on 24 data points)
#>                pD: 21.8
#>               DIC: 46.3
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
#> d[New 1: Adalimumab]  2.12 0.11  1.91 2.05 2.12 2.20  2.33     3770     2160    1
#> d[New 1: CZP]         1.85 0.10  1.67 1.78 1.84 1.91  2.06     1953     1370    1
#> d[New 1: Etanercept]  2.07 0.33  1.48 1.85 2.06 2.27  2.77     1963     1242    1
#> d[New 1: Infliximab]  1.67 0.09  1.48 1.61 1.68 1.74  1.85     3726     2493    1
#> d[New 1: Rituximab]   0.35 0.50 -0.74 0.01 0.38 0.71  1.24     4967     2336    1
#> d[New 1: Tocilizumab] 2.20 0.13  1.93 2.11 2.20 2.29  2.45     3260     2644    1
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
#> d[New 1: Adalimumab]  2.19 0.24  1.81 2.06 2.17 2.30  2.66     2268     1226 1.00
#> d[New 1: CZP]         1.81 0.23  1.34 1.70 1.82 1.93  2.27     1493     1023 1.00
#> d[New 1: Etanercept]  2.00 0.44  1.13 1.74 2.00 2.26  2.86     2780     1984 1.00
#> d[New 1: Infliximab]  1.70 0.25  1.28 1.60 1.70 1.81  2.17     1459     1075 1.01
#> d[New 1: Rituximab]   0.37 0.58 -0.84 0.00 0.39 0.76  1.41     3781     1975 1.00
#> d[New 1: Tocilizumab] 2.25 0.26  1.75 2.10 2.24 2.38  2.80     2350     1745 1.00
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
#>  -15.13
#> 
#>                           mean    sd 2.5%  25%  50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[Abe 2006: Adalimumab]  14.71 13.33 2.97 5.59 9.52 19.25 51.02     1420     1574    1
#> d[Abe 2006: CZP]         14.34 13.28 2.73 5.26 9.19 18.81 50.59     1467     1545    1
#> d[Abe 2006: Etanercept]  14.52 13.28 2.93 5.46 9.31 19.00 50.68     1491     1595    1
#> d[Abe 2006: Infliximab]  14.22 13.29 2.49 5.13 9.11 18.76 50.56     1432     1577    1
#> d[Abe 2006: Rituximab]   12.89 13.34 0.94 3.80 7.83 17.52 49.34     1422     1587    1
#> d[Abe 2006: Tocilizumab] 14.77 13.32 2.96 5.67 9.61 19.30 51.13     1423     1600    1
#> 
#> ----------------------------------------------------------------- Study: ARMADA ---- 
#> 
#> Covariate values:
#>    .mu
#>  -2.48
#> 
#>                        mean   sd  2.5%   25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[ARMADA: Adalimumab]  2.25 0.54  1.31  1.88 2.21 2.58  3.42     3205     1681    1
#> d[ARMADA: CZP]         1.88 0.52  0.95  1.54 1.85 2.20  2.97     4036     2255    1
#> d[ARMADA: Etanercept]  2.06 0.64  0.84  1.66 2.06 2.46  3.36     4353     2335    1
#> d[ARMADA: Infliximab]  1.77 0.53  0.80  1.42 1.74 2.10  2.90     3117     1652    1
#> d[ARMADA: Rituximab]   0.43 0.76 -1.06 -0.08 0.43 0.94  1.93     4310     2216    1
#> d[ARMADA: Tocilizumab] 2.31 0.54  1.38  1.93 2.27 2.64  3.46     4122     2401    1
#> 
#> ----------------------------------------------------------------- Study: ATTEST ---- 
#> 
#> Covariate values:
#>    .mu
#>  -1.41
#> 
#>                         mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[ATTEST: Adalimumab]   1.22 0.34  0.62  1.01  1.21  1.41  1.90     2785     1449    1
#> d[ATTEST: CZP]          0.84 0.35  0.16  0.63  0.84  1.07  1.52     1986     1244    1
#> d[ATTEST: Etanercept]   1.03 0.53  0.02  0.70  1.03  1.36  2.07     2855     2068    1
#> d[ATTEST: Infliximab]   0.73 0.35  0.08  0.53  0.73  0.94  1.41     2090     1560    1
#> d[ATTEST: Rituximab]   -0.60 0.63 -1.93 -1.00 -0.57 -0.19  0.61     4181     2097    1
#> d[ATTEST: Tocilizumab]  1.28 0.34  0.62  1.05  1.27  1.49  1.96     3593     2025    1
#> 
#> --------------------------------------------------------------- Study: CHARISMA ---- 
#> 
#> Covariate values:
#>    .mu
#>  -0.93
#> 
#>                           mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[CHARISMA: Adalimumab]   0.76 0.40  0.02  0.51  0.75  1.01  1.56     2889     1533    1
#> d[CHARISMA: CZP]          0.39 0.43 -0.45  0.12  0.39  0.66  1.23     1928     1237    1
#> d[CHARISMA: Etanercept]   0.57 0.59 -0.57  0.22  0.57  0.94  1.70     2635     2241    1
#> d[CHARISMA: Infliximab]   0.27 0.44 -0.55  0.02  0.28  0.53  1.11     2038     1280    1
#> d[CHARISMA: Rituximab]   -1.06 0.68 -2.40 -1.50 -1.05 -0.61  0.19     4367     2611    1
#> d[CHARISMA: Tocilizumab]  0.82 0.40  0.04  0.56  0.82  1.07  1.62     3485     2562    1
#> 
#> ------------------------------------------------------------------ Study: DE019 ---- 
#> 
#> Covariate values:
#>    .mu
#>  -2.29
#> 
#>                       mean   sd  2.5%   25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[DE019: Adalimumab]  2.07 0.33  1.49  1.84 2.05 2.27  2.70     2863     1583    1
#> d[DE019: CZP]         1.69 0.33  1.04  1.48 1.69 1.91  2.35     2123     1617    1
#> d[DE019: Etanercept]  1.87 0.51  0.86  1.56 1.88 2.20  2.88     3000     2085    1
#> d[DE019: Infliximab]  1.58 0.35  0.97  1.38 1.58 1.79  2.24     2251     1444    1
#> d[DE019: Rituximab]   0.24 0.62 -1.03 -0.16 0.27 0.65  1.39     4073     2013    1
#> d[DE019: Tocilizumab] 2.12 0.35  1.47  1.88 2.12 2.35  2.81     3165     2088    1
#> 
#> --------------------------------------------------------------- Study: Kim 2007 ---- 
#> 
#> Covariate values:
#>    .mu
#>  -1.84
#> 
#>                           mean   sd  2.5%   25%   50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[Kim 2007: Adalimumab]   1.63 0.43  0.84  1.35  1.62 1.89  2.51     2992     1547    1
#> d[Kim 2007: CZP]          1.26 0.44  0.41  0.97  1.26 1.54  2.13     2275     1783    1
#> d[Kim 2007: Etanercept]   1.44 0.58  0.29  1.09  1.45 1.81  2.58     3287     2380    1
#> d[Kim 2007: Infliximab]   1.15 0.44  0.33  0.88  1.14 1.42  2.00     2408     1631    1
#> d[Kim 2007: Rituximab]   -0.19 0.68 -1.56 -0.65 -0.17 0.28  1.07     3546     2253    1
#> d[Kim 2007: Tocilizumab]  1.69 0.43  0.84  1.41  1.69 1.97  2.58     3807     2619    1
#> 
#> ----------------------------------------------------------------- Study: OPTION ---- 
#> 
#> Covariate values:
#>    .mu
#>  -2.13
#> 
#>                        mean   sd  2.5%   25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[OPTION: Adalimumab]  1.92 0.32  1.34  1.72 1.90 2.10  2.54     2890     1526    1
#> d[OPTION: CZP]         1.54 0.32  0.89  1.35 1.55 1.74  2.19     1848     1621    1
#> d[OPTION: Etanercept]  1.72 0.50  0.74  1.42 1.73 2.03  2.72     2909     2025    1
#> d[OPTION: Infliximab]  1.43 0.34  0.83  1.24 1.43 1.62  2.08     1856     1395    1
#> d[OPTION: Rituximab]   0.09 0.63 -1.17 -0.31 0.12 0.51  1.21     4078     2024    1
#> d[OPTION: Tocilizumab] 1.97 0.34  1.31  1.76 1.97 2.18  2.66     3211     2165    1
#> 
#> ---------------------------------------------------------------- Study: RAPID 1 ---- 
#> 
#> Covariate values:
#>    .mu
#>  -2.54
#> 
#>                         mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[RAPID 1: Adalimumab]  2.31 0.36  1.66 2.08 2.29 2.50  3.05     3041     1607    1
#> d[RAPID 1: CZP]         1.93 0.35  1.24 1.71 1.93 2.15  2.67     2950     2025    1
#> d[RAPID 1: Etanercept]  2.12 0.51  1.08 1.80 2.12 2.45  3.10     3552     2352    1
#> d[RAPID 1: Infliximab]  1.82 0.36  1.16 1.60 1.81 2.04  2.55     2334     1274    1
#> d[RAPID 1: Rituximab]   0.48 0.64 -0.84 0.09 0.50 0.91  1.68     3971     1842    1
#> d[RAPID 1: Tocilizumab] 2.36 0.38  1.67 2.11 2.35 2.59  3.14     3091     2071    1
#> 
#> ---------------------------------------------------------------- Study: RAPID 2 ---- 
#> 
#> Covariate values:
#>    .mu
#>  -3.56
#> 
#>                         mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[RAPID 2: Adalimumab]  3.29 0.60  2.30 2.87 3.21 3.63  4.63     3273     1677    1
#> d[RAPID 2: CZP]         2.91 0.59  1.89 2.51 2.86 3.25  4.19     3477     2265    1
#> d[RAPID 2: Etanercept]  3.09 0.69  1.80 2.63 3.07 3.55  4.50     3522     2842    1
#> d[RAPID 2: Infliximab]  2.80 0.59  1.77 2.40 2.75 3.16  4.08     2623     2138    1
#> d[RAPID 2: Rituximab]   1.46 0.79 -0.05 0.93 1.45 1.95  3.07     3653     1991    1
#> d[RAPID 2: Tocilizumab] 3.34 0.61  2.31 2.91 3.28 3.71  4.69     3620     2225    1
#> 
#> ------------------------------------------------------------------ Study: START ---- 
#> 
#> Covariate values:
#>    .mu
#>  -2.32
#> 
#>                       mean   sd  2.5%   25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[START: Adalimumab]  2.10 0.30  1.60  1.91 2.09 2.26  2.67     2904     1408    1
#> d[START: CZP]         1.72 0.29  1.13  1.54 1.73 1.91  2.27     2060     1706    1
#> d[START: Etanercept]  1.91 0.47  0.98  1.62 1.90 2.20  2.82     2842     2114    1
#> d[START: Infliximab]  1.61 0.31  1.08  1.43 1.62 1.78  2.21     1934     1398    1
#> d[START: Rituximab]   0.28 0.61 -0.97 -0.11 0.30 0.68  1.38     3792     2052    1
#> d[START: Tocilizumab] 2.15 0.31  1.56  1.96 2.15 2.34  2.80     2862     1954    1
#> 
#> ------------------------------------------------------------ Study: Strand 2006 ---- 
#> 
#> Covariate values:
#>    .mu
#>  -2.03
#> 
#>                             mean   sd  2.5%   25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[Strand 2006: Adalimumab]  1.82 0.54  0.85  1.46 1.78 2.14  2.98     3772     1683    1
#> d[Strand 2006: CZP]         1.45 0.54  0.41  1.09 1.42 1.78  2.60     3695     2170    1
#> d[Strand 2006: Etanercept]  1.63 0.66  0.36  1.20 1.63 2.04  2.97     3827     2780    1
#> d[Strand 2006: Infliximab]  1.33 0.55  0.34  0.98 1.30 1.67  2.52     3222     1861    1
#> d[Strand 2006: Rituximab]   0.00 0.77 -1.52 -0.50 0.00 0.50  1.52     4498     2227    1
#> d[Strand 2006: Tocilizumab] 1.88 0.55  0.87  1.51 1.85 2.21  3.05     4792     2683    1
#> 
#> --------------------------------------------------------- Study: Weinblatt 1999 ---- 
#> 
#> Covariate values:
#>    .mu
#>  -3.89
#> 
#>                                mean   sd  2.5%  25%  50%  75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[Weinblatt 1999: Adalimumab]  3.61 1.27  1.74 2.72 3.41 4.23  6.78     3714     2075    1
#> d[Weinblatt 1999: CZP]         3.24 1.26  1.32 2.37 3.06 3.86  6.35     3969     2340    1
#> d[Weinblatt 1999: Etanercept]  3.42 1.32  1.32 2.53 3.26 4.13  6.40     3987     2492    1
#> d[Weinblatt 1999: Infliximab]  3.13 1.26  1.24 2.26 2.94 3.74  6.18     3133     2370    1
#> d[Weinblatt 1999: Rituximab]   1.79 1.38 -0.48 0.86 1.65 2.50  5.02     3724     2250    1
#> d[Weinblatt 1999: Tocilizumab] 3.67 1.29  1.72 2.77 3.48 4.29  6.84     3676     2177    1
```

To produce predictions against a reference baseline risk distribution,
[`predict()`](https://rdrr.io/r/stats/predict.html) will use the `.mu`
values sampled from the `baseline` distribution, for example:

``` r

predict(cert_fit_RE, baseline = distr(qnorm, mean = cert_fit_RE$xbar[[".mu"]], sd = 0.5))
#> ------------------------------------------------------------------ Study: New 1 ---- 
#> 
#>                           mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[New 1: Placebo]     -2.42 0.51 -3.43 -2.76 -2.43 -2.08 -1.43     4032     3972 1.00
#> pred[New 1: Adalimumab]  -0.23 0.24 -0.63 -0.36 -0.24 -0.12  0.24     2277     1301 1.00
#> pred[New 1: CZP]         -0.60 0.23 -1.10 -0.72 -0.60 -0.48 -0.14     1558     1123 1.00
#> pred[New 1: Etanercept]  -0.42 0.44 -1.31 -0.68 -0.41 -0.16  0.44     2817     2178 1.00
#> pred[New 1: Infliximab]  -0.72 0.25 -1.16 -0.83 -0.72 -0.60 -0.24     1478     1054 1.01
#> pred[New 1: Rituximab]   -2.05 0.59 -3.25 -2.41 -2.03 -1.66 -1.00     3807     2020 1.00
#> pred[New 1: Tocilizumab] -0.17 0.27 -0.70 -0.32 -0.18 -0.03  0.38     2409     1838 1.00
```

When not passing a `baseline` distribution, predictions will be produced
per study. The estimated study-specific intercepts are used in the
baseline risk meta-regression.

``` r

predict(cert_fit_RE)
#> --------------------------------------------------------------- Study: Abe 2006 ---- 
#> 
#>                               mean    sd   2.5%    25%   50%   75% 97.5% Bulk_ESS Tail_ESS
#> pred[Abe 2006: Placebo]     -15.13 13.28 -51.54 -19.69 -9.95 -6.08 -3.48     1488     1600
#> pred[Abe 2006: Adalimumab]   -0.41  0.53  -1.31  -0.72 -0.45 -0.15  0.62     2275     1353
#> pred[Abe 2006: CZP]          -0.79  0.47  -1.70  -1.04 -0.79 -0.55  0.15     2757     1914
#> pred[Abe 2006: Etanercept]   -0.61  0.56  -1.73  -0.93 -0.60 -0.29  0.46     3322     2741
#> pred[Abe 2006: Infliximab]   -0.90  0.43  -1.71  -1.15 -0.92 -0.66 -0.04     3052     2036
#> pred[Abe 2006: Rituximab]    -2.24  0.75  -3.72  -2.71 -2.24 -1.77 -0.89     2672     2030
#> pred[Abe 2006: Tocilizumab]  -0.36  0.56  -1.40  -0.68 -0.38 -0.07  0.75     2221     1525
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
#> pred[ARMADA: Placebo]     -2.48 0.49 -3.48 -2.79 -2.44 -2.13 -1.60     6003     2689    1
#> pred[ARMADA: Adalimumab]  -0.22 0.24 -0.61 -0.35 -0.24 -0.12  0.24     2311     1283    1
#> pred[ARMADA: CZP]         -0.60 0.23 -1.08 -0.72 -0.59 -0.48 -0.13     1566     1211    1
#> pred[ARMADA: Etanercept]  -0.41 0.44 -1.28 -0.67 -0.41 -0.15  0.47     2790     2215    1
#> pred[ARMADA: Infliximab]  -0.71 0.25 -1.13 -0.82 -0.71 -0.59 -0.24     1524     1117    1
#> pred[ARMADA: Rituximab]   -2.05 0.58 -3.26 -2.41 -2.02 -1.65 -1.00     3756     1991    1
#> pred[ARMADA: Tocilizumab] -0.17 0.27 -0.68 -0.31 -0.17 -0.03  0.39     2439     1784    1
#> 
#> ----------------------------------------------------------------- Study: ATTEST ---- 
#> 
#>                            mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[ATTEST: Placebo]     -1.41 0.24 -1.92 -1.56 -1.39 -1.24 -0.96     5893     3079    1
#> pred[ATTEST: Adalimumab]  -0.19 0.24 -0.59 -0.32 -0.20 -0.07  0.29     2166     1312    1
#> pred[ATTEST: CZP]         -0.56 0.26 -1.10 -0.70 -0.56 -0.42 -0.04     1327      950    1
#> pred[ATTEST: Etanercept]  -0.38 0.47 -1.31 -0.65 -0.38 -0.11  0.57     2401     1900    1
#> pred[ATTEST: Infliximab]  -0.67 0.27 -1.15 -0.79 -0.67 -0.55 -0.18     1339     1017    1
#> pred[ATTEST: Rituximab]   -2.01 0.59 -3.24 -2.38 -1.99 -1.61 -0.96     3922     2210    1
#> pred[ATTEST: Tocilizumab] -0.13 0.25 -0.63 -0.27 -0.13  0.01  0.38     2683     2079    1
#> 
#> --------------------------------------------------------------- Study: CHARISMA ---- 
#> 
#>                              mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[CHARISMA: Placebo]     -0.93 0.32 -1.60 -1.13 -0.92 -0.72 -0.32     4963     2946    1
#> pred[CHARISMA: Adalimumab]  -0.17 0.26 -0.60 -0.31 -0.19 -0.04  0.35     2036     1341    1
#> pred[CHARISMA: CZP]         -0.54 0.29 -1.13 -0.69 -0.55 -0.39  0.07     1302      936    1
#> pred[CHARISMA: Etanercept]  -0.36 0.49 -1.32 -0.65 -0.36 -0.08  0.64     2255     2035    1
#> pred[CHARISMA: Infliximab]  -0.66 0.29 -1.19 -0.79 -0.66 -0.51 -0.12     1278      909    1
#> pred[CHARISMA: Rituximab]   -1.99 0.59 -3.23 -2.36 -1.97 -1.59 -0.91     3912     2228    1
#> pred[CHARISMA: Tocilizumab] -0.11 0.26 -0.62 -0.26 -0.12  0.04  0.41     2669     1908    1
#> 
#> ------------------------------------------------------------------ Study: DE019 ---- 
#> 
#>                           mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[DE019: Placebo]     -2.29 0.25 -2.80 -2.45 -2.28 -2.11 -1.84     6542     2994    1
#> pred[DE019: Adalimumab]  -0.22 0.24 -0.61 -0.35 -0.24 -0.12  0.24     2262     1286    1
#> pred[DE019: CZP]         -0.60 0.23 -1.08 -0.71 -0.59 -0.48 -0.14     1492      991    1
#> pred[DE019: Etanercept]  -0.41 0.44 -1.30 -0.67 -0.41 -0.15  0.44     2750     2036    1
#> pred[DE019: Infliximab]  -0.71 0.25 -1.13 -0.82 -0.71 -0.60 -0.23     1461     1079    1
#> pred[DE019: Rituximab]   -2.05 0.58 -3.25 -2.42 -2.03 -1.65 -0.99     3851     1974    1
#> pred[DE019: Tocilizumab] -0.17 0.26 -0.67 -0.32 -0.18 -0.03  0.37     2385     1781    1
#> 
#> --------------------------------------------------------------- Study: Kim 2007 ---- 
#> 
#>                              mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[Kim 2007: Placebo]     -1.84 0.37 -2.61 -2.08 -1.83 -1.59 -1.15     5707     2793    1
#> pred[Kim 2007: Adalimumab]  -0.20 0.24 -0.58 -0.33 -0.22 -0.10  0.26     2339     1273    1
#> pred[Kim 2007: CZP]         -0.58 0.25 -1.09 -0.70 -0.58 -0.45 -0.09     1407     1017    1
#> pred[Kim 2007: Etanercept]  -0.40 0.46 -1.32 -0.66 -0.39 -0.13  0.51     2566     2016    1
#> pred[Kim 2007: Infliximab]  -0.69 0.26 -1.14 -0.80 -0.69 -0.57 -0.21     1431      996    1
#> pred[Kim 2007: Rituximab]   -2.03 0.58 -3.23 -2.39 -2.01 -1.63 -0.97     3977     2018    1
#> pred[Kim 2007: Tocilizumab] -0.15 0.26 -0.64 -0.29 -0.15 -0.01  0.37     2569     1913    1
#> 
#> ----------------------------------------------------------------- Study: OPTION ---- 
#> 
#>                            mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[OPTION: Placebo]     -2.13 0.23 -2.60 -2.28 -2.13 -1.98 -1.70     6059     2340    1
#> pred[OPTION: Adalimumab]  -0.22 0.24 -0.60 -0.34 -0.23 -0.11  0.25     2284     1296    1
#> pred[OPTION: CZP]         -0.59 0.24 -1.09 -0.71 -0.59 -0.47 -0.12     1459     1007    1
#> pred[OPTION: Etanercept]  -0.41 0.44 -1.31 -0.67 -0.41 -0.14  0.47     2673     2028    1
#> pred[OPTION: Infliximab]  -0.70 0.25 -1.13 -0.81 -0.71 -0.59 -0.23     1468     1032    1
#> pred[OPTION: Rituximab]   -2.04 0.58 -3.23 -2.40 -2.02 -1.64 -0.99     3907     1995    1
#> pred[OPTION: Tocilizumab] -0.16 0.26 -0.65 -0.30 -0.17 -0.02  0.37     2472     1796    1
#> 
#> ---------------------------------------------------------------- Study: RAPID 1 ---- 
#> 
#>                             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[RAPID 1: Placebo]     -2.54 0.28 -3.12 -2.71 -2.53 -2.35 -2.02     8015     2986 1.00
#> pred[RAPID 1: Adalimumab]  -0.23 0.24 -0.63 -0.36 -0.25 -0.12  0.23     2258     1229 1.00
#> pred[RAPID 1: CZP]         -0.61 0.23 -1.08 -0.72 -0.60 -0.49 -0.15     1542     1073 1.00
#> pred[RAPID 1: Etanercept]  -0.42 0.43 -1.29 -0.68 -0.42 -0.16  0.43     2813     2087 1.00
#> pred[RAPID 1: Infliximab]  -0.72 0.25 -1.14 -0.83 -0.72 -0.61 -0.24     1462     1041 1.01
#> pred[RAPID 1: Rituximab]   -2.05 0.58 -3.26 -2.42 -2.03 -1.66 -1.01     3728     1949 1.00
#> pred[RAPID 1: Tocilizumab] -0.17 0.27 -0.69 -0.33 -0.18 -0.03  0.38     2306     1710 1.00
#> 
#> ---------------------------------------------------------------- Study: RAPID 2 ---- 
#> 
#>                             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[RAPID 2: Placebo]     -3.56 0.55 -4.77 -3.89 -3.51 -3.16 -2.64     5144     2263 1.00
#> pred[RAPID 2: Adalimumab]  -0.27 0.28 -0.75 -0.42 -0.29 -0.14  0.25     1834     1202 1.00
#> pred[RAPID 2: CZP]         -0.65 0.23 -1.11 -0.76 -0.64 -0.53 -0.17     1770     1113 1.00
#> pred[RAPID 2: Etanercept]  -0.46 0.42 -1.30 -0.71 -0.45 -0.21  0.36     3185     2280 1.00
#> pred[RAPID 2: Infliximab]  -0.76 0.26 -1.25 -0.88 -0.76 -0.63 -0.28     1417     1478 1.01
#> pred[RAPID 2: Rituximab]   -2.09 0.60 -3.33 -2.47 -2.08 -1.68 -1.02     3284     1709 1.00
#> pred[RAPID 2: Tocilizumab] -0.21 0.31 -0.84 -0.39 -0.22 -0.05  0.40     1956     1597 1.00
#> 
#> ------------------------------------------------------------------ Study: START ---- 
#> 
#>                           mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[START: Placebo]     -2.32 0.19 -2.69 -2.45 -2.32 -2.19 -1.97     6780     2471    1
#> pred[START: Adalimumab]  -0.22 0.24 -0.60 -0.35 -0.24 -0.12  0.24     2268     1298    1
#> pred[START: CZP]         -0.60 0.23 -1.09 -0.71 -0.59 -0.48 -0.14     1496     1075    1
#> pred[START: Etanercept]  -0.41 0.44 -1.30 -0.67 -0.41 -0.15  0.45     2731     2037    1
#> pred[START: Infliximab]  -0.71 0.25 -1.13 -0.81 -0.71 -0.60 -0.25     1463     1100    1
#> pred[START: Rituximab]   -2.05 0.58 -3.24 -2.41 -2.03 -1.65 -1.00     3826     2017    1
#> pred[START: Tocilizumab] -0.17 0.26 -0.67 -0.31 -0.17 -0.03  0.38     2405     1755    1
#> 
#> ------------------------------------------------------------ Study: Strand 2006 ---- 
#> 
#>                                 mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> pred[Strand 2006: Placebo]     -2.03 0.51 -3.15 -2.34 -2.00 -1.68 -1.11     6766     2450    1
#> pred[Strand 2006: Adalimumab]  -0.21 0.24 -0.61 -0.34 -0.23 -0.10  0.26     2356     1298    1
#> pred[Strand 2006: CZP]         -0.58 0.24 -1.08 -0.71 -0.58 -0.46 -0.09     1439      989    1
#> pred[Strand 2006: Etanercept]  -0.40 0.45 -1.31 -0.66 -0.40 -0.14  0.51     2641     1968    1
#> pred[Strand 2006: Infliximab]  -0.70 0.26 -1.14 -0.81 -0.70 -0.58 -0.20     1489     1067    1
#> pred[Strand 2006: Rituximab]   -2.03 0.58 -3.24 -2.40 -2.01 -1.63 -0.99     3902     2060    1
#> pred[Strand 2006: Tocilizumab] -0.15 0.26 -0.66 -0.30 -0.16 -0.02  0.38     2628     1857    1
#> 
#> --------------------------------------------------------- Study: Weinblatt 1999 ---- 
#> 
#>                                    mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS
#> pred[Weinblatt 1999: Placebo]     -3.89 1.26 -6.99 -4.53 -3.70 -2.99 -1.98     4172     2266
#> pred[Weinblatt 1999: Adalimumab]  -0.28 0.31 -0.88 -0.43 -0.29 -0.14  0.28     1750     1015
#> pred[Weinblatt 1999: CZP]         -0.66 0.27 -1.21 -0.78 -0.65 -0.53 -0.14     1793     1387
#> pred[Weinblatt 1999: Etanercept]  -0.47 0.40 -1.27 -0.71 -0.47 -0.23  0.32     3576     2555
#> pred[Weinblatt 1999: Infliximab]  -0.77 0.29 -1.36 -0.89 -0.76 -0.63 -0.25     1486     1464
#> pred[Weinblatt 1999: Rituximab]   -2.10 0.62 -3.38 -2.48 -2.08 -1.68 -1.00     3060     1655
#> pred[Weinblatt 1999: Tocilizumab] -0.22 0.34 -0.91 -0.40 -0.22 -0.05  0.43     1881     1590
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
#> rank[New 1: Placebo]     6.75 0.44    6   6   7   7     7     3173       NA    1
#> rank[New 1: Adalimumab]  2.06 0.89    1   1   2   3     4     3102     2719    1
#> rank[New 1: CZP]         3.84 0.90    2   3   4   4     5     2708     2365    1
#> rank[New 1: Etanercept]  2.95 1.43    1   2   3   4     5     2647     2359    1
#> rank[New 1: Infliximab]  4.38 0.86    2   4   5   5     5     1749      725    1
#> rank[New 1: Rituximab]   6.21 0.55    6   6   6   6     7     2474       NA    1
#> rank[New 1: Tocilizumab] 1.82 0.94    1   1   2   2     4     2356     2524    1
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
#> d[New 1: Placebo]          0.00      0.00      0.00      0.00      0.00      0.25      0.75
#> d[New 1: Adalimumab]       0.30      0.41      0.24      0.04      0.01      0.00      0.00
#> d[New 1: CZP]              0.02      0.05      0.24      0.46      0.23      0.00      0.00
#> d[New 1: Etanercept]       0.22      0.17      0.26      0.15      0.19      0.01      0.00
#> d[New 1: Infliximab]       0.01      0.03      0.12      0.29      0.55      0.01      0.00
#> d[New 1: Rituximab]        0.00      0.00      0.00      0.01      0.01      0.73      0.25
#> d[New 1: Tocilizumab]      0.46      0.34      0.15      0.05      0.01      0.00      0.00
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
#> d[New 1: Placebo]          0.00      0.00      0.00      0.00      0.00      0.25         1
#> d[New 1: Adalimumab]       0.30      0.71      0.95      0.99      1.00      1.00         1
#> d[New 1: CZP]              0.02      0.07      0.31      0.77      1.00      1.00         1
#> d[New 1: Etanercept]       0.22      0.39      0.65      0.80      0.99      1.00         1
#> d[New 1: Infliximab]       0.01      0.03      0.15      0.44      0.99      1.00         1
#> d[New 1: Rituximab]        0.00      0.00      0.00      0.01      0.02      0.75         1
#> d[New 1: Tocilizumab]      0.46      0.80      0.94      0.99      1.00      1.00         1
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
#> Warning: There were 4 divergent transitions after warmup. See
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
#> beta[.trtclassTreatment:.mu]                 -0.92    0.00 0.11    -1.04    -0.99    -0.96
#> d[Adalimumab]                                 2.14    0.00 0.15     1.85     2.04     2.14
#> d[CZP]                                        1.83    0.00 0.15     1.55     1.73     1.82
#> d[Etanercept]                                 2.13    0.01 0.39     1.44     1.88     2.11
#> d[Infliximab]                                 1.67    0.00 0.10     1.48     1.61     1.67
#> d[Rituximab]                                  0.39    0.01 0.52    -0.67     0.05     0.40
#> d[Tocilizumab]                                2.18    0.00 0.15     1.88     2.07     2.18
#> lp__                                      -1709.07    0.08 3.12 -1715.69 -1711.03 -1708.87
#>                                                75%    97.5% n_eff Rhat
#> beta[disease_duration:.trtclassTreatment]     0.02     0.07  1384    1
#> beta[.trtclassTreatment:.mu]                 -0.88    -0.65   492    1
#> d[Adalimumab]                                 2.24     2.42  1740    1
#> d[CZP]                                        1.92     2.15  1036    1
#> d[Etanercept]                                 2.36     2.90  1549    1
#> d[Infliximab]                                 1.73     1.85  1861    1
#> d[Rituximab]                                  0.75     1.33  3306    1
#> d[Tocilizumab]                                2.28     2.47  2877    1
#> lp__                                      -1706.81 -1703.79  1607    1
#> 
#> Samples were drawn using NUTS(diag_e) at Fri Dec 11 11:09:51 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
```

## References

Dias, S., A. J. Sutton, N. J. Welton, and A. E. Ades. 2011. *NICE DSU
Technical Support Document 3: Heterogeneity: Subgroups, Meta-Regression,
Bias and Bias-Adjustment*. National Institute for Health and Care
Excellence. <https://sheffield.ac.uk/nice-dsu>.
