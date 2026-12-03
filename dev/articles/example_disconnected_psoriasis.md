# Example: Plaque psoriasis ML-NMR with disconnected networks

``` r

library(multinma)
#> For execution on a local, multicore CPU with excess RAM we recommend calling
#> options(mc.cores = parallel::detectCores())
#> 
#> Attaching package: 'multinma'
#> The following objects are masked from 'package:stats':
#> 
#>     dgamma, pgamma, qgamma
library(dplyr)      # dplyr for data manipulation
#> 
#> Attaching package: 'dplyr'
#> The following objects are masked from 'package:stats':
#> 
#>     filter, lag
#> The following objects are masked from 'package:base':
#> 
#>     intersect, setdiff, setequal, union
library(ggplot2)    # ggplot2 for plotting
set.seed(12345)     # for reproducibility
```

``` r

options(mc.cores = parallel::detectCores())
```

This vignette demonstrates the analysis of networks with disconnected or
single-arm studies using the multilevel network meta-regression with
bridging (ML-NMR-B) framework presented by Perren et al.
([2026](#ref-Perren_mlnmrb)). This framework allows networks of any size
to be analysed, from unanchored indirect comparisons of two single-arm
studies to large networks with multiple disconnected components. Fixed
or random baseline bridges may be used to connect the
disconnected/single-arm studies, and multiple bridges can be combined in
a single analysis where there are multiple disconnected components.
Bridging requires the strong assumption of conditional constancy of
absolute effects: that absolute outcomes are exchangeable between the
bridged studies after adjusting for observed prognostic factors and
effect modifiers. In other words, we need to be able to reliably predict
absolute outcomes across the bridge with the fitted model. We suggest
tools which may be used to assess this strong assumption, alongside
clinical expertise, including i) population overlap on observed
covariates; ii) magnitude of residual baseline heterogeneity in a random
baseline bridge model; and iii) predictive performance measures.

We use the plaque psoriasis network of Phillippo et al.
([2022](#ref-Phillippo2022)) (see
[`vignette("example_plaque_psoriasis")`](https://dmphillippo.github.io/multinma/dev/articles/example_plaque_psoriasis.md)),
and deliberately disconnect it by removing arms, so that the results
from each bridging method can be compared with those from the full
connected network.

## Setup

### Preparing the data

We transform the covariates in the IPD and AgD as in
[`vignette("example_plaque_psoriasis")`](https://dmphillippo.github.io/multinma/dev/articles/example_plaque_psoriasis.md),
additionally including age, sex, and baseline PASI score.

``` r

# IPD studies
pso_ipd <- plaque_psoriasis_ipd %>%
  mutate(
    # Variable transformations
    bsa = bsa / 100,
    weight = weight / 10,
    durnpso = durnpso / 10,
    prevsys = as.numeric(prevsys),
    psa = as.numeric(psa),
    male = as.numeric(male),
    age = age / 10,
    pasi_w0 = pasi_w0 / 72,
    # Treatment classes
    trtclass = case_when(trtn == 1 ~ "Placebo",
                         trtn %in% c(2, 3, 5, 6) ~ "IL-17 blocker",
                         trtn == 4 ~ "TNFa blocker",
                         trtn == 7 ~ "IL-12/23 blocker"),
    # Check complete cases for covariates of interest
    is_complete = complete.cases(durnpso, prevsys, bsa, weight, psa)
  ) %>%
  filter(is_complete) %>%
  arrange(studyc, trtn)

# AgD studies
pso_agd <- plaque_psoriasis_agd %>%
  mutate(
    # Variable transformations
    bsa_mean = bsa_mean / 100,
    bsa_sd = bsa_sd / 100,
    weight_mean = weight_mean / 10,
    weight_sd = weight_sd / 10,
    durnpso_mean = durnpso_mean / 10,
    durnpso_sd = durnpso_sd / 10,
    prevsys = prevsys / 100,
    psa = psa / 100,
    male = male / 100,
    age_mean = age_mean / 10,
    age_sd = age_sd / 10,
    pasi_w0_mean = pasi_w0_mean / 72,
    pasi_w0_sd = pasi_w0_sd / 72,
    # Treatment classes
    trtclass = case_when(trtn == 1 ~ "Placebo",
                         trtn %in% c(2, 3, 5, 6) ~ "IL-17 blocker",
                         trtn == 4 ~ "TNFa blocker",
                         trtn == 7 ~ "IL-12/23 blocker")
  ) %>%
  arrange(studyc, trtn)
```

To disconnect the network, we remove the placebo arms of ERASURE,
FEATURE, and JUNCTURE, the secukinumab arms of FIXTURE, and the CLEAR
study.

``` r

pso_agd_disc <- pso_agd %>%
  filter(studyc != "CLEAR",
         !(studyc %in% c("ERASURE", "FEATURE", "JUNCTURE") & trtc == "PBO"),
         !(studyc == "FIXTURE" & trtc %in% c("SEC_150", "SEC_300")))
```

### Creating the network

We set up the disconnected network in the usual way, using the `set_*()`
and
[`combine_network()`](https://dmphillippo.github.io/multinma/dev/reference/combine_network.md)
functions.

``` r

pso_net_disc <- combine_network(
  set_ipd(pso_ipd,
          study = studyc,
          trt = trtc,
          r = multi(r0 = 1, PASI75 = pasi75, PASI90 = pasi90, PASI100 = pasi100,
                    type = "ordered", inclusive = TRUE),
          trt_class = trtclass),
  set_agd_arm(pso_agd_disc,
              study = studyc,
              trt = trtc,
              r = multi(r0 = pasi75_n, PASI75 = pasi75_r, PASI90 = pasi90_r, PASI100 = pasi100_r,
                        type = "ordered", inclusive = TRUE),
              trt_class = trtclass),
  trt_ref = "PBO"
)
pso_net_disc
#> A network with 4 IPD studies, and 4 AgD studies (arm-based).
#> 
#> ------------------------------------------------------------------- IPD studies ---- 
#>  Study     Treatment arms                  
#>  IXORA-S   2: IXE_Q2W | UST                
#>  UNCOVER-1 3: PBO | IXE_Q2W | IXE_Q4W      
#>  UNCOVER-2 4: PBO | IXE_Q2W | IXE_Q4W | ETN
#>  UNCOVER-3 4: PBO | IXE_Q2W | IXE_Q4W | ETN
#> 
#>  Outcome type: ordered (4 categories)
#> ------------------------------------------------------- AgD studies (arm-based) ---- 
#>  Study    Treatment arms      
#>  ERASURE  2: SEC_150 | SEC_300
#>  FEATURE  2: SEC_150 | SEC_300
#>  FIXTURE  2: PBO | ETN        
#>  JUNCTURE 2: SEC_150 | SEC_300
#> 
#>  Outcome type: ordered (4 categories)
#> ------------------------------------------------------------------------------------
#> Total number of treatments: 7, in 4 classes
#> Total number of studies: 8
#> Reference treatment is: PBO
#> Network is disconnected
```

The disconnected network has two sub-networks: secukinumab is only
compared within ERASURE, FEATURE, and JUNCTURE.

``` r

plot(pso_net_disc, weight_nodes = TRUE, weight_edges = TRUE, show_trt_class = TRUE) +
  ggplot2::theme(legend.position = "bottom", legend.box = "vertical")
```

![](figure/pso_disc_net_plot-1.png)

For comparison, we also set up a fully connected network.

``` r

pso_net <- combine_network(
  set_ipd(pso_ipd,
          study = studyc,
          trt = trtc,
          r = multi(r0 = 1, PASI75 = pasi75, PASI90 = pasi90, PASI100 = pasi100,
                    type = "ordered", inclusive = TRUE),
          trt_class = trtclass),
  set_agd_arm(pso_agd,
              study = studyc,
              trt = trtc,
              r = multi(r0 = pasi75_n, PASI75 = pasi75_r, PASI90 = pasi90_r, PASI100 = pasi100_r,
                        type = "ordered", inclusive = TRUE),
              trt_class = trtclass),
  trt_ref = "PBO"
)
```

### Numerical integration for ML-NMR

We add integration points to each network as in
[`vignette("example_plaque_psoriasis")`](https://dmphillippo.github.io/multinma/dev/articles/example_plaque_psoriasis.md).

``` r

pso_net_disc <- add_integration(pso_net_disc,
  durnpso = distr(qgamma, mean = durnpso_mean, sd = durnpso_sd),
  prevsys = distr(qbern, prob = prevsys),
  bsa = distr(qlogitnorm, mean = bsa_mean, sd = bsa_sd),
  weight = distr(qgamma, mean = weight_mean, sd = weight_sd),
  psa = distr(qbern, prob = psa),
  age = distr(qgamma, mean = age_mean, sd = age_sd),
  male = distr(qbern, prob = male),
  pasi_w0 = distr(qlogitnorm, mean = pasi_w0_mean, sd = pasi_w0_sd),
  n_int = 64)
#> Using weighted average correlation matrix computed from IPD studies.

pso_net <- add_integration(pso_net,
  durnpso = distr(qgamma, mean = durnpso_mean, sd = durnpso_sd),
  prevsys = distr(qbern, prob = prevsys),
  bsa = distr(qlogitnorm, mean = bsa_mean, sd = bsa_sd),
  weight = distr(qgamma, mean = weight_mean, sd = weight_sd),
  psa = distr(qbern, prob = psa),
  age = distr(qgamma, mean = age_mean, sd = age_sd),
  male = distr(qbern, prob = male),
  pasi_w0 = distr(qlogitnorm, mean = pasi_w0_mean, sd = pasi_w0_sd),
  n_int = 64)
#> Using weighted average correlation matrix computed from IPD studies.
```

## Assessing population overlap

We compare the covariate distributions of studies in different
sub-networks, in order to select studies for bridging which are most
similar on observed characteristics. This choice should not be made
blindly, or on the sole basis of observed similarity; clinical expertise
regarding both observed and unobserved population differences is
important here too.

The
[`compare_populations()`](https://dmphillippo.github.io/multinma/dev/reference/compare_populations.md)
function calculates the similarity between the covariate joint
distributions for each pair of studies in terms of the overlap effective
sample size (overlap ESS). This is obtained from a propensity score
model with overlap weights. Overlap ESS can be interpreted as the
effective number of individuals in the overlapping region between the
study populations; the overlap ESS% expresses this as a percentage of
the original combined sample size, where higher values indicate more
similar populations.

``` r

pso_overlap <- compare_populations(pso_net_disc,
                                   covariates = c("durnpso", "prevsys", "bsa", "weight", "psa",
                                                  "age", "male", "pasi_w0"),
                                   method = "propensity")
pso_overlap
#> Compared populations using propensity score overlap, based on the following covariates: durnpso, prevsys, bsa, weight, psa, age, male and pasi_w0.
#> 
#> ------------------------ Pairwise comparisons in decreasing order of similarity ---- 
#>                         original_n     ess ess_percent
#>   ERASURE vs. UNCOVER-3       1827 1779.92       97.42
#>  JUNCTURE vs. UNCOVER-2       1339 1302.25       97.26
#>   FEATURE vs. UNCOVER-2       1337 1294.14       96.79
#>  JUNCTURE vs. UNCOVER-3       1459 1411.32       96.73
#>     ERASURE vs. FIXTURE       1135 1095.56       96.52
#>  JUNCTURE vs. UNCOVER-1       1416 1360.72       96.10
#>   FEATURE vs. UNCOVER-1       1414 1350.13       95.48
#>   ERASURE vs. UNCOVER-2       1707 1629.67       95.47
#>   FEATURE vs. UNCOVER-3       1457 1384.35       95.01
#>   ERASURE vs. UNCOVER-1       1784 1688.98       94.67
#>  ... plus 5 more comparisons
#> 
#> ------------------------------------------------ Matrix of pairwise comparisons ---- 
#> Subnetwork 2 vs. 1:
#>           ERASURE FEATURE JUNCTURE
#> FIXTURE     96.52   88.56    85.52
#> IXORA-S     86.38   87.01    73.99
#> UNCOVER-1   94.67   95.48    96.10
#> UNCOVER-2   95.47   96.79    97.26
#> UNCOVER-3   97.42   95.01    96.73
```

The result can be plotted as a heatmap:

``` r

plot(pso_overlap)
```

![](figure/pso_overlap_heatmap-1.png)

UNCOVER-3 and ERASURE are the most similar pair of studies across the
bridge (overlap ESS 97.42%), and JUNCTURE and IXORA-S the least similar
(74.01%).

## Random baseline bridge

First, we consider connecting this network with a random baseline bridge
ML-NMR model. The random baseline bridge model places a random effect on
the (adjusted) study baseline parameters to join the disconnected
studies. An advantage of this approach is that the amount of residual
baseline heterogeneity due to unobserved differences between studies can
be quantified. This is helpful to assess the plausibility of the
conditional constancy of absolute effects assumption, as large amounts
of unexplained variation in absolute outcomes between studies indicate
that this assumption may be violated. Moreover, this additional
uncertainty due to unobserved differences is incorporated into the
parameter estimates, giving a better quantification of uncertainty. We
fit the random baseline bridge model in two stages: first, a baseline
synthesis model with a random effect on baseline is fitted; second, the
random effect on baseline is removed, treating all connected study
baselines as independent, and the predictive distribution for a new
study baseline from the baseline synthesis is used as a predictive prior
distribution for the disconnected study baselines. This two-stage
approach preserves randomisation and avoids introducing bias within the
connected comparisons.

### Stage 1: Baseline synthesis

We fit a baseline synthesis model with
[`baseline_synthesis()`](https://dmphillippo.github.io/multinma/dev/reference/baseline_synthesis.md),
placing a random effect on the study baselines (on placebo) in the
reference sub-network. The `baseline_trt` argument selects the treatment
on which to place the random effect for baseline synthesis. We use a
weakly-informative \textrm{half-N}(0, 2^2) prior for the baseline random
effect sd. A small number of divergent transitions may be observed in
the upper tail of this heterogeneity parameter, due to the small number
of studies with which to estimate it. These may be removed by increasing
`adapt_delta` or by tightening this prior distribution.

``` r

pso_fit_bs <- baseline_synthesis(pso_net_disc,
                                 trt_effects = "fixed",
                                 link = "probit",
                                 baseline_trt = "PBO",
                                 regression = ~(durnpso + prevsys + bsa + weight + psa)*.trt + pasi_w0 + age + male,
                                 class_interactions = "common",
                                 prior_intercept = normal(scale = 10),
                                 prior_intercept_sd = half_normal(scale = 2),
                                 prior_trt = normal(scale = 10),
                                 prior_reg = normal(scale = 10),
                                 prior_aux = flat(),
                                 QR = TRUE,
                                 init_r = 0.2)
#> Warning: There were 2 divergent transitions after warmup. See
#> https://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
#> to find out why this is a problem and how to eliminate them.
#> Warning: Examine the pairs() plot to diagnose sampling problems
```

The results of this model include the mean of the baseline random
effects distribution (`baseline_mean`), the between-study baseline
standard deviation (`baseline_sd`), and the predictive distribution for
the baseline in a new study (`baseline_new`), all on the probit scale.

``` r

pso_fit_bs
#> A baseline synthesis model with a ordered likelihood (probit link).
#> Study baselines correspond to reference treatment: PBO.
#> Regression model: ~....
#> Centred covariates at the following overall mean values:
#>   durnpso   prevsys       bsa    weight       psa   pasi_w0       age      male 
#> 1.8270940 0.6581323 0.2898847 9.0033494 0.2186105 0.2914192 4.5506211 0.6855209 
#> Inference for Stan model: ordered_multinomial.
#> 4 chains, each with iter=2000; warmup=1000; thin=1; 
#> post-warmup draws per chain=1000, total post-warmup draws=4000.
#> 
#>                   mean se_mean   sd     2.5%      25%      50%      75%    97.5% n_eff Rhat
#> baseline_new     -1.63    0.00 0.17    -1.96    -1.72    -1.63    -1.55    -1.31  2827    1
#> baseline_mean    -1.63    0.00 0.09    -1.82    -1.69    -1.63    -1.58    -1.46  1955    1
#> baseline_sd       0.12    0.00 0.08     0.03     0.07     0.09     0.14     0.33  1429    1
#> mu[FIXTURE]      -1.71    0.00 0.08    -1.86    -1.76    -1.70    -1.65    -1.56  3195    1
#> mu[IXORA-S]      -1.63    0.00 0.10    -1.83    -1.70    -1.63    -1.57    -1.44  3332    1
#> mu[UNCOVER-1]    -1.61    0.00 0.07    -1.75    -1.66    -1.61    -1.57    -1.48  2561    1
#> mu[UNCOVER-2]    -1.67    0.00 0.07    -1.81    -1.72    -1.67    -1.62    -1.53  2779    1
#> mu[UNCOVER-3]    -1.54    0.00 0.07    -1.68    -1.59    -1.54    -1.50    -1.40  2375    1
#> lp__          -5798.28    0.13 4.94 -5808.64 -5801.48 -5798.02 -5794.76 -5789.43  1349    1
#> 
#> Samples were drawn using NUTS(diag_e) at Wed Dec  2 12:46:09 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
```

We will take the predictive distribution `baseline_new` forward into
stage two as a predictive prior distribution for the baseline parameters
in the disconnected studies. The predictive distribution has heavier
tails than a normal distribution, since both the mean and variance are
unknown parameters, and is well-approximated by a Student t
distribution:

``` r

baseline_new <- as.matrix(pso_fit_bs, pars = "baseline_new")
t_dist <- MASS::fitdistr(baseline_new, "t", lower = c(-Inf, 0.01, 0.01))

ggplot(baseline_new, aes(x = baseline_new)) +
  geom_histogram(aes(y = after_stat(density)), bins = 60, fill = "grey80") +
  geom_function(inherit.aes = FALSE, n = 201,
                fun = ~dgent(., location = t_dist$est["m"], scale = t_dist$est["s"], df = t_dist$est["df"])) +
  labs(y = "Density") +
  theme_multinma()
```

![](figure/pso_bs_t_fit-1.png)

This approximation is performed automatically by the
[`con()`](https://dmphillippo.github.io/multinma/dev/reference/connect_baseline.md)
function in stage two.

### Stage 2: ML-NMR with predictive prior distributions

We fit an ML-NMR model to the disconnected network, using the
`connect_baseline` argument with `con(type = "random")` to set up the
random baseline bridge. We provide the fitted stage 1 baseline synthesis
to `prior_baseline`, which will automatically calculate the Student t
approximation for the predictive distribution `baseline_new`, using this
as the predictive prior distribution for the baseline parameters of the
disconnected studies specified in `studies`. `prior_baseline` will also
take the usual prior distributions available in the package, if this is
to be provided from a different source. Note that we do not use the QR
decomposition here (`QR = FALSE`), unlike for the fixed bridge and the
full network ML-NMR. The QR decomposition reparameterises the regression
which typically makes sampling more efficient, but the introduction of
the informative predictive prior distributions breaks the nice
properties of the reparameterisation and makes sampling very slow.

First we apply this predictive prior to form a random baseline bridge
with all three disconnected studies:

``` r

pso_fit_random_3 <- nma(pso_net_disc,
                        trt_effects = "fixed",
                        link = "probit",
                        regression = ~(durnpso + prevsys + bsa + weight + psa)*.trt + pasi_w0 + age + male,
                        class_interactions = "common",
                        connect_baseline = con(type = "random",
                                               studies = c("ERASURE", "FEATURE", "JUNCTURE"),
                                               prior_baseline = pso_fit_bs),
                        prior_intercept = normal(scale = 10),
                        prior_trt = normal(scale = 10),
                        prior_reg = normal(scale = 10),
                        prior_aux = flat(),
                        QR = FALSE,
                        init_r = 0.2)
#> Posterior predictive distribution `baseline_new` approximated by a Student t distribution: 
#> location = -1.63303579300089, scale = 0.109236581998056, df = 3.40417956004086.
```

Then we apply the predictive prior to form a random baseline bridge with
ERASURE only, the study with greatest overlap with the reference
sub-network:

``` r

pso_fit_random_1 <- nma(pso_net_disc,
                        trt_effects = "fixed",
                        link = "probit",
                        regression = ~(durnpso + prevsys + bsa + weight + psa)*.trt + pasi_w0 + age + male,
                        class_interactions = "common",
                        connect_baseline = con(type = "random",
                                               studies = "ERASURE",
                                               prior_baseline = pso_fit_bs),
                        prior_intercept = normal(scale = 10),
                        prior_trt = normal(scale = 10),
                        prior_reg = normal(scale = 10),
                        prior_aux = flat(),
                        QR = FALSE,
                        init_r = 0.2)
#> Posterior predictive distribution `baseline_new` approximated by a Student t distribution: 
#> location = -1.63303579300089, scale = 0.109236581998056, df = 3.40417956004086.
```

## Fixed baseline bridge

Alternatively, a fixed baseline bridge ML-NMR model may be used. A fixed
baseline bridge assumes that the adjusted baselines of two studies, one
from each sub-network, are identical, effectively treating these as a
single study. We bridge UNCOVER-3 and ERASURE, the pair with greatest
overlap, using `con(type = "fixed")`.

``` r

pso_fit_fixed <- nma(pso_net_disc,
                     trt_effects = "fixed",
                     link = "probit",
                     regression = ~(durnpso + prevsys + bsa + weight + psa)*.trt + pasi_w0 + age + male,
                     class_interactions = "common",
                     connect_baseline = con(type = "fixed",
                                            studies = c("UNCOVER-3", "ERASURE")),
                     prior_intercept = normal(scale = 10),
                     prior_trt = normal(scale = 10),
                     prior_reg = normal(scale = 10),
                     prior_aux = flat(),
                     QR = TRUE,
                     init_r = 0.2)
```

## Full network ML-NMR

For comparison, we also fit the ML-NMR model to the full connected
network.

``` r

pso_fit_full <- nma(pso_net,
                    trt_effects = "fixed",
                    link = "probit",
                    regression = ~(durnpso + prevsys + bsa + weight + psa)*.trt + pasi_w0 + age + male,
                    class_interactions = "common",
                    prior_intercept = normal(scale = 10),
                    prior_trt = normal(scale = 10),
                    prior_reg = normal(scale = 10),
                    prior_aux = flat(),
                    QR = TRUE,
                    init_r = 0.2)
```

## Comparing the bridging methods

We compare the relative effects against placebo in the FEATURE and
FIXTURE populations from each bridging method with those from the full
network.

``` r

pso_releff <- bind_rows(
  "Full network" = as_tibble(relative_effects(pso_fit_full)),
  "Random (3 studies)" = as_tibble(relative_effects(pso_fit_random_3)),
  "Random (1 study)" = as_tibble(relative_effects(pso_fit_random_1)),
  "Fixed (UNCOVER-3/ERASURE)" = as_tibble(relative_effects(pso_fit_fixed)),
  .id = "Bridge") %>%
  filter(.study %in% c("FEATURE", "FIXTURE")) %>%
  mutate(Bridge = forcats::fct_rev(forcats::fct_inorder(Bridge)))

ggplot(pso_releff, aes(x = mean, xmin = `2.5%`, xmax = `97.5%`, y = Bridge, colour = Bridge)) +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_pointrange(size = 0.3) +
  facet_grid(.trtb ~ .study) +
  labs(x = "Relative effect vs. placebo (probit scale)", y = NULL) +
  theme_multinma() +
  theme(legend.position = "none", strip.text.y = element_text(angle = 0))
```

![](figure/pso_releff_compare-1.png)

The relative effects of etanercept, ixekizumab, and ustekinumab vs
placebo do not require the use of the bridge, and are estimated entirely
within the connected sub-network under the assumption of conditional
constancy of *relative* effects (as in standard connected ML-NMR). These
estimates are therefore unaffected by the bridging (the small shift from
the full network is due to changing amounts of data in the model).
Relative effects of secukinumab vs placebo must however use the bridge,
and make use of the bridging assumption of conditional constancy of
*absolute* effects. The random baseline bridge applied to all three
disconnected studies gives results closest to the full network in this
instance; applying the random baseline bridge to a single study results
in more uncertainty, as less information is being shared. The fixed
baseline bridge gives estimates further from the full network, despite
high observed overlap, suggesting unobserved differences between the
bridged studies violating the conditional constancy of absolute effects
assumption.

We can also compare the predicted probabilities of achieving PASI 75 on
each treatment in the FEATURE and FIXTURE populations, using
[`predict()`](https://rdrr.io/r/stats/predict.html) with
`type = "response"`. See
[`vignette("example_plaque_psoriasis")`](https://dmphillippo.github.io/multinma/dev/articles/example_plaque_psoriasis.md)
for further details of prediction options, including predicting into a
target populations.

``` r

pso_pasi75 <- bind_rows(
  "Full network" = as_tibble(predict(pso_fit_full, type = "response")),
  "Random (3 studies)" = as_tibble(predict(pso_fit_random_3, type = "response")),
  "Random (1 study)" = as_tibble(predict(pso_fit_random_1, type = "response")),
  "Fixed (UNCOVER-3/ERASURE)" = as_tibble(predict(pso_fit_fixed, type = "response")),
  .id = "Bridge") %>%
  filter(.study %in% c("FEATURE", "FIXTURE"), .category == "PASI75") %>%
  mutate(Bridge = forcats::fct_rev(forcats::fct_inorder(Bridge)))

ggplot(pso_pasi75, aes(x = mean, xmin = `2.5%`, xmax = `97.5%`, y = Bridge, colour = Bridge)) +
  geom_pointrange(size = 0.3) +
  facet_grid(.trt ~ .study) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(x = "Probability of achieving PASI 75", y = NULL) +
  theme_multinma() +
  theme(legend.position = "none", strip.text.y = element_text(angle = 0))
```

![](figure/pso_pasi75_compare-1.png)

In FIXTURE, which has a placebo arm, the differences between bridges
follow the relative effects above: only the secukinumab predictions
which must use the bridge differ. In FEATURE the pattern flips: FEATURE
only has secukinumab arms, so the bridge is used to make predictions for
the treatments from the placebo sub-network.

## Assessing assumptions

Bridging assumes that, after adjusting for the observed covariates,
absolute outcomes are exchangeable between the bridged study populations
(conditional constancy of absolute effects). This is a very strong
assumption, and is required by all methods for unanchored indirect
comparisons as well as ML-NMR with bridging.

The ML-NMR bridging framework provides several tools to assist in
judging the feasibility of this assumption, alongside clinical expertise
on observed and unobserved differences between study populations:

1.  Comparing population overlap on observed covariates, using
    [`compare_populations()`](https://dmphillippo.github.io/multinma/dev/reference/compare_populations.md).
2.  Assessing predictive performance. Several cross-validated predictive
    performance measures are implemented in
    [`loo_predictive_metric()`](https://dmphillippo.github.io/multinma/dev/reference/bayes_R2.stan_nma.md),
    as well as
    [`loo_R2()`](https://mc-stan.org/rstantools/reference/bayes_R2.html)
    and
    [`bayes_R2()`](https://mc-stan.org/rstantools/reference/bayes_R2.html).
3.  In a random baseline bridge model, assessing the residual baseline
    heterogeneity `baseline_sd` and posterior predictive distribution
    `baseline_new` for a new study baseline from the first stage
    baseline synthesis. This captures unexplained variation in absolute
    outcomes between studies, and therefore can be used to judge the
    plausibility of the conditional constancy of absolute effects
    assumption. If there is substantial unexplained variation then this
    assumption is unlikely to be reasonable.

Further details are given by Perren et al. ([2026](#ref-Perren_mlnmrb)).

## Single-arm unanchored indirect comparison

Disconnected single-arm studies may be included in the network in
exactly the same manner as disconnected RCTs, and bridged under the same
strong assumption of conditional constancy of absolute effects. As an
illustration, consider a simple unanchored population-adjusted indirect
comparison between the ixekizumab Q2W arm of the UNCOVER-3 study and the
secukinumab 300 mg arm of FIXTURE.

``` r

ixe_ipd <- filter(pso_ipd, trtc == "IXE_Q2W" & studyc == "UNCOVER-3")
sec_agd <- filter(pso_agd, trtc == "SEC_300" & studyc == "FIXTURE")
```

We set up the network and add integration points as usual. Note the use
of the `allow_single_arm = TRUE` option, to suppress the warning that
single-arm studies are present.

``` r

unanc_net <- combine_network(
  set_ipd(ixe_ipd,
          study = studyc, trt = trtc,
          r = pasi75,
          allow_single_arm = TRUE),
  set_agd_arm(sec_agd, study = studyc, trt = trtc,
              r = pasi75_r, n = pasi75_n,
              allow_single_arm = TRUE)
)
#> Single-arm study present in the network: "UNCOVER-3".
#> Single-arm study present in the network: "FIXTURE".

unanc_net <- add_integration(unanc_net,
                             age = distr(qnorm, mean = age_mean, sd = age_sd),
                             durnpso = distr(qgamma, mean = durnpso_mean, sd = durnpso_sd),
                             prevsys = distr(qbern, prob = prevsys),
                             bsa = distr(qlogitnorm, mean = bsa_mean, sd = bsa_sd),
                             weight = distr(qgamma, mean = weight_mean, sd = weight_sd),
                             psa = distr(qbern, prob = psa),
                             pasi_w0 = distr(qlogitnorm, mean = pasi_w0_mean, sd = pasi_w0_sd))
#> Using weighted average correlation matrix computed from IPD studies.

unanc_net
#> A network with 1 IPD study, and 1 AgD study (arm-based).
#> 
#> ------------------------------------------------------------------- IPD studies ---- 
#>  Study     Treatment arms
#>  UNCOVER-3 1: IXE_Q2W    
#> 
#>  Outcome type: binary
#> ------------------------------------------------------- AgD studies (arm-based) ---- 
#>  Study   Treatment arms
#>  FIXTURE 1: SEC_300    
#> 
#>  Outcome type: count
#> ------------------------------------------------------------------------------------
#> Total number of treatments: 2
#> Total number of studies: 2
#> Reference treatment is: IXE_Q2W
#> Network is disconnected
#> Single-arm studies: UNCOVER-3, FIXTURE
#> 
#> --------------------------------------------------------- Numerical integration ---- 
#> Numerical integration points available for 7 covariates: 
#>   age durnpso prevsys bsa weight psa pasi_w0
#> Number of numerical integration points: 64
```

We then form an unanchored population-adjusted indirect comparison using
the fixed baseline bridge ML-NMR model. Note that we cannot estimate any
effect modifier interactions here: doing so requires comparative
evidence from one or more IPD studies, or from multiple AgD studies at a
range of covariate values ([Perren et al. 2026](#ref-Perren_mlnmrb)).

``` r

unanc_fit <- nma(unanc_net,
                 trt_effects = "fixed",
                 link = "probit",
                 regression = ~age + durnpso + prevsys + bsa + weight + psa + pasi_w0,
                 connect_baseline = con("fixed", c("UNCOVER-3", "FIXTURE")),
                 prior_intercept = normal(scale = 10),
                 prior_trt = normal(scale = 10),
                 prior_reg = normal(scale = 10),
                 init_r = 0.5,
                 QR = TRUE)
#> Note: No treatment classes specified in network, any interactions in `regression` formula will be separate (independent) for each treatment.
#> Use set_*() argument `trt_class` and nma() argument `class_interactions` to change this.
#> Note: Setting "IXE_Q2W" as the network reference treatment.

unanc_fit
#> A fixed effects ML-NMR with a bernoulli likelihood (probit link).
#> Connected study baselines with a fixed baseline model.
#> Regression model: ~age + durnpso + prevsys + bsa + weight + psa + pasi_w0.
#> Centred covariates at the following overall mean values:
#>       age   durnpso   prevsys       bsa    weight       psa   pasi_w0 
#> 4.4696040 1.6613459 0.6264807 0.3072954 8.5693681 0.1716098 0.3075373 
#> Inference for Stan model: binomial_1par.
#> 4 chains, each with iter=2000; warmup=1000; thin=1; 
#> post-warmup draws per chain=1000, total post-warmup draws=4000.
#> 
#>                  mean se_mean   sd    2.5%     25%     50%     75%   97.5% n_eff Rhat
#> beta[age]        0.08    0.00 0.08   -0.07    0.02    0.08    0.14    0.24  6630    1
#> beta[durnpso]   -0.06    0.00 0.08   -0.23   -0.12   -0.06   -0.01    0.11  7064    1
#> beta[prevsys]   -0.32    0.00 0.20   -0.73   -0.46   -0.32   -0.19    0.06  6760    1
#> beta[bsa]       -0.35    0.01 0.86   -2.02   -0.94   -0.35    0.24    1.31  6527    1
#> beta[weight]    -0.04    0.00 0.04   -0.12   -0.07   -0.04   -0.01    0.04  6571    1
#> beta[psa]        0.01    0.00 0.22   -0.41   -0.14    0.01    0.16    0.46  6379    1
#> beta[pasi_w0]    1.57    0.02 1.31   -0.93    0.68    1.56    2.43    4.17  5251    1
#> d[SEC_300]      -0.62    0.00 0.13   -0.88   -0.71   -0.62   -0.53   -0.36  4205    1
#> lp__          -299.10    0.05 2.20 -304.47 -300.30 -298.76 -297.53 -295.85  1825    1
#> 
#> Samples were drawn using NUTS(diag_e) at Wed Dec  2 14:34:21 2026.
#> For each parameter, n_eff is a crude measure of effective sample size,
#> and Rhat is the potential scale reduction factor on split chains (at 
#> convergence, Rhat=1).
relative_effects(unanc_fit)
#>             mean   sd  2.5%   25%   50%   75% 97.5% Bulk_ESS Tail_ESS Rhat
#> d[SEC_300] -0.62 0.13 -0.88 -0.71 -0.62 -0.53 -0.36     4262     3142    1
```

In this case, we do not have a large enough number of studies to
estimate a random baseline bridge model. However, we can still use the
other techniques available to attempt to assess the strong assumption of
conditional constancy of absolute effects, including comparing observed
population overlap:

``` r

compare_populations(unanc_net)
#> Comparing on all covariates with integration points: age, durnpso, prevsys, bsa, weight, psa,
#> pasi_w0
#> Compared populations using propensity score overlap, based on the following covariates: age, durnpso, prevsys, bsa, weight, psa and pasi_w0.
#> 
#> ------------------------ Pairwise comparisons in decreasing order of similarity ---- 
#>                        original_n   ess ess_percent
#>  FIXTURE vs. UNCOVER-3        707 657.4       92.98
#> 
#> ------------------------------------------------ Matrix of pairwise comparisons ---- 
#> Subnetwork 2 vs. 1:
#>           FIXTURE
#> UNCOVER-3   92.98
```

and assessing predictive performance:

``` r

library(loo)
loo_predictive_metric(unanc_fit, metric = "mse")  # Brier score
#> $estimate
#> [1] 0.09193524
#> 
#> $se
#> [1] 0.01231428
```

## References

Perren, S. J., H. Pedder, N. J. Welton, and D. M. Phillippo. 2026.
*Bridging Disconnected Networks and Single-Arm Studies with Multilevel
Network Meta-Regression (ML-NMR-B)*. Preprint; arXiv.
<https://doi.org/10.48550/arXiv.2612.04089>.

Phillippo, D. M., S. Dias, A. E. Ades, et al. 2022. “Validating the
Assumptions of Population Adjustment: Application of Multilevel Network
Meta-Regression to a Network of Treatments for Plaque Psoriasis.”
*Medical Decision Making* 43 (1): 53–67.
<https://doi.org/10.1177/0272989X221117162>.
