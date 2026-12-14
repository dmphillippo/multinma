library(multinma)
library(dplyr)

# Expose internal nma.fit()
nma.fit <- multinma:::nma.fit

test_that("nma() wants a nma_data object", {
  m <- "Expecting an `nma_data` object"
  expect_error(nma(network = 1), m)
  expect_error(nma(network = list()), m)
  expect_error(nma(network = NULL), m)
})

smknet <- set_agd_arm(smoking, studyn, trtc, r = r, n = n, trt_ref = "No intervention")

test_that("nma() consistency argument must be one listed", {
  m <- "`consistency` must be"
  expect_error(nma(smknet, consistency = "con"), m)
  expect_error(nma(smknet, consistency = "a"), m)
  expect_error(nma(smknet, consistency = 1), m)
  expect_error(nma(smknet, consistency = NA), m)
  expect_error(nma(smknet, consistency = NULL), m)

  # Not needed - rlang::arg_match always returns a single string
  # expect_error(nma(smknet, consistency = c("consistency", "ume")), m)
})

test_that("nma() trt_effects argument must be one listed", {
  m <- "`trt_effects` must be"
  expect_error(nma(smknet, trt_effects = "fix"), m)
  expect_error(nma(smknet, trt_effects = "a"), m)
  expect_error(nma(smknet, trt_effects = 1), m)
  expect_error(nma(smknet, trt_effects = NA), m)
  expect_error(nma(smknet, trt_effects = NULL), m)

  # Not needed - rlang::arg_match always returns a single string
  # expect_error(nma(smknet, trt_effects = c("fixed", "random")), m)
})

test_that("nma() likelihood must be valid", {
  m <- "`likelihood` should be"
  expect_error(nma(smknet, likelihood = 1), m)
  expect_error(nma(smknet, likelihood = "a"), m)
  expect_error(nma(smknet, likelihood = "norm"), m)
  expect_error(nma(smknet, likelihood = c("normal", "bernoulli")), m)
})

test_that("nma() link must be valid", {
  m <- "`link` should be"
  expect_error(nma(smknet, link = 1), m)
  expect_error(nma(smknet, link = "a"), m)
  expect_error(nma(smknet, link = "lo"), m)
  expect_error(nma(smknet, link = c("log", "identity")), m)
})

test_that("nma() debug argument", {
  expect_error(nma(smknet,
                   prior_intercept = normal(0, 10),
                   prior_trt = normal(0, 10),
                   debug = "a"),
               "must be TRUE or FALSE")

  out <- nma(smknet,
             prior_intercept = normal(0, 10),
             prior_trt = normal(0, 10),
             debug = TRUE)
  expect_true(rlang::is_bare_list(out))
  expect_true(is.matrix(out$X))
})

sa_net <- set_agd_contrast(social_anxiety, studyc, trtc, y = y, se = se, trt_class = classc, trt_ref = "Waitlist")

#Class effect parameter error checks
test_that("nma() class_effect must be valid", {
  m <- "`class_effects` must be"
  expect_error(nma(sa_net, class_effects = c("independent", "common")), m)
  expect_error(nma(sa_net, class_effects = 1), m)
  expect_error(nma(sa_net, class_effects = "random"), m)
})

test_that("nma() class_sd lists must be valid", {
  expect_error(nma(sa_net, class_effect = "exchangeable", class_sd = list(group1 = c("Exposure", "NonExistentClass"))), "Some classes listed in `class_sd` are not present in the network", fixed = TRUE)
  expect_error(nma(sa_net, class_effect = "exchangeable", class_sd = list(group1 = c("Exposure", "NSSA"), group2 = c("NSSA", "SSRI/SNRI"))), "Some classes are listed in more than one shared standard deviation group in `class_sd`")
})

test_that("nma() class_sd must be valid", {
  m_class_sd <- "`class_sd` must be"
  expect_error(nma(sa_net, class_effect = "exchangeable", class_sd = 1), m_class_sd)
  expect_error(nma(sa_net, class_effect = "exchangeable", class_sd = "a"), m_class_sd)
})

test_that("nma() gives an informative error if class_effect are specified without classes in the network", {
  m_no_classes <- "Setting `class_effects` requires treatment classes to be specified"
  expect_error(nma(smknet, class_effect = "common"), m_no_classes)
  expect_error(nma(smknet, class_effect = "exchangeable"), m_no_classes)
})

test_that("class_effects = 'common' updates network$treatments", {
  net_common <- nma(sa_net,
                    class_effects = "common",
                    trt_effects = "random",
                    prior_trt = normal(0, 100),
                    prior_het = half_normal(5),
                    test_grad = TRUE)

  # Check that net_common$network$treatments is updated to classes
  expect_equal(levels(net_common$network$treatments),
               levels(sa_net$classes),
               info = "network$treatments should be replaced by class factor levels")
})

# Make dummy covariate data for smoking network
ns_agd <- max(smoking$studyn)
smkdummy <-
  smoking %>%
  group_by(studyn) %>%
  mutate(x1_mean = rnorm(1), x1_sd = runif(1, 0.5, 2),
         x2 = runif(1),
         x3_mean = rnorm(1), x3_sd = runif(1, 0.5, 2))

ns_ipd <- 2

x1_x2_cor <- 0.4
n_i <- 200
cormat <- matrix(x1_x2_cor, nrow = 3, ncol = 3)
diag(cormat) <- 1

cop <- copula::normalCopula(copula::P2p(cormat), dim = 3, dispstr = "un")
u <- matrix(runif(n_i * 3 * ns_ipd), ncol = 3)
u_cor <- as.data.frame(copula::cCopula(u, cop, inverse = TRUE))

ipddummy <-
  tibble(studyn = rep(ns_agd, n_i * ns_ipd) + rep(1:ns_ipd, each = n_i),
         trtn = sample(1:2, n_i * ns_ipd, TRUE)) %>%
  mutate(x1 = qnorm(u_cor[,1]),
         x2 = qbinom(u_cor[,2], 1, 0.6),
         x3 = qnorm(u_cor[,3], 1, 0.5),
         r = rbinom(n(), 1, 0.2))

smknet_agd <- set_agd_arm(smkdummy, studyn, trtn, r = r, n = n)
smknet_ipd <- set_ipd(ipddummy, studyn, trtn, r = r)
smknet_2 <- combine_network(smknet_agd, smknet_ipd) %>%
  add_integration(x1 = distr(qnorm, x1_mean, x1_sd),
                  x2 = distr(qbinom, 1, x2),
                  x3 = distr(qnorm, x3_mean, x3_sd))

test_that("nma() regression formula is valid", {
  expect_error(nma(smknet_2, regression = y ~ x, center = FALSE), "one-sided formula")
  expect_error(nma(smknet_2, regression = ~ a, center = FALSE,
                   prior_intercept = normal(0, 10),
                   prior_trt = normal(0, 10),
                   prior_reg = normal(0, 5)), 'Regression variable "a" not found')
  expect_error(nma(smknet_2, regression = ~ a*.trt, center = FALSE,
                   prior_intercept = normal(0, 10),
                   prior_trt = normal(0, 10),
                   prior_reg = normal(0, 5)), 'Regression variable "a" not found')
  expect_error(nma(smknet_2, regression = ~ a^2*.trt, center = FALSE,
                   prior_intercept = normal(0, 10),
                   prior_trt = normal(0, 10),
                   prior_reg = normal(0, 5)), 'Regression variable "a" not found')
  expect_error(nma(smknet_2, regression = ~ (a + b)*.trt, center = FALSE,
                   prior_intercept = normal(0, 10),
                   prior_trt = normal(0, 10),
                   prior_reg = normal(0, 5)), 'Regression variables "a" and "b" not found')

  expect_error(nma(smknet_2, regression = y ~ x, center = TRUE), "one-sided formula")
  expect_error(nma(smknet_2, regression = ~ a, center = TRUE,
                   prior_intercept = normal(0, 10),
                   prior_trt = normal(0, 10),
                   prior_reg = normal(0, 5)), 'Regression variable "a" not found')
  expect_error(nma(smknet_2, regression = ~ a*.trt, center = TRUE,
                   prior_intercept = normal(0, 10),
                   prior_trt = normal(0, 10),
                   prior_reg = normal(0, 5)), 'Regression variable "a" not found')
  expect_error(nma(smknet_2, regression = ~ a^2*.trt, center = TRUE,
                   prior_intercept = normal(0, 10),
                   prior_trt = normal(0, 10),
                   prior_reg = normal(0, 5)), 'Regression variable "a" not found')
  expect_error(nma(smknet_2, regression = ~ (a + b)*.trt, center = TRUE,
                   prior_intercept = normal(0, 10),
                   prior_trt = normal(0, 10),
                   prior_reg = normal(0, 5)), 'Regression variables "a" and "b" not found')
})


test_that("aux_regression ignored with warning", {
  surv_net <- set_ipd(ndmm_agd, study, trt, Surv = Surv(eventtime, status))

  expect_warning(f <- nma(smknet, aux_regression = ~.trt,
                     prior_intercept = normal(0, 10),
                     prior_trt = normal(0, 10),
                     prior_aux_reg = normal(0, 5), test_grad = TRUE),
                 "Ignoring `aux_regression`, only supported for survival")

  expect_null(f$aux_regression)

  expect_warning(f <- nma(surv_net, aux_regression = ~.trt,
                          likelihood = "exponential",
                          prior_intercept = normal(0, 10),
                          prior_trt = normal(0, 10), test_grad = TRUE),
                 "Ignoring `aux_regression`, no auxiliary parameters in exponential model")

  expect_null(f$aux_regression)
})

test_that("aux_by ignored with warning", {
  surv_net <- set_ipd(ndmm_agd, study, trt, Surv = Surv(eventtime, status))

  expect_warning(f <- nma(smknet, aux_by = ".trt",
                          prior_intercept = normal(0, 10),
                          prior_trt = normal(0, 10),
                          prior_aux_reg = normal(0, 5), test_grad = TRUE),
                 "Ignoring `aux_by`, only supported for survival")

  expect_null(f$aux_by)

  expect_warning(f <- nma(surv_net, aux_by = ".trt",
                          likelihood = "exponential",
                          prior_intercept = normal(0, 10),
                          prior_trt = normal(0, 10), test_grad = TRUE),
                 "Ignoring `aux_by`, no auxiliary parameters in exponential model")

  expect_null(f$aux_by)
})

make_na <- function(x, n) {
  x[sample.int(length(x), n)] <- NA
  return(x)
}

smknet_agd_missx <- smkdummy %>%
  mutate(x1_mean = make_na(x1_mean, 2), x1 = x1_mean) %>%
  set_agd_arm(studyn, trtn, r = r, n = n)

smknet_ipd_missx <- ipddummy %>%
  mutate(x1 = make_na(x1, 10)) %>%
  set_ipd(studyn, trtn, r = r)

test_that("nma() error if missing values in outcomes or predictors", {
  m <- "missing or infinite values"
  expect_error(nma(smknet_agd_missx, regression = ~x1_mean, center = FALSE,
                   prior_intercept = normal(0, 10),
                   prior_trt = normal(0, 10),
                   prior_reg = normal(0, 5)), m)
  expect_error(nma(smknet_agd_missx, regression = ~x1_mean, center = TRUE,
                   prior_intercept = normal(0, 10),
                   prior_trt = normal(0, 10),
                   prior_reg = normal(0, 5)), m)
  expect_error(nma(smknet_ipd_missx, regression = ~x1, center = FALSE,
                   prior_intercept = normal(0, 10),
                   prior_trt = normal(0, 10),
                   prior_reg = normal(0, 5)), m)
  expect_error(nma(smknet_ipd_missx, regression = ~x1, center = TRUE,
                   prior_intercept = normal(0, 10),
                   prior_trt = normal(0, 10),
                   prior_reg = normal(0, 5)), m)
  expect_error(suppressWarnings(
    # Suppress warning about naive plug-in model
    nma(combine_network(smknet_agd_missx, smknet_ipd_missx),
        regression = ~x1, center = FALSE)), m)
  expect_error(suppressWarnings(
    # Suppress warning about naive plug-in model
    nma(combine_network(smknet_agd_missx, smknet_ipd_missx),
        regression = ~x1, center = TRUE)), m)
})

smknet_3l <- combine_network(
  set_agd_arm(smkdummy %>% mutate(extra = 0.5, tclass = if_else(trtn == 1, 0, 1)),
              studyn, trtn, r = r, n = n, trt_class = tclass),
  set_ipd(ipddummy %>% mutate(extra = TRUE, tclass = if_else(trtn == 1, 0, 1)),
          studyn, trtn, r = r, trt_class = tclass),
  trt_ref = 1) %>%
  add_integration(x1 = distr(qnorm, x1_mean, x1_sd),
                  x2 = distr(qbinom, 1, x2),
                  x3 = distr(qnorm, x3_mean, x3_sd))

smknet_3c <- combine_network(
  set_agd_arm(smkdummy %>% mutate(extra = 0.5, tclass = if_else(trtn == 1, 0, 1)),
              studyn, trtn, r = r, n = n, trt_class = tclass),
  set_ipd(ipddummy %>% mutate(extra = "a", tclass = if_else(trtn == 1, 0, 1)),
          studyn, trtn, r = r, trt_class = tclass),
  trt_ref = 1) %>%
  add_integration(x1 = distr(qnorm, x1_mean, x1_sd),
                  x2 = distr(qbinom, 1, x2),
                  x3 = distr(qnorm, x3_mean, x3_sd))

test_that("nma() silently drops unnecessary columns", {
  expect_error(nma(smknet_3l, regression = ~(x1 + x2 + x3):.trt,
                    prior_intercept = normal(0, 10),
                    prior_trt = normal(0, 10),
                    prior_reg = normal(0, 5),
                    test_grad = TRUE), NA)

  expect_error(nma(smknet_3c, regression = ~(x1 + x2 + x3):.trt,
                    prior_intercept = normal(0, 10),
                    prior_trt = normal(0, 10),
                    prior_reg = normal(0, 5),
                    test_grad = TRUE), NA)
})

test_that("nma.fit() error if only one of x or y provided", {
  x <- matrix(1, nrow = 3, ncol = 3)
  colnames(x) <- c("a", "b", "c")

  y <- tibble(.y = 1:3)

  m <- "both be present or both NULL"
  expect_error(nma.fit(ipd_x = x), m)
  expect_error(nma.fit(ipd_y = y), m)
  expect_error(nma.fit(agd_arm_x = x), m)
  expect_error(nma.fit(agd_arm_y = y), m)
  expect_error(nma.fit(agd_contrast_x = x), "all be present or all NULL")
  expect_error(nma.fit(agd_contrast_y = y), "all be present or all NULL")
  expect_error(nma.fit(agd_contrast_Sigma = list()), "all be present or all NULL")
})

test_that("nma.fit() error if x and y dimension mismatch", {
  x <- matrix(1, nrow = 3, ncol = 3)
  colnames(x) <- c("a", "b", "c")

  y <- tibble(.y = 1:2)

  m <- "Number of rows.+do not match"
  expect_error(nma.fit(ipd_x = x, ipd_y = y), m)
  expect_error(nma.fit(agd_arm_x = x, agd_arm_y = y, n_int = 1), m)
  expect_error(nma.fit(agd_contrast_x = x, agd_contrast_y = y, agd_contrast_Sigma = list(), n_int = 1), m)
})

test_that("nma.fit() error if x column names different", {
  x1 <- x2 <- matrix(1, nrow = 3, ncol = 3)
  colnames(x1) <- c(".study1", ".trt1", "c")
  colnames(x2) <- c(".study1", ".trt1", "D")
  x3 <- x1[, 1:2]

  y <- tibble(.y = 1:3, .se = 1:3)

  Sigma <- list(matrix(1, 3, 3))

  m <- "Non-matching columns"
  expect_error(nma.fit(ipd_x = x1, ipd_y = y,
                       agd_arm_x = x2, agd_arm_y = y,
                       n_int = 1), m)
  expect_error(nma.fit(ipd_x = x1, ipd_y = y,
                       agd_contrast_x = x2, agd_contrast_y = y, agd_contrast_Sigma = Sigma,
                       n_int = 1), m)
  expect_error(nma.fit(agd_arm_x = x1, agd_arm_y = y,
                       agd_contrast_x = x2, agd_contrast_y = y, agd_contrast_Sigma = Sigma,
                       n_int = 1), m)
  expect_error(nma.fit(ipd_x = x1, ipd_y = y,
                       agd_arm_x = x3, agd_arm_y = y,
                       n_int = 1), m)
  expect_error(nma.fit(ipd_x = x1, ipd_y = y,
                       agd_contrast_x = x3, agd_contrast_y = y, agd_contrast_Sigma = Sigma,
                       n_int = 1), m)
  expect_error(nma.fit(agd_arm_x = x2, agd_arm_y = y,
                       agd_contrast_x = x3, agd_contrast_y = y, agd_contrast_Sigma = Sigma,
                       n_int = 1), m)
})

test_that("nma.fit() error if agd_contrast_Sigma is not right dimensions", {
  x1 <- matrix(1, nrow = 3, ncol = 3)
  colnames(x1) <- c(".study1", ".trt1", "x")

  y <- tibble(.y = 1:3, .se = 1:3)

  Sigma1 <- list(matrix(1, 3, 3), matrix(1, 1, 1))
  Sigma2 <- list(matrix(1, 4, 4))

  expect_error(nma.fit(agd_contrast_x = x1, agd_contrast_y = y,
                       agd_contrast_Sigma = Sigma1, likelihood = "normal", link = "identity",
                       prior_intercept = normal(0, 10),
                       prior_trt = normal(0, 10),
                       prior_reg = normal(0, 5),
                       prior_het = normal(0, 1),
                       n_int = 1), "Dimensions of `agd_contrast_Sigma`.+do not match")
  expect_error(nma.fit(agd_contrast_x = x1, agd_contrast_y = y,
                       agd_contrast_Sigma = Sigma2, likelihood = "normal", link = "identity",
                       prior_intercept = normal(0, 10),
                       prior_trt = normal(0, 10),
                       prior_reg = normal(0, 5),
                       prior_het = normal(0, 1),
                       n_int = 1), "Dimensions of `agd_contrast_Sigma`.+do not match")
})


single_study_a <- tibble(study = "A", trt = c("a", "b"), r = 500, n = 1000)
net_ss_a <- set_agd_arm(single_study_a, study, trt, r = r, n = n)

single_study_c <- tibble(study = "A", trt = c("a", "b"), y = c(NA, 0), se = c(NA, sqrt(4/500)))
net_ss_c <- set_agd_contrast(single_study_c, study, trt, y = y, se = se)

single_study_i <- tibble(study = "A", trt = rep(c("a", "b"), each = 100), y = c(rnorm(100, 0, 0.1), rnorm(100, 1, 0.1)))
net_ss_i <- set_ipd(single_study_i, study, trt, y = y)

test_that("nma() doesn't fail with a single study", {
  skip_on_cran()

  fit_ss_a <- nma(net_ss_a, prior_intercept = normal(0, 10), prior_trt = normal(0, 10))
  expect_s3_class(fit_ss_a, "stan_nma")
  d_ss_a <- relative_effects(fit_ss_a)
  expect_equivalent(d_ss_a$summary$mean, 0, tol = 0.01)
  expect_equivalent(d_ss_a$summary$sd, sqrt(4/500), tol = 0.01)

  fit_ss_c <- nma(net_ss_c, prior_intercept = normal(0, 10), prior_trt = normal(0, 10))
  expect_s3_class(fit_ss_c, "stan_nma")
  d_ss_c <- relative_effects(fit_ss_c)
  expect_equivalent(d_ss_c$summary$mean, 0, tol = 0.01)
  expect_equivalent(d_ss_c$summary$sd, sqrt(4/500), tol = 0.01)

  fit_ss_i <- nma(net_ss_i, prior_intercept = normal(0, 10), prior_trt = normal(0, 10), prior_aux = half_normal(2))
  expect_s3_class(fit_ss_i, "stan_nma")
  d_ss_i <- relative_effects(fit_ss_i)
  expect_equivalent(d_ss_i$summary$mean, 1, tol = 0.1)
  expect_equivalent(d_ss_i$summary$sd, sqrt(0.1^2 + 0.1^2)/sqrt(200), tol = 0.01)
})

test_that("nma() gives warnings for default priors", {
  m <- "Prior distributions were left at default values:"

  # Use test_grad = TRUE to avoid running any samples, just check logic works

  expect_warning(nma(smknet, test_grad = TRUE), paste0(m, ".+prior_intercept.+", "prior_trt.+"))
  expect_warning(nma(smknet, prior_intercept = normal(0, 1), test_grad = TRUE), paste0(m, ".+prior_trt.+"))
  expect_warning(nma(smknet, prior_trt = normal(0, 1), test_grad = TRUE), paste0(m, ".+prior_intercept.+"))

  expect_warning(nma(smknet, trt_effects = "random", test_grad = TRUE), paste0(m, ".+prior_intercept.+", "prior_trt.+", "prior_het.+"))
  expect_warning(nma(smknet, trt_effects = "random", prior_intercept = normal(0, 1), test_grad = TRUE), paste0(m, ".+prior_trt.+", "prior_het.+"))
  expect_warning(nma(smknet, trt_effects = "random", prior_trt = normal(0, 1), test_grad = TRUE), paste0(m, ".+prior_intercept.+", "prior_het.+"))
  expect_warning(nma(smknet, trt_effects = "random", prior_het = half_normal(1), test_grad = TRUE), paste0(m, ".+prior_intercept.+", "prior_trt.+"))

  smknet_yi <- set_ipd(smoking, studyn, trtc, y = r)

  expect_warning(nma(smknet_yi, test_grad = TRUE), paste0(m, ".+prior_intercept.+", "prior_trt.+", "prior_aux.+"))
  expect_warning(nma(smknet_yi, prior_intercept = normal(0, 1), test_grad = TRUE), paste0(m, ".+prior_trt.+", "prior_aux.+"))
  expect_warning(nma(smknet_yi, prior_trt = normal(0, 1), test_grad = TRUE), paste0(m, ".+prior_intercept.+", "prior_aux.+"))
  expect_warning(nma(smknet_yi, prior_aux = half_normal(1), test_grad = TRUE), paste0(m, ".+prior_intercept.+", "prior_trt.+"))

  expect_warning(nma(smknet_yi, trt_effects = "random", test_grad = TRUE), paste0(m, ".+prior_intercept.+", "prior_trt.+", "prior_het.+", "prior_aux.+"))
  expect_warning(nma(smknet_yi, trt_effects = "random", prior_intercept = normal(0, 1), test_grad = TRUE), paste0(m, ".+prior_trt.+", "prior_het.+", "prior_aux.+"))
  expect_warning(nma(smknet_yi, trt_effects = "random", prior_trt = normal(0, 1), test_grad = TRUE), paste0(m, ".+prior_intercept.+", "prior_het.+", "prior_aux.+"))
  expect_warning(nma(smknet_yi, trt_effects = "random", prior_het = half_normal(1), test_grad = TRUE), paste0(m, ".+prior_intercept.+", "prior_trt.+", "prior_aux.+"))
  expect_warning(nma(smknet_yi, trt_effects = "random", prior_aux = half_normal(1), test_grad = TRUE), paste0(m, ".+prior_intercept.+", "prior_trt.+", "prior_het.+"))
})

test_that("nma() error with incompatible priors", {
  m <- "Invalid `prior_.+`\\. Suitable distributions are"

  expect_error(nma(smknet, prior_intercept = half_normal(1), prior_trt = normal(0, 1)), m)
  expect_error(nma(smknet, prior_intercept = normal(0, 1), prior_trt = half_normal(1)), m)
})

test_that("nma() prior checks work", {
  expect_error(nma(smknet, prior_intercept = "bad"),
               "`prior_intercept` must be a prior distribution")
  expect_error(nma(smknet, prior_intercept = list(normal(0, 1))),
               "`prior_intercept` must be a prior distribution")

  ndmm_net <- set_ipd(ndmm_ipd, studyf, trtf, Surv = Surv(eventtime, status))

  expect_error(nma(ndmm_net,
                   likelihood = "gengamma",
                   prior_intercept = normal(0, 100),
                   prior_trt = normal(0, 100),
                   prior_aux = letters),
               "`prior_aux` must be a named list of prior distributions")

  expect_error(nma(ndmm_net,
                   likelihood = "gengamma",
                   prior_intercept = normal(0, 100),
                   prior_trt = normal(0, 100),
                   prior_aux = list(a = normal(0, 1))),
               "Missing named elements with priors for sigma and k")

  expect_error(nma(ndmm_net,
                   likelihood = "gengamma",
                   prior_intercept = normal(0, 100),
                   prior_trt = normal(0, 100),
                   prior_aux = list(k = normal(0, 1))),
               "Missing named elements with priors for sigma")
})

test_that("rstan R-hat and ESS warnings are captured correctly", {
  # Need to capture these for numerical integration checks, but fragile since warning text may change
  local_edition(3)

  expect_warning(
  expect_warning(
  expect_warning(
    nma(smknet,
        prior_intercept = normal(0, 100),
        prior_trt = normal(0, 100),
        iter = 100,
        seed = 1234,
        init = 0),
    "The largest R-hat is"),
    "Bulk Effective Sample(s?) Size \\(ESS\\) is too low"),
    "Tail Effective Sample(s?) Size \\(ESS\\) is too low")
})


disc_dat <- tibble(study = c("S1", "S1", "S2", "S2", "S3"),
                   trt   = c("A", "B", "C", "D", "A"),
                   r     = c(50, 60, 55, 65, 1),
                   n     = c(100, 100, 100, 100, 1))
disc_net <- set_agd_arm(disc_dat, study, trt, r = r, n = n, allow_single_arm = TRUE)

test_that("con() argument checks", {
  expect_warning(nma(smknet,
                     connect_baseline = con("random", c(1, 2), normal(0, 1)),
                     prior_intercept = normal(0, 10),
                     prior_trt = normal(0, 10),
                     test_grad = TRUE),
                 "`connect_baseline` supplied with a connected network")

  expect_error(nma(disc_net, connect_baseline = "a"),
               "`connect_baseline` must be a con() specification or list of con() specifications.",
               fixed = TRUE)

  expect_error(nma(disc_net,
                   connect_baseline = con(type = "rando",
                                          studies = c("FIXTURE", "FEATURE"),
                                          prior_baseline = normal(0,10))),
               '`type` must be one of "fixed" or "random"')

  expect_error(nma(disc_net,
                   connect_baseline = con(type = 1,
                                          studies = c("FIXTURE", "FEATURE"),
                                          prior_baseline = normal(0,10))),
               '`type` must be')

  expect_error(nma(disc_net,
                   connect_baseline = list(con(type = "rando",
                                               studies = c("FIXTURE", "FEATURE"),
                                               prior_baseline = normal(0,10)),
                                           con(type = "random",
                                               studies = c("JUNCTURE"),
                                               prior_baseline = normal(0,10)))),
               '`type` must be one of "fixed" or "random"')

  expect_error(nma(disc_net,
                   connect_baseline = list(con(type = "random",
                                               studies = c("FIXTURE", "FEATURE"),
                                               prior_baseline = normal(0,10)),
                                           con(type = 1,
                                               studies = c("JUNCTURE"),
                                               prior_baseline = normal(0,10)))),
               '`type` must be')

  expect_error(nma(disc_net, connect_baseline = list(con(type = "fixed",
                                                        studies = c("FIXTURE", "JUNCTURE")),
                                                    con(type = "fixed",
                                                        studies = "FEATURE"))),
               '`studies` must be a vector of study names of length > 2 for type = "fixed"')

  expect_error(nma(disc_net, connect_baseline = list(con(type = "fixed",
                                                        studies = c("FIXTURE", "JUNCTURE")),
                                                    con(type = "random",
                                                        studies = list(),
                                                        prior_baseline = normal(0,1)))),
               '`studies` must be a vector of study names of length > 1 for type = "random"')

  expect_error(nma(disc_net, connect_baseline = list(con(type = "fixed",
                                                        studies = c("FIXTURE", "JUNCTURE")),
                                                    con(type = "fixed",
                                                        studies = c("FIXTURE", "FEATURE")))),
               "Each study may appear in at most one con\\(\\) specification\\..*Duplicates found: FIXTURE")

  expect_error(nma(disc_net, connect_baseline = con(type = "random",
                                                   studies = c("FIXTUR", "FEATURE"),
                                                   prior_baseline = normal(0,10))),
               "Some studies listed in `connect_baseline` are not present in the network (IPD or AgD arm-based).",
               fixed = TRUE)

  expect_error(nma(disc_net, connect_baseline = con(type = "random",
                                                   studies = c(1, "FEATURE"),
                                                   prior_baseline = normal(0,10))),
               "Some studies listed in `connect_baseline` are not present in the network (IPD or AgD arm-based).",
               fixed = TRUE)

  expect_error(nma(disc_net, connect_baseline = con(type = "random",
                                                    studies = "S2",
                                                    prior_baseline = normal(0,10),
                                                    baseline_trt = "wrong")),
               'Treatment "wrong" listed in `baseline_trt` is not present in the network',
               fixed = TRUE)

  expect_error(nma(disc_net, connect_baseline = con(type = "random",
                                                   studies = c("FIXTURE", "FEATURE"))),
               '`prior_baseline` must be provided when type = "random".')

  expect_error(nma(disc_net, connect_baseline = con(type = "random",
                                                   studies = c("FIXTURE", "FEATURE"),
                                                   prior_baseline = letters)),
               "`prior_baseline` must be a fitted baseline_synthesis() object or an nma_prior distribution.", fixed = TRUE)

  expect_error(nma(disc_net, connect_baseline = con(type = "random",
                                                   studies = c("FIXTURE", "FEATURE"),
                                                   prior_baseline = list(normal(0, 1)))),
               "`prior_baseline` must be a fitted baseline_synthesis() object or an nma_prior distribution.", fixed = TRUE)

  expect_error(nma(disc_net, connect_baseline = con(type = "random",
                                                    studies = c("FIXTURE", "FEATURE"),
                                                    prior_baseline = half_normal(1))),
               "Invalid `prior_baseline`. Suitable distributions are", fixed = TRUE)
})

test_that("con() rejects studies from AgD-contrast data", {
  cs_study <- as.character(sa_net$agd_contrast$.study[1])
  expect_warning(
    expect_error(
      nma(sa_net, connect_baseline = con(type = "random", studies = cs_study, prior_baseline = normal(0, 10))),
      "`connect_baseline` cannot include studies from AgD-contrast data"),
    "`connect_baseline` supplied with a connected network")
})

fixdat <- tibble(study = c("F1", "F1", "F2", "F2"),
                 trt   = c("P", "Q", "P", "Q"),
                 r     = c(20, 25, 22, 28),
                 n     = c(50, 50, 50, 50))
fixnet <- set_agd_arm(fixdat, study, trt, r = r, n = n)

test_that("con() warns if prior_baseline is supplied with type = 'fixed'", {
  expect_warning(
    nma(fixnet,
        connect_baseline = con(type = "fixed", studies = c("F1", "F2"), prior_baseline = normal(0, 10)),
        prior_intercept = normal(0, 100), prior_trt = normal(0, 10),
        test_grad = TRUE),
    'Ignoring `prior_baseline` provided with type = "fixed"'
  )
})

test_that("con() with type = 'fixed' collapses the named studies onto a shared baseline", {
  # fit <- suppressWarnings(nma(fixnet,
  #                             connect_baseline = con(type = "fixed", studies = c("F1", "F2")),
  #                             test_grad = TRUE))
  #
  # expect_s3_class(fit, "stan_nma")
  # expect_equal(levels(fit$network$studies), "F1 & F2")

  # Same data sources
  s1dat <- data.frame(study = "S1", trt = "A", r = 1, n = 1)
  s2dat <- data.frame(study = "S2", trt = "B", r = 1, n = 1)

  fit_a <- nma(
    combine_network(set_agd_arm(s1dat, study, trt, r = r, n = n, allow_single_arm = TRUE),
                    set_agd_arm(s2dat, study, trt, r = r, n = n, allow_single_arm = TRUE)),
    connect_baseline = con("fixed", studies = c("S1", "S2")),
    prior_intercept = normal(0,1), prior_trt = normal(0, 1),
    test_grad = TRUE
  )

  expect_s3_class(fit_a, "stan_nma")
  expect_equal(levels(fit_a$network$studies), "S1 & S2")

  fit_i <- nma(
    combine_network(set_ipd(s1dat, study, trt, r = r, allow_single_arm = TRUE),
                    set_ipd(s2dat, study, trt, r = r, allow_single_arm = TRUE)),
    connect_baseline = con("fixed", studies = c("S1", "S2")),
    prior_intercept = normal(0,1), prior_trt = normal(0, 1),
    test_grad = TRUE
  )

  expect_s3_class(fit_i, "stan_nma")
  expect_equal(levels(fit_i$network$studies), "S1 & S2")


  # Different data sources
  fit_ai <- nma(
    combine_network(set_agd_arm(s1dat, study, trt, r = r, n = n, allow_single_arm = TRUE),
                    set_ipd(s2dat, study, trt, r = r, allow_single_arm = TRUE)),
    connect_baseline = con("fixed", studies = c("S1", "S2")),
    prior_intercept = normal(0,1), prior_trt = normal(0, 1),
    test_grad = TRUE
  )

  expect_s3_class(fit_ai, "stan_nma")
  expect_equal(levels(fit_ai$network$studies), "S1 & S2")


  # Should work with contrast data present (just not used for bridging)
  s3dat <- data.frame(study = "S3", trt = c("A", "C"), y = c(NA, 1), se = c(NA, 0.1))

  fit_aic <- nma(
    combine_network(set_agd_arm(s1dat, study, trt, r = r, n = n, allow_single_arm = TRUE),
                    set_ipd(s2dat, study, trt, r = r, allow_single_arm = TRUE),
                    set_agd_contrast(s3dat, study, trt, y = y, se = se)),
    connect_baseline = con("fixed", studies = c("S1", "S2")),
    prior_intercept = normal(0,1), prior_trt = normal(0, 1),
    test_grad = TRUE
  )

  expect_s3_class(fit_aic, "stan_nma")
  expect_equal(levels(fit_aic$network$studies), c("S1 & S2", "S3"))

  fit_aac <- nma(
    combine_network(set_agd_arm(s1dat, study, trt, r = r, n = n, allow_single_arm = TRUE),
                    set_agd_arm(s2dat, study, trt, r = r, n = n, allow_single_arm = TRUE),
                    set_agd_contrast(s3dat, study, trt, y = y, se = se)),
    connect_baseline = con("fixed", studies = c("S1", "S2")),
    prior_intercept = normal(0,1), prior_trt = normal(0, 1),
    test_grad = TRUE
  )

  expect_s3_class(fit_aac, "stan_nma")
  expect_equal(levels(fit_aac$network$studies), c("S1 & S2", "S3"))
})

test_that("nma() errors on a disconnected network unless baseline_subnet or connect_baseline is given", {
  expect_error(nma(disc_net, prior_intercept = normal(0, 1), prior_trt = normal(0, 1)),
               "Network is disconnected")

  fit_subnet <- nma(disc_net, baseline_subnet = 1L, random_baseline = TRUE,
                    prior_intercept_sd = half_normal(scale = 5),
                    prior_intercept = normal(0, 1), prior_trt = normal(0, 1),
                    test_grad = TRUE)
  expect_s3_class(fit_subnet, "stan_nma")

  fit_connect <- nma(disc_net,
                     connect_baseline = con(type = "random", studies = c("S1", "S2"), prior_baseline = normal(0, 10)),
                     prior_intercept = normal(0, 1), prior_trt = normal(0, 1),
                     test_grad = TRUE)
  expect_s3_class(fit_connect, "stan_nma")
})

test_that("nma() errors if still disconnected after con() applied", {

  # Still disconnected
  expect_error(nma(disc_net, prior_intercept = normal(0, 1), prior_trt = normal(0, 1),
                   connect_baseline = con("fixed", c("S1", "S3"))),
               "Network is still disconnected after applying con() connections",
               fixed = TRUE)

  expect_error(nma(disc_net, prior_intercept = normal(0, 1), prior_trt = normal(0, 1),
                   connect_baseline = con("random", c("S1", "S3"), prior_baseline = normal(0, 1))),
               "Network is still disconnected after applying con() connections",
               fixed = TRUE)

  # Connected
  expect_s3_class(nma(disc_net, prior_intercept = normal(0, 1), prior_trt = normal(0, 1),
                      connect_baseline = con("fixed", c("S1", "S2")),
                      test_grad = TRUE),
                  "stan_nma")

  expect_s3_class(nma(disc_net, prior_intercept = normal(0, 1), prior_trt = normal(0, 1),
                      connect_baseline = con("random", "S2", prior_baseline = normal(0, 1)),
                      test_grad = TRUE),
                  "stan_nma")
})

s1dat <- data.frame(study = "A", trt = "A", y = 0.5, se = 0.1)
s2dat <- data.frame(study = "B", trt = "B", y = 1.5, se = 0.1)
s3dat <- data.frame(study = "C", trt = "C", y = qnorm(seq(0.001, 0.999, length.out = 100), mean = 1, sd = 0.1))

sdC <- sd(s3dat$y)

net_aa <- combine_network(
  set_agd_arm(s1dat, study, trt, y = y, se = se, allow_single_arm = TRUE),
  set_agd_arm(s2dat, study, trt, y = y, se = se, allow_single_arm = TRUE)
)

net_ai <- combine_network(
  set_agd_arm(s1dat, study, trt, y = y, se = se, allow_single_arm = TRUE),
  set_ipd(s3dat, study, trt, y = y, allow_single_arm = TRUE)
)

net_aai <- combine_network(
  set_agd_arm(s1dat, study, trt, y = y, se = se, allow_single_arm = TRUE),
  set_agd_arm(s2dat, study, trt, y = y, se = se, allow_single_arm = TRUE),
  set_ipd(s3dat, study, trt, y = y, allow_single_arm = TRUE)
)

test_that("basic correctness of fixed baseline connections", {
  tol <- 0.05

  fit_aa <- nma(net_aa,
                connect_baseline = con("fixed", studies = c("A", "B")),
                prior_intercept = normal(0, 100),
                prior_trt = normal(0, 10))
  s_aa <- as.data.frame(summary(fit_aa, pars ="d"))

  expect_equal(s_aa$mean, 1, tolerance = tol)
  expect_equal(s_aa$sd, sqrt(0.1^2 + 0.1^2), tolerance = tol)

  fit_ai <- nma(net_ai,
                connect_baseline = con("fixed", studies = c("A", "C")),
                prior_intercept = normal(0, 100),
                prior_trt = normal(0, 10),
                prior_aux = half_normal(1))
  s_ai <- as.data.frame(summary(fit_ai, pars ="d"))

  expect_equal(s_ai$mean, 0.5, tolerance = tol)
  expect_equal(s_ai$sd, sqrt(0.1^2 + sdC^2), tolerance = tol)

  fit_aai <- nma(net_aai,
                connect_baseline = con("fixed", studies = c("A", "B", "C")),
                prior_intercept = normal(0, 100),
                prior_trt = normal(0, 10),
                prior_aux = half_normal(1))
  s_aai <- as.data.frame(summary(fit_aai, pars ="d"))

  expect_equal(s_aai$mean, c(1, 0.5), tolerance = tol)
  expect_equal(s_aai$sd, c(sqrt(0.1^2 + 0.1^2), sqrt(0.1^2 + sdC^2)), tolerance = tol)
})

test_that("basic correctness of random baseline connections", {
  tol <- 0.05

  fit_aa <- nma(net_aa,
                connect_baseline = con("random",
                                       studies = "B",
                                       prior_baseline = normal(-1, 0.2)),
                prior_intercept = normal(0, 100),
                prior_trt = normal(0, 10))
  s_aa <- as.data.frame(summary(fit_aa, pars ="d"))

  expect_equal(s_aa$mean, 2.5, tolerance = tol)
  expect_equal(s_aa$sd, sqrt(0.2^2 + 0.1^2), tolerance = tol)

  fit_ai <- nma(net_ai,
                connect_baseline = con("random",
                                       studies = "C",
                                       prior_baseline = normal(-1, 0.2)),
                prior_intercept = normal(0, 100),
                prior_trt = normal(0, 10),
                prior_aux = half_normal(1))
  s_ai <- as.data.frame(summary(fit_ai, pars ="d"))

  expect_equal(s_ai$mean, 2, tolerance = tol)
  expect_equal(s_ai$sd, sqrt(0.2^2 + sdC^2), tolerance = tol)

  fit_aai <- nma(net_aai,
                 connect_baseline = con("random",
                                        studies = c("B", "C"),
                                        prior_baseline = normal(-1, 0.2)),
                 prior_intercept = normal(0, 100),
                 prior_trt = normal(0, 10),
                 prior_aux = half_normal(1))
  s_aai <- as.data.frame(summary(fit_aai, pars ="d"))

  expect_equal(s_aai$mean, c(2.5, 2), tolerance = tol)
  expect_equal(s_aai$sd, c(sqrt(0.2^2 + 0.1^2), sqrt(0.2^2 + sdC^2)), tolerance = tol)
})

test_that("correctness of baseline_trt argument", {
  tol <- 0.05

  fit_aa <- nma(net_aa,
                connect_baseline = con("random",
                                       studies = "B",
                                       prior_baseline = normal(-1, 0.2),
                                       baseline_trt = "A"),
                prior_intercept = normal(0, 100),
                prior_trt = normal(0, 10))
  s_aa <- as.data.frame(summary(fit_aa, pars ="d"))

  expect_equal(s_aa$mean, 2.5, tolerance = tol)
  expect_equal(s_aa$sd, sqrt(0.2^2 + 0.1^2), tolerance = tol)

  fit_aa2 <- nma(net_aa,
                connect_baseline = con("random",
                                       studies = "A",
                                       prior_baseline = normal(3, 0.2),
                                       baseline_trt = "B"),
                prior_intercept = normal(0, 100),
                prior_trt = normal(0, 10))
  s_aa2 <- as.data.frame(summary(fit_aa2, pars ="d"))

  expect_equal(s_aa2$mean, 2.5, tolerance = tol)
  expect_equal(s_aa2$sd, sqrt(0.2^2 + 0.1^2), tolerance = tol)


  s1dat2 <- data.frame(study = "A", trt = "A", y = 0.5, se = 0.1)
  s2dat2 <- data.frame(study = "B", trt = c("B", "C"), y = c(1, 1.5), se = 0.1)

  net_aa3 <- combine_network(
    set_agd_arm(s1dat2, study, trt, y = y, se = se, allow_single_arm = TRUE),
    set_agd_arm(s2dat2, study, trt, y = y, se = se, allow_single_arm = TRUE),
    trt_ref = "B"
  )

  fit_aa3 <- nma(net_aa3,
                 connect_baseline = con("random",
                                        studies = "A",
                                        prior_baseline = normal(0.5, 0.2),
                                        baseline_trt = "C"),
                 prior_intercept = normal(0, 100),
                 prior_trt = normal(0, 10))

  s_aa3 <- as.data.frame(summary(fit_aa3, pars ="d"))

  expect_equal(s_aa3$mean, c(0.5, 0.5), tolerance = tol)
  expect_equal(s_aa3$sd, c(sqrt(0.2^2 + 0.1^2 + 0.1^2 + 0.1^2), sqrt(0.1^2 + 0.1^2)), tolerance = tol)
})

test_that("mixed connections", {

  tol <- 0.05

  s4dat <- data.frame(study = "D", trt = "D", y = 0.5, se = 0.1)
  s5dat <- data.frame(study = "E", trt = "E", y = 1.5, se = 0.1)

  net <- set_agd_arm(rbind(s1dat, s2dat, s4dat, s5dat),
                     study = study, trt = trt, y = y, se = se,
                     trt_ref = "A", allow_single_arm = TRUE)

  fit <- nma(net, connect_baseline =
               list(con("fixed", studies = c("A", "B")),
                    con("random", studies = "D", prior_baseline = normal(0, 0.2)),
                    con("random", studies = "E", prior_baseline = normal(1, 0.2), baseline_trt = "B")),
             prior_intercept = normal(0, 100),
             prior_trt = normal(0, 10))

  s <- as.data.frame(summary(fit, pars = "d"))

  expect_equal(s$mean, c(1, 0.5, 1.5), tolerance = tol)
  expect_equal(s$sd, c(sqrt(0.1^2 + 0.1^2), sqrt(0.1^2 + 0.2^2), sqrt(0.1^2 + 0.2^2 + 0.1^2)), tolerance = tol)
})

test_that("AgD_Reg - fit AgD-reg netwrok only", {

  set.seed(123)
  n <- 2*1000
  Sigma <- matrix(c(1,0.1,0.1,1),2,2)
  dat <- tibble::tibble(
    X1 = rnorm(n),
    X2 = 0.1 * X1 + sqrt(1 - 0.1^2) * rnorm(n),
    trt = sample(c('A','B'),n, replace = TRUE),
    eta = drop(cbind(1, factor(trt, levels= c('A','B')), X1, X2) %*% c(-.3,0.3,0.3,-0.3)))

  regression <- list(st_1 = ~ .trt + X1 + X2,
                     st_2 = ~ .trt + X2)

  reg_covariates <- data.frame(study=paste0('st_',1:2),
                               X1_mean = rep(0,2),
                               X2_mean = rep(0,2),
                               X1_sd   = rep(1,2),
                               X2_sd   = rep(1,2))

  reg_coef <-
    as.data.frame(tribble(
      ~"trt", ~"X1", ~"X2",
      "A", 0 , 0 ,
      NA , NA, NA,
      "B", NA, NA,
      NA , 1 , NA,
      NA , NA,  1,

      "A", 0 , 0 ,
      NA , NA, NA,
      "B", NA, NA,
      NA , NA,  1
    ))

  reg_coef_ord <-
    as.data.frame(tribble(
      ~"trt",  ~"X1", ~"X2", ~"cut",

      "A", 0 ,  0,    NA,
      NA , NA, NA, '1|2',
      NA , NA, NA, '2|3',
      NA , NA, NA, '3|4',
      "B", NA, NA,    NA,
      NA , 1 , NA,    NA,
      NA , NA,  1,    NA,

      "A", 0 ,  0,    NA,
      NA , NA, NA, '1|2',
      NA , NA, NA, '2|3',
      NA , NA, NA, '3|4',
      "B", NA, NA,    NA,
      # NA ,  1, NA,    NA
      NA , NA, 1,     NA
    ))

  # --- Ordinal (logit) ---

  # cut points
  alpha <- c(-1,0, 1)
  dat <- dat %>%
    dplyr::mutate(

      p_cum1 = plogis(eta - alpha[1]), # P(Y>1)
      p_cum2 = plogis(eta - alpha[2]), # P(Y>2)
      p_cum3 = plogis(eta - alpha[3]), # P(Y>3)

      prob_cat1 = 1      - p_cum1,
      prob_cat2 = p_cum1 - p_cum2,
      prob_cat3 = p_cum2 - p_cum3,
      prob_cat4 = p_cum3)

  prob_matrix <- dat %>% dplyr::select(prob_cat1, prob_cat2, prob_cat3, prob_cat4) %>% cbind()

  dat <-
    dat %>%
    dplyr::mutate(
      y_int = apply(prob_matrix, 1, function(p) which(rmultinom(1, 1, p) == 1)),
      y = factor(y_int, ordered = TRUE),
      r_1 = as.integer(y_int == 1),
      r_2 = as.integer(y_int == 2),
      r_3 = as.integer(y_int == 3),
      r_4 = as.integer(y_int == 4))

  dat %>% with( table(trt,y) )

  # fit_ful <- ordinal::clm(formula = y ~ trt + X1 + X2, link = "logit", data = dat)
  # fit_1 <- ordinal::clm(formula = y ~ trt + X1 + X2, link = "logit", data = dat[   1:1000,])
  # fit_2 <- ordinal::clm(formula = y ~ trt + X2     , link = "logit", data = dat[1001:2000,])

  est_ful <- c(`1|2` = -1.05229458353231, `2|3` = -0.107868131281823, `3|4` = 0.908286181697688,
               trtB = 0.193691597287454, X1 = 0.296143577325516, X2 = -0.385529685840355)
  intercept_loc <- grepl("\\|", names(est_ful))
  est_ful[intercept_loc] <- -1 * est_ful[intercept_loc]

  est_1 <- c(`1|2` = -1.11670073379525, `2|3` = -0.125787174693268, `3|4` = 0.891800458029676,
             trtB = 0.09942300574764, X1 = 0.401945463830184, X2 = -0.320081257721331)
  intercept_loc <- grepl("\\|", names(est_1))
  est_1[intercept_loc] <- -1 * est_1[intercept_loc]

  est_2 <- c(`1|2` = -0.994371817008288, `2|3` = -0.0999601668431268, `3|4` = 0.912356216559257,
             trtB = 0.288071607406101, X2 = -0.419383528361256)
  intercept_loc <- grepl("\\|", names(est_2))
  est_2[intercept_loc] <- -1 * est_2[intercept_loc]

  se_1 <- c(`1|2` = 0.0912341895893125, `2|3` = 0.0832635737285083, `3|4` = 0.0881799065188611,
            trtB = 0.115079358346868, X1 = 0.0602901190396432, X2 = 0.0604832553214363)
  se_2 <- c(`1|2` = 0.0919678176681448, `2|3` = 0.0858295338351933, `3|4` = 0.0908486067164735,
            trtB = 0.114674694503476, X2 = 0.0590491964468008)

  V_1 <- structure(c(0.00832367735001862, 0.00563954679791973, 0.0045957026072658,
                     0.00596830978409845, -0.000310307625039308, 0.000472447066786631,
                     0.00563954679791973, 0.00693282271004274, 0.00549226974959055,
                     0.00601141491590757, 6.11936492834394e-05, 0.000170186038037943,
                     0.0045957026072658, 0.00549226974959055, 0.00777569591367509,
                     0.00616437415820627, 0.000438482977403262, -0.000168971786392973,
                     0.00596830978409845, 0.00601141491590757, 0.00616437415820627,
                     0.0132432587175268, 9.94344176361003e-05, 0.000320372556674244,
                     -0.000310307625039308, 6.11936492834394e-05, 0.000438482977403262,
                     9.94344176361003e-05, 0.00363489845381434, -0.000405763996434309,
                     0.000472447066786631, 0.000170186038037943, -0.000168971786392973,
                     0.000320372556674244, -0.000405763996434309, 0.00365822417427806
  ), dim = c(6L, 6L), dimnames = list(c("1|2", "2|3", "3|4", "trtB",
                                        "X1", "X2"), c("1|2", "2|3", "3|4", "trtB", "X1", "X2")))
  V_2 <- structure(c(0.00845807948664113, 0.00612365262430343, 0.00509879608270073,
                     0.00622114183897505, 0.000537168267543548, 0.00612365262430343,
                     0.0073667088783666, 0.00596860070147842, 0.00644565439460334,
                     0.000229195285961527, 0.00509879608270073, 0.00596860070147842,
                     0.00825346934232448, 0.00677784743589353, -0.000240881955804244,
                     0.00622114183897505, 0.00644565439460334, 0.00677784743589353,
                     0.0131502855594656, 5.41684941806882e-05, 0.000537168267543548,
                     0.000229195285961527, -0.000240881955804244, 5.41684941806882e-05,
                     0.00348680760101288), dim = c(5L, 5L), dimnames = list(c("1|2",
                                                                              "2|3", "3|4", "trtB", "X2"), c("1|2", "2|3", "3|4", "trtB", "X2")))

  reg_data <- reg_coef_ord %>%
    dplyr::mutate(estimate = c(NA,est_1,NA,est_2),
                  se       = c(NA,se_1,NA,se_2),
                  study    = rep(paste0('st_',1:2),c(length(est_1)+1,length(est_2)+1)))

  reg_cov <- list(st_1 = V_1, st_2 = V_2)

  reg_obj <- set_agd_regression(
    data       = reg_data,
    study      = "study",
    trt        = "trt",
    # trt_class  = "trt_class",
    estimate   = "estimate",
    se         = "se",
    cov        = reg_cov,
    covariates = reg_covariates,
    regression = regression,
    trt_ref    = "A",
    ordinal_cut = cut,
    ordinal_cut_lab = c('1|2','2|3','3|4'))

  reg_obj <- add_integration(reg_obj,
                             X1 = distr(qnorm, mean = X1_mean, sd = X1_sd),
                             X2 = distr(qnorm, mean = X2_mean, sd = X2_sd),
                             cor = cov2cor(Sigma),
                             n_int = 64)

  # fit
  fit <- suppressWarnings(nma(reg_obj,
                              regression = ~ .trt + X1 + X2,
                              likelihood = 'ordered',
                              link = 'logit',
                              OVB_adj = 'all',
                              iter = 4000))


  result <- as.data.frame(rstan::summary(fit$stanfit, pars = c("beta[X1]","beta[X2]","d[B]"))$summary[, c("mean",'Rhat')])
  expect_equivalent(result$mean, est_ful[c("X1","X2","trtB")] , tol=0.2)
  expect_equivalent(result$Rhat, rep(1,nrow(result)) , tol=0.1)

  result <- as.data.frame(rstan::summary(fit$stanfit, pars = c("cc[2|3]","cc[3|4]"))$summary[, c("mean",'Rhat')])
  expect_equivalent(result$mean, c(est_ful["1|2"] - est_ful["2|3"],   # c1 = 0; c2 = (b0 - c1) - (b0 - c2)
                                   est_ful["1|2"] - est_ful["3|4"]) , # c1 = 0; c3 = (b0 - c1) - (b0 - c3)
                    tol=0.2)
  expect_equivalent(result$Rhat, rep(1,nrow(result)) , tol=0.1)

  # --- Normal (identity) ---
  dat <- dat %>% dplyr::mutate(y = eta + rnorm( n, 2) )

  fit_ful <- lm( y ~ trt + X1 + X2 , data = dat)
  fit_1 <- lm( y ~ trt + X1 + X2, data = dat[1:1000,])
  fit_2 <- lm( y ~ trt + X2 , data = dat[1001:2000,])

  est_ful <- coef(fit_ful)
  est_1 <- coef(fit_1)
  est_2 <- coef(fit_2)

  se_1 <- summary(fit_1)$coefficients[, "Std. Error"]
  se_2 <- summary(fit_2)$coefficients[, "Std. Error"]

  V_1 <- vcov(fit_1)
  V_2 <- vcov(fit_2)

  reg_data <- reg_coef %>%
    dplyr::mutate(estimate = c(NA,est_1,NA,est_2),
                  se       = c(NA,se_1,NA,se_2),
                  study    = rep(paste0('st_',1:2),c(length(est_1)+1,length(est_2)+1))
    )

  reg_cov <- list(st_1 = V_1, st_2 = V_2)

  reg_obj <- set_agd_regression(
    data       = reg_data,
    study      = "study",
    trt        = "trt",
    estimate   = "estimate",
    se         = "se",
    cov        = reg_cov,
    covariates = reg_covariates,
    regression = regression,
    # trt_class  = "trt_class",
    trt_ref    = "A")

  reg_obj <- add_integration(reg_obj,
                             X1 = distr(qnorm, mean = X1_mean, sd = X1_sd),
                             X2 = distr(qnorm, mean = X2_mean, sd = X2_sd),
                             cor = cov2cor(Sigma),
                             n_int = 64)

  fit <- suppressWarnings(nma(reg_obj,
                              regression = ~ .trt + X1 + X2,
                              likelihood = 'normal',
                              link = 'identity',
                              OVB_adj = 'all',
                              iter = 4000))
  result <- as.data.frame(rstan::summary(fit$stanfit, pars = c("beta[X1]","beta[X2]","d[B]"))$summary[, c("mean",'Rhat')])

  expect_equivalent(result$mean, est_ful[c("X1","X2","trtB")] , tol=0.1)
  expect_equivalent(result$Rhat, rep(1,nrow(result)) , tol=0.1)

  # --- Binary (logit) ---
  dat <- dat %>% dplyr::mutate(y = rbinom(n, 1, plogis(eta)) )
  mean(dat$y)

  fit_ful <- glm( y ~ trt + X1 + X2, family = binomial , data = dat)
  fit_1 <- glm( y ~ trt + X1 + X2, family = binomial, data = dat[1:1000,])
  fit_2 <- glm( y ~ trt + X2, family = binomial, data = dat[1001:2000,])

  est_ful <- coef(fit_ful)
  est_1 <- coef(fit_1)
  est_2 <- coef(fit_2)

  se_1 <- summary(fit_1)$coefficients[, "Std. Error"]
  se_2 <- summary(fit_2)$coefficients[, "Std. Error"]

  V_1 <- vcov(fit_1)
  V_2 <- vcov(fit_2)

  reg_data <- reg_coef %>%
    dplyr::mutate(estimate = c(NA,est_1,NA,est_2),
                  se       = c(NA,se_1,NA,se_2),
                  study    = rep(paste0('st_',1:2),c(length(est_1)+1,length(est_2)+1))
    )

  reg_cov <- list(st_1 = V_1, st_2 = V_2)

  reg_obj <- set_agd_regression(
    data       = reg_data,
    study      = "study",
    trt        = "trt",
    estimate   = "estimate",
    se         = "se",
    cov        = reg_cov,
    covariates = reg_covariates,
    regression = regression,
    # trt_class  = "trt_class",
    trt_ref    = "A")

  reg_obj <- add_integration(reg_obj,
                             X1 = distr(qnorm, mean = X1_mean, sd = X1_sd),
                             X2 = distr(qnorm, mean = X2_mean, sd = X2_sd),
                             cor = cov2cor(Sigma),
                             n_int = 64)

  fit <- suppressWarnings(nma(reg_obj,
                              regression = ~ .trt + X1 + X2,
                              likelihood = 'bernoulli',
                              link = 'logit',
                              OVB_adj = 'all',
                              iter = 4000))
  result <- as.data.frame(rstan::summary(fit$stanfit, pars = c("beta[X1]","beta[X2]","d[B]"))$summary[, c("mean",'Rhat')])

  expect_equivalent(result$mean, est_ful[c("X1","X2","trtB")] , tol=0.1)
  expect_equivalent(result$Rhat, rep(1,nrow(result)) , tol=0.1)

  # --- Binary (probit) ---
  dat <- dat %>% dplyr::mutate(y = rbinom(n, 1, pnorm(eta)) )
  mean(dat$y)

  fit_ful <- glm( y ~ trt + X1 + X2, family = binomial , data = dat)
  fit_1 <- glm( y ~ trt + X1 + X2, family = binomial, data = dat[1:1000,])
  fit_2 <- glm( y ~ trt + X2, family = binomial, data = dat[1001:2000,])

  est_ful <- coef(fit_ful)
  est_1 <- coef(fit_1)
  est_2 <- coef(fit_2)

  se_1 <- summary(fit_1)$coefficients[, "Std. Error"]
  se_2 <- summary(fit_2)$coefficients[, "Std. Error"]

  V_1 <- vcov(fit_1)
  V_2 <- vcov(fit_2)

  reg_data <- reg_coef %>%
    dplyr::mutate(estimate = c(NA,est_1,NA,est_2),
                  se       = c(NA,se_1,NA,se_2),
                  study    = rep(paste0('st_',1:2),c(length(est_1)+1,length(est_2)+1))
    )

  reg_cov <- list(st_1 = V_1, st_2 = V_2)

  reg_obj <- set_agd_regression(
    data       = reg_data,
    study      = "study",
    trt        = "trt",
    estimate   = "estimate",
    se         = "se",
    cov        = reg_cov,
    covariates = reg_covariates,
    regression = regression,
    # trt_class  = "trt_class",
    trt_ref    = "A")

  reg_obj <- add_integration(reg_obj,
                             X1 = distr(qnorm, mean = X1_mean, sd = X1_sd),
                             X2 = distr(qnorm, mean = X2_mean, sd = X2_sd),
                             cor = cov2cor(Sigma),
                             n_int = 64)

  fit <- suppressWarnings(nma(reg_obj,
                              regression = ~ .trt + X1 + X2,
                              likelihood = 'bernoulli',
                              link = 'probit',
                              OVB_adj = 'all',
                              iter = 4000))
  result <- as.data.frame(rstan::summary(fit$stanfit, pars = c("beta[X1]","beta[X2]","d[B]"))$summary[, c("mean",'Rhat')])

  expect_equivalent(result$mean, est_ful[c("X1","X2","trtB")] , tol=0.1)
  expect_equivalent(result$Rhat, rep(1,nrow(result)) , tol=0.1)


  # --- Count (log) ---
  dat <- dat %>% dplyr::mutate(y = rpois(n, exp(eta)) )
  mean(dat$y)

  fit_ful <- glm( y ~ trt + X1 + X2, family = poisson(link = "log") , data = dat)
  fit_1 <- glm( y ~ trt + X1+X2, family = poisson(link = "log"), data = dat[1:1000,])
  fit_2 <- glm( y ~ trt + X2, family = poisson(link = "log"), data = dat[1001:2000,])

  est_ful <- coef(fit_ful)
  est_1 <- coef(fit_1)
  est_2 <- coef(fit_2)

  se_1 <- summary(fit_1)$coefficients[, "Std. Error"]
  se_2 <- summary(fit_2)$coefficients[, "Std. Error"]

  V_1 <- vcov(fit_1)
  V_2 <- vcov(fit_2)

  reg_data <- reg_coef %>%
    dplyr::mutate(estimate = c(NA,est_1,NA,est_2),
                  se       = c(NA,se_1,NA,se_2),
                  study    = rep(paste0('st_',1:2),c(length(est_1)+1,length(est_2)+1))
    )

  reg_cov <- list(st_1 = V_1, st_2 = V_2)

  reg_obj <- set_agd_regression(
    data       = reg_data,
    study      = "study",
    trt        = "trt",
    estimate   = "estimate",
    se         = "se",
    cov        = reg_cov,
    covariates = reg_covariates,
    regression = regression,
    # trt_class  = "trt_class",
    trt_ref    = "A")

  reg_obj <- add_integration(reg_obj,
                             X1 = distr(qnorm, mean = X1_mean, sd = X1_sd),
                             X2 = distr(qnorm, mean = X2_mean, sd = X2_sd),
                             cor = cov2cor(Sigma),
                             n_int = 64)

  fit <- suppressWarnings(nma(reg_obj,
                              regression = ~ .trt + X1 + X2,
                              likelihood = 'poisson',
                              link = 'log',
                              OVB_adj = 'all',
                              iter = 4000))
  result <- as.data.frame(rstan::summary(fit$stanfit, pars = c("beta[X1]","beta[X2]","d[B]"))$summary[, c("mean",'Rhat')])

  expect_equivalent(result$mean, est_ful[c("X1","X2","trtB")] , tol=0.1)
  expect_equivalent(result$Rhat, rep(1,nrow(result)) , tol=0.1)

  # --- AFT (Weibull) ---
  dat <- dat %>% dplyr::mutate(eventtime_raw = rweibull(n, shape = 1, scale= exp(eta)),
                               cen = rexp(n, rate = 0.1),
                               status = as.integer(eventtime_raw < cen),
                               eventtime = pmin(eventtime_raw,cen))
  mean(dat$status)

  fit_ful <- survival::survreg(survival::Surv(eventtime, status) ~ trt + X1 + X2, dist = "weibull", data = dat)
  fit_1 <- survival::survreg(survival::Surv(eventtime, status) ~ trt + X1 + X2, dist = "weibull", data = dat[1:1000,])
  fit_2 <- survival::survreg(survival::Surv(eventtime, status) ~ trt + X2, dist = "weibull", data = dat[1001:2000,])

  est_ful <- coef(fit_ful)
  est_1 <- coef(fit_1)
  est_2 <- coef(fit_2)

  se_1 <- summary(fit_1)$table[names(est_1), "Std. Error"]
  se_2 <- summary(fit_2)$table[names(est_2), "Std. Error"]

  V_1 <- vcov(fit_1)[names(est_1), names(est_1)]
  V_2 <- vcov(fit_2)[names(est_2), names(est_2)]

  reg_data <- reg_coef %>%
    dplyr::mutate(estimate = c(NA,est_1,NA,est_2),
                  se       = c(NA,se_1,NA,se_2),
                  study    = rep(paste0('st_',1:2),c(length(est_1)+1,length(est_2)+1))
    )

  reg_cov <- list(st_1 = as.matrix(Matrix::nearPD(V_1, keepDiag = TRUE)$mat),
                  st_2 = as.matrix(Matrix::nearPD(V_2, keepDiag = TRUE)$mat))

  reg_obj <- set_agd_regression(
    data       = reg_data,
    study      = "study",
    trt        = "trt",
    estimate   = "estimate",
    se         = "se",
    cov        = reg_cov,
    covariates = reg_covariates,
    regression = regression,
    # trt_class  = "trt_class",
    trt_ref    = "A")


  reg_obj <- add_integration(reg_obj,
                             X1 = distr(qnorm, mean = X1_mean, sd = X1_sd),
                             X2 = distr(qnorm, mean = X2_mean, sd = X2_sd),
                             cor = cov2cor(Sigma),
                             n_int = 64)

  fit <- suppressWarnings(nma(reg_obj,
                              regression = ~ .trt + X1 + X2,
                              likelihood = 'weibull-aft',
                              # link = 'log',
                              OVB_adj = 'all',
                              iter = 4000))
  result <- as.data.frame(rstan::summary(fit$stanfit, pars = c("beta[X1]","beta[X2]","d[B]"))$summary[, c("mean",'Rhat')])

  expect_equivalent(result$mean, est_ful[c("X1","X2","trtB")] , tol=0.1)
  expect_equivalent(result$Rhat, rep(1,nrow(result)) , tol=0.1)

  # --- Cox PH ---
  dat <- dat %>% dplyr::mutate(eventtime_raw = rexp(n, rate = exp(eta)),
                               cen = rexp(n, rate = 0.1),
                               status = as.integer(eventtime_raw < cen),
                               eventtime = pmin(eventtime_raw,cen))
  mean(dat$status)
  fit_ful <- survival::coxph(survival::Surv(eventtime, status) ~ trt + X1 + X2, data = dat)
  fit_1 <- survival::coxph(survival::Surv(eventtime, status) ~ trt + X1 + X2, data = dat[1:1000,])
  fit_2 <- survival::coxph(survival::Surv(eventtime, status) ~ trt + X2, data = dat[1001:2000,])

  est_ful <- coef(fit_ful)
  est_1 <- coef(fit_1)
  est_2 <- coef(fit_2)

  se_1 <- summary(fit_1)$coefficients[,"se(coef)"]
  se_2 <- summary(fit_2)$coefficients[,"se(coef)"]

  V_1 <- vcov(fit_1)
  V_2 <- vcov(fit_2)

  reg_data <- reg_coef[-c(2,7),] %>%
    dplyr::mutate(estimate = c(NA,est_1,NA,est_2),
                  se       = c(NA,se_1,NA,se_2),
                  study    = rep(paste0('st_',1:2),c(length(est_1)+1,length(est_2)+1))
    )

  reg_cov <- list(st_1 = V_1, st_2 = V_2)

  reg_obj <- set_agd_regression(
    data       = reg_data,
    study      = "study",
    trt        = "trt",
    estimate   = "estimate",
    se         = "se",
    cov        = reg_cov,
    covariates = reg_covariates,
    regression = regression,
    # trt_class  = "trt_class",
    trt_ref    = "A")

  reg_obj <- add_integration(reg_obj,
                             X1 = distr(qnorm, mean = X1_mean, sd = X1_sd),
                             X2 = distr(qnorm, mean = X2_mean, sd = X2_sd),
                             cor = cov2cor(Sigma),
                             n_int = 64)

  fit <- suppressWarnings(nma(reg_obj,
                              regression = ~ .trt + X1 + X2,
                              likelihood = 'mspline',
                              # link = 'log',
                              OVB_adj = 'all',
                              iter = 4000))
  result <- as.data.frame(rstan::summary(fit$stanfit, pars = c("beta[X1]","beta[X2]","d[B]"))$summary[, c("mean",'Rhat')])

  expect_equivalent(result$mean, est_ful[c("X1","X2","trtB")] , tol=0.1)
  expect_equivalent(result$Rhat, rep(1,nrow(result)) , tol=0.1)

})

test_that("AgD_Reg - fit AgD-reg & IPD network", {

  set.seed(123)
  n <- 3*1000
  Sigma <- matrix(c(1,0.1,0.1,1),2,2)
  dat <- tibble::tibble(
    X1 = rnorm(n),
    X2 = 0.1 * X1 + sqrt(1 - 0.1^2) * rnorm(n),
    trt = sample(c('A','B'),n, replace = TRUE),
    eta = drop(cbind(1, factor(trt, levels= c('A','B')), X1, X2) %*% c(-.3,0.3,0.3,-0.3))
  )

  regression <- list(st_1 = ~ .trt + X1 + X2,
                     st_2 = ~ .trt + X2)

  reg_covariates <- data.frame(study=paste0('st_',1:2),
                               X1_mean = rep(0,2),
                               X2_mean = rep(0,2),
                               X1_sd   = rep(1,2),
                               X2_sd   = rep(1,2))

  reg_coef <-
    as.data.frame(tribble(
      ~"trt", ~"X1", ~"X2",
      "A", 0 , 0 ,
      NA , NA, NA,
      "B", NA, NA,
      NA , 1 , NA,
      NA , NA,  1,

      "A", 0 , 0 ,
      NA , NA, NA,
      "B", NA, NA,
      NA , NA,  1
    ))

  reg_coef_ord <-
    as.data.frame(tribble(
      ~"trt",  ~"X1", ~"X2", ~"cut",

      "A", 0 ,  0,    NA,
      NA , NA, NA, '1|2',
      NA , NA, NA, '2|3',
      NA , NA, NA, '3|4',
      "B", NA, NA,    NA,
      NA , 1 , NA,    NA,
      NA , NA,  1,    NA,

      "A", 0 ,  0,    NA,
      NA , NA, NA, '1|2',
      NA , NA, NA, '2|3',
      NA , NA, NA, '3|4',
      "B", NA, NA,    NA,
      # NA ,  1, NA,    NA
      NA , NA, 1,     NA
    ))

  # --- Ordinal (logit) ---

  # cut points
  alpha <- c(-1,0, 1)
  dat <- dat %>%
    dplyr::mutate(

      p_cum1 = plogis(eta - alpha[1]), # P(Y>1)
      p_cum2 = plogis(eta - alpha[2]), # P(Y>2)
      p_cum3 = plogis(eta - alpha[3]), # P(Y>3)

      prob_cat1 = 1      - p_cum1,
      prob_cat2 = p_cum1 - p_cum2,
      prob_cat3 = p_cum2 - p_cum3,
      prob_cat4 = p_cum3)

  prob_matrix <- dat %>% dplyr::select(prob_cat1, prob_cat2, prob_cat3, prob_cat4) %>% cbind()

  dat <-
    dat %>%
    dplyr::mutate(
      y_int = apply(prob_matrix, 1, function(p) which(rmultinom(1, 1, p) == 1)),
      y = factor(y_int, ordered = TRUE),
      r_1 = as.integer(y_int == 1),
      r_2 = as.integer(y_int == 2),
      r_3 = as.integer(y_int == 3),
      r_4 = as.integer(y_int == 4))

  dat %>% with( table(trt,y) )

  # fit_ful <- ordinal::clm(formula = y ~ trt + X1 + X2, link = "logit", data = dat)
  # fit_1 <- ordinal::clm(formula = y ~ trt + X1 + X2, link = "logit", data = dat[   1:1000,])
  # fit_2 <- ordinal::clm(formula = y ~ trt + X2     , link = "logit", data = dat[1001:2000,])

  est_ful <- c(`1|2` = -0.985259514905525, `2|3` = 0.0355692624491168, `3|4` = 0.968886979844731,
               trtB = 0.393305370418429, X1 = 0.349212045941664, X2 = -0.350388069340188)
  intercept_loc <- grepl("\\|", names(est_ful))
  est_ful[intercept_loc] <- -1 * est_ful[intercept_loc]

  est_1 <- c(`1|2` = -1.01228580182228, `2|3` = -0.0576990018051041, `3|4` = 0.948812602141335,
             trtB = 0.16994576497728, X1 = 0.326063820704047, X2 = -0.338326616401918)
  intercept_loc <- grepl("\\|", names(est_1))
  est_1[intercept_loc] <- -1 * est_1[intercept_loc]

  est_2 <- c(`1|2` = -0.986300360753065, `2|3` = 0.0487208775931115, `3|4` = 0.912342370381758,
             trtB = 0.532718347675045, X2 = -0.344063240884315)
  intercept_loc <- grepl("\\|", names(est_2))
  est_2[intercept_loc] <- -1 * est_2[intercept_loc]

  se_1 <- c(`1|2` = 0.0904757244881004, `2|3` = 0.0844539518188331, `3|4` = 0.0897726841245857,
            trtB = 0.114483271238202, X1 = 0.0592822116386026, X2 = 0.0586918517052642)
  se_2 <- c(`1|2` = 0.093331437629286, `2|3` = 0.0869154740677952, `3|4` = 0.0916613241862725,
            trtB = 0.115531146372113, X2 = 0.0585127698544596)

  V_1 <- structure(c(0.00818585672164666, 0.00578840773702163, 0.00477754512677636,
                     0.00602800050196435, -0.000352677836606146, 0.000394149639216018,
                     0.00578840773702163, 0.00713246997781778, 0.00573676318635053,
                     0.0062295206622698, -6.52776389108926e-05, 0.000101079372216506,
                     0.00477754512677636, 0.00573676318635053, 0.00805913481493265,
                     0.00639771423202647, 0.000297869586128034, -0.000260864275950505,
                     0.00602800050196435, 0.0062295206622698, 0.00639771423202647,
                     0.0131064193933998, 1.89673047549142e-05, 0.000136321096922618,
                     -0.000352677836606146, -6.52776389108926e-05, 0.000297869586128034,
                     1.89673047549142e-05, 0.00351438061676407, -0.000430218793251831,
                     0.000394149639216018, 0.000101079372216506, -0.000260864275950505,
                     0.000136321096922618, -0.000430218793251831, 0.00344473345659272
  ), dim = c(6L, 6L), dimnames = list(c("1|2", "2|3", "3|4", "trtB",
                                        "X1", "X2"), c("1|2", "2|3", "3|4", "trtB", "X1", "X2")))
  V_2 <- structure(c(0.0087107572499493, 0.00602446378322673, 0.00525299845760982,
                     0.00617118869495913, 0.000123547972824468, 0.00602446378322673,
                     0.00755429963242959, 0.00641329009560243, 0.0067051980549384,
                     -0.000210980486857535, 0.00525299845760982, 0.00641329009560243,
                     0.00840179835158094, 0.0071763000181158, -0.000514785444353765,
                     0.00617118869495913, 0.0067051980549384, 0.0071763000181158,
                     0.0133474457820546, -0.000431515439333048, 0.000123547972824468,
                     -0.000210980486857535, -0.000514785444353765, -0.000431515439333048,
                     0.00342374423604095), dim = c(5L, 5L), dimnames = list(c("1|2",
                                                                              "2|3", "3|4", "trtB", "X2"), c("1|2", "2|3", "3|4", "trtB", "X2")))

  reg_data <- reg_coef_ord %>%
    dplyr::mutate(estimate = c(NA,est_1,NA,est_2),
                  se       = c(NA,se_1,NA,se_2),
                  study    = rep(paste0('st_',1:2),c(length(est_1)+1,length(est_2)+1)))

  reg_cov <- list(st_1 = V_1, st_2 = V_2)

  reg_obj <- set_agd_regression(
    data       = reg_data,
    study      = "study",
    trt        = "trt",
    # trt_class  = "trt_class",
    estimate   = "estimate",
    se         = "se",
    cov        = reg_cov,
    covariates = reg_covariates,
    regression = regression,
    trt_ref    = "A",
    ordinal_cut = cut,
    ordinal_cut_lab = c('1|2','2|3','3|4'))

  reg_obj <- add_integration(reg_obj,
                             X1 = distr(qnorm, mean = X1_mean, sd = X1_sd),
                             X2 = distr(qnorm, mean = X2_mean, sd = X2_sd),
                             cor = cov2cor(Sigma),
                             n_int = 64)

  # IPD
  ipd_obj <- set_ipd( dat[2001:3000,] %>% mutate(study='st_ipd'),
                      study = study,
                      trt = trt,
                      r = multi(c1 = r_1,
                                c2 = r_2,
                                c3 = r_3,
                                c4 = r_4,
                                type = "ordered", inclusive = FALSE))

  net_IPD_Reg <- combine_network(reg_obj , ipd_obj, trt_ref = "A")

  # fit
  fit <- suppressWarnings(nma(net_IPD_Reg,
                              regression = ~ .trt + X1 + X2,
                              likelihood = 'ordered',
                              link = 'logit',
                              OVB_adj = 'all',
                              iter = 4000))


  result <- as.data.frame(rstan::summary(fit$stanfit, pars = c("beta[X1]","beta[X2]","d[B]"))$summary[, c("mean",'Rhat')])
  expect_equivalent(result$mean, est_ful[c("X1","X2","trtB")] , tol=0.2)
  expect_equivalent(result$Rhat, rep(1,nrow(result)) , tol=0.1)

  result <- as.data.frame(rstan::summary(fit$stanfit, pars = c("cc[c3]","cc[c4]"))$summary[, c("mean",'Rhat')])
  expect_equivalent(result$mean, c(est_ful["1|2"] - est_ful["2|3"],   # c1 = 0; c2 = (b0 - c1) - (b0 - c2)
                                   est_ful["1|2"] - est_ful["3|4"]) , # c1 = 0; c3 = (b0 - c1) - (b0 - c3)
                    tol=0.2)
  expect_equivalent(result$Rhat, rep(1,nrow(result)) , tol=0.1)

  # --- Normal (identity) ---
  dat <- dat %>% dplyr::mutate(y = eta + rnorm( n, 2) )

  fit_ful <- lm( y ~ trt + X1 + X2 , data = dat)
  fit_1 <- lm( y ~ trt + X1 + X2, data = dat[1:1000,])
  fit_2 <- lm( y ~ trt + X2 , data = dat[1001:2000,])

  est_ful <- coef(fit_ful)
  est_1 <- coef(fit_1)
  est_2 <- coef(fit_2)

  se_1 <- summary(fit_1)$coefficients[, "Std. Error"]
  se_2 <- summary(fit_2)$coefficients[, "Std. Error"]

  V_1 <- vcov(fit_1)
  V_2 <- vcov(fit_2)

  reg_data <- reg_coef %>%
    dplyr::mutate(estimate = c(NA,est_1,NA,est_2),
                  se       = c(NA,se_1,NA,se_2),
                  study    = rep(paste0('st_',1:2),c(length(est_1)+1,length(est_2)+1))
    )

  reg_cov <- list(st_1 = V_1, st_2 = V_2)

  reg_obj <- set_agd_regression(
    data       = reg_data,
    study      = "study",
    trt        = "trt",
    estimate   = "estimate",
    se         = "se",
    cov        = reg_cov,
    covariates = reg_covariates,
    regression = regression,
    # trt_class  = "trt_class",
    trt_ref    = "A")

  reg_obj <- add_integration(reg_obj,
                             X1 = distr(qnorm, mean = X1_mean, sd = X1_sd),
                             X2 = distr(qnorm, mean = X2_mean, sd = X2_sd),
                             cor = cov2cor(Sigma),
                             n_int = 64)

  # IPD
  ipd_obj <- set_ipd( dat[2001:3000,] %>% mutate(study='st_ipd') ,
                      study = study,
                      trt = trt,
                      y = y)
  net_IPD_Reg <- combine_network(reg_obj , ipd_obj, trt_ref = "A")


  fit <- suppressWarnings(nma(net_IPD_Reg,
                              regression = ~ .trt + X1 + X2,
                              likelihood = 'normal',
                              link = 'identity',
                              OVB_adj = 'all',
                              iter = 4000))
  result <- as.data.frame(rstan::summary(fit$stanfit, pars = c("beta[X1]","beta[X2]","d[B]"))$summary[, c("mean",'Rhat')])

  expect_equivalent(result$mean, est_ful[c("X1","X2","trtB")] , tol=0.2)
  expect_equivalent(result$Rhat, rep(1,nrow(result)) , tol=0.1)


  # --- Binary (logit) ---
  dat <- dat %>% dplyr::mutate(y = rbinom(n, 1, plogis(eta)) )
  mean(dat$y)

  fit_ful <- glm( y ~ trt + X1 + X2, family = binomial , data = dat)
  fit_1 <- glm( y ~ trt + X1 + X2, family = binomial, data = dat[1:1000,])
  fit_2 <- glm( y ~ trt + X2, family = binomial, data = dat[1001:2000,])

  est_ful <- coef(fit_ful)
  est_1 <- coef(fit_1)
  est_2 <- coef(fit_2)

  se_1 <- summary(fit_1)$coefficients[, "Std. Error"]
  se_2 <- summary(fit_2)$coefficients[, "Std. Error"]

  V_1 <- vcov(fit_1)
  V_2 <- vcov(fit_2)

  reg_data <- reg_coef %>%
    dplyr::mutate(estimate = c(NA,est_1,NA,est_2),
                  se       = c(NA,se_1,NA,se_2),
                  study    = rep(paste0('st_',1:2),c(length(est_1)+1,length(est_2)+1))
    )

  reg_cov <- list(st_1 = V_1, st_2 = V_2)

  reg_obj <- set_agd_regression(
    data       = reg_data,
    study      = "study",
    trt        = "trt",
    estimate   = "estimate",
    se         = "se",
    cov        = reg_cov,
    covariates = reg_covariates,
    regression = regression,
    # trt_class  = "trt_class",
    trt_ref    = "A")

  reg_obj <- add_integration(reg_obj,
                             X1 = distr(qnorm, mean = X1_mean, sd = X1_sd),
                             X2 = distr(qnorm, mean = X2_mean, sd = X2_sd),
                             cor = cov2cor(Sigma),
                             n_int = 64)

  # IPD
  ipd_obj <- set_ipd( dat[2001:3000,] %>% mutate(study='st_ipd') ,
                      study = study,
                      trt = trt,
                      r = y)
  net_IPD_Reg <- combine_network(reg_obj , ipd_obj, trt_ref = "A")

  fit <- suppressWarnings(nma(net_IPD_Reg,
                              regression = ~ .trt + X1 + X2,
                              likelihood = 'bernoulli',
                              link = 'logit',
                              OVB_adj = 'all',
                              iter = 4000))
  result <- as.data.frame(rstan::summary(fit$stanfit, pars = c("beta[X1]","beta[X2]","d[B]"))$summary[, c("mean",'Rhat')])

  expect_equivalent(result$mean, est_ful[c("X1","X2","trtB")] , tol=0.2)
  expect_equivalent(result$Rhat, rep(1,nrow(result)) , tol=0.1)

  # --- Binary (probit) ---
  dat <- dat %>% dplyr::mutate(y = rbinom(n, 1, pnorm(eta)) )
  mean(dat$y)

  fit_ful <- glm( y ~ trt + X1 + X2, family = binomial , data = dat)
  fit_1 <- glm( y ~ trt + X1 + X2, family = binomial, data = dat[1:1000,])
  fit_2 <- glm( y ~ trt + X2, family = binomial, data = dat[1001:2000,])

  est_ful <- coef(fit_ful)
  est_1 <- coef(fit_1)
  est_2 <- coef(fit_2)

  se_1 <- summary(fit_1)$coefficients[, "Std. Error"]
  se_2 <- summary(fit_2)$coefficients[, "Std. Error"]

  V_1 <- vcov(fit_1)
  V_2 <- vcov(fit_2)

  reg_data <- reg_coef %>%
    dplyr::mutate(estimate = c(NA,est_1,NA,est_2),
                  se       = c(NA,se_1,NA,se_2),
                  study    = rep(paste0('st_',1:2),c(length(est_1)+1,length(est_2)+1))
    )

  reg_cov <- list(st_1 = V_1, st_2 = V_2)

  reg_obj <- set_agd_regression(
    data       = reg_data,
    study      = "study",
    trt        = "trt",
    estimate   = "estimate",
    se         = "se",
    cov        = reg_cov,
    covariates = reg_covariates,
    regression = regression,
    # trt_class  = "trt_class",
    trt_ref    = "A")

  reg_obj <- add_integration(reg_obj,
                             X1 = distr(qnorm, mean = X1_mean, sd = X1_sd),
                             X2 = distr(qnorm, mean = X2_mean, sd = X2_sd),
                             cor = cov2cor(Sigma),
                             n_int = 64)

  # IPD
  ipd_obj <- set_ipd( dat[2001:3000,] %>% mutate(study='st_ipd') ,
                      study = study,
                      trt = trt,
                      r = y)
  net_IPD_Reg <- combine_network(reg_obj , ipd_obj, trt_ref = "A")

  fit <- suppressWarnings(nma(net_IPD_Reg,
                              regression = ~ .trt + X1 + X2,
                              likelihood = 'bernoulli',
                              link = 'probit',
                              OVB_adj = 'all',
                              iter = 4000))
  result <- as.data.frame(rstan::summary(fit$stanfit, pars = c("beta[X1]","beta[X2]","d[B]"))$summary[, c("mean",'Rhat')])

  expect_equivalent(result$mean, est_ful[c("X1","X2","trtB")] , tol=0.2)
  expect_equivalent(result$Rhat, rep(1,nrow(result)) , tol=0.1)



  # --- Count (log) ---
  dat <- dat %>% dplyr::mutate(y = rpois(n, exp(eta)) )
  mean(dat$y)

  fit_ful <- glm( y ~ trt + X1 + X2, family = poisson(link = "log") , data = dat)
  fit_1 <- glm( y ~ trt + X1+X2, family = poisson(link = "log"), data = dat[1:1000,])
  fit_2 <- glm( y ~ trt + X2, family = poisson(link = "log"), data = dat[1001:2000,])

  est_ful <- coef(fit_ful)
  est_1 <- coef(fit_1)
  est_2 <- coef(fit_2)

  se_1 <- summary(fit_1)$coefficients[, "Std. Error"]
  se_2 <- summary(fit_2)$coefficients[, "Std. Error"]

  V_1 <- vcov(fit_1)
  V_2 <- vcov(fit_2)

  regression <- list(st_1 = ~ .trt + X1+X2,
                     st_2 = ~ .trt + X2)

  reg_data <- reg_coef %>%
    dplyr::mutate(estimate = c(NA,est_1,NA,est_2),
                  se       = c(NA,se_1,NA,se_2),
                  study    = rep(paste0('st_',1:2),c(length(est_1)+1,length(est_2)+1))
    )

  reg_cov <- list(st_1 = V_1, st_2 = V_2)

  reg_obj <- set_agd_regression(
    data       = reg_data,
    study      = "study",
    trt        = "trt",
    estimate   = "estimate",
    se         = "se",
    cov        = reg_cov,
    covariates = reg_covariates,
    regression = regression,
    # trt_class  = "trt_class",
    trt_ref    = "A")


  reg_obj <- add_integration(reg_obj,
                             X1 = distr(qnorm, mean = X1_mean, sd = X1_sd),
                             X2 = distr(qnorm, mean = X2_mean, sd = X2_sd),
                             cor = cov2cor(Sigma),
                             n_int = 64)
  # IPD
  ipd_obj <- set_ipd( dat[2001:3000,] %>% mutate(study='st_ipd', E=1) ,
                      study = study,
                      trt = trt,
                      E=E,
                      r = y)
  net_IPD_Reg <- combine_network(reg_obj , ipd_obj, trt_ref = "A")

  fit <- suppressWarnings(nma(net_IPD_Reg,
                              regression = ~ .trt + X1 + X2,
                              likelihood = 'poisson',
                              link = 'log',
                              OVB_adj = 'all',
                              iter = 4000))
  result <- as.data.frame(rstan::summary(fit$stanfit, pars = c("beta[X1]","beta[X2]","d[B]"))$summary[, c("mean",'Rhat')])

  expect_equivalent(result$mean, est_ful[c("X1","X2","trtB")] , tol=0.2)
  expect_equivalent(result$Rhat, rep(1,nrow(result)) , tol=0.1)

  # --- AFT (Weibull) ---
  dat <- dat %>% dplyr::mutate(eventtime_raw = rweibull(n, shape = 1, scale= exp(eta)),
                               cen = rexp(n, rate = 0.1),
                               status = as.integer(eventtime_raw < cen),
                               eventtime = pmin(eventtime_raw,cen))
  mean(dat$status)

  fit_ful <- survival::survreg(survival::Surv(eventtime, status) ~ trt + X1 + X2, dist = "weibull", data = dat)
  fit_1 <- survival::survreg(survival::Surv(eventtime, status) ~ trt + X1 + X2, dist = "weibull", data = dat[1:1000,])
  fit_2 <- survival::survreg(survival::Surv(eventtime, status) ~ trt + X2, dist = "weibull", data = dat[1001:2000,])

  est_ful <- coef(fit_ful)
  est_1 <- coef(fit_1)
  est_2 <- coef(fit_2)

  se_1 <- summary(fit_1)$table[names(est_1), "Std. Error"]
  se_2 <- summary(fit_2)$table[names(est_2), "Std. Error"]

  V_1 <- vcov(fit_1)[names(est_1), names(est_1)]
  V_2 <- vcov(fit_2)[names(est_2), names(est_2)]

  reg_data <- reg_coef %>%
    dplyr::mutate(estimate = c(NA,est_1,NA,est_2),
                  se       = c(NA,se_1,NA,se_2),
                  study    = rep(paste0('st_',1:2),c(length(est_1)+1,length(est_2)+1))
    )

  # reg_cov <- list(st_1 = V_1, st_2 = V_2)
  reg_cov <- list(st_1 = as.matrix(Matrix::nearPD(V_1, keepDiag = TRUE)$mat),
                  st_2 = as.matrix(Matrix::nearPD(V_2, keepDiag = TRUE)$mat))


  reg_obj <- set_agd_regression(
    data       = reg_data,
    study      = "study",
    trt        = "trt",
    estimate   = "estimate",
    se         = "se",
    cov        = reg_cov,
    covariates = reg_covariates,
    regression = regression,
    # trt_class  = "trt_class",
    trt_ref    = "A")


  reg_obj <- add_integration(reg_obj,
                             X1 = distr(qnorm, mean = X1_mean, sd = X1_sd),
                             X2 = distr(qnorm, mean = X2_mean, sd = X2_sd),
                             cor = cov2cor(Sigma),
                             n_int = 64)

  # IPD
  ipd_obj <- set_ipd( dat[2001:3000,] %>% mutate(study='st_ipd') ,
                      study = study,
                      trt = trt,
                      Surv = Surv(eventtime, status))
  net_IPD_Reg <- combine_network(reg_obj , ipd_obj, trt_ref = "A")

  fit <- suppressWarnings(nma(net_IPD_Reg,
                              regression = ~ .trt + X1 + X2,
                              likelihood = 'weibull-aft',
                              OVB_adj = 'all',
                              iter = 4000))
  result <- as.data.frame(rstan::summary(fit$stanfit, pars = c("beta[X1]","beta[X2]","d[B]"))$summary[, c("mean",'Rhat')])

  expect_equivalent(result$mean, est_ful[c("X1","X2","trtB")] , tol=0.2)
  expect_equivalent(result$Rhat, rep(1,nrow(result)) , tol=0.1)

  # --- Cox PH ---
  dat <- dat %>% dplyr::mutate(eventtime_raw = rexp(n, rate = exp(eta)),
                               cen = rexp(n, rate = 0.1),
                               status = as.integer(eventtime_raw < cen),
                               eventtime = pmin(eventtime_raw,cen))
  mean(dat$status)
  fit_ful <- survival::coxph(survival::Surv(eventtime, status) ~ trt + X1 + X2, data = dat)
  fit_1 <- survival::coxph(survival::Surv(eventtime, status) ~ trt + X1 + X2, data = dat[1:1000,])
  fit_2 <- survival::coxph(survival::Surv(eventtime, status) ~ trt + X2, data = dat[1001:2000,])

  est_ful <- coef(fit_ful)
  est_1 <- coef(fit_1)
  est_2 <- coef(fit_2)

  se_1 <- summary(fit_1)$coefficients[,"se(coef)"]
  se_2 <- summary(fit_2)$coefficients[,"se(coef)"]

  V_1 <- vcov(fit_1)
  V_2 <- vcov(fit_2)

  reg_data <- reg_coef[-c(2,7),] %>%
    dplyr::mutate(estimate = c(NA,est_1,NA,est_2),
                  se       = c(NA,se_1,NA,se_2),
                  study    = rep(paste0('st_',1:2),c(length(est_1)+1,length(est_2)+1))
    )

  reg_cov <- list(st_1 = V_1, st_2 = V_2)

  reg_obj <- set_agd_regression(
    data       = reg_data,
    study      = "study",
    trt        = "trt",
    estimate   = "estimate",
    se         = "se",
    cov        = reg_cov,
    covariates = reg_covariates,
    regression = regression,
    # trt_class  = "trt_class",
    trt_ref    = "A")


  reg_obj <- add_integration(reg_obj,
                             X1 = distr(qnorm, mean = X1_mean, sd = X1_sd),
                             X2 = distr(qnorm, mean = X2_mean, sd = X2_sd),
                             cor = cov2cor(Sigma),
                             n_int = 64)
  # IPD
  ipd_obj <- set_ipd( dat[2001:3000,] %>% mutate(study='st_ipd') ,
                      study = study,
                      trt = trt,
                      Surv = Surv(eventtime, status))
  net_IPD_Reg <- combine_network(reg_obj , ipd_obj, trt_ref = "A")

  fit <- suppressWarnings(nma(net_IPD_Reg,
                              regression = ~ .trt + X1 + X2,
                              likelihood = 'exponential',
                              OVB_adj = 'all',
                              iter = 4000))
  result <- as.data.frame(rstan::summary(fit$stanfit, pars = c("beta[X1]","beta[X2]","d[B]"))$summary[, c("mean",'Rhat')])

  expect_equivalent(result$mean, est_ful[c("X1","X2","trtB")] , tol=0.2)
  expect_equivalent(result$Rhat, rep(1,nrow(result)) , tol=0.1)


})

test_that("AgD_Reg - centering, check design matrix", {
  # Use quite complex interaction to make sure design matrix adjustments work correctly
  set.seed(123)
  n <- 3*1000
  Sigma <- matrix(c(1,0.2,0.2,1),2,2)
  dat <- tibble::tibble(
    X1 = rnorm(n,3,1),
    X2 = 5 + 0.2 * (X1-3) + sqrt(1 - 0.2^2) * rnorm(n),
    trt = c(sample(c('P','A'),1000, replace = T),
            sample(c('P','B'),2000, replace = T)),
    trt_fac = factor(trt, levels= c('P','A','B')),
    trt_class = ifelse(trt=='P', 'Placebo','Active')
  ) %>% dplyr::mutate(eta = drop(model.matrix( ~ trt_fac*(X1 * X2), .) %*%
                                   c(-2, 1,1, 1,1,0.5, 0.5,0.5, 0.5,0.5, 0.2,0.2)))

  regression <- list(st_1 = ~ .trt * X1 * X2,
                     st_2 = ~ .trt *(X1 + X2))

  reg_covariates <- data.frame(study=paste0('st_',1:2),
                               X1_mean = rep(3,2),
                               X2_mean = rep(5,2),
                               X1_sd   = rep(1,2),
                               X2_sd   = rep(1,2))

  reg_coef <-
    as.data.frame(tribble(
      ~"trt", ~"trt_class", ~"X1", ~"X2",
      "P","Placebo",0 , 0 ,
      NA ,NA,NA, NA,
      "B","Active",NA, NA,
      NA ,NA,1 , NA,
      NA ,NA,NA,  1,
      "B","Active",1, NA,
      "B","Active",NA, 1,
      NA ,NA, 1,  1,
      "B","Active", 1, 1,

      "P","Placebo",0 , 0 ,
      NA ,NA,NA, NA,
      "B","Active",NA, NA,
      NA ,NA,1 , NA,
      NA ,NA,NA,  1,
      "B","Active",1, NA,
      "B","Active",NA, 1
    ))

  # --- Uncentered result ---
  dat <- dat %>% dplyr::mutate(y = eta + rnorm( n, 0.1) )

  fit_1 <- lm( y ~ trt_fac * X1 * X2, data = dat[1001:2000,])
  fit_2 <- lm( y ~ trt_fac *(X1 + X2), data = dat[2001:3000,])

  est_1 <- coef(fit_1)
  est_2 <- coef(fit_2)

  se_1 <- summary(fit_1)$coefficients[, "Std. Error"]
  se_2 <- summary(fit_2)$coefficients[, "Std. Error"]

  V_1 <- vcov(fit_1)
  V_2 <- vcov(fit_2)

  reg_data <- reg_coef %>%
    dplyr::mutate(estimate = c(NA,est_1,NA,est_2),
                  se       = c(NA,se_1,NA,se_2),
                  study    = rep(paste0('st_',1:2),c(length(est_1)+1,length(est_2)+1)))

  reg_cov <- list(st_1 = V_1, st_2 = V_2)

  reg_obj <- set_agd_regression(
    data       = reg_data,
    study      = "study",
    trt        = "trt",
    estimate   = "estimate",
    se         = "se",
    cov        = reg_cov,
    covariates = reg_covariates,
    regression = regression,
    trt_class  = "trt_class",
    trt_ref    = "P")

  reg_obj <- add_integration(reg_obj,
                             X1 = distr(qnorm, mean = X1_mean, sd = X1_sd),
                             X2 = distr(qnorm, mean = X2_mean, sd = X2_sd),
                             cor = cov2cor(Sigma),
                             n_int = 64)

  ipd_obj <- set_ipd( dat[1:1000,] %>% mutate(study='st_ipd') ,
                      study = study,
                      trt = trt,
                      trt_class  = trt_class,
                      y = y)

  net_IPD_Reg <- combine_network(reg_obj , ipd_obj, trt_ref = "P")

  fit_ipd_reg_cen <-
    suppressWarnings(nma(net_IPD_Reg,regression = ~ .trt * X1 * X2,
                         likelihood = 'normal',link = 'identity',OVB_adj = 'all',
                         class_effects = "independent", class_interactions = "independent",
                         center = TRUE,debug = TRUE))

  # --- Centered result ---
  dat_cen <- dat
  dat_cen$X1 <- dat_cen$X1 - 3
  dat_cen$X2 <- dat_cen$X2 - 5

  fit_cen_1 <- lm( y ~ trt_fac * X1 * X2,  data = dat_cen[1001:2000,])
  fit_cen_2 <- lm( y ~ trt_fac *(X1 + X2), data = dat_cen[2001:3000,])

  est_cen_1 <- coef(fit_cen_1)
  est_cen_2 <- coef(fit_cen_2)

  # --- Compare ---
  expect_lt( max(abs(est_1 - fit_ipd_reg_cen$X[1001:1008,c(1,5,6,7,9,11,12,14)] %*% est_cen_1)), 0.1)
  expect_lt( max(abs(est_2 - fit_ipd_reg_cen$X[1009:1014,c(2,5,6,7,9,11)      ] %*% est_cen_2)), 0.1)

})

test_that("AgD_Reg - centering, check fitted values", {
  set.seed(123)
  n <- 3*1000
  Sigma <- matrix(c(1,0.2,0.2,1),2,2)
  dat <- tibble::tibble(
    X1 = rnorm(n,3,1),
    X2 = 5 + 0.2 * (X1-3) + sqrt(1 - 0.2^2) * rnorm(n),
    trt = c(sample(c('P','A'),1000, replace = T),
            sample(c('P','B'),2000, replace = T)),
    trt_fac = factor(trt, levels= c('P','A','B')),
    trt_class = ifelse(trt=='P', 'Placebo','Active')
  ) %>% dplyr::mutate(eta = drop(model.matrix( ~ trt_fac*(X1 + X2), .) %*%
                                   c(-2, 1,1, 1,1 ,0.5,0.5, 0.5,0.5)))

  regression <- list(st_1 = ~ .trt * (X1 + X2),
                     st_2 = ~ .trt * (X1 + X2))

  reg_covariates <- data.frame(study=paste0('st_',1:2),
                               X1_mean = rep(3,2),
                               X2_mean = rep(5,2),
                               X1_sd   = rep(1,2),
                               X2_sd   = rep(1,2))

  reg_coef <-
    as.data.frame(tribble(
      ~"trt", ~"trt_class", ~"X1", ~"X2",
      "P","Placebo",0 , 0 ,
      NA ,NA,NA, NA,
      "B","Active",NA, NA,
      NA ,NA,1 , NA,
      NA ,NA,NA,  1,
      "B","Active",1, NA,
      "B","Active",NA, 1,

      "P","Placebo",0 , 0 ,
      NA ,NA,NA, NA,
      "B","Active",NA, NA,
      NA ,NA,1 , NA,
      NA ,NA,NA,  1,
      "B","Active",1, NA,
      "B","Active",NA, 1
    ))

  # --- Normal (identity) ---
  dat <- dat %>% dplyr::mutate(y = eta + rnorm( n, 1) )
  fit_1 <- lm( y ~ trt_fac * (X1 + X2), data = dat[1001:2000,])
  fit_2 <- lm( y ~ trt_fac * (X1 + X2), data = dat[2001:3000,])

  est_1 <- coef(fit_1)
  est_2 <- coef(fit_2)

  se_1 <- summary(fit_1)$coefficients[, "Std. Error"]
  se_2 <- summary(fit_2)$coefficients[, "Std. Error"]

  V_1 <- vcov(fit_1)
  V_2 <- vcov(fit_2)
  reg_cov <- list(st_1 = V_1, st_2 = V_2)

  reg_data <- reg_coef %>%
    dplyr::mutate(estimate = c(NA,est_1,NA,est_2),
                  se       = c(NA,se_1,NA,se_2),
                  study    = rep(paste0('st_',1:2),c(length(est_1)+1,length(est_2)+1)))

  reg_obj <- set_agd_regression(
    data       = reg_data,
    study      = "study",
    trt        = "trt",
    estimate   = "estimate",
    se         = "se",
    cov        = reg_cov,
    covariates = reg_covariates,
    regression = regression,
    trt_class  = "trt_class",
    trt_ref    = "P")

  reg_obj <- add_integration(reg_obj,
                             X1 = distr(qnorm, mean = X1_mean, sd = X1_sd),
                             X2 = distr(qnorm, mean = X2_mean, sd = X2_sd),
                             cor = cov2cor(Sigma),
                             n_int = 64)

  ipd_obj <- set_ipd( dat[1:1000,] %>% mutate(study='st_ipd') ,
                      study = study,
                      trt = trt,
                      trt_class  = trt_class,
                      y = y)

  net_IPD_Reg <- combine_network(reg_obj , ipd_obj, trt_ref = "P")
  net_IPD_IPD <- set_ipd( dat %>% mutate(study=rep(paste0('st_',1:3),each=1000)) ,
                          study = study,
                          trt = trt,
                          trt_class  = trt_class,
                          trt_ref = "P",
                          y = y)

  fit_ipd_ipd_uncen <- suppressWarnings(nma(net_IPD_IPD,regression = ~ .trt *(X1 + X2),
                            likelihood = 'normal',link = 'identity',
                            class_effects = "independent", class_interactions = "independent",
                            center = FALSE))

  fit_ipd_reg_uncen <- suppressWarnings(nma(net_IPD_Reg,regression = ~ .trt *(X1 + X2),
                            likelihood = 'normal',link = 'identity',OVB_adj = 'all',
                            class_effects = "independent", class_interactions = "independent",
                            center = FALSE))

  fit_ipd_ipd_cen <- suppressWarnings(nma(net_IPD_IPD,regression = ~ .trt *(X1 + X2),
                          likelihood = 'normal',link = 'identity',
                          class_effects = "independent", class_interactions = "independent",
                          center = TRUE))

  fit_ipd_reg_cen <- suppressWarnings(nma(net_IPD_Reg,regression = ~ .trt *(X1 + X2),
                          likelihood = 'normal',link = 'identity',
                          class_effects = "independent", class_interactions = "independent",
                          center = TRUE))

  result_ipd_ipd_cen   <- as.data.frame(rstan::summary(fit_ipd_ipd_cen$stanfit,   pars = c("d[A]","d[B]"))$summary[, c("mean")])
  result_ipd_reg_cen   <- as.data.frame(rstan::summary(fit_ipd_reg_cen$stanfit,   pars = c("d[A]","d[B]"))$summary[, c("mean")])
  result_ipd_ipd_uncen <- as.data.frame(rstan::summary(fit_ipd_ipd_uncen$stanfit, pars = c("d[A]","d[B]"))$summary[, c("mean")])
  result_ipd_reg_uncen <- as.data.frame(rstan::summary(fit_ipd_reg_uncen$stanfit, pars = c("d[A]","d[B]"))$summary[, c("mean")])

  expect_lt(max(abs(result_ipd_ipd_cen   - result_ipd_reg_cen  )), 0.1)
  expect_lt(max(abs(result_ipd_ipd_uncen - result_ipd_reg_uncen)), 0.1)

})

test_that("AgD_Reg - scaling, check design matrix", {

  set.seed(123)
  n <- 3*1000
  Sigma <- matrix(c(1,0.2,0.2,1),2,2)
  dat <- tibble::tibble(
    X1 = rnorm(n,3,1),
    X2 = 5 + 0.2 * (X1-3) + sqrt(1 - 0.2^2) * rnorm(n),
    trt = c(sample(c('P','A'),1000, replace = T),
            sample(c('P','B'),2000, replace = T)),
    trt_fac = factor(trt, levels= c('P','A','B')),
    trt_class = ifelse(trt=='P', 'Placebo','Active')
  ) %>% dplyr::mutate(eta = drop(model.matrix( ~ trt_fac*(X1 * X2), .) %*%
                                   c(-2, 1,1, 1,1,0.5, 0.5,0.5, 0.5,0.5, 0.2,0.2)))

  regression <- list(st_1 = ~ .trt * X1 * X2,
                     st_2 = ~ .trt *(X1 + X2))


  reg_coef <-
    as.data.frame(tribble(
      ~"trt", ~"trt_class", ~"X1", ~"X2",
      "P","Placebo",0 , 0 ,
      NA ,NA,NA, NA,
      "B","Active",NA, NA,
      NA ,NA,0.5 , NA,
      NA ,NA,NA,  1,
      "B","Active",0.5, NA,
      "B","Active",NA, 1,
      NA ,NA, 0.5,  1,
      "B","Active", 0.5, 1,

      "P","Placebo",0 , 0 ,
      NA ,NA,NA, NA,
      "B","Active",NA, NA,
      NA ,NA,1 , NA,
      NA ,NA,NA,  3,
      "B","Active",1, NA,
      "B","Active",NA, 3
    ))

  # --- Common scale ---
  dat <- dat %>% dplyr::mutate(y = eta + rnorm( n, 0.1) )

  fit_1 <- lm( y ~ trt_fac * X1 * X2, data = dat[1001:2000,])
  fit_2 <- lm( y ~ trt_fac *(X1 + X2), data = dat[2001:3000,])

  est_1 <- coef(fit_1)
  est_2 <- coef(fit_2)

  # --- Define new scale ---
  dat_scl <- dat
  dat_scl$X1[1001:2000] <- dat_scl$X1[1001:2000] / .5
  dat_scl$X2[2001:3000] <- dat_scl$X2[2001:3000] / 3

  reg_covariates_scl <- data.frame(study=paste0('st_',1:2),
                                   X1_mean = c( mean(dat_scl$X1[1001:2000]), mean(dat_scl$X1[2001:3000]) ),
                                   X2_mean = c( mean(dat_scl$X2[1001:2000]), mean(dat_scl$X2[2001:3000]) ),
                                   X1_sd   = c(   sd(dat_scl$X1[1001:2000]),   sd(dat_scl$X1[2001:3000]) ),
                                   X2_sd   = c(   sd(dat_scl$X2[1001:2000]),   sd(dat_scl$X2[2001:3000]) ))

  fit_scl_1 <- lm( y ~ trt_fac * X1 * X2,  data = dat_scl[1001:2000,])
  fit_scl_2 <- lm( y ~ trt_fac *(X1 + X2), data = dat_scl[2001:3000,])

  est_scl_1 <- coef(fit_scl_1)
  est_scl_2 <- coef(fit_scl_2)

  se_scl_1 <- summary(fit_scl_1)$coefficients[, "Std. Error"]
  se_scl_2 <- summary(fit_scl_2)$coefficients[, "Std. Error"]

  V_1 <- vcov(fit_scl_1)
  V_2 <- vcov(fit_scl_2)
  reg_cov <- list(st_1 = V_1, st_2 = V_2)

  reg_data <- reg_coef %>%
    dplyr::mutate(estimate = c(NA,est_scl_1,NA,est_scl_2),
                  se       = c(NA,se_scl_1,NA,se_scl_2),
                  study    = rep(paste0('st_',1:2),c(length(est_scl_1)+1,length(est_scl_2)+1)))

  reg_obj <- set_agd_regression(
    data       = reg_data,
    study      = "study",
    trt        = "trt",
    estimate   = "estimate",
    se         = "se",
    cov        = reg_cov,
    covariates = reg_covariates_scl,
    regression = regression,
    trt_class  = "trt_class",
    trt_ref    = "P")

  reg_obj <- add_integration(reg_obj,
                             X1 = distr(qnorm, mean = X1_mean, sd = X1_sd),
                             X2 = distr(qnorm, mean = X2_mean, sd = X2_sd),
                             cor = cor(dat_scl[,c("X1","X2")]),
                             n_int = 64)

  ipd_obj <- set_ipd( dat[1:1000,] %>% mutate(study='st_ipd') ,
                      study = study,
                      trt = trt,
                      trt_class  = trt_class,
                      y = y)

  net_IPD_Reg <- combine_network(reg_obj , ipd_obj, trt_ref = "P")

  fit_ipd_reg_scl <-
    suppressWarnings(nma(net_IPD_Reg,regression = ~ .trt * X1 * X2,
                         likelihood = 'normal',link = 'identity',OVB_adj = 'all',
                         class_effects = "independent", class_interactions = "independent",
                         center = FALSE,debug = TRUE))

  # --- Compare ---
  expect_lt( max(abs(est_scl_1 - fit_ipd_reg_scl$X[1001:1008,c(1,5,6,7,9,11,12,14)] %*% est_1)), 0.1)
  expect_lt( max(abs(est_scl_2 - fit_ipd_reg_scl$X[1009:1014,c(2,5,6,7,9,11)      ] %*% est_2)), 0.1)

})

test_that("AgD_Reg - centering & scaling, check design matrix", {
  # To be completed.
})

test_that("AgD_Reg - centering & scaling, check fitted values", {
  # To be completed.
})

test_that("AgD_Reg - random effect", {
  # To be completed.
})


