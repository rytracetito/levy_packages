tm <- seq(0, 24, by = 1.5)
tau <- c(6, 12, 18)
theta <- list(wiener = c(mu = 1, sigma = 1.5), gamma = c(a = 1, b = 1), ig = c(mu = 1, eta = 3),
              vg = c(theta = 1, sigma = 1.5, nu = 2), meixner = c(a = 1, b = 0.3, d = 1.5, m = 0.8))
effects <- list(beta = c(a = 2, b = 3), kumaraswamy = c(a = 2, b = 5), uniform = c(min = 0.2, max = 0.6),
                triangular = c(min = 0.1, mode = 0.3, max = 0.6), truncated_normal = c(mu = 0.4, sigma = 0.2),
                logit_normal = c(mu = -0.5, sigma = 1))
laws <- list(gamma = c(a = 2, b = 2), weibull = c(shape = 2, scale = 1), lognormal = c(mu = 0, sigma = 0.7),
             ig = c(mu = 1, eta = 2))
beta23 <- c(a = 2, b = 3)

test_that("levels follow the formulas of the model for all the processes and effects", {
  set.seed(1)
  check <- function(y) {
    d <- y[[1]]
    u <- attr(y, "underlying")[[1]]
    U <- attr(y, "maintenance")$U[[1]]
    expect_true(all(U >= 0 & U <= 1))
    before <- d$X[d$position == "before"]
    after <- d$X[d$position == "after"]
    expect_equal(after, U * before)
    X_tau <- u$X[match(tau, u$t)]
    expect_equal(before, diff(c(0, X_tau)) + c(0, after[-3]))
    j <- findInterval(d$t, tau)
    i <- d$position %in% c("inspection", "final")
    expect_equal(d$X[i], (c(0, after)[j + 1] + u$X[match(d$t, u$t)] - c(0, X_tau)[j + 1])[i])
  }
  for (p in names(theta)) {
    for (e in names(effects)) check(sim_random_maintenance(tm, tau, p, theta[[p]], e, effects[[e]]))
    for (e in c("1/(1+X)", "exp(-X)", "X/(1+X)")) {
      for (l in names(laws)) check(sim_random_maintenance(tm, tau, p, theta[[p]], e, laws[[l]], law_X = l))
    }
  }
})

test_that("a constant factor gives the ARDinf effect of sim_maintained", {
  set.seed(2)
  y <- sim_random_maintenance(tm, tau, "wiener", theta$wiener, "uniform", c(min = 0.4 - 1e-13, max = 0.4))
  set.seed(2)
  z <- sim_maintained(tm, tau, rho = 0.6, sim = sim_wiener, mu = 1, sigma = 1.5, effect = "ARDinf")
  expect_equal(y[[1]]$X, z[[1]]$X)
  expect_equal(attr(y, "dx"), attr(z, "dx"))
})

test_that("the seven observation schemes keep the right levels", {
  y <- sim_random_maintenance(tm, tau, "gamma", theta$gamma, "beta", beta23, n_traj = 2)
  positions <- list(a = c("after", "before", "final"), b = c("after", "before", "final", "inspection"),
                    c = "inspection", d = "before", e = "after", f = c("before", "final", "inspection"),
                    g = c("after", "inspection"))
  n <- c(a = 8, b = 20, c = 13, d = 4, e = 4, f = 17, g = 16)
  for (s in names(positions)) {
    d <- observe_scheme(y, s)
    expect_equal(sort(unique(d[[2]]$position[-1])), positions[[s]])
    expect_equal(nrow(d[[2]]), n[[s]])
    expect_equal(d[[2]]$X[1], 0)
    expect_equal(attr(d, "maintenance")$scheme, s)
    expect_identical(observe_scheme(d, "b"), y)
    expect_equal(attr(d, "dx")[[1]], diff(d[[1]]$X))
    expect_s3_class(plot_traj(d), "ggplot")
  }
  set.seed(3)
  a <- sim_random_maintenance(tm, tau, "gamma", theta$gamma, "beta", beta23)
  set.seed(3)
  f <- sim_random_maintenance(tm, tau, "gamma", theta$gamma, "beta", beta23, scheme = "f")
  expect_identical(observe_scheme(a, "f"), f)
})

test_that("factors have the right distribution", {
  set.seed(4)
  n <- 5000
  cdf <- list(beta = function(u) pbeta(u, 2, 3), kumaraswamy = function(u) 1 - (1 - u^2)^5,
              uniform = function(u) punif(u, 0.2, 0.6),
              triangular = function(u) ifelse(u < 0.3, (u - 0.1)^2 / 0.1, 1 - (0.6 - u)^2 / 0.15),
              truncated_normal = function(u) {
                (pnorm(u, 0.4, 0.2) - pnorm(0, 0.4, 0.2)) / (pnorm(1, 0.4, 0.2) - pnorm(0, 0.4, 0.2))
              },
              logit_normal = function(u) pnorm(qlogis(u), -0.5, 1))
  for (e in names(cdf)) expect_gt(ks.test(draw_effect(n, e, effects[[e]]), cdf[[e]])$p.value, 0.001)
  F_ig <- function(x) pnorm(sqrt(2 / x) * (x - 1)) + exp(4) * pnorm(-sqrt(2 / x) * (x + 1))
  cdf_X <- list(gamma = function(x) pgamma(x, 2, 2), weibull = function(x) pweibull(x, 2, 1),
                lognormal = function(x) plnorm(x, 0, 0.7), ig = F_ig)
  for (l in names(laws)) {
    G <- cdf_X[[l]]
    expect_gt(ks.test(draw_effect(n, "1/(1+X)", laws[[l]], l), function(u) 1 - G(1 / u - 1))$p.value, 0.001)
    expect_gt(ks.test(draw_effect(n, "exp(-X)", laws[[l]], l), function(u) 1 - G(-log(u)))$p.value, 0.001)
    expect_gt(ks.test(draw_effect(n, "X/(1+X)", laws[[l]], l), function(u) G(u / (1 - u)))$p.value, 0.001)
  }
})

test_that("increments between two maintenances have the distribution of the underlying process", {
  set.seed(5)
  y <- sim_random_maintenance(tm, tau, "gamma", theta$gamma, "beta", beta23, n_traj = 300)
  d <- traj_df(y, increments = TRUE)
  d <- d[!is.na(d$dt) & d$dt > 0, ]
  expect_gt(ks.test(d$dX, pgamma, 1.5, 1)$p.value, 0.001)
  y <- sim_random_maintenance(tm, tau, "gamma", c(a = 0.01, b = 1), "beta", beta23, n_traj = 50)
  d <- traj_df(y, increments = TRUE)
  expect_true(all(d$dX[!is.na(d$dt) & d$dt > 0] > 0))
})

test_that("irregular plans, Bridge method and maintenance times between inspections work", {
  y <- sim_random_maintenance(c(0, 2, 7, 12, 20), c(4.5, 9), "wiener", theta$wiener, "beta", beta23)
  expect_equal(y[[1]]$t, c(0, 2, 4.5, 4.5, 7, 9, 9, 12, 20))
  y <- sim_random_maintenance(seq(0, 1, by = 0.1), c(0.3, 0.6), "gamma", theta$gamma, "beta", beta23)
  expect_equal(nrow(y[[1]]), 13)
  plan <- inspection_times("inc-dec", n = 10, n_traj = 3, tmax = 30)
  y <- sim_random_maintenance(plan, tau, "ig", theta$ig, "beta", beta23, method = "Bridge")
  expect_length(y, 3)
  expect_null(attr(y, "dx"))
  expect_true(all(traj_df(observe_scheme(y, "f"))$X >= 0))
  expect_output(print(y), "random effect, beta\\(a = 2, b = 3\\)")
})

test_that("wrong arguments are refused with a clear message", {
  sim <- function(...) sim_random_maintenance(tm, tau, "gamma", theta$gamma, ...)
  expect_error(sim_random_maintenance(tm, tau, "gamma", c(mu = 1, sigma = 1), "beta", beta23), "names a, b")
  expect_error(sim_random_maintenance(tm, c(6, 24), "gamma", theta$gamma, "beta", beta23), "smaller than the last")
  expect_error(sim_random_maintenance(tm, tau, "cauchy", theta$gamma, "beta", beta23))
  expect_error(sim("normal", c(mu = 0, sigma = 1)), "effect must be one of")
  expect_error(sim("uniform", c(min = 0.5, max = 1.2)), "0 <= min < max <= 1")
  expect_error(sim("triangular", c(min = 0.5, mode = 0.3, max = 0.9)), "min <= mode")
  expect_error(sim("truncated_normal", c(mu = 2, sigma = 1)), "between 0 and 1")
  expect_error(sim("beta", c(a = -1, b = 1)), "positive")
  expect_error(sim("exp(-X)", c(a = 2, b = 2)), "law_X must be one of the positive")
  expect_error(sim("exp(-X)", c(mu = 0, sigma = 1), law_X = "normal"), "positive")
  expect_error(sim("exp(-X)", c(a = -2, b = 2), law_X = "gamma"), "must be positive")
  expect_error(sim("beta", beta23, law_X = "gamma"), "only when effect")
  expect_error(sim("beta", beta23, scheme = "h"), "scheme must be")
  expect_error(observe_scheme(sim_maintained(tm, tau, 0.5, sim_gamma, a = 1, b = 1), "a"), "sim_random_maintenance")
})
