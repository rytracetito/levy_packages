test_that("the catalogue and the names are checked", {
  expect_equal(names(tests_disponibles()), c("HGP", "HWP", "InvGaus", "VG", "Meixner", "Stable12", "Cauchy", "NIG", "Stable", "StableSub"))
  expect_equal(tests_disponibles("hgp"), tests_disponibles("HGP"))
  expect_error(tests_disponibles("poisson"), "unknown model")
  expect_error(test_adequation(rexp(10), "HGP", test = "XX"), "unknown test")
  expect_error(test_adequation(rexp(10), "HGP", alpha = 1), "alpha")
  expect_error(test_adequation(rexp(10), "HGP", B = 0), "B must")
  expect_error(test_adequation(c(1, 2), "HGP"), "at least 3")
})

test_that("test_adequation returns one row per test", {
  set.seed(1)
  r <- test_adequation(rnorm(40), "HWP")
  expect_equal(r$test, tests_disponibles("HWP"))
  expect_true(all(r$decision %in% c("reject H0", "do not reject H0")))
  expect_true(all(r$p.value > 0 & r$p.value <= 1))
  r <- test_adequation(rgamma(40, 2), "HGP", test = c("KS", "VGE", "HME1"), B = 30)
  expect_true(all(!is.na(r$p.value) & !is.na(r$critical.value)))
  expect_equal(r$decision[2] == "reject H0", r$p.value[2] <= 0.05)
  expect_equal(r$decision[-2] == "reject H0", r$statistic[-2] > r$critical.value[-2])
  r <- test_adequation(rnorm(40), "HWP", test = "SW", B = 50)
  expect_true(r$statistic < 1)
  expect_equal(r$decision == "reject H0", r$p.value <= 0.05)
})

test_that("the gamma tests give exactly the results of gofgamma", {
  dx <- rgamma(30, 2, 3)
  fonctions <- list(HME1 = function(x, B) gofgamma::test.HME1(x, boot = B), BE = function(x, B) gofgamma::test.BE(x, boot = B),
                    KS = gofgamma::test.KS, CvM = gofgamma::test.CM, AD = gofgamma::test.AD, Watson = gofgamma::test.WA)
  for (nom in names(fonctions)) {
    set.seed(11)
    g <- fonctions[[nom]](dx, 40)
    set.seed(11)
    r <- test_adequation(dx, "HGP", test = nom, B = 40)
    expect_equal(r$statistic, unname(g$T.value))
    expect_equal(r$critical.value, unname(g$cv))
    expect_equal(r$decision == "reject H0", unname(g$Decision))
  }
})

test_that("with a very small shape, the gamma tests use the maximum likelihood estimate of levyfit", {
  set.seed(12)
  dx <- rgamma(150, 0.04, 1)
  expect_gt(log(mean(dx)) - mean(log(dx)), 17)
  a <- levyfit::gamma_mle(levyfit::increments_data(dx))[["a"]]
  r <- test_adequation(dx, "HGP", test = "KS", B = 20)
  expect_equal(r$statistic, gofgamma::KS(dx / (mean(dx) / a), a))
})

test_that("the tests VGE_ratio and VGE_gamma use the bootstrap of the inverse Gaussian model", {
  set.seed(13)
  x <- rig(40, 1, 3)
  r <- test_adequation(x, "InvGaus", test = c("VGE_ratio", "VGE_gamma"), B = 50)
  expect_equal(r$statistic[1], abs(unname(goft::ig_test(x, method = "ratio")$statistic)))
  expect_equal(r$statistic[2], unname(goft::ig_test(x, method = "transf")[[2]]$statistic))
  expect_equal(r$p.value * 50, round(r$p.value * 50))
})

test_that("the Wiener tests use a parametric bootstrap", {
  set.seed(12)
  x <- rnorm(40, 2, 3)
  r <- test_adequation(x, "HWP", B = 99)
  expect_true(all(!is.na(r$critical.value)))
  expect_true(all(r$p.value >= 1 / 100 & r$p.value <= 1))
  expect_equal(r$p.value * 100, round(r$p.value * 100))
  sw <- r[r$test == "SW", ]
  expect_equal(sw$statistic, unname(stats::shapiro.test(x)$statistic))
  expect_true(sw$critical.value < 1)
  set.seed(12)
  expect_true(test_adequation(rexp(60), "HWP", test = c("SW", "JB"), B = 99)$p.value[1] <= 0.05)
})

test_that("a negative increment under an increasing model is a certain rejection", {
  r <- test_adequation(c(1, 2, -0.5, 3), "InvGaus", test = c("KS", "AD"))
  expect_equal(r$p.value, c(0, 0))
  expect_true(all(r$decision == "reject H0"))
})

test_that("a failing test does not stop the others", {
  r <- test_adequation(c(1, 1, 1, 1, 1), "HWP", test = c("SW", "AD"))
  expect_true(all(r$decision == "not computed"))
  expect_true(all(nzchar(r$message)))
})

test_that("gof.levy reads the three data formats", {
  set.seed(2)
  t <- c(0, cumsum(round(runif(20, 0.5, 3.5), 1)))
  x <- c(0, cumsum(rnorm(20, 0.5 * diff(t), 1.5 * sqrt(diff(t)))))
  r1 <- gof.levy(data.frame(t, x), "HWP", test = "SW")
  expect_s3_class(r1, "gof.levy")
  expect_false(r1$regular)
  expect_equal(nrow(r1$results), 1)
  expect_equal(r1$steps, t[21] / 20)
  expect_equal(r1$bridge[[1]]$X[c(1, 21)], x[c(1, 21)])

  m <- cbind(t, x, x + 1)
  r2 <- gof.levy(m, "HWP", test = "SW")
  expect_equal(r2$results$group, c("all", "1", "2"))

  liste <- list(data.frame(t, x), data.frame(t = c(0, 1, 2.5, 4, 7), X = c(0, 1, 0.5, 2, 3)))
  r3 <- gof.levy(liste, "HWP", test = "SW")
  expect_equal(r3$results$group, c("1", "2"))
})

test_that("regular inspections are tested without bridge, and the origin is free", {
  set.seed(3)
  t <- seq(10, 70, by = 2)
  x <- cumsum(c(5, rgamma(30, 4, 3)))
  r <- gof.levy(data.frame(t, x), "HGP", test = "VGE", B = 30)
  expect_true(r$regular)
  expect_null(r$bridge)
  expect_null(r$parameters)
  expect_equal(r$increments$dx, diff(x))
  expect_equal(r$steps, 2)
})

test_that("a decreasing observation rejects the gamma model without bridge", {
  set.seed(4)
  t <- c(0, cumsum(runif(10, 0.5, 2)))
  x <- c(0, cumsum(rgamma(10, 2, 3)))
  x[6] <- x[5] - 0.1
  r <- gof.levy(data.frame(t, x), "HGP", test = c("KS", "AD"))
  expect_true(r$out_of_support)
  expect_equal(r$results$p.value, c(0, 0))
  expect_equal(r$results$group, c("all", "all"))
})

test_that("the method ExtBridge keeps all the observations", {
  set.seed(5)
  t <- c(0, cumsum(round(runif(15, 0.5, 3.5), 1)))
  x <- c(0, cumsum(rgamma(15, 10 * diff(t), 5)))
  r <- gof.levy(data.frame(t, x), "HGP", test = "VGE", method = "ExtBridge", B = 20)
  expect_equal(r$method, "ExtBridge")
  expect_equal(r$steps, 0.1)
  expect_equal(r$bridge[[1]]$X[match(round(t, 6), round(r$bridge[[1]]$t, 6))], x)
})

test_that("ExtBridge with times of many decimal places needs digits", {
  set.seed(7)
  t <- c(0, sort(runif(15, 0, 30)))
  x <- c(0, cumsum(rgamma(15, 2 * diff(t), 3)))
  expect_error(gof.levy(data.frame(t, x), "HGP", test = "VGE", method = "ExtBridge", B = 20), "digits")
  expect_warning(r <- gof.levy(data.frame(t, x), "HGP", test = "VGE", method = "ExtBridge", B = 20, digits = 1),
                 "truncated to 1 decimal")
  expect_equal(r$method, "ExtBridge")
  expect_equal(r$steps, 0.1)
})

test_that("bad data are refused", {
  expect_error(gof.levy(1:10, "HGP"), "data must be")
  expect_error(gof.levy(data.frame(t = c(0, 2, 1, 3, 4), x = 1:5), "HGP"), "strictly increasing")
  expect_error(gof.levy(data.frame(t = 0:2, x = 0:2), "HGP"), "at least 4 increments")
  expect_error(gof.levy(data.frame(t = 0:5, x = c(0, 1, NA, 3, 4, 5)), "HGP"), "missing")
})

test_that("ExtBridge uses a common step and tests all the trajectories together", {
  set.seed(6)
  liste <- lapply(1:3, function(k) {
    tk <- c(0, cumsum(round(runif(12, 0.5, 3.5), 1)))
    data.frame(t = tk, X = c(0, cumsum(rgamma(12, 2 * diff(tk), 3))))
  })
  r <- gof.levy(liste, "HGP", test = "VGE", method = "ExtBridge", B = 20)
  expect_equal(r$steps, rep(0.1, 3))
  expect_equal(r$results$group, c("all", "1", "2", "3"))
  expect_true(all(r$increments$dx > 0))
  r2 <- gof.levy(liste, "HGP", test = "VGE", B = 20)
  expect_equal(r2$results$group, c("1", "2", "3"))
})

test_that("MultiBridge gives one common grid and a test on all the trajectories", {
  set.seed(7)
  liste <- lapply(c(10, 15, 25), function(n) {
    tk <- c(0, cumsum(round(runif(n, 0.5, 3.5), 1)))
    data.frame(t = tk, X = c(0, cumsum(rgamma(n, 2 * diff(tk), 3))))
  })
  h <- sum(sapply(liste, function(d) max(d$t))) / (10 + 15 + 25)
  r <- gof.levy(liste, "HGP", test = "VGE", method = "MultiBridge", B = 20)
  expect_equal(r$steps, rep(h, 3))
  expect_equal(r$results$group, c("all", "1", "2", "3"))
  expect_equal(r$method, "MultiBridge, option 1")
  r2 <- gof.levy(liste, "HGP", test = "VGE", method = "MultiBridge", option = 2, B = 20)
  expect_equal(length(unique(table(r2$increments$id))), 1)
  expect_error(gof.levy(liste, "HGP", method = "MultiBridge", option = 3), "option must be 1 or 2")
})

test_that("KS is accepted for the Wiener model as the Lilliefors test", {
  set.seed(9)
  x <- rnorm(40)
  set.seed(1)
  r1 <- test_adequation(x, "HWP", test = c("KS", "AD"))
  set.seed(1)
  r2 <- test_adequation(x, "HWP", test = c("Lilliefors", "AD"))
  expect_equal(r1, r2)
  expect_equal(r1$test, c("Lilliefors", "AD"))
  expect_equal(test_adequation(x, "HWP", test = c("ks", "Lilliefors"))$test, "Lilliefors")
  expect_error(test_adequation(x, "HWP", test = "Watson"), "unknown test")
})

test_that("the empty message column is not printed but stays in the data frame", {
  set.seed(10)
  r <- test_adequation(rnorm(40), "HWP", test = c("SW", "AD"))
  expect_true("message" %in% names(r))
  expect_false(any(grepl("message", capture.output(print(r)))))
  r2 <- test_adequation(c(1, 1, 1, 1, 1), "HWP", test = "SW")
  expect_true(any(grepl("message", capture.output(print(r2)))))
})

test_that("the VG density stays finite for large orders 1/nu (near the Brownian limit)", {
  for (nu in c(0.01, 0.0357, 1)) {
    d <- safe_density(function(x) dvg_log(x, 0.3, 1.5, nu))
    expect_equal(integrate(d, -Inf, 0)$value + integrate(d, 0, Inf)$value, 1, tolerance = 1e-6)
  }
})

test_that("the VG tests use the Brownian limit when nu tends to 0", {
  set.seed(3)
  dx <- rnorm(50, 1, 2)
  expect_true(anyNA(suppressWarnings(levyfit::vg_mle(levyfit::increments_data(dx)))))
  p <- fit_vg(levyfit::increments_data(dx))
  expect_equal(unname(p[["nu"]]), 0)
  r <- test_adequation(dx, "VG", test = c("KS", "AD"), B = 20)
  expect_false(any(r$decision == "not computed"))
  expect_true(all(grepl("Brownian limit", r$message)))

  t <- DegradSim::inspection_times("decreasing", n = 50, tmax = 100)$time
  x <- DegradSim::sim_wiener(t, mu = 0.5, sigma = 1.5)
  g <- gof.levy(x, "VG", test = "KS", B = 20)
  if (g$parameters[["nu"]] == 0) {
    expect_false(g$results$decision == "not computed")
    expect_true(any(grepl("Brownian limit", capture.output(print(g)))))
  }
})

test_that("each = FALSE tests only all the trajectories together", {
  skip_if_not_installed("DegradSim")
  t <- DegradSim::inspection_times("regular", n = 30, tmax = 30)$time
  set.seed(1)
  x <- DegradSim::sim_gamma(t, a = 2, b = 1, n_traj = 4)
  set.seed(2); a <- gof.levy(x, "HGP", test = c("KS", "AD"), B = 20)
  set.seed(2); b <- gof.levy(x, "HGP", test = c("KS", "AD"), B = 20, each = FALSE)
  expect_equal(unique(b$results$group), "all")
  expect_equal(b$results$statistic, a$results$statistic[a$results$group == "all"])
  expect_error(gof.levy(x, "HGP", test = "KS", each = NA), "each must be TRUE or FALSE")
  y <- DegradSim::sim_gamma(DegradSim::inspection_times("random", n = c(15, 20, 25), n_traj = 3, tmax = 30), a = 2, b = 1)
  expect_warning(r <- gof.levy(y, "HGP", test = "KS", B = 20, each = FALSE), "cannot be tested together")
  expect_equal(unique(r$results$group), c("1", "2", "3"))
  expect_equal(unique(gof.levy(y, "HGP", test = "KS", method = "ExtBridge", digits = 2, each = FALSE)$results$group), "all")
})

test_that("progress follows the bootstrap without changing the results", {
  skip_if_not_installed("DegradSim")
  t <- DegradSim::inspection_times("regular", n = 30, tmax = 30)$time
  set.seed(1)
  x <- DegradSim::sim_gamma(t, a = 2, b = 1, n_traj = 3)
  calls <- NULL
  track <- function(done, total, test) calls <<- rbind(calls, data.frame(done = done, total = total, test = test))
  set.seed(2); a <- gof.levy(x, "HGP", test = c("KS", "AD"), B = 10, each = FALSE)
  set.seed(2); b <- gof.levy(x, "HGP", test = c("KS", "AD"), B = 10, each = FALSE, progress = track)
  expect_equal(a$results, b$results)
  expect_equal(calls$done, seq_len(20))
  expect_true(all(calls$total == 20))
  expect_equal(unique(calls$test), c("KS", "AD"))
  calls <- NULL
  w <- DegradSim::sim_wiener(t, mu = 1, sigma = 0.5, n_traj = 3)
  gof.levy(w, "HWP", test = c("AD", "SW"), B = 10, progress = track)
  expect_equal(nrow(calls), 4 * 10)
  expect_equal(max(calls$done), unique(calls$total))
  expect_equal(unique(calls$test), "AD, SW")
  calls <- NULL
  y <- DegradSim::sim_gamma(DegradSim::inspection_times("decreasing", n = 20, tmax = 30), a = 2, b = 1)
  gof.levy(y, "HGP", test = "KS", B = 5, method = "MultiBridge", progress = track)
  expect_equal(calls$test[1], "bridges")
  expect_equal(max(calls$done), 5)
  expect_error(gof.levy(x, "HGP", test = "KS", progress = 1), "progress must be NULL or a function")
  calls <- NULL
  test_adequation(rgamma(30, 2), "HGP", test = c("KS", "VGE"), B = 5, progress = track)
  expect_equal(calls$done, seq_len(10))
})

test_that("a gamma bootstrap replication rounded to 0 is left out instead of stopping the test", {
  set.seed(2)
  dx <- rgamma(10000, 0.02, 1)
  set.seed(1)
  r <- test_adequation(dx, "HGP", "KS", B = 150)
  expect_false(r$decision == "not computed")
  expect_match(r$message, "bootstrap replication(s) left out", fixed = TRUE)
  expect_true(is.finite(r$p.value))
})

test_that("BE stays exact with very small increments", {
  # valeurs de référence : formule de gofgamma::BE calculée avec 700 chiffres
  expect_equal(gamma_BE(c(1e-60, 1e-20, 1e-3, 0.4, 2), 0.1), 0.404714052081149, tolerance = 1e-12)
  expect_equal(gamma_BE(c(1e-12, 1e-12, 0.05, 1, 3), 0.3), 0.427731153460762, tolerance = 1e-12)
})

test_that("HME1 warns on many increments", {
  set.seed(1)
  expect_warning(test_adequation(rgamma(2001, 2), "HGP", "HME1", B = 1), "square of the number of increments")
})
