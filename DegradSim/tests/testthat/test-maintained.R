tm <- 0:20
tau <- c(5, 10, 15)

test_that("ARD1 levels follow the formulas of the model", {
  set.seed(1)
  y <- sim_maintained(tm, tau, rho = 0.4, sim = sim_wiener, mu = 2, sigma = 1.5, n_traj = 3)
  expect_s3_class(y, "DegradSim")
  for (k in 1:3) {
    d <- y[[k]]
    u <- attr(y, "underlying")[[k]]
    X_tau <- u$X[match(tau, u$t)]
    expect_equal(d$X[d$position == "after"], 0.6 * X_tau)
    expect_equal(d$X[d$position == "before"], X_tau - 0.4 * c(0, X_tau[-3]))
    expect_equal(d$X[d$position == "after"] - d$X[d$position == "before"], -0.4 * diff(c(0, X_tau)))
    i <- d$position == "inspection" & d$t > 15
    expect_equal(d$X[i], u$X[match(d$t[i], u$t)] - 0.4 * X_tau[3])
  }
})

test_that("observation schemes keep the right points", {
  n <- c(complete = 24, before = 21, after = 21, general = 18)
  for (s in names(n)) {
    y <- sim_maintained(tm, tau, rho = 0.5, sim = sim_gamma, a = 1, b = 1, scheme = s)
    expect_equal(nrow(y[[1]]), n[[s]])
    expect_equal(attr(y, "maintenance")$scheme, s)
  }
  y <- sim_maintained(tm, tau, rho = 0.5, sim = sim_gamma, a = 1, b = 1, scheme = "general")
  expect_false(any(y[[1]]$t %in% tau))
})

test_that("rho = 0 gives the underlying process and rho = 1 resets the accumulated degradation", {
  y <- sim_maintained(tm, tau, rho = 0, sim = sim_gamma, a = 1, b = 1)
  expect_equal(y[[1]]$X[y[[1]]$position != "after"], attr(y, "underlying")[[1]]$X)
  y <- sim_maintained(tm, tau, rho = 1, sim = sim_gamma, a = 1, b = 1)
  expect_equal(y[[1]]$X[y[[1]]$position == "after"], rep(0, 3))
})

test_that("maintenance times that are not inspection times are added, irregular plans and Bridge work", {
  y <- sim_maintained(c(0, 2, 7, 12, 20), c(4.5, 9), rho = 0.5, sim = sim_wiener, mu = 1, sigma = 1)
  expect_equal(y[[1]]$t, c(0, 2, 4.5, 4.5, 7, 9, 9, 12, 20))
  plan <- inspection_times("inc-dec", n = 10, n_traj = 3, tmax = 30)
  y <- sim_maintained(plan, c(10, 20), rho = 0.3, sim = sim_ig, mu = 1, eta = 3, method = "Bridge")
  expect_length(y, 3)
  y <- sim_maintained(tm, tau, rho = 0.3, sim = sim_gamma, b = 1, A = function(t) t^1.5, n_traj = 2)
  expect_equal(attr(y, "model"), "time-scaled gamma")
  expect_true(all(y[[2]]$X >= 0))
})

test_that("increments between two maintenances have the distribution of the underlying process", {
  set.seed(3)
  y <- sim_maintained(tm, tau, rho = 0.5, sim = sim_wiener, mu = 2, sigma = 1.5, n_traj = 300)
  d <- traj_df(y, increments = TRUE)
  d <- d[!is.na(d$dt) & d$dt > 0, ]
  expect_gt(ks.test(d$dX, pnorm, 2, 1.5)$p.value, 0.001)
})

test_that("exact increments of Y agree with the levels in every scheme", {
  for (s in c("complete", "before", "after", "general")) {
    y <- sim_maintained(c(0, 2, 7, 12, 20), c(4.5, 7, 9), rho = 0.3, sim = sim_wiener, mu = 1, sigma = 1,
                        n_traj = 3, scheme = s)
    for (k in 1:3) expect_equal(attr(y, "dx")[[k]], diff(y[[k]]$X))
    expect_equal(traj_df(y, increments = TRUE)$dX[-1][1:(nrow(y[[1]]) - 1)], attr(y, "dx")[[1]])
  }
  y <- sim_maintained(tm, tau, rho = 0.3, sim = sim_wiener, mu = 1, sigma = 1, method = "Bridge")
  expect_null(attr(y, "dx"))
})

test_that("very small increments of a gamma process are kept, not rounded to 0", {
  set.seed(4)
  y <- sim_maintained(c(0, 1, 2:50), c(10, 30), rho = 0.5, sim = sim_gamma, a = 0.02, b = 1)
  dx <- attr(y, "dx")[[1]]
  d <- y[[1]]
  between <- d$position[-1] != "after"
  expect_true(all(dx[between] > 0))
  expect_true(all(dx[!between] < 0))
  expect_equal(dx, diff(d$X), tolerance = 1e-8)
})

test_that("traj_df, plot_traj and print handle maintained systems", {
  y <- sim_maintained(tm, tau, rho = 0.5, sim = sim_wiener, mu = 2, sigma = 1, n_traj = 2)
  expect_true("position" %in% names(traj_df(y)))
  expect_s3_class(plot_traj(y), "ggplot")
  expect_s3_class(plot_traj(y, underlying = TRUE), "ggplot")
  expect_output(print(y), "ARD1")
  expect_error(plot_traj(sim_gamma(tm, a = 1, b = 1), underlying = TRUE), "maintained")
})

test_that("wrong arguments give clear errors", {
  expect_error(sim_maintained(tm, tau, rho = 1.2, sim = sim_gamma, a = 1, b = 1), "rho")
  expect_error(sim_maintained(tm, c(5, 3), rho = 0.5, sim = sim_gamma, a = 1, b = 1), "tau")
  expect_error(sim_maintained(tm, c(5, 20), rho = 0.5, sim = sim_gamma, a = 1, b = 1), "last inspection")
  expect_error(sim_maintained(tm, tau, rho = 0.5, sim = "gamma", a = 1, b = 1), "sim")
  expect_error(sim_maintained(tm, tau, rho = 0.5, sim = sim_gamma, a = 1, b = 1, effect = "ARA1"))
})

test_that("ARDinf levels follow the formulas of the model", {
  set.seed(11)
  y <- sim_maintained(tm, tau, rho = 0.4, sim = sim_wiener, mu = 2, sigma = 1.5, n_traj = 3, effect = "ARDinf")
  expect_equal(attr(y, "maintenance")$effect, "ARDinf")
  for (k in 1:3) {
    d <- y[[k]]
    u <- attr(y, "underlying")[[k]]
    X_tau <- u$X[match(tau, u$t)]
    dX_tau <- diff(c(0, X_tau))
    avant <- sapply(1:3, function(j) sum(0.6^(j - 1:j) * dX_tau[1:j]))
    expect_equal(d$X[d$position == "before"], avant)
    expect_equal(d$X[d$position == "after"], 0.6 * avant)
    expect_equal(d$X[d$position == "after"] - d$X[d$position == "before"], -0.4 * avant)
    i <- d$position == "inspection" & d$t > 15
    expect_equal(d$X[i], u$X[match(d$t[i], u$t)] - X_tau[3] + 0.6 * avant[3])
  }
})

test_that("ARDinf: rho = 0 gives X, rho = 1 brings the level back to 0, ARD1 and ARDinf agree before the second maintenance", {
  set.seed(12)
  y <- sim_maintained(tm, tau, rho = 0, sim = sim_gamma, a = 1, b = 1, effect = "ARDinf")
  expect_equal(y[[1]]$X[y[[1]]$position != "after"], attr(y, "underlying")[[1]]$X)
  y <- sim_maintained(tm, tau, rho = 1, sim = sim_gamma, a = 1, b = 1, effect = "ARDinf")
  expect_equal(y[[1]]$X[y[[1]]$position == "after"], c(0, 0, 0))
  set.seed(13); y1 <- sim_maintained(tm, tau, rho = 0.3, sim = sim_ig, mu = 1, eta = 2)
  set.seed(13); yi <- sim_maintained(tm, tau, rho = 0.3, sim = sim_ig, mu = 1, eta = 2, effect = "ARDinf")
  avant <- y1[[1]]$t < 10 | (y1[[1]]$t == 10 & y1[[1]]$position == "before")
  expect_equal(y1[[1]]$X[avant], yi[[1]]$X[avant])
})

test_that("ARDinf: the corrected jumps are independent with the right law, and Y(tau_2-) has the right law", {
  set.seed(14)
  y <- sim_maintained(tm, tau, rho = 0.75, sim = sim_wiener, mu = 1, sigma = 1.5, n_traj = 3000, effect = "ARDinf")
  Z <- t(sapply(y, function(d) d$X[d$position == "after"] - d$X[d$position == "before"]))
  W <- cbind(Z[, 1], Z[, 2] - 0.25 * Z[, 1], Z[, 3] - 0.25 * Z[, 2])
  for (j in 1:3) expect_gt(ks.test(W[, j], "pnorm", -0.75 * 5, 0.75 * 1.5 * sqrt(5))$p.value, 0.01)
  expect_lt(max(abs(cor(W)[upper.tri(diag(3))])), 0.06)
  v <- sapply(y, function(d) d$X[d$t == 10 & d$position == "before"])
  expect_gt(ks.test(v, "pnorm", 0.25 * 5 + 5, 1.5 * sqrt(0.25^2 * 5 + 5))$p.value, 0.01)
})

test_that("ARDinf: exact increments agree with the levels in every scheme, increments between maintenances follow X", {
  for (s in c("complete", "before", "after", "general")) {
    y <- sim_maintained(c(0, 2, 7, 12, 20), c(4.5, 7, 9), rho = 0.3, sim = sim_wiener, mu = 1, sigma = 1,
                        n_traj = 3, scheme = s, effect = "ARDinf")
    for (k in 1:3) expect_equal(attr(y, "dx")[[k]], diff(y[[k]]$X))
  }
  set.seed(15)
  y <- sim_maintained(tm, tau, rho = 0.5, sim = sim_gamma, a = 2, b = 1, n_traj = 500, effect = "ARDinf")
  d <- traj_df(y, increments = TRUE)
  d <- d[!is.na(d$dt) & d$dt > 0, ]
  expect_gt(ks.test(d$dX, "pgamma", 2, 1)$p.value, 0.01)
  expect_true(all(sapply(y, function(p) all(p$X >= 0))))
  expect_error(sim_maintained(tm, tau, rho = 0.5, sim = sim_wiener, mu = 1, sigma = 1, effect = "ARD2"), "should be one of")
})

test_that("plot_traj draws the ARDinf system through the observed levels", {
  set.seed(16)
  y <- sim_maintained(tm, tau, rho = 0.75, sim = sim_wiener, mu = 1, sigma = 1.5, effect = "ARDinf")
  p <- plot_traj(y, underlying = TRUE)
  ligne <- p$layers[[which(sapply(p$layers, function(l) inherits(l$geom, "GeomPath") && !inherits(l$geom, "GeomLine")))[1]]]$data
  pts <- y[[1]]
  for (r in seq_len(nrow(pts))) {
    expect_true(any(abs(ligne$t - pts$t[r]) < 1e-12 & abs(ligne$X - pts$X[r]) < 1e-10))
  }
})

test_that("scheme jumps: only with ARDinf, one jump per maintenance equal to the complete scheme's jump", {
  expect_error(sim_maintained(tm, tau, rho = 0.5, sim = sim_wiener, mu = 1, sigma = 1, scheme = "jumps"), "only with effect")
  set.seed(17); yc <- sim_maintained(tm, tau, rho = 0.6, sim = sim_wiener, mu = 1, sigma = 1, effect = "ARDinf", n_traj = 2)
  set.seed(17); yj <- sim_maintained(tm, tau, rho = 0.6, sim = sim_wiener, mu = 1, sigma = 1, effect = "ARDinf", n_traj = 2, scheme = "jumps")
  for (k in 1:2) {
    d <- yc[[k]]
    expect_equal(yj[[k]]$t, tau)
    expect_equal(yj[[k]]$position, rep("jump", 3))
    expect_equal(yj[[k]]$X, d$X[d$position == "after"] - d$X[d$position == "before"])
  }
  expect_null(attr(yj, "dx"))
  expect_s3_class(plot_traj(yj), "ggplot")
  expect_output(print(yj), "jumps")
})
