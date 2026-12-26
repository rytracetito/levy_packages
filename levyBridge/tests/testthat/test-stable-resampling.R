plan <- c(0, 1.2, 2, 3.8, 5.5, 7.1, 10.4, 12.9, 15.3, 18.7, 22.5)
th <- list(stable12 = c(c = 0.5), cauchy = c(gamma = 0.5), nig = c(alpha = 2, beta = 0.5, delta = 1, mu = 0.2),
           stable = c(alpha = 1.5, beta = 0.5, c = 1))
resampling <- list(stable12 = stable12_resampling, cauchy = cauchy_resampling, nig = nig_resampling, stable = stable_resampling)

rinc <- list(
  stable12 = function(dt) (0.5 * dt / rnorm(length(dt)))^2,
  cauchy = function(dt) rcauchy(length(dt), scale = 0.5 * dt),
  nig = function(dt) {
    z <- vapply(dt, function(s) rig_one(s / sqrt(3.75), s^2), 0)
    0.2 * dt + 0.5 * z + sqrt(z) * rnorm(length(dt))
  },
  stable = function(dt) dt^(1 / 1.5) * rstable(length(dt), 1.5, 0.5)
)
liste <- function(k) lapply(list(c(0, 3, 8), c(0, 2, 5, 9, 12), plan), function(t) data.frame(t = t, X = c(0, cumsum(rinc[[k]](diff(t))))))

test_that("the resampled increments follow the distribution of the process", {
  set.seed(71)
  for (k in names(th)) {
    N <- if (k == "stable") 60 else 300
    x <- lapply(seq_len(N), function(i) data.frame(t = plan, X = c(0, cumsum(rinc[[k]](diff(plan))))))
    d <- incr(resampling[[k]](x, th[[k]]))$dx
    expect_length(d, 10 * N)
    p <- switch(k, stable12 = ks.test(d, function(q) 2 * pnorm(-0.5 * 2.25 / sqrt(q))), cauchy = ks.test(d, pcauchy, scale = 0.5 * 2.25),
                ks.test(d, rinc[[k]](rep(2.25, 20000))))$p.value
    expect_gt(p, 0.001)
  }
})

test_that("option 2 of MultiBridge extends the trajectories by increments of the process", {
  set.seed(72)
  for (k in names(th)) {
    N <- if (k == "stable") 60 else 300
    x <- c(lapply(seq_len(N), function(i) data.frame(t = 0:1, X = c(0, rinc[[k]](1)))), list(data.frame(t = 0:11, X = 0:11)))
    r <- resampling[[k]](x, th[[k]], method = "MultiBridge", option = 2)
    h <- attr(r, "teq")[1]
    d <- unlist(lapply(attr(r, "dx")[seq_len(N)], function(v) v[-(1:2)]))
    expect_gt(ks.test(d, rinc[[k]](rep(h, 20000)))$p.value, 0.001)
  }
})

test_that("grids, observed levels and sums of the increments for the three methods", {
  set.seed(73)
  for (k in names(th)) {
    x <- liste(k)
    for (m in c("Bridge", "ExtBridge", "MultiBridge")) {
      if (k == "stable" && m == "ExtBridge") x <- x[1:2]
      r <- resampling[[k]](x, th[[k]], method = m)
      expect_s3_class(r, "levybridge")
      expect_equal(attr(r, "parameters"), th[[k]])
      for (i in seq_along(x)) {
        j <- match(round(x[[i]]$t, 9), round(r[[i]]$t, 9))
        expect_equal(r[[i]]$X[j[!is.na(j)]], x[[i]]$X[!is.na(j)])
        expect_equal(cumsum(attr(r, "dx")[[i]]), r[[i]]$X[-1])
        if (m == "ExtBridge") expect_false(anyNA(j))
      }
      expect_s3_class(plot_bridge(r), "ggplot")
    }
  }
})

test_that("impossible data and invalid parameters are refused by the resampling", {
  x <- data.frame(t = c(0, 1, 2.5), X = c(0, 2, 1))
  expect_error(stable12_resampling(x, th$stable12), "increasing")
  expect_error(stable_resampling(x, c(alpha = 0.7, beta = 1, c = 1)), "increasing")
  expect_error(stable_resampling(x, c(alpha = 2, beta = 0, c = 1)), "alpha")
  expect_error(nig_resampling(x, c(alpha = 1, beta = 2, delta = 1, mu = 0)), "beta")
  expect_error(cauchy_resampling(x, c(c = 1)), "gamma")
  y <- stable_resampling(data.frame(t = c(0, 1, 2.5), X = c(0, -1, -3)), c(alpha = 0.7, beta = -1, c = 1))[[1]]$X
  expect_true(all(diff(y) <= 0))
})
