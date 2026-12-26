#' Maximum likelihood estimation for the normal inverse Gaussian process
#'
#' Computes the maximum likelihood estimator (MLE) of the parameters \eqn{c},
#' \eqn{\theta} and \eqn{\sigma} of the normal inverse Gaussian (NIG) process
#' without location, from one or several trajectories observed at regular or
#' irregular inspection times. The likelihood is maximized by an EM algorithm,
#' finished by L-BFGS-B.
#'
#' @section Model and data:
#' The process is \eqn{X_t = \theta S_t + \sigma W_{S_t}}, where \eqn{W} is a
#' standard Brownian motion and \eqn{S} an independent inverse Gaussian process
#' with \eqn{S_t - S_s \sim IG(t - s, c^2 (t - s)^2)} (mean, shape), \eqn{c > 0},
#' \eqn{\theta} real and \eqn{\sigma > 0}. Hence \eqn{E[X_t] = \theta t} and
#' \eqn{Var(X_t) = (\sigma^2 + \theta^2 / c^2)\, t}. The density of an increment
#' over a duration \eqn{\Delta t} is
#' \deqn{f_{\Delta t}(x; c, \theta, \sigma) = \frac{c\, \Delta t \sqrt{\theta^2 + c^2 \sigma^2}}{\pi \sigma\, r}
#'   \exp\Big(c^2 \Delta t + \frac{\theta x}{\sigma^2}\Big)
#'   K_1\Big(\frac{r \sqrt{\theta^2 + c^2 \sigma^2}}{\sigma^2}\Big),
#'   \qquad r = \sqrt{c^2 \sigma^2 \Delta t^2 + x^2},}
#' where \eqn{K_1} is the modified Bessel function of the second kind.
#'
#' With the parameters \eqn{(\alpha, \beta, \delta, \mu)} of Barndorff-Nielsen
#' (1997), used by `DegradSim::sim_nig()` and `levyBridge::nig_bridge()`, this is
#' the process with \eqn{\mu = 0} and
#' \deqn{\alpha = \frac{\sqrt{\theta^2 + c^2 \sigma^2}}{\sigma^2}, \qquad
#'   \beta = \frac{\theta}{\sigma^2}, \qquad \delta = c \sigma.}
#' A location \eqn{\mu \neq 0} is not estimated by this function.
#'
#' @section Maximum likelihood estimator:
#' The durations \eqn{\Delta s_j} of the inverse Gaussian time are hidden. Given
#' the data, they follow generalized inverse Gaussian distributions, whose
#' moments give the step E (Karlis, 2002). With
#' \eqn{\chi_j = c^2 \Delta t_j^2 + \Delta x_j^2 / \sigma^2},
#' \eqn{\psi = c^2 + \theta^2 / \sigma^2} and \eqn{\omega_j = \sqrt{\chi_j \psi}},
#' \deqn{s_j = E[\Delta s_j \mid \Delta x_j] = \sqrt{\frac{\chi_j}{\psi}}\, \frac{K_0(\omega_j)}{K_1(\omega_j)}, \qquad
#'   w_j = E[1 / \Delta s_j \mid \Delta x_j] = \sqrt{\frac{\psi}{\chi_j}}\, \frac{K_2(\omega_j)}{K_1(\omega_j)}.}
#' The step M is explicit:
#' \deqn{c^2 = \frac{n}{\sum_j (\Delta t_j^2 w_j + s_j - 2 \Delta t_j)}, \qquad
#'   \theta = \frac{\sum_j \Delta x_j}{\sum_j s_j}, \qquad
#'   \sigma^2 = \frac{1}{n} \sum_j (\Delta x_j^2 w_j - 2 \theta \Delta x_j + \theta^2 s_j).}
#' The algorithm starts from \eqn{\theta = S / T}, \eqn{\sigma} the standard
#' deviation of the \eqn{\Delta x_j / \sqrt{\Delta t_j}} and
#' \eqn{c = \sqrt{n / T}}. When it slows down, L-BFGS-B on
#' \eqn{(\ln c, \theta, \ln \sigma)} finishes the maximization.
#'
#' @section When the estimator does not exist:
#' The likelihood can increase up to the edge of the parameter space.
#' * When \eqn{c \to \infty}, the process tends to the Wiener process with drift
#'   \eqn{\theta} and variance \eqn{\sigma^2}. This happens when the increments
#'   do not have heavier tails than the normal distribution, which is frequent
#'   with few observations or a large \eqn{c}.
#' * When \eqn{\sigma \to 0} and all the increments have the same sign, the
#'   process tends, up to the sign, to an inverse Gaussian process.
#'
#' The maximum found is compared with the maximum of the likelihood of these two
#' processes. If it is not larger, the function returns `NA` with a warning which
#' gives the function to use, [wiener_mle()] or [ig_mle()]. Even when the
#' estimator exists, \eqn{\hat c} can be very large with few observations.
#'
#' @inheritParams wiener_mle
#'
#' @return A named vector with the maximum likelihood estimates `c`, `theta` and
#'   `sigma`.
#'
#'   With `ci = TRUE`, a data frame with one row per parameter and the columns
#'   `parameter`, `estimate`, `lower` and `upper` (bounds of the confidence
#'   interval). When the estimator does not exist, the estimates (and bounds)
#'   are `NA`, with a warning.
#'
#' @references
#' Barndorff-Nielsen, O. E. (1997). Normal inverse Gaussian distributions and
#' stochastic volatility modelling. *Scandinavian Journal of Statistics*,
#' 24(1), 1-13. \doi{10.1111/1467-9469.00045}
#'
#' Karlis, D. (2002). An EM type algorithm for maximum likelihood estimation of
#' the normal-inverse Gaussian distribution. *Statistics & Probability Letters*,
#' 57(1), 43-52.
#'
#' @seealso [vg_mle()], [wiener_mle()], [ig_mle()]
#'
#' @examplesIf requireNamespace("DegradSim", quietly = TRUE)
#' # The parameters c = 1, theta = 0.5, sigma = 1, written for DegradSim::sim_nig()
#' alpha <- sqrt(0.5^2 + 1^2 * 1^2) / 1^2
#' beta <- 0.5 / 1^2
#' delta <- 1 * 1
#'
#' # 1. One trajectory inspected every time unit up to 200
#' t <- DegradSim::inspection_times("regular", n = 200, tmax = 200)$time
#' set.seed(1)
#' x <- DegradSim::sim_nig(t, alpha, beta, delta, mu = 0)
#' nig_mle(x)
#'
#' # The same trajectory given as two vectors: degradation levels, then times
#' nig_mle(x[, "X1"], t)
#'
#' # The estimates written with the parameters of DegradSim::sim_nig()
#' p <- nig_mle(x)
#' c(alpha = sqrt(p[["theta"]]^2 + p[["c"]]^2 * p[["sigma"]]^2) / p[["sigma"]]^2,
#'   beta = p[["theta"]] / p[["sigma"]]^2, delta = p[["c"]] * p[["sigma"]], mu = 0)
#'
#' # 2. One trajectory with irregular inspections, more and more frequent
#' t <- DegradSim::inspection_times("decreasing", n = 200, tmax = 200)$time
#' x <- DegradSim::sim_nig(t, alpha, beta, delta, mu = 0)
#' nig_mle(x)
#'
#' # 3. Ten trajectories with the same inspection times
#' t <- DegradSim::inspection_times("regular", n = 30, tmax = 30)$time
#' x <- DegradSim::sim_nig(t, alpha, beta, delta, mu = 0, n_traj = 10)
#' nig_mle(x)
#'
#' # 4. Ten trajectories, each with its own inspection times
#' plan <- DegradSim::inspection_times("increasing", n = 21:30, n_traj = 10, tmax = 30)
#' x <- DegradSim::sim_nig(plan, alpha, beta, delta, mu = 0)
#' nig_mle(x)
#'
#' # 5. Estimates with 95 % confidence intervals
#' nig_mle(x, ci = TRUE)
#'
#' # 6. The tails of these increments are not heavy: the MLE does not exist
#' #    (warning, NA estimates)
#' nig_mle(increments_data(c(-1.2, 0.4, 1.9, 0.8, -0.3, 1.1, 0.1, 2.0)))
#' @export
nig_mle <- function(x, t = NULL, ci = FALSE, level = 0.95) {
  estimate("nig", x, t, ci, level)
}

nig_est <- function(x, t = NULL) {
  d <- increments(x, t)
  dt <- d$dt
  dx <- d$dx
  n <- length(dx)
  if (n < 3) stop("at least three increments are needed to estimate three parameters")
  w <- wiener_est(increments_data(dx, dt))

  p <- c(sqrt(n / sum(dt)), sum(dx) / sum(dt), sd(dx / sqrt(dt)))
  ll <- nig_loglik(dx, dt, p[1], p[2], p[3])
  for (it in 1:300) {
    new <- nig_em_step(dx, dt, p)
    ll_new <- if (all(is.finite(new) & c(new[1] > 0, TRUE, new[3] > 0))) nig_loglik(dx, dt, new[1], new[2], new[3]) else NA
    if (!is.finite(ll_new)) break
    slow <- it >= 10 && ll_new - ll <= 1e-6 * (abs(ll) + 1)
    p <- new
    ll <- ll_new
    if (slow) break
  }

  nll <- function(q) {
    v <- -nig_loglik(dx, dt, exp(q[1]), q[2], exp(q[3]))
    if (is.finite(v)) v else 1e10
  }
  lower <- c(log(1e-3 / sqrt(max(dt))), -Inf, log(p[3]) - 10)
  upper <- c(log(1e3 / sqrt(min(dt))), Inf, log(p[3]) + 10)
  q <- pmin(pmax(c(log(p[1]), p[2], log(p[3])), lower), upper)
  scale <- c(1, sqrt((p[3]^2 + p[2]^2 / p[1]^2) / sum(dt)), 1)
  opt <- tryCatch(optim(q, nll, method = "L-BFGS-B", lower = lower, upper = upper,
                        control = list(factr = 1e3, maxit = 1000, parscale = scale)),
                  error = function(e) NULL)
  if (!is.null(opt) && opt$value <= nll(q)) q <- opt$par
  ll <- -nll(q)

  ll_wiener <- sum(dnorm(dx, w[["mu"]] * dt, sqrt(w[["sigma2"]] * dt), log = TRUE))
  if (q[1] >= upper[1] - 1e-6 || ll <= ll_wiener + 1e-7 * (abs(ll_wiener) + 1)) {
    no_mle("c tends to infinity: the likelihood increases towards the Wiener limit, use wiener_mle()")
  }
  if (all(dx > 0) || all(dx < 0)) {
    y <- increments_data(abs(dx), dt)
    ll_ig <- loglik_fun(y, NULL, "ig")(ig_est(y)[c("mu", "eta")])
    if (q[3] <= lower[3] + 1e-6 || ll <= ll_ig + 1e-7 * (abs(ll_ig) + 1)) {
      no_mle("sigma tends to 0: the likelihood increases towards the inverse Gaussian limit, use ig_mle()")
    }
  }
  c(c = exp(q[1]), theta = q[2], sigma = exp(q[3]))
}

nig_em_step <- function(dx, dt, p) {
  chi <- p[1]^2 * dt^2 + dx^2 / p[3]^2
  psi <- p[1]^2 + p[2]^2 / p[3]^2
  om <- sqrt(chi * psi)
  k <- besselK(om, 0, TRUE) / besselK(om, 1, TRUE)
  s <- sqrt(chi / psi) * k
  w <- sqrt(psi / chi) * (k + 2 / om)
  theta <- sum(dx) / sum(s)
  suppressWarnings(c(sqrt(length(dx) / sum(dt^2 * w + s - 2 * dt)), theta, sqrt(mean(dx^2 * w - 2 * theta * dx + theta^2 * s))))
}

nig_loglik <- function(dx, dt, c, theta, sigma) {
  r <- sqrt(c^2 * sigma^2 * dt^2 + dx^2)
  v <- sqrt(theta^2 + c^2 * sigma^2) / sigma^2
  sum(log(c * sigma * v * dt / (pi * r)) + c^2 * dt + theta * dx / sigma^2 - v * r + log(besselK(v * r, 1, TRUE)))
}
