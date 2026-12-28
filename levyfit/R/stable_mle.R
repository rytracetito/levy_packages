#' Maximum likelihood estimation for the strictly stable process
#'
#' Computes the maximum likelihood estimator (MLE) of the parameters
#' \eqn{\alpha}, \eqn{\beta} and \eqn{c} of the strictly \eqn{\alpha}-stable
#' process, or of \eqn{\alpha} and \eqn{c} for the stable subordinator, from one
#' or several trajectories observed at regular or irregular inspection times.
#' The density has no closed form: it is computed by numerical integration.
#'
#' @section Model and data:
#' The increment over a duration \eqn{\Delta t} has the characteristic function
#' \deqn{E\big[e^{iz \Delta X}\big] = \exp\Big(-c \Delta t |z|^\alpha
#'   \Big(1 - i \beta \tan\frac{\pi \alpha}{2}\, \mathrm{sgn}(z)\Big)\Big),}
#' with \eqn{0 < \alpha < 2}, \eqn{\alpha \neq 1}, \eqn{-1 \le \beta \le 1} and
#' \eqn{c > 0}. It has the distribution of \eqn{(c \Delta t)^{1/\alpha} Z}, where
#' \eqn{Z} has the density \eqn{g_{\alpha,\beta}} of the case
#' \eqn{c \Delta t = 1}. The process is increasing when \eqn{\alpha < 1} and
#' \eqn{\beta = 1}: it is then a subordinator. The parameters are those of
#' `DegradSim::sim_stable()` and `levyBridge::stable_bridge()`.
#'
#' @section Likelihood:
#' \deqn{\ell(\alpha, \beta, c) = \sum_{j=1}^{n} \Big[\ln g_{\alpha,\beta}\big((c \Delta t_j)^{-1/\alpha} \Delta x_j\big)
#'   - \frac{1}{\alpha} \ln(c \Delta t_j)\Big].}
#' With \eqn{\vartheta = \arctan(\beta \tan(\pi \alpha / 2))}, the density is, for
#' \eqn{x > 0},
#' \deqn{g_{\alpha,\beta}(x) = \frac{\alpha}{\pi |\alpha - 1| x} \int_{-\vartheta/\alpha}^{\pi/2} G(\varphi) e^{-G(\varphi)} d\varphi,}
#' \deqn{G(\varphi) = x^{\frac{\alpha}{\alpha - 1}} (\cos\vartheta \cos\varphi)^{\frac{1}{\alpha - 1}}
#'   \big(\sin(\alpha\varphi + \vartheta)\big)^{\frac{\alpha}{1 - \alpha}} \cos\big((\alpha - 1)\varphi + \vartheta\big),}
#' and \eqn{g_{\alpha,\beta}(x) = g_{\alpha,-\beta}(-x)} for \eqn{x < 0}. The
#' integrand is positive, so that the result is accurate even for very large
#' increments, for which the inversion of the characteristic function fails.
#'
#' @section Maximization:
#' For \eqn{\beta \neq 0}, the distribution has no limit when \eqn{\alpha \to 1}
#' with \eqn{(\beta, c)} fixed. The likelihood is therefore maximized by
#' [stats::nlminb()] in \eqn{\alpha}, \eqn{b \in [-1, 1]} and
#' \eqn{\ln(c / \cos\vartheta)}, where
#' \eqn{\vartheta = \frac{\pi}{2} b \min(\alpha, 2 - \alpha)}: the likelihood is
#' continuous in these parameters. The parameter \eqn{b} is the \eqn{\beta^*} of
#' McCulloch (1986, equation (1.4)). For \eqn{|\alpha - 1| < 0.005}, the
#' log-likelihood is interpolated linearly between \eqn{0.995} and
#' \eqn{1.005}; this threshold is a choice of this implementation.
#'
#' **Starting values.** With \eqn{\gamma_E} the Euler constant,
#' \deqn{P(Z > 0) = \frac{1}{2} + \frac{\vartheta}{\pi \alpha}, \quad
#'   E[\ln|Z|] = \gamma_E \Big(\frac{1}{\alpha} - 1\Big) - \frac{\ln\cos\vartheta}{\alpha}, \quad
#'   Var(\ln|Z|) = \frac{\pi^2}{6} \Big(\frac{1}{\alpha^2} + \frac{1}{2}\Big) - \frac{\vartheta^2}{\alpha^2}.}
#' The proportion of positive increments and the mean and residual variance of
#' the regression of \eqn{\ln|\Delta x_j|} on \eqn{\ln \Delta t_j} give the
#' starting values of the three parameters, for equal or unequal durations.
#'
#' **Subordinator.** With `subordinator = TRUE`, \eqn{\beta = 1} is known and the
#' likelihood is maximized in \eqn{(\alpha, c)}, \eqn{0 < \alpha < 1}.
#'
#' @section Precision:
#' The parameter \eqn{\beta} is badly estimated when \eqn{\alpha} is close to 2,
#' since \eqn{\tan(\pi \alpha / 2)} is then close to 0 and \eqn{\beta} has almost
#' no effect on the distribution, and more generally with few observations. When
#' \eqn{\alpha} tends to 2, the process tends to a Wiener process without
#' drift: if the maximum is reached at this edge, the function returns `NA` with
#' a warning.
#'
#' The confidence intervals use the observed information computed in the
#' parameters of the maximization and the delta method. When \eqn{\hat\beta} is
#' at the edge, \eqn{-1} or \eqn{1}, the normal approximation does not hold for
#' \eqn{\beta}: its bounds are `NA`, and the information used for the other
#' intervals is computed just inside the edge (\eqn{|b| = 0.98}, a choice of this
#' implementation), so that they include the uncertainty on \eqn{\beta}. With
#' `subordinator = TRUE`, \eqn{\beta} is known and has no interval. The bounds are
#' limited to the parameter space.
#' With about 50 increments, the intervals remain a little too narrow: in
#' simulations with \eqn{\alpha = 1.5}, the interval of level 0.95 for
#' \eqn{\alpha} contained the true value about 92 times out of 100.
#'
#' @inheritParams wiener_mle
#' @param x Degradation levels of one trajectory, with non-zero increments;
#'   or a list of data frames, one per trajectory, whose first column contains
#'   the inspection times and second column the degradation levels.
#'   The increments can also be given directly, with the function
#'   [increments_data()].
#' @param subordinator `FALSE` (default) to estimate \eqn{\alpha}, \eqn{\beta}
#'   and \eqn{c}; `TRUE` for an increasing process: \eqn{\beta = 1} is fixed and
#'   \eqn{\alpha < 1}. All the increments must then be positive.
#'
#' @return A named vector with the maximum likelihood estimates `alpha`, `beta`
#'   and `c` (`beta` is 1 with `subordinator = TRUE`).
#'
#'   With `ci = TRUE`, a data frame with one row per parameter and the columns
#'   `parameter`, `estimate`, `lower` and `upper` (bounds of the confidence
#'   interval). When the estimator does not exist, the estimates (and bounds)
#'   are `NA`, with a warning.
#'
#' @references
#' DuMouchel, W. H. (1973). On the asymptotic normality of the maximum-likelihood
#' estimate when sampling from a stable distribution. *The Annals of
#' Statistics*, 1(5), 948-957.
#'
#' McCulloch, J. H. (1986). Simple consistent estimators of stable distribution
#' parameters. *Communications in Statistics - Simulation and Computation*,
#' 15(4), 1109-1136.
#'
#' Nolan, J. P. (2001). Maximum likelihood estimation and diagnostics for stable
#' distributions. In *Lévy Processes: Theory and Applications*, Birkhäuser,
#' Boston, 379-400.
#'
#' @seealso [stable12_mle()] (\eqn{\alpha = 1/2}, \eqn{\beta = 1}) and
#'   [cauchy_mle()] (\eqn{\alpha = 1}, \eqn{\beta = 0}), when \eqn{\alpha} is
#'   known.
#'
#' @examplesIf requireNamespace("DegradSim", quietly = TRUE)
#' # 1. One trajectory inspected every time unit up to 200
#' #    (alpha = 1.5, beta = 0.5, c = 1)
#' t <- DegradSim::inspection_times("regular", n = 200, tmax = 200)$time
#' set.seed(1)
#' x <- DegradSim::sim_stable(t, alpha = 1.5, beta = 0.5, c = 1)
#' stable_mle(x)
#'
#' # The same trajectory given as two vectors: degradation levels, then times
#' stable_mle(x[, "X1"], t)
#'
#' # 2. One trajectory with irregular inspections, more and more frequent
#' t <- DegradSim::inspection_times("decreasing", n = 200, tmax = 200)$time
#' x <- DegradSim::sim_stable(t, alpha = 1.5, beta = 0.5, c = 1)
#' stable_mle(x)
#'
#' # 3. Ten trajectories, each with its own inspection times
#' plan <- DegradSim::inspection_times("increasing", n = 11:20, n_traj = 10, tmax = 50)
#' x <- DegradSim::sim_stable(plan, alpha = 1.5, beta = 0.5, c = 1)
#' stable_mle(x)
#'
#' # 4. Estimates with 95 % confidence intervals
#' stable_mle(x, ci = TRUE)
#'
#' # 5. An increasing process: the stable subordinator (alpha = 0.7, beta = 1, c = 1)
#' t <- DegradSim::inspection_times("regular", n = 100, tmax = 100)$time
#' x <- DegradSim::sim_stable(t, alpha = 0.7, beta = 1, c = 1)
#' stable_mle(x, subordinator = TRUE)
#' stable_mle(x, subordinator = TRUE, ci = TRUE)
#' @export
stable_mle <- function(x, t = NULL, subordinator = FALSE, ci = FALSE, level = 0.95) {
  if (!is.logical(subordinator) || length(subordinator) != 1 || is.na(subordinator)) {
    stop("subordinator must be TRUE or FALSE")
  }
  estimate("stable", x, t, ci, level, subordinator = subordinator)
}

stable_est <- function(x, t = NULL, subordinator = FALSE) {
  d <- increments(x, t)
  dt <- d$dt
  dx <- d$dx
  if (any(dx == 0)) stop("zero increment: log|dx| is not defined")
  if (subordinator && any(dx < 0)) stop("increments must be strictly positive with subordinator = TRUE")
  if (length(dx) < 4) stop("at least four increments are needed")

  nll <- function(q) {
    v <- -stable_loglik(dx, dt, q[1], q[2], q[3])
    if (is.finite(v)) v else 1e10
  }
  q <- stable_start(dx, dt, subordinator)
  if (subordinator) {
    opt <- nlminb(q[c(1, 3)], function(q) nll(c(q[1], 1, q[2])), lower = c(0.1, -Inf), upper = c(0.99, Inf))
    if (opt$par[1] >= 0.99 - 1e-6) no_mle("alpha tends to 1: the process tends to a straight line, not a stable subordinator")
    q <- c(opt$par[1], 1, opt$par[2])
  } else {
    opt <- nlminb(q, nll, lower = c(0.1, -1, -Inf), upper = c(1.999, 1, Inf))
    if (opt$par[1] >= 1.999 - 1e-6) no_mle("alpha tends to 2: the likelihood increases towards the Brownian limit, use wiener_mle()")
    q <- opt$par
  }
  if (q[1] <= 0.1 + 1e-6) no_mle("alpha tends to 0: the maximization stops at alpha = 0.1")
  stable_par(q)
}

# Passage de (alpha, b, log(c / cos v)) à (alpha, beta, c), et retour
stable_par <- function(q) {
  v <- pi / 2 * q[2] * min(q[1], 2 - q[1])
  beta <- if (abs(q[2]) == 1) sign(q[2]) * sign(1 - q[1]) else tan(v) / tan(pi * q[1] / 2)
  c(alpha = q[1], beta = beta, c = exp(q[3]) * cos(v))
}

stable_unpar <- function(p) {
  v <- atan(p[["beta"]] * tan(pi * p[["alpha"]] / 2))
  b <- if (abs(p[["beta"]]) == 1) p[["beta"]] * sign(1 - p[["alpha"]]) else v / (pi / 2 * min(p[["alpha"]], 2 - p[["alpha"]]))
  c(p[["alpha"]], b, log(p[["c"]] / cos(v)))
}

stable_start <- function(dx, dt, subordinator) {
  l <- log(abs(dx))
  k <- log(dt)
  s <- if (sd(k) > 1e-6) sum((k - mean(k)) * l) / sum((k - mean(k))^2) else 0
  R2 <- mean((l - mean(l) - s * (k - mean(k)))^2)
  eta <- if (subordinator) pi / 2 else pi * (mean(dx > 0) - 0.5)
  alpha <- 1 / sqrt(max(6 / pi^2 * (R2 + eta^2) - 0.5, 1 / 1.9^2))
  alpha <- min(max(alpha, 0.2), if (subordinator) 0.95 else 1.9)
  b <- if (subordinator) 1 else min(max(alpha * eta / (pi / 2 * min(alpha, 2 - alpha)), -0.9), 0.9)
  c(alpha, b, mean(alpha * l - k) + digamma(1) * (1 - alpha))
}

stable_loglik <- function(dx, dt, alpha, b, lC) {
  # log-vraisemblance continue en alpha = 1 dans ces paramètres : interpolation à son voisinage
  if (alpha > 0.995 && alpha < 1.005) {
    w <- (alpha - 0.995) / 0.01
    return((1 - w) * stable_loglik(dx, dt, 0.995, b, lC) + w * stable_loglik(dx, dt, 1.005, b, lC))
  }
  p <- stable_par(c(alpha, b, lC))
  s <- log(p[["c"]] * dt) / alpha
  sum(stable_logd(dx * exp(-s), alpha, p[["beta"]]) - s)
}

# log-densité : libstable4u, rapide, là où il est exact ; stable_log_half, exacte partout, ailleurs.
# libstable4u peut être faux pour beta proche de 1 ou -1 (sauf un subordinateur), pour alpha proche de 2 et pour z extrême.
stable_logd <- function(z, alpha, beta) {
  other <- abs(z) < 0.01 | abs(z) > 100
  if (alpha > 1.9 || (abs(beta) > 0.95 && !(abs(beta) == 1 && alpha < 1))) other[] <- TRUE
  l <- numeric(length(z))
  if (!all(other)) l[!other] <- log(stable_pdf(z[!other], c(alpha, beta, 1, 0), parametrization = 1L))
  other <- other | !is.finite(l) | l < -30
  right <- other & z > 0
  left <- other & z < 0
  if (any(right)) l[right] <- vapply(z[right], stable_log_half(alpha, beta), 0)
  if (any(left)) l[left] <- vapply(-z[left], stable_log_half(alpha, -beta), 0)
  l
}

# Variance de (alpha, beta, c) : information observée dans les paramètres de la maximisation, puis delta-méthode
stable_vcov <- function(dx, dt, p, subordinator) {
  q <- stable_unpar(p)
  free <- if (subordinator) c(1, 3) else 1:3
  # beta au bord : information calculée juste à l'intérieur, pour garder l'incertitude sur beta
  if (!subordinator && abs(q[2]) > 0.98) q[2] <- 0.98 * sign(q[2])
  end <- if (subordinator) 1 else 2
  h <- c(min(0.01, q[1] / 10, (end - q[1]) / 4), min(0.01, (1 - abs(q[2])) / 4), 0.01)[free]
  full <- function(u) replace(q, free, u)
  H <- optimHess(q[free], function(u) -stable_loglik(dx, dt, full(u)[1], full(u)[2], full(u)[3]), control = list(ndeps = h))
  J <- vapply(seq_along(free), function(k) {
    e <- replace(numeric(length(free)), k, 1e-5)
    (stable_par(full(q[free] + e)) - stable_par(full(q[free] - e))) / 2e-5
  }, numeric(3))
  V <- tryCatch(J %*% chol2inv(chol(H)) %*% t(J), error = function(e) matrix(NA, 3, 3))
  if (subordinator || abs(p[["beta"]]) > 0.999) V[2, 2] <- NA
  V
}

#' Log-density of a strictly stable distribution on the positive half-line
#'
#' Used by [stable_mle()] and by the stable bridge of the package `levyBridge`.
#'
#' @param alpha,beta Parameters of the distribution, with \eqn{c \Delta t = 1} (see
#'   [stable_mle()]).
#'
#' @return A function which gives \eqn{\ln g_{\alpha,\beta}(x)} for one number
#'   \eqn{x > 0}. For \eqn{x < 0}, use
#'   \eqn{g_{\alpha,\beta}(x) = g_{\alpha,-\beta}(-x)}.
#'
#' @examples
#' f <- stable_log_half(1.5, 0.5)
#' exp(f(2))
#' @keywords internal
#' @export
stable_log_half <- function(alpha, beta) {
  # log-densité sur x > 0 par intégration sur l'angle de Chambers, Mallows et Stuck : l'intégrande est g exp(-g) > 0,
  # avec g = x^(alpha / (alpha - 1)) V.
  # L'angle est écrit p = L / (1 + exp(-v)), q = L - p, et l'intégrale en v est calculée par la règle des trapèzes.
  # lV et lj ne dépendent pas de x ; pour chaque x, seuls les points où g exp(-g) n'est pas négligeable sont utilisés.
  a <- atan(beta * tan(pi * alpha / 2))
  L <- pi / 2 + a / alpha
  if (L < 1e-12) return(function(x) -Inf)
  h <- 0.25 * abs(1 - alpha) / max(1, alpha)
  v <- seq(-60, 60, by = h)
  p <- L * stats::plogis(v)
  q <- L * stats::plogis(-v)
  sin_q <- sin(pmin(q, max(pi - L, 0) + p))
  if (alpha < 1) {
    sin_ap <- sin(alpha * p)
    sin_3 <- sin(max(pi - L, 0) + (1 - alpha) * p)
  } else {
    r <- max(pi - alpha * L, 0)
    sin_ap <- sin(pmin(alpha * p, r + alpha * q))
    sin_3 <- sin(r + (alpha - 1) * q)
  }
  lV <- (log(cos(a)) + alpha * (log(sin_q) - log(sin_ap))) / (alpha - 1) + log(sin_3) - log(sin_q)
  lj <- log(p) + log(q) - log(L)
  if (alpha > 1) {
    lV <- rev(lV)
    lj <- rev(lj)
  }
  lV <- cummax(lV)
  K <- log(alpha / (pi * abs(alpha - 1))) + log(h)
  x_max <- 50 / alpha
  function(x) {
    lx <- max(log(x), -46)
    tail <- (1 + alpha) * max(lx - x_max, 0)
    lx <- min(lx, x_max)
    lg <- alpha / (alpha - 1) * lx + lV
    if (lg[1] > 700) return(-Inf)
    i <- findInterval(c(-40, max(4, log(exp(lg[1]) + 45))), lg)
    i <- max(1, i[1]):max(1, i[2])
    w <- lg[i] - exp(lg[i]) + lj[i]
    m <- max(w)
    K - lx - tail + m + log(sum(exp(w - m)))
  }
}
