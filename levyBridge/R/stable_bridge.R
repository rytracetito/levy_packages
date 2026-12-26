#' Strictly stable bridge
#'
#' Draws the value at time \eqn{t} of a strictly \eqn{\alpha}-stable process,
#' \eqn{0 < \alpha < 2}, known at two times \eqn{t_A < t < t_B}, from the
#' distribution of its bridge.
#'
#' @section Model:
#' Let \eqn{0 < \alpha < 2}, \eqn{-1 \le \beta \le 1} and \eqn{c > 0}, with
#' \eqn{\beta = 0} if \eqn{\alpha = 1}. The strictly \eqn{\alpha}-stable process
#' has \eqn{X_0 = 0}, independent increments, and the characteristic function of
#' \eqn{X_t - X_s} is (Sato, 1999, theorem 14.15)
#' \deqn{E\big[e^{i u (X_t - X_s)}\big] = \exp\Big(-c (t - s)\, |u|^\alpha
#'   \Big(1 - i \beta \tan\frac{\pi \alpha}{2}\, \mathrm{sgn}(u)\Big)\Big), \qquad u \in \mathbb{R}.}
#' Let \eqn{f_\tau} be the density of an increment over a time \eqn{\tau}.
#'
#' @section Simulation of the bridge:
#' Let \eqn{\Delta = x_B - x_A}, \eqn{\tau_1 = t - t_A},
#' \eqn{\tau_2 = t_B - t} and \eqn{T = \tau_1 + \tau_2}. The increment
#' \eqn{Y = X_t - x_A} has the density
#' \eqn{f_{\tau_1}(y) f_{\tau_2}(\Delta - y) / f_T(\Delta)}. It is drawn by
#' acceptance-rejection. Let
#' \deqn{m = \sup_y \min\big(f_{\tau_1}(y), f_{\tau_2}(\Delta - y)\big).}
#' 1. With probability 1/2, draw \eqn{Y} as an increment of the process over the
#'    time \eqn{\tau_1}, otherwise take \eqn{Y = \Delta - Y'}, with \eqn{Y'} an
#'    increment over the time \eqn{\tau_2}.
#' 2. Draw \eqn{U} uniform on \eqn{]0, 1[} and accept \eqn{Y} if
#'    \deqn{U\, m \le \frac{f_{\tau_1}(Y)\, f_{\tau_2}(\Delta - Y)}
#'      {f_{\tau_1}(Y) + f_{\tau_2}(\Delta - Y)};}
#'    otherwise go back to 1.
#'
#' The ratio is at most \eqn{m}, because \eqn{p q / (p + q) \le \min(p, q)}, and
#' the proposal has the density
#' \eqn{(f_{\tau_1}(y) + f_{\tau_2}(\Delta - y)) / 2}: the accepted values have
#' exactly the distribution of the bridge. The probability of acceptance is
#' \eqn{f_T(\Delta) / (2 m)}. The densities are unimodal, so that \eqn{m} is
#' reached between the modes of \eqn{f_{\tau_1}(y)} and
#' \eqn{f_{\tau_2}(\Delta - y)}, where these two functions cross; an upper bound
#' of \eqn{m} is computed by bisection.
#'
#' The increments are drawn by the method of Chambers, Mallows and Stuck (1976),
#' from a uniform angle and an exponential variable. The density \eqn{f_\tau} has
#' no simple expression. Given the angle, the increment is a monotone function of
#' the exponential variable: \eqn{f_\tau} is therefore the integral over the angle
#' of an explicit positive function, computed numerically. The simulation is
#' exact up to this numerical error (relative error of order \eqn{10^{-9}} or
#' less).
#'
#' The probability of acceptance is very small when the observed increment
#' \eqn{\Delta} is almost impossible for the given parameters, for instance a
#' value very close to 0 when \eqn{\alpha < 1} and \eqn{\beta = 1}. An error is
#' given when it is less than \eqn{10^{-4}}.
#'
#' @section Special cases:
#' For \eqn{\alpha = 1} the bridge is drawn by [cauchy_bridge()] with
#' \eqn{\gamma = c}, and for \eqn{\alpha = 1/2} and \eqn{\beta = \pm 1} by
#' [stable12_bridge()], up to the sign when \eqn{\beta = -1}. For
#' \eqn{\alpha < 1} and \eqn{\beta = 1} the process is increasing, and
#' \eqn{x_B < x_A} gives an error; it is decreasing for \eqn{\beta = -1}.
#'
#' @inheritParams gamma_bridge
#' @param theta Vector \eqn{\Theta = (\alpha, \beta, c)} of the parameters of the
#'   process, a numeric vector named `alpha`, `beta` and `c`.
#'
#' @inherit gamma_bridge return
#'
#' @references
#' Chambers, J. M., Mallows, C. L. and Stuck, B. W. (1976). A method for
#' simulating stable random variables. *Journal of the American Statistical
#' Association*, 71(354), 340-344.
#'
#' Sato, K. (1999). *Lévy Processes and Infinitely Divisible Distributions*.
#' Cambridge University Press, Cambridge.
#'
#' @seealso [stable_resampling()]: resampling of trajectories on a regular grid;
#'   [stable12_bridge()], [cauchy_bridge()], [nig_bridge()]: the bridges
#'   of the other processes.
#'
#' @examples
#' # 1. One draw of X_2, given X_1 = 3 and X_4 = 6
#' theta <- c(alpha = 1.5, beta = 0.5, c = 1)
#' set.seed(1)
#' stable_bridge(t_A = 1, x_A = 3, t_B = 4, x_B = 6, t = 2, theta = theta)
#'
#' # 2. Many draws: the histogram of the draws and, in red, the density of the
#' #    bridge, computed here by inversion of the characteristic function
#' f <- function(x, s) {
#'   k <- 0.5 * tan(pi * 1.5 / 2)
#'   g <- function(u, x) exp(-s * u^1.5) * cos(s * k * u^1.5 - u * x) / pi
#'   sapply(x, function(x) integrate(g, 0, (40 / s)^(1 / 1.5), x = x, subdivisions = 2000)$value)
#' }
#' dens <- function(x) f(x - 3, 1) * f(6 - x, 2) / f(3, 3)
#' y <- stable_bridge(1, 3, 4, 6, 2, theta = theta, n = 5000)
#' z <- y[y > -5 & y < 15]
#' length(z) / length(y)
#' hist(z, breaks = 60, freq = FALSE)
#' curve(dens(x) * length(y) / length(z), n = 300, add = TRUE, col = "red")
#'
#' # 3. Increasing process (alpha < 1, beta = 1): a decrease is impossible
#' stable_bridge(0, 0, 2, 3, 1, theta = c(alpha = 0.7, beta = 1, c = 1), n = 5)
#' try(stable_bridge(0, 3, 2, 0, 1, theta = c(alpha = 0.7, beta = 1, c = 1)))
#' @export
stable_bridge <- function(t_A, x_A, t_B, x_B, t, theta, n = 1) {
  p <- check_stable(theta)
  bridge_draws(t_A, x_A, t_B, x_B, t, n, NULL, "strictly stable", draw_n = stable_draw(p))
}

#' Strictly stable process: resampling on a regular grid
#'
#' Resamples one or several trajectories of a strictly \eqn{\alpha}-stable process
#' onto a regular time grid: each grid point that is not an inspection time is
#' drawn with [stable_bridge()] between the known levels around it. The grids and
#' the resampling algorithm are described in [levyBridge-package].
#'
#' The strictly stable bridge is drawn by acceptance-rejection, about 5 to 20
#' milliseconds per grid point: the method `"ExtBridge"` takes time when its grid
#' is fine.
#'
#' @inheritParams gamma_resampling
#' @param theta Vector \eqn{\Theta = (\alpha, \beta, c)} of the parameters of the
#'   process, a numeric vector named `alpha`, `beta` and `c`.
#'
#' @inherit gamma_resampling return
#'
#' @seealso [stable_bridge()] for the distribution of the bridge,
#'   [levyBridge-package] for the grids and the algorithm, [plot_bridge()].
#'
#' @examplesIf requireNamespace("DegradSim", quietly = TRUE)
#' # 1. One trajectory observed at 11 irregular times
#' t <- c(0, 1.2, 2, 3.8, 5.5, 7.1, 10.4, 12.9, 15.3, 18.7, 22.5)
#' theta <- c(alpha = 1.5, beta = 0.5, c = 1)
#' set.seed(1)
#' x <- DegradSim::sim_stable(t, alpha = 1.5, beta = 0.5, c = 1)
#' r <- stable_resampling(x, theta)
#' r
#'
#' # The resampled trajectory, on the regular grid 0, 2.25, 4.5, ..., 22.5
#' r[[1]]
#' attr(r, "teq")
#' attr(r, "dx")
#' plot_bridge(r)
#'
#' # 2. One trajectory given as a data frame (times, then levels): the grid is
#' #    0, 2, 4, 6, 8, 10, and the inspection times 2 and 6 keep their levels
#' x2 <- data.frame(t = c(0, 2, 3, 6, 7, 10), X = c(0, 1.4, 2.0, 4.1, 4.6, 6.8))
#' stable_resampling(x2, theta)[[1]]
#'
#' # 3. Method "ExtBridge": the times have 1 decimal place, so the grid
#' #    0, 0.1, ..., 22.5 contains all of them
#' r3 <- stable_resampling(x, theta, method = "ExtBridge")
#' attr(r3, "teq")
#' all(t %in% r3[[1]]$t)
#' plot_bridge(r3)
#'
#' # 4. Five trajectories with the same inspection times (a matrix)
#' xm <- DegradSim::sim_stable(t, alpha = 1.5, beta = 0.5, c = 1, n_traj = 5)
#' head(xm)
#' r4 <- stable_resampling(xm, theta)
#' attr(r4, "teq")
#' plot_bridge(r4, trajectory = 1:5, same_scale = FALSE)
#'
#' # 5. Three trajectories, each with its own inspection times (a list)
#' plan <- DegradSim::inspection_times("decreasing", n = 10, n_traj = 3,
#'                                     tmax = c(20, 30, 40), digits = 1)
#' xs <- DegradSim::sim_stable(plan, alpha = 1.5, beta = 0.5, c = 1)
#'
#' # One grid and one step per trajectory
#' attr(stable_resampling(xs, theta), "teq")
#'
#' # The same step for all the trajectories
#' r5 <- stable_resampling(xs, theta, method = "MultiBridge")
#' attr(r5, "teq")
#' sapply(r5, nrow)
#' plot_bridge(r5, trajectory = 1:3, same_scale = FALSE)
#'
#' # Option 2: all the trajectories up to 40; beyond its last inspection, each
#' #    one is extended by increments of the process
#' r6 <- stable_resampling(xs, theta, method = "MultiBridge", option = 2)
#' sapply(r6, nrow)
#' plot_bridge(r6, trajectory = 1:3, same_scale = FALSE)
#'
#' # 6. The bridge values are random: set.seed() makes them reproducible
#' set.seed(2); y1 <- stable_resampling(x, theta)[[1]]$X
#' set.seed(2); y2 <- stable_resampling(x, theta)[[1]]$X
#' identical(y1, y2)
#' @export
stable_resampling <- function(x, theta, method = "Bridge", digits = NULL, common_step = FALSE, option = 1) {
  p <- check_stable(theta)
  sim <- function(s) (p[["c"]] * s)^(1 / p[["alpha"]]) * rstable(1, p[["alpha"]], p[["beta"]])
  bridge_paths(x, method, stable_draw(p), "strictly stable", p, increasing = p[["alpha"]] < 1 && p[["beta"]] == 1, digits = digits,
               common_step = common_step, option = option, sim = sim)
}

check_stable <- function(theta) {
  p <- check_theta(theta, c("alpha", "beta", "c"), real = "beta")
  if (p[["alpha"]] >= 2) stop("alpha must be in (0, 2)", call. = FALSE)
  if (abs(p[["beta"]]) > 1) stop("beta must be in [-1, 1]", call. = FALSE)
  if (p[["alpha"]] == 1 && p[["beta"]] != 0) stop("beta must be 0 when alpha = 1", call. = FALSE)
  p
}

stable_draw <- function(p) {
  alpha <- p[["alpha"]]
  beta <- p[["beta"]]
  c <- p[["c"]]
  one_sided <- alpha < 1 && abs(beta) == 1
  if (alpha == 1) one <- cauchy_draw(c)
  if (alpha == 0.5 && one_sided) one <- function(t_inf, delta, t, t_sup) beta * ig_draw(c^2)(t_inf, abs(delta), t, t_sup)
  special <- alpha == 1 || (alpha == 0.5 && one_sided)
  function(t_inf, delta, t, t_sup, n = 1) {
    if (one_sided && beta * delta < 0) {
      stop("the process is ", if (beta == 1) "increasing: x_B must not be smaller" else "decreasing: x_B must not be larger",
           " than x_A", call. = FALSE)
    }
    if (one_sided && delta == 0) return(matrix(0, n, 2))
    if (special) return(t(replicate(n, one(t_inf, delta, t, t_sup))))
    rstable_bridge(alpha, beta, c * (t - t_inf), c * (t_sup - t), delta, n)
  }
}

# Acceptation-rejet : accroissements à gauche et à droite de t, s1 et s2 = c fois les durées
rstable_bridge <- function(alpha, beta, s1, s2, delta, n) {
  law <- stable_law(alpha, beta)
  lf <- function(x, s) law$logd(x / s^(1 / alpha)) - log(s) / alpha
  m1 <- s1^(1 / alpha) * law$mode
  m2 <- s2^(1 / alpha) * law$mode
  lm <- stable_log_m(function(d) lf(d[1], s1), function(d) lf(d[2], s2), c(m1, delta - m1), c(delta - m2, m2))
  p_accept <- exp(lf(delta, s1 + s2) - lm) / 2
  if (!isTRUE(p_accept > 1e-4)) {
    stop("the increment ", signif(delta, 4), " is almost impossible for these parameters: the bridge cannot be drawn",
         call. = FALSE)
  }
  res <- matrix(numeric(0), ncol = 2)
  while (nrow(res) < n) {
    k <- min(ceiling((n - nrow(res)) / p_accept), 10000)
    left <- stats::runif(k) < 0.5
    y <- ifelse(left, s1, s2)^(1 / alpha) * rstable(k, alpha, beta)
    d <- cbind(ifelse(left, y, delta - y), ifelse(left, delta - y, y))
    l1 <- lf(d[, 1], s1)
    l2 <- lf(d[, 2], s2)
    ok <- log(stats::runif(k)) + lm <= pmin(l1, l2) - log1p(exp(-abs(l1 - l2)))
    res <- rbind(res, d[which(ok), , drop = FALSE])
  }
  res[seq_len(n), , drop = FALSE]
}

# log d'un majorant de sup min(f1, f2), avec f1 et f2 unimodales de modes m1 et m2 : entre les deux modes,
# l'une décroît et l'autre croît, et la borne vient de l'intervalle qui contient leur croisement. Un point est
# le couple c(y, delta - y), pour garder la précision d'un accroissement très petit devant l'autre.
stable_log_m <- function(l1, l2, m1, m2) {
  if (l1(m1) <= l2(m1)) return(l1(m1))
  if (l2(m2) <= l1(m2)) return(l2(m2))
  for (i in 1:200) {
    m <- (m1 + m2) / 2
    if (l1(m) > l2(m)) m1 <- m else m2 <- m
    b <- min(l1(m1), l2(m2))
    if (b - max(l2(m1), l1(m2)) < 0.01) break
  }
  b
}

# Chambers, Mallows et Stuck (1976), pour c = 1 et une durée 1
rstable <- function(n, alpha, beta) {
  theta <- atan(beta * tan(pi * alpha / 2))
  U <- stats::runif(n, -pi / 2, pi / 2)
  E <- stats::rexp(n)
  sin(alpha * U + theta) / (cos(theta) * cos(U))^(1 / alpha) * (cos((1 - alpha) * U - theta) / E)^((1 - alpha) / alpha)
}

# log-densité et mode de X_1 pour c = 1, gardés en mémoire pour chaque (alpha, beta)
stable_laws <- new.env()
stable_law <- function(alpha, beta) {
  key <- paste(format(c(alpha, beta), digits = 17), collapse = " ")
  if (is.null(stable_laws[[key]])) {
    right <- stable_log_half(alpha, beta)
    left <- stable_log_half(alpha, -beta)
    zero <- if (alpha < 1 && abs(beta) == 1) -Inf else right(0)
    logd <- function(x) vapply(x, function(x) if (x > 0) right(x) else if (x < 0) left(-x) else zero, 0)
    x <- c(-exp(seq(log(1e4 + 1e4 / abs(1 - alpha)), -40, length.out = 300)), 0)
    x <- c(x, -rev(x)[-1])
    i <- which.max(logd(x))
    mode <- if (beta == 0) 0 else stats::optimize(logd, x[c(max(i - 1, 1), min(i + 1, length(x)))], maximum = TRUE, tol = 1e-10)$maximum
    stable_laws[[key]] <- list(logd = logd, mode = mode)
  }
  stable_laws[[key]]
}
