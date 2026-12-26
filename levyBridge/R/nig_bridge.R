#' Normal inverse Gaussian bridge
#'
#' Draws the value at time \eqn{t} of a normal inverse Gaussian (NIG) process
#' known at two times \eqn{t_A < t < t_B}, from the distribution of the NIG
#' bridge.
#'
#' @section Model:
#' The NIG process with parameters \eqn{0 \le |\beta| < \alpha},
#' \eqn{\delta > 0} and \eqn{\mu} real has \eqn{X_0 = 0}, independent
#' increments and \eqn{X_t - X_s \sim NIG(\alpha, \beta, \delta (t - s), \mu (t - s))}
#' (Barndorff-Nielsen, 1997). With \eqn{\gamma = \sqrt{\alpha^2 - \beta^2}}, it
#' is \eqn{X_t = \mu t + \beta Z_t + W_{Z_t}}, where \eqn{W} is a Brownian motion
#' and \eqn{Z} an independent inverse Gaussian process with
#' \eqn{Z_t - Z_s \sim IG(\delta (t - s) / \gamma, \delta^2 (t - s)^2)} (mean, shape).
#'
#' @section Distribution of the bridge:
#' Let \eqn{\tau_1 = t - t_A}, \eqn{\tau_2 = t_B - t}, \eqn{T = \tau_1 + \tau_2}
#' and \eqn{\Delta = x_B - x_A - \mu T}, the increment without its location. The
#' bridge is drawn exactly in three steps:
#' 1. given \eqn{\Delta}, the increment \eqn{s} of \eqn{Z} over
#'    \eqn{[t_A, t_B]} has a density proportional to
#'    \eqn{s^{-2} \exp(-(\chi / s + \alpha^2 s) / 2)}, \eqn{s > 0}, with
#'    \eqn{\chi = \delta^2 T^2 + \Delta^2}. Its inverse \eqn{u = 1 / s} has the
#'    log-concave density
#'    \deqn{f(u) = \frac{\sqrt{\chi}}{2 \alpha K_1(\alpha \sqrt{\chi})}
#'      \exp\Big(-\frac{\chi u + \alpha^2 / u}{2}\Big), \qquad u > 0,}
#'    of mode \eqn{\alpha / \sqrt{\chi}}, drawn by the rejection method of Devroye
#'    (1986, section VII.2.3) for log-concave densities, with 4 iterations on
#'    average;
#' 2. the part \eqn{s_1} of \eqn{s} over \eqn{[t_A, t]} is drawn by the inverse
#'    Gaussian bridge (Ribeiro and Webber, 2003), see [ig_bridge()];
#' 3. \eqn{X_t - x_A - \mu \tau_1} is drawn from the Brownian bridge,
#'    \eqn{\mathcal{N}(\Delta s_1 / s,\ s_1 (s - s_1) / s)}.
#'
#' The distribution of the bridge does not depend on \eqn{\beta}.
#'
#' @inheritParams gamma_bridge
#' @param theta Vector \eqn{\Theta = (\alpha, \beta, \delta, \mu)} of the
#'   parameters of the process, a numeric vector named `alpha`, `beta`, `delta`
#'   and `mu`. The bridge does not use `beta`.
#'
#' @inherit gamma_bridge return
#'
#' @references
#' Barndorff-Nielsen, O. E. (1997). Normal inverse Gaussian distributions and
#' stochastic volatility modelling. *Scandinavian Journal of Statistics*,
#' 24(1), 1-13. \doi{10.1111/1467-9469.00045}
#'
#' Devroye, L. (1986). *Non-Uniform Random Variate Generation*. Springer, New
#' York.
#'
#' Ribeiro, C. and Webber, N. (2003). A Monte Carlo method for the normal
#' inverse Gaussian option valuation model using an inverse Gaussian bridge.
#' *Computing in Economics and Finance 2003*, 5.
#'
#' @seealso [nig_resampling()]: resampling of trajectories on a regular grid;
#'   [ig_bridge()], [stable12_bridge()], [cauchy_bridge()],
#'   [stable_bridge()]: the bridges of the other processes.
#'
#' @examples
#' # 1. One draw of X_2, given X_1 = 3 and X_4 = 6
#' theta <- c(alpha = 2, beta = 0.5, delta = 1, mu = 0.2)
#' set.seed(1)
#' nig_bridge(t_A = 1, x_A = 3, t_B = 4, x_B = 6, t = 2, theta = theta)
#'
#' # 2. Many draws: the histogram of the draws and, in red, the density of the bridge
#' f <- function(x, s) {
#'   q <- sqrt(s^2 + (x - 0.2 * s)^2)
#'   2 * s / (pi * q) * besselK(2 * q, 1) * exp(s * sqrt(2^2 - 0.5^2) + 0.5 * (x - 0.2 * s))
#' }
#' dens <- function(x) f(x - 3, 1) * f(6 - x, 2) / f(3, 3)
#' y <- nig_bridge(1, 3, 4, 6, 2, theta = theta, n = 10000)
#' hist(y, breaks = 60, freq = FALSE)
#' curve(dens, n = 1000, add = TRUE, col = "red")
#' @export
nig_bridge <- function(t_A, x_A, t_B, x_B, t, theta, n = 1) {
  p <- check_nig(theta)
  bridge_draws(t_A, x_A, t_B, x_B, t, n, nig_draw(p), "NIG")
}

#' Normal inverse Gaussian process: resampling on a regular grid
#'
#' Resamples one or several trajectories of a normal inverse Gaussian (NIG) process
#' onto a regular time grid: each grid point that is not an inspection time is
#' drawn with [nig_bridge()] between the known levels around it. The grids and
#' the resampling algorithm are described in [levyBridge-package].
#'
#' @inheritParams gamma_resampling
#' @param theta Vector \eqn{\Theta = (\alpha, \beta, \delta, \mu)} of the
#'   parameters of the process, a numeric vector named `alpha`, `beta`, `delta`
#'   and `mu`. The bridge does not use `beta`, which is used by the option 2 of
#'   the method `"MultiBridge"`, to extend the trajectories.
#'
#' @inherit gamma_resampling return
#'
#' @seealso [nig_bridge()] for the distribution of the bridge,
#'   [levyBridge-package] for the grids and the algorithm, [plot_bridge()].
#'
#' @examplesIf requireNamespace("DegradSim", quietly = TRUE)
#' # 1. One trajectory observed at 11 irregular times
#' t <- c(0, 1.2, 2, 3.8, 5.5, 7.1, 10.4, 12.9, 15.3, 18.7, 22.5)
#' theta <- c(alpha = 2, beta = 0.5, delta = 1, mu = 0.2)
#' set.seed(1)
#' x <- DegradSim::sim_nig(t, alpha = 2, beta = 0.5, delta = 1, mu = 0.2)
#' r <- nig_resampling(x, theta)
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
#' nig_resampling(x2, theta)[[1]]
#'
#' # 3. Method "ExtBridge": the times have 1 decimal place, so the grid
#' #    0, 0.1, ..., 22.5 contains all of them
#' r3 <- nig_resampling(x, theta, method = "ExtBridge")
#' attr(r3, "teq")
#' all(t %in% r3[[1]]$t)
#' plot_bridge(r3)
#'
#' # 4. Five trajectories with the same inspection times (a matrix)
#' xm <- DegradSim::sim_nig(t, alpha = 2, beta = 0.5, delta = 1, mu = 0.2, n_traj = 5)
#' head(xm)
#' r4 <- nig_resampling(xm, theta)
#' attr(r4, "teq")
#' plot_bridge(r4, trajectory = 1:5, same_scale = FALSE)
#'
#' # 5. Three trajectories, each with its own inspection times (a list)
#' plan <- DegradSim::inspection_times("decreasing", n = 10, n_traj = 3,
#'                                     tmax = c(20, 30, 40), digits = 1)
#' xs <- DegradSim::sim_nig(plan, alpha = 2, beta = 0.5, delta = 1, mu = 0.2)
#'
#' # One grid and one step per trajectory
#' attr(nig_resampling(xs, theta), "teq")
#' attr(nig_resampling(xs, theta, method = "ExtBridge"), "teq")
#'
#' # The same step for all the trajectories
#' attr(nig_resampling(xs, theta, method = "ExtBridge", common_step = TRUE), "teq")
#' r5 <- nig_resampling(xs, theta, method = "MultiBridge")
#' attr(r5, "teq")
#' sapply(r5, nrow)
#' plot_bridge(r5, trajectory = 1:3, same_scale = FALSE)
#'
#' # Option 2: all the trajectories up to 40; beyond its last inspection, each
#' #    one is extended by increments of the process
#' r6 <- nig_resampling(xs, theta, method = "MultiBridge", option = 2)
#' sapply(r6, nrow)
#' plot_bridge(r6, trajectory = 1:3, same_scale = FALSE)
#'
#' # 6. The bridge values are random: set.seed() makes them reproducible
#' set.seed(2); y1 <- nig_resampling(x, theta)[[1]]$X
#' set.seed(2); y2 <- nig_resampling(x, theta)[[1]]$X
#' identical(y1, y2)
#' @export
nig_resampling <- function(x, theta, method = "Bridge", digits = NULL, common_step = FALSE, option = 1) {
  p <- check_nig(theta)
  gamma <- sqrt(p[["alpha"]]^2 - p[["beta"]]^2)
  sim <- function(s) {
    z <- rig_one(p[["delta"]] * s / gamma, (p[["delta"]] * s)^2)
    p[["mu"]] * s + p[["beta"]] * z + sqrt(z) * stats::rnorm(1)
  }
  bridge_paths(x, method, nig_draw(p), "NIG", p, digits = digits,
               common_step = common_step, option = option, sim = sim)
}

check_nig <- function(theta) {
  p <- check_theta(theta, c("alpha", "beta", "delta", "mu"), real = c("beta", "mu"))
  if (abs(p[["beta"]]) >= p[["alpha"]]) stop("beta must satisfy |beta| < alpha", call. = FALSE)
  p
}

# Pont NIG : temps inverse gaussien total, sa part à gauche de t, puis pont brownien
nig_draw <- function(p) {
  split <- ig_draw(p[["delta"]]^2)
  function(t_inf, delta, t, t_sup) {
    d <- delta - p[["mu"]] * (t_sup - t_inf)
    s <- 1 / rnig_inverse_time(p[["delta"]]^2 * (t_sup - t_inf)^2 + d^2, p[["alpha"]]^2)
    subordinated_draw(d, s, split(t_inf, s, t, t_sup)) + p[["mu"]] * c(t - t_inf, t_sup - t)
  }
}

# Densité proportionnelle à exp(-(chi u + xi / u) / 2) : rejet de Devroye autour du mode, h = densité au mode
rnig_inverse_time <- function(chi, xi) {
  mode <- sqrt(xi / chi)
  h <- sqrt(chi / xi) / (2 * besselK(sqrt(chi * xi), 1, expon.scaled = TRUE))
  repeat {
    v <- stats::runif(1, 0, 2)
    z <- stats::runif(1)
    if (v > 1) {
      z <- z * (v - 1)
      v <- 1 - log(v - 1)
    }
    u <- mode + sample(c(-1, 1), 1) * v / h
    if (u > 0 && z <= exp(-(sqrt(chi * u) - sqrt(xi / u))^2 / 2)) return(u)
  }
}
