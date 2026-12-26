#' Cauchy bridge
#'
#' Draws the value at time \eqn{t} of a Cauchy process known at two times
#' \eqn{t_A < t < t_B}, from the distribution of the Cauchy bridge.
#'
#' @section Model:
#' The Cauchy process with parameter \eqn{\gamma > 0} has \eqn{X_0 = 0},
#' independent increments and \eqn{X_t - X_s \sim Cauchy(0, \gamma (t - s))}
#' (Hoyle, 2010, section 2.9). Its trajectories are not monotone.
#'
#' @section Distribution of the bridge:
#' Let \eqn{\Delta = x_B - x_A}, \eqn{\tau_1 = t - t_A},
#' \eqn{\tau_2 = t_B - t} and \eqn{T = \tau_1 + \tau_2}. Given
#' \eqn{X_{t_A} = x_A} and \eqn{X_{t_B} = x_B}, the increment
#' \eqn{Y = X_t - x_A} has the density
#' \deqn{\frac{\gamma\, \tau_1 \tau_2}{\pi T}\,
#'   \frac{\Delta^2 + \gamma^2 T^2}{(y^2 + \gamma^2 \tau_1^2)\, ((\Delta - y)^2 + \gamma^2 \tau_2^2)},
#'   \qquad y \in \mathbb{R}.}
#'
#' The Cauchy process is a Brownian motion \eqn{W} taken at the times of an
#' independent stable-1/2 subordinator \eqn{S} with \eqn{c = \gamma}. The bridge
#' is drawn exactly in three steps:
#' 1. the increment of \eqn{S} over \eqn{[t_A, t_B]}, given \eqn{\Delta}, is
#'    \eqn{s = (\Delta^2 + \gamma^2 T^2) / (2 E)}, with \eqn{E} exponential with
#'    mean 1;
#' 2. its part \eqn{s_1} over \eqn{[t_A, t]} is drawn by [stable12_bridge()];
#' 3. \eqn{Y} is drawn from the Brownian bridge,
#'    \eqn{\mathcal{N}(\Delta s_1 / s,\ s_1 (s - s_1) / s)}.
#'
#' @inheritParams gamma_bridge
#' @param theta Vector \eqn{\Theta = (\gamma)} of the parameter of the process, a
#'   numeric vector named `gamma`, for instance `c(gamma = 0.5)`.
#'
#' @inherit gamma_bridge return
#'
#' @references
#' Hoyle, A. E. V. (2010). *Information-Based Models for Finance and
#' Insurance*. PhD thesis, Imperial College London. arXiv:1010.0829.
#'
#' @seealso [cauchy_resampling()]: resampling of trajectories on a regular grid;
#'   [stable12_bridge()], [stable_bridge()], [nig_bridge()]: the bridges
#'   of the other processes.
#'
#' @examples
#' # 1. One draw of X_2, given X_1 = 3 and X_4 = 6 (gamma = 0.5)
#' set.seed(1)
#' cauchy_bridge(t_A = 1, x_A = 3, t_B = 4, x_B = 6, t = 2, theta = c(gamma = 0.5))
#'
#' # 2. Many draws: the histogram of the draws and, in red, the density of the
#' #    bridge. The few values far from the two levels are not drawn
#' f <- function(x, s) dcauchy(x, scale = 0.5 * s)
#' dens <- function(x) f(x - 3, 1) * f(6 - x, 2) / f(3, 3)
#' y <- cauchy_bridge(1, 3, 4, 6, 2, theta = c(gamma = 0.5), n = 10000)
#' z <- y[y > 0 & y < 9]
#' length(z) / length(y)
#' hist(z, breaks = 60, freq = FALSE)
#' curve(dens(x) * length(y) / length(z), n = 1000, add = TRUE, col = "red")
#' @export
cauchy_bridge <- function(t_A, x_A, t_B, x_B, t, theta, n = 1) {
  p <- check_theta(theta, "gamma")
  bridge_draws(t_A, x_A, t_B, x_B, t, n, cauchy_draw(p[["gamma"]]), "Cauchy")
}

#' Cauchy process: resampling on a regular grid
#'
#' Resamples one or several trajectories of a Cauchy process
#' onto a regular time grid: each grid point that is not an inspection time is
#' drawn with [cauchy_bridge()] between the known levels around it. The grids and
#' the resampling algorithm are described in [levyBridge-package].
#'
#' @inheritParams gamma_resampling
#' @param theta Vector \eqn{\Theta = (\gamma)} of the parameter of the process, a
#'   numeric vector named `gamma`, for instance `c(gamma = 0.5)`.
#'
#' @inherit gamma_resampling return
#'
#' @seealso [cauchy_bridge()] for the distribution of the bridge,
#'   [levyBridge-package] for the grids and the algorithm, [plot_bridge()].
#'
#' @examplesIf requireNamespace("DegradSim", quietly = TRUE)
#' # 1. One trajectory observed at 11 irregular times
#' t <- c(0, 1.2, 2, 3.8, 5.5, 7.1, 10.4, 12.9, 15.3, 18.7, 22.5)
#' theta <- c(gamma = 0.5)
#' set.seed(1)
#' x <- DegradSim::sim_cauchy(t, gamma = 0.5)
#' r <- cauchy_resampling(x, theta)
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
#' cauchy_resampling(x2, theta)[[1]]
#'
#' # 3. Method "ExtBridge": the times have 1 decimal place, so the grid
#' #    0, 0.1, ..., 22.5 contains all of them
#' r3 <- cauchy_resampling(x, theta, method = "ExtBridge")
#' attr(r3, "teq")
#' all(t %in% r3[[1]]$t)
#' plot_bridge(r3)
#'
#' # 4. Five trajectories with the same inspection times (a matrix)
#' xm <- DegradSim::sim_cauchy(t, gamma = 0.5, n_traj = 5)
#' head(xm)
#' r4 <- cauchy_resampling(xm, theta)
#' attr(r4, "teq")
#' plot_bridge(r4, trajectory = 1:5, same_scale = FALSE)
#'
#' # 5. Three trajectories, each with its own inspection times (a list)
#' plan <- DegradSim::inspection_times("decreasing", n = 10, n_traj = 3,
#'                                     tmax = c(20, 30, 40), digits = 1)
#' xs <- DegradSim::sim_cauchy(plan, gamma = 0.5)
#'
#' # One grid and one step per trajectory
#' attr(cauchy_resampling(xs, theta), "teq")
#' attr(cauchy_resampling(xs, theta, method = "ExtBridge"), "teq")
#'
#' # The same step for all the trajectories
#' attr(cauchy_resampling(xs, theta, method = "ExtBridge", common_step = TRUE), "teq")
#' r5 <- cauchy_resampling(xs, theta, method = "MultiBridge")
#' attr(r5, "teq")
#' sapply(r5, nrow)
#' plot_bridge(r5, trajectory = 1:3, same_scale = FALSE)
#'
#' # Option 2: all the trajectories up to 40; beyond its last inspection, each
#' #    one is extended by increments of the process
#' r6 <- cauchy_resampling(xs, theta, method = "MultiBridge", option = 2)
#' sapply(r6, nrow)
#' plot_bridge(r6, trajectory = 1:3, same_scale = FALSE)
#'
#' # 6. The bridge values are random: set.seed() makes them reproducible
#' set.seed(2); y1 <- cauchy_resampling(x, theta)[[1]]$X
#' set.seed(2); y2 <- cauchy_resampling(x, theta)[[1]]$X
#' identical(y1, y2)
#' @export
cauchy_resampling <- function(x, theta, method = "Bridge", digits = NULL, common_step = FALSE, option = 1) {
  p <- check_theta(theta, "gamma")
  sim <- function(s) stats::rcauchy(1, scale = p[["gamma"]] * s)
  bridge_paths(x, method, cauchy_draw(p[["gamma"]]), "Cauchy", p, digits = digits,
               common_step = common_step, option = option, sim = sim)
}

# Pont de Cauchy : temps stable-1/2 total, sa part à gauche de t, puis pont brownien
cauchy_draw <- function(gamma) {
  split <- ig_draw(gamma^2)
  function(t_inf, delta, t, t_sup) {
    s <- (delta^2 + gamma^2 * (t_sup - t_inf)^2) / (2 * stats::rexp(1))
    subordinated_draw(delta, s, split(t_inf, s, t, t_sup))
  }
}

# Pont brownien au temps subordonné s = s1 + s2 : accroissements à gauche et à droite
subordinated_draw <- function(delta, s, parts) {
  e <- sqrt(parts[1] * parts[2] / s) * stats::rnorm(1)
  c(parts[1] / s * delta + e, parts[2] / s * delta - e)
}
