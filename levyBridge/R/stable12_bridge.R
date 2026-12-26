#' Stable-1/2 bridge
#'
#' Draws the value at time \eqn{t} of a stable-1/2 subordinator known at two
#' times \eqn{t_A < t < t_B}, from the distribution of the stable-1/2 bridge.
#'
#' @section Model:
#' The stable-1/2 subordinator with parameter \eqn{c > 0} has \eqn{X_0 = 0},
#' independent increments, and \eqn{X_t - X_s} has the density \eqn{f_{t-s}},
#' with
#' \deqn{f_\tau(x) = \frac{c \tau}{\sqrt{2 \pi}\, x^{3/2}}
#'   \exp\Big(-\frac{c^2 \tau^2}{2 x}\Big), \qquad x > 0}
#' (Hoyle, 2010, section 2.8). Its trajectories are increasing.
#'
#' @section Distribution of the bridge:
#' Let \eqn{\Delta = x_B - x_A > 0}, \eqn{\tau_1 = t - t_A},
#' \eqn{\tau_2 = t_B - t} and \eqn{T = \tau_1 + \tau_2}. Given
#' \eqn{X_{t_A} = x_A} and \eqn{X_{t_B} = x_B}, the increment
#' \eqn{Y = X_t - x_A} has the density
#' \deqn{\frac{c\, \tau_1 \tau_2}{\sqrt{2 \pi}\, T}\,
#'   \Big(\frac{\Delta}{y (\Delta - y)}\Big)^{3/2}
#'   \exp\Big(-\frac{c^2 (T y - \tau_1 \Delta)^2}{2 \Delta\, y (\Delta - y)}\Big),
#'   \qquad 0 < y < \Delta.}
#' It is the bridge of the inverse Gaussian process of [ig_bridge()] with
#' \eqn{\eta = c^2}: the two densities \eqn{f_\tau} differ only by the factor
#' \eqn{\exp(\eta \tau / \mu - \eta x / (2 \mu^2))}, which disappears in the
#' bridge. The ratio \eqn{W = Y / (\Delta - Y)} is therefore drawn exactly from
#' one Gaussian and one uniform variable, as in [ig_bridge()], then
#' \eqn{X_t = x_A + \Delta\, W / (1 + W)}. When \eqn{x_B = x_A}, the bridge is
#' constant.
#'
#' @inheritParams gamma_bridge
#' @param theta Vector \eqn{\Theta = (c)} of the parameter of the process, a
#'   numeric vector named `c`, for instance `c(c = 0.5)`.
#'
#' @inherit gamma_bridge return
#'
#' @references
#' Hoyle, A. E. V. (2010). *Information-Based Models for Finance and
#' Insurance*. PhD thesis, Imperial College London. arXiv:1010.0829.
#'
#' Michael, J. R., Schucany, W. R. and Haas, R. W. (1976). Generating random
#' variates using transformations with multiple roots. *The American
#' Statistician*, 30(2), 88-90.\cr
#' \doi{10.1080/00031305.1976.10479147}
#'
#' @seealso [stable12_resampling()]: resampling of trajectories on a regular grid;
#'   [cauchy_bridge()], [stable_bridge()], [nig_bridge()], [ig_bridge()]:
#'   the bridges of the other processes.
#'
#' @examples
#' # 1. One draw of X_2, given X_1 = 3 and X_4 = 6 (c = 0.5)
#' set.seed(1)
#' stable12_bridge(t_A = 1, x_A = 3, t_B = 4, x_B = 6, t = 2, theta = c(c = 0.5))
#'
#' # 2. Many draws: the histogram of the draws and, in red, the density of
#' #    the bridge, f_{t - t_A}(x - x_A) f_{t_B - t}(x_B - x) / f_{t_B - t_A}(x_B - x_A)
#' f <- function(x, s) 0.5 * s / sqrt(2 * pi * x^3) * exp(-(0.5 * s)^2 / (2 * x))
#' dens <- function(x) f(x - 3, 1) * f(6 - x, 2) / f(3, 3)
#' y <- stable12_bridge(1, 3, 4, 6, 2, theta = c(c = 0.5), n = 10000)
#' range(y)
#' hist(y, breaks = 50, freq = FALSE)
#' curve(dens, from = 3.001, to = 5.999, n = 1000, add = TRUE, col = "red")
#'
#' # 3. Equal levels give a constant bridge; a decrease is impossible
#' stable12_bridge(0, 1, 2, 1, 0.5, theta = c(c = 0.5))
#' try(stable12_bridge(0, 2, 2, 1, 0.5, theta = c(c = 0.5)))
#' @export
stable12_bridge <- function(t_A, x_A, t_B, x_B, t, theta, n = 1) {
  p <- check_theta(theta, "c")
  # même pont que le processus inverse gaussien, avec eta = c^2
  bridge_draws(t_A, x_A, t_B, x_B, t, n, ig_draw(p[["c"]]^2), "stable-1/2", increasing = TRUE)
}

#' Stable-1/2 subordinator: resampling on a regular grid
#'
#' Resamples one or several trajectories of a stable-1/2 subordinator
#' onto a regular time grid: each grid point that is not an inspection time is
#' drawn with [stable12_bridge()] between the known levels around it. The grids and
#' the resampling algorithm are described in [levyBridge-package].
#'
#' @inheritParams gamma_resampling
#' @param theta Vector \eqn{\Theta = (c)} of the parameter of the process, a
#'   numeric vector named `c`, for instance `c(c = 0.5)`.
#'
#' @inherit gamma_resampling return
#'
#' @seealso [stable12_bridge()] for the distribution of the bridge,
#'   [levyBridge-package] for the grids and the algorithm, [plot_bridge()].
#'
#' @examplesIf requireNamespace("DegradSim", quietly = TRUE)
#' # 1. One trajectory observed at 11 irregular times
#' t <- c(0, 1.2, 2, 3.8, 5.5, 7.1, 10.4, 12.9, 15.3, 18.7, 22.5)
#' theta <- c(c = 0.5)
#' set.seed(1)
#' x <- DegradSim::sim_stable12(t, c = 0.5)
#' r <- stable12_resampling(x, theta)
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
#' stable12_resampling(x2, theta)[[1]]
#'
#' # Equal observed levels give a constant bridge; a decrease is impossible
#' stable12_resampling(data.frame(t = c(0, 1, 2.5, 3), X = c(0, 1, 1, 2)), theta)[[1]]
#' try(stable12_resampling(data.frame(t = c(0, 1, 2, 3), X = c(0, 2, 1.5, 3)), theta))
#'
#' # 3. Method "ExtBridge": the times have 1 decimal place, so the grid
#' #    0, 0.1, ..., 22.5 contains all of them
#' r3 <- stable12_resampling(x, theta, method = "ExtBridge")
#' attr(r3, "teq")
#' all(t %in% r3[[1]]$t)
#' plot_bridge(r3)
#'
#' # 4. Five trajectories with the same inspection times (a matrix)
#' xm <- DegradSim::sim_stable12(t, c = 0.5, n_traj = 5)
#' head(xm)
#' r4 <- stable12_resampling(xm, theta)
#' attr(r4, "teq")
#' plot_bridge(r4, trajectory = 1:5, same_scale = FALSE)
#'
#' # 5. Three trajectories, each with its own inspection times (a list)
#' plan <- DegradSim::inspection_times("decreasing", n = 10, n_traj = 3,
#'                                     tmax = c(20, 30, 40), digits = 1)
#' xs <- DegradSim::sim_stable12(plan, c = 0.5)
#'
#' # One grid and one step per trajectory
#' attr(stable12_resampling(xs, theta), "teq")
#' attr(stable12_resampling(xs, theta, method = "ExtBridge"), "teq")
#'
#' # The same step for all the trajectories
#' attr(stable12_resampling(xs, theta, method = "ExtBridge", common_step = TRUE), "teq")
#' r5 <- stable12_resampling(xs, theta, method = "MultiBridge")
#' attr(r5, "teq")
#' sapply(r5, nrow)
#' plot_bridge(r5, trajectory = 1:3, same_scale = FALSE)
#'
#' # Option 2: all the trajectories up to 40; beyond its last inspection, each
#' #    one is extended by increments of the process
#' r6 <- stable12_resampling(xs, theta, method = "MultiBridge", option = 2)
#' sapply(r6, nrow)
#' plot_bridge(r6, trajectory = 1:3, same_scale = FALSE)
#'
#' # 6. The bridge values are random: set.seed() makes them reproducible
#' set.seed(2); y1 <- stable12_resampling(x, theta)[[1]]$X
#' set.seed(2); y2 <- stable12_resampling(x, theta)[[1]]$X
#' identical(y1, y2)
#' @export
stable12_resampling <- function(x, theta, method = "Bridge", digits = NULL, common_step = FALSE, option = 1) {
  p <- check_theta(theta, "c")
  sim <- function(s) (p[["c"]] * s / stats::rnorm(1))^2
  bridge_paths(x, method, ig_draw(p[["c"]]^2), "stable-1/2", p, increasing = TRUE, digits = digits,
               common_step = common_step, option = option, sim = sim)
}
