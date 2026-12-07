#' Simulation of the gamma process
#'
#' Simulates exactly, at given inspection times, one or several trajectories of
#' a gamma process (a Levy process) or of a time-scaled gamma process, obtained
#' with a time-scaling function \eqn{A}.
#'
#' @section Model:
#' \eqn{\Gamma(k, b)} denotes the gamma distribution with shape \eqn{k > 0} and
#' **rate** \eqn{b > 0} (scale \eqn{1 / b}), of density
#' \eqn{b^k x^{k-1} e^{-bx} / \Gamma(k)}, \eqn{x > 0}.
#'
#' **Gamma process.** Let \eqn{a > 0} and \eqn{b > 0}.
#' The process satisfies \eqn{X_0 = 0}, has independent increments, and for
#' \eqn{0 \le s < t},
#' \deqn{X_t - X_s \sim \Gamma\big(a (t - s),\ b\big).}
#' Then \eqn{E[X_t] = a t / b} and \eqn{Var(X_t) = a t / b^2}. It is a Levy
#' process, increasing and purely made of jumps.
#'
#' **Time-scaled gamma process** (`A` given). With the time-scaling function
#' \eqn{A} defined in [DegradSim-package], \eqn{X_t = Y_{A(t)}}, where \eqn{Y}
#' is the gamma process with \eqn{a = 1} (identifiability, see
#' [DegradSim-package]) and rate \eqn{b}:
#' \deqn{X_t - X_s \sim \Gamma\big(A(t) - A(s),\ b\big),}
#' \eqn{E[X_t] = A(t) / b} and \eqn{Var(X_t) = A(t) / b^2}. This is the
#' gamma process with shape function \eqn{A} of Kahle et al. (2016,
#' chapter 2) and of Cha and Mercier (2019, Example 2). A classical choice is
#' \eqn{A(t) = c\, t^\beta}.
#'
#' @section Exact simulation:
#' Random walk approximation, described in [DegradSim-package]: the
#' increments \eqn{\Delta X_i \sim \Gamma(\Delta_i, b)}, with
#' \eqn{\Delta_i = a (t_i - t_{i-1})} or \eqn{\Delta_i = A(t_i) - A(t_{i-1})},
#' are drawn independently with [stats::rgamma()], then cumulated.
#'
#' With `method = "Bridge"`, the values are drawn by
#' [levyBridge::gamma_bridge()]: see the section Simulation methods of
#' [DegradSim-package].
#'
#' @param t Inspection times. The times of each trajectory must start at 0 and
#'   be strictly increasing. Three forms are accepted:
#'   * a numeric vector: all the trajectories share these times, and their
#'     number is `n_traj`. The column `time` of the result of
#'     [inspection_times()] can be used;
#'   * a list of vectors, one per trajectory, for instance
#'     `list(c(0, 1, 3), c(0, 2, 4, 6))`: each trajectory has its own times
#'     (`n_traj` must then stay 1);
#'   * the data frame returned by [inspection_times()], which gives one
#'     plan per trajectory (`n_traj` must then stay 1).
#' @param a Shape parameter of the gamma process, \eqn{a > 0}: the increment
#'   over a time \eqn{\Delta t} has shape \eqn{a \Delta t}. Not given when `A`
#'   is given (the shape is then \eqn{A(t) - A(s)}).
#' @param b Rate parameter, \eqn{b > 0} (the scale is \eqn{1 / b}).
#' @param A `NULL` (default) for the gamma process, or the time-scaling
#'   function \eqn{A} of the time-scaled process (defined in
#'   [DegradSim-package]): a vectorized R function of `t`, for instance
#'   `function(t) 2 * t^1.5`.
#' @param method Simulation method, described in the section Simulation methods
#'   of [DegradSim-package]: `"RWA"` (random walk approximation, default) or
#'   `"Bridge"` (bridge sampling). The two give the same distribution, but
#'   different trajectories with the same seed. `"Series"` (truncated series
#'   representation) is not currently available and gives an error.
#' @param type Used only with `method = "Series"`, to choose the series
#'   representation; `NULL` (default).
#' @param n_traj Number of trajectories to simulate when `t` is a vector
#'   (default 1), a positive integer. It must stay 1 when `t` is a plan or a
#'   list, which already gives the trajectories: to simulate several
#'   trajectories on the times of a plan, give `plan$time`.
#'
#' @return An object of class `DegradSim`: a matrix (column `t`, then one
#'   column of levels per trajectory) when all the trajectories have the same
#'   inspection times, otherwise a list with one data frame (`t`, `X`) per
#'   trajectory. The model, the parameters and the time-scaling function, if
#'   any, are stored as attributes. The use of the result (a trajectory, its
#'   times and levels, [traj_df()], [plot_traj()]) is described in the
#'   section Getting started of [DegradSim-package].
#'
#'   With `method = "RWA"`, the increments drawn are also kept, exactly as
#'   drawn, in `attr(x, "dx")`: a list with one vector of increments per
#'   trajectory. A level only keeps about 16 significant digits, so that an
#'   increment very small compared with the level (for instance a gamma
#'   increment over a short time step) can be lost when it is added to it,
#'   and found equal to 0 as a difference of levels. [traj_df()] and the
#'   packages `levyBridge` and `levygof` use these exact increments when they
#'   are present. With `method = "Bridge"`, the values are drawn as levels and
#'   there is no such attribute. A modification of the levels (for instance
#'   `x[, 2] <- x[, 2] / 2`) keeps the attribute unchanged: remove it with
#'   `attr(x, "dx") <- NULL`.
#'
#' @references
#' Kahle, W., Mercier, S. and Paroissin, C. (2016). *Degradation Processes in
#' Reliability*. ISTE and Wiley, London. ISBN 978-1-84821-888-8.
#'
#' Cha, J. H. and Mercier, S. (2019). Transformed Lévy processes as
#' state-dependent wear models. *Advances in Applied Probability*, 51(2),
#' 468-486. \doi{10.1017/apr.2019.21}
#'
#' van Noortwijk, J. M. (2009). A survey of the application of gamma processes
#' in maintenance. *Reliability Engineering & System Safety*, 94(1), 2-21.
#' \doi{10.1016/j.ress.2007.03.019}
#'
#' @seealso
#' * [sim_ig()], [sim_wiener()], [sim_vg()], [sim_meixner()]: the other
#'   time-scaled processes;
#' * [plot_traj()], [traj_df()], [inspection_times()], [plot_plan()].
#'
#' @examples
#' # 1. One trajectory with 20 regular inspections up to 100 (step 5)
#' t <- inspection_times("regular", n = 20, tmax = 100)$time
#' set.seed(1)
#' x <- sim_gamma(t, a = 2, b = 3)
#' x
#' plot_traj(x)
#'
#' # 1b. One trajectory with 20 inspections up to 100 whose steps increase
#' #     (inspections less and less frequent)
#' t_inc <- inspection_times("increasing", n = 20, tmax = 100)$time
#' round(diff(t_inc), 2)
#' x <- sim_gamma(t_inc, a = 2, b = 3)
#' plot_traj(x)
#'
#' # 2. Ten trajectories with the same inspection times
#' x <- sim_gamma(t, a = 2, b = 3, n_traj = 10)
#' plot_traj(x)
#'
#' # Same times for all the trajectories: a matrix with the column t,
#' # then one column per trajectory (X1, X2, ...)
#' head(x[, 1:4])
#'
#' # 3. Irregular inspections, more and more frequent over time
#' plan <- inspection_times("decreasing", n = 20, n_traj = 5, tmax = 100)
#' x <- sim_gamma(plan, a = 2, b = 3)
#' plot_traj(x)
#'
#' # 4. Different inspection times for each trajectory: a list of data frames
#' x <- sim_gamma(list(c(0, 1, 3, 6), c(0, 2, 4, 6, 8, 10)), a = 2, b = 3)
#' x[[2]]
#' x[[2]]$X
#'
#' # 5. Time-scaled gamma process (model of Cha and Mercier, 2019, Example 2):
#' #    X_t - X_s ~ Gamma(A(t) - A(s), b), here with A(t) = 2 t^1.5
#' x <- sim_gamma(t, b = 3, A = function(t) 2 * t^1.5, n_traj = 10)
#' x
#' plot_traj(x, "Time-scaled gamma process")
#'
#' # 6. With A(t) = a t, the time-scaled gamma process is the gamma process
#' #    with shape a
#' set.seed(2)
#' y1 <- sim_gamma(t, b = 3, A = function(t) 2 * t)
#' set.seed(2)
#' y2 <- sim_gamma(t, a = 2, b = 3)
#' all.equal(unclass(y1)[, 2], unclass(y2)[, 2])
#'
#' # 7. All the simulated data in a single data frame, with the increments
#' head(traj_df(x))
#' head(traj_df(x, increments = TRUE))
#'
#' # 8. Histogram of the increments, with their density in red. Constant
#' #    step h = 5: the increments are i.i.d. Gamma(a h, b) = Gamma(10, 3)
#' t8 <- inspection_times("regular", n = 20, tmax = 100)$time
#' x <- sim_gamma(t8, a = 2, b = 3, n_traj = 100)
#' dx <- traj_df(x, increments = TRUE)$dX
#' dx <- dx[!is.na(dx)]
#' ggplot2::ggplot(data.frame(dx), ggplot2::aes(dx)) +
#'   ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
#'                           bins = 30, boundary = 0, fill = "grey80", colour = "grey40") +
#'   ggplot2::stat_function(fun = function(y) dgamma(y, shape = 2 * 5, rate = 3),
#'                          colour = "red") +
#'   ggplot2::labs(x = "dX", y = "Density", title = "Increments of the gamma process")
#'
#' # 9. Bridge sampling: one trajectory. The printed result gives the method
#' x <- sim_gamma(t, a = 2, b = 3, method = "Bridge")
#' x
#' plot_traj(x)
#'
#' # 10. Bridge sampling: ten trajectories with the same inspection times
#' x <- sim_gamma(t, a = 2, b = 3, n_traj = 10, method = "Bridge")
#' plot_traj(x)
#' head(x[, 1:4])
#'
#' # 11. Bridge sampling: irregular inspections, the same as above
#' x <- sim_gamma(plan, a = 2, b = 3, method = "Bridge")
#' plot_traj(x)
#'
#' # 12. Bridge sampling: all the simulated data in a single data frame, with the increments
#' head(traj_df(x, increments = TRUE))
#'
#' # 13. Bridge sampling: different inspection times for each trajectory
#' x <- sim_gamma(list(c(0, 1, 3, 6), c(0, 2, 4, 6, 8, 10)), a = 2, b = 3,
#'                method = "Bridge")
#' x[[2]]
#'
#' # 14. Bridge sampling: histogram of the increments, with the same density as above
#' x <- sim_gamma(t8, a = 2, b = 3, n_traj = 100, method = "Bridge")
#' dx <- traj_df(x, increments = TRUE)$dX
#' dx <- dx[!is.na(dx)]
#' ggplot2::ggplot(data.frame(dx), ggplot2::aes(dx)) +
#'   ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
#'                           bins = 30, boundary = 0, fill = "grey80", colour = "grey40") +
#'   ggplot2::stat_function(fun = function(y) dgamma(y, shape = 2 * 5, rate = 3),
#'                          colour = "red") +
#'   ggplot2::labs(x = "dX", y = "Density", title = "Increments of the gamma process, bridge")
#'
#' # 15. Bridge sampling: time-scaled process with A(t) = 0.2 t^1.5
#' x <- sim_gamma(t8, b = 3, A = function(t) 0.2 * t^1.5, method = "Bridge", n_traj = 5)
#' plot_traj(x)
#' @export
sim_gamma <- function(t, a, b, A = NULL, method = "RWA", type = NULL, n_traj = 1) {
  method <- check_sim_method(method, type, bridge = TRUE)
  if (missing(b) || !is.numeric(b) || length(b) != 1 || !(b > 0)) stop("b must be a positive number")
  if (is.null(A)) {
    if (missing(a)) stop("a is missing: give a (gamma process) or A (time-scaled gamma process)")
    if (!is.numeric(a) || length(a) != 1 || !(a > 0)) stop("a must be a positive number")
    shape <- function(t) a * diff(t)
    model <- "gamma"
    parameters <- c(a = a, b = b)
  } else {
    if (!missing(a)) stop("give a or A, not both: with A, the shape of X_t - X_s is A(t) - A(s) (a = 1)")
    shape <- function(t) time_change(A, t)
    model <- "time-scaled gamma"
    parameters <- c(b = b)
  }
  rwa_path <- function(t) {
    k <- shape(t)
    cumul(stats::rgamma(length(k), shape = k, rate = b))
  }
  one_path <- if (method == "RWA") rwa_path else bridge_one_path(rwa_path, function(t_A, x_A, t_B, x_B, s) {
    levyBridge::gamma_bridge(t_A, x_A, t_B, x_B, s, theta = c(a = if (is.null(A)) a else 1, b = b))
  }, A)
  simulate_paths(t, n_traj, one_path, model, parameters, A, method)
}
