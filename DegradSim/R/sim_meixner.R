#' Simulation of the Meixner process
#'
#' Simulates exactly, at given inspection times, one or several trajectories of
#' a Meixner process (a Levy process) or of a time-scaled Meixner process,
#' obtained with a time-scaling function \eqn{A}.
#'
#' @section Model:
#' The \eqn{Meixner(a, b, d, m)} distribution, with \eqn{a > 0},
#' \eqn{b \in ]-\pi, \pi[}, \eqn{d > 0} and \eqn{m} real, has density
#' \deqn{f(x) = \frac{(2 \cos(b/2))^{2d}}{2 a \pi\, \Gamma(2d)}
#'   \exp\Big(\frac{b (x - m)}{a}\Big) \Big|\Gamma\Big(d + i \frac{x - m}{a}\Big)\Big|^2,
#'   \qquad x \in \mathbb{R}.}
#' It is infinitely divisible: the sum of independent \eqn{Meixner(a, b, d_1, m_1)}
#' and \eqn{Meixner(a, b, d_2, m_2)} variables has the
#' \eqn{Meixner(a, b, d_1 + d_2, m_1 + m_2)} distribution.
#'
#' The Meixner process satisfies \eqn{X_0 = 0}, has independent increments,
#' and for \eqn{0 \le s < t},
#' \deqn{X_t - X_s \sim Meixner\big(a, b, d (t - s), m (t - s)\big).}
#' Hence \eqn{E[X_t] = (m + a d \tan(b/2))\, t} and
#' \eqn{Var(X_t) = a^2 d\, t / (2 \cos^2(b/2))}. It is a Levy process whose
#' trajectories are not monotone, purely made of jumps, of infinite
#' variation: \eqn{a} is a scale parameter, \eqn{b} sets the asymmetry,
#' \eqn{d} the shape and \eqn{m} the location.
#'
#' **Time-scaled Meixner process** (`A` given). With the time-scaling
#' function \eqn{A} defined in [DegradSim-package], \eqn{X_t = Y_{A(t)}}, where
#' \eqn{Y} is the Meixner process with \eqn{d = 1} (identifiability, see
#' [DegradSim-package]) and parameters \eqn{a}, \eqn{b}, \eqn{m}:
#' \deqn{X_t - X_s \sim Meixner\big(a, b, A(t) - A(s), m (A(t) - A(s))\big),}
#' \eqn{E[X_t] = (m + a \tan(b/2))\, A(t)} and
#' \eqn{Var(X_t) = a^2 A(t) / (2 \cos^2(b/2))}. A classical choice is
#' \eqn{A(t) = c\, t^\beta}.
#'
#' @section Exact simulation:
#' Random walk approximation, described in [DegradSim-package]: with
#' \eqn{\Delta t_i = t_i - t_{i-1}}, the increments
#' \deqn{\Delta X_i \sim Meixner(a, b, d \Delta t_i, m \Delta t_i)}
#' are drawn independently, then cumulated. For the time-scaled process,
#' \eqn{d = 1} and \eqn{\Delta t_i} is replaced by
#' \eqn{A(t_i) - A(t_{i-1})}; the increment is 0 where this difference is 0. There is no Meixner generator in `stats`: each increment is
#' drawn by numerical inversion of its distribution function (method PINV of
#' the package `Runuran`, built from the exact density, with an error in
#' \eqn{u} of order \eqn{10^{-10}}). One generator is built for each distinct
#' time step \eqn{\Delta t_i} and reused for all the trajectories. The
#' simulation is therefore exact up to this numerical error.
#'
#' With `method = "Bridge"`, the values are drawn by
#' [levyBridge::meixner_bridge()]: see the section Simulation methods of
#' [DegradSim-package]. For the time-scaled process, the bridge is applied at
#' the times \eqn{A(t_i)}, with \eqn{d = 1}.
#'
#' @inheritParams sim_gamma
#' @param a Scale parameter, \eqn{a > 0}.
#' @param b Asymmetry parameter, \eqn{b \in ]-\pi, \pi[}: \eqn{b = 0} gives
#'   symmetric increments, \eqn{b > 0} increments skewed to the right.
#' @param d Shape parameter per unit of time, \eqn{d > 0}. Not given when `A`
#'   is given (then \eqn{d = 1}).
#' @param m Location parameter per unit of time (per unit of \eqn{A(t)} for the
#'   time-scaled process), real.
#' @param A `NULL` (default) for the Meixner process, or the time-scaling
#'   function \eqn{A} of the time-scaled process (defined in
#'   [DegradSim-package]): a vectorized R function of `t`, for instance
#'   `function(t) t^1.5`.
#'
#' @inherit sim_gamma return
#'
#' @references
#' Schoutens, W. (2003). *Lévy Processes in Finance: Pricing Financial
#' Derivatives*. Wiley, Chichester. ISBN 978-0-470-85156-2.
#'
#' Schoutens, W. and Teugels, J. L. (1998). Lévy processes, polynomials and
#' martingales. *Communications in Statistics. Stochastic Models*, 14(1-2),
#' 335-349.
#'
#' Hörmann, W. and Leydold, J. (2003). Continuous random variate generation by
#' fast numerical inversion. *ACM Transactions on Modeling and Computer
#' Simulation*, 13(4), 347-362. \doi{10.1145/945511.945517}
#'
#' @seealso
#' * [sim_gamma()], [sim_wiener()], [sim_ig()], [sim_vg()]: the other
#'   time-scaled processes;
#' * [plot_traj()], [traj_df()], [inspection_times()], [plot_plan()].
#'
#' @examples
#' # 1. One trajectory with 20 regular inspections up to 100 (step 5)
#' t <- inspection_times("regular", n = 20, tmax = 100)$time
#' set.seed(1)
#' x <- sim_meixner(t, a = 1, b = 0.3, d = 1.5, m = 0.2)
#' x
#' plot_traj(x)
#'
#' # 1b. One trajectory with 20 inspections up to 100 whose steps increase
#' #     (inspections less and less frequent)
#' t_inc <- inspection_times("increasing", n = 20, tmax = 100)$time
#' round(diff(t_inc), 2)
#' x <- sim_meixner(t_inc, a = 1, b = 0.3, d = 1.5, m = 0.2)
#' plot_traj(x)
#'
#' # 2. Ten trajectories with the same inspection times
#' x <- sim_meixner(t, a = 1, b = 0.3, d = 1.5, m = 0.2, n_traj = 10)
#' plot_traj(x)
#'
#' # Same times for all the trajectories: a matrix with the column t,
#' # then one column per trajectory (X1, X2, ...)
#' head(x[, 1:4])
#'
#' # 3. Irregular inspections, frequent in the middle of the period
#' plan <- inspection_times("dec-inc", n = 20, n_traj = 5, tmax = 100)
#' x <- sim_meixner(plan, a = 1, b = 0.3, d = 1.5, m = 0.2)
#' plot_traj(x)
#'
#' # 4. Different inspection times for each trajectory: a list of data frames
#' x <- sim_meixner(list(c(0, 1, 3, 6), c(0, 2, 4, 6, 8, 10)), a = 1, b = 0.3, d = 1.5, m = 0.2)
#' x[[2]]
#' x[[2]]$X
#'
#' # 5. Symmetric increments (b = 0) and no drift (m = 0)
#' x <- sim_meixner(t, a = 1, b = 0, d = 1.5, m = 0, n_traj = 10)
#' plot_traj(x, "Symmetric Meixner process")
#'
#' # 6. All the simulated data in a single data frame, with the increments
#' head(traj_df(x))
#' head(traj_df(x, increments = TRUE))
#'
#' # 7. Histogram of the increments, with the density of the increments in red.
#' #    Constant step h = 5: the increments are i.i.d.
#' #    with distribution Meixner(a, b, d h, m h), density from Runuran::ud()
#' t7 <- inspection_times("regular", n = 20, tmax = 100)$time
#' x <- sim_meixner(t7, a = 1, b = 0.3, d = 1.5, m = 0.2, n_traj = 100)
#' dx <- traj_df(x, increments = TRUE)$dX
#' dx <- dx[!is.na(dx)]
#' dist <- Runuran::udmeixner(alpha = 1, beta = 0.3, delta = 1.5 * 5, mu = 0.2 * 5)
#' ggplot2::ggplot(data.frame(dx), ggplot2::aes(dx)) +
#'   ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
#'                           bins = 30, fill = "grey80", colour = "grey40") +
#'   ggplot2::stat_function(fun = function(y) Runuran::ud(dist, y), colour = "red") +
#'   ggplot2::labs(x = "dX", y = "Density", title = "Increments of the Meixner process")
#'
#' # 8. Bridge sampling: one trajectory. The printed result gives the method
#' x <- sim_meixner(t, a = 1, b = 0.3, d = 1.5, m = 0.2, method = "Bridge")
#' x
#' plot_traj(x)
#'
#' # 9. Bridge sampling: ten trajectories with the same inspection times
#' x <- sim_meixner(t, a = 1, b = 0.3, d = 1.5, m = 0.2, n_traj = 10, method = "Bridge")
#' plot_traj(x)
#' head(x[, 1:4])
#'
#' # 10. Bridge sampling: irregular inspections, the same as above
#' x <- sim_meixner(plan, a = 1, b = 0.3, d = 1.5, m = 0.2, method = "Bridge")
#' plot_traj(x)
#'
#' # 11. Bridge sampling: all the simulated data in a single data frame, with the increments
#' head(traj_df(x, increments = TRUE))
#'
#' # 12. Bridge sampling: different inspection times for each trajectory
#' x <- sim_meixner(list(c(0, 1, 3, 6), c(0, 2, 4, 6, 8, 10)), a = 1, b = 0.3, d = 1.5, m = 0.2,
#'                  method = "Bridge")
#' x[[2]]
#'
#' # 13. Bridge sampling: symmetric increments (b = 0) and no drift (m = 0)
#' x <- sim_meixner(t, a = 1, b = 0, d = 1.5, m = 0, n_traj = 10, method = "Bridge")
#' plot_traj(x, "Symmetric Meixner process, bridge")
#'
#' # 14. Bridge sampling: histogram of the increments, with the same density as above
#' x <- sim_meixner(t7, a = 1, b = 0.3, d = 1.5, m = 0.2, n_traj = 100, method = "Bridge")
#' dx <- traj_df(x, increments = TRUE)$dX
#' dx <- dx[!is.na(dx)]
#' dist <- Runuran::udmeixner(alpha = 1, beta = 0.3, delta = 1.5 * 5, mu = 0.2 * 5)
#' ggplot2::ggplot(data.frame(dx), ggplot2::aes(dx)) +
#'   ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
#'                           bins = 30, fill = "grey80", colour = "grey40") +
#'   ggplot2::stat_function(fun = function(y) Runuran::ud(dist, y), colour = "red") +
#'   ggplot2::labs(x = "dX", y = "Density", title = "Increments of the Meixner process, bridge")
#'
#' # 15. Time-scaled Meixner process X_t = Y_{A(t)}, Y with d = 1:
#' #     concave A(t) = t^0.5 and convex A(t) = t^1.5
#' x <- sim_meixner(t, a = 1, b = 0.3, m = 0.2, A = function(t) t^0.5, n_traj = 10)
#' x
#' plot_traj(x, "Time-scaled Meixner process, A(t) = t^0.5")
#' x <- sim_meixner(t, a = 1, b = 0.3, m = 0.2, A = function(t) t^1.5, n_traj = 10)
#' plot_traj(x, "Time-scaled Meixner process, A(t) = t^1.5")
#'
#' # 16. With A(t) = c t, the time-scaled process is the Meixner process with
#' #     d = c and location c m (here c = 1.5)
#' set.seed(2)
#' y1 <- sim_meixner(t, a = 1, b = 0.3, m = 0.2, A = function(t) 1.5 * t)
#' set.seed(2)
#' y2 <- sim_meixner(t, a = 1, b = 0.3, d = 1.5, m = 1.5 * 0.2)
#' all.equal(unclass(y1)[, 2], unclass(y2)[, 2])
#'
#' # 17. Histogram of the increments between t7[11] = 50 and t7[12] = 55,
#' #     A(t) = t^1.5, with their density in red: Meixner(a, b, h, m h),
#' #     h = A(t7[12]) - A(t7[11])
#' A <- function(t) t^1.5
#' h <- A(t7[12]) - A(t7[11])
#' x <- sim_meixner(t7, a = 1, b = 0.3, m = 0.2, A = A, n_traj = 2000)
#' dx <- unclass(x)[12, -1] - unclass(x)[11, -1]
#' dist <- Runuran::udmeixner(alpha = 1, beta = 0.3, delta = h, mu = 0.2 * h)
#' ggplot2::ggplot(data.frame(dx), ggplot2::aes(dx)) +
#'   ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
#'                           bins = 40, fill = "grey80", colour = "grey40") +
#'   ggplot2::stat_function(fun = function(y) Runuran::ud(dist, y), colour = "red") +
#'   ggplot2::labs(x = "dX", y = "Density", title = "Increments of the time-scaled Meixner process")
#'
#' # 18. Bridge sampling: time-scaled process with A(t) = t^1.5
#' x <- sim_meixner(t7, a = 1, b = 0.3, m = 0.2, A = A, method = "Bridge", n_traj = 5)
#' plot_traj(x)
#' @export
sim_meixner <- function(t, a, b, d, m, A = NULL, method = "RWA", type = NULL, n_traj = 1) {
  method <- check_sim_method(method, type, bridge = TRUE)
  if (missing(a) || !is.numeric(a) || length(a) != 1 || !(a > 0)) stop("a must be a positive number")
  if (missing(b) || !is.numeric(b) || length(b) != 1 || !(abs(b) < pi)) stop("b must be in (-pi, pi)")
  if (missing(m) || !is.numeric(m) || length(m) != 1 || !is.finite(m)) stop("m must be a real number")
  if (is.null(A)) {
    if (missing(d)) stop("d is missing: give d (Meixner process) or A (time-scaled Meixner process)")
    if (!is.numeric(d) || length(d) != 1 || !(d > 0)) stop("d must be a positive number")
    clock <- function(t) diff(t)
    model <- "Meixner"
    parameters <- c(a = a, b = b, d = d, m = m)
  } else {
    if (!missing(d)) stop("give d or A, not both: with A, X_t - X_s ~ Meixner(a, b, A(t) - A(s), m (A(t) - A(s))) (d = 1)")
    d <- 1
    clock <- function(t) time_change(A, t)
    model <- "time-scaled Meixner"
    parameters <- c(a = a, b = b, m = m)
  }
  generators <- new.env()
  draw <- function(s) {
    key <- format(s, digits = 15)
    if (is.null(generators[[key]])) {
      loi <- Runuran::udmeixner(alpha = a, beta = b, delta = d * s, mu = m * s)
      generators[[key]] <- Runuran::pinvd.new(loi)
    }
    Runuran::ur(generators[[key]], 1)
  }
  rwa_path <- function(t) cumul(vapply(clock(t), function(s) if (s > 0) draw(s) else 0, 0))
  one_path <- if (method == "RWA") rwa_path else bridge_one_path(rwa_path, function(t_A, x_A, t_B, x_B, s) {
    levyBridge::meixner_bridge(t_A, x_A, t_B, x_B, s, theta = c(a = a, b = b, d = d, m = m))
  }, A)
  simulate_paths(t, n_traj, one_path, model, parameters, A, method)
}
