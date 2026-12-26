#' Maximum likelihood estimation for the stable-1/2 subordinator
#'
#' Computes the maximum likelihood estimator (MLE) of the parameter \eqn{c} of
#' the stable-1/2 subordinator from one or several trajectories observed at
#' regular or irregular inspection times. The MLE and its exact confidence
#' interval are obtained in closed form.
#'
#' @section Model and data:
#' The stable-1/2 subordinator is an increasing Levy process whose increment
#' over a duration \eqn{\Delta t} has the density
#' \deqn{f_{\Delta t}(x; c) = \frac{c\, \Delta t}{\sqrt{2 \pi}\, x^{3/2}}
#'   \exp\Big(-\frac{c^2 \Delta t^2}{2 x}\Big), \qquad x > 0, \qquad c > 0,}
#' called the Levy distribution. Its mean is infinite. It is the process
#' simulated by `DegradSim::sim_stable12()`. The data are the \eqn{n}
#' increments \eqn{(\Delta t_j, \Delta x_j)}, with \eqn{\Delta x_j > 0} (see the
#' section Notation of [levyfit-package]).
#'
#' @section Maximum likelihood estimator:
#' The log-likelihood is, up to a term which does not depend on \eqn{c},
#' \deqn{\ell(c) = n \ln c - \frac{c^2}{2} \sum_{j=1}^{n} \frac{\Delta t_j^2}{\Delta x_j},}
#' whose unique maximum is
#' \deqn{\hat c = \Big(n \Big/ \sum_{j=1}^{n} \frac{\Delta t_j^2}{\Delta x_j}\Big)^{1/2}.}
#' The variables \eqn{c^2 \Delta t_j^2 / \Delta x_j} are independent and follow
#' the \eqn{\chi^2_1} distribution, so that \eqn{n c^2 / \hat c^2} follows the
#' \eqn{\chi^2_n} distribution, for equal or unequal durations. The confidence
#' interval given with `ci = TRUE` is therefore exact:
#' \deqn{\Big[\hat c \sqrt{q_{(1 - level) / 2} / n},\ \hat c \sqrt{q_{(1 + level) / 2} / n}\Big],}
#' where \eqn{q_p} is the quantile of order \eqn{p} of the \eqn{\chi^2_n}
#' distribution.
#'
#' @inheritParams ig_mle
#' @param ci `FALSE` (default) for the point estimate only; `TRUE` to add the
#'   exact confidence interval given above.
#'
#' @return A named vector with the estimate `c`.
#'
#'   With `ci = TRUE`, a data frame with one row and the columns `parameter`,
#'   `estimate`, `lower` and `upper` (bounds of the confidence interval).
#'
#' @references
#' Kumari, A. and Bhati, D. (2024). Goodness-of-fit test for the one-sided Lévy
#' distribution. *Journal of Applied Statistics*, 51(10), 1961-1975.
#'
#' @seealso [stable_mle()] with `subordinator = TRUE`, when the index
#'   \eqn{\alpha = 1/2} is not known.
#'
#' @examplesIf requireNamespace("DegradSim", quietly = TRUE)
#' # 1. One trajectory inspected every time unit up to 100 (c = 0.5)
#' t <- DegradSim::inspection_times("regular", n = 100, tmax = 100)$time
#' set.seed(1)
#' x <- DegradSim::sim_stable12(t, c = 0.5)
#' stable12_mle(x)
#'
#' # The same trajectory given as two vectors: degradation levels, then times
#' stable12_mle(x[, "X1"], t)
#'
#' # 2. One trajectory with irregular inspections, more and more frequent
#' t <- DegradSim::inspection_times("decreasing", n = 100, tmax = 100)$time
#' x <- DegradSim::sim_stable12(t, c = 0.5)
#' stable12_mle(x)
#'
#' # 3. Ten trajectories with the same inspection times
#' t <- DegradSim::inspection_times("regular", n = 20, tmax = 50)$time
#' x <- DegradSim::sim_stable12(t, c = 0.5, n_traj = 10)
#' stable12_mle(x)
#'
#' # 4. Ten trajectories, each with its own inspection times
#' plan <- DegradSim::inspection_times("increasing", n = 11:20, n_traj = 10, tmax = 50)
#' x <- DegradSim::sim_stable12(plan, c = 0.5)
#' stable12_mle(x)
#'
#' # 5. Estimate with its exact 95 % confidence interval
#' stable12_mle(x, ci = TRUE)
#'
#' # 6. The increments given directly
#' stable12_mle(increments_data(c(0.8, 3.1, 0.2, 12.5), dt = c(1, 2, 0.5, 1)))
#' @export
stable12_mle <- function(x, t = NULL, ci = FALSE, level = 0.95) {
  estimate("stable12", x, t, ci, level)
}

stable12_est <- function(x, t = NULL) {
  d <- increments(x, t)
  if (any(d$dx <= 0)) stop("increments must be strictly positive")
  c(c = sqrt(length(d$dx) / sum(d$dt^2 / d$dx)))
}
