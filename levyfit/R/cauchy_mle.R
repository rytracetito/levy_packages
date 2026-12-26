#' Maximum likelihood estimation for the Cauchy process
#'
#' Computes the maximum likelihood estimator (MLE) of the parameter
#' \eqn{\gamma} of the symmetric Cauchy process from one or several trajectories
#' observed at regular or irregular inspection times. The MLE is the unique root
#' of a monotone function.
#'
#' @section Model and data:
#' The Cauchy process is the Levy process whose increment over a duration
#' \eqn{\Delta t} has the Cauchy distribution of location 0 and scale
#' \eqn{\gamma \Delta t}:
#' \deqn{f_{\Delta t}(x; \gamma) = \frac{\gamma \Delta t}{\pi (\gamma^2 \Delta t^2 + x^2)}, \qquad \gamma > 0.}
#' It has no mean. It is the process simulated by `DegradSim::sim_cauchy()`. The
#' data are the \eqn{n} increments \eqn{(\Delta t_j, \Delta x_j)} (see the
#' section Notation of [levyfit-package]).
#'
#' @section Maximum likelihood estimator:
#' The derivative of the log-likelihood is zero when
#' \deqn{\sum_{j=1}^{n} \frac{\gamma^2 \Delta t_j^2}{\gamma^2 \Delta t_j^2 + \Delta x_j^2} = \frac{n}{2}.}
#' The left-hand side increases with \eqn{\gamma}, from the number of zero
#' increments to \eqn{n}. The MLE therefore exists and is unique if and only if
#' fewer than half of the increments are zero, which has probability one. It is
#' computed by [stats::uniroot()], between the smallest and the largest nonzero
#' \eqn{|\Delta x_j| / \Delta t_j}. The ratios \eqn{\Delta x_j / \Delta t_j} are
#' i.i.d. Cauchy variables of scale \eqn{\gamma}: the durations play no role in
#' the precision, and the asymptotic variance of \eqn{\hat\gamma} is
#' \eqn{2 \gamma^2 / n}.
#'
#' @inheritParams wiener_mle
#'
#' @return A named vector with the estimate `gamma`.
#'
#'   With `ci = TRUE`, a data frame with one row and the columns `parameter`,
#'   `estimate`, `lower` and `upper` (bounds of the confidence interval). When
#'   the estimator does not exist, the estimate (and bounds) are `NA`, with a
#'   warning.
#'
#' @references
#' Copas, J. B. (1975). On the unimodality of the likelihood for the Cauchy
#' distribution. *Biometrika*, 62(3), 701-704.
#'
#' Haas, G., Bain, L. and Antle, C. (1970). Inferences for the Cauchy
#' distribution based on maximum likelihood estimators. *Biometrika*, 57(2),
#' 403-408.
#'
#' @seealso [stable_mle()], for the other values of the index \eqn{\alpha}.
#'
#' @examplesIf requireNamespace("DegradSim", quietly = TRUE)
#' # 1. One trajectory inspected every time unit up to 100 (gamma = 0.5)
#' t <- DegradSim::inspection_times("regular", n = 100, tmax = 100)$time
#' set.seed(1)
#' x <- DegradSim::sim_cauchy(t, gamma = 0.5)
#' cauchy_mle(x)
#'
#' # The same trajectory given as two vectors: degradation levels, then times
#' cauchy_mle(x[, "X1"], t)
#'
#' # 2. One trajectory with irregular inspections, more and more frequent
#' t <- DegradSim::inspection_times("decreasing", n = 100, tmax = 100)$time
#' x <- DegradSim::sim_cauchy(t, gamma = 0.5)
#' cauchy_mle(x)
#'
#' # 3. Ten trajectories with the same inspection times
#' t <- DegradSim::inspection_times("regular", n = 20, tmax = 50)$time
#' x <- DegradSim::sim_cauchy(t, gamma = 0.5, n_traj = 10)
#' cauchy_mle(x)
#'
#' # 4. Ten trajectories, each with its own inspection times
#' plan <- DegradSim::inspection_times("increasing", n = 11:20, n_traj = 10, tmax = 50)
#' x <- DegradSim::sim_cauchy(plan, gamma = 0.5)
#' cauchy_mle(x)
#'
#' # 5. Estimate with its 95 % confidence interval
#' cauchy_mle(x, ci = TRUE)
#'
#' # 6. The increments given directly
#' cauchy_mle(increments_data(c(0.8, -3.1, 0.2, 1.5), dt = c(1, 2, 0.5, 1)))
#' @export
cauchy_mle <- function(x, t = NULL, ci = FALSE, level = 0.95) {
  estimate("cauchy", x, t, ci, level)
}

cauchy_est <- function(x, t = NULL) {
  d <- increments(x, t)
  r <- abs(d$dx / d$dt)
  if (sum(r == 0) >= length(r) / 2) no_mle("the MLE does not exist: at least half of the increments are zero")
  f <- function(lg) sum(1 / (1 + (r / exp(lg))^2)) - length(r) / 2
  # à gauche et à droite de cet intervalle, f a un signe constant
  z <- log(range(r[r > 0])) + c(-1, 1) * log(length(r) + 1)
  c(gamma = exp(uniroot(f, z, tol = 1e-12)$root))
}
