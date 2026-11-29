#' Maximum likelihood estimation for the Wiener process
#'
#' Computes the maximum likelihood estimator (MLE) of the drift \eqn{\mu} and
#' the variance \eqn{\sigma^2} of the Wiener process
#' \eqn{X_t = \mu t + \sigma B_t}, where \eqn{B} is a standard Brownian motion,
#' from one or several trajectories observed at regular or irregular
#' inspection times. The MLE is
#' obtained in closed form, without numerical optimization.
#'
#' @section Model and data:
#' The increments are independent and
#' \eqn{X_t - X_s \sim \mathcal{N}(\mu (t - s), \sigma^2 (t - s))} for
#' \eqn{s < t} (Kahle, Mercier and Paroissin, 2016, definition 1.11 and
#' equation \[1.3\]); they can be negative. The density of an increment over a
#' duration \eqn{\Delta t} is
#' \deqn{f_{\Delta t}(x; \mu, \sigma^2) = \frac{1}{\sqrt{2 \pi \sigma^2 \Delta t}}
#'   \exp\Big(-\frac{(x - \mu \Delta t)^2}{2 \sigma^2 \Delta t}\Big), \qquad x \in (-\infty, \infty).}
#' The data are the \eqn{n} increments \eqn{(\Delta t_j, \Delta x_j)},
#' \eqn{j = 1, \dots, n}, pooled over the trajectories, with
#' \eqn{T = \sum_{j=1}^{n} \Delta t_j} and \eqn{S = \sum_{j=1}^{n} \Delta x_j}
#' (see the section Notation of [levyfit-package]).
#'
#' @section Likelihood:
#' The increments being independent, the log-likelihood is (Kahle et al.,
#' 2016, equation \[1.14\], with \eqn{x_0 = 0} and \eqn{t_0 = 0})
#' \deqn{\ell(\mu, \sigma^2) = -\frac{n}{2} \ln(2\pi) - \frac{1}{2} \sum_{j=1}^{n} \ln \Delta t_j
#'   - \frac{n}{2} \ln \sigma^2 - \frac{Q(\mu)}{2 \sigma^2},
#'   \qquad Q(\mu) = \sum_{j=1}^{n} \frac{(\Delta x_j - \mu \Delta t_j)^2}{\Delta t_j}.}
#' When the first inspection time is not 0, the first level only serves as the
#' origin of the increments.
#'
#' @section Maximum likelihood estimator:
#' Completing the square gives \eqn{Q(\mu) = T (\mu - \hat\mu)^2 + \hat Q},
#' with
#' \deqn{\hat\mu = \frac{S}{T}, \qquad
#'   \hat Q = Q(\hat\mu) = \sum_{j=1}^{n} \frac{(\Delta x_j - \hat\mu \Delta t_j)^2}{\Delta t_j}.}
#' For every \eqn{\sigma^2}, \eqn{\ell} is therefore maximal in \eqn{\mu} at
#' \eqn{\hat\mu}, which is the mean of the ratios \eqn{\Delta x_j / \Delta t_j}
#' weighted by \eqn{\Delta t_j / T}. It remains to maximize
#' \eqn{-\frac{n}{2} \ln \sigma^2 - \hat Q / (2 \sigma^2)}, which gives
#' \eqn{\hat\sigma^2 = \hat Q / n}. These are the estimators of Kahle et al.
#' (2016, section 1.6.1, equation \[1.19\]). The MLE exists and is unique if and only
#' if \eqn{\hat Q > 0}, that is if the ratios \eqn{\Delta x_j / \Delta t_j} are
#' not all equal, which has probability one as soon as \eqn{n \ge 2}. Otherwise
#' (in particular if \eqn{n = 1}) the likelihood is unbounded and the function
#' returns `NA` with a warning. Numerically, \eqn{\hat Q} is treated as 0 when
#' \eqn{\hat Q \le 10^{-12} \sum_{j=1}^{n} \Delta x_j^2 / \Delta t_j}, because of
#' the rounding errors on the levels; this threshold is a choice of this
#' implementation.
#'
#' Equation \[1.19\] also writes \eqn{\hat\mu} as the sum of the last
#' observed levels divided by the sum of the last inspection times: with one
#' trajectory, \eqn{\hat\mu} only depends on the first and last observations,
#' and the intermediate inspections only bring information on \eqn{\sigma^2}.
#'
#' @section Bias:
#' For \eqn{n \ge 2},
#' \deqn{\hat\mu \sim \mathcal{N}(\mu, \sigma^2 / T), \qquad \hat Q / \sigma^2 \sim \chi^2_{n-1},}
#' and \eqn{\hat\mu} and \eqn{\hat Q} are independent. Indeed, the variables
#' \eqn{(\Delta x_j - \mu \Delta t_j) / (\sigma \sqrt{\Delta t_j})} are i.i.d.
#' \eqn{\mathcal{N}(0, 1)}. An orthogonal rotation whose first coordinate is
#' \eqn{\sqrt{T} (\hat\mu - \mu) / \sigma} leaves them i.i.d., and
#' \eqn{\hat Q / \sigma^2} is the sum of the squares of the other \eqn{n - 1}
#' coordinates. These distributions have the same form as equations (3.10a) and
#' (3.10b) of Whitmore (1995), obtained there for a Wiener process with
#' measurement error and a known ratio of variances.
#'
#' Hence \eqn{\hat\mu} is unbiased and
#' \eqn{E[\hat\sigma^2] = \frac{n - 1}{n} \sigma^2}: \eqn{\hat\sigma^2} is biased
#' downwards. The function also returns its unbiased version
#' \deqn{s^2 = \frac{\hat Q}{n - 1} = \frac{n}{n - 1} \hat\sigma^2.}
#'
#' @param x Degradation levels of one trajectory; or a list of data frames,
#'   one per trajectory, whose first column contains the inspection times and
#'   second column the degradation levels.
#'   The increments can also be given directly, with the function
#'   [increments_data()].
#' @param t Inspection times of the trajectory, strictly increasing. Not used
#'   when `x` is a list.
#' @param ci `FALSE` (default) for the point estimates only; `TRUE` to add
#'   asymptotic confidence intervals, computed as explained in the section
#'   Confidence intervals of [levyfit-package].
#' @param level Confidence level of the intervals, between 0 and 1 (default
#'   0.95). Used only when `ci = TRUE`.
#'
#' @return A named vector with the maximum likelihood estimates
#'   `mu` \eqn{= \hat\mu} and `sigma2` \eqn{= \hat\sigma^2}, and the unbiased
#'   estimate `s2` \eqn{= s^2} of \eqn{\sigma^2}.
#'
#'   With `ci = TRUE`, a data frame with one row per parameter and the columns
#'   `parameter`, `estimate`, `lower` and `upper` (bounds of the confidence
#'   interval). When the estimator does not exist, the estimates (and bounds)
#'   are `NA`, with a warning.
#'
#' @references
#' Kahle, W., Mercier, S. and Paroissin, C. (2016). *Degradation Processes in
#' Reliability*. ISTE and Wiley, London. Definition 1.11, section 1.6.1
#' (equations \[1.3\], \[1.14\] and \[1.19\]).
#'
#' Whitmore, G. A. (1995). Estimating degradation by a Wiener diffusion process
#' subject to measurement error. *Lifetime Data Analysis*, 1, 307-319.
#' Section 3, equations (3.3) to (3.10b).
#'
#' @seealso [gamma_mle()], [ig_mle()], [vg_mle()], [meixner_mle()]
#'
#' @examplesIf requireNamespace("DegradSim", quietly = TRUE)
#' # 1. One trajectory inspected every time unit up to 50 (mu = 0.5, sigma2 = 2.25)
#' t <- DegradSim::inspection_times("regular", n = 50, tmax = 50)$time
#' set.seed(1)
#' x <- DegradSim::sim_wiener(t, mu = 0.5, sigma = 1.5)
#' wiener_mle(x)
#'
#' # The same trajectory given as two vectors: degradation levels, then times
#' wiener_mle(x[, "X1"], t)
#'
#' # 2. One trajectory with irregular inspections, more and more frequent
#' t <- DegradSim::inspection_times("decreasing", n = 50, tmax = 50)$time
#' x <- DegradSim::sim_wiener(t, mu = 0.5, sigma = 1.5)
#' wiener_mle(x)
#'
#' # 3. Ten trajectories with the same inspection times
#' t <- DegradSim::inspection_times("regular", n = 10, tmax = 50)$time
#' x <- DegradSim::sim_wiener(t, mu = 0.5, sigma = 1.5, n_traj = 10)
#' wiener_mle(x)
#'
#' # 4. Ten trajectories, each with its own inspection times
#' plan <- DegradSim::inspection_times("increasing", n = 5:14, n_traj = 10, tmax = 50)
#' x <- DegradSim::sim_wiener(plan, mu = 0.5, sigma = 1.5)
#' wiener_mle(x)
#'
#' # 5. Estimates with 95 % confidence intervals
#' wiener_mle(x, ci = TRUE)
#'
#' # 6. Your own data: a list of data frames, one per trajectory,
#' #    with the times in the first column and the levels in the second
#' liste <- list(data.frame(t = c(0, 10, 20, 30), X = c(0, 4.2, 11.5, 13.9)),
#'               data.frame(t = c(0, 15, 30), X = c(0, 9.1, 12.8)))
#' wiener_mle(liste)
#'
#' # sigma2 is the MLE and s2 its unbiased version: with few increments,
#' # here 3, they differ clearly
#' wiener_mle(c(0, 1.2, 0.7, 2.5), c(0, 1, 2, 3))
#'
#' # The increments given directly
#' dt <- runif(50, 0.5, 2)
#' wiener_mle(increments_data(rnorm(50, 0.5 * dt, 1.5 * sqrt(dt)), dt))
#'
#' # All the ratios dx/dt are equal: the MLE does not exist (warning, NA estimates)
#' wiener_mle(c(0, 1, 2, 3), c(0, 1, 2, 3))
#' @export
wiener_mle <- function(x, t = NULL, ci = FALSE, level = 0.95) {
  estimate("wiener", x, t, ci, level)
}

wiener_est <- function(x, t = NULL) {
  d <- increments(x, t)
  dt <- d$dt
  dx <- d$dx

  m <- length(dx)
  mu <- sum(dx) / sum(dt)
  Q <- sum((dx - mu * dt)^2 / dt)
  if (m < 2 || Q <= 1e-12 * sum(dx^2 / dt)) no_mle("the MLE does not exist: all speeds dx/dt are equal")

  c(mu = mu, sigma2 = Q / m, s2 = Q / (m - 1))
}
