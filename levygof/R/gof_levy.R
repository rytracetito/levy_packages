#' Goodness-of-fit test of a Levy degradation process
#'
#' Tests whether one or several degradation trajectories come from a given
#' Levy process (gamma, Wiener, inverse Gaussian, variance-gamma, Meixner,
#' stable-1/2, Cauchy, normal inverse Gaussian or stable), with unknown parameters. With regular inspections the observed increments
#' are tested; with irregular inspections the parameters are estimated, the
#' trajectories are resampled on a regular grid by stochastic bridges, and
#' the reconstructed increments are tested.
#'
#' @param data The observed trajectories, in one of the formats of the
#'   packages `levyfit` and `levyBridge`:
#'   * one trajectory: a data frame whose first column contains the
#'     inspection times and second column the degradation levels;
#'   * several trajectories, each with its own inspection times: a list of
#'     such data frames;
#'   * several trajectories with the same inspection times: a matrix whose
#'     first column contains the times and the other columns the levels, for
#'     instance the result of a simulation function of `DegradSim`.
#'
#'   The columns are read by position, not by name. The inspection times of
#'   a trajectory must be strictly increasing; they do not have to start at
#'   0 (the first inspection is taken as origin).
#'
#'   The observed increments are the differences of the levels. A level only
#'   keeps about 16 significant digits, so that an increment very small
#'   compared with the level can be found equal to 0, which is impossible
#'   under the gamma, inverse Gaussian and stable-1/2 models. The simulation functions of
#'   `DegradSim` keep the increments exactly as drawn in `attr(data, "dx")`:
#'   when this attribute is present and matches the levels, these exact
#'   increments are used for the check of the sign, the estimation, the
#'   bridges and the tests.
#' @param model `"HGP"` (gamma process), `"HWP"` (Wiener process),
#'   `"InvGaus"` (inverse Gaussian process), `"VG"` (variance-gamma process),
#'   `"Meixner"` (Meixner process), `"Stable12"` (stable-1/2 subordinator),
#'   `"Cauchy"` (Cauchy process), `"NIG"` (normal inverse Gaussian process),
#'   `"Stable"` (strictly stable process) or `"StableSub"` (stable subordinator). Upper or
#'   lower case does not matter.
#' @param test Names of the tests to apply; `NULL` (default) applies all the
#'   tests of the model except the slow test BG of the inverse Gaussian
#'   model, see [tests_disponibles()].
#' @param method Resampling method of the bridges, used with irregular
#'   inspections only (see [levyBridge::levyBridge-package]):
#'   * `"Bridge"` (default, Grall-Maës, 2012): one regular grid per
#'     trajectory, with as many points as observations;
#'   * `"ExtBridge"`: regular grid containing all the inspection times, with a
#'     time step common to all the trajectories;
#'   * `"MultiBridge"`: one regular grid common to all the trajectories, of
#'     step (total observed duration) / (total number of increments), with
#'     about as many points as observations.
#' @param option Used only with `method = "MultiBridge"`: `1` (default) to
#'   resample each trajectory up to its own last inspection, `2` to resample
#'   all the trajectories up to the last inspection time over all of them, the
#'   shorter ones being extended by increments of the process drawn with the
#'   estimated parameters (these values do not come from the data and lower
#'   the power; option 1 is recommended). See the section Resampling methods.
#' @param alpha Level of the tests, strictly between 0 and 1.
#' @param B Number of bootstrap replications of the tests that use a
#'   parametric bootstrap.
#' @param digits Used only with `method = "ExtBridge"`: number of decimal
#'   places of the inspection times (measured from the first inspection),
#'   which sets the step of the grid. `NULL` (default) takes the number of
#'   decimal places of the times, between 0 and 6; for times with more
#'   decimal places, for instance drawn at random, give `digits`: the times
#'   are then truncated to `digits` decimal places, with a warning. See the
#'   section Resampling methods of [levyBridge::levyBridge-package].
#' @param each `TRUE` (default) to test all the trajectories together and
#'   also each trajectory separately; `FALSE` to test only all the
#'   trajectories together, which is much faster when there are many
#'   trajectories or slow tests. All the trajectories are tested together
#'   only when their increments have the same time step (always with
#'   `method = "ExtBridge"` or `"MultiBridge"`, not always with `"Bridge"`);
#'   otherwise each trajectory is tested separately, with a warning when
#'   `each = FALSE`.
#' @param progress `NULL` (default), or a function `progress(done, total, test)`
#'   to follow a long computation. With irregular inspections it is first
#'   called once with `done = 0`, `total = NA` and `test = "bridges"`, before
#'   the bridges; it is then called after each bootstrap replication of all the
#'   tests, `done` replications out of `total`, `test` being the name of the
#'   test or tests in progress (see [test_adequation()]). The results do not
#'   depend on `progress`.
#'
#' @return An object of class `"gof.levy"`, printed by `print()`: a list
#'   with
#'   * `model`, `method` (`NA` when no bridge was used), `alpha`, `B`;
#'   * `trajectories`: number of trajectories;
#'   * `regular`: `TRUE` when all the trajectories are inspected with a
#'     constant time step;
#'   * `out_of_support`: `TRUE` when an observed increment is negative or
#'     zero under an increasing model (gamma, inverse Gaussian, stable-1/2): H0 is then
#'     rejected for sure by all the tests, without computation, and `print()`
#'     shows this conclusion in one line (`results` keeps one row per test);
#'   * `parameters`: maximum likelihood estimates of the parameters of the
#'     process (`NULL` when no bridge was used);
#'   * `steps`: time step of the increments of each trajectory;
#'   * `bridge`: the resampled trajectories (list of data frames with
#'     columns `t` and `X`, on the time scale of the data), or `NULL`;
#'   * `increments`: data frame of the tested increments, with columns `id`
#'     (trajectory), `step` and `dx`;
#'   * `results`: data frame of the tests, with a column `group` (`"all"`
#'     for the test on all the trajectories together, or the number of the
#'     trajectory) followed by the columns of [test_adequation()].
#'
#' @section Method:
#' The null hypothesis H0 is: the trajectories are independent trajectories
#' of the Levy process `model`, with unknown parameters.
#'
#' 1. **Regular inspections** (each trajectory inspected with a constant
#'    time step \eqn{\Delta}): the increments are i.i.d. with the distribution of
#'    \eqn{X_\Delta}; they are tested directly.
#' 2. **Irregular inspections**: the parameters are estimated by maximum
#'    likelihood on all the trajectories (package `levyfit`), then each
#'    trajectory is resampled on a regular grid by exact simulation of the
#'    bridge of the process with these parameters (package `levyBridge`,
#'    method `method`). Under H0 the reconstructed increments are i.i.d. with
#'    the distribution of \eqn{X_{t_{eq}}}, where \eqn{t_{eq}} is the time step of the
#'    grid; they are tested. For the VG model, when the estimation reaches the
#'    Brownian limit (\eqn{\nu} tends to 0, see [tests_disponibles()]), the
#'    bridge is the Wiener bridge with the estimated drift and volatility,
#'    and `parameters` contains `nu = 0`. In the same way, the limits of the
#'    NIG model are noted `c = Inf` (Wiener process) and `sigma = 0` (inverse
#'    Gaussian process), and the Brownian limit of the stable model
#'    `alpha = 2`: the bridge is the one of the limit process.
#' 3. **Gamma, inverse Gaussian, stable-1/2 and stable subordinator models**:
#'    these processes are increasing. A negative or zero observed increment is impossible under
#'    H0, which is then rejected for sure (p-value 0), without estimation
#'    nor bridge.
#'
#' The tests are tests for i.i.d. samples with estimated parameters, see
#' [test_adequation()] and [tests_disponibles()].
#'
#' @section Resampling methods:
#' With irregular inspections, each trajectory is resampled on a regular grid
#' by the package `levyBridge`, with the parameters estimated by `levyfit`. The
#' three methods differ only by the grid. In all of them, the grid is covered
#' from left to right: a grid point equal to an inspection time keeps the
#' observed value, and any other grid point is drawn from the bridge of the
#' process between the last known value on its left (an inspection, or the
#' previous grid point, already drawn) and the next inspection. By the Markov
#' property, the resampled values have the distribution of the process given the
#' observations: under H0 and with the true parameters, the reconstructed
#' increments are i.i.d. with the distribution of \eqn{X_h}, \eqn{h} being the step of
#' the grid.
#'
#' **`"Bridge"`** (Grall-Maës, 2012). Each trajectory \eqn{i} has its own grid
#' \eqn{t'_k = k\, t_{i,max} / m_i}, \eqn{k = 0, \dots, m_i}, where
#' \eqn{t_{i,max}} is its last inspection time and \eqn{m_i} its number of
#' increments: as many points as observations. The steps of two trajectories
#' are generally different, so their reconstructed increments have different
#' distributions: the trajectories are tested one by one.
#'
#' **`"ExtBridge"`**. The inspection times are taken with \eqn{d} decimal
#' places and the step is
#' \deqn{h = 10^{-d}\, \mathrm{gcd}\big(\lfloor 10^d t \rfloor\big),}
#' the gcd being taken over all the inspection times \eqn{t} of all the
#' trajectories, where \eqn{\lfloor u \rfloor} is the largest integer not
#' greater than \eqn{u}. It is the largest step such that every inspection
#' time of every trajectory is a grid point (see the help page
#' [levyBridge::levyBridge-package]). All the observations are kept on the grid, and all the
#' trajectories have the same step: one test on all of them (group `"all"`)
#' in addition to the tests per trajectory. The grid can have many more
#' points than observations.
#'
#' **`"MultiBridge"`**. One grid of Grall-Maës type common to all the
#' trajectories, of step
#' \deqn{h = \frac{t_{1,max} + \dots + t_{n,max}}{m_1 + \dots + m_n},}
#' the total observed duration divided by the total number of increments; the
#' number of reconstructed increments is then about the number of observed
#' increments. For one trajectory, \eqn{h = t_N / N}: "MultiBridge" is the
#' method "Bridge". The grid \eqn{t'_k = k h} does not necessarily contain
#' the inspection times. All the trajectories have the same step: one test on
#' all of them (group `"all"`) in addition to the tests per trajectory.
#' * **`option = 1`** (default, recommended): trajectory \eqn{i} is resampled
#'   on the grid points \eqn{k h \le t_{i,max}}, each one drawn from the bridge
#'   as described above. The end of the trajectory, between its last grid
#'   point and \eqn{t_{i,max}}, is not used. A trajectory shorter than \eqn{h}
#'   gives no reconstructed increment (with a warning).
#' * **`option = 2`**: all the trajectories are resampled up to the last
#'   inspection time over all of them, \eqn{T = \max_i t_{i,max}}, so that they
#'   all have the same number of grid points. The grid ends exactly at
#'   \eqn{T}: the number of steps \eqn{T / h} is rounded to the nearest
#'   integer \eqn{N}, and the step becomes \eqn{h^* = T / N}, close to
#'   \eqn{h}; the grid is \eqn{t'_k = k h^*}, \eqn{k = 0, \dots, N}. Up to \eqn{t_{i,max}}, as in the
#'   option 1; beyond, there is no observation left and no bridge: each new grid value
#'   is the previous one plus an increment of the process drawn with **all**
#'   the parameters estimated by `levyfit` (for instance the rate \eqn{b} of
#'   the gamma process in addition to the shape \eqn{a}), the first one
#'   starting from the last observation \eqn{x_{i,N}}. Under H0 with the true
#'   parameters the pooled sample is still i.i.d., but the extended values do
#'   not come from the data: they follow the fitted null model by construction
#'   and dilute the information of the observations, which lowers the power,
#'   all the more as the trajectories have different durations. Use it only for
#'   trajectories of similar durations.
#'
#' **Which method?** One trajectory: `"Bridge"`, or `"ExtBridge"` to keep all
#' the observations on the grid. Several trajectories with one test on all of
#' them: `"MultiBridge"` (about as many points as observations) or
#' `"ExtBridge"` (grid containing all the inspection times, often many more
#' points). See also [levyBridge::levyBridge-package] for the grids and the
#' bridges.
#'
#' @section Several trajectories:
#' Each trajectory is tested alone (group `1`, `2`, ...). When all the
#' trajectories have the same time step, their increments have the same distribution
#' under H0: they form one i.i.d. sample and are also tested together (group
#' `"all"`). This is always the case with the methods `"ExtBridge"` (step
#' common to all the trajectories, the largest one such that every inspection
#' time of every trajectory is a grid point) and `"MultiBridge"` (one grid
#' common to all the trajectories). With the method `"Bridge"` the step
#' \eqn{t_N / N} of each trajectory is generally different, and the
#' increments of different trajectories are then not tested together: use
#' `"MultiBridge"` or `"ExtBridge"` for one test on all the trajectories.
#'
#' @section Randomness:
#' The bridges and the bootstrap are random: use [set.seed()] before
#' `gof.levy()` to reproduce a result.
#'
#' @references
#' Grall-Maës, E. (2012). Use of the Kolmogorov-Smirnov test for gamma
#' process. *Proceedings of the Institution of Mechanical Engineers, Part O:
#' Journal of Risk and Reliability*, 226(6), 624-634.
#' \doi{10.1177/1748006X12462522}
#'
#' Stute, W., Gonzalez Manteiga, W. and Presedo Quindimil, M. (1993).
#' Bootstrap based goodness-of-fit-tests. *Metrika*, 40, 243-256.
#'
#' The references of each test are given in [tests_disponibles()].
#'
#' @seealso [test_adequation()] for an i.i.d. sample of increments,
#'   [tests_disponibles()] for the list of the tests,
#'   [levyfit::gamma_mle()] for the estimation,
#'   [levyBridge::levyBridge-package] for the bridges.
#'
#' @examples
#' set.seed(1)
#'
#' # 1. One gamma trajectory (a = 2, b = 1) inspected every time unit:
#' #    the observed increments are tested directly, against the true model
#' #    and against the other models
#' t <- DegradSim::inspection_times("regular", n = 100, tmax = 100)$time
#' x <- DegradSim::sim_gamma(t, a = 2, b = 1)
#' gof.levy(x, "HGP", B = 100)
#' gof.levy(x, "HWP", B = 100)
#' gof.levy(x, "InvGaus", B = 100)
#'
#' # 1b. Ten gamma trajectories: with each = FALSE, only all the trajectories
#' #     together are tested, about ten times faster than with each = TRUE
#' x10 <- DegradSim::sim_gamma(t, a = 2, b = 1, n_traj = 10)
#' gof.levy(x10, "HGP", B = 100, each = FALSE)
#'
#' # 2. 400 irregular inspections, more and more frequent (a = 2, b = 1):
#' #    estimation, bridge of the tested model, test. The true model is not
#' #    rejected, the other models are.
#' t2 <- DegradSim::inspection_times("decreasing", n = 400, tmax = 400, digits = 1)$time
#' x2 <- DegradSim::sim_gamma(t2, a = 2, b = 1)
#' res <- gof.levy(x2, "HGP", test = c("KS", "AD"), B = 100)
#' res
#' res$parameters
#' res$results
#' gof.levy(x2, "HWP")
#' gof.levy(x2, "InvGaus", test = c("KS", "AD"), B = 100)
#'
#' # 2b. The same process with only 30 irregular inspections: the bridge fills
#' #     the gaps with the tested model, which reduces the power of the tests.
#' #     Over many simulations, the Wiener model is rejected much less often
#' #     than with the 400 inspections of example 2.
#' t30 <- DegradSim::inspection_times("decreasing", n = 30, tmax = 30, digits = 1)$time
#' x30 <- DegradSim::sim_gamma(t30, a = 2, b = 1)
#' gof.levy(x30, "HWP")
#'
#' # 3. The same trajectory with the method "ExtBridge"
#' gof.levy(x2, "HGP", test = c("KS", "AD"), method = "ExtBridge", B = 100)
#'
#' # 3b. A small shape (a = 2): the reconstructed increments can be tiny but stay positive
#' x4 <- DegradSim::sim_gamma(t2, a = 2, b = 3)
#' gof.levy(x4, "HGP", test = "AD", method = "ExtBridge", B = 100)
#'
#' # 3c. Times that are not rounded have many decimal places: "ExtBridge" needs
#' #     digits, and the times are truncated to 1 decimal place (with a warning)
#' t6 <- DegradSim::inspection_times("decreasing", n = 20, tmax = 40)$time
#' x6 <- DegradSim::sim_gamma(t6, a = 10, b = 5)
#' try(gof.levy(x6, "HGP", test = "AD", method = "ExtBridge", B = 100))
#' gof.levy(x6, "HGP", test = "AD", method = "ExtBridge", B = 100, digits = 1)
#'
#' # 4. Wiener model on the same data as in 2, at level 10 %
#' gof.levy(x2, "hwp", alpha = 0.1)
#'
#' # 5. Three Wiener trajectories (mu = 0.5, sigma = 1.5) with their own
#' #    inspection times, up to 40, 50 and 60 (a list): one test per trajectory;
#' #    their negative increments are impossible for the gamma and inverse
#' #    Gaussian processes
#' plan <- DegradSim::inspection_times("dec-inc", n = 20, n_traj = 3,
#'                                     tmax = c(40, 50, 60), digits = 1)
#' liste <- DegradSim::sim_wiener(plan, mu = 0.5, sigma = 1.5)
#' gof.levy(liste, "HWP", test = c("SW", "AD"))
#' gof.levy(liste, "HGP", B = 100)
#' gof.levy(liste, "InvGaus", B = 100)
#'
#' # 5b. The same trajectories with "ExtBridge": common step, so also one test on all
#' gof.levy(liste, "HWP", test = c("SW", "AD"), method = "ExtBridge")
#'
#' # 5c. "MultiBridge": one common grid of Grall-Maes type, also one test on all
#' gof.levy(liste, "HWP", test = c("SW", "AD"), method = "MultiBridge")
#' gof.levy(liste, "HWP", test = c("SW", "AD"), method = "MultiBridge", option = 2)
#'
#' # 6. Four trajectories with the same irregular inspection times (matrix):
#' #    the grids have the same step, so the increments are also tested together
#' m <- DegradSim::sim_gamma(t2, a = 10, b = 5, n_traj = 4)
#' gof.levy(m, "HGP", test = "AD", B = 100)
#'
#' # 6b. Three trajectories inspected every 2 time units (regular, same step):
#' #     observed increments, one test per trajectory and one on all of them
#' m2 <- DegradSim::sim_gamma(t, a = 2, b = 3, n_traj = 3)
#' gof.levy(m2, "HGP", test = "VGE", B = 50)
#'
#' # 7. Data from another process: H0 is rejected. In 100 simulations of each
#' #    case below, the tests rejected H0 in about 90 % to 100 % of the cases.
#' t100 <- DegradSim::inspection_times("regular", n = 100, tmax = 100)$time
#'
#' # Very skewed gamma data (a = 0.5, b = 1) tested as a Wiener process
#' g <- DegradSim::sim_gamma(t100, a = 0.5, b = 1)
#' gof.levy(g, "HWP", test = c("SW", "AD", "JB"))
#'
#' # Heavy-tailed variance-gamma data (nu = 2) tested as a Wiener process
#' v <- DegradSim::sim_vg(t100, theta = 0.5, sigma = 1.5, nu = 2)
#' gof.levy(v, "HWP", test = c("SW", "AD", "JB"))
#'
#' # Inverse Gaussian data (mu = 1, eta = 0.5) tested as a gamma process
#' w <- DegradSim::sim_ig(t100, mu = 1, eta = 0.5)
#' gof.levy(w, "HGP", test = c("KS", "AD"), B = 100)
#'
#' # 8. A stable-1/2 subordinator (c = 0.5): regular inspections, then the 400
#' #    irregular times of example 2. The levels have a few very large jumps.
#' s <- DegradSim::sim_stable12(t100, c = 0.5)
#' gof.levy(s, "Stable12", B = 100)
#' gof.levy(s, "HGP", test = c("KS", "AD"), B = 100)
#'
#' s2 <- DegradSim::sim_stable12(t2, c = 0.5)
#' gof.levy(s2, "Stable12", B = 100)
#'
#' # Gamma data tested as a stable-1/2 subordinator: H0 is rejected
#' gof.levy(x, "Stable12", B = 100)
#'
#' # 9. A Cauchy process (gamma = 0.5), regular and irregular inspections
#' ch <- DegradSim::sim_cauchy(t100, gamma = 0.5)
#' gof.levy(ch, "Cauchy", B = 100)
#' gof.levy(ch, "HWP", test = c("SW", "AD"), B = 100)
#'
#' ch2 <- DegradSim::sim_cauchy(t2, gamma = 0.5)
#' gof.levy(ch2, "Cauchy", B = 100)
#'
#' # Wiener data without drift tested as a Cauchy process: H0 is rejected
#' gof.levy(DegradSim::sim_wiener(t100, mu = 0, sigma = 1), "Cauchy", B = 100)
#'
#' # 10. A NIG process on irregular inspections
#' t40 <- DegradSim::inspection_times("decreasing", n = 40, tmax = 40, digits = 1)$time
#' ni <- DegradSim::sim_nig(t40, alpha = 1, beta = 0.5, delta = 1, mu = 0)
#' gof.levy(ni, "NIG", B = 50)
#'
#' \donttest{
#' # 11. A strictly stable process and a stable subordinator (slower: each
#' #     bootstrap sample needs a maximum likelihood estimation)
#' st <- DegradSim::sim_stable(t40, alpha = 1.5, beta = 0.5, c = 1)
#' gof.levy(st, "Stable", B = 50)
#'
#' su <- DegradSim::sim_stable(t40, alpha = 0.6, beta = 1, c = 1)
#' gof.levy(su, "StableSub", B = 50)
#' gof.levy(su, "Stable12", B = 100)
#'
#' # 12. Inverse Gaussian (mu = 1, eta = 1) and variance-gamma
#' #    (theta = 0.5, sigma = 1.5, nu = 1) data on the 400 irregular times of
#' #    example 2, tested against several models (slower)
#' ig <- DegradSim::sim_ig(t2, mu = 1, eta = 1)
#' gof.levy(ig, "InvGaus", test = c("KS", "AD"), B = 100)
#' gof.levy(ig, "HGP", test = c("KS", "AD"), B = 100)
#' gof.levy(ig, "HWP")
#'
#' vg <- DegradSim::sim_vg(t2, theta = 0.5, sigma = 1.5, nu = 1)
#' gof.levy(vg, "VG", test = "AD", B = 50)
#' gof.levy(vg, "HGP", B = 100)
#' gof.levy(vg, "InvGaus", B = 100)
#' gof.levy(vg, "HWP")
#'
#' # 13. Meixner model (a = 1, b = 1, d = 0.5, m = 0.2), regular and irregular
#' #    inspections; with few increments meixner_mle() may give no estimate,
#' #    and the test then stops with a message
#' t_reg <- DegradSim::inspection_times("regular", n = 100, tmax = 100)$time
#' mx <- DegradSim::sim_meixner(t_reg, a = 1, b = 1, d = 0.5, m = 0.2)
#' gof.levy(mx, "Meixner", test = "AD", B = 30)
#' gof.levy(mx, "HWP", B = 100)
#'
#' t3 <- DegradSim::inspection_times("dec-inc", n = 60, tmax = 120, digits = 1)$time
#' mx3 <- DegradSim::sim_meixner(t3, a = 1, b = 1, d = 0.5, m = 0.2)
#' try(gof.levy(mx3, "Meixner", test = "AD", B = 30))
#' }
#' @export
gof.levy <- function(data, model, test = NULL, method = "Bridge", option = 1, alpha = 0.05, B = 200,
                     digits = NULL, each = TRUE, progress = NULL) {
  model <- model_name(model)
  test <- test_names(test, model)
  check_alpha_B(alpha, B)
  if (!isTRUE(each) && !isFALSE(each)) stop("each must be TRUE or FALSE", call. = FALSE)
  check_progress(progress)
  method <- match.arg(method, c("Bridge", "ExtBridge", "MultiBridge"))
  if (!(identical(option, 1) || identical(option, 2) || identical(option, 1L) || identical(option, 2L))) {
    stop("option must be 1 or 2", call. = FALSE)
  }
  traj <- as_trajectories(data)

  dx_obs <- observed_increments(data, traj)
  regular <- all(vapply(traj, function(d) is_regular(d$t), TRUE))
  out_of_support <- model %in% increasing_models && any(unlist(dx_obs) <= 0)
  par <- NULL
  bridge <- NULL

  if (out_of_support) {
    pieces <- list(list(step = NA_real_, dx = unlist(dx_obs)))
  } else if (regular) {
    pieces <- lapply(seq_along(traj), function(k) list(step = diff(traj[[k]]$t)[1], dx = dx_obs[[k]]))
  } else {
    if (!is.null(progress)) progress(0, NA, "bridges")
    par <- estimate_parameters(traj, model, dx_obs)
    r <- bridge_trajectories(traj, model, par, method, option, digits, dx_obs)
    teq <- attr(r, "teq")
    dx <- attr(r, "dx")
    pieces <- lapply(seq_along(r), function(k) list(step = teq[k], dx = dx[[k]]))
    bridge <- lapply(seq_along(r), function(k) data.frame(t = r[[k]]$t + traj[[k]]$t0, X = r[[k]]$X))
    check_zero_increments(unlist(lapply(pieces, `[[`, "dx")), model, method)
  }

  structure(list(model = model,
                 method = if (regular || out_of_support) NA_character_
                          else if (method == "MultiBridge") paste0("MultiBridge, option ", option) else method,
                 alpha = alpha, B = B, trajectories = length(traj), regular = regular, out_of_support = out_of_support,
                 parameters = par, steps = vapply(pieces, `[[`, 0, "step"), bridge = bridge,
                 increments = do.call(rbind, lapply(seq_along(pieces), function(k)
                   data.frame(id = k, step = pieces[[k]]$step, dx = pieces[[k]]$dx))),
                 results = run_tests(pieces, model, test, alpha, B, out_of_support, each, progress)),
            class = "gof.levy")
}

as_trajectories <- function(data) {
  if (is.matrix(data)) {
    if (ncol(data) < 2) stop("the matrix data must have the times in column 1 and the levels in the next columns", call. = FALSE)
    data <- lapply(seq_len(ncol(data) - 1) + 1, function(k) data.frame(t = data[, 1], X = data[, k]))
  }
  if (is.data.frame(data)) data <- list(data)
  if (!is.list(data) || length(data) == 0 || !all(vapply(data, is.data.frame, TRUE))) {
    stop("data must be a data frame (times, levels), a list of such data frames, or a matrix (times, levels...)", call. = FALSE)
  }
  traj <- lapply(seq_along(data), function(k) {
    d <- data[[k]]
    if (ncol(d) < 2) stop("trajectory ", k, ": the data frame must have the times in column 1 and the levels in column 2", call. = FALSE)
    t <- d[[1]]
    x <- d[[2]]
    if (!is.numeric(t) || !is.numeric(x)) stop("trajectory ", k, ": times and levels must be numeric", call. = FALSE)
    if (!all(is.finite(t)) || !all(is.finite(x))) stop("trajectory ", k, ": missing or infinite values", call. = FALSE)
    if (length(t) < 2) stop("trajectory ", k, ": at least two inspections are needed", call. = FALSE)
    if (any(diff(t) <= 0)) stop("trajectory ", k, ": the inspection times must be strictly increasing", call. = FALSE)
    list(t = t - t[1], x = x, t0 = t[1])
  })
  if (sum(vapply(traj, function(d) length(d$t) - 1, 0)) < 4) stop("at least 4 increments are needed", call. = FALSE)
  traj
}

# Accroissements observés : ceux de l'attribut dx des données (accroissements exacts d'une
# simulation de DegradSim) s'ils correspondent aux niveaux, sinon les différences de niveaux
observed_increments <- function(data, traj) {
  dx <- attr(data, "dx")
  ok <- is.list(dx) && length(dx) == length(traj) && all(vapply(seq_along(traj), function(k) {
    d <- dx[[k]]
    lev <- traj[[k]]$x
    is.numeric(d) && length(d) == length(lev) - 1 && all(is.finite(d)) &&
      all(abs(lev[1] + cumsum(d) - lev[-1]) <= 1e-8 * pmax(1, abs(lev[-1])))
  }, TRUE))
  if (ok) dx else lapply(traj, function(d) diff(d$x))
}

is_regular <- function(t) {
  dt <- diff(t)
  all(abs(dt - dt[1]) <= 1e-6 * dt[1])
}

as_data_frames <- function(traj) lapply(traj, function(d) data.frame(t = d$t, X = d$x))

# Estimation sur les accroissements observés (exacts quand la simulation les a fournis)
estimate_parameters <- function(traj, model, dx) {
  d <- levyfit::increments_data(unlist(dx), unlist(lapply(traj, function(tr) diff(tr$t))))
  with_limit <- list(VG = fit_vg, NIG = fit_nig, Stable = fit_stable, StableSub = fit_stable_sub)
  if (model %in% names(with_limit)) {
    return(tryCatch(with_limit[[model]](d), error = function(e) {
      stop("estimation impossible for the model ", model, ", the bridge cannot be built: ", conditionMessage(e), call. = FALSE)
    }))
  }
  p <- suppressWarnings(switch(model,
    HGP     = levyfit::gamma_mle(d),
    HWP     = levyfit::wiener_mle(d),
    InvGaus = levyfit::ig_mle(d),
    Meixner = levyfit::meixner_mle(d),
    Stable12 = levyfit::stable12_mle(d),
    Cauchy = levyfit::cauchy_mle(d)
  ))
  if (anyNA(p)) {
    stop("estimation impossible for the model ", model, ", the bridge cannot be built: ", attr(p, "message"), call. = FALSE)
  }
  switch(model,
    HGP     = p[c("a", "b")],
    HWP     = c(mu = p[["mu"]], sigma = sqrt(p[["sigma2"]])),
    InvGaus = p[c("mu", "eta")],
    Meixner = p[c("a", "b", "d", "m")],
    Stable12 = p["c"],
    Cauchy = p["gamma"]
  )
}

# Avec ExtBridge, pas commun à toutes les trajectoires ; MultiBridge a toujours une grille commune.
# Tous les paramètres sont transmis : l'option 2 de MultiBridge en a besoin pour prolonger les trajectoires.
bridge_trajectories <- function(traj, model, par, method, option = 1, digits = NULL, dx = NULL) {
  d <- as_data_frames(traj)
  attr(d, "dx") <- dx
  cs <- method == "ExtBridge"
  wiener <- function(mu, sigma) levyBridge::wiener_resampling(d, theta = c(mu = mu, sigma = sigma), method = method,
                                                              digits = digits, common_step = cs, option = option)
  # Lois limites du modèle : pont du processus limite
  if (model == "NIG" && is.infinite(par[["c"]])) return(wiener(par[["theta"]], par[["sigma"]]))
  if (model == "Stable" && par[["alpha"]] == 2) return(wiener(0, sqrt(2 * par[["c"]])))
  if (model == "NIG" && par[["sigma"]] == 0) {
    if (par[["theta"]] < 0) stop("all the increments are negative: change the sign of the levels", call. = FALSE)
    model <- "InvGaus"
    par <- c(mu = par[["theta"]], eta = par[["theta"]] * par[["c"]]^2)
  }
  switch(model,
    HGP     = levyBridge::gamma_resampling(d, theta = par, method = method, digits = digits,
                                           common_step = cs, option = option),
    HWP     = levyBridge::wiener_resampling(d, theta = par, method = method, digits = digits,
                                            common_step = cs, option = option),
    InvGaus = levyBridge::ig_resampling(d, theta = par, method = method, digits = digits,
                                        common_step = cs, option = option),
    # nu = 0 : limite brownienne du VG, le pont est celui du Wiener
    VG      = if (par[["nu"]] == 0) {
                wiener(par[["theta"]], par[["sigma"]])
              } else {
                levyBridge::vg_resampling(d, theta = par, method = method, digits = digits,
                                          common_step = cs, option = option)
              },
    Meixner = levyBridge::meixner_resampling(d, theta = par, method = method, digits = digits,
                                             common_step = cs, option = option),
    Stable12 = levyBridge::stable12_resampling(d, theta = par, method = method, digits = digits,
                                               common_step = cs, option = option),
    Cauchy = levyBridge::cauchy_resampling(d, theta = par, method = method, digits = digits,
                                           common_step = cs, option = option),
    NIG = {
      s2 <- par[["sigma"]]^2
      theta <- c(alpha = sqrt(par[["theta"]]^2 + par[["c"]]^2 * s2) / s2, beta = par[["theta"]] / s2,
                 delta = par[["c"]] * par[["sigma"]], mu = 0)
      levyBridge::nig_resampling(d, theta = theta, method = method, digits = digits,
                                 common_step = cs, option = option)
    },
    Stable = ,
    StableSub = levyBridge::stable_resampling(d, theta = par, method = method, digits = digits,
                                              common_step = cs, option = option)
  )
}

# Accroissement reconstruit nul : impossible sous ces modèles (dépassement de capacité extrême)
check_zero_increments <- function(dx, model, method) {
  if (any(dx == 0) && model %in% c(increasing_models, "VG", "Stable")) {
    stop(sum(dx == 0), " reconstructed increment(s) equal to 0 (below the smallest positive number): ",
         "the test cannot be computed", call. = FALSE)
  }
}

run_tests <- function(pieces, model, test, alpha, B, out_of_support, each = TRUE, progress = NULL) {
  safe <- function(dx, group) {
    r <- tryCatch(test_adequation(dx, model, test, alpha, B), error = function(e) e)
    if (inherits(r, "error")) r <- do.call(rbind, lapply(test, function(nom) result_row(nom, NA_real_, NA_real_, NA_real_, NA, conditionMessage(r))))
    cbind(group = group, r, stringsAsFactors = FALSE)
  }
  if (out_of_support) return(safe(pieces[[1]]$dx, "all"))
  steps <- vapply(pieces, `[[`, 0, "step")
  common <- all(abs(steps - steps[1]) <= 1e-8 * steps[1])
  pooled <- length(pieces) > 1 && common
  if (!each && length(pieces) > 1 && !common) {
    warning("the time steps of the trajectories differ, so that they cannot be tested together: ",
            "each trajectory is tested separately (use method = \"ExtBridge\" or \"MultiBridge\" for a common step)",
            call. = FALSE)
  }
  batteries <- (if (pooled) 1 else 0) + (if (each || !pooled) length(pieces) else 0)
  if (progress_start(progress, batteries * progress_units(model, test, B))) on.exit(progress_stop())
  res <- if (each || !pooled) lapply(seq_along(pieces), function(k) safe(pieces[[k]]$dx, as.character(k)))
  if (pooled) res <- c(list(safe(unlist(lapply(pieces, `[[`, "dx")), "all")), res)
  out <- do.call(rbind, res)
  rownames(out) <- NULL
  out
}

#' @export
print.gof.levy <- function(x, ...) {
  n <- length(x$steps)
  cat("\nGoodness-of-fit test of the model", x$model, "\n")
  if (x$out_of_support) {
    r <- x$results
    cat("Trajectories:", x$trajectories, "| Increments:", nrow(x$increments), "| Level:", x$alpha, "\n")
    cat(r$message[1], "\n")
    cat("All the tests (", paste(r$test, collapse = ", "), "): reject H0 for sure (p-value = 0)\n", sep = "")
    return(invisible(x))
  }
  cat("Trajectories:", n,"| Increments tested:", nrow(x$increments), "| Level:", x$alpha, "| B:", x$B, "\n")
  cat("Inspections:",
      if (x$out_of_support) "observed increment <= 0 under an increasing model, H0 rejected for sure"
      else if (x$regular) "regular (observed increments)"
      else paste0("irregular (bridge, method \"", x$method, "\")"), "\n")
  if (!x$out_of_support) {
    st <- signif(unique(x$steps), 4)
    cat("Time step:", if (length(st) <= 4) paste(st, collapse = ", ") else paste("from", min(st), "to", max(st)), "\n")
  }
  if (!is.null(x$parameters)) {
    cat("Estimated parameters of the process:", paste(names(x$parameters), signif(x$parameters, 4), sep = " = ", collapse = ", "), "\n")
    if (x$model == "VG" && x$parameters[["nu"]] == 0) {
      cat("nu = 0: the VG fit reached its Brownian limit, the bridge is a Wiener bridge\n")
    } else if (!is.null(limit_note(x$model, x$parameters))) {
      cat("The bridge is the one of the limit process:", limit_note(x$model, x$parameters), "\n")
    }
  }
  cat("\n")
  r <- x$results
  for (v in c("statistic", "p.value", "critical.value")) r[[v]] <- signif(r[[v]], 4)
  if (all(is.na(r$critical.value))) r$critical.value <- NULL
  if (all(r$message == "")) r$message <- NULL
  if (n == 1) r$group <- NULL
  op <- options(width = max(getOption("width"), 200))
  on.exit(options(op))
  print(r, row.names = FALSE)
  invisible(x)
}
