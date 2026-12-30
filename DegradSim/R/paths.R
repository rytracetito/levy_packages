as_plans <- function(t, n_traj) {
  if (is.list(t) && !identical(n_traj, 1) && !identical(n_traj, 1L)) {
    stop("n_traj is used only when t is a vector of times: a plan or a list already gives the ",
         "trajectories; give plan$time to simulate n_traj trajectories on the same times", call. = FALSE)
  }
  if (is.data.frame(t)) t <- unname(split(t[[2]], t[[1]]))
  if (!is.list(t)) {
    if (!is.numeric(n_traj) || length(n_traj) != 1 || n_traj < 1 || n_traj != round(n_traj)) {
      stop("n_traj must be a positive integer")
    }
    t <- rep(list(t), n_traj)
  }
  for (tt in t) {
    if (!is.numeric(tt) || length(tt) < 2) stop("each trajectory needs at least two inspection times")
    if (any(!is.finite(tt))) stop("inspection times must be finite numbers (no NA)")
    if (tt[1] != 0) stop("inspection times must start at 0")
    if (any(diff(tt) <= 0)) stop("inspection times must be strictly increasing")
  }
  t
}

# Méthodes de simulation : "RWA" pour tous les processus, "Bridge" pour ceux qui ont un pont dans levyBridge
check_sim_method <- function(method, type, bridge = FALSE) {
  method <- match.arg(method, c("RWA", "Bridge", "Series"))
  if (method == "Series") stop("the method \"Series\" is not currently available", call. = FALSE)
  if (method == "Bridge" && !bridge) stop("no bridge is available for this process: use method = \"RWA\"", call. = FALSE)
  if (!is.null(type)) stop("type is used only with method = \"Series\"", call. = FALSE)
  method
}

# Le point du milieu de la liste est tiré entre ses deux voisins connus ; là où le temps ne change pas, le niveau non plus
bridge_path <- function(t, x_T, bridge) {
  x <- numeric(length(t))
  x[length(t)] <- x_T
  fill <- function(i, j) {
    if (j - i < 2) return(invisible(NULL))
    m <- (i + j) %/% 2
    x[m] <<- if (t[m] == t[i]) x[i] else if (t[m] == t[j]) x[j] else bridge(t[i], x[i], t[j], x[j], t[m])
    fill(i, m)
    fill(m, j)
  }
  fill(1, length(t))
  x
}

# X_T est tiré par la marche aléatoire sur c(0, T), qui donne exactement sa loi
bridge_one_path <- function(rwa_path, bridge, A = NULL) {
  function(t) {
    if (is.null(A)) {
      clock <- t
    } else {
      time_change(A, t)
      clock <- A(t)
    }
    bridge_path(clock, rwa_path(c(0, t[length(t)]))[2], bridge)
  }
}

time_change <- function(A, t) {
  if (!is.function(A)) stop("A must be an R function of t, for instance function(t) t^1.5")
  if (!isTRUE(all.equal(A(0), 0))) stop("A must satisfy A(0) = 0")
  At <- A(t)
  if (!is.numeric(At) || length(At) != length(t)) {
    stop("A must be vectorized: A(t) must return one value per inspection time")
  }
  if (any(!is.finite(At))) stop("A must take finite values at the inspection times")
  dA <- diff(At)
  if (any(dA < 0)) stop("A must be non-decreasing")
  dA
}

# Niveaux à partir des accroissements tirés, qui sont gardés tels quels : un accroissement très petit
# devant le niveau serait arrondi à 0 si on le recalculait comme une différence de niveaux
cumul <- function(dX) structure(c(0, cumsum(dX)), dx = dX)

simulate_paths <- function(t, n_traj, one_path, model, parameters, A = NULL, method = "RWA") {
  plans <- as_plans(t, n_traj)
  same <- all(vapply(plans, function(tt) identical(tt, plans[[1]]), TRUE))
  X <- lapply(plans, one_path)
  dx <- lapply(X, attr, "dx")
  if (same) {
    paths <- cbind(t = plans[[1]], vapply(X, as.numeric, numeric(length(plans[[1]]))))
    colnames(paths) <- c("t", paste0("X", seq_along(plans)))
    class(paths) <- c("DegradSim", "matrix", "array")
  } else {
    paths <- lapply(seq_along(plans), function(k) data.frame(t = plans[[k]], X = as.numeric(X[[k]])))
    class(paths) <- "DegradSim"
  }
  if (!any(vapply(dx, is.null, TRUE))) attr(paths, "dx") <- dx
  attr(paths, "model") <- model
  attr(paths, "parameters") <- parameters
  attr(paths, "method") <- method
  if (!is.null(A)) attr(paths, "A") <- paste(deparse(A), collapse = " ")
  paths
}

as_path_list <- function(x) {
  if (is.matrix(x)) {
    return(lapply(seq_len(ncol(x) - 1) + 1, function(k) data.frame(t = x[, 1], X = x[, k])))
  }
  lapply(seq_along(x), function(k) x[[k]])
}

#' Simulated data as a data frame
#'
#' Gathers the trajectories simulated by a `sim_` function into a single data
#' frame, one row per inspection, ready to be saved, summarized or used by
#' other functions. Optionally adds the time steps and the increments between
#' two consecutive inspections.
#'
#' @param x Result of a simulation function of the package, for instance
#'   [sim_gamma()].
#' @param increments `FALSE` (default) for the levels only; `TRUE` to add the
#'   columns `dt` and `dX`.
#'
#' @return A data frame with one row per inspection and the columns:
#'   * `id`: number of the trajectory (1, 2, ...);
#'   * `t`: inspection time;
#'   * `X`: simulated degradation level at time `t`;
#'   * for a maintained system ([sim_maintained()] or
#'     [sim_random_maintenance()]), `position`: `"inspection"`, `"before"` or
#'     `"after"` a maintenance (and `"final"` for [sim_random_maintenance()]);
#'   * with `increments = TRUE`, also `dt`, the time elapsed since the previous
#'     inspection, and `dX`, the increment of the level since the previous
#'     inspection (`NA` at the first inspection, `t = 0`, of each trajectory).
#'     For a maintained system observed just before and just after a
#'     maintenance, the row `"after"` has `dt = 0` and `dX` equal to the jump.
#'
#' To work on a single trajectory, use `subset(traj_df(x), id == k)`.
#'
#' @seealso [plot_traj()]
#'
#' @examples
#' set.seed(1)
#' x <- sim_gamma(inspection_times("regular", n = 20, tmax = 100)$time, a = 2, b = 3, n_traj = 3)
#' d <- traj_df(x)
#' head(d)
#'
#' # Degradation level of each trajectory at the last inspection
#' d[d$t == 100, ]
#'
#' # Time steps and increments between two inspections
#' head(traj_df(x, increments = TRUE))
#'
#' # Trajectories with different inspection times
#' y <- sim_gamma(list(c(0, 1, 3, 6), c(0, 2, 4, 6, 8)), a = 2, b = 3)
#' traj_df(y, increments = TRUE)
#'
#' # Save the simulated data in a csv file
#' f <- tempfile(fileext = ".csv")
#' write.csv(d, f, row.names = FALSE)
#' @export
traj_df <- function(x, increments = FALSE) {
  paths <- as_path_list(x)
  dx <- attr(x, "dx")
  do.call(rbind, lapply(seq_along(paths), function(i) {
    d <- data.frame(id = i, t = paths[[i]]$t, X = paths[[i]]$X)
    if (!is.null(paths[[i]]$position)) d$position <- paths[[i]]$position
    if (increments) {
      d$dt <- c(NA, diff(d$t))
      d$dX <- c(NA, if (is.null(dx)) diff(d$X) else dx[[i]])
    }
    d
  }))
}

#' Plot simulated trajectories
#'
#' Draws the trajectories simulated by a `sim_` function with `ggplot2`: one
#' grey line per trajectory, with a point at each inspection.
#'
#' For a maintained system ([sim_maintained()] or [sim_random_maintenance()]),
#' the plot also shows:
#' * the maintenance times, as vertical dotted lines;
#' * the simulated trajectory of the maintained system, with its jump at each
#'   maintenance, even when the observation scheme does not observe the level
#'   just before or just after the maintenance;
#' * the observed points, coloured by position: inspection, just before or
#'   just after a maintenance, and final level for [sim_random_maintenance()];
#' * with `underlying = TRUE`, the underlying process (the same system without
#'   maintenance), as grey dashed lines.
#'
#' @param x Result of a simulation function of the package, for instance
#'   [sim_gamma()], [sim_maintained()] or [sim_random_maintenance()].
#' @param title Title of the plot, a character string; by default the name of
#'   the process, for instance `"gamma process"`, followed for a maintained
#'   system by the effect of the maintenance and its parameters.
#' @param underlying For a maintained system only: `TRUE` to add the underlying
#'   process; `FALSE` (default) otherwise.
#'
#' @return A `ggplot` object. It is displayed when printed, and it can be
#'   modified with the usual `ggplot2` functions, added with `+`: for instance
#'   `+ ggplot2::geom_hline(yintercept = 10)` to draw a failure threshold, or
#'   `+ ggplot2::labs(x = "Time (hours)")` to change an axis label.
#'
#' @seealso [traj_df()]
#'
#' @examples
#' set.seed(1)
#' t <- inspection_times("regular", n = 20, tmax = 100)$time
#' x <- sim_wiener(t, mu = 1.5, sigma = 2, n_traj = 5)
#' plot_traj(x)
#'
#' # Custom title
#' plot_traj(x, "Five trajectories of a Wiener process")
#'
#' # Add a failure threshold and change the axis labels
#' plot_traj(x) +
#'   ggplot2::geom_hline(yintercept = 100, linetype = "dashed", colour = "red") +
#'   ggplot2::labs(x = "Time (hours)", y = "Degradation (%)")
#'
#' # Maintained system (see sim_maintained), with the underlying process
#' y <- sim_maintained(t, tau = c(30, 60, 90), rho = 0.6, sim = sim_wiener,
#'                     mu = 1.5, sigma = 2, n_traj = 3)
#' plot_traj(y, underlying = TRUE)
#'
#' # Maintenances of random effect (see sim_random_maintenance)
#' y <- sim_random_maintenance(t, tau = c(30, 60, 90), under = "wiener",
#'                             theta = c(mu = 1.5, sigma = 2),
#'                             effect = "beta", theta_U = c(a = 2, b = 3))
#' plot_traj(y)
#' @export
plot_traj <- function(x, title = NULL, underlying = FALSE) {
  m <- attr(x, "maintenance")
  if (is.null(title)) {
    title <- paste(attr(x, "model"), "process")
    if (!is.null(m$rho)) title <- paste0(title, ", ", m$effect, " maintenance (rho = ", m$rho, ")")
    if (!is.null(m$U)) title <- paste0(title, ", random maintenance, ", effect_label(m))
  }
  d <- traj_df(x)
  if (is.null(m)) {
    if (!isFALSE(underlying)) stop("underlying is used only for a maintained system (sim_maintained)")
    return(ggplot2::ggplot(d, ggplot2::aes(x = t, y = X, group = id)) +
             ggplot2::geom_line(colour = "grey50") +
             ggplot2::geom_point(size = 0.8) +
             ggplot2::labs(title = title, x = "Time", y = "Degradation") +
             ggplot2::theme_minimal())
  }
  u <- attr(x, "underlying")
  y <- do.call(rbind, lapply(seq_along(u), function(k) {
    cbind(id = k, if (is.null(m$U)) maintained_levels(u[[k]], m$tau, m$rho, m$effect) else random_levels(u[[k]], m$tau, m$U[[k]]))
  }))
  p <- ggplot2::ggplot(mapping = ggplot2::aes(x = t, y = X, group = id)) +
    ggplot2::geom_vline(xintercept = m$tau, linetype = "dotted", colour = "grey60")
  if (underlying) {
    p <- p + ggplot2::geom_line(data = traj_df(u), colour = "grey70", linetype = "dashed")
  }
  if (identical(m$scheme, "jumps")) {
    # schéma « jumps » : seuls les sauts sont observés, dessinés en rouge sur la trajectoire non observée
    s <- do.call(rbind, lapply(seq_along(u), function(k) {
      l <- y[y$id == k, ]
      data.frame(id = k, t = m$tau, X = l$X[l$position == "before"], Xend = l$X[l$position == "after"])
    }))
    return(p + ggplot2::geom_path(data = y, colour = "grey70") +
             ggplot2::geom_segment(data = s, ggplot2::aes(xend = t, yend = Xend), colour = "#C51B2A", linewidth = 0.9,
                                   arrow = ggplot2::arrow(length = ggplot2::unit(0.15, "cm"))) +
             ggplot2::labs(title = title, subtitle = "Observed: the jumps only (in red)", x = "Time", y = "Degradation") +
             ggplot2::theme_minimal())
  }
  positions <- c(inspection = "black", before = "#D55E00", after = "#0072B2")
  if (!is.null(m$U)) positions <- c(positions, final = "#009E73")
  p + ggplot2::geom_path(data = y, colour = "grey40") +
    ggplot2::geom_point(data = d, ggplot2::aes(colour = position), size = 1.2) +
    ggplot2::scale_colour_manual(values = positions, breaks = names(positions), name = "Observation") +
    ggplot2::labs(title = title, x = "Time", y = "Degradation") +
    ggplot2::theme_minimal()
}

#' @export
print.DegradSim <- function(x, ...) {
  par <- attr(x, "parameters")
  n <- if (is.matrix(x)) ncol(x) - 1 else length(x)
  cat(n, "simulated trajectory(ies) of the", attr(x, "model"), "process")
  cat(if (is.matrix(x)) ", same inspection times (matrix)\n" else ", own inspection times (list)\n")
  if (length(par) > 0) cat("parameters:", paste(names(par), signif(par, 4), sep = " = ", collapse = ", "), "\n")
  cat("simulation method:", attr(x, "method"), "\n")
  if (!is.null(attr(x, "A"))) cat("time-scaling function: A =", attr(x, "A"), "\n")
  if (!is.null(attr(x, "jumps"))) cat("jumps: rjump =", attr(x, "jumps"), "\n")
  m <- attr(x, "maintenance")
  if (!is.null(m)) {
    cat("maintenance: ", if (is.null(m$U)) paste0(m$effect, ", rho = ", m$rho) else paste("random effect,", effect_label(m)),
        ", observation scheme \"", m$scheme, "\"\n", sep = "")
    cat("maintenance times:", signif(m$tau, 4), "\n")
  }
  cat("\n")
  if (is.matrix(x)) print(utils::head(unclass(x)[, seq_len(min(ncol(x), 6)), drop = FALSE])) else print(utils::head(traj_df(x)))
  invisible(x)
}
