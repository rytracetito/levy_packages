#' Goodness-of-fit tests for an i.i.d. sample of increments
#'
#' Applies goodness-of-fit tests to a sample of increments of a Levy process
#' observed with a constant time step: the increments are then independent
#' and identically distributed. This is the last step of [gof.levy()], also
#' useful alone when the increments are already available (regular
#' inspections, or increments reconstructed by the package `levyBridge`).
#'
#' @param dx Numeric vector of at least 3 increments, all over the same time
#'   step.
#' @param model `"HGP"` (gamma process), `"HWP"` (Wiener process),
#'   `"InvGaus"` (inverse Gaussian process), `"VG"` (variance-gamma process),
#'   `"Meixner"` (Meixner process), `"Stable12"` (stable-1/2 subordinator),
#'   `"Cauchy"` (Cauchy process), `"NIG"` (normal inverse Gaussian process),
#'   `"Stable"` (strictly stable process) or `"StableSub"` (stable subordinator). Upper or
#'   lower case does not matter.
#' @param test Names of the tests to apply; `NULL` (default) applies all the
#'   tests of the model except the slow test BG of the inverse Gaussian
#'   model, see [tests_disponibles()].
#' @param alpha Level of the tests, strictly between 0 and 1.
#' @param B Number of bootstrap replications, for the tests whose p-value or
#'   critical value is computed by parametric bootstrap.
#' @param progress `NULL` (default), or a function `progress(done, total, test)`
#'   called after each bootstrap replication, to follow a long computation:
#'   `done` replications out of `total`, `test` being the name of the test or
#'   tests in progress. The tests that share a bootstrap count `B`
#'   replications together; the test BG counts for one step. The results do
#'   not depend on `progress`.
#'
#' @return A data frame with one row per test and the columns:
#'   * `test`: name of the test;
#'   * `statistic`: value of the test statistic;
#'   * `p.value`: p-value; the test rejects H0 when `p.value <= alpha`,
#'     except the tests HME1, BE, KS, CvM, AD and Watson of the gamma model,
#'     whose decision is the one of `gofgamma` (statistic larger than the
#'     critical value) and may differ from `p.value <= alpha` when the
#'     statistic is very close to the critical value;
#'   * `critical.value`: for the tests whose p-value is computed by
#'     parametric bootstrap, the quantile of order `1 - alpha` of the
#'     bootstrap statistics (H0 is rejected when the statistic exceeds it;
#'     for the test SW of the Wiener model, the quantile of order `alpha`,
#'     H0 being rejected when the statistic is below it); `NA` for the
#'     tests of the inverse Gaussian model, whose bootstrap, as in `gofIG`,
#'     gives only the p-value, and for the two-sided test KB of the stable-1/2
#'     model;
#'   * `decision`: `"reject H0"`, `"do not reject H0"`, or `"not computed"`
#'     when the test failed;
#'   * `message`: reason of a failure or of a certain rejection, `""`
#'     otherwise.
#'
#'   The column `message` is not printed when it is empty for all the tests;
#'   it stays in the data frame. When H0 is rejected for sure (negative or
#'   zero increment under the gamma, inverse Gaussian or stable-1/2 model), `print()`
#'   shows this conclusion in one line; the data frame keeps one row per test.
#'
#' @details
#' The null hypothesis is: the increments are i.i.d. with a distribution of the
#' family of the model (parameters unknown). Under the gamma, inverse
#' Gaussian and stable-1/2 models the increments are positive with probability one: a
#' negative or zero increment is impossible under H0, and all the tests then
#' reject H0 with a p-value 0, without computation.
#'
#' A test that fails (for instance a sample too small for the estimation)
#' does not stop the others: its row has the decision `"not computed"` and
#' the error message.
#'
#' The tests are described in [tests_disponibles()]. The bootstrap tests are
#' random: use [set.seed()] to reproduce a result.
#'
#' A bootstrap replication that cannot be computed is left out, and the p-value
#' and the critical value use the other replications; the column `message`
#' then gives their number. This happens for the gamma model when the shape of
#' the increments is very small (for instance increments over a very short
#' time step): the simulated sample can then contain values rounded to 0.
#'
#' The computing time of the test HME1 of the gamma model grows as the square
#' of the number of increments: with more than 2000 increments a warning is
#' given.
#'
#' @inherit tests_disponibles references
#'
#' @seealso [gof.levy()] for a trajectory or several trajectories,
#'   [tests_disponibles()] for the list of the tests.
#'
#' @examples
#' set.seed(1)
#'
#' # 1. Gamma increments (time step 2, a = 2, b = 3): all the tests of the model
#' dx <- rgamma(40, shape = 2 * 2, rate = 3)
#' test_adequation(dx, "HGP", B = 100)
#'
#' # 2. Some tests only, at level 10 %
#' test_adequation(dx, "HGP", test = c("KS", "AD"), alpha = 0.1, B = 100)
#'
#' # 3. Normal increments: tests of the Wiener model
#' test_adequation(rnorm(50, mean = 1, sd = 2), "HWP")
#'
#' # "KS" is accepted for the Wiener model: it is the Lilliefors test
#' test_adequation(rnorm(50, mean = 1, sd = 2), "HWP", test = c("KS", "AD"))
#'
#' # 4. The same normal increments are negative: the gamma model is rejected for sure
#' test_adequation(rnorm(50), "HGP", test = c("KS", "AD"))
#'
#' # 5. Inverse Gaussian increments
#' dx_ig <- 1 / rgamma(40, 3) # not inverse Gaussian
#' test_adequation(dx_ig, "invgaus", test = c("KS", "AD", "VGE_ratio"), B = 100)
#'
#' # The test BG is slow and is not applied by default: a small sample
#' test_adequation(dx_ig[1:30], "invgaus", test = "BG", B = 50)
#'
#' # 6. Stable-1/2 subordinator (c = 0.5, time step 1): increments (c / Z)^2
#' dx_s <- (0.5 / rnorm(60))^2
#' test_adequation(dx_s, "Stable12", B = 100)
#'
#' # Log-normal increments: not a stable-1/2 subordinator
#' test_adequation(rlnorm(60), "Stable12", B = 100)
#'
#' # 7. Cauchy process (gamma = 0.5, time step 1), then normal increments
#' test_adequation(rcauchy(100, scale = 0.5), "Cauchy", B = 100)
#' test_adequation(rnorm(100), "Cauchy", B = 100)
#'
#' # 8. NIG process (c = 1, theta = 0.5, sigma = 1, time step 1): inverse
#' #    Gaussian subordination of a Brownian motion. Then uniform increments
#' x <- DegradSim::sim_nig(0:60, alpha = sqrt(1.25), beta = 0.5, delta = 1, mu = 0)
#' test_adequation(diff(x[, "X1"]), "NIG", B = 50)
#' test_adequation(runif(60, -1, 1), "NIG", B = 50)
#'
#' \donttest{
#' # 9. Strictly stable process, and stable subordinator (slower)
#' x <- DegradSim::sim_stable(0:60, alpha = 1.5, beta = 0, c = 1)
#' test_adequation(diff(x[, "X1"]), "Stable", B = 50)
#' test_adequation(rgamma(60, 2), "StableSub", B = 50)
#'
#' # 10. Variance-gamma model (slower: estimation and numerical integration
#' #    in each bootstrap replication)
#' g <- rgamma(100, shape = 1, scale = 1)
#' dx_vg <- 0.5 * g + 1.5 * sqrt(g) * rnorm(100)
#' test_adequation(dx_vg, "VG", test = "AD", B = 30)
#'
#' # 11. Meixner model (a = 1, b = 1, d = 0.5, m = 0.2)
#' set.seed(1)
#' gen <- Runuran::pinvd.new(Runuran::udmeixner(alpha = 1, beta = 1, delta = 0.5, mu = 0.2))
#' test_adequation(Runuran::ur(gen, 100), "Meixner", test = c("KS", "AD"), B = 30)
#' }
#' @export
test_adequation <- function(dx, model, test = NULL, alpha = 0.05, B = 200, progress = NULL) {
  model <- model_name(model)
  test <- test_names(test, model)
  check_alpha_B(alpha, B)
  check_progress(progress)
  if (progress_start(progress, progress_units(model, test, B))) on.exit(progress_stop())
  if (!is.numeric(dx) || length(dx) < 3 || !all(is.finite(dx))) {
    stop("dx must contain at least 3 finite numeric increments", call. = FALSE)
  }

  if (model %in% increasing_models && any(dx <= 0)) {
    msg <- paste0(sum(dx <= 0), " negative or zero increment(s): impossible under H0 (increasing process)")
    return(tests_table(do.call(rbind, lapply(test, function(nom) result_row(nom, NA_real_, 0, NA_real_, TRUE, msg)))))
  }
  shared <- shared_tests(dx, model, test, alpha, B)
  tests_table(do.call(rbind, lapply(test, function(nom) one_test(dx, model, nom, alpha, B, shared[[nom]]))))
}

tests_table <- function(d) {
  rownames(d) <- NULL
  structure(d, class = c("levygof_tests", "data.frame"))
}

#' @export
print.levygof_tests <- function(x, ...) {
  d <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  if (all(is.na(d$statistic)) && all(d$p.value %in% 0) && length(unique(d$message)) == 1 && d$message[1] != "") {
    cat(d$message[1], "\n")
    cat("All the tests (", paste(d$test, collapse = ", "), "): reject H0 for sure (p-value = 0)\n", sep = "")
    return(invisible(x))
  }
  if (all(d$message == "")) d$message <- NULL
  print(d, ...)
  invisible(x)
}

result_row <- function(test, stat, p, cv, reject, message) {
  data.frame(test = test, statistic = stat, p.value = p, critical.value = cv,
             decision = if (is.na(reject)) "not computed" else if (reject) "reject H0" else "do not reject H0",
             message = message, stringsAsFactors = FALSE)
}

call_test <- function(dx, model, test, alpha, B) {
  if (model == "HGP" && test == "HME1" && length(dx) > 2000) {
    warning("the computing time of the test ", test, " grows as the square of the number of increments: with ",
            length(dx), " increments, each of the B + 1 evaluations can take minutes", call. = FALSE)
  }
  switch(paste(model, test),
    "HGP HME1"             = ,
    "HGP BE"               = ,
    "HGP KS"               = ,
    "HGP CvM"              = ,
    "HGP AD"               = ,
    "HGP Watson"           = gofgamma_test(dx, test, B, alpha),
    "HGP VGE"              = gof_gamma_vge(dx, B, alpha),
    "InvGaus BG"           = gof_ig_bg(dx, B),
    stop("unknown test ", test, call. = FALSE)
  )
}

gof_ig_bg <- function(dx, B) {
  if (length(dx) > 50) {
    warning("the test BG compares all the pairs of increments: with ", length(dx),
            " increments it can take a very long time; use it with a few dozen increments", call. = FALSE)
  }
  r <- gofIG::test.BG(dx, B = B)
  progress_tick()
  r
}

# Suivi de la progression : la fonction de l'utilisateur est appelée après chaque réplication bootstrap
progress_state <- new.env()

check_progress <- function(progress) {
  if (!is.null(progress) && !is.function(progress)) stop("progress must be NULL or a function", call. = FALSE)
}

# un appel imbriqué (test_adequation appelée par gof.levy) garde le suivi déjà en place
progress_start <- function(fn, total) {
  if (is.null(fn) || !is.null(progress_state$fn)) return(FALSE)
  progress_state$fn <- fn
  progress_state$total <- total
  progress_state$done <- 0
  progress_state$label <- ""
  TRUE
}

progress_stop <- function() progress_state$fn <- NULL

progress_label <- function(label) progress_state$label <- label

progress_tick <- function() {
  if (is.null(progress_state$fn)) return(invisible(NULL))
  progress_state$done <- progress_state$done + 1
  progress_state$fn(progress_state$done, progress_state$total, progress_state$label)
  invisible(NULL)
}

# nombre de pas d'une batterie de tests : B pour le bootstrap commun, B par test à bootstrap propre, 1 pour BG
progress_units <- function(model, test, B) {
  shared <- intersect(test, shared_names(model))
  own <- setdiff(test, shared)
  (if (length(shared)) B else 0) + sum(ifelse(own == "BG", 1, B))
}

# shared : résultat déjà calculé par le bootstrap commun du modèle, s'il y en a un
one_test <- function(dx, model, test, alpha, B, shared = NULL) {
  if (is.null(shared)) progress_label(test)
  r <- if (is.null(shared)) tryCatch(call_test(dx, model, test, alpha, B), error = function(e) e) else shared
  if (inherits(r, "error")) return(result_row(test, NA_real_, NA_real_, NA_real_, NA, conditionMessage(r)))
  stat <- as.numeric(if (!is.null(r$T.value)) r$T.value else r$statistic)[1]
  p <- if (is.null(r$p.value)) NA_real_ else as.numeric(r$p.value)[1]
  cv <- if (is.null(r$cv)) NA_real_ else as.numeric(r$cv)[1]
  # tests de gofgamma : décision de gofgamma (statistique supérieure à la valeur critique)
  reject <- if (is.logical(r$Decision) && length(r$Decision) == 1 && !is.na(r$Decision)) r$Decision
            else if (!is.na(p)) p <= alpha else NA
  result_row(test, stat, p, cv, reject, if (is.null(r$note)) "" else r$note)
}
