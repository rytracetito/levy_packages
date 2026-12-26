# Tests du processus de Cauchy : les accroissements suivent la loi de Cauchy de position 0.
# w : accroissements divisés par l'estimation du maximum de vraisemblance de l'échelle.

pit_cauchy <- function(w) {
  w <- sort(w)
  list(F = pmax(stats::pcauchy(w), 1e-300), S = pmax(stats::pcauchy(w, lower.tail = FALSE), 1e-300))
}

# Gürtler et Henze (2000), fonction caractéristique, réglage k = 5
cauchy_GH <- function(w) {
  k <- 5
  n <- length(w)
  double <- sum(vapply(w, function(x) sum(k / (k^2 + (x - w)^2)), 0))
  2 / n * double - 4 * sum((1 + k) / ((1 + k)^2 + w^2)) + 2 * n / (2 + k)
}

# Yang (2012), test de l'énergie, exposant s = 1/3
cauchy_energy <- function(w) {
  s <- 1 / 3
  n <- length(w)
  double <- sum(vapply(w, function(x) sum(abs(x - w)^s), 0))
  (2 * sum((1 + w^2)^(s / 2) * cos(s * atan(w))) - n * 2^s) / cos(pi * s / 2) - double / n
}

# Échantillon réduit par le maximum de vraisemblance de la position et de l'échelle (algorithme EM : la loi
# de Cauchy est une loi de Student à 1 degré de liberté)
cauchy_standardize <- function(x) {
  m <- stats::median(x)
  s <- stats::median(abs(x - m))
  if (s == 0) stop("at least half of the increments are equal", call. = FALSE)
  for (i in 1:5000) {
    p <- 1 / (1 + ((x - m) / s)^2)
    m1 <- sum(p * x) / sum(p)
    s1 <- s * sqrt(sum(1 - p) / sum(p))
    fini <- abs(m1 - m) + abs(s1 - s) < 1e-9 * s
    m <- m1
    s <- s1
    if (fini) return((x - m) / s)
  }
  stop("the maximum likelihood estimation of the location and scale did not converge", call. = FALSE)
}

# Ebner, Eid et Klar (2024), caractérisation de Stein, réglage a = 3. Position et échelle estimées, comme dans
# l'article : avec la position fixée à 0, le test perd sa puissance contre les lois symétriques.
cauchy_EEK <- function(w) {
  a <- 3
  w <- cauchy_standardize(w)
  g <- 2 * w / (1 + w^2)
  mean(vapply(seq_along(w), function(j) {
    d <- w[j] - w
    q <- a^2 + d^2
    sum(2 * a * g[j] * g / q - 8 * a * g[j] * d / q^2 + 4 * a * (a^2 - 3 * d^2) / q^3)
  }, 0))
}

cauchy_stats <- list(KS = function(w) stat_ks(pit_cauchy(w)), CvM = function(w) stat_cvm(pit_cauchy(w)),
                     AD = function(w) stat_ad(pit_cauchy(w)), GH = cauchy_GH, Energy = cauchy_energy, EEK = cauchy_EEK)

cauchy_scale <- function(x) {
  p <- suppressWarnings(levyfit::cauchy_mle(levyfit::increments_data(x)))
  if (is.na(p[["gamma"]])) stop(attr(p, "message"), call. = FALSE)
  p[["gamma"]]
}
