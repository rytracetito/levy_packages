# Tests du subordinateur stable-1/2 : les accroissements suivent la loi de Lévy de position 0.
# w : accroissements divisés par l'estimation du maximum de vraisemblance de l'échelle, w = dx * mean(1 / dx).

# Fonction de répartition F(w) = P(Z^2 >= 1 / w), Z ~ N(0, 1)
pit_levy <- function(w) {
  u <- 1 / sort(w)
  list(F = pmax(stats::pchisq(u, 1, lower.tail = FALSE), 1e-300), S = pmax(stats::pchisq(u, 1), 1e-300))
}

# Kumari et Bhati (2024), rapport de deux estimateurs de l'échelle
levy_KB <- function(w) {
  u <- 1 / w
  sqrt(4 * length(w) / (pi^2 - 4)) * (2 * mean(u) / stats::cov(u, log(u)) - 1)
}

# Lukic et Milosevic (2023), transformée de Laplace, réglage a = 1
levy_LM <- function(w) {
  double <- mean(vapply(w, function(x) mean((1 + (x + w) / 4)^-2.5), 0))
  sqrt(length(w)) * abs(3 * sqrt(pi) / 4 * (mean((1 + w)^-2.5) - double))
}

levy_stats <- list(KS = function(w) stat_ks(pit_levy(w)), CvM = function(w) stat_cvm(pit_levy(w)),
                   AD = function(w) stat_ad(pit_levy(w)), KB = levy_KB, LM = levy_LM)

# Ces statistiques ne changent pas par changement d'échelle : le bootstrap paramétrique simule
# la loi de Lévy d'échelle 1, sous la forme 1 / Z^2. Le test KB est bilatéral, sans valeur critique unique.
boot_levy <- function(dx, tests, B, alpha) {
  st <- levy_stats[tests]
  T_obs <- obs_stats(st, function(f) f(dx * mean(1 / dx)))
  T_boot <- boot_stats(st, B, function() {
    u <- stats::rnorm(length(dx))^2
    vapply(st, function(f) f(mean(u) / u), 0)
  })
  stats::setNames(lapply(seq_along(st), function(j) {
    if (inherits(T_obs[[j]], "error")) return(T_obs[[j]])
    r <- boot_result(T_obs[[j]], T_boot[j, ], alpha)
    if (tests[j] == "KB") {
      r$p.value <- min(1, 2 * r$p.value, 2 * boot_pvalue(-T_obs[[j]], -T_boot[j, ]))
      r$cv <- NA_real_
    }
    r
  }), tests)
}
