# =============================================================================
# REGEL FUER DIE ARBEITSPUNKTE AUS DEN KALIBRIERGITTERN
# -----------------------------------------------------------------------------
# Unter allen Einstellungen, die alle Feldbaeume treffen, die mit den meisten
# Staemmen je Grad RMSE (Zone 0-1 m) (Results 6.2). Gleichstaende: kleinerer
# RMSE, dann Toleranz, Obergrenze, Mindestinlier, Untergrenze aufsteigend.
# Gemeinsam genutzt von setze_arbeitspunkte.R (traegt ein) und
# pruefe_arbeitspunkte.R (prueft).
#
# Laden aus project:  source("files_production/arbeitspunkt_regel.R")
# =============================================================================
F_GB <- "../project_val/outputs/A2_detektion_parametertest_6.2/stem_only/grid_zone_1m/parameter_grid_results.csv"
F_GA <- "../project_val/outputs/A2_detektion_parametertest_6.2/field_validation/grid_aligned_zone_1m/parameter_grid_results.csv"

wahl <- function(g) {
  g <- g[is.finite(g$rmse_zone_1m) & g$n_match == max(g$n_match, na.rm = TRUE), ]
  g$staemme_je_grad <- g$n_stems / g$rmse_zone_1m
  if (!"z_min_stem" %in% names(g)) g$z_min_stem <- NA_real_
  g[order(-g$staemme_je_grad, g$rmse_zone_1m, g$ransac_tol, g$z_max_stem, g$min_inliers, g$z_min_stem), ][1, ]
}
