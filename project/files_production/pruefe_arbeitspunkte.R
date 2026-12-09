source("files_production/study_20261027/plan.R")
if (study_enabled()) {
  cat("Studienplan aktiv: Kalibrieroptimum K und Anwendung A50 bleiben getrennt.\n")
  print(study_cases(), row.names = FALSE)
  cat("Die Ergebnis- und Zuordnungspruefung erfolgt in Schritt S2.\n")
  quit(save = "no", status = 0L)
}
# =============================================================================
# PRUEFUNG DER ARBEITSPUNKTE VOR DER ANWENDUNG AUF DER GROSSEN FLAECHE
# -----------------------------------------------------------------------------
# Waehlt in den Parametergittern der Kalibrierflaeche (Zone 0-1 m) je Methode
# die Einstellung mit dem geringsten Fehler bei der hoechsten Detektionsrate
# (Results 6.2): unter allen Einstellungen, die alle Feldbaeume treffen, die mit
# den meisten Staemmen je Grad RMSE. Diese Wahl muss in den Skripten stehen,
# die den Arbeitspunkt verwenden:
#   Methode B: phase2d_stem_only_ransac.R (Hauptlauf), phase2d_stemonly_gridoptimum.R,
#              rerun_segfree_at_grid_optimum.R (mit Untergrenze z_min)
#   Methode A: phase3_tilt_gridoptimum.R, render_optimum_presegmented.R
# Die Variante 0,10 m / 80 (phase2d_rerun_tol010_min80.R) und die Bestwerte je
# Zone (grid_best_by_zone.csv, Tabelle 5) stehen zum Vergleich in der Tabelle.
# Bricht ab, wenn ein Skript eine andere Einstellung verwendet.
#
# Aufruf aus dem Projektwurzelverzeichnis project:
#     Rscript files_production/pruefe_arbeitspunkte.R
# =============================================================================
F_GB <- "../project_val/outputs/A2_detektion_parametertest_6.2/stem_only/grid_zone_1m/parameter_grid_results.csv"
F_GA <- "../project_val/outputs/A2_detektion_parametertest_6.2/field_validation/grid_aligned_zone_1m/parameter_grid_results.csv"
F_BZ <- "../project_val/outputs/A2_detektion_parametertest_6.2/stem_only/grid_zone_1m/grid_best_by_zone.csv"
OUT <- "outputs_production/B03_detektion"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

werte <- function(datei, namen) {
  e <- new.env()
  for (x in parse(datei, keep.source = FALSE))
    if (is.call(x) && identical(x[[1]], as.name("<-")) && is.symbol(x[[2]]) && as.character(x[[2]]) %in% namen)
      eval(x, e)
  if (!all(namen %in% ls(e))) stop("nicht gefunden in ", datei, ": ", paste(setdiff(namen, ls(e)), collapse = ", "))
  unname(unlist(mget(namen, e)))
}

# Seit 23.10.2026: Gitter von B mit Untergrenze z_min_stem; der Hauptlauf von B
# auf der Anwendungsflaeche (phase2d_stem_only_ransac.R) verwendet ebenfalls den
# Kalibrier-Arbeitspunkt. 0,10 m / 80 bleibt als benannte Variante
# (phase2d_rerun_tol010_min80.R). Gleichstaende: Toleranz, Obergrenze,
# Mindestinlier, Untergrenze aufsteigend. Regel und Gitterpfade gemeinsam mit
# setze_arbeitspunkte.R:
source("files_production/arbeitspunkt_regel.R")

gb <- read.csv(F_GB); ga <- read.csv(F_GA); bz <- read.csv(F_BZ)
if (!"z_min_stem" %in% names(gb)) stop("Gitter von B ohne z_min_stem: A2 mit dem Gitter vom 23.10.2026 neu rechnen")
if (any(gb$z_max_stem == 4) || any(ga$z_max_stem == 4)) stop("Gitter enthaelt noch die Obergrenze 4 m: A2 neu rechnen")
wb <- wahl(gb); wa <- wahl(ga)
b1 <- bz[bz$zone == "zone_1m", ]
NB <- c("RANSAC_TOL", "Z_MAX_STEM", "MIN_INLIERS", "Z_MIN_STEM")
B_g <- werte("files_production/phase2d_stemonly_gridoptimum.R", NB)
B_k <- werte("../project_val/files/calibration_chapter/rerun_segfree_at_grid_optimum.R", c("OPT_TOL", "OPT_ZMAX", "OPT_MIN", "OPT_ZMIN"))
B_h <- werte("files_production/phase2d_stem_only_ransac.R", NB)
B_v <- werte("files_production/phase2d_rerun_tol010_min80.R", NB)
A_k <- werte("../project_val/files/calibration_chapter/render_optimum_presegmented.R", c("OPT_TOL", "OPT_ZMAX", "OPT_MIN"))
A_a <- werte("files_production/phase3_tilt_gridoptimum.R", c("OPT_TOL", "OPT_ZMAX", "OPT_MIN"))

zeile <- function(g, p) {
  m <- g$ransac_tol == p[1] & g$z_max_stem == p[2] & g$min_inliers == p[3]
  if (length(p) > 3 && "z_min_stem" %in% names(g)) m <- m & abs(g$z_min_stem - p[4]) < 1e-9
  g[which(m)[1], ]
}
tab <- do.call(rbind, lapply(list(
  list("B", "Wahl nach Regel (Staemme je Grad, alle Feldbaeume)", c(wb$ransac_tol, wb$z_max_stem, wb$min_inliers, wb$z_min_stem), gb),
  list("B", "phase2d_stem_only_ransac.R (Hauptlauf)", B_h, gb),
  list("B", "phase2d_stemonly_gridoptimum.R", B_g, gb),
  list("B", "rerun_segfree_at_grid_optimum.R", B_k, gb),
  list("B", "phase2d_rerun_tol010_min80.R (Variante 0,10 m / 80)", B_v, gb),
  list("B", "Bestwert 0-1 m nach Tabelle 5 (mind. 20 Staemme)", c(b1$ransac_tol, b1$z_max_stem, b1$min_inliers, b1$z_min_stem), gb),
  list("A", "Wahl nach Regel (Staemme je Grad, alle Feldbaeume)", c(wa$ransac_tol, wa$z_max_stem, wa$min_inliers), ga),
  list("A", "render_optimum_presegmented.R", A_k, ga),
  list("A", "phase3_tilt_gridoptimum.R", A_a, ga)), function(z) {
    r <- zeile(z[[4]], z[[3]])
    data.frame(methode = z[[1]], quelle = z[[2]], toleranz_m = z[[3]][1], untergrenze_m = if (length(z[[3]]) > 3) z[[3]][4] else NA,
               abschnitt_m = z[[3]][2], min_inlier = z[[3]][3], staemme_kalibrierflaeche = r$n_stems, feldbaeume = r$n_match,
               rmse_0_1m_kalibrierflaeche = round(r$rmse_zone_1m, 3),
               staemme_je_grad = round(r$n_stems / r$rmse_zone_1m, 2))
  }))
write.csv(tab, file.path(OUT, "arbeitspunkte_aus_kalibrierung.csv"), row.names = FALSE)
print(tab, row.names = FALSE)

soll_b <- c(wb$ransac_tol, wb$z_max_stem, wb$min_inliers, wb$z_min_stem)
soll_a <- c(wa$ransac_tol, wa$z_max_stem, wa$min_inliers)
ab <- function(ist, soll) any(abs(ist - soll) > 1e-9)
if (ab(B_g, soll_b) || ab(B_k, soll_b) || ab(B_h, soll_b))
  stop("Methode B: Skripte verwenden nicht die Wahl der Kalibrierflaeche (Toleranz / Obergrenze / Mindestinlier / ",
       "Untergrenze = ", paste(soll_b, collapse = " / "), ")", call. = FALSE)
if (ab(A_k, soll_a) || ab(A_a, soll_a))
  stop("Methode A: Skripte verwenden nicht die Wahl der Kalibrierflaeche (", paste(soll_a, collapse = " / "), ")",
       call. = FALSE)
cat("[ok] Arbeitspunkte der Anwendungsflaeche (auch B-Hauptlauf) entsprechen der Wahl auf der Kalibrierflaeche\n")
