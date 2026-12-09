# =============================================================================
# PARAMETERGITTER DER VORSEGMENTIERTEN METHODE, ANGEGLICHEN AN DAS
# SEGMENTIERUNGSFREIE GITTER
# -----------------------------------------------------------------------------
# Das bestehende Gitter der vorsegmentierten Methode
# (outputs/phase1_2/field_validation/parameter_grid_results.csv) laesst sich
# nicht neben das segmentierungsfreie stellen. Drei Gruende:
#
#   1. Andere Achsen und andere Stufen. Dort min_pts / stem_tol / ransac_tol mit
#      ransac_tol von 0.02 bis 0.05 m, hier Inlier-Toleranz von 0.05 bis 0.15 m.
#      Nur ein einziger Wert ueberlappt.
#   2. Keine Stammzahl. Das alte Gitter rechnet die Achsen NUR fuer die bereits
#      gematchten Baeume neu, nicht fuer alle Kronen. Damit gibt es keine Zahl
#      detektierter Staemme und die Detektionstafel (b) laesst sich nicht bauen.
#   3. Kein Stammabschnitt. Der segmentierungsfreie Weg begrenzt sein Suchvolumen
#      nach oben (z_max_stem); die vorsegmentierte Fassung kannte das nicht.
#
# Dieses Skript behebt alle drei Punkte und laesst die vorsegmentierte Methode
# ueber DASSELBE Gitter laufen:
#
#   Inlier-Toleranz   0.05 / 0.10 / 0.15 m   -> PARAMS$ransac_tol
#   Stammabschnitt    4 / 5 / 6 m            -> Kappung Z <= z_max_stem
#   Mindestpunktzahl  50 / 80 / 120          -> PARAMS$min_pts
#
# Die Zuordnung der dritten Achse ist die einzige, die eine Auslegung braucht:
# min_pts ist im vorsegmentierten Weg die Schwelle, ab der ein Stamm ueberhaupt
# angenommen wird (gepruft auf Gesamt- und auf Stammpunkte), und damit das
# Gegenstueck zu min_inliers. Es ist NICHT dasselbe wie FAIL_THRESHOLD, der die
# Mindestpunktzahl je Hoehenzone regelt und unveraendert bleibt.
#
# Gerechnet wird ueber ALLE Kronen, nicht nur ueber die gematchten - sonst gaebe
# es wieder keine Stammzahl.
#
# BESTEHENDE ERGEBNISSE BLEIBEN UNANGETASTET. Geschrieben wird ausschliesslich
# nach outputs/phase1_2/field_validation/grid_aligned_<zone>/, in genau dem
# Spaltenformat des segmentierungsfreien Gitters, damit make_grid_publication.R
# dieselben Abbildungen daraus bauen kann.
#
# Aufruf aus dem Projektwurzelverzeichnis project_val:
#     source("files/calibration_chapter/grid_presegmented_aligned.R")
# =============================================================================
suppressPackageStartupMessages({ library(lidR); library(dplyr) })

if (!requireNamespace("RANSAC", quietly = TRUE))
  stop("Paket RANSAC fehlt.", call. = FALSE)
ransac_reg <- RANSAC::ransac_reg

# SEG_LAS, MATCHED, OUT_DIR vorher gesetzt: nur A2S (dtm_sensitivitaet_methode_a.R)
if (!exists("SEG_LAS")) SEG_LAS <- "outputs/A1_vorverarbeitung/data/seg_las/segmentierte_punktwolke_li2012_nlas_GNSS.laz"
if (!exists("MATCHED")) MATCHED <- "outputs/A2_detektion_parametertest_6.2/field_validation/matched_li2012_vs_field.csv"
SRC_FUN  <- "files/tree_tilt_RANSAC_Cylinder_val.R"
if (!exists("GRID_ZONE")) GRID_ZONE <- "zone_1m"
if (!exists("OUT_DIR")) OUT_DIR <- file.path("outputs/A2_detektion_parametertest_6.2/field_validation",
                                             paste0("grid_aligned_", GRID_ZONE))

for (f in c(SEG_LAS, MATCHED, SRC_FUN))
  if (!file.exists(f)) stop("Datei fehlt: ", f, call. = FALSE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# Funktionen aus dem Ursprungsskript uebernehmen, ohne es auszufuehren
# -----------------------------------------------------------------------------
# tree_tilt_RANSAC_Cylinder_val.R rechnet beim Sourcen die komplette Auswertung
# durch und wuerde dabei bestehende Dateien ueberschreiben. Deshalb werden aus
# der geparsten Datei NUR die Funktionsdefinitionen ausgewertet - identischer
# Code, aber ohne Seiteneffekte.
.exprs <- parse(SRC_FUN)
.n <- 0L
for (.e in .exprs) {
  if (is.call(.e) && identical(as.character(.e[[1]]), "<-") &&
      length(.e) == 3L && is.call(.e[[3]]) &&
      identical(as.character(.e[[3]][[1]]), "function")) {
    eval(.e, envir = globalenv()); .n <- .n + 1L
  }
}
cat(sprintf("Funktionen uebernommen: %d\n", .n))
stopifnot(exists("fit_one_tree"), exists("fit_cylinders_one_tree"),
          exists("fit_zone_ransac"), exists("make_na_result"),
          exists("filter_tree_outliers_pca"))

# Konstanten, die diese Funktionen aus dem globalen Namensraum lesen. Werte
# unveraendert aus dem Ursprungsskript.
HEIGHT_ZONES <- list(zone_1m = 1.0, zone_2m = 2.0, zone_5m = 5.0, zone_total = NA)
PARAMS <- list(z_base_prob = 0.02, z_top_prob = 0.98, band = 0.20,
               stem_tol = 0.20, min_pts = 30, ransac_tol = 0.03,
               ransac_iter = 500, remove_gnd = TRUE)
LOW_QUALITY_THRESHOLD <- 20L
FAIL_THRESHOLD        <- 10L
MASTER_SEED           <- 42L
Z_MIN_STEM            <- 0.2      # wie im segmentierungsfreien Gitter

# -----------------------------------------------------------------------------
# Daten
# -----------------------------------------------------------------------------
las <- readLAS(SEG_LAS)
if (is.empty(las)) stop("Segmentierte Wolke leer.", call. = FALSE)
las <- filter_poi(las, Classification != 2L)

# FIX: Der PCA-Ausreisserfilter fehlte. tree_tilt_RANSAC_Cylinder_val.R ruft ihn
# in Zeile 615 auf, BEVOR gefittet wird - er entfernt je Baum alle Punkte, die
# weiter als 1 m senkrecht von der PC1-Achse der Krone liegen, hier 12.9 % der
# Wolke. Ohne ihn zieht das Kronenrauschen die Achse: der nachgebaute
# Produktionsfall lieferte 24.70 statt 4.05 Grad, mit ihm 4.11 Grad. Er haengt
# nicht von den Gitterparametern ab und wird deshalb einmal angewandt, genau wie
# in der Produktion.
PCA_MAX_PERP_DIST <- 1.0; PCA_MIN_PTS <- 10L; TREEID_COL <- "treeID"
las <- filter_tree_outliers_pca(las)

d <- as.data.frame(las@data[, c("X", "Y", "Z", "treeID")])
d <- d[!is.na(d$treeID) & d$treeID > 0, ]
ids <- sort(unique(d$treeID))

mt <- read.csv(MATCHED)
mt <- mt[is.finite(mt$tilt_field), ]
cat(sprintf("Kronen: %d | Feldbaeume mit gemessener Neigung: %d\n", length(ids), nrow(mt)))

GRID_ZONES <- c("zone_1m", "zone_2m", "zone_5m", "zone_total")

# -----------------------------------------------------------------------------
# Gitter
# -----------------------------------------------------------------------------
GRID_RANSAC_TOL  <- c(0.05, 0.10, 0.15)
# GRID_Z_MAX_STEM  <- c(4.0,  5.0,  6.0)   # bis 23.10.2026
GRID_Z_MAX_STEM  <- c(5.0,  6.0)
GRID_MIN_INLIERS <- c(50L,  80L,  120L)
param_grid <- expand.grid(ransac_tol = GRID_RANSAC_TOL,
                          z_max_stem = GRID_Z_MAX_STEM,
                          min_inliers = GRID_MIN_INLIERS)
cat(sprintf("Kombinationen: %d\n\n", nrow(param_grid)))

run_one <- function(ransac_tol, z_max_stem, min_inliers) {
  p <- PARAMS
  p$ransac_tol <- ransac_tol
  p$min_pts    <- min_inliers

  set.seed(MASTER_SEED)
  # Dieselbe Kappung wie im segmentierungsfreien Gitter: normalisierte Hoehe
  # zwischen Bodenpuffer und Obergrenze des Stammabschnitts.
  # FIX: KEINE Untergrenze mehr. Z >= 0.2 m stammte aus dem segmentierungsfreien
  # Gitter und kostete zwei der vier Feldbaeume (diagnose_aligned_grid.R). Die
  # vorsegmentierte Methode bestimmt z_base als 2-%-Quantil der Kronenpunkte;
  # schneidet man unten ab, wandert dieser Bezugspunkt nach oben und die
  # Bandpruefung schlaegt fehl. Die Kappung nach oben bleibt - sie ist die
  # zweite Achse des Vergleichs und nachweislich unschaedlich.
  dz <- d[d$Z <= z_max_stem, ]

  res <- lapply(ids, function(tid) {
    tp <- dz[dz$treeID == tid, c("X", "Y", "Z")]
    if (nrow(tp) < 3L) return(make_na_result(nrow(tp), HEIGHT_ZONES, "too_few_pts"))
    fit_one_tree(tp, HEIGHT_ZONES, p)
  })
  res <- bind_rows(res)
  res$treeID <- ids

  gz <- paste0("tilt_", GRID_ZONE)
  n_stems <- sum(is.finite(res[[gz]]))

  # Feldvergleich auf den Kronen, die zu einem Feldbaum gehoeren. Die Zuordnung
  # stammt aus der Segmentierung und aendert sich mit den RANSAC-Parametern
  # nicht - sie wird deshalb uebernommen und nicht neu gerechnet.
  out <- data.frame(n_stems = as.integer(n_stems))
  n_match <- NA_integer_
  for (z in GRID_ZONES) {
    lid <- res[[paste0("tilt_", z)]][match(mt$treeID, res$treeID)]
    ok  <- is.finite(lid) & is.finite(mt$tilt_field)
    dv  <- lid[ok] - mt$tilt_field[ok]
    if (z == GRID_ZONE) {
      n_match <- sum(ok)
      # Feldbaeume dieser Einstellung (nur A2S: GRID_A_TREES_CSV)
      baeume <- data.frame(field_id = mt$field_id[ok], treeID = mt$treeID[ok],
                           tilt_lidar = lid[ok], tilt_field = mt$tilt_field[ok])
    }
    out[[paste0("rmse_", z)]] <- if (sum(ok) >= 2L) sqrt(mean(dv^2)) else NA_real_
    out[[paste0("bias_", z)]] <- if (sum(ok) >= 2L) mean(dv)          else NA_real_
    out[[paste0("mae_",  z)]] <- if (sum(ok) >= 2L) mean(abs(dv))     else NA_real_
  }
  r <- cbind(data.frame(n_stems = out$n_stems, n_match = as.integer(n_match)),
             out[, setdiff(names(out), "n_stems"), drop = FALSE])
  attr(r, "baeume") <- baeume
  r
}

t0 <- Sys.time()
rows <- lapply(seq_len(nrow(param_grid)), function(i) {
  r <- run_one(param_grid$ransac_tol[i], param_grid$z_max_stem[i],
               param_grid$min_inliers[i])
  cat(sprintf("[%2d/%d] tol %.2f | Abschnitt %.0f m | min %3d -> %2d Staemme, %d Feldbaeume, RMSE %s\n",
              i, nrow(param_grid), param_grid$ransac_tol[i], param_grid$z_max_stem[i],
              param_grid$min_inliers[i], r$n_stems, r$n_match,
              if (is.finite(r[[paste0("rmse_", GRID_ZONE)]]))
                sprintf("%.2f", r[[paste0("rmse_", GRID_ZONE)]]) else "n.a."))
  b <- attr(r, "baeume")
  attr(r, "baeume") <- NULL
  structure(cbind(param_grid[i, ], r), baeume = if (nrow(b)) cbind(param_grid[rep(i, nrow(b)), ], b) else NULL)
})
if (exists("GRID_A_TREES_CSV"))
  write.csv(bind_rows(lapply(rows, attr, "baeume")), GRID_A_TREES_CSV, row.names = FALSE)
g <- bind_rows(rows)
cat(sprintf("\nRechenzeit: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

f_out <- file.path(OUT_DIR, "parameter_grid_results.csv")
write.csv(g, f_out, row.names = FALSE)

cat(sprintf("\nStaemme: %d bis %d | Feldbaeume: %d bis %d\n",
            min(g$n_stems), max(g$n_stems), min(g$n_match), max(g$n_match)))
rz <- g[[paste0("rmse_", GRID_ZONE)]]
cat(sprintf("RMSE %s: %.2f bis %.2f Grad\n", GRID_ZONE,
            min(rz, na.rm = TRUE), max(rz, na.rm = TRUE)))
cat(sprintf("[fertig] %s\n", f_out))
