# UAV-SfM bei ALS-Punktdichte mit den Mindest-Inliern des ALS-Ergebnisses derselben Dichte (06.11.2026, Wunsch der
# Nutzerin: "nur fuer diesen Vergleich anpassen"). Kopie von run_uav_ausduennung_als.R mit drei Unterschieden:
#  (1) Mindest-Inlier je Datensatz und Methode wie das berichtete ALS-Ergebnis (aus ransac_grid_A/B.csv: die Zeile,
#      deren Stammzahl der berichteten ALS-Ergebnisdatei gleicht; bei Gleichstand die wenigsten Mindest-Inlier wie die
#      Gleichstandsregel in Kapitel 5.7). Methode A: min_stem_points (THIN_MIN_A), Methode B: MIN_INLIERS (THIN_MIN_B).
#      Toleranz, Segmentierung, PCA-Filter und alle uebrigen Parameter bleiben wie bei UAV-SfM (A: R3 P035, B: A50).
#  (2) Ausgeduennte Wolken und Li2012-Segmentierungen werden aus S20261106_UAV_ALS_Dichte uebernommen (gleiche
#      Ausduennung, Startwert 42); sie muessen dort vorhanden sein.
#  (3) Eigener Ausgabeordner S20261106_UAV_ALS_Dichte_ALSInlier; der Lauf mit 50 Inliern bleibt unveraendert.
# Auswertung unveraendert (match_paare/kennzahlen aus phase6_7, ganzer Stamm, gegen die volle UAV-SfM-Referenz).
#
# Aufruf aus project:  Rscript files_production/study_20261106_dichte/run_uav_ausduennung_als_inlier.R
# Bereits fertige Schritte werden beim erneuten Aufruf uebersprungen.
suppressPackageStartupMessages({library(lidR); library(dplyr); library(tibble); library(readr); library(clue)})
source("files_production/study_20261028/common.R")      # definitions(), read_cloud()
QUELLE <- file.path("outputs_production", "S20261106_UAV_ALS_Dichte")          # Ausduennung + Segmentierung
BASE <- file.path("outputs_production", "S20261106_UAV_ALS_Dichte_ALSInlier")
dir.create(BASE, recursive = TRUE, showWarnings = FALSE)
UAV_REF <- c(A = "outputs_production/S20261027_Varianten/A/MCC/R3_P035/application/tilt/gridoptimum/tree_tilt_results_gridoptimum_harmonised.csv",
             B = "outputs_production/B03_detektion/stem_only_tol010_min50/tree_tilt_results_stemonly_projectarea.csv")
WOLKE <- c(A = "outputs_production/S20261027/MCC_TIN/seg_las/nlas.laz",
           B = "outputs_production/B01_gelaende/seg_las/nlas.laz")
G1 <- "outputs_production/B07_als/als/gesamtvergleich/tabellen/G1_uebersicht_alle_varianten.csv"
TILT_COL <- "tilt_zone_total"; MATCH_DIST_M <- 2.0; PUFFER <- 5
rscript <- file.path(R.home("bin"), "Rscript.exe")

# Auswertungsfunktionen unveraendert aus Phase 6.7
for (x in parse("files_production/ALS/phase6_7_gesamtvergleich.R", keep.source = FALSE))
  if (is.call(x) && identical(x[[1]], as.name("<-")) && as.character(x[[2]]) %in% c("match_paare", "kennzahlen"))
    eval(x, globalenv())
stopifnot(is.function(match_paare), is.function(kennzahlen))

# Ausschnitt und Zieldichten ------------------------------------------------------------------------------
ub <- read.csv(UAV_REF[["B"]]); ub <- ub[is.finite(ub$easting) & is.finite(ub$northing), ]
BB <- c(range(ub$easting), range(ub$northing))
RECHT <- BB + c(-PUFFER, PUFFER, -PUFFER, PUFFER)
FLAECHE <- (RECHT[2] - RECHT[1]) * (RECHT[4] - RECHT[3])
g1 <- read.csv(G1)
ziel <- unique(g1[g1$art == "Aufnahme", c("datensatz", "dichte")])
ziel <- ziel[order(-ziel$dichte), ]
stopifnot(nrow(ziel) == 4)
cat(sprintf("Rechteck %.1f x %.1f m (%.0f m2); Zieldichten: %s\n", RECHT[2] - RECHT[1], RECHT[4] - RECHT[3], FLAECHE,
            paste(sprintf("%s %.1f", ziel$datensatz, ziel$dichte), collapse = ", ")))
ref <- lapply(UAV_REF, function(f) { u <- read.csv(f)
  u[is.finite(u[[TILT_COL]]) & is.finite(u$easting) & is.finite(u$northing) &
    u$easting >= BB[1] & u$easting <= BB[2] & u$northing >= BB[3] & u$northing <= BB[4], ] })
N_REF <- vapply(ref, nrow, integer(1))
cat("UAV-Referenz im Ausschnitt: A", N_REF[["A"]], "| B", N_REF[["B"]], "\n")
cfg <- new.env(parent = globalenv())
definitions("files_production/config_production.R", cfg,
            c("LI2012_DT1", "LI2012_DT2", "LI2012_ZU", "LI2012_R", "LI2012_HMIN", "LI2012_SPEED"), functions = FALSE)
kurz <- function(d) gsub("[^0-9]", "", sprintf("%.1f", d))
ORDNER <- c("2025 G" = "als_2025_G", "2023 680 (FW)" = "als_2023_680", "2025 680" = "als_2025_680", "2025 R" = "als_2025_R")
als_min <- function(ds, m) {
  o <- file.path("outputs_production/B07_als", ORDNER[[ds]])
  g <- read.csv(file.path(o, if (m == "A") "branchA_segmentation/ransac_grid_A.csv" else "branchB_stemonly_tiled/ransac_grid_B.csv"))
  n <- nrow(read.csv(file.path(o, if (m == "A") "branchA_segmentation/tilt_A_segmented.csv" else "branchB_stemonly_tiled/tilt_B_stemonly_tiled.csv")))
  k <- g[g$n_stems == n, ]
  if (!nrow(k)) stop("Keine Gitterzeile mit ", n, " Staemmen: ", ds, " ", m)
  k <- k[order(k$min_inliers, k$ransac_tol), ][1, ]
  data.frame(datensatz = ds, methode = m, als_tol = k$ransac_tol, min_inliers = as.integer(k$min_inliers), als_n = n)
}
MIN <- do.call(rbind, lapply(ziel$datensatz, function(ds) rbind(als_min(ds, "A"), als_min(ds, "B"))))
print(MIN, row.names = FALSE)
write.csv(MIN, file.path(BASE, "mindest_inlier_wie_als.csv"), row.names = FALSE)
mi <- function(ds, m) MIN$min_inliers[MIN$datensatz == ds & MIN$methode == m]

# Ausduennen und rechnen -----------------------------------------------------------------------------------
protokoll <- list()
for (m in c("B", "A")) {
  las <- readLAS(WOLKE[[m]], filter = sprintf("-keep_xy %.3f %.3f %.3f %.3f", RECHT[1], RECHT[3], RECHT[2], RECHT[4]))
  if (is.empty(las)) stop("Leere Wolke: ", WOLKE[[m]])
  if (is.na(sf::st_crs(las))) sf::st_crs(las) <- sf::st_crs(32608L)
  n_uav <- npoints(las)
  cat(sprintf("\nMethode %s: UAV-SfM im Rechteck %d Punkte = %.1f Punkte/m2\n", m, n_uav, n_uav / FLAECHE)); flush.console()
  for (i in seq_len(nrow(ziel))) {
    d <- ziel$dichte[i]; tag <- paste0("d", kurz(d))
    ordner <- file.path(BASE, m, tag); dir.create(ordner, recursive = TRUE, showWarnings = FALSE)
    f_thin <- file.path(QUELLE, m, tag, "nlas_ausgeduennt.laz")
    n_ziel <- round(d * FLAECHE)
    if (n_ziel >= n_uav) stop("Zieldichte nicht kleiner als UAV-Dichte: ", d)
    if (!file.exists(f_thin)) stop("Ausgeduennte Wolke fehlt (erst run_uav_ausduennung_als.R): ", f_thin)
    protokoll[[paste(m, tag)]] <- data.frame(methode = m, datensatz = ziel$datensatz[i], zieldichte = d, min_inliers = mi(ziel$datensatz[i], m),
                                             punkte_uav = n_uav, punkte_ausgeduennt = n_ziel,
                                             dichte_erreicht = n_ziel / FLAECHE, anteil = n_ziel / n_uav)
    t0 <- Sys.time()
    if (m == "A") {
      f_seg <- file.path(QUELLE, m, tag, "seg_li2012_nlas_GNSS.laz")
      if (!file.exists(f_seg)) stop("Segmentierung fehlt (erst run_uav_ausduennung_als.R): ", f_seg)
      if (!file.exists(f_seg)) {
        lt <- readLAS(f_thin)
        set.seed(42L)
        seg <- segment_trees(filter_poi(lt, Classification != 2L),
                             li2012(dt1 = cfg$LI2012_DT1, dt2 = cfg$LI2012_DT2, Zu = cfg$LI2012_ZU, R = cfg$LI2012_R,
                                    hmin = cfg$LI2012_HMIN, speed_up = cfg$LI2012_SPEED))
        h <- tapply(seg$Z, seg$treeID, max)
        seg@data$treeID[seg$treeID %in% as.numeric(names(h)[h < 1.5])] <- NA
        writeLAS(seg, f_seg); rm(lt, seg); gc()
      }
      out <- file.path(ordner, "tilt", "gridoptimum")
      ergebnis <- file.path(out, "tree_tilt_results_gridoptimum_harmonised.csv")
      cmd <- sprintf("STUDY_FILTER <- 'MCC'; STUDY_SETTING <- 'R3'; STUDY_PCA <- 'P035'; STUDY_AREA <- 'application'; THIN_SEG <- '%s'; THIN_OUT_A <- '%s'; THIN_MIN_A <- %dL; source('files_production/study_20261106_dichte/run_a_variant_ausduennung.R')",
                     f_seg, out, mi(ziel$datensatz[i], "A"))
    } else {
      out <- file.path(ordner, "stem_only")
      ergebnis <- file.path(out, "tree_tilt_results_stemonly_projectarea.csv")
      cmd <- sprintf("THIN_INPUT_B <- '%s'; THIN_OUT_B <- '%s'; THIN_MIN_B <- %dL; source('files_production/study_20261106_dichte/phase2d_A50_ausduennung.R')",
                     f_thin, out, mi(ziel$datensatz[i], "B"))
    }
    if (!file.exists(ergebnis)) {
      dir.create(out, recursive = TRUE, showWarnings = FALSE)
      log <- file.path(ordner, "run.log")
      cat(sprintf("  %s %.1f Punkte/m2 (%d Punkte) -> %s\n", m, d, n_ziel, log)); flush.console()
      status <- system2(rscript, c("-e", shQuote(cmd)), stdout = log, stderr = log)
      if (!identical(status, 0L)) {
        # Null Detektionen sind ein gueltiges Ergebnis (Detektionsrate 0). Die unveraenderten Laufskripte brechen
        # dann erst beim Schreiben der leeren Ergebnisse ab; hier wird eine leere Ergebnistabelle angelegt.
        txt <- paste(readLines(log, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
        null_b <- m == "B" && grepl(" 0 Staemme in ", txt, fixed = TRUE)
        null_a <- m == "A" && grepl("fit_all_trees: 0 Baeume", txt, fixed = TRUE)
        if (!(null_b || null_a)) stop("Lauf fehlgeschlagen, siehe ", log)
        kopf <- names(read.csv(UAV_REF[[m]], nrows = 1))
        write.csv(setNames(data.frame(matrix(nrow = 0, ncol = length(kopf))), kopf), ergebnis, row.names = FALSE)
        writeLines("Keine Detektion: leere Ergebnistabelle vom Steuerskript angelegt.", file.path(ordner, "KEINE_DETEKTION.txt"))
        cat(sprintf("  %s %.1f Punkte/m2: keine Detektion (Detektionsrate 0)\n", m, d))
      }
    }
    cat(sprintf("  %s %.1f Punkte/m2 fertig (%.1f min)\n", m, d, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    flush.console()
  }
  rm(las); gc()
}
write.csv(bind_rows(protokoll), file.path(BASE, "ausduennung.csv"), row.names = FALSE)

# Auswertung -----------------------------------------------------------------------------------------------
zeilen <- list()
for (i in seq_len(nrow(ziel))) {
  d <- ziel$dichte[i]; tag <- paste0("d", kurz(d))
  for (m in c("A", "B")) {
    f <- if (m == "A") file.path(BASE, m, tag, "tilt", "gridoptimum", "tree_tilt_results_gridoptimum_harmonised.csv") else
      file.path(BASE, m, tag, "stem_only", "tree_tilt_results_stemonly_projectarea.csv")
    res <- read.csv(f)
    res <- res[is.finite(res$easting) & is.finite(res$northing) &
               res$easting >= BB[1] & res$easting <= BB[2] & res$northing >= BB[3] & res$northing <= BB[4], ]
    paare <- match_paare(as_tibble(res), as_tibble(ref[[m]]))
    k <- kennzahlen(paare, nrow(res), N_REF[[m]])
    zeilen[[length(zeilen) + 1]] <- bind_cols(tibble(datensatz = ziel$datensatz[i], dichte = d, methode = m,
                                                     quelle = "UAV-SfM ausgeduennt", min_inliers = mi(ziel$datensatz[i], m)), k)
    zweig <- if (m == "A") "A segmentiert" else "B stem-only"
    a <- g1[g1$art == "Aufnahme" & g1$datensatz == ziel$datensatz[i] & g1$zweig == zweig, ]
    stopifnot(nrow(a) == 1)
    zeilen[[length(zeilen) + 1]] <- tibble(datensatz = ziel$datensatz[i], dichte = d, methode = m, quelle = "ALS",
      n_stems = a$n_stems, gematcht = a$gematcht, detekt = a$detekt, rmse = a$rmse, bias = a$bias, mae = a$mae,
      r = a$r, r_lo = a$r_lo, r_hi = a$r_hi, ks_d = a$ks_d, ks_p = a$ks_p)
  }
}
T1 <- bind_rows(zeilen)
write.csv(T1, file.path(BASE, "vergleich_uav_als_gleiche_dichte.csv"), row.names = FALSE)
breit <- T1 |>
  mutate(wert = sprintf("%.1f %% / %s", 100 * detekt, ifelse(is.finite(rmse), sprintf("%.1f°", rmse), "–"))) |>
  select(datensatz, dichte, methode, quelle, wert) |>
  tidyr::pivot_wider(names_from = c(methode, quelle), values_from = wert)
write.csv(breit, file.path(BASE, "tabelle_detektion_rmse.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(BASE, "sessionInfo.txt"))
cat("\n=== Detektionsrate / RMSE (ganzer Stamm) gegen die UAV-SfM-Referenz derselben Methode ===\n")
print(as.data.frame(breit), row.names = FALSE)
cat("Fertig:", BASE, "\n")
