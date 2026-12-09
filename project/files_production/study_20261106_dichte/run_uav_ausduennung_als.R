# UAV-SfM bei ALS-Punktdichte (06.11.2026, Wunsch der Nutzerin): Ergaenzung, ersetzt keine Hauptergebnisse.
#
# Ziel: je ALS-Datensatz und Methode Detektionsrate und RMSE der ALS-Daten neben denselben Kennzahlen einer UAV-SfM-Wolke,
# die zufaellig auf genau dieselbe Punktdichte ausgeduennt wurde (eine Ausduennung je Dichte, Startwert 42).
# Festlegungen der Nutzerin: (a) UAV-Konfigurationen, (2) eine Ausduennung je Dichte.
#
#  Ausschnitt   wie die ALS-Verarbeitung: Bbox der Methode-B-Referenz plus 5 m (config_als.R AOI_BUFFER_M);
#               Ergebnisse danach auf die Bbox selbst zugeschnitten (wie ALS 6.3a/6.3b).
#  Dichte       wie phase6_7_gesamtvergleich.R dichte_von(): alle Punkte / Flaeche des Verarbeitungsrechtecks;
#               Zielwerte = Dichten aus G1_uebersicht_alle_varianten.csv (Aufnahmen).
#  Methode A    MCC-TIN-normalisierte Anwendungswolke, ausgeduennt, neu mit Li2012 segmentiert (Parameter und
#               Bodenmaske wie phase2_preprocessing.R / config_production.R), Achsen mit run_a_variant_ausduennung.R
#               (= run_a_variant.R) in der Konfiguration R3, PCA 0,35 m.
#  Methode B    CSF-TIN-normalisierte Anwendungswolke (PATH$nlas_thesis), ausgeduennt, A50 mit
#               phase2d_A50_ausduennung.R (= phase2d_tol010_min50_thesiscloud.R).
#  Auswertung   gegen die UAV-SfM-Referenz derselben Methode in voller Dichte (A: R3 P035 MCC-TIN, B: A50 CSF-TIN),
#               ungarisch innerhalb 2 m, Neigung ueber den ganzen Stamm; match_paare() und kennzahlen() werden
#               unveraendert aus ALS/phase6_7_gesamtvergleich.R uebernommen.
#
# Aufruf aus project:  Rscript files_production/study_20261106_dichte/run_uav_ausduennung_als.R
# Bereits fertige Schritte werden beim erneuten Aufruf uebersprungen.
suppressPackageStartupMessages({library(lidR); library(dplyr); library(tibble); library(readr); library(clue)})
source("files_production/study_20261028/common.R")      # definitions(), read_cloud()
BASE <- file.path("outputs_production", "S20261106_UAV_ALS_Dichte")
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
    f_thin <- file.path(ordner, "nlas_ausgeduennt.laz")
    n_ziel <- round(d * FLAECHE)
    if (n_ziel >= n_uav) stop("Zieldichte nicht kleiner als UAV-Dichte: ", d)
    if (!file.exists(f_thin)) {
      set.seed(42L); behalten <- logical(n_uav); behalten[sample.int(n_uav, n_ziel)] <- TRUE
      writeLAS(filter_poi(las, behalten), f_thin)
    }
    protokoll[[paste(m, tag)]] <- data.frame(methode = m, datensatz = ziel$datensatz[i], zieldichte = d,
                                             punkte_uav = n_uav, punkte_ausgeduennt = n_ziel,
                                             dichte_erreicht = n_ziel / FLAECHE, anteil = n_ziel / n_uav)
    t0 <- Sys.time()
    if (m == "A") {
      f_seg <- file.path(ordner, "seg_li2012_nlas_GNSS.laz")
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
      cmd <- sprintf("STUDY_FILTER <- 'MCC'; STUDY_SETTING <- 'R3'; STUDY_PCA <- 'P035'; STUDY_AREA <- 'application'; THIN_SEG <- '%s'; THIN_OUT_A <- '%s'; source('files_production/study_20261106_dichte/run_a_variant_ausduennung.R')",
                     f_seg, out)
    } else {
      out <- file.path(ordner, "stem_only")
      ergebnis <- file.path(out, "tree_tilt_results_stemonly_projectarea.csv")
      cmd <- sprintf("THIN_INPUT_B <- '%s'; THIN_OUT_B <- '%s'; source('files_production/study_20261106_dichte/phase2d_A50_ausduennung.R')",
                     f_thin, out)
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
                                                     quelle = "UAV-SfM ausgeduennt"), k)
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
