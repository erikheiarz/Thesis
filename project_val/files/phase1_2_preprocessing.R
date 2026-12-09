# =============================================================================
# MASTERARBEIT — PHASE 1 & 2: VORVERARBEITUNG (MULTI-PLOT)
#
# INTEGRIERT:
#   * Datengetriebene DTM-Wahl aus phase1a (best_dtm_combo.rds)
#   * Multi-LAS: mehrere LAS-Dateien (Plots) werden automatisch gemerged
#   * Multi-GNSS: alle GNSS-Referenz-CSVs werden zusammengefuehrt
#   * DTM-Statistik, GPS-Vergleich, CHM, Treetops, 4 Segmentierungen
#   * Kronenmetriken, comparison_seg_las.xlsx
#
# AUSFUEHRUNGSREIHENFOLGE:
#   1. phase1a_dtm_optimization.R  (vorab — erzeugt best_dtm_combo.rds)
#   2. phase1_2_preprocessing.R    (dieses Skript)
#   3. phase2b_segmentation_quality.R
#
# LITERATUR:
#   Dalponte & Coomes (2016) MEE 7(10). | Li et al. (2012) PE&RS 78(1).
#   Popescu & Wynne (2004) PE&RS 70(5). | Roussel et al. (2020) RSE 251.
#   Silva et al. (2016) MEE 7(5). | Zhang, K. et al. (2003) IEEE TGRS 41(4).
#   Zhang, W. et al. (2016) Remote Sensing 8(6).
# =============================================================================


# =============================================================================
# ABSCHNITT A — LIBRARIES + CONFIG
# =============================================================================

suppressPackageStartupMessages({
  library(lidR)
  library(terra)
  library(sf)
  library(ggplot2)
  library(dplyr)
  library(viridis)
  library(RColorBrewer)
  library(officer)
  library(flextable)
  library(writexl)
})

source("files/config.R")

options(rgl.useNULL = TRUE)
suppressPackageStartupMessages(library(rgl))


# =============================================================================
# ABSCHNITT A2 — MULTI-LAS + MULTI-GNSS PFADE
#
# Alle LAS-Dateien die GNSS-Referenzpunkte abdecken.
# readLAS() merged automatisch bei Vektor-Input (Roussel et al. 2020).
# =============================================================================

LAS_PATHS <- c(
  "data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID1_2.copc.laz..las",
  "data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID4.copc.laz..las",
  "data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID5_6.copc.laz..las",
  "data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID3.copc.laz"
)

# FIX (Flaechenhebel): LAS_PATHS war fest auf die vier Einzelausschnitte um die
# GNSS-Punkte verdrahtet und ignorierte PATH$las_raw. Bei aktivem Quadrat-Hebel
# lief Phase 1a damit auf dem 40x40-m-Quadrat (1.053.714 Punkte), Phase 1_2 und
# alles danach aber weiter auf den Ausschnitten (46.208 Punkte, 9.5 x 29.7 m) --
# Phase 2d fand entsprechend nur 27 Staemme auf einem schmalen Streifen.
# Jetzt liest Phase 1_2 dieselbe Eingangswolke wie die uebrige Kette.
if (exists("SQUARE_AOI_M") && !is.na(SQUARE_AOI_M) && file.exists(PATH$las_raw)) {
  LAS_PATHS <- PATH$las_raw
  cat(sprintf("  [AOI] Flaechenhebel aktiv -> Eingangswolke: %s\n",
              basename(PATH$las_raw)))
}

GNSS_PATHS <- c(
  #"data/GNSS/DT_s1/s1_DT.csv"
  "data/GNSS/DT_s2/s2_DT.csv"
)

# TRUE = s2_DT-Format (Name=Easting, Easting=Northing, Northing=Elevation)
GNSS_COLUMN_SHIFT <- TRUE


# =============================================================================
# ABSCHNITT B — VERZEICHNISSE + TRANSEKTPUNKTE
# =============================================================================

DIR_OUT     <- PATH$out_phase12
DIR_DTM     <- PATH$dtm_dir
DIR_CHM     <- PATH$chm_dir
DIR_TTOPS   <- PATH$ttops_dir
DIR_SEG     <- PATH$seg_dir
DIR_TABLE   <- PATH$table_dir
DIR_DTM_VAL <- file.path(DIR_OUT, "dtm_validation")

# Verzeichnisse anlegen (falls noch nicht vorhanden)
for (d in c(DIR_OUT, DIR_DTM, DIR_CHM, DIR_TTOPS, DIR_SEG, DIR_TABLE, DIR_DTM_VAL,
            file.path(DIR_OUT, "pmf"), file.path(DIR_OUT, "csf"), file.path(DIR_OUT, "mcc"),
            file.path(DIR_OUT, "dtm"), file.path(DIR_OUT, "comparison"),
            "outputs/A1_vorverarbeitung/data/seg_las/dalponte", "outputs/A1_vorverarbeitung/data/seg_las/li", "outputs/A1_vorverarbeitung/data/seg_las/silva")) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# P1/P2 Transektpunkte werden nach LAS-Laden aus dem Extent berechnet (s. Abschnitt C)


# =============================================================================
# ABSCHNITT C — ROHDATEN + GNSS LADEN (MULTI-PLOT)
# =============================================================================

cat("\n=== Phase 1 & 2: Vorverarbeitung (Multi-Plot) ===\n")

# --- LAS laden (Vektor → automatischer Merge) ---
existing_las <- LAS_PATHS[file.exists(LAS_PATHS)]
if (length(existing_las) == 0) stop("Keine LAS-Dateien gefunden.")
if (length(existing_las) < length(LAS_PATHS))
  warning(sprintf("%d von %d LAS nicht gefunden.",
                  length(LAS_PATHS) - length(existing_las), length(LAS_PATHS)))

las_raw <- readLAS(existing_las, select = "xyzrn")
if (npoints(las_raw) == 0) stop("LAS leer.")

cat(sprintf("\n--- LAS: %d Dateien | %d Punkte ---\n",
            length(existing_las), npoints(las_raw)))
print(sf::st_crs(las_raw))

# Transektpunkte aus LAS-Extent: Diagonale von SW nach NE
P1 <- c(min(las_raw$X), min(las_raw$Y))
P2 <- c(max(las_raw$X), max(las_raw$Y))
cat(sprintf("Transekt: P1=(%.1f, %.1f) → P2=(%.1f, %.1f)\n",
            P1[1], P1[2], P2[1], P2[2]))
cat(sprintf("Klassifikations-Verteilung:\n"))
print(table(las_raw$Classification))

plot(las_raw)

# --- GNSS laden (alle Plots zusammenfuehren) ---
existing_gnss <- GNSS_PATHS[file.exists(GNSS_PATHS)]
if (length(existing_gnss) == 0) stop("Keine GNSS-Dateien gefunden.")

pts_df <- dplyr::bind_rows(lapply(existing_gnss, function(f) {
  raw <- read.csv(f, stringsAsFactors = FALSE)
  if (GNSS_COLUMN_SHIFT) {
    data.frame(source = basename(f),
               Easting  = as.numeric(raw$Name),
               Northing = as.numeric(raw$Easting),
               Elevation = as.numeric(raw$Northing))
  } else {
    data.frame(source = basename(f),
               Easting  = as.numeric(raw$Easting),
               Northing = as.numeric(raw$Northing),
               Elevation = as.numeric(raw$Elevation))
  }
})) |> dplyr::filter(!is.na(Easting), !is.na(Northing), !is.na(Elevation))

cat(sprintf("\n--- GNSS: %d Punkte aus %d Dateien ---\n",
            nrow(pts_df), length(existing_gnss)))
print(pts_df |> dplyr::count(source, name = "n"))

pts <- sf::st_as_sf(pts_df, coords = c("Easting", "Northing"),
                    crs = sf::st_crs(las_raw))


# =============================================================================
# ABSCHNITT D — BODENKLASSIFIKATION (datengetrieben aus Phase 1a)
# =============================================================================

# Phase 1a Output-Pfad (DTM-Optimierung)
# FIX (Flaechenhebel): war fest auf den Originalbaum verdrahtet. Im Variantenlauf
# haette Phase 1_2 damit die DTM-Entscheidung der ALTEN Flaeche uebernommen statt
# der auf dem Quadrat gerechneten. OUT_ROOT kommt aus config.R und zeigt je nach
# Hebel auf outputs/ oder outputs/<tag>/.
DECISION_PATH <- file.path(OUT_ROOT, "A0_parametersuche", "best_dtm_combo.rds")

# 23.10.2026: Die Kalibrierwolke wird nicht mehr selbst klassifiziert. Sie wird
# aus der Klassifikation der ganzen Flaeche (Schritt B01, Rezept aus A0)
# ausgeschnitten, ihr DTM ist ein Ausschnitt des Ganzflaechen-DTM. Kalibrier-
# und Anwendungsflaeche haben damit Punkt fuer Punkt dieselbe Vorverarbeitung.
AUS_GANZFLAECHE <- TRUE
if (!isTRUE(AUS_GANZFLAECHE))
  stop("Nur die gemeinsame CSF-Ganzflaechen-Vorverarbeitung aus B01 ist erlaubt")
GANZ_GND  <- "../project/outputs_production/B01_gelaende/dtm/las_gnd_kette.laz"
GANZ_NLAS <- "../project/outputs_production/B01_gelaende/seg_las/nlas.laz"
GANZ_DTM  <- "../project/outputs_production/B01_gelaende/dtm/dtm_kette.tif"
schluessel <- function(d) paste(round(d$X * 1000), round(d$Y * 1000), round(d$Z * 1000))

if (!AUS_GANZFLAECHE) {
if (file.exists(DECISION_PATH)) {
  
  decision <- readRDS(DECISION_PATH)
  
  cat(sprintf(
    paste0("\n=== DTM-Entscheidung aus Phase 1a geladen ===\n",
           "  Klassifikation: %s (%s)\n",
           "  Interpolation:  %s\n",
           "  RMSE = %.4f m | Bias = %+.4f m | MAE = %.4f m\n",
           "  n = %d GNSS-Punkte | %d Plots\n",
           "  Datum: %s\n"),
    decision$classify_algo, decision$classify_params,
    decision$interpolate_algo,
    decision$rmse_m, decision$bias_m, decision$mae_m,
    decision$n_validation,
    ifelse(is.null(decision$n_plots), 1, decision$n_plots),
    decision$date_optimized
  ))
  
  best_classify    <- decision$classify_algo
  best_interpolate <- decision$interpolate_algo
  
  # Optimale LAS aus Phase 1a laden (vermeidet Neuberechnung)
  if (!is.null(decision$las_path) && file.exists(decision$las_path)) {
    las_gnd <- readLAS(decision$las_path)
    cat(sprintf("  Optimale LAS geladen: %s\n", decision$las_path))
  } else {
    warning("LAS aus Phase 1a nicht gefunden. Neuberechnung mit Fallback-Parametern.")
    las_gnd <- NULL
  }
  
  # Alle drei Klassifikationen fuer Transektvergleich (falls vorhanden)
  las_pmf <- if (file.exists(PATH$las_pmf)) readLAS(PATH$las_pmf) else NULL
  las_csf <- if (file.exists(PATH$las_csf)) readLAS(PATH$las_csf) else NULL
#   las_mcc <- if (file.exists(PATH$las_mcc)) readLAS(PATH$las_mcc) else NULL
  las_mcc <- NULL
  
  # Falls optimale LAS nicht geladen: aus Einzeldateien waehlen
  if (is.null(las_gnd)) {
    las_gnd <- switch(best_classify,
                      "PMF" = las_pmf,
                      "CSF" = las_csf,
#                       "MCC" = las_mcc,
                      NULL)
  }
  
} else {
  
  warning("Phase 1a-Ergebnis nicht gefunden. Fallback: alle 3 Algorithmen mit Standardparametern.")
  
  best_classify    <- "CSF"
  best_interpolate <- "TIN"
  
  las_pmf <- classify_ground(las_raw,
                             algorithm = pmf(ws = c(3,6,9), th = c(0.05,0.20,0.20)))
  writeLAS(las_pmf, PATH$las_pmf)
  
  las_csf <- classify_ground(las_raw, algorithm = csf(
    sloop_smooth = FALSE, class_threshold = 0.5,
    cloth_resolution = 0.5, time_step = 0.65))
  writeLAS(las_csf, PATH$las_csf)
  
#   las_mcc <- classify_ground(las_raw, algorithm = mcc(s = 1.5, t = 0.5))
#   writeLAS(las_mcc, PATH$las_mcc)
  las_mcc <- NULL
  
  las_gnd <- las_csf
}
}   # Ende !AUS_GANZFLAECHE

if (AUS_GANZFLAECHE) {
  source("../project/files_production/dtm_rezept.R")
  W <- dtm_wahl()
  best_classify    <- W$cls_algo
  best_interpolate <- W$int_method
  las_pmf <- NULL; las_csf <- NULL; las_mcc <- NULL
  for (f in c(GANZ_GND, GANZ_NLAS, GANZ_DTM))
    if (!file.exists(f)) stop("Ganzflaechenprodukt fehlt: ", f, " - zuerst Schritt B01 rechnen")
  .ganz <- readLAS(GANZ_GND)
  .sel  <- schluessel(.ganz@data) %in% schluessel(las_raw@data)
  if (sum(.sel) != npoints(las_raw))
    stop("Kalibrierwolke nicht eindeutig in der Ganzflaechenwolke: ", sum(.sel), " von ", npoints(las_raw))
  las_gnd <- filter_poi(.ganz, .sel)
  rm(.ganz); invisible(gc())
  cat(sprintf(paste0("\n=== Kalibrierwolke aus der Ganzflaechen-Klassifikation (B01) ===\n",
                     "  Rezept: %s\n  %d Punkte, %.1f %% Boden\n"),
              dtm_rezept_text(W), npoints(las_gnd), 100 * mean(las_gnd$Classification == 2L)))
}

# Sicherheitscheck
if (is.null(las_gnd))
  stop("las_gnd ist NULL. Phase 1a ausfuehren oder Fallback-Pfade pruefen.")

writeLAS(las_gnd, PATH$las_gnd)

# KEIN hardcoded Ueberschreiben mehr (Zeile 190 im Original war:
#   las_gnd = readLAS(PATH$las_csf)   ← BUG: ignorierte Phase-1a-Entscheidung)

cat(sprintf(
  "\nGewaehlte Klassifikation: %s\nBodenpunkte: %d von %d (%.1f%%)\n",
  best_classify,
  sum(las_gnd$Classification == 2L),
  npoints(las_gnd),
  100 * mean(las_gnd$Classification == 2L)
))

# --- Vergleich Bodenpunkte: PMF vs. CSF vs. MCC ---
# gnd_compare <- list(PMF = las_pmf, CSF = las_csf, MCC = las_mcc)
gnd_compare <- list(CSF = las_csf)
gnd_compare <- gnd_compare[!vapply(gnd_compare, is.null, logical(1))]

if (length(gnd_compare) > 1) {
  cat("\n--- Bodenpunkte-Vergleich (alle Algorithmen) ---\n")
  gnd_stats <- data.frame(
    Algorithmus   = names(gnd_compare),
    n_total       = vapply(gnd_compare, npoints, integer(1)),
    n_ground      = vapply(gnd_compare, function(l) sum(l$Classification == 2L), integer(1)),
    pct_ground    = vapply(gnd_compare, function(l) 100 * mean(l$Classification == 2L), numeric(1)),
    n_nonground   = vapply(gnd_compare, function(l) sum(l$Classification != 2L), integer(1)),
    pct_nonground = vapply(gnd_compare, function(l) 100 * mean(l$Classification != 2L), numeric(1))
  )
  gnd_stats <- gnd_stats[order(-gnd_stats$pct_ground), ]
  print(gnd_stats, row.names = FALSE)
  cat(sprintf("  → Aggressivster: %s (%.1f%% Boden)\n",
              gnd_stats$Algorithmus[1], gnd_stats$pct_ground[1]))
  cat(sprintf("  → Konservativster: %s (%.1f%% Boden)\n",
              gnd_stats$Algorithmus[nrow(gnd_stats)], gnd_stats$pct_ground[nrow(gnd_stats)]))

  write.csv(gnd_stats,
            file.path(DIR_OUT, "comparison/ground_classification_comparison.csv"),
            row.names = FALSE)
}


# =============================================================================
# ABSCHNITT D2 — TRANSEKTVERGLEICH (alle drei Algorithmen)
# =============================================================================

plot_transect <- function(las_c, algo_name) {
  tr  <- clip_transect(las_c, P1, P2, width = 5, xz = TRUE)
  df  <- tr@data
  df$label <- ifelse(df$Classification == 2L, "Ground", "Non-ground")
  ggplot(df, aes(X, Z, color = label)) +
    geom_point(size = 0.5) +
    coord_equal() +
    theme_minimal() +
    scale_color_manual(values = c("Ground" = "sienna3", "Non-ground" = "forestgreen")) +
    labs(title = paste("Transekt -", algo_name),
         x = "X (m)", y = "Z (m)", color = "Klasse")
}

if (!is.null(las_pmf)) {
  p_t1 <- plot_transect(las_pmf, "PMF")
  print(p_t1)
  ggsave(file.path(DIR_OUT, "pmf/transect_pmf.png"), p_t1, width = 9, height = 4, dpi = 300)
}
if (!is.null(las_csf)) {
  p_t2 <- plot_transect(las_csf, "CSF")
  print(p_t2)
  ggsave(file.path(DIR_OUT, "csf/transect_csf.png"), p_t2, width = 9, height = 4, dpi = 300)
}
# if (!is.null(las_mcc)) {
#   p_t3 <- plot_transect(las_mcc, "MCC")
#   print(p_t3)
#   ggsave(file.path(DIR_OUT, "mcc/transect_mcc.png"), p_t3, width = 9, height = 4, dpi = 300)
# }


# =============================================================================
# ABSCHNITT D3 — BODENPUNKTE-VISUALISIERUNG
# =============================================================================

gnd <- filter_ground(las_gnd)
plot(gnd, size = 3, bg = "white", main = "Bodenpunkte (gewaehlter Algorithmus)")


# =============================================================================
# ABSCHNITT E — DTM-ERSTELLUNG + STATISTIK
# =============================================================================

if (AUS_GANZFLAECHE) {
  # DTM = Ganzflaechen-DTM (B01). Normalisiert wird mit dem VOLLEN Raster: ein
  # Zuschnitt aendert die Gleitkomma-Aufloesung (0.1499999999994 statt
  # 0.1499999999999) und verschiebt Punkte an Zellgrenzen in die Nachbarzelle
  # (geprueft am 23.10.2026: 350 von 46 208 Hoehen bis 0,21 m anders). Der
  # Ausschnitt wird nur als Datei fuer Abbildungen abgelegt.
  dtm <- terra::rast(GANZ_DTM)
  terra::writeRaster(terra::crop(dtm, terra::ext(min(las_gnd$X) - 1, max(las_gnd$X) + 1, min(las_gnd$Y) - 1,
                                                 max(las_gnd$Y) + 1), snap = "out"),
                     file.path(DIR_DTM, sprintf("%s_dtm_kette_UAV_GNSS.tif", W$cls_id)), overwrite = TRUE)
  dtm_stats <- data.frame(Methode = dtm_kennung(W), Min = global(dtm, "min", na.rm = TRUE)[[1]],
                          Max = global(dtm, "max", na.rm = TRUE)[[1]], Mean = global(dtm, "mean", na.rm = TRUE)[[1]],
                          SD = global(dtm, "sd", na.rm = TRUE)[[1]])
  write.csv(dtm_stats, file.path(DIR_OUT, "dtm/dtm_stats.csv"), row.names = FALSE)
} else {
cat("\n--- DTM-Erstellung mit 3 Interpolationsmethoden ---\n")

# dtm_knn     <- rasterize_terrain(las_gnd, res = 0.15, algorithm = knnidw(k = 10L, p = 2))
dtm_knn     <- rasterize_terrain(las_gnd, res = 0.15, algorithm = knnidw(k = 15L, p = 1))
dtm_tin     <- rasterize_terrain(las_gnd, res = 0.15, algorithm = tin())

dtm_kriging_path <- file.path(DIR_DTM, sprintf("dtm_%s_Kriging.tif", best_classify))
if (file.exists(dtm_kriging_path)) {
  dtm_kriging <- terra::rast(dtm_kriging_path)
  cat(sprintf("Kriging-DTM aus Phase 1a geladen: %s\n", basename(dtm_kriging_path)))
} else {
  dtm_kriging <- rasterize_terrain(las_gnd, res = 0.15, algorithm = kriging(k = 20L))
}

plot(dtm_tin,     col = gray(1:50/50), main = "DTM TIN")
plot(dtm_knn,     col = gray(1:50/50), main = "DTM KNN-IDW")
plot(dtm_kriging, col = gray(1:50/50), main = "DTM Kriging")

plot_dtm3d(dtm_tin, bg = "white")

# Dynamische Dateinamen (best_classify statt hardcoded "CSF")
terra::writeRaster(dtm_knn,
                   file.path(DIR_DTM, sprintf("%s_dtm_knn_UAV_GNSS.tif", best_classify)),
                   overwrite = TRUE)
terra::writeRaster(dtm_tin,
                   file.path(DIR_DTM, sprintf("%s_dtm_tin_UAV_GNSS.tif", best_classify)),
                   overwrite = TRUE)
terra::writeRaster(dtm_kriging,
                   file.path(DIR_DTM, sprintf("%s_dtm_kriging_UAV_GNSS.tif", best_classify)),
                   overwrite = TRUE)

dtm_stats <- data.frame(
  Methode = c("KNN-IDW", "TIN", "Kriging"),
  Min  = c(global(dtm_knn,"min",na.rm=TRUE)[[1]], global(dtm_tin,"min",na.rm=TRUE)[[1]], global(dtm_kriging,"min",na.rm=TRUE)[[1]]),
  Max  = c(global(dtm_knn,"max",na.rm=TRUE)[[1]], global(dtm_tin,"max",na.rm=TRUE)[[1]], global(dtm_kriging,"max",na.rm=TRUE)[[1]]),
  Mean = c(global(dtm_knn,"mean",na.rm=TRUE)[[1]],global(dtm_tin,"mean",na.rm=TRUE)[[1]],global(dtm_kriging,"mean",na.rm=TRUE)[[1]]),
  SD   = c(global(dtm_knn,"sd",na.rm=TRUE)[[1]],  global(dtm_tin,"sd",na.rm=TRUE)[[1]],  global(dtm_kriging,"sd",na.rm=TRUE)[[1]])
)
dtm_stats[, -1] <- round(dtm_stats[, -1], 3)
cat("\n--- DTM-Statistik ---\n"); print(dtm_stats)
write.csv(dtm_stats, file.path(DIR_OUT, "dtm/dtm_stats.csv"), row.names = FALSE)

dtm <- switch(best_interpolate,
              "TIN"     = dtm_tin,
              "KNN"     = dtm_knn,
              "Kriging" = dtm_kriging,
              dtm_tin)
}   # Ende !AUS_GANZFLAECHE


# =============================================================================
# ABSCHNITT F — DTM-VALIDIERUNG GEGEN GNSS (alle Plots)
# =============================================================================

cat("\n--- DTM-Validierung gegen GNSS ---\n")

gps_val <- pts_df
gps_val$z_ground <- gps_val$Elevation - ROVER_H

pts_val <- terra::vect(gps_val, geom = c("Easting", "Northing"), crs = crs(dtm))

gps_val$dtm_z  <- terra::extract(dtm, pts_val, method = "bilinear")[, 2]
gps_val$resid  <- gps_val$dtm_z - gps_val$z_ground

valid <- is.finite(gps_val$resid)
ME   <- mean(gps_val$resid[valid])
RMSE <- sqrt(mean(gps_val$resid[valid]^2))
SD   <- sd(gps_val$resid[valid])

cat(sprintf("  %s + %s: ME=%.4f m | RMSE=%.4f m | SD=%.4f m | n=%d\n",
            best_classify, best_interpolate, ME, RMSE, SD, sum(valid)))

# Pro Plot
cat("\n  Pro Plot:\n")
gps_val |>
  dplyr::filter(valid) |>
  dplyr::group_by(source) |>
  dplyr::summarise(n = dplyr::n(),
                   rmse = round(sqrt(mean(resid^2)), 4),
                   bias = round(mean(resid), 4), .groups = "drop") |>
  print(n = Inf)

write.csv(gps_val, file.path(DIR_DTM_VAL,
                             sprintf("%s_%s_dtm_gps_comparison.csv", best_classify, best_interpolate)),
          row.names = FALSE)

plot(dtm); points(pts_val, col = "red", pch = 16)
hist(gps_val$resid[valid],
     main = sprintf("DTM(%s_%s) vs. GNSS (n=%d, %d Plots)",
                    best_classify, best_interpolate, sum(valid), length(existing_gnss)),
     xlab = "Differenz (m)", col = "steelblue", border = "white")


# =============================================================================
# ABSCHNITT G — HOEHENNORMALISIERUNG
# =============================================================================

set.seed(MASTER_SEED)
nlas <- normalize_height(las_gnd, dtm)
if (AUS_GANZFLAECHE) {
  # Gegenprobe: dieselben Hoehen wie in der normalisierten Ganzflaechenwolke (B01)
  .gn <- readLAS(GANZ_NLAS, select = "xyz")
  .ok <- schluessel(nlas@data) %in% schluessel(.gn@data)
  rm(.gn); invisible(gc())
  if (!all(.ok)) stop(sum(!.ok), " Kalibrierpunkte haben eine andere normalisierte Hoehe als in B01")
  cat(sprintf("  Normalisierte Hoehen: alle %d Punkte gleich der Ganzflaechenwolke (B01)\n", length(.ok)))
}

gnd_las  <- filter_ground(nlas)
ground_z <- gnd_las$Z

cat(sprintf(
  "\n--- Normalisierung QC ---\nBodenpunkte Z: min=%.3f | max=%.3f | mean=%.4f m\n",
  min(ground_z, na.rm = TRUE), max(ground_z, na.rm = TRUE),
  mean(ground_z, na.rm = TRUE)))

pct_bad <- 100 * mean(abs(ground_z) > 0.10, na.rm = TRUE)
cat(sprintf("|Z| > 0.1 m: %.1f%% (Ziel < 5%%)\n", pct_bad))

z_lo <- min(floor(min(ground_z, na.rm = TRUE) * 10) / 10 - 0.05, -0.3)
z_hi <- max(ceiling(max(ground_z, na.rm = TRUE) * 10) / 10 + 0.05,  0.3)
hist(ground_z, breaks = seq(z_lo, z_hi, by = 0.01),
     main = "Z der Bodenpunkte nach Normalisierung",
     xlab = "Z (m)", col = "steelblue", border = "white")
abline(v = 0, col = "red", lwd = 2, lty = 2)
abline(v = c(-0.1, 0.1), col = "orange", lwd = 1, lty = 3)

plot(nlas, size = 4, bg = "white", main = "Normalisierte Punktwolke")
writeLAS(nlas, PATH$nlas_cached)


# =============================================================================
# ABSCHNITT H — CHM-VARIANTEN-VERGLEICH
# =============================================================================

cat("\n--- CHM-Erstellung ---\n")

chm_p2r_02       <- rasterize_canopy(nlas, 0.20, p2r(subcircle = 0.2), pkg = "terra")
chm_p2r_05       <- rasterize_canopy(nlas, 0.50, p2r(subcircle = 0.2), pkg = "terra")
chm_pitfree_02_1 <- rasterize_canopy(nlas, 0.20, pitfree(),            pkg = "terra")
chm_pitfree_02_2 <- rasterize_canopy(nlas, 0.20, pitfree(subcircle = 0.2), pkg = "terra")

kernel <- matrix(1, 3, 3)
chm_p2r_02_smoothed <- terra::focal(chm_p2r_02, w = kernel, fun = median, na.rm = TRUE)
chm_p2r_05_smoothed <- terra::focal(chm_p2r_05, w = kernel, fun = median, na.rm = TRUE)

fill.na <- function(x, i = 5) if (is.na(x)[i]) mean(x, na.rm = TRUE) else x[i]
chm_filled   <- terra::focal(chm_p2r_02, w = matrix(1,3,3), fun = fill.na)
chm_smoothed <- terra::focal(chm_p2r_02, w = matrix(1,3,3), fun = mean, na.rm = TRUE)

chms <- c(chm_p2r_02, chm_filled, chm_smoothed)
names(chms) <- c("Base", "Filled", "Smoothed")
plot(chms, col = height.colors(25))

chm_final <- chm_p2r_02_smoothed

out_chm <- file.path(
  DIR_CHM,
  sprintf("chm_%s_%s_p2r_02_smoothed.tif",
          best_classify, best_interpolate)
)
               


# =============================================================================
# ABSCHNITT I — BAUMSPITZENERKENNUNG (Popescu & Wynne 2004)
# =============================================================================

f_ws <- function(x) pmin(3, pmax(1.2, 0.08 * x + 1.2))

ttops_ws15 <- locate_trees(chm_final, lmf(ws = 1.5))
ttops_ws20 <- locate_trees(chm_final, lmf(ws = 2.0))
ttops_fws  <- locate_trees(chm_final, lmf(f_ws))

png(file.path(DIR_TTOPS, "lmf_window_comparison.png"),
    width = 1500, height = 600, res = 100)
par(mfrow = c(1, 3))
plot(chm_final, col = height.colors(50),
     main = sprintf("lmf ws=1.5 (n=%d)", nrow(ttops_ws15)))
plot(sf::st_geometry(ttops_ws15), add = TRUE, pch = 3, cex = 0.5)
plot(chm_final, col = height.colors(50),
     main = sprintf("lmf f_ws (n=%d)", nrow(ttops_fws)))
plot(sf::st_geometry(ttops_fws), add = TRUE, pch = 3, cex = 0.5)
plot(chm_final, col = height.colors(50),
     main = sprintf("lmf ws=2.0 (n=%d)", nrow(ttops_ws20)))
plot(sf::st_geometry(ttops_ws20), add = TRUE, pch = 3, cex = 0.5)
par(mfrow = c(1, 1))
dev.off()

heights <- seq(0, 20, 0.5)
png(file.path(DIR_TTOPS, "adaptive_window_function.png"),
    width = 800, height = 600, res = 120)
plot(heights, f_ws(heights), type = "l", ylim = c(1, 3.2), lwd = 2, col = "#185FA5",
     main = "Adaptive Fensterfunktion (Popescu & Wynne 2004)",
     xlab = "Hoehe (m)", ylab = "ws (m)")
grid()
dev.off()

ttops <- ttops_fws
cat(sprintf("\n%d Baumspitzen (adaptive lmf)\n", nrow(ttops)))
cat(sprintf("Mittlere Baumspitzenhoehe: %.1f m\n", mean(ttops$Z, na.rm = TRUE)))

plot(sf::st_geometry(ttops), pch = 3, col = "red", main = "Baumspitzen + GNSS")
plot(sf::st_geometry(pts), add = TRUE, pch = 16, col = "blue")


# =============================================================================
# ABSCHNITT I2 — MANUELLE SAATPUNKTE FUER PROBLEMPAARE (gekippte Baeume)
#
# Hintergrund: Stark gekippte Baeume (>~20 deg) ueberhaengen mit ihrer Krone
# den aufrechten Baum darunter. lmf() findet fuer das Paar nur EINEN Peak im
# CHM, da beide Kronen als zusammenhaengender Hoehenzug erscheinen.
# Loesung: Fehlende Baumspitzen manuell als sf-Punkte ergaenzen.
#
# Koordinaten ablesen (QGIS):
#   1. chm_CSF_TIN_p2r_02_smoothed.tif als Raster laden
#   2. Symbology: Singleband pseudocolor, Viridis, Classify
#   3. Info-Werkzeug (Strg+Shift+I) auf Spitze des gekippten Baums klicken
#      -> X, Y, Z (Bandwert) im Panel ablesen
#   4. Dasselbe fuer Spitze des aufrechten Baums
#   5. Werte unten in manual_tops_df eintragen
# =============================================================================

manual_tops_df <- data.frame(
  treeID = c(9001L, 9002L, 9003L, 9004L, 9005L),
  X      = c(562734.10, 562735.12, 562736.87, 562735.40, 562735.59),   # ← Easting beider Spitzen
  Y      = c(7549212.08, 7549211.64, 7549208.91, 7549208.65, 7549207.65),   # ← Northing beider Spitzen
  Z      = c(4.653, 2.696, 2.953, 4.435, 4.144)    # ← CHM-Hoehe beider Spitzen
)

if (all(!is.na(manual_tops_df$X))) {
  
  manual_tops_sf <- sf::st_as_sf(
    manual_tops_df,
    coords = c("X", "Y", "Z"),
    crs    = sf::st_crs(ttops)
  )
  manual_tops_sf$Z <- manual_tops_df$Z
  
  # Spalten auf ttops angleichen
  missing_cols <- setdiff(names(ttops), names(manual_tops_sf))
  for (col in missing_cols) manual_tops_sf[[col]] <- NA
  manual_tops_sf <- manual_tops_sf[, names(ttops)]
  
  n_before <- nrow(ttops)
  ttops    <- rbind(ttops, manual_tops_sf)
  
  cat(sprintf("\n[I2] %d manuelle Baumspitzen ergaenzt → ttops: %d → %d\n",
              nrow(manual_tops_df), n_before, nrow(ttops)))
  
  MANUAL_TOPS_ACTIVE <- TRUE
  
} else {
  message("[I2] Manuelle Saatpunkte noch nicht eingetragen (NA). ",
          "Koordinaten aus QGIS ablesen und in manual_tops_df eintragen.")
  MANUAL_TOPS_ACTIVE <- FALSE
}


ttops_tab <- cbind(sf::st_coordinates(ttops), sf::st_drop_geometry(ttops))
write.csv(ttops_tab,
          file.path(DIR_TTOPS, sprintf("ttops_fws_%s_%s.csv",
                                       best_classify, best_interpolate)),
          row.names = FALSE)

x3d <- plot(nlas, bg = "white", size = 4)
add_treetops3d(x3d, ttops)

# CHM-Varianten + Baumspitzen
ttops_p2r_02  <- locate_trees(chm_p2r_02,          lmf(f_ws))
ttops_p2r_05  <- locate_trees(chm_p2r_05,          lmf(f_ws))
ttops_pf_02_1 <- locate_trees(chm_pitfree_02_1,    lmf(f_ws))
ttops_pf_02_2 <- locate_trees(chm_pitfree_02_2,    lmf(f_ws))
ttops_sm_02   <- locate_trees(chm_p2r_02_smoothed, lmf(f_ws))
ttops_sm_05   <- locate_trees(chm_p2r_05_smoothed, lmf(f_ws))

png(file.path(DIR_TTOPS, "chm_variants_with_ttops.png"),
    width = 1400, height = 1800, res = 100)
par(mfrow = c(3, 2))
col <- height.colors(50)
plot(chm_p2r_02,          main=sprintf("P2R 0.2 (n=%d)",          nrow(ttops_p2r_02)),  col=col)
plot(sf::st_geometry(ttops_p2r_02), add=TRUE, pch=3)
plot(chm_p2r_05,          main=sprintf("P2R 0.5 (n=%d)",          nrow(ttops_p2r_05)),  col=col)
plot(sf::st_geometry(ttops_p2r_05), add=TRUE, pch=3)
plot(chm_p2r_02_smoothed, main=sprintf("P2R 0.2 smooth (n=%d)",   nrow(ttops_sm_02)),   col=col)
plot(sf::st_geometry(ttops_sm_02), add=TRUE, pch=3)
plot(chm_p2r_05_smoothed, main=sprintf("P2R 0.5 smooth (n=%d)",   nrow(ttops_sm_05)),   col=col)
plot(sf::st_geometry(ttops_sm_05), add=TRUE, pch=3)
plot(chm_pitfree_02_1,    main=sprintf("Pitfree 0.2 (n=%d)",      nrow(ttops_pf_02_1)), col=col)
plot(sf::st_geometry(ttops_pf_02_1), add=TRUE, pch=3)
plot(chm_pitfree_02_2,    main=sprintf("Pitfree 0.2 sub (n=%d)",  nrow(ttops_pf_02_2)), col=col)
plot(sf::st_geometry(ttops_pf_02_2), add=TRUE, pch=3)
par(mfrow = c(1, 1))
dev.off()


# =============================================================================
# ABSCHNITT J — VIER SEGMENTIERUNGSALGORITHMEN
# =============================================================================

transfer_treeID <- function(seglas_src, las_target, algo_name) {
  if (npoints(seglas_src) != npoints(las_target))
    stop(sprintf("%s: npoints mismatch (%d != %d).",
                 algo_name, npoints(seglas_src), npoints(las_target)))
  las_target@data$treeID <- seglas_src@data$treeID
  las_target
}

nlas_noground <- filter_poi(nlas, Classification != 2)

# Schwelle: Punkte unterhalb MIN_Z_SEG werden nach Segmentierung
# aus dem RANSAC-Output entfernt (Moosschicht, Fehlklassifikation)
MIN_Z_SEG <- 0.3

# --- J1: DALPONTE 2016 ---
cat("\n--- Segmentierung Dalponte2016 ---\n")
set.seed(MASTER_SEED)
algo_dal <- dalponte2016(chm = chm_final, treetops = ttops,
                         th_tree = 2.0, th_seed = 0.35, th_cr = 0.45, max_cr = 10)
seglas_dal <- segment_trees(nlas, algo_dal)
.hmax <- tapply(seglas_dal@data$Z, seglas_dal@data$treeID, max)
seglas_dal@data$treeID[seglas_dal@data$treeID %in% as.numeric(names(.hmax)[.hmax < 1.5])] <- NA
plot(seglas_dal, bg = "white", size = 4, color = "treeID", main = "Dalponte2016")
rglwidget()
las_gnd_dal <- transfer_treeID(seglas_dal, las_gnd, "Dalponte2016")
writeLAS(seglas_dal,  file.path(DIR_SEG, "segmentierte_punktwolke_dalponte_nlas_GNSS.laz"))
writeLAS(las_gnd_dal, file.path(DIR_SEG, "segmentierte_punktwolke_dalponte_las_GNSS.laz"))
cat(sprintf("Dalponte2016: %d Baeume\n",
            length(unique(seglas_dal@data$treeID[!is.na(seglas_dal@data$treeID)]))))

# --- J2: LI 2012 ---
cat("\n--- Segmentierung Li2012 ---\n")
set.seed(MASTER_SEED)
algo_li <- li2012(dt1 = 0.8, dt2 = 1.5, Zu = 10, R = 0, hmin = 2.0, speed_up = 2)
seglas_li     <- segment_trees(nlas_noground, algo_li)
.hmax <- tapply(seglas_li@data$Z, seglas_li@data$treeID, max)
seglas_li@data$treeID[seglas_li@data$treeID %in% as.numeric(names(.hmax)[.hmax < 1.5])] <- NA
seglas_li_las <- segment_trees(las_gnd, algo_li)
plot(seglas_li, color = "treeID", bg = "white", size = 4, main = "Li2012")
las_gnd_li <- if (npoints(seglas_li_las) == npoints(las_gnd)) {
  transfer_treeID(seglas_li_las, las_gnd, "Li2012")
} else { seglas_li_las }
writeLAS(seglas_li,     file.path(DIR_SEG, "segmentierte_punktwolke_li2012_nlas_GNSS.laz"))
writeLAS(seglas_li_las, file.path(DIR_SEG, "segmentierte_punktwolke_li2012_las_GNSS.laz"))
cat(sprintf("Li2012: %d Baeume\n",
            length(unique(seglas_li@data$treeID[!is.na(seglas_li@data$treeID)]))))

# --- J3: SILVA 2016 ---
cat("\n--- Segmentierung Silva2016 ---\n")
set.seed(MASTER_SEED)
algo_sil <- silva2016(chm_final, ttops, max_cr_factor = 0.45, exclusion = 0.35, ID = "treeID")
seglas_sil <- segment_trees(nlas, algo_sil)
.hmax <- tapply(seglas_sil@data$Z, seglas_sil@data$treeID, max)
seglas_sil@data$treeID[seglas_sil@data$treeID %in% as.numeric(names(.hmax)[.hmax < 1.5])] <- NA
plot(seglas_sil, bg = "white", size = 4, color = "treeID", main = "Silva2016")
las_gnd_sil <- transfer_treeID(seglas_sil, las_gnd, "Silva2016")
writeLAS(seglas_sil,  file.path(DIR_SEG, "segmentierte_punktwolke_silva2016_nlas_GNSS.laz"))
writeLAS(las_gnd_sil, file.path(DIR_SEG, "segmentierte_punktwolke_silva2016_las_GNSS.laz"))
cat(sprintf("Silva2016: %d Baeume\n",
            length(unique(seglas_sil@data$treeID[!is.na(seglas_sil@data$treeID)]))))

# --- J4: WATERSHED ---
cat("\n--- Segmentierung Watershed ---\n")
ebimage_avail <- tryCatch({
  suppressPackageStartupMessages(library(EBImage)); TRUE
}, error = function(e) FALSE)

if (ebimage_avail) {
  set.seed(MASTER_SEED)
  seglas_ws <- segment_trees(nlas, lidR::watershed(chm_final, th_tree = 2))
  .hmax <- tapply(seglas_ws@data$Z, seglas_ws@data$treeID, max)
  seglas_ws@data$treeID[seglas_ws@data$treeID %in% as.numeric(names(.hmax)[.hmax < 1.5])] <- NA
  plot(seglas_ws, color = "treeID", bg = "white", size = 3, main = "Watershed")
  las_gnd_ws <- transfer_treeID(seglas_ws, las_gnd, "Watershed")
  writeLAS(seglas_ws,  file.path(DIR_SEG, "segmentierte_punktwolke_watershed_nlas_GNSS.laz"))
  writeLAS(las_gnd_ws, file.path(DIR_SEG, "segmentierte_punktwolke_watershed_las_GNSS.laz"))
  cat(sprintf("Watershed: %d Baeume\n",
              length(unique(seglas_ws@data$treeID[!is.na(seglas_ws@data$treeID)]))))
} else {
  warning("EBImage nicht installiert — Watershed uebersprungen.")
  seglas_ws <- NULL; las_gnd_ws <- NULL
}


# --- J4b: STANDARD-SEGMENTIERUNG FUER PHASE 3 (RANSAC) ---
# Wenn manuelle Saatpunkte aktiv: Dalponte liefert die sauberste Trennung
# der gekippten Baeume → als Referenz fuer Phase 3 verwenden.
# Ohne manuelle Saatpunkte: Li2012 als Fallback (keine ttops noetig).
if (MANUAL_TOPS_ACTIVE) {
  seg_filtered <- filter_poi(seglas_dal, Classification != 2 & Z > MIN_Z_SEG)
  writeLAS(seg_filtered, PATH$las_seg)
  cat(sprintf("[J4b] Phase-3-Input: DALPONTE2016 (Bodenfilter: Class!=2 & Z>%.1f m)\n", MIN_Z_SEG))
  cat(sprintf("       %d → %d Punkte (%.1f%% entfernt) → %s\n",
              npoints(seglas_dal), npoints(seg_filtered),
              100 * (1 - npoints(seg_filtered) / npoints(seglas_dal)),
              PATH$las_seg))
} else {
  # Li2012 segmentiert bereits auf nlas_noground (Classification != 2)
  # Kein zusaetzlicher Z-Filter noetig — RANSAC ist robust gegen Ausreisser
  writeLAS(seglas_li, PATH$las_seg)
  cat(sprintf("[J4b] Phase-3-Input: LI2012 (Bodenfilter: Classification!=2) → %s\n",
              PATH$las_seg))
}


# --- J5: VERGLEICHSTABELLE ---
count_trees    <- function(x) if(is.null(x)) NA_integer_ else
  length(unique(x@data$treeID[!is.na(x@data$treeID)]))
unseg_percent  <- function(x) if(is.null(x)) NA_real_ else
  round(100 * mean(is.na(x@data$treeID)), 2)

comparison_seg <- data.frame(
  Algorithmus = c("Dalponte2016", "Li2012", "Silva2016", "Watershed"),
  Baeume      = c(count_trees(seglas_dal), count_trees(seglas_li),
                  count_trees(seglas_sil), count_trees(seglas_ws)),
  Unseg_Pct   = c(unseg_percent(seglas_dal), unseg_percent(seglas_li),
                  unseg_percent(seglas_sil), unseg_percent(seglas_ws))
)
cat("\n=== Segmentierungsvergleich ===\n"); print(comparison_seg)
write_xlsx(comparison_seg, file.path(DIR_OUT, "comparison/comparison_seg_las.xlsx"))
write.csv(comparison_seg,  file.path(DIR_OUT, "comparison/comparison_seg_las.csv"), row.names = FALSE)


# =============================================================================
# ABSCHNITT K — KRONENMETRIKEN
# =============================================================================

cat("\n--- Kronenmetriken (Dalponte als Referenz) ---\n")
crowns    <- crown_metrics(seglas_dal, func = .stdtreemetrics, geom = "convex")
plot(crowns["convhull_area"], main = "Kronenflaeche (Dalponte)")

crowns_df   <- sf::st_drop_geometry(crowns)
coords      <- sf::st_coordinates(sf::st_centroid(crowns))
crowns_df$X <- coords[, 1]
crowns_df$Y <- coords[, 2]

z_norm <- as.data.frame(seglas_dal@data) |>
  dplyr::filter(!is.na(treeID)) |>
  dplyr::group_by(treeID) |>
  dplyr::summarise(Z_min = min(Z), Z_max = max(Z), .groups = "drop")

z_abs <- as.data.frame(las_gnd_dal@data) |>
  dplyr::filter(!is.na(treeID)) |>
  dplyr::group_by(treeID) |>
  dplyr::summarise(Z_min_abs = min(Z), Z_max_abs = max(Z), .groups = "drop")

tree_table <- crowns_df |>
  dplyr::left_join(z_norm, by = "treeID") |>
  dplyr::left_join(z_abs,  by = "treeID")

cat("\nKopf der tree_table:\n"); print(head(tree_table))

hist(z_norm$Z_max, main = "Baumhoehen (normalisiert)",
     xlab = "Hoehe (m)", col = "lightgreen", border = "white")

write.csv(tree_table,
          file.path(DIR_TABLE,
                    sprintf("tree_table_%s_%s.csv", best_classify, best_interpolate)),
          row.names = FALSE)


# =============================================================================
# ABSCHNITT L — ABSCHLUSS
# =============================================================================

message("\n=== Phase 1 & 2 abgeschlossen ===")
message(sprintf("  LAS: %d Dateien | %d Punkte", length(existing_las), npoints(las_raw)))
message(sprintf("  GNSS: %d Punkte aus %d Plots", nrow(pts_df), length(existing_gnss)))
message(sprintf("  DTM: %s + %s (RMSE=%.4f m)", best_classify, best_interpolate, RMSE))
message(sprintf("  Manuelle Saatpunkte: %s", ifelse(MANUAL_TOPS_ACTIVE, "JA", "NEIN")))
message(sprintf("  Phase-3-Input (%s): %s",
                ifelse(MANUAL_TOPS_ACTIVE, "Dalponte2016", "Li2012"), PATH$las_seg))
message(sprintf("  Segmentierungsvergleich: %s", DIR_SEG))
message("Weiter mit: phase2b_segmentation_quality.R")

writeLines(capture.output(sessionInfo()),
           file.path(DIR_OUT, "phase1_2_sessionInfo.txt"))