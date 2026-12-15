# =============================================================================
# PHASE 7.1 — BODENDATENSATZ-VERGLEICH (Abdeckung, Luecken, Kronendach)
# -----------------------------------------------------------------------------
# ZWECK
#   Vergleicht die verfuegbaren klassifizierten Bodenwolken (UAV-SfM + alle
#   ALS-Kampagnen) auf der GEMEINSAMEN Projekt-AOI und waehlt das beste Paket
#   (Bodenwolke + DTM) fuer die nachgelagerte Mikrorelief-Analyse.
#
#   Uebernommen aus dem urspruenglichen ground_dataset_comparison.R ist die
#   Abdeckungs- und Lueckenanalyse. Drei Dinge sind bewusst anders:
#
#   (1) PROJEKT-AOI statt Schnittmenge der Bounding-Boxen. Eine Bounding-Box
#       kann gross sein und Daten nur in einer Ecke enthalten. Verwendet wird
#       der exakte UAV-Ergebnisextent — dieselbe Flaeche, auf die auch der
#       ALS-Workflow getrimmt wurde.
#
#   (2) GEMEINSAMES RASTER fuer alle Datensaetze. Die Zellzaehlung laeuft ueber
#       ein einziges, aus der AOI abgeleitetes Template. Nur so sind Abdeckungs-
#       prozente zwischen Datensaetzen ueberhaupt vergleichbar.
#
#   (3) SCORE OHNE ABSOLUTEN DTM-RMSE (per Hebel zuschaltbar). Begruendung:
#       Absolute Hoehengenauigkeit und Mikrorelief-Treue sind verschiedene
#       Eigenschaften. TPI, Rauigkeit und Kruemmung sind RELATIVE, lokale
#       Groessen — ein DTM mit konstantem Hoehenversatz liefert korrekte
#       TPI-Werte. Umgekehrt kann ein DTM mit exzellentem RMSE an wenigen
#       offenen GNSS-Punkten unter Kronendach reine Interpolation sein, die
#       genau die Hummock-Struktur wegglaettet. Der RMSE wird weiterhin
#       berechnet und berichtet, traegt die Entscheidung aber nicht.
#
#   NEUE KERNMETRIK: Abdeckung UNTER KRONENDACH. SfM-Photogrammetrie kann dort
#   keinen Boden rekonstruieren, wo die Kameras keinen sehen; LiDAR kommt durch
#   Lueckenim Kronendach. Genau dieser Unterschied entscheidet ueber die
#   Mikrorelief-Treue und wird hier direkt gemessen (eine feste Kronenmaske
#   fuer ALLE Datensaetze, damit der Vergleich fair bleibt).
#
# AUSGABE  outputs_production/cross_sensor/ground_comparison/
#   best_ground_dataset.rds   -> Eingang fuer phase7_2_microrelief_crosssensor.R
#   ground_comparison.csv, ground_comparison_by_resolution.csv, Plots
#
# LITERATUR
#   Roussel et al. (2020) Remote Sens Environ 251, 112061. [lidR]
#   Hijmans (2024) terra. | White et al. (2013) Forests 4(3), 518-536.
#   Weiss (2001) ESRI User Conf. [TPI/Positionsklassen]
# =============================================================================

# --- A. Setup und Portabilitaet ---------------------------------------------

PROJECT_DIR <- Sys.getenv("ALS_PROJECT_DIR", unset = getwd())

.need <- c("lidR", "terra", "dplyr", "tidyr", "ggplot2", "RANN", "readr", "purrr", "tibble")
.miss <- .need[!vapply(.need, requireNamespace, logical(1), quietly = TRUE)]
if (length(.miss)) {
  stop("Fehlende Pakete: ", paste(.miss, collapse = ", "),
       "\ninstall.packages(c(", paste0('"', .miss, '"', collapse = ", "), "))")
}
suppressPackageStartupMessages({
  library(lidR); library(terra); library(dplyr); library(tidyr); library(ggplot2)
  library(readr); library(purrr); library(tibble)
})
source("files_production/dtm_rezept.R")

MASTER_SEED <- 42L
set.seed(MASTER_SEED)

# --- B. Konfiguration -------------------------------------------------------
# Bodenwolke + zugehoeriges DTM je Datensatz. Nicht vorhandene Eintraege werden
# uebersprungen und am Ende ausgewiesen. Pfade hier bei Bedarf anpassen.

DATASETS <- list(
#   sfm_uav      = list(cloud = "outputs_production/dtm/las_gnd_MCC.laz",
#                       dtm   = "outputs_production/dtm/dtm_MCC_KNN.tif",
#                       label = "UAV-SfM (MCC)"),
  sfm_uav      = list(cloud = "outputs_production/B01_gelaende/dtm/las_gnd_kette.laz",
                      dtm   = "outputs_production/B01_gelaende/dtm/dtm_kette.tif",
                      label = sprintf("UAV-SfM (%s)", dtm_wahl()$cls_id)),
  # FIX: Eintrag "als_basis" entfernt -- dieselbe Aufnahme wie als_2025_G
  # (identische Punktzahl 85.395.606 und Ausdehnung, nur anders kodiert).
  # Er haette dieselbe Wolke doppelt in die Rangfolge und in die
  # Gewichts-Sensitivitaet gebracht.
  als_2025_G   = list(cloud = "outputs_production/B07_als/als_2025_G/dtm/als_ground.laz",
                      dtm   = "outputs_production/B07_als/als_2025_G/dtm/als_dtm.tif",
                      label = "ALS 2025 G"),
  als_2025_R   = list(cloud = "outputs_production/B07_als/als_2025_R/dtm/als_ground.laz",
                      dtm   = "outputs_production/B07_als/als_2025_R/dtm/als_dtm.tif",
                      label = "ALS 2025 R"),
  als_2025_680 = list(cloud = "outputs_production/B07_als/als_2025_680/dtm/als_ground.laz",
                      dtm   = "outputs_production/B07_als/als_2025_680/dtm/als_dtm.tif",
                      label = "ALS 2025 680"),
  als_2023_680 = list(cloud = "outputs_production/B07_als/als_2023_680/dtm/als_ground.laz",
                      dtm   = "outputs_production/B07_als/als_2023_680/dtm/als_dtm.tif",
                      label = "ALS 2023 680 (FW)")
)

# HEBEL: Auf die EINHEITLICH klassifizierten Bodenwolken aus phase7_0 umstellen,
# sobald diese vorliegen. Dann ist das Klassifikationsverfahren ueber alle
# Datensaetze identisch und faellt als Confounder weg. FALSE vergleicht die
# historisch gewachsenen Produkte (UAV: MCC, ALS: CSF).
USE_PHASE7_0 <- TRUE

if (USE_PHASE7_0) {
  .d70 <- file.path(PROJECT_DIR, "outputs_production", "B08_sensorvergleich", "dtm_multires")
  .n <- 0L
  for (.k in names(DATASETS)) {
    .g <- file.path(.d70, .k, "ground.laz")
    .t <- file.path(.d70, .k, "dtm_050.tif")
    if (file.exists(.g) && file.exists(.t)) {
      DATASETS[[.k]]$cloud <- file.path("outputs_production", "B08_sensorvergleich",
                                        "dtm_multires", .k, "ground.laz")
      DATASETS[[.k]]$dtm   <- file.path("outputs_production", "B08_sensorvergleich",
                                        "dtm_multires", .k, "dtm_050.tif")
      .n <- .n + 1L
    }
  }
  if (.n > 0L) {
    cat(sprintf("  HEBEL USE_PHASE7_0: %d Datensaetze auf einheitliche Klassifikation umgestellt\n\n", .n))
  } else {
    cat("  HEBEL USE_PHASE7_0 = TRUE, aber keine phase7_0-Produkte gefunden -> Originalpfade\n\n")
  }
}

# AOI: exakter UAV-Ergebnisextent aus der Stem-Only-Tabelle (Phase 2d).
AOI_FROM_CSV <- "outputs_production/B03_detektion/stem_only_tol010_min50/tree_tilt_results_stemonly_projectarea.csv"
AOI_BUFFER_M <- 0        # 0 = exakter Extent (wie im ALS-Workflow ausgewiesen)

# Kronenmaske: EIN CHM fuer ALLE Datensaetze (Fairness). Hoehenschwelle in m.
CANOPY_CHM   <- "outputs_production/B07_als/als/norm/als_chm.tif"
CANOPY_MIN_H <- 3.0

# Rasteraufloesungen fuer die Dichteanalyse [m]
DENSITY_RES  <- c(0.25, 0.50, 1.00)
COVER_RES    <- 0.50     # Aufloesung fuer Abdeckung/Luecken im Score

# GNSS (nur Berichterstattung, siehe Kopfkommentar Punkt 3)
GNSS_CSV          <- "data/GNSS/DT_s2/s2_DT.csv"
GNSS_COLUMN_SHIFT <- TRUE        # Name=Easting, Easting=Northing, Northing=Elevation
ELEVATION_OFFSET  <- 0           # Export ohne Antennenhoehe, kein weiterer Abzug (bis 15.12.2026: 1.80); Fehler ohne Versatz bewertet

# HEBEL: absoluten DTM-RMSE in den Score aufnehmen? Standard FALSE (Begruendung
# im Kopfkommentar). TRUE reproduziert das urspruengliche Gewichtungsschema.
SCORE_WITH_RMSE <- FALSE

DIR_OUT <- file.path(PROJECT_DIR, "outputs_production", "B08_sensorvergleich",
                     "ground_comparison")
dir.create(DIR_OUT, recursive = TRUE, showWarnings = FALSE)

cat("=== Phase 7.1: Bodendatensatz-Vergleich ===\n")
cat("  Projektwurzel:", PROJECT_DIR, "\n")
cat("  Ausgabe:      ", DIR_OUT, "\n\n")

abs_p <- function(p) if (is.null(p) || is.na(p)) NA_character_ else file.path(PROJECT_DIR, p)

# --- C. Projekt-AOI ---------------------------------------------------------

cat("--- AOI ---\n")
f_aoi <- abs_p(AOI_FROM_CSV)
if (!file.exists(f_aoi)) stop("AOI-Quelle nicht gefunden: ", f_aoi)
uav <- read_csv(f_aoi, show_col_types = FALSE) |>
  filter(is.finite(easting), is.finite(northing))
BB <- c(xmin = min(uav$easting)  - AOI_BUFFER_M, xmax = max(uav$easting)  + AOI_BUFFER_M,
        ymin = min(uav$northing) - AOI_BUFFER_M, ymax = max(uav$northing) + AOI_BUFFER_M)
AOI_AREA <- unname((BB["xmax"] - BB["xmin"]) * (BB["ymax"] - BB["ymin"]))
cat(sprintf("  UAV-Ergebnisextent: %.1f x %.1f m = %.0f m2 (n=%d Referenzbaeume)\n\n",
            BB["xmax"] - BB["xmin"], BB["ymax"] - BB["ymin"], AOI_AREA, nrow(uav)))

# Gemeinsames Rastertemplate je Aufloesung — identisch fuer alle Datensaetze.
tmpl_of <- function(r) terra::rast(terra::ext(BB["xmin"], BB["xmax"],
                                              BB["ymin"], BB["ymax"]), resolution = r)

# --- D. Kronenmaske (eine fuer alle) ----------------------------------------

canopy_mask <- NULL
f_chm <- abs_p(CANOPY_CHM)
if (file.exists(f_chm)) {
  chm  <- terra::rast(f_chm)
  tmpl <- tmpl_of(COVER_RES)
  chm_r <- terra::resample(chm, tmpl, method = "bilinear")
  canopy_mask <- terra::values(chm_r, mat = FALSE) >= CANOPY_MIN_H
  canopy_mask[is.na(canopy_mask)] <- FALSE
  cat(sprintf("--- Kronenmaske: %s (>= %.1f m) -> %.1f %% der AOI unter Kronendach ---\n\n",
              basename(f_chm), CANOPY_MIN_H, 100 * mean(canopy_mask)))
} else {
  cat("--- Kronenmaske nicht gefunden -> Kronen-Abdeckung entfaellt ---\n\n")
}

# --- E. Metriken je Datensatz -----------------------------------------------

# Bodenpunkte innerhalb der AOI laden. Der -inside-Filter vermeidet, dass die
# gesamte Wolke in den Speicher geladen wird.
lade_boden <- function(f) {
  filt <- sprintf("-keep_class 2 -inside %f %f %f %f",
                  BB["xmin"], BB["ymin"], BB["xmax"], BB["ymax"])
  las <- suppressWarnings(tryCatch(readLAS(f, select = "xyz", filter = filt),
                                   error = function(e) NULL))
  # Manche gespeicherten Bodenwolken tragen keine Klasse 2 mehr (bereits
  # gefiltert) -> ohne Klassenfilter erneut versuchen.
  if (is.null(las) || is.empty(las)) {
    filt2 <- sprintf("-inside %f %f %f %f", BB["xmin"], BB["ymin"], BB["xmax"], BB["ymax"])
    las <- suppressWarnings(tryCatch(readLAS(f, select = "xyz", filter = filt2),
                                     error = function(e) NULL))
  }
  las
}

analysiere <- function(key, cfg) {
  f_cloud <- abs_p(cfg$cloud)
  cat(sprintf("  [%s] %s\n", key, cfg$label))
  if (!file.exists(f_cloud)) { cat("      Wolke fehlt -> uebersprungen\n"); return(NULL) }

  las <- lade_boden(f_cloud)
  if (is.null(las) || is.empty(las)) { cat("      keine Punkte in der AOI\n"); return(NULL) }
  X <- las@data$X; Y <- las@data$Y; n_ground <- length(X)

  # --- Rasterzaehlung auf gemeinsamem Template (schnell via cellFromXY) ---
  je_res <- lapply(DENSITY_RES, function(r) {
    tmpl  <- tmpl_of(r)
    cells <- terra::cellFromXY(tmpl, cbind(X, Y))
    cells <- cells[!is.na(cells)]
    cnt   <- tabulate(cells, nbins = terra::ncell(tmpl))
    occ   <- cnt > 0
    dens  <- cnt[occ] / (r * r)                       # Pkt/m2 in belegten Zellen
    data.frame(res_m = r,
               mean_dens   = round(mean(dens), 2),
               median_dens = round(median(dens), 2),
               q10_dens    = round(unname(quantile(dens, 0.10)), 2),
               coverage_pct = round(100 * mean(occ), 1),
               gap_pct      = round(100 * (1 - mean(occ)), 1))
  })
  je_res <- bind_rows(je_res)

  # --- Abdeckung + Luecken auf COVER_RES ---
  tmpl  <- tmpl_of(COVER_RES)
  cells <- terra::cellFromXY(tmpl, cbind(X, Y)); cells <- cells[!is.na(cells)]
  cnt   <- tabulate(cells, nbins = terra::ncell(tmpl))
  occ   <- cnt > 0

  # Abdeckung unter Kronendach (dieselbe Maske fuer alle Datensaetze)
  cov_canopy <- NA_real_
  if (!is.null(canopy_mask) && length(canopy_mask) == length(occ) && any(canopy_mask)) {
    cov_canopy <- round(100 * mean(occ[canopy_mask]), 1)
  }

  # Groesste zusammenhaengende Luecke ueber Patch-Analyse der Leerzellen
  gap_r <- terra::setValues(tmpl, ifelse(occ, NA, 1))
  patches <- terra::patches(gap_r, directions = 8, zeroAsNA = TRUE)
  pv <- terra::values(patches, mat = FALSE)
  largest_gap <- if (all(is.na(pv))) 0 else max(tabulate(pv[!is.na(pv)])) * COVER_RES^2

  # --- Nearest-Neighbour-Abstand via k-d-Baum (statt O(n*m)-Schleife) ---
  nn <- RANN::nn2(cbind(X, Y), k = 2)$nn.dists[, 2]

  cat(sprintf("      n=%d | %.1f Pkt/m2 | Abdeckung %.1f %% | unter Kronendach %s | groesste Luecke %.1f m2\n",
              n_ground, n_ground / AOI_AREA,
              je_res$coverage_pct[je_res$res_m == COVER_RES],
              ifelse(is.na(cov_canopy), "n/a", sprintf("%.1f %%", cov_canopy)),
              largest_gap))

  list(key = key, label = cfg$label, cloud = cfg$cloud, dtm = cfg$dtm,
       n_ground = n_ground, density_m2 = round(n_ground / AOI_AREA, 2),
       je_res = je_res,
       coverage_pct   = je_res$coverage_pct[je_res$res_m == COVER_RES],
       gap_pct        = je_res$gap_pct[je_res$res_m == COVER_RES],
       coverage_canopy_pct = cov_canopy,
       largest_gap_m2 = round(largest_gap, 1),
       nn_mean_m = round(mean(nn), 3),
       nn_q95_m  = round(unname(quantile(nn, 0.95)), 3))
}

cat("--- Dichte, Abdeckung, Luecken ---\n")
erg <- lapply(names(DATASETS), function(k) analysiere(k, DATASETS[[k]]))
names(erg) <- names(DATASETS)
fehlend <- names(erg)[vapply(erg, is.null, logical(1))]
erg <- erg[!vapply(erg, is.null, logical(1))]
if (!length(erg)) stop("Kein einziger Bodendatensatz auswertbar.")
if (length(fehlend)) cat("\n  Nicht ausgewertet:", paste(fehlend, collapse = ", "), "\n")

# --- F. Vertikale DTM-Validierung (nur Bericht) -----------------------------

dtm_rmse <- setNames(rep(NA_real_, length(erg)), names(erg))
f_gnss <- abs_p(GNSS_CSV)
if (!is.na(f_gnss) && file.exists(f_gnss)) {
  cat("\n--- DTM gegen GNSS (Bericht, ohne Score-Wirkung) ---\n")
  # FIX: s2_DT.csv hat eine bekannte Spaltenverschiebung (Name=Easting,
  # Easting=Northing, Northing=Elevation) und uneinheitliche Typen. read_csv()
  # stolpert darueber ("parsing issues") und liefert NA. Positionell mit
  # read.csv() lesen, wie im uebrigen Projekt auch.
  raw <- read.csv(f_gnss, stringsAsFactors = FALSE, check.names = FALSE)
  gps <- if (GNSS_COLUMN_SHIFT) {
    data.frame(E = as.numeric(raw$Name), N = as.numeric(raw$Easting),
               elev = as.numeric(raw$Northing))
  } else {
    data.frame(E = as.numeric(raw$Easting), N = as.numeric(raw$Northing),
               elev = as.numeric(raw$Elevation))
  }
  gps <- gps[is.finite(gps$E) & is.finite(gps$N) & is.finite(gps$elev), ]
  gps$z_ground <- gps$elev - ELEVATION_OFFSET

  for (k in names(erg)) {
    f_dtm <- abs_p(erg[[k]]$dtm)
    if (is.na(f_dtm) || !file.exists(f_dtm)) next
    d <- terra::rast(f_dtm)
    z <- terra::extract(d, terra::vect(gps, geom = c("E", "N"), crs = terra::crs(d)),
                        method = "bilinear")[, 2]
    r <- z - gps$z_ground; r <- r[is.finite(r)]
    if (length(r) >= 3) {
      dtm_rmse[k] <- round(sqrt(mean((r - mean(r))^2)), 4)
      cat(sprintf("  %-14s RMSE ohne Versatz = %.3f m, Versatz = %.3f m (n=%d)\n",
                  k, dtm_rmse[k], mean(r), length(r)))
    }
  }
  cat("  Hinweis: n ist klein und die Punkte liegen unter Kronendach (Multipath).\n",
      "  Der RMSE misst hier ueberwiegend die GNSS-Guete, nicht die DTM-Guete.\n", sep = "")
}

# --- G. Score und Ranking ---------------------------------------------------

norm01 <- function(x, hoeher_besser = TRUE) {
  if (all(is.na(x))) return(rep(0.5, length(x)))
  rg <- range(x, na.rm = TRUE)
  if (diff(rg) == 0) return(rep(0.5, length(x)))
  s <- (x - rg[1]) / diff(rg)
  if (!hoeher_besser) s <- 1 - s
  s[is.na(s)] <- 0.5
  s
}

tab <- bind_rows(lapply(erg, function(x) data.frame(
  dataset = x$key, label = x$label,
  n_ground = x$n_ground, density_m2 = x$density_m2,
  coverage_pct = x$coverage_pct,
  coverage_canopy_pct = x$coverage_canopy_pct,
  gap_pct = x$gap_pct, largest_gap_m2 = x$largest_gap_m2,
  nn_mean_m = x$nn_mean_m, nn_q95_m = x$nn_q95_m,
  dtm_rmse_m = unname(dtm_rmse[x$key]))))

# Gewichte: Abdeckung (gesamt + unter Kronendach) dominiert, Dichte nachrangig.
# Faellt die Kronenmaske aus, wandert ihr Gewicht auf die Gesamtabdeckung.
w_cov <- 0.30; w_can <- 0.30; w_gap <- 0.20; w_den <- 0.10; w_nn <- 0.10
if (all(is.na(tab$coverage_canopy_pct))) { w_cov <- w_cov + w_can; w_can <- 0 }

score <- w_cov * norm01(tab$coverage_pct,        TRUE)  +
         w_can * norm01(tab$coverage_canopy_pct, TRUE)  +
         w_gap * norm01(tab$largest_gap_m2,      FALSE) +
         w_den * norm01(tab$density_m2,          TRUE)  +
         w_nn  * norm01(tab$nn_q95_m,            FALSE)

if (SCORE_WITH_RMSE) {
  # Hebel: urspruengliches Schema mit absolutem RMSE (15 %), Rest anteilig.
  score <- 0.85 * score + 0.15 * norm01(tab$dtm_rmse_m, FALSE)
  cat("\n  HEBEL SCORE_WITH_RMSE = TRUE -> absoluter DTM-RMSE geht mit 15 % ein.\n")
}
tab$score <- round(score, 3)
tab <- tab |> arrange(desc(score))

cat("\n--- Ranking ---\n")
print(as.data.frame(tab), row.names = FALSE)
write_csv(tab, file.path(DIR_OUT, "ground_comparison.csv"))

detail <- bind_rows(lapply(erg, function(x) cbind(dataset = x$key, x$je_res)))
write_csv(detail, file.path(DIR_OUT, "ground_comparison_by_resolution.csv"))

# --- G2. Gewichts-Sensitivitaet ---------------------------------------------
# Die Gewichte oben sind begruendet, aber gesetzt. Diese Pruefung beantwortet
# die naheliegende Rueckfrage "warum 30 und nicht 40 Prozent?": 2000 zufaellige
# Gewichtsvektoren (Dirichlet(1,...,1) = gleichverteilt ueber alle zulaessigen
# Gewichtungen, die sich zu 1 summieren) werden durchgerechnet und ausgezaehlt,
# wie oft welcher Datensatz gewinnt. Bleibt der Sieger stabil, traegt die
# Entscheidung unabhaengig von der konkreten Gewichtung.
N_SENS <- 2000L
krit <- cbind(cov    = norm01(tab$coverage_pct,        TRUE),
              can    = norm01(tab$coverage_canopy_pct, TRUE),
              gap    = norm01(tab$largest_gap_m2,      FALSE),
              dens   = norm01(tab$density_m2,          TRUE),
              nn     = norm01(tab$nn_q95_m,            FALSE))
set.seed(MASTER_SEED)
w_zuf <- matrix(rgamma(N_SENS * ncol(krit), shape = 1), nrow = N_SENS)
w_zuf <- w_zuf / rowSums(w_zuf)
sieger <- tab$dataset[max.col(w_zuf %*% t(krit), ties.method = "first")]

sens_tab <- tibble(dataset = tab$dataset, label = tab$label) |>
  left_join(as_tibble(table(dataset = sieger)) |>
              mutate(anteil = round(n / N_SENS, 3)) |> select(dataset, anteil),
            by = "dataset") |>
  mutate(anteil = tidyr::replace_na(anteil, 0)) |>
  arrange(desc(anteil))
write_csv(sens_tab, file.path(DIR_OUT, "gewichts_sensitivitaet.csv"))

cat(sprintf("\n--- Gewichts-Sensitivitaet (%d zufaellige Gewichtungen) ---\n", N_SENS))
print(as.data.frame(sens_tab), row.names = FALSE)
if (sens_tab$dataset[1] == tab$dataset[1] && sens_tab$anteil[1] >= 0.5) {
  cat(sprintf("  -> %s gewinnt in %.0f %% der Gewichtungen: Entscheidung robust.\n",
              sens_tab$dataset[1], 100 * sens_tab$anteil[1]))
} else {
  cat("  -> ACHTUNG: Der Sieger haengt an der Gewichtung. Die Auswahl ist NICHT robust\n",
      "     und sollte im Text als Setzung ausgewiesen werden.\n", sep = "")
}

# --- H. Bestes Paket speichern ----------------------------------------------

best <- tab[1, ]
entscheidung <- list(
  dataset = best$dataset, label = best$label,
  cloud_path = DATASETS[[best$dataset]]$cloud,
  dtm_path   = DATASETS[[best$dataset]]$dtm,
  n_ground = best$n_ground, density_m2 = best$density_m2,
  coverage_pct = best$coverage_pct,
  coverage_canopy_pct = best$coverage_canopy_pct,
  largest_gap_m2 = best$largest_gap_m2,
  dtm_rmse_m = best$dtm_rmse_m, score = best$score,
  score_with_rmse = SCORE_WITH_RMSE,
  aoi_bbox = BB, aoi_area_m2 = round(AOI_AREA),
  alle = tab, datum = as.character(Sys.Date()))
saveRDS(entscheidung, file.path(DIR_OUT, "best_ground_dataset.rds"))

cat(sprintf("\n  >> Bestes Paket: %s (%s), Score %.3f\n     DTM: %s\n",
            best$dataset, best$label, best$score, entscheidung$dtm_path))

# --- I. Grafiken ------------------------------------------------------------

tt <- theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(colour = "grey35", size = 9.5),
        plot.caption = element_text(colour = "grey45", size = 8, hjust = 0),
        panel.grid.minor = element_blank())

# 7.1a — der eigentliche Trade-off: Abdeckung gegen Dichte, Punktgroesse = Luecke
p1 <- ggplot(tab, aes(coverage_pct, density_m2, colour = label, size = largest_gap_m2)) +
  geom_point(alpha = .85) +
  geom_text(aes(label = dataset), nudge_y = max(tab$density_m2, na.rm = TRUE) * .05,
            size = 3, show.legend = FALSE, colour = "grey25") +
  scale_size_continuous(name = "groesste\nLuecke [m2]", range = c(3, 10)) +
  scale_y_log10() +
  labs(x = sprintf("Abdeckung [%%] (%.2f m Raster)", COVER_RES),
       y = "Bodenpunktdichte [Pkt/m2, log]", colour = NULL,
       title = "Abdeckung gegen Dichte",
       subtitle = "Ideal: rechts oben mit kleinem Punkt. Nicht die dichteste Wolke gewinnt.",
       caption = "Fuer Mikrorelief zaehlt gleichmaessige Abdeckung mehr als hohe mittlere Dichte.") +
  tt
ggsave(file.path(DIR_OUT, "P1_abdeckung_vs_dichte.png"), p1, width = 8, height = 5.5,
       dpi = 300, bg = "white")

# 7.1b — die entscheidende Grafik: Abdeckung gesamt gegen unter Kronendach
if (!all(is.na(tab$coverage_canopy_pct))) {
  p2 <- tab |>
    select(dataset, label, gesamt = coverage_pct, `unter Kronendach` = coverage_canopy_pct) |>
    pivot_longer(c(gesamt, `unter Kronendach`), names_to = "bereich", values_to = "cov") |>
    ggplot(aes(reorder(dataset, cov), cov, fill = bereich)) +
    geom_col(position = position_dodge(.8), width = .7) +
    geom_text(aes(label = sprintf("%.0f", cov)), position = position_dodge(.8),
              hjust = -0.2, size = 2.8, colour = "grey25") +
    scale_fill_manual(values = c("gesamt" = "#9ecae1", "unter Kronendach" = "#08519c"),
                      name = NULL) +
    coord_flip(clip = "off") + expand_limits(y = 105) +
    labs(x = NULL, y = "Abdeckung [%]",
         title = "Bodenabdeckung: gesamt gegenueber unter Kronendach",
         subtitle = sprintf("Kronenmaske: %s >= %.1f m, identisch fuer alle Datensaetze",
                            basename(CANOPY_CHM), CANOPY_MIN_H),
         caption = "SfM kann dort keinen Boden rekonstruieren, wo die Kameras keinen sehen.") +
    tt
  ggsave(file.path(DIR_OUT, "P2_abdeckung_kronendach.png"), p2, width = 8, height = 5.5,
         dpi = 300, bg = "white")
}

# 7.1c — Score-Ranking
p3 <- ggplot(tab, aes(reorder(dataset, score), score, fill = dataset == best$dataset)) +
  geom_col(width = .6) +
  geom_text(aes(label = sprintf("%.3f", score)), hjust = -0.2, size = 3) +
  scale_fill_manual(values = c("TRUE" = "#1D9E75", "FALSE" = "grey72")) +
  coord_flip(ylim = c(0, 1.05)) +
  labs(x = NULL, y = "Gesamt-Score",
       title = "Ranking der Bodendatensaetze",
       subtitle = sprintf("Gewichte: Abdeckung %.0f %%, Kronendach %.0f %%, Luecke %.0f %%, Dichte %.0f %%, Punktabstand %.0f %%%s",
                          100*w_cov, 100*w_can, 100*w_gap, 100*w_den, 100*w_nn,
                          ifelse(SCORE_WITH_RMSE, " (+ RMSE 15 %)", "")),
       caption = "Absoluter DTM-RMSE traegt die Entscheidung standardmaessig NICHT (siehe Skriptkopf).") +
  tt + theme(legend.position = "none")
ggsave(file.path(DIR_OUT, "P3_score_ranking.png"), p3, width = 8, height = 5, dpi = 300,
       bg = "white")

# 7.1d — Abdeckung je Aufloesung
p4 <- ggplot(detail, aes(factor(res_m), coverage_pct, fill = dataset)) +
  geom_col(position = position_dodge(.8), width = .7) +
  labs(x = "Rasteraufloesung [m]", y = "Abdeckung [%]", fill = NULL,
       title = "Abdeckung je Rasteraufloesung",
       subtitle = "Feine Aufloesung legt Luecken offen, die bei 1 m verschwinden") +
  tt
ggsave(file.path(DIR_OUT, "P4_abdeckung_je_aufloesung.png"), p4, width = 8, height = 5,
       dpi = 300, bg = "white")

writeLines(capture.output(sessionInfo()), file.path(DIR_OUT, "sessionInfo.txt"))
cat("\nTabellen und Grafiken:", DIR_OUT, "\n")
cat("--- Phase 7.1 abgeschlossen ---\n")
