# =============================================================================
# PRODUCTION CONFIG — MASTERARBEIT TREE TILT UAV LIDAR
#
# Zentrale Konfiguration fuer die Produktionsanalyse auf der gesamten
# UAV-Punktwolke (clipped, 73 MB).
#
# WICHTIG: Alle Parameter und Methodenentscheidungen wurden zuvor in
# project_val/ kalibriert und gegen Feldmessungen validiert.
# Diese config friert die Goldstandard-Werte ein. Keine Optimierung mehr
# in der Produktion — nur Anwendung.
#
# QUELLE DER VALIDIERTEN PARAMETER:  project_val/files/config.R (2026-05-21)
# QUELLE DER METHODENWAHL:           project_val/outputs/phase1_2/...
#                                    + tree_tilt_results_RANSAC_li2012.csv
# =============================================================================


# =============================================================================
# A. PFADE
# =============================================================================

BASE_DIR <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
if (!grepl("/MS_kette_CSF011_KNN_v2/project$", BASE_DIR, ignore.case = TRUE))
  stop("Aus MS_kette_CSF011_KNN_v2/project starten (getwd() = ", BASE_DIR, ")")

np <- function(...) normalizePath(file.path(...), mustWork = FALSE)

PATH <- list(
  # --- Eingabe ---
  # Clipped UAV-Punktwolke (73 MB, Untersuchungsgebiet)
  las_raw     = np(BASE_DIR, "data/raw_las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped.copc.laz"),
  als_raw     = np(BASE_DIR, "data/raw_las/ALS_Q680i_2025_EN23766_merged.las"),

  # GNSS- und Feldreferenzen (analog zu project_val/data/GNSS/DT_s2/)
  gnss_csv    = np(BASE_DIR, "data/GNSS/DT_s2/s2_DT.csv"),
  gnss_named  = np(BASE_DIR, "data/GNSS/DT_s2/s2_DT_names.csv"),
  field_xlsx  = np(BASE_DIR, "data/GNSS/DT_s2/2023-07-26_DT_S2.xlsx"),

  # Tree-Tops fuer Phase 2d Seeded-RANSAC (CHM Local Maxima)
  ttops_csv   = np(BASE_DIR, "data/ttops/ttops_fws_kette.csv"),

  # --- Output ---
  out_root      = np(BASE_DIR, "outputs_production"),
  out_dtm       = np(BASE_DIR, "outputs_production/B01_gelaende/dtm"),
  out_chm       = np(BASE_DIR, "outputs_production/B01_gelaende/chm"),
  out_seg       = np(BASE_DIR, "outputs_production/B01_gelaende/seg_las"),
  out_tilt      = np(BASE_DIR, "outputs_production/B03_detektion/tree_tilt"),
  out_micro     = np(BASE_DIR, "outputs_production/B06_mikrorelief_6.5/microrelief"),
  out_als       = np(BASE_DIR, "outputs_production/B07_als/als"),
  out_stem_only = np(BASE_DIR, "outputs_production/B03_detektion/stem_only"),
  out_matched   = np(BASE_DIR, "outputs_production/B06_mikrorelief_6.5/matched_field_analysis"),
  out_subsample = np(BASE_DIR, "outputs_production/subsampling_density"),

  # --- Konkrete Output-Dateien ---
  dtm_tif     = np(BASE_DIR, "outputs_production/B01_gelaende/dtm/dtm_kette.tif"),
  chm_tif     = np(BASE_DIR, "outputs_production/B01_gelaende/chm/chm_p2r_02_smoothed.tif"),
  # nlas_thesis zeigt in dieser Kette auf nlas: eine normalisierte Wolke fuer alle Schritte.
  nlas        = np(BASE_DIR, "outputs_production/B01_gelaende/seg_las/nlas.laz"),
#   nlas_thesis = np(BASE_DIR, "data/nlas_thesis_stand.laz"),
  nlas_thesis = np(BASE_DIR, "outputs_production/B01_gelaende/seg_las/nlas.laz"),
  seg_las     = np(BASE_DIR, "outputs_production/B01_gelaende/seg_las/seg_li2012_nlas_GNSS.laz"),
  tilt_csv    = np(BASE_DIR, "outputs_production/B03_detektion/tree_tilt/tree_tilt_results.csv"),
  als_csv     = np(BASE_DIR, "outputs_production/B07_als/als/als_tilt_results.csv")
)

# FIX (Treiber-Override): Ein Treiberskript kann einzelne Pfade ersetzen, ohne
# diese eingefrorene Config zu aendern. Ohne PATH_OVERRIDE aendert sich nichts.
# Anlass: `seg_las` zeigt auf die 282 m2 grosse VAL-Flaeche; fuer einen Lauf
# ueber die volle Projektflaeche wird stattdessen die segmentierte Wolke aus
# Phase 2 (`nlas`, 20.197 m2) gebraucht.
if (exists("PATH_OVERRIDE") && is.list(PATH_OVERRIDE)) {
  for (.k in names(PATH_OVERRIDE)) {
    PATH[[.k]] <- PATH_OVERRIDE[[.k]]
    message(sprintf("  PATH-Override: %s -> %s", .k, PATH_OVERRIDE[[.k]]))
  }
}

invisible(lapply(PATH, function(p) {
  target <- if (grepl("\\.[a-zA-Z0-9]+$", basename(p))) dirname(p) else p
  dir.create(target, recursive = TRUE, showWarnings = FALSE)
}))


# =============================================================================
# B. DTM-PARAMETER — EINHEITLICH FUER KALIBRIER- UND ANWENDUNGSFLAECHE
#
# Bodenklassifikation und Interpolation stehen nicht mehr hier: Sie kommen aus
# der Entscheidung von Schritt A0 (project_val/files/phase1a_dtm_ganzflaeche.R,
# Datei project_val/outputs/A0_parametersuche/dtm_wahl.csv) und werden mit
# files_production/dtm_rezept.R gelesen (Pruefung: pruefe_dtm_wahl.R).
# =============================================================================

DTM_RES        <- 0.15      # m Aufloesung (wie in project_val und A0)
source(file.path(BASE_DIR, "files_production", "dtm_rezept.R"))
# MCC_S          <- 1.5       # MCC Skalenparameter
# MCC_T          <- 0.5       # MCC Schwellwert
# KNN_K          <- 10L       # KNN-IDW Anzahl Nachbarn
# KNN_P          <- 2         # KNN-IDW Potenz
# CSF_SLOOP      <- FALSE     # CSF sloop_smooth          (bis 23.10.2026: CSF_011 + KNN k15 p1 fest)
# CSF_THRESHOLD  <- 0.3       # CSF class_threshold (m)
# CSF_CLOTH      <- 0.5       # CSF cloth_resolution (m)
# CSF_RIGID      <- 3L        # CSF rigidness
# KNN_K          <- 15L       # KNN-IDW Anzahl Nachbarn
# KNN_P          <- 1         # KNN-IDW Potenz


# =============================================================================
# C. SEGMENTIERUNGS-PARAMETER (VALIDIERT IN project_val)
#
# Vergleich Dalponte vs. Li2012 in project_val zeigte fuer zone_1m RMSE:
#   Li2012:    4.05° (n=4 gematchte Feldbaeume)
#   Dalponte: 24.39°  →  Li2012 ist 6× besser
# Methodisch: Li2012 ist 3D-distanzbasiert, robust gegen geneigte Baeume.
#
# MANUAL_TOPS_ACTIVE = FALSE: kein manuelles Seeding, voll automatisch
# (siehe project_val/files/phase1_2_preprocessing.R Abschnitt I2).
# =============================================================================

# Adaptive Local Maximum Filter (Popescu & Wynne 2004)
LMF_WS_FUN <- function(x) pmin(3, pmax(1.2, 0.08 * x + 1.2))

# Li2012 (Li et al. 2012)
LI2012_DT1   <- 0.8
LI2012_DT2   <- 1.5
LI2012_ZU    <- 10
LI2012_R     <- 0
LI2012_HMIN  <- 2.0
LI2012_SPEED <- 2L


# =============================================================================
# D. RANSAC-PARAMETER (VALIDIERT IN project_val, Sensitivitaetsanalyse 4d/Q)
#
# Optimum aus Parametergitter (project_val/files/tree_tilt_RANSAC_Cylinder_val.R
# Abschnitt L+Q): PCA=1.0 m liefert zone_1m RMSE=4.05° vs. 13.9–24.5° fuer
# andere Werte → empirisch optimaler Default.
# =============================================================================

PARAMS <- list(
  z_base_prob = 0.02,    # 2. Perzentil des Z = Stammbasis
  z_top_prob  = 0.98,    # 98. Perzentil = Stammspitze
  band        = 0.20,    # Band-Toleranz Basis/Spitze
  # FIX (Kalibrierungsuebernahme aus project_val, Parametergitter 27 Kombis):
  # Gewaehlt wurde die Kombination mit den MEISTEN gematchten Feldbaeumen und
  # darunter dem kleinsten Fehler. Keine Kombination erreicht alle fuenf --
  # das Maximum sind vier, erreicht von allen Saetzen mit stem_tol >= 0.15.
  # Unter diesen ist stem_tol 0.20 / ransac_tol 0.02 der beste:
  #     stem_tol 0.20, ransac_tol 0.02 -> zone_1m 3.41, zone_2m 5.49 deg
  #     stem_tol 0.20, ransac_tol 0.03 -> zone_1m 4.11, zone_2m 7.32 deg  (vorher)
  # min_pts ist aus den Felddaten nicht bestimmbar: 20/30/50 liefern identische
  # Kennzahlen, weil dieselben Feldbaeume gematcht werden. 30 bleibt.
  # Beleg: project_val/outputs/phase1_2/field_validation/parameter_grid_results.csv
  stem_tol    = 0.20,    # Perpendikulaere Stamm-Toleranz [m]
  min_pts     = 30,      # Mindest-Stammpunkte fuer Fit
  ransac_tol  = 0.02,    # RANSAC Inlier-Toleranz [m] (Gitteroptimum)
  ransac_iter = 500,     # RANSAC-Iterationen
  remove_gnd  = TRUE     # Bodenpunkte vor Fit entfernen
)

LOW_QUALITY_THRESHOLD <- 20L
FAIL_THRESHOLD        <- 10L

PCA_MAX_PERP_DIST <- 1.0   # m, validierter Default aus Q-Sensitivitaet
PCA_MIN_PTS       <- 10L


# =============================================================================
# E. HOEHENZONEN (wie validiert in project_val)
#
# zone_1m ist die primaere Zone — entspricht Feldmesshoehe (40–113 cm).
# RMSE = 4.05° gegen n=4 Feldbaeume (Hungarian Matching).
# =============================================================================

HEIGHT_ZONES <- list(
  zone_1m    = 1.0,
  zone_2m    = 2.0,
  zone_5m    = 5.0,
  zone_total = NA
)

PRIMARY_ZONE <- "tilt_zone_1m"


# =============================================================================
# F. MIKRORELIEF-ANALYSE (VALIDIERT IN project_val/phase4d)
# =============================================================================

MICRORELIEF <- list(
  buffer_radius_m = 0.5,
  tpi_window      = 11L,
  rough_window    = 7L,
  moran_k         = 8L
)


# =============================================================================
# G. ALS-PARAMETER (PHASE 6 — VALIDIERT IN project_val)
#
# ALS hat geringere Punktdichte als UAV → lockerere Schwellen.
# =============================================================================

ALS_PARAMS <- PARAMS
ALS_PARAMS$min_pts     <- 10
ALS_PARAMS$stem_tol    <- 0.25
ALS_PARAMS$ransac_tol  <- 0.05
ALS_PARAMS$ransac_iter <- 1000


# =============================================================================
# G2. GNSS-MATCHING + FELDMESSUNG (uebernommen aus project_val)
#
# Hungarian-Matching GNSS <-> RANSAC-Staemme (Phase 2d, 4d).
# Excel-Layout entspricht 2023-07-26_DT_S2.xlsx aus project_val.
# =============================================================================

MAX_MATCH_DIST_M <- 2.0     # m, max. 2D-Distanz fuer Hungarian-Match

FIELD_EXCEL_SKIP <- 13      # Metadaten + Header-Zeilen ueberspringen
FIELD_SHEET      <- 1L      # Sheet-Index (robuster als Name "S2")


# =============================================================================
# H. REPRODUZIERBARKEIT
# =============================================================================

MASTER_SEED <- 42L

USE_PARALLEL <- TRUE
N_CORES      <- max(1L, parallel::detectCores() - 1L)


# =============================================================================
# I. BOOTSTRAP (fuer Konfidenzintervalle in Mikrorelief-Analyse)
# =============================================================================

BOOTSTRAP <- list(
  n_boot     = 1000,
  inner_iter = 200,
  seed_base  = 10000
)


# =============================================================================
# I2. SUBSAMPLING-EXPERIMENT (Phase 2e — Punktdichte-Robustheit)
#
# Testet die Dichte-Stabilitaet der Phase-2d-Stem-Only-Tilts:
#   1) Bis zu welcher Dichte bleibt der Winkel stabil?
#   2) Welche Parameter sind bei geringer Dichte robuster?
# Variante B: Refit pro Stamm auf subgesampelten Label-Punkten (treeID
# bleibt erhalten -> kein raeumliches Re-Matching noetig).
# =============================================================================

# FIX (Hebel): von aussen setzbar, damit Probelaeufe mit reduzierter
# Konfiguration moeglich sind, ohne die Standardwerte zu aendern.
if (!exists("SUBSAMPLE")) SUBSAMPLE <- list(
  # Behaltene Anteile der Punkte (1.00 = Vollaufloesung als Referenz-Floor)
  fractions     = c(0.05, 0.10, 0.15, 0.20, 0.30,
                    0.40, 0.50, 0.65, 0.80, 1.00),
  n_bootstrap   = 10L,            # Wiederholungen pro Stufe (RNG-Varianz -> CI)
  threshold_deg = 1.5,            # NUR informative Referenzlinie im Plot.
                                  # NICHT als Ziel-Dichte-Kriterium nutzen:
                                  # der Refit-RMSE hat schon bei 100 % einen
                                  # Boden (~4 deg), 1.5 wird nie erreicht.
  # Ziel-Dichte fuer die Parameter-Sensitivitaet wird ueber die DETEKTIONSRATE
  # gewaehlt (geringste Dichte mit detect_rate >= min_detect_for_sens) — dort
  # sind Parameter wirksam, statt bei degenerierten 5 %.
  min_detect_for_sens = 0.5,
  # "stratified" = 1 Punkt pro Z-Bin (vertikal homogen, ALS-/voxel-analog) PRIMAER
  # "random"     = Bernoulli (unverzerrte Baseline)
  methods       = c("stratified", "random")
)

# Parameter-Sweep (One-at-a-time) bei niedrigster stabiler Dichte.
# Baseline-Werte stammen aus Phase 2d; je Parameter wird einzeln variiert,
# die uebrigen bleiben auf Baseline.
SUBSAMPLE_PARAM_GRID <- list(
  min_inliers   = c(20L, 40L, 60L, 80L, 120L),   # Baseline 80
  max_z_gap     = c(0.30, 0.50, 0.80, 1.00, 1.50),  # Baseline 0.50
  ransac_tol    = c(0.05, 0.10, 0.15, 0.20),     # Baseline 0.10
  min_axis_len  = c(0.50, 1.00, 1.50, 2.00)      # Baseline 1.00
)


# =============================================================================
# J. CRS
# =============================================================================

PROJECT_EPSG <- 32608L   # WGS 84 / UTM zone 8N (Yukon)


# =============================================================================
# AUSGABE BEIM LADEN
# =============================================================================

message("--- config_production.R geladen ---")
message(sprintf("  BASE_DIR          : %s", BASE_DIR))
message(sprintf("  Eingang UAV       : %s", basename(PATH$las_raw)))
message(sprintf("  Eingang ALS       : %s", basename(PATH$als_raw)))
# message(sprintf("  DTM-Algorithmus   : MCC (s=%.1f, t=%.1f) + KNN-IDW (k=%d, p=%d)",
#                 MCC_S, MCC_T, KNN_K, KNN_P))
message(sprintf("  DTM-Rezept        : %s",
                tryCatch(dtm_rezept_text(), error = function(e) "noch nicht gewaehlt (Schritt A0)")))
message(sprintf("  Segmentierung     : Li2012 (manual_tops=FALSE)"))
message(sprintf("  RANSAC-Parameter  : min_pts=%d, stem_tol=%.2f, ransac_tol=%.3f, iter=%d",
                PARAMS$min_pts, PARAMS$stem_tol,
                PARAMS$ransac_tol, PARAMS$ransac_iter))
message(sprintf("  PCA-Filter        : max_perp=%.2f m", PCA_MAX_PERP_DIST))
message(sprintf("  Primaere Zone     : %s", PRIMARY_ZONE))
message(sprintf("  MASTER_SEED       : %d", MASTER_SEED))
message("")


# =============================================================================
# LITERATUR
# =============================================================================
# Evans, J.S. & Hudak, A.T. (2007). A multiscale curvature algorithm for
#   classifying discrete return LiDAR. IEEE TGRS 45(4), 1029–1038.
# Fischler, M.A. & Bolles, R.C. (1981). Random Sample Consensus.
#   Communications of the ACM 24(6), 381–395.
# Li, W. et al. (2012). A new method for segmenting individual trees from
#   the LiDAR point cloud. PE&RS 78(1), 75–84.
# Popescu, S.C. & Wynne, R.H. (2004). Seeing the trees in the forest.
#   PE&RS 70(5), 589–604.
# Roussel, J.-R. et al. (2020). lidR — Airborne Laser Scanning analysis in R.
#   Remote Sensing of Environment 251, 112061.
# Wilson, G. et al. (2017). Good enough practices in scientific computing.
#   PLoS Comp. Biol. 13(6), e1005510.
# =============================================================================
