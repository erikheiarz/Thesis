# =============================================================================
# MASTERARBEIT — ZENTRALE KONFIGURATIONSDATEI
#
# Dieses Skript wird von allen Phasen-Skripten via source() eingebunden.
# Alle Parameter, Pfade und Schwellwerte sind HIER zentral definiert —
# nirgends sonst im Code hardcoden.
#
# BEGRUENDUNG (Bortz & Schuster 2010, §1.3 / Wilson et al. 2017, PLoS CB):
# Alle Analysen muessen mit identischen Parametern laufen um
# Sensitivitaetsanalysen und Bootstraps mit der Hauptauswertung vergleichbar
# zu machen.
#
# EINBINDUNG in jedem Phase-Skript am Anfang:
#   source("config.R")
# =============================================================================


# =============================================================================
# A. PFADE
# WICHTIG: BASE_DIR einmal anpassen — alle anderen Pfade sind relativ dazu
# =============================================================================

# KEIN trailing slash — normalizePath() entfernt doppelte Schraegstriche
# die durch file.path() entstehen wuerden (Windows + Linux kompat
BASE_DIR <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
if (!grepl("/MS_kette_CSF011_KNN_v2/project_val$", BASE_DIR, ignore.case = TRUE))
  stop("Aus MS_kette_CSF011_KNN_v2/project_val starten (getwd() = ", BASE_DIR, ")")

# Hilfsfunktion: alle Pfade normalisieren -> verhindert C:\foo\\bar\\ Artefakte
np <- function(...) normalizePath(file.path(...), mustWork = FALSE)

# =============================================================================
# HEBEL: VARIANTENLAUF UEBER DIE GESAMTE PIPELINE
# -----------------------------------------------------------------------------
# Mit RUN_TAG schreiben ALLE Phasen in einen eigenen Baum, sodass sie
# untereinander konsistent bleiben und die bestehenden Ergebnisse unberuehrt
# lassen:
#
#   RUN_TAG = ""          -> outputs/   und data/        (Originalzustand)
#   RUN_TAG = "quadrat30" -> outputs/quadrat30/  mit  outputs/quadrat30/data/
#
# Wichtig ist die Trennung zwischen EINGABEN und ERZEUGTEN Daten:
#   Eingaben  (Rohwolke, GNSS, Feld-Excel) bleiben immer unter data/ -- sie
#             werden nie geschrieben.
#   Erzeugtes (DTM, CHM, Treetops, segmentierte und normalisierte Wolken,
#             alle Phasenausgaben) wandert in den Variantenbaum. Ohne diese
#             Trennung wuerde ein Variantenlauf die Zwischenprodukte der
#             Hauptkette in data/ ueberschreiben.
#
# SQUARE_AOI_M schneidet zusaetzlich ein quadratisches Fenster um die
# GNSS-Punkte aus SQUARE_SOURCE und setzt es als Eingangswolke. Damit laeuft
# die gesamte Kette auf einer zusammenhaengenden Flaeche statt auf den
# getrennten Ausschnitten um die einzelnen Referenzpunkte.
# =============================================================================
# -----------------------------------------------------------------------------
# HEBEL: 40 x 40 m QUADRAT  --  einziger Schalter, den man setzen muss
# -----------------------------------------------------------------------------
#   SQUARE_AOI <- TRUE     vor dem source() einer Phase setzen:
#     Eingangswolke = zusammenhaengendes 30 x 30 m Quadrat um die GNSS-Punkte
#     ALLE erzeugten Daten und Ergebnisse -> outputs/quadrat30/
#
#   SQUARE_AOI <- FALSE    (Default, gilt auch wenn die Variable gar nicht
#     gesetzt ist): unveraendert der bisherige Zustand, outputs/ und data/
#
# Die METHODIK ist in beiden Faellen identisch -- es aendern sich ausschliesslich
# die Eingangsflaeche und die Zielordner. Kein Skript rechnet anders, weil
# dieser Schalter TRUE ist.
#
# Kantenlaenge bei Bedarf ueber SQUARE_AOI_SIZE_M abweichend setzen (Default 40).
# -----------------------------------------------------------------------------
if (!exists("SQUARE_AOI")) SQUARE_AOI <- FALSE
if (isTRUE(SQUARE_AOI)) {
  # Kantenlaenge [m]. Hinweis: die 6 GNSS-Punkte spannen 4.97 m O-W x 25.95 m
  # N-S -- bei 30 m bleiben nord-sued nur rund 2 m Rand zu den aeusseren
  # Kontrollpunkten. Kleiner sollte das Quadrat nicht werden.
  if (!exists("SQUARE_AOI_SIZE_M")) SQUARE_AOI_SIZE_M <- 30
  if (!exists("RUN_TAG"))      RUN_TAG      <- sprintf("quadrat%d", round(SQUARE_AOI_SIZE_M))
  if (!exists("SQUARE_AOI_M")) SQUARE_AOI_M <- SQUARE_AOI_SIZE_M
}

if (!exists("RUN_TAG")) RUN_TAG <- ""
.variant  <- nzchar(RUN_TAG)
# FIX: Variantenbaum liegt jetzt INNERHALB von outputs/ (outputs/<tag>/) statt
# daneben (outputs_<tag>/) -- alle Ergebnisse bleiben damit unter outputs/.
OUT_ROOT  <- if (.variant) np(BASE_DIR, "outputs", RUN_TAG) else np(BASE_DIR, "outputs")
WORK_ROOT <- if (.variant) np(OUT_ROOT, "data")             else np(BASE_DIR, "outputs", "A1_vorverarbeitung", "data")

if (!exists("SQUARE_AOI_M"))  SQUARE_AOI_M  <- NA_real_   # Kantenlaenge [m], NA = aus
if (!exists("SQUARE_SOURCE")) SQUARE_SOURCE <-
  np(BASE_DIR, "data/raw_las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS.laz")

PATH <- list(
  # --- Eingabe (nie umgelenkt) ---
  las_raw     = np(BASE_DIR, "data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID3.copc.laz"),
  gnss_csv    = np(BASE_DIR, "data/GNSS/DT_s2/s2_DT.csv"),
  gnss_named  = np(BASE_DIR, "data/GNSS/DT_s2/s2_DT_names.csv"),
  field_xlsx  = np(BASE_DIR, "data/GNSS/DT_s2/2023-07-26_DT_S2.xlsx"),
  als_seg     = np(OUT_ROOT, "seg/seg_dalponte_ALS.laz"),

  # --- Zwischenprodukte (erzeugt -> Variantenbaum) ---
  dtm_dir     = np(WORK_ROOT, "DTM"),
  chm_dir     = np(WORK_ROOT, "CHM"),
  ttops_dir   = np(WORK_ROOT, "ttops"),
  seg_dir     = np(WORK_ROOT, "seg_las"),
  table_dir   = np(WORK_ROOT, "seg_las/tree_table"),

  # Phase-1a-Entscheidung (dtm_best_combo.rds)
  dtm_best    = np(OUT_ROOT, "A1_vorverarbeitung/phase1_2/dtm_validation/dtm_best_combo.rds"),

  # Klassifizierte LAS pro Algorithmus
  las_pmf     = np(OUT_ROOT, "A1_vorverarbeitung/phase1_2/pmf/las_pmf.laz"),
  las_csf     = np(OUT_ROOT, "A1_vorverarbeitung/phase1_2/csf/las_csf.laz"),
  las_mcc     = np(OUT_ROOT, "A1_vorverarbeitung/phase1_2/mcc/las_mcc.laz"),

  # Segmentierte + normalisierte LAS
  las_seg     = np(WORK_ROOT, "seg_las/segmentierte_punktwolke_dalponte_nlas_GNSS.laz"),
  nlas_cached = np(WORK_ROOT, "nlas/nlas.laz"),
  las_gnd     = np(OUT_ROOT, "A1_vorverarbeitung/phase1_2/las_gnd/las_gnd.laz"),

  # --- Ausgabe ---
  out_phase12 = np(OUT_ROOT, "A1_vorverarbeitung/phase1_2"),
  out_a2      = np(OUT_ROOT, "A2_detektion_parametertest_6.2"),
  out_phase2b = np(OUT_ROOT, "A1_vorverarbeitung/phase2b"),
  out_phase34 = np(OUT_ROOT, "phase3_4"),
  out_phase4b = np(OUT_ROOT, "phase4b_bootstrap"),
  out_phase4c = np(OUT_ROOT, "phase4c_val_height"),
  out_phase4d = np(OUT_ROOT, "phase4d_microrelief"),
  out_phase5  = np(OUT_ROOT, "phase5"),
  out_phase6  = np(OUT_ROOT, "phase6_als"),

  # Word-Output
  word_dtm    = np(OUT_ROOT, "A1_vorverarbeitung/phase1_2/word/DTM_Model_Results.docx")
)

# Ausgabeordner automatisch erstellen
invisible(lapply(PATH, function(p) {
  target <- if (grepl("\\.[a-zA-Z0-9]+$", basename(p))) dirname(p) else p
  dir.create(target, recursive = TRUE, showWarnings = FALSE)
}))

# Spezielle Unterordner fuer Phase 1_2
for (sub in c("pmf", "csf", "mcc", "dtm", "chm", "ttops", "seg", "table",
              "word", "dtm_validation", "las_gnd", "comparison")) {
  dir.create(np(PATH$out_phase12, sub), recursive = TRUE, showWarnings = FALSE)
}

# =============================================================================
# QUADRATISCHES FENSTER (nur bei gesetztem SQUARE_AOI_M)
# -----------------------------------------------------------------------------
# Schneidet einmalig ein Quadrat um die GNSS-Punkte aus SQUARE_SOURCE und setzt
# es als Eingangswolke fuer die gesamte Kette. Der Zuschnitt wird im
# Variantenbaum abgelegt und beim naechsten Lauf wiederverwendet.
# =============================================================================
if (!is.na(SQUARE_AOI_M)) {
  .f_sq <- np(WORK_ROOT, sprintf("aoi_square_%02dm.laz", round(SQUARE_AOI_M)))
  if (!file.exists(.f_sq)) {
    if (!requireNamespace("lidR", quietly = TRUE)) stop("lidR fehlt fuer SQUARE_AOI_M")
    if (!file.exists(SQUARE_SOURCE)) stop("SQUARE_SOURCE fehlt: ", SQUARE_SOURCE)
    .g <- utils::read.csv(PATH$gnss_csv, stringsAsFactors = FALSE)
    # s2_DT-Format: Name = Easting, Easting = Northing (bekannte Verschiebung)
    .E <- suppressWarnings(as.numeric(.g$Name))
    .N <- suppressWarnings(as.numeric(.g$Easting))
    .ok <- is.finite(.E) & is.finite(.N)
    .cx <- mean(range(.E[.ok])); .cy <- mean(range(.N[.ok])); .hw <- SQUARE_AOI_M / 2
    dir.create(dirname(.f_sq), recursive = TRUE, showWarnings = FALSE)
    .l <- lidR::readLAS(SQUARE_SOURCE, filter = sprintf(
      "-inside %f %f %f %f", .cx - .hw, .cy - .hw, .cx + .hw, .cy + .hw))
    if (lidR::is.empty(.l)) stop("Quadrat enthaelt keine Punkte.")
    lidR::writeLAS(.l, .f_sq)
    message(sprintf("  [AOI] Quadrat %.0f x %.0f m um (%.1f, %.1f): %s Punkte -> %s",
                    SQUARE_AOI_M, SQUARE_AOI_M, .cx, .cy,
                    format(lidR::npoints(.l), big.mark = " "), basename(.f_sq)))
    rm(.l)
  } else {
    message(sprintf("  [AOI] vorhandener Zuschnitt wiederverwendet: %s", basename(.f_sq)))
  }
  PATH$las_raw <- .f_sq
}


# =============================================================================
# HILFSFUNKTION: DTM laden (automatischer Fallback)
#
# Verwendung in allen Phase-Skripten statt terra::rast(PATH_DTM):
#   dtm <- load_best_dtm()
#
# Ablauf:
#   1. Liest dtm_best_combo.rds aus Phase 1a (bevorzugt)
#   2. Fallback: bestes TIF in dtm_dir (bevorzugt TIN)
#   3. Fehler mit Liste aller vorhandenen TIFs
# =============================================================================

load_best_dtm <- function() {
  if (file.exists(PATH$dtm_best)) {
    decision <- readRDS(PATH$dtm_best)
    dtm_path <- normalizePath(decision$dtm_path, mustWork = FALSE)
    if (file.exists(dtm_path)) {
      message(sprintf("[load_best_dtm] %s + %s (RMSE=%.4f m)",
                      decision$classify_algo, decision$interpolate_algo,
                      decision$rmse_m))
      return(terra::rast(dtm_path))
    }
    warning("[load_best_dtm] Pfad aus RDS existiert nicht: ", dtm_path)
  }
  tifs <- list.files(PATH$dtm_dir, pattern = "\\.tif$",
                     full.names = TRUE, ignore.case = TRUE)
  if (length(tifs) == 0)
    stop("[load_best_dtm] Kein DTM in: ", PATH$dtm_dir,
         "\nPhase 1a zuerst ausfuehren.")
  chosen <- tifs[grepl("TIN", tifs, ignore.case = TRUE)]
  chosen <- if (length(chosen)) chosen[1] else tifs[1]
  message("[load_best_dtm] Fallback: ", basename(chosen))
  message("  Verfuegbare DTMs: ", paste(basename(tifs), collapse = ", "))
  terra::rast(chosen)
}

# =============================================================================
# B. RANSAC-ZYLINDER-FIT PARAMETER (Phase 3/4 BASE)
#
# Werden in Phase 3/4, 4b, 4c, 5, 6 identisch verwendet.
# =============================================================================

BASE_PARAMS <- list(
  treeid_col  = "treeID",
  z_base_prob = 0.02,     #werden hier wirklich die untersten 2% weggenommen (räumlich)?
  z_top_prob  = 0.98,     #
  band        = 0.20, 
  stem_tol    = 0.15,
  min_pts     = 50,
  ransac_tol  = 0.2,
  ransac_iter = 500,
  remove_gnd  = TRUE,
  val_height  = 0.60
)


# =============================================================================
# C. QUALITAETSSCHWELLEN
# =============================================================================

QUALITY_BREAKS <- c(0, 30, 80, 150, Inf)
QUALITY_LABELS <- c("poor", "acceptable", "good", "excellent")
QUALITY_KEEP   <- c("acceptable", "good", "excellent")


# =============================================================================
# D. BOOTSTRAP PARAMETER (Phase 4b)
# =============================================================================

BOOTSTRAP <- list(
  n_boot     = 1000,
  inner_iter = 200,
  seed_base  = 10000
)


# =============================================================================
# E. VAL_HEIGHT SENSITIVITAET (Phase 4c)
# =============================================================================

VAL_HEIGHTS_TEST <- c(0.40, 0.60, 0.80, 1.00, 1.30)


# =============================================================================
# F. GNSS-MATCHING
# =============================================================================

MAX_MATCH_DIST_M <- 2.0

# Abzug von den GNSS-Hoehen S2. Seit 15.12.2026 null, weil der Emlid-Export die
# Antennenhoehe schon abgezogen hat (vorher 1.80 m Stabhoehe laut Feldblatt);
# gleicher Wert wie in project/files_production/phase1b_dtm_evaluation.R. Die fruehere
# empirische Restkorrektur von 1,123 m entfaellt: Sie glich nur den Versatz
# dieser Messkampagne aus, die keinen gemeinsamen Hoehenbezug mit der
# Pyramidenmessung hat. DTM-Fehler werden deshalb ohne Versatz bewertet
# (phase1b_dtm_evaluation.R).
ROVER_H <- 0      # m


# =============================================================================
# G. FELDMESSUNG
# =============================================================================

FIELD_EXCEL_SKIP <- 13
# FIELD_SHEET = 1 (Index) statt "S2" (Name) — robuster gegen Sheet-Umbenennung.
# Tatsaechlicher Sheet-Name: readxl::excel_sheets(PATH$field_xlsx) zum Pruefen.
FIELD_SHEET      <- 1L


# =============================================================================
# H. SUBSAMPLING (Phase 5)
# =============================================================================

SUBSAMPLE <- list(
  fractions     = seq(0.10, 1.00, by = 0.10),
  n_bootstrap   = 5,
  threshold_deg = 1.5,
  min_pts_test  = c(6L, 10L, 15L, 20L, 30L, 50L)
)


# =============================================================================
# I. ALS-TRANSFER (Phase 6)
# =============================================================================

ALS_PARAMS <- BASE_PARAMS
ALS_PARAMS$min_pts     <- 8       # wenige Stammpunkte bei ~11 pts/m²
ALS_PARAMS$stem_tol    <- 0.25
ALS_PARAMS$ransac_tol  <- 0.20    # FIX: 0.05 war zu eng (Phase-5-OAT: <0.10 -> 0 Detektion)
ALS_PARAMS$ransac_iter <- 1000


# =============================================================================
# J. REPRODUZIERBARKEIT
# =============================================================================

MASTER_SEED <- 42


# =============================================================================
# K. FELDVALIDIERUNGS-ZONEN (Phase 3/4 field_validation)
# =============================================================================

ZONE_HEIGHTS        <- c(1.0, 2.0, 5.0)   # feste Hoehenzonen [m]
USE_PER_TREE_VFIELD <- TRUE                # individuelles v_field aus Excel
USE_HUNGARIAN       <- TRUE                # Hungarian statt Nearest-Neighbour


# =============================================================================
# L. MIKRORELIEF (Phase 4d)
# =============================================================================

MICRORELIEF <- list(
  buffer_radius_m = 0.5,   # m um Stammposition
  tpi_window      = 11L,   # 11 * 0.15 m = 1.65 m (Hummock-Skala)
  rough_window    = 7L,    # 7  * 0.15 m = 1.05 m
  moran_k         = 8L     # k-naechste Nachbarn fuer Gewichtsmatrix
)


# =============================================================================
# M. RASTERAGGREGATION (Phase 3/4 Karten)
# =============================================================================

GRID_CELL_SIZE_M <- 10


# =============================================================================
# N. QUALITAETSSCHWELLEN (erweitert)
# =============================================================================

LOW_QUALITY_THRESHOLD <- 20L   # n_pts < 20 -> fit_quality = "low"
FAIL_THRESHOLD        <- 10L   # n_pts < 10 -> fit_quality = "fail", tilt = NA


# =============================================================================
# O. AUSGABE BEIM LADEN
# =============================================================================

message("--- config.R geladen ---")
message(sprintf("  BASE_DIR    : %s", BASE_DIR))
message(sprintf("  dtm_dir     : %s", PATH$dtm_dir))
message(sprintf("  BASE_PARAMS : min_pts=%d | stem_tol=%.2f | ransac_tol=%.3f | val_height=%.2f m",
                BASE_PARAMS$min_pts, BASE_PARAMS$stem_tol,
                BASE_PARAMS$ransac_tol, BASE_PARAMS$val_height))
message(sprintf("  ZONE_HEIGHTS: %s m", paste(ZONE_HEIGHTS, collapse = " / ")))
message(sprintf("  BOOTSTRAP   : n=%d | inner_iter=%d | seed_base=%d",
                BOOTSTRAP$n_boot, BOOTSTRAP$inner_iter, BOOTSTRAP$seed_base))
message(sprintf("  ROVER_H     : %.2f m (Abzug GNSS-Hoehen S2)", ROVER_H))
message(sprintf("  MASTER_SEED : %d", MASTER_SEED))

# Warnung wenn Phase-1a-Ergebnis noch nicht existiert
if (!file.exists(PATH$dtm_best)) {
  message("  [Hinweis] dtm_best_combo.rds fehlt -> load_best_dtm() nutzt Fallback")
  tifs <- list.files(PATH$dtm_dir, "\\.tif$", full.names = FALSE, ignore.case = TRUE)
  if (length(tifs))
    message(sprintf("  Verfuegbare DTMs: %s", paste(tifs, collapse = ", ")))
}
message("")


# =============================================================================
# LITERATUR
# =============================================================================
# Bortz, J. & Schuster, C. (2010). Statistik fuer Human- und
#   Sozialwissenschaftler. 7. Auflage, Springer.
# Efron, B. & Tibshirani, R. (1993). An Introduction to the Bootstrap.
#   Chapman & Hall.
# Fischler, M.A. & Bolles, R.C. (1981). Random Sample Consensus.
#   Communications of the ACM, 24(6), 381-395.
# Kukko, A. et al. (2017). Graph SLAM correction for single scanner
#   MLS forest data. ISPRS JPRS, 132, 199-209.
# Pyoeraelae, J. et al. (2019). Quantitative assessment of scots pine
#   crown quality. IEEE JSTARS, 12(2), 694-703.
# West, P.W. (2015). Tree and Forest Measurement. 3rd ed., Springer.
# Wilson, G. et al. (2017). Good enough practices in scientific
#   computing. PLoS Computational Biology, 13(6), e1005510.
# =============================================================================
