# BEGIN EXPLICIT PARAMETER GRID ENTRY v1
# Ordinary execution below is unchanged. CLI grid mode is separate.
# Edit ranges in ../_lauf/parameter_grid/grid_config.R.
if ("--parameter-grid" %in% commandArgs(trailingOnly = TRUE)) {
  source("../_lauf/parameter_grid/grid_engine.R")
  tg_cli("A", "application")
  quit(save = "no", status = 0L)
}
# END EXPLICIT PARAMETER GRID ENTRY v1

# =============================================================================
# PHASE 3 (PRODUCTION), VARIANTE: KONFIGURATION AUS DEM ANGEGLICHENEN GITTER
# -----------------------------------------------------------------------------
# Rechnet die vorsegmentierte Neigungsschaetzung des vollen Untersuchungsgebiets
# mit der Konfiguration, die das angeglichene Parametergitter in project_val
# fuer die Bewertungszone 0-1 m auswaehlt:
#
#   Inlier-Toleranz 0.05 m | Stammabschnitt 6 m | Mindestpunktzahl 50
#
# Die laufende Produktionskonfiguration ist eine andere: Toleranz 0.02 m,
# min_pts 30, keine Kappung des Stammabschnitts. Sie stammt aus dem FRUEHEREN
# Gitter (config_production.R Zeile 143-152) und erreicht dort auf der
# Kalibrierflaeche 3.41 Grad, also einen kleineren Fehler als die 3.79 Grad der
# hier verwendeten Kombination. Der Grund ist, dass das angeglichene Gitter die
# Toleranz erst ab 0.05 m testet und sein Optimum damit auf dem Rand des
# untersuchten Bereichs liegt.
#
# Dieser Lauf dient der Konsistenz zwischen Kalibrier- und Anwendungsflaeche,
# nicht der Fehlerminimierung.
#
# SCHREIBT NICHTS UEBER. Ausgabe geht ausschliesslich nach
#   outputs_production/tree_tilt/gridoptimum/
# Die bestehende tree_tilt_results.csv bleibt unangetastet.
#
# MAX_TREES begrenzt den Lauf fuer eine Laufzeitmessung; Inf rechnet alles.
#
# Aufruf aus dem Projektwurzelverzeichnis project:
#     Rscript files_production/phase3_tilt_gridoptimum.R
# =============================================================================
source("files_production/config_production.R")

# Dieselben Pakete wie phase3_tilt.R. future und future.apply sind noetig, weil
# fit_all_trees() bei USE_PARALLEL = TRUE plan(multisession) aufruft.
suppressPackageStartupMessages({
  library(lidR); library(RANSAC); library(dplyr); library(tidyr); library(sf)
  if (USE_PARALLEL) { library(future); library(future.apply) }
})
options(lidR.progress = FALSE)   # Fortschrittsbalken flutet sonst das Protokoll

# FIX: sequenziell statt parallel. fit_all_trees() reicht bei USE_PARALLEL das
# GESAMTE LAS-Objekt an jeden future-Worker weiter; bei 4.4 Mio Punkten sind das
# 942 MB und future bricht mit der 500-MB-Grenze ab. Bei 40 Kronen fiel das nicht
# auf, weil die Wolke vorher gefiltert war. N_CORES ist auf dieser Maschine
# ohnehin 1, der Parallelpfad bringt also nichts und kostet nur das Serialisieren.
USE_PARALLEL <- FALSE

OPT_TOL  <- 0.15
OPT_ZMAX <- 5.0
OPT_MIN  <- 50L
if (!exists("MAX_TREES")) MAX_TREES <- Inf

# Zweite Variante mit angeglichenen Evidenzanforderungen, genau wie im
# bestehenden Produktionslauf: zusaetzlich der Kontinuitaetstest fuer das
# Stammband (maximale senkrechte Luecke 0.5 m). Die Punktschwelle ist hier
# bereits 50 und damit dieselbe, die der segmentierungsfreie Zweig im
# Gitteroptimum verlangt - angeglichen wird also nur noch die Kontinuitaet.
if (!exists("HARMONISED")) HARMONISED <- FALSE
if (HARMONISED) options(seg.harmonised = TRUE, seg.max_z_gap = 0.5)

OUT_DIR <- file.path(dirname(PATH$tilt_csv), "gridoptimum")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# --- Funktionen aus phase3_tilt.R, ohne das Skript auszufuehren ---------------
# phase3_tilt.R rechnet beim Sourcen den kompletten Lauf durch und wuerde
# tree_tilt_results.csv neu schreiben. Deshalb werden nur die Funktions-
# definitionen ausgewertet - identischer Code, keine Seiteneffekte.
ex <- parse("files_production/phase3_tilt.R")
n_fun <- 0L
for (e in ex)
  if (is.call(e) && identical(as.character(e[[1]]), "<-") && length(e) == 3L &&
      is.call(e[[3]]) && identical(as.character(e[[3]][[1]]), "function")) {
    eval(e, envir = globalenv()); n_fun <- n_fun + 1L
  }
cat(sprintf("Funktionen uebernommen: %d\n", n_fun))
stopifnot(exists("fit_one_tree"), exists("fit_all_trees"),
          exists("filter_tree_outliers_pca"))

# --- Parameter dieses Laufs ---------------------------------------------------
PARAMS$ransac_tol <- OPT_TOL
PARAMS$min_pts    <- OPT_MIN
cat(sprintf("Konfiguration: Toleranz %.2f m | Abschnitt %.0f m | min_pts %d | stem_tol %.2f\n",
            PARAMS$ransac_tol, OPT_ZMAX, PARAMS$min_pts, PARAMS$stem_tol))

# --- Wolke --------------------------------------------------------------------
las <- readLAS(PATH$seg_las)
# The main phase3 script labels these documented UTM-8N coordinates before
# fitting. Function-only extraction above does not execute that statement.
# Restore it explicitly and reject a conflicting known CRS before the long fit.
if (is.empty(las)) stop("Segmentierte Wolke leer.")
project_crs <- sf::st_crs(PROJECT_EPSG)
if (is.na(project_crs) || !isFALSE(sf::st_is_longlat(project_crs)))
  stop("PROJECT_EPSG must identify a projected coordinate system")
if (is.na(sf::st_crs(las))) {
  sf::st_crs(las) <- project_crs
  cat(sprintf("Fehlendes CRS-Tag im Speicher ergaenzt: EPSG:%d; Koordinaten unveraendert.\n", PROJECT_EPSG))
} else if (!isTRUE(sf::st_crs(las) == project_crs)) {
  stop("Segmentierte Wolke hat ein anderes CRS als PROJECT_EPSG; Eingabe vor dem Fit pruefen.")
}
las_crs <- sf::st_crs(las)
# Exercise the later conversion now, before processing thousands of crowns.
probe_point <- sf::st_sfc(sf::st_point(c(las$X[1], las$Y[1])), crs = las_crs)
probe_wgs84 <- sf::st_coordinates(sf::st_transform(probe_point, 4326))
if (!all(is.finite(probe_wgs84))) stop("Coordinate-export preflight returned non-finite coordinates")
cat(sprintf("Koordinatenexport vorab geprueft: EPSG:%d -> EPSG:4326.\n", PROJECT_EPSG))
cat(sprintf("Segmentierte Wolke: %d Punkte | Z %.2f bis %.2f m\n",
            npoints(las), min(las@data$Z), max(las@data$Z)))
las <- filter_tree_outliers_pca(las)

# Kappung des Stammabschnitts. Sie ist der Teil der Konfiguration, den die
# laufende Produktion NICHT kennt - dort wird bis zur Stammspitze gefittet.
n_before <- npoints(las)
las <- filter_poi(las, Z <= OPT_ZMAX)
cat(sprintf("Kappung bei %.0f m: %d von %d Punkten bleiben (%.1f %%)\n",
            OPT_ZMAX, npoints(las), n_before, 100 * npoints(las) / n_before))

if (is.finite(MAX_TREES)) {
  ids <- sort(unique(las@data$treeID[!is.na(las@data$treeID) & las@data$treeID > 0]))
  keep <- ids[seq_len(min(length(ids), MAX_TREES))]
  las <- filter_poi(las, treeID %in% keep)
  cat(sprintf("LAUFZEITMESSUNG: nur %d von %d Kronen\n", length(keep), length(ids)))
}

t0 <- Sys.time()
set.seed(MASTER_SEED)
res <- fit_all_trees(las)
# Preserve expensive fit results separately before any coordinate/CSV export.
# Unique checkpoint names retain earlier attempts. They are not auto-loaded.
checkpoint_dir <- file.path(OUT_DIR, "checkpoints")
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
checkpoint <- tempfile("fits_", tmpdir = checkpoint_dir, fileext = ".rds")
saveRDS(list(schema = "phase3_raw_fits_v1", results = res, crs = las_crs,
             parameters = PARAMS, height_zones = HEIGHT_ZONES,
             harmonised = HARMONISED, max_trees = MAX_TREES, z_max = OPT_ZMAX,
             master_seed = MASTER_SEED, rng_kind = RNGkind(),
             source_md5 = tools::md5sum(c(PATH$seg_las,
               "files_production/phase3_tilt.R", "files_production/config_production.R",
               "files_production/phase3_tilt_gridoptimum.R"))), checkpoint)
cat(sprintf("Fit-Zwischenstand gespeichert: %s\n", checkpoint))
# FIX: add_coordinates() fehlte. phase3_tilt.R ruft es nach fit_all_trees() auf;
# ohne easting/northing brechen alle nachgelagerten Auswertungen ab.
res <- add_coordinates(res, las_crs)
dt <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
cat(sprintf("\nRechenzeit: %.1f min fuer %d Kronen (%.2f s je Krone)\n",
            dt, nrow(res), dt * 60 / nrow(res)))

suffix <- paste0(if (HARMONISED) "_harmonised" else "",
                 if (is.finite(MAX_TREES)) sprintf("_probe%d", MAX_TREES) else "")
f_out <- file.path(OUT_DIR, sprintf("tree_tilt_results_gridoptimum%s.csv", suffix))
write.csv(res, f_out, row.names = FALSE)

cat(sprintf("Variante: %s\n",
            if (HARMONISED) "angeglichen (Z-Luecke <= 0.5 m)" else "roh"))
if ("reason" %in% names(res)) {
  cat("Ablehnungsgruende:\n"); print(table(res$reason, useNA = "ifany"))
}
cat(sprintf("Kronen: %d | mit Achse 0-1 m: %d | ueber ganzen Stamm: %d\n",
            nrow(res), sum(is.finite(res$tilt_zone_1m)), sum(is.finite(res$tilt_zone_total))))
tt <- res$tilt_zone_total[is.finite(res$tilt_zone_total)]
if (length(tt))
  cat(sprintf("Neigung ganzer Stamm: Mittel %.1f | Median %.1f | Spanne %.1f-%.1f Grad\n",
              mean(tt), median(tt), min(tt), max(tt)))
cat(sprintf("[fertig] %s\n", f_out))
