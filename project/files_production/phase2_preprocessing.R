# =============================================================================
# PHASE 2 (PRODUCTION) — PREPROCESSING + SEGMENTIERUNG
#
# Pipeline:
#   1. Klassifiziertes LAS aus Phase 1 laden
#   2. Hoehen-Normalisierung gegen DTM
#   3. CHM erzeugen (p2r 0.2 m + smoothed, validiert in project_val)
#   4. Adaptive Treetop-Detection (lmf mit Popescu-Wynne 2004 Funktion)
#   5. Li2012-Segmentierung — VOLL AUTOMATISCH (manual_tops_active = FALSE)
#   6. Output: segmentiertes nlas fuer Phase 3
#
# WICHTIG: Keine manuellen Seeds. project_val hatte 5 manuelle Seeds fuer
# problematische geneigte Baeume in einem 4-Plot-Ausschnitt — bei der vollen
# Punktwolke (~hunderte Baeume) nicht skalierbar. Methodische Limitation
# wird in der Diskussion offen ausgewiesen.
# =============================================================================

source("files_production/config_production.R")

suppressPackageStartupMessages({
  library(lidR)
  library(terra)
})


# -----------------------------------------------------------------------------
# A. KLASSIFIZIERTES LAS + DTM LADEN
# -----------------------------------------------------------------------------

# las_gnd_path <- file.path(PATH$out_dtm, "las_gnd_CSF.laz")
las_gnd_path <- file.path(PATH$out_dtm, "las_gnd_kette.laz")
if (!file.exists(las_gnd_path))
  stop("Klassifiziertes LAS aus Phase 1 fehlt: ", las_gnd_path,
       "\nBitte zuerst phase1_dtm.R ausfuehren.")
if (!file.exists(PATH$dtm_tif))
  stop("DTM aus Phase 1 fehlt: ", PATH$dtm_tif)

cat(sprintf("\n=== Phase 2 (Production) — Preprocessing + Segmentierung ===\n"))
t0 <- Sys.time()

las_gnd <- readLAS(las_gnd_path)
# #dtm     <- terra::rast(PATH$dtm_tif)
# dtm = terra::rast("outputs_production/dtm/dtm_CSF_TIN.tif")
dtm     <- terra::rast(PATH$dtm_tif)
cat(sprintf("  LAS: %d Punkte | DTM: %.2f m Aufloesung\n",
            npoints(las_gnd), terra::res(dtm)[1]))


# -----------------------------------------------------------------------------
# B. NORMALISIERUNG (Hoehe ueber Boden)
# -----------------------------------------------------------------------------

cat(sprintf("\n[B] Hoehen-Normalisierung ...\n"))
set.seed(MASTER_SEED)
nlas <- normalize_height(las_gnd, dtm)

writeLAS(nlas, PATH$nlas)
cat(sprintf("    Normalisiertes LAS: %s\n", PATH$nlas))

# QC: Bodenpunkte sollten ~0 m haben
gnd_z <- nlas@data$Z[nlas@data$Classification == 2L]
cat(sprintf("    QC Bodenpunkt-Z: mean=%.3f, |Z|>0.1 m bei %.1f%% (Ziel <5%%)\n",
            mean(gnd_z, na.rm = TRUE),
            100 * mean(abs(gnd_z) > 0.1, na.rm = TRUE)))


# -----------------------------------------------------------------------------
# C. CHM ERZEUGEN (p2r 0.2 m + 3x3 Median-Smoothing)
# -----------------------------------------------------------------------------

cat(sprintf("\n[C] CHM-Erstellung (p2r 0.2 m smoothed) ...\n"))
chm_raw <- rasterize_canopy(nlas, 0.20, p2r(subcircle = 0.2), pkg = "terra")
kernel  <- matrix(1, 3, 3)
chm     <- terra::focal(chm_raw, w = kernel, fun = median, na.rm = TRUE)
names(chm) <- "CHM"

terra::writeRaster(chm, PATH$chm_tif, overwrite = TRUE)
cat(sprintf("    CHM gespeichert: %s\n", PATH$chm_tif))
cat(sprintf("    CHM-Range: %.2f – %.2f m\n",
            terra::global(chm, "min", na.rm = TRUE)[1, 1],
            terra::global(chm, "max", na.rm = TRUE)[1, 1]))


# -----------------------------------------------------------------------------
# D. TREETOP-DETECTION (adaptive lmf, Popescu & Wynne 2004)
# -----------------------------------------------------------------------------

cat(sprintf("\n[D] Treetop-Detection (adaptive lmf) ...\n"))
ttops <- locate_trees(chm, lmf(LMF_WS_FUN))

cat(sprintf("    %d Treetops gefunden | Mittl. Hoehe: %.2f m\n",
            nrow(ttops), mean(ttops$Z, na.rm = TRUE)))


# -----------------------------------------------------------------------------
# E. SEGMENTIERUNG — LI2012 (voll automatisch)
#
# Li2012 ist 3D-distanzbasiert, robust gegen geneigte Baeume.
# In project_val: zone_1m RMSE = 4.05° (Li2012) vs. 24.39° (Dalponte).
# -----------------------------------------------------------------------------

cat(sprintf("\n[E] Li2012-Segmentierung (dt1=%.1f, dt2=%.1f, Zu=%d, hmin=%.1f) ...\n",
            LI2012_DT1, LI2012_DT2, LI2012_ZU, LI2012_HMIN))

# Vor Segmentierung Bodenpunkte entfernen
nlas_noground <- filter_poi(nlas, Classification != 2)

set.seed(MASTER_SEED)
algo_li <- li2012(dt1 = LI2012_DT1, dt2 = LI2012_DT2,
                  Zu = LI2012_ZU, R = LI2012_R,
                  hmin = LI2012_HMIN, speed_up = LI2012_SPEED)
seglas_li <- segment_trees(nlas_noground, algo_li)
.hmax <- tapply(seglas_li@data$Z, seglas_li@data$treeID, max)
seglas_li@data$treeID[seglas_li@data$treeID %in% as.numeric(names(.hmax)[.hmax < 1.5])] <- NA

n_trees <- length(unique(seglas_li@data$treeID[!is.na(seglas_li@data$treeID)]))
unseg_pct <- 100 * mean(is.na(seglas_li@data$treeID))
cat(sprintf("    %d Baeume segmentiert | %.1f%% Punkte unsegmentiert\n",
            n_trees, unseg_pct))


# -----------------------------------------------------------------------------
# F. SEGMENTIERTES LAS SPEICHERN
# -----------------------------------------------------------------------------

writeLAS(seglas_li, PATH$seg_las)
cat(sprintf("\n[F] Segmentiertes LAS: %s\n", PATH$seg_las))


# -----------------------------------------------------------------------------
# G. ZUSAMMENFASSUNG
# -----------------------------------------------------------------------------

runtime <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
cat(sprintf("\n[G] Phase 2 abgeschlossen in %.1f min\n", runtime))
cat(sprintf("    Weiter mit: phase3_tilt.R\n"))

writeLines(capture.output(sessionInfo()),
           file.path(PATH$out_seg, "phase2_sessionInfo.txt"))
