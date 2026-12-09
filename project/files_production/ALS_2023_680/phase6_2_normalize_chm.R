# =============================================================================
# phase6_2_normalize_chm.R — 6.2 NORMALISIERUNG + CHM + TREETOPS
#                            (spiegelt Phase 1_2/2)
# ALS: CHM 0.5 m (real ~115 pts/m^2, dicht) + Höhendeckel + höhenabh. lmf-Fenster.
# =============================================================================
source("files_production/ALS_2023_680/config_als.R")
suppressPackageStartupMessages({ library(lidR); library(terra); library(sf) })

stopifnot(file.exists(F_LASGND), file.exists(F_DTM))
las_gnd <- readLAS(F_LASGND)
dtm     <- terra::rast(F_DTM)

# --- Höhennormalisierung + Höhendeckel ---------------------------------------
nlas <- normalize_height(las_gnd, dtm)
n0   <- npoints(nlas)
nlas <- filter_poi(nlas, Z < MAX_HEIGHT & Z > MIN_HEIGHT)
cat(sprintf("[6.2] Normalisiert + Deckel [%.0f, %.0f] m: %d -> %d Punkte\n",
            MIN_HEIGHT, MAX_HEIGHT, n0, npoints(nlas)))
writeLAS(nlas, F_NLAS)

# --- CHM (ALS-tauglich: gröber + Lücken füllen) ------------------------------
chm <- rasterize_canopy(nlas, res = CHM_RES,
                        p2r(subcircle = CHM_SUBCIRCLE, na.fill = tin()), pkg = "terra")
chm <- terra::focal(chm, matrix(1,3,3), fun = median, na.rm = TRUE)
terra::writeRaster(chm, F_CHM, overwrite = TRUE)
cat(sprintf("[6.2] CHM (%.1f m): %.1f – %.1f m\n", CHM_RES,
            terra::global(chm, "min", na.rm = TRUE)[1,1],
            terra::global(chm, "max", na.rm = TRUE)[1,1]))

# --- Treetops (breitere, höhenabhängige lmf-Fenster) -------------------------
ttops <- locate_trees(chm, lmf(LMF_WS_FUN, hmin = LMF_HMIN))
sf::st_write(ttops, F_TTOPS, delete_dsn = TRUE, quiet = TRUE)
cat(sprintf("[6.2] %d Treetops | mittl. Höhe %.1f m -> %s\n",
            nrow(ttops), mean(ttops$Z, na.rm = TRUE), F_TTOPS))
