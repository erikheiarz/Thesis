# =============================================================================
# PHASE 1 (PRODUCTION) — DTM-ERSTELLUNG
#
# Wendet das DTM-Rezept der Kette (Entscheidung von Schritt A0, gelesen mit
# files_production/dtm_rezept.R) direkt auf die volle clipped UAV-Punktwolke an.
#
# OUTPUT:
#   outputs_production/B01_gelaende/dtm/dtm_kette.tif, las_gnd_kette.laz
# =============================================================================

source("files_production/config_production.R")

suppressPackageStartupMessages({
  library(lidR)
  library(terra)
  library(rgl)
})


# -----------------------------------------------------------------------------
# A. ROHDATEN LADEN
# -----------------------------------------------------------------------------

if (!file.exists(PATH$las_raw))
  stop("UAV-Rohdaten nicht gefunden: ", PATH$las_raw)

cat(sprintf("\n=== Phase 1 (Production) — DTM-Erstellung ===\n"))
cat(sprintf("Eingang: %s\n", basename(PATH$las_raw)))

t0 <- Sys.time()
las_raw <- readLAS(PATH$las_raw, select = "xyzcr")

# Classification = 0 setzen (frische Klassifikation; Hersteller-Labels ignorieren)
las_raw@data$Classification <- 0L

cat(sprintf("  %d Punkte | Extent: E=[%.1f, %.1f] N=[%.1f, %.1f]\n",
            npoints(las_raw),
            las_raw@header$`Min X`, las_raw@header$`Max X`,
            las_raw@header$`Min Y`, las_raw@header$`Max Y`))

plot(las_raw, bg = "white")

# -----------------------------------------------------------------------------
# B. BODENKLASSIFIKATION — CSF
# -----------------------------------------------------------------------------

# cat(sprintf("\n[B] MCC-Bodenklassifikation (s=%.1f, t=%.1f) ...\n", MCC_S, MCC_T))
# set.seed(MASTER_SEED)
# las_gnd <- classify_ground(las_raw, algorithm = csf(FALSE, 0.3, 0.3, 2L))
#
# las_gnd <- classify_ground(las_raw, algorithm = mcc(MCC_S, MCC_T))
cat(sprintf("\n[B] Bodenklassifikation %s ...\n", dtm_rezept_text()))
set.seed(MASTER_SEED)
# las_gnd <- classify_ground(las_raw, algorithm = csf(FALSE, 0.3, 0.5, 3L))   # bis 23.10.2026 fest
las_gnd <- classify_ground(las_raw, algorithm = dtm_bodenfilter(), last_returns = FALSE)

n_gnd <- sum(las_gnd@data$Classification == 2L)
cat(sprintf("  %d Bodenpunkte (%.1f%% von %d gesamt)\n",
            n_gnd, 100 * n_gnd / npoints(las_gnd), npoints(las_gnd)))
 



# -----------------------------------------------------------------------------
# B2. TRANSEKT-PLOT (QC der CSF-Bodenklassifikation)
# -----------------------------------------------------------------------------
suppressPackageStartupMessages(library(ggplot2))

# Transekt aus dem Extent ableiten: West -> Ost auf mittlerer Y-Höhe
xr <- range(las_gnd$X); yr <- range(las_gnd$Y)
p1 <- c(xr[1], mean(yr))
p2 <- c(xr[2], mean(yr))
# Alternativ diagonal SW->NE:  p1 <- c(xr[1], yr[1]); p2 <- c(xr[2], yr[2])

las_tr <- clip_transect(las_gnd, p1, p2, width = 5, xz = TRUE)   # xz=TRUE -> X=Distanz, Z=Höhe
df <- las_tr@data
df$Klasse <- ifelse(df$Classification == 2L, "Boden", "Nicht-Boden")

p_tr <- ggplot(df, aes(X, Z, colour = Klasse)) +
  geom_point(size = 0.5) +
  coord_equal() +
  scale_colour_manual(values = c("Boden" = "sienna3", "Nicht-Boden" = "forestgreen")) +
  labs(title = sprintf("Transekt — Bodenklassifikation %s", dtm_wahl()$cls_id),
       subtitle = sprintf("Breite 5 m | %d Bodenpunkte (%.1f%%)",
                          n_gnd, 100 * n_gnd / npoints(las_gnd)),
       x = "Distanz entlang Transekt (m)", y = "Z (m, absolut)", colour = NULL) +
  theme_minimal(base_size = 11)
print(p_tr)
ggsave(file.path(PATH$out_dtm, "transect_kette.png"), p_tr, width = 10, height = 4, dpi = 150)


# -----------------------------------------------------------------------------
# C. DTM-INTERPOLATION — KNN-IDW
# -----------------------------------------------------------------------------

cat(sprintf("\n[C] Interpolation %s (res=%.2f m) ...\n", dtm_kennung(), DTM_RES))
stopifnot(DTM_RES == dtm_aufloesung())
dtm <- rasterize_terrain(las_gnd,
                         res       = DTM_RES,
                         algorithm = dtm_interpolator())


#dtm <- rasterize_terrain(las_gnd, res = DTM_RES, algorithm = tin())   


cat(sprintf("  DTM-Range: %.2f – %.2f m (mean=%.2f)\n",
            terra::global(dtm, "min", na.rm = TRUE)[1, 1],
            terra::global(dtm, "max", na.rm = TRUE)[1, 1],
            terra::global(dtm, "mean", na.rm = TRUE)[1, 1]))

plot(dtm)

plot_dtm3d(dtm, bg = "white")
 
# -----------------------------------------------------------------------------
# D. DTM SPEICHERN
# -----------------------------------------------------------------------------

terra::writeRaster(dtm, PATH$dtm_tif, overwrite = TRUE)
cat(sprintf("\n[D] DTM gespeichert: %s\n", PATH$dtm_tif))

#terra::writeRaster(dtm, "outputs_production/dtm/dtm_CSF_TIN.tif", overwrite = TRUE)

# Optional: klassifiziertes LAS auch speichern (fuer Phase 2)
# las_gnd_path <- file.path(PATH$out_dtm, "las_gnd_MCC.laz")
las_gnd_path <- file.path(PATH$out_dtm, "las_gnd_kette.laz")
writeLAS(las_gnd, las_gnd_path)
cat(sprintf("    Klassifiziertes LAS: %s\n", las_gnd_path))


# -----------------------------------------------------------------------------
# E. ZUSAMMENFASSUNG + SESSION INFO
# -----------------------------------------------------------------------------

runtime <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
cat(sprintf("\n[E] Phase 1 abgeschlossen in %.1f min\n", runtime))

writeLines(capture.output(sessionInfo()),
           file.path(PATH$out_dtm, "phase1_sessionInfo.txt"))
