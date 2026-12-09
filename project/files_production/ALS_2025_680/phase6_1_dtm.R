# =============================================================================
# phase6_1_dtm.R — 6.1 BODEN + DTM  (spiegelt Phase 1a)
# 2x2-Gitter Ground x Interpolation, GNSS-validiert -> bestes DTM + klassif. LAS.
# ALS: 0.5-m-DTM (real ~115 pts/m^2, dicht) + feineres CSF-Tuch (Mikrorelief).
# =============================================================================
source("files_production/ALS_2025_680/config_als.R")
suppressPackageStartupMessages({ library(lidR); library(terra); library(sf) })

# --- ALS laden -> AOI (Feldplots + Puffer) -> UTM 8N -------------------------
ctg <- readLAScatalog(ALS_FILES)
if (is.na(sf::st_crs(ctg)$epsg)) {          # File hat leeres CRS-Tag -> Quelle-CRS setzen
  sf::st_crs(ctg) <- ALS_SOURCE_EPSG
  cat(sprintf("[6.1] CRS-Tag fehlte -> Quelle auf EPSG:%d gesetzt\n", ALS_SOURCE_EPSG))
}
cat(sprintf("[6.1] Katalog: %d Kacheln | CRS EPSG:%s\n",
            length(ctg$filename), sf::st_crs(ctg)$epsg))

if (is.null(AOI_MODE)) {
  las <- readLAS(ctg)                         # ganze Flaeche (RAM beachten!)
} else {
  # AOI-Quelle: "uav" = UAV-Ergebnisflaeche (gleiches Gebiet wie die UAV-Referenz)
  #             "field" = Feldplots-Bbox
  # AOI-Geometrie zentral in config_als.R (aoi_bbox) -> auch "plot_s1"/"plot_s2"
  bb <- aoi_bbox()
  cat(sprintf("[6.1] AOI = %s | E[%.1f, %.1f] N[%.1f, %.1f] = %.0f x %.0f m\n",
              AOI_MODE, bb[1], bb[2], bb[3], bb[4], bb[2]-bb[1], bb[4]-bb[3]))
  ccrs <- sf::st_crs(ctg)
  if (!is.na(ccrs$epsg) && ccrs$epsg != TARGET_EPSG) {           # AOI in Katalog-CRS
    cor <- as.matrix(expand.grid(x = bb[1:2], y = bb[3:4]))
    cc  <- sf::sf_project(sf::st_crs(TARGET_EPSG), ccrs, cor)
    clipbb <- c(min(cc[,1]), max(cc[,1]), min(cc[,2]), max(cc[,2]))
  } else clipbb <- bb
  las <- clip_rectangle(ctg, clipbb[1], clipbb[3], clipbb[2], clipbb[4])
}
stopifnot(!is.empty(las))

if (!is.na(sf::st_crs(las)$epsg) && sf::st_crs(las)$epsg != TARGET_EPSG) {   # -> UTM 8N
  # st_transform (lidR) reprojiziert korrekt: Koordinaten UND Header-Offsets/Scale
  # werden angepasst. Funktioniert, weil das Quell-CRS oben (3413) gesetzt wurde —
  # ohne gueltiges Quell-CRS wuesste st_transform nicht, WOVON es transformieren soll.
  las <- sf::st_transform(las, TARGET_EPSG)
}
las@data$Classification <- 0L
cat(sprintf("[6.1] AOI-Wolke: %d Punkte | %.1f pts/m^2\n",
            npoints(las), npoints(las)/as.numeric(sf::st_area(las))))

# --- Kontrollpunkte wie bei UAV-SfM (B00): S2-GNSS und Pyramidenecken S2 -------
# Seit 23.10.2026 (vorher S1 + S2 ohne Stabhoehe, Zellwert, RMSE mit Versatz).
# Bodenhoehe: GNSS-Hoehe minus Stabhoehe, Pyramidenecken minus ihre Hoehe ueber
# dem Boden; Werte und Pyramidendatei aus phase1b_dtm_evaluation.R. DTM-Hoehe
# bilinear. Gewaehlt wird nach RMSE ohne Hoehenversatz (mittleres Residuum je
# Kampagne abgezogen), wie bei UAV-SfM. Jeder Kandidat muss alle Kontrollpunkte
# in der AOI abdecken.
# g1 <- read.csv(GNSS_S1_CSV)                            # s1: sauber
# gnss <- rbind(data.frame(E = g1$Easting, N = g1$Northing, Z = g1$Elevation),
#               data.frame(E = g2$Easting, N = g2$Northing, Z = g2$Elevation))
k_ <- new.env()
for (x in parse("files_production/phase1b_dtm_evaluation.R"))
  if (is.call(x) && identical(x[[1]], as.name("<-")) && is.symbol(x[[2]]) &&
      as.character(x[[2]]) %in% c("ROVER_H", "PYR_LEG", "PYRAMIDS")) eval(x, k_)
g2 <- read.csv(GNSS_S2_CSV, header = FALSE, skip = 1)  # s2: abschliessendes Komma -> positionell
names(g2)[1:4] <- c("Name", "Easting", "Northing", "Elevation")
pyr <- read.csv(k_$PYRAMIDS, check.names = FALSE)
pyr <- pyr[!grepl("center", pyr$Description, ignore.case = TRUE), ]
innen <- function(e, n) e > min(las$X) & e < max(las$X) & n > min(las$Y) & n < max(las$Y)
g2 <- g2[innen(g2$Easting, g2$Northing), ]; pyr <- pyr[innen(pyr$Easting, pyr$Northing), ]
gnss <- rbind(data.frame(kampagne = "GNSS S2", E = g2$Easting, N = g2$Northing, Z = g2$Elevation - k_$ROVER_H),
              data.frame(kampagne = "Pyramide S2", E = pyr$Easting, N = pyr$Northing, Z = pyr$Elevation - k_$PYR_LEG))
cat(sprintf("[6.1] Kontrollpunkte in der AOI: %d GNSS S2, %d Pyramidenecken\n", nrow(g2), nrow(pyr)))
if (nrow(g2) < 3) stop("Weniger als 3 S2-GNSS-Punkte in der AOI")
ohne_versatz <- function(r, kamp) sqrt(mean((r - ave(r, kamp))^2))

mk_ground <- function(a) switch(a,
  csf = csf(sloop_smooth = CSF_PARAMS$sloop_smooth, class_threshold = CSF_PARAMS$class_threshold,
            cloth_resolution = CSF_PARAMS$cloth_resolution, rigidness = CSF_PARAMS$rigidness),
  mcc = mcc(s = MCC_PARAMS$s, t = MCC_PARAMS$t),
  stop("Unbekannter Ground-Algo"))
mk_interp <- function(a) switch(a,
  tin = tin(), knnidw = knnidw(k = KNN_K, p = KNN_P), kriging = stop("Nur TIN oder KNN-IDW"),
  stop("Unbekannte Interpolation"))

# --- Gitter: Ground einmal je Algo, dann TIN und KNN-IDW -------------------
if (any(!DTM_GROUND_ALGOS %in% c("csf", "mcc")) || any(!DTM_INTERP %in% c("tin", "knnidw")))
  stop("DTM-Suche erlaubt nur CSF oder MCC mit TIN oder KNN-IDW")
rows <- list(); best_rmse <- Inf; best <- NULL; best_dtm <- NULL; best_gnd <- NULL
for (ga in DTM_GROUND_ALGOS) {
  set.seed(MASTER_SEED)
  lg <- tryCatch(classify_ground(las, mk_ground(ga)),
                 error = function(e) { cat("  Ground", ga, "Fehler:", conditionMessage(e), "\n"); NULL })
  if (is.null(lg)) next
  for (ia in DTM_INTERP) {
    dtm <- tryCatch(rasterize_terrain(lg, res = DTM_RES, algorithm = mk_interp(ia)),
                    error = function(e) { cat("  Interp", ia, "Fehler:", conditionMessage(e), "\n"); NULL })
    if (is.null(dtm)) next
    # z  <- terra::extract(dtm, cbind(gnss$E, gnss$N))[[1]]          # bis 23.10.2026: Zellwert
    z  <- terra::extract(dtm, cbind(gnss$E, gnss$N), method = "bilinear")[[1]]
    r  <- z - gnss$Z
    ok <- is.finite(r)
    gs <- gnss$kampagne == "GNSS S2"
    # rmse_m ist seit 23.10.2026 die RMSE ohne Hoehenversatz (Wahlkriterium);
    # die RMSE mit Versatz steht in rmse_mit_versatz_m.
    rmse <- if (all(ok)) ohne_versatz(r, gnss$kampagne) else NA_real_
    rows[[length(rows)+1]] <- data.frame(
      ground = ga, interp = ia, n_gnss = sum(ok & gs), n_pyramide = sum(ok & !gs), rmse_m = round(rmse, 5),
      rmse_ohne_versatz_gnss_m = if (all(ok)) round(ohne_versatz(r[gs], gnss$kampagne[gs]), 5) else NA_real_,
      versatz_gnss_m = round(mean(r[ok & gs]), 4), versatz_pyramide_m = if (any(!gs)) round(mean(r[ok & !gs]), 4) else NA_real_,
      rmse_mit_versatz_m = round(sqrt(mean(r[ok]^2)), 4))
    cat(sprintf("  %-3s x %-7s | n=%d+%d | RMSE ohne Versatz=%s m\n", ga, ia, sum(ok & gs), sum(ok & !gs),
                if (is.finite(rmse)) sprintf("%.4f", rmse) else "NA (nicht alle Kontrollpunkte abgedeckt)"))
    if (is.finite(rmse) && rmse < best_rmse) { best_rmse <- rmse; best <- c(ga, ia); best_dtm <- dtm; best_gnd <- lg }
  }
}
combo <- do.call(rbind, rows)
write.csv(combo, file.path(DIRS$dtm, "dtm_grid_gnss_rmse.csv"), row.names = FALSE)

if (is.null(best_dtm))
  stop("Kein gueltiges DTM — GNSS ausserhalb AOI? (n_gnss=0) oder gstat fehlt (kriging).")
cat(sprintf("[6.1] Beste Kombi: %s + %s | RMSE ohne Versatz=%.4f m\n", best[1], best[2], best_rmse))
terra::writeRaster(best_dtm, F_DTM, overwrite = TRUE)
writeLAS(best_gnd, F_LASGND)
saveRDS(list(ground = best[1], interp = best[2], rmse = best_rmse, kriterium = "RMSE ohne Hoehenversatz",
             kontrollpunkte = table(gnss$kampagne)),
        file.path(DIRS$dtm, "dtm_best_combo_als.rds"))
cat(sprintf("[6.1] gespeichert: %s | %s\n", F_DTM, F_LASGND))
