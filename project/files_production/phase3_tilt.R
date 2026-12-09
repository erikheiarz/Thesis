# =============================================================================
# PHASE 3 (PRODUCTION) — TREE TILT RANSAC + PCA-FILTER
#
# Wendet die in project_val validierte RANSAC-Pipeline auf das volle
# Untersuchungsgebiet an.
#
# Pipeline:
#   1. Segmentiertes LAS (Li2012) laden
#   2. PCA-Filter pro treeID (max_perp_dist = 1.0 m, validiert)
#   3. fit_all_trees(): RANSAC-Achsenfit pro Hoehenzone (1m, 2m, 5m, total)
#   4. Output: tree_tilt_results.csv mit allen Baeumen
#
# KEINE FELDVALIDIERUNG MEHR — die Parameter sind fix aus project_val.
# Output ist eine reine Tilt-Tabelle fuer nachgelagerte Analysen (Phase 4, 5).
# =============================================================================

source("files_production/config_production.R")

suppressPackageStartupMessages({
  library(lidR)
  library(RANSAC)
  library(dplyr)
  library(tidyr)
  library(sf)
  if (USE_PARALLEL) {
    library(future)
    library(future.apply)
  }
})


# -----------------------------------------------------------------------------
# A. HELPER-FUNKTIONEN (uebernommen aus project_val/tree_tilt_RANSAC_Cylinder_val.R)
# -----------------------------------------------------------------------------

make_na_result <- function(n_total, height_zones, reason = "failed") {
  out <- data.frame(
    n_total = n_total, n_stem = 0L,
    z_base = NA_real_, z_top = NA_real_,
    x0 = NA_real_, y0 = NA_real_, x1 = NA_real_, y1 = NA_real_,
    dx = NA_real_, dy = NA_real_, dz = NA_real_,
    vx = NA_real_, vy = NA_real_, vz = NA_real_,
    reason = reason
  )
  for (zn in names(height_zones)) {
    out[[paste0("tilt_", zn)]]        <- NA_real_
    out[[paste0("azimuth_", zn)]]     <- NA_real_
    out[[paste0("n_pts_", zn)]]       <- NA_integer_
    out[[paste0("fit_quality_", zn)]] <- "fail"
  }
  out
}


fit_zone_ransac <- function(pts_zone, params) {
  n_pts <- nrow(pts_zone)
  if (n_pts < FAIL_THRESHOLD)
    return(list(tilt = NA_real_, azimuth = NA_real_,
                n_pts = n_pts, quality = "fail"))

  n_min_zone <- max(6L, min(20L, n_pts %/% 3L))
  fit_x <- try(ransac_reg(X ~ Z, data = pts_zone,
                          n_min = n_min_zone, n_iter = params$ransac_iter,
                          tol = params$ransac_tol, verbose = FALSE), silent = TRUE)
  fit_y <- try(ransac_reg(Y ~ Z, data = pts_zone,
                          n_min = n_min_zone, n_iter = params$ransac_iter,
                          tol = params$ransac_tol, verbose = FALSE), silent = TRUE)

  if (inherits(fit_x, "try-error") || inherits(fit_y, "try-error"))
    return(list(tilt = NA_real_, azimuth = NA_real_,
                n_pts = n_pts, quality = "fail"))

  bx <- coef(fit_x)[["Z"]]; by <- coef(fit_y)[["Z"]]
  if (!all(is.finite(c(bx, by))))
    return(list(tilt = NA_real_, azimuth = NA_real_,
                n_pts = n_pts, quality = "fail"))

  tilt    <- atan(sqrt(bx^2 + by^2)) * 180 / pi
  az      <- (atan2(bx, by) * 180 / pi) %% 360
  quality <- if (n_pts < LOW_QUALITY_THRESHOLD) "low" else "ok"
  list(tilt = tilt, azimuth = az, n_pts = n_pts, quality = quality)
}


fit_cylinders_one_tree <- function(tree_pts, params) {
  n_total <- nrow(tree_pts)
  fail <- function(reason) list(
    ok = FALSE, reason = reason, n_total = n_total, n_stem = 0L,
    z_base = NA_real_, z_top = NA_real_,
    x0 = NA_real_, y0 = NA_real_, x1 = NA_real_, y1 = NA_real_,
    dx = NA_real_, dy = NA_real_, dz = NA_real_,
    vx = NA_real_, vy = NA_real_, vz = NA_real_, pts_stem = NULL)

  if (n_total < params$min_pts) return(fail("too_few_total_pts"))

  z_base <- as.numeric(quantile(tree_pts$Z, params$z_base_prob, na.rm = TRUE))
  z_top  <- as.numeric(quantile(tree_pts$Z, params$z_top_prob,  na.rm = TRUE))
  if (!is.finite(z_base) || !is.finite(z_top) || z_top <= z_base)
    return(fail("invalid_z_range"))

  in_base <- tree_pts$Z <= z_base + params$band
  in_top  <- tree_pts$Z >= z_top  - params$band
  if (sum(in_base) < 3L || sum(in_top) < 3L)
    return(fail("insufficient_band_pts"))

  x_base_med <- median(tree_pts$X[in_base], na.rm = TRUE)
  y_base_med <- median(tree_pts$Y[in_base], na.rm = TRUE)
  x_top_med  <- median(tree_pts$X[in_top],  na.rm = TRUE)
  y_top_med  <- median(tree_pts$Y[in_top],  na.rm = TRUE)

  dz0 <- z_top - z_base
  sx0 <- (x_top_med - x_base_med) / dz0
  sy0 <- (y_top_med - y_base_med) / dz0

  pts_q <- tree_pts[tree_pts$Z >= z_base & tree_pts$Z <= z_top, ]
  x_pred0 <- x_base_med + sx0 * (pts_q$Z - z_base)
  y_pred0 <- y_base_med + sy0 * (pts_q$Z - z_base)
  dist_xy <- sqrt((pts_q$X - x_pred0)^2 + (pts_q$Y - y_pred0)^2)
  pts_stem <- pts_q[dist_xy <= params$stem_tol, ]

  if (nrow(pts_stem) < params$min_pts)
    return(fail("too_few_stem_pts"))

  # FIX (Hebel seg.harmonised): Kontinuitaetstest fuer das Stammband.
  #
  # WARUM
  #   Die beiden Detektionszweige verlangen unterschiedlich viel Evidenz pro
  #   Stamm: der segmentierungsfreie fordert 80 Inlier UND eine maximale
  #   senkrechte Luecke von 0.5 m, dieser hier 30 Stammpunkte OHNE
  #   Kontinuitaetspruefung. Das macht den Methodenvergleich unfair, unabhaengig
  #   davon, welche Stammzahl herauskommt. Der Hebel gleicht die Anforderungen
  #   an -- Herstellung gleicher Bedingungen, keine Anpassung an ein erwartetes
  #   Ergebnis. Deshalb VOR dem Blick auf die Stammzahl festgelegt und in
  #   BEIDEN Varianten berichtet.
  #
  # WARUM DIE BEGRUENDUNG HIER ANDERS LAUTET ALS IM STEM-ONLY-ZWEIG
  #   Dort waehlt RANSAC seine Inlier selbst und kann kollineare, aber
  #   unverbundene Punktgruppen einsammeln (Bodenvegetation plus Ast eines
  #   Nachbarbaums) -- gemessen: echte Staemme 0.17 m Medianluecke, verworfene
  #   Kandidaten ab 0.87 m. Hier ist die Punktmenge durch li2012 bereits
  #   raeumlich zusammenhaengend; der Test faengt Baeume, deren Achse faktisch
  #   von Kronenpunkten mit einer Luecke zum Stammband bestimmt wird. Der Effekt
  #   duerfte kleiner sein -- wie klein, wird gemessen.
  if (isTRUE(getOption("seg.harmonised", FALSE))) {
    z_sorted  <- sort(pts_stem$Z)
    z_gap_max <- if (length(z_sorted) > 1L) max(diff(z_sorted)) else Inf
    if (!is.finite(z_gap_max) || z_gap_max > getOption("seg.max_z_gap", 0.5))
      return(fail("z_gap_too_large"))
  }

  fit_x <- try(ransac_reg(X ~ Z, data = pts_stem,
                          n_min = max(10L, nrow(pts_stem) %/% 3L),
                          n_iter = params$ransac_iter,
                          tol = params$ransac_tol, verbose = FALSE), silent = TRUE)
  fit_y <- try(ransac_reg(Y ~ Z, data = pts_stem,
                          n_min = max(10L, nrow(pts_stem) %/% 3L),
                          n_iter = params$ransac_iter,
                          tol = params$ransac_tol, verbose = FALSE), silent = TRUE)

  if (inherits(fit_x, "try-error") || inherits(fit_y, "try-error"))
    return(fail("ransac_failed"))

  bx <- coef(fit_x)[["Z"]]; by <- coef(fit_y)[["Z"]]
  ax <- coef(fit_x)[["(Intercept)"]]; ay <- coef(fit_y)[["(Intercept)"]]

  x0 <- ax + bx * z_base; y0 <- ay + by * z_base
  x1 <- ax + bx * z_top;  y1 <- ay + by * z_top
  dx <- x1 - x0; dy <- y1 - y0; dz <- z_top - z_base
  L  <- sqrt(dx^2 + dy^2 + dz^2)

  list(ok = TRUE, reason = NA_character_,
       n_total = n_total, n_stem = nrow(pts_stem),
       z_base = z_base, z_top = z_top,
       x0 = x0, y0 = y0, x1 = x1, y1 = y1,
       dx = dx, dy = dy, dz = dz,
       vx = dx / L, vy = dy / L, vz = dz / L,
       pts_stem = pts_stem)
}


fit_one_tree <- function(tree_pts, height_zones, params) {
  glob <- fit_cylinders_one_tree(tree_pts, params)
  base <- data.frame(
    n_total = glob$n_total, n_stem = glob$n_stem,
    z_base = glob$z_base, z_top = glob$z_top,
    x1 = glob$x1, y1 = glob$y1,
    dx = glob$dx, dy = glob$dy, dz = glob$dz,
    vx = glob$vx, vy = glob$vy, vz = glob$vz,
    reason = glob$reason
  )

  if (!glob$ok) {
    for (zn in names(height_zones)) {
      base[[paste0("tilt_", zn)]]        <- NA_real_
      base[[paste0("azimuth_", zn)]]     <- NA_real_
      base[[paste0("n_pts_", zn)]]       <- NA_integer_
      base[[paste0("fit_quality_", zn)]] <- "fail"
    }
    return(base)
  }

  pts_stem <- glob$pts_stem
  for (zn in names(height_zones)) {
    z_max <- height_zones[[zn]]
    pts_zone <- if (is.na(z_max)) pts_stem
                else pts_stem[pts_stem$Z <= glob$z_base + z_max, ]
    fz <- fit_zone_ransac(pts_zone, params)
    base[[paste0("tilt_", zn)]]        <- fz$tilt
    base[[paste0("azimuth_", zn)]]     <- fz$azimuth
    base[[paste0("n_pts_", zn)]]       <- fz$n_pts
    base[[paste0("fit_quality_", zn)]] <- fz$quality
  }
  base
}


fit_all_trees <- function(las_obj) {
  tree_ids <- sort(unique(las_obj@data$treeID[
    !is.na(las_obj@data$treeID) & las_obj@data$treeID > 0
  ]))
  if (length(tree_ids) == 0) stop("Keine treeIDs im LAS gefunden.")

  cat(sprintf("    fit_all_trees: %d Baeume zu prozessieren ...\n", length(tree_ids)))

  process_one <- function(tid) {
    tree_pts <- as.data.frame(
      las_obj@data[las_obj@data$treeID == tid & !is.na(las_obj@data$treeID),
                   c("X", "Y", "Z", "Classification")]
    )
    if (PARAMS$remove_gnd && "Classification" %in% names(tree_pts))
      tree_pts <- tree_pts[tree_pts$Classification != 2L, ]
    res <- fit_one_tree(tree_pts, HEIGHT_ZONES, PARAMS)
    res$treeID <- tid
    res
  }

  t0 <- Sys.time()
  if (USE_PARALLEL && length(tree_ids) >= 10) {
    plan(multisession, workers = N_CORES)
    on.exit(plan(sequential), add = TRUE)
    results <- future_lapply(tree_ids, process_one,
                              future.seed = MASTER_SEED)
  } else {
    results <- lapply(tree_ids, process_one)
  }
  res <- bind_rows(results)
  res <- res[, c("treeID", setdiff(names(res), "treeID"))]
  attr(res, "runtime_seconds") <-
    as.numeric(difftime(Sys.time(), t0, units = "secs"))
  res
}


add_coordinates <- function(res, las_crs) {
  res$easting  <- res$x1 - res$dx * (res$z_top - res$z_base) /
                  pmax(res$dz, .Machine$double.eps)
  res$northing <- res$y1 - res$dy * (res$z_top - res$z_base) /
                  pmax(res$dz, .Machine$double.eps)
  # WGS84-Konvertierung
  ok <- is.finite(res$easting) & is.finite(res$northing)
  if (any(ok)) {
    pts_sf <- sf::st_as_sf(res[ok, ], coords = c("easting", "northing"),
                            crs = las_crs, remove = FALSE)
    wgs <- sf::st_transform(pts_sf, 4326)
    coords <- sf::st_coordinates(wgs)
    res$longitude <- NA_real_; res$latitude <- NA_real_
    res$longitude[ok] <- coords[, 1]
    res$latitude[ok]  <- coords[, 2]
  }
  res
}


filter_tree_outliers_pca <- function(las_obj,
                                     max_perp_dist = PCA_MAX_PERP_DIST,
                                     min_pts = PCA_MIN_PTS) {
  d <- las_obj@data
  keep <- rep(TRUE, nrow(d))
  tids <- unique(d$treeID[!is.na(d$treeID) & d$treeID > 0])

  for (tid in tids) {
    idx <- which(d$treeID == tid)
    if (length(idx) < min_pts) next
    pts <- as.matrix(d[idx, c("X", "Y", "Z")])
    centroid <- colMeans(pts)
    pts_c <- sweep(pts, 2, centroid)
    pca <- tryCatch(prcomp(pts_c, center = FALSE), error = function(e) NULL)
    if (is.null(pca)) next
    pc1 <- pca$rotation[, 1]
    proj <- as.numeric(pts_c %*% pc1)
    parallel <- outer(proj, pc1)
    perp <- pts_c - parallel
    dist_perp <- sqrt(rowSums(perp^2))
    keep[idx[dist_perp > max_perp_dist]] <- FALSE
  }

  cat(sprintf("    PCA-Filter (max_perp=%.2f m): %d → %d (%.1f%% entfernt)\n",
              max_perp_dist, nrow(d), sum(keep),
              100 * (1 - sum(keep) / nrow(d))))

  las_obj@data <- las_obj@data[keep, ]
  las_obj
}


# -----------------------------------------------------------------------------
# B. MAIN WORKFLOW
# -----------------------------------------------------------------------------

if (!file.exists(PATH$seg_las))
  stop("Segmentiertes LAS aus Phase 2 fehlt: ", PATH$seg_las)

cat(sprintf("\n=== Phase 3 (Production) — Tree Tilt RANSAC ===\n"))
cat(sprintf("Eingang: %s\n", basename(PATH$seg_las)))
t0 <- Sys.time()

las <- readLAS(PATH$seg_las)
if (is.empty(las)) stop("LAS leer.")
lidR::st_crs(las) <- PROJECT_EPSG
las_crs <- sf::st_crs(las)


# -----------------------------------------------------------------------------
# C. PCA-AUSREISSERFILTER
# -----------------------------------------------------------------------------

cat(sprintf("\n[C] PCA-Filter pro treeID ...\n"))
las <- filter_tree_outliers_pca(las)


# -----------------------------------------------------------------------------
# D. RANSAC-FIT FUER ALLE BAEUME
# -----------------------------------------------------------------------------

cat(sprintf("\n[D] RANSAC-Fit fuer alle Baeume (parallel: %s, cores: %d) ...\n",
            USE_PARALLEL, N_CORES))
set.seed(MASTER_SEED)
res <- fit_all_trees(las)
res <- add_coordinates(res, las_crs)

runtime_ransac <- attr(res, "runtime_seconds")
cat(sprintf("    Fertig in %.1f min (%d Baeume)\n",
            runtime_ransac / 60, nrow(res)))


# -----------------------------------------------------------------------------
# E. QUALITAETSSTATISTIK
# -----------------------------------------------------------------------------

cat(sprintf("\n[E] Qualitaetsuebersicht pro Zone:\n"))
for (zn in names(HEIGHT_ZONES)) {
  q_col <- paste0("fit_quality_", zn)
  if (q_col %in% names(res)) {
    tab <- table(res[[q_col]], useNA = "ifany")
    cat(sprintf("    %-12s ok=%4d  low=%4d  fail=%4d\n",
                zn,
                sum(res[[q_col]] == "ok",   na.rm = TRUE),
                sum(res[[q_col]] == "low",  na.rm = TRUE),
                sum(res[[q_col]] == "fail", na.rm = TRUE)))
  }
}

cat(sprintf("\n    Median tilt_zone_1m: %.2f deg (Range: %.2f–%.2f)\n",
            median(res$tilt_zone_1m, na.rm = TRUE),
            min(res$tilt_zone_1m,    na.rm = TRUE),
            max(res$tilt_zone_1m,    na.rm = TRUE)))


# -----------------------------------------------------------------------------
# F. SPEICHERN
# -----------------------------------------------------------------------------

# FIX: Bei angeglichenen Evidenzanforderungen (seg.harmonised) wird in eine
# EIGENE Datei geschrieben, damit beide Varianten nebeneinander bestehen und
# der Effekt der Angleichung berichtet werden kann.
OUT_TILT <- if (isTRUE(getOption("seg.harmonised", FALSE)))
  sub("\\.csv$", "_harmonised.csv", PATH$tilt_csv) else PATH$tilt_csv

write.csv(res, OUT_TILT, row.names = FALSE)
cat(sprintf("\n[F] Ergebnisse gespeichert: %s\n", OUT_TILT))
if (isTRUE(getOption("seg.harmonised", FALSE))) {
  cat(sprintf("    Variante: angeglichen (min_pts=%d, Z-Luecke <= %.2f m)\n",
              PARAMS$min_pts, getOption("seg.max_z_gap", 0.5)))
  if ("reason" %in% names(res)) {
    rs <- table(res$reason[!is.na(res$reason)])
    if (length(rs)) { cat("    Verworfen:\n"); print(rs) }
  }
}

runtime <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
cat(sprintf("\n[G] Phase 3 abgeschlossen in %.1f min\n", runtime))
cat(sprintf("    Weiter mit: phase4_microrelief.R\n"))

writeLines(capture.output(sessionInfo()),
           file.path(PATH$out_tilt, "phase3_sessionInfo.txt"))
