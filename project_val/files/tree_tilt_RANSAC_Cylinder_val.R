# BEGIN EXPLICIT PARAMETER GRID ENTRY v1
# Ordinary execution below is unchanged. CLI grid mode is separate.
# Edit ranges in ../_lauf/parameter_grid/grid_config.R.
if ("--parameter-grid" %in% commandArgs(trailingOnly = TRUE)) {
  source("../_lauf/parameter_grid/grid_engine.R")
  tg_cli("A", "calibration")
  quit(save = "no", status = 0L)
}
# END EXPLICIT PARAMETER GRID ENTRY v1

# =============================================================================
# TREE TILT TOOL + FIELD VALIDATION
# Global axis fit (RANSAC) + zonal tilt metrics + Feldvalidierung
# =============================================================================

# -----------------------------------------------------------------------------
# A. SETTINGS
# ------------------------------------------------------------------------------

source("files/config.R")

# Beide Segmentierungen fuer Vergleich (Abschnitt P)
# FIX (Flaechenhebel): die beiden Pfade waren fest auf data/seg_las/ im
# Originalbaum verdrahtet. Im Variantenlauf haette dieses Skript damit die
# segmentierten Wolken der ALTEN Flaeche gelesen, nicht die auf dem Quadrat
# erzeugten. PATH$seg_dir folgt dem Hebel (Dateinamen unveraendert).
SEG_LAS <- list(
  dalponte = file.path(PATH$seg_dir, "segmentierte_punktwolke_dalponte_nlas_GNSS.laz"),
  li2012   = file.path(PATH$seg_dir, "segmentierte_punktwolke_li2012_nlas_GNSS.laz")
)

# Aktive Segmentierung fuer den Hauptlauf (Abschnitte D–N)
INPUT_LAS <- SEG_LAS[["li2012"]]
SEG_NAME  <- names(which(SEG_LAS == INPUT_LAS))[1]

OUTPUT_CSV <- file.path(PATH$out_a2,
                        sprintf("tree_tilt_results_RANSAC_%s.csv", SEG_NAME))
DIR_VAL    <- file.path(PATH$out_a2, "field_validation")
dir.create(DIR_VAL, recursive = TRUE, showWarnings = FALSE)

TREEID_COL <- "treeID"

# "projected" | "wgs84" | "both"
COORD_MODE <- "both"

HEIGHT_ZONES <- list(
  zone_1m    = 1.0,
  zone_2m    = 2.0,
  zone_5m    = 5.0,
  zone_total = NA
)

PARAMS <- list(
  z_base_prob = 0.02,
  z_top_prob  = 0.98,
  band        = 0.20,
  stem_tol    = 0.20,
  min_pts     = 30,
  ransac_tol  = 0.03,
  ransac_iter = 500,
  remove_gnd  = TRUE
)

LOW_QUALITY_THRESHOLD <- 20L
FAIL_THRESHOLD        <- 10L

USE_PARALLEL <- TRUE
N_CORES      <- max(1L, parallel::detectCores() - 1L)
MASTER_SEED  <- 42L

# --- Feldvalidierung ---
# Modus: "manual"    = manuelle Zuordnung (empfohlen bei n<=10)
#         "nn"        = Nearest-Neighbour (automatisch, Duplikate moeglich)
#         "hungarian" = optimale bijektive Zuordnung (Kuhn 1955, clue::solve_LSAP)
MATCH_MODE <- "manual"

# MANUAL_MATCH wird NICHT mehr hier definiert.
# Im Abschnitt K0 (nach J3/J4-Plots + J0-Diagnose) wird die Zuordnung
# interaktiv per readline() abgefragt und das MANUAL_MATCH-Dataframe gebaut.
# Es steht dann den Abschnitten K, N und O zur Verfuegung.
#
# Vorteile:
# - Eine Quelle der Wahrheit (kein Drift zwischen Hardcode und Eingabe)
# - Karte + Diagnose laufen IMMER vor der Eingabe
# - Funktioniert mit jeder Segmentierung (Dalponte / Li2012) ohne Code-Aenderung
# - Leere Eingabe (Enter) → NA → field_id wird im Manual-Matching uebersprungen
MANUAL_MATCH <- NULL  # wird in K0 erzeugt

# NN-Matching: maximale Distanz
MAX_DIST_M <- 2.0


# -----------------------------------------------------------------------------
# B. PACKAGES
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(lidR)
  library(RANSAC)
  library(dplyr)
  library(tidyr)
  library(sf)
  library(readxl)
  library(ggplot2)
  
  library(clue)
  
  if (USE_PARALLEL) {
    library(future)
    library(future.apply)
  }
})


# -----------------------------------------------------------------------------
# C. HELPER FUNCTIONS
# -----------------------------------------------------------------------------

make_na_result <- function(n_total, height_zones, reason = "failed") {
  out <- data.frame(
    n_total = n_total,
    n_stem  = 0L,
    z_base  = NA_real_,
    z_top   = NA_real_,
    x0      = NA_real_,
    y0      = NA_real_,
    x1      = NA_real_,
    y1      = NA_real_,
    dx      = NA_real_,
    dy      = NA_real_,
    dz      = NA_real_,
    vx      = NA_real_,
    vy      = NA_real_,
    vz      = NA_real_,
    reason  = reason
  )
  
  for (zn in names(height_zones)) {
    out[[paste0("tilt_", zn)]]        <- NA_real_
    out[[paste0("azimuth_", zn)]]     <- NA_real_
    out[[paste0("n_pts_", zn)]]       <- NA_integer_
    out[[paste0("fit_quality_", zn)]] <- "fail"
  }
  
  out
}

fit_zone_ransac <- function(pts_zone, params,
                            fail_threshold = FAIL_THRESHOLD,
                            low_threshold = LOW_QUALITY_THRESHOLD) {
  
  n_pts <- nrow(pts_zone)
  
  if (n_pts < fail_threshold) {
    return(list(
      tilt = NA_real_,
      azimuth = NA_real_,
      n_pts = n_pts,
      quality = "fail"
    ))
  }
  
  n_min_zone <- max(6L, min(20L, n_pts %/% 3L))
  
  fit_x <- try(
    ransac_reg(
      X ~ Z,
      data = pts_zone,
      n_min = n_min_zone,
      n_iter = params$ransac_iter,
      tol = params$ransac_tol,
      verbose = FALSE
    ),
    silent = TRUE
  )
  
  fit_y <- try(
    ransac_reg(
      Y ~ Z,
      data = pts_zone,
      n_min = n_min_zone,
      n_iter = params$ransac_iter,
      tol = params$ransac_tol,
      verbose = FALSE
    ),
    silent = TRUE
  )
  
  if (inherits(fit_x, "try-error") || inherits(fit_y, "try-error")) {
    return(list(
      tilt = NA_real_,
      azimuth = NA_real_,
      n_pts = n_pts,
      quality = "fail"
    ))
  }
  
  bx <- coef(fit_x)[["Z"]]
  by <- coef(fit_y)[["Z"]]
  
  if (!all(is.finite(c(bx, by)))) {
    return(list(
      tilt = NA_real_,
      azimuth = NA_real_,
      n_pts = n_pts,
      quality = "fail"
    ))
  }
  
  tilt <- atan(sqrt(bx^2 + by^2)) * 180 / pi
  az   <- (atan2(bx, by) * 180 / pi) %% 360
  
  quality <- if (n_pts < low_threshold) "low" else "ok"
  
  list(
    tilt = tilt,
    azimuth = az,
    n_pts = n_pts,
    quality = quality
  )
}


# -----------------------------------------------------------------------------
# D. GLOBAL AXIS FIT PER TREE
# -----------------------------------------------------------------------------

fit_cylinders_one_tree <- function(tree_pts, params) {
  
  n_total <- nrow(tree_pts)
  
  fail <- function(reason) {
    list(
      ok = FALSE,
      reason = reason,
      n_total = n_total,
      n_stem = 0L,
      z_base = NA_real_,
      z_top  = NA_real_,
      x0 = NA_real_, y0 = NA_real_,
      x1 = NA_real_, y1 = NA_real_,
      dx = NA_real_, dy = NA_real_, dz = NA_real_,
      vx = NA_real_, vy = NA_real_, vz = NA_real_,
      pts_stem = NULL
    )
  }
  
  if (n_total < params$min_pts)
    return(fail("too_few_total_pts"))
  
  # Robust base and top height estimates
  z_base <- as.numeric(quantile(tree_pts$Z, params$z_base_prob, na.rm = TRUE))
  z_top  <- as.numeric(quantile(tree_pts$Z, params$z_top_prob,  na.rm = TRUE))
  
  if (!is.finite(z_base) || !is.finite(z_top) || z_top <= z_base)
    return(fail("invalid_z_range"))
  
  # Preliminary median-based axis used only for stem-proximal filtering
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
  
  dist_xy  <- sqrt((pts_q$X - x_pred0)^2 + (pts_q$Y - y_pred0)^2)
  pts_stem <- pts_q[dist_xy <= params$stem_tol, ]
  
  n_stem <- nrow(pts_stem)
  
  if (n_stem < params$min_pts)
    return(fail("insufficient_stem_pts"))
  
  # Global robust axis fit
  n_min_global <- max(6L, min(20L, n_stem %/% 3L))
  
  fit_x <- try(
    ransac_reg(
      X ~ Z,
      data = pts_stem,
      n_min = n_min_global,
      n_iter = params$ransac_iter,
      tol = params$ransac_tol,
      verbose = FALSE
    ),
    silent = TRUE
  )
  
  fit_y <- try(
    ransac_reg(
      Y ~ Z,
      data = pts_stem,
      n_min = n_min_global,
      n_iter = params$ransac_iter,
      tol = params$ransac_tol,
      verbose = FALSE
    ),
    silent = TRUE
  )
  
  if (inherits(fit_x, "try-error") || inherits(fit_y, "try-error"))
    return(fail("ransac_global_failed"))
  
  ax <- coef(fit_x)[["(Intercept)"]]
  bx <- coef(fit_x)[["Z"]]
  ay <- coef(fit_y)[["(Intercept)"]]
  by <- coef(fit_y)[["Z"]]
  
  if (!all(is.finite(c(ax, bx, ay, by))))
    return(fail("non_finite_coef"))
  
  x0 <- ax + bx * z_base
  y0 <- ay + by * z_base
  x1 <- ax + bx * z_top
  y1 <- ay + by * z_top
  
  dx <- x1 - x0
  dy <- y1 - y0
  dz <- z_top - z_base
  
  norm_v <- sqrt(dx^2 + dy^2 + dz^2)
  if (!is.finite(norm_v) || norm_v <= 0)
    return(fail("invalid_axis_vector"))
  
  vx <- dx / norm_v
  vy <- dy / norm_v
  vz <- dz / norm_v
  
  list(
    ok = TRUE,
    reason = NA_character_,
    n_total = n_total,
    n_stem = n_stem,
    z_base = z_base,
    z_top  = z_top,
    x0 = x0, y0 = y0,
    x1 = x1, y1 = y1,
    dx = dx, dy = dy, dz = dz,
    vx = vx, vy = vy, vz = vz,
    pts_stem = pts_stem
  )
}


# -----------------------------------------------------------------------------
# E. FULL TREE FIT: GLOBAL AXIS + ZONAL FITS
# -----------------------------------------------------------------------------

fit_one_tree <- function(tree_pts, height_zones, params) {
  
  global_fit <- fit_cylinders_one_tree(tree_pts, params)
  
  if (!isTRUE(global_fit$ok)) {
    return(make_na_result(
      n_total = global_fit$n_total,
      height_zones = height_zones,
      reason = global_fit$reason
    ))
  }
  
  pts_stem <- global_fit$pts_stem
  z_base   <- global_fit$z_base
  
  out <- data.frame(
    n_total = global_fit$n_total,
    n_stem  = global_fit$n_stem,
    z_base  = global_fit$z_base,
    z_top   = global_fit$z_top,
    x0      = global_fit$x0,
    y0      = global_fit$y0,
    x1      = global_fit$x1,
    y1      = global_fit$y1,
    dx      = global_fit$dx,
    dy      = global_fit$dy,
    dz      = global_fit$dz,
    vx      = global_fit$vx,
    vy      = global_fit$vy,
    vz      = global_fit$vz,
    reason  = NA_character_
  )
  
  for (zn in names(height_zones)) {
    upper <- height_zones[[zn]]
    
    pts_zone <- if (is.na(upper)) {
      pts_stem
    } else {
      pts_stem[pts_stem$Z <= z_base + upper, ]
    }
    
    zfit <- fit_zone_ransac(pts_zone, params)
    
    out[[paste0("tilt_", zn)]]        <- zfit$tilt
    out[[paste0("azimuth_", zn)]]     <- zfit$azimuth
    out[[paste0("n_pts_", zn)]]       <- zfit$n_pts
    out[[paste0("fit_quality_", zn)]] <- zfit$quality
  }
  
  out
}


# -----------------------------------------------------------------------------
# F. FIT ALL TREES
# -----------------------------------------------------------------------------

fit_all_trees <- function(las) {
  
  if (!(TREEID_COL %in% names(las@data)))
    stop("treeID column not found.")
  
  if (PARAMS$remove_gnd && "Classification" %in% names(las@data))
    las <- filter_poi(las, Classification != 2)
  
  las <- filter_poi(las, !is.na(.data[[TREEID_COL]]) & .data[[TREEID_COL]] > 0)
  
  ids <- sort(unique(las@data[[TREEID_COL]]))
  
  pts_per_tree <- split(
    as.data.frame(las@data[, c("X", "Y", "Z")]),
    las@data[[TREEID_COL]]
  )
  
  t0 <- Sys.time()
  
  if (USE_PARALLEL) {
    plan(multisession, workers = N_CORES)
    on.exit(plan(sequential), add = TRUE)
    
    res_list <- future_lapply(
      seq_along(ids),
      function(i) fit_one_tree(
        pts_per_tree[[as.character(ids[i])]],
        HEIGHT_ZONES,
        PARAMS
      ),
      future.seed = MASTER_SEED
    )
  } else {
    set.seed(MASTER_SEED)
    res_list <- lapply(
      seq_along(ids),
      function(i) fit_one_tree(
        pts_per_tree[[as.character(ids[i])]],
        HEIGHT_ZONES,
        PARAMS
      )
    )
  }
  
  for (i in seq_along(res_list)) {
    res_list[[i]]$treeID <- ids[i]
  }
  
  res <- bind_rows(res_list) |> relocate(treeID)
  
  dt <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  attr(res, "runtime_seconds") <- dt
  
  res
}


# -----------------------------------------------------------------------------
# G. ADD COORDINATES
# -----------------------------------------------------------------------------

add_coordinates <- function(res, las_crs, mode = COORD_MODE) {
  
  crs_ok <- TRUE
  
  if (is.null(las_crs)) {
    crs_ok <- FALSE
  } else {
    txt <- try(sf::st_as_text(las_crs), silent = TRUE)
    if (inherits(txt, "try-error")) crs_ok <- FALSE
  }
  
  if (mode %in% c("wgs84", "both") && !crs_ok) {
    warning("No valid CRS detected; output limited to projected coordinates.")
    mode <- "projected"
  }
  
  res$easting  <- res$x0
  res$northing <- res$y0
  
  if (mode %in% c("wgs84", "both")) {
    pts <- res |>
      filter(!is.na(x0), !is.na(y0)) |>
      st_as_sf(coords = c("x0", "y0"), crs = las_crs, remove = FALSE)
    
    pts2 <- st_transform(pts, 4326)
    cc   <- st_coordinates(pts2)
    
    wgs <- data.frame(
      treeID    = pts2$treeID,
      longitude = cc[, 1],
      latitude  = cc[, 2]
    )
    
    res <- left_join(res, wgs, by = "treeID")
  }
  
  if (mode == "projected") res <- select(res, -x0, -y0)
  if (mode == "wgs84")     res <- select(res, -x0, -y0, -easting, -northing)
  if (mode == "both")      res <- select(res, -x0, -y0)
  
  res
}


# -----------------------------------------------------------------------------
# H. QUALITY SUMMARY
# -----------------------------------------------------------------------------

print_quality_summary <- function(res, height_zones) {
  
  cat("\nQuality summary by zone:\n")
  
  for (zn in names(height_zones)) {
    qcol <- paste0("fit_quality_", zn)
    if (!qcol %in% names(res)) next
    
    qt <- table(
      factor(res[[qcol]], levels = c("ok", "low", "fail")),
      useNA = "ifany"
    )
    
    cat(sprintf(
      "  %-12s ok=%4d low=%4d fail=%4d\n",
      zn, qt["ok"], qt["low"], qt["fail"]
    ))
  }
}


# -----------------------------------------------------------------------------
# I. MAIN WORKFLOW
# -----------------------------------------------------------------------------

if (!file.exists(INPUT_LAS))
  stop("Input LAS file not found: ", INPUT_LAS)

las = readLAS(INPUT_LAS)

if (is.empty(las))
  stop("LAS object is empty.")


lidR::st_crs(las) <- 32608
las_crs <- sf::st_crs(las)     # statt crs(las)
print(las_crs)


# -----------------------------------------------------------------------------
# I0. PCA-AUSREISSERFILTER PRO treeID
#
# Entfernt Punkte, die senkrecht zur Stammachse (PC1) weiter als max_perp_dist
# entfernt liegen. Behebt Li2012-Fragmentierungsfehler (entfernte Cluster
# falsch zugewiesen).
# -----------------------------------------------------------------------------

PCA_MAX_PERP_DIST <- 1.0   # m — senkrechter Abstand zur PC1-Achse
PCA_MIN_PTS       <- 10L   # Mindestpunkte fuer PCA pro Baum

filter_tree_outliers_pca <- function(las_obj,
                                     max_perp_dist = PCA_MAX_PERP_DIST,
                                     min_pts = PCA_MIN_PTS) {
  d    <- las_obj@data
  keep <- rep(TRUE, nrow(d))
  tids <- unique(d$treeID[!is.na(d$treeID) & d$treeID > 0])
  n_removed_per_tree <- integer(length(tids))
  names(n_removed_per_tree) <- as.character(tids)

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

    out <- dist_perp > max_perp_dist
    keep[idx[out]] <- FALSE
    n_removed_per_tree[as.character(tid)] <- sum(out)
  }

  cat(sprintf("[PCA-Filter] max_perp_dist=%.2f m: %d → %d Punkte (%.1f%% entfernt)\n",
              max_perp_dist, nrow(d), sum(keep),
              100 * (1 - sum(keep) / nrow(d))))

  top_removed <- sort(n_removed_per_tree[n_removed_per_tree > 0], decreasing = TRUE)
  if (length(top_removed) > 0) {
    cat("  Top-Ausreisser pro treeID (n entfernt):\n")
    print(head(top_removed, 10))
  }

  las_obj@data <- las_obj@data[keep, ]
  las_obj
}

las_before_pca <- las
las <- filter_tree_outliers_pca(las)

# Vorher/Nachher-Vergleich in 3D: entfernte Punkte rot, behaltene grau
suppressPackageStartupMessages(library(rgl))
d_before <- las_before_pca@data
d_after  <- las@data
removed_key <- paste(d_before$X, d_before$Y, d_before$Z, d_before$treeID, sep = "_")
kept_key    <- paste(d_after$X,  d_after$Y,  d_after$Z,  d_after$treeID,  sep = "_")
is_removed  <- !(removed_key %in% kept_key)

x_ref_pca <- mean(d_before$X, na.rm = TRUE)
y_ref_pca <- mean(d_before$Y, na.rm = TRUE)
z_ref_pca <- min(d_before$Z, na.rm = TRUE)

open3d()
par3d(windowRect = c(50, 50, 1200, 900))
points3d(d_before$X[!is_removed] - x_ref_pca,
         d_before$Y[!is_removed] - y_ref_pca,
         d_before$Z[!is_removed] - z_ref_pca,
         col = "grey70", size = 2)
points3d(d_before$X[is_removed] - x_ref_pca,
         d_before$Y[is_removed] - y_ref_pca,
         d_before$Z[is_removed] - z_ref_pca,
         col = "red", size = 3)
axes3d(col = "grey30")
title3d(main = sprintf("PCA-Filter: %d entfernt (rot) | %d behalten (grau) | max_perp=%.2f m",
                      sum(is_removed), sum(!is_removed), PCA_MAX_PERP_DIST))
rglwidget()


res <- fit_all_trees(las)
res <- add_coordinates(res, las_crs)
print(res)

n_total_ok  <- sum(res$fit_quality_zone_total %in% c("ok", "low"), na.rm = TRUE)
n_total_top <- sum(res$fit_quality_zone_total == "ok", na.rm = TRUE)

cat("=== TREE TILT TOOL (Thesis Version) ===\n")
cat(sprintf("Points: %d\n", npoints(las)))
cat(sprintf("Trees:  %d\n", nrow(res)))
cat(sprintf("Runtime: %.1f s\n", attr(res, "runtime_seconds") %||% NA_real_))
cat(sprintf("zone_total valid (ok): %d / %d\n", n_total_top, nrow(res)))
cat(sprintf("zone_total valid (ok + low): %d / %d\n", n_total_ok, nrow(res)))

print_quality_summary(res, HEIGHT_ZONES)

write.csv(res, OUTPUT_CSV, row.names = FALSE)

sessioninfo_path <- sub("\\.csv$", "_sessionInfo.txt", OUTPUT_CSV)
writeLines(capture.output(sessionInfo()), sessioninfo_path)

cat(sprintf("\nOutput CSV: %s\n", OUTPUT_CSV))
cat(sprintf("SessionInfo: %s\n", sessioninfo_path))

print(res)


# =============================================================================
# DIAGNOSE-PLOT: RANSAC-Achse (schwarz) vs. PC1-Achse (cyan) pro Baum
# Identifiziert Problembaeume fuer Phase 2c (manuelle Korrektur).
# Rote Labels: Delta(RANSAC, PC1) > DIAG_DELTA_THRESHOLD → Korrekturkandidat.
# Konsolen-Output: sortierte Tabelle "diag_df" mit treeID, beiden Tilts, Delta.
# =============================================================================
suppressPackageStartupMessages(library(rgl))

DIAG_DELTA_THRESHOLD <- 5      # Grad: ab welchem Wert Markierung "needs_review"
DIAG_PCA_MIN_PTS     <- 10L

d_diag <- las@data
d_diag <- d_diag[!is.na(d_diag$treeID) & d_diag$treeID > 0, ]

x_ref_d <- mean(res$easting,  na.rm = TRUE)
y_ref_d <- mean(res$northing, na.rm = TRUE)
z_ref_d <- min(res$z_base,    na.rm = TRUE)

open3d()
par3d(windowRect = c(50, 50, 1200, 900))
points3d(d_diag$X - x_ref_d, d_diag$Y - y_ref_d, d_diag$Z - z_ref_d,
         col = "grey75", size = 1.5)

diag_table <- list()

for (i in seq_len(nrow(res))) {
  r <- res[i, ]
  if (any(is.na(c(r$easting, r$x1, r$z_base, r$z_top)))) next

  # --- RANSAC-Achse (schwarz) ---
  lines3d(
    c(r$easting,  r$x1)    - x_ref_d,
    c(r$northing, r$y1)    - y_ref_d,
    c(r$z_base,   r$z_top) - z_ref_d,
    col = "black", lwd = 2.5
  )

  # --- PC1-Achse (cyan) ---
  pts_tree <- d_diag[d_diag$treeID == r$treeID, c("X", "Y", "Z")]
  pca_tilt <- NA_real_

  if (nrow(pts_tree) >= DIAG_PCA_MIN_PTS) {
    pm  <- as.matrix(pts_tree)
    ctr <- colMeans(pm)
    pc  <- tryCatch(prcomp(sweep(pm, 2, ctr), center = FALSE),
                    error = function(e) NULL)
    if (!is.null(pc)) {
      v <- pc$rotation[, 1]
      if (v[3] < 0) v <- -v
      proj  <- as.numeric(sweep(pm, 2, ctr) %*% v)
      ep_lo <- ctr + min(proj) * v
      ep_hi <- ctr + max(proj) * v
      lines3d(
        c(ep_lo[1], ep_hi[1]) - x_ref_d,
        c(ep_lo[2], ep_hi[2]) - y_ref_d,
        c(ep_lo[3], ep_hi[3]) - z_ref_d,
        col = "cyan", lwd = 2.5
      )
      pca_tilt <- acos(min(1, abs(v[3]))) * 180 / pi
    }
  }

  # --- Label: treeID + Delta, rot wenn Korrekturkandidat ---
  delta <- if (is.finite(pca_tilt) && is.finite(r$tilt_zone_total))
             abs(r$tilt_zone_total - pca_tilt) else NA_real_
  lbl_col <- if (is.finite(delta) && delta > DIAG_DELTA_THRESHOLD) "red" else "black"
  lbl_txt <- sprintf("ID %d (D%.1f)",
                     r$treeID, ifelse(is.finite(delta), delta, 0))

  text3d(
    x = r$x1 - x_ref_d,
    y = r$y1 - y_ref_d,
    z = r$z_top - z_ref_d + 0.3,
    texts = lbl_txt, cex = 0.7, col = lbl_col
  )

  diag_table[[i]] <- data.frame(
    treeID       = r$treeID,
    tilt_RANSAC  = round(r$tilt_zone_total, 2),
    tilt_PCA     = round(pca_tilt, 2),
    delta_deg    = round(delta, 2),
    easting      = r$easting,
    northing     = r$northing,
    z_base       = r$z_base,
    needs_review = is.finite(delta) && delta > DIAG_DELTA_THRESHOLD
  )
}

axes3d(col = "grey30"); box3d(col = "grey30")
title3d(main = sprintf(
  "Diagnose: RANSAC (schwarz) vs. PC1 (cyan) | rot = Delta > %.1f deg",
  DIAG_DELTA_THRESHOLD))

# --- Konsolen-Output: sortierte Diagnose-Tabelle ---
diag_df <- do.call(rbind, diag_table)
diag_df <- diag_df[order(-diag_df$delta_deg, na.last = TRUE), ]

cat("\n=== Diagnose-Tabelle (sortiert nach Delta absteigend) ===\n")
print(diag_df, row.names = FALSE)

n_review <- sum(diag_df$needs_review, na.rm = TRUE)
cat(sprintf("\n[Diagnose] %d Baeume mit Delta > %.1f deg → Kandidaten fuer Phase 2c\n",
            n_review, DIAG_DELTA_THRESHOLD))

if (n_review > 0) {
  cat("\nSeed-Koordinaten fuer MANUAL_TREES (Phase 2c) — Top-Kandidaten:\n")
  print(diag_df[diag_df$needs_review,
                c("treeID", "easting", "northing", "z_base",
                  "tilt_RANSAC", "tilt_PCA", "delta_deg")],
        row.names = FALSE)
}

# Speichern als CSV fuer Phase 2c
diag_csv <- file.path(PATH$out_a2, "diagnose_ransac_vs_pca.csv")
write.csv(diag_df, diag_csv, row.names = FALSE)
cat(sprintf("\nDiagnose gespeichert: %s\n", diag_csv))


# =============================================================================
# FELDVALIDIERUNG (Abschnitt J–N)
# =============================================================================


# -----------------------------------------------------------------------------
# J0. DIAGNOSE: STAMMPUNKTE JE GNSS-POSITION (Hilfe fuer MANUAL_MATCH)
#
# Bei stark geneigten Baeumen weist Dalponte die Stammpunkte (nahe GNSS-Basis,
# niedrige Z) dem Nachbarbaum zu — NICHT dem manuellen Saatpunkt (treeID 900x).
# Diese Funktion zeigt welche treeID tatsaechlich die Stammpunkte enthaelt.
# Output: field_id -> treeID (mit Anzahl Stammpunkte) fuer MANUAL_MATCH-Eintrag.
#
# Ausfuehren: cat(find_stem_treeids(las, gnss)) nach Abschnitt J2.
# -----------------------------------------------------------------------------

find_stem_treeids <- function(las_obj, gnss_df,
                               radius_m = 1.5, max_z_m = 1.5) {
  lines <- character(nrow(gnss_df))
  for (i in seq_len(nrow(gnss_df))) {
    E <- gnss_df$E[i]; N <- gnss_df$N[i]
    d <- las_obj@data
    mask <- abs(d$X - E) < radius_m &
            abs(d$Y - N) < radius_m &
            d$Z < max_z_m &
            !is.na(d$treeID) & d$treeID > 0
    pts  <- d[mask, ]
    if (nrow(pts) == 0) {
      lines[i] <- sprintf("  field_id %d  ->  KEINE Stammpunkte (radius=%.1f m, Z<%.1f m)\n",
                          gnss_df$field_id[i], radius_m, max_z_m)
    } else {
      tab <- sort(table(pts$treeID), decreasing = TRUE)
      top3 <- head(tab, 3)
      detail <- paste(sprintf("treeID %s (n=%d)", names(top3), as.integer(top3)),
                      collapse = " | ")
      lines[i] <- sprintf("  field_id %d  ->  %s\n",
                          gnss_df$field_id[i], detail)
    }
  }
  paste0("\n[J0] Stammpunkte (0-", max_z_m, " m) je GNSS-Position:\n",
         paste(lines, collapse = ""),
         "  → Eintraegedominante treeID in MANUAL_MATCH verwenden.\n")
}


# -----------------------------------------------------------------------------
# J. FELDDATEN LADEN
# -----------------------------------------------------------------------------

# --- J1: Feldmessungen aus Excel ---
field_raw <- read_excel(
  PATH$field_xlsx,
  sheet     = 1,
  skip      = 13,
  col_names = FALSE
)

field <- field_raw |>
  select(field_id = 1, h_cm = 2, v_cm = 3, azimuth_field = 4) |>
  mutate(across(everything(), ~ suppressWarnings(as.numeric(.)))) |>
  filter(!is.na(field_id), !is.na(h_cm), !is.na(v_cm)) |>
  mutate(
    field_id     = as.integer(field_id),
    tilt_field   = atan(h_cm / v_cm) * 180 / pi
  ) |>
  filter(!is.na(tilt_field))

cat(sprintf("\n[J] %d Feldbaeume mit gueltiger Neigungsmessung\n", nrow(field)))
cat("v_cm Werte (sollten > 0 und < 200 cm sein):\n")
print(field$v_cm)


# --- J2: GNSS-Koordinaten ---
gnss_raw <- read.csv(PATH$gnss_csv)

gnss <- data.frame(
  field_id = seq_len(nrow(gnss_raw)),
  E        = gnss_raw$Name,      # Spaltenverschiebung: "Name" = Easting
  N        = gnss_raw$Easting,   # "Easting" = Northing
  elev     = gnss_raw$Northing   # "Northing" = Elevation
)

cat(sprintf("[J] %d GNSS-Positionen geladen\n", nrow(gnss)))

# Stammpunkte-Diagnose (hilft MANUAL_MATCH zu befuellen)
cat(find_stem_treeids(las, gnss))


# -----------------------------------------------------------------------------
# J3. 2D-UEBERSICHT: Stammpositionen + GNSS-Punkte
# -----------------------------------------------------------------------------

stems_j3 <- las@data[!is.na(las@data$treeID) & las@data$Z < 0.5, ]
stem_pos <- aggregate(cbind(X, Y) ~ treeID, data = stems_j3, FUN = median)

plot(stem_pos$X, stem_pos$Y, pch = 16, col = "forestgreen",
     xlab = "Easting", ylab = "Northing", asp = 1,
     main = "Stammpositionen (gruen) + GNSS (rot)")
text(stem_pos$X, stem_pos$Y, labels = stem_pos$treeID, pos = 3, cex = 0.8)
points(gnss$E, gnss$N, pch = 17, col = "red", cex = 1.5)
text(gnss$E, gnss$N, labels = paste0("F", gnss$field_id), pos = 1, col = "red")

for (i in seq_len(nrow(gnss))) {
  dists <- sqrt((stem_pos$X - gnss$E[i])^2 + (stem_pos$Y - gnss$N[i])^2)
  nearest <- which.min(dists)
  segments(gnss$E[i], gnss$N[i],
           stem_pos$X[nearest], stem_pos$Y[nearest],
           col = "grey50", lty = 2)
}


# -----------------------------------------------------------------------------
# J4. 3D-UEBERSICHT: Punktwolke mit treeID + GNSS field_id Labels
# -----------------------------------------------------------------------------

suppressPackageStartupMessages(library(rgl))

pts_3d <- las@data[, c("X", "Y", "Z", "treeID")]
pts_3d <- pts_3d[!is.na(pts_3d$treeID) & pts_3d$treeID > 0, ]

x_ref <- mean(gnss$E, na.rm = TRUE)
y_ref <- mean(gnss$N, na.rm = TRUE)
z_ref <- min(pts_3d$Z, na.rm = TRUE)

set.seed(42)
tree_ids_3d <- sort(unique(pts_3d$treeID))
hue_vals <- seq(0, 1 - 1 / length(tree_ids_3d), length.out = length(tree_ids_3d))
cols_3d  <- hsv(h = hue_vals, s = 0.75, v = 0.85)
names(cols_3d) <- as.character(tree_ids_3d)

open3d()
par3d(windowRect = c(50, 50, 1200, 900))

pt_cols <- cols_3d[as.character(pts_3d$treeID)]
pt_cols[is.na(pt_cols)] <- "grey70"
points3d(pts_3d$X - x_ref, pts_3d$Y - y_ref, pts_3d$Z - z_ref,
         col = pt_cols, size = 2)

# treeID Labels ueber Baumspitzen
for (tid in tree_ids_3d) {
  tp <- pts_3d[pts_3d$treeID == tid, ]
  x_med <- median(tp$X); y_med <- median(tp$Y); z_max <- max(tp$Z)
  text3d(x_med - x_ref, y_med - y_ref, z_max - z_ref + 0.3,
         texts = as.character(tid), cex = 0.7, col = "black")
}

# GNSS-Punkte + field_id Labels
points3d(gnss$E - x_ref, gnss$N - y_ref, rep(0, nrow(gnss)),
         col = "red", size = 12)
text3d(gnss$E - x_ref, gnss$N - y_ref, rep(-0.3, nrow(gnss)),
       texts = paste0("F", gnss$field_id), cex = 0.8, col = "red")

axes3d(col = "grey30")
title3d(main = sprintf("Segmentierung: %s | treeIDs + GNSS field_ids", SEG_NAME))
rglwidget()


# -----------------------------------------------------------------------------
# K0. INTERAKTIVER VERGLEICH: field_id ↔ treeID
#
# Zeigt die 2D-Karte, fragt per readline() die treeID pro field_id ab,
# gibt die Vergleichstabelle mit RMSE/Bias aus.
# -----------------------------------------------------------------------------

compare_match <- function(field_ids, tree_ids) {
  stopifnot(length(field_ids) == length(tree_ids))
  mapping <- data.frame(field_id = as.integer(field_ids),
                        treeID   = as.integer(tree_ids))
  rsel <- res |>
    select(treeID, easting, northing,
           starts_with("tilt_zone"), starts_with("azimuth_zone"))
  out <- mapping |>
    left_join(field, by = "field_id") |>
    left_join(rsel,  by = "treeID")  |>
    left_join(gnss,  by = "field_id") |>
    mutate(dist_m = sqrt((E - easting)^2 + (N - northing)^2)) |>
    select(field_id, treeID, dist_m, tilt_field,
           tilt_zone_1m, tilt_zone_2m, tilt_zone_5m, tilt_zone_total)
  cat("\n--- Manueller Vergleich ---\n")
  print(out, row.names = FALSE)
  d <- out$tilt_zone_1m - out$tilt_field; d <- d[is.finite(d)]
  if (length(d) >= 2)
    cat(sprintf("\nzone_1m:  RMSE=%.1f°  Bias=%.1f°  (n=%d)\n",
                sqrt(mean(d^2)), mean(d), length(d)))
  d5 <- out$tilt_zone_5m - out$tilt_field; d5 <- d5[is.finite(d5)]
  if (length(d5) >= 2)
    cat(sprintf("zone_5m:  RMSE=%.1f°  Bias=%.1f°  (n=%d)\n",
                sqrt(mean(d5^2)), mean(d5), length(d5)))
  invisible(out)
}

cat("\n[K0] Interaktiver Vergleich: treeID pro field_id eingeben (Karte oben beachten)\n")
cat("     Verfuegbare treeIDs: ", paste(sort(unique(res$treeID)), collapse = ", "), "\n")
cat("     Leer lassen (Enter) -> NA (kein Match fuer diesen field_id)\n")

k0_field_ids <- gnss$field_id
k0_tree_ids  <- integer(length(k0_field_ids))

for (i in seq_along(k0_field_ids)) {
  ans <- readline(sprintf("  field_id %d → treeID: ", k0_field_ids[i]))
  ans <- trimws(ans)
  k0_tree_ids[i] <- if (nchar(ans) == 0) NA_integer_
                    else suppressWarnings(as.integer(ans))
}

# MANUAL_MATCH aus K0-Eingaben erzeugen (ersetzt frueheres hardcoded MANUAL_MATCH)
MANUAL_MATCH <- data.frame(
  field_id = as.integer(k0_field_ids),
  treeID   = as.integer(k0_tree_ids)
)

cat("\n[K0] MANUAL_MATCH (aus interaktiver Eingabe):\n")
print(MANUAL_MATCH, row.names = FALSE)

if (sum(!is.na(MANUAL_MATCH$treeID)) >= 2) {
  compare_match(k0_field_ids[!is.na(k0_tree_ids)],
                k0_tree_ids[!is.na(k0_tree_ids)])
} else {
  cat("[K0] Zu wenige gueltige Eingaben fuer Vergleichsstatistik.\n")
}


# -----------------------------------------------------------------------------
# K. MATCHING: MANUELL ODER NEAREST-NEIGHBOUR
# -----------------------------------------------------------------------------

# Stammposition pro treeID aus RANSAC-Ergebnis (x0/y0 = Fusspunkt der Achse)
# Hinweis: easting/northing sind Kopien von x0/y0, aber x0/y0 werden in
# add_coordinates() entfernt → daher easting/northing verwenden
res_for_match <- res |> filter(!is.na(tilt_zone_1m))

if (MATCH_MODE == "manual" && !is.null(MANUAL_MATCH) &&
    sum(!is.na(MANUAL_MATCH$treeID)) >= 2) {

  # --- K1: Manuelles Matching ---
  # NA-Eintraege werden uebersprungen (field_id ohne zugewiesenen treeID)
  matched <- MANUAL_MATCH |>
    filter(!is.na(treeID)) |>
    left_join(field, by = "field_id") |>
    left_join(
      res_for_match |> select(treeID, easting, northing,
                              starts_with("tilt_zone"),
                              starts_with("azimuth_zone")),
      by = "treeID"
    ) |>
    filter(!is.na(tilt_field), !is.na(tilt_zone_1m))
  
  # GNSS-Distanz zur Kontrolle berechnen
  matched <- matched |>
    left_join(gnss, by = "field_id") |>
    mutate(dist_m = sqrt((E - easting)^2 + (N - northing)^2))
  
  cat(sprintf("\n[K] MANUELLES Matching: %d von %d Feldbaeumen zugeordnet\n",
              nrow(matched), nrow(field)))
  
} else if (MATCH_MODE == "hungarian") {
  
  # --- K3: Hungarian Matching (LSAP — Kuhn 1955 via clue::solve_LSAP) ---
  # Bijektive Zuordnung: jeder Feldbaum bekommt max. einen LiDAR-Baum,
  # kein LiDAR-Baum wird doppelt zugeordnet. Minimiert Gesamtdistanz.
  nr <- nrow(gnss)
  nc <- nrow(res_for_match)
  
  cost_raw <- sqrt(
    outer(gnss$E, res_for_match$easting, `-`)^2 +
      outer(gnss$N, res_for_match$northing, `-`)^2
  )
  
  # solve_LSAP braucht nr <= nc — ggf. Dummy-Spalten anhaengen
  cost_padded <- cost_raw
  if (nr > nc)
    cost_padded <- cbind(cost_raw, matrix(MAX_DIST_M * 100, nr, nr - nc))
  # Matches jenseits der Schwelle sperren
  cost_padded[cost_padded > MAX_DIST_M] <- MAX_DIST_M * 100
  
  asgn   <- as.integer(clue::solve_LSAP(cost_padded, maximum = FALSE))
  dist_m <- ifelse(asgn <= nc, cost_raw[cbind(seq_len(nr), asgn)], Inf)
  valid  <- dist_m <= MAX_DIST_M
  
  matched <- gnss[valid, ] |>
    mutate(
      best_idx = asgn[valid],
      dist_m   = dist_m[valid],
      treeID   = res_for_match$treeID[asgn[valid]]
    ) |>
    left_join(field, by = "field_id") |>
    left_join(
      res_for_match |> select(treeID, easting, northing,
                              starts_with("tilt_zone"),
                              starts_with("azimuth_zone")),
      by = "treeID"
    )
  
  cat(sprintf("\n[K] HUNGARIAN Matching: %d von %d Feldbaeumen zugeordnet (Schwelle: %.1f m)\n",
              nrow(matched), nrow(gnss), MAX_DIST_M))
  
} else {
  
  # --- K2: Nearest-Neighbour Fallback ---
  if (MATCH_MODE == "manual") {
    message("[K] MANUAL_MATCH enthaelt NA-treeIDs → Fallback auf Nearest-Neighbour.")
  }
  
  dist_matrix <- outer(gnss$E, res_for_match$easting, `-`)^2 +
    outer(gnss$N, res_for_match$northing, `-`)^2
  
  best_idx <- apply(dist_matrix, 1, which.min)
  dist_m   <- sqrt(dist_matrix[cbind(seq_len(nrow(gnss)), best_idx)])
  
  matched <- gnss |>
    mutate(
      best_idx = best_idx,
      dist_m   = dist_m,
      treeID   = res_for_match$treeID[best_idx]
    ) |>
    filter(dist_m <= MAX_DIST_M) |>
    left_join(field, by = "field_id") |>
    left_join(
      res_for_match |> select(treeID, easting, northing,
                              starts_with("tilt_zone"),
                              starts_with("azimuth_zone")),
      by = "treeID"
    )
  
  cat(sprintf("\n[K] NN-Matching: %d von %d Feldbaeumen gematcht (Schwelle: %.1f m)\n",
              nrow(matched), nrow(gnss), MAX_DIST_M))
  
  # Warnung bei Duplikaten
  dup_ids <- matched$treeID[duplicated(matched$treeID)]
  if (length(dup_ids) > 0) {
    warning(sprintf("[K] Doppelzuordnung: treeID(s) %s wurden mehrfach gematcht!",
                    paste(dup_ids, collapse = ", ")))
  }
}

# Matching-Tabelle ausgeben
cat("\n--- Matching-Ergebnis ---\n")
print(matched |>
        select(field_id, treeID, dist_m, tilt_field,
               tilt_zone_1m, tilt_zone_2m, tilt_zone_5m, tilt_zone_total) |>
        arrange(field_id))

write.csv(matched,
          file.path(DIR_VAL, sprintf("matched_%s.csv", MATCH_MODE)),
          row.names = FALSE)


# -----------------------------------------------------------------------------
# L. PARAMETERGITTER (RANSAC-Parameter optimieren)
# -----------------------------------------------------------------------------

if (nrow(matched) >= 3) {
  
  param_grid <- expand_grid(
    min_pts    = c(20, 30, 50),
    stem_tol   = c(0.10, 0.15, 0.20),
    ransac_tol = c(0.02, 0.03, 0.05)
  )
  
  cat(sprintf("\n[L] Parametergitter: %d Kombinationen\n", nrow(param_grid)))
  
  grid_results <- lapply(seq_len(nrow(param_grid)), function(i) {
    
    p <- PARAMS
    p$min_pts    <- param_grid$min_pts[i]
    p$stem_tol   <- param_grid$stem_tol[i]
    p$ransac_tol <- param_grid$ransac_tol[i]
    
    # RANSAC mit diesen Parametern neu berechnen
    set.seed(MASTER_SEED)
    res_i <- lapply(matched$treeID, function(tid) {
      tree_pts <- as.data.frame(las@data[las@data[[TREEID_COL]] == tid, c("X","Y","Z")])
      fit_one_tree(tree_pts, HEIGHT_ZONES, p)
    })
    res_i <- bind_rows(res_i)
    res_i$treeID <- matched$treeID
    
    # Pro Zone: RMSE, Bias, MAE gegen Feldmessung
    zones <- names(HEIGHT_ZONES)
    zone_stats <- lapply(zones, function(zn) {
      tilt_col <- paste0("tilt_", zn)
      if (!tilt_col %in% names(res_i)) return(NULL)
      
      comp <- data.frame(
        field  = matched$tilt_field,
        lidar  = res_i[[tilt_col]]
      ) |> filter(!is.na(field), !is.na(lidar))
      
      if (nrow(comp) < 2) return(NULL)
      
      diff_v <- comp$lidar - comp$field
      data.frame(
        zone     = zn,
        rmse     = sqrt(mean(diff_v^2)),
        bias     = mean(diff_v),
        mae      = mean(abs(diff_v)),
        n_valid  = nrow(comp)
      )
    }) |> bind_rows()
    
    cbind(param_grid[i, ], zone_stats)
  }) |> bind_rows()
  
  # Nach RMSE sortieren (zone_1m als primaere Referenz, da naechste an Feldmesshöhe)
  grid_results <- grid_results |> arrange(zone, rmse)
  
  cat("\n--- Parametergitter: Top 5 pro Zone ---\n")
  grid_results |>
    group_by(zone) |>
    slice_min(rmse, n = 5) |>
    print(n = 25)
  
  write.csv(grid_results,
            file.path(DIR_VAL, "parameter_grid_results.csv"),
            row.names = FALSE)
  
  # Heatmap pro Zone
  for (zn in names(HEIGHT_ZONES)) {
    gd <- grid_results |> filter(zone == zn, !is.na(rmse))
    if (nrow(gd) == 0) next
    
    p_heat <- ggplot(gd, aes(x = factor(stem_tol), y = factor(min_pts), fill = rmse)) +
      geom_tile(colour = "white", linewidth = 0.5) +
      geom_text(aes(label = round(rmse, 1)), size = 3) +
      facet_wrap(~ paste("ransac_tol =", ransac_tol)) +
      scale_fill_viridis_c(name = "RMSE (°)", option = "viridis", direction = -1) +
      labs(title = sprintf("Parametergitter — %s", zn),
           x = "stem_tol (m)", y = "min_pts") +
      theme_minimal()
    
    ggsave(file.path(DIR_VAL, sprintf("heatmap_%s.png", zn)),
           p_heat, width = 10, height = 5, dpi = 150)
  }
  
} else {
  message("[L] Zu wenige gematchte Baeume fuer Parametergitter (n < 3).")
}


# -----------------------------------------------------------------------------
# M. BLAND-ALTMAN + VALIDIERUNGSPLOTS
# -----------------------------------------------------------------------------

if (nrow(matched) >= 2) {
  
  for (zn in names(HEIGHT_ZONES)) {
    tilt_col <- paste0("tilt_", zn)
    if (!tilt_col %in% names(matched)) next
    
    ba <- matched |>
      filter(!is.na(tilt_field), !is.na(.data[[tilt_col]])) |>
      mutate(
        mean_val = (tilt_field + .data[[tilt_col]]) / 2,
        diff_val = .data[[tilt_col]] - tilt_field
      )
    
    if (nrow(ba) < 2) next
    
    bias_val <- mean(ba$diff_val)
    sd_val   <- sd(ba$diff_val)
    rmse_val <- sqrt(mean(ba$diff_val^2))
    
    p_ba <- ggplot(ba, aes(x = mean_val, y = diff_val)) +
      geom_point(size = 3, colour = "#185FA5") +
      geom_hline(yintercept = bias_val, linetype = "dashed", colour = "red") +
      geom_hline(yintercept = bias_val + 1.96 * sd_val, linetype = "dotted", colour = "grey50") +
      geom_hline(yintercept = bias_val - 1.96 * sd_val, linetype = "dotted", colour = "grey50") +
      geom_text(aes(label = field_id), nudge_y = 0.5, size = 3) +
      labs(
        title = sprintf("Bland-Altman: %s (n=%d)", zn, nrow(ba)),
        subtitle = sprintf("Bias=%.1f° | SD=%.1f° | RMSE=%.1f°", bias_val, sd_val, rmse_val),
        x = "Mittelwert Feld + LiDAR (°)",
        y = "Differenz LiDAR − Feld (°)"
      ) +
      theme_minimal()
    
    ggsave(file.path(DIR_VAL, sprintf("bland_altman_%s.png", zn)),
           p_ba, width = 8, height = 6, dpi = 150)
    
    cat(sprintf("[M] %s: Bias=%.1f° SD=%.1f° RMSE=%.1f° (n=%d)\n",
                zn, bias_val, sd_val, rmse_val, nrow(ba)))
  }
  
  # Scatterplot: Feld vs. LiDAR (zone_1m als Referenz)
  if ("tilt_zone_1m" %in% names(matched)) {
    scat <- matched |> filter(!is.na(tilt_field), !is.na(tilt_zone_1m))
    
    if (nrow(scat) >= 2) {
      lim <- c(0, max(c(scat$tilt_field, scat$tilt_zone_1m), na.rm = TRUE) * 1.1)
      
      p_scat <- ggplot(scat, aes(x = tilt_field, y = tilt_zone_1m)) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
        geom_point(size = 3, colour = "#185FA5") +
        geom_text(aes(label = field_id), nudge_x = 0.5, size = 3) +
        coord_equal(xlim = lim, ylim = lim) +
        labs(
          title = "Field vs. LiDAR tilt angle (zone_1m)",
          x = "Field measurement tilt (°)",
          y = "LiDAR RANSAC tilt (°)"
        ) +
        theme_minimal()
      
      ggsave(file.path(DIR_VAL, sprintf("scatter_field_vs_lidar.png")),
             p_scat, width = 7, height = 7, dpi = 150)
    }
  }
}


# -----------------------------------------------------------------------------
# N. ZUSAMMENFASSUNG
# -----------------------------------------------------------------------------

cat("\n=== FELDVALIDIERUNG ABGESCHLOSSEN ===\n")
cat(sprintf("  Matching-Modus:   %s\n", MATCH_MODE))
cat(sprintf("  Gematchte Baeume: %d von %d\n", nrow(matched), nrow(field)))
cat(sprintf("  Ergebnisse:       %s\n", DIR_VAL))

if (nrow(matched) >= 2 && "tilt_zone_1m" %in% names(matched)) {
  d <- matched$tilt_zone_1m - matched$tilt_field
  d <- d[!is.na(d)]
  if (length(d) >= 2) {
    cat(sprintf("  zone_1m RMSE:     %.1f°\n", sqrt(mean(d^2))))
    cat(sprintf("  zone_1m Bias:     %.1f°\n", mean(d)))
  }
}

cat("Weiter mit: phase4b (Bootstrap CI) oder phase4d (Mikrorelief)\n")


# -----------------------------------------------------------------------------
# O. VERGLEICH: MANUELL vs. NN vs. HUNGARIAN
# Laeuft unabhaengig von MATCH_MODE und vergleicht alle drei Methoden.
# Voraussetzung: gnss, field, res_for_match, MANUAL_MATCH, HEIGHT_ZONES
#                MAX_DIST_M sind im Workspace vorhanden (aus Abschnitt J/K).
# -----------------------------------------------------------------------------

# Matching-Hilfsfunktion (gibt matched-df zurueck oder NULL)
do_match_mode <- function(mode) {
  
  rsel <- res_for_match |>
    select(treeID, easting, northing,
           starts_with("tilt_zone"),
           starts_with("azimuth_zone"))
  
  if (mode == "manual") {
    if (is.null(MANUAL_MATCH) || sum(!is.na(MANUAL_MATCH$treeID)) < 2) return(NULL)
    MANUAL_MATCH |>
      filter(!is.na(treeID)) |>
      left_join(field, by = "field_id") |>
      left_join(rsel,  by = "treeID")   |>
      filter(!is.na(tilt_field), !is.na(tilt_zone_1m)) |>
      left_join(gnss,  by = "field_id") |>
      mutate(dist_m = sqrt((E - easting)^2 + (N - northing)^2))
  } else {
    nr <- nrow(gnss)
    nc <- nrow(res_for_match)
    cost_raw <- sqrt(
      outer(gnss$E, res_for_match$easting, `-`)^2 +
        outer(gnss$N, res_for_match$northing, `-`)^2
    )
    
    if (mode == "nn") {
      best_idx <- apply(cost_raw, 1, which.min)
      dists    <- cost_raw[cbind(seq_len(nr), best_idx)]
      gnss |>
        mutate(best_idx = best_idx, dist_m = dists,
               treeID = res_for_match$treeID[best_idx]) |>
        filter(dist_m <= MAX_DIST_M) |>
        left_join(field, by = "field_id") |>
        left_join(rsel,  by = "treeID")
      
    } else if (mode == "hungarian") {
      cost_padded <- cost_raw
      if (nr > nc)
        cost_padded <- cbind(cost_raw, matrix(MAX_DIST_M * 100, nr, nr - nc))
      cost_padded[cost_padded > MAX_DIST_M] <- MAX_DIST_M * 100
      
      asgn  <- as.integer(clue::solve_LSAP(cost_padded, maximum = FALSE))
      dists <- ifelse(asgn <= nc, cost_raw[cbind(seq_len(nr), asgn)], Inf)
      valid <- dists <= MAX_DIST_M
      
      gnss[valid, ] |>
        mutate(best_idx = asgn[valid], dist_m = dists[valid],
               treeID = res_for_match$treeID[asgn[valid]]) |>
        left_join(field, by = "field_id") |>
        left_join(rsel,  by = "treeID")
    } else NULL
  }
}

# Zonen-Metriken fuer einen matched-df berechnen
zone_metrics_df <- function(m, mode) {
  if (is.null(m) || nrow(m) < 2) return(NULL)
  bind_rows(lapply(names(HEIGHT_ZONES), function(zn) {
    col <- paste0("tilt_", zn)
    if (!col %in% names(m)) return(NULL)
    d <- m[[col]] - m$tilt_field
    d <- d[!is.na(d)]
    if (length(d) < 2) return(NULL)
    data.frame(method = mode, zone = zn, n = length(d),
               rmse   = round(sqrt(mean(d^2)), 2),
               bias   = round(mean(d),         2),
               mae    = round(mean(abs(d)),     2))
  }))
}

# Alle drei Methoden ausfuehren
methods_all  <- c("manual", "nn", "hungarian")
match_all    <- setNames(lapply(methods_all, do_match_mode), methods_all)
comparison_o <- bind_rows(mapply(zone_metrics_df, match_all, methods_all,
                                 SIMPLIFY = FALSE))

cat("\n=== O: MATCHING-VERGLEICH (Manuell / NN / Hungarian) ===\n")
print(comparison_o |> arrange(zone, rmse), row.names = FALSE)

write.csv(comparison_o,
          file.path(DIR_VAL, "matching_method_comparison.csv"),
          row.names = FALSE)

# Zuordnungstabellen (field_id → treeID, Distanz, Winkel)
cat("\n--- Zuordnungen pro Methode ---\n")
for (mode in methods_all) {
  m <- match_all[[mode]]
  if (is.null(m) || nrow(m) == 0) {
    cat(sprintf("[%s] keine gueltigen Matches\n\n", toupper(mode))); next
  }
  cat(sprintf("\n[%s]  n=%d\n", toupper(mode), nrow(m)))
  show_cols <- intersect(c("field_id", "treeID", "dist_m",
                           "tilt_field", "tilt_zone_1m", "tilt_zone_2m"),
                         names(m))
  print(m |> select(all_of(show_cols)) |> arrange(field_id), row.names = FALSE)
}

# Balkendiagramm: RMSE pro Zone pro Methode
if (nrow(comparison_o) > 0) {
  p_comp <- ggplot(comparison_o |> filter(!is.na(rmse)),
                   aes(x = zone, y = rmse, fill = method)) +
    geom_col(position = position_dodge(0.78), width = 0.72, colour = "white") +
    geom_text(aes(label = sprintf("%.1f", rmse)),
              position = position_dodge(0.78), vjust = -0.4, size = 3) +
    scale_fill_manual(
      values = c(manual    = "#185FA5",
                 nn        = "#D85A30",
                 hungarian = "#1D9E75"),
      labels = c(manual    = "Manual",
                 nn        = "Nearest neighbour",
                 hungarian = "Hungarian (LSAP)")
    ) +
    labs(x = "Height zone", y = "RMSE (deg)", fill = "Matching method",
         title = "Matching comparison: RMSE of the tilt angle",
         subtitle = sprintf("Field validation | threshold = %.1f m | n_field = %d",
                            MAX_DIST_M, nrow(field))) +
    theme_minimal(base_size = 11)
  
  print(p_comp)
  ggsave(file.path(DIR_VAL, "matching_comparison.png"),
         p_comp, width = 9, height = 5, dpi = 150)
}


# =============================================================================
# P. VERGLEICH: DALPONTE vs. LI2012 (Segmentierungsalgorithmen)
#
# Laedt beide segmentierten LAS, fittet RANSAC separat, matched per Hungarian,
# vergleicht RMSE/Bias/MAE pro Hohenzone.
# Voraussetzung: gnss, field aus Abschnitt J vorhanden.
# =============================================================================

cat("\n\n=== P: SEGMENTIERUNGSVERGLEICH (Dalponte vs. Li2012) ===\n")

seg_results <- list()

for (seg_name in names(SEG_LAS)) {
  seg_path <- SEG_LAS[[seg_name]]

  if (!file.exists(seg_path)) {
    cat(sprintf("[P] %s nicht gefunden: %s → uebersprungen\n", seg_name, seg_path))
    next
  }

  # RANSAC-Ergebnis laden (falls bereits berechnet) oder neu berechnen
  seg_csv <- file.path(PATH$out_a2,
                       sprintf("tree_tilt_results_RANSAC_%s.csv", seg_name))

  # Fallback: alte CSV im Projektroot (vor Umbenennung)
  if (!file.exists(seg_csv)) {
    old_csv <- "tree_tilt_results_RANSAC_axis_val.csv"
    if (file.exists(old_csv) && seg_name == "dalponte") {
      seg_csv <- old_csv
      cat(sprintf("[P] %s: verwende alte CSV: %s\n", toupper(seg_name), old_csv))
    }
  }

  if (file.exists(seg_csv) && seg_name != SEG_NAME) {
    cat(sprintf("[P] %s: lade vorhandene Ergebnisse aus %s\n",
                toupper(seg_name), basename(seg_csv)))
    res_seg <- read.csv(seg_csv)
  } else if (seg_name == SEG_NAME) {
    cat(sprintf("[P] %s: verwende Ergebnisse aus Hauptlauf (%d Baeume)\n",
                toupper(seg_name), nrow(res)))
    res_seg <- res
  } else {
    cat(sprintf("[P] %s: berechne RANSAC (%s) ...\n", toupper(seg_name), basename(seg_path)))
    las_seg_p <- readLAS(seg_path)
    if (is.empty(las_seg_p)) {
      cat(sprintf("[P] %s: LAS leer → uebersprungen\n", seg_name))
      next
    }
    lidR::st_crs(las_seg_p) <- 32608
    res_seg <- fit_all_trees(las_seg_p)
    res_seg <- add_coordinates(res_seg, sf::st_crs(las_seg_p))
    write.csv(res_seg, seg_csv, row.names = FALSE)
    cat(sprintf("[P] %s: %d Baeume → %s\n", toupper(seg_name), nrow(res_seg),
                basename(seg_csv)))
  }

  # Hungarian Matching
  res_match <- res_seg |> filter(!is.na(tilt_zone_1m))

  if (nrow(res_match) == 0 || nrow(gnss) == 0) {
    cat(sprintf("[P] %s: keine matchbaren Baeume\n", seg_name))
    next
  }

  nr <- nrow(gnss); nc <- nrow(res_match)
  cost_raw <- sqrt(
    outer(gnss$E, res_match$easting, `-`)^2 +
    outer(gnss$N, res_match$northing, `-`)^2
  )
  cost_padded <- cost_raw
  if (nr > nc)
    cost_padded <- cbind(cost_raw, matrix(MAX_DIST_M * 100, nr, nr - nc))
  if (nc > nr)
    cost_padded <- rbind(cost_raw, matrix(MAX_DIST_M * 100, nc - nr, nc))
  cost_padded[cost_padded > MAX_DIST_M] <- MAX_DIST_M * 100

  asgn   <- as.integer(clue::solve_LSAP(cost_padded, maximum = FALSE))
  dist_m <- ifelse(seq_len(nrow(cost_padded)) <= nr & asgn <= nc,
                   cost_raw[cbind(seq_len(min(nr, nrow(cost_padded))),
                                  pmin(asgn[seq_len(min(nr, nrow(cost_padded)))], nc))],
                   Inf)
  valid  <- seq_len(nr)
  valid  <- valid[dist_m[valid] <= MAX_DIST_M]

  if (length(valid) == 0) {
    cat(sprintf("[P] %s: keine Matches innerhalb %.1f m\n", seg_name, MAX_DIST_M))
    next
  }

  matched_p <- gnss[valid, ] |>
    mutate(best_idx = asgn[valid],
           dist_m   = dist_m[valid],
           treeID   = res_match$treeID[asgn[valid]]) |>
    left_join(field, by = "field_id") |>
    left_join(res_match |> select(treeID, easting, northing,
                                  starts_with("tilt_zone"),
                                  starts_with("azimuth_zone")),
              by = "treeID") |>
    filter(!is.na(tilt_field), !is.na(tilt_zone_1m))

  cat(sprintf("[P] %s: %d Matches (Hungarian, max_dist=%.1f m)\n",
              toupper(seg_name), nrow(matched_p), MAX_DIST_M))
  print(matched_p |>
          select(field_id, treeID, dist_m, tilt_field,
                 tilt_zone_1m, tilt_zone_2m, tilt_zone_5m, tilt_zone_total) |>
          arrange(field_id), row.names = FALSE)

  seg_results[[seg_name]] <- matched_p
}

# --- Vergleichstabelle ---
if (length(seg_results) >= 2) {

  seg_metrics <- bind_rows(lapply(names(seg_results), function(sn) {
    m <- seg_results[[sn]]
    if (is.null(m) || nrow(m) < 2) return(NULL)
    bind_rows(lapply(names(HEIGHT_ZONES), function(zn) {
      col <- paste0("tilt_", zn)
      if (!col %in% names(m)) return(NULL)
      d <- m[[col]] - m$tilt_field
      d <- d[is.finite(d)]
      if (length(d) < 2) return(NULL)
      data.frame(segmentation = sn, zone = zn, n = length(d),
                 rmse = round(sqrt(mean(d^2)), 2),
                 bias = round(mean(d), 2),
                 mae  = round(mean(abs(d)), 2))
    }))
  }))

  cat("\n--- Segmentierungsvergleich: RMSE / Bias / MAE pro Zone ---\n")
  print(seg_metrics |> arrange(zone, rmse), row.names = FALSE)

  write.csv(seg_metrics,
            file.path(DIR_VAL, "segmentation_comparison.csv"),
            row.names = FALSE)

  # Balkendiagramm
  p_seg <- ggplot(seg_metrics |> filter(!is.na(rmse)),
                  aes(x = zone, y = rmse, fill = segmentation)) +
    geom_col(position = position_dodge(0.78), width = 0.72, colour = "white") +
    geom_text(aes(label = sprintf("%.1f", rmse)),
              position = position_dodge(0.78), vjust = -0.3, size = 3) +
    scale_fill_brewer(palette = "Set2") +
    labs(title = "Segmentation comparison: Dalponte vs. Li2012",
         subtitle = sprintf("Hungarian matching | max_dist = %.1f m | n_field = %d",
                            MAX_DIST_M, nrow(field)),
         y = "RMSE (deg)", x = "Height zone", fill = "Segmentation") +
    theme_minimal(base_size = 11)

  print(p_seg)
  ggsave(file.path(DIR_VAL, "segmentation_comparison.png"),
         p_seg, width = 9, height = 5, dpi = 150)

  cat(sprintf("\n[P] Vergleich gespeichert: %s\n",
              file.path(DIR_VAL, "segmentation_comparison.csv")))

} else {
  cat("[P] Weniger als 2 Segmentierungen verfuegbar → kein Vergleich moeglich.\n")
  cat("    Beide LAS-Dateien muessen existieren:\n")
  for (sn in names(SEG_LAS))
    cat(sprintf("    %s: %s [%s]\n", sn, SEG_LAS[[sn]],
                ifelse(file.exists(SEG_LAS[[sn]]), "OK", "FEHLT")))
}


# =============================================================================
# Q. SENSITIVITAETSANALYSE: PCA_MAX_PERP_DIST + MIN_Z_SEG
#
# Wiederholt fit_all_trees() fuer mehrere Filter-Parameterwerte und vergleicht
# die RMSE/Bias gegen Feldmessungen (Hungarian Matching).
#
# WARNUNG: pro Kombination ~10–20 min, gesamt ~1–3 h.
# Auf TRUE setzen wenn explizit gewuenscht (z.B. fuer Methodik-Kapitel).
# =============================================================================

if (!exists("RUN_SENSITIVITY")) RUN_SENSITIVITY <- TRUE   # ← auf TRUE setzen fuer Sensitivitaetsanalyse

if (RUN_SENSITIVITY) {

  PCA_TEST_VALUES   <- c(0.5, 0.75, 1.0, 1.5, 2.0)   # m — senkrecht zur PC1
  MIN_Z_TEST_VALUES <- c(0.0, 0.2, 0.3, 0.5, 1.0)    # m — Hoehenfilter

  cat(sprintf("\n\n=== Q. SENSITIVITAETSANALYSE (%d Kombinationen) ===\n",
              length(PCA_TEST_VALUES) + length(MIN_Z_TEST_VALUES)))
  cat("Geschaetzte Laufzeit: ~10–20 min pro Kombination\n")

  # Helper: ein Durchlauf mit gegebenem (pca_d, min_z)
  run_one_combo <- function(las_in, pca_d, min_z, label) {
    cat(sprintf("\n[Q] %s ... ", label))
    t0 <- Sys.time()

    # 1. Z-Filter
    las_t <- if (min_z > 0) filter_poi(las_in, Z > min_z) else las_in
    # 2. PCA-Filter
    las_t <- filter_tree_outliers_pca(las_t, max_perp_dist = pca_d)
    # 3. RANSAC
    r <- fit_all_trees(las_t)
    r <- add_coordinates(r, las_crs)
    rsel <- r |> filter(!is.na(tilt_zone_1m))
    if (nrow(rsel) == 0) return(NULL)

    # 4. Hungarian Matching
    nr <- nrow(gnss); nc <- nrow(rsel)
    cost_raw <- sqrt(outer(gnss$E, rsel$easting,  `-`)^2 +
                     outer(gnss$N, rsel$northing, `-`)^2)
    cost_p <- cost_raw
    if (nr > nc) cost_p <- cbind(cost_raw, matrix(MAX_DIST_M * 100, nr, nr - nc))
    if (nc > nr) cost_p <- rbind(cost_raw, matrix(MAX_DIST_M * 100, nc - nr, nc))
    cost_p[cost_p > MAX_DIST_M] <- MAX_DIST_M * 100

    asgn <- as.integer(clue::solve_LSAP(cost_p, maximum = FALSE))
    dist_m <- ifelse(seq_len(nrow(cost_p)) <= nr & asgn <= nc,
                     cost_raw[cbind(seq_len(min(nr, nrow(cost_p))),
                                    pmin(asgn[seq_len(min(nr, nrow(cost_p)))], nc))],
                     Inf)
    valid <- seq_len(nr); valid <- valid[dist_m[valid] <= MAX_DIST_M]
    if (length(valid) == 0) return(NULL)

    matched_t <- gnss[valid, ] |>
      mutate(treeID = rsel$treeID[asgn[valid]]) |>
      left_join(field, by = "field_id") |>
      left_join(rsel |> select(treeID, starts_with("tilt_zone")), by = "treeID") |>
      filter(!is.na(tilt_field), !is.na(tilt_zone_1m))

    # 5. Zonenmetriken
    metrics <- bind_rows(lapply(names(HEIGHT_ZONES), function(zn) {
      col <- paste0("tilt_", zn)
      d <- matched_t[[col]] - matched_t$tilt_field
      d <- d[is.finite(d)]
      if (length(d) < 2) return(NULL)
      data.frame(zone = zn, n = length(d),
                 rmse = round(sqrt(mean(d^2)), 2),
                 bias = round(mean(d), 2),
                 mae  = round(mean(abs(d)), 2))
    }))

    cat(sprintf("Done (%.1f min, n_match=%d)",
                as.numeric(Sys.time() - t0, units = "mins"),
                nrow(matched_t)))
    metrics
  }

  # --- PCA-Sensitivitaet (min_z fix bei 0) ---
  cat("\n--- PCA_MAX_PERP_DIST Sweep (MIN_Z=0) ---\n")
  pca_results <- bind_rows(lapply(PCA_TEST_VALUES, function(p) {
    m <- run_one_combo(las_before_pca, pca_d = p, min_z = 0,
                       label = sprintf("PCA=%.2f", p))
    if (is.null(m)) return(NULL)
    m$param <- "PCA_MAX_PERP_DIST"
    m$value <- p
    m
  }))

  # --- MIN_Z-Sensitivitaet (pca fix bei aktuellem Default 1.0) ---
  cat("\n\n--- MIN_Z_SEG Sweep (PCA=1.0) ---\n")
  minz_results <- bind_rows(lapply(MIN_Z_TEST_VALUES, function(z) {
    m <- run_one_combo(las_before_pca, pca_d = PCA_MAX_PERP_DIST, min_z = z,
                       label = sprintf("MIN_Z=%.2f", z))
    if (is.null(m)) return(NULL)
    m$param <- "MIN_Z_SEG"
    m$value <- z
    m
  }))

  sensitivity_all <- bind_rows(pca_results, minz_results)

  cat("\n\n=== Q. SENSITIVITAETSERGEBNIS ===\n")
  print(sensitivity_all |> arrange(param, value, zone), row.names = FALSE)

  write.csv(sensitivity_all,
            file.path(DIR_VAL, "sensitivity_analysis.csv"),
            row.names = FALSE)

  # Plot: RMSE vs. Parameterwert pro Zone, facettiert nach Parameter
  if (nrow(sensitivity_all) > 0) {
    p_sens <- ggplot(sensitivity_all,
                     aes(x = value, y = rmse, colour = zone, group = zone)) +
      geom_line(size = 0.8) +
      geom_point(size = 2.5) +
      facet_wrap(~ param, scales = "free_x") +
      scale_colour_brewer(palette = "Set1") +
      labs(title = "Sensitivity analysis: RMSE vs. filter parameters",
           subtitle = sprintf("Hungarian matching | n_field=%d | segmentation=%s",
                              nrow(field), SEG_NAME),
           x = "Parameter value (m)",
           y = "RMSE (deg)",
           colour = "Zone") +
      theme_minimal(base_size = 11)

    print(p_sens)
    ggsave(file.path(DIR_VAL, "sensitivity_analysis.png"),
           p_sens, width = 10, height = 5, dpi = 150)

    cat(sprintf("\n[Q] Sensitivitaetsanalyse gespeichert:\n  %s\n  %s\n",
                file.path(DIR_VAL, "sensitivity_analysis.csv"),
                file.path(DIR_VAL, "sensitivity_analysis.png")))
  }

} else {
  cat("\n[Q] Sensitivitaetsanalyse uebersprungen (RUN_SENSITIVITY=FALSE).\n")
  cat("    Auf TRUE setzen fuer Methodik-Kapitel der Masterarbeit.\n")
}


