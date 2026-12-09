# This script investigates how robust RANSAC stem detection is to decreasing point density.
# It thins the normalized point cloud in 10% steps (multiple seeds per level) using three strategies:
# random, homogenize, and random_per_voxel.
# For each variant, the same tiled stem-only detection as in Phase 2d is run after ground filtering.
# The results are compared against a 100% reference using Hungarian matching and evaluated with Recall,
# Precision, F1, RMSE, Bias, and MAE. In addition, an OAT sensitivity analysis is computed for key parameters.
#
# Important:
# - The sensitivity analysis describes robustness; it is not used for tuning per density.
# - The fixed, field-validated parameters remain authoritative.
#
# Main question:
# Which parameters keep detection and angle quality as constant as possible at lower point densities?

library(lidR)
library(dplyr)
library(sf)
library(clue)
library(rgl)
library(ggplot2)
library(scales)

source("files/config.R")

# -----------------------------------------------------------------------------
# LEVER: which area does the density experiment run on?
# -----------------------------------------------------------------------------
#   P5_FOLLOW_AOI <- TRUE  (default)
#     follows the area lever from config.R -- with SQUARE_AOI <- TRUE that is
#     the square AOI cloud, otherwise the original data/nlas/nlas.laz.
#     Results go to the matching tree, e.g. outputs/quadrat30/phase5/.
#
#   P5_FOLLOW_AOI <- FALSE
#     always the ORIGINAL small calibration area (data/nlas/nlas.laz,
#     9.5 x 29.7 m, 46,208 points), results always to outputs/phase5/ --
#     even when SQUARE_AOI is TRUE.
#
# Input and output are derived from the SAME switch on purpose: reading the
# small cloud while writing into the square tree (or vice versa) would produce
# results whose folder name contradicts the area they describe.
# -----------------------------------------------------------------------------
if (!exists("P5_FOLLOW_AOI")) P5_FOLLOW_AOI <- TRUE

if (isTRUE(P5_FOLLOW_AOI)) {
  INPUT_NLAS <- PATH$nlas_cached
  P5_ROOT    <- PATH$out_phase5
} else {
  INPUT_NLAS <- np(BASE_DIR, "outputs/A1_vorverarbeitung/data/nlas/nlas.laz")
  P5_ROOT    <- np(BASE_DIR, "outputs/A3_subsampling_6.6/phase5")
}
# Neuer Lauf in einen eigenen Ordner, ohne die bisherigen Ergebnisse unter
# outputs/phase5 zu ueberschreiben.
if (exists("P5_OUT_ROOT")) P5_ROOT <- np(BASE_DIR, P5_OUT_ROOT)

SUB_DIR <- np(P5_ROOT, "subsampling_variantA")
dir.create(SUB_DIR, recursive = TRUE, showWarnings = FALSE)

cat(sprintf("  [AOI] P5_FOLLOW_AOI = %s\n        input : %s\n        output: %s\n",
            P5_FOLLOW_AOI, INPUT_NLAS, P5_ROOT))

nlas <- readLAS(INPUT_NLAS)
if (is.null(nlas) || lidR::npoints(nlas) == 0L) {
  stop("Input file could not be read or is empty: ", INPUT_NLAS)
}

RNGkind(sample.kind = "Rejection")
FRACTIONS <- seq(0.1, 1.0, by = 0.1)
N_SEED    <- 5L
METHODS   <- c("random", "homogenize", "random_per_voxel")

# -----------------------------------------------------------------------------
# Helper functions
# -----------------------------------------------------------------------------

# Konvexe Huelle der ganzen Wolke. Mit dieser Flaeche rechnet lidR::random()
# intern die Dichte in eine Punktzahl um (n = density * area(las)); eine
# Vorgabe auf Box-Basis verfehlte die Stufen deshalb (nominal 50 % -> real
# 34,2 %). Auf der Kalibrierflaeche zaehlt die Huelle aber die Luecken zwischen
# den vier Ausschnitten mit - Bezugsflaeche der Zieldichte ist daher
# AREA_SECTIONS (unten).
calc_bbox_area <- function(las) {
  a <- suppressWarnings(try(as.numeric(sf::st_area(las)), silent = TRUE))
  if (inherits(a, "try-error") || !is.finite(a) || a <= 0) {
    x <- las@data$X; y <- las@data$Y
    a <- (max(x, na.rm = TRUE) - min(x, na.rm = TRUE)) *
         (max(y, na.rm = TRUE) - min(y, na.rm = TRUE))
    warning("st_area nicht verfuegbar -> Rueckfall auf die Bounding-Box.")
  }
  as.numeric(a)
}

# Beflogene Flaeche = Summe der konvexen Huellen der zusammenhaengenden
# Ausschnitte (belegte 0,5-m-Zellen, 8er-Nachbarschaft). Bezugsflaeche der
# Zieldichte fuer alle drei Strategien. Mit der Huelle um alles (192,9 statt
# 74,2 m2) behielt homogenize() bei nominal 90 % nur 42 % der Punkte, weil es
# jede 1-m-Zelle auf die zu niedrige Zieldichte kappt.
area_sections <- function(las) {
  r   <- terra::rast(terra::ext(min(las$X) - 1, max(las$X) + 1, min(las$Y) - 1, max(las$Y) + 1),
                     res = 0.5)
  occ <- terra::rasterize(terra::vect(cbind(las$X, las$Y)), r, fun = "length")
  id  <- terra::extract(terra::patches(occ, directions = 8), cbind(las$X, las$Y))[, 1]
  vapply(split(seq_along(id), id), function(i)
    as.numeric(sf::st_area(sf::st_convex_hull(sf::st_union(sf::st_as_sf(
      data.frame(x = las$X[i], y = las$Y[i]), coords = c("x", "y")))))), numeric(1))
}
.teil <- area_sections(nlas)
AREA_SECTIONS <- sum(.teil)
write.csv(data.frame(n_sections = length(.teil), area_sections_m2 = round(AREA_SECTIONS, 3),
                     area_overall_hull_m2 = round(calc_bbox_area(nlas), 3)),
          file.path(SUB_DIR, "area_sections.csv"), row.names = FALSE)
cat(sprintf("  [Flaeche] %d Ausschnitt(e), %.1f m2 (Huelle um alles %.1f m2)\n",
            length(.teil), AREA_SECTIONS, calc_bbox_area(nlas)))

empty_stem_df <- function() {
  data.frame(
    treeID = integer(0),
    easting = numeric(0),
    northing = numeric(0),
    tilt_zone_1m = numeric(0),
    tilt_zone_2m = numeric(0),
    tilt_zone_5m = numeric(0),
    tilt_zone_total = numeric(0),
    azimuth_zone_total = numeric(0),
    n_inliers = integer(0),
    radius_cyl_median = numeric(0),
    tile_ix = integer(0),
    tile_iy = integer(0),
    method = character(0),
    fraction = numeric(0),
    seed_rep = integer(0),
    file = character(0)
  )
}

subsample_cloud <- function(las, frac, seed, method = "random") {
  if (frac >= 1.0) return(las)
  set.seed(seed)

  target_d <- frac * lidR::npoints(las) / AREA_SECTIONS   # Zieldichte je m2 beflogener Flaeche
  # random() rechnet intern mit der Huelle um alles (calc_bbox_area); darauf
  # bezogen behaelt es frac * npoints = target_d * AREA_SECTIONS Punkte
  d_huelle <- frac * (lidR::npoints(las) / calc_bbox_area(las))

  switch(
    method,
    random           = decimate_points(las, random(d_huelle)),
    homogenize       = decimate_points(las, homogenize(target_d, res = 1)),
    random_per_voxel = decimate_points(las, random_per_voxel(res = sqrt(1 / target_d), n = 1)),
    stop("Unknown method: ", method)
  )
}

dist_to_line <- function(pts_xyz, p1, d) {
  delta <- sweep(pts_xyz, 2, p1)
  cx <- delta[, 2] * d[3] - delta[, 3] * d[2]
  cy <- delta[, 3] * d[1] - delta[, 1] * d[3]
  cz <- delta[, 1] * d[2] - delta[, 2] * d[1]
  sqrt(cx * cx + cy * cy + cz * cz)
}

detect_dominant_line <- function(pts_xyz, n_iter, tol, max_tilt) {
  n <- nrow(pts_xyz)
  if (n < 2L) {
    return(list(p1 = NULL, dir = NULL, inliers = integer(0), n_inliers = 0L))
  }

  best_n <- 0L
  best_inl <- integer(0)
  best_p1 <- NULL
  best_dir <- NULL
  vmin <- cos(max_tilt * pi / 180)

  for (i in seq_len(n_iter)) {
    idx <- sample.int(n, 2)
    p1 <- as.numeric(pts_xyz[idx[1], ])
    p2 <- as.numeric(pts_xyz[idx[2], ])
    dv <- p2 - p1
    dlen <- sqrt(sum(dv * dv))
    if (dlen < 0.5) next
    dv <- dv / dlen
    if (abs(dv[3]) < vmin) next

    d_all <- dist_to_line(pts_xyz, p1, dv)
    inl_i <- which(d_all < tol)
    if (length(inl_i) > best_n) {
      best_n <- length(inl_i)
      best_inl <- inl_i
      best_p1 <- p1
      best_dir <- dv
    }
  }

  list(p1 = best_p1, dir = best_dir, inliers = best_inl, n_inliers = best_n)
}

refine_axis_lm <- function(pts_xyz) {
  df <- as.data.frame(pts_xyz)
  names(df) <- c("X", "Y", "Z")

  if (nrow(df) < 3L) return(NULL)
  if (!is.finite(stats::sd(df$Z)) || stats::sd(df$Z) == 0) return(NULL)

  fx <- tryCatch(lm(X ~ Z, df), error = function(e) NULL)
  fy <- tryCatch(lm(Y ~ Z, df), error = function(e) NULL)
  if (is.null(fx) || is.null(fy)) return(NULL)

  ax <- coef(fx)[1]
  bx <- coef(fx)[2]
  ay <- coef(fy)[1]
  by <- coef(fy)[2]
  if (!is.finite(bx) || !is.finite(by)) return(NULL)

  z_base <- min(df$Z)
  z_top  <- max(df$Z)
  dz <- z_top - z_base
  dx_ <- bx * dz
  dy_ <- by * dz
  vlen <- sqrt(dx_^2 + dy_^2 + dz^2)
  if (!is.finite(vlen) || vlen == 0) return(NULL)

  list(
    z_base = z_base,
    z_top = z_top,
    x_base = ax + bx * z_base,
    y_base = ay + by * z_base,
    x_top  = ax + bx * z_top,
    y_top  = ay + by * z_top,
    vx = dx_ / vlen,
    vy = dy_ / vlen,
    vz = dz / vlen,
    easting  = ax,
    northing = ay,
    tilt = atan(sqrt(bx^2 + by^2)) * 180 / pi,
    azimuth = (atan2(bx, by) * 180 / pi) %% 360
  )
}

fit_cylinder_radius <- function(pts_xyz, p1, dir) {
  d_all <- dist_to_line(pts_xyz, p1, dir)
  list(
    radius_mean   = mean(d_all),
    radius_median = median(d_all),
    radius_p95    = quantile(d_all, 0.95, names = FALSE)
  )
}

fit_zone <- function(pts_xyz, z_base, zone_h,
                     fail_threshold = 10L,
                     low_quality_threshold = 20L) {
  z_lim <- if (is.na(zone_h)) max(pts_xyz[, 3]) else (z_base + zone_h)
  in_zone <- pts_xyz[, 3] >= z_base & pts_xyz[, 3] <= z_lim
  pts_z <- pts_xyz[in_zone, , drop = FALSE]
  n_z <- nrow(pts_z)

  if (n_z < fail_threshold) {
    return(list(tilt = NA_real_, az = NA_real_, n = n_z, quality = "fail"))
  }

  df <- as.data.frame(pts_z)
  names(df) <- c("X", "Y", "Z")
  fx <- tryCatch(lm(X ~ Z, df), error = function(e) NULL)
  fy <- tryCatch(lm(Y ~ Z, df), error = function(e) NULL)

  if (is.null(fx) || is.null(fy)) {
    return(list(tilt = NA_real_, az = NA_real_, n = n_z, quality = "fail"))
  }

  bx <- coef(fx)[2]
  by <- coef(fy)[2]
  if (!is.finite(bx) || !is.finite(by)) {
    return(list(tilt = NA_real_, az = NA_real_, n = n_z, quality = "fail"))
  }

  list(
    tilt = atan(sqrt(bx^2 + by^2)) * 180 / pi,
    az   = (atan2(bx, by) * 180 / pi) %% 360,
    n    = n_z,
    quality = if (n_z < low_quality_threshold) "low" else "ok"
  )
}

# -----------------------------------------------------------------------------
# Parameter
# -----------------------------------------------------------------------------

STEM_PARAMS <- list(
  z_min_stem = 0.2,
  z_max_stem = 5.0,
  ransac_n_iter = 1000L,
  # Arbeitspunkt der Arbeit: wie phase2d_stem_only_ransac.R (RANSAC_TOL 0.10,
  # MIN_INLIERS 80), auf dem der Hauptlauf mit 894 Staemmen beruht.
  ransac_tol = 0.10,
  min_inliers = 80L,
  max_stems = 1000L,
  max_tilt_deg = 60,
  min_axis_len = 1.0,
  max_inlier_z_gap = 0.5,
  removal_radius_factor = 1.5,
  removal_radius_min = 0.25,
  min_stem_dist_xy = 0.5,
  max_consec_skips = 10L,
  tile_size_m = 30,
  tile_buffer_m = 2.0,
  fail_threshold = 10L,
  low_quality_threshold = 20L,
  height_zones = list(zone_1m = 1.0, zone_2m = 2.0, zone_5m = 5.0, zone_total = NA),
  master_seed = 42L
)

stem_only_detect_tiled <- function(las, params = STEM_PARAMS) {
  empty <- empty_stem_df()

  las_stems <- lidR::filter_poi(
    las,
    Classification != 2L & Z >= params$z_min_stem & Z <= params$z_max_stem
  )

  if (lidR::npoints(las_stems) < params$min_inliers) return(empty)

  pu  <- as.matrix(las_stems@data[, c("X", "Y", "Z")])
  pts <- pu[order(pu[, 1], pu[, 2], pu[, 3]), , drop = FALSE]

  xr <- range(pts[, 1])
  yr <- range(pts[, 2])

  xb <- seq(xr[1], xr[2] + params$tile_size_m, by = params$tile_size_m)
  yb <- seq(yr[1], yr[2] + params$tile_size_m, by = params$tile_size_m)
  n_tx <- length(xb) - 1L
  n_ty <- length(yb) - 1L

  stems <- list()
  stem_id <- 0L
  existing_bases <- matrix(numeric(0), ncol = 2)

  for (ix in seq_len(n_tx)) {
    for (iy in seq_len(n_ty)) {
      set.seed(params$master_seed + 1000L * ix + iy)

      x_lo <- xb[ix]
      x_hi <- xb[ix + 1]
      y_lo <- yb[iy]
      y_hi <- yb[iy + 1]

      mask <- pts[, 1] >= x_lo - params$tile_buffer_m & pts[, 1] < x_hi + params$tile_buffer_m &
        pts[, 2] >= y_lo - params$tile_buffer_m & pts[, 2] < y_hi + params$tile_buffer_m
      tile_idx <- which(mask)
      if (length(tile_idx) < params$min_inliers) next

      tpts <- pts[tile_idx, , drop = FALSE]
      tactive <- rep(TRUE, nrow(tpts))
      tbases <- matrix(numeric(0), ncol = 2)
      nskip <- 0L

      for (k in seq_len(params$max_stems)) {
        rem <- which(tactive)
        if (length(rem) < params$min_inliers || nskip >= params$max_consec_skips) break

        sub <- tpts[rem, , drop = FALSE]
        det <- detect_dominant_line(
          sub,
          params$ransac_n_iter,
          params$ransac_tol,
          params$max_tilt_deg
        )

        if (det$n_inliers < params$min_inliers) break

        inl <- sub[det$inliers, , drop = FALSE]

        if (nrow(inl) < 2L || diff(range(inl[, 3])) < params$min_axis_len) {
          tactive[rem[det$inliers]] <- FALSE
          nskip <- nskip + 1L
          next
        }

        zdiffs <- diff(sort(inl[, 3]))
        if (length(zdiffs) > 0L && max(zdiffs) > params$max_inlier_z_gap) {
          tactive[rem[det$inliers]] <- FALSE
          nskip <- nskip + 1L
          next
        }

        axis <- refine_axis_lm(inl)
        if (is.null(axis) || !is.finite(axis$tilt) || axis$tilt > params$max_tilt_deg) {
          tactive[rem[det$inliers]] <- FALSE
          nskip <- nskip + 1L
          next
        }

        cyl <- fit_cylinder_radius(inl, det$p1, det$dir)

        too_close <- FALSE
        if (nrow(tbases) > 0) {
          dd <- sqrt(rowSums((tbases - matrix(
            c(axis$x_base, axis$y_base),
            nrow(tbases), 2, byrow = TRUE
          ))^2))
          if (min(dd) < params$min_stem_dist_xy) too_close <- TRUE
        }

        r_remove <- max(
          cyl$radius_p95 * params$removal_radius_factor,
          params$removal_radius_min
        )

        dist_axis <- dist_to_line(
          sub,
          c(axis$x_base, axis$y_base, axis$z_base),
          c(axis$vx, axis$vy, axis$vz)
        )
        tactive[rem[which(dist_axis < r_remove)]] <- FALSE

        if (too_close) {
          nskip <- nskip + 1L
          next
        }

        in_inner <- axis$x_base >= x_lo && axis$x_base < x_hi &&
          axis$y_base >= y_lo && axis$y_base < y_hi
        if (!in_inner) {
          nskip <- 0L
          next
        }

        if (nrow(existing_bases) > 0) {
          ddg <- sqrt(rowSums((existing_bases - matrix(
            c(axis$x_base, axis$y_base),
            nrow(existing_bases), 2, byrow = TRUE
          ))^2))
          if (min(ddg) < params$min_stem_dist_xy) {
            nskip <- 0L
            next
          }
        }

        stem_id <- stem_id + 1L
        nskip <- 0L

        tbases <- rbind(tbases, c(axis$x_base, axis$y_base))
        existing_bases <- rbind(existing_bases, c(axis$x_base, axis$y_base))

        hz <- params$height_zones
        z1 <- fit_zone(inl, axis$z_base, hz$zone_1m, params$fail_threshold, params$low_quality_threshold)
        z2 <- fit_zone(inl, axis$z_base, hz$zone_2m, params$fail_threshold, params$low_quality_threshold)
        z5 <- fit_zone(inl, axis$z_base, hz$zone_5m, params$fail_threshold, params$low_quality_threshold)
        zT <- fit_zone(inl, axis$z_base, hz$zone_total, params$fail_threshold, params$low_quality_threshold)

        stems[[stem_id]] <- data.frame(
          treeID = stem_id,
          easting = axis$easting,
          northing = axis$northing,
          tilt_zone_1m = z1$tilt,
          tilt_zone_2m = z2$tilt,
          tilt_zone_5m = z5$tilt,
          tilt_zone_total = zT$tilt,
          azimuth_zone_total = zT$az,
          n_inliers = det$n_inliers,
          radius_cyl_median = cyl$radius_median,
          tile_ix = ix,
          tile_iy = iy
        )
      }
    }
  }

  if (length(stems) == 0L) return(empty)
  dplyr::bind_rows(stems)
}

# -----------------------------------------------------------------------------
# Subsampling + Detection
# -----------------------------------------------------------------------------

manifest <- list()
for (method in METHODS) {
  for (frac in FRACTIONS) {
    for (b in seq_len(N_SEED)) {
      seed <- MASTER_SEED + 1000L * b + round(100 * frac)
      las_sub <- subsample_cloud(nlas, frac, seed, method)

      fn <- file.path(SUB_DIR, sprintf("nlas_%s_f%03.0f_b%02d.laz", method, 100 * frac, b))
      writeLAS(las_sub, fn)

      area_m2 <- calc_bbox_area(las_sub)
      manifest[[basename(fn)]] <- data.frame(
        file = basename(fn),
        method = method,
        fraction = frac,
        seed_rep = b,
        n_pts = lidR::npoints(las_sub),
        area_m2 = round(area_m2, 3),
        density = round(lidR::npoints(las_sub) / area_m2, 1)
      )
    }
  }
}

manifest_df <- bind_rows(manifest)
write.csv(manifest_df, file.path(SUB_DIR, "manifest.csv"), row.names = FALSE)

laz_files <- file.path(SUB_DIR, manifest_df$file)

all_stems <- list()
for (f in laz_files) {
  las <- readLAS(f)
  meta <- manifest_df[manifest_df$file == basename(f), ]
  if (nrow(meta) != 1L) {
    stop("No unique manifest entry for file: ", basename(f))
  }

  res <- stem_only_detect_tiled(las, STEM_PARAMS)

  if (nrow(res) == 0L) {
    res <- empty_stem_df()
    res$method <- character(0)
    res$fraction <- numeric(0)
    res$seed_rep <- integer(0)
    res$file <- character(0)
  } else {
    res$method <- meta$method
    res$fraction <- meta$fraction
    res$seed_rep <- meta$seed_rep
    res$file <- basename(f)
    write.csv(res, sub("\\.laz$", "_stems.csv", f), row.names = FALSE)
  }

  all_stems[[basename(f)]] <- res
}

stems_all <- bind_rows(all_stems)

# -----------------------------------------------------------------------------
# Reference and matching
# -----------------------------------------------------------------------------

# FIX: two of the pipes were a single "|" (logical OR) instead of "|>". R then
# evaluated group_by(treeID) as a standalone call and aborted with
# "Objekt 'treeID' nicht gefunden".
ref <- stems_all |>
  filter(fraction == 1.0) |>
  group_by(treeID) |>
  summarise(
    e_ref = mean(easting, na.rm = TRUE),
    n_ref = mean(northing, na.rm = TRUE),
    tilt_ref = mean(tilt_zone_1m, na.rm = TRUE),
    .groups = "drop"
  )

if (nrow(ref) == 0L) stop("No reference stems found.")

match_to_ref <- function(sub, reference, max_d = 1.0) {
  if (nrow(sub) == 0L || nrow(reference) == 0L) {
    return(data.frame(tilt_sub = numeric(0), tilt_ref = numeric(0)))
  }

  D <- sqrt(
    outer(sub$easting, reference$e_ref, "-")^2 +
      outer(sub$northing, reference$n_ref, "-")^2
  )

  nr <- nrow(sub)
  nc <- nrow(reference)
  BIG <- 1e6
  cost <- D
  if (nr > nc) cost <- cbind(D, matrix(BIG, nr, nr - nc))
  if (nc > nr) cost <- rbind(D, matrix(BIG, nc - nr, nc))

  a <- as.integer(clue::solve_LSAP(cost))[seq_len(nr)]
  dd <- ifelse(a <= nc, D[cbind(seq_len(nr), pmin(a, nc))], Inf)
  ok <- dd <= max_d

  data.frame(
    tilt_sub = sub$tilt_zone_1m[ok],
    tilt_ref = reference$tilt_ref[a[ok]]
  )
}

# -----------------------------------------------------------------------------
# Metrics per run + aggregation
# -----------------------------------------------------------------------------

# FIX (Nulllaeufe): Eine Realisierung ohne einen einzigen erkannten Stamm
# hinterlaesst keine Zeile in stems_all und fiel deshalb aus den Metriken
# heraus. Der Recall einer Stufe wurde dann nur ueber die Realisierungen
# gemittelt, die ueberhaupt etwas fanden - an den untersten Stufen zu hoch -,
# und Stufen, an denen keine Realisierung etwas fand, fehlten ganz. Jede
# Realisierung aus dem Manifest bekommt jetzt eine Zeile: ohne Detektion ist
# der Recall 0 und F1 = 2TP / (2TP + FP + FN) ebenfalls 0; Praezision und
# Winkelmasse sind ohne erkannten Stamm nicht definiert (NA).
add_empty_runs <- function(metrics, manifest, n_ref) {
  leer <- manifest |>
    distinct(method, fraction, seed_rep) |>
    anti_join(metrics, by = c("method", "fraction", "seed_rep"))
  if (!nrow(leer)) return(metrics)
  bind_rows(metrics, leer |> mutate(
    n_detected = 0L, n_matched = 0L, n_tilt_valid = 0L,
    n_false_positive = 0, n_missed = n_ref,
    precision = NA_real_, recall = 0, f1 = 0,
    rmse = NA_real_, bias = NA_real_, mae = NA_real_)) |>
    arrange(method, fraction, seed_rep)
}

metrics <- stems_all |>
  group_by(method, fraction, seed_rep) |>
  group_modify(~{
    sub <- .x
    m <- match_to_ref(sub, ref)

    # FIX: n_matched used to count only pairs with a FINITE tilt difference.
    # A stem detected at the right position whose zone fit returned NA was then
    # counted as a false positive AND as a miss at the same time -- two
    # different failure modes collapsed into one number. Detection and angle
    # quality are exactly what this experiment has to keep apart: density
    # decides WHETHER a stem is found, geometry decides HOW accurately its axis
    # is estimated. n_matched is now the spatial match count; the angle metrics
    # are computed separately over the subset with a finite tilt difference.
    n_matched <- nrow(m)

    dt <- m$tilt_sub - m$tilt_ref
    dt <- dt[is.finite(dt)]
    n_tilt_valid <- length(dt)

    n_detected <- nrow(sub)
    n_ref <- nrow(ref)

    precision <- if (n_detected > 0) n_matched / n_detected else NA_real_
    recall <- if (n_ref > 0) n_matched / n_ref else NA_real_
    f1 <- if (is.finite(precision) && is.finite(recall) && (precision + recall) > 0) {
      2 * precision * recall / (precision + recall)
    } else {
      NA_real_
    }

    data.frame(
      n_detected = n_detected,
      n_matched = n_matched,
      n_tilt_valid = n_tilt_valid,   # FIX: angle fits, reported separately
      n_false_positive = max(n_detected - n_matched, 0),
      n_missed = max(n_ref - n_matched, 0),
      precision = precision,
      recall = recall,
      f1 = f1,
      rmse = if (length(dt)) sqrt(mean(dt^2)) else NA_real_,
      bias = if (length(dt)) mean(dt) else NA_real_,
      mae = if (length(dt)) mean(abs(dt)) else NA_real_
    )
  }) |>
  ungroup() |>
  add_empty_runs(manifest_df, nrow(ref))

write.csv(metrics, file.path(SUB_DIR, "metrics_per_run.csv"), row.names = FALSE)

summary_level <- metrics |>
  group_by(method, fraction) |>
  summarise(
    precision = round(mean(precision, na.rm = TRUE), 3),
    recall = round(mean(recall, na.rm = TRUE), 3),
    f1 = round(mean(f1, na.rm = TRUE), 3),
    n_matched_mean = round(mean(n_matched, na.rm = TRUE), 1),
    # FIX: makes the split visible -- how many of the spatially matched stems
    # also produced a usable angle. A gap between these two is the signature of
    # geometry failing while detection still works.
    n_tilt_valid_mean = round(mean(n_tilt_valid, na.rm = TRUE), 1),
    rmse_mean = round(mean(rmse, na.rm = TRUE), 3),
    rmse_q025 = round(quantile(rmse, 0.025, na.rm = TRUE), 3),
    rmse_q975 = round(quantile(rmse, 0.975, na.rm = TRUE), 3),
    bias_mean = round(mean(bias, na.rm = TRUE), 3),
    .groups = "drop"
  )

print(summary_level, n = nrow(summary_level))
write.csv(summary_level, file.path(SUB_DIR, "summary_per_level.csv"), row.names = FALSE)

THRESHOLD <- 1.5
MIN_DETECT <- 0.5

for (mth in unique(summary_level$method)) {
  s <- summary_level[summary_level$method == mth, ]
  ok <- which(s$rmse_mean <= THRESHOLD & s$recall >= MIN_DETECT)
  if (length(ok)) {
    cat(sprintf(
      "[%-16s] stable (RMSE<=%.1f & Recall>=%.0f%%) from %.0f%% density\n",
      mth, THRESHOLD, 100 * MIN_DETECT, 100 * min(s$fraction[ok])
    ))
  } else {
    cat(sprintf("[%-16s] no density level meets both criteria\n", mth))
  }
}

prim <- metrics[metrics$method == METHODS[1] & is.finite(metrics$rmse), ]
if (length(unique(prim$fraction)) >= 2) {
  print(kruskal.test(rmse ~ factor(fraction), data = prim))
  print(cor.test(prim$fraction, prim$rmse, method = "spearman"))
}

# FIX: Ribbon needs grouping by method and ordered x-values
summary_level_plot <- summary_level |>
  arrange(method, fraction)

p_rmse <- ggplot(summary_level_plot, aes(fraction, rmse_mean, colour = method, fill = method, group = method)) +
  geom_hline(yintercept = THRESHOLD, linetype = "dashed", colour = "grey40") +
  geom_ribbon(aes(ymin = rmse_q025, ymax = rmse_q975), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.3) +
  scale_x_continuous(labels = scales::percent) +
  labs(
    title = "Tilt Stability vs. Density — 3 Thinning Methods",
    x = "Retained point fraction",
    y = "Tilt RMSE (deg)",
    colour = "Method",
    fill = "Method"
  ) +
  theme_minimal(base_size = 11)

ggsave(file.path(SUB_DIR, "rmse_vs_density.png"), p_rmse, width = 8, height = 5, dpi = 150)

p_recall <- ggplot(summary_level_plot, aes(fraction, recall, colour = method, group = method)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.3) +
  scale_x_continuous(labels = scales::percent) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(
    title = "Recall vs. Density — 3 Thinning Methods",
    x = "Retained point fraction",
    y = "Recall",
    colour = "Method"
  ) +
  theme_minimal(base_size = 11)

ggsave(file.path(SUB_DIR, "recall_vs_density.png"), p_recall, width = 8, height = 5, dpi = 150)

p_precision <- ggplot(summary_level_plot, aes(fraction, precision, colour = method, group = method)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.3) +
  scale_x_continuous(labels = scales::percent) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(
    title = "Precision vs. Density — 3 Thinning Methods",
    x = "Retained point fraction",
    y = "Precision",
    colour = "Method"
  ) +
  theme_minimal(base_size = 11)

ggsave(file.path(SUB_DIR, "precision_vs_density.png"), p_precision, width = 8, height = 5, dpi = 150)

print(p_rmse)
print(p_recall)
print(p_precision)

# =============================================================================
# LEVER: SEGMENTED BRANCH ON THE SAME THINNED CLOUDS
# -----------------------------------------------------------------------------
# RUN_SEGMENTED <- TRUE runs a second detection branch on EXACTLY the same
# thinned point clouds that the stem-only branch above already wrote out. The
# stem-only branch is untouched.
#
# WHY THE SEGMENTATION HAS TO SIT INSIDE THE LOOP
#   The crown delineation is re-computed AFTER every thinning step, on the
#   thinned cloud. Thinning an already-segmented cloud would carry the
#   full-density treeIDs through the experiment: segmentation would look immune
#   to density, because the hard part had already been solved at 100 %.
#   Segmentation quality is itself density-dependent, and that dependence is
#   precisely what this comparison is meant to measure.
#
# WHAT IS IDENTICAL, AND WHAT CANNOT BE
#   Identical: the thinned clouds (same seeds, same realisations), the axis fit
#   kernel (refine_axis_lm / fit_zone / fit_cylinder_radius), the Hungarian
#   matching, the metrics, the plots.
#   Necessarily different: the grouping step. Stem-only runs tiled sequential
#   RANSAC over all points; the segmented branch fits one axis per treeID.
#   That difference IS the object of the comparison.
#   Within each crown the segmented branch uses the same kernel as stem-only -
#   a RANSAC line (detect_dominant_line), then the least-squares axis on its
#   inliers - with the RANSAC settings of the pre-segmented grid optimum
#   (tolerance, stem section, minimum inliers; read from
#   files/calibration_chapter/render_optimum_presegmented.R).
#   FIX: previously the least-squares axis was fitted to ALL points of a crown
#   without a RANSAC step, so branches, understory and merged neighbours
#   entered the axis - the "identical kernel" held only after point selection.
#
# DELIBERATELY NOT INCLUDED
#   The PCA outlier tube from tree_tilt_RANSAC_Cylinder_val.R is not applied
#   here, so the comparison isolates the grouping step alone.
#
# Results go to a separate folder; nothing of the stem-only branch is
# overwritten.
# =============================================================================

RUN_SEGMENTED <- TRUE

if (RUN_SEGMENTED) {

  # Same root as the stem-only branch, so both follow the P5_FOLLOW_AOI switch.
  SEG_OUT <- np(P5_ROOT, "subsampling_segmented")
  dir.create(SEG_OUT, recursive = TRUE, showWarnings = FALSE)

  # Same parameters as phase1_2_preprocessing.R (li2012 on the ground-free cloud)
  SEG_ALGO <- lidR::li2012(dt1 = 0.8, dt2 = 1.5, Zu = 10, R = 0,
                           hmin = 2.0, speed_up = 2)

  # RANSAC-Einstellungen des Gitteroptimums der vorsegmentierten Kalibrierung
  # (Toleranz, Stammabschnitt, Mindestzahl), gelesen aus dem Skript, das die
  # Optimum-Abbildung erzeugt - nicht abgeschrieben. Alles Uebrige bleibt
  # wie in STEM_PARAMS.
  .opt <- new.env()
  for (e in parse(np(BASE_DIR, "files/calibration_chapter/render_optimum_presegmented.R")))
    if (is.call(e) && identical(as.character(e[[1]]), "<-") && length(e) == 3L &&
        is.symbol(e[[2]]) && as.character(e[[2]]) %in% c("OPT_TOL", "OPT_ZMAX", "OPT_MIN"))
      eval(e, .opt)
  if (!all(c("OPT_TOL", "OPT_ZMAX", "OPT_MIN") %in% ls(.opt)))
    stop("Gitteroptimum: OPT_TOL / OPT_ZMAX / OPT_MIN nicht gelesen")
  SEG_PARAMS <- modifyList(STEM_PARAMS, list(ransac_tol  = .opt$OPT_TOL,
                                             z_max_stem  = .opt$OPT_ZMAX,
                                             min_inliers = as.integer(.opt$OPT_MIN)))
  cat(sprintf("  Segmentierter Zweig - RANSAC wie Gitteroptimum: Toleranz %.2f m | Abschnitt %.1f-%.0f m | min. %d Inlier, dann lm-Achse auf den Inliern\n",
              SEG_PARAMS$ransac_tol, SEG_PARAMS$z_min_stem, SEG_PARAMS$z_max_stem,
              SEG_PARAMS$min_inliers))

  seg_detect <- function(las, params = SEG_PARAMS, algo = SEG_ALGO) {
    empty <- empty_stem_df()

    las_ng <- lidR::filter_poi(las, Classification != 2L)
    if (lidR::npoints(las_ng) < params$min_inliers) return(empty)

    seg <- tryCatch(lidR::segment_trees(las_ng, algo), error = function(e) NULL)
    if (is.null(seg) || !"treeID" %in% names(seg@data)) return(empty)
    .hmax <- tapply(seg@data$Z, seg@data$treeID, max)
    seg@data$treeID[seg@data$treeID %in% as.numeric(names(.hmax)[.hmax < 1.5])] <- NA

    d <- as.data.frame(seg@data)
    d <- d[!is.na(d$treeID) &
             d$Z >= params$z_min_stem & d$Z <= params$z_max_stem, , drop = FALSE]
    if (nrow(d) < params$min_inliers) return(empty)

    stems <- list()
    for (id in sort(unique(d$treeID))) {
      pts <- as.matrix(d[d$treeID == id, c("X", "Y", "Z")])
      if (nrow(pts) < params$min_inliers) next

      # RANSAC-Schritt (Einstellungen des Gitteroptimums): dominante Linie der
      # Krone, nur ihre Inlier gehen in die lm-Achse - wie im stem-only-Zweig.
      # Seed je Krone, damit der Zweig reproduzierbar ist.
      set.seed(params$master_seed + as.integer(id))
      det <- detect_dominant_line(pts, params$ransac_n_iter, params$ransac_tol,
                                  params$max_tilt_deg)
      if (det$n_inliers < params$min_inliers) next
      pts <- pts[det$inliers, , drop = FALSE]
      if (diff(range(pts[, 3])) < params$min_axis_len) next

      axis <- refine_axis_lm(pts)
      if (is.null(axis) || !is.finite(axis$tilt) ||
          axis$tilt > params$max_tilt_deg) next

      cyl <- fit_cylinder_radius(pts,
                                 c(axis$x_base, axis$y_base, axis$z_base),
                                 c(axis$vx, axis$vy, axis$vz))

      hz <- params$height_zones
      z1 <- fit_zone(pts, axis$z_base, hz$zone_1m, params$fail_threshold, params$low_quality_threshold)
      z2 <- fit_zone(pts, axis$z_base, hz$zone_2m, params$fail_threshold, params$low_quality_threshold)
      z5 <- fit_zone(pts, axis$z_base, hz$zone_5m, params$fail_threshold, params$low_quality_threshold)
      zT <- fit_zone(pts, axis$z_base, hz$zone_total, params$fail_threshold, params$low_quality_threshold)

      stems[[length(stems) + 1L]] <- data.frame(
        treeID = as.integer(id),
        easting = axis$easting,
        northing = axis$northing,
        tilt_zone_1m = z1$tilt,
        tilt_zone_2m = z2$tilt,
        tilt_zone_5m = z5$tilt,
        tilt_zone_total = zT$tilt,
        azimuth_zone_total = zT$az,
        n_inliers = nrow(pts),
        radius_cyl_median = cyl$radius_median,
        tile_ix = NA_integer_,
        tile_iy = NA_integer_
      )
    }

    if (length(stems) == 0L) return(empty)
    dplyr::bind_rows(stems)
  }

  cat("\n=== Segmented branch: re-segmenting every thinned cloud ===\n")
  seg_stems <- list()
  for (f in laz_files) {
    meta <- manifest_df[manifest_df$file == basename(f), ]
    if (nrow(meta) != 1L) stop("No unique manifest entry for file: ", basename(f))

    res <- seg_detect(readLAS(f), SEG_PARAMS)

    if (nrow(res) == 0L) {
      res <- empty_stem_df()
      res$method <- character(0)
      res$fraction <- numeric(0)
      res$seed_rep <- integer(0)
      res$file <- character(0)
    } else {
      res$method   <- meta$method
      res$fraction <- meta$fraction
      res$seed_rep <- meta$seed_rep
      res$file     <- basename(f)
      write.csv(res, file.path(SEG_OUT, sub("\\.laz$", "_stems_seg.csv", basename(f))),
                row.names = FALSE)
    }

    cat(sprintf("  %-34s %3d stems\n", basename(f), nrow(res)))
    seg_stems[[basename(f)]] <- res
  }

  seg_all <- bind_rows(seg_stems)

  # Own 100 % reference: each branch is compared against ITSELF at full density.
  # Using the stem-only reference would mix "degrades with density" with "the
  # two methods already disagree at full density", which is a separate result.
  ref_seg <- seg_all |>
    filter(fraction == 1.0) |>
    group_by(treeID) |>
    summarise(
      e_ref    = mean(easting, na.rm = TRUE),
      n_ref    = mean(northing, na.rm = TRUE),
      tilt_ref = mean(tilt_zone_1m, na.rm = TRUE),
      .groups  = "drop"
    )

  if (nrow(ref_seg) == 0L) {
    warning("Segmented branch: no reference stems at 100 % density - skipping metrics.")
  } else {

    metrics_seg <- seg_all |>
      group_by(method, fraction, seed_rep) |>
      group_modify(~{
        sub <- .x
        m <- match_to_ref(sub, ref_seg)

        n_matched <- nrow(m)
        dt <- m$tilt_sub - m$tilt_ref
        dt <- dt[is.finite(dt)]
        n_tilt_valid <- length(dt)

        n_detected <- nrow(sub)
        n_ref_seg  <- nrow(ref_seg)

        precision <- if (n_detected > 0) n_matched / n_detected else NA_real_
        recall    <- if (n_ref_seg  > 0) n_matched / n_ref_seg  else NA_real_
        f1 <- if (is.finite(precision) && is.finite(recall) && (precision + recall) > 0) {
          2 * precision * recall / (precision + recall)
        } else NA_real_

        data.frame(
          n_detected = n_detected,
          n_matched = n_matched,
          n_tilt_valid = n_tilt_valid,
          n_false_positive = max(n_detected - n_matched, 0),
          n_missed = max(n_ref_seg - n_matched, 0),
          precision = precision,
          recall = recall,
          f1 = f1,
          rmse = if (length(dt)) sqrt(mean(dt^2)) else NA_real_,
          bias = if (length(dt)) mean(dt) else NA_real_,
          mae  = if (length(dt)) mean(abs(dt)) else NA_real_
        )
      }) |>
      ungroup() |>
      add_empty_runs(manifest_df, nrow(ref_seg))

    write.csv(metrics_seg, file.path(SEG_OUT, "metrics_per_run.csv"), row.names = FALSE)

    summary_seg <- metrics_seg |>
      group_by(method, fraction) |>
      summarise(
        precision         = round(mean(precision, na.rm = TRUE), 3),
        recall            = round(mean(recall, na.rm = TRUE), 3),
        f1                = round(mean(f1, na.rm = TRUE), 3),
        n_matched_mean    = round(mean(n_matched, na.rm = TRUE), 1),
        n_tilt_valid_mean = round(mean(n_tilt_valid, na.rm = TRUE), 1),
        rmse_mean         = round(mean(rmse, na.rm = TRUE), 3),
        rmse_q025         = round(quantile(rmse, 0.025, na.rm = TRUE), 3),
        rmse_q975         = round(quantile(rmse, 0.975, na.rm = TRUE), 3),
        bias_mean         = round(mean(bias, na.rm = TRUE), 3),
        .groups = "drop"
      )

    print(summary_seg, n = nrow(summary_seg))
    write.csv(summary_seg, file.path(SEG_OUT, "summary_per_level.csv"), row.names = FALSE)

    summary_seg_plot <- summary_seg |> arrange(method, fraction)

    p_rmse_seg <- ggplot(summary_seg_plot,
                         aes(fraction, rmse_mean, colour = method, fill = method, group = method)) +
      geom_hline(yintercept = THRESHOLD, linetype = "dashed", colour = "grey40") +
      geom_ribbon(aes(ymin = rmse_q025, ymax = rmse_q975), alpha = 0.12, colour = NA) +
      geom_line(linewidth = 0.8) + geom_point(size = 2.3) +
      scale_x_continuous(labels = scales::percent) +
      labs(title = "Segmented: Tilt Stability vs. Density",
           subtitle = "li2012 re-segmented after every thinning step",
           x = "Retained point fraction", y = "Tilt RMSE (deg)",
           colour = "Method", fill = "Method") +
      theme_minimal(base_size = 11)
    ggsave(file.path(SEG_OUT, "rmse_vs_density.png"), p_rmse_seg, width = 8, height = 5, dpi = 150)

    p_recall_seg <- ggplot(summary_seg_plot, aes(fraction, recall, colour = method, group = method)) +
      geom_line(linewidth = 0.8) + geom_point(size = 2.3) +
      scale_x_continuous(labels = scales::percent) +
      scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
      labs(title = "Segmented: Recall vs. Density",
           subtitle = "li2012 re-segmented after every thinning step",
           x = "Retained point fraction", y = "Recall", colour = "Method") +
      theme_minimal(base_size = 11)
    ggsave(file.path(SEG_OUT, "recall_vs_density.png"), p_recall_seg, width = 8, height = 5, dpi = 150)

    # --- Paired comparison of the two branches ------------------------------
    # Both branches ran on the SAME thinned clouds, so the levels pair up and
    # the difference can be read per density level.
    cmp <- dplyr::inner_join(
      summary_level |> select(method, fraction,
                              recall_stem = recall, rmse_stem = rmse_mean,
                              n_matched_stem = n_matched_mean),
      summary_seg   |> select(method, fraction,
                              recall_seg = recall, rmse_seg = rmse_mean,
                              n_matched_seg = n_matched_mean),
      by = c("method", "fraction")
    ) |>
      mutate(d_recall = round(recall_stem - recall_seg, 3),
             d_rmse   = round(rmse_stem  - rmse_seg,  3))

    write.csv(cmp, file.path(SEG_OUT, "comparison_stemonly_vs_segmented.csv"),
              row.names = FALSE)
    print(cmp, n = nrow(cmp))

    cmp_long <- bind_rows(
      summary_level |> mutate(branch = "stem-only") |> select(branch, method, fraction, recall, rmse_mean),
      summary_seg   |> mutate(branch = "segmented") |> select(branch, method, fraction, recall, rmse_mean)
    )

    p_cmp <- ggplot(cmp_long, aes(fraction, rmse_mean, colour = branch, group = branch)) +
      geom_hline(yintercept = THRESHOLD, linetype = "dashed", colour = "grey40") +
      geom_line(linewidth = 0.8) + geom_point(size = 2.2) +
      facet_wrap(~ method) +
      scale_x_continuous(labels = scales::percent) +
      scale_colour_manual(values = c("stem-only" = "#185FA5", "segmented" = "#D85A30")) +
      labs(title = "Stem-only vs. segmented: tilt RMSE against density",
           subtitle = "identical thinned clouds, identical fit kernel, each against its own 100 % reference",
           x = "Retained point fraction", y = "Tilt RMSE (deg)", colour = "Branch") +
      theme_minimal(base_size = 11)
    ggsave(file.path(SEG_OUT, "compare_rmse.png"), p_cmp, width = 10, height = 5, dpi = 150)

    p_cmp_rec <- ggplot(cmp_long, aes(fraction, recall, colour = branch, group = branch)) +
      geom_line(linewidth = 0.8) + geom_point(size = 2.2) +
      facet_wrap(~ method) +
      scale_x_continuous(labels = scales::percent) +
      scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
      scale_colour_manual(values = c("stem-only" = "#185FA5", "segmented" = "#D85A30")) +
      labs(title = "Stem-only vs. segmented: recall against density",
           subtitle = "identical thinned clouds, identical fit kernel",
           x = "Retained point fraction", y = "Recall", colour = "Branch") +
      theme_minimal(base_size = 11)
    ggsave(file.path(SEG_OUT, "compare_recall.png"), p_cmp_rec, width = 10, height = 5, dpi = 150)

    print(p_rmse_seg); print(p_recall_seg); print(p_cmp); print(p_cmp_rec)
  }

  message(sprintf("[Phase 5 - segmented branch] finished. Results in: %s", SEG_OUT))
}

# -----------------------------------------------------------------------------
# OAT parameter sensitivity
# -----------------------------------------------------------------------------

ref6 <- stem_only_detect_tiled(nlas, STEM_PARAMS)
if (nrow(ref6) == 0L) stop("OAT: reference detection (100%) returned 0 stems.")

match_tilt <- function(sub, reference, max_d = 1.0) {
  if (nrow(sub) == 0L || nrow(reference) == 0L) return(data.frame())

  D <- sqrt(
    outer(sub$easting, reference$easting, "-")^2 +
      outer(sub$northing, reference$northing, "-")^2
  )

  nr <- nrow(sub)
  nc <- nrow(reference)
  BIG <- 1e6
  cost <- D
  if (nr > nc) cost <- cbind(D, matrix(BIG, nr, nr - nc))
  if (nc > nr) cost <- rbind(D, matrix(BIG, nc - nr, nc))

  a <- as.integer(clue::solve_LSAP(cost))[seq_len(nr)]
  dd <- ifelse(a <= nc, D[cbind(seq_len(nr), pmin(a, nc))], Inf)
  ok <- dd <= max_d

  data.frame(
    tilt_sub = sub$tilt_zone_1m[ok],
    tilt_ref = reference$tilt_zone_1m[a[ok]]
  )
}

PARAM_GRID <- list(
  min_inliers = c(20L, 40L, 60L, 80L, 120L),
  max_inlier_z_gap = c(0.3, 0.5, 0.8, 1.0, 1.5),
  ransac_tol = c(0.05, 0.10, 0.15, 0.20),
  min_axis_len = c(0.5, 1.0, 1.5, 2.0)
)

GRID_FRACTIONS <- c(0.10, 0.20, 0.30, 0.50)
GRID_SEEDS <- 3L
OAT_METHOD <- "random"

oat <- list()
for (pname in names(PARAM_GRID)) {
  for (pval in PARAM_GRID[[pname]]) {
    p <- STEM_PARAMS
    p[[pname]] <- pval

    for (frac in GRID_FRACTIONS) {
      for (b in seq_len(GRID_SEEDS)) {
        f <- file.path(SUB_DIR, sprintf("nlas_%s_f%03.0f_b%02d.laz", OAT_METHOD, 100 * frac, b))
        if (!file.exists(f)) next

        res <- stem_only_detect_tiled(readLAS(f), p)
        m <- match_tilt(res, ref6)
        dt <- m$tilt_sub - m$tilt_ref
        dt <- dt[is.finite(dt)]

        oat[[length(oat) + 1L]] <- data.frame(
          param = pname,
          value = pval,
          fraction = frac,
          seed = b,
          # FIX: bisher nrow(res) / nrow(ref6) - alle Detektionen, auch doppelte
          # und falsche, geteilt durch die Referenz; daher Werte ueber 100 %.
          # Jetzt nur die der Referenz zugeordneten Staemme (wie recall oben).
          detect_rate = if (nrow(ref6) > 0) nrow(m) / nrow(ref6) else NA_real_,
          rmse = if (length(dt)) sqrt(mean(dt^2)) else NA_real_
        )
      }
    }
  }
  cat(sprintf("  OAT %-16s finished\n", pname))
}

oat_df <- bind_rows(oat)
write.csv(oat_df, file.path(SUB_DIR, "oat_runs.csv"), row.names = FALSE)

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) mean(x) else NA_real_
}

oat_sum <- oat_df |>
  group_by(param, value, fraction) |>
  summarise(
    detect_rate = round(mean(detect_rate), 3),
    rmse_mean = round(safe_mean(rmse), 3),
    .groups = "drop"
  )

write.csv(oat_sum, file.path(SUB_DIR, "oat_summary.csv"), row.names = FALSE)

MIN_DETECT_FOR_BEST <- 0.5
dens_ok <- oat_sum |>
  group_by(fraction) |>
  summarise(med_det = median(detect_rate), .groups = "drop") |>
  filter(med_det >= MIN_DETECT_FOR_BEST)

eval_frac <- if (nrow(dens_ok) > 0) min(dens_ok$fraction) else max(GRID_FRACTIONS)

cat(sprintf("\n--- OAT tradeoff at %.0f%% density (detection rate vs. RMSE) ---\n", 100 * eval_frac))
oat_eval <- oat_sum |>
  filter(fraction == eval_frac) |>
  arrange(param, value)

print(oat_eval, n = nrow(oat_eval))

best <- oat_eval |>
  filter(is.finite(detect_rate)) |>
  group_by(param) |>
  slice_max(detect_rate, n = 1, with_ties = FALSE) |>
  ungroup()

cat(sprintf("\nMost detection-robust value per parameter at %.0f%% density:\n", 100 * eval_frac))
print(best[, c("param", "value", "detect_rate", "rmse_mean")])

p_oat_rmse <- ggplot(oat_sum, aes(fraction, rmse_mean, colour = factor(value))) +
  geom_line() +
  geom_point(size = 2) +
  facet_wrap(~ param, scales = "free_y") +
  scale_x_continuous(labels = scales::percent) +
  labs(
    title = sprintf("OAT: RMSE vs. Density by Parameter Value (%s)", OAT_METHOD),
    x = "Density",
    y = "Tilt RMSE (deg)",
    colour = "Value"
  ) +
  theme_minimal(base_size = 11)

ggsave(file.path(SUB_DIR, "oat_rmse.png"), p_oat_rmse, width = 10, height = 7, dpi = 150)

p_oat_det <- ggplot(oat_sum, aes(fraction, detect_rate, colour = factor(value))) +
  geom_line() +
  geom_point(size = 2) +
  facet_wrap(~ param) +
  scale_x_continuous(labels = scales::percent) +
  scale_y_continuous(labels = scales::percent) +
  labs(
    title = sprintf("OAT: Detection Rate vs. Density by Parameter Value (%s)", OAT_METHOD),
    x = "Density",
    y = "Detection rate",
    colour = "Value"
  ) +
  theme_minimal(base_size = 11)

ggsave(file.path(SUB_DIR, "oat_detectrate.png"), p_oat_det, width = 10, height = 7, dpi = 150)

print(p_oat_rmse)
print(p_oat_det)

# -----------------------------------------------------------------------------
# Reproducibility
# -----------------------------------------------------------------------------

cat(sprintf(paste0(
  "\nTo evaluate density robustness, the normalized point cloud was thinned in %d\n",
  "levels (%.0f-%.0f%%) with %d repetitions each using three strategies (lidR::\n",
  "decimate_points): random (Bernoulli baseline), homogenize (spatially even,\n",
  "ALS-analog), and random_per_voxel (1 point/voxel). For each variant, the full\n",
  "tiled stem-only RANSAC detection was rerun and matched to the full-density\n",
  "reference using the Hungarian algorithm (Kuhn 1955); per level, Precision,\n",
  "Recall, F1, RMSE, Bias, and MAE were computed.\n",
  "Stability = lowest density with RMSE<=%.1f deg AND Recall>=%.0f%%.\n",
  "A one-at-a-time sensitivity analysis (method '%s') characterized the density-\n",
  "critical RANSAC parameters.\n",
  "Reproducible: RNGkind=Rejection, MASTER_SEED=%d.\n"
),
length(FRACTIONS), 100 * min(FRACTIONS), 100 * max(FRACTIONS), N_SEED,
THRESHOLD, 100 * MIN_DETECT, OAT_METHOD, MASTER_SEED))

writeLines(
  c(
    capture.output(sessionInfo()), "",
    "--- Phase 5 parameter log (Variant A, 3 methods) ---",
    sprintf("Date        : %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    sprintf("MASTER_SEED : %d", MASTER_SEED),
    sprintf("METHODS     : %s", paste(METHODS, collapse = ", ")),
    sprintf("FRACTIONS   : %s", paste(FRACTIONS, collapse = ", ")),
    sprintf("N_SEED      : %d", N_SEED),
    sprintf("ransac_iter : %d", STEM_PARAMS$ransac_n_iter),
    sprintf("OAT_METHOD  : %s", OAT_METHOD)
  ),
  file.path(SUB_DIR, "sessionInfo.txt")
)

message(sprintf("\n[Phase 5] finished. Results in: %s", SUB_DIR))

# -----------------------------------------------------------------------------
# Optional visual evaluation
# -----------------------------------------------------------------------------

plot_subsampled_3d <- function(method = "random", frac = 0.5, seed_rep = 1,
                               file = NULL, params = STEM_PARAMS,
                               point_size = 2, cyl_alpha = 0.35, cyl_sides = 12,
                               label_cex = 0.7, show_zones = TRUE) {
  fn <- if (!is.null(file)) file else file.path(SUB_DIR, sprintf(
    "nlas_%s_f%03.0f_b%02d.laz", method, 100 * frac, seed_rep
  ))

  if (!file.exists(fn)) {
    av <- list.files(SUB_DIR, "^nlas_.*\\.laz$")
    stop("File not found:\n  ", fn,
         "\nAvailable (excerpt):\n  ", paste(head(av, 12), collapse = "\n  "))
  }

  las <- readLAS(fn)
  res <- stem_only_detect_tiled(las, params)
  cat(sprintf("%s\n  %d points | %d stems detected\n",
              basename(fn), lidR::npoints(las), nrow(res)))

  las_stems <- lidR::filter_poi(
    las,
    Classification != 2L & Z >= params$z_min_stem & Z <= params$z_max_stem
  )
  P <- as.matrix(las_stems@data[, c("X", "Y", "Z")])
  if (nrow(P) == 0L) stop("No stem points after ground filtering.")

  nS <- nrow(res)
  axes <- vector("list", nS)
  assign_id <- rep(NA_integer_, nrow(P))
  best_d <- rep(Inf, nrow(P))

  for (i in seq_len(nS)) {
    if (!is.finite(res$tilt_zone_total[i]) || !is.finite(res$radius_cyl_median[i])) next

    r  <- tan(res$tilt_zone_total[i] * pi / 180)
    az <- res$azimuth_zone_total[i] * pi / 180
    bx <- r * sin(az)
    by <- r * cos(az)
    p1 <- c(res$easting[i], res$northing[i], 0)
    d  <- c(bx, by, 1)
    d  <- d / sqrt(sum(d^2))

    axes[[i]] <- list(bx = bx, by = by, r = res$radius_cyl_median[i])

    di  <- dist_to_line(P, p1, d)
    rad <- max(0.30, 3 * res$radius_cyl_median[i])
    hit <- di < rad & di < best_d
    assign_id[hit] <- res$treeID[i]
    best_d[hit] <- di[hit]
  }

  x_ref <- mean(P[, 1])
  y_ref <- mean(P[, 2])
  z_ref <- min(P[, 3])

  set.seed(42)
  cols <- if (nS > 0) {
    setNames(hsv(seq(0, 1 - 1 / nS, length.out = nS), 0.75, 0.85),
             as.character(res$treeID))
  } else {
    character(0)
  }

  pt_col <- rep("grey80", nrow(P))
  m <- !is.na(assign_id)
  pt_col[m] <- cols[as.character(assign_id[m])]

  open3d()
  par3d(windowRect = c(50, 50, 1200, 900))
  points3d(P[, 1] - x_ref, P[, 2] - y_ref, P[, 3] - z_ref, col = pt_col, size = point_size)

  for (i in seq_len(nS)) {
    if (is.null(axes[[i]])) next
    if (!is.finite(res$tilt_zone_total[i]) || !is.finite(res$radius_cyl_median[i])) next

    bx <- axes[[i]]$bx
    by <- axes[[i]]$by
    zin <- which(assign_id == res$treeID[i])
    z_lo <- if (length(zin)) min(P[zin, 3]) else params$z_min_stem
    z_hi <- if (length(zin)) max(P[zin, 3]) else params$z_max_stem

    p_lo <- c(res$easting[i] + bx * z_lo, res$northing[i] + by * z_lo, z_lo)
    p_hi <- c(res$easting[i] + bx * z_hi, res$northing[i] + by * z_hi, z_hi)

    lines3d(
      c(p_lo[1], p_hi[1]) - x_ref,
      c(p_lo[2], p_hi[2]) - y_ref,
      c(p_lo[3], p_hi[3]) - z_ref,
      col = "black", lwd = 2.5
    )

    radius <- max(res$radius_cyl_median[i], 0.03)
    ctr <- matrix(c(
      p_lo[1] - x_ref, p_lo[2] - y_ref, p_lo[3] - z_ref,
      p_hi[1] - x_ref, p_hi[2] - y_ref, p_hi[3] - z_ref
    ), nrow = 2, byrow = TRUE)

    cyl <- tryCatch(
      cylinder3d(ctr, radius = radius, sides = cyl_sides, closed = -2),
      error = function(e) NULL
    )

    if (!is.null(cyl)) {
      shade3d(cyl, col = cols[as.character(res$treeID[i])], alpha = cyl_alpha, lit = TRUE)
    }

    if (show_zones) {
      for (zd in list(c(1, "gold"), c(2, "darkorange"), c(5, "red"))) {
        zz <- z_lo + as.numeric(zd[1])
        if (zz > z_hi + 0.05) next
        spheres3d(
          res$easting[i] + bx * zz - x_ref,
          res$northing[i] + by * zz - y_ref,
          zz - z_ref,
          radius = max(radius * 1.4, 0.08),
          col = zd[2],
          alpha = 0.85
        )
      }
    }

    text3d(
      p_hi[1] - x_ref,
      p_hi[2] - y_ref,
      p_hi[3] - z_ref + 0.12,
      texts = sprintf("ID %d | %.1f deg | r=%.2f",
                      res$treeID[i], res$tilt_zone_total[i], radius),
      cex = label_cex,
      col = "black"
    )
  }

  axes3d(col = "grey30")
  box3d(col = "grey30")
  mtext3d("X (m)", "x", line = 2)
  mtext3d("Y (m)", "y", line = 2)
  mtext3d("Z (m)", "z", line = 2)
  title3d(main = sprintf("%s | %.0f%% density | seed %d | %d stems",
                         method, 100 * frac, seed_rep, nS), cex = 0.8)

  invisible(res)
}

# Example calls only if needed:
# plot_subsampled_3d("random", frac = 1.0)
# plot_subsampled_3d("random", frac = 0.5, seed_rep = 1)
# plot_subsampled_3d("homogenize", frac = 0.5)
# plot_subsampled_3d("random_per_voxel", frac = 0.3)
# rglwidget()

# -----------------------------------------------------------------------------
# Multiple linear regression on OAT data
# -----------------------------------------------------------------------------

if (exists("oat_df") && nrow(oat_df) > 0L) {
  baseline <- c(
    min_inliers = 80,
    max_inlier_z_gap = 0.5,
    ransac_tol = 0.10,
    min_axis_len = 1.0
  )

  reg <- oat_df
  for (nm in names(baseline)) reg[[nm]] <- baseline[[nm]]
  for (nm in names(baseline)) {
    sel <- reg$param == nm
    reg[[nm]][sel] <- reg$value[sel]
  }

  preds <- c("min_inliers", "max_inlier_z_gap", "ransac_tol", "min_axis_len", "fraction")
  regz <- reg
  regz[preds] <- scale(reg[preds])

  m <- lm(detect_rate ~ min_inliers + max_inlier_z_gap + ransac_tol +
            min_axis_len + fraction, data = regz)
  print(summary(m))

  co <- as.data.frame(summary(m)$coefficients)
  ci <- as.data.frame(confint(m))
  co_df <- data.frame(
    term = rownames(co),
    estimate = co[, 1],
    lo = ci[, 1],
    hi = ci[, 2]
  )
  co_df <- co_df[co_df$term != "(Intercept)", ]
  co_df$sig <- ifelse(co_df$lo > 0 | co_df$hi < 0, "yes", "no")

  p_reg <- ggplot(co_df, aes(estimate, reorder(term, estimate))) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.2, colour = "grey30") +
    geom_point(aes(colour = sig), size = 3) +
    scale_colour_manual(values = c(yes = "#D85A30", no = "#185FA5"),
                        name = "CI excludes 0") +
    labs(
      title = "Multiple linear regression: influence on detection rate",
      subtitle = sprintf("standardized coefficients | R² = %.2f | OAT data (descriptive)",
                         summary(m)$r.squared),
      x = "standardized effect on detect_rate",
      y = NULL
    ) +
    theme_minimal(base_size = 11)

  ggsave(file.path(SUB_DIR, "regression_detectrate.png"), p_reg, width = 8, height = 5, dpi = 150)
  print(p_reg)

  d <- subset(oat_df, param == "min_inliers")
  if (nrow(d) > 1L) {
    fit <- lm(detect_rate ~ value, data = d)

    print(
      ggplot(d, aes(value, detect_rate)) +
        geom_point(alpha = 0.6, colour = "#185FA5") +
        geom_smooth(method = "lm", formula = y ~ x, colour = "#D85A30", se = TRUE) +
        labs(
          title = "Linear regression: min_inliers → detection rate",
          subtitle = sprintf("detect_rate = %.3f %+.4f·min_inliers | R² = %.2f",
                             coef(fit)[1], coef(fit)[2], summary(fit)$r.squared),
          x = "min_inliers",
          y = "Detection rate"
        ) +
        theme_minimal(base_size = 11)
    )
  }
}
