# =============================================================================
# phase6_3b_stemonly_tiled_ransac.R — 6.3b ZWEIG B: OHNE SEGMENTIERUNG
#   1:1 die STEM-ONLY SEQUENTIAL RANSAC-Logik aus
#   project/files_production/phase2d_stem_only_ransac.R (gekacheltes sequentielles
#   RANSAC nach Schnabel et al. 2007), nur mit ALS-Parametern (RANSAC_BASE/GRID).
#   KEINE Einzelbaumsegmentierung, KEIN Treetop noetig.
#   Ziel: das auf UAV erfolgreiche phase2d-Verfahren auf ALS testen.
#   (Der frühere PCA-Voxel-Ansatz scheiterte an der ALS-Duennbesetzung -> ersetzt.)
#   RANSAC-Parametergitter (ALS) mit FELD-RMSE.
# =============================================================================
source("files_production/ALS_2023_680/config_als.R")
source(  "files_production/ALS_2023_680/_ransac_helpers.R")
suppressPackageStartupMessages({ library(lidR); library(terra); library(sf); library(dplyr) })

stopifnot(file.exists(F_NLAS))
nlas <- readLAS(F_NLAS)

# --- Gekacheltes Stem-Only-RANSAC (1:1 phase2d-Logik) ------------------------
# Bodenfilter -> deterministische (X,Y,Z)-Sortierung -> Kachelgitter (params$tile_*)
# -> pro Kachel sequentielles RANSAC: dominante Linie, MIN_AXIS_LEN, Kontinuitaets-
# Check (MAX_INLIER_Z_GAP), Tilt-Plausibilitaet, lokales+globales Anti-Duplikat,
# Zylinder-Entfernung, Akzeptanz nur wenn Stammbasis im INNER-Tile -> Hoehenzonen.
stem_only_detect_tiled <- function(las, params) {
  ls <- lidR::filter_poi(las, Classification != 2L & Z >= params$z_min_stem & Z <= params$z_max_stem)
  if (lidR::npoints(ls) < params$min_inliers) return(empty_res())
  pu  <- as.matrix(ls@data[, c("X","Y","Z")])
  # Deterministische Reihenfolge (maschinenunabhaengige RANSAC-Ziehungen)
  ord <- order(pu[,1], pu[,2], pu[,3]); pts <- pu[ord, , drop = FALSE]

  xr <- range(pts[,1]); yr <- range(pts[,2])
  xb <- seq(xr[1], xr[2] + params$tile_size_m, by = params$tile_size_m)
  yb <- seq(yr[1], yr[2] + params$tile_size_m, by = params$tile_size_m)
  n_tx <- length(xb) - 1L; n_ty <- length(yb) - 1L
  cat(sprintf("   Tiled RANSAC: %.0fx%.0f m Kacheln (Buffer %.1f m) -> %dx%d = %d Kacheln\n",
              params$tile_size_m, params$tile_size_m, params$tile_buffer_m, n_tx, n_ty, n_tx*n_ty))

  stems <- list(); stem_id <- 0L; gbases <- matrix(numeric(0), ncol = 2); n_rej_gap <- 0L
  for (ix in seq_len(n_tx)) for (iy in seq_len(n_ty)) {
    set.seed(params$master_seed + 1000L*ix + iy)     # deterministischer Seed pro Kachel
    x_lo <- xb[ix]; x_hi <- xb[ix+1]; y_lo <- yb[iy]; y_hi <- yb[iy+1]
    mask <- pts[,1] >= x_lo - params$tile_buffer_m & pts[,1] < x_hi + params$tile_buffer_m &
            pts[,2] >= y_lo - params$tile_buffer_m & pts[,2] < y_hi + params$tile_buffer_m
    ti <- which(mask); if (length(ti) < params$min_inliers) next
    tp <- pts[ti, , drop = FALSE]; act <- rep(TRUE, nrow(tp)); tb <- matrix(numeric(0), ncol = 2); nsk <- 0L

    for (k in seq_len(params$max_stems)) {
      rem <- which(act)
      if (length(rem) < params$min_inliers || nsk >= params$max_consec_skips) break
      sub <- tp[rem, , drop = FALSE]
      det <- detect_dominant_line(sub, params$ransac_n_iter, params$ransac_tol, params$max_tilt_deg)
      if (det$n_inliers < params$min_inliers) break
      inl <- sub[det$inliers, , drop = FALSE]
      if (diff(range(inl[,3])) < params$min_axis_len) { act[rem[det$inliers]] <- FALSE; nsk <- nsk+1L; next }
      # Kontinuitaets-Check (Schnabel 2007): verwirft disjunkte Boden+Krone-Cluster
      if (max(diff(sort(inl[,3]))) > params$max_inlier_z_gap) {
        act[rem[det$inliers]] <- FALSE; nsk <- nsk+1L; n_rej_gap <- n_rej_gap+1L; next }
      axis <- refine_axis_lm(inl); cyl <- fit_cyl_radius(inl, det$p1, det$dir)
      if (!is.finite(axis$tilt) || axis$tilt > params$max_tilt_deg) { act[rem[det$inliers]] <- FALSE; nsk <- nsk+1L; next }
      # lokales Anti-Duplikat (in der Kachel)
      too_close <- FALSE
      if (nrow(tb) > 0) {
        dd <- sqrt(rowSums((tb - matrix(c(axis$x_base,axis$y_base), nrow(tb),2,byrow=TRUE))^2))
        if (min(dd) < params$min_stem_dist_xy) too_close <- TRUE
      }
      # Zylinder-basierte Punkt-Entfernung (verhindert Re-Detektion)
      r_remove <- max(cyl$radius_p95 * params$removal_radius_factor, params$removal_radius_min)
      dax <- dist_to_line(sub, c(axis$x_base,axis$y_base,axis$z_base), c(axis$vx,axis$vy,axis$vz))
      act[rem[which(dax < r_remove)]] <- FALSE
      if (too_close) { nsk <- nsk+1L; next }
      # Akzeptanz nur wenn Stammbasis im INNER-Tile (jeder Stamm genau einmal)
      in_inner <- axis$x_base >= x_lo && axis$x_base < x_hi && axis$y_base >= y_lo && axis$y_base < y_hi
      if (!in_inner) { nsk <- 0L; next }
      # globaler Cross-Tile-Dedup
      if (nrow(gbases) > 0) {
        dg <- sqrt(rowSums((gbases - matrix(c(axis$x_base,axis$y_base), nrow(gbases),2,byrow=TRUE))^2))
        if (min(dg) < params$min_stem_dist_xy) { nsk <- 0L; next }
      }
      stem_id <- stem_id + 1L; nsk <- 0L
      tb <- rbind(tb, c(axis$x_base,axis$y_base)); gbases <- rbind(gbases, c(axis$x_base,axis$y_base))
      stems[[stem_id]] <- assemble_stem_row(stem_id, axis, inl, det, cyl, params)
    }
  }
  if (n_rej_gap > 0)
    cat(sprintf("   %d Kandidaten wegen Z-Luecke > %.2f m verworfen (Phantom-Schutz)\n",
                n_rej_gap, params$max_inlier_z_gap))
  if (!length(stems)) return(empty_res()); dplyr::bind_rows(stems)
}

# --- Seed-basiertes LOKALES Stem-RANSAC (Verbesserung gegen Phantom-Achsen) ---
# Problem des gekachelten Verfahrens auf ALS: detect_dominant_line samplet GLOBAL
# in der 30-m-Kachel -> zwei Punkte VERSCHIEDENER Baeume -> Phantom-Linien (die
# "willkuerlichen"/kreuzenden Zylinder im 3D-Plot, uav_r ~ 0). Loesung (erst bei der
# realen Dichte ~115 pts/m^2 anwendbar):
#   1) Stamm-Kandidaten via feinem 0.5-m-Raster + vertikaler Kontinuitaet (Seeds),
#   2) RANSAC NUR im lokalen Korridor je Seed -> beide Sample-Punkte vom selben Stamm,
#   3) SD-gewichtetes Scoring (sd_weight) verwirft lockere Blobs.
# Aufgeteilt in build_ (grid-UNabhaengig: Seeds+Korridore, teuer, EINMAL bauen) und
# fit_ (grid-abhaengig: RANSAC je Korridor + Dedup) -> das Parametergitter baut die
# Korridore nur EINMAL statt 16x. Deterministisch (Seed je Kandidat).

# grid-UNabhaengig: Seeds finden + Korridor-Punktliste je Seed extrahieren (teuer).
build_stem_corridors <- function(las, params) {
  ls <- lidR::filter_poi(las, Classification != 2L & Z >= params$z_min_stem & Z <= params$z_max_stem)
  if (lidR::npoints(ls) < 2L) return(list(seeds = matrix(numeric(0), ncol = 2), corr = list(), wide = NULL))
  P <- as.matrix(ls@data[, c("X","Y","Z")])
  seeds <- stem_seeds_grid(P, cell = params$seed_cell_m,
                           band = c(params$z_min_stem, params$z_max_stem),
                           zbin = params$seed_zbin_m, min_run = params$seed_min_run,
                           anchor_max = params$seed_anchor_bin)   # FIX: Seeds am Boden verankern
  if (!nrow(seeds)) return(list(seeds = seeds, corr = list(), wide = NULL))
  seeds <- seeds[order(seeds[,1], seeds[,2]), , drop = FALSE]         # deterministische Reihenfolge
  af <- isTRUE(params$axis_follow)                                   # (c) 2-Stufen-Korridor?
  Rc <- params$seed_corridor_m                                       # Stufe-1-Korridor (senkrecht)
  Rw <- if (af) params$seed_corridor_wide_m else Rc                  # (c) breitere Nachbarschaft (Stufe 2)
  Rh <- max(Rc, Rw)                                                  # Hash-Zelle = groesserer Radius
  hkey <- paste(floor(P[,1]/Rh), floor(P[,2]/Rh), sep = "_")         # raeumlicher Hash
  hidx <- split(seq_len(nrow(P)), hkey)
  corr <- vector("list", nrow(seeds)); wide <- if (af) vector("list", nrow(seeds)) else NULL
  for (s in seq_len(nrow(seeds))) {
    sx <- seeds[s,1]; sy <- seeds[s,2]
    cxr <- floor(sx/Rh); cyr <- floor(sy/Rh); cand <- integer(0)
    for (ax in (cxr-1L):(cxr+1L)) for (ay in (cyr-1L):(cyr+1L)) {     # 3x3 Nachbarzellen
      g <- hidx[[paste(ax, ay, sep = "_")]]; if (!is.null(g)) cand <- c(cand, g)
    }
    if (!length(cand)) { corr[[s]] <- matrix(numeric(0), ncol = 3)
                         if (af) wide[[s]] <- matrix(numeric(0), ncol = 3); next }
    Pc <- P[cand, , drop = FALSE]; d2 <- (Pc[,1]-sx)^2 + (Pc[,2]-sy)^2
    corr[[s]] <- Pc[d2 <= Rc*Rc, , drop = FALSE]                     # Stufe 1 (senkrecht, wie bisher)
    if (af) wide[[s]] <- Pc[d2 <= Rw*Rw, , drop = FALSE]             # Stufe 2 (breiter, fuer Schlauch)
  }
  list(seeds = seeds, corr = corr, wide = wide)
}

# grid-abhaengig: je Korridor lokales RANSAC (SD-Scoring) + Kontinuitaet + Dedup.
fit_stems_seeded <- function(sc, params) {
  seeds <- sc$seeds; corr <- sc$corr
  if (!length(corr)) return(empty_res())
  ni <- if (!is.null(params$seed_n_iter)) params$seed_n_iter else params$ransac_n_iter
  stems <- list(); stem_id <- 0L; gbases <- matrix(numeric(0), ncol = 2)
  for (s in seq_along(corr)) {
    sx <- seeds[s,1]; sy <- seeds[s,2]
    set.seed(params$master_seed + s)                                 # deterministisch je Seed
    if (nrow(gbases) > 0 &&                                           # Dedup VOR dem Fit (Nachbarseeds)
        min(sqrt((gbases[,1]-sx)^2 + (gbases[,2]-sy)^2)) < params$min_stem_dist_xy) next
    Pc <- corr[[s]]; if (nrow(Pc) < params$min_inliers) next
    det <- detect_dominant_line(Pc, ni, params$ransac_tol, params$max_tilt_deg, sd_weight = params$sd_weight)
    if (det$n_inliers < params$min_inliers) next
    inl <- Pc[det$inliers, , drop = FALSE]
    if (diff(range(inl[,3])) < params$min_axis_len) next
    if (max(diff(sort(inl[,3]))) > params$max_inlier_z_gap) next      # Kontinuitaet (Phantom-Schutz)
    axis <- refine_axis_lm(inl)                                       # Stufe 1: LO-RANSAC (LS ueber Inlier)
    if (!is.finite(axis$tilt) || axis$tilt > params$max_tilt_deg) next
    # (c) Stufe 2: schraeger Schlauch entlang der Achse (nur bei axis_follow=TRUE)
    if (isTRUE(params$axis_follow) && !is.null(sc$wide)) {
      r2 <- axis_follow_refit(sc$wide[[s]], axis, params, ni, diff(range(inl[,3])))
      if (!is.null(r2)) { det <- r2$det; inl <- r2$inl; axis <- r2$axis }
    }
    cyl <- fit_cyl_radius(inl, det$p1, det$dir)
    if (nrow(gbases) > 0 &&                                           # Dedup auf gefitteter Achsenbasis
        min(sqrt((gbases[,1]-axis$x_base)^2 + (gbases[,2]-axis$y_base)^2)) < params$min_stem_dist_xy) next
    stem_id <- stem_id + 1L
    gbases <- rbind(gbases, c(axis$x_base, axis$y_base))
    stems[[stem_id]] <- assemble_stem_row(stem_id, axis, inl, det, cyl, params)
  }
  if (!length(stems)) return(empty_res()); dplyr::bind_rows(stems)
}

# Komfort-Wrapper (Standalone/Final): Korridore bauen + fitten in einem Aufruf.
stem_only_detect_seeded <- function(las, params) {
  sc <- build_stem_corridors(las, params)
  cat(sprintf("   Seeds: %d Kandidaten (Raster %.2f m, Vert.-Kontinuitaet >= %d x %.2f m)\n",
              nrow(sc$seeds), params$seed_cell_m, params$seed_min_run, params$seed_zbin_m))
  fit_stems_seeded(sc, params)
}

# --- Parametergitter: KALIBRIERUNG gegen UAV (bijektiv) + Feld-Check ----------
# UAV-Referenz (894 feldvalidierte Stem-Only-Tilts im Ueberlappungsbereich):
# Hungarian-Matching -> Ueber-Detektion gewinnt NICHT mehr; dazu Detektionsrate.
# Feld (n=5) nur als Zusatz-Spalte.
# FIX (04.11.2026): methodenspezifische Referenz (UAV-Methode B) auf der gemeinsamen Flaeche
# der B-Referenz; vorher fuer beide Zweige der K-Lauf (stem_only) und dessen eigene Bbox.
uav_bb  <- uav_common_bb()
uav_ref <- read_uav_ref(UAV_REF_B_CSV, uav_bb)
if (!nrow(uav_ref)) stop("UAV-Referenz leer: ", UAV_REF_B_CSV)
cat(sprintf("[6.3b] Gitter-Kalibrierung gegen UAV-Methode B (%d Referenzstaemme) ...\n", nrow(uav_ref)))

sc <- build_stem_corridors(nlas, RANSAC_BASE)   # FIX: Seed-Korridore EINMAL bauen (grid-unabhaengig)
cat(sprintf("[6.3b] %d Seed-Korridore gebaut -> Gitter fittet nur noch je Korridor (lokales RANSAC)\n",
            length(sc$corr)))
grid_rows <- list()
for (i in seq_len(nrow(RANSAC_GRID))) {
  p <- RANSAC_BASE; p$ransac_tol <- RANSAC_GRID$ransac_tol[i]; p$min_inliers <- RANSAC_GRID$min_inliers[i]
  p$min_stem_dist_xy <- MIN_STEM_DIST_B; p$min_axis_len <- MIN_AXIS_LEN_B   # FIX: B-spezifisch strenger
  r <- fit_stems_seeded(sc, p)   # FIX: nur RANSAC je gecachtem Korridor
  r <- trim_to_bbox(r, uav_bb)   # FIX: Kragen-Staemme raus -> Metrik auf exakter UAV-Flaeche
  vU <- hungarian_validate(uav_ref, r, VAL_HEIGHT_ZONE, VAL_HEIGHT_ZONE, MATCH_DIST_M)   # gegen UAV
  vF <- validate_against_field(r, FIELD, VAL_HEIGHT_ZONE, MATCH_DIST_M)                   # gegen Feld
  # Praezision + F1: gegen die Ueber-Detektion (RMSE zaehlt nur gematchte Paare, straft
  # 6000 Phantom-Staemme nicht). precision = Anteil der ALS-Staemme, die einen UAV-Baum trafen.
  n_st <- nrow(r); rec <- vU$detect_rate
  prec <- if (n_st > 0) vU$n_match / n_st else NA_real_
  f1   <- if (is.finite(prec) && is.finite(rec) && (prec + rec) > 0) 2*prec*rec/(prec + rec) else NA_real_
  grid_rows[[i]] <- data.frame(
    ransac_tol = p$ransac_tol, min_inliers = p$min_inliers, n_stems = n_st,
    uav_match = vU$n_match, uav_detect_rate = vU$detect_rate,
    uav_precision = round(prec, 3), uav_f1 = round(f1, 3),
    uav_rmse = vU$rmse, uav_bias = vU$bias, uav_r = vU$r,
    field_match = vF$n_match, field_rmse = vF$rmse)
}
grid <- do.call(rbind, grid_rows)
print(grid, row.names = FALSE)
write.csv(grid, file.path(DIRS$segB, "ransac_grid_B.csv"), row.names = FALSE)

# Bester Satz: bestes Praezision/Recall-Gleichgewicht (F1) statt nur min RMSE — sonst
# gewinnt die stark ueber-detektierende Kombi (RMSE zaehlt nur gematchte Paare).
cand <- grid[is.finite(grid$uav_f1) & is.finite(grid$uav_rmse), ]
if (nrow(cand)) {
  best <- cand[which.max(cand$uav_f1), ]
} else {
  best <- grid[which.max(grid$uav_detect_rate), ]        # Fallback: hoechste Detektionsrate
}
p <- RANSAC_BASE; p$ransac_tol <- best$ransac_tol; p$min_inliers <- best$min_inliers
p$min_stem_dist_xy <- MIN_STEM_DIST_B; p$min_axis_len <- MIN_AXIS_LEN_B   # FIX: wie im Gitter
resB <- fit_stems_seeded(sc, p)   # FIX: bester Satz auf gecachte Korridore
resB <- trim_to_bbox(resB, uav_bb)   # FIX: Ergebnis exakt auf UAV-Flaeche (Option B)
write.csv(resB, F_TILT_B, row.names = FALSE)
cat(sprintf("[6.3b] Zweig B final: %d Staemme | tol=%.2f, min_inl=%d | UAV: RMSE=%s deg, Rate=%.2f, Prec=%.2f, F1=%.2f, r=%.2f -> %s\n",
            nrow(resB), best$ransac_tol, best$min_inliers,
            if (is.finite(best$uav_rmse)) sprintf("%.2f", best$uav_rmse) else "NA",
            best$uav_detect_rate, best$uav_precision, best$uav_f1, best$uav_r, F_TILT_B))


# =============================================================================
# G. 3D-PLOT: RANSAC-Achsen/Zylinder als interaktives HTML (wie Phase 2d)
#    Kein treeID an den Punkten -> Zuordnung per Achsnaehe (wie Standalone).
#    Headless-sicher (rgl.useNULL), in tryCatch -> bricht die Pipeline NICHT ab.
# =============================================================================
PLOT_HTML <- file.path(DIRS$segB, "phase6_3b_ransac_cylinders.html")

# Standalone-Wiederholbarkeit: Plot auch nach frischem Start erzeugbar
# (nur config_als.R + _ransac_helpers.R sourcen, dann diesen Block ausfuehren).
if (!exists("resB")) resB <- read.csv(F_TILT_B)
if (!exists("nlas")) nlas <- readLAS(F_NLAS)

if (nrow(resB) == 0) {
  message("[6.3b] Keine Staemme -> kein 3D-Plot.")
} else tryCatch({
  suppressPackageStartupMessages(library(rgl))
  options(rgl.useNULL = TRUE)   # kein Fenster noetig; HTML wird trotzdem erzeugt

  # Stammzonen-Punkte (identisch zum Detektions-Filter in stem_only_detect_tiled)
  las_stems <- filter_poi(nlas, Classification != 2L & Z >= MIN_Z_STEM & Z <= MAX_Z_STEM)

  # Fenster: bei tausenden Staemmen nur einen Ausschnitt zeichnen (HTML renderbar)
  if (!is.null(PLOT_WINDOW_M)) {
    cx <- median(resB$easting, na.rm = TRUE); cy <- median(resB$northing, na.rm = TRUE)
    resB <- resB[is.finite(resB$easting) &
                 abs(resB$easting  - cx) < PLOT_WINDOW_M &
                 abs(resB$northing - cy) < PLOT_WINDOW_M, ]
    las_stems <- clip_rectangle(las_stems, cx - PLOT_WINDOW_M, cy - PLOT_WINDOW_M,
                                           cx + PLOT_WINDOW_M, cy + PLOT_WINDOW_M)
    cat(sprintf("[6.3b] Plot-Fenster %.0fx%.0f m um (%.0f, %.0f): %d Staemme\n",
                2*PLOT_WINDOW_M, 2*PLOT_WINDOW_M, cx, cy, nrow(resB)))
    if (nrow(resB) == 0) stop("keine Staemme im Plot-Fenster (PLOT_WINDOW_M zu klein?)")
  }

  P <- as.matrix(las_stems@data[, c("X","Y","Z")])

  nS <- nrow(resB); set.seed(42)
  cols <- setNames(hsv(seq(0, 1 - 1/nS, length.out = nS), 0.75, 0.85), as.character(resB$treeID))

  # Punkte per Achsnaehe dem naechsten Stamm zuordnen (Umkehr von refine_axis_lm)
  assign_id <- rep(NA_integer_, nrow(P)); best_d <- rep(Inf, nrow(P)); axes <- vector("list", nS)
  for (i in seq_len(nS)) {
    if (!is.finite(resB$tilt_zone_total[i])) next
    r  <- tan(resB$tilt_zone_total[i]*pi/180); az <- resB$azimuth_zone_total[i]*pi/180
    bx <- r*sin(az); by <- r*cos(az); axes[[i]] <- c(bx, by)
    p1 <- c(resB$easting[i], resB$northing[i], 0); dvec <- c(bx, by, 1); dvec <- dvec/sqrt(sum(dvec^2))
    di  <- dist_to_line(P, p1, dvec)
    rad <- max(0.30, 3 * resB$radius_cyl_median[i])
    hit <- di < rad & di < best_d
    assign_id[hit] <- resB$treeID[i]; best_d[hit] <- di[hit]
  }

  x_ref <- mean(P[,1]); y_ref <- mean(P[,2]); z_ref <- min(P[,3])
  pt_col <- rep("grey80", nrow(P)); m <- !is.na(assign_id)
  pt_col[m] <- cols[as.character(assign_id[m])]

  MAX_PLOT_PTS <- 80000L    # Anzeige-Punkte begrenzen -> HTML bleibt oeffenbar (nur Darstellung; Ergebnisse unveraendert)
  si <- if (nrow(P) > MAX_PLOT_PTS) sort(sample.int(nrow(P), MAX_PLOT_PTS)) else seq_len(nrow(P))
  open3d(); par3d(windowRect = c(50, 50, 1400, 900))
  points3d(P[si,1]-x_ref, P[si,2]-y_ref, P[si,3]-z_ref, col = pt_col[si], size = 2)

  for (i in seq_len(nS)) {
    if (is.null(axes[[i]])) next
    bx <- axes[[i]][1]; by <- axes[[i]][2]
    e0 <- resB$easting[i]; n0 <- resB$northing[i]
    zin  <- which(assign_id == resB$treeID[i])
    z_lo <- if (length(zin)) min(P[zin,3]) else MIN_Z_STEM
    z_hi <- if (length(zin)) max(P[zin,3]) else MAX_Z_STEM
    p_lo <- c(e0 + bx*z_lo, n0 + by*z_lo, z_lo)
    p_hi <- c(e0 + bx*z_hi, n0 + by*z_hi, z_hi)
    lines3d(c(p_lo[1],p_hi[1])-x_ref, c(p_lo[2],p_hi[2])-y_ref,
            c(p_lo[3],p_hi[3])-z_ref, col = "black", lwd = 2.5)
    radius <- max(resB$radius_cyl_median[i], 0.05)
    ctr <- matrix(c(p_lo[1]-x_ref,p_lo[2]-y_ref,p_lo[3]-z_ref,
                    p_hi[1]-x_ref,p_hi[2]-y_ref,p_hi[3]-z_ref), nrow = 2, byrow = TRUE)
    cyl <- tryCatch(cylinder3d(ctr, radius = radius, sides = 12, closed = -2), error = function(e) NULL)
    if (!is.null(cyl)) shade3d(cyl, col = cols[as.character(resB$treeID[i])], alpha = 0.35, lit = TRUE)
    for (zd in list(c(1,"gold"), c(2,"darkorange"), c(5,"red"))) {
      zz <- z_lo + as.numeric(zd[1]); if (zz > z_hi + 0.05) next
      spheres3d(e0+bx*zz-x_ref, n0+by*zz-y_ref, zz-z_ref,
                radius = max(radius*1.4, 0.10), col = zd[2], alpha = 0.85)
    }
   # text3d(p_hi[1]-x_ref, p_hi[2]-y_ref, p_hi[3]-z_ref + 0.2,
          # texts = sprintf("ID %s | %.1f deg | r=%.2f m",
                          # resB$treeID[i], resB$tilt_zone_total[i], radius),
          # cex = 0.7, col = "black")
  }
  axes3d(col = "grey30"); box3d(col = "grey30")
  mtext3d("X (m)","x",line=2); mtext3d("Y (m)","y",line=2); mtext3d("Z (m)","z",line=2)
  title3d(main = sprintf("6.3b ALS Stem-Only Tiled RANSAC — %d Staemme", nS), cex = 0.8)

  htmlwidgets::saveWidget(rglwidget(width = 1400, height = 900), PLOT_HTML, selfcontained = TRUE)
  cat(sprintf("[6.3b] 3D-Plot (HTML): %s\n", PLOT_HTML))
}, error = function(e) message("[6.3b] 3D-Plot uebersprungen: ", conditionMessage(e)))
