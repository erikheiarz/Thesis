# =============================================================================
# _ransac_helpers.R — GEMEINSAMER RANSAC-KERN + FELDVALIDIERUNG
#
# Wird von phase6_3a (Segmentierung) UND phase6_3b (Stem-Only Tiled) gesourct.
# IDENTISCHER Fit-Kern -> Zweig A und B sind fair vergleichbar.
# Z ist Höhe über Grund (normalisiert).
# =============================================================================

# senkrechter Abstand aller Punkte zu einer 3D-Linie (p1, Richtung d) -----------
dist_to_line <- function(pts, p1, d) {
  del <- sweep(pts, 2, p1)
  cx <- del[,2]*d[3] - del[,3]*d[2]
  cy <- del[,3]*d[1] - del[,1]*d[3]
  cz <- del[,1]*d[2] - del[,2]*d[1]
  sqrt(cx*cx + cy*cy + cz*cz)
}

# sequenzielles RANSAC: dominanteste (hinreichend vertikale) Linie ---------------
detect_dominant_line <- function(pts, n_iter, tol, max_tilt, sd_weight = 0) {
  n <- nrow(pts); best_score <- -Inf; best_inl <- integer(0); best_p1 <- NULL; best_dir <- NULL
  vmin <- cos(max_tilt * pi/180)
  for (i in seq_len(n_iter)) {
    idx <- sample.int(n, 2)
    p1 <- as.numeric(pts[idx[1],]); p2 <- as.numeric(pts[idx[2],])
    dv <- p2 - p1; dl <- sqrt(sum(dv*dv)); if (dl < 0.5) next
    dv <- dv/dl; if (abs(dv[3]) < vmin) next
    dd <- dist_to_line(pts, p1, dv); inl <- which(dd < tol)
    # Score = Inlier-Anzahl, optional bestraft um die Streuung der Inlier-Abstaende
    # (sd_weight>0): trennt echte, enge Staemme von lockeren Blobs. sd_weight=0 ->
    # reines Anzahl-Maximum = unveraendertes Verhalten (Zweig A ruft ohne sd_weight).
    score <- if (sd_weight > 0 && length(inl) > 1L) length(inl) - sd_weight * sd(dd[inl]) else length(inl)
    if (score > best_score) { best_score <- score; best_inl <- inl; best_p1 <- p1; best_dir <- dv }
  }
  list(p1 = best_p1, dir = best_dir, inliers = best_inl, n_inliers = length(best_inl))
}

# Stamm-Kandidaten (Seeds) via feines XY-Raster + vertikale Kontinuitaet ----------
# Statt global in der Kachel zu sampeln: eine XY-Zelle ist NUR dann Stamm-Kandidat,
# wenn sie im Stammband ueber viele AUFEINANDERFOLGENDE Hoehen-Bins Punkte hat
# (echter Stamm) — im Gegensatz zu Unterwuchs/tiefen Aesten (Punkte in EINER Hoehe).
# Bei ~115 pts/m^2 hat jede Stammsaeule genug Punkte, damit das greift.
# P: Matrix (X,Y,Z, normalisiert). Rueckgabe: Matrix der Kandidaten-XY (Zellmedian).
stem_seeds_grid <- function(P, cell = 0.5, band = c(0.2, 5), zbin = 0.5, min_run = 4L, anchor_max = 1L) {
  min_run <- max(2L, as.integer(min_run))
  inb <- P[,3] >= band[1] & P[,3] <= band[2]
  if (!any(inb)) return(matrix(numeric(0), ncol = 2, dimnames = list(NULL, c("x","y"))))
  Pb  <- P[inb, , drop = FALSE]
  key <- paste(floor(Pb[,1]/cell), floor(Pb[,2]/cell), sep = "_")   # XY-Zellschluessel
  zb  <- floor((Pb[,3] - band[1]) / zbin)                          # Hoehen-Bin je Punkt
  idx <- split(seq_len(nrow(Pb)), key)
  out <- vector("list", length(idx)); m <- 0L
  for (ii in idx) {
    bins <- sort(unique(zb[ii]))
    if (length(bins) < min_run) next
    # Suche einen zusammenhaengenden Lauf >= min_run, der NIEDRIG (am Boden) STARTET:
    # ein Stamm hat Punkte ab dem Boden, ein 3-5 m Ast-Cluster nicht (Start-Bin hoch).
    rs <- bins[1]; rl <- 1L; ok <- FALSE
    for (j in 2:length(bins)) {
      if (bins[j] == bins[j-1] + 1L) { rl <- rl + 1L } else {
        if (rl >= min_run && rs <= anchor_max) { ok <- TRUE; break }
        rs <- bins[j]; rl <- 1L
      }
    }
    if (!ok && rl >= min_run && rs <= anchor_max) ok <- TRUE       # letzter Lauf
    if (ok) { m <- m + 1L; out[[m]] <- c(median(Pb[ii,1]), median(Pb[ii,2])) }
  }
  if (m == 0L) return(matrix(numeric(0), ncol = 2, dimnames = list(NULL, c("x","y"))))
  s <- do.call(rbind, out[seq_len(m)]); colnames(s) <- c("x","y"); s
}

# --- Stamm-Isolierung innerhalb eines Baumsegments --------------------------
# Grenzt die Punkte eines treeID auf jene ein, die plausibel zur Stammoberflaeche
# gehoeren, BEVOR das RANSAC laeuft. Ohne diesen Schritt konkurrieren Kronen- und
# Unterwuchspunkte im Zufallssampling mit den Stammpunkten.
#   "pca"   : 1. Hauptkomponente als Achsennaeherung, alles jenseits max_perp verwerfen
#             (Verfahren der validierten UAV-Pipeline; grob, da Schlauch von 1 m Radius)
#   "voxel" : feines XY-Raster, nur Zellen mit durchgehender vertikaler Belegung ab
#             Boden gelten als Stammsaeule; Punkte im Korridor darum werden behalten
#             (schaerferes Kriterium, aus Zweig B uebernommen)
# Rueckgabe: Zeilenindizes der behaltenen Punkte; integer(0) = kein Stamm gefunden.
isolate_stem_points <- function(pts, mode, iso = STEM_ISO) {
  n <- nrow(pts)
  if (mode == "none" || n < 3L) return(seq_len(n))
  if (mode == "pca") {
    if (n < iso$pca_min_pts) return(seq_len(n))
    ctr <- colMeans(pts); q <- sweep(pts, 2, ctr)
    pc <- tryCatch(prcomp(q, center = FALSE), error = function(e) NULL)
    if (is.null(pc)) return(seq_len(n))
    proj <- as.numeric(q %*% pc$rotation[, 1])
    perp <- sqrt(pmax(0, rowSums(q^2) - proj^2))
    return(which(perp <= iso$pca_max_perp))
  }
  # mode == "voxel": Stammsaeulen ueber vertikale Kontinuitaet suchen
  seeds <- stem_seeds_grid(pts, cell = iso$vox_cell, band = range(pts[,3]),
                           zbin = iso$vox_zbin, min_run = iso$vox_min_run,
                           anchor_max = iso$vox_anchor)
  if (!nrow(seeds)) return(integer(0))          # keine Stammsaeule -> kein Fit
  keep <- rep(FALSE, n); r2 <- iso$vox_corridor^2
  for (s in seq_len(nrow(seeds)))
    keep <- keep | ((pts[,1] - seeds[s,1])^2 + (pts[,2] - seeds[s,2])^2 <= r2)
  which(keep)
}

# Ergebnis-Trim auf eine exakte Bbox (Option B): Verarbeitung laeuft mit Kragen,
# die AUSGEWIESENEN Staemme aber exakt auf der UAV-Flaeche. bb = c(xmin,xmax,ymin,ymax).
trim_to_bbox <- function(res, bb) {
  if (is.null(res) || nrow(res) == 0) return(res)
  keep <- is.finite(res$easting) & is.finite(res$northing) &
          res$easting  >= bb[1] & res$easting  <= bb[2] &
          res$northing >= bb[3] & res$northing <= bb[4]
  res[keep, , drop = FALSE]
}

# (c) Stufe 2 des achsenfolgenden Korridors (nur bei USE_AXIS_FOLLOWING_CORRIDOR):
# Punkte im SCHRAEGEN Schlauch (Lot-Abstand <= axis_tube_r_m) entlang der Stufe-1-Achse
# neu fitten -> volle Stammlaenge, geneigte Staemme unverzerrt (deren Spitze den
# senkrechten Korridor verlaesst). Wird nur uebernommen, wenn die Achse >= so lang wird
# wie in Stufe 1 (span1) -> mehr Hebel. Rueckgabe: list(det,inl,axis) oder NULL.
axis_follow_refit <- function(Pw, axis, params, n_iter, span1) {
  if (is.null(Pw) || nrow(Pw) < params$min_inliers) return(NULL)
  dperp <- dist_to_line(Pw, c(axis$x_base, axis$y_base, axis$z_base),
                            c(axis$vx, axis$vy, axis$vz))
  Pt <- Pw[dperp <= params$axis_tube_r_m, , drop = FALSE]
  if (nrow(Pt) < params$min_inliers) return(NULL)
  det2 <- detect_dominant_line(Pt, n_iter, params$ransac_tol, params$max_tilt_deg, sd_weight = params$sd_weight)
  if (det2$n_inliers < params$min_inliers) return(NULL)
  inl2 <- Pt[det2$inliers, , drop = FALSE]
  span2 <- diff(range(inl2[,3]))
  if (span2 < params$min_axis_len || span2 < span1) return(NULL)     # nur wenn >= so lang wie Stufe 1
  if (max(diff(sort(inl2[,3]))) > params$max_inlier_z_gap) return(NULL)
  ax2 <- refine_axis_lm(inl2)
  if (!is.finite(ax2$tilt) || ax2$tilt > params$max_tilt_deg) return(NULL)
  list(det = det2, inl = inl2, axis = ax2)
}

# Achsen-Refinement via LM (X~Z, Y~Z) + Tilt/Azimut ------------------------------
refine_axis_lm <- function(pts) {
  df <- as.data.frame(pts); names(df) <- c("X","Y","Z")
  fx <- lm(X ~ Z, df); fy <- lm(Y ~ Z, df)
  ax <- coef(fx)[1]; bx <- coef(fx)[2]; ay <- coef(fy)[1]; by <- coef(fy)[2]
  z_base <- min(df$Z); z_top <- max(df$Z); dz <- z_top - z_base
  dx_ <- bx*dz; dy_ <- by*dz; vlen <- sqrt(dx_^2 + dy_^2 + dz^2)
  list(z_base = z_base, z_top = z_top,
       x_base = ax + bx*z_base, y_base = ay + by*z_base,
       vx = dx_/vlen, vy = dy_/vlen, vz = dz/vlen,
       easting = ax + bx*0, northing = ay + by*0,
       tilt = atan(sqrt(bx^2 + by^2))*180/pi,
       azimuth = (atan2(bx, by)*180/pi) %% 360)
}

fit_cyl_radius <- function(pts, p1, dir) {
  dd <- dist_to_line(pts, p1, dir)
  list(radius_median = median(dd), radius_p95 = quantile(dd, 0.95, names = FALSE))
}

# Tilt/Azimut je Höhenzone (adaptiv über z_base) ---------------------------------
fit_zone <- function(pts, z_base, zone_h, fail = 5L, low = 10L) {
  z_lim <- if (is.na(zone_h)) max(pts[,3]) else (z_base + zone_h)
  pz <- pts[pts[,3] >= z_base & pts[,3] <= z_lim, , drop = FALSE]; n <- nrow(pz)
  if (n < fail) return(list(tilt = NA_real_, az = NA_real_, n = n, quality = "fail"))
  df <- as.data.frame(pz); names(df) <- c("X","Y","Z")
  fx <- tryCatch(lm(X~Z, df), error = function(e) NULL)
  fy <- tryCatch(lm(Y~Z, df), error = function(e) NULL)
  if (is.null(fx) || is.null(fy)) return(list(tilt = NA_real_, az = NA_real_, n = n, quality = "fail"))
  bx <- coef(fx)[2]; by <- coef(fy)[2]
  if (!is.finite(bx) || !is.finite(by)) return(list(tilt = NA_real_, az = NA_real_, n = n, quality = "fail"))
  list(tilt = atan(sqrt(bx^2 + by^2))*180/pi, az = (atan2(bx, by)*180/pi) %% 360,
       n = n, quality = if (n < low) "low" else "ok")
}

# leere Ergebnis-Tabelle (einheitliches Schema beider Zweige) --------------------
empty_res <- function() data.frame(
  treeID = integer(0), easting = numeric(0), northing = numeric(0),
  tilt_zone_1m = numeric(0), tilt_zone_2m = numeric(0), tilt_zone_5m = numeric(0),
  tilt_zone_total = numeric(0), azimuth_zone_total = numeric(0),
  n_inliers = integer(0), radius_cyl_median = numeric(0),
  fit_quality = character(0))

# eine Ergebniszeile aus Inliern zusammenbauen (Höhenzonen + Qualität) -----------
assemble_stem_row <- function(id, axis, inl, det, cyl, params) {
  hz <- params$height_zones
  z1 <- fit_zone(inl, axis$z_base, hz$zone_1m,    params$fail_threshold, params$low_quality_threshold)
  z2 <- fit_zone(inl, axis$z_base, hz$zone_2m,    params$fail_threshold, params$low_quality_threshold)
  z5 <- fit_zone(inl, axis$z_base, hz$zone_5m,    params$fail_threshold, params$low_quality_threshold)
  zT <- fit_zone(inl, axis$z_base, hz$zone_total, params$fail_threshold, params$low_quality_threshold)
  data.frame(treeID = id, easting = axis$easting, northing = axis$northing,
             tilt_zone_1m = z1$tilt, tilt_zone_2m = z2$tilt,
             tilt_zone_5m = z5$tilt, tilt_zone_total = zT$tilt,
             azimuth_zone_total = zT$az,
             n_inliers = det$n_inliers, radius_cyl_median = cyl$radius_median,
             fit_quality = zT$quality)
}

# --- Nächster-Nachbar-Match zweier Tabellen (RMSE einer Zielspalte) ------------
# ref/res: data.frame mit easting/northing + Wertspalten. Für jeden ref-Punkt den
# nächsten res-Punkt (<= max_dist) suchen; Metriken auf ref_val vs res_val.
nn_validate <- function(ref, res, ref_val, res_val, max_dist = 2.0) {
  na_row <- data.frame(n_match = 0L, rmse = NA_real_, bias = NA_real_,
                       mae = NA_real_, r = NA_real_)
  if (is.null(res) || nrow(res) == 0 || nrow(ref) == 0) return(na_row)
  ok_res <- is.finite(res[[res_val]]) & is.finite(res$easting) & is.finite(res$northing)
  res <- res[ok_res, , drop = FALSE]; if (nrow(res) == 0) return(na_row)
  d <- sqrt(outer(ref$easting, res$easting, `-`)^2 +
            outer(ref$northing, res$northing, `-`)^2)
  nn   <- apply(d, 1, which.min)
  dmin <- apply(d, 1, min)
  ok   <- dmin <= max_dist & is.finite(ref[[ref_val]])
  if (!any(ok)) return(na_row)
  a <- res[[res_val]][nn][ok]; b <- ref[[ref_val]][ok]
  diff <- a - b
  data.frame(n_match = sum(ok),
             rmse = round(sqrt(mean(diff^2)), 2),
             bias = round(mean(diff), 2),
             mae  = round(mean(abs(diff)), 2),
             r    = round(suppressWarnings(stats::cor(a, b)), 2))
}

# Bequemer Wrapper: Detektion gegen Feld (FIELD$tilt_field) ----------------------
validate_against_field <- function(res, field_df, zone, max_dist = 2.0) {
  nn_validate(field_df, res, ref_val = "tilt_field", res_val = zone, max_dist = max_dist)
}

# --- Bijektives Hungarian-Matching + Detektionsrate + Tilt-RMSE ----------------
# Gegen eine DICHTE Referenz (z.B. 894 UAV-Staemme). Jeder Referenzbaum bekommt
# GENAU einen Detektionsstamm -> Ueber-Detektion kann die Metrik NICHT mehr spielen.
# Rueckgabe: n_ref, n_det, n_match, detect_rate (=n_match/n_ref), rmse, bias, mae, r.
hungarian_validate <- function(ref, res, ref_val, res_val, max_dist = 2.0) {
  na_row <- data.frame(n_ref = 0L, n_det = 0L, n_match = 0L, detect_rate = 0,
                       rmse = NA_real_, bias = NA_real_, mae = NA_real_, r = NA_real_)
  if (is.null(res) || !nrow(res) || !nrow(ref)) return(na_row)
  if (!requireNamespace("clue", quietly = TRUE))
    stop("Paket 'clue' noetig fuer hungarian_validate (install.packages('clue')).")
  ref <- ref[is.finite(ref[[ref_val]]) & is.finite(ref$easting) & is.finite(ref$northing), , drop = FALSE]
  res <- res[is.finite(res[[res_val]]) & is.finite(res$easting) & is.finite(res$northing), , drop = FALSE]
  n_det <- nrow(res); na_row$n_ref <- nrow(ref); na_row$n_det <- n_det
  if (!nrow(ref) || !n_det) return(na_row)

  # Vorfilter: nur Detektionen <= max_dist um IRGENDEINEN Referenzbaum (koennen
  # sonst nie matchen) -> haelt die Kostenmatrix / solve_LSAP klein.
  near <- vapply(seq_len(n_det), function(j)
    any((ref$easting - res$easting[j])^2 + (ref$northing - res$northing[j])^2 <= max_dist^2),
    logical(1))
  res <- res[near, , drop = FALSE]
  if (!nrow(res)) return(na_row)

  cost <- sqrt(outer(ref$easting, res$easting, `-`)^2 + outer(ref$northing, res$northing, `-`)^2)
  nr <- nrow(cost); nc <- ncol(cost)
  if (nr <= nc) { asg <- as.integer(clue::solve_LSAP(cost));    pr <- seq_len(nr); pc <- asg }
  else          { asg <- as.integer(clue::solve_LSAP(t(cost))); pc <- seq_len(nc); pr <- asg }
  dpair <- cost[cbind(pr, pc)]
  ok <- dpair <= max_dist
  if (!any(ok)) return(na_row)
  a <- res[[res_val]][pc[ok]]; b <- ref[[ref_val]][pr[ok]]; diff <- a - b
  data.frame(n_ref = nr, n_det = n_det, n_match = sum(ok),
             detect_rate = round(sum(ok) / nr, 3),
             rmse = round(sqrt(mean(diff^2)), 2), bias = round(mean(diff), 2),
             mae  = round(mean(abs(diff)), 2),
             r    = round(suppressWarnings(stats::cor(a, b)), 2))
}
