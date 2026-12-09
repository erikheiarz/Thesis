# =============================================================================
# phase6_3a_segmentation_ransac.R — 6.3a ZWEIG A: MIT EINZELBAUMSEGMENTIERUNG
#   (spiegelt Phase 2 + 3/4)
#   1) Algorithmenvergleich Dalponte/Li2012/Silva/Watershed (n_trees)
#   2) Endlauf mit SEG_ALGO_FINAL -> RANSAC-Zylinderfit PRO treeID
#   3) RANSAC-Parametergitter (ALS: min_inliers ↓) mit FELD-RMSE -> beste Params
# =============================================================================
source("files_production/ALS_2025_680/config_als.R")
source("files_production/ALS_2025_680/_ransac_helpers.R")
suppressPackageStartupMessages({ library(lidR); library(terra); library(sf); library(dplyr) })
 
stopifnot(file.exists(F_NLAS), file.exists(F_CHM), file.exists(F_TTOPS))
nlas  <- readLAS(F_NLAS)
chm   <- terra::rast(F_CHM)
ttops <- sf::st_read(F_TTOPS, quiet = TRUE)

# --- Segmentierungs-Algorithmus ----------------------------------------------
seg_one <- function(a) switch(a,
  dalponte  = segment_trees(nlas, dalponte2016(chm, ttops,
                 th_tree = DALPONTE_PARAMS$th_tree, th_seed = DALPONTE_PARAMS$th_seed,
                 th_cr = DALPONTE_PARAMS$th_cr, max_cr = DALPONTE_PARAMS$max_cr)),
  li2012    = segment_trees(filter_poi(nlas, Classification != 2L),
                 li2012(dt1 = LI2012_PARAMS$dt1, dt2 = LI2012_PARAMS$dt2, Zu = LI2012_PARAMS$Zu,
                        R = LI2012_PARAMS$R, hmin = LI2012_PARAMS$hmin, speed_up = LI2012_PARAMS$speed_up)),
  silva     = segment_trees(nlas, silva2016(chm, ttops,
                 max_cr_factor = SILVA_PARAMS$max_cr_factor, exclusion = SILVA_PARAMS$exclusion)),
  # WICHTIG: lidR:: explizit! terra exportiert ebenfalls watershed() und maskiert
  # lidR::watershed, weil terra NACH lidR geladen wird. Ohne Praefix landet th_tree
  # in einem terra-Schreibaufruf -> "[write] unknown option(s): th_tree".
  # Das war der wahre Grund, warum Watershed bisher immer fehlschlug (NICHT EBImage).
  watershed = segment_trees(nlas, lidR::watershed(chm, th_tree = WATERSHED_TH)),
  stop("Unbekannter Segmentierungs-Algo"))


#SEG Algos alle speichern im Output ordner.#
#GENERELL JEDEN SCHRITT IM OUTPUT ORDNER SPEICHERN; SODASS ER DANN WIEDER ABGERUFEN WERDEN KANN OHNE ALLES NEU DURCHLAUFEN ZU LASSEN


#library(lidR)
#library(rgl)

# Li2012-Segmentierung aus deiner Funktion ausführen
#las_li2012 <- seg_one("li2012")


# Algorithmenvergleich (teuer wegen Li2012, ~35 min) — bei Variantenlaeufen
# ueberspringbar via RUN_SEG_COMPARISON = FALSE; das Ergebnis ist dokumentiert.
if (isTRUE(RUN_SEG_COMPARISON)) {
cat("[6.3a] Algorithmenvergleich (n_trees) ...\n")
seg_rows <- list()
for (a in SEG_ALGOS) {
  s  <- tryCatch(seg_one(a), error = function(e) { cat("  ", a, "Fehler:", conditionMessage(e), "\n"); NULL })
  nt <- if (is.null(s)) NA_integer_ else length(unique(s@data$treeID[!is.na(s@data$treeID)]))
  seg_rows[[length(seg_rows)+1]] <- data.frame(algo = a, n_trees = nt)
  cat(sprintf("   %-9s -> %s Baeume\n", a, nt))
}
write.csv(do.call(rbind, seg_rows), file.path(DIRS$segA, "segmentation_algo_comparison.csv"), row.names = FALSE)
} else cat("[6.3a] Algorithmenvergleich uebersprungen (RUN_SEG_COMPARISON = FALSE)\n")

# --- Endlauf-Segmentierung + Stammzone ---------------------------------------
seg <- seg_one(SEG_ALGO_FINAL)
seg_stem <- filter_poi(seg, Classification != 2L & Z >= MIN_Z_STEM & Z <= MAX_Z_STEM)
cat(sprintf("[6.3a] Segmentierung final = %s | %d treeIDs in Stammzone\n",
            SEG_ALGO_FINAL, length(unique(seg_stem@data$treeID[!is.na(seg_stem@data$treeID)]))))

# --- RANSAC-Zylinderfit PRO treeID -------------------------------------------
fit_segmented <- function(las_seg, params) {
  d <- las_seg@data; tid <- d$treeID
  ids <- sort(unique(tid[!is.na(tid) & tid > 0]))
  out <- list()
  for (id in ids) {
    sel <- which(tid == id & d$Classification != 2L & d$Z >= params$z_min_stem & d$Z <= params$z_max_stem)
    if (length(sel) < params$min_inliers) next
    pts <- as.matrix(d[sel, c("X","Y","Z")])
    # Stamm-Isolierung vor dem Fit (Hebel USE_STEM_ISOLATION; "none" = unveraendert)
    if (USE_STEM_ISOLATION != "none") {
      ki <- isolate_stem_points(pts, USE_STEM_ISOLATION)
      if (length(ki) < params$min_inliers) next
      pts <- pts[ki, , drop = FALSE]
    }
    det <- detect_dominant_line(pts, params$ransac_n_iter, params$ransac_tol, params$max_tilt_deg)
    if (det$n_inliers < params$min_inliers) next
    inl <- pts[det$inliers, , drop = FALSE]
    if (diff(range(inl[,3])) < params$min_axis_len) next
    # Kontinuitaet wie in Zweig B (6.3b) und wie die Lueckenregel von Methode A auf UAV:
    # Inlier mit senkrechter Luecke > max_inlier_z_gap (config_als.R, 0.5 m) verwerfen
    if (max(diff(sort(inl[,3]))) > params$max_inlier_z_gap) next
    axis <- refine_axis_lm(inl); if (!is.finite(axis$tilt) || axis$tilt > params$max_tilt_deg) next
    cyl <- fit_cyl_radius(inl, det$p1, det$dir)
    out[[length(out)+1]] <- assemble_stem_row(id, axis, inl, det, cyl, params)
  }
  if (!length(out)) return(empty_res()); dplyr::bind_rows(out)
}

# --- Parametergitter: KALIBRIERUNG gegen UAV (bijektiv) + Feld-Check ----------
# Identisch zu 6_3b: gegen die 894 UAV-Stämme (Hungarian) kalibrieren; Feld (n=5,
# S2 liegt im UAV-Bereich) nur als Zusatz-Spalte. -> fairer A-vs-B-Vergleich.
# FIX (04.11.2026): methodenspezifische Referenz (UAV-Methode A) auf der gemeinsamen Flaeche
# der B-Referenz; vorher fuer beide Zweige der K-Lauf (stem_only) und dessen eigene Bbox.
uav_bb  <- uav_common_bb()
uav_ref <- read_uav_ref(UAV_REF_A_CSV, uav_bb)
if (!nrow(uav_ref)) stop("UAV-Referenz leer: ", UAV_REF_A_CSV)
cat(sprintf("[6.3a] Gitter-Kalibrierung gegen UAV-Methode A (%d Referenzstaemme) ...\n", nrow(uav_ref)))

grid_rows <- list()
for (i in seq_len(nrow(RANSAC_GRID))) {
  p <- RANSAC_BASE; p$ransac_tol <- RANSAC_GRID$ransac_tol[i]; p$min_inliers <- RANSAC_GRID$min_inliers[i]
  set.seed(MASTER_SEED); r <- fit_segmented(seg_stem, p)
  r <- trim_to_bbox(r, uav_bb)   # FIX: Kragen-Staemme raus -> Metrik auf exakter UAV-Flaeche
  vU <- hungarian_validate(uav_ref, r, VAL_HEIGHT_ZONE, VAL_HEIGHT_ZONE, MATCH_DIST_M)   # gegen UAV
  vF <- validate_against_field(r, FIELD, VAL_HEIGHT_ZONE, MATCH_DIST_M)                   # gegen Feld
  cat(sprintf("   [%02d/%d] tol=%.2f min_inl=%2d -> %4d Staemme | UAV-RMSE %s\n",
              i, nrow(RANSAC_GRID), p$ransac_tol, p$min_inliers, nrow(r),
              if (is.finite(vU$rmse)) sprintf("%.2f", vU$rmse) else "NA"))
  grid_rows[[i]] <- data.frame(
    ransac_tol = p$ransac_tol, min_inliers = p$min_inliers, n_stems = nrow(r),
    uav_match = vU$n_match, uav_detect_rate = vU$detect_rate, uav_rmse = vU$rmse,
    uav_bias = vU$bias, uav_r = vU$r,
    field_match = vF$n_match, field_rmse = vF$rmse)
}
grid <- do.call(rbind, grid_rows)
print(grid, row.names = FALSE)
write.csv(grid, file.path(DIRS$segA, "ransac_grid_A.csv"), row.names = FALSE)

# Bester Satz: kleinster UAV-RMSE unter Kombis mit ausreichender Detektionsrate
cand <- grid[is.finite(grid$uav_rmse) & grid$uav_detect_rate >= DETECT_RATE_MIN, ]
if (nrow(cand)) {
  best <- cand[which.min(cand$uav_rmse), ]
} else {
  best <- grid[which.max(grid$uav_detect_rate), ]        # Fallback: hoechste Detektionsrate
}
p <- RANSAC_BASE; p$ransac_tol <- best$ransac_tol; p$min_inliers <- best$min_inliers
set.seed(MASTER_SEED); resA <- fit_segmented(seg_stem, p)
resA <- trim_to_bbox(resA, uav_bb)   # FIX: Ergebnis exakt auf UAV-Flaeche (Option B)
write.csv(resA, F_TILT_A, row.names = FALSE)
cat(sprintf("[6.3a] Zweig A final: %d Staemme | tol=%.2f, min_inl=%d | UAV: RMSE=%s deg, Rate=%.2f -> %s\n",
            nrow(resA), best$ransac_tol, best$min_inliers,
            if (is.finite(best$uav_rmse)) sprintf("%.2f", best$uav_rmse) else "NA",
            best$uav_detect_rate, F_TILT_A))


# =============================================================================
# G. 3D-PLOT: RANSAC-Zylinder als interaktives HTML (wie Phase 2d)
#    Punkte nach treeID gefaerbt + schwarze Achse + Zylindermesh + Hoehenzonen-
#    Kugeln (1 m gelb / 2 m orange / 5 m rot) + Label. Headless-sicher (rgl.useNULL),
#    in tryCatch -> ein rgl-Problem bricht die Pipeline NICHT ab.
# =============================================================================
PLOT_HTML <- file.path(DIRS$segA, "phase6_3a_ransac_cylinders.html")

# Standalone: resA aus CSV laden falls nicht im Workspace. (seg_stem entsteht nur
# im vollen 6.3a-Lauf; fehlt es, faengt der tryCatch das ab -> Plot uebersprungen.)
if (!exists("resA")) resA <- read.csv(F_TILT_A)

if (nrow(resA) == 0) {
  message("[6.3a] Keine Staemme -> kein 3D-Plot.")
} else tryCatch({
  suppressPackageStartupMessages(library(rgl))
  options(rgl.useNULL = TRUE)   # kein Fenster noetig; HTML wird trotzdem erzeugt

  # Stammzonen-Punkte (dieselbe Basis wie fit_segmented) + treeID
  d    <- seg_stem@data
  keep <- !is.na(d$treeID) & d$Classification != 2L & d$Z >= MIN_Z_STEM & d$Z <= MAX_Z_STEM
  P    <- as.matrix(d[keep, c("X","Y","Z")]); tid <- d$treeID[keep]

  # Fenster: bei tausenden Staemmen nur einen Ausschnitt zeichnen (HTML renderbar)
  if (!is.null(PLOT_WINDOW_M)) {
    cx <- median(resA$easting, na.rm = TRUE); cy <- median(resA$northing, na.rm = TRUE)
    resA <- resA[is.finite(resA$easting) &
                 abs(resA$easting  - cx) < PLOT_WINDOW_M &
                 abs(resA$northing - cy) < PLOT_WINDOW_M, ]
    inwin <- abs(P[,1] - cx) < PLOT_WINDOW_M & abs(P[,2] - cy) < PLOT_WINDOW_M
    P <- P[inwin, , drop = FALSE]; tid <- tid[inwin]
    cat(sprintf("[6.3a] Plot-Fenster %.0fx%.0f m um (%.0f, %.0f): %d Staemme\n",
                2*PLOT_WINDOW_M, 2*PLOT_WINDOW_M, cx, cy, nrow(resA)))
    if (nrow(resA) == 0) stop("keine Staemme im Plot-Fenster (PLOT_WINDOW_M zu klein?)")
  }

  # lokales Koordinatensystem (rgl mag keine grossen UTM-Zahlen)
  x_ref <- mean(P[,1]); y_ref <- mean(P[,2]); z_ref <- min(P[,3])
  nS <- nrow(resA); set.seed(42)
  cols <- setNames(hsv(seq(0, 1 - 1/nS, length.out = nS), 0.75, 0.85), as.character(resA$treeID))
  pt_col <- rep("grey80", nrow(P))
  m <- as.character(tid) %in% names(cols); pt_col[m] <- cols[as.character(tid[m])]

  open3d(); par3d(windowRect = c(50, 50, 1400, 900))
  points3d(P[,1]-x_ref, P[,2]-y_ref, P[,3]-z_ref, col = pt_col, size = 2)

  for (i in seq_len(nS)) {
    if (!is.finite(resA$tilt_zone_total[i])) next
    e0 <- resA$easting[i]; n0 <- resA$northing[i]
    r  <- tan(resA$tilt_zone_total[i]*pi/180); az <- resA$azimuth_zone_total[i]*pi/180
    bx <- r*sin(az); by <- r*cos(az)                 # Umkehr von refine_axis_lm
    zin  <- which(tid == resA$treeID[i])
    z_lo <- if (length(zin)) min(P[zin,3]) else MIN_Z_STEM
    z_hi <- if (length(zin)) max(P[zin,3]) else MAX_Z_STEM
    p_lo <- c(e0 + bx*z_lo, n0 + by*z_lo, z_lo)
    p_hi <- c(e0 + bx*z_hi, n0 + by*z_hi, z_hi)
    # schwarze RANSAC-Achse
    lines3d(c(p_lo[1],p_hi[1])-x_ref, c(p_lo[2],p_hi[2])-y_ref,
            c(p_lo[3],p_hi[3])-z_ref, col = "black", lwd = 2.5)
    # Zylindermesh (radius_cyl_median)
    radius <- max(resA$radius_cyl_median[i], 0.05)
    ctr <- matrix(c(p_lo[1]-x_ref,p_lo[2]-y_ref,p_lo[3]-z_ref,
                    p_hi[1]-x_ref,p_hi[2]-y_ref,p_hi[3]-z_ref), nrow = 2, byrow = TRUE)
    cyl <- tryCatch(cylinder3d(ctr, radius = radius, sides = 12, closed = -2), error = function(e) NULL)
    if (!is.null(cyl)) shade3d(cyl, col = cols[as.character(resA$treeID[i])], alpha = 0.35, lit = TRUE)
    # Hoehenzonen-Kugeln
    for (zd in list(c(1,"gold"), c(2,"darkorange"), c(5,"red"))) {
      zz <- z_lo + as.numeric(zd[1]); if (zz > z_hi + 0.05) next
      spheres3d(e0+bx*zz-x_ref, n0+by*zz-y_ref, zz-z_ref,
                radius = max(radius*1.4, 0.10), col = zd[2], alpha = 0.85)
    }
    # --- Label (DEAKTIVIERT) ---------------------------------------------------
    # text3d ist bei vielen Staemmen (hier ~1400+) der Groessen-Treiber im HTML:
    # jedes Label wird als eigenes Sprite/Textur-Objekt eingebettet.
    # Bei wenigen Staemmen (oder gefilterter Auswahl) einfach wieder einkommentieren.
    # text3d(p_hi[1]-x_ref, p_hi[2]-y_ref, p_hi[3]-z_ref + 0.2,
    #        texts = sprintf("ID %s | %.1f deg | r=%.2f m",
    #                        resA$treeID[i], resA$tilt_zone_total[i], radius),
    #        cex = 0.7, col = "black")
  }
  axes3d(col = "grey30"); box3d(col = "grey30")
  mtext3d("X (m)","x",line=2); mtext3d("Y (m)","y",line=2); mtext3d("Z (m)","z",line=2)
  title3d(main = sprintf("6.3a ALS RANSAC-Zylinder (%s) — %d Staemme", SEG_ALGO_FINAL, nS), cex = 0.8)

  # selfcontained braucht pandoc; ohne pandoc auf Begleitordner ausweichen,
  # statt den Plot ganz zu verlieren (gleiches Verhalten wie im NCut-Zweig).
  w <- rglwidget(width = 1400, height = 900)
  sc <- tryCatch({ htmlwidgets::saveWidget(w, PLOT_HTML, selfcontained = TRUE); TRUE },
                 error = function(e) { htmlwidgets::saveWidget(w, PLOT_HTML, selfcontained = FALSE); FALSE })
  cat(sprintf("[6.3a] 3D-Plot (HTML): %s %s\n", PLOT_HTML,
              if (sc) "(eigenstaendig)" else "(+ _files-Ordner noetig)"))
}, error = function(e) message("[6.3a] 3D-Plot uebersprungen: ", conditionMessage(e)))



# =============================================================================
# H. OPTIONAL: NCut-VERFEINERUNG (Stufe 3 nach Reitberger et al. 2009)
#    Laeuft NUR bei USE_NCUT_SEGMENTATION == TRUE. Der klassische Zweig oben
#    bleibt davon vollstaendig unberuehrt (eigener Ordner DIRS$segA_ncut).
#
#    Prinzip: dieselben Grobsegmente (seg_stem), derselbe RANSAC-Fit-Kernel
#    (fit_segmented), dasselbe Parametergitter — GEAENDERT WIRD NUR DIE
#    GRUPPIERUNG der Punkte. Damit misst der Vergleich ausschliesslich den
#    Effekt der feineren Segmentierung.
#
#    Vorwissen (Stufe 2) = ALS-Stammpositionen aus Zweig B. UAV-/Felddaten
#    fliessen NICHT ein, sie bleiben unabhaengige Validierung.
# =============================================================================
if (isTRUE(USE_NCUT_SEGMENTATION)) {
  source("files_production/ALS_2025_680/_ncut_segmentation.R")
  dir.create(DIRS$segA_ncut, recursive = TRUE, showWarnings = FALSE)
  cat("\n[6.3a-NCut] Starte NCut-Verfeinerung ...\n")

  # --- Stufe 2: Stamm-Vorwissen aus Zweig B (gefiltert, nur ALS-intern) -----
  stems_prior <- NULL
  if (file.exists(F_TILT_B)) {
    sp <- read.csv(F_TILT_B)
    if (NCUT_PRIOR_QUANTILE > 0 && "n_inliers" %in% names(sp))
      sp <- sp[sp$n_inliers >= quantile(sp$n_inliers, NCUT_PRIOR_QUANTILE, na.rm = TRUE), ]
    stems_prior <- sp[is.finite(sp$easting) & is.finite(sp$northing), c("easting","northing")]
    cat(sprintf("[6.3a-NCut] Vorwissen: %d ALS-Stammpositionen (Quantil-Filter %.2f)\n",
                nrow(stems_prior), NCUT_PRIOR_QUANTILE))
  } else cat("[6.3a-NCut] Kein Zweig-B-Ergebnis gefunden -> NCut laeuft ohne Vorwissen.\n")

  # --- Stufe 3: Segmente im Voxelraum aufspalten ---------------------------
  nc <- ncut_refine_las(seg_stem, stems_prior, NCUT_PARAMS)
  write.csv(nc$stats, file.path(DIRS$segA_ncut, "ncut_split_stats.csv"), row.names = FALSE)
  seg_stem_ncut <- seg_stem
  seg_stem_ncut@data$treeID <- nc$treeID

  # --- Gitter + Fit: identisch zum klassischen Zweig ------------------------
  grid_rows_nc <- list()
  for (i in seq_len(nrow(RANSAC_GRID))) {
    p <- RANSAC_BASE; p$ransac_tol <- RANSAC_GRID$ransac_tol[i]; p$min_inliers <- RANSAC_GRID$min_inliers[i]
    set.seed(MASTER_SEED); r <- fit_segmented(seg_stem_ncut, p)
    r <- trim_to_bbox(r, uav_bb)
    vU <- hungarian_validate(uav_ref, r, VAL_HEIGHT_ZONE, VAL_HEIGHT_ZONE, MATCH_DIST_M)
    vF <- validate_against_field(r, FIELD, VAL_HEIGHT_ZONE, MATCH_DIST_M)
    cat(sprintf("   [NCut %02d/%d] tol=%.2f min_inl=%2d -> %4d Staemme | UAV-RMSE %s\n",
                i, nrow(RANSAC_GRID), p$ransac_tol, p$min_inliers, nrow(r),
                if (is.finite(vU$rmse)) sprintf("%.2f", vU$rmse) else "NA"))
    grid_rows_nc[[i]] <- data.frame(
      ransac_tol = p$ransac_tol, min_inliers = p$min_inliers, n_stems = nrow(r),
      uav_match = vU$n_match, uav_detect_rate = vU$detect_rate, uav_rmse = vU$rmse,
      uav_bias = vU$bias, uav_r = vU$r, field_match = vF$n_match, field_rmse = vF$rmse)
  }
  grid_nc <- do.call(rbind, grid_rows_nc)
  write.csv(grid_nc, file.path(DIRS$segA_ncut, "ransac_grid_A_ncut.csv"), row.names = FALSE)

  cand_nc <- grid_nc[is.finite(grid_nc$uav_rmse) & grid_nc$uav_detect_rate >= DETECT_RATE_MIN, ]
  best_nc <- if (nrow(cand_nc)) cand_nc[which.min(cand_nc$uav_rmse), ] else grid_nc[which.max(grid_nc$uav_detect_rate), ]
  p <- RANSAC_BASE; p$ransac_tol <- best_nc$ransac_tol; p$min_inliers <- best_nc$min_inliers
  set.seed(MASTER_SEED); resA_nc <- trim_to_bbox(fit_segmented(seg_stem_ncut, p), uav_bb)
  F_TILT_A_NCUT <- file.path(DIRS$segA_ncut, "tilt_A_ncut.csv")
  write.csv(resA_nc, F_TILT_A_NCUT, row.names = FALSE)

  # --- Direktvergleich klassisch vs. NCut ----------------------------------
  n_orig <- length(unique(seg_stem@data$treeID[!is.na(seg_stem@data$treeID)]))
  n_ncut <- length(unique(nc$treeID[!is.na(nc$treeID)]))
  # FIX: resA wurde vom 3D-Plot-Block oben auf das Plot-Fenster zugeschnitten —
  # die Stammzahl daher aus der GESPEICHERTEN Ergebnisdatei lesen, nicht aus resA.
  n_stems_classic <- nrow(read.csv(F_TILT_A))
  cmp <- rbind(
    data.frame(Variante = "klassisch (Dalponte)", n_segmente = n_orig, n_stems = n_stems_classic,
               detect_rate = best$uav_detect_rate, uav_rmse = best$uav_rmse,
               uav_bias = best$uav_bias, uav_r = best$uav_r, field_rmse = best$field_rmse),
    data.frame(Variante = "NCut-verfeinert", n_segmente = n_ncut, n_stems = nrow(resA_nc),
               detect_rate = best_nc$uav_detect_rate, uav_rmse = best_nc$uav_rmse,
               uav_bias = best_nc$uav_bias, uav_r = best_nc$uav_r, field_rmse = best_nc$field_rmse))
  write.csv(cmp, file.path(DIRS$segA_ncut, "ncut_vs_classic_comparison.csv"), row.names = FALSE)
  print(cmp, row.names = FALSE)
  cat(sprintf("[6.3a-NCut] fertig: %d -> %d Segmente | %d Staemme -> %s\n",
              n_orig, n_ncut, nrow(resA_nc), F_TILT_A_NCUT))

  # --- 3D-Plot des NCut-Zweigs (analog zum klassischen Plot) ----------------
  # WICHTIG: dasselbe Fensterzentrum wie der klassische Plot (Median der
  # KLASSISCHEN Ergebnisse aus F_TILT_A), damit beide HTMLs exakt denselben
  # Ausschnitt zeigen und visuell 1:1 vergleichbar sind.
  PLOT_HTML_NC <- file.path(DIRS$segA_ncut, "phase6_3a_ncut_cylinders.html")
  tryCatch({
    suppressPackageStartupMessages(library(rgl)); options(rgl.useNULL = TRUE)
    dd   <- seg_stem_ncut@data
    keep <- !is.na(dd$treeID) & dd$Classification != 2L & dd$Z >= MIN_Z_STEM & dd$Z <= MAX_Z_STEM
    P    <- as.matrix(dd[keep, c("X","Y","Z")]); tid <- dd$treeID[keep]
    rp   <- resA_nc
    if (!is.null(PLOT_WINDOW_M)) {
      ref_cls <- read.csv(F_TILT_A)                      # Zentrum aus dem klassischen Zweig
      cx <- median(ref_cls$easting, na.rm = TRUE); cy <- median(ref_cls$northing, na.rm = TRUE)
      rp <- rp[is.finite(rp$easting) & abs(rp$easting - cx) < PLOT_WINDOW_M &
                                       abs(rp$northing - cy) < PLOT_WINDOW_M, ]
      inwin <- abs(P[,1] - cx) < PLOT_WINDOW_M & abs(P[,2] - cy) < PLOT_WINDOW_M
      P <- P[inwin, , drop = FALSE]; tid <- tid[inwin]
      cat(sprintf("[6.3a-NCut] Plot-Fenster %.0fx%.0f m um (%.0f, %.0f): %d Staemme\n",
                  2*PLOT_WINDOW_M, 2*PLOT_WINDOW_M, cx, cy, nrow(rp)))
      if (nrow(rp) == 0) stop("keine Staemme im Plot-Fenster")
    }
    x_ref <- mean(P[,1]); y_ref <- mean(P[,2]); z_ref <- min(P[,3])
    nS <- nrow(rp); set.seed(42)
    cols <- setNames(hsv(seq(0, 1 - 1/nS, length.out = nS), 0.75, 0.85), as.character(rp$treeID))
    pt_col <- rep("grey80", nrow(P))
    m <- as.character(tid) %in% names(cols); pt_col[m] <- cols[as.character(tid[m])]
    open3d(); par3d(windowRect = c(50, 50, 1400, 900))
    points3d(P[,1]-x_ref, P[,2]-y_ref, P[,3]-z_ref, col = pt_col, size = 2)
    for (i in seq_len(nS)) {
      if (!is.finite(rp$tilt_zone_total[i])) next
      e0 <- rp$easting[i]; n0 <- rp$northing[i]
      r  <- tan(rp$tilt_zone_total[i]*pi/180); az <- rp$azimuth_zone_total[i]*pi/180
      bx <- r*sin(az); by <- r*cos(az)                   # Umkehr von refine_axis_lm
      zin  <- which(tid == rp$treeID[i])
      z_lo <- if (length(zin)) min(P[zin,3]) else MIN_Z_STEM
      z_hi <- if (length(zin)) max(P[zin,3]) else MAX_Z_STEM
      p_lo <- c(e0 + bx*z_lo, n0 + by*z_lo, z_lo); p_hi <- c(e0 + bx*z_hi, n0 + by*z_hi, z_hi)
      lines3d(c(p_lo[1],p_hi[1])-x_ref, c(p_lo[2],p_hi[2])-y_ref,
              c(p_lo[3],p_hi[3])-z_ref, col = "black", lwd = 2.5)
      radius <- max(rp$radius_cyl_median[i], 0.05)
      ctr <- matrix(c(p_lo[1]-x_ref,p_lo[2]-y_ref,p_lo[3]-z_ref,
                      p_hi[1]-x_ref,p_hi[2]-y_ref,p_hi[3]-z_ref), nrow = 2, byrow = TRUE)
      cyl <- tryCatch(cylinder3d(ctr, radius = radius, sides = 12, closed = -2), error = function(e) NULL)
      if (!is.null(cyl)) shade3d(cyl, col = cols[as.character(rp$treeID[i])], alpha = 0.35, lit = TRUE)
      for (zd in list(c(1,"gold"), c(2,"darkorange"), c(5,"red"))) {   # Hoehenzonen-Kugeln
        zz <- z_lo + as.numeric(zd[1]); if (zz > z_hi + 0.05) next
        spheres3d(e0+bx*zz-x_ref, n0+by*zz-y_ref, zz-z_ref,
                  radius = max(radius*1.4, 0.10), col = zd[2], alpha = 0.85)
      }
    }
    axes3d(col = "grey30"); box3d(col = "grey30")
    mtext3d("X (m)","x",line=2); mtext3d("Y (m)","y",line=2); mtext3d("Z (m)","z",line=2)
    title3d(main = sprintf("6.3a NCut-verfeinert — %d Staemme (klassisch: %s)",
                           nS, SEG_ALGO_FINAL), cex = 0.8)
    w <- rglwidget(width = 1400, height = 900)          # ohne pandoc auf Begleitordner ausweichen
    sc <- tryCatch({ htmlwidgets::saveWidget(w, PLOT_HTML_NC, selfcontained = TRUE); TRUE },
                   error = function(e) { htmlwidgets::saveWidget(w, PLOT_HTML_NC, selfcontained = FALSE); FALSE })
    cat(sprintf("[6.3a-NCut] 3D-Plot: %s %s\n", PLOT_HTML_NC,
                if (sc) "(eigenstaendig)" else "(+ _files-Ordner noetig)"))
  }, error = function(e) message("[6.3a-NCut] 3D-Plot uebersprungen: ", conditionMessage(e)))
}
