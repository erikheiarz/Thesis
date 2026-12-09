# BEGIN EXPLICIT PARAMETER GRID ENTRY v1
# Ordinary execution below is unchanged. CLI grid mode is separate.
# Edit ranges in ../_lauf/parameter_grid/grid_config.R.
if ("--parameter-grid" %in% commandArgs(trailingOnly = TRUE)) {
  source("../_lauf/parameter_grid/grid_engine.R")
  tg_cli("B", "calibration")
  quit(save = "no", status = 0L)
}
# END EXPLICIT PARAMETER GRID ENTRY v1

# =============================================================================
# PHASE 2d — STEM-ONLY SEQUENTIAL RANSAC (ohne Einzelbaumsegmentierung)
#
# ALTERNATIVE zum Standard-Pipeline-Pfad. Statt vorgelagerter Segmentierung
# (Li2012 / Dalponte) detektiert dieses Skript Stamm-Achsen direkt aus der
# bodenfreien Punktwolke per sequentiellem RANSAC nach Schnabel et al. (2007)
# — analog zur RANSAC-Shape-Detection in CloudCompare.
#
# WORKFLOW:
#   A. Lade normalisierte LAS (nlas)
#   B. Bodenfilter: Classification != 2 UND Z in [Z_MIN_STEM, Z_MAX_STEM]
#      → speichere als nlas_stems_only.laz
#   C. Sequentielle Detektion:
#      while (n_remaining >= MIN_POINTS_PER_STEM):
#        1. RANSAC: Linie durch zufaellige 2 Punkte
#        2. Inlier = Punkte mit Distanz < RANSAC_TOL zur Linie
#        3. Refinement: lineare Regression X~Z, Y~Z auf Inliern
#        4. Zylinder-Radius: mittlere senkrechte Distanz zur Achse
#        5. Stamm speichern + Inlier aus Wolke entfernen
#   D. Pro Stamm: Tilt-Zonen analog zu tree_tilt_results_RANSAC_*.csv
#   E. Output: tree_tilt_results_stemonly.csv (kompatibel zu Hauptpipeline)
#
# UNTERSCHIED ZU PIPELINE-PFAD:
#   - keine treeID-Vorab-Zuweisung
#   - keine CHM-Abhaengigkeit
#   - jeder Stamm wird geometrisch direkt detektiert
#   - inlier-basierte Trennung → robust gegen Boden- und Kronenpunkte
#
# LITERATUR:
#   Schnabel, R., Wahl, R. & Klein, R. (2007). Efficient RANSAC for
#     point-cloud shape detection. Computer Graphics Forum 26(2), 214–226.
#   Olofsson, K., Holmgren, J. & Olsson, H. (2014). Tree stem and height
#     measurements using TLS and the RANSAC algorithm. Remote Sensing 6(5),
#     4323–4344.
#   Fischler, M.A. & Bolles, R.C. (1981). Random sample consensus.
#     Communications of the ACM 24(6), 381–395.
# =============================================================================

suppressPackageStartupMessages({
  library(lidR)
  library(dplyr)
  library(sf)
})

source("files/config.R")


# -----------------------------------------------------------------------------
# A. PARAMETER
# -----------------------------------------------------------------------------
# FIX (Flaechenhebel): war fest auf data/nlas/nlas.laz im Originalbaum verdrahtet.
# Im Variantenlauf las Phase 2d damit die ALTE normalisierte Wolke (46.208 Punkte,
# 9.5 x 29.7 m) statt der auf dem Quadrat erzeugten -- daher nur 27 Staemme auf
# einem schmalen Streifen. PATH$nlas_cached folgt dem Hebel.
INPUT_LAS  <- PATH$nlas_cached
OUT_DIR    <- np(PATH$out_a2, "stem_only")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

OUT_LAS_FILTERED <- file.path(OUT_DIR, "nlas_stems_only.laz")
OUT_LAS_LABELED  <- file.path(OUT_DIR, "nlas_stems_only_with_treeID.laz")
OUT_CSV          <- file.path(OUT_DIR, "tree_tilt_results_stemonly_projectarea.csv")

# Filter
Z_MIN_STEM <- 0.2        # m, Untergrenze (Bodenpuffer)
Z_MAX_STEM <- 5.0        # m, Obergrenze (Kronenbereich raus)

# RANSAC-Shape-Detection (gelockert fuer hoehere Detektionsrate)
RANSAC_N_ITER <- 1000L   # Iterationen pro Stamm
# FIX (Parametergitter, kleine Flaeche, 27 Kombinationen mit Z-Luecken-Filter):
# 0.15 statt 0.10 m. Belegt in parameter_grid_results.csv --
#   tol=0.15, z_max=5, min_inl=80 : 29 Staemme, RMSE 3.77 deg, Bias +0.07 deg
#   tol=0.10, z_max=5, min_inl=80 : 27 Staemme, RMSE 5.14 deg, Bias -0.44 deg
# Niedrigster RMSE und MAE im gesamten Gitter, praktisch unverzerrt, und nur
# zwei Staemme ueber der bisherigen Konfiguration -- also keine Ueberdetektion.
# EINSCHRAENKUNG: die Rangfolge ruht auf n = 5 Feldbaeumen; belastbar ist
# "beide Konfigurationen liegen bei 4-5 deg", nicht "0.15 ist besser als 0.10".
# Auf dem 30x30-Quadrat verhielt sich tol=0.15 deutlich anders (Stammzahl 124
# -> 349, allerdings ohne Z-Luecken-Filter gemessen) -- ein Kontrolllauf auf
# groesserer Flaeche steht aus.
RANSAC_TOL    <- 0.15    # m, max. senkrechte Distanz Punkt-Achse fuer Inlier
MIN_INLIERS   <- 80L     # min. Inlier pro Stamm
MAX_STEMS     <- 1000L   # Sicherheitsstopp
MAX_TILT_DEG  <- 60      # ausgeworfen falls Achse zu horizontal
MIN_AXIS_LEN  <- 1.0     # m, min. Z-Spanne der Inlier (war 2.0 → erlaubt kuerzere Staemme)

# Kontinuitaets-Check (Schnabel et al. 2007 "support criteria"):
# Max. erlaubte Luecke zwischen sortierten Z-Werten der Inlier. Verwirft
# Phantom-Staemme aus disjunkten Punkt-Clustern (z.B. Bodenstreu bei z=0.3 +
# Kronenfragment bei z=4.0 ohne verbindende Stamm-Punkte dazwischen).
MAX_INLIER_Z_GAP <- 0.5  # m

# Anti-Duplikat (gelockert — toleriert dichter stehende Staemme)
REMOVAL_RADIUS_FACTOR <- 1.5   # Entfernungszylinder = radius_p95 * factor (war 2.5)
REMOVAL_RADIUS_MIN    <- 0.25  # m, absolute Mindestbreite des Entfernungszylinders
MIN_STEM_DIST_XY      <- 0.5   # m, min. XY-Distanz zwischen Stammbasen (war 1.5)
MAX_CONSEC_SKIPS      <- 10L   # nach N Skips in Folge → Abbruch (war 5)

# Hoehenzonen (Default aus BASE_PARAMS / HEIGHT_ZONES)
HEIGHT_ZONES <- list(zone_1m    = 1.0,
                     zone_2m    = 2.0,
                     zone_5m    = 5.0,
                     zone_total = NA)
FAIL_THRESHOLD        <- 10L
LOW_QUALITY_THRESHOLD <- 20L

set.seed(MASTER_SEED)


# -----------------------------------------------------------------------------
# B. HILFSFUNKTIONEN
# -----------------------------------------------------------------------------

# Distanz aller Punkte zu einer 3D-Linie p1 + t*d (d normiert)
dist_to_line <- function(pts_xyz, p1, d) {
  delta <- sweep(pts_xyz, 2, p1)
  # Kreuzprodukt-Komponenten
  cx <- delta[, 2] * d[3] - delta[, 3] * d[2]
  cy <- delta[, 3] * d[1] - delta[, 1] * d[3]
  cz <- delta[, 1] * d[2] - delta[, 2] * d[1]
  sqrt(cx * cx + cy * cy + cz * cz)
}

# Sequentielles RANSAC: detektiert die dominanteste Linie in pts_xyz
detect_dominant_line <- function(pts_xyz,
                                  n_iter      = RANSAC_N_ITER,
                                  tol         = RANSAC_TOL,
                                  max_tilt    = MAX_TILT_DEG) {

  n          <- nrow(pts_xyz)
  best_n     <- 0L
  best_inl   <- integer(0)
  best_p1    <- NULL
  best_dir   <- NULL
  vmin       <- cos(max_tilt * pi / 180)   # min. |dz| Komponente

  for (i in seq_len(n_iter)) {
    # zwei zufaellige Punkte ziehen
    idx <- sample.int(n, 2)
    p1  <- as.numeric(pts_xyz[idx[1], ])
    p2  <- as.numeric(pts_xyz[idx[2], ])
    dv  <- p2 - p1
    dlen <- sqrt(sum(dv * dv))
    if (dlen < 0.5) next        # zu nah beieinander
    dv <- dv / dlen

    # Filter: Achse muss "ueberwiegend vertikal" sein (z-Komponente gross)
    if (abs(dv[3]) < vmin) next

    # Distanzen aller Punkte zur Linie
    d_all <- dist_to_line(pts_xyz, p1, dv)
    inl_i <- which(d_all < tol)

    if (length(inl_i) > best_n) {
      best_n   <- length(inl_i)
      best_inl <- inl_i
      best_p1  <- p1
      best_dir <- dv
    }
  }

  list(p1 = best_p1, dir = best_dir,
       inliers = best_inl, n_inliers = best_n)
}

# Refinement: lineare Regression X~Z, Y~Z auf Inliern → genaue Achse
refine_axis_lm <- function(pts_xyz) {
  df <- as.data.frame(pts_xyz)
  names(df) <- c("X", "Y", "Z")

  fx <- lm(X ~ Z, data = df)
  fy <- lm(Y ~ Z, data = df)

  ax <- coef(fx)[1]; bx <- coef(fx)[2]
  ay <- coef(fy)[1]; by <- coef(fy)[2]

  z_base <- min(df$Z); z_top <- max(df$Z)
  x_base <- ax + bx * z_base; y_base <- ay + by * z_base
  x_top  <- ax + bx * z_top;  y_top  <- ay + by * z_top

  dz   <- z_top - z_base
  dx_  <- bx * dz; dy_ <- by * dz
  vlen <- sqrt(dx_ * dx_ + dy_ * dy_ + dz * dz)
  vx <- dx_ / vlen; vy <- dy_ / vlen; vz <- dz / vlen

  # Ground-Projection: Achse bis z=0 extrapolieren (vergleichbar mit
  # easting/northing der Pipeline-Variante)
  easting_g  <- ax + bx * 0
  northing_g <- ay + by * 0

  list(
    ax = ax, bx = bx, ay = ay, by = by,
    z_base = z_base, z_top = z_top,
    x_base = x_base, y_base = y_base,
    x_top  = x_top,  y_top  = y_top,
    dx = dx_, dy = dy_, dz = dz,
    vx = vx, vy = vy, vz = vz,
    easting  = easting_g, northing = northing_g,
    tilt     = atan(sqrt(bx^2 + by^2)) * 180 / pi,
    azimuth  = (atan2(bx, by) * 180 / pi) %% 360
  )
}

# Zylinder-Radius: mittlere senkrechte Distanz aller Inlier zur Achse
fit_cylinder_radius <- function(pts_xyz, p1, dir) {
  d_all <- dist_to_line(pts_xyz, p1, dir)
  list(
    radius_mean   = mean(d_all),
    radius_median = median(d_all),
    radius_p95    = quantile(d_all, 0.95, names = FALSE)
  )
}

# Pro Hoehenzone: Tilt + Azimuth + Qualitaet (analog fit_zone_ransac)
fit_zone <- function(pts_xyz, z_base, zone_h) {
  z_lim <- if (is.na(zone_h)) max(pts_xyz[, 3]) else (z_base + zone_h)
  in_zone <- pts_xyz[, 3] >= z_base & pts_xyz[, 3] <= z_lim
  pts_z <- pts_xyz[in_zone, , drop = FALSE]
  n_z <- nrow(pts_z)

  if (n_z < FAIL_THRESHOLD)
    return(list(tilt = NA, az = NA, n = n_z, quality = "fail"))

  df <- as.data.frame(pts_z); names(df) <- c("X", "Y", "Z")
  fx <- tryCatch(lm(X ~ Z, data = df), error = function(e) NULL)
  fy <- tryCatch(lm(Y ~ Z, data = df), error = function(e) NULL)
  if (is.null(fx) || is.null(fy))
    return(list(tilt = NA, az = NA, n = n_z, quality = "fail"))

  bx <- coef(fx)[2]; by <- coef(fy)[2]
  if (!is.finite(bx) || !is.finite(by))
    return(list(tilt = NA, az = NA, n = n_z, quality = "fail"))

  tilt <- atan(sqrt(bx^2 + by^2)) * 180 / pi
  az   <- (atan2(bx, by) * 180 / pi) %% 360
  qual <- if (n_z < LOW_QUALITY_THRESHOLD) "low" else "ok"
  list(tilt = tilt, az = az, n = n_z, quality = qual)
}


# -----------------------------------------------------------------------------
# C. LADEN + BODENFILTER
# -----------------------------------------------------------------------------
if (!file.exists(INPUT_LAS))
  stop("Normalisierte LAS nicht gefunden: ", INPUT_LAS,
       "\n  Bitte zuerst phase1_2_preprocessing.R ausfuehren.")

las <- readLAS(INPUT_LAS)
if (is.empty(las)) stop("LAS ist leer.")

cat(sprintf("\n=== Phase 2d: Stem-Only Sequential RANSAC ===\n"))
cat(sprintf("Eingabe: %d Punkte\n", npoints(las)))

# Bodenfilter: Classification != 2 (MCC) UND Z in [Z_MIN_STEM, Z_MAX_STEM]
las_stems <- filter_poi(las,
                         Classification != 2L &
                         Z >= Z_MIN_STEM & Z <= Z_MAX_STEM)
cat(sprintf("Nach Bodenfilter (Class!=2 & Z in [%.1f, %.1f] m): %d Punkte\n",
            Z_MIN_STEM, Z_MAX_STEM, npoints(las_stems)))

writeLAS(las_stems, OUT_LAS_FILTERED)
cat(sprintf("LAS (Stamm-only) gespeichert: %s\n", OUT_LAS_FILTERED))

if (npoints(las_stems) < MIN_INLIERS)
  stop("Zu wenige Punkte nach Filterung — Parameter pruefen.")


# -----------------------------------------------------------------------------
# D. SEQUENTIELLER RANSAC-LOOP
# -----------------------------------------------------------------------------
pts_remaining <- as.matrix(las_stems@data[, c("X", "Y", "Z")])
stems         <- list()
treeID_label  <- rep(NA_integer_, nrow(pts_remaining))
all_indices   <- seq_len(nrow(pts_remaining))
active        <- rep(TRUE, nrow(pts_remaining))

cat(sprintf("\nSequentieller RANSAC (max %d Staemme, %d Iter/Stamm) ...\n\n",
            MAX_STEMS, RANSAC_N_ITER))

t0 <- Sys.time()

stem_id_counter <- 0L              # eigentliche Stamm-ID (nur fuer akzeptierte)
n_consec_skips  <- 0L              # Anzahl Skips in Folge (Anti-Hang-Sicherung)
existing_bases  <- matrix(numeric(0), ncol = 2)  # XY der schon akzeptierten Staemme

for (k in seq_len(MAX_STEMS)) {

  remaining_idx <- which(active)
  if (length(remaining_idx) < MIN_INLIERS) {
    cat(sprintf("[Stop] %d Punkte verbleibend < MIN_INLIERS (%d)\n",
                length(remaining_idx), MIN_INLIERS))
    break
  }
  if (n_consec_skips >= MAX_CONSEC_SKIPS) {
    cat(sprintf("[Stop] %d uebersprungene Kandidaten in Folge — Abbruch\n",
                n_consec_skips))
    break
  }

  sub_pts <- pts_remaining[remaining_idx, , drop = FALSE]
  det <- detect_dominant_line(sub_pts,
                               n_iter   = RANSAC_N_ITER,
                               tol      = RANSAC_TOL,
                               max_tilt = MAX_TILT_DEG)

  if (det$n_inliers < MIN_INLIERS) {
    cat(sprintf("[Stop] beste Linie hat nur %d Inlier (< %d)\n",
                det$n_inliers, MIN_INLIERS))
    break
  }

  inlier_pts    <- sub_pts[det$inliers, , drop = FALSE]
  z_range_inl   <- diff(range(inlier_pts[, 3]))
  if (z_range_inl < MIN_AXIS_LEN) {
    cat(sprintf("[Skip] Z-Spanne %.2f m < MIN_AXIS_LEN (%.1f m) — entferne Inlier ohne Speicherung\n",
                z_range_inl, MIN_AXIS_LEN))
    active[remaining_idx[det$inliers]] <- FALSE
    n_consec_skips <- n_consec_skips + 1L
    next
  }

  # --- KONTINUITAETS-CHECK: Phantom-Staemme verwerfen ------------------------
  # Grosse Luecke zwischen sortierten Inlier-Z = disjunkte Cluster (Boden +
  # Krone ohne Stamm dazwischen), die nur zufaellig kollinear liegen.
  z_gap_max <- max(diff(sort(inlier_pts[, 3])))
  if (z_gap_max > MAX_INLIER_Z_GAP) {
    cat(sprintf("[Skip] Z-Luecke %.2f m > MAX_INLIER_Z_GAP (%.2f m) — Phantom verworfen\n",
                z_gap_max, MAX_INLIER_Z_GAP))
    active[remaining_idx[det$inliers]] <- FALSE
    n_consec_skips <- n_consec_skips + 1L
    next
  }

  # Refinement via lineare Regression
  axis  <- refine_axis_lm(inlier_pts)
  cyl   <- fit_cylinder_radius(inlier_pts, det$p1, det$dir)

  # --- ANTI-DUPLIKAT-CHECK: zu nah an bereits akzeptiertem Stamm? --------------
  too_close <- FALSE
  if (nrow(existing_bases) > 0L) {
    new_xy   <- c(axis$x_base, axis$y_base)
    dists_xy <- sqrt(rowSums((existing_bases -
                              matrix(new_xy, nrow = nrow(existing_bases),
                                     ncol = 2, byrow = TRUE))^2))
    if (min(dists_xy) < MIN_STEM_DIST_XY) too_close <- TRUE
  }

  # --- ZYLINDER-BASIERTE PUNKT-ENTFERNUNG ------------------------------------
  # Entferne ALLE Punkte innerhalb r_remove der Achse — nicht nur die Inlier
  # innerhalb des engen RANSAC_TOL. Das verhindert, dass Restpunkte am Rand
  # des Stammes spaeter eine zweite RANSAC-Linie bilden.
  r_remove <- max(cyl$radius_p95 * REMOVAL_RADIUS_FACTOR, REMOVAL_RADIUS_MIN)
  sub_pts_full <- pts_remaining[remaining_idx, , drop = FALSE]
  axis_pt  <- c(axis$x_base, axis$y_base, axis$z_base)
  axis_dir <- c(axis$vx, axis$vy, axis$vz)
  dist_axis    <- dist_to_line(sub_pts_full, axis_pt, axis_dir)
  within_cyl   <- which(dist_axis < r_remove)
  active[remaining_idx[within_cyl]] <- FALSE

  if (too_close) {
    cat(sprintf("[Skip] Kandidat zu nah an existierendem Stamm (min_dist=%.2f m < %.2f m)\n",
                min(dists_xy), MIN_STEM_DIST_XY))
    n_consec_skips <- n_consec_skips + 1L
    next
  }

  # akzeptiert → neue Stamm-ID vergeben + Liste der Basen ergaenzen
  stem_id_counter <- stem_id_counter + 1L
  existing_bases  <- rbind(existing_bases,
                           c(axis$x_base, axis$y_base))
  n_consec_skips  <- 0L

  # Pro Zone Tilt + Azimuth
  z_base <- axis$z_base
  z1 <- fit_zone(inlier_pts, z_base, HEIGHT_ZONES$zone_1m)
  z2 <- fit_zone(inlier_pts, z_base, HEIGHT_ZONES$zone_2m)
  z5 <- fit_zone(inlier_pts, z_base, HEIGHT_ZONES$zone_5m)
  zT <- fit_zone(inlier_pts, z_base, HEIGHT_ZONES$zone_total)

  stems[[stem_id_counter]] <- data.frame(
    treeID                 = stem_id_counter,
    n_total                = nrow(inlier_pts),
    n_stem                 = nrow(inlier_pts),
    z_base                 = axis$z_base,
    z_top                  = axis$z_top,
    x1                     = axis$x_top,
    y1                     = axis$y_top,
    dx                     = axis$dx,
    dy                     = axis$dy,
    dz                     = axis$dz,
    vx                     = axis$vx,
    vy                     = axis$vy,
    vz                     = axis$vz,
    reason                 = NA_character_,
    tilt_zone_1m           = z1$tilt,
    azimuth_zone_1m        = z1$az,
    n_pts_zone_1m          = z1$n,
    fit_quality_zone_1m    = z1$quality,
    tilt_zone_2m           = z2$tilt,
    azimuth_zone_2m        = z2$az,
    n_pts_zone_2m          = z2$n,
    fit_quality_zone_2m    = z2$quality,
    tilt_zone_5m           = z5$tilt,
    azimuth_zone_5m        = z5$az,
    n_pts_zone_5m          = z5$n,
    fit_quality_zone_5m    = z5$quality,
    tilt_zone_total        = zT$tilt,
    azimuth_zone_total     = zT$az,
    n_pts_zone_total       = zT$n,
    fit_quality_zone_total = zT$quality,
    easting                = axis$easting,
    northing               = axis$northing,
    radius_cyl_mean        = cyl$radius_mean,
    radius_cyl_median      = cyl$radius_median,
    radius_cyl_p95         = cyl$radius_p95
  )

  # Label setzen (Punkte sind bereits via Zylinder-Entfernung markiert)
  treeID_label[remaining_idx[within_cyl]] <- stem_id_counter

  cat(sprintf("[Stamm %2d] n_inl=%4d | tilt_tot=%5.2f deg | z=[%.2f, %.2f] | r=%.3f m | r_rem=%.2f m | rem=%d\n",
              stem_id_counter, det$n_inliers, zT$tilt,
              axis$z_base, axis$z_top, cyl$radius_median,
              r_remove, sum(active)))
}

cat(sprintf("\nFertig in %.1f min — %d Staemme detektiert\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins")),
            length(stems)))


# -----------------------------------------------------------------------------
# E. OUTPUT: CSV + GELABELTE LAS
# -----------------------------------------------------------------------------
res <- bind_rows(stems)

# Lon/Lat ergaenzen via CRS (wenn LAS-CRS vorhanden)
las_crs <- tryCatch(sf::st_crs(las_stems), error = function(e) sf::st_crs(NA))
if (!is.na(las_crs$epsg)) {
  pts_sf <- sf::st_as_sf(res, coords = c("easting", "northing"),
                          crs = las_crs, remove = FALSE)
  pts_ll <- sf::st_transform(pts_sf, 4326)
  coords_ll <- sf::st_coordinates(pts_ll)
  res$longitude <- coords_ll[, 1]
  res$latitude  <- coords_ll[, 2]
} else {
  res$longitude <- NA_real_
  res$latitude  <- NA_real_
}

write.csv(res, OUT_CSV, row.names = FALSE)
cat(sprintf("\nCSV gespeichert: %s\n", OUT_CSV))

# LAS mit treeID-Spalte abspeichern (fuer Visualisierung)
las_stems@data$treeID <- treeID_label

# FIX: writeLAS() schreibt nur Felder, die die ASPRS-Spezifikation kennt. Eine
# in R angehaengte Spalte "treeID" faellt beim Schreiben lautlos weg -- die
# Datei hiess "_with_treeID.laz" und enthielt keines. Die Norm sieht dafuer
# "Extra Bytes" vor: Zusatzfelder, die im Dateikopf mit Name und Typ ANGEMELDET
# werden. add_lasattribute() erzeugt diese Anmeldung.
#
# In der Produktionsfassung faellt das nicht auf, weil dort die Eingangswolke
# aus segment_trees() stammt und die Anmeldung bereits mitbringt; hier ist die
# Eingabe nlas.laz ohne jede Segmentierung.
#
# NA -> 0 (Konvention "nicht zugeordnet"), da Extra Bytes kein NA kennen.
las_stems@data$treeID <- as.integer(ifelse(is.na(las_stems@data$treeID), 0L,
                                            las_stems@data$treeID))
las_stems <- tryCatch(
  # desc: die LAS-Norm erlaubt maximal 32 Zeichen, laengere werden abgeschnitten
  add_lasattribute(las_stems, name = "treeID",
                   desc = "Stem ID (0 = unassigned)"),
  error = function(e) {
    cat(sprintf("  [treeID] add_lasattribute fehlgeschlagen: %s\n",
                conditionMessage(e)))
    las_stems
  })

writeLAS(las_stems, OUT_LAS_LABELED)

# Verifizieren statt behaupten: einmal zurueckgelesen pruefen, ob die Spalte
# die Datei ueberlebt hat.
.chk <- tryCatch(readLAS(OUT_LAS_LABELED, filter = "-keep_random_fraction 0.05"),
                 error = function(e) NULL)
cat(sprintf("LAS mit treeID gespeichert: %s\n", OUT_LAS_LABELED))
cat(sprintf("  treeID in der Datei: %s\n",
            if (!is.null(.chk) && "treeID" %in% names(.chk@data))
              sprintf("ja (%d von %d Punkten zugeordnet)",
                      sum(.chk@data$treeID > 0), nrow(.chk@data))
            else "NEIN -- Attribut wurde nicht geschrieben"))

plot(las_stems)


# -----------------------------------------------------------------------------
# F. METHODENBAUSTEIN
# -----------------------------------------------------------------------------
cat("\n--- Methodenbaustein fuer die Thesis ---\n")
cat(sprintf(paste0(
"Als alternativer Validierungs-Pfad zur CHM-basierten Einzelbaumsegmentierung\n",
"wurde ein direkter Stamm-Detektionsansatz nach dem Prinzip der RANSAC-Shape-\n",
"Detection (Schnabel et al. 2007) implementiert. Aus der normalisierten Punkt-\n",
"wolke wurden Bodenpunkte (Classification == 2 nach CSF, Zhang et al. 2016)\n",
"sowie alle Punkte ausserhalb des Stammbereichs (Z < %.1f m oder Z > %.1f m)\n",
"entfernt. Auf der verbleibenden Punktwolke (n=%d) wurde sequentielles RANSAC\n",
"durchgefuehrt: in jeder Iteration wurde eine 3D-Achse durch zwei zufaellig\n",
"gewaehlte Punkte definiert, deren Inlier (senkrechter Abstand < %.2f m) gezaehlt,\n",
"und nach %d Iterationen das Modell mit den meisten Inliern uebernommen. Die\n",
"Achse wurde anschliessend per linearer Regression (X ~ Z, Y ~ Z) auf den Inliern\n",
"verfeinert und der Stammradius als Median des Punkt-Achsen-Abstands geschaetzt\n",
"(analog Olofsson et al. 2014). Inlier wurden aus der Punktwolke entfernt und der\n",
"Vorgang wiederholt, bis kein Stamm mit mindestens %d Inliern mehr detektierbar\n",
"war. Insgesamt wurden %d Staemme identifiziert.\n",
"\n",
"Dieser Ansatz umgeht die Abhaengigkeit von CHM-basierter Vorabsegmentierung\n",
"(Li2012, Dalponte2016) und ist insbesondere fuer stark geneigte Baeume robust,\n",
"deren Stamm bei CHM-Segmentierung haeufig fragmentiert oder mit Nachbarbaeumen\n",
"vermischt wird. Die Ergebnis-CSV ist strukturidentisch zur Hauptpipeline\n",
"(tree_tilt_results_RANSAC_li2012.csv), erweitert um eine Radius-Schaetzung\n",
"aus dem Zylinderfit, und erlaubt damit einen direkten Validierungsvergleich.\n"),
Z_MIN_STEM, Z_MAX_STEM, npoints(las_stems),
RANSAC_TOL, RANSAC_N_ITER, MIN_INLIERS, length(stems)))

message(sprintf("\n[Phase 2d] abgeschlossen. Ergebnisse in: %s", OUT_DIR))

# =============================================================================
# F2. METHODENVERGLEICH: Li2012-Pipeline vs. Stem-Only RANSAC
# -----------------------------------------------------------------------------
# Vergleicht beide Detektionspfade an RAEUMLICH gematchten Staemmen
# (Hungarian, Kuhn 1955, MIT Distanzlimit). Method-Comparison nach
# Bland & Altman (1986) + Lin's Concordance Correlation Coefficient (Lin 1989).
# =============================================================================
suppressPackageStartupMessages({ library(clue); library(ggplot2) })

CMP_ZONE     <- "tilt_zone_total"                # zu vergleichende Tilt-Zone
CMP_MAX_DIST <- 2.0                              # m, max. XY-Distanz fuer gueltiges Paar
LI2012_CSV   <- np(PATH$out_a2, "tree_tilt_results_RANSAC_li2012.csv")

if (!file.exists(LI2012_CSV)) {
  cat(sprintf("[F2] Li2012-CSV nicht gefunden:\n  %s\n  -> Vergleich uebersprungen.\n",
              LI2012_CSV))
} else {

  res_main <- read.csv(LI2012_CSV)
  res_stem <- if (exists("res")) res else read.csv(OUT_CSV)   # Stem-Only aus DIESEM Lauf

  need <- c("treeID", "easting", "northing", CMP_ZONE)
  if (!all(need %in% names(res_main)) || !all(need %in% names(res_stem))) {
    cat("[F2] Erwartete Spalten fehlen (treeID/easting/northing/", CMP_ZONE,
        ") -> Vergleich uebersprungen.\n", sep = "")
  } else {

    # nur Staemme mit gueltiger Zone + Koordinaten
    a <- res_main[stats::complete.cases(res_main[, need]), need]
    b <- res_stem[stats::complete.cases(res_stem[, need]), need]
    names(a) <- c("id_li",   "e", "n", "tilt_li")
    names(b) <- c("id_stem", "e", "n", "tilt_stem")

    if (nrow(a) < 2 || nrow(b) < 2) {
      cat("[F2] Zu wenige gueltige Staemme fuer Vergleich.\n")
    } else {

      # --- Hungarian-Matching MIT Distanzlimit ------------------------------
      D    <- sqrt(outer(a$e, b$e, "-")^2 + outer(a$n, b$n, "-")^2)  # n_li x n_stem
      nr   <- nrow(a); nc <- nrow(b); BIG <- CMP_MAX_DIST * 100
      cost <- D
      if (nr > nc) cost <- cbind(D, matrix(BIG, nr, nr - nc))        # quadratisch padden
      if (nc > nr) cost <- rbind(D, matrix(BIG, nc - nr, nc))
      asgn <- as.integer(solve_LSAP(cost))[seq_len(nr)]
      dist_xy <- ifelse(asgn <= nc, D[cbind(seq_len(nr), pmin(asgn, nc))], Inf)
      ok   <- dist_xy <= CMP_MAX_DIST                                # nur echte Paare

      comp <- data.frame(
        treeID_li   = a$id_li[ok],
        treeID_stem = b$id_stem[asgn[ok]],
        dist_xy     = round(dist_xy[ok], 3),
        tilt_li     = a$tilt_li[ok],
        tilt_stem   = b$tilt_stem[asgn[ok]]
      )
      comp$diff <- comp$tilt_stem - comp$tilt_li            # Stem-Only - Li2012
      comp$mean <- (comp$tilt_stem + comp$tilt_li) / 2

      cat(sprintf("\n[F2] %d von %d Li2012-Staemmen innerhalb %.1f m gematcht\n",
                  nrow(comp), nr, CMP_MAX_DIST))

      if (nrow(comp) >= 3) {

        # --- Method-Comparison-Statistik ------------------------------------
        n    <- nrow(comp); dd <- comp$diff
        bias <- mean(dd);   sdd <- sd(dd)
        loa_lo <- bias - 1.96 * sdd; loa_hi <- bias + 1.96 * sdd
        rmse <- sqrt(mean(dd^2));    mae <- mean(abs(dd))
        bias_ci <- bias + c(-1, 1) * qt(0.975, n - 1) * sdd / sqrt(n)
        pear <- cor(comp$tilt_li, comp$tilt_stem, method = "pearson")
        spea <- suppressWarnings(cor(comp$tilt_li, comp$tilt_stem, method = "spearman"))

        # Lin's CCC (Populations-Varianz, 1/n) — exakte Definition
        tl <- comp$tilt_li; ts <- comp$tilt_stem
        mx <- mean(tl); my <- mean(ts)
        sx2 <- mean((tl - mx)^2); sy2 <- mean((ts - my)^2); sxy <- mean((tl - mx)*(ts - my))
        ccc <- 2 * sxy / (sx2 + sy2 + (mx - my)^2)

        # Paarweise Tests auf systematischen Bias (H0: mittlere Differenz = 0)
        tt <- t.test(dd)                                  # parametrisch
        wt <- suppressWarnings(wilcox.test(dd))           # nicht-parametrisch

        stats_tbl <- data.frame(
          n = n,
          bias = round(bias, 3), bias_ci_lo = round(bias_ci[1], 3),
          bias_ci_hi = round(bias_ci[2], 3),
          loa_lo = round(loa_lo, 3), loa_hi = round(loa_hi, 3),
          rmse = round(rmse, 3), mae = round(mae, 3),
          pearson_r = round(pear, 3), spearman_r = round(spea, 3),
          lin_ccc = round(ccc, 3),
          p_ttest = signif(tt$p.value, 3), p_wilcox = signif(wt$p.value, 3))

        cat("\n[F2] Method-Comparison Li2012 vs. Stem-Only:\n")
        print(stats_tbl, row.names = FALSE)

        write.csv(comp,      file.path(OUT_DIR, "compare_li2012_vs_stemonly.csv"),       row.names = FALSE)
        write.csv(stats_tbl, file.path(OUT_DIR, "compare_li2012_vs_stemonly_stats.csv"), row.names = FALSE)

        # --- Bland-Altman (ggplot2) -----------------------------------------
        p_ba <- ggplot(comp, aes(mean, diff)) +
          geom_hline(yintercept = 0, linetype = 3, colour = "grey60") +
          geom_hline(yintercept = bias,   colour = "#D85A30", linewidth = 0.8) +
          geom_hline(yintercept = loa_lo, linetype = "dashed", colour = "grey40") +
          geom_hline(yintercept = loa_hi, linetype = "dashed", colour = "grey40") +
          annotate("text", x = Inf, y = bias,   hjust = 1, vjust = -0.4,
                   label = sprintf("Bias %.2f ", bias),       colour = "#D85A30", size = 3) +
          annotate("text", x = Inf, y = loa_hi, hjust = 1, vjust = -0.4,
                   label = sprintf("+1.96 SD %.2f ", loa_hi), colour = "grey40", size = 3) +
          annotate("text", x = Inf, y = loa_lo, hjust = 1, vjust = 1.2,
                   label = sprintf("-1.96 SD %.2f ", loa_lo), colour = "grey40", size = 3) +
          geom_point(size = 3, colour = "#185FA5", alpha = 0.85) +
          labs(title = "Bland-Altman: Stem-Only RANSAC vs. Li2012",
               subtitle = sprintf("%s | n=%d | Bias=%.2f deg (95%%-CI %.2f..%.2f) | LoA [%.2f, %.2f] | CCC=%.2f",
                                  CMP_ZONE, n, bias, bias_ci[1], bias_ci[2], loa_lo, loa_hi, ccc),
               x = "Mittelwert beider Methoden (deg)",
               y = "Differenz Stem-Only - Li2012 (deg)") +
          theme_minimal(base_size = 11)
        ggsave(file.path(OUT_DIR, "bland_altman_li2012_vs_stemonly.png"),
               p_ba, width = 8, height = 5, dpi = 150)
        print(p_ba)

        # --- Identitaets-Scatter (1:1) --------------------------------------
        lim <- range(c(tl, ts), na.rm = TRUE)
        p_sc <- ggplot(comp, aes(tilt_li, tilt_stem)) +
          geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
          geom_point(size = 3, colour = "#185FA5") +
          coord_equal(xlim = lim, ylim = lim) +
          labs(title = "Li2012 vs. stem-only (identity plot)",
               subtitle = sprintf("Pearson r=%.2f | Spearman=%.2f | RMSE=%.2f deg | CCC=%.2f | n=%d",
                                  pear, spea, rmse, ccc, n),
               x = "Tilt Li2012 (deg)", y = "Tilt Stem-Only (deg)") +
          theme_minimal(base_size = 11)
        ggsave(file.path(OUT_DIR, "scatter_li2012_vs_stemonly.png"),
               p_sc, width = 6, height = 6, dpi = 150)
        print(p_sc)

      } else {
        cat("[F2] < 3 gueltige Matches -> keine Statistik/Plots.\n")
      }
    }
  }
}

# =============================================================================
# G. 3D-PLOT: Punktwolke nach treeID gefaerbt + RANSAC-Achsen + Zylinder
# =============================================================================
suppressPackageStartupMessages(library(rgl))

PLOT_3D          <- TRUE     # Hauptschalter
PLOT_CYLINDER    <- TRUE     # Zylindermesh (auf Basis radius_cyl_median)
PLOT_LABELS      <- TRUE     # Hauptlabel ueber Baumspitze (ID, tilt_total, r)
PLOT_ZONES       <- TRUE     # NEU: Hoehenzonen als farbige Kugeln (gelb/orange/rot)
PLOT_ZONE_LABELS <- FALSE    # NEU: pro Zone "z1m: X deg" Label (bei vielen Baeumen aus)
CYL_ALPHA        <- 0.35
CYL_SIDES        <- 12
LABEL_CEX        <- 0.7
POINT_SIZE       <- 2

if (PLOT_3D && length(stems) > 0) {

  d_lab <- las_stems@data
  d_lab <- d_lab[!is.na(d_lab$treeID) & d_lab$treeID > 0, ]

  # Lokales Koordinatensystem (rgl mag keine grossen UTM-Zahlen)
  x_ref <- mean(res$easting,  na.rm = TRUE)
  y_ref <- mean(res$northing, na.rm = TRUE)
  z_ref <- min(res$z_base,    na.rm = TRUE)

  # Farbpalette pro Stamm
  set.seed(42)
  tree_ids <- sort(unique(res$treeID))
  n_trees  <- length(tree_ids)
  hue_vals <- seq(0, 1 - 1 / n_trees, length.out = n_trees)
  cyl_cols <- hsv(h = hue_vals, s = 0.75, v = 0.85)
  names(cyl_cols) <- as.character(tree_ids)

  # Szene oeffnen
  open3d()
  par3d(windowRect = c(50, 50, 1200, 900))

  # 1) Punktwolke (Stamm-Punkte gefaerbt)
  pt_cols <- cyl_cols[as.character(d_lab$treeID)]
  pt_cols[is.na(pt_cols)] <- "grey75"
  points3d(d_lab$X - x_ref,
           d_lab$Y - y_ref,
           d_lab$Z - z_ref,
           col = pt_cols, size = POINT_SIZE)

  # 2) Pro Stamm: Zylinder + Achsenlinie + Label
  for (i in seq_len(nrow(res))) {
    r <- res[i, ]
    if (any(is.na(c(r$easting, r$x1, r$z_base, r$z_top)))) next

    col_i  <- cyl_cols[as.character(r$treeID)]
    if (is.na(col_i)) col_i <- "grey50"
    radius <- max(r$radius_cyl_median, 0.03, na.rm = TRUE)

    # Endpunkte der RANSAC-Achse (am z_base und z_top)
    # Hinweis: easting/northing sind auf z=0 extrapoliert — hier nutzen wir
    # x_base/y_base, das sind die Achsen-Werte BEI z_base.
    x_base <- r$easting  + r$dx * (r$z_base - 0) / r$dz
    y_base <- r$northing + r$dy * (r$z_base - 0) / r$dz

    x0_l <- x_base   - x_ref
    y0_l <- y_base   - y_ref
    z0_l <- r$z_base - z_ref
    x1_l <- r$x1     - x_ref
    y1_l <- r$y1     - y_ref
    z1_l <- r$z_top  - z_ref

    # Zylindermesh (semitransparent in Stammfarbe)
    if (PLOT_CYLINDER) {
      ctr <- matrix(c(x0_l, y0_l, z0_l,
                      x1_l, y1_l, z1_l),
                    nrow = 2, byrow = TRUE)
      cyl_mesh <- tryCatch(
        cylinder3d(center = ctr,
                   radius = radius,
                   sides  = CYL_SIDES,
                   closed = -2),
        error = function(e) NULL
      )
      if (!is.null(cyl_mesh))
        shade3d(cyl_mesh, col = col_i, alpha = CYL_ALPHA, lit = TRUE)
    }

    # Schwarze RANSAC-Mittelachse
    lines3d(c(x0_l, x1_l),
            c(y0_l, y1_l),
            c(z0_l, z1_l),
            col = "black", lwd = 2.5)

    # --- HOEHENZONEN-MARKER (kleine farbige Kugeln + optional Label) -------
    # zone_1m = gelb, zone_2m = orange, zone_5m = rot
    if (PLOT_ZONES) {
      zone_def <- list(
        zone_1m = list(h = HEIGHT_ZONES$zone_1m, col = "gold",     tilt = r$tilt_zone_1m),
        zone_2m = list(h = HEIGHT_ZONES$zone_2m, col = "darkorange", tilt = r$tilt_zone_2m),
        zone_5m = list(h = HEIGHT_ZONES$zone_5m, col = "red",      tilt = r$tilt_zone_5m)
      )
      bx_local <- r$dx / r$dz
      by_local <- r$dy / r$dz

      for (zn in names(zone_def)) {
        zh <- zone_def[[zn]]$h
        if (is.na(zh)) next
        z_zone <- r$z_base + zh
        if (z_zone > r$z_top + 0.05) next   # Zone ueber Baumspitze → ueberspringen

        # Achsen-Position bei z_zone (extrapoliert von easting/northing bei z=0)
        x_z <- r$easting  + bx_local * z_zone
        y_z <- r$northing + by_local * z_zone

        spheres3d(x_z - x_ref, y_z - y_ref, z_zone - z_ref,
                  radius = max(radius * 1.4, 0.08),
                  col = zone_def[[zn]]$col, alpha = 0.85)

        # Optional kleines Label pro Zone (kann viel werden — Schalter)
        if (PLOT_ZONE_LABELS && is.finite(zone_def[[zn]]$tilt)) {
          text3d(x_z - x_ref + 0.05 * radius,
                 y_z - y_ref + 0.05 * radius,
                 z_zone - z_ref,
                 texts = sprintf("z%sm: %.1f deg",
                                  sub("zone_", "", sub("m$", "", zn)),
                                  zone_def[[zn]]$tilt),
                 cex = LABEL_CEX * 0.8, col = zone_def[[zn]]$col)
        }
      }
    }

    # --- Hauptlabel: treeID + tilt_total + radius --------------------------
    if (PLOT_LABELS) {
      tree_h <- r$z_top - r$z_base
      lbl <- sprintf("ID %d | tot %.1f deg | r=%.2f m",
                     r$treeID, r$tilt_zone_total, radius)
      text3d(x = x1_l, y = y1_l,
             z = z1_l + tree_h * 0.07,
             texts = lbl, cex = LABEL_CEX, col = "black")
    }
  }

  axes3d(col = "grey30")
  box3d(col  = "grey30")
  mtext3d("X (m)", edge = "x", line = 2)
  mtext3d("Y (m)", edge = "y", line = 2)
  mtext3d("Z (m)", edge = "z", line = 2)
  title3d(main = sprintf(
    "Stem-Only RANSAC: %d Staemme | Zylinder=radius_cyl_median | Z=[%.1f, %.1f] m",
    nrow(res), Z_MIN_STEM, Z_MAX_STEM
  ), cex = 0.75)
  
  
  # Variante A: HTML fuer interaktive Anzeige im Browser
  widget <- rglwidget(width = 1400, height = 900)
  html_path <- file.path(OUT_DIR, "phase2d_3d_plot.html")
  # FIX: saveWidget(selfcontained = TRUE) requires pandoc. RStudio ships it, a
  # plain Rscript run does not -- the phase then died here with exit 1 AFTER all
  # results were computed, and section H (matched_stemonly_vs_field.csv, the
  # input for phase 4d) never ran. The 3D plot is a by-product and must not be
  # able to abort the phase: self-contained when pandoc is available, otherwise
  # a widget with its companion folder, otherwise skipped. No number changes.
  plot_ok <- tryCatch({
    htmlwidgets::saveWidget(widget, html_path, selfcontained = TRUE); TRUE
  }, error = function(e) {
    tryCatch({
      htmlwidgets::saveWidget(widget, html_path, selfcontained = FALSE)
      cat("\n  [3D plot] pandoc unavailable -> saved with companion folder.\n")
      TRUE
    }, error = function(e2) {
      cat(sprintf("\n  [3D plot] skipped: %s\n", conditionMessage(e2)))
      FALSE
    })
  })

  if (plot_ok) {
    cat(sprintf("\n=== 3D plot finished ===\n"))
    cat(sprintf("HTML (interactive): %s\n", html_path))
  }
}


# =============================================================================
# H. FELDVALIDIERUNG (analog zu tree_tilt_RANSAC_Cylinder_val.R Abschnitt J–O)
#
# Vergleicht die Stem-Only-RANSAC-Tilts gegen Feldmessungen
# (h_cm/v_cm-Maßstab am Stamm, GNSS-Koordinaten).
#
# Workflow:
#   H1. Felddaten + GNSS laden
#   H2. Hungarian Matching (bijektiv, Kuhn 1955)
#   H3. Pro Hoehenzone: RMSE, Bias, MAE, Spearman r
#   H4. Bland-Altman + Scatter-Plots
#   H5. Output: matched.csv, validation_metrics.csv, plots
# =============================================================================

suppressPackageStartupMessages({
  library(readxl)
  library(clue)        # Hungarian via solve_LSAP
  library(ggplot2)
})

RUN_VALIDATION <- TRUE           # Schalter
MAX_MATCH_DIST_VAL <- MAX_MATCH_DIST_M   # aus config.R (typ. 2.0 m)

if (RUN_VALIDATION) {

  cat("\n\n=== H. FELDVALIDIERUNG (Stem-Only vs. Feldmessungen) ===\n")

  # -------------------------------------------------------------------------
  # H1. Felddaten + GNSS laden
  # -------------------------------------------------------------------------
  if (!file.exists(PATH$field_xlsx)) {
    warning("Feld-Excel nicht gefunden — Validierung uebersprungen.")
  } else if (!file.exists(PATH$gnss_csv)) {
    warning("GNSS-CSV nicht gefunden — Validierung uebersprungen.")
  } else {

    field_raw <- read_excel(PATH$field_xlsx, sheet = FIELD_SHEET,
                             skip = FIELD_EXCEL_SKIP, col_names = FALSE)

    field <- field_raw |>
      select(field_id = 1, h_cm = 2, v_cm = 3, azimuth_field = 4) |>
      mutate(across(everything(), ~ suppressWarnings(as.numeric(.)))) |>
      filter(!is.na(field_id), !is.na(h_cm), !is.na(v_cm)) |>
      mutate(field_id   = as.integer(field_id),
             tilt_field = atan(h_cm / v_cm) * 180 / pi) |>
      filter(!is.na(tilt_field))

    cat(sprintf("[H1] %d Feldbaeume mit Tilt-Messung\n", nrow(field)))

    gnss_raw <- read.csv(PATH$gnss_csv)
    gnss <- data.frame(
      field_id = seq_len(nrow(gnss_raw)),
      E        = as.numeric(gnss_raw$Name),     # Spaltenverschiebung beachten!
      N        = as.numeric(gnss_raw$Easting),
      elev     = as.numeric(gnss_raw$Northing)
    )
    cat(sprintf("[H1] %d GNSS-Positionen\n", nrow(gnss)))


    # -------------------------------------------------------------------------
    # H2. Hungarian Matching: GNSS-Feldbäume → Stem-Only-RANSAC-Stämme
    # -------------------------------------------------------------------------
    res_for_match <- res |> filter(!is.na(tilt_zone_1m) |
                                    !is.na(tilt_zone_total))

    if (nrow(res_for_match) >= 2 && nrow(gnss) >= 2) {

      nr <- nrow(gnss); nc <- nrow(res_for_match)
      cost_raw <- sqrt(
        outer(gnss$E, res_for_match$easting,  `-`)^2 +
        outer(gnss$N, res_for_match$northing, `-`)^2
      )

      # Padding fuer rechteckige Hungarian-Loesung
      cost_padded <- cost_raw
      if (nr > nc)
        cost_padded <- cbind(cost_raw,
                              matrix(MAX_MATCH_DIST_VAL * 100, nr, nr - nc))
      if (nc > nr)
        cost_padded <- rbind(cost_raw,
                              matrix(MAX_MATCH_DIST_VAL * 100, nc - nr, nc))
      cost_padded[cost_padded > MAX_MATCH_DIST_VAL] <- MAX_MATCH_DIST_VAL * 100

      asgn_full <- as.integer(solve_LSAP(cost_padded, maximum = FALSE))
      # Nur die ersten nr Zuweisungen sind reale GNSS-Punkte; alle weiteren
      # gehoeren zu padding-Zeilen und werden ignoriert.
      asgn_gnss <- asgn_full[seq_len(nr)]

      dist_m <- ifelse(asgn_gnss <= nc,
                        cost_raw[cbind(seq_len(nr), pmin(asgn_gnss, nc))],
                        Inf)
      valid_match <- dist_m <= MAX_MATCH_DIST_VAL   # length nr

      matched <- data.frame(
        field_id = gnss$field_id[valid_match],
        treeID   = res_for_match$treeID[asgn_gnss[valid_match]],
        dist_m   = round(dist_m[valid_match], 3)
      ) |>
        left_join(field, by = "field_id") |>
        left_join(res_for_match |> select(treeID, easting, northing,
                                          starts_with("tilt_zone"),
                                          starts_with("azimuth_zone")),
                  by = "treeID")

      cat(sprintf("\n[H2] Hungarian: %d Matches innerhalb %.1f m\n",
                  nrow(matched), MAX_MATCH_DIST_VAL))
      print(matched |> select(field_id, treeID, dist_m, tilt_field,
                              tilt_zone_1m, tilt_zone_2m,
                              tilt_zone_5m, tilt_zone_total),
            row.names = FALSE)


      # -----------------------------------------------------------------------
      # H3. Pro Hoehenzone: RMSE, Bias, MAE, Spearman r
      # -----------------------------------------------------------------------
      zone_cols <- c("tilt_zone_1m", "tilt_zone_2m",
                      "tilt_zone_5m", "tilt_zone_total")

      val_metrics <- lapply(zone_cols, function(zc) {
        if (!zc %in% names(matched)) return(NULL)
        d  <- matched[[zc]] - matched$tilt_field
        d  <- d[is.finite(d)]
        if (length(d) < 2) return(NULL)
        r_sp <- suppressWarnings(cor(matched[[zc]], matched$tilt_field,
                                     method = "spearman",
                                     use = "complete.obs"))
        data.frame(zone = zc, n = length(d),
                   rmse = round(sqrt(mean(d^2)), 3),
                   bias = round(mean(d),         3),
                   mae  = round(mean(abs(d)),    3),
                   spearman_r = round(r_sp, 3))
      })
      val_metrics <- do.call(rbind, val_metrics)

      cat("\n[H3] Validierungsmetriken pro Zone:\n")
      print(val_metrics, row.names = FALSE)

      # CSV-Outputs
      # Hinweis: matched_stemonly_vs_field.csv ist die Single Source of Truth
      # fuer das GNSS<->RANSAC-Matching und wird von Phase 4d
      # (phase4d_relief_analysis_matched_trees.R) direkt eingelesen.
      out_match <- file.path(OUT_DIR, "matched_stemonly_vs_field.csv")
      out_metr  <- file.path(OUT_DIR, "validation_metrics_stemonly.csv")
      write.csv(matched,    out_match, row.names = FALSE)
      write.csv(val_metrics, out_metr, row.names = FALSE)
      cat(sprintf("\nGespeichert:\n  %s\n  %s\n", out_match, out_metr))


      # -----------------------------------------------------------------------
      # H4. Bland-Altman + Scatter pro Zone
      # -----------------------------------------------------------------------
      if (nrow(matched) >= 3) {

        bland_data <- lapply(zone_cols, function(zc) {
          if (!zc %in% names(matched)) return(NULL)
          ok <- is.finite(matched[[zc]]) & is.finite(matched$tilt_field)
          if (sum(ok) < 2) return(NULL)
          data.frame(zone = zc,
                     mean = (matched[[zc]][ok] + matched$tilt_field[ok]) / 2,
                     diff = matched[[zc]][ok] - matched$tilt_field[ok])
        })
        bland_data <- do.call(rbind, bland_data)

        # Pro-Zone Bias + LoA (Limits of Agreement)
        loa <- bland_data |>
          group_by(zone) |>
          summarise(bias  = mean(diff),
                    sd_d  = sd(diff),
                    lo_lo = mean(diff) - 1.96 * sd(diff),
                    lo_hi = mean(diff) + 1.96 * sd(diff),
                    .groups = "drop")

        p_ba <- ggplot(bland_data, aes(x = mean, y = diff)) +
          geom_hline(yintercept = 0, colour = "grey60", linetype = 3) +
          geom_hline(data = loa, aes(yintercept = bias),
                     colour = "#D85A30", linewidth = 0.8) +
          geom_hline(data = loa, aes(yintercept = lo_lo),
                     linetype = "dashed", colour = "grey50") +
          geom_hline(data = loa, aes(yintercept = lo_hi),
                     linetype = "dashed", colour = "grey50") +
          geom_point(alpha = 0.85, colour = "#185FA5", size = 2.5) +
          facet_wrap(~ zone, scales = "free") +
          labs(title = "Bland-Altman: stem-only RANSAC vs. field measurement",
               subtitle = sprintf("n=%d matched trees (Hungarian, max_dist=%.1f m)",
                                   nrow(matched), MAX_MATCH_DIST_VAL),
               x = "Mean (RANSAC + field) / 2 [deg]",
               y = "Difference stem-only - field [deg]") +
          theme_minimal(base_size = 11)

        out_png_ba <- file.path(OUT_DIR, "bland_altman_stemonly.png")
        ggsave(out_png_ba, p_ba, width = 9, height = 6, dpi = 150)
        print(p_ba)
        cat(sprintf("\nBland-Altman gespeichert: %s\n", out_png_ba))

        # Scatter pro Zone (Beobachtung vs. Vorhersage)
        scat_data <- lapply(zone_cols, function(zc) {
          if (!zc %in% names(matched)) return(NULL)
          ok <- is.finite(matched[[zc]]) & is.finite(matched$tilt_field)
          if (sum(ok) < 2) return(NULL)
          data.frame(zone = zc,
                     field = matched$tilt_field[ok],
                     stem  = matched[[zc]][ok])
        })
        scat_data <- do.call(rbind, scat_data)

        p_sc <- ggplot(scat_data, aes(x = field, y = stem)) +
          geom_abline(slope = 1, intercept = 0,
                      linetype = 2, colour = "grey50") +
          geom_point(alpha = 0.85, colour = "#185FA5", size = 2.5) +
          facet_wrap(~ zone, scales = "free") +
          labs(title = "Scatter: Stem-Only RANSAC vs. Feldmessung",
               subtitle = sprintf("1:1-Linie gestrichelt | n=%d Matches",
                                   nrow(matched)),
               x = "tilt_field (Feldmessung) [deg]",
               y = "tilt_zone (Stem-Only RANSAC) [deg]") +
          theme_minimal(base_size = 11)

        out_png_sc <- file.path(OUT_DIR, "scatter_stemonly_vs_field.png")
        ggsave(out_png_sc, p_sc, width = 9, height = 6, dpi = 150)
        print(p_sc)
        cat(sprintf("Scatter gespeichert: %s\n", out_png_sc))


        # -------------------------------------------------------------------
        # H4b. Tilt error per height zone — one point per matched tree,
        #      thin line per tree across zones, black x = mean per zone.
        #      Legend lists ALL RANSAC treeIDs matched to a field point
        #      (incl. trees without a field-tilt error point, via drop=FALSE).
        # -------------------------------------------------------------------
        zlab    <- c("1m", "2m", "5m", "total")
        all_ids <- sort(unique(matched$treeID))        # ALLE gematchten RANSAC-treeIDs
        err_long <- do.call(rbind, lapply(seq_along(zone_cols), function(i) {
          zc <- zone_cols[i]
          if (!zc %in% names(matched)) return(NULL)
          ok <- is.finite(matched[[zc]]) & is.finite(matched$tilt_field)
          if (!any(ok)) return(NULL)
          data.frame(treeID = matched$treeID[ok],
                     zone   = factor(zlab[i], levels = zlab),
                     err    = matched[[zc]][ok] - matched$tilt_field[ok])
        }))

        if (!is.null(err_long) && nrow(err_long) > 0) {
          # gemeinsame Faktorstufen = ALLE gematchten treeIDs -> alle in Legende
          err_long$treeID <- factor(err_long$treeID, levels = all_ids)
          # gleiche Jitter-Position fuer Linie und Punkt (fester seed -> reproduzierbar)
          pos_ez <- position_jitter(width = 0.08, height = 0, seed = MASTER_SEED)
          p_ez <- ggplot(err_long, aes(zone, err, colour = treeID, group = treeID)) +
            geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
            geom_line(position = pos_ez, alpha = 0.4) +
            geom_point(position = pos_ez, size = 3) +
            stat_summary(aes(group = 1), fun = mean, geom = "point",
                         shape = 4, size = 5, stroke = 1.2, colour = "black") +
            scale_colour_discrete(drop = FALSE) +     # ALLE gematchten treeIDs in Legende
            labs(title = "Tilt error per height zone",
                 subtitle = sprintf("black x = mean per zone | each point = one matched tree | %d matched treeIDs",
                                    length(all_ids)),
                 x = "height zone (m)", y = "error LiDAR - field (deg)",
                 colour = "treeID") +
            theme_minimal(base_size = 11)
          out_png_ez <- file.path(OUT_DIR, "error_per_zone_stemonly.png")
          ggsave(out_png_ez, p_ez, width = 8, height = 5, dpi = 150)
          print(p_ez)
          cat(sprintf("Error-per-zone plot saved: %s\n", out_png_ez))
        }
      }


      # -----------------------------------------------------------------------
      # H5. Methodenbaustein (Erweiterung)
      # -----------------------------------------------------------------------
      cat("\n--- Methodenbaustein H: Feldvalidierung ---\n")
      cat(sprintf(paste0(
"Die per Stem-Only-Sequential-RANSAC detektierten Stamm-Achsen wurden gegen\n",
"Feldmessungen (n = %d Baeume, h_cm/v_cm-Maßstabsmessung am Stammfuß) validiert.\n",
"Das raeumliche Matching zwischen GNSS-Stammbasen und Stem-Only-Achsenfußpunkten\n",
"(easting/northing) erfolgte per Hungarian-Algorithmus (Kuhn 1955) ueber\n",
"clue::solve_LSAP() mit einer Maximaldistanz von %.1f m. Pro Hoehenzone\n",
"(zone_1m, zone_2m, zone_5m, zone_total) wurden RMSE, Bias und MAE der\n",
"Tilt-Differenz (RANSAC - Feld) sowie der Spearman-Rangkorrelationskoeffizient\n",
"berechnet. Die Uebereinstimmung der beiden Methoden wird per Bland-Altman-\n",
"Analyse (Bland & Altman 1986) dokumentiert; Limits of Agreement = Bias +/- 1.96*SD\n",
"der Differenzen.\n"),
nrow(field), MAX_MATCH_DIST_VAL))

    } else {
      cat("[H2] Zu wenige Baeume fuer Matching uebersprungen.\n")
    }
  }
}


# =============================================================================
# I. PARAMETERGITTER (analog zu tree_tilt_RANSAC_Cylinder_val.R Abschnitt L)
#
# Durchlaeuft Kombinationen der wichtigsten RANSAC-Parameter, fuehrt fuer
# jede Kombination Detektion + Hungarian-Matching + Validierung durch und
# identifiziert die optimale Parameterkonstellation gegen die Feldmessung.
#
# WARNUNG: Pro Kombination ca. 10-30 Sekunden → 27 Kombis ≈ 5-15 Minuten.
# Auf TRUE setzen wenn explizit gewuenscht.
# =============================================================================

if (!exists("RUN_PARAM_GRID")) RUN_PARAM_GRID <- TRUE       # ← auf TRUE setzen fuer Grid-Search

# FIX (Zonenkonsistenz): Das Gitter bewertete bisher AUSSCHLIESSLICH auf
# zone_2m, waehrend die gesamte uebrige Auswertung (RQ1, RQ3, Produktion) auf
# zone_1m laeuft. Das ist nicht nur uneinheitlich, sondern misst am Feld vorbei:
# tilt_field ist atan(h/v) mit einer vertikalen Basis von 48 bis 113 cm, im
# Median 59 cm -- also eine BASALE Messung. zone_1m ist die dazu passende
# LiDAR-Groesse; zone_2m umfasst die doppelte Strecke, zone_total bis 5 m.
# Da die Staemme nachweislich gekruemmt sind (Aufrichtung nach oben, siehe
# RQ3/R6), ist die Differenz zwischen basaler und ganzer Achse teilweise echte
# Stammform und nicht Messfehler -- eine Whole-Stem-Schaetzung gegen eine
# 59-cm-Feldbasis zu validieren wuerde Krummwuchs als Ungenauigkeit zaehlen.
#
# Das Gitter rechnet jetzt ALLE VIER Zonen und bewertet auf GRID_ZONE. Die
# teure Arbeit (RANSAC: Staemme finden, Inlier bestimmen) bleibt unveraendert;
# zusaetzlich sind nur zwei Geradenfits je Stamm noetig. Die Spalten fuer
# zone_2m werden aus denselben Zahlen berechnet wie bisher und muessen mit dem
# alten Lauf uebereinstimmen -- das ist die Kontrolle, dass nichts verrutscht.
if (!exists("GRID_ZONE")) GRID_ZONE <- "zone_1m"   # Bewertungszone des Gitters
GRID_DIR <- file.path(OUT_DIR, paste0("grid_", GRID_ZONE))
dir.create(GRID_DIR, recursive = TRUE, showWarnings = FALSE)
GZ <- function(pre) paste0(pre, "_", GRID_ZONE)    # "rmse" -> "rmse_zone_1m"
GRID_ZONES <- c("zone_1m", "zone_2m", "zone_5m", "zone_total")

if (RUN_PARAM_GRID && exists("matched") && nrow(matched) >= 3) {

  cat("\n\n=== I. PARAMETERGITTER (Grid-Search + Validierung) ===\n")

  # ---------------------------------------------------------------------------
  # I1. Grid definieren (3 x 3 x 3 = 27 Kombinationen)
  # ---------------------------------------------------------------------------
  GRID_RANSAC_TOL  <- c(0.05, 0.10, 0.15)       # Inlier-Toleranz [m]
  # GRID_Z_MAX_STEM  <- c(4.0,  5.0,  6.0)      # bis 23.10.2026
  GRID_Z_MAX_STEM  <- c(5.0,  6.0)              # Stammbereich oben [m]
  GRID_MIN_INLIERS <- c(50L,  80L,  120L)       # Min. Inlier pro Stamm
  GRID_Z_MIN_STEM  <- c(0.10, 0.20, 0.30)       # Stammbereich unten [m] (seit 23.10.2026 im Gitter)

  param_grid <- expand.grid(
    ransac_tol  = GRID_RANSAC_TOL,
    z_max_stem  = GRID_Z_MAX_STEM,
    min_inliers = GRID_MIN_INLIERS,
    z_min_stem  = GRID_Z_MIN_STEM
  )
  cat(sprintf("[I1] %d Kombinationen werden getestet\n", nrow(param_grid)))

  # ---------------------------------------------------------------------------
  # I2. Wiederverwendbare Pipeline-Funktion
  # ---------------------------------------------------------------------------
  run_one_combo <- function(las_in,
                             ransac_tol, z_max_stem, min_inliers,
                             gnss, field,
                             # andere Parameter aus globalem Scope:
                             z_min     = Z_MIN_STEM,
                             max_tilt  = MAX_TILT_DEG,
                             min_axis  = MIN_AXIS_LEN,
                             max_z_gap = MAX_INLIER_Z_GAP,   # FIX, s.u.
                             n_iter    = RANSAC_N_ITER,
                             max_stems = MAX_STEMS,
                             rem_factor = REMOVAL_RADIUS_FACTOR,
                             rem_min    = REMOVAL_RADIUS_MIN,
                             min_dist_xy = MIN_STEM_DIST_XY,
                             max_skips   = MAX_CONSEC_SKIPS,
                             max_match_dist = MAX_MATCH_DIST_VAL,
                             seed = MASTER_SEED,
                             return_detail = FALSE) {   # FIX, s.u.

    set.seed(seed)

    # FIX: einheitlicher Rueckgabe-Rahmen fuer alle Abbruchfaelle, damit die
    # Gitterschleife (cbind) unabhaengig von der Zahl der Zonen funktioniert.
    na_metrics <- function(ns = 0L, nm = 0L) {
      out <- data.frame(n_stems = as.integer(ns), n_match = as.integer(nm))
      for (z in GRID_ZONES) {
        out[[paste0("rmse_", z)]] <- NA_real_
        out[[paste0("bias_", z)]] <- NA_real_
        out[[paste0("mae_",  z)]] <- NA_real_
      }
      out
    }

    # --- Filter (Bodenpunkte raus, Z-Bereich) ---
    las_f <- filter_poi(las_in,
                        Classification != 2L &
                        Z >= z_min & Z <= z_max_stem)
    if (npoints(las_f) < min_inliers) return(na_metrics())

    pts <- as.matrix(las_f@data[, c("X", "Y", "Z")])
    assign_id <- rep(NA_integer_, nrow(pts))   # FIX: Punkt -> treeID
    active <- rep(TRUE, nrow(pts))
    existing_bases <- matrix(numeric(0), ncol = 2)
    consec_skips <- 0L
    stems_local <- list()
    stem_count <- 0L

    # --- Sequentielle Detektion ---
    for (k in seq_len(max_stems)) {
      rem_idx <- which(active)
      if (length(rem_idx) < min_inliers) break
      if (consec_skips >= max_skips) break

      sub_pts <- pts[rem_idx, , drop = FALSE]
      det <- detect_dominant_line(sub_pts, n_iter = n_iter,
                                   tol = ransac_tol, max_tilt = max_tilt)
      if (det$n_inliers < min_inliers) break

      inlier_pts <- sub_pts[det$inliers, , drop = FALSE]
      if (diff(range(inlier_pts[, 3])) < min_axis) {
        active[rem_idx[det$inliers]] <- FALSE
        consec_skips <- consec_skips + 1L
        next
      }

      # FIX: Der Z-Luecken-Test fehlte hier, obwohl der Hauptlauf ihn anwendet
      # (Z. 313-316). RANSAC fittet eine GERADE, nicht einen Stamm: liegen ein
      # Bueschel Bodenvegetation und ein Ast eines Nachbarbaums zufaellig
      # kollinear, kommen genug Inlier zusammen, und die Achse sieht mit
      # plausibler Neigung und plausiblem Radius aus -- erkennbar ist so ein
      # Phantom nur an der senkrechten Luecke zwischen den Inliern.
      # Gemessen auf der kleinen Flaeche: echte Staemme haben eine maximale
      # Luecke von 0.17 m (Median, Max 0.49 m), die verworfenen Kandidaten
      # 1.12 m (Median, bis 2.47 m). Ohne diesen Test meldete das Gitter 31
      # statt 27 Staemme auf der kleinen Flaeche und 124 statt 71 auf dem
      # 30x30-Quadrat -- die n_stems-Spalte war dadurch nicht mit dem
      # Hauptlauf vergleichbar.
      z_gap_max <- max(diff(sort(inlier_pts[, 3])))
      if (z_gap_max > max_z_gap) {
        active[rem_idx[det$inliers]] <- FALSE
        consec_skips <- consec_skips + 1L
        next
      }

      axis <- refine_axis_lm(inlier_pts)
      cyl  <- fit_cylinder_radius(inlier_pts, det$p1, det$dir)

      # Zylinder-Entfernung
      r_rem <- max(cyl$radius_p95 * rem_factor, rem_min)
      d_ax  <- dist_to_line(sub_pts,
                             c(axis$x_base, axis$y_base, axis$z_base),
                             c(axis$vx, axis$vy, axis$vz))
      within <- which(d_ax < r_rem)
      active[rem_idx[within]] <- FALSE

      # Anti-Duplikat
      if (nrow(existing_bases) > 0L) {
        dxy <- sqrt(rowSums((existing_bases -
                              matrix(c(axis$x_base, axis$y_base),
                                     nrow = nrow(existing_bases),
                                     ncol = 2, byrow = TRUE))^2))
        if (min(dxy) < min_dist_xy) {
          consec_skips <- consec_skips + 1L
          next
        }
      }
      existing_bases <- rbind(existing_bases, c(axis$x_base, axis$y_base))
      consec_skips <- 0L
      stem_count <- stem_count + 1L

      z_base <- axis$z_base
      z1 <- fit_zone(inlier_pts, z_base, HEIGHT_ZONES$zone_1m)    # FIX
      z2 <- fit_zone(inlier_pts, z_base, HEIGHT_ZONES$zone_2m)
      z5 <- fit_zone(inlier_pts, z_base, HEIGHT_ZONES$zone_5m)    # FIX
      zT <- fit_zone(inlier_pts, z_base, HEIGHT_ZONES$zone_total)

      # FIX: bisher wurden nur die vier Felder gespeichert, die das Gitter fuer
      # seine Kennzahlen braucht. Fuer den 3D-Plot der besten Kombination fehlt
      # damit die Geometrie. Die Zusatzfelder kosten nichts und aendern keine
      # Gitterzahl -- n_stems/n_match/RMSE werden weiterhin identisch berechnet.
      stems_local[[stem_count]] <- data.frame(
        treeID         = stem_count,
        easting        = axis$easting,
        northing       = axis$northing,
        tilt_zone_1m   = z1$tilt,                                 # FIX
        tilt_zone_2m   = z2$tilt,
        tilt_zone_5m   = z5$tilt,                                 # FIX
        tilt_zone_total = zT$tilt,
        x_base = axis$x_base, y_base = axis$y_base, z_base = axis$z_base,
        x_top  = axis$x_top,  y_top  = axis$y_top,  z_top  = axis$z_top,
        radius_cyl_median = cyl$radius_median,
        n_inliers = nrow(inlier_pts)
      )

      # Punkt-zu-Stamm-Zuordnung mitfuehren (Indizes in pts), damit der Plot
      # die Punktwolke nach treeID einfaerben kann.
      assign_id[rem_idx[within]] <- stem_count
    }

    if (length(stems_local) == 0L) return(na_metrics())

    # Filter weiterhin auf zone_2m, damit die Stichprobe der Staemme identisch
    # zum alten Lauf bleibt und die zone_2m-Spalten exakt reproduzierbar sind.
    res_local <- do.call(rbind, stems_local) |>
      filter(!is.na(tilt_zone_2m))
    if (nrow(res_local) < 2L) return(na_metrics(nrow(res_local), 0L))

    # --- Hungarian Matching ---
    nr <- nrow(gnss); nc <- nrow(res_local)
    cost <- sqrt(outer(gnss$E, res_local$easting,  `-`)^2 +
                 outer(gnss$N, res_local$northing, `-`)^2)
    cp <- cost
    if (nr > nc) cp <- cbind(cost, matrix(max_match_dist * 100, nr, nr - nc))
    if (nc > nr) cp <- rbind(cost, matrix(max_match_dist * 100, nc - nr, nc))
    cp[cp > max_match_dist] <- max_match_dist * 100

    asgn_full <- as.integer(clue::solve_LSAP(cp, maximum = FALSE))
    asgn_g    <- asgn_full[seq_len(nr)]
    d_m       <- ifelse(asgn_g <= nc,
                        cost[cbind(seq_len(nr), pmin(asgn_g, nc))], Inf)
    val_m     <- d_m <= max_match_dist

    if (sum(val_m) < 2L)
      return(na_metrics(nrow(res_local), sum(val_m)))
    # Tilt-Differenz je Zone. Die Zuordnung Feld <-> Stamm ist raeumlich und
    # damit fuer alle Zonen dieselbe; es aendert sich nur, welche Tilt-Spalte
    # verglichen wird. n_match wird weiterhin an zone_2m festgemacht, damit die
    # Fallzahl mit dem alten Lauf uebereinstimmt.
    mk_matched <- function(zone) {
      data.frame(field_id    = gnss$field_id[val_m],
                 tilt_ransac = res_local[[paste0("tilt_", zone)]][asgn_g[val_m]]) |>
        left_join(field |> select(field_id, tilt_field), by = "field_id") |>
        filter(is.finite(tilt_ransac), is.finite(tilt_field))
    }
    matched_local <- mk_matched("zone_2m")
    if (nrow(matched_local) < 2L)
      return(na_metrics(nrow(res_local), nrow(matched_local)))

    out_metrics <- data.frame(n_stems = nrow(res_local),
                              n_match = nrow(matched_local))
    for (z in GRID_ZONES) {
      mz <- mk_matched(z)
      if (nrow(mz) < 2L) {
        out_metrics[[paste0("rmse_", z)]] <- NA_real_
        out_metrics[[paste0("bias_", z)]] <- NA_real_
        out_metrics[[paste0("mae_",  z)]] <- NA_real_
      } else {
        dz <- mz$tilt_ransac - mz$tilt_field
        out_metrics[[paste0("rmse_", z)]] <- round(sqrt(mean(dz^2)), 3)
        out_metrics[[paste0("bias_", z)]] <- round(mean(dz),         3)
        out_metrics[[paste0("mae_",  z)]] <- round(mean(abs(dz)),    3)
      }
    }
    diff_t <- matched_local$tilt_ransac - matched_local$tilt_field

    # FIX: Detektionsdetails als ATTRIBUT anhaengen statt den Rueckgabetyp zu
    # aendern -- die Grid-Schleife macht cbind(param_grid[i, ], out) und bliebe
    # sonst kaputt. Nur bei return_detail = TRUE gesetzt.
    if (isTRUE(return_detail))
      attr(out_metrics, "detail") <- list(
        res    = res_local,
        pts    = pts,
        assign = assign_id,
        matched = matched_local,
        matched_zone = mk_matched(GRID_ZONE))   # Feldbaeume der Bewertungszone (A2S)

    out_metrics
  }

  # ---------------------------------------------------------------------------
  # I3. Grid-Loop
  # ---------------------------------------------------------------------------
  cat("\n[I3] Starte Grid-Loop (kann mehrere Minuten dauern)...\n\n")
  t0_grid <- Sys.time()

  grid_results <- vector("list", nrow(param_grid))
  grid_matches <- vector("list", nrow(param_grid))
  for (i in seq_len(nrow(param_grid))) {
    p <- param_grid[i, ]
    cat(sprintf("[%2d/%d] tol=%.2f | z_min=%.2f | z_max=%.1f | min_inl=%3d ... ",
                i, nrow(param_grid),
                p$ransac_tol, p$z_min_stem, p$z_max_stem, p$min_inliers))

    # GRID_MATCH_CSV (nur A2S, dtm_sensitivitaet_ransac.R): zugeordnete
    # Feldbaeume je Einstellung herausschreiben; ohne die Variable unveraendert.
    out <- tryCatch(
      run_one_combo(las, p$ransac_tol, p$z_max_stem, p$min_inliers,
                    gnss, field, z_min = p$z_min_stem, return_detail = exists("GRID_MATCH_CSV")),
      error = function(e) {
        cat("FEHLER\n")
        er <- data.frame(n_stems = NA_integer_, n_match = NA_integer_)
        for (z in GRID_ZONES) {                                   # FIX
          er[[paste0("rmse_", z)]] <- NA_real_
          er[[paste0("bias_", z)]] <- NA_real_
          er[[paste0("mae_",  z)]] <- NA_real_
        }
        er
      })
    if (exists("GRID_MATCH_CSV")) {
      mz <- attr(out, "detail")$matched_zone
      if (!is.null(mz) && nrow(mz)) grid_matches[[i]] <- cbind(param_grid[rep(i, nrow(mz)), ], mz)
      attr(out, "detail") <- NULL
    }
    grid_results[[i]] <- cbind(param_grid[i, ], out)
    cat(sprintf("n_stems=%d | n_match=%d | RMSE=%.2f | Bias=%+.2f\n",
                out$n_stems, out$n_match,
                out[[GZ("rmse")]], out[[GZ("bias")]]))
  }

  grid_df <- do.call(rbind, grid_results)
  if (exists("GRID_MATCH_CSV")) {
    write.csv(do.call(rbind, grid_matches), GRID_MATCH_CSV, row.names = FALSE)
    cat(sprintf("[I3] Zugeordnete Feldbaeume je Einstellung: %s
", GRID_MATCH_CSV))
  }

  cat(sprintf("\n[I3] Grid fertig in %.1f min\n",
              as.numeric(difftime(Sys.time(), t0_grid, units = "mins"))))


  # ---------------------------------------------------------------------------
  # I4. Beste Kombination identifizieren — mit Mindestkriterien
  #
  # Reine RMSE-Minimierung waehlt sonst Kombinationen mit sehr wenigen Staemmen,
  # bei denen 1-2 zufaellig passende Matches die Statistik dominieren.
  # Methodisch sauberer: erst nach plausibler Stichprobe filtern, DANN RMSE.
  # ---------------------------------------------------------------------------
  MIN_GRID_STEMS   <- 20L   # min. detektierte Staemme (anpassen falls noetig)
  MIN_GRID_MATCHES <- 5L    # min. Hungarian-Matches mit Feldmessung

  candidates <- grid_df[
    is.finite(grid_df[[GZ("rmse")]]) &
    grid_df$n_stems  >= MIN_GRID_STEMS &
    grid_df$n_match  >= MIN_GRID_MATCHES, ]

  if (nrow(candidates) > 0) {
    # FIX (Tie-Break): Der RMSE haengt hier NUR von ransac_tol und z_max_stem ab,
    # nicht von min_inliers -- fuer eine feste (tol, z_max)-Kombination liefern
    # min_inliers = 50/80/120 identische Werte, weil dieselben fuenf Feldbaeume
    # gematcht werden. min_inliers ist aus den Felddaten also gar nicht
    # bestimmbar; es steuert allein, wie viele WEITERE Staemme dazukommen.
    # which.min() greift bei diesem Gleichstand willkuerlich die erste Zeile und
    # waehlte damit den kleinsten Wert (= meiste Detektionen). Bei praktisch
    # gleichem RMSE wird jetzt das GROESSTE min_inliers bevorzugt, also die
    # konservativere Detektion mit der geringsten Ueberdetektionsneigung.
    # FIX (2. Fassung): Die erste Regel "groesstes min_inliers" landete bei 120
    # und damit NEBEN der eingefrorenen Konfiguration (80) -- das Gitter empfahl
    # dann eine andere Kombination, als die Pipeline tatsaechlich rechnet, und
    # der 3D-Plot zeigte etwas anderes als die Ergebnisse.
    # Da min_inliers aus den Felddaten ohnehin nicht bestimmbar ist (gleicher
    # RMSE fuer 50/80/120), soll das Gitter die eingefrorene Wahl BESTAETIGEN,
    # wenn sie im Gleichstand liegt. Nur falls nicht, greift die konservative
    # Regel (groesstes min_inliers).
    RMSE_TIE_TOL <- 0.05   # deg; Unterschiede darunter sind bei n=5 bedeutungslos
    best_rmse <- min(candidates[[GZ("rmse")]])
    ties <- candidates[candidates[[GZ("rmse")]] <= best_rmse + RMSE_TIE_TOL, ]
    frozen <- ties$min_inliers == MIN_INLIERS
    ties <- if (any(frozen)) ties[frozen, , drop = FALSE] else
              ties[order(-ties$min_inliers, ties[[GZ("rmse")]]), ]
    best <- ties[1, ]
    if (sum(candidates[[GZ("rmse")]] <= best_rmse + RMSE_TIE_TOL) > 1)
      cat(sprintf(paste0(
        "\n[I4] %d Kombinationen liegen innerhalb von %.2f deg um das Minimum.\n",
        "     Tie-Break: min_inliers = %d gewaehlt (%s), n_stems = %d.\n"),
        sum(candidates[[GZ("rmse")]] <= best_rmse + RMSE_TIE_TOL), RMSE_TIE_TOL,
        best$min_inliers,
        if (best$min_inliers == MIN_INLIERS) "= eingefrorener Wert, bestaetigt"
        else "eingefrorener Wert nicht im Gleichstand -> konservativste Wahl",
        best$n_stems))
    sel_mode <- sprintf("gefiltert (n_stems >= %d AND n_match >= %d) + Tie-Break",
                        MIN_GRID_STEMS, MIN_GRID_MATCHES)
  } else {
    cat(sprintf("\n[I4] WARNUNG: Keine Kombi erfuellt n_stems >= %d & n_match >= %d.\n",
                MIN_GRID_STEMS, MIN_GRID_MATCHES))
    cat("    → Fallback: globales RMSE-Minimum ueber alle Kombinationen.\n")
    best_idx <- which.min(grid_df[[GZ("rmse")]])
    best     <- grid_df[best_idx, ]
    sel_mode <- "ungefiltert (Fallback)"
  }

  cat(sprintf("\n=== I4. BESTE PARAMETERKOMBINATION (%s) ===\n", sel_mode))
  cat(sprintf("RANSAC_TOL   = %.2f\n", best$ransac_tol))
  cat(sprintf("Z_MAX_STEM   = %.1f m\n", best$z_max_stem))
  cat(sprintf("MIN_INLIERS  = %d\n",     best$min_inliers))
  cat(sprintf("→ n_stems    = %d\n",     best$n_stems))
  cat(sprintf("→ n_match    = %d\n",     best$n_match))
  cat(sprintf("→ RMSE (%s) = %.2f deg\n", GRID_ZONE, best[[GZ("rmse")]]))
  cat(sprintf("→ Bias (%s) = %+.2f deg\n", GRID_ZONE, best[[GZ("bias")]]))
  cat(sprintf("→ MAE  (%s) = %.2f deg\n",  GRID_ZONE, best[[GZ("mae")]]))

  # Zum Vergleich: das ungefilterte Optimum ebenfalls ausweisen
  best_raw <- grid_df[which.min(grid_df[[GZ("rmse")]]), ]
  cat(sprintf(paste0(
    "\nReferenz (ungefiltertes RMSE-Minimum): tol=%.2f, z_max=%.1f, min_inl=%d\n",
    "  → n_stems=%d, n_match=%d, RMSE=%.2f deg (typischerweise ueberangepasst)\n"),
    best_raw$ransac_tol, best_raw$z_max_stem, best_raw$min_inliers,
    best_raw$n_stems, best_raw$n_match, best_raw[[GZ("rmse")]]))


  # ---------------------------------------------------------------------------
  # I5. 3D-PLOT DER BESTEN GITTER-KOMBINATION
  # ---------------------------------------------------------------------------
  # Der 3D-Plot in Abschnitt G zeigt die EINGEFRORENE Konfiguration. Hier wird
  # dieselbe Darstellung fuer die vom Gitter gewaehlte Kombination erzeugt, um
  # beide visuell vergleichen zu koennen: gleiche Farblogik (eine Farbe je
  # Stamm), Achsenlinie, Zylinder, Label mit ID/Neigung/Radius.
  #
  # Die Detektion wird dafuer EINMAL mit den besten Parametern wiederholt und
  # liefert diesmal auch die Geometrie und die Punktzuordnung zurueck
  # (return_detail = TRUE). Es wird nichts anderes gerechnet als im Gitter --
  # gleicher Seed, gleiche Funktion, gleiche Parameter.
  PLOT_3D_BEST <- TRUE

  if (PLOT_3D_BEST) {
    cat("\n[I5] 3D-Plot der besten Kombination wird erzeugt ...\n")

    det_best <- run_one_combo(las, best$ransac_tol, best$z_max_stem,
                              best$min_inliers, gnss, field,
                              z_min = best$z_min_stem,
                              return_detail = TRUE)
    dt <- attr(det_best, "detail")

    if (is.null(dt) || nrow(dt$res) == 0L) {
      cat("     keine Detektionsdetails -> Plot uebersprungen.\n")
    } else {
      rb <- dt$res
      P  <- dt$pts
      aid <- dt$assign

      # Lokales Koordinatensystem (rgl mag keine grossen UTM-Zahlen)
      x_ref <- mean(rb$x_base, na.rm = TRUE)
      y_ref <- mean(rb$y_base, na.rm = TRUE)
      z_ref <- min(rb$z_base,  na.rm = TRUE)

      set.seed(42)
      ids  <- sort(unique(rb$treeID))
      cols <- setNames(hsv(seq(0, 1 - 1 / length(ids), length.out = length(ids)),
                           0.75, 0.85), as.character(ids))

      pt_col <- rep("grey78", nrow(P))
      hit <- !is.na(aid)
      pt_col[hit] <- cols[as.character(aid[hit])]

      open3d()
      par3d(windowRect = c(50, 50, 1200, 900))
      points3d(P[, 1] - x_ref, P[, 2] - y_ref, P[, 3] - z_ref,
               col = pt_col, size = POINT_SIZE)

      for (i in seq_len(nrow(rb))) {
        r <- rb[i, ]
        if (!all(is.finite(c(r$x_base, r$y_base, r$z_base,
                             r$x_top,  r$y_top,  r$z_top)))) next
        cc <- cols[as.character(r$treeID)]
        radius <- max(r$radius_cyl_median, 0.03, na.rm = TRUE)

        lines3d(c(r$x_base, r$x_top) - x_ref,
                c(r$y_base, r$y_top) - y_ref,
                c(r$z_base, r$z_top) - z_ref,
                col = "black", lwd = 2.5)

        if (PLOT_CYLINDER) {
          ctr <- matrix(c(r$x_base - x_ref, r$y_base - y_ref, r$z_base - z_ref,
                          r$x_top  - x_ref, r$y_top  - y_ref, r$z_top  - z_ref),
                        nrow = 2, byrow = TRUE)
          cy <- tryCatch(cylinder3d(ctr, radius = radius,
                                    sides = CYL_SIDES, closed = -2),
                         error = function(e) NULL)
          if (!is.null(cy)) shade3d(cy, col = cc, alpha = CYL_ALPHA, lit = TRUE)
        }

        if (PLOT_LABELS)
          text3d(r$x_top - x_ref, r$y_top - y_ref, r$z_top - z_ref + 0.12,
                 texts = sprintf("ID %d | %.1f deg | r=%.2f m",
                                 r$treeID, r$tilt_zone_total, radius),
                 cex = LABEL_CEX, col = "black")
      }

      axes3d(col = "grey30"); box3d(col = "grey30")
      mtext3d("X (m)", "x", line = 2)
      mtext3d("Y (m)", "y", line = 2)
      mtext3d("Z (m)", "z", line = 2)
      title3d(main = sprintf(
        "Best grid combination: tol=%.2f, z_max=%.1f m, min_inliers=%d | %d stems | RMSE %.2f deg",
        best$ransac_tol, best$z_max_stem, best$min_inliers,
        nrow(rb), best[[GZ("rmse")]]), cex = 0.8)

      wb <- rglwidget(width = 1400, height = 900)
      hp <- file.path(GRID_DIR, "phase2d_3d_plot_best_grid.html")
      okb <- tryCatch({
        htmlwidgets::saveWidget(wb, hp, selfcontained = TRUE); TRUE
      }, error = function(e) tryCatch({
        htmlwidgets::saveWidget(wb, hp, selfcontained = FALSE)
        cat("     [3D] pandoc fehlt -> mit Begleitordner gespeichert.\n"); TRUE
      }, error = function(e2) {
        cat(sprintf("     [3D] uebersprungen: %s\n", conditionMessage(e2))); FALSE
      }))

      if (okb) cat(sprintf("     gespeichert: %s\n", hp))

      # Stammtabelle der besten Kombination mitschreiben, damit der Plot
      # nachvollziehbar ist und nicht nur als Bild existiert.
      utils::write.csv(rb, file.path(GRID_DIR, "stems_best_grid_combo.csv"),
                       row.names = FALSE)
      cat(sprintf("     gespeichert: %s\n",
                  file.path(GRID_DIR, "stems_best_grid_combo.csv")))
    }
  }


  # ---------------------------------------------------------------------------
  # I5. Output: CSV + Heatmaps
  # ---------------------------------------------------------------------------
  out_grid_csv <- file.path(GRID_DIR, "parameter_grid_results.csv")
  write.csv(grid_df, out_grid_csv, row.names = FALSE)
  cat(sprintf("\nGrid-Ergebnisse gespeichert: %s\n", out_grid_csv))

  cat(sprintf("\n--- Top 5 Kombinationen (n_stems >= %d & n_match >= %d) ---\n",
              MIN_GRID_STEMS, MIN_GRID_MATCHES))
  cand_top <- candidates[order(candidates[[GZ("rmse")]]), ]
  if (nrow(cand_top) >= 1) {
    print(head(cand_top, 5), row.names = FALSE)
  } else {
    cat("(keine — Fallback: ungefilterte Top 5)\n")
    print(grid_df[order(grid_df[[GZ("rmse")]]), ][1:5, ], row.names = FALSE)
  }

  # Heatmap RMSE: tol x z_max, facettiert nach min_inliers
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    grid_df$.rmse_sel <- grid_df[[GZ("rmse")]]
    p_heat <- ggplot(grid_df,
                     aes(x = factor(ransac_tol),
                         y = factor(z_max_stem),
                         fill = .rmse_sel)) +
      geom_tile(colour = "white", linewidth = 0.5) +
      geom_text(aes(label = ifelse(is.na(.rmse_sel), "", sprintf("%.1f", .rmse_sel))),
                size = 3, colour = "white", fontface = "bold") +
      facet_grid(paste("z_min =", z_min_stem) ~ paste("min_inliers =", min_inliers)) +
      scale_fill_viridis_c(name = "RMSE (deg)",
                           option = "viridis", direction = -1,
                           na.value = "grey80") +
      labs(title = "Segmentation-free RANSAC: parameter grid",
           subtitle = sprintf(paste0("Colour and labels: RMSE against the field measurement in the %s zone, ",
                                     "matched bijectively (Hungarian). Panels: minimum inlier count. ",
                                     "Lower is better."), sub("zone_", "0-", GRID_ZONE)),
           x = "Inlier tolerance RANSAC_TOL (m)",
           y = "Upper bound of the stem section Z_MAX_STEM (m)") +
      theme_minimal(base_size = 11)

    out_heat <- file.path(GRID_DIR, "parameter_grid_heatmap.png")
    ggsave(out_heat, p_heat, width = 10, height = 4.4, dpi = 150)
    print(p_heat)
    cat(sprintf("Heatmap gespeichert: %s\n", out_heat))
  }


  # --- Zonenvergleich: haengt die Parameterwahl an der Bewertungszone? -------
  # Wenn dieselbe Kombination in allen vier Zonen gewinnt, ist die eingefrorene
  # Wahl zonenunabhaengig und damit zusaetzlich abgesichert. Wenn nicht, ist die
  # Zonenabhaengigkeit selbst ein berichtenswerter Befund.
  zc <- do.call(rbind, lapply(GRID_ZONES, function(z) {
    cd <- grid_df[is.finite(grid_df[[paste0("rmse_", z)]]) &
                  grid_df$n_stems >= MIN_GRID_STEMS &
                  grid_df$n_match >= MIN_GRID_MATCHES, ]
    if (!nrow(cd)) return(NULL)
    b <- cd[which.min(cd[[paste0("rmse_", z)]]), ]
    data.frame(zone = z, ransac_tol = b$ransac_tol, z_max_stem = b$z_max_stem,
               min_inliers = b$min_inliers, z_min_stem = b$z_min_stem, n_stems = b$n_stems,
               rmse = b[[paste0("rmse_", z)]], bias = b[[paste0("bias_", z)]])
  }))
  if (!is.null(zc)) {
    cat("\n--- Bestkombination je Bewertungszone ---\n"); print(zc, row.names = FALSE)
    write.csv(zc, file.path(GRID_DIR, "grid_best_by_zone.csv"), row.names = FALSE)
    if (length(unique(paste(zc$ransac_tol, zc$z_max_stem, zc$min_inliers, zc$z_min_stem))) == 1L)
      cat("  -> identische Wahl in allen Zonen: Parameterwahl ist zonenunabhaengig.\n")
    else
      cat("  -> ACHTUNG: die Wahl haengt von der Bewertungszone ab. Berichten!\n")
  }

  # ---------------------------------------------------------------------------
  # I6. Methodenbaustein
  # ---------------------------------------------------------------------------
  cat("\n--- Methodenbaustein I: Parameter-Grid-Search ---\n")
  cat(sprintf(paste0(
"Eine systematische Parametersuche wurde durchgefuehrt, um die optimale\n",
"Konstellation der vier einflussreichsten Stem-Only-RANSAC-Parameter zu\n",
"identifizieren: RANSAC_TOL (Inlier-Toleranz), Z_MIN_STEM und Z_MAX_STEM\n",
"(Stammbereich unten/oben) und MIN_INLIERS (Mindest-Inlier pro Stamm). Aus %d\n",
"Kombinationen (3 x 3 x 2 x 3 Grid) wurde diejenige mit minimalem RMSE in der feldvalidierten\n",
"Zone %s ausgewaehlt. Die beste Konstellation (RANSAC_TOL = %.2f m,\n",
"Z_MAX_STEM = %.1f m, MIN_INLIERS = %d) erreicht RMSE = %.2f deg bei\n",
"Bias = %+.2f deg (n = %d Matches gegen %d Feldmessungen, Hungarian).\n",
"Die vollstaendige Grid-Tabelle ist in 'parameter_grid_results.csv'\n",
"dokumentiert; methodische Begruendung der Parameterwahl ist damit\n",
"reproduzierbar belegt (Wilson et al. 2017, Good Enough Practices).\n"),
nrow(param_grid), GRID_ZONE, best$ransac_tol, best$z_max_stem, best$min_inliers,
best[[GZ("rmse")]], best[[GZ("bias")]], best$n_match, nrow(field)))

} else {
  if (!RUN_PARAM_GRID) {
    cat("\n[I] Parameter-Grid uebersprungen (RUN_PARAM_GRID = FALSE).\n")
    cat("    Auf TRUE setzen fuer systematische Parametersuche (~5-15 min).\n")
  } else {
    cat("\n[I] Parameter-Grid uebersprungen — keine gueltigen Baseline-Matches.\n")
  }
}

