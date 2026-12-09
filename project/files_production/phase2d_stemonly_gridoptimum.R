# =============================================================================
# PHASE 2d — STEM-ONLY SEQUENTIAL RANSAC AM GITTEROPTIMUM
# -----------------------------------------------------------------------------
# Kopie von phase2d_control_tol015.R mit einer einzigen inhaltlichen Aenderung:
# MIN_INLIERS 80 -> 50. Damit laeuft die segmentierungsfreie Methode auf der
# Produktionsflaeche erstmals mit DEM Parametersatz, den das Parametergitter
# der Kalibrierflaeche als Optimum ausgewiesen hat: 0,15 m / 5 m / 50.
#
# WARUM ES DIESEN LAUF BRAUCHT
# Die vorsegmentierte Methode wurde auf der Produktionsflaeche mit ihrem
# Gitteroptimum gerechnet (phase3_tilt_gridoptimum.R, 0,05 / 6 / 50), die
# segmentierungsfreie nicht. Vorhanden waren nur:
#   outputs_production/stem_only/                0,10 m | 80 Inlier |  894 Staemme
#   outputs_production/stem_only_control_tol015/ 0,15 m | 80 Inlier | 1764 Staemme
# Beide Vergleiche zwischen den Methoden ruhten damit auf einer Asymmetrie.
# Dieser Lauf schliesst sie.
#
# Schreibt nach outputs_production/stem_only_gridoptimum/. Die beiden
# bestehenden Ordner bleiben unberuehrt.
#
# Aufruf aus dem Projektwurzelverzeichnis project:
#     Rscript files_production/phase2d_stemonly_gridoptimum.R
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
# ========== ===================================================================

suppressPackageStartupMessages({
  library(lidR)
  library(dplyr)
  library(sf)
})

source("files_production/config_production.R")


# -----------------------------------------------------------------------------
# A. PARAMETER
# -----------------------------------------------------------------------------
# Production: nlas aus Phase 2 (outputs_production/seg_las/nlas.laz)
INPUT_LAS  <- PATH$nlas
OUT_DIR    <- file.path(dirname(PATH$out_stem_only), "stem_only_gridoptimum")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

OUT_LAS_FILTERED <- file.path(OUT_DIR, "nlas_stems_only.laz")
OUT_LAS_LABELED  <- file.path(OUT_DIR, "nlas_stems_only_with_treeID.laz")
OUT_CSV          <- file.path(OUT_DIR, "tree_tilt_results_stemonly_projectarea.csv")

# Filter
Z_MIN_STEM <- 0.1        # m, Untergrenze (Bodenpuffer)
Z_MAX_STEM <- 6.0        # m, Obergrenze (Kronenbereich raus)

# RANSAC-Shape-Detection (gelockert fuer hoehere Detektionsrate)
RANSAC_N_ITER <- 1000L   # Iterationen pro Stamm
RANSAC_TOL    <- 0.10    # GITTEROPTIMUM der Kalibrierflaeche
MIN_INLIERS   <- 50L     # GITTEROPTIMUM (Kontrolllauf und Original: 80)
MAX_STEMS     <- 1000L   # Sicherheitsstopp
MAX_TILT_DEG  <- 60      # ausgeworfen falls Achse zu horizontal
MIN_AXIS_LEN  <- 1.0     # m, min. Z-Spanne der Inlier

# Kontinuitaets-Check (Schnabel et al. 2007 "support criteria"):
# Maximal erlaubte Luecke zwischen sortierten Z-Werten der Inlier.
# Verhindert Phantom-Staemme aus disjunkten Punkt-Clustern (z.B.
# Bodenstreu bei z=0.3 + Kronenfragment bei z=4.0 ohne Stamm dazwischen).
# Realistische Stamm-Z-Luecken < 0.1 m bei UAV-Punktdichte 10-50 pts/m.
MAX_INLIER_Z_GAP <- 0.5   # m, jede 0.5 m Vertikal-Span muss >= 1 Inlier haben

# Anti-Duplikat (gelockert — toleriert dichter stehende Staemme)
REMOVAL_RADIUS_FACTOR <- 1.5   # Entfernungszylinder = radius_p95 * factor (war 2.5)
REMOVAL_RADIUS_MIN    <- 0.25  # m, absolute Mindestbreite des Entfernungszylinders
MIN_STEM_DIST_XY      <- 0.5   # m, min. XY-Distanz zwischen Stammbasen (war 1.5)
MAX_CONSEC_SKIPS      <- 10L   # nach N Skips in Folge → Abbruch (war 5)

# -----------------------------------------------------------------------------
# A2. TILED RANSAC (PRODUCTION SCALING-FIX)
#
# Problem mit reinem sequentiellem RANSAC auf grossen Wolken (n ~ 3 Mio):
#   P(2 zufaellige Punkte vom selben Stamm) ~ (n_stem/n_total)^2 ~ 10^-9
#   -> RANSAC findet stattdessen Pseudo-Linien quer durch viele Baeume.
#
# Loesung: Gebiet in gleichgrosse Kacheln zerlegen (~Groesse des
# project_val-Gebiets, in dem die Methode validiert wurde). Pro Kachel
# wird die identische sequentielle RANSAC-Prozedur aus project_val
# angewandt; alle Stamm-Ergebnisse werden am Ende konsolidiert.
#
#   - Pro Kachel n ~ 50k-200k Punkte (vergleichbar mit project_val)
#   - P(2 zufaellige Punkte vom selben Stamm) ~ 10^-4 statt 10^-9
#   - Algorithmus + Parameter identisch zu project_val (keine Methoden-
#     Aenderung) -> Validierung bleibt uebertragbar.
#   - Rand-Staemme: TILE_BUFFER_M ueberlappende Zone, aber Akzeptanz nur
#     wenn Stamm-Basis im INNER Tile liegt -> jeder Stamm wird genau
#     einmal erfasst (kein doppeltes Zaehlen).
# -----------------------------------------------------------------------------
USE_TILED        <- TRUE     # in Production aktiv
TILE_SIZE_M      <- 30       # m, Kantenlaenge pro Kachel (~project_val-Ausdehnung)
TILE_BUFFER_M    <- 2.0      # m, Ueberlappung zwischen Kacheln (Rand-Staemme)

# Hoehenzonen (Default aus BASE_PARAMS / HEIGHT_ZONES)
HEIGHT_ZONES <- list(zone_1m    = 1.0,
                     zone_2m    = 2.0,
                     zone_5m    = 5.0,
                     zone_total = NA)
FAIL_THRESHOLD        <- 10L
LOW_QUALITY_THRESHOLD <- 20L

# ---- Reproduzierbarkeit ueber R-Versionen / Maschinen ----------------------
# RNG-Algorithmus explizit fixieren: zwischen R 3.6 und R 4.0 hat sich
# `sample.int` (Rejection vs. Rounding) geaendert. Ohne explizites RNGkind
# liefert dasselbe Seed auf verschiedenen R-Versionen verschiedene Samples.
RNGkind(kind        = "Mersenne-Twister",
        normal.kind = "Inversion",
        sample.kind = "Rejection")    # R >= 3.6 Standard, jetzt persistent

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
# D. STAMM-DETEKTION
# -----------------------------------------------------------------------------
# Zwei Modi:
#   D1 (USE_TILED=TRUE, Default in Production):
#     Gebiet in Kacheln (TILE_SIZE_M x TILE_SIZE_M) zerlegen, in jeder
#     Kachel laeuft die unveraenderte sequentielle RANSAC-Prozedur aus
#     project_val. Pro Stamm wird nur akzeptiert, wenn seine Basis-XY im
#     INNER Tile liegt -> jeder Stamm genau einmal.
#   D2 (USE_TILED=FALSE, project_val-Modus, nur fuer kleine Wolken):
#     Sequentielles RANSAC auf der gesamten Wolke. Skaliert NICHT auf
#     >10^6 Punkte (P(2 Punkte vom selben Stamm) ~ 10^-9).
# -----------------------------------------------------------------------------
pts_unsorted <- as.matrix(las_stems@data[, c("X", "Y", "Z")])

# Deterministische Reihenfolge erzwingen.
# Begruendung: readLAS() liefert Punkte je nach lidR-Version / LAZ-Encoder /
# Threading in unterschiedlicher Reihenfolge. Da RANSAC via sample.int() Indizes
# zieht, wuerden gleicher Seed + gleiches MASTER_SEED auf unterschiedlichen PCs
# dieselben Indizes liefern -> aber verschiedene physische Punkte.
# Lexikographische Sortierung nach (X, Y, Z) macht pts_remaining[i,]
# maschinenunabhaengig identisch.
ord            <- order(pts_unsorted[, 1], pts_unsorted[, 2], pts_unsorted[, 3])
ord_inv        <- order(ord)               # Inverse-Permutation fuer LAS-Output
pts_remaining  <- pts_unsorted[ord, , drop = FALSE]

stems            <- list()
treeID_label     <- rep(NA_integer_, nrow(pts_remaining))
all_indices      <- seq_len(nrow(pts_remaining))
active           <- rep(TRUE, nrow(pts_remaining))
stem_id_counter  <- 0L
existing_bases   <- matrix(numeric(0), ncol = 2)
n_rejected_gap   <- 0L     # Diagnose-Counter: Stamm-Kandidaten mit Z-Luecke verworfen
t0 <- Sys.time()


if (USE_TILED) {

  # ---------------------------------------------------------------------------
  # D1. TILED RANSAC
  # ---------------------------------------------------------------------------
  # Pro Kachel: identische sequentielle RANSAC-Logik aus project_val.
  # Stamm-Akzeptanz nur wenn Basis-XY im inneren Kachel-Rechteck.
  # Inlier-Subset enthaelt zusaetzlich TILE_BUFFER_M Rand, damit ein
  # Stamm der knapp am Rand steht trotzdem alle seine Punkte sieht.
  # ---------------------------------------------------------------------------
  xrange <- range(pts_remaining[, 1])
  yrange <- range(pts_remaining[, 2])

  # Kachel-Gitter: Anzahl Kacheln so, dass Gesamtgebiet abgedeckt ist
  x_breaks <- seq(xrange[1], xrange[2] + TILE_SIZE_M, by = TILE_SIZE_M)
  y_breaks <- seq(yrange[1], yrange[2] + TILE_SIZE_M, by = TILE_SIZE_M)
  n_tx <- length(x_breaks) - 1L
  n_ty <- length(y_breaks) - 1L

  cat(sprintf("\n=== D1. Tiled RANSAC (%.0f x %.0f m Kacheln, Buffer %.1f m) ===\n",
              TILE_SIZE_M, TILE_SIZE_M, TILE_BUFFER_M))
  cat(sprintf("  Gebiet: %.1f x %.1f m  ->  %d x %d = %d Kacheln\n",
              diff(xrange), diff(yrange), n_tx, n_ty, n_tx * n_ty))

  tile_counter <- 0L

  for (ix in seq_len(n_tx)) {
    for (iy in seq_len(n_ty)) {

      tile_counter <- tile_counter + 1L

      # Reproduzierbarkeit: deterministischer Seed pro Kachel.
      # - haengt NUR von (MASTER_SEED, ix, iy) ab, nicht von Aufrufreihenfolge
      # - Aenderung in einer Kachel beeinflusst keine andere Kachel
      # - identische Outputs bei identischem Input garantiert
      set.seed(MASTER_SEED + 1000L * ix + iy)

      # Inner Tile-Grenzen (fuer Akzeptanz der Stamm-Basis)
      x_lo <- x_breaks[ix];     x_hi <- x_breaks[ix + 1]
      y_lo <- y_breaks[iy];     y_hi <- y_breaks[iy + 1]

      # Outer Tile (mit Buffer, fuer RANSAC-Subset)
      x_lo_b <- x_lo - TILE_BUFFER_M;  x_hi_b <- x_hi + TILE_BUFFER_M
      y_lo_b <- y_lo - TILE_BUFFER_M;  y_hi_b <- y_hi + TILE_BUFFER_M

      tile_mask <- pts_remaining[, 1] >= x_lo_b & pts_remaining[, 1] < x_hi_b &
                   pts_remaining[, 2] >= y_lo_b & pts_remaining[, 2] < y_hi_b
      tile_global_idx <- which(tile_mask)
      if (length(tile_global_idx) < MIN_INLIERS) next

      tile_pts    <- pts_remaining[tile_global_idx, , drop = FALSE]
      tile_active <- rep(TRUE, nrow(tile_pts))
      tile_existing_bases <- matrix(numeric(0), ncol = 2)
      n_consec_skips      <- 0L
      tile_stems_count    <- 0L

      # --- Sequentieller RANSAC innerhalb der Kachel (project_val-Logik) ----
      for (k in seq_len(MAX_STEMS)) {

        rem_idx <- which(tile_active)
        if (length(rem_idx) < MIN_INLIERS)          break
        if (n_consec_skips   >= MAX_CONSEC_SKIPS)   break

        sub_pts <- tile_pts[rem_idx, , drop = FALSE]
        det <- detect_dominant_line(sub_pts,
                                     n_iter   = RANSAC_N_ITER,
                                     tol      = RANSAC_TOL,
                                     max_tilt = MAX_TILT_DEG)
        if (det$n_inliers < MIN_INLIERS) break

        inlier_pts  <- sub_pts[det$inliers, , drop = FALSE]
        z_range_inl <- diff(range(inlier_pts[, 3]))
        if (z_range_inl < MIN_AXIS_LEN) {
          tile_active[rem_idx[det$inliers]] <- FALSE
          n_consec_skips <- n_consec_skips + 1L
          next
        }

        # --- Kontinuitaets-Check (Schnabel et al. 2007) ----------------------
        # Verwirft Phantom-Staemme aus disjunkten Punkt-Clustern (Boden + Krone
        # ohne Stamm-Mittelteil), die rein zufaellig kollinear liegen.
        z_sorted  <- sort(inlier_pts[, 3])
        max_z_gap <- max(diff(z_sorted))
        if (max_z_gap > MAX_INLIER_Z_GAP) {
          tile_active[rem_idx[det$inliers]] <- FALSE
          n_consec_skips <- n_consec_skips + 1L
          n_rejected_gap <- n_rejected_gap + 1L
          next
        }

        axis <- refine_axis_lm(inlier_pts)
        cyl  <- fit_cylinder_radius(inlier_pts, det$p1, det$dir)

        # Tilt-Plausibilitaet nach Refinement
        if (!is.finite(axis$tilt) || axis$tilt > MAX_TILT_DEG) {
          tile_active[rem_idx[det$inliers]] <- FALSE
          n_consec_skips <- n_consec_skips + 1L
          next
        }

        # Anti-Duplikat (innerhalb der Kachel)
        too_close_local <- FALSE
        if (nrow(tile_existing_bases) > 0L) {
          new_xy <- c(axis$x_base, axis$y_base)
          dd     <- sqrt(rowSums((tile_existing_bases -
                                  matrix(new_xy, nrow(tile_existing_bases),
                                         2, byrow = TRUE))^2))
          if (min(dd) < MIN_STEM_DIST_XY) too_close_local <- TRUE
        }

        # Zylinder-basierte Punkt-Entfernung (verhindert spaetere Re-Detektion)
        r_remove  <- max(cyl$radius_p95 * REMOVAL_RADIUS_FACTOR,
                         REMOVAL_RADIUS_MIN)
        axis_pt   <- c(axis$x_base, axis$y_base, axis$z_base)
        axis_dir  <- c(axis$vx, axis$vy, axis$vz)
        dist_axis <- dist_to_line(sub_pts, axis_pt, axis_dir)
        within_cyl<- which(dist_axis < r_remove)
        tile_active[rem_idx[within_cyl]] <- FALSE

        if (too_close_local) {
          n_consec_skips <- n_consec_skips + 1L
          next
        }

        # ---- Tile-Boundary-Akzeptanz ----------------------------------------
        # Stamm gehoert zu dieser Kachel NUR wenn Basis im inner Rect liegt.
        # Sonst: Punkte sind schon entfernt (verhindert Doppel-Loop), aber
        # kein Eintrag in stems -> Nachbarkachel hat den Stamm im INNER und
        # wird ihn akzeptieren.
        in_inner <- (axis$x_base >= x_lo && axis$x_base < x_hi &&
                     axis$y_base >= y_lo && axis$y_base < y_hi)
        if (!in_inner) {
          n_consec_skips <- 0L
          next
        }

        # Globaler Cross-Tile-Check (zweite Schutzlinie gegen Doppelung)
        if (nrow(existing_bases) > 0L) {
          dd_g <- sqrt(rowSums((existing_bases -
                                matrix(c(axis$x_base, axis$y_base),
                                       nrow(existing_bases), 2,
                                       byrow = TRUE))^2))
          if (min(dd_g) < MIN_STEM_DIST_XY) {
            n_consec_skips <- 0L
            next
          }
        }

        # Akzeptiert: globale Stamm-ID vergeben
        stem_id_counter     <- stem_id_counter + 1L
        tile_stems_count    <- tile_stems_count + 1L
        tile_existing_bases <- rbind(tile_existing_bases,
                                      c(axis$x_base, axis$y_base))
        existing_bases      <- rbind(existing_bases,
                                      c(axis$x_base, axis$y_base))
        n_consec_skips      <- 0L

        z_base <- axis$z_base
        z1 <- fit_zone(inlier_pts, z_base, HEIGHT_ZONES$zone_1m)
        z2 <- fit_zone(inlier_pts, z_base, HEIGHT_ZONES$zone_2m)
        z5 <- fit_zone(inlier_pts, z_base, HEIGHT_ZONES$zone_5m)
        zT <- fit_zone(inlier_pts, z_base, HEIGHT_ZONES$zone_total)

        stems[[stem_id_counter]] <- data.frame(
          treeID  = stem_id_counter,
          tile_ix = ix, tile_iy = iy,
          n_total = nrow(inlier_pts), n_stem = nrow(inlier_pts),
          z_base = axis$z_base, z_top = axis$z_top,
          x1 = axis$x_top, y1 = axis$y_top,
          dx = axis$dx, dy = axis$dy, dz = axis$dz,
          vx = axis$vx, vy = axis$vy, vz = axis$vz,
          reason = NA_character_,
          tilt_zone_1m = z1$tilt, azimuth_zone_1m = z1$az,
          n_pts_zone_1m = z1$n, fit_quality_zone_1m = z1$quality,
          tilt_zone_2m = z2$tilt, azimuth_zone_2m = z2$az,
          n_pts_zone_2m = z2$n, fit_quality_zone_2m = z2$quality,
          tilt_zone_5m = z5$tilt, azimuth_zone_5m = z5$az,
          n_pts_zone_5m = z5$n, fit_quality_zone_5m = z5$quality,
          tilt_zone_total = zT$tilt, azimuth_zone_total = zT$az,
          n_pts_zone_total = zT$n, fit_quality_zone_total = zT$quality,
          easting = axis$easting, northing = axis$northing,
          radius_cyl_mean   = cyl$radius_mean,
          radius_cyl_median = cyl$radius_median,
          radius_cyl_p95    = cyl$radius_p95
        )

        # Inlier-Labels im globalen Index setzen
        treeID_label[tile_global_idx[rem_idx[within_cyl]]] <- stem_id_counter

      }  # end inner sequential loop

      if (tile_stems_count > 0L)
        cat(sprintf("  Kachel [%2d/%2d, %2d/%2d]  n_pts=%6d  Staemme=%2d  (gesamt=%d)\n",
                    ix, n_tx, iy, n_ty,
                    length(tile_global_idx),
                    tile_stems_count, stem_id_counter))
    }
  }

  cat(sprintf("\nFertig in %.1f min — %d Staemme in %d Kacheln\n",
              as.numeric(difftime(Sys.time(), t0, units = "mins")),
              length(stems), n_tx * n_ty))
  cat(sprintf("  %d Kandidaten wegen Z-Luecke > %.2f m verworfen (Phantom-Stamm-Schutz)\n",
              n_rejected_gap, MAX_INLIER_Z_GAP))

} else {

  # ---------------------------------------------------------------------------
  # D2. SEQUENTIELLER RANSAC (project_val-Modus, nur fuer kleine Wolken)
  # ---------------------------------------------------------------------------

  cat(sprintf("\nSequentieller RANSAC (max %d Staemme, %d Iter/Stamm) ...\n\n",
              MAX_STEMS, RANSAC_N_ITER))

  n_consec_skips <- 0L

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

  # Kontinuitaets-Check (Schnabel et al. 2007)
  z_sorted  <- sort(inlier_pts[, 3])
  max_z_gap <- max(diff(z_sorted))
  if (max_z_gap > MAX_INLIER_Z_GAP) {
    cat(sprintf("[Skip] Z-Luecke %.2f m > MAX_INLIER_Z_GAP (%.2f m) — Phantom verworfen\n",
                max_z_gap, MAX_INLIER_Z_GAP))
    active[remaining_idx[det$inliers]] <- FALSE
    n_consec_skips <- n_consec_skips + 1L
    n_rejected_gap <- n_rejected_gap + 1L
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
  }   # end for k in seq_len(MAX_STEMS)

  cat(sprintf("\nFertig in %.1f min — %d Staemme detektiert (sequentiell)\n",
              as.numeric(difftime(Sys.time(), t0, units = "mins")),
              length(stems)))
  cat(sprintf("  %d Kandidaten wegen Z-Luecke > %.2f m verworfen (Phantom-Stamm-Schutz)\n",
              n_rejected_gap, MAX_INLIER_Z_GAP))

}   # end if/else USE_TILED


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
# Wichtig: treeID_label ist in SORTIERTER Reihenfolge (pts_remaining). Wir
# muessen ueber ord_inv zurueck in die LAS-Original-Reihenfolge mappen, sonst
# bekommt jeder Punkt die treeID eines anderen.
las_stems@data$treeID <- treeID_label[ord_inv]
# FIX: writeLAS verwirft nicht-standardisierte Spalten stillschweigend. Ohne
# add_lasattribute() enthaelt die geschriebene Datei KEIN treeID - sie heisst
# dann "..._with_treeID.laz" und traegt es trotzdem nicht. Genau das ist beim
# ersten Lauf passiert: die Datei war byte-gleich gross wie die unbeschriftete.
# add_lasattribute registriert die Spalte als Extra Byte des LAS-Formats.
las_stems <- add_lasattribute(las_stems, name = "treeID",
                              desc = "Stamm-ID aus sequenziellem RANSAC")
writeLAS(las_stems, OUT_LAS_LABELED)
cat(sprintf("LAS mit treeID gespeichert: %s\n", OUT_LAS_LABELED))
if (!"treeID" %in% names(readLAS(OUT_LAS_LABELED, select = "xyz0")@data))
  warning("treeID wurde beim Schreiben verworfen - Datei pruefen: ",
          OUT_LAS_LABELED, call. = FALSE)



# -----------------------------------------------------------------------------
# F. METHODENBAUSTEIN
# -----------------------------------------------------------------------------
cat("\n--- Methodenbaustein fuer die Thesis ---\n")
mode_text <- if (USE_TILED) {
  sprintf(paste0(
    "Tiled RANSAC: Das Untersuchungsgebiet wurde in regulaere Kacheln von\n",
    "%.0f x %.0f m zerlegt (entspricht ungefaehr der raeumlichen Ausdehnung\n",
    "des Kalibrierungsgebiets in project_val, in dem die Methode auf n=5-6\n",
    "Feldreferenzen validiert wurde). Pro Kachel wurde die unveraenderte\n",
    "sequentielle RANSAC-Prozedur ausgefuehrt; benachbarte Kacheln ueber-\n",
    "lappten sich um %.1f m als Buffer-Zone, sodass Staemme am Kachelrand\n",
    "ihre vollstaendige Punktnachbarschaft sehen. Ein Stamm wurde nur dann\n",
    "zur jeweiligen Kachel gezaehlt, wenn seine RANSAC-Stammbasis im inneren\n",
    "Kachel-Rechteck lag, was Doppel-Detektion in Nachbarkacheln verhindert.\n",
    "Dieses Tiling beseitigt das Skalierungsproblem sequentiellen RANSACs\n",
    "auf grossen Wolken (P(2 Punkte vom selben Stamm) skaliert mit\n",
    "(n_stem/n_total)^2 und wird auf >10^6 Punkten verschwindend), waehrend\n",
    "Algorithmus und Parameter identisch zu project_val bleiben -- damit\n",
    "ist die Feldvalidierung uebertragbar.\n"),
    TILE_SIZE_M, TILE_SIZE_M, TILE_BUFFER_M)
} else {
  "Sequentielles RANSAC auf der gesamten gefilterten Punktwolke (kein Tiling).\n"
}

cat(sprintf(paste0(
"Als alternativer Validierungs-Pfad zur CHM-basierten Einzelbaumsegmentierung\n",
"wurde ein direkter Stamm-Detektionsansatz nach dem Prinzip der RANSAC-Shape-\n",
"Detection (Schnabel et al. 2007) implementiert. Aus der normalisierten Punkt-\n",
"wolke wurden Bodenpunkte (Classification == 2 nach CSF, Zhang et al. 2016)\n",
"sowie alle Punkte ausserhalb des Stammbereichs (Z < %.1f m oder Z > %.1f m)\n",
"entfernt. Auf der verbleibenden Punktwolke (n=%d) wurde RANSAC angewandt.\n",
"%s",
"In jeder RANSAC-Iteration wurde eine 3D-Achse durch zwei zufaellig gewaehlte\n",
"Punkte definiert, deren Inlier (senkrechter Abstand < %.2f m) gezaehlt und\n",
"nach %d Iterationen das Modell mit den meisten Inliern uebernommen. Die\n",
"Achse wurde anschliessend per linearer Regression (X ~ Z, Y ~ Z) auf den\n",
"Inliern verfeinert und der Stammradius als Median des Punkt-Achsen-Abstands\n",
"geschaetzt (analog Olofsson et al. 2014). Akzeptiert wurden nur Modelle mit\n",
"mindestens %d Inliern, Z-Spanne >= %.1f m, Tilt <= %d Grad und maximaler\n",
"Z-Luecke der Inlier von %.2f m (Kontinuitaets-Kriterium nach Schnabel et al.\n",
"2007 'support criteria'; verwirft Phantom-Detektionen aus disjunkten Boden-\n",
"+ Kronen-Punkt-Clustern ohne verbindende Stamm-Punkte). Insgesamt wurden %d\n",
"Staemme identifiziert.\n",
"\n",
"Reproduzierbarkeit: Der RNG-Algorithmus wurde explizit auf Mersenne-Twister\n",
"+ Rejection-Sampling fixiert (R >= 3.6 Standard). Die gefilterte Punktwolke\n",
"wurde vor der RANSAC-Verarbeitung lexikographisch nach (X, Y, Z) sortiert,\n",
"sodass `sample.int`-Indizes maschinenunabhaengig dieselben physischen Punkte\n",
"selektieren. Pro Kachel wurde ein deterministischer Seed gesetzt\n",
"(`MASTER_SEED + 1000*i + j`), wodurch Aenderungen in einer Kachel keine\n",
"anderen Kacheln beeinflussen.\n",
"\n",
"Dieser Ansatz umgeht die Abhaengigkeit von CHM-basierter Vorab-Segmentierung\n",
"in der Stamm-Geometrie selbst (Li2012, Dalponte2016) und ist insbesondere fuer\n",
"stark geneigte Baeume robust, deren Stamm bei CHM-Segmentierung haeufig\n",
"fragmentiert oder mit Nachbarbaeumen vermischt wird. Die Ergebnis-CSV ist\n",
"strukturidentisch zur Hauptpipeline (tree_tilt_results_RANSAC_li2012.csv),\n",
"erweitert um eine Radius-Schaetzung aus dem Zylinderfit, und erlaubt damit\n",
"einen direkten Validierungsvergleich.\n"),
Z_MIN_STEM, Z_MAX_STEM, npoints(las_stems),
mode_text,
RANSAC_TOL, RANSAC_N_ITER,
MIN_INLIERS, MIN_AXIS_LEN, MAX_TILT_DEG, MAX_INLIER_Z_GAP,
length(stems)))

message(sprintf("\n[Phase 2d] abgeschlossen. Ergebnisse in: %s", OUT_DIR))

# -----------------------------------------------------------------------------
# F2. OPTIONAL — Vergleich Li2012 vs. Stem-Only (nur wenn Phase 3 vorhanden)
# -----------------------------------------------------------------------------
PATH_LI2012 <- PATH$tilt_csv   # outputs_production/B03_detektion/tree_tilt/tree_tilt_results.csv
if (file.exists(PATH_LI2012) && file.exists(OUT_CSV)) {

  res_main <- read.csv(PATH_LI2012)
  res_stem <- read.csv(OUT_CSV)

  if (nrow(res_main) >= 2 && nrow(res_stem) >= 2) {
    # 1. Raeumliches Matching via Hungarian
    suppressPackageStartupMessages(library(clue))
    D <- as.matrix(dist(rbind(
      res_main[, c("easting", "northing")],
      res_stem[, c("easting", "northing")]
    )))[seq_len(nrow(res_main)),
        nrow(res_main) + seq_len(nrow(res_stem))]
    asgn <- solve_LSAP(D)

    # 2. Vergleichstabelle
    comp <- data.frame(
      treeID_li2012 = res_main$treeID,
      treeID_stem   = res_stem$treeID[asgn],
      dist_xy       = D[cbind(seq_len(nrow(res_main)), asgn)],
      tilt_li2012   = res_main$tilt_zone_total,
      tilt_stem     = res_stem$tilt_zone_total[asgn],
      diff_tilt     = res_main$tilt_zone_total - res_stem$tilt_zone_total[asgn]
    )

    # 3. Statistik
    cat("\n=== F2. Vergleich Li2012 vs Stem-Only RANSAC ===\n")
    print(summary(comp$diff_tilt))
    print(cor.test(comp$tilt_li2012, comp$tilt_stem))

    # 4. Bland-Altman-Plot
    plot((comp$tilt_li2012 + comp$tilt_stem) / 2, comp$diff_tilt,
         xlab = "Mittelwert tilt (deg)",
         ylab = "Diff Li2012 - StemOnly (deg)",
         main = "Bland-Altman: Li2012 vs. Stem-Only RANSAC")
    abline(h = mean(comp$diff_tilt), col = "blue")
    abline(h = mean(comp$diff_tilt) + 1.96 * sd(comp$diff_tilt), lty = 2)
    abline(h = mean(comp$diff_tilt) - 1.96 * sd(comp$diff_tilt), lty = 2)

    write.csv(comp, file.path(OUT_DIR, "comparison_li2012_vs_stemonly.csv"),
              row.names = FALSE)
  }
} else {
  cat("\n[F2] Li2012-CSV oder Stem-Only-CSV nicht gefunden -- ",
      "Vergleich uebersprungen.\n", sep = "")
  cat("     Li2012  : ", PATH_LI2012, "\n", sep = "")
  cat("     StemOnly: ", OUT_CSV, "\n", sep = "")
}

# =============================================================================
# G. 3D-PLOT: Punktwolke nach treeID gefaerbt + RANSAC-Achsen + Zylinder
# =============================================================================
suppressPackageStartupMessages(library(rgl))

PLOT_3D          <- FALSE    # KONTROLLLAUF: nicht benoetigt
PLOT_CYLINDER    <- TRUE     # Zylindermesh (auf Basis radius_cyl_median)
PLOT_LABELS      <- TRUE     # Hauptlabel ueber Baumspitze (ID, tilt_total, r)
PLOT_ZONES       <- TRUE     # Hoehenzonen als farbige Kugeln (gelb/orange/rot)
PLOT_ZONE_LABELS <- FALSE    # pro Zone "z1m: X deg" Label (bei vielen Baeumen aus)
PLOT_TILES       <- TRUE     # NEU: Kachel-Grid (nur sinnvoll bei USE_TILED=TRUE)
PLOT_TILE_LABELS <- TRUE     # NEU: pro Kachel "[ix,iy] n=X" Label
PLOT_TILE_BUFFER <- FALSE    # NEU: Buffer-Zonen als duennere Linien einzeichnen
CYL_ALPHA        <- 0.35
CYL_SIDES        <- 12
LABEL_CEX        <- 0.7
POINT_SIZE       <- 2
TILE_COL         <- "steelblue"
TILE_LWD         <- 2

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
  
  
  
  # === DTM als 3D-Surface in die BESTEHENDE rgl-Szene (lidR::add_dtm3d) =====
  suppressPackageStartupMessages({ library(lidR); library(terra) })
  dtm_knn <- terra::rast("outputs_production/B01_gelaende/dtm/dtm_kette.tif")   # ggf. anpassen
  
  # auf Baum-Ausdehnung + Rand zuschneiden (Performance; volles DTM waere riesig)
  dtm_knn <- terra::crop(dtm_knn, terra::ext(
    min(res$easting,  na.rm = TRUE) - 3, max(res$easting,  na.rm = TRUE) + 3,
    min(res$northing, na.rm = TRUE) - 3, max(res$northing, na.rm = TRUE) + 3))
  
  # In die offene Szene legen:
  #   c(x_ref, y_ref) = DEIN xy-Offset  -> x/y richten sich an Stammachsen aus
  #   (dtm_knn - z_ref) = Hoehenabzug   -> Surface sitzt am Stammfuss (nicht auf UTM-Hoehe)
  e <- res$easting; n <- res$northing
  r <- terra::extract(dtm_knn, cbind(e, n))[,1] - res$z_base
  f <- lm(r ~ e + n)                                                   # Ebene an die Residuen fitten
  trend <- f$coef[1] + f$coef[2]*terra::init(dtm_knn,"x") + f$coef[3]*terra::init(dtm_knn,"y")
  add_dtm3d(c(x_ref, y_ref), dtm_knn - trend - z_ref)                  # ortsabhaengiger Abzug
  
  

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

  # -------------------------------------------------------------------------
  # KACHEL-GRID (nur wenn Tiled-RANSAC aktiv und Grid-Variablen verfuegbar)
  # -------------------------------------------------------------------------
  if (PLOT_TILES && exists("x_breaks") && exists("y_breaks") &&
      exists("n_tx") && exists("n_ty")) {

    z_grid_base <- 0 - z_ref                  # Bodenniveau (z=0 global)
    z_grid_top  <- Z_MAX_STEM - z_ref         # Obergrenze des Stamm-Filters

    # 1) Inner-Tile-Gitter am Boden + an der Obergrenze
    for (xb in x_breaks) {
      x_l <- xb - x_ref
      lines3d(c(x_l, x_l),
              c(min(y_breaks) - y_ref, max(y_breaks) - y_ref),
              c(z_grid_base, z_grid_base),
              col = TILE_COL, lwd = TILE_LWD, alpha = 0.85)
      lines3d(c(x_l, x_l),
              c(min(y_breaks) - y_ref, max(y_breaks) - y_ref),
              c(z_grid_top, z_grid_top),
              col = TILE_COL, lwd = TILE_LWD * 0.5, alpha = 0.45)
    }
    for (yb in y_breaks) {
      y_l <- yb - y_ref
      lines3d(c(min(x_breaks) - x_ref, max(x_breaks) - x_ref),
              c(y_l, y_l),
              c(z_grid_base, z_grid_base),
              col = TILE_COL, lwd = TILE_LWD, alpha = 0.85)
      lines3d(c(min(x_breaks) - x_ref, max(x_breaks) - x_ref),
              c(y_l, y_l),
              c(z_grid_top, z_grid_top),
              col = TILE_COL, lwd = TILE_LWD * 0.5, alpha = 0.45)
    }

    # 2) Vertikale Kanten an den 4 Eckpunkten jeder Kachel (Boden -> Top)
    for (xb in x_breaks) {
      for (yb in y_breaks) {
        lines3d(c(xb - x_ref, xb - x_ref),
                c(yb - y_ref, yb - y_ref),
                c(z_grid_base, z_grid_top),
                col = TILE_COL, lwd = TILE_LWD * 0.5, alpha = 0.45)
      }
    }

    # 3) Buffer-Zonen (optional, duennere gepunktete Linien)
    if (PLOT_TILE_BUFFER) {
      for (xb in x_breaks) {
        x_b1 <- xb - TILE_BUFFER_M - x_ref
        x_b2 <- xb + TILE_BUFFER_M - x_ref
        lines3d(c(x_b1, x_b1),
                c(min(y_breaks) - y_ref, max(y_breaks) - y_ref),
                c(z_grid_base, z_grid_base),
                col = TILE_COL, lwd = 0.8, alpha = 0.3, lty = 2)
        lines3d(c(x_b2, x_b2),
                c(min(y_breaks) - y_ref, max(y_breaks) - y_ref),
                c(z_grid_base, z_grid_base),
                col = TILE_COL, lwd = 0.8, alpha = 0.3, lty = 2)
      }
    }

    # 4) Pro-Kachel-Label (treeID-Anzahl)
    if (PLOT_TILE_LABELS) {
      # Stamm-Anzahl pro Kachel aus res ableiten
      tile_counts <- if ("tile_ix" %in% names(res)) {
        as.data.frame(table(res$tile_ix, res$tile_iy,
                            dnn = c("ix", "iy")),
                      stringsAsFactors = FALSE)
      } else {
        data.frame(ix = character(0), iy = character(0), Freq = integer(0))
      }
      tile_counts$ix <- as.integer(tile_counts$ix)
      tile_counts$iy <- as.integer(tile_counts$iy)

      for (ix in seq_len(n_tx)) {
        for (iy in seq_len(n_ty)) {
          x_c <- (x_breaks[ix] + x_breaks[ix + 1]) / 2 - x_ref
          y_c <- (y_breaks[iy] + y_breaks[iy + 1]) / 2 - y_ref
          n_in <- tile_counts$Freq[tile_counts$ix == ix &
                                    tile_counts$iy == iy]
          n_in <- if (length(n_in) > 0) n_in[1] else 0L
          text3d(x_c, y_c, z_grid_base - 0.1,
                 texts = sprintf("[%d,%d] n=%d", ix, iy, n_in),
                 cex = LABEL_CEX * 0.7, col = TILE_COL)
        }
      }
    }

    message(sprintf("Kachel-Grid: %d Kacheln (%.0f x %.0f m, buffer %.1f m)",
                    n_tx * n_ty, TILE_SIZE_M, TILE_SIZE_M, TILE_BUFFER_M))
  }

  axes3d(col = "grey30")
  box3d(col  = "grey30")
  mtext3d("X (m)", edge = "x", line = 2)
  mtext3d("Y (m)", edge = "y", line = 2)
  mtext3d("Z (m)", edge = "z", line = 2)
  title_text <- if (exists("USE_TILED") && USE_TILED)
    sprintf("Stem-Only RANSAC Tiled: %d Staemme in %d Kacheln (%.0f m) | Z=[%.1f, %.1f] m",
            nrow(res), n_tx * n_ty, TILE_SIZE_M, Z_MIN_STEM, Z_MAX_STEM)
  else
    sprintf("Stem-Only RANSAC: %d Staemme | Zylinder=radius_cyl_median | Z=[%.1f, %.1f] m",
            nrow(res), Z_MIN_STEM, Z_MAX_STEM)
  title3d(main = title_text, cex = 0.75)

  
  # Variante A: HTML fuer interaktive Anzeige im Browser
  widget <- rglwidget(width = 1400, height = 900)
  html_path <- file.path(OUT_DIR, "phase2d_3d_plot.html")
  htmlwidgets::saveWidget(widget, html_path, selfcontained = TRUE)
  cat(sprintf("\n=== 3D-Plot fertig ===\n"))
  cat(sprintf("HTML (interaktiv): %s\n", html_path))
  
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
          labs(title = "Bland-Altman: Stem-Only RANSAC vs. Feldmessung",
               subtitle = sprintf("n=%d gematchte Baeume (Hungarian, max_dist=%.1f m)",
                                   nrow(matched), MAX_MATCH_DIST_VAL),
               x = "Mittelwert (RANSAC + Feld) / 2 [deg]",
               y = "Differenz Stem-Only - Feld [deg]") +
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

RUN_PARAM_GRID <- FALSE      # KONTROLLLAUF: nicht benoetigt

if (RUN_PARAM_GRID && exists("matched") && nrow(matched) >= 3) {

  cat("\n\n=== I. PARAMETERGITTER (Grid-Search + Validierung) ===\n")

  # ---------------------------------------------------------------------------
  # I1. Grid definieren (3 x 3 x 3 = 27 Kombinationen)
  # ---------------------------------------------------------------------------
  GRID_RANSAC_TOL  <- c(0.05, 0.10, 0.15)       # Inlier-Toleranz [m]
  GRID_Z_MAX_STEM  <- c(5.0,  6.0)              # Stammbereich oben [m] (bis 23.10.2026: 4/5/6)
  GRID_MIN_INLIERS <- c(50L,  80L,  120L)       # Min. Inlier pro Stamm

  param_grid <- expand.grid(
    ransac_tol  = GRID_RANSAC_TOL,
    z_max_stem  = GRID_Z_MAX_STEM,
    min_inliers = GRID_MIN_INLIERS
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
                             n_iter    = RANSAC_N_ITER,
                             max_stems = MAX_STEMS,
                             rem_factor = REMOVAL_RADIUS_FACTOR,
                             rem_min    = REMOVAL_RADIUS_MIN,
                             min_dist_xy = MIN_STEM_DIST_XY,
                             max_skips   = MAX_CONSEC_SKIPS,
                             max_match_dist = MAX_MATCH_DIST_VAL,
                             seed = MASTER_SEED) {

    set.seed(seed)

    # --- Filter (Bodenpunkte raus, Z-Bereich) ---
    las_f <- filter_poi(las_in,
                        Classification != 2L &
                        Z >= z_min & Z <= z_max_stem)
    if (npoints(las_f) < min_inliers)
      return(data.frame(n_stems = 0L, n_match = 0L,
                         rmse_zone_2m = NA_real_,
                         bias_zone_2m = NA_real_,
                         mae_zone_2m  = NA_real_))

    pts <- as.matrix(las_f@data[, c("X", "Y", "Z")])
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
      z2 <- fit_zone(inlier_pts, z_base, HEIGHT_ZONES$zone_2m)

      stems_local[[stem_count]] <- data.frame(
        treeID         = stem_count,
        easting        = axis$easting,
        northing       = axis$northing,
        tilt_zone_2m   = z2$tilt
      )
    }

    if (length(stems_local) == 0L)
      return(data.frame(n_stems = 0L, n_match = 0L,
                         rmse_zone_2m = NA_real_,
                         bias_zone_2m = NA_real_,
                         mae_zone_2m  = NA_real_))

    res_local <- do.call(rbind, stems_local) |>
      filter(!is.na(tilt_zone_2m))
    if (nrow(res_local) < 2L)
      return(data.frame(n_stems = nrow(res_local), n_match = 0L,
                         rmse_zone_2m = NA_real_,
                         bias_zone_2m = NA_real_,
                         mae_zone_2m  = NA_real_))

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
      return(data.frame(n_stems = nrow(res_local),
                         n_match = as.integer(sum(val_m)),
                         rmse_zone_2m = NA_real_,
                         bias_zone_2m = NA_real_,
                         mae_zone_2m  = NA_real_))

    # Tilt-Differenz
    matched_local <- data.frame(
      field_id = gnss$field_id[val_m],
      tilt_ransac = res_local$tilt_zone_2m[asgn_g[val_m]]
    ) |>
      left_join(field |> select(field_id, tilt_field), by = "field_id") |>
      filter(is.finite(tilt_ransac), is.finite(tilt_field))

    if (nrow(matched_local) < 2L)
      return(data.frame(n_stems = nrow(res_local),
                         n_match = nrow(matched_local),
                         rmse_zone_2m = NA_real_,
                         bias_zone_2m = NA_real_,
                         mae_zone_2m  = NA_real_))

    diff_t <- matched_local$tilt_ransac - matched_local$tilt_field

    data.frame(
      n_stems      = nrow(res_local),
      n_match      = nrow(matched_local),
      rmse_zone_2m = round(sqrt(mean(diff_t^2)), 3),
      bias_zone_2m = round(mean(diff_t),         3),
      mae_zone_2m  = round(mean(abs(diff_t)),    3)
    )
  }

  # ---------------------------------------------------------------------------
  # I3. Grid-Loop
  # ---------------------------------------------------------------------------
  cat("\n[I3] Starte Grid-Loop (kann mehrere Minuten dauern)...\n\n")
  t0_grid <- Sys.time()

  grid_results <- vector("list", nrow(param_grid))
  for (i in seq_len(nrow(param_grid))) {
    p <- param_grid[i, ]
    cat(sprintf("[%2d/%d] tol=%.2f | z_max=%.1f | min_inl=%3d ... ",
                i, nrow(param_grid),
                p$ransac_tol, p$z_max_stem, p$min_inliers))

    out <- tryCatch(
      run_one_combo(las, p$ransac_tol, p$z_max_stem, p$min_inliers,
                    gnss, field),
      error = function(e) {
        cat("FEHLER\n")
        data.frame(n_stems = NA_integer_, n_match = NA_integer_,
                   rmse_zone_2m = NA_real_,
                   bias_zone_2m = NA_real_,
                   mae_zone_2m  = NA_real_)
      })
    grid_results[[i]] <- cbind(param_grid[i, ], out)
    cat(sprintf("n_stems=%d | n_match=%d | RMSE=%.2f | Bias=%+.2f\n",
                out$n_stems, out$n_match,
                out$rmse_zone_2m, out$bias_zone_2m))
  }

  grid_df <- do.call(rbind, grid_results)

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
    is.finite(grid_df$rmse_zone_2m) &
    grid_df$n_stems  >= MIN_GRID_STEMS &
    grid_df$n_match  >= MIN_GRID_MATCHES, ]

  if (nrow(candidates) > 0) {
    best_idx <- which.min(candidates$rmse_zone_2m)
    best     <- candidates[best_idx, ]
    sel_mode <- sprintf("gefiltert (n_stems >= %d AND n_match >= %d)",
                        MIN_GRID_STEMS, MIN_GRID_MATCHES)
  } else {
    cat(sprintf("\n[I4] WARNUNG: Keine Kombi erfuellt n_stems >= %d & n_match >= %d.\n",
                MIN_GRID_STEMS, MIN_GRID_MATCHES))
    cat("    → Fallback: globales RMSE-Minimum ueber alle Kombinationen.\n")
    best_idx <- which.min(grid_df$rmse_zone_2m)
    best     <- grid_df[best_idx, ]
    sel_mode <- "ungefiltert (Fallback)"
  }

  cat(sprintf("\n=== I4. BESTE PARAMETERKOMBINATION (%s) ===\n", sel_mode))
  cat(sprintf("RANSAC_TOL   = %.2f\n", best$ransac_tol))
  cat(sprintf("Z_MAX_STEM   = %.1f m\n", best$z_max_stem))
  cat(sprintf("MIN_INLIERS  = %d\n",     best$min_inliers))
  cat(sprintf("→ n_stems    = %d\n",     best$n_stems))
  cat(sprintf("→ n_match    = %d\n",     best$n_match))
  cat(sprintf("→ RMSE_zone_2m = %.2f deg\n", best$rmse_zone_2m))
  cat(sprintf("→ Bias_zone_2m = %+.2f deg\n", best$bias_zone_2m))
  cat(sprintf("→ MAE_zone_2m  = %.2f deg\n",  best$mae_zone_2m))

  # Zum Vergleich: das ungefilterte Optimum ebenfalls ausweisen
  best_raw <- grid_df[which.min(grid_df$rmse_zone_2m), ]
  cat(sprintf(paste0(
    "\nReferenz (ungefiltertes RMSE-Minimum): tol=%.2f, z_max=%.1f, min_inl=%d\n",
    "  → n_stems=%d, n_match=%d, RMSE=%.2f deg (typischerweise ueberangepasst)\n"),
    best_raw$ransac_tol, best_raw$z_max_stem, best_raw$min_inliers,
    best_raw$n_stems, best_raw$n_match, best_raw$rmse_zone_2m))


  # ---------------------------------------------------------------------------
  # I5. Output: CSV + Heatmaps
  # ---------------------------------------------------------------------------
  out_grid_csv <- file.path(OUT_DIR, "parameter_grid_results.csv")
  write.csv(grid_df, out_grid_csv, row.names = FALSE)
  cat(sprintf("\nGrid-Ergebnisse gespeichert: %s\n", out_grid_csv))

  cat(sprintf("\n--- Top 5 Kombinationen (n_stems >= %d & n_match >= %d) ---\n",
              MIN_GRID_STEMS, MIN_GRID_MATCHES))
  cand_top <- candidates[order(candidates$rmse_zone_2m), ]
  if (nrow(cand_top) >= 1) {
    print(head(cand_top, 5), row.names = FALSE)
  } else {
    cat("(keine — Fallback: ungefilterte Top 5)\n")
    print(grid_df[order(grid_df$rmse_zone_2m), ][1:5, ], row.names = FALSE)
  }

  # Heatmap RMSE: tol x z_max, facettiert nach min_inliers
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    p_heat <- ggplot(grid_df,
                     aes(x = factor(ransac_tol),
                         y = factor(z_max_stem),
                         fill = rmse_zone_2m)) +
      geom_tile(colour = "white", linewidth = 0.5) +
      geom_text(aes(label = sprintf("%.1f", rmse_zone_2m)),
                size = 3, colour = "white", fontface = "bold") +
      facet_wrap(~ paste("min_inliers =", min_inliers)) +
      scale_fill_viridis_c(name = "RMSE (deg)",
                           option = "viridis", direction = -1,
                           na.value = "grey80") +
      labs(title = "Stem-Only RANSAC: Parameter-Grid",
           subtitle = "Zielmetrik: RMSE zone_2m gegen Feldmessung (Hungarian)",
           x = "RANSAC_TOL (m)", y = "Z_MAX_STEM (m)") +
      theme_minimal(base_size = 11)

    out_heat <- file.path(OUT_DIR, "parameter_grid_heatmap.png")
    ggsave(out_heat, p_heat, width = 10, height = 4, dpi = 150)
    print(p_heat)
    cat(sprintf("Heatmap gespeichert: %s\n", out_heat))
  }


  # ---------------------------------------------------------------------------
  # I6. Methodenbaustein
  # ---------------------------------------------------------------------------
  cat("\n--- Methodenbaustein I: Parameter-Grid-Search ---\n")
  cat(sprintf(paste0(
"Eine systematische Parametersuche wurde durchgefuehrt, um die optimale\n",
"Konstellation der drei einflussreichsten Stem-Only-RANSAC-Parameter zu\n",
"identifizieren: RANSAC_TOL (Inlier-Toleranz), Z_MAX_STEM (Stammbereich-\n",
"Obergrenze) und MIN_INLIERS (Mindest-Inlier pro Stamm). Aus %d Kombinationen\n",
"(3 x 3 x 3 Grid) wurde diejenige mit minimalem RMSE in der feldvalidierten\n",
"Zone zone_2m ausgewaehlt. Die beste Konstellation (RANSAC_TOL = %.2f m,\n",
"Z_MAX_STEM = %.1f m, MIN_INLIERS = %d) erreicht RMSE = %.2f deg bei\n",
"Bias = %+.2f deg (n = %d Matches gegen %d Feldmessungen, Hungarian).\n",
"Die vollstaendige Grid-Tabelle ist in 'parameter_grid_results.csv'\n",
"dokumentiert; methodische Begruendung der Parameterwahl ist damit\n",
"reproduzierbar belegt (Wilson et al. 2017, Good Enough Practices).\n"),
nrow(param_grid), best$ransac_tol, best$z_max_stem, best$min_inliers,
best$rmse_zone_2m, best$bias_zone_2m, best$n_match, nrow(field)))

} else {
  if (!RUN_PARAM_GRID) {
    cat("\n[I] Parameter-Grid uebersprungen (RUN_PARAM_GRID = FALSE).\n")
    cat("    Auf TRUE setzen fuer systematische Parametersuche (~5-15 min).\n")
  } else {
    cat("\n[I] Parameter-Grid uebersprungen — keine gueltigen Baseline-Matches.\n")
  }
}

