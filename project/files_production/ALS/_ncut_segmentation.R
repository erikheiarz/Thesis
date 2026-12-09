# =============================================================================
# _ncut_segmentation.R — NORMALIZED-CUT-VERFEINERUNG DER EINZELBAUMSEGMENTIERUNG
#
# ZWECK
#   Stufe 3 des dreistufigen Verfahrens nach Reitberger et al. (2009): eine
#   bereits vorhandene Grobsegmentierung (Stufe 1: Dalponte/Li2012/Silva) wird
#   im 3D-Voxelraum graphentheoretisch VERFEINERT. NCut ersetzt den Segmentierer
#   also NICHT, sondern spaltet Segmente auf, die mehrere Baeume enthalten
#   (typisch: ein unterdrueckter Baum unter einem dominanten, der im CHM kein
#   eigenes Maximum besitzt). Genau daraus resultiert der in der Literatur
#   berichtete Zugewinn in der Unter-/Zwischenschicht.
#
# WARUM SEGMENTWEISE?
#   NCut braucht die Eigenwertzerlegung eines Graph-Laplace. Ueber die gesamte
#   Wolke (Mio. Punkte) ist das nicht rechenbar; innerhalb eines Grobsegments
#   (~100-300 Voxel) ist es trivial. Die Grobsegmentierung liefert damit
#   zugleich die Rechenbarkeit UND das Vorwissen.
#
# DATENSPEZIFISCHER HINWEIS (WICHTIG FUER DIE ARBEIT)
#   Das Originalverfahren nutzt Full-Waveform-Attribute (Intensitaet UND
#   Pulsbreite). Die hier vorliegende ALS enthaelt Intensitaet, aber KEINE
#   Pulsbreite/Amplitude (ReturnNumber ist zudem konstant 0, also defekt).
#   Die Aehnlichkeitsfunktion nutzt daher Geometrie + Intensitaet. Korrekt zu
#   benennen als "NCut auf Discrete-Return-Daten mit Intensitaet", NICHT als
#   das originale FW-NCut.
#
# LITERATUR
#   Shi, J. & Malik, J. (2000). Normalized cuts and image segmentation.
#     IEEE Transactions on Pattern Analysis and Machine Intelligence 22(8), 888-905.
#     -> Ursprung des NCut-Kriteriums; unverzerrtes Schnittmass (im Gegensatz zum
#        Minimum Cut, der einzelne Punkte abtrennt).
#   Reitberger, J., Schnoerr, C., Krzystek, P. & Stilla, U. (2009). 3D segmentation
#     of single trees exploiting full waveform LIDAR data. ISPRS Journal of
#     Photogrammetry and Remote Sensing 64(6), 561-574.
#     -> Uebertragung auf Forst-LiDAR; dreistufiges Verfahren (Grobsegmentierung +
#        Stammdetektion als Vorwissen + NCut); +11-17 % Detektion in unteren Schichten.
#   Yao, W., Krzystek, P. & Heurich, M. (2012). Tree species classification and
#     estimation of stem volume and DBH based on single tree extraction by
#     exploiting airborne full-waveform LiDAR data. Remote Sensing of Environment 123, 368-380.
#   von Luxburg, U. (2007). A tutorial on spectral clustering.
#     Statistics and Computing 17(4), 395-416.
#     -> Herleitung ueber den normalisierten Laplace / Fiedler-Vektor.
# =============================================================================


# --- Voxelisierung -----------------------------------------------------------
# Fasst die Punkte eines Segments zu belegten Voxeln zusammen. Je Voxel werden
# Schwerpunkt, mittlere Intensitaet und die zugehoerigen Punktindizes gespeichert.
# Voxel (statt Rohpunkte) halten den Graphen klein und daempfen Rauschen.
ncut_voxelize <- function(pts, intensity, voxel_size) {
  ix <- floor(pts[,1]/voxel_size); iy <- floor(pts[,2]/voxel_size); iz <- floor(pts[,3]/voxel_size)
  key <- paste(ix, iy, iz, sep = "_")
  idx <- split(seq_len(nrow(pts)), key)
  n <- length(idx)
  V <- data.frame(x = numeric(n), y = numeric(n), z = numeric(n),
                  int = numeric(n), npts = integer(n))
  for (k in seq_len(n)) {
    ii <- idx[[k]]
    V$x[k] <- mean(pts[ii,1]); V$y[k] <- mean(pts[ii,2]); V$z[k] <- mean(pts[ii,3])
    V$int[k]  <- if (is.null(intensity)) 0 else mean(intensity[ii])
    V$npts[k] <- length(ii)
  }
  list(V = V, members = unname(idx))
}


# --- Aehnlichkeitsmatrix (Kantengewichte des Graphen) ------------------------
# w_ij = exp(-d_xy^2/s_xy^2) * exp(-d_z^2/s_z^2) * exp(-d_int^2/s_int^2)
# Nach Reitberger et al. (2009), Gl. fuer die Aehnlichkeitsfunktion; die
# Pulsbreiten-Komponente entfaellt mangels Attribut (siehe Kopfkommentar).
# Kanten jenseits von r_max werden auf 0 gesetzt -> duenn besetzter Graph.
ncut_similarity <- function(V, sigma_xy, sigma_z, sigma_int, r_max) {
  n <- nrow(V)
  Dxy <- as.matrix(dist(V[, c("x","y")]))
  Dz  <- as.matrix(dist(V[, "z", drop = FALSE]))
  W <- exp(-(Dxy^2)/(sigma_xy^2)) * exp(-(Dz^2)/(sigma_z^2))
  if (sigma_int > 0 && diff(range(V$int)) > 0) {          # Intensitaet nur wenn informativ
    Di <- as.matrix(dist(V[, "int", drop = FALSE]))
    Di <- Di / max(Di)                                    # auf [0,1] normiert -> sigma vergleichbar
    W <- W * exp(-(Di^2)/(sigma_int^2))
  }
  W[Dxy > r_max] <- 0                                     # nur lokale Nachbarschaft verbinden
  diag(W) <- 0
  W
}


# --- NCut-Wert eines Schnitts ------------------------------------------------
# Ncut(A,B) = cut(A,B)/assoc(A,V) + cut(A,B)/assoc(B,V)   (Shi & Malik 2000)
# Der Schnitt wird an der GESAMTVERBINDUNG der Teile relativiert -> das Abtrennen
# einzelner Punkte "lohnt" sich nicht mehr (Bias-Freiheit gegenueber Minimum Cut).
ncut_value <- function(W, is_a) {
  cutAB  <- sum(W[is_a, !is_a])
  assocA <- sum(W[is_a, ]); assocB <- sum(W[!is_a, ])
  if (assocA <= 0 || assocB <= 0) return(Inf)
  cutAB/assocA + cutAB/assocB
}


# --- Eine Bipartition ---------------------------------------------------------
# Loest das relaxierte NCut-Problem ueber den normalisierten Laplace:
#   L_sym = I - D^-1/2 W D^-1/2 ,  zweitkleinster Eigenvektor u2 (Fiedler-Vektor)
#   Ruecktransformation y = D^-1/2 u2  (von Luxburg 2007)
# Anschliessend wird die Trennschwelle auf y gesucht, die den NCut-Wert minimiert
# (Shi & Malik schlagen genau diese Schwellensuche vor, statt bei 0 zu trennen).
ncut_bipartition <- function(W) {
  n <- nrow(W); d <- rowSums(W)
  if (n < 4 || any(d <= 0)) return(NULL)                  # isolierte Voxel -> kein sinnvoller Schnitt
  dm12 <- 1/sqrt(d)
  L <- diag(n) - (dm12 * W) * rep(dm12, each = n)         # L_sym
  ev <- tryCatch(eigen(L, symmetric = TRUE), error = function(e) NULL)
  if (is.null(ev)) return(NULL)
  y <- ev$vectors[, n - 1] * dm12                         # zweitkleinster EV, rueck-skaliert
  # Schwellensuche ueber Quantile des Fiedler-Vektors
  cand <- unique(quantile(y, probs = seq(0.1, 0.9, by = 0.05), names = FALSE))
  best <- list(val = Inf, is_a = NULL)
  for (th in cand) {
    is_a <- y <= th
    if (sum(is_a) < 2 || sum(!is_a) < 2) next
    v <- ncut_value(W, is_a)
    if (is.finite(v) && v < best$val) best <- list(val = v, is_a = is_a)
  }
  if (is.null(best$is_a)) NULL else best
}


# --- Rekursive Aufspaltung eines Segments ------------------------------------
# Teilt weiter, solange der NCut-Wert unter der Schwelle liegt und beide Teile
# gross genug bleiben. Die Schwelle wird durch das Stamm-Vorwissen verschoben
# (siehe ncut_refine_segment): mehr erwartete Staemme -> lockerer.
ncut_recursive <- function(V, W, p, thr, depth = 1L) {
  n <- nrow(V)
  if (depth > p$max_depth || n < 2L * p$min_voxels) return(rep(1L, n))
  sp <- ncut_bipartition(W)
  if (is.null(sp) || !is.finite(sp$val) || sp$val > thr) return(rep(1L, n))
  a <- sp$is_a
  if (sum(a) < p$min_voxels || sum(!a) < p$min_voxels) return(rep(1L, n))
  lab_a <- ncut_recursive(V[a, , drop=FALSE],  W[a, a, drop=FALSE],  p, thr, depth + 1L)
  lab_b <- ncut_recursive(V[!a, , drop=FALSE], W[!a, !a, drop=FALSE], p, thr, depth + 1L)
  out <- integer(n)
  out[a]  <- lab_a
  out[!a] <- lab_b + max(lab_a)                            # Label-Offset -> eindeutig
  out
}


# --- Ein Grobsegment verfeinern ----------------------------------------------
# n_stems_prior = Anzahl (gefilterter) ALS-Stammpositionen im Segment.
# WEICHES Vorwissen: es verschiebt nur die Akzeptanzschwelle, erzwingt nie einen
# Split. Damit treibt verrauschtes Vorwissen das Verfahren nicht in Ueberteilung.
ncut_refine_segment <- function(pts, intensity, p, n_stems_prior = NA_integer_) {
  vx <- ncut_voxelize(pts, intensity, p$voxel_size)
  V <- vx$V; n <- nrow(V)
  if (n < 2L * p$min_voxels) return(rep(1L, nrow(pts)))    # zu klein -> unveraendert
  if (n > p$max_voxels)      return(rep(1L, nrow(pts)))    # zu gross -> dichte eigen() unwirtschaftlich
  thr <- p$ncut_threshold
  if (is.finite(n_stems_prior)) {
    if (n_stems_prior >= 2L) thr <- thr * p$prior_relax    # mehrere Staemme erwartet -> lockerer
    if (n_stems_prior <= 1L) thr <- thr * p$prior_tighten  # hoechstens einer -> strenger
  }
  W <- ncut_similarity(V, p$sigma_xy, p$sigma_z, p$sigma_int, p$r_max)
  lab_v <- ncut_recursive(V, W, p, thr)
  lab_p <- integer(nrow(pts))                              # Voxel-Label auf Punkte zurueckschreiben
  for (k in seq_along(vx$members)) lab_p[vx$members[[k]]] <- lab_v[k]
  lab_p
}


# --- Hauptfunktion: gesamte segmentierte Wolke verfeinern --------------------
# las_seg : LAS mit treeID aus der Grobsegmentierung (Stufe 1)
# stems   : data.frame(easting, northing) der ALS-Stammpositionen (Stufe 2, gefiltert)
#           -> NUR aus der ALS selbst; UAV-/Felddaten fliessen NIE ein (Zirkularitaet).
# Rueckgabe: Liste mit neuer treeID je Punkt + Aufspaltungs-Statistik.
ncut_refine_las <- function(las_seg, stems, p, verbose = TRUE) {
  d <- las_seg@data
  stopifnot("treeID" %in% names(d))
  has_int <- "Intensity" %in% names(d)
  tids <- sort(unique(d$treeID[!is.na(d$treeID) & d$treeID > 0]))
  new_id <- rep(NA_integer_, nrow(d)); next_id <- 0L
  stats <- vector("list", length(tids))
  t0 <- Sys.time()
  for (k in seq_along(tids)) {
    tid <- tids[k]
    ii  <- which(d$treeID == tid)
    pts <- as.matrix(d[ii, c("X","Y","Z")])
    # Stamm-Vorwissen: wie viele detektierte Staemme liegen in der XY-Huelle?
    npr <- NA_integer_
    if (!is.null(stems) && nrow(stems) > 0) {
      npr <- sum(stems$easting  >= min(pts[,1]) & stems$easting  <= max(pts[,1]) &
                 stems$northing >= min(pts[,2]) & stems$northing <= max(pts[,2]))
    }
    lab <- ncut_refine_segment(pts, if (has_int) d$Intensity[ii] else NULL, p, npr)
    new_id[ii] <- lab + next_id
    next_id <- next_id + max(lab)
    stats[[k]] <- data.frame(treeID_orig = tid, n_pts = length(ii),
                             n_stems_prior = npr, n_parts = max(lab))
    if (verbose && k %% 100L == 0L)
      cat(sprintf("   NCut: %d/%d Segmente | bisher %d Teilsegmente | %.1f min\n",
                  k, length(tids), next_id, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  st <- do.call(rbind, stats)
  if (verbose)
    cat(sprintf("[NCut] %d Grobsegmente -> %d Segmente (%d aufgespalten, max %d Teile) | %.1f min\n",
                length(tids), next_id, sum(st$n_parts > 1L), max(st$n_parts),
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  list(treeID = new_id, stats = st)
}
