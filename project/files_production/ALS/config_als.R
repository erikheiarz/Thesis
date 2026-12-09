# =============================================================================
# config_als.R — ALS-KONFIGURATION (spiegelt config.R, ALS-getunte Defaults)
#
# Prinzip: IDENTISCHE Methodik wie die UAV-Pipeline, nur sensor-spezifische
# Parametrisierung. Alle Phase-6-Skripte sourcen diese Datei -> DRY, reproduzierbar.
#
# Ausfuehren aus dem Projekt-Wurzelverzeichnis (dort, wo files_production/ liegt):
#   setwd("<pfad>/project"); source("files_production/ALS/phase6_1_dtm.R")
# =============================================================================

# ------------------------------------------- 0. PORTABILITAET + REPRODUZIERBARKEIT
# KEINE absoluten Pfade im Code: Projektwurzel = Arbeitsverzeichnis, project_val
# wird als Geschwisterordner erwartet. Beides per Umgebungsvariable ueberschreibbar,
# damit derselbe Code ohne Aenderung auf einem anderen Rechner laeuft:
#   Sys.setenv(ALS_PROJECT_DIR = "...", ALS_PROJECT_VAL_DIR = "...")
PROJECT_DIR     <- Sys.getenv("ALS_PROJECT_DIR", unset = getwd())
PROJECT_VAL_DIR <- Sys.getenv("ALS_PROJECT_VAL_DIR",
                     unset = normalizePath(file.path(PROJECT_DIR, "..", "project_val"),
                                           mustWork = FALSE))

# Zufallsziehungen versionsunabhaengig festlegen: R >= 3.6.0 hat den sample()-
# Algorithmus geaendert. Ohne diese Zeile liefern IDENTISCHE Seeds auf verschiedenen
# R-Versionen VERSCHIEDENE Ziehungen -> RANSAC-Ergebnisse waeren nicht reproduzierbar.
# (Identisch zu project_val/files/phase5_subsampling_2.R.)
suppressWarnings(RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion",
                         sample.kind = "Rejection"))

# Paket-Check: verstaendlicher Abbruch statt spaetem, kryptischem Fehler
.req_pkgs <- c("lidR", "terra", "sf", "dplyr", "ggplot2", "clue")
.missing  <- .req_pkgs[!vapply(.req_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(.missing))
  stop("Fehlende Pakete: ", paste(.missing, collapse = ", "),
       "\n  install.packages(c(", paste(sprintf('"%s"', .missing), collapse = ", "), "))")

# Laufprotokoll (Versionen + sessionInfo) -> Nachvollziehbarkeit eines Ergebnisses
log_session <- function(dir, tag = "run") {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(c(sprintf("Datum      : %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
               sprintf("R-Version  : %s", R.version.string),
               sprintf("Plattform  : %s", R.version$platform),
               sprintf("MASTER_SEED: %s", if (exists("MASTER_SEED")) MASTER_SEED else NA),
               sprintf("RNGkind    : %s", paste(RNGkind(), collapse = " / ")),
               "", "--- Paketversionen ---",
               vapply(.req_pkgs, function(p) sprintf("%-10s %s", p,
                      as.character(packageVersion(p))), character(1)),
               "", "--- sessionInfo ---", capture.output(sessionInfo())),
             file.path(dir, sprintf("sessionInfo_%s.txt", tag)))
}

# ------------------------------------------------------------ A. EIN-/AUSGABE
# ALS-Rohdaten: die gesamte gemergte VOLLWOLKE (NICHT vorgeclippt). COPC = raeumlich
# indiziert -> clip_rectangle in phase6_1 liest NUR den UAV-Bereich (schnell, RAM-schonend;
# die 2.9-GB-Plain-.las wuerde dagegen komplett gescannt/geladen -> OOM-Risiko). Datei hat
# leeres CRS-Tag (real EPSG:3413) -> Reprojektion nach 32608 in phase6_1 ist REAL (kein No-Op).
# Laden passiert in phase6_1, NICHT hier (config wird von ALLEN Phasen gesourct).
ALS_FILES <- "data/ALS/2025/EN23766_merged_32608.copc.laz"



# ------------------------------------------------------------ FEATURE-SCHALTER
# Default BEIDE FALSE -> Pipeline laeuft EXAKT wie bisher (Basis-Outputs direkt unter
# outputs_production/ALS/...). Wird ein Schalter auf TRUE gesetzt, aktiviert sich das
# Feature UND alle davon abhaengigen Ergebnisse (Zweig A/B, compare, plots, tabellen)
# landen in einem eigenen Unterordner run<tag>/, sodass der Basis-(FALSE-)Lauf NICHT
# ueberschrieben wird. DTM/Normalisierung sind flag-unabhaengig -> bleiben geteilt.
USE_ZONE1M_VALIDATION       <- FALSE  # (b) Validierung/Gitter-Auswahl gegen tilt_zone_1m statt _total
USE_AXIS_FOLLOWING_CORRIDOR <- FALSE  # (c) Zweig B: 2-stufiger achsenfolgender Korridor (geneigte Staemme)
# --- SEGMENTIERUNGS-VARIANTE (Vergleichslaeufe) -----------------------------
# NULL = Konfigurationsstand unten (Li2012 dt1 = 1.0). Sonst eine Liste, die
# LI2012_PARAMS ueberschreibt, z.B. list(dt1 = 1.5). Die Variante wird an RUN_TAG
# angehaengt -> ALLE Ausgaben (branchA, branchA_ncut, compare, tabellen, plots)
# landen in einem eigenen Ordner run_<tag>/ und ueberschreiben nichts.
# Aufruf:  Rscript -e "SEG_VARIANT <- list(dt1 = 1.5); source('files_production/ALS/phase6_3a_segmentation_ransac.R')"
if (!exists("SEG_VARIANT")) SEG_VARIANT <- NULL
.seg_tag <- if (!is.null(SEG_VARIANT))
  paste0("_", paste(names(SEG_VARIANT), unlist(SEG_VARIANT), sep = "-", collapse = "_")) else ""

# --- STAMM-ISOLIERUNG vor dem Achsenfit (Zweig A) ---------------------------
# Zweig A fittet bisher OHNE Vorfilter: das RANSAC laeuft auf ALLEN Punkten eines
# Segments im Band 0.2-5 m, also Stamm + tiefe Aeste + Unterwuchs.
# Zum Vergleich, wer welche Stamm-Isolierung hat:
#   UAV Zweig A (phase3_tilt.R)  -> PCA-Schlauch, max_perp = 1.0 m
#   UAV Zweig B (phase2d)        -> KEINE (globales Sampling reichte bei 588 pts/m^2)
#   ALS Zweig B (phase6_3b)      -> Voxel-Seeds + vertikale Kontinuitaet + Korridor
#   ALS Zweig A (phase6_3a)      -> KEINE  <- diese Luecke schliesst der Hebel:
#   "none"  = wie bisher (Vergleichsbasis)
#   "pca"   = PCA-Schlauch wie in der UAV-Pipeline (max. Lotabstand zur 1. Hauptkomponente)
#   "voxel" = feines XY-Raster + vertikale Kontinuitaet + Bodenverankerung (Logik aus Zweig B)
# Der Tag haengt an RUN_TAG -> eigene Ausgabeordner, nichts wird ueberschrieben.
if (!exists("USE_STEM_ISOLATION")) USE_STEM_ISOLATION <- "none"
stopifnot(USE_STEM_ISOLATION %in% c("none", "pca", "voxel"))
STEM_ISO <- list(
  pca_max_perp = 1.0,   # m; Lotabstand-Schwelle (Wert der validierten UAV-Pipeline)
  pca_min_pts  = 10L,
  vox_cell     = 0.5,   # m; XY-Rasterweite fuer die Stammsaeulen-Suche
  vox_zbin     = 0.5,   # m; Hoehen-Bin
  vox_min_run  = 4L,    # >= 4 x 0.5 m = >= 2 m durchgehende vertikale Belegung
  vox_anchor   = 1L,    # Lauf muss am Boden beginnen (Bin <= 1)
  vox_corridor = 1.0)   # m; Korridorradius um die gefundene Stammsaeule
.iso_tag <- if (USE_STEM_ISOLATION != "none") paste0("_stemiso-", USE_STEM_ISOLATION) else ""

# Algorithmenvergleich (alle 4 Segmentierer) kostet ~35 min, vor allem wegen Li2012.
# Fuer Variantenlaeufe ueberspringbar — das Ergebnis ist bereits dokumentiert.
if (!exists("RUN_SEG_COMPARISON")) RUN_SEG_COMPARISON <- TRUE

# Zwei Tags, weil nicht jeder Hebel beide Zweige betrifft:
#   RUN_TAG_B = Hebel, die AUCH Zweig B veraendern (Zone, achsenfolgender Korridor)
#   RUN_TAG   = zusaetzlich die NUR Zweig A betreffenden (Segmentierer-Variante,
#               Stamm-Isolierung). Zweig B ist segmentierungsfrei und wird von
#               diesen nicht beruehrt -> sein Ergebnis wird geteilt statt unnoetig
#               neu gerechnet. (Ohne diese Trennung zeigte F_TILT_B in einen
#               Variantenordner, in dem Zweig B nie lief -> 6_4/6_5 brachen ab.)
RUN_TAG_B <- paste0(if (USE_ZONE1M_VALIDATION)       "_zone1m"     else "",
                    if (USE_AXIS_FOLLOWING_CORRIDOR) "_axisfollow" else "")
RUN_TAG   <- paste0(RUN_TAG_B, .seg_tag, .iso_tag)
# FIX (Stabilitaetstest): optionaler Zusatz-Tag. Ist EXTRA_TAG gesetzt, schreibt
# Zweig A in einen eigenen Unterordner run<RUN_TAG><EXTRA_TAG>/ -- so koennen
# Wiederholungslaeufe nebeneinander bestehen, ohne den Produktionslauf zu
# ueberschreiben. DTM und normalisierte Wolke liegen unter OUT_AOI und werden
# geteilt, also NICHT neu gerechnet. Ohne EXTRA_TAG aendert sich nichts.
if (exists("EXTRA_TAG") && nzchar(EXTRA_TAG)) RUN_TAG <- paste0(RUN_TAG, EXTRA_TAG)

OUT_ALS <- "outputs_production/B07_als/als"
# --- AOI-Wahl (Details + Bbox-Funktion in Abschnitt B) ----------------------
# "uav" = UAV-Ergebnisflaeche [Default] | "plot_s1"/"plot_s2" = einzelner Feldplot
# mit dem Fussabdruck des project_val-S2-Plots | "field" = alle Feldplots | NULL = alles.
# Eine andere Flaeche braucht ein eigenes DTM/norm -> AOI_TAG wirkt auf ALLE Pfade.
if (!exists("AOI_MODE")) AOI_MODE <- "uav"          # per Treiber ueberschreibbar
AOI_TAG <- if (is.null(AOI_MODE)) "" else switch(AOI_MODE,
             uav = "", field = "_aoifield", plot_s1 = "_s1", plot_s2 = "_s2", "")

# AOI-Ebene zuerst (eigene Flaeche = eigenes DTM/norm), darunter die Hebel-Ebene
OUT_AOI   <- if (nzchar(AOI_TAG))   file.path(OUT_ALS, paste0("aoi", AOI_TAG))   else OUT_ALS
OUT_RUN   <- if (nzchar(RUN_TAG))   file.path(OUT_AOI, paste0("run", RUN_TAG))   else OUT_AOI
OUT_RUN_B <- if (nzchar(RUN_TAG_B)) file.path(OUT_AOI, paste0("run", RUN_TAG_B)) else OUT_AOI
DIRS <- list(
  dtm  = file.path(OUT_AOI, "dtm"),                   # je AOI eigen, hebel-unabhaengig
  norm = file.path(OUT_AOI, "norm"),                  # je AOI eigen, hebel-unabhaengig
  segA = file.path(OUT_RUN, "branchA_segmentation"),  # flag-abhaengig -> run<tag>/ bei TRUE
  segA_ncut = file.path(OUT_RUN, "branchA_ncut"),     # NCut-Verfeinerung (eigener Ordner)
  segB = file.path(OUT_RUN_B, "branchB_stemonly_tiled"),   # segmentierungsunabhaengig -> geteilt
  comp = file.path(OUT_RUN, "compare")
)
invisible(lapply(DIRS, dir.create, recursive = TRUE, showWarnings = FALSE))

# Zwischen-Artefakte (von Phase zu Phase gereicht)
F_LASGND <- file.path(DIRS$dtm,  "als_ground.laz")     # klassifiziert (best ground)
F_DTM    <- file.path(DIRS$dtm,  "als_dtm.tif")        # bestes DTM
F_NLAS   <- file.path(DIRS$norm, "als_nlas.laz")       # normalisiert + Deckel
F_CHM    <- file.path(DIRS$norm, "als_chm.tif")
F_TTOPS  <- file.path(DIRS$norm, "als_ttops.gpkg")
F_TILT_A <- file.path(DIRS$segA, "tilt_A_segmented.csv")
F_TILT_B <- file.path(DIRS$segB, "tilt_B_stemonly_tiled.csv")
F_TILT_A_NCUT <- file.path(DIRS$segA_ncut, "tilt_A_ncut.csv")   # NCut-verfeinerter Zweig A

# Dritte Methode (NCut) in die nachgelagerten Vergleiche (6.4 / 6.5) aufnehmen.
# FALSE = alles laeuft wie bisher (A vs B). TRUE = zusaetzlich A-NCut; die Ergebnisse
# landen dann in eigenen Ordnern (compare_3m/, tabellen_3m/, plots_3m/), sodass die
# bestehenden Zwei-Methoden-Ergebnisse erhalten bleiben. Fehlt tilt_A_ncut.csv,
# faellt die Auswertung automatisch auf den Zwei-Methoden-Modus zurueck.
INCLUDE_NCUT_IN_COMPARISON <- TRUE

# ------------------------------------------------------------ B. CRS + AOI
TARGET_EPSG <- 32608L        # WGS84 / UTM 8N (= Feld/GNSS-CRS, Yukon)
# ACHTUNG: die ALS-Datei hat ein LEERES CRS-Tag (NA), liegt aber real in EPSG:3413
# (Polar-Stereographic; trotz Dateiname "…32608…"). Quelle-CRS setzen, damit
# korrekt nach UTM 8N reprojiziert werden kann:
ALS_SOURCE_EPSG <- 3413L
# AOI: ALS-Verarbeitungsflaeche (Bbox + Puffer). AOI_MODE:
#   "uav"   = UAV-Ergebnisflaeche (Quelle: UAV_TILT_CSV) -> ALS wird auf DASSELBE
#             Gebiet wie die UAV-Referenz beschraenkt -> fairer Vergleich.  [Default]
#   "field" = Feldplots-Bbox + AOI_BUFFER_M
#   NULL    = ganze Katalogflaeche (nur bei ausreichend RAM / vorher dezimiert)
#   "plot_s1"/"plot_s2" = EIN Feldplot mit dem Fussabdruck des project_val-S2-Plots.
#             Zweck: S1 liegt 431 m ausserhalb der UAV-Flaeche und wird von der
#             Hauptauswertung gar nicht erfasst (0 von 6 Feldbaeumen). Ein eigener
#             Ausschnitt verdoppelt die Feldbasis von 5 auf 11 Baeume. Gleiche
#             Flaechengroesse wie S2, damit beide direkt vergleichbar sind — die
#             Flaechengroesse beeinflusst das gekachelte RANSAC nachweislich.
#             ACHTUNG: fuer S1 existiert KEINE UAV-Referenz -> dort ist nur
#             Feld-gegen-ALS moeglich, keine Detektionsrate/Verteilungsstatistik.
PLOT_FOOTPRINT_M <- c(9.5, 29.7)   # Breite x Hoehe des project_val-S2-Plots
# (AOI_MODE und AOI_TAG werden bereits in Abschnitt A gesetzt, weil DIRS sie braucht.)

# Bbox der AOI in Ziel-CRS (xmin, xmax, ymin, ymax). Wird in phase6_1 aufgerufen —
# als Funktion, weil FIELD weiter unten in dieser Datei definiert wird.
aoi_bbox <- function() {
  if (is.null(AOI_MODE)) return(NULL)
  if (identical(AOI_MODE, "uav")) {
    if (!file.exists(UAV_TILT_CSV)) stop("AOI_MODE='uav', aber UAV-CSV fehlt: ", UAV_TILT_CSV)
    u <- read.csv(UAV_TILT_CSV)
    e <- u$easting[is.finite(u$easting)]; n <- u$northing[is.finite(u$northing)]
    return(c(min(e) - AOI_BUFFER_M, max(e) + AOI_BUFFER_M,
             min(n) - AOI_BUFFER_M, max(n) + AOI_BUFFER_M))
  }
  if (AOI_MODE %in% c("plot_s1", "plot_s2")) {          # Fussabdruck auf Plot zentrieren
    s <- FIELD[FIELD$plot == toupper(sub("plot_", "", AOI_MODE)), ]
    stopifnot(nrow(s) > 0)
    cx <- mean(range(s$easting)); cy <- mean(range(s$northing))
    return(c(cx - PLOT_FOOTPRINT_M[1]/2, cx + PLOT_FOOTPRINT_M[1]/2,
             cy - PLOT_FOOTPRINT_M[2]/2, cy + PLOT_FOOTPRINT_M[2]/2))
  }
  c(min(FIELD$easting) - AOI_BUFFER_M, max(FIELD$easting) + AOI_BUFFER_M,   # "field"
    min(FIELD$northing) - AOI_BUFFER_M, max(FIELD$northing) + AOI_BUFFER_M)
}
AOI_BUFFER_M <- 5            # m VERARBEITUNGS-Kragen um die UAV-Bbox (saubere DTM/Boden/
                             # Kachel-Raender). Die Stamm-ERGEBNISSE werden in 6_3a/6_3b auf
                             # die EXAKTE UAV-Bbox (Puffer 0) getrimmt -> ausgewerteter
                             # Extent = exakt UAV (Option B).

# ------------------------------------------------------------ C. DTM (6.1)  spiegelt Phase 1a
# 3x3-Gitter: Ground x Interpolation, GNSS-validiert. ALS real ~115 pts/m^2 (dicht!) ->
# feine 0.5-m-Aufloesung gerechtfertigt (fruehere "5-15 pts/m^2 -> grob"-Annahme war falsch).
DTM_RES          <- 0.5                         # m — bei ~115 pts/m^2 ausreichend Bodenpunkte je 0.5-m-Zelle
DTM_GROUND_ALGOS <- c("csf", "mcc")  # Same filter families as UAV-SfM
DTM_INTERP       <- c("tin", "knnidw")
CSF_PARAMS <- list(sloop_smooth = FALSE, class_threshold = 0.5,
                   cloth_resolution = 0.5, rigidness = 2L)   # feineres Tuch fuer 0.5-m-DTM (Mikrorelief)
MCC_PARAMS <- list(s = 1.5, t = 0.3)  # lidR defaults, as in the UAV comparison
KNN_K <- 10L; KNN_P <- 2

# ------------------------------------------------------------ D. CHM + TREETOPS (6.2)  spiegelt Phase 1_2/2
MAX_HEIGHT <- 20             # Höhendeckel nach Normalisierung [m] (Floater raus)
MIN_HEIGHT <- -1
CHM_RES       <- 0.5         # m — bei ~115 pts/m^2 keine Löcher (na.fill=tin patcht den Rest)
CHM_SUBCIRCLE <- 0.2         # kleiner bei feiner Aufl. -> scharfes CHM statt aufgeblähter Kronen
LMF_WS_FUN <- function(x) pmin(6, pmax(3, 0.1 * x + 2.5))   # höhenabh. Fenster 3–6 m
LMF_HMIN   <- 3              # Mindesthöhe „Baum" [m]

# ------------------------------------------------------------ E. HÖHENZONEN + STAMMZONE (beide Zweige)
MIN_Z_STEM <- 0.2; MAX_Z_STEM <- 5.0
HEIGHT_ZONES <- list(zone_1m = 1.0, zone_2m = 2.0, zone_5m = 5.0, zone_total = NA)
# (b) USE_ZONE1M_VALIDATION schaltet die Validierungs-/Gitter-Zone: tilt_zone_1m (naeher
# an der Feld-Messhoehe, unterer Stamm) statt tilt_zone_total. Wirkt ueberall via dieser Var.
VAL_HEIGHT_ZONE <- if (USE_ZONE1M_VALIDATION) "tilt_zone_1m" else "tilt_zone_total"
MAX_TILT <- 60                          # Grad; steilere „Achsen" verworfen

# ------------------------------------------------------------ F. RANSAC (beide Zweige)  spiegelt Phase 3/4 + 2d
# ALS-getunt. Gegen die ALS-UEBERDETEKTION (tausende Phantom-Staemme): strengere
# Kontinuitaet (max_inlier_z_gap 1.0 -> 0.5) + groesserer Mindestabstand
# (min_stem_dist_xy 0.8 -> 1.0) reduzieren disjunkte Boden+Krone-Cluster + Doppel-Staemme.
RANSAC_BASE <- list(
  ransac_n_iter = 500L, ransac_tol = 0.15, min_inliers = 10L,
  max_stems = 10000L, max_tilt_deg = MAX_TILT, min_axis_len = 1.5,
  max_inlier_z_gap = 0.5, removal_radius_factor = 1.5, removal_radius_min = 0.30,
  min_stem_dist_xy = 1.0, max_consec_skips = 15L,
  tile_size_m = 30, tile_buffer_m = 2.0,     # 30x30 m Kacheln wie phase2d (UAV)
  fail_threshold = 5L, low_quality_threshold = 10L,
  z_min_stem = MIN_Z_STEM, z_max_stem = MAX_Z_STEM,
  # FIX (Seed-basiertes lokales RANSAC gegen Phantom-Achsen): feines XY-Raster mit
  # vertikaler Kontinuitaet liefert Stamm-Kandidaten; RANSAC samplet dann NUR im
  # lokalen Korridor (seed_corridor_m) statt global in der Kachel -> keine
  # baumuebergreifenden Phantom-Linien mehr. sd_weight bestraft breit streuende Inlier.
  seed_cell_m = 0.5, seed_zbin_m = 0.5, seed_min_run = 4L,   # >=4 x 0.5 m = >=2 m Vert.-Kontinuitaet
  seed_corridor_m = 1.5, sd_weight = 0.5,
  seed_n_iter = 150L,   # lokal reicht wenig: der Stamm dominiert den Korridor (vs. ransac_n_iter global)
  seed_anchor_bin = 1L, # Kontinuitaets-Lauf MUSS am Boden starten (Bin <=1 = 0.2-1.2 m) ->
                        # verwirft Aeste-Cluster (3-5 m) & Unterwuchs, die keine Bodenpunkte haben
  # (c) 2-stufiger achsenfolgender Korridor — nur aktiv bei USE_AXIS_FOLLOWING_CORRIDOR:
  axis_follow = USE_AXIS_FOLLOWING_CORRIDOR,
  seed_corridor_wide_m = 3.0,   # breitere Vorab-Nachbarschaft je Seed (Stufe 2)
  axis_tube_r_m = 0.7,          # Lot-Radius des schraegen Schlauchs um die Stufe-1-Achse
  height_zones = HEIGHT_ZONES, master_seed = 42L)

# Parametergitter (für BEIDE Zweige, fairer Vergleich) — breiter Sweep. Die UAV-Metrik
# (bijektiv) bestraft Ueber-Detektion selbst, daher kein kuenstliches Verengen mehr noetig:
# FIX (Stabilitaetstest): Zuweisung nur, wenn nicht von aussen gesetzt. Erlaubt
# einem Treiber, das Gitter auf EINE Kombination zu reduzieren, um denselben
# Lauf mehrfach mit unterschiedlicher Stichprobenziehung zu wiederholen.
# Standalone-Verhalten unveraendert.
if (!exists("RANSAC_GRID")) RANSAC_GRID <- expand.grid(
  ransac_tol  = c(0.10, 0.15, 0.20, 0.25),
  min_inliers = c(8L, 12L, 20L, 30L),
  stringsAsFactors = FALSE)

# Zweig-B-spezifische Verschaerfung gegen ALS-UEBER-Detektion (~6.5x zu viele Staemme
# im Seed-Lauf). Nur in phase6_3b auf p gesetzt -> RANSAC_BASE/Zweig A bleiben unberuehrt.
MIN_STEM_DIST_B <- 2.0    # m; realer Baumabstand ~4.7 m -> Doppel-Staemme je Baum kollabieren
MIN_AXIS_LEN_B  <- 2.5    # m; laengere Achse -> zuverlaessigere Neigungsrichtung (Rausch-Segmente raus)

# 3D-HTML-Plot (6.3a/6.3b): bei tausenden Staemmen nur einen Ausschnitt zeichnen,
# sonst wird das HTML unrenderbar. Fenster = +/- PLOT_WINDOW_M um das Detektions-Zentrum.
PLOT_WINDOW_M <- 25          # m -> 50x50 m Fenster. NULL = ALLE Staemme zeichnen.

# ------------------------------------------------------------ G. SEGMENTIERUNG (6.3a)  spiegelt Phase 2
# --- NCut-Verfeinerung (Stufe 3 nach Reitberger et al. 2009) ----------------
# FALSE = phase6_3a laeuft exakt wie bisher. TRUE = zusaetzlicher NCut-Zweig, der
# die Grobsegmente im 3D-Voxelraum aufspaltet (Ergebnisse in branchA_ncut/, die
# klassischen Ergebnisse in branchA_segmentation/ bleiben unberuehrt).
# Vorwissen = ALS-Stammpositionen aus Zweig B (NIE UAV/Feld -> keine Zirkularitaet).
USE_NCUT_SEGMENTATION <- TRUE
NCUT_PARAMS <- list(
  voxel_size     = 0.5,    # m; Voxelkantenlaenge (haelt den Graphen klein, daempft Rauschen)
  sigma_xy       = 1.5,    # m; horizontale Aehnlichkeitsbreite (~halber Kronenradius)
  sigma_z        = 3.0,    # m; vertikale Aehnlichkeitsbreite (Baeume sind vertikal ausgedehnt)
  sigma_int      = 0.5,    # normierte Intensitaets-Aehnlichkeit (0 = Intensitaet ignorieren)
  r_max          = 3.0,    # m; jenseits dieser Distanz keine Graphkante (duenner Graph)
  ncut_threshold = 0.15,   # Split nur wenn NCut-Wert darunter; KLEINER = konservativer
  min_voxels     = 6L,     # Mindestgroesse eines Teilsegments
  max_voxels     = 3000L,  # darueber wird uebersprungen (dichte eigen() unwirtschaftlich)
  max_depth      = 3L,     # max. Rekursionstiefe -> hoechstens 2^3 Teile je Segment
  prior_relax    = 2.0,    # Schwellenfaktor bei >=2 erwarteten Staemmen (lockerer)
  prior_tighten  = 0.5)    # Schwellenfaktor bei <=1 erwartetem Stamm (strenger)
NCUT_PRIOR_QUANTILE <- 0   # Filter auf die Zweig-B-Staemme: Quantil der Inlier-Zahl
                           # (0 = alle verwenden; 0.5 = nur die obere Haelfte)

SEG_ALGOS       <- c("dalponte", "li2012", "silva", "watershed")

# --- WAHL DES SEGMENTIERERS: datengestuetzt statt gesetzt -------------------
# Bis 2026-07 stand hier "dalponte" — ein Default OHNE Beleg auf ALS-Daten, obwohl
# die UAV-Pipeline Dalponte zugunsten von Li2012 verworfen hatte (project_val:
# zone_1m RMSE 4.05 deg Li2012 vs 24.39 deg Dalponte; Li2012 ist 3D-distanzbasiert
# und damit robust gegen geneigte Baeume — fuer Drunken-Forest zentral).
#
# BELEG (phase6_3a0_segmentation_grid.R, 36 Kombinationen, Bewertung gegen UAV):
#   val-Area (193 m^2, 27 UAV-Referenzbaeume), bestes je Algorithmus:
#     li2012  dt1=1   -> 31 Baeume, 28 Staemme, F1 0.618, RMSE 18.85, score 0.263  <- SIEGER
#     silva            -> 12 Baeume,  9 Staemme, F1 0.389, RMSE 12.17, score 0.468
#     watershed        -> 14 Baeume,  9 Staemme, F1 0.389, RMSE 14.38, score 0.682
#     dalponte         -> 12 Baeume, 12 Staemme, F1 0.410, RMSE 16.78, score 0.696
#   Dalponte uebersieht auf der val-Area >50 % der Baeume (12 von 27); Li2012 trifft
#   die Referenzzahl fast (31). Voll-AOI-Lauf bestaetigt die Rangfolge im RMSE
#   (li2012 17.86 vs dalponte 19.02 deg).
#   dt2 ist bei dt1=1 wirkungslos (1.5/2/3 liefern identische Ergebnisse) -> auf 2 belassen.
#
# STATUS: VORLAEUFIG — gestuetzt auf die val-Area (n=27 Referenzbaeume). Der
# vollstaendige Voll-AOI-Lauf (n~500 Paare) mit korrigierter Score-Regel steht noch
# aus und kann die Parameterwahl praezisieren.
SEG_ALGO_FINAL  <- "li2012"
DALPONTE_PARAMS <- list(th_tree = 3, th_seed = 0.45, th_cr = 0.55, max_cr = 10L)
LI2012_PARAMS   <- list(dt1 = 1.0, dt2 = 2, Zu = 15, R = 2, hmin = 3, speed_up = 10)
# Vergleichslauf-Hebel (siehe Abschnitt A): ueberschreibt einzelne Li2012-Parameter
if (!is.null(SEG_VARIANT)) LI2012_PARAMS <- modifyList(LI2012_PARAMS, SEG_VARIANT)
SILVA_PARAMS    <- list(max_cr_factor = 0.6, exclusion = 0.3)
WATERSHED_TH    <- 3

# ------------------------------------------------------------ H. ZWEIG B: STEM-ONLY TILED RANSAC (6.3b)  spiegelt Phase 2d
# Zweig B nutzt 1:1 die gekachelte Stem-Only-RANSAC-Logik aus phase2d (KEIN PCA-Voxel).
# Alle Parameter kommen aus RANSAC_BASE / RANSAC_GRID (Abschnitt F), inkl.
# tile_size_m (20 m) + tile_buffer_m (2 m) -> hier nichts Zusaetzliches noetig.

# ------------------------------------------------------------ I. FELDREFERENZ (S1 + S2)
# Neigung h/v + Richtung aus den Excel-Dateien (verifiziert).
#   tilt_field = atan(h/v)*180/pi
FIELD <- rbind(
  data.frame(plot = "S1", tree = 1:6,
             h = c(20,20,40,20,20,40), v = c(130,78,97,64,105,135),
             az = c(80,270,140,220,260,120)),
  data.frame(plot = "S2", tree = 1:5,
             h = c(40,20,40,20,40), v = c(48,59,50,74,113),
             az = c(144,66,190,18,355))
)
FIELD$tilt_field <- atan(FIELD$h / FIELD$v) * 180 / pi

# GNSS-Positionen (UTM 8N). Mapping Baum -> GNSS-Zeile EDITIERBAR (project_val
# nutzt dafür s{1,2}_DT_names.csv; hier Default: Baum i <-> CSV-Zeile i).
GNSS_S1_CSV <- "data/GNSS/DT_s1/s1_DT.csv"
GNSS_S2_CSV <- "data/GNSS/DT_s2/s2_DT.csv"
.map_s1 <- 1:6; .map_s2 <- 1:5
.g1 <- read.csv(GNSS_S1_CSV)                         # s1: sauber
# s2_DT.csv hat ein abschliessendes Komma (5 Felder bei 4 Headern) -> read.csv
# wuerde die Spalten verschieben. Deshalb positionell lesen (robust mit/ohne Komma):
.g2 <- read.csv(GNSS_S2_CSV, header = FALSE, skip = 1)
names(.g2)[1:4] <- c("Name", "Easting", "Northing", "Elevation")
FIELD$easting  <- c(.g1$Easting[.map_s1],  .g2$Easting[.map_s2])
FIELD$northing <- c(.g1$Northing[.map_s1], .g2$Northing[.map_s2])

MATCH_DIST_M <- 2.0          # max. Abstand Detektion <-> Feld/Referenzbaum [m]

# ------------------------------------------------------------ J. UAV-REFERENZ + QUERVERGLEICHE
# UAV-Stem-Only-Tilts (894 feldvalidierte Staemme im Ueberlappungsbereich) — dient
# als DICHTE Referenz fuer die Gitter-Kalibrierung (bijektives Matching) UND als
# Quervergleich in 6.4. Schema: easting/northing/tilt_zone_total/azimuth_zone_total.
# FIX (04.11.2026): UAV-Referenz je Methode statt K-Lauf (stem_only, 1.397 Staemme) fuer beide.
# ALS-Methode A gegen UAV-Methode A, ALS-Methode B gegen UAV-Methode B; Wahl je Methode nach der
# kleinsten MAE des ganzen Stamms gegen die fuenf Feldbaeume (S20261027_Varianten/comparison/field_metrics.csv).
UAV_REF_A_CSV <- "outputs_production/S20261027_Varianten/A/MCC/R3_P035/application/tilt/gridoptimum/tree_tilt_results_gridoptimum_harmonised.csv"   # A: MCC-TIN, R3, PCA 0,35 m (1.467 Achsen)
UAV_REF_B_CSV <- "outputs_production/B03_detektion/stem_only_tol010_min50/tree_tilt_results_stemonly_projectarea.csv"   # B: CSF-TIN, A50 (1.450 Staemme)
UAV_TILT_CSV  <- UAV_REF_B_CSV   # bestimmt den Verarbeitungsausschnitt (aoi_bbox) fuer beide Methoden
# Gemeinsame Auswertungsflaeche = Bbox der B-Referenz (Puffer 0), fuer beide Zweige und beide Referenzen
uav_common_bb <- function() {
  u <- read.csv(UAV_REF_B_CSV)
  c(range(u$easting[is.finite(u$easting)]), range(u$northing[is.finite(u$northing)]))
}
# Referenz einlesen: nur Achsen mit Neigung in VAL_HEIGHT_ZONE, auf die gemeinsame Flaeche zugeschnitten
read_uav_ref <- function(f, bb) {
  if (!file.exists(f)) stop("UAV-Referenz fehlt: ", f)
  u <- read.csv(f)
  if (!all(c("easting", "northing", VAL_HEIGHT_ZONE) %in% names(u)))
    stop("UAV-Referenz unpassend (easting, northing, ", VAL_HEIGHT_ZONE, "): ", f)
  u <- u[is.finite(u$easting) & is.finite(u$northing) & is.finite(u[[VAL_HEIGHT_ZONE]]), ]
  u[u$easting >= bb[1] & u$easting <= bb[2] & u$northing >= bb[3] & u$northing <= bb[4], ]
}
DETECT_RATE_MIN  <- 0.30    # Gitter: Kombi nur als "bestes" waehlbar, wenn >= 30% der
                            # UAV-Referenzbaeume einen Match bekommen (sonst zu wenige Staemme).
SUBSAMPLE_CURVE  <- "outputs_production/subsampling_density/subsample_curve.csv"  # Phase-5 (falls vorhanden)

# ------------------------------------------------------------ K. REPRODUZIERBARKEIT
# FIX (Stabilitaetstest): ueberschreibbar, damit Wiederholungslaeufe mit
# unterschiedlicher Stichprobenziehung moeglich sind. Standalone bleibt 42.
if (!exists("MASTER_SEED")) MASTER_SEED <- 42L

message("--- config_als.R geladen ---")
message(sprintf("  ALS-Datei(en): %d | Ziel-CRS: EPSG:%d | AOI: %s",
                length(ALS_FILES), TARGET_EPSG,
                if (is.null(AOI_MODE)) "ganze Flaeche" else AOI_MODE))
message(sprintf("  DTM %.1f m | CHM %.1f m | Zonen: %s | Feld: n=%d",
                DTM_RES, CHM_RES, paste(names(HEIGHT_ZONES), collapse=","), nrow(FIELD)))
