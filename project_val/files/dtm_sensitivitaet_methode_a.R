# =============================================================================
# A2S, METHODE A: KALIBRIERGITTER DER VORSEGMENTIERTEN METHODE FUER EINEN FILTER
# -----------------------------------------------------------------------------
# Wird von dtm_sensitivitaet_ransac.R je Bodenfilter in einem eigenen Prozess
# aufgerufen (seit 26.10.2026). Erwartet:
#   NLAS_A   normalisierte Kalibrierwolke dieses Filters (aus A2S, Teil 1)
#   OUT_A    Ausgabeordner
#   FELD_A   Feldneigungen (matched_stemonly_vs_field.csv aus A2; die
#            Feldmessungen haengen nicht vom Filter ab)
# Schritte, je mit dem Code der Kette:
#   1. Li2012 wie phase1_2_preprocessing.R (Abschnitt J2): Bodenpunkte raus,
#      gleiche Parameter und Seed, Kronen unter 1,5 m verworfen
#   2. Grundanpassung je Krone wie tree_tilt_RANSAC_Cylinder_val.R: PCA-Filter,
#      fit_all_trees(), add_coordinates() - Funktionen aus dem Originalskript
#   3. Zuordnung Feldbaum <-> Krone wie reconstruct_li2012_field_matching.R
#      (Hungarian, hoechstens MAX_MATCH_DIST_M)
#   4. Gitter mit calibration_chapter/grid_presegmented_aligned.R (18
#      Einstellungen), mit den Feldbaeumen je Einstellung (GRID_A_TREES_CSV)
# Aufruf aus project_val (nur ueber A2S):
#   Rscript -e "NLAS_A <- '...'; OUT_A <- '...'; FELD_A <- '...'; source('files/dtm_sensitivitaet_methode_a.R')"
# =============================================================================
source("files/config.R")
# Pakete wie tree_tilt_RANSAC_Cylinder_val.R (Abschnitt B); RANSAC liefert ransac_reg()
suppressPackageStartupMessages({ library(lidR); library(RANSAC); library(dplyr); library(tidyr); library(sf)
  library(clue); library(future); library(future.apply) })
for (v in c("NLAS_A", "OUT_A", "FELD_A")) if (!exists(v)) stop(v, " fehlt", call. = FALSE)
dir.create(OUT_A, recursive = TRUE, showWarnings = FALSE)
SRC_FUN <- "files/tree_tilt_RANSAC_Cylinder_val.R"

# --- 1  Li2012 (wie phase1_2_preprocessing.R, J2) ------------------------------
nlas <- readLAS(NLAS_A)
nlas_noground <- filter_poi(nlas, Classification != 2)
set.seed(MASTER_SEED)
algo_li <- li2012(dt1 = 0.8, dt2 = 1.5, Zu = 10, R = 0, hmin = 2.0, speed_up = 2)
seglas_li <- segment_trees(nlas_noground, algo_li)
.hmax <- tapply(seglas_li@data$Z, seglas_li@data$treeID, max)
seglas_li@data$treeID[seglas_li@data$treeID %in% as.numeric(names(.hmax)[.hmax < 1.5])] <- NA
SEG_A <- file.path(OUT_A, "segmentierte_punktwolke_li2012_nlas_GNSS.laz")
writeLAS(seglas_li, SEG_A)
cat(sprintf("[A1] Li2012: %d Kronen, %d Punkte ohne Boden\n",
            length(unique(na.omit(seglas_li$treeID))), npoints(seglas_li)))

# --- 2  Grundanpassung je Krone (Funktionen aus dem Originalskript) -------------
# Nur Funktionsdefinitionen auswerten, wie grid_presegmented_aligned.R es tut.
for (.e in parse(SRC_FUN))
  if (is.call(.e) && identical(as.character(.e[[1]]), "<-") && length(.e) == 3L && is.call(.e[[3]]) &&
      identical(as.character(.e[[3]][[1]]), "function")) eval(.e, envir = globalenv())
# Konstanten unveraendert aus tree_tilt_RANSAC_Cylinder_val.R
HEIGHT_ZONES <- list(zone_1m = 1.0, zone_2m = 2.0, zone_5m = 5.0, zone_total = NA)
PARAMS <- list(z_base_prob = 0.02, z_top_prob = 0.98, band = 0.20, stem_tol = 0.20, min_pts = 30,
               ransac_tol = 0.03, ransac_iter = 500, remove_gnd = TRUE)
LOW_QUALITY_THRESHOLD <- 20L; FAIL_THRESHOLD <- 10L; TREEID_COL <- "treeID"; COORD_MODE <- "both"
USE_PARALLEL <- TRUE; N_CORES <- max(1L, parallel::detectCores() - 1L); MASTER_SEED <- 42L
PCA_MAX_PERP_DIST <- 1.0; PCA_MIN_PTS <- 10L
las <- readLAS(SEG_A)
lidR::st_crs(las) <- 32608
las_crs <- sf::st_crs(las)
las <- filter_tree_outliers_pca(las)
st <- add_coordinates(fit_all_trees(las), las_crs)
write.csv(st, file.path(OUT_A, "tree_tilt_results_RANSAC_li2012.csv"), row.names = FALSE)

# --- 3  Zuordnung Feldbaum <-> Krone (wie reconstruct_li2012_field_matching.R) ---
ZONES <- c("tilt_zone_1m", "tilt_zone_2m", "tilt_zone_5m", "tilt_zone_total")
MAX_D <- if (exists("MAX_MATCH_DIST_M")) MAX_MATCH_DIST_M else 2.0
st <- st[is.finite(st$easting) & is.finite(st$northing) & is.finite(st$tilt_zone_1m), ]
g  <- read.csv(PATH$gnss_csv)        # abschliessendes Komma: Spalten um eins verschoben (siehe dort)
gn <- data.frame(field_id = as.integer(rownames(g)), E = suppressWarnings(as.numeric(g$Name)),
                 N = suppressWarnings(as.numeric(g$Easting)))
gn <- gn[is.finite(gn$E) & is.finite(gn$N), ]
fld <- read.csv(FELD_A, stringsAsFactors = FALSE)
fld <- unique(fld[is.finite(fld$tilt_field), intersect(c("field_id", "h_cm", "v_cm", "azimuth_field", "tilt_field"), names(fld))])
D <- sqrt(outer(gn$E, st$easting, "-")^2 + outer(gn$N, st$northing, "-")^2)
nr <- nrow(D); nc <- ncol(D); BIG <- MAX_D * 100
cost <- D; cost[cost > MAX_D] <- BIG
if (nr > nc) cost <- cbind(cost, matrix(BIG, nr, nr - nc))
if (nc > nr) cost <- rbind(cost, matrix(BIG, nc - nr, nc))
a  <- as.integer(solve_LSAP(cost))[seq_len(nr)]
dd <- ifelse(a <= nc, D[cbind(seq_len(nr), pmin(a, nc))], Inf)
ok <- which(dd <= MAX_D)
matched <- data.frame(field_id = gn$field_id[ok], treeID = st$treeID[a[ok]], dist_m = round(dd[ok], 3)) |>
  left_join(fld, by = "field_id") |>
  left_join(st |> select(treeID, easting, northing, all_of(ZONES)), by = "treeID")
MATCHED_A <- file.path(OUT_A, "matched_li2012_vs_field.csv")
write.csv(matched, MATCHED_A, row.names = FALSE)
cat(sprintf("[A3] %d Feldbaeume mit Krone zugeordnet (Feldbaum -> Krone: %s)\n", sum(is.finite(matched$tilt_field)),
            paste(sprintf("%s->%s", matched$field_id, matched$treeID), collapse = ", ")))

# --- 4  Gitter der Methode A ------------------------------------------------------
SEG_LAS <- SEG_A; MATCHED <- MATCHED_A; OUT_DIR <- file.path(OUT_A, "grid_aligned_zone_1m")
GRID_A_TREES_CSV <- file.path(OUT_A, "feldbaeume_je_einstellung.csv")
source("files/calibration_chapter/grid_presegmented_aligned.R")
