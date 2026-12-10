# =============================================================================
# DIE VORSEGMENTIERTE METHODE IN IHRER PRODUKTIONS- UND IN IHRER
# OPTIMUM-KONFIGURATION, ALS 3D-SZENEN
# -----------------------------------------------------------------------------
# Das angeglichene Gitter (grid_presegmented_aligned.R) findet als beste
# Kombination fuer die Bewertungszone 0-1 m:
#
#   Inlier-Toleranz 0.05 m | Stammabschnitt 4 m | Mindestpunktzahl 80
#   -> 14 Staemme, RMSE 3.49 Grad
#
# Der Produktionslauf steht dagegen bei 17 Staemmen und 4.05 Grad, ohne
# Kappung des Stammabschnitts. Diese Abbildung zeigt, WELCHE Staemme der
# Unterschied betrifft - eine Zahl allein sagt nicht, ob das Optimum die
# richtigen drei weglaesst.
#
# Fuer den segmentierungsfreien Weg gibt es hier nichts zu rechnen: seine
# Produktionskonfiguration IST bereits das Gitteroptimum (Toleranz 0.15 m,
# Abschnitt 5 m). Frei ist dort nur die Annahmeschwelle, die die Stammzahl
# zwischen 31, 29 und 26 verschiebt, ohne RMSE oder Bias zu aendern.
#
# NUR LESEN. Neue Dateinamen, bestehende Szenen bleiben liegen.
#
# Aufruf aus dem Projektwurzelverzeichnis project_val:
#     source("files/calibration_chapter/render_optimum_presegmented.R")
# =============================================================================
suppressPackageStartupMessages({ library(lidR); library(dplyr) })
ransac_reg <- RANSAC::ransac_reg

OPT_TOL <- 0.15; OPT_ZMAX <- 5.0; OPT_MIN <- 50L

# --- Werkzeuge der Szene, ohne die Standardszenen zu bauen -------------------
DEFINE_ONLY <- TRUE
source("files/calibration_chapter/tool_3D_detection_overview.R")
stopifnot(exists("build_scene"), exists("REF"), exists("RAD_REF"))

# --- Fit-Funktionen aus dem Ursprungsskript, ohne Seiteneffekte --------------
.exprs <- parse("files/tree_tilt_RANSAC_Cylinder_val.R")
for (.e in .exprs)
  if (is.call(.e) && identical(as.character(.e[[1]]), "<-") && length(.e) == 3L &&
      is.call(.e[[3]]) && identical(as.character(.e[[3]][[1]]), "function"))
    eval(.e, envir = globalenv())

HEIGHT_ZONES <- list(zone_1m = 1.0, zone_2m = 2.0, zone_5m = 5.0, zone_total = NA)
PARAMS <- list(z_base_prob = 0.02, z_top_prob = 0.98, band = 0.20,
               stem_tol = 0.20, min_pts = 30, ransac_tol = 0.03,
               ransac_iter = 500, remove_gnd = TRUE)
LOW_QUALITY_THRESHOLD <- 20L; FAIL_THRESHOLD <- 10L; MASTER_SEED <- 42L
PCA_MAX_PERP_DIST <- 1.0; PCA_MIN_PTS <- 10L; TREEID_COL <- "treeID"

seg_las <- filter_tree_outliers_pca(filter_poi(readLAS(SEG_LAS), Classification != 2L))
d <- as.data.frame(seg_las@data[, c("X", "Y", "Z", "treeID")])
d <- d[!is.na(d$treeID) & d$treeID > 0, ]
ids <- sort(unique(d$treeID))

# --- Optimum rechnen ---------------------------------------------------------
p <- PARAMS; p$ransac_tol <- OPT_TOL; p$min_pts <- OPT_MIN
set.seed(MASTER_SEED)
dz <- d[d$Z <= OPT_ZMAX, ]
res_opt <- bind_rows(lapply(ids, function(tid) {
  tp <- dz[dz$treeID == tid, c("X", "Y", "Z")]
  if (nrow(tp) < 3L) return(make_na_result(nrow(tp), HEIGHT_ZONES, "too_few_pts"))
  fit_one_tree(tp, HEIGHT_ZONES, p)
}))
res_opt$treeID <- ids
# build_scene erwartet die Spaltennamen der Produktionstabelle. x0/y0 ist der
# modellierte Stammfuss, in der Produktionstabelle heisst er easting/northing.
res_opt$easting <- res_opt$x0; res_opt$northing <- res_opt$y0
res_opt <- res_opt[is.finite(res_opt$tilt_zone_1m), ]
write.csv(res_opt, file.path(OUT_DIR, "res_presegmented_optimum.csv"), row.names = FALSE)

res_prod <- read.csv(SEG_CSV)
res_prod <- res_prod[!is.na(res_prod$tilt_zone_total) & !is.na(res_prod$easting) &
                     !is.na(res_prod$northing) & !is.na(res_prod$x1) &
                     !is.na(res_prod$y1) & !is.na(res_prod$z_base) & !is.na(res_prod$z_top), ]

lost <- setdiff(res_prod$treeID, res_opt$treeID)
gained <- setdiff(res_opt$treeID, res_prod$treeID)
cat(sprintf("\nProduktion %d Staemme | Optimum %d Staemme\n", nrow(res_prod), nrow(res_opt)))
cat(sprintf("nur in der Produktion: %s\n", paste(sort(lost), collapse = ", ")))
cat(sprintf("nur im Optimum      : %s\n",
            if (length(gained)) paste(sort(gained), collapse = ", ") else "keine"))
for (tid in sort(lost))
  cat(sprintf("   verloren: treeID %2d, Produktionsneigung %.1f Grad\n",
              tid, res_prod$tilt_zone_total[match(tid, res_prod$treeID)]))

# Neigungsvergleich der gemeinsamen Staemme
both <- intersect(res_prod$treeID, res_opt$treeID)
dv <- res_opt$tilt_zone_1m[match(both, res_opt$treeID)] -
      res_prod$tilt_zone_1m[match(both, res_prod$treeID)]
cat(sprintf("gemeinsame Staemme: %d | Neigungsdifferenz Median %+.2f Grad, Spanne %+.1f bis %+.1f\n",
            length(both), median(dv, na.rm = TRUE), min(dv, na.rm = TRUE), max(dv, na.rm = TRUE)))

# --- Szenen ------------------------------------------------------------------
# Beide Tafeln nutzen dieselbe Farbpalette ueber ALLE 17 Kronen, damit ein Baum
# in beiden dieselbe Farbe hat und die weggefallenen als graue Luecken sichtbar
# werden.
# Zusaetzlich zu den eigenstaendigen Szenen wird die Optimumtafel OHNE
# eingebrannten Titel abgelegt, damit sie in der Methodenvergleichsabbildung
# neben der segmentierungsfreien Tafel stehen kann.
SCENE_TITLE <- TRUE; NAME_SUFFIX <- ""; WRITE_HTML <- TRUE
set.seed(42)
build_scene(seg_las, res_prod, ids, RAD_REF,
            sprintf("Production configuration (tol 0.03 m, no section cap)"),
            "optimum_presegmented_production")
set.seed(42)
build_scene(seg_las, res_opt, ids, RAD_REF,
            sprintf("Grid optimum (tol %.2f m, section %.0f m, min %d)",
                    OPT_TOL, OPT_ZMAX, OPT_MIN),
            "optimum_presegmented_gridoptimum")

cat(sprintf("\n[fertig] -> %s\n", OUT_DIR))

# --- Tafelfassung ohne Titel fuer die Vergleichsabbildung ---------------------
SCENE_TITLE <- FALSE; NAME_SUFFIX <- "_panel"; WRITE_HTML <- FALSE
set.seed(42)
build_scene(seg_las, res_prod, ids, RAD_REF, "", "optimum_presegmented_production")
set.seed(42)
build_scene(seg_las, res_opt, ids, RAD_REF, "", "optimum_presegmented_gridoptimum")
cat("Tafelfassung ohne Titel geschrieben.
")
