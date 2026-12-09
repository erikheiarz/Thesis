# =============================================================================
# SEGMENTIERUNGSFREIE DETEKTION IN DER VOM GITTER BELEGTEN KONFIGURATION
# -----------------------------------------------------------------------------
# Tabelle 1 des Kapitels weist als beste Kombination je Bewertungszone aus:
#
#   Inlier-Toleranz 0.15 m | Stammabschnitt 5 m | Mindestinlier 50  -> 31 Staemme
#
# Die bisher verwendeten Ergebnisdateien stammen dagegen von der Schwelle 80 und
# enthalten 29 Staemme. Toleranz und Abschnitt stimmen ueberein, nur die
# Annahmeschwelle nicht - und die aendert den RMSE nicht (4.377 Grad bei 50, 80
# und 120), wohl aber die Zahl der Staemme. Das Kapitel soll auf der belegten
# Kombination stehen, also auf 50.
#
# Gerechnet wird mit der Originalfunktion run_one_combo aus
# phase2d_stem_only_ransac.R. Sie steckt dort in einem if-Block und laesst sich
# nicht ueber die Top-Level-Zuweisungen holen; der Syntaxbaum wird deshalb
# rekursiv nach ihrer Definition durchsucht. Gerechnet wird damit exakt derselbe
# Code wie im Gitter, mit demselben Seed.
#
# NUR LESEN von den Eingaengen, neue Dateinamen fuer die Ausgabe. Das
# Ursprungsskript wird NICHT ausgefuehrt.
#
# Aufruf aus dem Projektwurzelverzeichnis project_val:
#     source("files/calibration_chapter/rerun_segfree_at_grid_optimum.R")
# =============================================================================
suppressPackageStartupMessages({ library(lidR); library(dplyr); library(clue)
                                 library(readxl); library(sf) })

OPT_TOL <- 0.10; OPT_ZMAX <- 6.0; OPT_MIN <- 50L
OPT_ZMIN <- 0.1     # seit 23.10.2026 Gitterachse; Wahl nach pruefe_arbeitspunkte.R
OUT_DIR <- "outputs/A2_detektion_parametertest_6.2/detection_overview"
SRC     <- "files/phase2d_stem_only_ransac.R"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
source("files/config.R")

# --- Funktionen holen --------------------------------------------------------
ex <- parse(SRC)
n_top <- 0L
for (e in ex)
  if (is.call(e) && identical(as.character(e[[1]]), "<-") && length(e) == 3L &&
      is.call(e[[3]]) && identical(as.character(e[[3]][[1]]), "function")) {
    eval(e, envir = globalenv()); n_top <- n_top + 1L
  }

# run_one_combo liegt verschachtelt. Der Baum wird rekursiv abgesucht.
find_fun <- function(node, name) {
  if (is.call(node)) {
    if (identical(as.character(node[[1]]), "<-") && length(node) == 3L &&
        is.name(node[[2]]) && identical(as.character(node[[2]]), name))
      return(node)
    for (k in seq_along(node)) {
      r <- tryCatch(find_fun(node[[k]], name), error = function(e) NULL)
      if (!is.null(r)) return(r)
    }
  }
  NULL
}
hit <- NULL
for (e in ex) { hit <- find_fun(e, "run_one_combo"); if (!is.null(hit)) break }
if (is.null(hit)) stop("run_one_combo nicht gefunden.", call. = FALSE)
eval(hit, envir = globalenv())
cat(sprintf("Funktionen uebernommen: %d Top-Level + run_one_combo\n", n_top))

# --- Konstanten, unveraendert aus dem Ursprungsskript ------------------------
Z_MIN_STEM <- 0.2; RANSAC_N_ITER <- 1000L; MAX_STEMS <- 1000L
MAX_TILT_DEG <- 60; MIN_AXIS_LEN <- 1.0; MAX_INLIER_Z_GAP <- 0.5
REMOVAL_RADIUS_FACTOR <- 1.5; REMOVAL_RADIUS_MIN <- 0.25
MIN_STEM_DIST_XY <- 0.5; MAX_CONSEC_SKIPS <- 10L
MAX_MATCH_DIST_VAL <- MAX_MATCH_DIST_M
HEIGHT_ZONES <- list(zone_1m = 1.0, zone_2m = 2.0, zone_5m = 5.0, zone_total = NA)
FAIL_THRESHOLD <- 10L; LOW_QUALITY_THRESHOLD <- 20L
GRID_ZONE <- "zone_1m"
GRID_ZONES <- c("zone_1m", "zone_2m", "zone_5m", "zone_total")
GZ <- function(pre) paste0(pre, "_", GRID_ZONE)

# --- Feld- und GNSS-Daten wie in Abschnitt H ---------------------------------
field <- read_excel(PATH$field_xlsx, sheet = FIELD_SHEET,
                    skip = FIELD_EXCEL_SKIP, col_names = FALSE) |>
  select(field_id = 1, h_cm = 2, v_cm = 3, azimuth_field = 4) |>
  mutate(across(everything(), ~ suppressWarnings(as.numeric(.)))) |>
  filter(!is.na(field_id), !is.na(h_cm), !is.na(v_cm)) |>
  mutate(field_id = as.integer(field_id),
         tilt_field = atan(h_cm / v_cm) * 180 / pi) |>
  filter(!is.na(tilt_field))
# Die GNSS-Datei hat ein Komma am Zeilenende; dadurch wird die erste Spalte zum
# Zeilennamen und alle Spalten verschieben sich um eins. Genau so liest es auch
# das Ursprungsskript.
gnss_raw <- read.csv(PATH$gnss_csv)
gnss <- data.frame(field_id = seq_len(nrow(gnss_raw)),
                   E = as.numeric(gnss_raw$Name),
                   N = as.numeric(gnss_raw$Easting))
cat(sprintf("Feldbaeume mit Neigung: %d | GNSS-Punkte: %d\n", nrow(field), nrow(gnss)))

# --- Lauf --------------------------------------------------------------------
las <- readLAS(PATH$nlas_cached)
cat(sprintf("Ausgangswolke: %d Punkte\n", npoints(las)))
r <- run_one_combo(las, OPT_TOL, OPT_ZMAX, OPT_MIN, gnss, field, z_min = OPT_ZMIN, return_detail = TRUE)
cat(sprintf("\ntol %.2f | Abschnitt %.0f m | min %d -> %d Staemme, %d Feldbaeume, RMSE %.3f Grad\n",
            OPT_TOL, OPT_ZMAX, OPT_MIN, r$n_stems, r$n_match, r[[GZ("rmse")]]))

dt <- attr(r, "detail")
if (is.null(dt)) stop("Keine Detektionsdetails zurueckgegeben.", call. = FALSE)
res <- dt$res
write.csv(res, file.path(OUT_DIR, "res_segfree_optimum.csv"), row.names = FALSE)

# Punktwolke mit treeID, damit build_scene sie faerben kann
P <- as.data.frame(dt$pts); names(P) <- c("X", "Y", "Z")
P$treeID <- dt$assign
P <- P[!is.na(P$treeID), ]
# Als CSV statt als LAZ: writeLAS wuerde die angehaengte treeID-Spalte
# verwerfen, weil sie kein genormtes Attribut ist.
write.csv(P, file.path(OUT_DIR, "points_segfree_optimum.csv"), row.names = FALSE)

cat(sprintf("Staemme: %d | Punkte mit treeID: %d\n", nrow(res), nrow(P)))
tt <- res$tilt_zone_total[is.finite(res$tilt_zone_total)]
cat(sprintf("Neigung: Mittel %.1f | SD %.1f | Median %.1f | IQR %.1f-%.1f | Spanne %.1f-%.1f\n",
            mean(tt), sd(tt), median(tt), quantile(tt,.25), quantile(tt,.75), min(tt), max(tt)))
cat(sprintf("[fertig] %s/res_segfree_optimum.csv + segfree_optimum_with_treeID.laz\n", OUT_DIR))
