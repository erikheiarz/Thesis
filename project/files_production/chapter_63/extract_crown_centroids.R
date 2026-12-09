# Studienauswahl 27.10.2026: nur Datenpfade, keine Aenderung der Fits.
source("files_production/study_20261027/plan.R")
if (study_enabled()) {
  if (!exists("PATH_OVERRIDE")) PATH_OVERRIDE <- list()
  PATH_OVERRIDE$out_stem_only <- study_active_b_dir()
  PATH_OVERRIDE$seg_las <- study_active_a_seg()
}
# =============================================================================
# KRONENSCHWERPUNKTE JE treeID
# -----------------------------------------------------------------------------
# Die Ergebnis-CSV der vorsegmentierten Methode traegt Koordinaten nur fuer
# Kronen, die eine Achse ergeben haben. Fuer die 1090 abgelehnten Kronen steht
# dort nichts - eine raeumliche Auswertung der Ablehnungen ist damit aus der
# CSV allein nicht moeglich.
#
# Dieses Skript holt die fehlende Information aus der Quelle: es liest die
# segmentierte Wolke und mittelt X und Y je treeID. Das laeuft einmal; das
# Ergebnis liegt danach als CSV vor und wird vom Kapitelskript nur noch
# gelesen.
#
# Aufruf aus dem Projektwurzelverzeichnis project:
#     Rscript files_production/chapter_63/extract_crown_centroids.R
# =============================================================================

suppressPackageStartupMessages({
  library(lidR)
})

source("files_production/config_production.R")

OUT <- study_path("outputs_production/B05_neigung_6.3/chapter_63_uav_tilt")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
OUT_CSV <- file.path(OUT, "crown_centroids.csv")

cat("lese:", PATH$seg_las, "\n")
las <- readLAS(PATH$seg_las)
if (is.empty(las)) stop("Wolke leer: ", PATH$seg_las, call. = FALSE)

d <- las@data
if (!"treeID" %in% names(d))
  stop("keine treeID-Spalte in der Wolke", call. = FALSE)

cat(sprintf("Punkte: %d | Kronen: %d\n",
            nrow(d), length(unique(d$treeID[!is.na(d$treeID)]))))

# Schwerpunkt je Krone. Der Median statt des Mittels, damit einzelne
# Aussenpunkte einer Krone den Schwerpunkt nicht verziehen.
ok <- !is.na(d$treeID)
agg <- aggregate(cbind(X, Y, Z) ~ treeID, data = d[ok, ],
                 FUN = median, na.rm = TRUE)
names(agg) <- c("treeID", "crown_x", "crown_y", "crown_z")

n <- aggregate(X ~ treeID, data = d[ok, ], FUN = length)
names(n) <- c("treeID", "crown_n_pts")
agg <- merge(agg, n, by = "treeID")

# Kronenhoehe als zusaetzliche Groesse: sie erlaubt spaeter zu pruefen, ob
# abgelehnte Kronen systematisch kleiner sind als angenommene.
h <- aggregate(Z ~ treeID, data = d[ok, ], FUN = max)
names(h) <- c("treeID", "crown_z_max")
agg <- merge(agg, h, by = "treeID")

write.csv(agg, OUT_CSV, row.names = FALSE)
cat(sprintf("geschrieben: %s (%d Kronen)\n", OUT_CSV, nrow(agg)))
cat(sprintf("X %.1f - %.1f | Y %.1f - %.1f\n",
            min(agg$crown_x), max(agg$crown_x),
            min(agg$crown_y), max(agg$crown_y)))
