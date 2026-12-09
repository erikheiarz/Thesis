source("files_production/study_20261027/plan.R")
if (study_enabled()) {
  cat("Studienplan aktiv: Kalibrieroptimum K und Anwendung A50 bleiben getrennt.\n")
  print(study_cases(), row.names = FALSE)
  cat("Die Ergebnis- und Zuordnungspruefung erfolgt in Schritt S2.\n")
  quit(save = "no", status = 0L)
}
# =============================================================================
# ARBEITSPUNKTE AUS DEN KALIBRIERGITTERN IN DIE SKRIPTE EINTRAGEN
# -----------------------------------------------------------------------------
# Schritt A2W, zwischen den Kalibriergittern (A2) und allem, was den
# Arbeitspunkt verwendet (A2R, B03). Waehlt je Methode nach
# arbeitspunkt_regel.R und traegt die Werte in die Zahlenzuweisungen der
# Skripte ein, die den Arbeitspunkt verwenden. Die Werte bleiben als Zahlen im
# Code, weil Kapitelgeneratoren und Pruefskripte sie dort lesen. Jede Aenderung
# wird mit altem und neuem Wert in _lauf/arbeitspunkte_eingetragen.csv
# protokolliert; pruefe_arbeitspunkte.R (A2P) prueft das Ergebnis.
#
#   Methode B: files_production/phase2d_stem_only_ransac.R (Hauptlauf),
#              files_production/phase2d_stemonly_gridoptimum.R,
#              project_val/files/calibration_chapter/rerun_segfree_at_grid_optimum.R
#   Methode A: files_production/phase3_tilt_gridoptimum.R,
#              project_val/files/calibration_chapter/render_optimum_presegmented.R
#
# Aufruf aus dem Projektwurzelverzeichnis project:
#     Rscript files_production/setze_arbeitspunkte.R
# =============================================================================
source("files_production/arbeitspunkt_regel.R")
PROTOKOLL <- "../_lauf/arbeitspunkte_eingetragen.csv"

gb <- read.csv(F_GB); ga <- read.csv(F_GA)
if (!"z_min_stem" %in% names(gb)) stop("Gitter von B ohne z_min_stem: A2 mit dem Gitter vom 23.10.2026 rechnen")
wb <- wahl(gb); wa <- wahl(ga)
# Schreibweise wie in den Skripten: Toleranz 0.10, Grenzen 5.0 / 0.2, Inlier 50L
tol <- function(x) sprintf("%.2f", x)
hoe <- function(x) sprintf("%.1f", x)
inl <- function(x) sprintf("%dL", as.integer(x))

ZIELE <- list(
  list(datei = "files_production/phase2d_stem_only_ransac.R",
       werte = c(RANSAC_TOL = tol(wb$ransac_tol), Z_MAX_STEM = hoe(wb$z_max_stem),
                 MIN_INLIERS = inl(wb$min_inliers), Z_MIN_STEM = hoe(wb$z_min_stem))),
  list(datei = "files_production/phase2d_stemonly_gridoptimum.R",
       werte = c(RANSAC_TOL = tol(wb$ransac_tol), Z_MAX_STEM = hoe(wb$z_max_stem),
                 MIN_INLIERS = inl(wb$min_inliers), Z_MIN_STEM = hoe(wb$z_min_stem))),
  list(datei = "../project_val/files/calibration_chapter/rerun_segfree_at_grid_optimum.R",
       werte = c(OPT_TOL = tol(wb$ransac_tol), OPT_ZMAX = hoe(wb$z_max_stem),
                 OPT_MIN = inl(wb$min_inliers), OPT_ZMIN = hoe(wb$z_min_stem))),
  list(datei = "files_production/phase3_tilt_gridoptimum.R",
       werte = c(OPT_TOL = tol(wa$ransac_tol), OPT_ZMAX = hoe(wa$z_max_stem), OPT_MIN = inl(wa$min_inliers))),
  list(datei = "../project_val/files/calibration_chapter/render_optimum_presegmented.R",
       werte = c(OPT_TOL = tol(wa$ransac_tol), OPT_ZMAX = hoe(wa$z_max_stem), OPT_MIN = inl(wa$min_inliers))))

log <- list(); neu_text <- list()
for (z in ZIELE) {
  roh <- rawToChar(readBin(z$datei, "raw", file.info(z$datei)$size))
  # Zeilen mit ihrem eigenen Zeilenende, damit gemischte Dateien unveraendert bleiben
  teile  <- regmatches(roh, gregexpr("[^\n]*\n|[^\n]+$", roh, useBytes = TRUE))[[1]]
  zeilen <- sub("\r?\n$", "", teile, useBytes = TRUE)
  ende   <- substring(teile, nchar(zeilen, type = "bytes") + 1)
  for (n in names(z$werte)) {
    muster <- sprintf("^(\\s*|.*;\\s*)(%s\\s*<-\\s*)([0-9.]+L?)", n)
    treffer <- which(grepl(muster, zeilen, perl = TRUE, useBytes = TRUE) & !grepl("^\\s*#", zeilen, useBytes = TRUE))
    if (length(treffer) != 1) stop(sprintf("%s: Zuweisung %s %d-mal gefunden - nichts geaendert", z$datei, n, length(treffer)))
    alt <- sub(paste0(muster, ".*"), "\\3", zeilen[treffer], perl = TRUE, useBytes = TRUE)
    zeilen[treffer] <- sub(muster, paste0("\\1\\2", z$werte[[n]]), zeilen[treffer], perl = TRUE, useBytes = TRUE)
    log[[length(log) + 1]] <- data.frame(zeit = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), datei = z$datei,
                                         zeile = treffer, groesse = n, alt = alt, neu = z$werte[[n]])
  }
  neu_text[[z$datei]] <- paste0(zeilen, ende, collapse = "")
}
# Erst schreiben, wenn jede Zuweisung in jeder Datei gefunden wurde
for (f in names(neu_text)) writeBin(charToRaw(neu_text[[f]]), f)
log <- do.call(rbind, log)
utils::write.table(log, PROTOKOLL, sep = ",", row.names = FALSE, col.names = !file.exists(PROTOKOLL),
                   append = file.exists(PROTOKOLL), qmethod = "double")
print(log[, c("datei", "groesse", "alt", "neu")], row.names = FALSE)
cat(sprintf("[ok] B: Toleranz %s m, Untergrenze %s m, Obergrenze %s m, Mindestinlier %s | A: %s m, %s m, %s\n",
            tol(wb$ransac_tol), hoe(wb$z_min_stem), hoe(wb$z_max_stem), inl(wb$min_inliers),
            tol(wa$ransac_tol), hoe(wa$z_max_stem), inl(wa$min_inliers)))
