# =============================================================================
# PRUEFUNG DER DTM-WAHL VOR JEDER ANWENDUNG DES DTM
# -----------------------------------------------------------------------------
# Seit 23.10.2026 wird das DTM nicht mehr festgelegt, sondern in Schritt A0 auf
# der ganzen Flaeche gewaehlt (project_val/files/phase1a_dtm_ganzflaeche.R).
# Geprueft wird:
#   1. dtm_wahl.csv ist die gewaehlte Zeile von Stufe 1 und Stufe 2 (nach der
#      Gleichstandsregel von A0); nur CSF/PMF/MCC mit TIN oder KNN-IDW (seit 24.10.2026)
#   2. phase1b (B00) rechnet an den GNSS-Punkten dieselben Werte wie A0
#   3. kein Skript, das das UAV-DTM rechnet, traegt noch ein festes Rezept;
#      alle lesen es mit files_production/dtm_rezept.R
#   4. wenn B01 schon gerechnet ist: dtm_kette.tif trifft an den GNSS-Punkten
#      die Residuen des Siegers aus A0
# Die Bewertung auf der Anwendungsflaeche mit Pyramidenecken (B00) wird nur
# berichtet; sie aendert die Wahl nicht.
#
# Aufruf aus dem Projektwurzelverzeichnis project:
#     Rscript files_production/pruefe_dtm_wahl.R
# =============================================================================
suppressPackageStartupMessages(library(terra))
source("files_production/dtm_rezept.R")
A0  <- "../project_val/outputs/A0_parametersuche"
OUT <- "outputs_production/B00_dtm_wahl/dtm_evaluation"
DTM <- "outputs_production/B01_gelaende/dtm/dtm_kette.tif"

W  <- dtm_wahl()
s1 <- read.csv(file.path(A0, "stage1_ranking.csv"))
s2 <- read.csv(file.path(A0, "stage2_ranking.csv"))
kd <- read.csv(file.path(OUT, "kandidaten.csv"))
# b2 <- s2[order(s2$rank_s2), ][1, ]   # bis 24.10.2026: Rang 1
b2 <- s2[as.logical(s2$gewaehlt), ]
b1 <- s1[as.logical(s1$gewaehlt), ]
if (nrow(b1) != 1 || nrow(b2) != 1) stop("A0: genau eine gewaehlte Zeile je Stufe erwartet")
fehler <- character(0)
gleich <- function(a, b) (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b)

# --- 1 ---
if (!(W$cls_id == b2$cls_id && W$int_method == b2$int_method && gleich(W$int_k, b2$int_k) && gleich(W$int_p, b2$int_p)))
  fehler <- c(fehler, "dtm_wahl.csv ist nicht die gewaehlte Zeile von Stufe 2")
if (W$cls_id != b1$param_id) fehler <- c(fehler, "dtm_wahl.csv ist nicht der gewaehlte Filter von Stufe 1")
if (any(!s1$algo %in% c("CSF", "PMF", "MCC")) || any(!s2$int_method %in% c("TIN", "KNN")) ||
    any(!kd$int_method %in% c("TIN", "KNN")) || !all(s1$param_id %in% kd$cls_id))
  fehler <- c(fehler, "Suche oder Bewertung: nicht erlaubte Methode oder Filter fehlt in B00")

# --- 2 ---
v <- merge(kd, s2, by = c("cls_id", "int_method", "int_k", "int_p"))
abw_b00 <- max(abs(v$rmse_ohne_versatz_gnss - v$sd_m))
if (nrow(v) < nrow(s2) || abw_b00 > 1e-6) fehler <- c(fehler, sprintf("B00 weicht an den GNSS-Punkten von A0 ab (%d von %d, %.2g m)",
                                                                     nrow(v), nrow(s2), abw_b00))

# --- 3 ---
muss <- list("files_production/phase1_dtm.R" = c("dtm_bodenfilter()", "dtm_interpolator()"),
             "files_production/cross_sensor/phase7_0_dtm_multires.R" = c("dtm_bodenfilter()", "dtm_interpolator()"),
             "files_production/phase1b_dtm_evaluation.R" = "dtm_wahl()",
             "files_production/chapter_terrain/terrain_quality_stats.R" = "dtm_wahl()",
             "../project_val/files/phase1_2_preprocessing.R" = c("B01_gelaende/dtm/las_gnd_kette.laz", "AUS_GANZFLAECHE <- TRUE"))
# Feste Rezepte duerfen nur in Zweigen stehen, die nicht laufen: in phase1b die
# Kandidatenliste, in phase1_2 der alte Weg, solange AUS_GANZFLAECHE <- TRUE gilt.
ohne_scan <- c("files_production/phase1b_dtm_evaluation.R", "../project_val/files/phase1_2_preprocessing.R")
for (f in names(muss)) {
  z <- readLines(f, warn = FALSE); z <- z[!grepl("^\\s*#", z)]
  for (s in muss[[f]]) if (!any(grepl(s, z, fixed = TRUE))) fehler <- c(fehler, sprintf("%s: '%s' fehlt", f, s))
  if (any(grepl("csf\\(\\s*(FALSE|TRUE)\\s*,\\s*[0-9]", z) | grepl("knnidw\\(k\\s*=\\s*[0-9]+L?\\s*,\\s*p\\s*=\\s*[0-9]", z)) &&
      !f %in% ohne_scan)
    fehler <- c(fehler, sprintf("%s: festes Rezept im Code", f))
}

# --- 4 ---
abw_b01 <- NA
if (file.exists(DTM)) {
  r <- read.csv(file.path(A0, "dtm_wahl_residuen.csv"))
  z <- extract(rast(DTM), cbind(r$x, r$y), method = "bilinear")[, 1] - r$z_boden
  abw_b01 <- max(abs(z - r$residuum_m))
  if (abw_b01 > 1e-4) fehler <- c(fehler, sprintf("dtm_kette.tif trifft die A0-Residuen nicht (%.2g m)", abw_b01))
}

tab <- data.frame(
  pruefung = c("Wahl (A0)", "Wahl Stufe 2 (Gleichstandsregel)", "B00: Rang der Wahl mit Pyramide", "B00: Sieger mit Pyramide",
               "B00 gegen A0 an GNSS, max m", "B01 gegen A0-Residuen, max m"),
  wert = c(dtm_kennung(W), b2$combo_id, kd$rang[kd$verwendet], kd$kandidat[kd$rang == 1],
           signif(abw_b00, 3), if (is.na(abw_b01)) "B01 noch nicht gerechnet" else signif(abw_b01, 3)))
write.csv(tab, file.path(OUT, "dtm_wahl_pruefung.csv"), row.names = FALSE)
print(tab, row.names = FALSE)
if (length(fehler)) stop(paste(c("DTM-Pruefung:", fehler), collapse = "\n  "), call. = FALSE)
cat(sprintf("[ok] %s ist die Wahl von A0 und wird von allen DTM-Skripten gelesen\n", dtm_rezept_text(W)))
