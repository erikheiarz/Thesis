# =============================================================================
# PHASE 6.7b — SENSOR_VERGLEICH.csv AUS DEM GESAMTVERGLEICH
# -----------------------------------------------------------------------------
# make_h2_publication.R liest als/SENSOR_VERGLEICH.csv. Die Datei ist eine
# Spaltenauswahl aus G1_uebersicht_alle_varianten.csv von
# phase6_7_gesamtvergleich.R (am Stand vom 06.10.2026 in allen 10 Zeilen
# identisch).
#
# Aufruf aus dem Projektwurzelverzeichnis project:
#     Rscript files_production/ALS/phase6_7b_sensor_vergleich.R
# =============================================================================
if (!exists("G1"))  G1  <- "outputs_production/B07_als/als/gesamtvergleich/tabellen/G1_uebersicht_alle_varianten.csv"
if (!exists("ZIEL")) ZIEL <- "outputs_production/B07_als/als/SENSOR_VERGLEICH.csv"

g <- read.csv(G1, check.names = FALSE)
s <- data.frame(Datensatz = g$datensatz, Dichte = g$dichte, Zweig = g$zweig, n_stems = g$n_stems,
                gematcht = g$gematcht, detect = g$detekt, rmse = g$rmse, bias = g$bias, r = g$r)
s <- s[order(s$Datensatz != "Ausgangswolke", s$Datensatz, s$Zweig), ]
write.csv(s, ZIEL, row.names = FALSE)
