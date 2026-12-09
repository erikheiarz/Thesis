# =============================================================================
# LAUF DES DICHTEEXPERIMENTS AUF DER KALIBRIERFLAECHE
# -----------------------------------------------------------------------------
# Startet phase5_subsampling_clean_en.R auf der Kalibrierwolke
# (data/nlas/nlas.laz) und schreibt in einen eigenen Ordner, ohne
# outputs/phase5 zu ueberschreiben. Dauer: rund 45 Minuten (02.10.2026).
# Aufruf: Rscript run_phase5_kalibrierflaeche.R
# Ab 06.10.2026: Zieldichte auf die Flaeche der vier Ausschnitte bezogen
# (74,2 m2). Der Lauf vom 02.10.2026 (Huelle um alles, 192,9 m2) bleibt
# unveraendert in outputs/phase5_rerun_010_80/kalibrierflaeche.
# =============================================================================
# setwd("C:/Users/erikh/OneDrive/Dokumente/project_val")
P5_FOLLOW_AOI <- FALSE
P5_OUT_ROOT <- "outputs/A3_subsampling_6.6/kalibrierflaeche_ausschnitte"
t0 <- Sys.time()
source("files/phase5_subsampling_clean_en.R")
cat("
### Lauf fertig nach", format(Sys.time() - t0), "
")
