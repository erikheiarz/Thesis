# =============================================================================
# A2S: WIE STARK HAENGT DIE STAMMDETEKTION VOM BODENFILTER AB?
# -----------------------------------------------------------------------------
# Sensitivitaetsanalyse seit 24.10.2026, keine Wahl: Das DTM der Kette waehlt
# A0 allein nach dem Gelaendefehler an den GNSS-Punkten; Methode A und B auf
# der Anwendungsflaeche nutzen nur dieses DTM. Hier laeuft dasselbe
# RANSAC-Kalibriergitter von Methode B (files/phase2d_stem_only_ransac.R,
# 54 Einstellungen, Feldbaeume der Kalibrierflaeche) auf der Kalibrierwolke,
# normalisiert mit jedem der aktiven Bodenfilter aus A0 (CSF, MCC mit den
# Standardwerten von lidR, je TIN). Gleich bleiben Rohwolke, Ausschnitt,
# Gitter, Feldmessungen und Zuordnungsverfahren; welche Feldbaeume zugeordnet
# werden, kann je Filter verschieden sein.
#   1. Bodenklassen der ganzen Flaeche aus A0 (boden_<id>.rds), TIN-DTM der
#      ganzen Flaeche (wie B01), Kalibrierwolke per Schluessel ausgeschnitten
#      und mit dem vollen DTM normalisiert (wie A1)
#   2. phase2d_stem_only_ransac.R je Filter in einem eigenen Ausgabebaum
#      (RUN_TAG = A2S_dtm_sensitivitaet/<id>), mit den zugeordneten
#      Feldbaeumen je Einstellung (GRID_MATCH_CSV)
#   3. Vergleich, getrennt nach
#      Detektion:   Staemme, zugeordnete Feldbaeume und deren IDs je Filter
#      Genauigkeit: Neigungs-RMSE (0-1 m) auf den gemeinsamen Feldbaeumen,
#                   d. h. denen, die alle aktiven Filter in derselben Einstellung
#                   zugeordnet haben (ab zwei Baeumen)
#      am Arbeitspunkt der Kette (Regel aus arbeitspunkt_regel.R auf dem
#      Gitter von A2) und gepaart ueber alle Einstellungen. Die RMSE auf den
#      jeweils eigenen Feldbaeumen steht nur zur Information in der Tabelle.
# Gegenproben: Feldbaeume je Einstellung reproduzieren die RMSE des Gitters;
# ist die Wahl von A0 ein Filter mit TIN, wird sein Gitter mit A2 verglichen.
# Teil 4 (seit 26.10.2026): dasselbe fuer Methode A (vorsegmentiert, Li2012), siehe
# dtm_sensitivitaet_methode_a.R; Spalten a_* in T_dtm_sensitivitaet.csv.
# Voraussetzung: A0 und A2. Aufruf aus project_val:
#     Rscript files/dtm_sensitivitaet_ransac.R
# =============================================================================
source("files/config.R")
source("../project/files_production/dtm_rezept.R")
suppressPackageStartupMessages({ library(lidR); library(terra); library(data.table); library(ggplot2) })
options(lidR.progress = FALSE)

A0      <- file.path(OUT_ROOT, "A0_parametersuche")
TAG0    <- "A2S_dtm_sensitivitaet"
DIR_OUT <- file.path(OUT_ROOT, TAG0)
VOLL    <- "../project/data/raw_las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped.copc.laz"
KAL     <- c("data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID1_2.copc.laz..las",
             "data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID4.copc.laz..las",
             "data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID5_6.copc.laz..las",
             "data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID3.copc.laz")
GRID_A2 <- file.path(OUT_ROOT, "A2_detektion_parametertest_6.2", "stem_only", "grid_zone_1m", "parameter_grid_results.csv")
GRID_REL  <- file.path("A2_detektion_parametertest_6.2", "stem_only", "grid_zone_1m", "parameter_grid_results.csv")
MATCH_REL <- "feldbaeume_je_einstellung.csv"
SCHLUESSEL_GITTER <- c("ransac_tol", "z_max_stem", "min_inliers", "z_min_stem")
MIN_GEMEINSAM <- 2L       # RMSE auf gemeinsamen Feldbaeumen erst ab zwei Baeumen
if (!exists("NEU")) NEU <- FALSE          # TRUE: auch vorhandene Teilergebnisse neu rechnen
dir.create(DIR_OUT, recursive = TRUE, showWarnings = FALSE)

s1 <- fread(file.path(A0, "stage1_ranking.csv"))
W  <- dtm_wahl()
if (!file.exists(GRID_A2)) stop("Gitter von A2 fehlt: ", GRID_A2, " - zuerst A2 rechnen")
RSCRIPT <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

# --- 1  Normalisierte Kalibrierwolke je Filter ---------------------------------
voll <- NULL
schluessel <- function(d) paste(round(d$X * 1000), round(d$Y * 1000), round(d$Z * 1000))
for (id in s1$param_id) {
  nlas_pfad <- file.path(DIR_OUT, id, "data", "nlas", "nlas.laz")
  if (file.exists(nlas_pfad) && !NEU) next
  if (is.null(voll)) {
    voll <- readLAS(VOLL, select = "xyzcr")
    kal  <- readLAS(KAL, select = "xyz")
    in_kal <- schluessel(voll@data) %in% schluessel(kal@data)
    if (sum(in_kal) != npoints(kal)) stop("Kalibrierwolke nicht eindeutig in der Ganzflaechenwolke")
  }
  ist <- readRDS(file.path(A0, sprintf("boden_%s.rds", id)))
  if (length(ist) != npoints(voll)) stop("Bodenklassen aus A0 passen nicht zur Wolke: ", id)
  voll@data$Classification <- ifelse(ist, 2L, 1L)
  set.seed(MASTER_SEED)
  dtm  <- rasterize_terrain(voll, res = W$res_m, algorithm = tin())
  nlas <- normalize_height(filter_poi(voll, in_kal), dtm)
  dir.create(dirname(nlas_pfad), recursive = TRUE, showWarnings = FALSE)
  writeLAS(nlas, nlas_pfad)
  terra::writeRaster(dtm, file.path(DIR_OUT, id, "dtm_tin.tif"), overwrite = TRUE)
  cat(sprintf("[1] %s: Kalibrierwolke %d Punkte, Boden %.1f %%\n", id, npoints(nlas),
              100 * mean(nlas$Classification == 2L)))
  rm(dtm, nlas); invisible(gc())
}
rm(voll); invisible(gc())

# --- 2  RANSAC-Kalibriergitter je Filter, mit Feldbaeumen je Einstellung -------
for (id in s1$param_id) {
  gitter <- file.path(DIR_OUT, id, GRID_REL)
  zuord  <- file.path(DIR_OUT, id, MATCH_REL)
  if (file.exists(gitter) && file.exists(zuord) && !NEU) next
  log <- file.path(DIR_OUT, id, "phase2d.log")
  befehl <- sprintf("RUN_TAG <- '%s/%s'; GRID_MATCH_CSV <- '%s'; source('files/phase2d_stem_only_ransac.R')",
                    TAG0, id, normalizePath(zuord, winslash = "/", mustWork = FALSE))
  cat(sprintf("[2] %s: RANSAC-Gitter ... (Protokoll %s)\n", id, log)); flush.console()
  st <- system2(RSCRIPT, c("-e", shQuote(befehl)), stdout = log, stderr = sub("\\.log$", "_fehler.log", log))
  if (!identical(st, 0L) || !file.exists(gitter) || !file.exists(zuord))
    stop("phase2d fuer ", id, " fehlgeschlagen, siehe ", log)
}

# --- 3  Vergleich -------------------------------------------------------------
source("../project/files_production/arbeitspunkt_regel.R")   # wahl()
gA2 <- fread(GRID_A2)
ap  <- as.data.table(wahl(as.data.frame(gA2)))[, ..SCHLUESSEL_GITTER]   # Arbeitspunkt der Kette
auf_ap <- function(d) merge(d, ap, by = SCHLUESSEL_GITTER)
G <- rbindlist(lapply(s1$param_id, function(id)
  cbind(param_id = id, fread(file.path(DIR_OUT, id, GRID_REL)))))
G <- merge(G, s1[, .(param_id, algo, pct_ground, pct_ground_kal, dtm_sd_m = sd_m)], by = "param_id")
fwrite(G, file.path(DIR_OUT, "gitter_alle_filter.csv"))
M <- rbindlist(lapply(s1$param_id, function(id) cbind(param_id = id, fread(file.path(DIR_OUT, id, MATCH_REL)))))
M[, d := tilt_ransac - tilt_field]
fwrite(M, file.path(DIR_OUT, "feldbaeume_alle_filter.csv"))

# Gegenprobe 1: RMSE aus den Feldbaeumen = RMSE des Gitters (dort auf 0,001 gerundet)
v <- merge(G[is.finite(rmse_zone_1m)], M[, .(rmse_eigen = sqrt(mean(d^2))), by = c("param_id", SCHLUESSEL_GITTER)],
           by = c("param_id", SCHLUESSEL_GITTER))
if (nrow(v) == 0 || nrow(v) != nrow(G[is.finite(rmse_zone_1m)]) || max(abs(v$rmse_zone_1m - v$rmse_eigen)) > 0.001)
  stop("Feldbaeume je Einstellung reproduzieren die RMSE des Gitters nicht")
cat(sprintf("[3] Feldbaeume je Einstellung reproduzieren die Gitter-RMSE (%d Einstellungen)\n", nrow(v)))

# Gegenprobe 2 gegen A2, wenn die Wahl von A0 ein Filter mit TIN ist
gegenprobe <- NA_real_
if (W$int_method == "TIN") {
  v <- merge(G[param_id == W$cls_id], gA2, by = SCHLUESSEL_GITTER, suffixes = c("", ".a2"))
  gegenprobe <- max(abs(v$rmse_zone_1m - v$rmse_zone_1m.a2), abs(v$n_stems - v$n_stems.a2), na.rm = TRUE)
  # Nur gemeldet: B01 klassifiziert die Wolke selbst, hier stammen die Klassen
  # aus A0; kleine Abweichungen haetten diese Ursache.
  if (nrow(v) != nrow(gA2) || gegenprobe > 1e-9)
    warning(sprintf("Gegenprobe: Gitter von %s weicht von A2 ab (%d von %d Zeilen, max %.3g)",
                    W$cls_id, nrow(v), nrow(gA2), gegenprobe), call. = FALSE) else
  cat(sprintf("[3] Gegenprobe: Gitter von %s = Gitter von A2 (%d Einstellungen)\n", W$cls_id, nrow(v)))
}

# Genauigkeit auf den gemeinsamen Feldbaeumen je Einstellung
nf  <- uniqueN(s1$param_id)
gem <- M[, .(n_filter = uniqueN(param_id)), by = c(SCHLUESSEL_GITTER, "field_id")][n_filter == nf]
MG  <- merge(M, gem[, c(SCHLUESSEL_GITTER, "field_id"), with = FALSE], by = c(SCHLUESSEL_GITTER, "field_id"))
R_gem <- MG[, .(rmse_gemeinsam = sqrt(mean(d^2)), n_gemeinsam = .N), by = c("param_id", SCHLUESSEL_GITTER)]
R_gem <- R_gem[n_gemeinsam >= MIN_GEMEINSAM]
fwrite(R_gem, file.path(DIR_OUT, "rmse_gemeinsame_feldbaeume.csv"))

ref <- R_gem[param_id == W$cls_id, c(SCHLUESSEL_GITTER, "rmse_gemeinsam"), with = FALSE]
setnames(ref, "rmse_gemeinsam", "rmse_ref")
gepaart <- merge(R_gem, ref, by = SCHLUESSEL_GITTER)[, .(
  vergleichbar_n = .N, rmse_gemeinsam_median_deg = median(rmse_gemeinsam),
  rmse_diff_median_deg = median(rmse_gemeinsam - rmse_ref),
  rmse_besser_n = sum(rmse_gemeinsam < rmse_ref - 1e-9), rmse_schlechter_n = sum(rmse_gemeinsam > rmse_ref + 1e-9)),
  by = param_id]

# Detektion je Filter
ref_d <- G[param_id == W$cls_id, c(SCHLUESSEL_GITTER, "n_stems", "n_match"), with = FALSE]
setnames(ref_d, c("n_stems", "n_match"), c("stems_ref", "match_ref"))
detekt <- merge(G, ref_d, by = SCHLUESSEL_GITTER)[, .(
  einstellungen = .N, staemme_median = median(n_stems), feldbaeume_median = median(n_match),
  staemme_diff_median = median(n_stems - stems_ref), match_diff_median = median(n_match - match_ref)), by = param_id]
ids_ap <- auf_ap(M)[, .(ap_feldbaeume_ids = paste(sort(field_id), collapse = ";")), by = param_id]
gem_ap <- auf_ap(R_gem)[, .(param_id, ap_gemeinsam_n = n_gemeinsam, ap_rmse_gemeinsam_deg = rmse_gemeinsam)]
bester <- rbindlist(lapply(split(G, G$param_id), function(d) as.data.table(wahl(as.data.frame(d)))), fill = TRUE)

T1 <- merge(s1[, .(param_id, algo, n_ground, pct_ground, pct_ground_kal, dtm_rmse_ohne_versatz_m = sd_m,
                   dtm_versatz_m = bias_m, gewaehlt_dtm = param_id == W$cls_id)],
            auf_ap(G)[, .(param_id, ap_staemme = n_stems, ap_feldbaeume = n_match, ap_rmse_eigen_deg = rmse_zone_1m)],
            by = "param_id", all.x = TRUE)
for (x in list(ids_ap, gem_ap, detekt, gepaart)) T1 <- merge(T1, x, by = "param_id", all.x = TRUE)
T1 <- merge(T1, bester[, .(param_id, best_tol = ransac_tol, best_z_max = z_max_stem, best_min_inliers = min_inliers,
                           best_z_min = z_min_stem, best_staemme = n_stems, best_feldbaeume = n_match,
                           best_rmse_eigen_deg = rmse_zone_1m)], by = "param_id", all.x = TRUE)
setorder(T1, pct_ground)
T1[, arbeitspunkt := paste(sprintf("%s = %s", SCHLUESSEL_GITTER, unlist(ap)), collapse = ", ")]
T1[, referenz_gepaart := W$cls_id]
T1[, min_gemeinsam := MIN_GEMEINSAM]
T1[, gegenprobe_a2_max := gegenprobe]
fwrite(T1, file.path(DIR_OUT, "T_dtm_sensitivitaet.csv"))
print(T1[, .(param_id, pct_ground_kal, ap_staemme, ap_feldbaeume, ap_gemeinsam_n, ap_rmse_gemeinsam_deg,
             rmse_gemeinsam_median_deg, vergleichbar_n, rmse_besser_n, rmse_schlechter_n)])

# --- 4  Methode A (vorsegmentiert) je Filter ------------------------------------
# Je Filter in einem eigenen Prozess: Li2012 auf der Kalibrierwolke dieses
# Filters, Grundanpassung je Krone, Zuordnung Feldbaum <-> Krone, Gitter der
# Methode A (dtm_sensitivitaet_methode_a.R, Code der Kette). Ausgewertet wie
# Methode B: Detektion je Filter und Neigungs-RMSE auf den gemeinsamen Feldbaeumen.
FELD_A    <- file.path(OUT_ROOT, "A2_detektion_parametertest_6.2", "stem_only", "matched_stemonly_vs_field.csv")
GRID_A2_A <- file.path(OUT_ROOT, "A2_detektion_parametertest_6.2", "field_validation", "grid_aligned_zone_1m",
                       "parameter_grid_results.csv")
SCHL_A <- c("ransac_tol", "z_max_stem", "min_inliers")
pfad_a <- function(id, ...) file.path(DIR_OUT, id, "methode_a", ...)
for (id in s1$param_id) {
  if (file.exists(pfad_a(id, "feldbaeume_je_einstellung.csv")) && !NEU) next
  log <- file.path(DIR_OUT, id, "methode_a.log")
  np_ <- function(f) normalizePath(f, winslash = "/", mustWork = FALSE)
  befehl <- sprintf("NLAS_A <- '%s'; OUT_A <- '%s'; FELD_A <- '%s'; source('files/dtm_sensitivitaet_methode_a.R')",
                    np_(file.path(DIR_OUT, id, "data", "nlas", "nlas.laz")), np_(pfad_a(id)), np_(FELD_A))
  cat(sprintf("[4] %s: Methode A ... (Protokoll %s)\n", id, log)); flush.console()
  st <- system2(RSCRIPT, c("-e", shQuote(befehl)), stdout = log, stderr = sub("\\.log$", "_fehler.log", log))
  if (!identical(st, 0L) || !file.exists(pfad_a(id, "feldbaeume_je_einstellung.csv")))
    stop("Methode A fuer ", id, " fehlgeschlagen, siehe ", log)
}
GA_A <- rbindlist(lapply(s1$param_id, function(id)
  cbind(param_id = id, fread(pfad_a(id, "grid_aligned_zone_1m", "parameter_grid_results.csv")))))
MA <- rbindlist(lapply(s1$param_id, function(id) cbind(param_id = id, fread(pfad_a(id, "feldbaeume_je_einstellung.csv")))))
MA[, d := tilt_lidar - tilt_field]
fwrite(GA_A, file.path(DIR_OUT, "methode_a_gitter_alle_filter.csv"))
fwrite(MA, file.path(DIR_OUT, "methode_a_feldbaeume_alle_filter.csv"))

gA2a <- fread(GRID_A2_A)
apA  <- as.data.table(wahl(as.data.frame(gA2a)))[, ..SCHL_A]      # Arbeitspunkt Methode A der Kette
auf_apA <- function(d) merge(d, apA, by = SCHL_A)
gegenprobe_a <- NA_real_
if (W$int_method == "TIN") {
  v <- merge(GA_A[param_id == W$cls_id], gA2a, by = SCHL_A, suffixes = c("", ".a2"))
  gegenprobe_a <- max(abs(v$n_stems - v$n_stems.a2), abs(v$n_match - v$n_match.a2),
                      abs(v$rmse_zone_1m - v$rmse_zone_1m.a2), na.rm = TRUE)
  if (nrow(v) != nrow(gA2a) || gegenprobe_a > 1e-6)
    warning(sprintf("Gegenprobe Methode A: Gitter von %s weicht von A2 ab (max %.3g)", W$cls_id, gegenprobe_a),
            call. = FALSE) else
  cat(sprintf("[4] Gegenprobe: Methode-A-Gitter von %s = Gitter von A2 (%d Einstellungen)\n", W$cls_id, nrow(v)))
}
gemA <- MA[, .(n_filter = uniqueN(param_id)), by = c(SCHL_A, "field_id")][n_filter == nf]
RA <- merge(MA, gemA[, c(SCHL_A, "field_id"), with = FALSE], by = c(SCHL_A, "field_id"))[
  , .(rmse_gemeinsam = sqrt(mean(d^2)), n_gemeinsam = .N), by = c("param_id", SCHL_A)][n_gemeinsam >= MIN_GEMEINSAM]
fwrite(RA, file.path(DIR_OUT, "methode_a_rmse_gemeinsame_feldbaeume.csv"))
refA <- RA[param_id == W$cls_id, c(SCHL_A, "rmse_gemeinsam"), with = FALSE]
setnames(refA, "rmse_gemeinsam", "rmse_ref")
TA <- merge(merge(
  auf_apA(GA_A)[, .(param_id, a_ap_staemme = n_stems, a_ap_feldbaeume = n_match, a_ap_rmse_eigen_deg = rmse_zone_1m)],
  auf_apA(MA)[, .(a_ap_feldbaeume_ids = paste(sort(field_id), collapse = ";")), by = param_id], by = "param_id", all.x = TRUE),
  auf_apA(RA)[, .(param_id, a_ap_gemeinsam_n = n_gemeinsam, a_ap_rmse_gemeinsam_deg = rmse_gemeinsam)],
  by = "param_id", all.x = TRUE)
TA <- merge(TA, GA_A[, .(a_staemme_median = median(n_stems), a_feldbaeume_median = median(n_match)), by = param_id],
            by = "param_id", all.x = TRUE)
TA <- merge(TA, merge(RA, refA, by = SCHL_A)[, .(a_vergleichbar_n = .N, a_rmse_gemeinsam_median_deg = median(rmse_gemeinsam),
  a_rmse_besser_n = sum(rmse_gemeinsam < rmse_ref - 1e-9), a_rmse_schlechter_n = sum(rmse_gemeinsam > rmse_ref + 1e-9)),
  by = param_id], by = "param_id", all.x = TRUE)
TA[, a_einstellungen := nrow(gA2a)]
TA[, a_arbeitspunkt := paste(sprintf("%s = %s", SCHL_A, unlist(apA)), collapse = ", ")]
TA[, a_gegenprobe_a2_max := gegenprobe_a]
T1 <- merge(T1, TA, by = "param_id", all.x = TRUE)
setorder(T1, pct_ground)
fwrite(T1, file.path(DIR_OUT, "T_dtm_sensitivitaet.csv"))
print(T1[, .(param_id, a_ap_staemme, a_ap_feldbaeume, a_ap_feldbaeume_ids, a_ap_gemeinsam_n, a_ap_rmse_gemeinsam_deg,
             a_rmse_gemeinsam_median_deg, a_vergleichbar_n, a_rmse_besser_n, a_rmse_schlechter_n)])

# --- Abbildung: Bodenanteil gegen Stammzahl und Fehler auf gemeinsamen Baeumen ---
th_ <- theme_minimal(base_size = 11) + theme(plot.title = element_text(face = "bold"))
RG <- merge(R_gem, s1[, .(param_id, algo, pct_ground_kal)], by = "param_id")
F_RMSE <- "Tilt RMSE 0-1 m, common field trees (deg)"
lang  <- rbind(RG[, .(param_id, algo, pct_ground_kal, wert = rmse_gemeinsam, groesse = F_RMSE)],
               G[, .(param_id, algo, pct_ground_kal, wert = n_stems, groesse = "Detected stems")])
punkt <- rbind(auf_ap(RG)[, .(param_id, algo, pct_ground_kal, wert = rmse_gemeinsam, groesse = F_RMSE)],
               auf_ap(G)[, .(param_id, algo, pct_ground_kal, wert = n_stems, groesse = "Detected stems")])
p <- ggplot(lang, aes(pct_ground_kal, wert, colour = algo)) +
  geom_boxplot(aes(group = algo), width = 1.5, outlier.shape = NA, alpha = .3) +
  geom_point(data = punkt, shape = 23, size = 3, fill = "black") +
  facet_wrap(~ groesse, scales = "free_y") +
  labs(x = "Ground share of the calibration cloud (%)", y = NULL, colour = "Ground filter",
       title = "RANSAC calibration grid of method B on the active ground filters",
       subtitle = sprintf("Boxes: grid settings; diamonds: working point of the chain; RMSE on field trees matched with all filters (n >= %d)",
                          MIN_GEMEINSAM)) + th_
ggsave(file.path(DIR_OUT, "G_dtm_sensitivitaet.png"), p, width = 10, height = 5, dpi = 300, bg = "white")
writeLines(capture.output(sessionInfo()), file.path(DIR_OUT, "sessionInfo.txt"))
cat(sprintf("[fertig] -> %s\n", DIR_OUT))
