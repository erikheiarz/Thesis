# =============================================================================
# GUETE DES GELAENDEMODELLS — KENNZAHLEN FUER DAS ERGEBNISKAPITEL
# -----------------------------------------------------------------------------
# Bodenhoehe der Kontrollpunkte: GNSS-Punkte S2 minus Stabhoehe, Pyramidenecken
# minus ihre Hoehe ueber dem Boden (beides aus phase1b_dtm_evaluation.R). Die
# beiden Messkampagnen haben keinen gemeinsamen Hoehenbezug; bewertet wird
# deshalb die RMSE nach Abzug des mittleren Versatzes je Kampagne. Fuer die
# Rankings der Parametersuche ist das sqrt(RMSE^2 - Bias^2).
#
# Aufruf aus dem Projektwurzelverzeichnis project:
#     Rscript files_production/chapter_terrain/terrain_quality_stats.R
# =============================================================================
suppressPackageStartupMessages({ library(terra); library(lidR) })

OUT      <- "outputs_production/B02_dtm_kapitel_6.1/terrain_quality"
DTM_PROD <- "outputs_production/B01_gelaende/dtm/dtm_kette.tif"
OPT      <- "../project_val/outputs/A0_parametersuche"
# DTM_OPT  <- file.path(OPT, "dtm/dtm_optimal_CSF_KNN.tif")
# Seit 23.10.2026 wird das DTM auf der ganzen Flaeche gewaehlt (A0) und genau so
# angewendet (B01): Optimum und verwendetes DTM sind dasselbe Raster.
DTM_OPT  <- DTM_PROD
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
source("files_production/dtm_rezept.R")
W <- dtm_wahl()

k <- new.env()
for (x in parse("files_production/phase1b_dtm_evaluation.R"))
  if (is.call(x) && identical(x[[1]], as.name("<-")) && is.symbol(x[[2]]) &&
      as.character(x[[2]]) %in% c("ROVER_H", "PYR_LEG")) eval(x, k)
ohne_versatz <- function(rmse, bias) sqrt(rmse^2 - bias^2)

# --- Kontrollpunkte und Residuen --------------------------------------------
g  <- read.csv(text = sub(",$", "", readLines("data/GNSS/DT_s2/s2_DT.csv")))
s1 <- read.csv("data/GNSS/DT_s1/s1_DT.csv")
p  <- read.csv("data/GNSS/pyramids/20230725_Pyramids.csv", check.names = FALSE)
dtm <- rast(DTM_PROD)
p <- p[p$Easting > xmin(dtm) & p$Easting < xmax(dtm) & p$Northing > ymin(dtm) & p$Northing < ymax(dtm) &
       !grepl("center", p$Description, ignore.case = TRUE), ]
P <- rbind(data.frame(campaign = "gnss_s2", point = as.character(g$Name), easting = g$Easting,
                      northing = g$Northing, ground_m = g$Elevation - k$ROVER_H),
           data.frame(campaign = "pyramid_s2", point = paste(p$Name, p$Description), easting = p$Easting,
                      northing = p$Northing, ground_m = p$Elevation - k$PYR_LEG))
P$residual_production_m <- extract(dtm, cbind(P$easting, P$northing), method = "bilinear")[, 1] - P$ground_m
P$residual_optimal_m <- extract(rast(DTM_OPT), cbind(P$easting, P$northing), method = "bilinear")[, 1] - P$ground_m
P$centred_production_m <- P$residual_production_m - ave(P$residual_production_m, P$campaign)
write.csv(P, file.path(OUT, "T1_control_points.csv"), row.names = FALSE)

T2 <- do.call(rbind, lapply(c("production", "optimal"), function(m) {
  r <- P[[paste0("residual_", m, "_m")]]
  do.call(rbind, lapply(unique(P$campaign), function(cp) {
    x <- r[P$campaign == cp]
    data.frame(model = m, campaign = cp, n = sum(is.finite(x)), offset_m = mean(x),
               rmse_without_offset_m = sqrt(mean((x - mean(x))^2)), min_m = min(x), max_m = max(x))
  }))
}))
write.csv(T2, file.path(OUT, "T2_dtm_accuracy.csv"), row.names = FALSE)

# --- Bodenanteil der vorhandenen klassifizierten Wolken ----------------------
# T3 <- do.call(rbind, lapply(c("outputs_production/dtm/las_gnd_CSF.laz", "outputs_production/dtm/las_gnd_MCC.laz",
#                               "data/nlas_thesis_stand.laz"), function(f) {
T3 <- do.call(rbind, lapply(c("outputs_production/B01_gelaende/dtm/las_gnd_kette.laz", "outputs_production/B01_gelaende/seg_las/nlas.laz"),
                            function(f) {
  cl <- readLAS(f, select = "c")@data$Classification
  data.frame(file = basename(f), points = length(cl), ground = sum(cl == 2L),
             ground_share_pct = 100 * mean(cl == 2L))
}))
write.csv(T3, file.path(OUT, "T3_ground_share.csv"), row.names = FALSE)

# --- DTM-Wahl ohne Versatz (seit 24.10.2026: Standardwerte, A0) ---------------
# Bis 24.10.2026 fasste dieser Abschnitt ein Gitter aus 80 Einstellungen
# zusammen (T4 je Verfahren, T4b Kachel-Vorauswahl, T5 Streuung der besten
# zehn); das Gitter steht jetzt als Anhang in A0G_gitter_anhang.
s1r <- read.csv(file.path(OPT, "stage1_ranking.csv")); s2r <- read.csv(file.path(OPT, "stage2_ranking.csv"))
if (any(!s1r$algo %in% c("CSF", "PMF", "MCC")) || any(!s2r$int_method %in% c("TIN", "KNN")) ||
    !"gewaehlt" %in% names(s1r))
  stop("Altes Ranking: zuerst A0 (Standardwerte) neu rechnen")
s1r$e <- ohne_versatz(s1r$rmse_m, s1r$bias_m); s2r$e <- ohne_versatz(s2r$rmse_m, s2r$bias_m)
T4 <- rbind(
  data.frame(stage = "classification", candidate = s1r$param_id, method = s1r$algo,
             ground_share_pct = s1r$pct_ground, ground_share_calibration_pct = s1r$pct_ground_kal,
             rmse_without_offset_m = s1r$e, offset_m = s1r$bias_m, rmse_m = s1r$rmse_m,
             chosen = as.logical(s1r$gewaehlt), time_s = s1r$time_s),
  data.frame(stage = "interpolation", candidate = s2r$combo_id, method = s2r$int_method,
             ground_share_pct = NA, ground_share_calibration_pct = NA,
             rmse_without_offset_m = s2r$e, offset_m = s2r$bias_m, rmse_m = s2r$rmse_m,
             chosen = as.logical(s2r$gewaehlt), time_s = s2r$time_interp_s))
write.csv(T4, file.path(OUT, "T4_dtm_selection.csv"), row.names = FALSE)

k$ID_VERW <- W$cls_id
b1 <- s1r[as.logical(s1r$gewaehlt), ]; b2 <- s2r[as.logical(s2r$gewaehlt), ]
T5 <- data.frame(
  quantity = c("stage 1 filters", "stage 2 settings", "gnss points", "gnss points in cloud", "tie threshold mm",
               "chosen filter", "best filter", "chosen minus best filter mm", "chosen combination",
               "best combination", "chosen minus best combination mm", "matches thesis recipe",
               "spread stage 1 mm", "spread stage 2 mm"),
  value = c(nrow(s1r), nrow(s2r), nrow(g) + nrow(s1), nrow(g), W$gleichstand_mm,
            b1$param_id, s1r$param_id[which.min(s1r$e)], 1000 * (b1$e - min(s1r$e)), b2$combo_id,
            s2r$combo_id[which.min(s2r$e)], 1000 * (b2$e - min(s2r$e)), W$entspricht_thesis,
            1000 * diff(range(s1r$e)), 1000 * diff(range(s2r$e))))
write.csv(T5, file.path(OUT, "T5_optimisation_summary.csv"), row.names = FALSE)

# --- Parameter: Wahl von A0 gegen verwendetes DTM ------------------------------
cfg <- new.env()
for (x in parse("files_production/config_production.R"))
  if (is.call(x) && identical(x[[1]], as.name("<-")) && is.symbol(x[[2]]) &&
      as.character(x[[2]]) == "DTM_RES") eval(x, cfg)
b1$cls_algo <- b1$algo
T6 <- data.frame(parameter = c("ground classification", "filter parameters", "interpolation",
                               "interpolation neighbours k", "KNN power p", "DTM resolution m"),
                 optimised = c(b1$algo, dtm_filter_text(b1), b2$int_method, b2$int_k, b2$int_p, cfg$DTM_RES),
                 used = c(W$cls_algo, dtm_filter_text(W), W$int_method, W$int_k, W$int_p, W$res_m))
if (!identical(as.character(T6$optimised), as.character(T6$used)))
  stop("Wahl von A0 und verwendetes DTM-Rezept weichen voneinander ab")
write.csv(T6, file.path(OUT, "T6_parameters.csv"), row.names = FALSE)

print(T2, row.names = FALSE); print(T4, row.names = FALSE); print(T5, row.names = FALSE); print(T6, row.names = FALSE)
