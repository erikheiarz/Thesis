# Dalponte2016 mit seinen besten Kalibriereinstellungen auf der Anwendungsflaeche (06.11.2026, Wunsch der Nutzerin).
# Ergaenzung, ersetzt keine Hauptergebnisse; nichts wird in die Thesis geschrieben.
#
# Ablauf (gleiche Regeln wie fuer Li2012, Kapitel 5.4):
#  1  Dalponte-Segmentierung der Anwendungsflaeche je Gelaendemodell (vorhanden seit 28.10.; neu nur, wenn sich
#     Eingaben geaendert haben). Gleiche normalisierte Wolke und Bodenmaske wie die Li2012-Segmentierung,
#     Kronenmodell 0,20 m, subcircle 0,2, 3x3-Median, lmf(LMF_WS_FUN) wie config_production.R, nur automatische
#     Baumspitzen, Dalponte th_tree 2, th_seed 0,35, th_cr 0,45, max_cr 10, Segmente unter 1,5 m verworfen.
#  2  Je Gelaendemodell der Dalponte-Kalibriersieger nach der Auswahlregel
#     (S20261028_Kalibrierung/comparison/best_by_segmenter_dtm.csv): CSF-TIN R0_P035, MCC-TIN R3_P035.
#  3  Achsen mit run_a_variant_dalponte.R (= run_a_variant.R, nur andere Eingangswolke und Ausgabeordner).
#  4  Auswahl auf der Anwendungsflaeche mit select_variant() (meiste Feldbaeume, dann RMSE, dann MAE),
#     Vergleich mit den Li2012-Laeufen (Kalibriersieger je DTM und berichtete Konfiguration MCC-TIN R3_P035).
#
# Aufruf aus project:  Rscript files_production/study_20261028/run_dalponte_application_best.R
source("files_production/study_20261028/common.R")
base <- file.path(study_base(), "outputs_production", "S20261028_Dalponte_Anwendung")
out_cmp <- file.path(base, "best", "comparison")
dir.create(out_cmp, recursive = TRUE, showWarnings = FALSE)

# Hauptergebnisse schuetzen
plan_file <- variant_out("comparison", "application_plan.csv")
design_li <- read.csv(plan_file)
li <- collect_variant_a("application", design_li)
protected <- unique(c(li$sources, list.files(variant_out("comparison"), full.names = TRUE, pattern = "[.]csv$")))
before <- study_signature(protected)

# 1 Segmentierung --------------------------------------------------------------------------------------------
sources <- unique(c(extension_sources(), "files_production/phase2_preprocessing.R",
                    "files_production/study_20261028/run_dalponte_application.R",
                    "files_production/study_20261028/run_dalponte_application_best.R",
                    "files_production/study_20261028/run_a_variant_dalponte.R", plan_file,
                    variant_out("comparison", "application_plan_sources.csv"), file.path(base, "runtime_R_versions.txt")))
for (filter in c("CSF", "MCC")) {
  input <- if (filter == "CSF") file.path(study_base(), "outputs_production/B01_gelaende/seg_las/nlas.laz") else
    reference_out("MCC_TIN", "seg_las", "nlas.laz")
  seg <- file.path(base, "segmentation", filter, "seg_dalponte_nlas_GNSS.laz"); mf <- paste0(seg, ".inputs.csv")
  if (file.exists(mf)) {
    alt <- read.csv(mf, colClasses = "character")
    if (study_reuse(alt$path, mf, seg)) { cat(filter, ": vorhandene Dalponte-Segmentierung geprueft und uebernommen\n"); next }
  }
  cat(filter, ": Dalponte-Segmentierung wird neu gerechnet\n"); flush.console()
  sf <- unique(c(input, variant_dtm(filter), sources))
  dir.create(dirname(seg), recursive = TRUE, showWarnings = FALSE)
  study_archive_files(c(seg, mf, paste0(mf, ".outputs.csv")), dirname(seg))
  cloud <- read_cloud(input); recipe <- new.env(parent = globalenv())
  definitions("files_production/config_production.R", recipe, c("LMF_WS_FUN"), functions = FALSE)
  set.seed(42L)
  chm <- rasterize_canopy(cloud, .20, p2r(subcircle = .2), pkg = "terra")
  chm <- terra::focal(chm, w = matrix(1, 3, 3), fun = median, na.rm = TRUE)
  tops <- locate_trees(chm, lmf(recipe$LMF_WS_FUN))
  if (!nrow(tops)) stop("Keine Baumspitzen fuer ", filter)
  segmented <- segment_trees(filter_poi(cloud, Classification != 2L),
                             dalponte2016(chm, tops, th_tree = 2, th_seed = .35, th_cr = .45, max_cr = 10))
  h <- tapply(segmented$Z, segmented$treeID, max)
  segmented@data$treeID[segmented$treeID %in% as.numeric(names(h)[h < 1.5])] <- NA
  writeLAS(segmented, seg)
  terra::writeRaster(chm, file.path(dirname(seg), "chm.tif"), overwrite = TRUE)
  write.csv(st_drop_geometry(tops), file.path(dirname(seg), "automatic_treetops.csv"), row.names = FALSE)
  study_save_run(sf, mf, seg)
  rm(cloud, segmented, chm, tops); gc()
}

# 2 Kalibriersieger von Dalponte -----------------------------------------------------------------------------
best <- read.csv(extension_out("comparison", "best_by_segmenter_dtm.csv"))
best <- best[best$segmenter == "dalponte2016", ]
stopifnot(nrow(best) == 2L, setequal(best$preprocessing, c("CSF-TIN", "MCC-TIN")))
best$filter <- sub("-TIN", "", best$preprocessing)
best$cfg <- sub("_P.*$", "", best$setting); best$pca <- sub("^R[0-3]_", "", best$setting)
write.csv(best, file.path(out_cmp, "dalponte_calibration_winners.csv"), row.names = FALSE)
print(best[, c("preprocessing", "setting", "n_stems", "field_n", "selection_rmse")])

# 3 Achsen ----------------------------------------------------------------------------------------------------
rscript <- file.path(R.home("bin"), "Rscript.exe")
for (i in seq_len(nrow(best))) {
  b <- best[i, ]
  folder <- file.path(base, "best", b$filter, b$setting, "application", "tilt", "gridoptimum")
  dir.create(folder, recursive = TRUE, showWarnings = FALSE); log <- file.path(folder, "run.log")
  if (file.exists(log)) study_archive_files(log, folder)
  cmd <- sprintf("STUDY_FILTER <- '%s'; STUDY_SETTING <- '%s'; STUDY_PCA <- '%s'; STUDY_AREA <- 'application'; source('files_production/study_20261028/run_a_variant_dalponte.R')",
                 b$filter, b$cfg, b$pca)
  cat(sprintf("[%d/2] Dalponte %s %s -> %s\n", i, b$preprocessing, b$setting, log)); flush.console()
  t0 <- Sys.time()
  status <- system2(rscript, c("-e", shQuote(cmd)), stdout = log, stderr = log)
  cat(sprintf("      Rueckgabe %s, %.1f min\n", status, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  if (!identical(status, 0L)) stop("Dalponte-Lauf fehlgeschlagen, siehe ", log)
}

# 4 Auswertung ------------------------------------------------------------------------------------------------
tools_ <- variant_field_tools()
lies <- function(f) {
  st <- read.csv(f)
  st[is.finite(st$easting) & is.finite(st$northing), , drop = FALSE]
}
kenn <- function(key, segmenter, pre, setting, f) {
  st <- lies(f); t1 <- st$tilt_zone_1m[is.finite(st$tilt_zone_1m)]
  mt <- tools_$match_field(st)
  if (!nrow(mt)) mt <- data.frame(field_id = integer(), treeID = integer(), tilt_field = numeric(), tilt_zone_1m = numeric(),
                                  tilt_zone_2m = numeric(), tilt_zone_5m = numeric(), tilt_zone_total = numeric())
  mt$run <- rep(key, nrow(mt))
  zeile <- data.frame(run = key, method = "A", area = "application", preprocessing = pre, setting = setting,
                      segmenter = segmenter, n_stems = nrow(st), n_axes_1m = length(t1), csv = f,
                      median_tilt_1m = median(t1), share_gt15 = mean(t1 > 15), share_gt30 = mean(t1 > 30),
                      share_gt45 = mean(t1 > 45))
  m <- do.call(rbind, lapply(c("tilt_zone_1m", "tilt_zone_2m", "tilt_zone_5m", "tilt_zone_total"), function(z)
    tools_$metric(mt, zeile[, c("run"), drop = FALSE], z, "own")))
  list(count = zeile, pairs = mt[, c("run", "field_id", "treeID", "tilt_field", "tilt_zone_1m", "tilt_zone_2m",
                                     "tilt_zone_5m", "tilt_zone_total")], metrics = m)
}
res <- list()
for (i in seq_len(nrow(best))) {
  b <- best[i, ]
  f <- file.path(base, "best", b$filter, b$setting, "application", "tilt", "gridoptimum",
                 "tree_tilt_results_gridoptimum_harmonised.csv")
  res[[length(res) + 1]] <- kenn(paste("A", b$filter, "dalponte", b$setting, "application", sep = "_"),
                                 "dalponte2016", b$preprocessing, b$setting, f)
}
li_runs <- data.frame(filter = c("CSF", "MCC", "MCC"), setting = c("R2_P035", "R3_P1", "R3_P035"),
                      rolle = c("Li2012 calibration winner CSF-TIN", "Li2012 calibration winner MCC-TIN",
                                "Li2012 reported configuration (Chapter 6.3)"))
for (i in seq_len(nrow(li_runs))) {
  r <- li_runs[i, ]
  f <- variant_a_csv(r$filter, sub("_P.*$", "", r$setting), "application", sub("^R[0-3]_", "", r$setting))
  res[[length(res) + 1]] <- kenn(paste("A", r$filter, "li2012", r$setting, "application", sep = "_"),
                                 "li2012", paste0(r$filter, "-TIN"), r$setting, f)
}
C <- bind_rows(lapply(res, `[[`, "count")); P <- bind_rows(lapply(res, `[[`, "pairs"))
M <- bind_rows(lapply(res, `[[`, "metrics"))
write.csv(C, file.path(out_cmp, "application_counts.csv"), row.names = FALSE)
write.csv(P, file.path(out_cmp, "application_field_pairs.csv"), row.names = FALSE)
write.csv(M, file.path(out_cmp, "application_field_metrics.csv"), row.names = FALSE)

# Auswahl unter den Dalponte-Laeufen nach der Regel der Arbeit (zwischen den Gelaendemodellen)
Cd <- C[C$segmenter == "dalponte2016", ]; Pd <- P[P$run %in% Cd$run, ]
auswahl <- tryCatch(select_variant(Cd, Pd, "A", area = "application"),
                    error = function(e) { cat("Auswahl nicht moeglich:", conditionMessage(e), "\n"); NULL })
if (!is.null(auswahl)) write.csv(auswahl, file.path(out_cmp, "dalponte_application_selection.csv"), row.names = FALSE)

# Paarvergleich auf gemeinsamen Feldbaeumen: Dalponte (je DTM und gewaehlt) gegen Li2012 gleicher DTM und berichtet
paar <- function(a, b) {
  pa <- P[P$run == a & is.finite(P$tilt_zone_1m) & is.finite(P$tilt_field), ]
  pb <- P[P$run == b & is.finite(P$tilt_zone_1m) & is.finite(P$tilt_field), ]
  ids <- sort(intersect(pa$field_id, pb$field_id))
  r <- function(p) { e <- p$tilt_zone_1m[p$field_id %in% ids] - p$tilt_field[p$field_id %in% ids]
                     if (length(e) >= 2) sqrt(mean(e^2)) else NA_real_ }
  data.frame(run_a = a, run_b = b, common_n = length(ids), field_ids = paste(ids, collapse = ";"),
             rmse_a = r(pa), rmse_b = r(pb))
}
vgl <- bind_rows(paar("A_CSF_dalponte_R0_P035_application", "A_CSF_li2012_R2_P035_application"),
                 paar("A_MCC_dalponte_R3_P035_application", "A_MCC_li2012_R3_P1_application"),
                 paar("A_MCC_dalponte_R3_P035_application", "A_MCC_li2012_R3_P035_application"),
                 paar("A_CSF_dalponte_R0_P035_application", "A_MCC_li2012_R3_P035_application"))
write.csv(vgl, file.path(out_cmp, "paired_dalponte_vs_li2012.csv"), row.names = FALSE)

after <- study_signature(protected)
if (!identical(before, after)) stop("Hauptergebnisse haben sich waehrend der Ergaenzung geaendert - bitte pruefen")
writeLines(capture.output(sessionInfo()), file.path(out_cmp, "sessionInfo.txt"))
cat("\n=== Ergebnis ===\n"); print(C[, c("run", "n_stems", "n_axes_1m", "median_tilt_1m", "share_gt30")], row.names = FALSE)
print(M[M$zone == "tilt_zone_1m", c("run", "n", "field_ids", "rmse", "bias", "mae", "ci_low", "ci_high")], row.names = FALSE)
print(vgl, row.names = FALSE)
cat("Fertig:", out_cmp, "\n")
