source("files_production/study_20261027/plan.R")
suppressPackageStartupMessages({library(lidR); library(terra)})
study_check_existing()
reference <- read.csv("../project_val/outputs/A0_parametersuche/dtm_wahl.csv",stringsAsFactors=FALSE)
if(nrow(reference)!=1L || reference$cls_algo!="CSF" || reference$int_method!="TIN" || reference$res_m!=.15)
  stop("Der Studienplan setzt den protokollierten CSF-TIN-Referenzlauf mit 0.15 m voraus")
raw <- "data/raw_las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped.copc.laz"
mask <- study_val("A0_parametersuche", "boden_MCC_STD.rds")
rank <- study_val("A0_parametersuche", "stage1_ranking.csv")
frozen <- read.csv("../_lauf/STUDIENINPUTS_20261027.csv",stringsAsFactors=FALSE)
for (i in seq_len(nrow(frozen))) {
  p <- file.path("..",frozen$path[i])
  if(!file.exists(p)||unname(tools::md5sum(p))!=frozen$md5[i])
    stop("Studieneingabe hat sich seit der Planerstellung geaendert: ",p)
}
dtm <- study_mcc("dtm", "dtm_kette.tif")
gnd <- study_mcc("dtm", "las_gnd_kette.laz")
dir.create(dirname(dtm), recursive = TRUE, showWarnings = FALSE)
terrain_inputs <- c(raw,mask,rank,"files_production/study_20261027/prepare_mcc.R","files_production/study_20261027/plan.R")
inputs <- study_log_input(terrain_inputs, study_mcc("inputs_current.csv"))
sig <- file.path(dirname(dtm), "inputs_used.csv")
if (study_reuse(terrain_inputs,sig,c(dtm,gnd))) {
  cat("MCC-TIN: gepruefter bestehender Ganzflaechenstand wird verwendet.\n")
} else {
  previous <- c(dtm, gnd, sig)
  if (any(file.exists(previous))) {
    archive <- study_mcc("archive", format(Sys.time(), "%Y%m%d_%H%M%S"))
    dir.create(archive, recursive = TRUE)
    for (p in previous[file.exists(previous)]) file.copy(p, archive, overwrite = FALSE)
  }
  las <- readLAS(raw, select = "xyzcr")
  labels <- readRDS(mask)
  s1 <- read.csv(rank)
  expected <- s1$n_ground[s1$param_id == "MCC_STD"]
  if (length(labels) != npoints(las) || anyNA(labels) ||
      !all(labels %in% c(FALSE, TRUE)) || length(expected) != 1L || sum(labels) != expected)
    stop("A0-Bodenmaske passt nicht zur Rohwolke oder zur protokollierten MCC-Klassifikation")
  # Keine erneute MCC-Klassifikation: genau die Maske des abgeschlossenen A0-Laufs.
  las@data$Classification <- ifelse(labels, 2L, 1L)
  set.seed(42)
  raster <- rasterize_terrain(las, res = .15, algorithm = tin())
  writeLAS(las, gnd)
  writeRaster(raster, dtm, overwrite = TRUE)
  study_save_run(terrain_inputs,sig,c(dtm,gnd))
  rm(las, raster); invisible(gc())
}
# Die wiederverwendete MCC-Kalibrierwolke muss auf genau diesem Gelaende beruhen.
cal_dtm <- study_val("A2S_dtm_sensitivitaet","MCC_STD","dtm_tin.tif")
if(!file.exists(cal_dtm)) stop("MCC-Kalibrier-DTM fehlt: ",cal_dtm)
.a <- terra::rast(dtm); .b <- terra::rast(cal_dtm)
if(!terra::compareGeom(.a,.b,stopOnError=FALSE) ||
   terra::global(is.na(.a)!=is.na(.b),"sum",na.rm=TRUE)[1,1]!=0 ||
   !isTRUE(terra::global(abs(.a-.b),"max",na.rm=TRUE)[1,1] <= 1e-6))
  stop("MCC-Kalibrier- und Anwendungs-DTM stimmen nicht ueberein; keine unbemerkte Uebertragung")
rm(.a,.b)
# Rezept separat speichern; die GNSS-basierte A0-Entscheidung wird nicht veraendert.
w <- read.csv(rank, stringsAsFactors = FALSE)
w <- w[w$param_id == "MCC_STD", , drop = FALSE]
w$cls_id <- w$param_id; w$cls_algo <- w$algo
w$int_method <- "TIN"; w$res_m <- .15
write.csv(w, study_mcc("dtm_recipe.csv"), row.names = FALSE)
DTM_RECIPE_OVERRIDE <- as.list(w)
PATH_OVERRIDE <- list(out_dtm = dirname(dtm), dtm_tif = dtm,
  out_chm = study_mcc("chm"), chm_tif = study_mcc("chm", "chm_MCC_TIN.tif"),
  out_seg = study_mcc("seg_las"), nlas = study_mcc("seg_las", "nlas.laz"),
  nlas_thesis = study_mcc("seg_las", "nlas.laz"),
  seg_las = study_mcc("seg_las", "seg_li2012_nlas_GNSS.laz"),
  ttops_csv = study_mcc("ttops", "ttops_MCC_TIN.csv"))
.paths <- c(dtm,gnd,"files_production/phase2_preprocessing.R","files_production/config_production.R","files_production/dtm_rezept.R")
.outputs <- c(PATH_OVERRIDE$nlas,PATH_OVERRIDE$seg_las,PATH_OVERRIDE$chm_tif)
.manifest <- study_mcc("normalisation_inputs.csv")
if(study_reuse(.paths,.manifest,.outputs)) cat("Gepruefte MCC-Normalisierung und Segmentierung bleiben erhalten.\n") else {
  study_archive_files(.outputs,study_mcc())
  source("files_production/phase2_preprocessing.R")
  study_save_run(.paths,.manifest,.outputs)
}
cat("MCC-TIN: Ganzflaechen-DTM, Normalisierung und Li2012-Segmentierung fertig.\n")
