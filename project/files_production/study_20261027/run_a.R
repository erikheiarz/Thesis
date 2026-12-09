source("files_production/study_20261027/plan.R")
if (!exists("STUDY_FILTER")) STUDY_FILTER <- "MCC"
if (!exists("STUDY_AREA")) STUDY_AREA <- "application"
stopifnot(STUDY_FILTER %in% c("CSF", "MCC"), STUDY_AREA %in% c("calibration", "application"))
if (STUDY_AREA == "calibration") {
  seg <- if (STUDY_FILTER == "MCC")
    study_val("A2S_dtm_sensitivitaet/MCC_STD/data/seg_las/segmentierte_punktwolke_li2012_nlas_GNSS.laz") else
    study_val("A1_vorverarbeitung/data/seg_las/segmentierte_punktwolke_li2012_nlas_GNSS.laz")
  # A2S legt die MCC-Kalibriersegmentierung im Unterordner methode_a ab.
  if (!file.exists(seg) && STUDY_FILTER == "MCC")
    seg <- study_val("A2S_dtm_sensitivitaet/MCC_STD/methode_a/segmentierte_punktwolke_li2012_nlas_GNSS.laz")
} else seg <- study_mcc("seg_las", "seg_li2012_nlas_GNSS.laz")
if (!file.exists(seg)) stop("Segmentierung fehlt: ", seg)
out <- dirname(dirname(study_a_dir(STUDY_FILTER, STUDY_AREA)))
PATH_OVERRIDE <- list(seg_las = seg, tilt_csv = file.path(out, "tilt", "tree_tilt_results.csv"))
if (STUDY_FILTER == "MCC") DTM_RECIPE_OVERRIDE <- as.list(read.csv(study_mcc("dtm_recipe.csv")))
# Gleicher Fit, PCA, Seed und bestehender 0.5-m-Kontinuitaetstest auf beiden Flaechen.
HARMONISED <- TRUE
STUDY_A_PARAMETERS <- list(tol = .15, zmax = 5, min = 50L)
.opt <- new.env()
for (.ex in parse("files_production/phase3_tilt_gridoptimum.R"))
  if (is.call(.ex) && identical(.ex[[1]],as.name("<-")) && is.symbol(.ex[[2]]) &&
      as.character(.ex[[2]]) %in% c("OPT_TOL","OPT_ZMAX","OPT_MIN")) eval(.ex,.opt)
if (.opt$OPT_TOL != .15 || .opt$OPT_ZMAX != 5 || .opt$OPT_MIN != 50L)
  stop("A-Arbeitspunkt weicht vom expliziten Studienplan ab")
.paths <- c(seg,"files_production/phase3_tilt.R","files_production/phase3_tilt_gridoptimum.R",
            "files_production/config_production.R","files_production/dtm_rezept.R",
            "files_production/study_20261027/run_a.R","files_production/study_20261027/plan.R")
.manifest <- file.path(study_a_dir(STUDY_FILTER,STUDY_AREA),"input_manifest.csv")
.result <- study_a_csv(STUDY_FILTER,STUDY_AREA)
.checkpoints <- function() list.files(file.path(dirname(.result),"checkpoints"),pattern="[.]rds$",full.names=TRUE)
if(length(.checkpoints()) && study_reuse(.paths,.manifest,c(.result,.checkpoints()))) cat("Gepruefter A-Lauf bleibt erhalten:",.result,"\n") else {
  study_archive_files(c(.result,.manifest,paste0(.manifest,".outputs.csv")),dirname(.result))
  source("files_production/phase3_tilt_gridoptimum.R")
  if(!length(.checkpoints())) stop("A-Checkpoint fehlt nach dem Fit")
  study_save_run(.paths,.manifest,c(.result,.checkpoints()))
}
