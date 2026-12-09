source("files_production/study_20261027/plan.R")
if (!exists("STUDY_CASE")) stop("STUDY_CASE muss B_MCC_K oder B_MCC_A50 sein")
cases <- study_cases(); row <- cases[cases$case == STUDY_CASE, , drop = FALSE]
stopifnot(nrow(row) == 1L, startsWith(STUDY_CASE, "B_MCC_"))
out <- study_b_dir(STUDY_CASE)
PATH_OVERRIDE <- list(nlas = study_mcc("seg_las", "nlas.laz"),
                      nlas_thesis = study_mcc("seg_las", "nlas.laz"), out_stem_only = out)
DTM_RECIPE_OVERRIDE <- as.list(read.csv(study_mcc("dtm_recipe.csv")))
STEM_PARAMETER_OVERRIDE <- list(Z_MIN_STEM = row$z_min, Z_MAX_STEM = row$z_max,
                               RANSAC_TOL = row$tolerance, MIN_INLIERS = row$min_inliers)
.paths <- c(PATH_OVERRIDE$nlas,"files_production/phase2d_stem_only_ransac.R",
            "files_production/config_production.R","files_production/study_20261027/run_b.R",
            "files_production/study_20261027/plan.R")
.outputs <- file.path(out,c("tree_tilt_results_stemonly_projectarea.csv","matched_stemonly_vs_field.csv","validation_metrics_stemonly.csv","nlas_stems_only.laz"))
.manifest <- file.path(out,"input_manifest.csv")
if(study_reuse(.paths,.manifest,.outputs)) cat("Gepruefter B-Lauf bleibt erhalten:",STUDY_CASE,"\n") else {
  study_archive_files(c(.outputs,.manifest,paste0(.manifest,".outputs.csv")),out)
  source("files_production/phase2d_stem_only_ransac.R")
  study_save_run(.paths,.manifest,.outputs)
}
