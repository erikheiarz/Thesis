# Studienplan: Vorverarbeitung, Parameteruebertragung und Mikrorelief-Gegenprobe.
# Alle Pfade sind relativ zu project/. Bestehende Ergebnisse bleiben Quellen.
study_base <- function() {
  x <- Sys.getenv("STUDY_TEST_ROOT", "")
  if (nzchar(x)) return(x)
  if (basename(getwd()) == "project_val") "../project" else "."
}
study_out <- function(...) file.path(study_base(), "outputs_production", "S20261027", ...)
study_val <- function(...) file.path(study_base(), "..", "project_val", "outputs", ...)
study_enabled <- function() {
  Sys.getenv("STUDY_LEGACY", "0") != "1" &&
    file.exists(file.path(study_base(), "..", "_lauf", "STUDIENPLAN_20261027.csv"))
}
study_check_existing <- function() {
  f <- file.path(study_base(),"..","_lauf","STUDIENBESTAND_20261027.csv")
  s <- read.csv(f,stringsAsFactors=FALSE)
  for(i in seq_len(nrow(s))) {
    p <- file.path(study_base(),"..",s$path[i])
    if(!file.exists(p)||unname(tools::md5sum(p))!=s$md5[i])
      stop("Vorhandener Referenzlauf wurde seit der Studienplanung veraendert: ",p)
  }
  invisible(TRUE)
}
study_cases <- function() data.frame(
  case = c("B_CSF_K", "B_CSF_A50", "B_CSF_A80", "B_MCC_K", "B_MCC_A50"),
  preprocessing = c("CSF-TIN", "CSF-TIN", "CSF-TIN", "MCC-TIN", "MCC-TIN"),
  z_min = c(.1, .2, .2, .1, .2), z_max = c(6, 5, 5, 6, 5),
  tolerance = .1, min_inliers = c(50L, 50L, 80L, 50L, 50L),
  role = c("calibration transfer", "application main", "microrelief control",
           "preprocessing control", "preprocessing control"), stringsAsFactors = FALSE)
study_b_dir <- function(case) {
  switch(case,
    B_CSF_K = file.path(study_base(), "outputs_production/B03_detektion/stem_only"),
    B_CSF_A50 = file.path(study_base(), "outputs_production/B03_detektion/stem_only_tol010_min50"),
    B_CSF_A80 = file.path(study_base(), "outputs_production/B03_detektion/stem_only_rerun_010_80"),
    B_MCC_K = study_out("B_MCC_K"), B_MCC_A50 = study_out("B_MCC_A50"),
    stop("Unbekannte B-Variante: ", case))
}
study_a_dir <- function(filter = "MCC", area = "application") {
  study_out(paste0("A_", filter, "_", area), "tilt", "gridoptimum")
}
study_a_csv <- function(filter = "MCC", area = "application")
  file.path(study_a_dir(filter, area), "tree_tilt_results_gridoptimum_harmonised.csv")
study_mcc <- function(...) study_out("MCC_TIN", ...)
study_log_input <- function(paths, out) {
  if (any(!file.exists(paths))) stop("Eingaben fehlen: ", paste(paths[!file.exists(paths)], collapse = ", "))
  d <- data.frame(path = normalizePath(paths, winslash = "/"),
                  md5 = unname(tools::md5sum(paths)), size = as.character(file.info(paths)$size))
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  write.csv(d, out, row.names = FALSE)
  invisible(d)
}
study_signature <- function(paths) {
  if(any(!file.exists(paths))) stop("Studieneingabe fehlt: ",paste(paths[!file.exists(paths)],collapse=", "))
  data.frame(path=normalizePath(paths,winslash="/"),md5=unname(tools::md5sum(paths)),size=as.character(file.info(paths)$size))
}
study_reuse <- function(paths, manifest, outputs) {
  of <- paste0(manifest,".outputs.csv")
  if(!file.exists(manifest)||!file.exists(of)||any(!file.exists(outputs))) return(FALSE)
  identical(read.csv(manifest,stringsAsFactors=FALSE,colClasses="character"),study_signature(paths)) &&
    identical(read.csv(of,stringsAsFactors=FALSE,colClasses="character"),study_signature(outputs))
}
study_save_run <- function(paths, manifest, outputs) {
  dir.create(dirname(manifest),recursive=TRUE,showWarnings=FALSE)
  write.csv(study_signature(paths),manifest,row.names=FALSE)
  write.csv(study_signature(outputs),paste0(manifest,".outputs.csv"),row.names=FALSE)
}
study_archive_files <- function(paths, folder) {
  paths <- paths[file.exists(paths)]
  if(!length(paths)) return(invisible(NULL))
  stamp <- gsub(":","",format(Sys.time(),"%Y%m%d_%H%M%OS6"),fixed=TRUE)
  dest <- file.path(folder,"archive",stamp)
  dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  for(p in paths) if(!isTRUE(file.copy(p,dest,overwrite=FALSE))) stop("Sicherung fehlgeschlagen: ",p)
}
study_path <- function(p) {
  if (!study_enabled()) return(p)
  p <- gsub("\\\\", "/", p)
  if (grepl("B03_detektion/stem_only/", p, fixed = TRUE))
    p <- sub("B03_detektion/stem_only/", "B03_detektion/stem_only_tol010_min50/", p, fixed = TRUE)
  if (grepl("B03_detektion/tree_tilt/gridoptimum/", p, fixed = TRUE))
    p <- sub("outputs_production/B03_detektion/tree_tilt/gridoptimum/",
             "outputs_production/S20261027/A_MCC_application/tilt/gridoptimum/", p, fixed = TRUE)
  if (grepl("B01_gelaende/seg_las/seg_li2012", p, fixed = TRUE))
    p <- sub("B01_gelaende/seg_las/", "S20261027/MCC_TIN/seg_las/", p, fixed = TRUE)
  p <- sub("outputs_production/B04_methodenvergleich_6.4", "outputs_production/S20261027/B04", p, fixed = TRUE)
  p <- sub("outputs_production/B05_neigung_6.3", "outputs_production/S20261027/B05", p, fixed = TRUE)
  p
}

# Reference runs stay unchanged unless an explicit variant-report step is used.
study_active_a_seg <- function() study_mcc("seg_las","seg_li2012_nlas_GNSS.laz")
study_active_b_dir <- function() study_b_dir("B_CSF_A50")
study_active_a_dtm <- function() study_mcc("dtm","dtm_kette.tif")
study_active_b_dtm <- function() "outputs_production/B01_gelaende/dtm/dtm_kette.tif"
if(identical(Sys.getenv("STUDY_VARIANT_REPORT"),"1"))
  source("files_production/study_20261027/variant_report_plan.R")
