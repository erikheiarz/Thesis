# One supplementary case; native fitting expressions are unchanged.
source("files_production/study_20261028/common.R")
stopifnot(STUDY_FILTER %in% c("CSF","MCC"))
design <- read.csv(variant_out("comparison","application_plan.csv"))
row <- design[design$filter==STUDY_FILTER&design$setting==STUDY_SETTING&design$pca_id==STUDY_PCA,,drop=FALSE]
stopifnot(nrow(row)==1L,row$max_z_gap==.5)
base <- file.path(study_base(),"outputs_production/S20261028_Dalponte_Anwendung")
seg <- file.path(base,"segmentation",STUDY_FILTER,"seg_dalponte_nlas_GNSS.laz")
out <- file.path(base,"cases",STUDY_FILTER,row$case_setting,"tilt/gridoptimum")
result <- file.path(out,"tree_tilt_results_gridoptimum_harmonised.csv")
manifest <- file.path(out,"inputs.csv")
sources <- unique(c(extension_sources(),"files_production/phase3_tilt_gridoptimum.R",
 "files_production/dtm_rezept.R","files_production/chapter_63/gridoptimum_run_inputs.R",
 "files_production/study_20261028/run_dalponte_application_case.R",
 variant_out("comparison","application_plan.csv"),seg,paste0(seg,".inputs.csv"),paste0(seg,".inputs.csv.outputs.csv"),variant_dtm(STUDY_FILTER)))
checkpoints <- function() list.files(file.path(out,"checkpoints"),pattern="[.]rds$",full.names=TRUE)
if(length(checkpoints())&&study_reuse(sources,manifest,c(result,checkpoints()))) {
 cat("Verified Dalponte case retained:",result,"\n")
} else {
 dir.create(out,recursive=TRUE,showWarnings=FALSE)
 study_archive_files(c(result,manifest,paste0(manifest,".outputs.csv")),out)
 PATH_OVERRIDE <- list(seg_las=seg,tilt_csv=file.path(dirname(out),"tree_tilt_results.csv"))
 if(STUDY_FILTER=="MCC") DTM_RECIPE_OVERRIDE <- as.list(read.csv(reference_out("MCC_TIN","dtm_recipe.csv")))
 HARMONISED <- TRUE
 overrides <- list(OPT_TOL=row$tolerance,OPT_ZMAX=row$z_max,OPT_MIN=as.integer(row$min_stem_points))
 driver <- parse("files_production/phase3_tilt_gridoptimum.R");changed<-character()
 keys <- vapply(driver,function(x) if(assignment(x)) as.character(x[[2]]) else "",character(1))
 stopifnot(all(vapply(names(overrides),function(k) sum(keys==k)==1L,logical(1))))
 # Same parameter/PCA adapter as run_a_variant.R; never reuse a Li2012 fit.
 for(.variant_expression in driver) {
  if(assignment(.variant_expression)&&as.character(.variant_expression[[2]]) %in% names(overrides)) {
   key<-as.character(.variant_expression[[2]]);.variant_expression[[3]]<-overrides[[key]];changed<-c(changed,key)
  }
  if(assignment(.variant_expression)&&is.call(.variant_expression[[3]])&&
     identical(.variant_expression[[3]][[1]],as.name("filter_tree_outliers_pca"))) {
   PCA_MAX_PERP_DIST<-row$pca_max_distance
   if(is.infinite(PCA_MAX_PERP_DIST)) .variant_expression[[3]]<-as.name("las")
  }
  eval(.variant_expression,globalenv())
 }
 stopifnot(setequal(changed,names(overrides)),!anyDuplicated(changed),
  PARAMS$ransac_tol==row$tolerance,PARAMS$min_pts==row$min_stem_points,OPT_ZMAX==row$z_max,
  PCA_MAX_PERP_DIST==row$pca_max_distance,getOption("seg.max_z_gap")==row$max_z_gap)
 for(cp in checkpoint) {
  saved<-readRDS(cp);saved$variant<-row;saved$segmenter<-"dalponte2016";saved$role<-"supplementary application sensitivity"
  saved$source_md5<-c(saved$source_md5,tools::md5sum(sources[!sources %in% names(saved$source_md5)]));saveRDS(saved,cp)
 }
 if(!file.exists(result)||!length(checkpoints())) stop("Dalponte case incomplete: ",out)
 study_save_run(sources,manifest,c(result,checkpoints()))
}
