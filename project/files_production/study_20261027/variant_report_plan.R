# Activated only for the explicitly selected-variant report steps.
source("files_production/study_20261027/variants.R")
variant_verify_selection <- function() {
  f <- variant_out("comparison","selection_provenance.csv")
  of <- paste0(f,".outputs.csv")
  if(!all(file.exists(c(f,of)))) stop("Gepruefte Variantenwahl fehlt: zuerst V_SEL rechnen")
  inputs <- read.csv(f,colClasses="character");outputs <- read.csv(of,colClasses="character")
  if(!study_reuse(inputs$path,f,outputs$path)) stop("Variantenwahl oder ihre Quellen wurden geaendert: V_SEL erneut rechnen")
}
variant_verify_selection()
variant_selected <- function(method,filter=NULL,area="application") {
  file <- variant_out("comparison",if(is.null(filter)) "selected_workflows.csv" else "best_by_dtm.csv")
  if(!file.exists(file)) stop("Variantenwahl fehlt: zuerst V_SEL rechnen")
  d <- read.csv(file,stringsAsFactors=FALSE); d <- d[d$method==method,,drop=FALSE]
  if(!is.null(filter)) d <- d[d$preprocessing==paste0(filter,"-TIN"),,drop=FALSE]
  stopifnot(nrow(d)==1L)
  if(area=="calibration") {
    all <- read.csv(variant_out("comparison","stem_counts.csv"),stringsAsFactors=FALSE)
    d <- all[all$run==sub("_application$","_calibration",d$run),,drop=FALSE]
    stopifnot(nrow(d)==1L)
  }
  d
}
study_out <- variant_out
study_mcc <- function(...) reference_out("MCC_TIN",...)
study_active_a_seg <- function() variant_selected("A")$seg_las
study_active_b_dir <- function() dirname(variant_selected("B")$csv)
study_active_a_dtm <- function() variant_selected("A")$dtm
study_active_b_dtm <- function() variant_selected("B")$dtm
study_active_a_label <- function() {
  a <- variant_selected("A")
  sprintf("A: %s, tolerance %.2f m, upper bound %.0f m, %d stem points, PCA %s",a$preprocessing,a$tolerance,a$z_max,a$min_stem_points,if(is.finite(a$pca_distance)) paste0(a$pca_distance," m") else "off")
}
study_active_b_label <- function() {
  b <- variant_selected("B")
  sprintf("B: %s, %.2f-%.0f m, tolerance %.2f m, %d inliers",b$preprocessing,b$z_min,b$z_max,b$tolerance,b$min_inliers)
}
study_path <- function(p) {
  p <- gsub("\\\\","/",p)
  a <- variant_selected("A"); b <- variant_selected("B")
  prefix <- "outputs_production/B03_detektion/tree_tilt/gridoptimum/"
  if(startsWith(p,prefix)) return(file.path(dirname(a$csv),substring(p,nchar(prefix)+1L)))
  prefix <- "outputs_production/S20261027/A_MCC_application/tilt/gridoptimum/"
  if(startsWith(p,prefix)) return(file.path(dirname(a$csv),substring(p,nchar(prefix)+1L)))
  for(prefix in c("outputs_production/B03_detektion/stem_only/","outputs_production/B03_detektion/stem_only_tol010_min50/"))
    if(startsWith(p,prefix)) return(file.path(dirname(b$csv),substring(p,nchar(prefix)+1L)))
  if(identical(p,"outputs_production/B01_gelaende/seg_las/seg_li2012_nlas_GNSS.laz")) return(a$seg_las)
  p <- sub("outputs_production/B04_methodenvergleich_6.4",variant_out("B04"),p,fixed=TRUE)
  p <- sub("outputs_production/B05_neigung_6.3",variant_out("B05"),p,fixed=TRUE)
  p <- sub("outputs_production/S20261027/B04",variant_out("B04"),p,fixed=TRUE)
  p <- sub("outputs_production/S20261027/B05",variant_out("B05"),p,fixed=TRUE)
  p
}
