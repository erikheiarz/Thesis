source("files_production/study_20261027/variants.R")
source("files_production/study_20261027/select_variant.R")
a <- collect_variant_a("calibration")
P <- do.call(rbind,a$pairs); C <- do.call(rbind,a$counts)
rankings <- list(); design <- list(); definitions <- variant_cases()
for(filter in c("CSF","MCC")) {
  rank <- select_variant(C,P,"A",paste0(filter,"-TIN"),area="calibration")
  selected <- rank[rank$selected,,drop=FALSE]
  # Retain every agreed configuration at PCA 1 m; add two PCA counterchecks at the calibration winner.
  chosen_setting <- sub("_P(1|035|off)$","",selected$setting)
  d <- definitions[definitions$setting==chosen_setting |
                     definitions$pca_id=="P1",,drop=FALSE]
  d$filter <- filter; d$calibration_selected <- d$case_setting==selected$setting
  design[[filter]] <- d; rankings[[filter]] <- rank
}
out <- variant_out("comparison");dir.create(out,recursive=TRUE,showWarnings=FALSE)
write.csv(do.call(rbind,rankings),file.path(out,"calibration_selection.csv"),row.names=FALSE)
design <- do.call(rbind,design);stopifnot(nrow(design)==12L)
write.csv(design,file.path(out,"application_plan.csv"),row.names=FALSE)
study_log_input(c(a$sources,"../_lauf/A_VARIANTEN_20261027.csv","../_lauf/A_PCA_STUFEN_20261027.csv",
 "files_production/study_20261027/plan_application_variants.R","files_production/study_20261027/select_variant.R",
 file.path(out,"application_plan.csv"),file.path(out,"calibration_selection.csv")),
 file.path(out,"application_plan_sources.csv"))
cat("Vorausgewaehlte Anwendungsläufe:",nrow(design),"\n")
print(design[,c("filter","setting","pca_id","tolerance","z_max","min_stem_points")],row.names=FALSE)
