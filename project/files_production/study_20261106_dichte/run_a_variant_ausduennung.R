# Kopie von study_20261027/run_a_variant.R fuer ausgeduennte UAV-SfM-Wolken (06.11.2026).
source("files_production/study_20261027/variants.R")
stopifnot(exists("STUDY_FILTER"),exists("STUDY_AREA"),exists("STUDY_SETTING"))
if(!exists("STUDY_PCA")) STUDY_PCA <- "P1"
row <- variant_cases(); row <- row[row$setting==STUDY_SETTING&row$pca_id==STUDY_PCA,,drop=FALSE]
stopifnot(nrow(row)==1L)
# Nur Dichtevergleich UAV/ALS (06.11.2026, Wunsch der Nutzerin): optional die Mindestpunktzahl (min_stem_points) des
# ALS-Ergebnisses derselben Dichte (THIN_MIN_A vom Aufrufer run_uav_ausduennung_als_inlier.R); sonst wie R3.
if(exists("THIN_MIN_A")) row$min_stem_points <- as.integer(THIN_MIN_A)
cat(sprintf("[Ausduennung] min_stem_points = %d, tolerance = %.2f\n",row$min_stem_points,row$tolerance))
# EINZIGER INHALTLICHER UNTERSCHIED zu run_a_variant.R: ausgeduennte, neu mit Li2012 segmentierte Eingangswolke
# (THIN_SEG) und eigener Ausgabeordner (THIN_OUT_A); kein vorhandener Fit wird uebernommen.
stopifnot(STUDY_AREA=="application",exists("THIN_SEG"),exists("THIN_OUT_A"))
seg <- THIN_SEG
if(!file.exists(seg)) stop("Segmentierte Eingangswolke fehlt: ",seg)
out <- THIN_OUT_A
result <- file.path(out,"tree_tilt_results_gridoptimum_harmonised.csv")
manifest <- file.path(out,"inputs.csv")
sources <- c(seg,"../_lauf/A_VARIANTEN_20261027.csv","../_lauf/A_PCA_STUFEN_20261027.csv",
             "files_production/phase3_tilt.R","files_production/phase3_tilt_gridoptimum.R",
             "files_production/config_production.R","files_production/dtm_rezept.R",
             "files_production/study_20261027/variants.R","files_production/study_20261027/run_a_variant.R",
             "files_production/study_20261106_dichte/run_a_variant_ausduennung.R",
             "files_production/study_20261027/plan.R","files_production/chapter_63/gridoptimum_run_inputs.R")
checkpoints <- function() list.files(file.path(out,"checkpoints"),pattern="[.]rds$",full.names=TRUE)
if(length(checkpoints())&&study_reuse(sources,manifest,c(result,checkpoints()))) {
  cat("Gepruefte Variante bleibt erhalten:",result,"\n")
} else {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  study_archive_files(c(result,manifest,paste0(manifest,".outputs.csv")),out)
  # R0 may reuse an existing full fit only after native provenance and parameter checks.
  prior <- if(STUDY_AREA=="application"&&STUDY_FILTER=="CSF")
    "outputs_production/B03_detektion/tree_tilt/gridoptimum/tree_tilt_results_gridoptimum_harmonised.csv" else
    file.path(reference_out(paste0("A_",STUDY_FILTER,"_",STUDY_AREA)),"tilt","gridoptimum","tree_tilt_results_gridoptimum_harmonised.csv")
  reused <- FALSE
  if(FALSE) {  # ausgeduennte Wolke: niemals einen vorhandenen Fit uebernehmen
    source("files_production/chapter_63/gridoptimum_run_inputs.R")
    native <- load_gridoptimum_run(prior)
    saved <- readRDS(native$checkpoint)
    input_hash <- unname(tools::md5sum(seg))
    stopifnot(native$parameters$ransac_tol==row$tolerance,native$parameters$min_pts==row$min_stem_points,
              native$z_max==row$z_max,native$pca_distance==row$pca_max_distance,input_hash %in% unname(saved$source_md5),saved$master_seed==42L)
    dir.create(file.path(out,"checkpoints"),recursive=TRUE,showWarnings=FALSE)
    stopifnot(file.copy(prior,result,overwrite=FALSE),
              file.copy(native$checkpoint,tempfile("reference_",tmpdir=file.path(out,"checkpoints"),fileext=".rds"),overwrite=FALSE))
    reused <- TRUE
    cat("Referenzfit mit geprueften Eingaben und Parametern uebernommen:",prior,"\n")
  }
  if(!reused) {
    PATH_OVERRIDE <- list(seg_las=seg,tilt_csv=file.path(dirname(out),"tree_tilt_results.csv"))
    if(STUDY_FILTER=="MCC") DTM_RECIPE_OVERRIDE <- as.list(read.csv(reference_out("MCC_TIN","dtm_recipe.csv")))
    HARMONISED <- TRUE
    # Supply only the three declared parameters; all fitting expressions remain native.
    overrides <- list(OPT_TOL=row$tolerance,OPT_ZMAX=row$z_max,OPT_MIN=as.integer(row$min_stem_points))
    changed <- character(); driver <- parse("files_production/phase3_tilt_gridoptimum.R")
    keys <- vapply(driver,function(x) if(is.call(x)&&identical(x[[1]],as.name("<-"))&&is.symbol(x[[2]])) as.character(x[[2]]) else "",character(1))
    stopifnot(all(vapply(names(overrides),function(k) sum(keys==k)==1L,logical(1))))
    for(.variant_expression in driver) {
      if(is.call(.variant_expression)&&identical(.variant_expression[[1]],as.name("<-"))&&is.symbol(.variant_expression[[2]])&&
         as.character(.variant_expression[[2]]) %in% names(overrides)) {
        key <- as.character(.variant_expression[[2]]); .variant_expression[[3]] <- overrides[[key]]; changed <- c(changed,key)
      }
      if(is.call(.variant_expression)&&identical(.variant_expression[[1]],as.name("<-"))&&is.call(.variant_expression[[3]])&&
         identical(.variant_expression[[3]][[1]],as.name("filter_tree_outliers_pca"))) {
        PCA_MAX_PERP_DIST <- row$pca_max_distance
        if(is.infinite(PCA_MAX_PERP_DIST)) { .variant_expression[[3]] <- as.name("las"); cat("PCA-Filter aus: alle Punkte bleiben erhalten\n") }
      }
      eval(.variant_expression,globalenv())
    }
    stopifnot(setequal(changed,names(overrides)),!anyDuplicated(changed),
              PARAMS$ransac_tol==row$tolerance,PARAMS$min_pts==row$min_stem_points,
              OPT_ZMAX==row$z_max,PCA_MAX_PERP_DIST==row$pca_max_distance,
              getOption("seg.max_z_gap")==row$max_z_gap)
    for(cp in checkpoint) {
      saved <- readRDS(cp)
      saved$source_md5 <- c(saved$source_md5,tools::md5sum(sources[!sources %in% names(saved$source_md5)]))
      saved$variant <- row; saveRDS(saved,cp)
    }
  }
  if(!file.exists(result)||!length(checkpoints())) stop("Variantenfit unvollstaendig: ",out)
  study_save_run(sources,manifest,c(result,checkpoints()))
}
