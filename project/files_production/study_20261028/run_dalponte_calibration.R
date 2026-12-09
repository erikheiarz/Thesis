source("files_production/study_20261028/common.R")
tools_ <- variant_field_tools(); counts <- list(); pairs <- list()
sources <- c(extension_sources(),"files_production/study_20261028/run_dalponte_calibration.R",
  "../_lauf/A_VARIANTEN_20261027.csv","../_lauf/A_PCA_STUFEN_20261027.csv")
engine <- native_a()
for(filter in c("CSF","MCC")) {
  input <- calibration_cloud(filter)
  sources <- unique(c(sources,input,variant_dtm(filter)))
  seg_file <- extension_out("segmentation",filter,"dalponte_calibration.laz")
  seg_manifest <- paste0(seg_file,".inputs.csv")
  seg_sources <- c(input,variant_dtm(filter),extension_sources())
  old_csf <- study_val("A1_vorverarbeitung/data/seg_las/segmentierte_punktwolke_dalponte_nlas_GNSS.laz")
  if(filter=="CSF") seg_sources <- c(seg_sources,old_csf)
  if(!study_reuse(seg_sources,seg_manifest,seg_file)) {
    dir.create(dirname(seg_file),recursive=TRUE,showWarnings=FALSE)
    study_archive_files(c(seg_file,seg_manifest,paste0(seg_manifest,".outputs.csv")),dirname(seg_file))
    # Use the existing CSF segmentation verbatim; MCC uses the same A1 recipe.
    if(filter=="CSF") stopifnot(file.copy(old_csf,seg_file,overwrite=TRUE))
    else writeLAS(segment_calibration(read_cloud(input),"dalponte2016"),seg_file)
    study_save_run(seg_sources,seg_manifest,seg_file)
  }
  seg <- read_cloud(seg_file)
  design <- variant_cases()
  for(i in seq_len(nrow(design))) {
    v <- design[i,]; key <- paste("A",filter,"dalponte",v$case_setting,"calibration",sep="_")
    folder <- extension_out("dalponte",filter,v$case_setting)
    dir.create(folder,recursive=TRUE,showWarnings=FALSE)
    result_file <- file.path(folder,"axes.csv"); manifest <- file.path(folder,"inputs.csv")
    case_sources <- c(sources,seg_file,seg_manifest,paste0(seg_manifest,".outputs.csv"))
    cat(sprintf("Dalponte %s %s (%d/%d)\n",filter,v$case_setting,i,nrow(design))); flush.console()
    if(!study_reuse(case_sources,manifest,result_file)) {
      study_archive_files(c(result_file,manifest,paste0(manifest,".outputs.csv")),folder)
      params <- list(segmenter="dalponte2016",tolerance=v$tolerance,z_max=v$z_max,
        minimum=v$min_stem_points,pca_distance=v$pca_max_distance,gap=v$max_z_gap)
      res <- fit_a(seg,params,engine,segmented=TRUE)
      if(!nrow(res)) res <- data.frame(treeID=integer(),easting=numeric(),northing=numeric(),
        tilt_zone_1m=numeric(),tilt_zone_2m=numeric(),tilt_zone_5m=numeric(),tilt_zone_total=numeric())
      write.csv(res,result_file,row.names=FALSE)
      study_save_run(case_sources,manifest,result_file)
    }
    res <- read.csv(result_file); mt <- tools_$match_field(res)
    if(!nrow(mt)) mt <- data.frame(field_id=integer(),treeID=integer(),tilt_field=numeric(),
      tilt_zone_1m=numeric(),tilt_zone_2m=numeric(),tilt_zone_5m=numeric(),tilt_zone_total=numeric())
    mt$run <- rep(key,nrow(mt)); pairs[[key]] <- mt[,c("run","field_id","treeID","tilt_field",
      "tilt_zone_1m","tilt_zone_2m","tilt_zone_5m","tilt_zone_total")]
    counts[[key]] <- data.frame(run=key,method="A",area="calibration",preprocessing=paste0(filter,"-TIN"),
      setting=v$case_setting,n_stems=nrow(res),csv=result_file,seg_las=seg_file,dtm=variant_dtm(filter),
      z_min=NA_real_,z_max=v$z_max,tolerance=v$tolerance,min_stem_points=v$min_stem_points,
      min_inliers=NA_integer_,pca_distance=v$pca_max_distance,segmenter="dalponte2016")
    sources <- unique(c(sources,result_file,manifest,paste0(manifest,".outputs.csv")))
  }
}
li <- collect_variant_a("calibration")
lc <- do.call(rbind,li$counts); lp <- do.call(rbind,li$pairs); lc$segmenter <- "li2012"
C <- rbind(lc,do.call(rbind,counts)); P <- rbind(lp,do.call(rbind,pairs))
out <- extension_out("comparison"); dir.create(out,recursive=TRUE,showWarnings=FALSE)
ranking <- select_variant(C,P,"A",area="calibration")
write.csv(C,file.path(out,"calibration_counts.csv"),row.names=FALSE)
write.csv(P,file.path(out,"calibration_pairs.csv"),row.names=FALSE)
write.csv(ranking,file.path(out,"calibration_ranking.csv"),row.names=FALSE)
write.csv(ranking[ranking$selected,],file.path(out,"selected_a_calibration.csv"),row.names=FALSE)
per_group <- do.call(rbind,lapply(split(C,paste(C$segmenter,C$preprocessing)),function(c)
 select_variant(c,P,"A",area="calibration")))
write.csv(per_group[per_group$selected,],file.path(out,"best_by_segmenter_dtm.csv"),row.names=FALSE)
contrasts <- lapply(seq_len(nrow(C[C$segmenter=="dalponte2016",])),function(i) {
 d <- C[C$segmenter=="dalponte2016",][i,]
 l <- C[C$segmenter=="li2012"&C$preprocessing==d$preprocessing&C$setting==d$setting,]
 stopifnot(nrow(l)==1L)
 pair <- function(key) P[P$run==key&is.finite(P$tilt_zone_1m)&is.finite(P$tilt_field),]
 lp <- pair(l$run); dp <- pair(d$run); ids<-intersect(lp$field_id,dp$field_id)
 error <- function(x) if(length(ids)>=2L) sqrt(mean((x$tilt_zone_1m[x$field_id %in% ids]-x$tilt_field[x$field_id %in% ids])^2)) else NA_real_
 data.frame(preprocessing=d$preprocessing,setting=d$setting,li_axes=l$n_stems,dalponte_axes=d$n_stems,
  li_field_n=nrow(lp),dalponte_field_n=nrow(dp),common_n=length(ids),field_ids=paste(sort(ids),collapse=";"),
  li_rmse=error(lp),dalponte_rmse=error(dp))
})
write.csv(bind_rows(contrasts),file.path(out,"segmenter_contrasts.csv"),row.names=FALSE)
sources <- unique(c(sources,li$sources))
study_save_run(sources,file.path(out,"inputs.csv"),list.files(out,pattern="[.]csv$",full.names=TRUE)[
 !grepl("inputs[.]csv",list.files(out,pattern="[.]csv$",full.names=TRUE))])
cat("Calibration comparison complete; application results remain unchanged.\n")
if(ranking$segmenter[ranking$selected]!="li2012")
 stop("FACHLICHE ENTSCHEIDUNG: Dalponte gewinnt die Kalibrierauswahl. Die vorhandene Li2012-Anwendung darf deshalb nicht als Uebertragung dieses Siegers beschrieben werden. Vor weiterem Lauf die Anwendungsauswahl mit dem Nutzer klaeren.")
