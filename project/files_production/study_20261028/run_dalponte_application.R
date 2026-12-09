# Supplement only: no main selections, microrelief or chapter files are replaced.
source("files_production/study_20261028/common.R")
base<-file.path(study_base(),"outputs_production/S20261028_Dalponte_Anwendung")
dir.create(base,recursive=TRUE,showWarnings=FALSE)
version_file<-file.path(base,"runtime_R_versions.txt")
versions<-unname(c(R.version.string,vapply(c("lidR","sf","terra","RANSAC","dplyr","clue","ggplot2"),function(p)paste(p,as.character(packageVersion(p))),character(1))))
if(file.exists(version_file)&&!identical(readLines(version_file,warn=FALSE),versions))
 stop("R/package versions changed since this supplement started; review before mixing cached cases")
writeLines(versions,version_file)
plan_file<-variant_out("comparison","application_plan.csv");design<-read.csv(plan_file)
stopifnot(nrow(design)==12L,all(design$filter %in% c("CSF","MCC")),all(table(design$filter)==6L),!anyDuplicated(paste(design$filter,design$case_setting)),all(design$max_z_gap==.5))
fixed<-variant_cases();j<-match(design$case_setting,fixed$case_setting)
stopifnot(!anyNA(j),all(design$tolerance==fixed$tolerance[j]),all(design$z_max==fixed$z_max[j]),
 all(design$min_stem_points==fixed$min_stem_points[j]),all(design$pca_max_distance==fixed$pca_max_distance[j]))
plan_sources<-read.csv(variant_out("comparison","application_plan_sources.csv"),colClasses="character")
if(any(unname(tools::md5sum(plan_sources$path))!=plan_sources$md5)) stop("Existing application plan inputs changed")
li<-collect_variant_a("application",design)
field_sources<-c("data/GNSS/DT_s2/2023-07-26_DT_S2.xlsx","data/GNSS/DT_s2/s2_DT.csv")
protected<-unique(c(li$sources,field_sources,list.files(variant_out("comparison"),full.names=TRUE,pattern="[.]csv$"),
 list.files(variant_out("microrelief_comparison"),full.names=TRUE,pattern="[.]csv$")))
before<-study_signature(protected)
write.csv(design,file.path(base,"paired_application_plan.csv"),row.names=FALSE)
write.csv(before,file.path(base,"main_results_before.csv"),row.names=FALSE)
sources<-unique(c(extension_sources(),"files_production/phase2_preprocessing.R",
 "files_production/study_20261028/run_dalponte_application.R",
 "files_production/study_20261028/run_dalponte_application_case.R",plan_file,
 variant_out("comparison","application_plan_sources.csv"),version_file))
for(filter in c("CSF","MCC")) {
 input<-if(filter=="CSF") file.path(study_base(),"outputs_production/B01_gelaende/seg_las/nlas.laz") else reference_out("MCC_TIN","seg_las","nlas.laz")
 seg<-file.path(base,"segmentation",filter,"seg_dalponte_nlas_GNSS.laz");mf<-paste0(seg,".inputs.csv")
 sf<-unique(c(input,variant_dtm(filter),sources))
 if(!study_reuse(sf,mf,seg)) {
  dir.create(dirname(seg),recursive=TRUE,showWarnings=FALSE)
  study_archive_files(c(seg,mf,paste0(mf,".outputs.csv")),dirname(seg))
  cloud<-read_cloud(input);recipe<-new.env(parent=globalenv())
  definitions("files_production/config_production.R",recipe,c("LMF_WS_FUN"),functions=FALSE)
  set.seed(42L)
  chm<-rasterize_canopy(cloud,.20,p2r(subcircle=.2),pkg="terra")
  chm<-terra::focal(chm,w=matrix(1,3,3),fun=median,na.rm=TRUE)
  tops<-locate_trees(chm,lmf(recipe$LMF_WS_FUN))
  cat(sprintf("%s: %d automatic treetops; no manual application seeds\n",filter,nrow(tops)));flush.console()
  if(!nrow(tops)) stop("No application treetops for ",filter)
  # Same normalised input and non-ground mask as the Li2012 application.
  segmented<-segment_trees(filter_poi(cloud,Classification!=2L),
    dalponte2016(chm,tops,th_tree=2,th_seed=.35,th_cr=.45,max_cr=10))
  h<-tapply(segmented$Z,segmented$treeID,max)
  segmented@data$treeID[segmented$treeID %in% as.numeric(names(h)[h<1.5])]<-NA
  writeLAS(segmented,seg)
  terra::writeRaster(chm,file.path(dirname(seg),"chm.tif"),overwrite=TRUE)
  write.csv(st_drop_geometry(tops),file.path(dirname(seg),"automatic_treetops.csv"),row.names=FALSE)
  study_save_run(sf,mf,seg)
  rm(cloud,segmented,chm,tops);gc()
 }
 sources<-unique(c(sources,input,variant_dtm(filter),seg,mf,paste0(mf,".outputs.csv")))
}
rscript<-file.path(R.home("bin"),"Rscript.exe")
for(i in seq_len(nrow(design))) {
 v<-design[i,];folder<-file.path(base,"cases",v$filter,v$case_setting,"tilt/gridoptimum")
 dir.create(folder,recursive=TRUE,showWarnings=FALSE);log<-file.path(folder,"run.log")
 if(file.exists(log)) study_archive_files(log,folder)
 cmd<-sprintf("STUDY_FILTER <- '%s'; STUDY_SETTING <- '%s'; STUDY_PCA <- '%s'; source('files_production/study_20261028/run_dalponte_application_case.R')",v$filter,v$setting,v$pca_id)
 cat(sprintf("[%d/12] Dalponte %s %s -> %s\n",i,v$filter,v$case_setting,log));flush.console()
 status<-system2(rscript,c("-e",shQuote(cmd)),stdout=log,stderr=log)
 if(!identical(status,0L)) stop("Application case failed: ",log)
}
counts<-li$counts;pairs<-li$pairs
for(key in names(counts)) {
 st<-read.csv(counts[[key]]$csv);counts[[key]]$segmenter<-"li2012"
 counts[[key]]$n_segments<-nrow(st);counts[[key]]$n_axes_1m<-sum(is.finite(st$easting)&is.finite(st$northing)&is.finite(st$tilt_zone_1m))
}
tools_<-variant_field_tools()
for(i in seq_len(nrow(design))) {
 v<-design[i,];folder<-file.path(base,"cases",v$filter,v$case_setting,"tilt/gridoptimum")
 file<-file.path(folder,"tree_tilt_results_gridoptimum_harmonised.csv");mf<-file.path(folder,"inputs.csv")
 inp<-read.csv(mf,colClasses="character");op<-read.csv(paste0(mf,".outputs.csv"),colClasses="character")
 if(!study_reuse(inp$path,mf,op$path)) stop("Dalponte case provenance changed: ",file)
 st<-read.csv(file);mt<-tools_$match_field(st)
 if(!nrow(mt)) mt<-data.frame(field_id=integer(),treeID=integer(),tilt_field=numeric(),tilt_zone_1m=numeric(),tilt_zone_2m=numeric(),tilt_zone_5m=numeric(),tilt_zone_total=numeric())
 key<-paste("A",v$filter,"dalponte",v$case_setting,"application",sep="_")
 mt$run<-rep(key,nrow(mt));pairs[[key]]<-mt[,c("run","field_id","treeID","tilt_field","tilt_zone_1m","tilt_zone_2m","tilt_zone_5m","tilt_zone_total")]
 counts[[key]]<-data.frame(run=key,method="A",area="application",preprocessing=paste0(v$filter,"-TIN"),setting=v$case_setting,
  n_stems=sum(is.finite(st$easting)&is.finite(st$northing)),csv=file,seg_las=file.path(base,"segmentation",v$filter,"seg_dalponte_nlas_GNSS.laz"),
  dtm=variant_dtm(v$filter),z_min=NA_real_,z_max=v$z_max,tolerance=v$tolerance,min_stem_points=v$min_stem_points,
  min_inliers=NA_integer_,pca_distance=v$pca_max_distance,segmenter="dalponte2016",n_segments=nrow(st),
  n_axes_1m=sum(is.finite(st$easting)&is.finite(st$northing)&is.finite(st$tilt_zone_1m)))
 sources<-unique(c(sources,inp$path,mf,paste0(mf,".outputs.csv"),op$path))
}
C<-bind_rows(counts);P<-bind_rows(pairs)
finite_pairs<-function(key) P[P$run==key&is.finite(P$tilt_zone_1m)&is.finite(P$tilt_field),]
C$field_n<-vapply(C$run,function(key)nrow(finite_pairs(key)),integer(1))
C$own_rmse<-vapply(C$run,function(key){d<-finite_pairs(key);if(nrow(d)>=2L)sqrt(mean((d$tilt_zone_1m-d$tilt_field)^2)) else NA_real_},numeric(1))
contrast<-lapply(seq_len(nrow(design)),function(i) {
 v<-design[i,];l<-C[C$segmenter=="li2012"&C$preprocessing==paste0(v$filter,"-TIN")&C$setting==v$case_setting,]
 d<-C[C$segmenter=="dalponte2016"&C$preprocessing==l$preprocessing&C$setting==l$setting,]
 stopifnot(nrow(l)==1L,nrow(d)==1L)
 lp<-finite_pairs(l$run);dp<-finite_pairs(d$run);ids<-sort(intersect(lp$field_id,dp$field_id))
 error<-function(p) {e<-p$tilt_zone_1m[p$field_id %in% ids]-p$tilt_field[p$field_id %in% ids];if(length(e)>=2L)sqrt(mean(e^2)) else NA_real_}
 data.frame(preprocessing=l$preprocessing,setting=l$setting,li_axes=l$n_stems,dalponte_axes=d$n_stems,
  li_field_n=l$field_n,dalponte_field_n=d$field_n,common_n=length(ids),field_ids=paste(ids,collapse=";"),
  li_rmse_common=error(lp),dalponte_rmse_common=error(dp))
})
comparison<-file.path(base,"comparison");dir.create(comparison,showWarnings=FALSE)
write.csv(C,file.path(comparison,"application_counts.csv"),row.names=FALSE)
write.csv(P,file.path(comparison,"application_field_pairs.csv"),row.names=FALSE)
write.csv(bind_rows(contrast),file.path(comparison,"paired_segmenter_contrasts.csv"),row.names=FALSE)
after<-study_signature(protected)
if(!identical(before,after)) stop("Main results changed during supplement; inspect before continuing")
write.csv(after,file.path(base,"main_results_after.csv"),row.names=FALSE)
writeLines(c("Supplementary paired application sensitivity, not a replacement of the Li2012 main workflow.",
 "Exactly the existing twelve application settings: six per DTM; no Dalponte-specific retuning or new application configurations.",
 "Automatic application seeds only. Existing production CHM/LMF recipe and non-ground mask; no calibration manual seeds transferred.",
 "Calibration Dalponte retained historical manual seeds and is a different processing context.",
 "Matched errors use identical field IDs within each paired configuration. Own-sample RMSE and candidate counts do not establish inventory accuracy.",
 "Subsampling and ALS remain on hold until joint review. No main A/B selection or microrelief result was replaced."),file.path(base,"METHOD_AND_REVIEW.txt"))
writeLines(capture.output(sessionInfo()),file.path(base,"sessionInfo.txt"))
study_save_run(unique(c(sources,li$sources,field_sources)),file.path(base,"inputs.csv"),
 c(list.files(comparison,full.names=TRUE),file.path(base,c("paired_application_plan.csv","main_results_before.csv","main_results_after.csv","METHOD_AND_REVIEW.txt","sessionInfo.txt"))))
cat("Supplement complete. Stop for joint review before subsampling or ALS.\n")
