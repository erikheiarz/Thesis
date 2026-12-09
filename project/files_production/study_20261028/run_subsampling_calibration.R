source("files_production/study_20261028/common.R")
policy <- "../_lauf/HAUPTAUSWERTUNG_LI2012_20261028.json"
if(!file.exists(policy)||!isTRUE(jsonlite::fromJSON(policy)$li2012_downstream_authorized))
 stop("Li2012 downstream workflow has not been authorised")
source("files_production/study_20261028/prepare_li2012_subsampling.R")
comparison <- extension_out("comparison")
rank_file <- file.path(comparison,"selected_a_li2012_calibration.csv")
manifest <- file.path(comparison,"li2012_selection_inputs.csv")
inputs <- read.csv(manifest,colClasses="character")
outputs <- read.csv(paste0(manifest,".outputs.csv"),colClasses="character")
if(!study_reuse(inputs$path,manifest,outputs$path)) stop("Li2012 calibration selection inputs/outputs changed")
a <- read.csv(rank_file)
stopifnot(nrow(a)==1L,a$area=="calibration",a$segmenter=="li2012")
# B retains the documented full-grid selection, including its >=20-axis rule.
b_grid <- study_val("A2_detektion_parametertest_6.2/stem_only/grid_zone_1m/grid_best_by_zone.csv")
b <- read.csv(b_grid); b <- b[b$zone=="zone_1m",]
stopifnot(nrow(b)==1L,b$n_stems>=20)
filters <- c(A=sub("-TIN","",a$preprocessing,fixed=TRUE),B="CSF")
params <- list(
 A=list(segmenter=a$segmenter,z_min=NA_real_,z_max=a$z_max,tolerance=a$tolerance,
        minimum=a$min_stem_points,pca_distance=a$pca_distance,gap=.5,min_axis_length=NA_real_),
 B=list(segmenter="none",z_min=b$z_min_stem,z_max=b$z_max_stem,tolerance=b$ransac_tol,
        minimum=b$min_inliers,pca_distance=NA_real_,gap=.5,min_axis_length=1))
root <- extension_out("subsampling"); dir.create(root,recursive=TRUE,showWarnings=FALSE)
sources <- unique(c(inputs$path,manifest,paste0(manifest,".outputs.csv"),rank_file,b_grid,
 extension_sources(),"files_production/study_20261028/run_subsampling_calibration.R",
 "../project_val/files/phase5_subsampling_clean_en.R"))
definitions("../project_val/files/phase5_subsampling_clean_en.R",globalenv(),
 c("FRACTIONS","N_SEED","METHODS","GRID_FRACTIONS","GRID_SEEDS","OAT_METHOD","PARAM_GRID"))
RNGkind(sample.kind="Rejection")
selected <- do.call(rbind,lapply(c("A","B"),function(method) data.frame(method=method,
 preprocessing=paste0(filters[[method]],"-TIN"),as.data.frame(params[[method]]),
 input=calibration_cloud(filters[[method]]),dtm=variant_dtm(filters[[method]]))))
write.csv(selected,file.path(root,"selected_calibration.csv"),row.names=FALSE)
safe <- function(x) {x<-x[is.finite(x)]; if(length(x)) mean(x) else NA_real_}
quant <- function(x,p) {x<-x[is.finite(x)]; if(length(x)) unname(quantile(x,p)) else NA_real_}
metrics_one <- function(res,ref) {
  matches <- match_tilt(res,ref); n <- nrow(matches)
  delta <- if(n) matches$tilt_sub-matches$tilt_ref else numeric(); delta<-delta[is.finite(delta)]
  precision <- if(nrow(res)) n/nrow(res) else NA_real_; recall<-n/nrow(ref)
  data.frame(n_detected=nrow(res),n_matched=n,n_tilt_valid=length(delta),
   precision=precision,recall=recall,f1=if(nrow(res)+nrow(ref)>0) 2*n/(nrow(res)+nrow(ref)) else NA_real_,
   rmse=if(length(delta)) sqrt(mean(delta^2)) else NA_real_,bias=safe(delta),mae=safe(abs(delta)))
}
all_metrics <- list(); all_oat <- list()
for(method in c("A","B")) {
  p <- params[[method]]; folder <- file.path(root,method); dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  cloud_file <- calibration_cloud(filters[[method]]); las <- read_cloud(cloud_file)
  sources <- unique(c(sources,cloud_file,variant_dtm(filters[[method]])))
  AREA_SECTIONS <- sum(area_sections(las))
  write.csv(data.frame(area_sections_m2=AREA_SECTIONS,n_points=npoints(las)),
    file.path(folder,"area_sections.csv"),row.names=FALSE)
  engine <- if(method=="A") native_a() else native_b()
  cached_fit <- function(cloud,parameters,label,full=FALSE) {
    f <- file.path(folder,paste0(label,".csv")); mf <- paste0(f,".inputs.csv")
    pf <- file.path(folder,paste0(label,".parameters.csv"))
    # Parameter files are compared before writing so an unchanged case can resume.
    record <- data.frame(name=names(parameters),value=vapply(parameters,as.character,character(1)))
    rownames(record) <- NULL
    if(!file.exists(pf)||!identical(read.csv(pf,colClasses="character"),record)) write.csv(record,pf,row.names=FALSE)
    src <- c(sources,pf)
    if(study_reuse(src,mf,f)) return(read.csv(f))
    if(method=="A") {
      # Full-density reference is the actual calibrated segmented cloud.
      fitted <- fit_a(if(full) read_cloud(a$seg_las) else cloud,parameters,engine,segmented=full)
    } else fitted <- fit_b(cloud,parameters,engine)
    if(!nrow(fitted)) fitted <- data.frame(treeID=integer(),easting=numeric(),northing=numeric(),tilt_zone_1m=numeric())
    write.csv(fitted,f,row.names=FALSE); study_save_run(src,mf,f)
    fitted
  }
  reference <- cached_fit(las,p,"reference_full_density",full=TRUE)
  if(!nrow(reference)) stop("Full-density reference has no axes: ",method)
  # Stop before density analysis if the native full-density fit fails to reproduce calibration.
  ft <- variant_field_tools(); fp <- ft$match_field(reference)
  ids <- if(method=="A") as.integer(strsplit(a$selection_field_ids,";",fixed=TRUE)[[1]]) else 1:5
  fp <- fp[fp$field_id %in% ids&is.finite(fp$tilt_zone_1m),]
  err <- sqrt(mean((fp$tilt_zone_1m-fp$tilt_field)^2))
  expected_n <- if(method=="A") a$n_stems else b$n_stems
  expected_error <- if(method=="A") a$selection_rmse else b$rmse
  if(nrow(reference)!=expected_n||nrow(fp)!=length(ids)||!is.finite(err)||abs(err-expected_error)>.002)
    stop("Full-density fit differs from calibration for ",method,"; do not continue automatically")
  write.csv(data.frame(method=method,n_axes=nrow(reference),field_ids=paste(ids,collapse=";"),
    field_rmse=err,expected_rmse=expected_error),file.path(folder,"reference_validation.csv"),row.names=FALSE)
  run_manifest <- list(); per_run <- list()
  for(thinning in METHODS) for(fraction in FRACTIONS) for(rep in seq_len(N_SEED)) {
    label <- sprintf("%s_f%03.0f_b%02d",thinning,100*fraction,rep)
    cloud <- subsample_cloud(las,fraction,42L+1000L*rep+round(100*fraction),thinning)
    cloud_path <- file.path(folder,paste0("nlas_",label,".laz"))
    writeLAS(cloud,cloud_path)
    result <- if(fraction==1) reference else cached_fit(cloud,p,label)
    per_run[[label]] <- cbind(data.frame(method=method,thinning=thinning,fraction=fraction,seed_rep=rep),metrics_one(result,reference))
    run_manifest[[label]] <- data.frame(method=method,thinning=thinning,fraction=fraction,seed_rep=rep,
      n_points=npoints(cloud),area_m2=AREA_SECTIONS,density=npoints(cloud)/AREA_SECTIONS,file=cloud_path)
    cat(sprintf("%s %s: %d axes\n",method,label,nrow(result)));flush.console()
  }
  m <- bind_rows(per_run); man <- bind_rows(run_manifest)
  write.csv(m,file.path(folder,"metrics_per_run.csv"),row.names=FALSE)
  write.csv(man,file.path(folder,"manifest.csv"),row.names=FALSE)
  # Same OAT density levels, repetitions and value ranges. Native A has no
  # minimum-axis-length switch; report only parameters actually used by it.
  keys <- if(method=="A") c(min_inliers="minimum",ransac_tol="tolerance",max_inlier_z_gap="gap") else
    c(min_inliers="minimum",ransac_tol="tolerance",max_inlier_z_gap="gap",min_axis_len="min_axis_length")
  oat <- list()
  for(name in names(keys)) for(value in sort(unique(c(PARAM_GRID[[name]],p[[keys[[name]]]]))))
    for(fraction in GRID_FRACTIONS) for(rep in seq_len(GRID_SEEDS)) {
      label <- sprintf("%s_f%03.0f_b%02d",OAT_METHOD,100*fraction,rep)
      cloud <- read_cloud(file.path(folder,paste0("nlas_",label,".laz")))
      varied <- p; varied[[keys[[name]]]] <- value
      result <- cached_fit(cloud,varied,paste0("oat_",name,"_",format(value,trim=TRUE),"_",label))
      oat[[length(oat)+1L]] <- cbind(data.frame(method=method,param=name,value=value,
        fraction=fraction,seed_rep=rep),metrics_one(result,reference))
    }
  write.csv(bind_rows(oat),file.path(folder,"oat_runs.csv"),row.names=FALSE)
  all_metrics[[method]] <- m; all_oat[[method]] <- bind_rows(oat)
}
metrics <- bind_rows(all_metrics); oat <- bind_rows(all_oat)
write.csv(metrics,file.path(root,"metrics_per_run.csv"),row.names=FALSE)
summary <- metrics |> group_by(method,thinning,fraction) |> summarise(
 n_detected=safe(n_detected),n_matched=safe(n_matched),n_tilt_valid=safe(n_tilt_valid),
 precision=safe(precision),recall=safe(recall),f1=safe(f1),rmse=safe(rmse),
 rmse_low=quant(rmse,.025),rmse_high=quant(rmse,.975),bias=safe(bias),mae=safe(mae),.groups="drop")
write.csv(summary,file.path(root,"summary_per_level.csv"),row.names=FALSE)
write.csv(oat,file.path(root,"oat_runs.csv"),row.names=FALSE)
# Explicit report adapter: values come from the new experiment, never old outputs.
view <- file.path(root,"als_report_view"); dir.create(view,recursive=TRUE,showWarnings=FALSE)
vd <- file.path(view,"subsampling_variantA"); dir.create(vd,showWarnings=FALSE)
vb <- summary[summary$method=="B",]; vb$method <- vb$thinning
write.csv(vb,file.path(vd,"summary_per_level.csv"),row.names=FALSE)
vm <- read.csv(file.path(root,"B/manifest.csv"));vm$method<-vm$thinning;vm$n_pts<-vm$n_points
write.csv(vm,file.path(vd,"manifest.csv"),row.names=FALSE)
file.copy(file.path(root,"B/area_sections.csv"),file.path(vd,"area_sections.csv"),overwrite=TRUE)
vp <- file.path(view,"publication");dir.create(vp,showWarnings=FALSE)
ba<-read.csv(file.path(root,"B/area_sections.csv"))
write.csv(data.frame(density_points_m2=ba$n_points/ba$area_sections_m2),file.path(vp,"input_cloud.csv"),row.names=FALSE)
va <- summary[summary$method=="A",]; names(va)[names(va)=="recall"]<-"recall_seg"
vb <- summary[summary$method=="B",]; names(vb)[names(vb)=="recall"]<-"recall_stem"
vc <- merge(va[,c("thinning","fraction","recall_seg")],vb[,c("thinning","fraction","recall_stem")],by=c("thinning","fraction"))
dir.create(file.path(view,"subsampling_segmented"),showWarnings=FALSE)
write.csv(vc,file.path(view,"subsampling_segmented/comparison_stemonly_vs_segmented.csv"),row.names=FALSE)
out_files <- c(list.files(root,pattern="[.]csv$",recursive=TRUE,full.names=TRUE))
out_files <- out_files[!grepl("inputs[.]csv|parameters[.]csv",out_files)]
study_save_run(sources,file.path(root,"inputs.csv"),out_files)
cat("Density experiment complete. RMSE refers to own full-density axes, not field accuracy.\n")
