source("files_production/study_20261027/variants.R")
source("files_production/study_20261027/select_variant.R")
suppressPackageStartupMessages(library(ggplot2))
study_check_existing()
plan_sources <- read.csv(variant_out("comparison","application_plan_sources.csv"),colClasses="character")
if(any(!file.exists(plan_sources$path)) || any(unname(tools::md5sum(plan_sources$path))!=plan_sources$md5))
  stop("Anwendungsplan oder Kalibriergrundlage geaendert: V_PLAN erneut rechnen")
tools_ <- variant_field_tools(); OUT <- variant_out("comparison")
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
defs <- variant_cases(); pairs <- list(); counts <- list(); sources <- c("files_production/study_20261027/plan.R","files_production/study_20261027/summarise.R")
for(area in c("calibration","application")) {
  design <- if(area=="application") read.csv(variant_out("comparison","application_plan.csv"),stringsAsFactors=FALSE) else NULL
  a <- collect_variant_a(area,design)
  pairs <- c(pairs,a$pairs); counts <- c(counts,a$counts); sources <- c(sources,a$sources)
}
reference_sources <- read.csv(reference_out("comparison","source_manifest.csv"),colClasses="character")
# Source paths are relative to the production project in the recorded reference.
if(any(!file.exists(reference_sources$path))||any(unname(tools::md5sum(reference_sources$path))!=reference_sources$md5))
  stop("Quellen der abgeschlossenen B-Vergleichsauswertung geaendert: S2 zuerst pruefen")
sources <- c(sources,reference_sources$path,reference_out("comparison","source_manifest.csv"))
bp <- read.csv(reference_out("comparison","field_pairs.csv"))
bc <- read.csv(reference_out("comparison","stem_counts.csv"))
cases <- study_cases()
for(i in seq_len(nrow(cases))) for(area in c("calibration","application")) {
  v <- cases[i,]; key <- paste(v$case,area,sep="_")
  m <- bc[bc$run==key,,drop=FALSE]; p <- bp[bp$run==key,,drop=FALSE]
  stopifnot(nrow(m)==1L)
  filter <- sub("-TIN","",v$preprocessing,fixed=TRUE)
  m$csv <- if(area=="application") file.path(study_b_dir(v$case),"tree_tilt_results_stemonly_projectarea.csv") else NA_character_
  m$seg_las <- NA_character_; m$dtm <- variant_dtm(filter); m$z_min <- v$z_min
  m$pca_distance <- NA_real_; m$z_max <- v$z_max; m$tolerance <- v$tolerance; m$min_stem_points <- NA_integer_; m$min_inliers <- v$min_inliers
  pairs[[key]] <- p[,c("run","field_id","treeID","tilt_field","tilt_zone_1m","tilt_zone_2m","tilt_zone_5m","tilt_zone_total")]
  counts[[key]] <- m[,names(counts[[1]])]
  if(area=="application") sources <- c(sources,m$csv)
}
P <- do.call(rbind,pairs); C <- do.call(rbind,counts)
write.csv(P,file.path(OUT,"field_pairs.csv"),row.names=FALSE)
write.csv(C,file.path(OUT,"stem_counts.csv"),row.names=FALSE)
rankings <- list(); best <- list()
for(method in c("A","B")) for(filter in c("CSF-TIN","MCC-TIN")) {
  r <- select_variant(C,P,method,filter); rankings[[paste(method,filter)]] <- r
  best[[paste(method,filter)]] <- r[r$selected,,drop=FALSE]
}
BEST <- do.call(rbind,best)
global <- do.call(rbind,lapply(c("A","B"),function(m) {
  r <- select_variant(BEST,P,m); r[r$selected,,drop=FALSE]
}))
write.csv(do.call(rbind,rankings),file.path(OUT,"selection_ranking.csv"),row.names=FALSE)
write.csv(BEST,file.path(OUT,"best_by_dtm.csv"),row.names=FALSE)
write.csv(global,file.path(OUT,"selected_workflows.csv"),row.names=FALSE)
metric <- function(key,zone,sample,ids=NULL) {
  p <- pairs[[key]]; if(!is.null(ids)) p <- p[p$field_id %in% ids,,drop=FALSE]
  tools_$metric(p,C[C$run==key,,drop=FALSE],zone,sample)
}
finite_ids <- function(key,zone) {
  p <- pairs[[key]]; p$field_id[is.finite(p[[zone]])&is.finite(p$tilt_field)]
}
metrics <- list(); contrasts <- list()
for(key in names(pairs)) for(zone in c("tilt_zone_1m","tilt_zone_2m","tilt_zone_5m","tilt_zone_total")) {
  b <- C[C$run==key,,drop=FALSE]
  if(b$method=="B"&&b$area=="calibration"&&zone!="tilt_zone_1m") next
  metrics[[paste(key,zone)]] <- metric(key,zone,"own")
  other <- C[C$method==b$method&C$area==b$area&C$setting==b$setting&C$preprocessing!=b$preprocessing,,drop=FALSE]
  if(nrow(other)==1L) metrics[[paste(key,zone,"pre")]] <- metric(key,zone,"common_preprocessing",
    intersect(finite_ids(key,zone),finite_ids(other$run,zone)))
  other <- C[C$method==b$method&C$area!=b$area&C$setting==b$setting&C$preprocessing==b$preprocessing,,drop=FALSE]
  if(nrow(other)==1L&&(b$method=="A"||zone=="tilt_zone_1m"))
    metrics[[paste(key,zone,"context")]] <- metric(key,zone,"common_context",
      intersect(finite_ids(key,zone),finite_ids(other$run,zone)))
  if(b$method=="A") {
    ref <- C[C$method=="A"&C$area==b$area&C$preprocessing==b$preprocessing&C$setting=="R0_P1",,drop=FALSE]
    ids <- intersect(finite_ids(key,zone),finite_ids(ref$run,zone))
    current <- metric(key,zone,"common_reference",ids); baseline <- metric(ref$run,zone,"common_reference",ids)
    metrics[[paste(key,zone,"ref")]] <- current
    if(zone=="tilt_zone_1m") contrasts[[key]] <- data.frame(run=key,reference_run=ref$run,
      delta_axes=b$n_stems-ref$n_stems,n_common=current$n,field_ids=current$field_ids,
      rmse=current$rmse,reference_rmse=baseline$rmse,delta_rmse=current$rmse-baseline$rmse)
  }
}
evidence <- list()
for(filter in c("CSF-TIN","MCC-TIN","selected")) {
  selected <- if(filter=="selected") global else BEST[BEST$preprocessing==filter,,drop=FALSE]
  keys <- selected$run[match(c("A","B"),selected$method)]
  ids <- intersect(finite_ids(keys[1],"tilt_zone_1m"),finite_ids(keys[2],"tilt_zone_1m"))
  a <- metric(keys[1],"tilt_zone_1m","common_workflows",ids)
  b <- metric(keys[2],"tilt_zone_1m","common_workflows",ids)
  evidence[[filter]] <- data.frame(comparison=filter,a_run=keys[1],b_run=keys[2],
    a_field_n=length(finite_ids(keys[1],"tilt_zone_1m")),b_field_n=length(finite_ids(keys[2],"tilt_zone_1m")),
    common_n=length(ids),common_field_ids=paste(sort(ids),collapse=";"),a_rmse=a$rmse,b_rmse=b$rmse,
    b_supported=length(ids)>=2L&&b$n>=a$n&&length(finite_ids(keys[2],"tilt_zone_1m"))>=length(finite_ids(keys[1],"tilt_zone_1m"))&&b$rmse<=a$rmse)
  if(filter=="selected") for(area in c("calibration","application")) for(zone in c("tilt_zone_1m","tilt_zone_2m","tilt_zone_5m","tilt_zone_total")) {
    if(area=="calibration"&&zone!="tilt_zone_1m") next
    k <- sub("_application$",paste0("_",area),keys)
    shared <- intersect(finite_ids(k[1],zone),finite_ids(k[2],zone))
    for(j in k) metrics[[paste(j,zone,"workflow")]] <- metric(j,zone,"common_workflows",shared)
  }
}
controlled <- list()
for(area in c("calibration","application")) for(filter in c("CSF-TIN","MCC-TIN")) {
  group <- C[C$method=="A"&C$area==area&C$preprocessing==filter,,drop=FALSE]
  comparisons <- list()
  for(pca in c("P1","P035","Poff")) {
    comparisons[[paste0("minimum_",pca)]] <- c(paste0("R0_",pca),paste0("R1_",pca))
    comparisons[[paste0("tolerance_",pca)]] <- c(paste0("R1_",pca),paste0("R2_",pca))
  }
  for(setting in c("R0","R1","R2","R3")) for(pca in c("P035","Poff"))
    comparisons[[paste0("PCA_",setting,"_",pca)]] <- c(paste0(setting,"_P1"),paste0(setting,"_",pca))
  comparisons$historical_combined <- c("R0_P1","R3_P1")
  for(name in names(comparisons)) {
    a <- group[group$setting==comparisons[[name]][1],,drop=FALSE]
    b <- group[group$setting==comparisons[[name]][2],,drop=FALSE]
    if(nrow(a)!=1L||nrow(b)!=1L) next
    ids <- intersect(finite_ids(a$run,"tilt_zone_1m"),finite_ids(b$run,"tilt_zone_1m"))
    err <- function(key) { p <- pairs[[key]]; p <- p[p$field_id %in% ids,,drop=FALSE]; p$tilt_zone_1m-p$tilt_field }
    rmse <- function(e) if(length(e)>=2L) sqrt(mean(e^2)) else NA_real_
    controlled[[paste(area,filter,name)]] <- data.frame(area=area,preprocessing=filter,contrast=name,
      reference=a$setting,variant=b$setting,n_common=length(ids),field_ids=paste(sort(ids),collapse=";"),
      reference_rmse=rmse(err(a$run)),variant_rmse=rmse(err(b$run)),delta_axes=b$n_stems-a$n_stems)
  }
}
write.csv(do.call(rbind,controlled),file.path(OUT,"controlled_contrasts.csv"),row.names=FALSE)
T <- do.call(rbind,metrics)
write.csv(T,file.path(OUT,"field_metrics.csv"),row.names=FALSE)
write.csv(do.call(rbind,contrasts),file.path(OUT,"reference_contrasts.csv"),row.names=FALSE)
write.csv(do.call(rbind,evidence),file.path(OUT,"method_choice.csv"),row.names=FALSE)
write.csv(cases,file.path(OUT,"case_definitions.csv"),row.names=FALSE)
write.csv(defs,file.path(OUT,"a_configurations.csv"),row.names=FALSE)
v <- T[T$method=="A"&T$zone=="tilt_zone_1m"&T$sample=="own",]
v$area <- factor(v$area,levels=c("calibration","application"))
v$configuration <- sub("_P.*$","",v$setting)
v$pca <- factor(sub("^R[0-3]_","",v$setting),levels=c("P1","P035","Poff"),labels=c("1 m","0.35 m","off"))
source("../project_val/files/pub_theme.R")
p <- ggplot(v,aes(configuration,rmse,colour=pca))+
  geom_point(position=position_dodge(.45),size=2,na.rm=TRUE)+
  geom_errorbar(aes(ymin=ci_low,ymax=ci_high),position=position_dodge(.45),width=.12,na.rm=TRUE)+
  geom_text(aes(label=paste0("n=",n)),position=position_dodge(.45),vjust=-.8,size=2.5,show.legend=FALSE)+
  facet_grid(area~preprocessing)+scale_colour_manual(values=c("1 m"="#4D4D4D","0.35 m"="#2166AC","off"="#B10026"))+
  theme_pub(10)+labs(x="Predefined A configuration",y="Field RMSE, 0-1 m (degrees)",colour="PCA distance")
ggsave(file.path(OUT,"F1_a_variants.png"),p,width=19,height=15,units="cm",dpi=300)
writeLines(c("R0: 0.15 m / 5 m / 50 points. R1: 0.15 / 5 / 30. R2: 0.10 / 5 / 30. R3: 0.05 / 6 / 50. P1: PCA 1 m; P035: 0.35 m; Poff: no PCA filter.",
 "The maximum vertical gap remains 0.5 m. Own finite field samples are shown; common-ID contrasts are tabulated separately.",
 "R1 versus R0 isolates the point threshold; R2 versus R1 isolates tolerance. R3 changes tolerance and upper bound together.",
 "The same field trees are reused for selection and evaluation; this is not independent validation."),file.path(OUT,"F1_a_variants.txt"))
study_log_input(unique(c(sources,reference_out("comparison","field_pairs.csv"),reference_out("comparison","stem_counts.csv"),
 "../_lauf/A_VARIANTEN_20261027.csv","../_lauf/A_PCA_STUFEN_20261027.csv",variant_out("comparison","application_plan.csv"),"files_production/study_20261027/analyse_a_variants.R",
 "files_production/study_20261027/select_variant.R","files_production/study_20261027/variants.R",
 "data/GNSS/DT_s2/2023-07-26_DT_S2.xlsx","data/GNSS/DT_s2/s2_DT.csv")),file.path(OUT,"source_manifest.csv"))
cat("Auswahl und gemeinsame Feldbaumvergleiche gespeichert:",OUT,"\n")
print(global[,c("method","preprocessing","setting","field_n","selection_rmse","n_stems")],row.names=FALSE)

selection_sources <- read.csv(file.path(OUT,"source_manifest.csv"),colClasses="character")$path
selection_outputs <- list.files(OUT,full.names=TRUE)
selection_outputs <- selection_outputs[file.info(selection_outputs)$isdir %in% FALSE & !grepl("selection_provenance",basename(selection_outputs),fixed=TRUE)]
study_save_run(selection_sources,file.path(OUT,"selection_provenance.csv"),selection_outputs)
