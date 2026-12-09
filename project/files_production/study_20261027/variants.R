# Four predefined A configurations; no automatic expansion of the experiment.
if(!exists("study_base",mode="function")) source("files_production/study_20261027/plan.R")
variant_out <- function(...) file.path(study_base(), "outputs_production", "S20261027_Varianten", ...)
reference_out <- function(...) file.path(study_base(), "outputs_production", "S20261027", ...)
variant_plan <- function() {
  x <- read.csv("../_lauf/A_VARIANTEN_20261027.csv", stringsAsFactors=FALSE)
  stopifnot(identical(x$setting,c("R0","R1","R2","R3")), !anyDuplicated(x$setting),
            all(x$pca_max_distance==1), all(x$max_z_gap==.5),
            all(x$tolerance>0), all(x$z_max>0), all(x$min_stem_points>=3))
  x
}
pca_plan <- function() {
  p <- read.csv("../_lauf/A_PCA_STUFEN_20261027.csv",stringsAsFactors=FALSE)
  stopifnot(identical(p$pca_id,c("P1","P035","Poff")),identical(p$max_distance,c(1,.35,Inf)))
  p
}
variant_cases <- function() {
  p <- pca_plan(); names(p)[names(p)=="role"] <- "pca_role"
  x <- merge(variant_plan(),p,by=NULL); x$pca_max_distance <- x$max_distance
  x$max_distance <- NULL; x$case_setting <- paste(x$setting,x$pca_id,sep="_"); x
}
variant_a_dir <- function(filter,setting,area,pca_id="P1") {
  stopifnot(filter %in% c("CSF","MCC"), setting %in% variant_plan()$setting,
            area %in% c("calibration","application"),pca_id %in% pca_plan()$pca_id)
  variant_out("A",filter,paste(setting,pca_id,sep="_"),area,"tilt","gridoptimum")
}
variant_a_csv <- function(filter,setting,area,pca_id="P1")
  file.path(variant_a_dir(filter,setting,area,pca_id),"tree_tilt_results_gridoptimum_harmonised.csv")
variant_seg <- function(filter,area) {
  if(area=="application") return(if(filter=="MCC")
    reference_out("MCC_TIN","seg_las","seg_li2012_nlas_GNSS.laz") else
    file.path(study_base(),"outputs_production/B01_gelaende/seg_las/seg_li2012_nlas_GNSS.laz"))
  if(filter=="CSF") return(study_val("A1_vorverarbeitung/data/seg_las/segmentierte_punktwolke_li2012_nlas_GNSS.laz"))
  a <- study_val("A2S_dtm_sensitivitaet/MCC_STD/data/seg_las/segmentierte_punktwolke_li2012_nlas_GNSS.laz")
  if(file.exists(a)) a else study_val("A2S_dtm_sensitivitaet/MCC_STD/methode_a/segmentierte_punktwolke_li2012_nlas_GNSS.laz")
}
variant_dtm <- function(filter) if(filter=="MCC") reference_out("MCC_TIN","dtm","dtm_kette.tif") else
  file.path(study_base(),"outputs_production/B01_gelaende/dtm/dtm_kette.tif")
variant_field_tools <- function() {
  suppressPackageStartupMessages({library(readxl);library(clue)})
  f <- read_excel("data/GNSS/DT_s2/2023-07-26_DT_S2.xlsx",sheet=1,skip=13,col_names=FALSE,.name_repair="minimal")
  field <- data.frame(field_id=suppressWarnings(as.integer(f[[1]])),
                      tilt_field=atan(suppressWarnings(as.numeric(f[[2]]))/suppressWarnings(as.numeric(f[[3]])))*180/pi)
  field <- field[is.finite(field$field_id)&is.finite(field$tilt_field),]
  g <- read.csv("data/GNSS/DT_s2/s2_DT.csv")
  gn <- data.frame(field_id=seq_len(nrow(g)),x=as.numeric(g$Name),y=as.numeric(g$Easting))
  stopifnot(!anyDuplicated(field$field_id),all(is.finite(gn$x)),all(is.finite(gn$y)))
  e <- new.env(parent=globalenv()); e$field <- field; e$gn <- gn
  for(ex in parse("files_production/study_20261027/summarise.R"))
    if(is.call(ex)&&identical(ex[[1]],as.name("<-"))&&is.symbol(ex[[2]])&&
       as.character(ex[[2]]) %in% c("match_field","metric")) eval(ex,e)
  stopifnot(is.function(e$match_field),is.function(e$metric))
  e
}
collect_variant_a <- function(area,design=NULL) {
  if(is.null(design)) {
    design <- merge(variant_cases(),data.frame(filter=c("CSF","MCC")),by=NULL)
  }
  tools_ <- variant_field_tools(); pairs <- list(); counts <- list(); sources <- character()
  for(i in seq_len(nrow(design))) {
    v <- design[i,]; f <- variant_a_csv(v$filter,v$setting,area,v$pca_id)
    manifest <- file.path(dirname(f),"inputs.csv"); output_manifest <- paste0(manifest,".outputs.csv")
    if(!all(file.exists(c(f,manifest,output_manifest)))) stop("Variante unvollstaendig: ",f)
    inp <- read.csv(manifest,colClasses="character"); out <- read.csv(output_manifest,colClasses="character")
    if(!study_reuse(inp$path,manifest,out$path)) stop("Variantenquelle oder Ergebnis geaendert: ",f)
    st <- read.csv(f); mt <- tools_$match_field(st)
    key <- paste("A",v$filter,v$setting,v$pca_id,area,sep="_")
    base <- data.frame(run=key,method="A",area=area,preprocessing=paste0(v$filter,"-TIN"),
      setting=paste(v$setting,v$pca_id,sep="_"),
      n_stems=sum(is.finite(st$easting)&is.finite(st$northing)),csv=f,seg_las=variant_seg(v$filter,area),
      dtm=variant_dtm(v$filter),z_min=NA_real_,z_max=v$z_max,tolerance=v$tolerance,
      min_stem_points=v$min_stem_points,min_inliers=NA_integer_,pca_distance=v$pca_max_distance)
    if(!nrow(mt)) mt <- data.frame(field_id=integer(),treeID=integer(),tilt_field=numeric(),
      tilt_zone_1m=numeric(),tilt_zone_2m=numeric(),tilt_zone_5m=numeric(),tilt_zone_total=numeric())
    mt$run <- rep(key,nrow(mt)); pairs[[key]] <- mt[,c("run","field_id","treeID","tilt_field",
      "tilt_zone_1m","tilt_zone_2m","tilt_zone_5m","tilt_zone_total")]
    counts[[key]] <- base
    sources <- c(sources,f,manifest,output_manifest,inp$path)
  }
  list(pairs=pairs,counts=counts,sources=unique(sources))
}
