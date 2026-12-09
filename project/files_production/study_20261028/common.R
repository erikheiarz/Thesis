# Shared adapters: native reconstruction functions, unchanged thinning/matching.
suppressPackageStartupMessages({library(lidR);library(dplyr);library(sf);library(clue);library(RANSAC)})
source("files_production/study_20261027/variants.R")
source("files_production/study_20261027/select_variant.R")
extension_out <- function(...) file.path(study_base(),"outputs_production","S20261028_Kalibrierung",...)
assignment <- function(x) is.call(x)&&identical(x[[1]],as.name("<-"))&&is.symbol(x[[2]])
definitions <- function(file,env,constants=character(),functions=TRUE) {
  for(x in parse(file,keep.source=FALSE)) if(assignment(x)&&
      (as.character(x[[2]]) %in% constants || (functions&&is.call(x[[3]])&&identical(x[[3]][[1]],as.name("function"))))) eval(x,env)
}
calibration_cloud <- function(filter) {
  if(filter=="CSF") return(study_val("A1_vorverarbeitung/data/nlas/nlas.laz"))
  study_val("A2S_dtm_sensitivitaet/MCC_STD/data/nlas/nlas.laz")
}
read_cloud <- function(path) {
  las <- readLAS(path)
  if(is.empty(las)) stop("Empty cloud: ",path)
  if(is.na(st_crs(las))) st_crs(las) <- st_crs(32608L)
  if(!isTRUE(st_crs(las)==st_crs(32608L))) stop("Conflicting calibration CRS")
  las
}
segment_calibration <- function(las,segmenter) {
  set.seed(42L)
  recipe <- new.env(parent=globalenv())
  definitions("../project_val/files/phase1_2_preprocessing.R",recipe,
              c("f_ws","manual_tops_df"),functions=FALSE)
  if(segmenter=="li2012") {
    # Same Li2012 call and low-crown rejection as A1.
    seg <- segment_trees(filter_poi(las,Classification!=2L),
      li2012(dt1=.8,dt2=1.5,Zu=10,R=0,hmin=2,speed_up=2))
  } else {
    stopifnot(segmenter=="dalponte2016")
    chm <- rasterize_canopy(las,.20,p2r(subcircle=.2),pkg="terra")
    chm <- terra::focal(chm,w=matrix(1,3,3),fun=median,na.rm=TRUE)
    tt <- locate_trees(chm,lmf(recipe$f_ws))
    # Preserve the existing user-supplied manual seed points; no new seeds.
    manual <- recipe$manual_tops_df
    if(all(!is.na(manual$X))) {
      ms <- st_as_sf(manual,coords=c("X","Y","Z"),crs=st_crs(tt)); ms$Z <- manual$Z
      for(name in setdiff(names(tt),names(ms))) ms[[name]] <- NA
      tt <- rbind(tt,ms[,names(tt)])
    }
    seg <- segment_trees(las,dalponte2016(chm,tt,th_tree=2,th_seed=.35,th_cr=.45,max_cr=10))
  }
  h <- tapply(seg$Z,seg$treeID,max)
  seg@data$treeID[seg$treeID %in% as.numeric(names(h)[h<1.5])] <- NA
  seg
}
native_a <- function() {
  e <- new.env(parent=globalenv())
  definitions("files_production/config_production.R",e,
    c("PARAMS","HEIGHT_ZONES","LOW_QUALITY_THRESHOLD","FAIL_THRESHOLD","PCA_MIN_PTS"),FALSE)
  definitions("files_production/phase3_tilt.R",e)
  e$USE_PARALLEL <- FALSE; e$MASTER_SEED <- 42L
  e$ransac_reg <- RANSAC::ransac_reg
  e
}
fit_a <- function(las,parameters,engine=native_a(),segmented=FALSE) {
  e <- engine
  if(!segmented) las <- segment_calibration(las,parameters$segmenter)
  ids <- las$treeID[is.finite(las$treeID)&las$treeID>0]
  if(!length(ids)) return(data.frame())
  e$PCA_MAX_PERP_DIST <- parameters$pca_distance
  if(is.finite(parameters$pca_distance)) las <- e$filter_tree_outliers_pca(las)
  zmax <- parameters$z_max
  las <- filter_poi(las,Z<=zmax)
  if(!any(is.finite(las$treeID)&las$treeID>0)) return(data.frame())
  e$PARAMS$ransac_tol <- parameters$tolerance
  e$PARAMS$min_pts <- as.integer(parameters$minimum)
  old <- options(seg.harmonised=TRUE,seg.max_z_gap=parameters$gap)
  on.exit(options(old),add=TRUE)
  set.seed(42L)
  result <- e$add_coordinates(e$fit_all_trees(las),st_crs(las))
  result[is.finite(result$easting)&is.finite(result$northing),,drop=FALSE]
}
native_b <- function() {
  e <- new.env(parent=globalenv())
  src <- "../project_val/files/phase2d_stem_only_ransac.R"
  definitions(src,e,c("RANSAC_N_ITER","MAX_STEMS","MAX_TILT_DEG","MIN_AXIS_LEN",
    "MAX_INLIER_Z_GAP","REMOVAL_RADIUS_FACTOR","REMOVAL_RADIUS_MIN","MIN_STEM_DIST_XY",
    "MAX_CONSEC_SKIPS","HEIGHT_ZONES","FAIL_THRESHOLD","LOW_QUALITY_THRESHOLD"))
  text <- readLines(src,warn=FALSE,encoding="UTF-8")
  start <- grep("^pts_remaining <- as.matrix",text); end <- grep("^# Lon/Lat ergaenzen",text)
  stopifnot(length(start)==1L,length(end)==1L,start<end)
  e$native_loop <- parse(text=text[start:(end-1L)])
  e
}
fit_b <- function(las,parameters,engine=native_b()) {
  e <- engine; lo <- parameters$z_min; hi <- parameters$z_max
  e$RANSAC_TOL <- parameters$tolerance; e$MIN_INLIERS <- as.integer(parameters$minimum)
  e$MAX_INLIER_Z_GAP <- parameters$gap; e$MIN_AXIS_LEN <- parameters$min_axis_length
  e$las_stems <- filter_poi(las,Classification!=2L&Z>=lo&Z<=hi)
  if(npoints(e$las_stems)<e$MIN_INLIERS) return(data.frame())
  set.seed(42L); eval(e$native_loop,e)
  as.data.frame(e$res)
}
extension_sources <- function() c(
  "files_production/study_20261028/common.R",
  "files_production/study_20261027/variants.R","files_production/study_20261027/select_variant.R",
  "files_production/study_20261027/plan.R","files_production/study_20261027/summarise.R",
  "files_production/phase3_tilt.R","files_production/config_production.R",
  "../project_val/files/phase2d_stem_only_ransac.R","../project_val/files/phase1_2_preprocessing.R")
