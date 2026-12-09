source("files_production/study_20261027/variants.R")
suppressPackageStartupMessages({library(RANN);library(ggplot2)})
idx <- read.csv(variant_out("microrelief","run_index.csv"),stringsAsFactors=FALSE)
get_run <- function(case) {
  p <- idx$path[idx$case==case]; if(length(p)!=1) stop("Mikrorelief-Lauf fehlt: ",case)
  p
}
a <- get_run("CSF"); b <- get_run("MCC")
out <- variant_out("microrelief_comparison"); dir.create(out,recursive=TRUE,showWarnings=FALSE)
result_files <- c("correlations.csv","stats_summary.csv","K1_position_classes.csv","direction_by_position_null.csv",
                  "V1_field_correlations.csv","robustness/R2_scale_profiles.csv",
                  "regression/G1_nested_models.csv","regression/G3_robust_coefficients.csv","robustness/R4_block_bootstrap.csv")
required <- c(file.path(a,result_files),file.path(b,result_files))
if(any(!file.exists(required))) stop("Mikrorelief-Vergleich unvollstaendig: ",paste(required[!file.exists(required)],collapse=", "))
for(name in result_files) {
  pa <- file.path(a,name); pb <- file.path(b,name)
  x <- read.csv(pa); y <- read.csv(pb)
  x$variant <- "CSF-TIN"; y$variant <- "MCC-TIN"
  write.csv(rbind(x,y),file.path(out,paste0(gsub("/","_",name))),row.names=FALSE)
}
x <- read.csv(file.path(a,"res_terrain_selfcontained.csv"))
y <- read.csv(file.path(b,"res_terrain_selfcontained.csv"))
# Unterschiedliche treeID-Nummern duerfen nicht als identische Baeume gelten.
X <- as.matrix(x[c("easting","northing")]); Y <- as.matrix(y[c("easting","northing")])
if(any(!is.finite(X))||any(!is.finite(Y))) stop("Ungueltige Stammposition in Mikrorelief-Tabelle")
xy <- nn2(Y,X,k=1); yx <- nn2(X,Y,k=1)
i <- which(xy$nn.dists[,1] <= .5 & yx$nn.idx[xy$nn.idx[,1],1] == seq_len(nrow(x)))
j <- xy$nn.idx[i,1]
paired <- data.frame(main_treeID=x$treeID[i],control_treeID=y$treeID[j],distance_m=xy$nn.dists[i,1],
                      main_tilt=x$tilt[i],control_tilt=y$tilt[j])
write.csv(paired,file.path(out,"common_stem_pairs.csv"),row.names=FALSE)
vars <- intersect(c("tpi_std","slope","roughness","vrm","adjsd","tri","microrelief",
                    "curvature_profile","curvature_plan","curvature_mean"),names(x))
rows <- list()
for(v in vars) for(mode in c("main","control")) {
  # Gemeinsame Terrainwerte an den Hauptlauf-Positionen: Achsen- und Populationseffekt trennen.
  tilt <- if(mode=="main") paired$main_tilt else paired$control_tilt
  terrain <- x[[v]][i]; ok <- is.finite(terrain)&is.finite(tilt)
  rho <- if(sum(ok)>=3 && length(unique(terrain[ok]))>1 && length(unique(tilt[ok]))>1)
    cor(terrain[ok],tilt[ok],method="spearman") else NA_real_
  rows[[paste(v,mode)]] <- data.frame(variable=v,variant=mode,n=sum(ok),spearman_r=rho)
}
if(length(rows)) write.csv(do.call(rbind,rows),file.path(out,"common_stem_correlations.csv"),row.names=FALSE)
summary <- data.frame(variant=c("CSF-TIN","MCC-TIN"),
  input_stems=c(nrow(read.csv(variant_selected("B","CSF")$csv)),
                nrow(read.csv(variant_selected("B","MCC")$csv))),
  terrain_rows=c(nrow(x),nrow(y)),finite_primary_tilt=c(sum(is.finite(x$tilt)),sum(is.finite(y$tilt))),
  common_stems=length(i),common_finite_tilt_pairs=sum(is.finite(paired$main_tilt)&is.finite(paired$control_tilt)))
write.csv(summary,file.path(out,"variant_counts.csv"),row.names=FALSE)
co <- read.csv(file.path(out,"correlations.csv"))
if(all(c("variable","spearman_r") %in% names(co))) {
  p <- ggplot(co,aes(spearman_r,variable,colour=variant))+geom_vline(xintercept=0,colour="grey70")+
    geom_point(position=position_dodge(.4),size=2.5)+theme_classic(12)+labs(x="Spearman correlation with stem tilt",y=NULL,colour="Preprocessing")
  if(all(c("ci_lo","ci_hi") %in% names(co)))
    p <- p + geom_errorbar(aes(xmin=ci_lo,xmax=ci_hi),orientation="y",width=.15,position=position_dodge(.4))
  ggsave(file.path(out,"F2_microrelief_comparison.png"),p,width=17,height=11,units="cm",dpi=300)
}
writeLines(c("Both selected B runs retain their own normalisation and terrain raster. Terrain scales, primary zone 0-1 m, thresholds, blocks and seed protocol are identical.",
 "Common stems: mutual nearest neighbours within 0.5 m; identities are not inferred from equal treeID numbers.",
 "The diagnostic common-stem correlations use CSF terrain at the CSF positions for both tilt estimates. Main analyses use each workflow own terrain.",
 "Differences and interval overlaps are descriptive and are not a formal equivalence test."),file.path(out,"comparison_method.txt"))
study_log_input(c(required,file.path(a,"run_manifest.csv"),file.path(b,"run_manifest.csv"),
                 file.path(a,"res_terrain_selfcontained.csv"),file.path(b,"res_terrain_selfcontained.csv")),file.path(out,"input_manifest.csv"))
print(summary,row.names=FALSE)
