# =============================================================================
# PHASE 2b — PARAMETERWAHL EINZELBAUMSEGMENTIERUNG
#
# Vergleicht 4 Algorithmen (Dalponte2016, Li2012, Silva2016, Watershed)
# ueber systematisches Parametergitter. Bewertung via interner Metriken
# und GNSS-Referenzvalidierung mit Hungarian-Matching (Kuhn 1955).
#
# VORAUSSETZUNG (in Session):

#   nlas, chm_final, ttops  — aus Phase 1_2
#
# LITERATUR:
#   Dalponte & Coomes (2016) MEE 7(10). | Li et al. (2012) PE&RS 78(1).
#   Silva et al. (2016) MEE 7(5). | Roussel et al. (2020) RSE 251. [lidR]
#   Kuhn (1955) NRLQ 2. [Hungarian]
# =============================================================================

source("files/config.R")

suppressPackageStartupMessages({
  library(lidR); library(dplyr); library(tidyr); library(ggplot2); library(clue)
})

OUT_DIR <- PATH$out_phase2b
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
MAX_MATCH_DIST <- MAX_MATCH_DIST_M; MIN_HEIGHT <- 1.5
STAMMFUSS_Z <- c(0.2, 1.0)
set.seed(MASTER_SEED)
cat("=== Phase 2b: Segmentierungsvergleich ===\n")

# --- Datencheck ---
for (obj in c("nlas","chm_final","ttops"))
  if (!exists(obj)) stop(sprintf("'%s' fehlt — Phase 1_2 zuerst.", obj))

nlas_trees <- nlas
if ("Classification" %in% names(nlas_trees@data))
  nlas_trees <- filter_poi(nlas_trees, Classification != 2L)
# nlas_trees <- filter_poi(nlas_trees, Z >= MIN_HEIGHT)
# cat(sprintf("  %d Punkte >= %.1f m\n", npoints(nlas_trees), MIN_HEIGHT))
cat(sprintf("  %d Punkte ohne Boden, gueltig sind Baeume ab %.1f m\n", npoints(nlas_trees), MIN_HEIGHT))

# --- GNSS-Referenz (Spaltenverschiebung: Name=E, Easting=N) ---
ref_trees <- NULL
if (file.exists(PATH$gnss_csv)) {
  gnss_raw <- read.csv(PATH$gnss_csv, stringsAsFactors = FALSE)
  ref_trees <- data.frame(ref_id = seq_len(nrow(gnss_raw)),
    ref_x = as.numeric(gnss_raw$Name), ref_y = as.numeric(gnss_raw$Easting)) |>
    dplyr::filter(!is.na(ref_x), !is.na(ref_y))
  cat(sprintf("  %d GNSS-Referenzpunkte\n\n", nrow(ref_trees)))
}

# =========================== PARAMETERGITTER ===========================
grid_dal <- tidyr::expand_grid(algo="Dalponte2016", th_tree=1.0,
  th_seed=c(0.30,0.35,0.40), th_cr=c(0.40,0.45,0.50), max_cr=c(8,10,12))
grid_li <- tidyr::expand_grid(algo="Li2012", dt1=c(0.6,0.8,1.0),
  dt2=c(1.2,1.5,1.8), Zu=c(8,10,12), R=0, hmin=2, speed_up=2)
grid_sil <- tidyr::expand_grid(algo="Silva2016",
  max_cr_factor=c(0.35,0.45,0.55), exclusion=c(0.25,0.35,0.45))
grid_ws <- tidyr::expand_grid(algo="Watershed",
  th_tree=c(1.0,1.5,2.0), tol=c(0.5,1.0,1.5))

param_grid <- dplyr::bind_rows(grid_dal, grid_li, grid_sil, grid_ws) |>
  dplyr::mutate(param_id = sprintf("%s_%03d", substr(algo,1,3), dplyr::row_number()))
cat("Parameterkombinationen:\n"); print(table(param_grid$algo))

# =========================== FUNKTIONEN ===========================
run_seg <- function(p) {
  a <- as.character(p$algo[1])
  seg <- switch(a,
    "Dalponte2016" = segment_trees(nlas_trees, dalponte2016(chm=chm_final, treetops=ttops,
      th_tree=p$th_tree, th_seed=p$th_seed, th_cr=p$th_cr, max_cr=p$max_cr)),
    "Li2012" = segment_trees(nlas_trees, li2012(dt1=p$dt1, dt2=p$dt2, Zu=p$Zu,
      R=p$R, hmin=p$hmin, speed_up=p$speed_up)),
    "Silva2016" = segment_trees(nlas_trees, silva2016(chm_final, ttops,
      max_cr_factor=p$max_cr_factor, exclusion=p$exclusion, ID="treeID")),
    "Watershed" = segment_trees(nlas_trees, lidR::watershed(chm=chm_final,
      th_tree=p$th_tree, tol=p$tol)),
    stop("Unbekannt: ", a))
  hmax <- tapply(seg@data$Z, seg@data$treeID, max)
  seg@data$treeID[seg@data$treeID %in% as.numeric(names(hmax)[hmax < MIN_HEIGHT])] <- NA
  seg
}

int_metrics <- function(seg) {
  dat <- as.data.frame(seg@data); n_tot <- nrow(dat)
  ids <- unique(dat$treeID[!is.na(dat$treeID)]); nt <- length(ids)
  if (nt == 0) return(data.frame(n_total=n_tot, pct_assigned=0, n_trees=0,
    z_range_med=NA, n_stem_mean=NA, trees_lt30=NA))
  ts <- dat |> dplyr::filter(!is.na(treeID)) |> dplyr::group_by(treeID) |>
    dplyr::summarise(z_range=max(Z)-min(Z), n_stem=sum(Z<=min(Z)+0.60), .groups="drop")
  data.frame(n_total=n_tot, pct_assigned=round(100*sum(!is.na(dat$treeID))/n_tot,1),
    n_trees=nt, z_range_med=round(median(ts$z_range),2),
    n_stem_mean=round(mean(ts$n_stem),1), trees_lt30=sum(ts$n_stem<30))
}

ref_metrics <- function(seg, ref, max_d) {
  na_r <- data.frame(TP=NA,FP=NA,FN=NA,precision=NA,recall=NA,F1=NA,RMSE_match=NA)
  if (is.null(ref)) return(na_r)
  pred <- as.data.frame(seg@data) |> dplyr::filter(!is.na(treeID)) |>
#     dplyr::group_by(treeID) |> dplyr::slice_max(Z, n=1, with_ties=FALSE) |>
#     dplyr::ungroup() |> dplyr::transmute(px=X, py=Y)
    dplyr::group_by(treeID) |>
    dplyr::summarise(px = median(X[Z >= STAMMFUSS_Z[1] & Z <= STAMMFUSS_Z[2]]),
                     py = median(Y[Z >= STAMMFUSS_Z[1] & Z <= STAMMFUSS_Z[2]]), .groups = "drop")
  if (nrow(pred)==0) return(data.frame(TP=0,FP=0,FN=nrow(ref),
    precision=0,recall=0,F1=0,RMSE_match=NA))
  nr<-nrow(ref); np<-nrow(pred)
  cost<-matrix(NA_real_,nr,np)
  for(i in seq_len(nr)) cost[i,]<-sqrt((pred$px-ref$ref_x[i])^2+(pred$py-ref$ref_y[i])^2)
  cost[!is.finite(cost)] <- max_d*100
  if(nr>np){pad<-matrix(max_d*100,nr,nr-np); cost<-cbind(cost,pad)}
  cost[cost>max_d] <- max(cost,na.rm=TRUE)*100
  asgn <- as.integer(clue::solve_LSAP(cost, maximum=FALSE))
  md <- cost[cbind(seq_len(nr),asgn)]; valid <- md<=max_d & asgn<=np
  TP<-sum(valid); FN<-nr-TP; FP<-np-length(unique(asgn[valid]))
  pr<-if((TP+FP)>0) TP/(TP+FP) else 0; re<-if((TP+FN)>0) TP/(TP+FN) else 0
  f1<-if((pr+re)>0) 2*pr*re/(pr+re) else 0
  rm<-if(TP>0) sqrt(mean(md[valid]^2)) else NA
  data.frame(TP=TP,FP=FP,FN=FN,precision=round(pr,3),recall=round(re,3),
    F1=round(f1,3),RMSE_match=round(rm,3))
}

# =========================== GRID SEARCH ===========================
cat("\n--- Grid Search ---\n")
results <- dplyr::bind_rows(lapply(seq_len(nrow(param_grid)), function(i) {
  p <- as.data.frame(param_grid[i,,drop=FALSE])
  if (i%%10==1) cat(sprintf("[%d/%d] %s\n",i,nrow(param_grid),p$param_id))
  tryCatch(dplyr::bind_cols(p, int_metrics(run_seg(p)), ref_metrics(run_seg(p),ref_trees,MAX_MATCH_DIST)),
    error=function(e){warning(sprintf("%s: %s",p$param_id,e$message))
      dplyr::bind_cols(p, data.frame(n_total=NA,pct_assigned=NA,n_trees=NA,z_range_med=NA,
        n_stem_mean=NA,trees_lt30=NA,TP=NA,FP=NA,FN=NA,precision=NA,recall=NA,F1=NA,RMSE_match=NA))})
}))

# =========================== RANKING ===========================
ranked <- results |> dplyr::filter(!is.na(n_trees), n_trees>0) |>
  dplyr::arrange(dplyr::desc(F1), RMSE_match, trees_lt30,
    dplyr::desc(n_stem_mean), dplyr::desc(pct_assigned)) |>
  dplyr::mutate(rank=dplyr::row_number())

best_overall <- ranked |> dplyr::slice(1)
best_by_algo <- ranked |> dplyr::group_by(algo) |>
  dplyr::slice_min(rank, n=1, with_ties=FALSE) |> dplyr::ungroup()

cat("\nBeste insgesamt:\n")
print(best_overall |> dplyr::select(param_id,algo,F1,precision,recall,RMSE_match,n_trees,n_stem_mean))
cat("\nBeste pro Algorithmus:\n")
print(best_by_algo |> dplyr::select(param_id,algo,F1,precision,recall,RMSE_match,n_trees,n_stem_mean),
      row.names=FALSE)

# =========================== PLOTS ===========================
bt <- theme_minimal(base_size=11)+theme(plot.title=element_text(face="bold"),
  plot.caption=element_text(colour="grey50",size=8,hjust=0))

p1<-ggplot(ranked|>dplyr::filter(!is.na(F1)),aes(x=algo,y=F1,fill=algo))+
  geom_boxplot(alpha=0.7,width=0.5)+geom_jitter(width=0.15,size=1,alpha=0.3)+
  geom_point(data=best_by_algo,aes(x=algo,y=F1),shape=18,size=4,colour="black")+
  labs(x=NULL,y="F1 score",title="Segmentation comparison: F1 per algorithm",
    caption="Hungarian-Matching (Kuhn 1955)")+bt+theme(legend.position="none")
print(p1); ggsave(file.path(OUT_DIR,"f1_by_algorithm.png"),p1,width=8,height=5,dpi=300,bg="white")

p2<-ggplot(ranked|>dplyr::filter(!is.na(n_stem_mean)),aes(x=n_stem_mean,fill=algo))+
  geom_histogram(bins=25,alpha=0.7,colour="white",position="identity")+
  facet_wrap(~algo,nrow=2)+labs(x="Mean stem points (0-60 cm)",y="n parameter combinations",
    title="Point density in the stem band")+bt+theme(legend.position="none")
print(p2); ggsave(file.path(OUT_DIR,"stem_pts_distribution.png"),p2,width=8,height=6,dpi=300,bg="white")

qt<-best_by_algo|>dplyr::select(algo,n_trees,pct_assigned)
p3<-qt|>tidyr::pivot_longer(c(pct_assigned,n_trees),names_to="metric",values_to="value")|>
  dplyr::mutate(metric=c(pct_assigned="Zuweisungsrate (%)",n_trees="Anzahl Baeume")[metric])|>
  ggplot(aes(x=algo,y=value,fill=algo))+geom_col(width=0.6)+
  facet_wrap(~metric,scales="free_y")+labs(x=NULL,y=NULL,title="Beste pro Algorithmus")+
  bt+theme(legend.position="none")
print(p3); ggsave(file.path(OUT_DIR,"summary_by_algo.png"),p3,width=8,height=5,dpi=300,bg="white")

# =========================== LAZ SPEICHERN ===========================
cat("\n--- Beste Segmentierungen speichern ---\n")
seg_best<-run_seg(best_overall)
writeLAS(seg_best,file.path(OUT_DIR,sprintf("best_%s_%s.laz",best_overall$algo,best_overall$param_id)))
for(i in seq_len(nrow(best_by_algo))){p_i<-as.data.frame(best_by_algo[i,])
  writeLAS(run_seg(p_i),file.path(OUT_DIR,sprintf("best_%s_%s.laz",p_i$algo,p_i$param_id)))}

# =========================== EXPORT ===========================
write.csv(results,file.path(OUT_DIR,"grid_results_raw.csv"),row.names=FALSE)
write.csv(ranked,file.path(OUT_DIR,"grid_results_ranked.csv"),row.names=FALSE)
write.csv(best_by_algo,file.path(OUT_DIR,"best_by_algorithm.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(OUT_DIR,"phase2b_sessionInfo.txt"))

cat(sprintf("\n=== Phase 2b abgeschlossen | %d Kombinationen | %d Algorithmen ===\n",
  nrow(param_grid), length(unique(param_grid$algo))))
cat(sprintf("Outputs: %s\n", OUT_DIR))
