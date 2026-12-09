source("files_production/study_20261027/plan.R")
suppressPackageStartupMessages({library(readxl); library(clue); library(ggplot2)})
study_check_existing()
OUT <- study_out("comparison"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
field <- read_excel("data/GNSS/DT_s2/2023-07-26_DT_S2.xlsx", sheet = 1, skip = 13, col_names = FALSE)
field <- data.frame(field_id = suppressWarnings(as.integer(field[[1]])),
                    h = suppressWarnings(as.numeric(field[[2]])), v = suppressWarnings(as.numeric(field[[3]])))
field$tilt_field <- atan(field$h / field$v) * 180 / pi
field <- field[is.finite(field$field_id) & is.finite(field$tilt_field), c("field_id", "tilt_field")]
stopifnot(!anyDuplicated(field$field_id))
g <- read.csv("data/GNSS/DT_s2/s2_DT.csv")
gn <- data.frame(field_id = seq_len(nrow(g)), x = as.numeric(g$Name), y = as.numeric(g$Easting))
match_field <- function(st) {
  st <- st[is.finite(st$easting) & is.finite(st$northing) &
             (is.finite(st$tilt_zone_1m) | is.finite(st$tilt_zone_total)), , drop = FALSE]
  if (!nrow(st)) return(data.frame())
  D <- sqrt(outer(gn$x, st$easting, "-")^2 + outer(gn$y, st$northing, "-")^2)
  nr <- nrow(D); nc <- ncol(D); cost <- D; cost[cost > 2] <- 200
  if (nr > nc) cost <- cbind(cost, matrix(200, nr, nr-nc))
  if (nc > nr) cost <- rbind(cost, matrix(200, nc-nr, nc))
  a <- as.integer(solve_LSAP(cost))[seq_len(nr)]
  d <- ifelse(a <= nc, D[cbind(seq_len(nr), pmin(a, nc))], Inf)
  k <- which(d <= 2)
  ans <- cbind(field_id = gn$field_id[k], dist_m = d[k], st[a[k], c("treeID", "tilt_zone_1m", "tilt_zone_2m", "tilt_zone_5m", "tilt_zone_total"), drop = FALSE])
  merge(ans, field, by = "field_id", all.x = TRUE, sort = FALSE)
}
pairs <- list(); counts <- list(); sources <- character()
add <- function(id, method, area, filter, setting, st, mt) {
  if (!nrow(mt)) mt <- data.frame(field_id = integer(), treeID = integer(), tilt_field = numeric(), tilt_zone_1m = numeric())
  z <- data.frame(run = rep(id,nrow(mt)), method = method[rep(1,nrow(mt))], area = area[rep(1,nrow(mt))],
                  preprocessing = filter[rep(1,nrow(mt))], setting = setting[rep(1,nrow(mt))])
  for (nm in c("field_id", "treeID", "tilt_field", "tilt_zone_1m", "tilt_zone_2m", "tilt_zone_5m", "tilt_zone_total"))
    z[[nm]] <- if (nm %in% names(mt)) mt[[nm]] else rep(NA_real_, nrow(mt))
  pairs[[id]] <<- z
  n <- if (is.data.frame(st)) sum(is.finite(st$easting) & is.finite(st$northing)) else as.integer(st)
  counts[[id]] <<- data.frame(run = id, method = method, area = area, preprocessing = filter, setting = setting, n_stems = n)
}
# Kalibrierung B: gespeicherte Feldbaum-IDs je identischer Gittereinstellung.
gf <- study_val("A2S_dtm_sensitivitaet/gitter_alle_filter.csv")
mf <- study_val("A2S_dtm_sensitivitaet/feldbaeume_alle_filter.csv")
G <- read.csv(gf); M <- read.csv(mf); sources <- c(sources, gf, mf)
cases <- study_cases()
for (i in seq_len(nrow(cases))) {
  c <- cases[i, ]; filter <- if (c$preprocessing == "CSF-TIN") "CSF_STD" else "MCC_STD"
  choose <- function(d) d$param_id == filter & abs(d$ransac_tol-c$tolerance)<1e-9 &
    abs(d$z_max_stem-c$z_max)<1e-9 & d$min_inliers == c$min_inliers & abs(d$z_min_stem-c$z_min)<1e-9
  gr <- G[choose(G), , drop = FALSE]; mt <- M[choose(M), , drop = FALSE]
  if (nrow(gr) != 1L || anyDuplicated(mt$field_id)) stop("Kalibriergitter nicht eindeutig: ", c$case)
  mt$tilt_zone_1m <- mt$tilt_ransac
  add(paste0(c$case, "_calibration"), "B", "calibration", c$preprocessing,
      if (c$case %in% c("B_CSF_K", "B_MCC_K")) "K" else if (c$min_inliers == 80) "A80" else "A50", gr$n_stems, mt)
  dir <- study_b_dir(c$case); f <- file.path(dir, "tree_tilt_results_stemonly_projectarea.csv")
  if (!file.exists(f)) stop("Anwendungslauf fehlt: ", f, " - zuerst S1B rechnen")
  st <- read.csv(f); mt <- match_field(st)
  # Native Zuordnung pruefen: die Auswertung darf kein anderes Ergebnis erfinden.
  native <- file.path(dir, "matched_stemonly_vs_field.csv")
  if (file.exists(native)) {
    nn <- read.csv(native)
    if (!setequal(paste(nn$field_id,nn$treeID), paste(mt$field_id,mt$treeID))) stop("Matching weicht ab: ", c$case)
  }
  add(paste0(c$case, "_application"), "B", "application", c$preprocessing,
      if (c$case %in% c("B_CSF_K", "B_MCC_K")) "K" else if (c$min_inliers == 80) "A80" else "A50", st, mt)
  sources <- c(sources, f, native[file.exists(native)])
}
# A: neuer gemeinsamer Fit mit Kontinuitaetstest auf beiden Flaechen.
for (area in c("calibration", "application")) for (filter in c("CSF", "MCC")) {
  f <- if (area == "application" && filter == "CSF")
    "outputs_production/B03_detektion/tree_tilt/gridoptimum/tree_tilt_results_gridoptimum_harmonised.csv" else study_a_csv(filter, area)
  if (!file.exists(f)) stop("A-Lauf fehlt: ", f, " - zuerst S1A rechnen")
  st <- read.csv(f); mt <- match_field(st)
  id <- paste("A", filter, area, sep = "_")
  add(id, "A", area, paste0(filter, "-TIN"), "A_fixed", st, mt)
  write.csv(mt, file.path(OUT, paste0(id,"_matched.csv")), row.names = FALSE)
  sources <- c(sources, f)
}
P <- do.call(rbind, pairs); C <- do.call(rbind, counts)
write.csv(P, file.path(OUT, "field_pairs.csv"), row.names = FALSE)
write.csv(C, file.path(OUT, "stem_counts.csv"), row.names = FALSE)
metric <- function(d, base, zone, sample) {
  e <- d[[zone]] - d$tilt_field; ok <- is.finite(e); e <- e[ok]
  n <- length(e); ci <- c(NA_real_, NA_real_)
  if (n >= 2) { set.seed(42); ci <- quantile(replicate(10000, sqrt(mean(base::sample(e,n,TRUE)^2))),c(.025,.975), names = FALSE) }
  data.frame(base, zone = zone, sample = sample, n = n,
    field_ids = paste(sort(unique(d$field_id[ok])), collapse = ";"), reference_n = nrow(field),
    rmse = if(n>=2) sqrt(mean(e^2)) else NA_real_, bias = if(n>=2) mean(e) else NA_real_,
    mae = if(n>=2) mean(abs(e)) else NA_real_, ci_low = ci[1], ci_high = ci[2])
}
metrics <- list()
for (id in names(pairs)) for (zone in c("tilt_zone_1m", "tilt_zone_2m", "tilt_zone_5m", "tilt_zone_total")) {
  d <- pairs[[id]]; base <- C[C$run == id, , drop = FALSE]
  # B-Kalibrierung exportierte bisher Einzelbaumwerte nur fuer 0-1 m.
  if (base$method == "B" && base$area == "calibration" && zone != "tilt_zone_1m") next
  metrics[[paste(id,zone)]] <- metric(d, base, zone, "own")
  other <- C[C$method == base$method & C$area == base$area & C$setting == base$setting &
               C$preprocessing != base$preprocessing, , drop = FALSE]
  if (nrow(other) == 1L) {
    q <- pairs[[other$run]]
    ids <- intersect(d$field_id[is.finite(d[[zone]]) & is.finite(d$tilt_field)],
                     q$field_id[is.finite(q[[zone]]) & is.finite(q$tilt_field)])
    metrics[[paste(id,zone,"common")]] <- metric(d[d$field_id %in% ids, , drop=FALSE], base, zone, "common_preprocessing")
  }
  context <- C[C$method==base$method & C$preprocessing==base$preprocessing &
                 C$setting==base$setting & C$area!=base$area,,drop=FALSE]
  if(nrow(context)==1L && !(base$method=="B" && zone!="tilt_zone_1m")) {
    q <- pairs[[context$run]]
    ids <- intersect(d$field_id[is.finite(d[[zone]]) & is.finite(d$tilt_field)],
                     q$field_id[is.finite(q[[zone]]) & is.finite(q$tilt_field)])
    metrics[[paste(id,zone,"context")]] <- metric(d[d$field_id %in% ids,,drop=FALSE],base,zone,"common_context")
  }
}
T <- do.call(rbind, metrics)
workflow_rows <- list()
for (area in c("calibration","application")) {
  keys <- c(paste0("A_MCC_",area),paste0("B_CSF_A50_",area))
  for (zone in c("tilt_zone_1m","tilt_zone_2m","tilt_zone_5m","tilt_zone_total")) {
    if (area=="calibration" && zone!="tilt_zone_1m") next
    a <- pairs[[keys[1]]]; b <- pairs[[keys[2]]]
    ids <- intersect(a$field_id[is.finite(a[[zone]]) & is.finite(a$tilt_field)],
                     b$field_id[is.finite(b[[zone]]) & is.finite(b$tilt_field)])
    for (key in keys) {
      d <- pairs[[key]]
      workflow_rows[[paste(key,zone)]] <- metric(d[d$field_id %in% ids,,drop=FALSE],C[C$run==key,,drop=FALSE],zone,"common_workflows")
    }
  }
}
T <- rbind(T,do.call(rbind,workflow_rows))
write.csv(T, file.path(OUT,"field_metrics.csv"), row.names=FALSE)
study_log_input(unique(c(sources,"data/GNSS/DT_s2/2023-07-26_DT_S2.xlsx","data/GNSS/DT_s2/s2_DT.csv")), file.path(OUT,"source_manifest.csv"))
# Primaere Abbildung: vollstaendige Abdeckung und Fehler sichtbar nebeneinander.
v <- T[T$method == "B" & T$zone == "tilt_zone_1m" & T$sample == "own" & T$setting != "A80", ]
v$area <- factor(v$area, levels=c("calibration","application"))
p <- ggplot(v, aes(area,rmse,colour=preprocessing,group=preprocessing)) +
  geom_line(na.rm=TRUE) + geom_point(size=3,na.rm=TRUE) +
  geom_text(aes(label=ifelse(is.finite(rmse),paste0("n=",n),"")),vjust=-.8,show.legend=FALSE,na.rm=TRUE) +
  facet_wrap(~setting) + theme_classic(12) + labs(x=NULL,y="Field tilt RMSE, 0-1 m (degrees)",colour="Preprocessing")
ggsave(file.path(OUT,"F1_parameter_transfer.png"),p,width=17,height=10,units="cm",dpi=300)
writeLines("Own matched field trees; sample sizes shown. Missing RMSE means fewer than two finite pairs. Compare accuracy directly only on common field IDs, reported in field_metrics.csv. K: 0.10-6 m, 0.10 m tolerance, 50 inliers. A50: 0.20-5 m, 0.10 m tolerance, 50 inliers. Application results use the same surveyed trees and are not independent validation.",file.path(OUT,"F1_parameter_transfer.txt"))
write.csv(cases,file.path(OUT,"case_definitions.csv"),row.names=FALSE)
cat("Studienvergleich fertig:",OUT,"\n"); print(T[T$zone=="tilt_zone_1m",c("run","sample","n","rmse")],row.names=FALSE)
