# Studienauswahl 27.10.2026: nur Datenpfade, keine Aenderung der Fits.
source("files_production/study_20261027/plan.R")
if (study_enabled()) {
  if (!exists("PATH_OVERRIDE")) PATH_OVERRIDE <- list()
  PATH_OVERRIDE$out_stem_only <- study_active_b_dir()
  PATH_OVERRIDE$seg_las <- study_active_a_seg()
}

suppressPackageStartupMessages({
  library(clue)
})

OUT <- study_path("outputs_production/B05_neigung_6.3/chapter_63_uav_tilt")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

F_FLD  <- study_path("outputs_production/B03_detektion/stem_only/matched_stemonly_vs_field.csv")
F_GNSS <- "data/GNSS/DT_s2/s2_DT.csv"
MAX_MATCH_M <- 2.0
N_BOOT <- 10000L
SEED   <- 42L

ZONES <- c(tilt_zone_1m = "0-1 m", tilt_zone_2m = "0-2 m",
           tilt_zone_5m = "0-5 m", tilt_zone_total = "whole stem")

LAEUFE <- list(
  list(key = "A50 (0.20-5 m | 0.10 m | 50)",
       f = study_path("outputs_production/B03_detektion/stem_only/tree_tilt_results_stemonly_projectarea.csv")),
  list(key = "control (0.15 m | 80)",
       f = "outputs_production/B03_detektion/stem_only_control_tol015/tree_tilt_results_stemonly_projectarea.csv"),
  list(key = "K (0.10-6 m | 0.10 m | 50)",
       f = "outputs_production/B03_detektion/stem_only_gridoptimum/tree_tilt_results_stemonly_projectarea.csv"),
  list(key = "pre-segmented MCC-TIN (0.15 m | 5 m | 50 points)",
       f = study_path("outputs_production/B03_detektion/tree_tilt/gridoptimum/tree_tilt_results_gridoptimum_harmonised.csv")))

if(identical(Sys.getenv("STUDY_VARIANT_REPORT"),"1")) { LAEUFE[[1]]$key <- study_active_b_label(); LAEUFE[[4]]$key <- study_active_a_label() }

fld <- read.csv(F_FLD, stringsAsFactors = FALSE)
fld <- unique(fld[is.finite(fld$tilt_field), c("field_id", "tilt_field")])

g  <- read.csv(F_GNSS)
gn <- data.frame(field_id = as.integer(rownames(g)),
                 E = suppressWarnings(as.numeric(g$Name)),
                 N = suppressWarnings(as.numeric(g$Easting)))
gn <- gn[is.finite(gn$E) & is.finite(gn$N), ]
cat(sprintf("GNSS-Punkte: %d | davon mit Feldneigung: %d\n", nrow(gn), nrow(fld)))

# Hungarian-Zuordnung mit BIG-Auffuellung: quadratische Kostenmatrix, in der
# unerreichbare Paare so teuer sind, dass sie nie gewaehlt werden.
match_field <- function(st) {
  st <- st[is.finite(st$easting) & is.finite(st$northing) &
             is.finite(st$tilt_zone_total), ]
  D <- sqrt(outer(gn$E, st$easting, "-")^2 + outer(gn$N, st$northing, "-")^2)
  nr <- nrow(D); nc <- ncol(D); BIG <- MAX_MATCH_M * 100
  cost <- D; cost[cost > MAX_MATCH_M] <- BIG
  if (nr > nc) cost <- cbind(cost, matrix(BIG, nr, nr - nc))
  if (nc > nr) cost <- rbind(cost, matrix(BIG, nc - nr, nc))
  a <- as.integer(solve_LSAP(cost))[seq_len(nr)]
  d <- ifelse(a <= nc, D[cbind(seq_len(nr), pmin(a, nc))], Inf)
  k <- which(d <= MAX_MATCH_M)
  out <- data.frame(field_id = gn$field_id[k], dist_m = round(d[k], 3))
  for (z in names(ZONES)) out[[z]] <- st[[z]][a[k]]
  merge(out, fld, by = "field_id", all.x = TRUE)
}

boot_ci <- function(d) {
  n <- length(d); if (n < 2) return(c(NA, NA))
  set.seed(SEED)
  v <- vapply(seq_len(N_BOOT),
              function(b) sqrt(mean(d[sample.int(n, n, TRUE)]^2)), numeric(1))
  round(stats::quantile(v, c(0.025, 0.975), names = FALSE, na.rm = TRUE), 2)
}

M <- list()
T_all <- NULL
for (L in LAEUFE) {
  if (!file.exists(L$f)) { cat("  fehlt:", L$f, "\n"); next }
  st <- read.csv(L$f, stringsAsFactors = FALSE)
  m <- match_field(st)
  m <- m[is.finite(m$tilt_field), ]
  M[[L$key]] <- m
  cat(sprintf("  %-34s %4d Staemme -> %d Feldbaeume zugeordnet\n",
              L$key, nrow(st), nrow(m)))
  for (z in names(ZONES)) {
    e <- m[[z]] - m$tilt_field; e <- e[is.finite(e)]
    if (!length(e)) next
    ci <- boot_ci(e)
    T_all <- rbind(T_all, data.frame(
      run = L$key, zone = ZONES[[z]], n = length(e),
      rmse = round(sqrt(mean(e^2)), 2),
      rmse_lo = ci[1], rmse_hi = ci[2],
      bias = round(mean(e), 2), mae = round(mean(abs(e)), 2),
      row.names = NULL))
  }
}

write.csv(T_all, file.path(OUT, "T17_field_rmse_by_run.csv"), row.names = FALSE)
cat("\n")
print(T_all[T_all$zone == "0-1 m", ])

# Gemeinsame Baeume: nur die, die ALLE Laeufe zugeordnet haben. Nur so ist der
# Vergleich der RMSE-Werte einer zwischen denselben Baeumen.
ids <- Reduce(intersect, lapply(M, function(m) m$field_id))
cat(sprintf("\nBaeume, die alle Laeufe gemeinsam haben: %d (%s)\n",
            length(ids), paste(ids, collapse = ", ")))

T_com <- NULL
for (k in names(M)) {
  m <- M[[k]]; m <- m[m$field_id %in% ids, ]
  for (z in names(ZONES)) {
    e <- m[[z]] - m$tilt_field; e <- e[is.finite(e)]
    if (!length(e)) next
    T_com <- rbind(T_com, data.frame(
      run = k, zone = ZONES[[z]], n = length(e),
      rmse = round(sqrt(mean(e^2)), 2),
      bias = round(mean(e), 2), mae = round(mean(abs(e)), 2),
      row.names = NULL))
  }
}
write.csv(T_com, file.path(OUT, "T18_field_rmse_common_trees.csv"), row.names = FALSE)
cat("\n--- gemeinsame Baeume, Zone 0-1 m ---\n")
print(T_com[T_com$zone == "0-1 m", ])

# Einzelwerte des Gitteroptimums, damit sichtbar bleibt, welcher Baum traegt
k <- "K (0.10-6 m | 0.10 m | 50)"
if (!is.null(M[[k]])) {
  d <- M[[k]]
  d$error_0_1m <- round(d$tilt_zone_1m - d$tilt_field, 1)
  write.csv(d[order(d$field_id), ],
            file.path(OUT, "T19_field_matched_gridoptimum.csv"), row.names = FALSE)
  cat("\n--- Einzelbaeume Gitteroptimum ---\n")
  print(d[order(d$field_id),
          c("field_id", "dist_m", "tilt_field", "tilt_zone_1m", "error_0_1m")])
}
