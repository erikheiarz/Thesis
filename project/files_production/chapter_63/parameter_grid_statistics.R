# Historical B operating-point comparisons retain the common CSF input.
# Studienauswahl 27.10.2026: nur Datenpfade, keine Aenderung der Fits.
source("files_production/study_20261027/plan.R")
if (study_enabled()) {
  if (!exists("PATH_OVERRIDE")) PATH_OVERRIDE <- list()
  PATH_OVERRIDE$out_stem_only <- study_active_b_dir()
  PATH_OVERRIDE$seg_las <- study_active_a_seg()
}

suppressPackageStartupMessages(library(clue))

OUT <- study_path("outputs_production/B05_neigung_6.3/chapter_63_uav_tilt")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

AREA_HA     <- 1.7466
MAX_MATCH_M <- 2.0
N_BOOT      <- 10000L
SEED        <- 42L

RUNS <- list(
  list(key = "0.10 m | 80", tol = 0.10, inl = 80,
       f = file.path(study_b_dir("B_CSF_A80"),"tree_tilt_results_stemonly_projectarea.csv")),
  list(key = "0.15 m | 80", tol = 0.15, inl = 80,
       f = "outputs_production/B03_detektion/stem_only_control_tol015/tree_tilt_results_stemonly_projectarea.csv"),
  list(key = "0.10 m | 50", tol = 0.10, inl = 50,
       f = "outputs_production/B03_detektion/stem_only_tol010_min50/tree_tilt_results_stemonly_projectarea.csv"),
  list(key = "0.15 m | 50", tol = 0.15, inl = 50,
       f = "outputs_production/B03_detektion/stem_only_gridopt_thesiscloud/tree_tilt_results_stemonly_projectarea.csv"))

for (R in RUNS)
  if (!file.exists(R$f)) stop("fehlt: ", R$f, call. = FALSE)

# --- Feldmessung -------------------------------------------------------------
# s2_DT.csv traegt in jeder Datenzeile ein abschliessendes Komma; read.csv liest
# die erste Spalte deshalb als Zeilennamen, und die Spaltennamen sind um eins
# verschoben. Die ganze Pipeline liest die Datei so - nicht "korrigieren".
g <- read.csv("data/GNSS/DT_s2/s2_DT.csv")
gn <- data.frame(field_id = as.integer(rownames(g)),
                 E = suppressWarnings(as.numeric(g$Name)),
                 N = suppressWarnings(as.numeric(g$Easting)))
gn <- gn[is.finite(gn$E) & is.finite(gn$N), ]
fld <- read.csv(file.path(study_b_dir("B_CSF_A50"),"matched_stemonly_vs_field.csv"),
                stringsAsFactors = FALSE)
fld <- unique(fld[is.finite(fld$tilt_field), c("field_id", "tilt_field")])

# Hungarian mit BIG-Auffuellung, wie in der uebrigen Pipeline.
match_field <- function(st) {
  st <- st[is.finite(st$easting) & is.finite(st$northing) &
             is.finite(st$tilt_zone_1m), ]
  D <- sqrt(outer(gn$E, st$easting, "-")^2 + outer(gn$N, st$northing, "-")^2)
  nr <- nrow(D); nc <- ncol(D); BIG <- MAX_MATCH_M * 100
  cost <- D; cost[cost > MAX_MATCH_M] <- BIG
  if (nr > nc) cost <- cbind(cost, matrix(BIG, nr, nr - nc))
  if (nc > nr) cost <- rbind(cost, matrix(BIG, nc - nr, nc))
  a <- as.integer(solve_LSAP(cost))[seq_len(nr)]
  d <- ifelse(a <= nc, D[cbind(seq_len(nr), pmin(a, nc))], Inf)
  k <- which(d <= MAX_MATCH_M)
  out <- data.frame(field_id = gn$field_id[k],
                    tilt_uav = st$tilt_zone_1m[a[k]])
  merge(out, fld, by = "field_id")
}

boot_ci <- function(e) {
  if (length(e) < 2) return(c(NA, NA))
  set.seed(SEED)
  v <- vapply(seq_len(N_BOOT),
              function(b) sqrt(mean(e[sample.int(length(e), length(e), TRUE)]^2)),
              numeric(1))
  round(quantile(v, c(.025, .975), names = FALSE), 2)
}

# --- Rayleigh-Test (Naeherung nach Zar 1999) ---------------------------------
rayleigh <- function(az) {
  a <- az[is.finite(az)] * pi / 180
  n <- length(a)
  s <- mean(sin(a)); c_ <- mean(cos(a))
  r <- sqrt(s^2 + c_^2); R <- r * n
  list(mean = (atan2(s, c_) * 180 / pi) %% 360, r = r,
       p = exp(sqrt(1 + 4 * n + 4 * (n^2 - R^2)) - (1 + 2 * n)))
}

T <- NULL
for (R in RUNS) {
  d <- read.csv(R$f, stringsAsFactors = FALSE)
  v <- d$tilt_zone_1m[is.finite(d$tilt_zone_1m)]
  q <- quantile(v, c(.25, .75, .90))
  ry <- rayleigh(d$azimuth_zone_1m)
  m <- match_field(d)
  e <- m$tilt_uav - m$tilt_field
  ci <- boot_ci(e)

  T <- rbind(T, data.frame(
    run              = R$key,
    tolerance_m      = R$tol,
    min_inliers      = R$inl,
    stems            = nrow(d),
    stems_per_ha     = round(nrow(d) / AREA_HA),
    median_deg       = round(median(v), 2),
    iqr_deg          = round(IQR(v), 2),
    q25_deg          = round(q[1], 2),
    q75_deg          = round(q[2], 2),
    p90_deg          = round(q[3], 2),
    max_deg          = round(max(v), 2),
    share_gt30_pc    = round(100 * mean(v > 30), 1),
    share_gt45_pc    = round(100 * mean(v > 45), 1),
    median_inliers   = round(median(d$n_stem, na.rm = TRUE)),
    min_inliers_obs  = min(d$n_stem, na.rm = TRUE),
    mean_azimuth_deg = round(ry$mean, 1),
    resultant_r      = round(ry$r, 3),
    rayleigh_p       = signif(ry$p, 3),
    field_n          = nrow(m),
    field_rmse_deg   = round(sqrt(mean(e^2)), 2),
    field_rmse_lo    = ci[1],
    field_rmse_hi    = ci[2],
    field_bias_deg   = round(mean(e), 2),
    field_mae_deg    = round(mean(abs(e)), 2),
    row.names = NULL))
}

write.csv(T, file.path(OUT, "T30_parameter_grid_statistics.csv"), row.names = FALSE)

cat("\n--- Detektion und Verteilung ---\n")
print(T[, c("run", "stems", "stems_per_ha", "median_deg", "iqr_deg",
            "share_gt30_pc", "share_gt45_pc")], row.names = FALSE)
cat("\n--- Belegstaerke und Richtung ---\n")
print(T[, c("run", "median_inliers", "min_inliers_obs", "mean_azimuth_deg",
            "resultant_r", "rayleigh_p")], row.names = FALSE)
cat("\n--- Feldgenauigkeit ueber dem untersten Meter ---\n")
print(T[, c("run", "field_n", "field_rmse_deg", "field_rmse_lo",
            "field_rmse_hi", "field_bias_deg", "field_mae_deg")],
      row.names = FALSE)

g <- function(k) T[T$run == k, ]
A <- g("0.10 m | 80"); B <- g("0.15 m | 80")
Cc <- g("0.10 m | 50"); D <- g("0.15 m | 50")
pc <- function(x, y) 100 * (y - x) / x

cat("\n--- Der 2x2-Plan ---\n")
cat(sprintf("Schwelle 80 -> 50 bei 0,10 m: %4d -> %4d (%+.0f %%)\n",
            A$stems, Cc$stems, pc(A$stems, Cc$stems)))
cat(sprintf("Schwelle 80 -> 50 bei 0,15 m: %4d -> %4d (%+.0f %%)\n",
            B$stems, D$stems, pc(B$stems, D$stems)))
cat(sprintf("Toleranz 0,10 -> 0,15 bei 80: %4d -> %4d (%+.0f %%)\n",
            A$stems, B$stems, pc(A$stems, B$stems)))
cat(sprintf("Toleranz 0,10 -> 0,15 bei 50: %4d -> %4d (%+.0f %%)\n",
            Cc$stems, D$stems, pc(Cc$stems, D$stems)))

# Waeren die Parameter unabhaengig, multiplizierten sich ihre Faktoren.
erw <- A$stems * (B$stems / A$stems) * (Cc$stems / A$stems)
cat(sprintf("\nBei Unabhaengigkeit erwartet: %.0f | beobachtet: %d\n",
            erw, D$stems))
cat(sprintf("Ueberlappung der Effekte: %.0f Staemme\n", erw - D$stems))
