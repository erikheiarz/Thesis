# Historical B operating-point comparisons retain the common CSF input.
# Studienauswahl 27.10.2026: nur Datenpfade, keine Aenderung der Fits.
source("files_production/study_20261027/plan.R")
if (study_enabled()) {
  if (!exists("PATH_OVERRIDE")) PATH_OVERRIDE <- list()
  PATH_OVERRIDE$out_stem_only <- study_active_b_dir()
  PATH_OVERRIDE$seg_las <- study_active_a_seg()
}

OUT <- study_path("outputs_production/B05_neigung_6.3/chapter_63_uav_tilt")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

SCHWELLEN <- c(80, 100, 120, 150, 200)
TILT_CLASS <- 15    # Grad, Schwelle fuer den Anteil "deutlich geneigt"

RUNS <- list(
  a = list(tol = "0.10", f = file.path(study_b_dir("B_CSF_A50"),"tree_tilt_results_stemonly_projectarea.csv")),
  b = list(tol = "0.15", f = "outputs_production/B03_detektion/stem_only_control_tol015/tree_tilt_results_stemonly_projectarea.csv"))

for (R in RUNS)
  if (!file.exists(R$f)) stop("fehlt: ", R$f, call. = FALSE)

lade <- function(f) {
  d <- read.csv(f, stringsAsFactors = FALSE)
  d[is.finite(d$tilt_zone_1m) & is.finite(d$n_stem), ]
}

A <- lade(RUNS$a$f)
B <- lade(RUNS$b$f)
cat(sprintf("0,10 m: %d Staemme mit Neigung in 0-1 m\n", nrow(A)))
cat(sprintf("0,15 m: %d Staemme\n\n", nrow(B)))

zeile <- function(k) {
  a <- A[A$n_stem >= k, ]
  b <- B[B$n_stem >= k, ]
  # Der Median und der Anteil beziehen sich auf den 0,10-m-Lauf, dessen
  # Verteilung im Kapitel berichtet wird.
  data.frame(
    min_inliers      = k,
    stems_010        = nrow(a),
    retained_010_pc  = round(100 * nrow(a) / nrow(A), 1),
    stems_015        = nrow(b),
    retained_015_pc  = round(100 * nrow(b) / nrow(B), 1),
    median_tilt_deg  = round(median(a$tilt_zone_1m), 2),
    above_15deg_pc   = round(100 * mean(a$tilt_zone_1m > TILT_CLASS), 1),
    row.names = NULL)
}

T <- do.call(rbind, lapply(SCHWELLEN, zeile))
write.csv(T, file.path(OUT, "T29_min_inliers_two_tolerances.csv"), row.names = FALSE)
print(T, row.names = FALSE)

cat(sprintf("\nSchwelle 80 -> 200 bei 0,10 m: %d -> %d Staemme (%.1f %% bleiben)\n",
            T$stems_010[1], T$stems_010[nrow(T)], T$retained_010_pc[nrow(T)]))
cat(sprintf("Schwelle 80 -> 200 bei 0,15 m: %d -> %d Staemme (%.1f %% bleiben)\n",
            T$stems_015[1], T$stems_015[nrow(T)], T$retained_015_pc[nrow(T)]))
cat(sprintf("Median faellt dabei von %.2f auf %.2f Grad, Anteil ueber %d Grad von %.1f auf %.1f %%\n",
            T$median_tilt_deg[1], T$median_tilt_deg[nrow(T)], TILT_CLASS,
            T$above_15deg_pc[1], T$above_15deg_pc[nrow(T)]))
