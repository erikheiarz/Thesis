# Studienauswahl 27.10.2026: nur Datenpfade, keine Aenderung der Fits.
source("files_production/study_20261027/plan.R")
if (study_enabled()) {
  if (!exists("PATH_OVERRIDE")) PATH_OVERRIDE <- list()
  PATH_OVERRIDE$out_stem_only <- study_active_b_dir()
  PATH_OVERRIDE$seg_las <- study_active_a_seg()
}
# =============================================================================
# CHAPTER "METHOD COMPARISON ON THE PRODUCTION AREA" — HARMONISED ANALYSIS
# -----------------------------------------------------------------------------
# PURPOSE
#   The existing comparison in cross_sensor/methodenvergleich mixes three things
#   that must be kept apart, and computes densities over two different reference
#   areas. This script rebuilds the comparison on defensible ground.
#
# IT REFITS NOTHING.
#   Stem axes and tilts are read exactly as the pipeline produced them. What is
#   (re)computed here belongs to the ANALYSIS layer, not the method: the spatial
#   restriction, the assignment between the two stem sets, the assignment to the
#   field trees, and the bootstrap. The frozen detection parameters are untouched.
#
# THE FOUR PRINCIPLES IT IMPLEMENTS
#   1. Common support. Both branches were given the same input cloud
#      (156.5 x 129.1 m). Their RESULT extents differ -- the segmented branch
#      finds 11 stems east of the stem-only limit, the segmentation-free branch
#      none. That difference is reported as coverage rather than silently
#      removed; the quantitative comparisons then run on the common domain so
#      that densities share one denominator.
#   2. Three levels, three samples. Stand level (all stems on common support),
#      individual level (mutually matched pairs only, analysed as paired
#      differences), accuracy level (field trees only).
#   3. Detection and accuracy separately. An RMSE over the trees a method
#      happened to find rewards selective detection, so the field metrics are
#      additionally restricted to the field trees BOTH methods matched -- the
#      only sample on which accuracy is not confounded with detection.
#   4. Small samples carry intervals. Percentile bootstrap for every field
#      metric.
#
# COUNTING CONVENTION (the 625 / 613 discrepancy)
#   The segmented table holds 625 rows = all segmented crowns. Twelve carry a
#   failure reason (too_few_total_pts 6, too_few_stem_pts 5,
#   insufficient_band_pts 1) and have no coordinates. 613 is therefore the
#   number of DETECTED stems, 625 the number of ATTEMPTED crowns. Per zone the
#   usable count is lower again (576 / 588 / 613 / 613).
#
# USAGE
#   setwd("C:/Users/erikh/OneDrive/Dokumente/project")
#   source("files_production/make_chapter_method_comparison.R")
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(clue); library(readxl)
})

BASE <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
if (!grepl("/MS_kette_CSF011_KNN_v2/project$", BASE, ignore.case = TRUE))
  stop("Aus MS_kette_CSF011_KNN_v2/project starten (getwd() = ", BASE, ")")
setwd(BASE)

F_SO   <- study_path("outputs_production/B03_detektion/stem_only/tree_tilt_results_stemonly_projectarea.csv")

if (!exists("SEG_VARIANT")) SEG_VARIANT <- "harmonised"   # "harmonised" | "raw" | "gridoptimum"
F_SG <- switch(SEG_VARIANT,
  harmonised  = "outputs_production/B03_detektion/tree_tilt/tree_tilt_results_harmonised.csv",
  raw         = "outputs_production/B03_detektion/tree_tilt/tree_tilt_results.csv",
  gridoptimum = study_path("outputs_production/B03_detektion/tree_tilt/gridoptimum/tree_tilt_results_gridoptimum_harmonised.csv"),
  stop("SEG_VARIANT unbekannt: ", SEG_VARIANT))
LAB_SG_SUFFIX <- switch(SEG_VARIANT,
  harmonised = " [harmonised]", raw = " [raw]",
  gridoptimum = " [grid optimum]")
F_FLD  <- "data/GNSS/DT_s2/2023-07-26_DT_S2.xlsx"
FIELD_SHEET <- 1L
FIELD_EXCEL_SKIP <- 13L
F_GNSS <- "data/GNSS/DT_s2/s2_DT.csv"
OUT    <- file.path(study_path("outputs_production/B04_methodenvergleich_6.4/chapter_method_comparison"), SEG_VARIANT)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

MAX_MATCH_M <- 2.0      # wie in der uebrigen Pipeline
N_BOOT      <- 10000L
SEED        <- 42L

# FIX (Publikationsfassung): In der Legende stehen die Verfahren, nicht die
# interne Buchfuehrung. Welche Variante gerechnet wurde, haelt der Ordnername
# und das MANIFEST fest, nicht das Bild.
LAB_SO <- "Segmentation-free"
LAB_SG <- "Pre-segmented (Li et al., 2012)"
COL    <- c("#D85A30", "#185FA5"); names(COL) <- c(LAB_SO, LAB_SG)
ZONES  <- c("tilt_zone_1m", "tilt_zone_2m", "tilt_zone_5m", "tilt_zone_total")
ZLAB   <- c("0-1 m", "0-2 m", "0-5 m", "whole stem")
zf     <- function(x) factor(x, levels = ZONES, labels = ZLAB)

theme_thesis <- theme_minimal(base_size = 11) +
  theme(plot.subtitle = element_text(colour = "grey35", size = 9, lineheight = 1.15,
                                     margin = margin(b = 6)),
        strip.text = element_text(face = "bold"),
        panel.grid.minor = element_blank(), legend.position = "top")

manifest <- list()
note <- function(o, s, w) manifest[[length(manifest)+1L]] <<-
  data.frame(output = o, source = paste(s, collapse = " + "), content = w)
# FIX: Lange Erklaerzeilen werden umgebrochen, damit rechts nichts abgeschnitten
# wird. strwrap arbeitet zeichenbasiert; 110 Zeichen passen bei 9 pt in die
# Breite der Abbildungen.
wrap_sub <- function(p, breite = 110) {
  st <- p$labels$subtitle
  if (!is.null(st) && nzchar(st))
    p$labels$subtitle <- paste(strwrap(st, breite), collapse = "\n")
  p
}
sv <- function(p, n, w, h) { p <- wrap_sub(p); ggsave(file.path(OUT, n), p, width = w, height = h,
                                    dpi = 300, bg = "white"); cat("  ", n, "\n") }

cat("=== Method comparison on the production area ===\n\n")

# =============================================================================
# 0  LOAD AND COUNT
# =============================================================================
so <- read.csv(F_SO, stringsAsFactors = FALSE)
sg <- read.csv(F_SG, stringsAsFactors = FALSE)

so$.detected <- is.finite(so$easting) & is.finite(so$northing)
sg$.detected <- is.finite(sg$easting) & is.finite(sg$northing)

t0 <- bind_rows(
  data.frame(method = LAB_SO, attempted = nrow(so), detected = sum(so$.detected)),
  data.frame(method = LAB_SG, attempted = nrow(sg), detected = sum(sg$.detected))
)
for (i in seq_along(ZONES)) {
  t0[[paste0("valid_", ZLAB[i])]] <- c(
    sum(so$.detected & is.finite(so[[ZONES[i]]])),
    sum(sg$.detected & is.finite(sg[[ZONES[i]]])))
}
write.csv(t0, file.path(OUT, "T0_counting_convention.csv"), row.names = FALSE)
note("T0_counting_convention.csv", c(basename(F_SO), basename(F_SG)),
     "attempted / detected / per-zone usable stems, both methods")
print(t0, row.names = FALSE)

# =============================================================================
# 1  COVERAGE AND COMMON SUPPORT
# =============================================================================
cat("\n--- Coverage ---\n")
bb <- function(d) c(min(d$easting, na.rm = TRUE), max(d$easting, na.rm = TRUE),
                    min(d$northing, na.rm = TRUE), max(d$northing, na.rm = TRUE))
a <- bb(so[so$.detected, ]); b <- bb(sg[sg$.detected, ])
cx <- c(max(a[1], b[1]), min(a[2], b[2]))
cy <- c(max(a[3], b[3]), min(a[4], b[4]))
area_common <- diff(cx) * diff(cy)

inside <- function(d) d$.detected & d$easting >= cx[1] & d$easting <= cx[2] &
                      d$northing >= cy[1] & d$northing <= cy[2]
so$.in <- inside(so); sg$.in <- inside(sg)

t1 <- data.frame(
  method = c(LAB_SO, LAB_SG),
  x_min = c(a[1], b[1]), x_max = c(a[2], b[2]),
  east_west_m = c(a[2]-a[1], b[2]-b[1]),
  detected_total = c(sum(so$.detected), sum(sg$.detected)),
  inside_common = c(sum(so$.in), sum(sg$.in)),
  outside_common = c(sum(so$.detected) - sum(so$.in),
                     sum(sg$.detected) - sum(sg$.in)),
  density_common_per_ha = round(c(sum(so$.in), sum(sg$.in)) / area_common * 10000))
write.csv(t1, file.path(OUT, "T1_coverage.csv"), row.names = FALSE)
note("T1_coverage.csv", c(basename(F_SO), basename(F_SG)),
     "result extents, stems inside/outside the common domain, density on one denominator")
cat(sprintf("  common domain: %.1f x %.1f m = %.0f m2\n", diff(cx), diff(cy), area_common))
print(t1, row.names = FALSE)

# =============================================================================
# 2  LEVEL A — STAND / DISTRIBUTION ON COMMON SUPPORT
# =============================================================================
cat("\n--- Level A: distribution on common support ---\n")
lvlA <- bind_rows(lapply(seq_along(ZONES), function(i) {
  z <- ZONES[i]
  x <- so[[z]][so$.in]; x <- x[is.finite(x)]
  y <- sg[[z]][sg$.in]; y <- y[is.finite(y)]
  if (!length(x) || !length(y)) return(NULL)
  w <- suppressWarnings(wilcox.test(x, y))
  data.frame(zone = z, zone_label = ZLAB[i],
             n_so = length(x), median_so = round(median(x), 2),
             iqr_so = round(IQR(x), 2),
             n_sg = length(y), median_sg = round(median(y), 2),
             iqr_sg = round(IQR(y), 2),
             median_diff = round(median(x) - median(y), 2),
             wilcox_p = signif(w$p.value, 3))
}))
write.csv(lvlA, file.path(OUT, "T2_level_A_distributions.csv"), row.names = FALSE)
note("T2_level_A_distributions.csv", c(basename(F_SO), basename(F_SG)),
     "tilt distribution per zone on the common domain, both methods, Wilcoxon test")
print(lvlA, row.names = FALSE)

long <- bind_rows(
  so[so$.in, ] |> select(all_of(ZONES)) |> mutate(method = LAB_SO),
  sg[sg$.in, ] |> select(all_of(ZONES)) |> mutate(method = LAB_SG)) |>
  pivot_longer(all_of(ZONES), names_to = "zone", values_to = "tilt") |>
  filter(is.finite(tilt)) |> mutate(zone = zf(zone))

pA <- ggplot(long, aes(zone, tilt, fill = method)) +
  geom_boxplot(alpha = 0.75, outlier.size = 0.5, width = 0.65,
               position = position_dodge(0.75)) +
  scale_fill_manual(values = COL, name = NULL) +
  labs(subtitle = sprintf("Box: interquartile range; line: median; points: values beyond 1.5 × IQR. All detected stems on the common domain (%.0f m²).", area_common),
       x = "Height zone", y = "Tilt (degrees)") +
  theme_thesis
sv(pA, "F1_distributions.png", 9, 5.5)
note("F1_distributions.png", c(basename(F_SO), basename(F_SG)),
     "boxplots of tilt per zone and method on the common domain")

# =============================================================================
# 3  LEVEL B — INDIVIDUAL TREES: MUTUAL ASSIGNMENT
# =============================================================================
cat("\n--- Level B: mutually matched pairs ---\n")
A <- so[so$.in, ]; B <- sg[sg$.in, ]
D <- sqrt(outer(A$easting, B$easting, "-")^2 + outer(A$northing, B$northing, "-")^2)
nr <- nrow(D); nc <- ncol(D); BIG <- MAX_MATCH_M * 100
cost <- D; cost[cost > MAX_MATCH_M] <- BIG
if (nr > nc) cost <- cbind(cost, matrix(BIG, nr, nr - nc))
if (nc > nr) cost <- rbind(cost, matrix(BIG, nc - nr, nc))
asg <- as.integer(solve_LSAP(cost))[seq_len(nr)]
dd  <- ifelse(asg <= nc, D[cbind(seq_len(nr), pmin(asg, nc))], Inf)
ok  <- which(dd <= MAX_MATCH_M)
cat(sprintf("  %d pairs within %.1f m (%.1f %% of %d stem-only stems)\n",
            length(ok), MAX_MATCH_M, 100 * length(ok) / nrow(A), nrow(A)))

pairs <- data.frame(dist_m = round(dd[ok], 3))
for (z in ZONES) { pairs[[paste0("so_", z)]] <- A[[z]][ok]
                   pairs[[paste0("sg_", z)]] <- B[[z]][asg[ok]] }
write.csv(pairs, file.path(OUT, "T3b_matched_pairs.csv"), row.names = FALSE)

lvlB <- bind_rows(lapply(seq_along(ZONES), function(i) {
  z <- ZONES[i]
  x <- pairs[[paste0("so_", z)]]; y <- pairs[[paste0("sg_", z)]]
  k <- is.finite(x) & is.finite(y); x <- x[k]; y <- y[k]
  if (length(x) < 3) return(NULL)
  d <- x - y; s <- sd(d)
  data.frame(zone = z, zone_label = ZLAB[i], n_pairs = length(d),
             median_so = round(median(x), 2), median_sg = round(median(y), 2),
             bias = round(mean(d), 2),
             loa_lo = round(mean(d) - 1.96 * s, 2),
             loa_hi = round(mean(d) + 1.96 * s, 2),
             rmse = round(sqrt(mean(d^2)), 2),
             spearman = round(cor(x, y, method = "spearman"), 3),
             pearson = round(cor(x, y), 3))
}))
write.csv(lvlB, file.path(OUT, "T3_level_B_paired.csv"), row.names = FALSE)
note("T3_level_B_paired.csv", c(basename(F_SO), basename(F_SG)),
     "Bland-Altman of the mutually matched pairs per zone (paired differences)")
print(lvlB, row.names = FALSE)

ba <- bind_rows(lapply(seq_along(ZONES), function(i) {
  z <- ZONES[i]; x <- pairs[[paste0("so_", z)]]; y <- pairs[[paste0("sg_", z)]]
  k <- is.finite(x) & is.finite(y)
  data.frame(zone = ZLAB[i], mean_t = (x[k] + y[k]) / 2, diff_t = x[k] - y[k])
})) |> mutate(zone = factor(zone, levels = ZLAB))
lo <- ba |> group_by(zone) |> summarise(b = mean(diff_t), s = sd(diff_t), .groups = "drop") |>
  mutate(lo = b - 1.96 * s, hi = b + 1.96 * s)

pB <- ggplot(ba, aes(mean_t, diff_t)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_hline(data = lo, aes(yintercept = b), colour = "grey30") +
  geom_hline(data = lo, aes(yintercept = lo), linetype = "dashed", colour = "grey55") +
  geom_hline(data = lo, aes(yintercept = hi), linetype = "dashed", colour = "grey55") +
  geom_point(alpha = 0.35, size = 1.4, colour = "#5B3E96") +
  facet_wrap(~ zone, nrow = 1) +
  labs(subtitle = "Point: one mutually matched stem; solid line: mean difference; dashed lines: limits of agreement (mean ± 1.96 SD).",
       x = "Mean of both methods (degrees)",
       y = "Segmentation-free − pre-segmented (degrees)") +
  theme_thesis
sv(pB, "F2_bland_altman_methods.png", 11, 4.2)
note("F2_bland_altman_methods.png", "T3b_matched_pairs.csv",
     "Bland-Altman per zone on the mutually matched pairs")

# =============================================================================
# 4  LEVEL C — ACCURACY AGAINST THE FIELD
# =============================================================================
cat("\n--- Level C: field validation ---\n")
# Vollstaendige Feldreferenz, unabhaengig von den Treffern einer Methode.
# Identische Excel-Spalten und Neigungsformel wie phase2d_stem_only_ransac.R.
field_raw <- readxl::read_excel(F_FLD, sheet = FIELD_SHEET,
                              skip = FIELD_EXCEL_SKIP, col_names = FALSE)
fld <- field_raw |>
  select(field_id = 1, h_cm = 2, v_cm = 3) |>
  mutate(across(everything(), ~ suppressWarnings(as.numeric(.)))) |>
  filter(!is.na(field_id), !is.na(h_cm), !is.na(v_cm)) |>
  mutate(field_id = as.integer(field_id), tilt_field = atan(h_cm / v_cm) * 180 / pi) |>
  select(field_id, tilt_field) |> distinct() |> filter(is.finite(tilt_field))
if (anyDuplicated(fld$field_id)) stop("Widerspruechliche Feldneigung je Feldbaum-ID")

g  <- read.csv(F_GNSS)
gn <- data.frame(field_id = as.integer(rownames(g)),
                 E = suppressWarnings(as.numeric(g$Name)),
                 N = suppressWarnings(as.numeric(g$Easting)))
gn <- gn[is.finite(gn$E) & is.finite(gn$N), ]
cat(sprintf("  %d GNSS points, %d with a field tilt\n", nrow(gn), nrow(fld)))

match_field <- function(st) {
  st <- st[st$.detected & (is.finite(st$tilt_zone_1m) | is.finite(st$tilt_zone_total)), ]
  D <- sqrt(outer(gn$E, st$easting, "-")^2 + outer(gn$N, st$northing, "-")^2)
  nr <- nrow(D); nc <- ncol(D); BIG <- MAX_MATCH_M * 100
  cost <- D; cost[cost > MAX_MATCH_M] <- BIG
  if (nr > nc) cost <- cbind(cost, matrix(BIG, nr, nr - nc))
  if (nc > nr) cost <- rbind(cost, matrix(BIG, nc - nr, nc))
  a <- as.integer(solve_LSAP(cost))[seq_len(nr)]
  d <- ifelse(a <= nc, D[cbind(seq_len(nr), pmin(a, nc))], Inf)
  k <- which(d <= MAX_MATCH_M)
  out <- data.frame(field_id = gn$field_id[k], dist_m = round(d[k], 3))
  for (z in ZONES) out[[z]] <- st[[z]][a[k]]
  left_join(out, fld, by = "field_id")
}
m_so <- match_field(so); m_sg <- match_field(sg)
write.csv(m_so, file.path(OUT, "T4b_field_matched_stemonly.csv"), row.names = FALSE)
write.csv(m_sg, file.path(OUT, "T4c_field_matched_segmented.csv"), row.names = FALSE)
cat(sprintf("  matched: stem-only %d, segmented %d\n", nrow(m_so), nrow(m_sg)))

boot_ci <- function(d, n_boot, seed) {
  n <- length(d); if (n < 2) return(c(NA, NA))
  set.seed(seed)
  v <- vapply(seq_len(n_boot), function(b) sqrt(mean(d[sample.int(n, n, TRUE)]^2)),
              numeric(1))
  round(stats::quantile(v, c(0.025, 0.975), names = FALSE, na.rm = TRUE), 3)
}

# common field trees: the only sample on which accuracy is not confounded
common_ids <- intersect(m_so$field_id[is.finite(m_so$tilt_field)],
                        m_sg$field_id[is.finite(m_sg$tilt_field)])
cat(sprintf("  field trees matched by BOTH methods: %d (ids %s)\n",
            length(common_ids), paste(common_ids, collapse = ", ")))

metrics <- function(m, lbl, ids = NULL) {
  if (!is.null(ids)) m <- m[m$field_id %in% ids, ]
  bind_rows(lapply(seq_along(ZONES), function(i) {
    z <- ZONES[i]
    mz <- m
    if (!is.null(ids)) {
      common_zone <- intersect(m_so$field_id[is.finite(m_so[[z]]) & is.finite(m_so$tilt_field)],
                               m_sg$field_id[is.finite(m_sg[[z]]) & is.finite(m_sg$tilt_field)])
      mz <- mz[mz$field_id %in% common_zone,,drop=FALSE]
    }
    d <- mz[[z]] - mz$tilt_field; d <- d[is.finite(d)]
    if (length(d) < 2) return(NULL)
    ci <- boot_ci(d, N_BOOT, SEED + i)
    data.frame(sample = if (is.null(ids)) "own matches" else "common field trees",
               method = lbl, zone = z, zone_label = ZLAB[i], n = length(d),
               rmse = round(sqrt(mean(d^2)), 2),
               rmse_lo = ci[1], rmse_hi = ci[2],
               bias = round(mean(d), 2), mae = round(mean(abs(d)), 2))
  }))
}
lvlC <- bind_rows(
  metrics(m_so, LAB_SO), metrics(m_sg, LAB_SG),
  metrics(m_so, LAB_SO, common_ids), metrics(m_sg, LAB_SG, common_ids))
write.csv(lvlC, file.path(OUT, "T4_level_C_field.csv"), row.names = FALSE)
note("T4_level_C_field.csv",
     c(basename(F_SO), basename(F_SG), basename(F_FLD), basename(F_GNSS)),
     "field metrics with bootstrap CI, once on each method's own matches and once on the common field trees")
print(lvlC[, c("sample","method","zone_label","n","rmse","rmse_lo","rmse_hi","bias")],
      row.names = FALSE)

pC <- ggplot(lvlC, aes(zf(zone), rmse, fill = method)) +
  geom_col(position = position_dodge(0.75), width = 0.66, colour = "white") +
  geom_errorbar(aes(ymin = rmse_lo, ymax = rmse_hi),
                position = position_dodge(0.75), width = 0.18, colour = "grey25") +
  geom_text(aes(label = sprintf("n=%d", n)), position = position_dodge(0.75),
            vjust = -0.4, size = 2.7) +
  facet_wrap(~ sample) +
  scale_fill_manual(values = COL, name = NULL) +
  labs(subtitle = "Bar: root mean square error against the field measurement; whiskers: 95 per cent bootstrap interval. Left panel: each method on the trees it matched. Right panel: only trees matched by both.",
       x = "Height zone", y = "RMSE (degrees)") +
  theme_thesis
sv(pC, "F3_field_rmse_ci.png", 11, 5)
note("F3_field_rmse_ci.png", "T4_level_C_field.csv",
     "field RMSE with CI, both samples, both methods")

# =============================================================================
# MANIFEST
# =============================================================================
mf <- bind_rows(manifest)
write.csv(mf, file.path(OUT, "MANIFEST.csv"), row.names = FALSE)
cat(sprintf("\n%d outputs in %s\n", nrow(mf), OUT))
