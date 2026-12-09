# =============================================================================
# MIRROR THE STEM-ONLY VALIDATION OUTPUTS FOR THE PRE-SEGMENTED METHOD
# -----------------------------------------------------------------------------
# WHY THIS EXISTS
#   The stem-only path writes two files that make its field validation fully
#   traceable:
#       stem_only/matched_stemonly_vs_field.csv    (the matched pairs)
#       stem_only/validation_metrics_stemonly.csv  (metrics incl. Spearman)
#   The pre-segmented path writes neither. It saves only matched_manual.csv (the
#   MANUAL assignment) plus aggregated metrics in matching_method_comparison.csv
#   and segmentation_comparison.csv. The Hungarian pairs -- the ones the reported
#   RMSE of 4.05 deg is based on -- are nowhere on disk.
#
#   That asymmetry makes the two methods impossible to compare figure by figure,
#   and it hides an important fact: the Hungarian assignment keeps 4 of 5 field
#   trees while the manual assignment keeps 5, and the RMSE differs by a factor
#   of six between them (4.05 vs 23.73 deg in the 0-1 m zone).
#
# WHAT IT DOES
#   Reconstructs the Hungarian matching from the artefacts already on disk --
#   the full li2012 stem table and the GNSS reference points -- and writes the
#   two missing mirror files. Nothing is re-fitted: stem axes and tilts are read
#   as computed by tree_tilt_RANSAC_Cylinder_val.R.
#
#   The reconstruction is VERIFIED against the aggregated metrics the pipeline
#   already reported. If it cannot reproduce them, it says so instead of writing
#   files that look authoritative.
#
# USAGE
#   setwd("C:/Users/erikh/OneDrive/Dokumente/project_val")
#   source("files/reconstruct_li2012_field_matching.R")
# =============================================================================

suppressPackageStartupMessages({ library(dplyr); library(clue) })

if (exists("SQUARE_AOI") && isTRUE(SQUARE_AOI))
  stop("Small calibration area only. Unset SQUARE_AOI.")

if (!exists("PATH")) source("files/config.R")

DIR_VAL <- "outputs/A2_detektion_parametertest_6.2/field_validation"
STEMS   <- "outputs/A2_detektion_parametertest_6.2/tree_tilt_results_RANSAC_li2012.csv"
ZONES   <- c("tilt_zone_1m", "tilt_zone_2m", "tilt_zone_5m", "tilt_zone_total")
MAX_D   <- if (exists("MAX_MATCH_DIST_M")) MAX_MATCH_DIST_M else 2.0

cat("=== Reconstructing the Hungarian field matching for Li2012 ===\n")
cat(sprintf("  matching tolerance: %.1f m\n", MAX_D))

# --- stems ------------------------------------------------------------------
st <- read.csv(STEMS, stringsAsFactors = FALSE)
st <- st[is.finite(st$easting) & is.finite(st$northing) &
         is.finite(st$tilt_zone_1m), ]
cat(sprintf("  li2012 stems with a valid axis: %d\n", nrow(st)))

# --- GNSS reference ---------------------------------------------------------
# s2_DT.csv carries a trailing comma on every data row, so read.csv consumes the
# first field as row names and every column shifts by one: $Name holds easting,
# $Easting holds northing. config.R relies on the same behaviour.
g <- read.csv(PATH$gnss_csv)
gn <- data.frame(field_id = as.integer(rownames(g)),
                 E = suppressWarnings(as.numeric(g$Name)),
                 N = suppressWarnings(as.numeric(g$Easting)))
gn <- gn[is.finite(gn$E) & is.finite(gn$N), ]
cat(sprintf("  GNSS reference points: %d\n", nrow(gn)))

# --- field tilt -------------------------------------------------------------
# FIX: die Feldneigungen wurden urspruenglich aus matched_manual.csv gezogen.
# Diese Datei ist nicht stabil -- der val-Lauf vom 19.08. hat sie mit nur EINER
# Zeile ueberschrieben (vorher fuenf), waehrend die aggregierten Kennzahlen im
# selben Lauf weiterhin n = 5 ausweisen. Die Feldwerte selbst sind davon nicht
# betroffen: h_cm/v_cm/tilt_field sind MESSWERTE und damit unabhaengig davon,
# welche Detektionsmethode einen Baum gematcht hat.
# Bevorzugt wird deshalb matched_stemonly_vs_field.csv (fuehrt alle Feldbaeume),
# mit matched_manual.csv als Rueckfallebene.
.read_field <- function(p) {
  if (!file.exists(p)) return(NULL)
  d <- read.csv(p, stringsAsFactors = FALSE)
  if (!all(c("field_id", "tilt_field") %in% names(d))) return(NULL)
  d <- d[, intersect(c("field_id", "h_cm", "v_cm", "azimuth_field", "tilt_field"),
                     names(d)), drop = FALSE]
  unique(d[is.finite(d$tilt_field), , drop = FALSE])
}
fld <- .read_field(file.path(dirname(DIR_VAL), "stem_only",
                             "matched_stemonly_vs_field.csv"))
src_lbl <- "matched_stemonly_vs_field.csv"
if (is.null(fld) || nrow(fld) < 2) {
  fld <- .read_field(file.path(DIR_VAL, "matched_manual.csv"))
  src_lbl <- "matched_manual.csv (Rueckfall)"
}
if (is.null(fld) || nrow(fld) < 2)
  stop("Keine Feldneigungen gefunden -- weder in matched_stemonly_vs_field.csv ",
       "noch in matched_manual.csv.")
cat(sprintf("  field trees with a tilt measurement: %d (Quelle: %s)\n\n",
            nrow(fld), src_lbl))

# --- bijective Hungarian assignment ----------------------------------------
D <- sqrt(outer(gn$E, st$easting, "-")^2 + outer(gn$N, st$northing, "-")^2)
nr <- nrow(D); nc <- ncol(D); BIG <- MAX_D * 100
cost <- D
cost[cost > MAX_D] <- BIG
if (nr > nc) cost <- cbind(cost, matrix(BIG, nr, nr - nc))
if (nc > nr) cost <- rbind(cost, matrix(BIG, nc - nr, nc))

a  <- as.integer(solve_LSAP(cost))[seq_len(nr)]
dd <- ifelse(a <= nc, D[cbind(seq_len(nr), pmin(a, nc))], Inf)
ok <- which(dd <= MAX_D)

matched <- data.frame(field_id = gn$field_id[ok],
                      treeID   = st$treeID[a[ok]],
                      dist_m   = round(dd[ok], 3)) |>
  left_join(fld, by = "field_id") |>
  left_join(st |> select(treeID, easting, northing, all_of(ZONES),
                         starts_with("azimuth_zone")), by = "treeID")

cat(sprintf("Matched %d of %d GNSS points within %.1f m\n",
            nrow(matched), nrow(gn), MAX_D))
print(matched[, c("field_id", "treeID", "dist_m", "tilt_field", ZONES)],
      row.names = FALSE)

# --- metrics ----------------------------------------------------------------
metrics <- bind_rows(lapply(ZONES, function(z) {
  d <- matched[[z]] - matched$tilt_field
  keep <- is.finite(d)
  if (sum(keep) < 2) return(NULL)
  d <- d[keep]
  data.frame(zone = z, n = length(d),
             rmse = round(sqrt(mean(d^2)), 3),
             bias = round(mean(d), 3),
             mae  = round(mean(abs(d)), 3),
             spearman_r = round(suppressWarnings(cor(
               matched[[z]][keep], matched$tilt_field[keep],
               method = "spearman")), 3))
}))

cat("\n--- Reconstructed metrics ---\n")
print(metrics, row.names = FALSE)

# --- verification against what the pipeline already reported ----------------
ref <- read.csv(file.path(DIR_VAL, "matching_method_comparison.csv"),
                stringsAsFactors = FALSE)
ref <- ref[ref$method == "hungarian", ]
# FIX: the two tables label zones differently -- this file writes
# "tilt_zone_1m", matching_method_comparison.csv writes "zone_1m". Joining on
# the raw strings silently produced zero rows, so the verification reported
# "no overlapping zones" while the numbers actually agreed.
chk <- metrics |>
  mutate(zone_key = sub("^tilt_", "", zone)) |>
  inner_join(ref |> transmute(zone_key = sub("^tilt_", "", zone),
                              n_ref = n, rmse_ref = rmse),
             by = "zone_key")

cat("\n--- Verification against matching_method_comparison.csv (hungarian) ---\n")
if (!nrow(chk)) {
  cat("  no overlapping zones -- cannot verify\n")
  ok_all <- FALSE
} else {
  chk$d_rmse <- round(chk$rmse - chk$rmse_ref, 3)
  print(chk[, c("zone", "n", "n_ref", "rmse", "rmse_ref", "d_rmse")],
        row.names = FALSE)
  ok_all <- all(chk$n == chk$n_ref) && all(abs(chk$d_rmse) < 0.05)
  cat(sprintf("\n  %s\n", if (ok_all)
    "MATCH: the reconstruction reproduces the reported Hungarian metrics." else
    "MISMATCH: reconstruction differs from the reported metrics."))
}

# --- write mirror files -----------------------------------------------------
if (ok_all) {
  f1 <- file.path(DIR_VAL, "matched_li2012_vs_field.csv")
  f2 <- file.path(DIR_VAL, "validation_metrics_li2012.csv")
  write.csv(matched, f1, row.names = FALSE)
  write.csv(metrics, f2, row.names = FALSE)
  cat(sprintf("\nWritten:\n  %s\n  %s\n", f1, f2))
} else {
  cat("\nNothing written. Resolve the mismatch before using these numbers.\n")
  cat("Most likely causes: a different matching tolerance, a different stem\n")
  cat("table, or a filter applied in the val script that is not reproduced here.\n")
}
