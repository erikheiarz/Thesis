library(lidR)
library(dplyr)
library(ggplot2)
library(clue)


source("files/config.R")

if (!exists("P5_ROOT")) P5_ROOT = "outputs/A3_subsampling_6.6/kalibrierflaeche_ausschnitte"
SUB_DIR = file.path(P5_ROOT, "subsampling_variantA")
SEG_DIR = file.path(P5_ROOT, "subsampling_segmented")
if (!exists("OUT_DIR")) OUT_DIR = SEG_DIR
RNGkind(sample.kind = "Rejection")


P5_SCRIPT <- "files/phase5_subsampling_clean_en.R"
HOLEN <- c("empty_stem_df", "dist_to_line", "detect_dominant_line", "refine_axis_lm",
           "fit_cylinder_radius", "fit_zone", "STEM_PARAMS", "match_tilt", "safe_mean",
           "PARAM_GRID", "GRID_FRACTIONS", "GRID_SEEDS", "OAT_METHOD")
ist_zuweisung <- function(x) is.call(x) && identical(x[[1]], as.name("<-")) && is.symbol(x[[2]])

for (.x in parse(P5_SCRIPT, keep.source = FALSE)) {
  if (ist_zuweisung(.x) && as.character(.x[[2]]) %in% HOLEN) eval(.x, globalenv())
  if (is.call(.x) && identical(.x[[1]], as.name("if")) &&
      identical(.x[[2]], as.name("RUN_SEGMENTED"))) {
    for (.s in as.list(.x[[3]])[-1]) {
      eval(.s, globalenv())
      if (ist_zuweisung(.s) && identical(as.character(.s[[2]]), "seg_detect")) break
    }
  }
}
fehlt <- setdiff(c(HOLEN, "SEG_PARAMS", "seg_detect"), ls(globalenv()))
if (length(fehlt)) stop("Nicht im Hauptskript gefunden: ", paste(fehlt, collapse = ", "))

ref6_seg <- read.csv(file.path(SEG_DIR, sprintf("nlas_%s_f100_b01_stems_seg.csv", OAT_METHOD)))   # ABWEICHUNG 1
if (nrow(ref6_seg) == 0L) stop("OAT (vorsegmentiert): Referenz ohne Staemme.")
cat(sprintf("  Referenz (volle Dichte, SEG_PARAMS): %d Staemme\n", nrow(ref6_seg)))

.seg_code <- paste(deparse(seg_detect), collapse = "\n")
OAT_PARAMS_SEG <- Filter(function(p) grepl(paste0("params$", p), .seg_code, fixed = TRUE),   # ABWEICHUNG 2
                         names(PARAM_GRID))

PARAM_GRID_SEG <- lapply(setNames(OAT_PARAMS_SEG, OAT_PARAMS_SEG), function(p)              # ABWEICHUNG 3
  sort(unique(c(PARAM_GRID[[p]], SEG_PARAMS[[p]]))))

cat(sprintf("  OAT-Kriterien: %s | nicht abgefragt: %s\n",
            paste(sprintf("%s (%s)", names(PARAM_GRID_SEG),
                          sapply(PARAM_GRID_SEG, paste, collapse = ", ")), collapse = "; "),
            paste(setdiff(names(PARAM_GRID), OAT_PARAMS_SEG), collapse = ", ")))

oat_seg <- list()
for (pname in names(PARAM_GRID_SEG)) {           # ABWEICHUNG 2
  for (pval in PARAM_GRID_SEG[[pname]]) {        # ABWEICHUNG 3
    p <- SEG_PARAMS                              # ABWEICHUNG 4
    p[[pname]] <- pval
    
    for (frac in GRID_FRACTIONS) {
      for (b in seq_len(GRID_SEEDS)) {
        f <- file.path(SUB_DIR, sprintf("nlas_%s_f%03.0f_b%02d.laz", OAT_METHOD, 100 * frac, b))
        if (!file.exists(f)) next
        
        res <- seg_detect(readLAS(f), p)         # ABWEICHUNG 5
        m <- match_tilt(res, ref6_seg)           # ABWEICHUNG 1
        dt <- m$tilt_sub - m$tilt_ref
        dt <- dt[is.finite(dt)]
        
        oat_seg[[length(oat_seg) + 1L]] <- data.frame(
          param = pname,
          value = pval,
          fraction = frac,
          seed = b,
          detect_rate = if (nrow(ref6_seg) > 0) nrow(m) / nrow(ref6_seg) else NA_real_,
          rmse = if (length(dt)) sqrt(mean(dt^2)) else NA_real_
        )
      }
    }
  }
  cat(sprintf("  OAT (vorsegmentiert) %-16s finished\n", pname))
}

oat_df_seg <- bind_rows(oat_seg)
write.csv(oat_df_seg, file.path(OUT_DIR, "oat_runs.csv"), row.names = FALSE)      # ABWEICHUNG 6

oat_sum_seg <- oat_df_seg |>
  group_by(param, value, fraction) |>
  summarise(
    detect_rate = round(mean(detect_rate), 3),
    rmse_mean = round(safe_mean(rmse), 3),
    .groups = "drop"
  )

write.csv(oat_sum_seg, file.path(OUT_DIR, "oat_summary.csv"), row.names = FALSE)  # ABWEICHUNG 6

p_oat_rmse_seg <- ggplot(oat_sum_seg, aes(fraction, rmse_mean, colour = factor(value))) +
  geom_line() +
  geom_point(size = 2) +
  facet_wrap(~ param, scales = "free_y") +
  scale_x_continuous(labels = scales::percent) +
  labs(
    title = sprintf("OAT pre-segmented: RMSE vs. Density by Parameter Value (%s)", OAT_METHOD),
    x = "Density",
    y = "Tilt RMSE (deg)",
    colour = "Value"
  ) +
  theme_minimal(base_size = 11)

ggsave(file.path(OUT_DIR, "oat_rmse.png"), p_oat_rmse_seg, width = 10, height = 7, dpi = 150)        # ABWEICHUNG 6

p_oat_det_seg <- ggplot(oat_sum_seg, aes(fraction, detect_rate, colour = factor(value))) +
  geom_line() +
  geom_point(size = 2) +
  facet_wrap(~ param) +
  scale_x_continuous(labels = scales::percent) +
  scale_y_continuous(labels = scales::percent) +
  labs(
    title = sprintf("OAT pre-segmented: Detection Rate vs. Density by Parameter Value (%s)", OAT_METHOD),
    x = "Density",
    y = "Detection rate",
    colour = "Value"
  ) +
  theme_minimal(base_size = 11)

ggsave(file.path(OUT_DIR, "oat_detectrate.png"), p_oat_det_seg, width = 10, height = 7, dpi = 150)  # ABWEICHUNG 6

message(sprintf("[OAT vorsegmentiert] fertig. Ergebnisse in: %s", OUT_DIR))
