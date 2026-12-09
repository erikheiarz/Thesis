# Studienauswahl 27.10.2026: nur Datenpfade, keine Aenderung der Fits.
source("files_production/study_20261027/plan.R")
if (study_enabled()) {
  if (!exists("PATH_OVERRIDE")) PATH_OVERRIDE <- list()
  PATH_OVERRIDE$out_stem_only <- study_active_b_dir()
  PATH_OVERRIDE$seg_las <- study_active_a_seg()
}
# =============================================================================
# T0b: AUSSCHLUSSGRUENDE DER KRONEN OHNE ACHSE, METHODE A, GITTEROPTIMUM
# -----------------------------------------------------------------------------
# Zaehlt die Spalte reason von tree_tilt_results_gridoptimum_harmonised.csv
# (phase3_tilt_gridoptimum.R). Die Tabelle steht in Kapitel 6.3; im Original
# lag sie ohne erzeugendes Skript vor. Am Stand vom 03.09.2026 byte-gleich zur
# vorhandenen Datei.
#
# Aufruf aus dem Projektwurzelverzeichnis project:
#     Rscript files_production/make_rejection_reasons.R
# =============================================================================
F_RES <- study_path("outputs_production/B03_detektion/tree_tilt/gridoptimum/tree_tilt_results_gridoptimum_harmonised.csv")
F_OPT <- "files_production/phase3_tilt_gridoptimum.R"
if (!exists("OUT")) OUT <- study_path("outputs_production/B04_methodenvergleich_6.4/chapter_method_comparison/gridoptimum")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

opt <- new.env()
for (x in parse(F_OPT, keep.source = FALSE))
  if (is.call(x) && identical(x[[1]], as.name("<-")) && is.symbol(x[[2]]) && as.character(x[[2]]) == "OPT_MIN")
    eval(x, opt)
gap <- as.numeric(sub(".*seg\\.max_z_gap = ([0-9.]+).*", "\\1",
                      grep("seg\\.max_z_gap = ", readLines(F_OPT, warn = FALSE), value = TRUE)[1]))

if(identical(Sys.getenv("STUDY_VARIANT_REPORT"),"1")) opt$OPT_MIN <- variant_selected("A")$min_stem_points

lab <- c(z_gap_too_large       = sprintf("Vertical gap in the stem band wider than %g m", gap),
         too_few_stem_pts      = sprintf("Fewer than %d points within the stem tolerance", opt$OPT_MIN),
         too_few_total_pts     = sprintf("Fewer than %d points in the crown", opt$OPT_MIN),
         insufficient_band_pts = "Too few points in the base or top band")

r <- read.csv(F_RES)
grund <- r$reason[!is.na(r$reason)]
if (length(setdiff(unique(grund), names(lab))))
  stop("unbekannter Ausschlussgrund: ", paste(setdiff(unique(grund), names(lab)), collapse = ", "), call. = FALSE)
n <- sort(table(factor(grund, levels = names(lab))), decreasing = TRUE)

tab <- data.frame(`Rejection criterion` = c(unname(lab[names(n)]), "Axis obtained"),
                  Crowns = c(as.integer(n), sum(is.na(r$reason))),
                  `Share of rejections (%)` = c(sprintf("%.1f", 100 * as.integer(n) / sum(n)), "-"),
                  check.names = FALSE)
write.csv(tab, file.path(OUT, "T0b_rejection_reasons.csv"), row.names = FALSE)
print(tab, row.names = FALSE)
