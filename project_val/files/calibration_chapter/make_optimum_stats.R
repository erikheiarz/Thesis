# =============================================================================
# ALLE KENNZAHLEN DES KAPITELS AUF DER OPTIMUM-KONFIGURATION
# -----------------------------------------------------------------------------
# Das angeglichene Parametergitter belegt fuer die vorsegmentierte Methode als
# beste Einstellung der Bewertungszone 0-1 m:
#
#   Inlier-Toleranz 0.05 m | Stammabschnitt 6 m | Mindestpunktzahl 50
#   -> 16 Kronen mit Achse, RMSE 3.79 Grad gegen die Feldmessung
#
# Das Ergebniskapitel soll durchgehend auf dieser Einstellung stehen, nicht auf
# der Produktionskonfiguration (Toleranz 0.03 m, min_pts 30, keine Kappung).
# Dieses Skript rechnet deshalb alle davon abhaengigen Groessen neu:
#
#   A  Gueteziffern je Hoehenzone gegen die Feldmessung, mit Rangkorrelation
#   B  der Vergleich Baum fuer Baum
#   C  die Blocktabelle Detektion / Verteilung / Feldabgleich, Spalte
#      "vorsegmentiert" auf dem Optimum, Spalte "segmentierungsfrei"
#      unveraendert - deren Produktionslauf IST bereits ihr Gitteroptimum
#   D  der gepaarte Methodenvergleich, neu gematcht
#
# Unveraendert bleiben die Kronenbelegung (haengt nur an der Segmentierung) und
# alle segmentierungsfreien Groessen.
#
# Quelle der Optimum-Achsen ist res_presegmented_optimum.csv aus
# render_optimum_presegmented.R. NUR LESEN, eigene Dateinamen.
#
# Aufruf aus dem Projektwurzelverzeichnis project_val:
#     source("files/calibration_chapter/make_optimum_stats.R")
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(clue) })

OUT_DIR <- "outputs/A2_detektion_parametertest_6.2/detection_overview"
OPT_CSV <- file.path(OUT_DIR, "res_presegmented_optimum.csv")
# FIX: die segmentierungsfreie Seite stand auf dem Produktionslauf mit der
# Annahmeschwelle 80 (29 Staemme). Tabelle 1 belegt aber 50, also 31 Staemme.
STM_CSV <- "outputs/A2_detektion_parametertest_6.2/detection_overview/res_segfree_optimum.csv"
VAL_STM <- "outputs/A2_detektion_parametertest_6.2/stem_only/validation_metrics_stemonly.csv"
MLI     <- "outputs/A2_detektion_parametertest_6.2/field_validation/matched_li2012_vs_field.csv"
MST     <- "outputs/A2_detektion_parametertest_6.2/stem_only/matched_stemonly_vs_field.csv"
for (f in c(OPT_CSV, STM_CSV, VAL_STM, MLI, MST))
  if (!file.exists(f)) stop("Datei fehlt: ", f, call. = FALSE)

OPT <- local({ e <- new.env(); for (x in parse("files/calibration_chapter/render_optimum_presegmented.R", keep.source = FALSE)) if (is.call(x) && identical(x[[1]], as.name("<-")) && is.symbol(x[[2]]) && as.character(x[[2]]) %in% c("OPT_TOL", "OPT_ZMAX", "OPT_MIN")) eval(x, e); as.list(e) })
OPT_LAB <- sprintf("tolerance %.2f m, section %g m, minimum %d points", OPT$OPT_TOL, OPT$OPT_ZMAX, OPT$OPT_MIN)
CMP_MAX_DIST <- 2.0        # wie in phase2d_stem_only_ransac.R Zeile 536

opt <- read.csv(OPT_CSV)
stm <- read.csv(STM_CSV)
# Die alte Gueteziffern-Datei gehoert zum 29-Staemme-Lauf und wird nicht mehr
# gelesen. Die Kennzahlen werden fuer den 31-Staemme-Lauf hier neu bestimmt,
# mit derselben Zuordnungsregel wie im Ursprungsskript: Hungarian ueber die
# Stammbasen, gueltig bis CMP_MAX_DIST.
mli <- read.csv(MLI); mli <- mli[is.finite(mli$tilt_field), ]
mst <- read.csv(MST)
# FIX: easting/northing in den Matching-Dateien ist der MODELLIERTE Stammfuss,
# nicht die GNSS-Position - dist_m ist deren Abstand. Fuer den Abstand der
# Optimum-Achsen zur Feldposition muss die GNSS-Datei selbst gelesen werden.
gn <- read.csv("data/GNSS/DT_s2/s2_DT_names.csv")
mli$gx <- gn$Easting[match(mli$field_id, gn$Name)]
mli$gy <- gn$Northing[match(mli$field_id, gn$Name)]

f1 <- function(x) sprintf("%.1f", x); f2 <- function(x) sprintf("%.2f", x)

ZL <- c(zone_1m = "0-1 m", zone_2m = "0-2 m", zone_5m = "0-5 m")

# --- Segmentierungsfreie Feldvalidierung, 31 Staemme --------------------------
gn0 <- read.csv("data/GNSS/DT_s2/s2_DT_names.csv")
fld <- data.frame(field_id = mst$field_id, tilt_field = mst$tilt_field,
                  gx = gn0$Easting[match(mst$field_id, gn0$Name)],
                  gy = gn0$Northing[match(mst$field_id, gn0$Name)])
cst <- outer(seq_len(nrow(fld)), seq_len(nrow(stm)),
             Vectorize(function(i, j) sqrt((fld$gx[i] - stm$easting[j])^2 +
                                           (fld$gy[i] - stm$northing[j])^2)))
if (ncol(cst) < nrow(cst)) cst <- cbind(cst, matrix(1e4, nrow(cst), nrow(cst) - ncol(cst)))
asg <- as.integer(solve_LSAP(cst))[seq_len(nrow(fld))]
fld$dist <- cst[cbind(seq_len(nrow(fld)), asg)]
fld$stem <- ifelse(fld$dist <= CMP_MAX_DIST, asg, NA_integer_)
fld <- fld[is.finite(fld$tilt_field) & !is.na(fld$stem), ]
cat(sprintf("segmentierungsfrei: %d Feldbaeume gematcht, Abstand %.2f-%.2f m\n",
            nrow(fld), min(fld$dist), max(fld$dist)))

vt <- do.call(rbind, lapply(names(ZL), function(z) {
  lid <- stm[[paste0("tilt_", z)]][fld$stem]
  ok <- is.finite(lid); dv <- lid[ok] - fld$tilt_field[ok]
  data.frame(zone = paste0("tilt_", z), n = sum(ok), rmse = sqrt(mean(dv^2)),
             bias = mean(dv), mae = mean(abs(dv)),
             spearman_r = suppressWarnings(cor(lid[ok], fld$tilt_field[ok],
                                               method = "spearman")))
}))
# Kontrolle gegen das Gitter: die 0-1-m-Zone muss 4.377 Grad ergeben.
cat(sprintf("Kontrolle RMSE 0-1 m: %.3f Grad (Gitter: 4.377) -> %s\n",
            vt$rmse[1], if (abs(vt$rmse[1] - 4.377) < 0.01) "reproduziert" else "PRUEFEN"))

# --- A. Gueteziffern je Zone -------------------------------------------------
# Die Zuordnung Feldbaum -> treeID stammt aus der Segmentierung und aendert sich
# mit den RANSAC-Parametern nicht; nur die Neigungswerte sind neu.
A <- do.call(rbind, lapply(names(ZL), function(z) {
  lid <- opt[[paste0("tilt_", z)]][match(mli$treeID, opt$treeID)]
  ok <- is.finite(lid); dv <- lid[ok] - mli$tilt_field[ok]
  data.frame(`Height zone` = unname(ZL[z]), `Field trees` = sum(ok),
             `RMSE (deg)` = f2(sqrt(mean(dv^2))), `Bias (deg)` = f2(mean(dv)),
             `MAE (deg)`  = f2(mean(abs(dv))),
             `Spearman r` = f2(suppressWarnings(
                cor(lid[ok], mli$tilt_field[ok], method = "spearman"))),
             check.names = FALSE)
}))
write.csv(A, file.path(OUT_DIR, "T_optimum_by_zone.csv"), row.names = FALSE)
cat("A) Gueteziffern je Zone (Optimum):\n"); print(A, row.names = FALSE)

# --- B. Baum fuer Baum -------------------------------------------------------
o <- mli[order(-mli$tilt_field), ]
i <- match(o$treeID, opt$treeID)
B <- data.frame(
  `Field tree`            = o$field_id,
  `Measured tilt (deg)`   = f1(o$tilt_field),
  `Stem-base offset (m)`  = f2(sqrt((opt$x0[i] - o$gx)^2 + (opt$y0[i] - o$gy)^2)),
  `Modelled 0-1 m (deg)`  = f1(opt$tilt_zone_1m[i]),
  `Deviation 0-1 m (deg)` = sprintf("%+.1f", opt$tilt_zone_1m[i] - o$tilt_field),
  `Modelled 0-5 m (deg)`  = f1(opt$tilt_zone_5m[i]),
  `Deviation 0-5 m (deg)` = sprintf("%+.1f", opt$tilt_zone_5m[i] - o$tilt_field),
  check.names = FALSE)
write.csv(B, file.path(OUT_DIR, "T_optimum_by_tree.csv"), row.names = FALSE)

Bs <- local({
  o <- fld[order(-fld$tilt_field), ]
  data.frame(`Field tree` = o$field_id, `Measured tilt (deg)` = f1(o$tilt_field),
             `Stem-base offset (m)` = f2(o$dist),
             `Modelled 0-1 m (deg)` = f1(stm$tilt_zone_1m[o$stem]),
             `Deviation 0-1 m (deg)` = sprintf("%+.1f", stm$tilt_zone_1m[o$stem] - o$tilt_field),
             `Modelled 0-5 m (deg)` = f1(stm$tilt_zone_5m[o$stem]),
             `Deviation 0-5 m (deg)` = sprintf("%+.1f", stm$tilt_zone_5m[o$stem] - o$tilt_field),
             check.names = FALSE)
})
write.csv(Bs, file.path(OUT_DIR, "T_segfree_optimum_by_tree.csv"), row.names = FALSE)
As <- data.frame(`Height zone` = unname(ZL), `Field trees` = vt$n,
                 `RMSE (deg)` = f2(vt$rmse), `Bias (deg)` = f2(vt$bias),
                 `MAE (deg)` = f2(vt$mae), `Spearman r` = f2(vt$spearman_r),
                 check.names = FALSE)
write.csv(As, file.path(OUT_DIR, "T_segfree_optimum_by_zone.csv"), row.names = FALSE)
cat("\nsegmentierungsfrei je Zone:\n"); print(As, row.names = FALSE)
cat("\nB) Baum fuer Baum:\n"); print(B, row.names = FALSE)

# --- D. gepaarter Methodenvergleich, neu gematcht -----------------------------
a <- opt[is.finite(opt$tilt_zone_1m), ]
b <- stm[is.finite(stm$tilt_zone_1m), ]
cost <- outer(seq_len(nrow(a)), seq_len(nrow(b)),
              Vectorize(function(i, j) sqrt((a$x0[i] - b$easting[j])^2 +
                                            (a$y0[i] - b$northing[j])^2)))
if (nrow(a) < nrow(b)) cost <- cbind(cost, matrix(CMP_MAX_DIST * 100,
                                                  nrow(a), nrow(b) - nrow(a)))
asgn <- as.integer(solve_LSAP(cost))[seq_len(nrow(a))]
dxy  <- sqrt((a$x0 - b$easting[asgn])^2 + (a$y0 - b$northing[asgn])^2)
ok   <- is.finite(dxy) & dxy <= CMP_MAX_DIST
# Vorzeichenkonvention wie in compare_li2012_vs_stemonly_stats.csv:
# segmentierungsfrei minus vorsegmentiert.
d <- b$tilt_zone_total[asgn[ok]] - a$tilt_zone_total[ok]
n <- sum(ok); se <- sd(d) / sqrt(n); tc <- qt(0.975, n - 1)
tt <- t.test(b$tilt_zone_total[asgn[ok]], a$tilt_zone_total[ok], paired = TRUE)
D <- data.frame(
  n = n, bias = mean(d), ci_lo = mean(d) - tc * se, ci_hi = mean(d) + tc * se,
  loa_lo = mean(d) - 1.96 * sd(d), loa_hi = mean(d) + 1.96 * sd(d),
  rmse = sqrt(mean(d^2)), pearson_r = cor(b$tilt_zone_total[asgn[ok]], a$tilt_zone_total[ok]),
  p_ttest = tt$p.value)
write.csv(D, file.path(OUT_DIR, "T_optimum_method_agreement.csv"), row.names = FALSE)
cat(sprintf("\nD) gepaart: n = %d | Differenz %+.2f (%.2f bis %.2f) | LoA %.2f bis %.2f | RMSE %.2f | r %+.2f | p %.3f\n",
            D$n, D$bias, D$ci_lo, D$ci_hi, D$loa_lo, D$loa_hi, D$rmse, D$pearson_r, D$p_ttest))

# --- C. Blocktabelle ---------------------------------------------------------
ta <- opt$tilt_zone_total[is.finite(opt$tilt_zone_total)]
tb <- stm$tilt_zone_total[is.finite(stm$tilt_zone_total)]
row <- function(bl, gr, va, vb) data.frame(block = bl, groesse = gr,
  presegmented = va, segmentation_free = vb, stringsAsFactors = FALSE)
VCOL <- c(`RMSE (deg)` = "rmse", `Bias (deg)` = "bias",
          `MAE (deg)` = "mae", `Spearman r` = "spearman_r")
zr <- function(lab, z, key) {
  ga <- A[A$`Height zone` == unname(ZL[z]), key]
  gb <- vt[vt$zone == paste0("tilt_", z), VCOL[[key]]]
  stopifnot(length(ga) == 1L, length(gb) == 1L)
  row("Agreement with the field measurement", lab, ga, f2(gb))
}
tab <- rbind(
  row("Detection", "Crowns or stems with a fitted axis",
      as.character(nrow(opt)), as.character(nrow(stm))),
  row("Tilt of the detected stems (deg)", "Mean", f1(mean(ta)), f1(mean(tb))),
  row("Tilt of the detected stems (deg)", "SD", f1(sd(ta)), f1(sd(tb))),
  row("Tilt of the detected stems (deg)", "Median", f1(median(ta)), f1(median(tb))),
  row("Tilt of the detected stems (deg)", "Interquartile range",
      sprintf("%.1f-%.1f", quantile(ta,.25), quantile(ta,.75)),
      sprintf("%.1f-%.1f", quantile(tb,.25), quantile(tb,.75))),
  row("Tilt of the detected stems (deg)", "Range",
      sprintf("%.1f-%.1f", min(ta), max(ta)), sprintf("%.1f-%.1f", min(tb), max(tb))),
  row("Agreement with the field measurement", "Stem-base offset from GNSS, mean (m)",
      f2(mean(as.numeric(B$`Stem-base offset (m)`))), f2(mean(fld$dist))),
  row("Agreement with the field measurement", "Stems matched to a field tree",
      as.character(A$`Field trees`[1]), as.character(vt$n[1])),
  zr("RMSE, zone 0-1 m", "zone_1m", "RMSE (deg)"),
  zr("RMSE, zone 0-2 m", "zone_2m", "RMSE (deg)"),
  zr("RMSE, zone 0-5 m", "zone_5m", "RMSE (deg)"),
  zr("Bias, zone 0-5 m", "zone_5m", "Bias (deg)"),
  zr("MAE, zone 0-5 m",  "zone_5m", "MAE (deg)"),
  zr("Spearman r, zone 0-5 m", "zone_5m", "Spearman r"))
pair <- rbind(
  row("Agreement between the two strategies", "Stems spatially matched", as.character(D$n), NA),
  row("Agreement between the two strategies", "Mean difference (deg, 95 % CI)",
      sprintf("%.2f (%.2f to %.2f)", D$bias, D$ci_lo, D$ci_hi), NA),
  row("Agreement between the two strategies", "Limits of agreement (deg)",
      sprintf("%.2f to %.2f", D$loa_lo, D$loa_hi), NA),
  row("Agreement between the two strategies", "RMSE (deg)", f2(D$rmse), NA),
  row("Agreement between the two strategies", "Pearson r", f2(D$pearson_r), NA),
  row("Agreement between the two strategies", "p (paired t-test)", f2(D$p_ttest), NA))
write.csv(rbind(tab, pair), file.path(OUT_DIR, "T_optimum_overview_stats.csv"),
          row.names = FALSE)

cat(sprintf("\nOptimum (%s): %d Kronen | Neigung Mittel %.1f, Median %.1f, Spanne %.1f-%.1f Grad\n",
            OPT_LAB, nrow(opt), mean(ta), median(ta), min(ta), max(ta)))
cat(sprintf("[fertig] %s/T_optimum_{by_zone,by_tree,method_agreement,overview_stats}.csv\n", OUT_DIR))
