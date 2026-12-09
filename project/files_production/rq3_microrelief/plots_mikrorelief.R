# =============================================================================
# MIKRORELIEF (RQ3) — ALLE ABBILDUNGEN DES KAPITELS
# -----------------------------------------------------------------------------
# Ein Skript fuer alle Publikationsabbildungen des Mikroreliefkapitels. Die
# Analyseskripte rechnen und schreiben Ergebnisdateien; dieses Skript liest nur
# diese Dateien und zeichnet. Jede Abbildung steht in einem eigenen,
# abgeschlossenen Block und kann fuer sich gelesen werden.
#
#   F1  Neigung je Positionsklasse         res_terrain_selfcontained.csv, K1
#   F2  Neigungswahrscheinlichkeit         res_terrain_selfcontained.csv, R1
#   F3  Terrainmetriken, Block-Bootstrap   robustness/R4_block_bootstrap.csv
#   F4  Koeffizienten des linearen Modells regression/G1, G2, G3
#   F5  Skalenprofil                       robustness/R2_scale_profiles.csv
#   F6  Richtung und Nullmodell            Stammtabelle, DTM, direction_by_position_null.csv
#   F7  Warum der Vergleichswert nicht 50 % ist   (wie F6)
#   F8  Vorzugsrichtung, aber nicht hangab Stammtabelle, direction_by_position_null.csv
#   F9  Charakteristische Laenge (Variogramm)     S0, S1, S2
#   F10 Feldvergleich                      model_vs_field.csv, V1, V2
#
# Wo eine Abbildung etwas nachrechnet, was sie zeichnet (Logit-Kurve in F2,
# Nullmodell in F6/F7, Rangkorrelationen in F10), wird das Ergebnis gegen die
# Ergebnisdatei des Laufs geprueft; bei Abweichung bricht das Skript ab. Eine
# Abbildung kann damit nie etwas anderes zeigen als das Kapitel berichtet.
#
# Ausgabe je Abbildung (save_pub, pub_theme.R):
#   <RUN_DIR>/publication/F<n>_<name>.{png,pdf,txt}
#
# Aufruf aus dem Projektwurzelverzeichnis project:
#     source("files_production/rq3_microrelief/plots_mikrorelief.R")
# oder als letzte Stufe von run_rq3.R (s6_abbildungen).
#
# Ersetzt die frueheren Einzelskripte make_convexity_null_figure.R,
# make_direction_figure.R und make_field_figure.R sowie die Abbildungsbloecke
# in microrelief_tilt_analysis.R, microrelief_robustness.R,
# microrelief_regression.R und microrelief_scale_evidence.R. Die
# Werkstattabbildungen mit Titel (Kontrolle beim Rechnen) bleiben dort.
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(terra) })

if (!exists("RUN_DIR"))  RUN_DIR  <- "outputs_production/B06_mikrorelief_6.5/microrelief/rq3_chapter"
if (!exists("DTM_PATH")) DTM_PATH <- "outputs_production/B01_gelaende/dtm/dtm_kette.tif"
if (!exists("PUB_OUT"))  PUB_OUT  <- file.path(RUN_DIR, "publication")
if (!exists("WERK_OUT")) WERK_OUT <- RUN_DIR          # Ablage scale_evidence.png
source("files_production/rq3_microrelief/pub_theme.R")
dir.create(PUB_OUT, recursive = TRUE, showWarnings = FALSE)

# --- Gemeinsame Grundlagen --------------------------------------------------
lies <- function(f) {
  p <- file.path(RUN_DIR, f)
  if (!file.exists(p)) stop("Datei fehlt: ", p, call. = FALSE)
  read.csv(p)
}
# Verfahrensparameter aus dem Analyseskript lesen statt abschreiben.
SRC_TA <- "files_production/rq3_microrelief/microrelief_tilt_analysis.R"
rparam <- function(datei, name) {
  txt <- readLines(datei, warn = FALSE, encoding = "UTF-8")
  m <- regmatches(txt, regexpr(sprintf("^\\s*%s\\s*<-\\s*[0-9.]+L?", name), txt))
  if (!length(m)) stop("Parameter ", name, " nicht in ", datei, call. = FALSE)
  as.numeric(sub("L$", "", sub(".*<-\\s*", "", m[1])))
}
K1     <- lies("K1_position_classes.csv")
THRESH <- K1$threshold_deg[1]
# Blockgroesse und Seed: als Stufe 6 von run_rq3.R aus dessen zentralen
# Parametern (das Manifest des Laufs entsteht dort erst nach allen Stufen und
# kann bis dahin von einem frueheren Lauf stammen); beim Einzelaufruf aus dem
# Manifest des Laufs.
if (exists("BLOCK_M") && exists("MASTER_SEED")) {
  SEED <- as.integer(MASTER_SEED)
} else {
  MAN <- lies("run_manifest.csv"); MAN <- setNames(MAN$wert, MAN$feld)
  BLOCK_M <- as.numeric(sub(" m$", "", MAN[["Blockgroesse"]]))
  SEED    <- as.integer(MAN[["Seed"]])
}
STEP_M <- rparam(SRC_TA, "STEP_M")
N_NULL <- rparam(SRC_TA, "N_NULL")
ST     <- lies("res_terrain_selfcontained.csv")   # analysierte Stammtabelle
REF    <- lies("direction_by_position_null.csv")
REF    <- REF[REF$gruppe == "all leaning stems", ]
stopifnot(nrow(REF) == 1L)
# Kennzahlen der Hauptanalyse (Stufe 2). Bewusst nicht W1_console_values.csv:
# das entsteht ausserhalb von run_rq3.R und fehlt in einem frischen Lauf.
STATS  <- lies("stats_summary.csv")
stat <- function(analyse, groesse, key = "wert")
  STATS[STATS$analyse == analyse & STATS$groesse == groesse, key][1]

# Geneigte Staemme fuer die Richtungsabbildungen F6-F8: dieselbe Auswahl wie
# in der Analyse (geneigt und einer Positionsklasse zugeordnet).
LEAN <- ST[is.finite(ST$tilt_zone_1m) & is.finite(ST$azimuth_zone_1m) &
           ST$tilt_zone_1m > THRESH & !is.na(ST$position_class), ]
if (nrow(LEAN) != REF$n) stop("Auswahl der geneigten Staemme weicht ab", call. = FALSE)

# Konvexitaets-Nullmodell fuer F6 und F7, mit denselben Konstanten wie die
# Analyse und gegen deren Ergebnistabelle geprueft.
NM <- local({
  dtm <- terra::rast(DTM_PATH)
  bz  <- terra::extract(dtm, cbind(LEAN$easting, LEAN$northing))[, 1]
  dzf <- function(a) terra::extract(dtm, cbind(LEAN$easting  + STEP_M * sin(a * pi / 180),
                                               LEAN$northing + STEP_M * cos(a * pi / 180)))[, 1] - bz
  frac <- rowMeans(sapply(seq(0, 355, 5), function(a) dzf(a) < 0), na.rm = TRUE)
  obs  <- mean(dzf(LEAN$azimuth_zone_1m) < 0, na.rm = TRUE)
  set.seed(SEED)
  nul  <- replicate(N_NULL, mean(dzf(runif(nrow(LEAN), 0, 360)) < 0, na.rm = TRUE))
  p    <- (1 + sum(nul >= obs)) / (1 + N_NULL)
  abw  <- c(beob = 100 * obs - REF$beob, null = 100 * mean(nul) - REF$null_mittel,
            geo = 100 * mean(frac) - REF$geometrie, p = round(p, 3) - REF$p)
  if (max(abs(abw)) > 0.051)
    stop("Nullmodell reproduziert direction_by_position_null.csv nicht: ",
         paste(sprintf("%s %+.3f", names(abw), abw), collapse = ", "), call. = FALSE)
  list(frac = frac, obs = obs, nul = nul, p = p)
})

# =============================================================================
# F1  NEIGUNG JE POSITIONSKLASSE
# =============================================================================
invisible(local({
  class_cols <- c(trough = "#2C7FB8", edge = "#41AB5D", center = "#D85A30")
  LAB_CLS  <- c(trough = "Trough (< −1 SD)", edge = "Edge (−1 to +1 SD)",
                center = "Centre (> +1 SD)")
  LAB_KURZ <- c(trough = "Trough", edge = "Edge", center = "Centre")
  box_note <- function(n, extra = "")
    sprintf("Box: interquartile range; line: median; whiskers: 1.5 × IQR; points: values beyond.\nDiamond: class mean. n = %d stems.%s",
            n, extra)
  box_theme <- function()
    theme(plot.subtitle = element_text(size = 8.5, colour = "grey30", lineheight = 1.15,
                                       margin = margin(b = 6)),
          legend.text = element_text(size = 8.5))
  box_klassen <- function(df) {
    tb <- table(droplevels(df$position_class))
    l  <- sprintf("%s\n(n = %d)", LAB_KURZ[names(tb)], as.integer(tb))
    list(geom_boxplot(width = .55, outlier.size = .5, outlier.colour = "grey45",
                      colour = PUB_COL[["neutral"]], linewidth = .45, alpha = .9),
         stat_summary(fun = mean, geom = "point", shape = 23, size = 2.4,
                      fill = "white", colour = PUB_COL[["neutral"]], stroke = .6),
         scale_fill_manual(values = class_cols, labels = LAB_CLS, name = NULL),
         scale_x_discrete(labels = l))
  }
  dk <- ST[is.finite(ST$tilt) & !is.na(ST$position_class), ]
  dk$position_class <- droplevels(factor(dk$position_class, levels = c("trough", "edge", "center")))
  kw   <- kruskal.test(tilt ~ position_class, data = dk)
  eps2 <- as.numeric(kw$statistic) / (nrow(dk) - 1)
  if (nrow(dk) != K1$n_total[1] || abs(round(eps2, 4) - K1$epsilon2[1]) > 1e-9)
    stop("F1: Klassen weichen von K1_position_classes.csv ab", call. = FALSE)

  .ymax <- max(dk$tilt, na.rm = TRUE)
  p <- ggplot(dk, aes(position_class, tilt, fill = position_class)) +
    box_klassen(dk) +
    scale_y_continuous(breaks = seq(0, floor(.ymax / 20) * 20, by = 20),
                       expand = expansion(mult = c(.02, .06))) +
    labs(subtitle = box_note(nrow(dk)), x = "Microtopographic position class",
         y = "Stem tilt, 0-1 m zone (degrees)") +
    theme_pub() + box_theme()
  # Der Verlauf wird aus den Klassenmedianen gebildet, nicht festgeschrieben.
  .m <- vapply(c("trough", "edge", "center"),
               function(k) median(dk$tilt[dk$position_class == k], na.rm = TRUE), 1)
  .verlauf <- if (all(diff(.m) < 0)) {
    "Median tilt declines monotonically from troughs to centres"
  } else {
    sprintf(paste("Median tilt is lowest on centres (%.1f degrees) and",
                  "highest on %s (%.1f degrees), so tilt does not change",
                  "monotonically across the classes"),
            .m[["center"]], c(trough = "troughs", edge = "edges")[[names(which.max(.m))]],
            max(.m))
  }
  save_pub(p, 1, "tilt_by_position",
    c("Stem tilt by microtopographic position class.",
      sprintf("Boxes give the interquartile range with the median; whiskers extend to 1.5 times the interquartile range and points beyond are plotted individually. Diamonds mark class means. Classes are derived from the standardized topographic position index at plus and minus one standard deviation (Weiss 2001; De Reu et al. 2013). %s (Kruskal-Wallis p = %.2g, epsilon squared = %.3f, n = %d).",
              .verlauf, kw$p.value, eps2, nrow(dk))),
    w = 15, h = 10.5, dir = PUB_OUT)
}))

# =============================================================================
# F2  NEIGUNGSWAHRSCHEINLICHKEIT UEBER DEM POSITIONSINDEX
# =============================================================================
invisible(local({
  d <- ST[is.finite(ST$tpi_std) & is.finite(ST$tilt), ]
  d$steep <- as.integer(d$tilt > THRESH)
  g   <- glm(steep ~ tpi_std, family = binomial, data = d)
  OR  <- exp(coef(g)[["tpi_std"]]); mcf <- 1 - g$deviance / g$null.deviance
  r1  <- lies("robustness/R1_threshold_sensitivity.csv")
  r1  <- r1[r1$schwelle_deg == THRESH, ]
  if (nrow(d) != r1$n || abs(round(OR, 3) - r1$OR) > 1e-9 || abs(round(mcf, 3) - round(r1$mcfadden, 3)) > 1e-9)
    stop("F2: Logit-Modell weicht von R1_threshold_sensitivity.csv ab", call. = FALSE)
  nd <- data.frame(tpi_std = seq(min(d$tpi_std), max(d$tpi_std), length.out = 200))
  pp <- predict(g, newdata = nd, type = "link", se.fit = TRUE)
  nd$fit <- plogis(pp$fit)
  nd$lo  <- plogis(pp$fit - 1.96 * pp$se.fit)
  nd$hi  <- plogis(pp$fit + 1.96 * pp$se.fit)
  p <- ggplot() +
    geom_ribbon(data = nd, aes(tpi_std, ymin = lo, ymax = hi),
                fill = PUB_COL[["primary"]], alpha = .16) +
    # Fester Startwert fuer das Verwackeln, damit jeder Lauf dasselbe Bild ergibt.
    geom_point(data = d, aes(tpi_std, steep), position = position_jitter(height = .022, seed = SEED),
               alpha = .13, size = .8, colour = PUB_COL[["neutral"]]) +
    geom_line(data = nd, aes(tpi_std, fit), colour = PUB_COL[["primary"]], linewidth = 1) +
    scale_y_continuous(limits = c(-.05, 1.05), breaks = seq(0, 1, .25),
                       expand = expansion(mult = 0)) +
    labs(x = "Standardized topographic position index\n(negative = trough, positive = centre)",
         y = sprintf("Probability that tilt exceeds %g degrees", THRESH)) +
    theme_pub() + theme(legend.position = "none")
  save_pub(p, 2, "leaning_probability",
    c("Probability of a stem leaning as a function of microtopographic position.",
      sprintf("Points are individual stems, coded as leaning or upright and jittered vertically for legibility. The line is the fitted logistic relationship with its 95 per cent confidence band. The odds of exceeding %g degrees are multiplied by %.2f for each unit increase in the standardized topographic position index (p = %.2g, McFadden pseudo R-squared = %.3f, n = %d), so stems on locally elevated ground are %s likely to lean.",
              THRESH, OR, summary(g)$coef["tpi_std", "Pr(>|z|)"], mcf, nrow(d),
              if (OR < 0.5) "markedly less" else if (OR < 0.8) "less" else "slightly less")),
    w = 14, h = 11, dir = PUB_OUT)
}))

# =============================================================================
# F3  TERRAINMETRIKEN UNTER RAEUMLICHEM BLOCK-BOOTSTRAP
# =============================================================================
invisible(local({
  r4  <- lies("robustness/R4_block_bootstrap.csv")
  r4b <- lies("robustness/R4b_logit_block_bootstrap.csv")
  .lbl <- c(tpi_std = "Topographic position (TPI)", slope = "Slope",
            curvature_mean = "Mean curvature", curvature_plan = "Plan curvature",
            roughness = "Roughness (AdjSD)", vrm = "Vector ruggedness (VRM)")
  r4$label <- ifelse(r4$variable %in% names(.lbl), .lbl[r4$variable], r4$variable)
  p <- ggplot(r4, aes(rho, reorder(label, rho))) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey65", linewidth = .4) +
    geom_errorbarh(aes(xmin = block_lo, xmax = block_hi, colour = haelt_stand),
                   height = .16, linewidth = .6) +
    geom_point(aes(colour = haelt_stand, shape = haelt_stand), size = 2.8,
               fill = "white", stroke = .8) +
    scale_colour_manual(values = c("TRUE" = PUB_COL[["primary"]], "FALSE" = "grey55"),
                        labels = c("TRUE" = "Interval excludes zero",
                                   "FALSE" = "Interval includes zero")) +
    scale_shape_manual(values = c("TRUE" = 21, "FALSE" = 21),
                       labels = c("TRUE" = "Interval excludes zero",
                                  "FALSE" = "Interval includes zero")) +
    labs(x = expression(paste("Spearman rank correlation with stem tilt  ", rho[s])), y = NULL) +
    theme_pub()
  # FIX: Die Schlussaussage stand fest im Text ("all metrics except the vector
  # ruggedness measure") und war falsch - laut R4 schliesst das Intervall der
  # Hangneigung die Null ein, das von VRM nicht. Jetzt aus den Daten gebildet,
  # ebenso Moran's I (vorher als 0.082 eingetippt).
  NAME <- c(tpi_std = "topographic position", slope = "slope",
            curvature_mean = "mean curvature", curvature_plan = "plan curvature",
            roughness = "roughness", vrm = "the vector ruggedness measure")
  stark <- r4$variable[which.max(abs(r4$rho))]
  ohne  <- r4$variable[!r4$haelt_stand]
  gross <- function(x) paste0(toupper(substr(x, 1, 1)), substring(x, 2))
  satz  <- sprintf("%s shows the strongest association, and %s.",
                   gross(NAME[[stark]]),
                   if (!length(ohne)) "all metrics retain intervals that exclude zero" else
                     sprintf("all metrics except %s retain intervals that exclude zero",
                             paste(NAME[ohne], collapse = " and ")))
  save_pub(p, 3, "terrain_correlations",
    c("Association between terrain metrics and stem tilt under a spatially blocked bootstrap.",
      sprintf("Points give the Spearman rank correlation between each terrain metric and stem tilt in the 0-1 m zone. Bars are 95 per cent confidence intervals from %d bootstrap replicates in which %d m spatial blocks, rather than individual stems, were resampled; this preserves the spatial dependence of the data (Moran's I = %.3f) and yields intervals that reflect the effective rather than the nominal sample size. %s",
              r4b$n_boot[1], BLOCK_M, as.numeric(stat("Raum", "Moran I")), satz)),
    w = 15, h = 9, dir = PUB_OUT)
}))

# =============================================================================
# F4  KOEFFIZIENTEN DES LINEAREN MODELLS
# =============================================================================
invisible(local({
  g1 <- lies("regression/G1_nested_models.csv")
  g2 <- lies("regression/G2_assumptions.csv")
  vf <- lies("regression/G2_vif.csv")
  co <- lies("regression/G3_robust_coefficients.csv")
  co <- co[co$term != "(Intercept)", ]
  if (co$term[which.max(abs(co$beta))] != "tpi_std_z")
    stop("F4: der Satz 'Topographic position carries the largest effect' traegt nicht mehr",
         call. = FALSE)
  .pl <- c(tpi_std_z = "Topographic position (TPI)", slope_z = "Slope",
           curvature_plan_z = "Plan curvature", curvature_profile_z = "Profile curvature")
  co$label <- ifelse(co$term %in% names(.pl), .pl[co$term], co$term)
  p <- ggplot(co, aes(beta, reorder(label, beta))) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey65", linewidth = .4) +
    geom_errorbarh(aes(xmin = ci_lo_HC3, xmax = ci_hi_HC3), height = .15,
                   linewidth = .6, colour = PUB_COL[["neutral"]]) +
    geom_point(size = 3, shape = 21, fill = PUB_COL[["primary"]],
               colour = "white", stroke = .8) +
    labs(x = "Change in stem tilt per one standard deviation of the predictor (degrees)",
         y = NULL) +
    theme_pub() + theme(legend.position = "none")
  m2 <- g1[nrow(g1), ]
  bp <- g2$wert[grepl("^Breusch", g2$pruefung)]
  save_pub(p, 4, "regression_coefficients",
    c("Terrain effects on stem tilt in the multivariate model.",
      sprintf("Coefficients of the linear model relating stem tilt in the 0-1 m zone to four standardized terrain predictors (n = %d stems), so that effects are directly comparable in magnitude. Bars are 95 per cent confidence intervals computed from heteroscedasticity-robust HC3 standard errors, the residual variance being non-constant (Breusch-Pagan p = %.2g). Predictors are close to orthogonal, the largest variance inflation factor being %.2f, so coefficients may be interpreted individually. Topographic position carries the largest effect, exceeding that of the terrain gradient; the model accounts for %.1f per cent of the variance in tilt.",
              m2$n, bp, max(vf$vif), 100 * m2$R2)),
    w = 15, h = 8.5, dir = PUB_OUT)
}))

# =============================================================================
# F5  SKALENPROFIL
# =============================================================================
invisible(local({
  r2_all <- lies("robustness/R2_scale_profiles.csv")
  r2_all$metrik <- factor(r2_all$metrik, levels = c("Topographic position (TPI)",
                                                    "Roughness (AdjSD)"))
  r2_all <- r2_all[order(r2_all$metrik, r2_all$skala_m), ]
  p <- ggplot(r2_all, aes(skala_m, rho, colour = metrik, shape = metrik)) +
    geom_hline(yintercept = 0, colour = "grey55", linewidth = .4, linetype = "dotted") +
    geom_line(linewidth = .9) +
    geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = .16, linewidth = .6) +
    geom_point(size = 3.2, fill = "white", stroke = .9) +
    scale_colour_manual(values = c("Topographic position (TPI)" = "#B2182B",
                                   "Roughness (AdjSD)" = "#2166AC"), name = NULL) +
    scale_shape_manual(values = c("Topographic position (TPI)" = 21,
                                  "Roughness (AdjSD)" = 24), name = NULL) +
    scale_x_continuous(breaks = sort(unique(r2_all$skala_m)),
                       labels = sprintf("%.2f", sort(unique(r2_all$skala_m))),
                       expand = expansion(mult = c(.08, .08))) +
    scale_y_continuous(expand = expansion(mult = c(.08, .12))) +
    labs(x = "Analysis window scale (m)",
         y = expression(paste("Spearman ", rho[s], " with tilt"))) +
    theme_pub()
  # Die Vorzeichenaussagen werden aus den Daten gebildet, nicht festgeschrieben.
  .tp <- r2_all[grepl("TPI", r2_all$metrik), ]
  .ad <- r2_all[grepl("AdjSD", r2_all$metrik), ]
  .fm <- function(v) paste(sprintf("%.2f", v), collapse = " and ")
  .tp_txt <- if (all(.tp$rho < 0)) "is negative at every scale" else
    if (all(.tp$rho > 0)) "is positive at every scale" else "changes sign with scale"
  .ad_txt <- if (any(.ad$rho < 0) && any(.ad$rho > 0))
    sprintf("is negative at %s m and positive at %s m, so its sign reverses with scale",
            .fm(.ad$skala_m[.ad$rho < 0]), .fm(.ad$skala_m[.ad$rho > 0])) else
    if (all(.ad$rho > 0)) "is positive at every scale" else "is negative at every scale"
  save_pub(p, 5, "scale_profile",
    c("Scale profile of the microtopographic control on stem tilt.",
      sprintf("Spearman rank correlation between each terrain metric and stem tilt in the 0-1 m zone (n = %d stems), computed independently at four analysis window scales; the dotted line marks zero. Error bars give 95 per cent intervals from a bootstrap that resamples %d m spatial blocks rather than individual stems, so that they reflect the effective rather than the nominal sample size. The correlation with topographic position %s and weakens from %.3f at %.2f m to %.3f at %.2f m. The correlation with slope-corrected roughness %s.",
              max(.tp$n), BLOCK_M, .tp_txt,
              .tp$rho[which.min(.tp$skala_m)], min(.tp$skala_m),
              .tp$rho[which.max(.tp$skala_m)], max(.tp$skala_m), .ad_txt)),
    dir = PUB_OUT)
}))

# =============================================================================
# F6  RICHTUNG UND KONVEXITAETS-NULLMODELL
# =============================================================================
invisible(local({
  if (!requireNamespace("patchwork", quietly = TRUE)) stop("Paket patchwork fehlt", call. = FALSE)
  .brk <- seq(0, 360, by = 22.5)
  .rd  <- as.data.frame(table(cut(LEAN$azimuth_zone_1m %% 360, .brk, include.lowest = TRUE)))
  names(.rd) <- c("bin", "n"); .rd$mid <- .brk[-length(.brk)] + 11.25
  pA <- ggplot(.rd, aes(mid, n)) +
    geom_col(width = 22.5, fill = PUB_COL[["primary"]], colour = "white", linewidth = .3) +
    coord_polar(start = -11.25 * pi / 180) +
    scale_x_continuous(limits = c(0, 360), breaks = seq(0, 315, 45),
                       labels = c("N", "NE", "E", "SE", "S", "SW", "W", "NW")) +
    labs(x = NULL, y = NULL, subtitle = "Direction of lean") +
    theme_pub(12) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.y = element_text(size = 8, colour = "grey45"),
          panel.grid.major = element_line(colour = "grey88", linewidth = .3),
          plot.subtitle = element_text(hjust = .5, face = "bold"))
  pB <- ggplot(data.frame(v = 100 * NM$nul), aes(v)) +
    geom_histogram(bins = 28, fill = "grey80", colour = "white", linewidth = .25) +
    geom_vline(xintercept = 100 * NM$obs, colour = PUB_COL[["primary"]], linewidth = 1) +
    annotate("text", x = 100 * NM$obs, y = Inf, hjust = -0.08, vjust = 1.6,
             label = sprintf("observed %.1f %%", 100 * NM$obs),
             colour = PUB_COL[["primary"]], size = 3.4, fontface = "bold") +
    labs(x = "Share of stems leaning downhill (%)", y = "Null simulations",
         subtitle = "Convexity null model") +
    theme_pub(12) + theme(plot.subtitle = element_text(hjust = .5, face = "bold"))
  save_pub(patchwork::wrap_plots(pA, pB, ncol = 2, widths = c(1, 1.15)), 6, "direction_and_null",
    c("Direction of lean and the convexity null model.",
      sprintf("Left: rose diagram of fall azimuths for the %d stems tilted more than %g degrees, in 16 sectors of 22.5 degrees; the distribution is significantly non-uniform (Rayleigh p = %.2g), so a preferred direction exists. Right: distribution of the downhill share obtained from %d simulations in which azimuths were drawn at random at the same stem positions on the same terrain model; the red line marks the observed share. The observed value falls inside the null distribution (permutation p = %.3f), so the apparent downslope preference is a consequence of the convex microtopography the stems occupy rather than evidence of gravity-driven lean.",
              nrow(LEAN), THRESH, REF$rayleigh_p, N_NULL, NM$p)),
    w = 19, h = 9.5, dir = PUB_OUT)
}))

# =============================================================================
# F7  WARUM DER VERGLEICHSWERT NICHT 50 % IST
# =============================================================================
invisible(local({
  PC <- c(trough = "Trough", edge = "Edge", center = "Centre")
  pa_d <- data.frame(Klasse = factor(PC[as.character(LEAN$position_class)], levels = unname(PC)),
                     frac = 100 * NM$frac)
  pa_d <- pa_d[!is.na(pa_d$Klasse), ]
  NUL  <- 100 * mean(NM$frac)
  pa <- ggplot(pa_d, aes(Klasse, frac)) +
    geom_hline(yintercept = 50, colour = "grey60", linetype = "22", linewidth = .45) +
    geom_hline(yintercept = NUL, colour = PUB_COL[["primary"]], linewidth = .6) +
    geom_boxplot(width = .55, fill = "grey93", colour = PUB_COL[["neutral"]],
                 linewidth = .4, outlier.size = .5, outlier.colour = "grey65") +
    annotate("text", x = Inf, y = 50, hjust = 1.03, vjust = 1.6, size = 2.7, colour = "grey35",
             label = "flat surface would give 50 %") +
    annotate("text", x = Inf, y = NUL, hjust = 1.03, vjust = -0.8, size = 2.7,
             colour = PUB_COL[["primary"]],
             label = sprintf("mean over all stems: %.1f %% - the correct null value", NUL)) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25),
                       expand = expansion(mult = c(.02, .06))) +
    coord_cartesian(clip = "off") +
    labs(subtitle = "(a) Share of directions that lead downhill, per stem",
         x = "Microtopographic position", y = "Directions leading downhill (%)") +
    theme_pub(11) + theme(plot.subtitle = element_text(face = "bold", size = 10))
  pb <- ggplot(data.frame(v = 100 * NM$nul), aes(v)) +
    geom_histogram(bins = 34, fill = "grey86", colour = "grey55", linewidth = .25) +
    geom_vline(xintercept = 50, colour = "grey60", linetype = "22", linewidth = .45) +
    geom_vline(xintercept = 100 * NM$obs, colour = PUB_COL[["primary"]], linewidth = .8) +
    annotate("text", x = 50, y = Inf, vjust = 1.4, hjust = -0.06, size = 2.7, colour = "grey35",
             label = "naive expectation") +
    annotate("text", x = 100 * NM$obs, y = Inf, vjust = 1.4, hjust = 1.06, size = 2.7,
             colour = PUB_COL[["primary"]], label = sprintf("observed %.1f %%", 100 * NM$obs)) +
    scale_x_continuous(limits = c(45, 70)) +
    scale_y_continuous(expand = expansion(mult = c(0, .18))) +
    labs(subtitle = sprintf("(b) Null distribution from %d random draws (p = %.3f)", N_NULL, NM$p),
         x = "Stems leaning downhill (%)", y = "Simulations") +
    theme_pub(11) + theme(plot.subtitle = element_text(face = "bold", size = 10))
  save_pub(patchwork::wrap_plots(pa, pb, ncol = 1, heights = c(1.15, 1)), 7,
    "convexity_null_explained",
    c("Why the reference value for a downslope test on this terrain is not one half.",
      sprintf(paste0(
        "(a) For each of the %d stems tilted more than %g degrees, the share of directions that lead downhill, ",
        "counted over 72 directions on a 5-degree grid by sampling the terrain model %.1f m from the stem base. ",
        "This is a property of where a stem stands and not of where it leans: on a hummock centre almost every ",
        "direction descends, in a trough few do. Their mean over all stems, %.1f per cent, is the share of stems ",
        "that would lean downhill if every lean direction were drawn at random, and is therefore the value a ",
        "downslope test must be compared against. (b) Distribution of that share over %d draws in which the lean ",
        "azimuth of every stem was replaced by a random one at the same position on the same terrain model. The ",
        "observed share, %.1f per cent, falls inside the distribution (permutation p = %.3f) and slightly below ",
        "its centre, so the stems show no downslope preference beyond what the shape of the ground produces on ",
        "its own. Tested instead against the naive expectation of 50 per cent, marked in both panels, the same ",
        "data would have yielded a highly significant downslope preference that is an artefact of convex ",
        "microtopography."),
        nrow(LEAN), THRESH, STEP_M, NUL, N_NULL, 100 * NM$obs, NM$p)),
    w = 16, h = 17, dir = PUB_OUT)
}))

# =============================================================================
# F8  VORZUGSRICHTUNG, ABER NICHT HANGAB
# =============================================================================
invisible(local({
  a <- LEAN$azimuth_zone_1m %% 360; n <- length(a)
  rad <- a * pi / 180
  Cc <- mean(cos(rad)); Ss <- mean(sin(rad))
  rbar <- sqrt(Cc^2 + Ss^2)                    # mittlere resultierende Laenge
  mu   <- (atan2(Ss, Cc) * 180 / pi) %% 360    # mittlere Richtung
  dif  <- ((a - mu + 180) %% 360) - 180
  q_obs <- 100 * mean(abs(dif) <= 45)          # Anteil im 90-Grad-Sektor um mu
  if (abs(round(rbar, 3) - REF$rayleigh_r) > 1e-9)
    stop("F8: mittlere resultierende Laenge weicht von direction_by_position_null.csv ab", call. = FALSE)

  NS <- 16L; W <- 360 / NS
  brk <- seq(0, 360, by = W); ctr <- head(brk, -1) + W / 2
  cnt <- as.integer(table(cut(a, brk, right = FALSE, include.lowest = TRUE)))
  exp_pct <- 100 / NS
  ros <- data.frame(mid = ctr, pct = 100 * cnt / n)
  ros$ueber <- ifelse(ros$pct > exp_pct, "above chance", "at or below chance")
  pa <- ggplot(ros, aes(mid, pct, fill = ueber)) +
    geom_col(width = W * .92, colour = "white", linewidth = .3) +
    geom_hline(yintercept = exp_pct, colour = "grey35", linetype = "22", linewidth = .45) +
    annotate("segment", x = mu, xend = mu, y = 0, yend = max(ros$pct) * 1.02,
             colour = PUB_COL[["primary"]], linewidth = .9,
             arrow = arrow(length = unit(6, "pt"), type = "closed")) +
    scale_fill_manual(values = c(`above chance` = "#7BA7CE",
                                 `at or below chance` = "grey84"), name = NULL) +
    scale_x_continuous(limits = c(0, 360), breaks = seq(0, 315, 45),
                       labels = c("N", "NE", "E", "SE", "S", "SW", "W", "NW")) +
    scale_y_continuous(limits = c(0, NA), breaks = seq(0, 12, 3),
                       labels = function(x) paste0(x, " %")) +
    coord_polar(start = -W / 2 * pi / 180) +
    labs(subtitle = sprintf("(a) Direction of lean, %d stems tilted more than %g%s", n, THRESH,
                            intToUtf8(0xB0)), x = NULL, y = NULL) +
    theme_pub(11) +
    theme(plot.subtitle = element_text(face = "bold", size = 10),
          panel.grid.major.x = element_line(colour = "grey92", linewidth = .3),
          panel.grid.major.y = element_line(colour = "grey92", linewidth = .3),
          axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.y = element_text(size = 7.5, colour = "grey45"),
          legend.position = "bottom")
  # Zwei Vergleiche mit verschiedenen Erwartungswerten: 25 % fuer das Viertel um
  # die mittlere Richtung, 61.6 % (aus der Gelaendeform) fuer hangab.
  frage <- c("Does it lean north?", "Does it lean downhill?")
  cmp <- data.frame(frage = factor(rep(frage, each = 2), levels = frage),
                    typ = factor(rep(c("expected by chance", "observed"), 2),
                                 levels = c("expected by chance", "observed")),
                    wert = c(25, q_obs, REF$geometrie, REF$beob))
  cmp$lab <- sprintf("%.1f %%", cmp$wert)
  verdict <- data.frame(frage = factor(frage, levels = frage),
    lab = c(sprintf("yes, but weakly\nRayleigh p %s",
                    if (REF$rayleigh_p < 0.001) "< 0.001" else sprintf("= %.3f", REF$rayleigh_p)),
            sprintf("no\nnull model p = %.3f", REF$p)))
  pb <- ggplot(cmp, aes(typ, wert, fill = typ)) +
    geom_col(width = .58, colour = PUB_COL[["neutral"]], linewidth = .3) +
    geom_text(aes(label = lab), vjust = -0.5, size = 3, colour = "grey20") +
    geom_text(data = verdict, aes(x = 1.5, y = 88, label = lab), inherit.aes = FALSE,
              size = 3, fontface = "bold", colour = PUB_COL[["primary"]], lineheight = .95) +
    facet_wrap(~ frage, nrow = 1) +
    scale_fill_manual(values = c(`expected by chance` = "grey84", observed = "#7BA7CE"),
                      guide = "none") +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25),
                       expand = expansion(mult = c(0, .04))) +
    labs(subtitle = "(b) Observed share against the share expected without any preference",
         x = NULL, y = "Share of stems (%)") +
    theme_pub(11) +
    theme(plot.subtitle = element_text(face = "bold", size = 10),
          axis.text.x = element_text(size = 8))
  save_pub(patchwork::wrap_plots(pa, pb, ncol = 1, heights = c(1.15, 1)), 8,
    "direction_north_not_downslope",
    c("A preferred direction of lean exists and it is not the downslope direction.",
      sprintf(paste0(
        "(a) Rose diagram of the direction of lean for the %d stems tilted more than %g degrees, in %d sectors ",
        "of %.1f degrees. The dashed circle is the share each sector would hold if directions were uniform, ",
        "%.1f per cent; sectors above it are shaded, those at or below it grey. The arrow marks the mean ",
        "direction, %.0f degrees. The distribution is significantly non-uniform (Rayleigh p = %.2g) but the ",
        "concentration is weak, with a mean resultant length of %.3f on a scale from zero to one. (b) The same ",
        "question asked twice, each time against the share expected in the absence of any preference. For a ",
        "northward lean that expectation is one quarter, and the observed share exceeds it by %.1f points; that ",
        "quadrant is centred on the mean direction of the same data, so the panel describes the size of the ",
        "excess while the Rayleigh test, which presumes no direction, establishes that it is real. For a ",
        "downslope lean the expectation is not one half but %.1f per cent, because on convex microtopography most ",
        "directions lead downhill, and the observed share falls %.1f points below it. A preference for north is ",
        "therefore present; a preference for the downslope direction is not, and the northward signal is ",
        "not explained by the terrain aspect or the downslope direction."),
        n, THRESH, NS, W, exp_pct, mu, REF$rayleigh_p, rbar,
        q_obs - 25, REF$geometrie, REF$geometrie - REF$beob)),
    w = 15, h = 17, dir = PUB_OUT)
}))

# =============================================================================
# F9  CHARAKTERISTISCHE LAENGE DES MIKRORELIEFS (VARIOGRAMM)
# =============================================================================
if (!file.exists(file.path(RUN_DIR, "S0_variogram.csv"))) {
  cat("  F9 uebersprungen: Skalenevidenz (microrelief_scale_evidence.R) fuer diesen Lauf nicht gerechnet\n")
} else invisible(local({
  G  <- lies("S0_variogram.csv")
  S1 <- lies("S1_relief_scale.csv"); s1 <- function(q) S1$value[S1$quantity == q]
  sc <- lies("S2_window_choice.csv")
  a1 <- s1("short range a1 m"); a2 <- s1("middle range a2 m"); a3 <- s1("long range a3 m")
  lang <- G[G$lag_m <= min(s1("max lag m"), 3 * a2), ]
  pA <- ggplot(lang, aes(lag_m, gamma)) +
    geom_rect(data = data.frame(xmin = a1, xmax = a2), inherit.aes = FALSE,
              aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
              fill = PUB_COL[["light"]], alpha = .3) +
    geom_point(size = .5, colour = "grey55") +
    geom_line(aes(y = fit), colour = PUB_COL[["primary"]], linewidth = .8) +
    geom_vline(xintercept = sc$window_m, linetype = "dashed",
               colour = PUB_COL[["secondary"]], linewidth = .35) +
    # Nur das verwendete Fenster wird beschriftet; die uebrigen Linien erklaert
    # die Bildunterschrift.
    annotate("text", x = sc$window_m[sc$primary], y = max(lang$gamma) * 1.04,
             label = sprintf("%.2f m", sc$window_m[sc$primary]), size = 3,
             colour = PUB_COL[["secondary"]], hjust = -0.12, vjust = 0) +
    annotate("text", x = a1, y = 0, label = sprintf("a1 = %.2f m", a1),
             size = 3, colour = PUB_COL[["primary"]], hjust = -0.1, vjust = -0.4) +
    scale_x_continuous(breaks = scales::pretty_breaks(8)) +
    scale_y_continuous(expand = expansion(mult = c(.02, .10))) +
    labs(x = "Separation distance (m)", y = "Semivariance of elevation residuals (m²)") +
    theme_pub(base_size = 11)
  kern <- sprintf(paste("Characteristic length of the microrelief, derived from the terrain model alone.",
    "Grey points are the empirical semivariance of the elevation after a global trend surface has been",
    "removed, computed over every pair of cells at each separation distance. The red line is a nested",
    "spherical model with three structures (model R-squared %.3f). Its short range of %.2f m is the",
    "characteristic length of the hummock relief and carries %.0f per cent of the structured variance;",
    "the further ranges of %.1f m and %.1f m belong to the broader land form. The shaded band spans the",
    "first two ranges,",
    "the dashed lines mark the four candidate windows, and the window used here is %.2f m."),
    s1("model r squared"), a1, 100 * s1("share of structured variance at the short range"),
    a2, a3, sc$window_m[sc$primary])
  save_pub(pA, 9, "relief_scale", kern, w = 15, h = 9.5, dir = PUB_OUT)
  ggsave(file.path(WERK_OUT, "scale_evidence.png"), pA, width = 15, height = 9,
         units = "cm", dpi = 200)
}))

# =============================================================================
# F10 FELDVERGLEICH
# =============================================================================
# Aufbau wie die Uebersicht im Workflow-Dokument (ein Feld je Groesse), aber
# nur mit den Vergleichen, die das Kapitel berichtet, mit ausgeschriebenen
# Groessen statt Spaltennamen und mit rho, p und n in jedem Feld:
#   (a) detektierte gegen im Feld gemessene Neigung, 1:1-Linie
#   (b) Positionsindex gegen die im Feld notierte Hoehendifferenz
#   (c) Auftautiefe am Stamm gegen detektierte Neigung
#   (d) Positionsklasse im Feld gegen die aus dem Gelaendemodell
# Die Zahlen an den Punkten und in (d) sind die Feldnummern der Baeume, so
# laesst sich jeder Baum ueber alle vier Felder verfolgen. Ohne
# Regressionsgerade: berichtet wird Spearmans rho, eine Rangzahl; eine
# Kleinste-Quadrate-Gerade mit Band wuerde bei fuenf Punkten eine Genauigkeit
# vortaeuschen, die der Vergleich nicht hat.
invisible(local({
  if (!requireNamespace("ggrepel", quietly = TRUE)) stop("Paket ggrepel fehlt", call. = FALSE)
  TILT <- "tilt_zone_1m"
  val <- lies("model_vs_field.csv"); v1 <- lies("V1_field_correlations.csv")
  v2  <- lies("V2_position_agreement.csv"); cf <- lies("V2_position_confusion.csv")
  RHO <- intToUtf8(0x3C1); DEG <- intToUtf8(0xB0); MINUS <- intToUtf8(0x2212)
  zahl  <- function(x, nd) sub("^-", MINUS, sprintf(paste0("%.", nd, "f"), x))
  p_txt <- function(p) if (p < 0.001) "p < 0.001" else sprintf("p = %.3f", p)
  WORT <- c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten")
  wort <- function(n) if (n >= 1 && n <= 10) WORT[n] else as.character(n)

  # Jeder Koeffizient wird nachgerechnet und gegen V1 geprueft.
  pruef <- function(x, y, muster) {
    r <- v1[grepl(muster, v1$vergleich, fixed = TRUE), ]
    if (nrow(r) != 1L) stop("Vergleich nicht eindeutig in V1: ", muster, call. = FALSE)
    ok  <- is.finite(x) & is.finite(y)
    rho <- suppressWarnings(cor(x[ok], y[ok], method = "spearman"))
    if (sum(ok) != r$n || abs(round(rho, 3) - r$rho) > 1e-9)
      stop(sprintf("F10: Abweichung zu V1 bei '%s'", muster), call. = FALSE)
    r
  }
  ra <- pruef(val[[TILT]],   val$tilt_field,   "LiDAR-Neigung ~ Feld-Neigung")
  rb <- pruef(val$tpi_std,   val$topo_diff_cm, "DTM-TPI ~ Feld-Hoehendifferenz")
  rc <- pruef(val$tt_alt_cm, val[[TILT]],      "H1: Auftautiefe (ALT) ~ Neigung")

  kopf <- function(titel, unter)
    list(labs(title = titel, subtitle = unter),
         theme_pub(11),
         theme(plot.title.position = "plot",
               plot.title = element_text(face = "bold", size = 10, lineheight = 1.1),
               plot.subtitle = element_text(size = 9, colour = PUB_COL[["primary"]],
                                            face = "bold", margin = margin(t = 2, b = 6))))
  stat <- function(r) sprintf("Spearman %s = %s, %s, n = %d", RHO, zahl(r$rho, 2),
                              p_txt(r$p_exakt), r$n)

  streu <- function(x, y, xl, yl, titel, r, eins = FALSE) {
    d <- val[is.finite(val[[x]]) & is.finite(val[[y]]), ]
    g <- ggplot(d, aes(.data[[x]], .data[[y]]))
    if (eins) {
      lim <- c(0, ceiling(max(c(d[[x]], d[[y]])) / 10) * 10)
      g <- g + geom_abline(slope = 1, intercept = 0, colour = "grey55",
                           linetype = "22", linewidth = .45) +
        coord_equal(xlim = lim, ylim = lim, expand = TRUE)
    }
    g + geom_point(shape = 21, size = 3.2, fill = "#7BA7CE",
                   colour = PUB_COL[["neutral"]], stroke = .8) +
      ggrepel::geom_text_repel(aes(label = field_id), size = 3.1, colour = "grey30",
                               point.padding = unit(5, "pt"), box.padding = unit(4, "pt"),
                               min.segment.length = Inf, seed = 42) +
      scale_y_continuous(expand = expansion(mult = c(.10, .12))) +
      scale_x_continuous(expand = expansion(mult = c(.10, .10))) +
      labs(x = xl, y = yl) +
      kopf(titel, stat(r)) +
      # Leichtes Gitter wie in der Uebersicht des Workflow-Dokuments: bei
      # fuenf Punkten erleichtert es das Ablesen der Einzelwerte.
      theme(panel.grid.major = element_line(colour = "grey92", linewidth = .3))
  }
  pa <- streu("tilt_field", TILT, paste0("Tilt measured in the field (", DEG, ")"),
              paste0("Tilt detected from the\npoint cloud (", DEG, ")"),
              "(a) Detected against\nfield-measured tilt", ra, eins = TRUE)
  pb <- streu("topo_diff_cm", "tpi_std", "Height difference recorded\nin the field (cm)",
              "Topographic position index\n(local standard deviations)",
              "(b) Position index against\nfield height difference", rb)
  pc <- streu("tt_alt_cm", TILT, "Thaw depth at the stem (cm)",
              paste0("Tilt detected from the\npoint cloud (", DEG, ")"),
              "(c) Thaw depth against\ndetected tilt", rc)

  # (d) Klassenvergleich: in jeder Zelle die Feldnummern der Baeume; die
  # Diagonale (Uebereinstimmung) ist hinterlegt. Gegen V2 geprueft.
  lev <- c("trough", "edge", "center")
  LAB <- c(trough = "Trough", edge = "Edge", center = "Centre")
  k <- val[!is.na(val$field_pos) & !is.na(val$position_class), ]
  zellen <- expand.grid(modell = lev, feld = lev, stringsAsFactors = FALSE)
  zellen$baeume <- mapply(function(m, f)
    paste(sort(k$field_id[k$position_class == m & k$field_pos == f]), collapse = ", "),
    zellen$modell, zellen$feld)
  zellen$n <- mapply(function(m, f) sum(k$position_class == m & k$field_pos == f),
                     zellen$modell, zellen$feld)
  soll <- merge(zellen, cf, by.x = c("modell", "feld"), by.y = c("DTM", "Feld"))
  if (nrow(soll) != 9L || any(soll$n != soll$Freq) ||
      sum(zellen$n[zellen$modell == zellen$feld]) != v2$treffer || nrow(k) != v2$n)
    stop("F10: Klassenvergleich weicht von V2_position_confusion.csv ab", call. = FALSE)
  zellen$gleich <- zellen$modell == zellen$feld
  zellen$modell <- factor(LAB[zellen$modell], levels = LAB)
  zellen$feld   <- factor(LAB[zellen$feld], levels = LAB)
  pd <- ggplot(zellen, aes(modell, feld)) +
    geom_tile(aes(fill = gleich), colour = "grey70", linewidth = .4) +
    geom_text(aes(label = baeume), size = 3.4, colour = "grey15") +
    scale_fill_manual(values = c(`TRUE` = "#D6E6F2", `FALSE` = "white"), guide = "none") +
    scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    labs(x = "Class derived from\nthe terrain model", y = "Class recorded\nin the field") +
    kopf("(d) Position class: field\nagainst terrain model",
         sprintf("Same class for %s of %s trees", wort(v2$treffer), wort(v2$n))) +
    theme(axis.line = element_blank(), axis.ticks = element_blank())

  n_baum <- ra$n
  kap <- c("Comparison of the detected stems with the field record.",
    sprintf(paste0(
      "Each point is one of the %s trees with both a field record and a detected tilt, labelled with its ",
      "field number. (a) Tilt over the lowest metre detected from the point cloud against tilt measured in ",
      "the field; the dashed line marks equality. (b) Standardised topographic position index against the ",
      "height difference recorded in the field. (c) Thaw depth at the stem against detected tilt. (d) ",
      "Position class recorded in the field against the class derived from the terrain model; each cell ",
      "lists the field numbers of the trees it contains, and shaded cells mark agreement (%s of %s trees). ",
      "Panels (a) to (c) give the Spearman rank correlation with its exact p-value; with %s trees the ",
      "coefficients indicate the direction of a relationship, not its strength."),
      wort(n_baum), wort(v2$treffer), wort(v2$n), wort(n_baum)))
  fig <- patchwork::wrap_plots(pa, pb, pc, pd, ncol = 2)
  save_pub(fig, 10, "field_comparison", kap, w = 17, h = 16, dir = PUB_OUT)
}))

cat(sprintf("\n[fertig] Abbildungen F1-F10 -> %s\n", PUB_OUT))
