# =============================================================================
# phase6_5_results_report.R — ERGEBNIS-TABELLEN + WISSENSCHAFTLICHE GRAFIKEN
#   Liest die Phase-6-Outputs (nur-lesend) und erzeugt masterarbeits-fertige
#   Tabellen (CSV -> tabellen/) und Grafiken (PNG 300 dpi -> plots/).
#   Aendert NICHTS an den bestehenden Skripten. Standalone lauffaehig (nach 6_1..6_4).
# =============================================================================
source("files_production/ALS_2025_680/config_als.R")
source("files_production/ALS_2025_680/_ransac_helpers.R")
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })

# Dritte Methode (NCut-verfeinertes A) optional zuschalten. Bei aktivem Hebel gehen
# Tabellen/Grafiken in eigene *_3m-Ordner -> bestehende Ausgaben bleiben erhalten.
NCUT_ON <- isTRUE(INCLUDE_NCUT_IN_COMPARISON) && file.exists(F_TILT_A_NCUT)
if (isTRUE(INCLUDE_NCUT_IN_COMPARISON) && !NCUT_ON)
  cat("[6.5] Hinweis: tilt_A_ncut.csv fehlt -> Rueckfall auf Zwei-Methoden-Report.\n")
SFX <- if (NCUT_ON) "_3m" else ""
DIR_PLOTS <- file.path(OUT_RUN, paste0("plots", SFX))   # OUT_RUN = OUT_ALS bei FALSE, sonst run<tag>/
DIR_TAB   <- file.path(OUT_RUN, paste0("tabellen", SFX))
invisible(lapply(c(DIR_PLOTS, DIR_TAB), dir.create, recursive = TRUE, showWarnings = FALSE))
Z <- VAL_HEIGHT_ZONE
theme_set(theme_bw(base_size = 12))
COL <- c("ALS A (Segmentierung)" = "#1b9e77", "ALS A (NCut)" = "#e7298a",
         "ALS B (Seed-RANSAC)" = "#d95f02", "UAV (Referenz)" = "#7570b3")
LBL_A <- "ALS A (Segmentierung)"; LBL_NC <- "ALS A (NCut)"; LBL_B <- "ALS B (Seed-RANSAC)"

# --- Daten laden -------------------------------------------------------------
rd <- function(f) if (file.exists(f)) read.csv(f) else NULL
resA <- rd(F_TILT_A); resB <- rd(F_TILT_B)
# FIX (04.11.2026): je Methode die eigene UAV-Referenz auf der gemeinsamen Flaeche (wie 6.3a/6.3b/6.4)
.bb <- uav_common_bb(); uav <- read_uav_ref(UAV_REF_B_CSV, .bb); uavA <- read_uav_ref(UAV_REF_A_CSV, .bb)
resNC <- if (NCUT_ON) rd(F_TILT_A_NCUT) else NULL
gridNC <- if (NCUT_ON) rd(file.path(DIRS$segA_ncut, "ransac_grid_A_ncut.csv")) else NULL
cat(sprintf("[6.5] Methoden im Report: %s\n", if (NCUT_ON) "A klassisch + A NCut + B" else "A + B"))
gridA <- rd(file.path(DIRS$segA, "ransac_grid_A.csv"))
gridB <- rd(file.path(DIRS$segB, "ransac_grid_B.csv"))
dtmg  <- rd(file.path(DIRS$dtm, "dtm_grid_gnss_rmse.csv"))
segc  <- rd(file.path(DIRS$segA, "segmentation_algo_comparison.csv"))

# --- bijektives Matching: 1:1 die Logik von hungarian_validate (_ransac_helpers) --
#     (Vorfilter + rechteckiges solve_LSAP mit Transponierung) -> gibt die PAARE
#     zurueck. So sind T5 und die Grafiken exakt konsistent mit den Gitter-CSVs.
NIX <- data.frame(ref = numeric(0), res = numeric(0))
# Empty results remain empty: report n=0 and undefined statistics explicitly.
tag_rows <- function(df, key, label) {
  df[[key]] <- rep(label, nrow(df)); df
}
match_pairs <- function(ref, res, refv, resv, max_dist = MATCH_DIST_M, deckel = FALSE) {
  if (is.null(ref) || is.null(res) || !nrow(ref) || !nrow(res)) return(NIX)
  ref <- ref[is.finite(ref[[refv]]) & is.finite(ref$easting) & is.finite(ref$northing), , drop = FALSE]
  res <- res[is.finite(res[[resv]]) & is.finite(res$easting) & is.finite(res$northing), , drop = FALSE]
  if (!nrow(ref) || !nrow(res)) return(NIX)
  # Vorfilter: nur Detektionen <= max_dist um IRGENDEINEN Referenzbaum
  near <- vapply(seq_len(nrow(res)), function(j)
    any((ref$easting - res$easting[j])^2 + (ref$northing - res$northing[j])^2 <= max_dist^2), logical(1))
  res <- res[near, , drop = FALSE]
  if (!nrow(res)) return(NIX)
  if (!requireNamespace("clue", quietly = TRUE)) stop("Paket 'clue' noetig.")
  cost <- sqrt(outer(ref$easting, res$easting, `-`)^2 + outer(ref$northing, res$northing, `-`)^2)
  # FIX (06.11.2026): Feldbaeume wie Kapitel 5.2 und die UAV-Feldauswertung (study_20261027/summarise.R
  # match_field): Abstaende ueber max_dist bekommen VOR der Zuordnung Sperrkosten. Ohne sie minimiert solve_LSAP
  # auch die Abstaende der spaeter verworfenen Paare und kann einem Feldbaum einen weiter entfernten Stamm geben
  # (2025 G, Methode B: Feldbaum 3). Die UAV-Paare bleiben wie hungarian_validate (Gitter-CSVs): deckel = FALSE.
  lsap <- if (deckel) replace(cost, cost > max_dist, 200) else cost
  nr <- nrow(cost); nc <- ncol(cost)
  if (nr <= nc) { asg <- as.integer(clue::solve_LSAP(lsap));    pr <- seq_len(nr); pc <- asg }
  else          { asg <- as.integer(clue::solve_LSAP(t(lsap))); pc <- seq_len(nc); pr <- asg }
  ok <- cost[cbind(pr, pc)] <= max_dist
  if (!any(ok)) return(NIX)
  data.frame(ref = ref[[refv]][pr[ok]], res = res[[resv]][pc[ok]])
}
mstats <- function(p) {
  if (nrow(p) < 1) return(data.frame(n = 0, rmse = NA, bias = NA, mae = NA, r = NA))
  data.frame(n = nrow(p), rmse = sqrt(mean((p$res - p$ref)^2)), bias = mean(p$res - p$ref),
             mae = mean(abs(p$res - p$ref)), r = if (nrow(p) > 2) cor(p$ref, p$res) else NA_real_)
}

pUA <- match_pairs(uavA, resA, Z, Z);              pUB <- match_pairs(uav, resB, Z, Z)
pFA <- match_pairs(FIELD, resA, "tilt_field", Z, deckel = TRUE); pFB <- match_pairs(FIELD, resB, "tilt_field", Z, deckel = TRUE)
pUNC <- if (NCUT_ON) match_pairs(uavA, resNC, Z, Z) else NIX
pFNC <- if (NCUT_ON) match_pairs(FIELD, resNC, "tilt_field", Z, deckel = TRUE) else NIX

# ============================ TABELLEN =======================================
save_tab <- function(df, name) { write.csv(df, file.path(DIR_TAB, name), row.names = FALSE)
                                  cat("  Tabelle:", name, "\n") }

# T1 DTM-Gitter (ground x interp, RMSE ohne Hoehenversatz an S2-GNSS und Pyramidenecken, seit 23.10.2026)
if (!is.null(dtmg)) {
  w <- as.data.frame.matrix(xtabs(rmse_m ~ ground + interp, dtmg))
  save_tab(cbind(ground = rownames(w), round(w, 3)), "T1_dtm_gitter_gnss_rmse.csv")
}
# T2 Segmentierungs-Vergleich
if (!is.null(segc)) save_tab(segc, "T2_segmentierung_vergleich.csv")
# T3 RANSAC-Gitter (Best-Zeile markiert)
mark_best <- function(g, by, decr = TRUE) { g$best <- ""
  if (!is.null(g) && by %in% names(g) && any(is.finite(g[[by]]))) {
    i <- if (decr) which.max(g[[by]]) else which.min(g[[by]]); g$best[i] <- "*" }; g }
if (!is.null(gridB)) save_tab(mark_best(gridB, "uav_f1"),               "T3b_ransac_gitter_B.csv")
if (!is.null(gridA)) save_tab(mark_best(gridA, "uav_rmse", decr = FALSE), "T3a_ransac_gitter_A.csv")
# T4 Verteilungs-Kennzahlen
drow <- function(v, lab) { v <- v[is.finite(v)]
  if (!length(v)) return(data.frame(Datensatz = lab, n = 0L,
    Median = NA_real_, Mean = NA_real_, SD = NA_real_, Min = NA_real_,
    Max = NA_real_, IQR = NA_real_))
  data.frame(Datensatz = lab, n = length(v),
  Median = round(median(v),1), Mean = round(mean(v),1), SD = round(sd(v),1),
  Min = round(min(v),1), Max = round(max(v),1), IQR = round(IQR(v),1)) }
T4 <- rbind(if (!is.null(resA))  drow(resA[[Z]],  LBL_A),
            if (!is.null(resNC)) drow(resNC[[Z]], LBL_NC),
            if (!is.null(resB))  drow(resB[[Z]],  LBL_B),
            if (!is.null(uav))   drow(uav[[Z]],   "UAV (Referenz)"))
save_tab(T4, "T4_verteilungs_kennzahlen.csv")
# T5 Validierungs-Uebersicht (Kernergebnis)
T5 <- rbind(cbind(Zweig = "A", Referenz = "UAV",  mstats(pUA)),
            if (NCUT_ON) cbind(Zweig = "A_NCut", Referenz = "UAV", mstats(pUNC)),
            cbind(Zweig = "B", Referenz = "UAV",  mstats(pUB)),
            cbind(Zweig = "A", Referenz = "Feld", mstats(pFA)),
            if (NCUT_ON) cbind(Zweig = "A_NCut", Referenz = "Feld", mstats(pFNC)),
            cbind(Zweig = "B", Referenz = "Feld", mstats(pFB)))
T5[, 4:7] <- round(T5[, 4:7], 2)
save_tab(T5, "T5_validierung_uebersicht.csv")
# T6 Zonen-Befuellung
zones <- c("tilt_zone_1m","tilt_zone_2m","tilt_zone_5m","tilt_zone_total")
zfill <- function(res, lab) { cnt <- sapply(zones, function(zz)
    if (!is.null(res) && zz %in% names(res)) sum(is.finite(res[[zz]])) else NA_integer_)
  data.frame(Zweig = lab, zone_1m = cnt[1], zone_2m = cnt[2], zone_5m = cnt[3],
             zone_total = cnt[4], n = if (!is.null(res)) nrow(res) else 0) }
save_tab(rbind(zfill(resA,"A"), if (NCUT_ON) zfill(resNC,"A_NCut"), zfill(resB,"B")),
         "T6_zonen_befuellung.csv")

# ============================ FIGUREN ========================================
empty_methods <- c(if (!length(resA[[Z]][is.finite(resA[[Z]])])) LBL_A,
                   if (NCUT_ON && !length(resNC[[Z]][is.finite(resNC[[Z]])])) LBL_NC,
                   if (!length(resB[[Z]][is.finite(resB[[Z]])])) LBL_B)
gg <- function(p, name, w = 8, h = 5) {
  if (length(empty_methods)) p <- p + labs(caption = paste(
    "Keine auswertbaren Stammachsen (n=0):", paste(empty_methods, collapse = ", ")))
  ggsave(file.path(DIR_PLOTS, name), p, width = w, height = h, dpi = 300)
                                        cat("  Grafik:", name, "\n") }

# F1 Verteilungen (Dichte)
tryCatch({
  dd <- rbind(if (!is.null(resA))  data.frame(tilt = resA[[Z]],  q = rep(LBL_A, length(resA[[Z]]))),
              if (!is.null(resNC)) data.frame(tilt = resNC[[Z]], q = rep(LBL_NC, length(resNC[[Z]]))),
              if (!is.null(resB))  data.frame(tilt = resB[[Z]],  q = rep(LBL_B, length(resB[[Z]]))),
              if (!is.null(uav))   data.frame(tilt = uav[[Z]],   q = rep("UAV (Referenz)", length(uav[[Z]]))))
  dd <- dd[is.finite(dd$tilt), ]
  p <- ggplot(dd, aes(tilt, colour = q, fill = q)) +
    geom_density(alpha = 0.18, linewidth = 0.8) +
    scale_colour_manual(values = COL) + scale_fill_manual(values = COL) +
    labs(x = "Stammneigung (\u00b0)", y = "Dichte", colour = NULL, fill = NULL,
         title = "Neigungsverteilung: ALS (A/B) vs. UAV") +
    theme(legend.position = "top")
  gg(p, "F1_verteilungen.png")
}, error = function(e) cat("  F1 Fehler:", conditionMessage(e), "\n"))

# F2 Scatter ALS vs UAV (Einzelbaum) — die Schluesselgrafik zum r-Befund
tryCatch({
  pr <- rbind(tag_rows(pUA, "Zweig", "A (Segmentierung)"),
              if (NCUT_ON && nrow(pUNC)) tag_rows(pUNC, "Zweig", "A (NCut)"),
              tag_rows(pUB, "Zweig", "B (Seed-RANSAC)"))
  ann <- pr %>% group_by(Zweig) %>% summarise(
    lab = sprintf("n=%d\nr=%.2f\nRMSE=%.1f\u00b0\nBias=%+.1f\u00b0", n(), cor(ref, res),
                  sqrt(mean((res - ref)^2)), mean(res - ref)), .groups = "drop")
  p <- ggplot(pr, aes(ref, res)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
    geom_point(alpha = 0.35, size = 1.1, colour = "#2c7fb8") +
    geom_smooth(method = "lm", se = FALSE, colour = "firebrick", linewidth = 0.7) +
    geom_text(data = ann, aes(x = 2, y = 58, label = lab), hjust = 0, vjust = 1,
              size = 3.3, lineheight = 0.9, inherit.aes = FALSE) +
    facet_wrap(~Zweig) + coord_equal(xlim = c(0, 60), ylim = c(0, 60)) +
    labs(x = "UAV-Neigung (\u00b0)", y = "ALS-Neigung (\u00b0)",
         title = "Einzelbaum-Vergleich ALS vs. UAV (gematchte St\u00e4mme)")
  gg(p, "F2_scatter_ALS_vs_UAV.png", w = 9, h = 5)
}, error = function(e) cat("  F2 Fehler:", conditionMessage(e), "\n"))

# F3 Bland-Altman ALS vs UAV
tryCatch({
  ba <- rbind(tag_rows(pUA, "Zweig", "A (Segmentierung)"),
              if (NCUT_ON && nrow(pUNC)) tag_rows(pUNC, "Zweig", "A (NCut)"),
              tag_rows(pUB, "Zweig", "B (Seed-RANSAC)"))
  ba$mean <- (ba$ref + ba$res) / 2; ba$diff <- ba$res - ba$ref
  lim <- ba %>% group_by(Zweig) %>% summarise(m = mean(diff), lo = mean(diff) - 1.96*sd(diff),
                                              hi = mean(diff) + 1.96*sd(diff), .groups = "drop")
  p <- ggplot(ba, aes(mean, diff)) +
    geom_hline(yintercept = 0, linetype = "dotted", colour = "grey40") +
    geom_point(alpha = 0.35, size = 1.1, colour = "#2c7fb8") +
    geom_hline(data = lim, aes(yintercept = m),  colour = "firebrick") +
    geom_hline(data = lim, aes(yintercept = lo), colour = "grey40", linetype = "dashed") +
    geom_hline(data = lim, aes(yintercept = hi), colour = "grey40", linetype = "dashed") +
    facet_wrap(~Zweig) +
    labs(x = "Mittelwert (ALS+UAV)/2 (\u00b0)", y = "Differenz ALS \u2212 UAV (\u00b0)",
         title = "Bland-Altman: ALS vs. UAV")
  gg(p, "F3_bland_altman_ALS_vs_UAV.png", w = 9, h = 5)
}, error = function(e) cat("  F3 Fehler:", conditionMessage(e), "\n"))

# F4 Heatmaps Parametergitter B (F1 + r) — Qualitaet-vs-Quantitaet
tryCatch({
  if (!is.null(gridB)) {
    hm <- function(metric, ttl) ggplot(gridB, aes(factor(ransac_tol), factor(min_inliers),
                                                   fill = .data[[metric]])) +
      geom_tile(colour = "white") +
      geom_text(aes(label = sprintf("%.2f", .data[[metric]])), size = 3) +
      scale_fill_viridis_c() +
      labs(x = "RANSAC-Toleranz (m)", y = "min. Inlier", fill = ttl, title = ttl)
    gg(hm("uav_f1", "F1 (Detektions-Balance)"),      "F4a_gitter_B_F1.png", w = 6, h = 4.5)
    gg(hm("uav_r",  "r (Einzelbaum-Korrelation)"),   "F4b_gitter_B_r.png",  w = 6, h = 4.5)
  }
}, error = function(e) cat("  F4 Fehler:", conditionMessage(e), "\n"))

# F5 Karte Stammneigung A vs B (+ Feldbaeume)
tryCatch({
  mp <- rbind(if (!is.null(resA)) data.frame(easting = resA$easting, northing = resA$northing,
                                             tilt = resA[[Z]], Zweig = rep("A (Segmentierung)", nrow(resA))),
              if (!is.null(resNC)) data.frame(easting = resNC$easting, northing = resNC$northing,
                                             tilt = resNC[[Z]], Zweig = rep("A (NCut)", nrow(resNC))),
              if (!is.null(resB)) data.frame(easting = resB$easting, northing = resB$northing,
                                             tilt = resB[[Z]], Zweig = rep("B (Seed-RANSAC)", nrow(resB))))
  mp <- mp[is.finite(mp$easting) & is.finite(mp$tilt), ]
  p <- ggplot(mp, aes(easting, northing, colour = tilt)) +
    geom_point(size = 1) +
    geom_point(data = FIELD, aes(easting, northing), inherit.aes = FALSE,
               shape = 4, size = 2.8, stroke = 1, colour = "red") +
    facet_wrap(~Zweig) + coord_equal() + scale_colour_viridis_c(name = "Neigung (\u00b0)") +
    labs(x = "Easting (m)", y = "Northing (m)",
         title = "R\u00e4umliche Verteilung der Stammneigung (rote \u00d7 = Feldb\u00e4ume)")
  gg(p, "F5_karte_tilt_A_B.png", w = 10, h = 5.5)
}, error = function(e) cat("  F5 Fehler:", conditionMessage(e), "\n"))

# ============================ INFERENZSTATISTIK (Item 2) =====================
# Fisher-z-Konfidenzintervall fuer r + zweistichprobiger KS-Test (Verteilungsgleichheit).
fisher_ci <- function(r, n) { if (!is.finite(r) || n < 4) return(c(NA_real_, NA_real_))
  z <- atanh(r); se <- 1 / sqrt(n - 3); tanh(z + c(-1, 1) * 1.96 * se) }
ci_row <- function(p, lab) { r <- if (nrow(p) > 3) cor(p$ref, p$res) else NA_real_
  ci <- fisher_ci(r, nrow(p))
  data.frame(Vergleich = lab, n = nrow(p), r = round(r, 3),
             r_KI_lo = round(ci[1], 3), r_KI_hi = round(ci[2], 3), r2 = round(r^2, 3)) }
ks_row <- function(a, u, lab) { a <- a[is.finite(a)]; u <- u[is.finite(u)]
  if (!length(a) || !length(u)) return(data.frame(KS_D = NA_real_, KS_p = NA_real_,
    KS_n_ALS = length(a), KS_n_UAV = length(u), KS_status = "not_estimable_empty_sample"))
  k <- suppressWarnings(ks.test(a, u))
  data.frame(KS_D = round(unname(k$statistic), 3), KS_p = signif(k$p.value, 3),
    KS_n_ALS = length(a), KS_n_UAV = length(u), KS_status = "computed") }
T8 <- cbind(rbind(ci_row(pUA, "A vs UAV"),
                  if (NCUT_ON) ci_row(pUNC, "A_NCut vs UAV"),
                  ci_row(pUB, "B vs UAV")),
            rbind(ks_row(resA[[Z]], uav[[Z]], "A"),
                  if (NCUT_ON) ks_row(resNC[[Z]], uav[[Z]], "A_NCut"),
                  ks_row(resB[[Z]], uav[[Z]], "B")))
save_tab(T8, "T8_inferenzstatistik.csv")

# Q-Q-Plot ALS vs UAV (Verteilungsgleichheit visuell) -> F6
tryCatch({
  qs <- seq(0.02, 0.98, 0.02)
  qdf <- rbind(
    data.frame(uav = quantile(uav[[Z]], qs, na.rm = TRUE), als = quantile(resA[[Z]], qs, na.rm = TRUE), Zweig = "A (Segmentierung)"),
    if (NCUT_ON) data.frame(uav = quantile(uav[[Z]], qs, na.rm = TRUE), als = quantile(resNC[[Z]], qs, na.rm = TRUE), Zweig = "A (NCut)"),
    data.frame(uav = quantile(uav[[Z]], qs, na.rm = TRUE), als = quantile(resB[[Z]], qs, na.rm = TRUE), Zweig = "B (Seed-RANSAC)"))
  p <- ggplot(qdf, aes(uav, als)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
    geom_point(colour = "#2c7fb8", size = 1.4) + facet_wrap(~Zweig) + coord_equal() +
    labs(x = "UAV-Neigungs-Quantile (\u00b0)", y = "ALS-Neigungs-Quantile (\u00b0)",
         title = "Q\u2013Q-Plot: ALS- vs. UAV-Neigungsverteilung",
         subtitle = "Gleiche Verteilung \u2192 Punkte auf der 1:1-Linie")
  gg(p, "F6_qq_ALS_vs_UAV.png", w = 9, h = 5)
}, error = function(e) cat("  F6 Fehler:", conditionMessage(e), "\n"))

# ============================ A vs B HEAD-TO-HEAD (Item 3) ===================
# Reproduce the native B script's existing F1 / detection-rate fallback.
gBc <- gridB[is.finite(gridB$uav_f1) & is.finite(gridB$uav_rmse), , drop = FALSE]
gB_best <- if (nrow(gBc)) gBc[which.max(gBc$uav_f1), , drop = FALSE] else
  gridB[which.max(gridB$uav_detect_rate), , drop = FALSE]
gAc <- gridA[is.finite(gridA$uav_rmse) & gridA$uav_detect_rate >= DETECT_RATE_MIN, ]
gA_best <- if (nrow(gAc)) gAc[which.min(gAc$uav_rmse), ] else gridA[which.max(gridA$uav_detect_rate), ]
ab_row <- function(zw, res, gb, pU, pF) { m <- mstats(pU); f <- mstats(pF)
  data.frame(Zweig = zw, n_stems = nrow(res), detect_rate = gb$uav_detect_rate,
    precision = if ("uav_precision" %in% names(gb)) gb$uav_precision else NA,
    f1 = if ("uav_f1" %in% names(gb)) gb$uav_f1 else NA,
    uav_rmse = round(m$rmse, 2), uav_bias = round(m$bias, 2),
    uav_r = round(if (nrow(pU) > 3) cor(pU$ref, pU$res) else NA, 3),
    feld_rmse = round(f$rmse, 2), feld_n = f$n,
    zone1m_fill = if ("tilt_zone_1m" %in% names(res)) sum(is.finite(res$tilt_zone_1m)) else NA) }
T7 <- rbind(ab_row("A (Segmentierung)", resA, gA_best, pUA, pFA),
            if (NCUT_ON) {
              gNCc <- gridNC[is.finite(gridNC$uav_rmse) & gridNC$uav_detect_rate >= DETECT_RATE_MIN, ]
              gNC_best <- if (nrow(gNCc)) gNCc[which.min(gNCc$uav_rmse), ] else gridNC[which.max(gridNC$uav_detect_rate), ]
              ab_row("A (NCut-verfeinert)", resNC, gNC_best, pUNC, pFNC)
            },
            ab_row("B (Seed-RANSAC)",   resB, gB_best, pUB, pFB))
save_tab(T7, if (NCUT_ON) "T7_methodenvergleich_3m.csv" else "T7_A_vs_B.csv")

# ============================ PHASE-5-DICHTEKOPPLUNG (Item 1) ================
# ZWEI unabhaengige UAV-Subsampling-Studien als Dichte-Robustheits-Anker:
#  A) project_val (ganze Plot-Wolke, ABSOLUTE Dichte pts/m^2) -> ALS direkt verortbar
#  B) project/phase2e (pro-Baum-Dezimierung, Achse pts_per_tree)
# Kernaussage beider: Within-UAV-Refit-RMSE ist dichterobust (~4 deg Floor); der
# ALS-vs-UAV-RMSE liegt weit darueber -> Cross-Sensor-Geometrie, NICHT die Dichte.
als_rmse_A <- mstats(pUA)$rmse; als_rmse_B <- mstats(pUB)$rmse
als_ppt_A <- if ("n_inliers" %in% names(resA)) round(mean(resA$n_inliers, na.rm = TRUE), 1) else NA_real_
als_ppt_B <- if ("n_inliers" %in% names(resB)) round(mean(resB$n_inliers, na.rm = TRUE), 1) else NA_real_
ALS_DENSITY_M2   <- 114.7    # ALS-AOI-Dichte (LAS-Metadaten)
UAV_PLOT_DENSITY <- 239.5    # 100%-Dichte der project_val-Plot-Wolke (nlas.laz)
t9 <- list()

# --- Quelle A: project_val (absolute Dichte pts/m^2) -----------------------
PHASE5_A <- file.path(PROJECT_VAL_DIR, "outputs/phase1_2/subsampling_variantA/summary_per_level.csv")
ph5a <- rd(PHASE5_A)
if (!is.null(ph5a) && all(c("method","fraction","rmse_mean","detect_rate") %in% names(ph5a))) {
  ph5a$density <- round(ph5a$fraction * UAV_PLOT_DENSITY, 1)
  save_tab(ph5a[, c("method","fraction","density","detect_rate","rmse_mean","rmse_lo","rmse_hi")],
           "T9a_phase5A_projectval.csv")
  ra <- ph5a[ph5a$method == "random" & ph5a$fraction < 1, ]
  nearA <- ra[which.min(abs(ra$density - ALS_DENSITY_M2)), ]
  t9[["A"]] <- data.frame(Quelle = "A (project_val, Plot)", Bezug = sprintf("%.0f pts/m\u00b2", nearA$density),
    tilt_rmse = round(nearA$rmse_mean, 2), detect_rate = nearA$detect_rate, typ = "within-UAV @ALS-Dichte")
  tryCatch({
    p <- ggplot(ra, aes(density, rmse_mean)) +
      geom_ribbon(aes(ymin = rmse_lo, ymax = rmse_hi), alpha = 0.2, fill = "#7570b3") +
      geom_line(colour = "#7570b3", linewidth = 0.9) + geom_point(colour = "#7570b3") +
      geom_hline(yintercept = als_rmse_B, colour = "#d95f02", linetype = "dashed") +
      geom_vline(xintercept = ALS_DENSITY_M2, colour = "#1b9e77", linetype = "dotted", linewidth = 0.8) +
      annotate("text", x = ALS_DENSITY_M2, y = als_rmse_B * 0.45, hjust = -0.03,
               label = sprintf("ALS-Dichte ~%.0f", ALS_DENSITY_M2), colour = "#1b9e77", size = 3.3) +
      annotate("text", x = min(ra$density), y = als_rmse_B, hjust = 0, vjust = -0.6,
               label = sprintf("ALS vs UAV: RMSE %.1f\u00b0 (cross-sensor)", als_rmse_B), colour = "#d95f02", size = 3.3) +
      labs(x = "UAV-Plot-Dichte (pts/m\u00b2)", y = "Tilt-RMSE (\u00b0)",
           title = "Phase-5-Dichtekopplung A (project_val): absolute Dichte",
           subtitle = "UAV-Refit-RMSE dichterobust (~4\u00b0); ALS bei ~115 pts/m\u00b2 liegt weit dar\u00fcber \u2192 Geometrie, nicht Dichte") +
      coord_cartesian(ylim = c(0, max(als_rmse_B, max(ra$rmse_hi, na.rm = TRUE)) * 1.1))
    gg(p, "F7a_phase5A_dichte_pts_m2.png", w = 9, h = 5.5)
  }, error = function(e) cat("  F7a Fehler:", conditionMessage(e), "\n"))
}

# --- Quelle B: project/phase2e (pro-Baum-Dichte) ---------------------------
PHASE5_B <- "outputs_production/subsampling_density/phase2e_summary.csv"
ph5b <- rd(PHASE5_B)
if (!is.null(ph5b) && all(c("pts_per_tree","rmse_tilt_mean","fraction","method") %in% names(ph5b))) {
  save_tab(ph5b[, c("method","fraction","pts_per_tree","detect_rate_mean","rmse_tilt_mean","rmse_tilt_lo","rmse_tilt_hi")],
           "T9b_phase5B_phase2e.csv")
  rb <- ph5b[ph5b$method == "random", ]
  nearB <- rb[which.min(abs(rb$pts_per_tree - als_ppt_B)), ]
  t9[["B"]] <- if (nrow(nearB)) data.frame(Quelle = "B (project/phase2e)", Bezug = sprintf("%.0f Pkt/Baum", nearB$pts_per_tree),
    tilt_rmse = round(nearB$rmse_tilt_mean, 2), detect_rate = nearB$detect_rate_mean, typ = "within-UAV @ALS-Dichte") else
    data.frame(Quelle = "B (project/phase2e)", Bezug = "nicht bestimmbar (ALS B n=0)",
      tilt_rmse = NA_real_, detect_rate = NA_real_, typ = "not_estimable_empty_sample")
  tryCatch({
    p <- ggplot(rb, aes(pts_per_tree, rmse_tilt_mean)) +
      geom_ribbon(aes(ymin = rmse_tilt_lo, ymax = rmse_tilt_hi), alpha = 0.2, fill = "#7570b3") +
      geom_line(colour = "#7570b3", linewidth = 0.9) + geom_point(colour = "#7570b3") +
      geom_hline(yintercept = als_rmse_B, colour = "#d95f02", linetype = "dashed") +
      (if (is.finite(als_ppt_B)) geom_vline(xintercept = als_ppt_B, colour = "#1b9e77", linetype = "dotted", linewidth = 0.8) else NULL) +
      annotate("text", x = min(rb$pts_per_tree), y = als_rmse_B, hjust = 0, vjust = -0.6,
               label = sprintf("ALS vs UAV: RMSE %.1f\u00b0 (cross-sensor)", als_rmse_B), colour = "#d95f02", size = 3.3) +
      labs(x = "Punkte pro Baum (Fit-Inlier)", y = "Tilt-RMSE (\u00b0)",
           title = "Phase-5-Dichtekopplung B (project/phase2e): pro-Baum-Dichte",
           subtitle = sprintf("ALS ~%.0f Inlier/Baum; UAV-Refit dichterobust (~4\u00b0), ALS weit dar\u00fcber", als_ppt_B)) +
      coord_cartesian(ylim = c(0, max(als_rmse_B, max(rb$rmse_tilt_hi, na.rm = TRUE)) * 1.1))
    gg(p, "F7b_phase5B_pts_per_tree.png", w = 9, h = 5.5)
  }, error = function(e) cat("  F7b Fehler:", conditionMessage(e), "\n"))
}

# --- Kombinierte Kernzahlen (beide Quellen + ALS) --------------------------
t9[["ALS_A"]] <- data.frame(Quelle = "ALS A", Bezug = sprintf("%.0f Inlier/Baum", als_ppt_A),
  tilt_rmse = round(als_rmse_A, 2), detect_rate = round(mstats(pUA)$n / nrow(uav), 3), typ = "ALS-vs-UAV")
t9[["ALS_B"]] <- data.frame(Quelle = "ALS B", Bezug = sprintf("%.0f Inlier/Baum", als_ppt_B),
  tilt_rmse = round(als_rmse_B, 2), detect_rate = round(mstats(pUB)$n / nrow(uav), 3), typ = "ALS-vs-UAV")
if (length(t9)) save_tab(do.call(rbind, t9), "T9_dichtekopplung_kernzahlen.csv")

cat(sprintf("\n[6.5] FERTIG\n  Tabellen: %s\n  Grafiken: %s\n", DIR_TAB, DIR_PLOTS))
