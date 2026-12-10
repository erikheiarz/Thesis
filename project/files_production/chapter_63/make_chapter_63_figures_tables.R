# Studienauswahl 27.10.2026: nur Datenpfade, keine Aenderung der Fits.
source("files_production/study_20261027/plan.R")
if (study_enabled()) {
  if (!exists("PATH_OVERRIDE")) PATH_OVERRIDE <- list()
  PATH_OVERRIDE$out_stem_only <- study_active_b_dir()
  PATH_OVERRIDE$seg_las <- study_active_a_seg()
}

suppressPackageStartupMessages({
  library(ggplot2)
})

OUT <- study_path("outputs_production/B05_neigung_6.3/chapter_63_uav_tilt")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

SEG <- study_path("outputs_production/B03_detektion/tree_tilt/gridoptimum/tree_tilt_results_gridoptimum_harmonised.csv")
STM <- study_path("outputs_production/B03_detektion/stem_only/tree_tilt_results_stemonly_projectarea.csv")
CMP <- study_path("outputs_production/B04_methodenvergleich_6.4/chapter_method_comparison/gridoptimum")

for (f in c(SEG, STM)) if (!file.exists(f)) stop("Datei fehlt: ", f, call. = FALSE)

seg <- read.csv(SEG, stringsAsFactors = FALSE)
stm <- read.csv(STM, stringsAsFactors = FALSE)

ZONES <- c(tilt_zone_1m = "0-1 m", tilt_zone_2m = "0-2 m",
           tilt_zone_5m = "0-5 m", tilt_zone_total = "whole stem")

# Rote Skala: hoher Wert = rot. Dieselbe Semantik wie in Kapitel 6.2, damit
# Rot ueber die ganze Arbeit hinweg dasselbe bedeutet.
PAL_RED <- c("#FFFFCC", "#FFEDA0", "#FED976", "#FEB24C", "#FD8D3C",
             "#FC4E2A", "#E31A1C", "#BD0026", "#800026")

METHOD_LAB <- c(seg = "Pre-segmented (Li2012)", stm = "Segmentation-free")

sichern <- function(p, name, w, h) {
  ggsave(file.path(OUT, name), p, width = w, height = h, units = "cm",
         dpi = 300, bg = "white")
  cat(sprintf("  figure : %s (%.0f x %.0f cm)\n", name, w, h))
}

schreib <- function(d, name) {
  write.csv(d, file.path(OUT, name), row.names = FALSE)
  cat(sprintf("  table  : %s (%d rows)\n", name, nrow(d)))
}

cat("\n===========================================================\n")
cat("CHAPTER 6.3 - UAV-SfM STEM TILT, APPLICATION AREA\n")
cat("===========================================================\n")
cat(sprintf("pre-segmented rows : %d\n", nrow(seg)))
cat(sprintf("segmentation-free  : %d\n", nrow(stm)))


# =============================================================================
# 1  BESCHREIBENDE STATISTIK JE HOEHENZONE
# =============================================================================
# Fuer jede Zone: wie viele Achsen tragen sie, und wie liegt die Verteilung.
# Der Median statt des Mittels, weil die Verteilungen rechtsschief sind.

zonen_stats <- function(d, methode) {
  do.call(rbind, lapply(names(ZONES), function(z) {
    v <- d[[z]]
    v <- v[is.finite(v)]
    data.frame(
      method        = methode,
      zone          = ZONES[[z]],
      n             = length(v),
      median_deg    = round(median(v), 2),
      iqr_deg       = round(IQR(v), 2),
      q25_deg       = round(quantile(v, .25), 2),
      q75_deg       = round(quantile(v, .75), 2),
      p90_deg       = round(quantile(v, .90), 2),
      max_deg       = round(max(v), 2),
      share_gt10_pc = round(100 * mean(v > 10), 1),
      share_gt30_pc = round(100 * mean(v > 30), 1),
      row.names     = NULL)
  }))
}

T_seg_dist <- zonen_stats(seg, METHOD_LAB[["seg"]])
T_stm_dist <- zonen_stats(stm, METHOD_LAB[["stm"]])

cat("\n--- 1  descriptive statistics ---\n")
schreib(T_seg_dist, "T2_tilt_distribution_presegmented.csv")
schreib(T_stm_dist, "T5_tilt_distribution_segmentationfree.csv")


# =============================================================================
# 2  DETEKTION UND ABLEHNUNGSGRUENDE
# =============================================================================
# Die vorsegmentierte Methode setzt an jeder Krone an und lehnt ab; die
# segmentierungsfreie sucht Staemme und meldet nur, was sie findet. Die
# Zaehlkonvention muss deshalb ausdruecklich dastehen.

reason_lab <- c(
  ok                    = "Axis obtained",
  # FIX: der Code heisst im Ergebnis z_gap_too_large, nicht max_z_gap. Ohne
  # diesen Eintrag blieb der Rohcode in der Tabelle stehen.
  z_gap_too_large       = "Vertical gap in the stem band wider than 0.5 m",
  max_z_gap             = "Vertical gap in the stem band wider than 0.5 m",
  too_few_stem_pts      = sprintf("Fewer than %d points within the stem tolerance",if(identical(Sys.getenv("STUDY_VARIANT_REPORT"),"1")) variant_selected("A")$min_stem_points else 50),
  too_few_total_pts     = sprintf("Fewer than %d points in the crown",if(identical(Sys.getenv("STUDY_VARIANT_REPORT"),"1")) variant_selected("A")$min_stem_points else 50),
  insufficient_band_pts = "Too few points in the base or top band",
  ransac_failed         = "RANSAC found no consistent line")

tab_reason <- function(d) {
  r <- d$reason
  r[is.na(r) | r == ""] <- "ok"
  tb <- sort(table(r), decreasing = TRUE)
  data.frame(
    criterion = ifelse(names(tb) %in% names(reason_lab),
                       reason_lab[names(tb)], names(tb)),
    crowns    = as.integer(tb),
    row.names = NULL)
}

T_seg_det <- tab_reason(seg)
n_ax_seg  <- sum(is.finite(seg$tilt_zone_total))
n_ax_stm  <- sum(is.finite(stm$tilt_zone_total))
T_seg_det$share_of_rejections_pc <- ifelse(
  T_seg_det$criterion == "Axis obtained", NA,
  round(100 * T_seg_det$crowns / (nrow(seg) - n_ax_seg), 1))

cat("\n--- 2  detection ---\n")
schreib(T_seg_det, "T1_detection_presegmented.csv")

T_counts <- data.frame(
  method    = c(METHOD_LAB[["seg"]], METHOD_LAB[["stm"]]),
  attempted = c(nrow(seg), nrow(stm)),
  axes      = c(n_ax_seg, n_ax_stm),
  rate_pc   = round(100 * c(n_ax_seg / nrow(seg), n_ax_stm / nrow(stm)), 1),
  per_ha    = round(c(n_ax_seg, n_ax_stm) / 1.7466, 0))
schreib(T_counts, "T0_detection_summary.csv")


# =============================================================================
# 3  KARTEN: 10 x 10 m KACHELN, NEIGUNG ALS FARBE, AZIMUT ALS PFEIL
# =============================================================================
# Je Kachel der Median der Neigung (Farbe) und die MITTLERE RICHTUNG (Pfeil).
# Richtungen sind zirkulaer: 350 Grad und 10 Grad liegen 20 Grad auseinander,
# nicht 340. Deshalb ueber Sinus und Kosinus mitteln, nicht arithmetisch.
#
# Die Pfeillaenge zeigt die mittlere resultierende Laenge r: ein langer Pfeil
# heisst "die Staemme dieser Kachel neigen sich einheitlich", ein kurzer heisst
# "die Richtungen streuen". Ohne r waere ein Pfeil ueber ungerichteten Daten
# genauso lang wie einer ueber gerichteten - und damit irrefuehrend.

TILE <- 10

kacheln <- function(d, zone = "tilt_zone_1m", az = "azimuth_zone_1m") {
  ok <- is.finite(d[[zone]]) & is.finite(d[[az]]) &
        is.finite(d$easting) & is.finite(d$northing)
  d <- d[ok, ]
  d$tx <- floor(d$easting  / TILE) * TILE
  d$ty <- floor(d$northing / TILE) * TILE
  key <- paste(d$tx, d$ty)
  do.call(rbind, lapply(split(d, key), function(g) {
    a <- g[[az]] * pi / 180
    s <- mean(sin(a)); c_ <- mean(cos(a))
    data.frame(
      tx     = g$tx[1] + TILE / 2,
      ty     = g$ty[1] + TILE / 2,
      n      = nrow(g),
      med    = median(g[[zone]]),
      az_m   = (atan2(s, c_) * 180 / pi) %% 360,
      r      = sqrt(s^2 + c_^2),
      row.names = NULL)
  }))
}

K_seg <- kacheln(seg)
K_stm <- kacheln(stm)

# Gemeinsame Farbskala, sonst sind die beiden Karten nicht vergleichbar
lim_tilt <- range(c(K_seg$med, K_stm$med), na.rm = TRUE)

karte <- function(K, titel, untertitel) {
  # FIX: Pfeile waren unlesbar. Zwei Aenderungen:
  # (1) Grundlaenge 0.35, damit auch bei kleinem r eine Richtung erkennbar
  #     bleibt - der Median von r liegt bei 0.38, ein reines r*ARR ergab
  #     Stummel, bei denen nur die Spitze uebrig blieb. Die Laenge steigt
  #     weiterhin streng monoton mit r, sie beginnt nur nicht bei null.
  # (2) Der Pfeil sitzt MITTIG auf der Kachel statt vom Mittelpunkt weg.
  #     Das verdoppelt die sichtbare Laenge bei gleichem Wert.
  ARR <- TILE * 0.46
  len <- (0.35 + 0.65 * K$r) * ARR
  ux  <- sin(K$az_m * pi / 180); uy <- cos(K$az_m * pi / 180)
  K$x1 <- K$tx - ux * len / 2; K$y1 <- K$ty - uy * len / 2
  K$x2 <- K$tx + ux * len / 2; K$y2 <- K$ty + uy * len / 2
  # Kacheln mit weniger als drei Staemmen tragen keine belastbare mittlere
  # Richtung. Sie werden nicht entfernt, aber blass gezeichnet.
  K$a <- ifelse(K$n >= 3, 1, 0.3)
  ggplot(K) +
    geom_tile(aes(tx, ty, fill = med), width = TILE, height = TILE,
              colour = "white", linewidth = .3) +
    geom_segment(aes(x = x1, y = y1, xend = x2, yend = y2, alpha = a),
                 arrow = arrow(length = unit(.12, "cm"), type = "closed"),
                 linewidth = .4, colour = "grey10") +
    scale_alpha_identity() +
    geom_text(aes(tx - TILE * .40, ty + TILE * .38, label = n), size = 1.7,
              colour = "grey30", hjust = 0) +
    scale_fill_gradientn(colours = PAL_RED, limits = lim_tilt,
                         name = "Median tilt\n0-1 m (°)") +
    coord_equal(expand = FALSE) +
    # FIX (Publikationsfassung): kein Titel im Bild. Das Verfahren steht als
    # erster Satz der Erklaerzeile, sonst waeren die beiden Karten nicht mehr
    # auseinanderzuhalten; die Bildunterschrift traegt den Rest.
    labs(subtitle = paste0(titel, ". ", untertitel),
         x = "Easting (m)", y = "Northing (m)") +
    theme_bw(base_size = 8) +
    theme(panel.grid = element_blank(),
          plot.subtitle = element_text(colour = "grey35", size = 7.5, lineheight = 1.2))
}

cat("\n--- 3  maps ---\n")
# FIX: Titel ohne interne Laufnamen ("grid optimum", "stem-only") und mit
# Zitierform. Untertitel: blass ist der PFEIL, nicht die Kachel.
sichern(karte(K_seg, "Pre-segmented (Li et al., 2012)",
              sprintf("%d tiles, %d axes
Arrow: mean azimuth; a longer arrow means a more consistent direction.
Pale arrow: fewer than 3 stems. Number: stems per tile.",
                      nrow(K_seg), n_ax_seg)),
        "F1_map_presegmented.png", 19, 13)

sichern(karte(K_stm, "Segmentation-free",
              sprintf("%d tiles, %d axes
Arrow: mean azimuth; a longer arrow means a more consistent direction.
Pale arrow: fewer than 3 stems. Number: stems per tile.",
                      nrow(K_stm), n_ax_stm)),
        "F3_map_segmentationfree.png", 19, 13)

schreib(K_seg, "T8_tiles_presegmented.csv")
schreib(K_stm, "T9_tiles_segmentationfree.csv")


# =============================================================================
# 4  NEIGUNGSVERTEILUNGEN
# =============================================================================
# Histogramm mit Median-Linie je Zone. Die Zonen sind ineinander geschachtelt
# (0-2 m enthaelt 0-1 m), also keine unabhaengigen Stichproben - deshalb
# nebeneinander und nicht uebereinander.

lang <- function(d, methode) {
  do.call(rbind, lapply(names(ZONES), function(z) {
    v <- d[[z]]
    data.frame(method = methode, zone = ZONES[[z]], tilt = v[is.finite(v)],
               row.names = NULL)
  }))
}

L_seg <- lang(seg, METHOD_LAB[["seg"]])
L_stm <- lang(stm, METHOD_LAB[["stm"]])

verteilung <- function(L, titel) {
  L$zone <- factor(L$zone, levels = unname(ZONES))
  med <- aggregate(tilt ~ zone, L, median)
  ggplot(L, aes(tilt)) +
    geom_histogram(binwidth = 2, fill = "#4878A8", colour = "white",
                   linewidth = .15) +
    geom_vline(data = med, aes(xintercept = tilt), colour = "#BD0026",
               linewidth = .5) +
    geom_text(data = med, aes(x = tilt, y = Inf, label = sprintf("median %.1f", tilt)),
              hjust = -0.08, vjust = 1.6, size = 2.4, colour = "#BD0026") +
    facet_wrap(~ zone, nrow = 1) +
    labs(title = titel, x = "Stem tilt (degrees)", y = "Stems") +
    theme_bw(base_size = 8) +
    theme(plot.subtitle = element_text(colour = "grey35", size = 7.5, lineheight = 1.2),
          panel.grid.minor = element_blank())
}

cat("\n--- 4  distributions ---\n")
sichern(verteilung(L_seg, "Pre-segmented (Li et al., 2012) - tilt by height zone"),
        "F2_distribution_presegmented.png", 19, 6.5)
sichern(verteilung(L_stm, "Segmentation-free - tilt by height zone"),
        "F4_distribution_segmentationfree.png", 19, 6.5)


# =============================================================================
# 5  FELDABGLEICH
# =============================================================================
# Die Feldmessung ist die einzige unabhaengige Wahrheit. Auf der
# Anwendungsflaeche stehen nur wenige Baeume zur Verfuegung - die Tabelle
# nennt deshalb die Einzelwerte, nicht nur eine Kennzahl.

feld <- function(pfad, methode) {
  if (!file.exists(pfad)) { cat("  fehlt:", pfad, "\n"); return(NULL) }
  d <- read.csv(pfad, stringsAsFactors = FALSE)
  d <- d[is.finite(d$tilt_field), ]
  out <- data.frame(
    method       = methode,
    field_id     = d$field_id,
    distance_m   = round(d$dist_m, 2),
    field_deg    = round(d$tilt_field, 1),
    uav_0_1m_deg = round(d$tilt_zone_1m, 1),
    uav_0_5m_deg = round(d$tilt_zone_5m, 1),
    error_0_1m   = round(d$tilt_zone_1m - d$tilt_field, 1),
    error_0_5m   = round(d$tilt_zone_5m - d$tilt_field, 1))
  # FIX: Die gerundeten Spalten oben sind fuer die ANZEIGE. guete() rechnete
  # den RMSE daraus und kam auf 8,61 Grad, waehrend T17 aus denselben fuenf
  # Baeumen 8,63 erhielt - zwei Werte fuer dieselbe Groesse, beide im Kapitel.
  # Gerundet wird jetzt nach der Aggregation, nicht davor.
  out$err1_raw <- d$tilt_zone_1m - d$tilt_field
  out$err5_raw <- d$tilt_zone_5m - d$tilt_field
  out
}

F_seg <- feld(file.path(CMP, "T4c_field_matched_segmented.csv"), METHOD_LAB[["seg"]])
F_stm <- feld(file.path(CMP, "T4b_field_matched_stemonly.csv"),  METHOD_LAB[["stm"]])

guete <- function(f) {
  if (is.null(f)) return(NULL)
  do.call(rbind, lapply(c("err1_raw", "err5_raw"), function(e) {
    v <- f[[e]]
    data.frame(method = f$method[1],
               zone   = ifelse(e == "err1_raw", "0-1 m", "0-5 m"),
               n      = length(v),
               rmse   = round(sqrt(mean(v^2)), 2),
               bias   = round(mean(v), 2),
               mae    = round(mean(abs(v)), 2),
               row.names = NULL)
  }))
}

cat("\n--- 5  field validation ---\n")
drop_raw <- function(f) f[, setdiff(names(f), c("err1_raw", "err5_raw"))]
if (!is.null(F_seg)) schreib(drop_raw(F_seg), "T3_field_presegmented.csv")
if (!is.null(F_stm)) schreib(drop_raw(F_stm), "T6_field_segmentationfree.csv")
T_guete <- rbind(guete(F_seg), guete(F_stm))
if (!is.null(T_guete)) schreib(T_guete, "T3b_field_accuracy.csv")


MIN_INLIERS_RUN <- 50L

SCHWELLEN <- c(MIN_INLIERS_RUN, 90, 100, 120, 150, 200, 250)
n_pts <- stm$n_stem

T_minpts <- do.call(rbind, lapply(SCHWELLEN, function(k) {
  keep <- is.finite(n_pts) & n_pts >= k
  v1 <- stm$tilt_zone_1m[keep]; v1 <- v1[is.finite(v1)]
  v5 <- stm$tilt_zone_5m[keep]; v5 <- v5[is.finite(v5)]
  data.frame(
    min_inliers      = k,
    stems            = sum(keep),
    share_retained_pc = round(100 * sum(keep) / length(n_pts), 1),
    median_0_1m_deg  = round(median(v1), 2),
    iqr_0_1m_deg     = round(IQR(v1), 2),
    median_0_5m_deg  = round(median(v5), 2),
    iqr_0_5m_deg     = round(IQR(v5), 2),
    row.names        = NULL)
}))

cat("\n--- 6  minimum inlier count (retrospective) ---\n")
cat(sprintf("threshold in the run: %d | weakest detected stem: %.0f points\n",
            MIN_INLIERS_RUN, min(n_pts, na.rm = TRUE)))
schreib(T_minpts, "T7_minimum_inliers_segmentationfree.csv")

p_min <- ggplot(T_minpts, aes(min_inliers)) +
  geom_line(aes(y = stems), colour = "#4878A8", linewidth = .6) +
  geom_point(aes(y = stems), colour = "#4878A8", size = 1.6) +
  geom_vline(xintercept = MIN_INLIERS_RUN, linetype = "dashed",
             colour = "#BD0026", linewidth = .4) +
  annotate("text", x = MIN_INLIERS_RUN, y = Inf,
           label = sprintf("threshold in the run: %d\nweakest stem: %.0f points",
                           MIN_INLIERS_RUN, min(n_pts, na.rm = TRUE)),
           hjust = -0.05, vjust = 1.4, size = 2.3, colour = "#BD0026") +
  labs(subtitle = "Stems from the production run that would pass a higher threshold; not a re-run",
       x = "Minimum inliers", y = "Stems retained") +
  theme_bw(base_size = 8) +
  theme(plot.subtitle = element_text(colour = "grey35", size = 7.5, lineheight = 1.2))
sichern(p_min, "F5_minimum_inliers.png", 12, 8)


# =============================================================================
# 7  MANIFEST
# =============================================================================
man <- data.frame(
  file = c("F1_map_presegmented.png", "F2_distribution_presegmented.png",
           "F3_map_segmentationfree.png", "F4_distribution_segmentationfree.png",
           "F5_minimum_inliers.png",
           "T0_detection_summary.csv", "T1_detection_presegmented.csv",
           "T2_tilt_distribution_presegmented.csv", "T3_field_presegmented.csv",
           "T3b_field_accuracy.csv", "T5_tilt_distribution_segmentationfree.csv",
           "T6_field_segmentationfree.csv",
           "T7_minimum_inliers_segmentationfree.csv",
           "T8_tiles_presegmented.csv", "T9_tiles_segmentationfree.csv"),
  content = c("Spatial pattern, pre-segmented: 10x10 m tiles, median tilt, mean azimuth",
              "Tilt distribution by height zone, pre-segmented",
              "Spatial pattern, segmentation-free: 10x10 m tiles, median tilt, mean azimuth",
              "Tilt distribution by height zone, segmentation-free",
              "Retrospective effect of the minimum inlier count",
              "Detection summary, both methods",
              "Detection and rejection reasons, pre-segmented",
              "Descriptive tilt statistics by zone, pre-segmented",
              "Field-matched trees, pre-segmented",
              "Field accuracy (RMSE, bias, MAE), both methods",
              "Descriptive tilt statistics by zone, segmentation-free",
              "Field-matched trees, segmentation-free",
              "Minimum inlier count, retrospective",
              "Per-tile values, pre-segmented",
              "Per-tile values, segmentation-free"))
schreib(man, "MANIFEST.csv")

cat("\n===========================================================\n")
cat(sprintf("done -> %s\n", normalizePath(OUT, winslash = "/")))
cat("===========================================================\n")

writeLines(capture.output(sessionInfo()),
           file.path(OUT, "chapter_63_sessionInfo.txt"))
