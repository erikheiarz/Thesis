# =============================================================================
# MIKRORELIEF & BAUMNEIGUNG — EIGENSTAENDIGE STATISTIK-PIPELINE
# -----------------------------------------------------------------------------
# Vereint phase4_microrelief.R (Terrain-Berechnung, Bootstrap-CI, Karten) und
# microrelief_stats_tilt.R (MultiscaleDTM-TPI, Logit, Richtung, Raum, Importance)
# in EIN self-contained Skript: berechnet ALLE Terrain-Variablen selbst aus dem
# DTM  ->  KEINE Abhaengigkeit von res_terrain.csv, KEINE Doppelrechnungen.
#
# AUFBAU (Stil wie microrelief_stats_tilt.R):
#   1 DTM + Terrain   2 Extraktion   3 Klassen + Karte   4 Spearman+Bootstrap
#   5 Logit   6 Spearman-Hexbin + Boxplots   7 Richtung (zirkulaer + auf/ab Null)
#   8 Raum (Moran/LISA, OHNE FDR)   9 Magnitude (Regression + Importance)
#   10 Karten   11 Zusammenfassung
#
# FIXES ggue. den Ursprungsskripten:
#   - Fenstergroessen in METERN (resolution-robust), nicht in Zellen.
#   - EINE Stamm-Zone fuer Tilt UND Azimuth (Default zone_1m = feldvalidiert).
#   - MultiscaleDTM-TPI (lokal standardisiert, De Reu) durchgaengig.
#   - auf/ab via DTM-Hoehe MIT Konvexitaets-Null (kein delta/Aspect-Artefakt).
#   - Hotspot-Label dynamisch (kein hartkodiertes "p<0.001").
#   - OHNE FDR (bewusst) -> LISA-Hotspots sind EXPLORATORISCH.
#   - Fester Seed; self-contained (kein config_production.R, kein res_terrain.csv).
#
# LIT: Weiss 2001 / De Reu 2013 (TPI); Ilich 2023 (MultiscaleDTM); Horn 1981
#   (slope/aspect); Riley 1999 (TRI); McFadden 1974 (Logit); Fisher 1993 /
#   Mardia 1976 (zirkulaer); Moran 1950 / Anselin 1995 (Raum); Efron & Tibshirani
#   1993 (Bootstrap); Fox & Monette 1992 (VIF).
# =============================================================================
suppressPackageStartupMessages({
  library(terra); library(MultiscaleDTM); library(ggplot2); library(dplyr)
  library(tidyr); library(circular); library(spdep); library(car)
})

# --- 0) PARAMETER -----------------------------------------------------------
# FIX (Cross-Sensor-Hebel): Zuweisungen nur, wenn nicht bereits von aussen gesetzt
# (siehe phase7_2_microrelief_crosssensor.R). Standalone-Lauf unveraendert.
if (!exists("DTM_PATH")) DTM_PATH <- "outputs_production/B01_gelaende/dtm/dtm_kette.tif"
# Eingang: bevorzugt die MultiscaleDTM-Tabelle (extract_terrain_multiscale.R),
# dann die Buffer-Tabelle, sonst die rohe Stem-CSV (dann Terrain selbst rechnen).
if (!exists("STEM_CSV")) {
  # FIX: Der erste Eintrag der Kette ist die Terraintabelle von 2026-06-17.
  # Wer dieses Skript einzeln aufruft, bekam sie stillschweigend. Jetzt wird
  # laut gemeldet, welche Tabelle gewaehlt wurde.
  warning("STEM_CSV nicht gesetzt - es wird eine Tabelle automatisch gewaehlt; ",
          "fuer einen definierten Lauf STEM_CSV setzen (siehe run_rq3.R).",
          call. = FALSE)
  STEM_CSV   <- "outputs_production/B06_mikrorelief_6.5/microrelief/terrain_analysis_015_kette/tree_tilt_results_stemonly_multiscale_terrain.csv"
  if (!file.exists(STEM_CSV)) STEM_CSV <- "outputs_production/B03_detektion/stem_only/tree_tilt_results_stemonly_buffer2m_terrain.csv"
  if (!file.exists(STEM_CSV)) STEM_CSV <- "outputs_production/B03_detektion/stem_only/tree_tilt_results_stemonly_projectarea.csv"
}
if (!exists("OUT")) OUT <- "outputs_production/B06_mikrorelief_6.5/microrelief/terrain_analysis_015_kette"
if (!exists("ZONE"))        ZONE   <- "zone_1m"   # FIX (zentral setzbar): EINE Zone fuer Tilt UND Azimuth (feldvalidiert = zone_1m)
if (!exists("THRESH"))      THRESH <- 15          # FIX (zentral setzbar): "geneigt" ab THRESH Grad
TPI_RADIUS_M <- 2.0         # TPI-Kreisfenster-Radius [m] (Hummock-Skala)
ROUGH_WIN_M  <- 1.0         # Fenster Rauigkeit/Microrelief [m]
BUFFER_M     <- 1.0         # Extraktions-Buffer (Mittel) [m]
STEP_M       <- 2.0         # Schritt fuer auf/ab-Test [m]
N_PERM       <- 2000L       # Permutationen Mardia (kein Raster -> schnell)
N_NULL       <- 999L        # Permutationen Konvexitaets-Null (Raster -> langsamer)
N_BOOT       <- 1000L       # Bootstrap-Resamples (Spearman-CI, Importance)
if (!exists("MASTER_SEED")) MASTER_SEED <- 42      # FIX (zentral setzbar)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
# FIX (Reproduzierbarkeit): Zufallsgenerator explizit festlegen. Das Skript nutzt
# Permutationen (Mardia, Konvexitaets-Null, Bootstrap); ohne diese Zeile haengen
# die Ergebnisse an der R-Version, da sich sample() in R 3.6 geaendert hat.
RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
set.seed(MASTER_SEED)
TILT_COL <- paste0("tilt_", ZONE); AZ_COL <- paste0("azimuth_", ZONE)
class_cols <- c(trough = "#2C7FB8", edge = "#41AB5D", center = "#D85A30")

# FIX (Absicherung, aendert keine Ergebnisse): Eingaben pruefen und Statistik
# gegen zu kleine / konstante Stichproben abschirmen, statt hart abzustuerzen.
stop_if_missing <- function(path, label) {
  if (!file.exists(path)) stop(sprintf("%s nicht gefunden: %s", label, path), call. = FALSE)
}
required_cols <- function(df, cols, label = "Tabelle") {
  miss <- setdiff(cols, names(df))
  if (length(miss)) stop(sprintf("%s: Spalten fehlen: %s", label, paste(miss, collapse = ", ")), call. = FALSE)
}
safe_spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y); n <- sum(ok)
  if (n < 3L || length(unique(x[ok])) < 2L || length(unique(y[ok])) < 2L)
    return(list(rho = NA_real_, p = NA_real_, n = n))
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  list(rho = unname(ct$estimate), p = ct$p.value, n = n)
}
safe_kruskal <- function(f, data) {
  if (nrow(data) < 3L) return(list(statistic = NA_real_, p.value = NA_real_))
  tryCatch(kruskal.test(f, data = data),
           error = function(e) list(statistic = NA_real_, p.value = NA_real_))
}
# FIX (p=0 ist in einer Arbeit nicht zitierfaehig)
fmt_p <- function(p) if (!is.finite(p)) NA_real_ else max(p, .Machine$double.xmin)


# FIX: gemeinsamer Publikationsstil (theme_pub, save_pub) - eine Definition fuer
# den ganzen Abbildungssatz, damit die Arbeit einheitlich aussieht.
PUB_DIR <- file.path(OUT, "publication")
.pt <- c("files_production/rq3_microrelief/pub_theme.R", "pub_theme.R")
.pt <- .pt[file.exists(.pt)]
if (length(.pt)) source(.pt[1]) else stop("pub_theme.R nicht gefunden", call. = FALSE)

# --- 1) EINGANG + TERRAIN: vorberechnete Spalten ODER selbst aus dem DTM -----
# DTM wird IMMER geladen (fuer TPI-Karte, Konvexitaets-Null, Hintergrund-Karten).
stop_if_missing(DTM_PATH, "DTM"); stop_if_missing(STEM_CSV, "Stem-CSV")   # FIX
dtm   <- terra::rast(DTM_PATH)
res_m <- terra::res(dtm)[1]
rad_cells <- max(2L, round(TPI_RADIUS_M / res_m))                  # TPI-Radius [Zellen]
win_r     <- max(3L, 2L*round((ROUGH_WIN_M/res_m - 1)/2) + 1L)     # ungerade Zellen
tpi_std    <- MultiscaleDTM::TPI(dtm, w = rad_cells, shape = "circle", stand = "sd", na.rm = TRUE)  # fuer Karte
names(tpi_std) <- "TPI_std"
microrel_r <- terra::focal(dtm, w = win_r, fun = "max", na.rm = TRUE) -      # nur fuer spatial_map
              terra::focal(dtm, w = win_r, fun = "min", na.rm = TRUE)
names(microrel_r) <- "Microrelief"
cat(sprintf("DTM %.3f m | %s | TPI-Radius=%d Zellen (%.2f m)\n",
            res_m, basename(DTM_PATH), rad_cells, rad_cells*res_m))

res_csv <- read.csv(STEM_CSV)
required_cols(res_csv, c("easting","northing",TILT_COL,AZ_COL), "Input-CSV")   # FIX
res_csv$tilt    <- res_csv[[TILT_COL]]
res_csv$azimuth <- res_csv[[AZ_COL]]
ok  <- is.finite(res_csv$easting) & is.finite(res_csv$northing)
pts <- terra::vect(res_csv[ok, ], geom = c("easting","northing"), crs = terra::crs(dtm))

# Sind die Terrain-Spalten schon da (aus extract_terrain_buffer_table.R)?
have_terrain <- all(c("tpi_std","slope","roughness") %in% names(res_csv))
if (have_terrain) {
  cat("-> Terrain-Spalten gefunden: verwende VORBERECHNETE Werte aus der Tabelle.\n")
  # Hangrichtung: zirkulaeres Buffer-Mittel bevorzugen, sonst Einzelpixel-Fallback
  if ("aspect_circmean" %in% names(res_csv)) res_csv$aspect_stem <- res_csv$aspect_circmean
  if (!"aspect_stem" %in% names(res_csv)) {
    res_csv$aspect_stem <- NA_real_
    res_csv$aspect_stem[ok] <- terra::extract(terra::terrain(dtm, "aspect", unit = "degrees", neighbors = 8), pts)[, 2]
  }
} else {
  cat("-> Keine Terrain-Spalten: berechne Terrain SELBST aus dem DTM.\n")
  # FIX: Dieser Zweig rechnet mit terra::terrain und nicht mit MultiscaleDTM.
  # Die Werte sind dann methodisch andere als in extract_terrain_multiscale.R.
  warning("Terrain wird hier selbst gerechnet (terra), nicht mit MultiscaleDTM - ",
          "die Werte sind nicht mit einem Lauf ueber Stufe 1 vergleichbar.",
          call. = FALSE)
  slope_r  <- terra::terrain(dtm, v = "slope",  unit = "degrees", neighbors = 8)
  aspect_r <- terra::terrain(dtm, v = "aspect", unit = "degrees", neighbors = 8)
  tri_r    <- terra::terrain(dtm, v = "TRI", neighbors = 8)
  rough_r  <- terra::focal(dtm, w = win_r, fun = "sd", na.rm = TRUE)
  stack_buf <- c(slope_r, rough_r, tri_r); names(stack_buf) <- c("slope","roughness","tri")
  buf <- terra::buffer(pts, width = BUFFER_M)
  eb  <- terra::extract(stack_buf, buf, fun = "mean", na.rm = TRUE)
  for (cn in c("tpi_std","aspect_stem","slope","roughness","tri")) res_csv[[cn]] <- NA_real_
  res_csv$tpi_std[ok]     <- terra::extract(tpi_std,  pts)[, 2]
  res_csv$aspect_stem[ok] <- terra::extract(aspect_r, pts)[, 2]
  res_csv$slope[ok] <- eb$slope; res_csv$roughness[ok] <- eb$roughness; res_csv$tri[ok] <- eb$tri
}
cat(sprintf("Baeume mit TPI: %d/%d | Zone: %s | Terrain-Quelle: %s\n",
            sum(is.finite(res_csv$tpi_std)), nrow(res_csv), ZONE, ifelse(have_terrain, "vorberechnet", "DTM")))

# Terrain-Variablen fuer die Analyse = was tatsaechlich vorhanden ist (inkl. curvature)
terrain_vars <- intersect(c("tpi_std","slope","roughness","vrm","adjsd","tri","microrelief",
                            "curvature_profile","curvature_plan","curvature_mean"), names(res_csv))
cat("Analysierte Terrain-Variablen:", paste(terrain_vars, collapse = ", "), "\n")

# FIX (Skalen-Transparenz statt hartkodiertem Regex): Die Klarnamen-Spalten
# (tpi_std, slope, aspect_circmean ...) sind Kopien EINER Primaerskala aus
# extract_terrain_multiscale.R. Welche das ist, wird hier aus den Daten
# ermittelt (identische Spalte zu tpi_std), nicht aus "1p[56]m" geraten.
# Ergebnis fuer das 0.15-m-DTM: PTAG = "1p6m" -> identisch zum bisherigen Lauf.
PTAG <- NA_character_
if ("tpi_std" %in% names(res_csv)) {
  cand <- grep("^tpi_[0-9]+p[0-9]+m$", names(res_csv), value = TRUE)
  hit  <- cand[vapply(cand, function(k)
             isTRUE(all.equal(res_csv[[k]], res_csv$tpi_std)), logical(1))]
  if (length(hit)) PTAG <- sub("^tpi_", "", hit[1])
}
cat(sprintf("Primaerskala der Klarnamen-Spalten: %s\n",
            ifelse(is.na(PTAG), "unbekannt (Fallback auf Einzelpixel)", PTAG)))

# --- 3) Positionsklassen (trough/edge/center) + Kennzahlen + TPI-Karte ------
res_csv$position_class <- cut(res_csv$tpi_std, c(-Inf,-1,1,Inf), labels = c("trough","edge","center"))
print(table(res_csv$position_class, useNA = "ifany"))
cls <- res_csv |> filter(!is.na(position_class), is.finite(tilt)) |>
  group_by(position_class) |>
  summarise(n = dplyr::n(), mean = round(mean(tilt),2), median = round(median(tilt),2),
            sd = round(sd(tilt),2), .groups = "drop")
cat("\nTilt je Klasse (Mittel/Median):\n"); print(as.data.frame(cls), row.names = FALSE)
p_means <- ggplot(cls, aes(position_class, mean, fill = position_class)) +
  geom_col(width = .6) + geom_errorbar(aes(ymin = mean-sd, ymax = mean+sd), width = .2) +
  geom_point(aes(y = median), shape = 4, size = 3, stroke = 1.1) +
  scale_fill_manual(values = class_cols, guide = "none") +
  labs(title = "Stem tilt by microtopographic position class",
       subtitle = "Bars: mean tilt with +/- 1 SD. Crosses: median. Classes from standardized TPI at +/- 1 SD (Weiss 2001).",
       x = "Position class (trough | edge | centre)",
       y = "Stem tilt in the 0-1 m zone (degrees)") + theme_minimal(base_size = 11)
ggsave(file.path(OUT,"klassen_mittel.png"), p_means, width = 7, height = 5, dpi = 150)
png(file.path(OUT,"tpi_map.png"), width = 1000, height = 800, res = 130)
# FIX (Karte vs. Analyse): Der hier gezeichnete Raster-TPI (Radius TPI_RADIUS_M)
# ist NICHT die Spalte, mit der gerechnet wird - die stammt aus der Primaerskala
# der Multiskalen-Tabelle. Der Untertitel sagt das jetzt explizit, damit die
# Abbildung nicht als Darstellung der Analysevariable gelesen wird.
terra::plot(tpi_std, main = sprintf("Standardized topographic position index, circular radius %.2f m",
                                    rad_cells*res_m))
graphics::mtext(sprintf("analysis column tpi_std = primary scale %s",
                        ifelse(is.na(PTAG), "single pixel", PTAG)),
                side = 3, line = 0.1, cex = 0.7, col = "grey30")
terra::points(pts, pch = 16, cex = .4); dev.off()

# --- 4) VORANALYSE: Spearman + Bootstrap-CI (Efron & Tibshirani 1993) --------
# terrain_vars wurde in Abschnitt 1 gesetzt (nutzt die vorhandenen Spalten, inkl. curvature)
boot_cor <- function(x, y, n = N_BOOT) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]; m <- length(x)
  if (m < 4) return(c(NA, NA, NA))
  rs <- replicate(n, { i <- sample.int(m, m, replace = TRUE)
                       suppressWarnings(cor(x[i], y[i], method = "spearman")) })
  rs <- rs[is.finite(rs)]; c(mean(rs), unname(quantile(rs, .025)), unname(quantile(rs, .975)))
}
cor_df <- bind_rows(lapply(terrain_vars, function(v){
  d <- res_csv[is.finite(res_csv[[v]]) & is.finite(res_csv$tilt), ]
  ct <- suppressWarnings(cor.test(d[[v]], d$tilt, method = "spearman", exact = FALSE))
  set.seed(MASTER_SEED); bb <- boot_cor(d[[v]], d$tilt)
  data.frame(variable = v, n = nrow(d), spearman_r = round(unname(ct$estimate),3),
             p = signif(ct$p.value,3), boot_mean = round(bb[1],3),
             ci_lo = round(bb[2],3), ci_hi = round(bb[3],3), signif = (bb[2]>0 | bb[3]<0))
})) |> arrange(desc(abs(spearman_r)))
cat("\n--- Spearman + Bootstrap-CI ---\n"); print(cor_df, row.names = FALSE)
write.csv(cor_df, file.path(OUT,"correlations.csv"), row.names = FALSE)
p_forest <- ggplot(cor_df, aes(boot_mean, reorder(variable, boot_mean))) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = .2) +
  geom_point(aes(colour = signif), size = 3) +
  scale_colour_manual(values = c("TRUE"="#D85A30","FALSE"="#185FA5"), name = "95% CI excludes zero") +
  labs(title = "Rank correlation between terrain metrics and stem tilt",
       subtitle = sprintf("Points: Spearman rho. Bars: 95%% percentile bootstrap interval over stems (%d resamples). Colour marks intervals excluding zero.", N_BOOT),
       x = "Spearman rank correlation with stem tilt (0-1 m zone)", y = NULL) +
  theme_minimal(base_size = 11)
ggsave(file.path(OUT,"bootstrap_forest.png"), p_forest, width = 8, height = 4, dpi = 150)
plot_long <- res_csv |> select(tilt, all_of(terrain_vars)) |>
  pivot_longer(-tilt, names_to = "variable", values_to = "value") |>
  filter(is.finite(value), is.finite(tilt))
p_scatter <- ggplot(plot_long, aes(value, tilt)) +
  geom_point(alpha = .4, colour = "#185FA5", size = 1.3) +
  geom_smooth(method = "lm", colour = "#D85A30", se = TRUE, linewidth = .6, formula = y ~ x) +
  facet_wrap(~ variable, scales = "free_x", ncol = 3) +
  labs(title = "Stem tilt as a function of each terrain metric",
       subtitle = "One panel per metric, all at the primary window scale. Points: individual stems. Line: least squares fit with 95% confidence band.",
       x = "Terrain metric (units differ between panels)",
       y = "Stem tilt in the 0-1 m zone (degrees)") +
  theme_minimal(base_size = 11)
ggsave(file.path(OUT,"scatter_matrix.png"), p_scatter, width = 10, height = 6, dpi = 150)

# --- 5) HAUPTBELEG: Logit P(Tilt>THRESH) ~ TPI ------------------------------
d <- res_csv[is.finite(res_csv$tpi_std) & is.finite(res_csv$tilt), ]
d$steep <- as.integer(d$tilt > THRESH)
g  <- glm(steep ~ tpi_std, family = binomial, data = d)
OR <- exp(coef(g)[["tpi_std"]]); mcf <- 1 - g$deviance/g$null.deviance
cat(sprintf("\nLogit: OR=%.3f (Odds pro SD TPI) | McFadden-R2=%.3f | p=%.2g\n",
            OR, mcf, summary(g)$coef["tpi_std","Pr(>|z|)"]))
p_logit <- ggplot(d, aes(tpi_std, steep)) + geom_jitter(height = .03, alpha = .12) +
  geom_smooth(method = "glm", method.args = list(family = "binomial"), formula = y ~ x) +
  labs(title = "Probability of a stem leaning as a function of topographic position",
       subtitle = sprintf("Points: individual stems, jittered vertically for legibility. Line: logistic fit with 95%% confidence band. Odds ratio %.2f per unit of standardized TPI.", OR),
       x = "Standardized TPI (negative = trough, positive = centre)",
       y = sprintf("Probability that stem tilt exceeds %g degrees", THRESH)) +
  theme_minimal(base_size = 11)
ggsave(file.path(OUT,"logit_tpi.png"), p_logit, width = 7, height = 5, dpi = 150)

# Publikationsabbildung F2 -> plots_mikrorelief.R (liest die Ergebnisdateien
# dieses Laufs; dort steht der Abbildungscode aller Kapitelabbildungen).

# --- 6) Spearman-Hexbin + Boxplots je Klasse --------------------------------
ct <- suppressWarnings(cor.test(d$tpi_std, d$tilt, method = "spearman", exact = FALSE))
p_hex <- ggplot(d, aes(tpi_std, tilt)) + geom_hex(bins = 30) +
  geom_smooth(method = "loess", colour = "red", formula = y ~ x) + scale_fill_viridis_c() +
  labs(title = "Joint distribution of topographic position and stem tilt",
       subtitle = sprintf("Hexagonal bins shaded by stem count; red line is a LOESS smoother. Spearman rho = %.2f, p = %.2g, n = %d.",
                          ct$estimate, ct$p.value, nrow(d)),
       x = "Standardized TPI (negative = trough, positive = centre)",
       y = "Stem tilt in the 0-1 m zone (degrees)", fill = "Stems per bin") + theme_minimal()
ggsave(file.path(OUT,"spearman_hex.png"), p_hex, width = 7, height = 5, dpi = 150)
sub <- droplevels(d[d$steep == 1 & !is.na(d$position_class), ])
kw_sub <- if (nlevels(sub$position_class) >= 2) kruskal.test(tilt ~ position_class, data = sub) else list(p.value = NA)
# FIX (Abbildungsstil): Alle drei Kastengrafiken folgen demselben Muster wie die
# Abbildungen des Methodenvergleichs - kein Titel im Bild, eine Legende, die die
# Klassen benennt, und eine graue Zeile darueber, die Kasten, Linie, Whisker und
# Punkte erklaert. Die Bildunterschrift traegt den Rest.
LAB_CLS  <- c(trough = "Trough (< −1 SD)",
              edge   = "Edge (−1 to +1 SD)",
              center = "Centre (> +1 SD)")
LAB_KURZ <- c(trough = "Trough", edge = "Edge", center = "Centre")
box_note <- function(n, extra = "")
  sprintf("Box: interquartile range; line: median; whiskers: 1.5 × IQR; points: values beyond.\nDiamond: class mean. n = %d stems.%s",
          n, extra)
box_theme <- function()
  ggplot2::theme(plot.subtitle = ggplot2::element_text(size = 8.5, colour = "grey30",
                                                       lineheight = 1.15,
                                                       margin = ggplot2::margin(b = 6)),
                 legend.text = ggplot2::element_text(size = 8.5))
box_klassen <- function(df, lab_n = TRUE) {
  tb <- table(droplevels(df$position_class))
  l  <- if (lab_n) sprintf("%s\n(n = %d)", LAB_KURZ[names(tb)], as.integer(tb)) else LAB_KURZ[names(tb)]
  list(
    ggplot2::geom_boxplot(width = .55, outlier.size = .5, outlier.colour = "grey45",
                          colour = PUB_COL[["neutral"]], linewidth = .45, alpha = .9),
    ggplot2::stat_summary(fun = mean, geom = "point", shape = 23, size = 2.4,
                          fill = "white", colour = PUB_COL[["neutral"]], stroke = .6),
    ggplot2::scale_fill_manual(values = class_cols, labels = LAB_CLS, name = NULL),
    ggplot2::scale_x_discrete(labels = l))
}

p_box <- ggplot(sub, aes(position_class, tilt, fill = position_class)) +
  box_klassen(sub) +
  labs(subtitle = box_note(nrow(sub), sprintf(" Only stems tilted by more than %g degrees; Kruskal-Wallis p = %.2g.",
                                              THRESH, kw_sub$p.value)),
       x = "Microtopographic position class",
       y = "Stem tilt, 0-1 m zone (degrees)") +
  theme_pub() + box_theme()
ggsave(file.path(OUT,"box_geneigt.png"), p_box, width = 7, height = 5, dpi = 150)
dk <- res_csv[is.finite(res_csv$tilt) & !is.na(res_csv$position_class), ]; dk$position_class <- droplevels(dk$position_class)
kw <- kruskal.test(tilt ~ position_class, data = dk); eps2 <- as.numeric(kw$statistic)/(nrow(dk)-1)
cat(sprintf("\nKlassen: Kruskal-Wallis p=%.3g | epsilon^2=%.3f\n", kw$p.value, eps2))

# FIX: Die Kennzahlen je Positionsklasse standen bisher nur in der Abbildung
# (klassen_mittel.png, tilt_by_position_box.png). Fuer das Ergebniskapitel
# werden sie als Tabelle geschrieben - eine Zeile je Klasse, dazu der
# Kruskal-Wallis-Test und epsilon^2 als Spalten.
k1 <- dk |>
  dplyr::group_by(position_class) |>
  dplyr::summarise(n = dplyr::n(),
                   median_deg = round(stats::median(tilt), 2),
                   mean_deg   = round(mean(tilt), 2),
                   q25_deg    = round(unname(stats::quantile(tilt, .25)), 2),
                   q75_deg    = round(unname(stats::quantile(tilt, .75)), 2),
                   share_gt_thresh_pc = round(100 * mean(tilt > THRESH), 1),
                   .groups = "drop")
k1$threshold_deg <- THRESH
k1$kruskal_p     <- signif(kw$p.value, 3)
k1$epsilon2      <- round(eps2, 4)
k1$n_total       <- nrow(dk)
write.csv(k1, file.path(OUT, "K1_position_classes.csv"), row.names = FALSE)

# FIX (Folgetest zum Kruskal-Wallis): Der Test oben sagt nur, DASS sich die drei
# Klassen unterscheiden, nicht WELCHE. Fuer die Aussage "Senke und Flanke sind
# nicht zu trennen, die Kuppe faellt heraus" braucht es den paarweisen
# Vergleich. Wilcoxon-Rangsummentest je Paar, Holm-Korrektur fuer drei Tests
# (Holm 1979), Effektstaerke r = |Z| / sqrt(n1 + n2) aus der
# Normalapproximation. Dieselben Daten wie K1, keine weitere Annahme.
.paare <- list(c("trough", "edge"), c("trough", "center"), c("edge", "center"))
.pw <- do.call(rbind, lapply(.paare, function(pr) {
  x <- dk$tilt[dk$position_class == pr[1]]; y <- dk$tilt[dk$position_class == pr[2]]
  w <- stats::wilcox.test(x, y, exact = FALSE)
  z <- stats::qnorm(w$p.value / 2)
  data.frame(klasse_a = pr[1], klasse_b = pr[2], n_a = length(x), n_b = length(y),
             median_a = round(stats::median(x), 2), median_b = round(stats::median(y), 2),
             W = unname(w$statistic), p_voll = w$p.value,
             r = round(abs(z) / sqrt(length(x) + length(y)), 3))
}))
# Holm auf den ungerundeten p-Werten, erst danach runden.
.pw$p_holm <- signif(stats::p.adjust(.pw$p_voll, method = "holm"), 3)
.pw$p_roh  <- signif(.pw$p_voll, 3); .pw$p_voll <- NULL
.pw$signifikant <- .pw$p_holm < 0.05
write.csv(.pw, file.path(OUT, "K2_pairwise_classes.csv"), row.names = FALSE)
cat("\n--- Paarweise Klassenvergleiche (Wilcoxon, Holm) ---\n"); print(.pw, row.names = FALSE)
p_box_all <- ggplot(dk, aes(position_class, tilt, fill = position_class)) +
  box_klassen(dk) +
  labs(subtitle = box_note(nrow(dk), sprintf(" Classes from the standardized topographic position index at ±1 SD; Kruskal-Wallis p = %.2g, epsilon squared = %.3f.",
                                             kw$p.value, eps2)),
       x = "Microtopographic position class",
       y = "Stem tilt, 0-1 m zone (degrees)") +
  theme_pub() + box_theme()
ggsave(file.path(OUT,"tilt_by_position_box.png"), p_box_all, width = 7, height = 5, dpi = 150)

# Publikationsabbildung F1 -> plots_mikrorelief.R (liest die Ergebnisdateien
# dieses Laufs; dort steht der Abbildungscode aller Kapitelabbildungen).








# --- 7) RICHTUNG: zirkulaer + auf/ab konventionsfrei (Konvexitaets-Null) -----
# FIX: gesamte Richtungs-Analyse NUR fuer geneigte Baeume (tilt > THRESH).
#      Azimut quasi-aufrechter Baeume ist Rauschen -> wuerde Rose/Rayleigh/cor.circ verwaessern.
# FIX: Slope-Aspect auf der ~1.5-m-Skala (aspect_1p6m beim 0.15-m-DTM) - konsistent mit 7b/7c.
# FIX: Skalenspalte aus PTAG ableiten statt "1p[56]m" zu raten (aufloesungsrobust,
#      liefert fuer das 0.15-m-DTM exakt dieselbe Spalte wie bisher: aspect_1p6m).
pick_col <- function(base, fallback) {
  k <- if (!is.na(PTAG)) paste0(base, "_", PTAG) else NA_character_
  if (!is.na(k) && k %in% names(res_csv)) k else fallback
}
asp_col <- pick_col("aspect", "aspect_stem")
cat(sprintf("Richtungs-Aspect-Spalte: %s\n", asp_col))
dc <- res_csv[is.finite(res_csv$azimuth) & is.finite(res_csv[[asp_col]]) &
              is.finite(res_csv$tpi_std) & is.finite(res_csv$tilt) & res_csv$tilt > THRESH, ]
az  <- circular::circular(dc$azimuth,    units = "degrees", modulo = "2pi")
asp <- circular::circular(dc[[asp_col]], units = "degrees", modulo = "2pi")
ray <- circular::rayleigh.test(az)
cc  <- circular::cor.circular(az, asp, test = TRUE)   # KOPPLUNGSSTAERKE, nicht auf/ab
cat(sprintf("\nRichtung (nur Tilt>%g, n=%d): Rayleigh r=%.3f p=%.3g | cor.circ(Fall~Aspect) r=%.3f p=%.3g [Kopplung]\n",
            THRESH, nrow(dc), ray$statistic, ray$p.value, cc$cor, cc$p.value))
geo <- function(x) circular::circular(x, units = "degrees", modulo = "2pi", template = "geographics")
png(file.path(OUT,"rose_diagram.png"), width = 1000, height = 520, res = 130)
par(mfrow = c(1,2), mar = c(1,1,3,1))
circular::rose.diag(geo(dc$azimuth),     bins = 16, prop = 1.6, col = "#185FA5", main = sprintf("Direction of lean\n(stems tilted > %g deg, n = %d)", THRESH, nrow(dc)))
circular::rose.diag(geo(dc[[asp_col]]), bins = 16, prop = 1.6, col = "#D85A30", main = sprintf("Terrain aspect at the stem base\n(downslope direction, scale %s)", asp_col))
dev.off()
circ_lin_R <- function(x, th){ th <- th*pi/180
  rxc <- cor(x,cos(th)); rxs <- cor(x,sin(th)); rcs <- cor(cos(th),sin(th))
  sqrt((rxc^2+rxs^2-2*rxc*rxs*rcs)/(1-rcs^2)) }
obsR <- circ_lin_R(dc$tpi_std, dc$azimuth)
set.seed(MASTER_SEED); permR <- replicate(N_PERM, circ_lin_R(sample(dc$tpi_std), dc$azimuth))
cat(sprintf("Mardia circ-lin R (TPI->Richtung)=%.3f perm-p=%.3f\n", obsR, (1+sum(permR>=obsR))/(1+N_PERM)))
# =============================================================================
# AUF/AB MIT KONVEXITAETS-NULLMODELL  -  warum hier zufaellige Azimute gezogen
# werden. Dies ist die methodisch heikelste Stelle der ganzen RQ3-Analyse.
# -----------------------------------------------------------------------------
# MESSUNG. Fuer jeden geneigten Stamm wird die DTM-Hoehe am Stammfuss mit der
# Hoehe an einem Punkt STEP_M in Fallrichtung verglichen. Negative Differenz =
# bergab. Gerechnet wird AUSSCHLIESSLICH mit Hoehen; es geht keine Expositions-
# konvention ein. Genau darum ist dieser Test belastbar, wo cor.circular es
# nicht ist - jene Groesse ist invariant gegen einen konstanten Winkelversatz
# und misst deshalb nur KOPPLUNGSSTAERKE, nie auf/ab.
#
# DAS PROBLEM. Die naheliegende Nullerwartung "50 % der Staemme zeigen bergab"
# ist FALSCH. Ein Stamm steht nicht auf einer Ebene, sondern auf einem Bult, an
# einer Flanke oder in einer Senke. Davon haengt ab, wie viele Richtungen von
# ihm aus ueberhaupt abwaerts fuehren. An diesen Daten nachgerechnet (543
# geneigte Staemme, alle 360 Richtungen je Stamm ausgewertet):
#
#     Anteil ALLER Richtungen, die von einem Stamm aus bergab fuehren
#       Minimum   0.00    (in einer Senke: jede Richtung geht aufwaerts)
#       10 %      0.22
#       Median    0.66
#       90 %      0.93
#       Maximum   1.00    (auf einer Kuppe: jede Richtung geht abwaerts)
#       Mittel    0.616
#
#     71 % der Staemme haben eine Baseline ueber 50 %. Das ist die Konvexitaet:
#     Baeume bevorzugen erhoehte, besser drainierte Standorte, und von einer
#     Erhebung aus fuehrt die Mehrzahl der Richtungen nach unten.
#
#     Je Positionsklasse noch deutlicher: center 76.9 %, edge 60.3 %,
#     trough 31.3 %. Aus einer Senke heraus fuehren die MEISTEN Richtungen
#     bergAUF. Eine einzige feste Schwelle kann es also gar nicht geben.
#
# DIE LOESUNG. Das Nullmodell zieht fuer jeden Stamm einen gleichverteilt
# zufaelligen Azimut - an DERSELBEN Position, auf DEMSELBEN DTM, mit derselben
# Schrittweite und derselben Stichprobengroesse. Randomisiert wird
# ausschliesslich die RICHTUNG. Die Nullhypothese lautet damit praezise:
#
#     Die Fallrichtung eines Stammes ist unabhaengig davon, wo an seinem
#     Standort es bergab geht.
#
# Warum simulieren und nicht einfach 0.616 einsetzen? Drei Gruende:
#   (1) Die Baseline ist keine Zahl, sondern eine breite, schiefe Verteilung
#       von 0 bis 1. Ein Mittelwert beschreibt keinen einzigen realen Stamm.
#   (2) Auch bei wahrer Baseline 0.616 streut das Ergebnis von 543 Ziehungen.
#       Die Simulation liefert dieses Toleranzband mit - ohne das gaebe es
#       einen Vergleichswert, aber keinen Test.
#   (3) Das DTM ist keine glatte Flaeche. Die Simulation fragt exakt dieselben
#       Rasterwerte ab wie die Beobachtung, samt Interpolationsartefakten.
#
# KONTROLLE. Simuliertes Nullmittel und analytisch bestimmte Geometrie-Baseline
# stimmen auf die Nachkommastelle ueberein (beide 61.6 %). Das ist der Nachweis,
# dass das Nullmodell misst, was es messen soll.
#
# WAS DER NAIVE TEST ERGEBEN HAETTE (dieselben Daten):
#     Binomialtest gegen 50 %      p = 9.1e-07   <- Scheinbefund
#     Binomialtest gegen 61.6 %    p = 0.659
#     Permutationstest             p = 0.737     <- das berichtete Ergebnis
# Der naive Test prueft nicht das Verhalten der Baeume, sondern die Form des
# Bodens - und die ist keine Hypothese, sondern eine Voraussetzung.
#
# VERALLGEMEINERUNG: Jeder Richtungstest auf nicht-ebenem Gelaende braucht ein
# aus dem Gelaende selbst erzeugtes Nullmodell.
# =============================================================================
dch <- dc[dc$tilt > THRESH, ]   # dc ist bereits auf tilt>THRESH gefiltert -> identisch mit dc
base_z <- terra::extract(dtm, cbind(dch$easting, dch$northing))[,1]
dz_dir <- function(a){ ex <- dch$easting + STEP_M*sin(a*pi/180); ny <- dch$northing + STEP_M*cos(a*pi/180)
  terra::extract(dtm, cbind(ex, ny))[,1] - base_z }
dz_obs <- dz_dir(dch$azimuth); obs_down <- mean(dz_obs < 0, na.rm = TRUE)
set.seed(MASTER_SEED); null_down <- replicate(N_NULL, mean(dz_dir(runif(nrow(dch),0,360)) < 0, na.rm = TRUE))
p_down <- (1 + sum(null_down >= obs_down)) / (1 + N_NULL)
cat(sprintf("Auf/ab (Tilt>%g, n=%d): hangab beob=%.1f%% vs Null=%.1f%% [%.1f-%.1f] -> p=%.3f (%s)\n",
            THRESH, nrow(dch), 100*obs_down, 100*mean(null_down),
            100*quantile(null_down,.025), 100*quantile(null_down,.975), p_down,
            ifelse(p_down < 0.05, "echte Hangab-Praeferenz", "Konvexitaets-Artefakt")))


# Publikationsabbildung F6 -> plots_mikrorelief.R (liest die Ergebnisdateien
# dieses Laufs; dort steht der Abbildungscode aller Kapitelabbildungen).

# --- 7d) AUF/AB JE POSITIONSKLASSE (mit klassenspezifischem Nullmodell) ------
# Der Gesamttest koennte einen Klasseneffekt verdecken: Kuppenstaemme haben eine
# sehr hohe Geometrie-Baseline und dominieren den Mittelwert. Auf Flanken ist die
# Hangrichtung am besten definiert - wenn Schwerkraft irgendwo wirkt, dann dort.
# Deshalb wird derselbe Test je Klasse wiederholt, jeweils mit dem NULLMODELL
# DIESER Klasse. Die Geometrie-Spalte macht sichtbar, wie stark die Baseline
# zwischen den Klassen auseinanderlaeuft.
null_by <- function(x, lab) {
  n <- nrow(x)
  if (n < 20L) return(data.frame(gruppe = lab, n = n, beob = NA, null_mittel = NA,
                                 null_lo = NA, null_hi = NA, geometrie = NA,
                                 p = NA, rayleigh_r = NA, rayleigh_p = NA))
  bz <- terra::extract(dtm, cbind(x$easting, x$northing))[, 1]
  dzf <- function(a) {
    ex <- x$easting  + STEP_M * sin(a * pi / 180)
    ny <- x$northing + STEP_M * cos(a * pi / 180)
    terra::extract(dtm, cbind(ex, ny))[, 1] - bz
  }
  obs <- mean(dzf(x$azimuth) < 0, na.rm = TRUE)
  set.seed(MASTER_SEED)
  nul <- replicate(N_NULL, mean(dzf(runif(n, 0, 360)) < 0, na.rm = TRUE))
  geo <- mean(rowMeans(sapply(seq(0, 355, 5), function(a) dzf(a) < 0), na.rm = TRUE), na.rm = TRUE)
  ry  <- circular::rayleigh.test(circular::circular(x$azimuth, units = "degrees", modulo = "2pi"))
  data.frame(gruppe = lab, n = n, beob = round(100*obs, 1),
             null_mittel = round(100*mean(nul), 1),
             null_lo = round(100*unname(quantile(nul, .025)), 1),
             null_hi = round(100*unname(quantile(nul, .975)), 1),
             geometrie = round(100*geo, 1),
             p = round((1 + sum(nul >= obs)) / (1 + N_NULL), 3),
             rayleigh_r = round(unname(ry$statistic), 3),
             rayleigh_p = signif(ry$p.value, 3))
}
dpc7 <- dch[!is.na(dch$position_class), ]
r7d <- rbind(
  null_by(dpc7,                                                  "all leaning stems"),
  null_by(dpc7[dpc7$position_class %in% c("edge","trough"), ],   "edge + trough"),
  null_by(dpc7[dpc7$position_class == "edge", ],                 "edge only"),
  null_by(dpc7[dpc7$position_class == "trough", ],               "trough only"),
  null_by(dpc7[dpc7$position_class == "center", ],               "center only"))
cat("\n--- Auf/ab je Positionsklasse (Anteile in %) ---\n")
print(r7d, row.names = FALSE)
write.csv(r7d, file.path(OUT, "direction_by_position_null.csv"), row.names = FALSE)
cat("  Lesart: 'geometrie' ist der Anteil ALLER Richtungen, der von diesen Standorten\n")
cat("  aus bergab fuehrt - die korrekte Nullerwartung. 50 % waere in keiner Klasse richtig.\n")


# --- 7b) VERGLEICHENDE ROSEN: 4 Gruppen (Tilt x Slope) in EINER Abbildung -----
SLOPE_MIN <- 10   # Hangneigungs-Schwelle [deg]
# FIX: Slope/Aspect der Rosen auf der ~1.5-m-Skala (11x11 Zellen = 1.65 m beim 0.15-m-DTM).
#      Spalten aus extract_terrain_multiscale.R: aspect_1p6m / slope_1p6m (bzw. _1p5m beim 0.5-m-DTM).
asp_col <- pick_col("aspect", "aspect_stem")   # FIX (siehe Abschnitt 7)
slp_col <- pick_col("slope",  "slope")         # FIX
cat(sprintf("Rosen-Skala: aspect='%s' | slope='%s'\n", asp_col, slp_col))
geo <- function(x) circular::circular(x, units = "degrees", modulo = "2pi", template = "geographics")
db  <- res_csv[is.finite(res_csv$azimuth) & is.finite(res_csv[[asp_col]]) &
                 is.finite(res_csv[[slp_col]]) & is.finite(res_csv$tilt), ]

grp <- list(
  list(lab = sprintf("tilt>%g (alle slopes)",  THRESH),            sub = db[db$tilt >  THRESH, ]),
  list(lab = sprintf("tilt>%g & slope>%g",      THRESH, SLOPE_MIN), sub = db[db$tilt >  THRESH & db[[slp_col]] > SLOPE_MIN, ]),
  list(lab = sprintf("tilt<=%g & slope>%g",     THRESH, SLOPE_MIN), sub = db[db$tilt <= THRESH & db[[slp_col]] > SLOPE_MIN, ]),
  list(lab = sprintf("tilt<=%g (alle slopes)",  THRESH),           sub = db[db$tilt <= THRESH, ])
)

png(file.path(OUT, "rose_diagram_compare.png"), width = 1000, height = 1950, res = 130)
par(mfrow = c(4, 2), mar = c(1, 1, 4, 1))
for (gr in grp) {            # FIX: NICHT 'g' (ueberschriebe das Logit-Modell aus Abschnitt 5!)
  s <- gr$sub; n <- nrow(s)
  az  <- circular::circular(s$azimuth,    units = "degrees", modulo = "2pi")
  asp <- circular::circular(s[[asp_col]], units = "degrees", modulo = "2pi")
  ry  <- if (n >= 3) circular::rayleigh.test(az) else list(statistic = NA, p.value = NA)
  cc2 <- if (n >= 3) suppressWarnings(circular::cor.circular(az, asp, test = TRUE)) else list(cor = NA, p.value = NA)
  circular::rose.diag(geo(s$azimuth),    bins = 16, prop = 1.6, col = "#185FA5",
                      main = sprintf("Direction of lean\n%s\n(n = %d, Rayleigh p = %.2g)", gr$lab, n, ry$p.value))
  circular::rose.diag(geo(s[[asp_col]]), bins = 16, prop = 1.6, col = "#D85A30",
                      main = sprintf("Slope aspect (%s)\ncor.circ(Fall~Aspect) r=%.2f p=%.2g", asp_col, cc2$cor, cc2$p.value))
}
dev.off()
cat(sprintf("[gespeichert] %s\n", file.path(OUT, "rose_diagram_compare.png")))





# --- 7c) ROSEN JE POSITIONSKLASSE (nur geneigte Baeume >THRESH) ---------------
# nutzt dieselbe ~1.5-m-Rosen-Skala (asp_col) wie 7b; Fallback falls 7c standalone laeuft
if (!exists("asp_col")) asp_col <- pick_col("aspect", "aspect_stem")   # FIX
geo <- function(x) circular::circular(x, units = "degrees", modulo = "2pi", template = "geographics")
dpc <- res_csv[is.finite(res_csv$azimuth) & is.finite(res_csv[[asp_col]]) &   #FENSTERGRÖ?E ANPASSEN!
                 is.finite(res_csv$tilt) & res_csv$tilt > THRESH & !is.na(res_csv$position_class), ]
cls_levels <- c("trough", "edge", "center")   # Senke -> Flanke -> Kuppe

png(file.path(OUT, "rose_diagram_position.png"), width = 1000, height = 1500, res = 130)
par(mfrow = c(3, 2), mar = c(1, 1, 4, 1))
for (cl in cls_levels) {
  s <- dpc[as.character(dpc$position_class) == cl, ]; n <- nrow(s)
  az  <- circular::circular(s$azimuth,    units = "degrees", modulo = "2pi")
  asp <- circular::circular(s[[asp_col]], units = "degrees", modulo = "2pi")
  ry  <- if (n >= 3) circular::rayleigh.test(az) else list(p.value = NA)
  cc2 <- if (n >= 3) suppressWarnings(circular::cor.circular(az, asp, test = TRUE)) else list(cor = NA, p.value = NA)
  circular::rose.diag(geo(s$azimuth),     bins = 16, prop = 1.6, col = "#185FA5",
                      main = sprintf("Direction of lean\nposition class: %s (tilt > %g deg)\n(n = %d, Rayleigh p = %.2g)", cl, THRESH, n, ry$p.value))
  circular::rose.diag(geo(s[[asp_col]]), bins = 16, prop = 1.6, col = "#D85A30",
                      main = sprintf("Slope aspect (%s)\ncor.circ(Fall~Aspect) r=%.2f p=%.2g", asp_col, cc2$cor, cc2$p.value))
}
dev.off()
cat(sprintf("[gespeichert] %s\n", file.path(OUT, "rose_diagram_position.png")))





# --- 8) RAUM: Moran's I + LISA (OHNE FDR) + Cluster-Karte --------------------
dm <- res_csv[is.finite(res_csv$tilt) & is.finite(res_csv$easting) & is.finite(res_csv$northing), ]
lw <- spdep::nb2listw(spdep::knn2nb(spdep::knearneigh(as.matrix(dm[, c("easting","northing")]), k = 8), sym = TRUE), style = "W")
set.seed(MASTER_SEED)
mc   <- spdep::moran.mc(dm$tilt, lw, nsim = 999)
lisa <- spdep::localmoran(dm$tilt, lw)
dm$lisa_p <- lisa[, ncol(lisa)]      # OHNE FDR (bewusst -> exploratorisch)
xz <- as.numeric(scale(dm$tilt)); lagz <- spdep::lag.listw(lw, xz); sig <- dm$lisa_p < .05
dm$cluster <- "n.s."
dm$cluster[sig & xz>0 & lagz>0] <- "High-High (Hotspot)"
dm$cluster[sig & xz<0 & lagz<0] <- "Low-Low (Coldspot)"
dm$cluster[sig & xz>0 & lagz<0] <- "High-Low (Outlier)"
dm$cluster[sig & xz<0 & lagz>0] <- "Low-High (Outlier)"
n_hot <- sum(dm$cluster == "High-High (Hotspot)")
cat(sprintf("\nRaum: Moran I=%.3f p=%.3g | LISA-Hotspots (p<.05, OHNE FDR): %d/%d\n",
            mc$statistic, mc$p.value, n_hot, nrow(dm)))
# FIX (Mehrfachvergleiche): Die unkorrigierte LISA-Zahl bleibt unveraendert (kein
# Eingriff in bestehende Ergebnisse), aber die BH-korrigierte Zahl wird DANEBEN
# berichtet und gespeichert. Frueher hat der Hotspot-Befund die FDR-Korrektur
# nicht ueberlebt -> im Kapitel ist die korrigierte Zahl die zu zitierende.
dm$lisa_q <- p.adjust(dm$lisa_p, method = "BH")
sig_q     <- dm$lisa_q < .05
n_hot_fdr <- sum(sig_q & xz > 0 & lagz > 0)
cat(sprintf("        LISA-Hotspots MIT BH-Korrektur (q<.05): %d/%d  <- diese Zahl berichten\n",
            n_hot_fdr, nrow(dm)))
write.csv(data.frame(kriterium = c("p<0.05 (unkorrigiert)", "q<0.05 (BH/FDR)"),
                     hotspots  = c(n_hot, n_hot_fdr), n = nrow(dm),
                     moran_I   = round(unname(mc$statistic), 4), moran_p = mc$p.value),
          file.path(OUT, "lisa_fdr_check.csv"), row.names = FALSE)
p_lisa <- ggplot(dm, aes(easting, northing, colour = cluster)) + geom_point(size = 1.3) +
  scale_colour_manual(values = c("High-High (Hotspot)"="#D7191C","Low-Low (Coldspot)"="#2C7BB6",
    "High-Low (Outlier)"="#FDAE61","Low-High (Outlier)"="#ABD9E9","n.s."="grey85")) + coord_equal() +
  labs(title = sprintf("LISA clusters of tilt (Moran I=%.3f, p=%.3g)", mc$statistic, mc$p.value),
       x = "Easting (m)", y = "Northing (m)", colour = "Cluster") + theme_minimal(base_size = 11)
ggsave(file.path(OUT,"D2_lisa_clustermap.png"), p_lisa, width = 9, height = 7, dpi = 150)
# Hotspot x Position (dynamisches Label, KEIN hartkodiertes p)
dm$position_class <- cut(dm$tpi_std, c(-Inf,-1,1,Inf), labels = c("trough","edge","center"))
if (n_hot >= 5) {
  hh <- dm[dm$cluster == "High-High (Hotspot)", ]
  chi <- suppressWarnings(chisq.test(table(dm$cluster == "High-High (Hotspot)", dm$position_class)))
  cat(sprintf("Hotspot x Position: chi^2=%.2f p=%.3f (exploratorisch, OHNE FDR)\n", chi$statistic, chi$p.value))
  lev <- c("trough","edge","center")
  prop_df <- bind_rows(
    data.frame(gruppe = "High-High hotspots", position_class = lev,
               anteil = as.numeric(prop.table(table(factor(hh$position_class, lev))))),
    data.frame(gruppe = "All trees", position_class = lev,
               anteil = as.numeric(prop.table(table(factor(dm$position_class, lev))))))
  prop_df$position_class <- factor(prop_df$position_class, levels = lev)
  p_hot <- ggplot(prop_df, aes(position_class, anteil, fill = gruppe)) +
    geom_col(position = position_dodge(.7), width = .6) +
    geom_text(aes(label = scales::percent(anteil,1)), position = position_dodge(.7), vjust = -.3, size = 3) +
    scale_y_continuous(labels = scales::percent) +
    scale_fill_manual(values = c("High-High hotspots"="#D7191C","All trees"="grey70")) +
    labs(title = "Composition of local high-value tilt clusters compared with the full sample",
         subtitle = sprintf("Bars: proportion of stems per position class. Red = local high-high clusters (n = %d), grey = all stems (n = %d). Chi-square p = %.3f, uncorrected for multiple testing and therefore exploratory only.",
                            nrow(hh), nrow(dm), chi$p.value),
         x = "Position class (trough | edge | centre)", y = "Proportion of stems", fill = NULL) +
    theme_minimal(base_size = 12)
  ggsave(file.path(OUT,"hotspot_position.png"), p_hot, width = 7, height = 5, dpi = 150)
} else cat("Zu wenige Hotspots (<5) fuer Hotspot x Position.\n")

# --- 9) MAGNITUDE: Regression (entkollinearisiert, VIF) + Importance --------
vars <- intersect(c("tpi_std","slope","roughness","tri","curvature_plan","vrm"), names(res_csv))
dr <- res_csv[complete.cases(res_csv[, c("tilt", vars)]), ]
dr[vars] <- scale(dr[vars])
mod_full <- lm(reformulate(vars, "tilt"), data = dr)            # alle vorhandenen Terrain-Vars
# Reduziertes a-priori-Modell: Position + Kruemmung + Rauigkeit (mit MultiscaleDTM alle VIF~1)
red_vars <- intersect(c("tpi_std","curvature_plan","vrm"), vars)
if (!"vrm" %in% red_vars && "roughness" %in% vars) red_vars <- c(red_vars, "roughness")  # Fallback ohne MultiscaleDTM
mod_red  <- lm(reformulate(red_vars, "tilt"), data = dr)
cat("\n--- Magnitude: VIF Vollmodell ---\n"); print(round(car::vif(mod_full),2))
cat(sprintf("Reduziert (%s): R2=%.1f%%\n", paste(red_vars, collapse=" + "), 100*summary(mod_red)$r.squared))
print(round(summary(mod_red)$coefficients, 4))
co <- as.data.frame(summary(mod_red)$coefficients)[-1,,drop=FALSE]; co$var <- rownames(co)
co$lo <- co$Estimate - 1.96*co$`Std. Error`; co$hi <- co$Estimate + 1.96*co$`Std. Error`
p_coef <- ggplot(co, aes(Estimate, var)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_pointrange(aes(xmin = lo, xmax = hi)) +
  labs(title = "Estimated terrain effects on stem tilt, reduced model",
       subtitle = sprintf("Points: regression coefficients for standardized predictors. Bars: 95%% confidence interval. The model accounts for %.1f%% of the variance in tilt.",
                          100*summary(mod_red)$r.squared),
       x = "Change in stem tilt per 1 SD of the predictor (degrees)", y = NULL) +
  theme_minimal(base_size = 11)
ggsave(file.path(OUT,"D3_koeffizienten.png"), p_coef, width = 7, height = 4, dpi = 150)
set.seed(MASTER_SEED)
D <- dr[, c("tilt", vars)]
betas <- replicate(N_BOOT, coef(lm(tilt ~ ., data = D[sample(nrow(D), replace = TRUE), ]))[-1])
imp <- data.frame(var = vars, beta = rowMeans(betas), se = apply(betas,1,sd))
imp$t <- imp$beta/imp$se; imp$vif <- car::vif(mod_full)[vars]
imp$reliable <- ifelse(imp$vif < 5, "ok (VIF<5)", "UNRELIABLE (VIF>5)")
imp <- imp[order(-abs(imp$t)), ]
cat("\n--- Feature-Importance (Bootstrap-t; VIF beachten!) ---\n"); print(imp, row.names = FALSE)
p_imp <- ggplot(imp, aes(t, reorder(var, abs(t)), colour = reliable)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") + geom_point(size = 4) +
  scale_colour_manual(values = c("ok (VIF<5)"="#2C7BB6","UNRELIABLE (VIF>5)"="#D7191C")) +
  labs(title = "Relative importance of terrain predictors in the full model",
       subtitle = "Points: bootstrap coefficient divided by its bootstrap standard error; larger absolute values indicate a more firmly determined effect. Red points are inflated by collinearity (VIF > 5) and must not be interpreted individually.",
       x = "Bootstrap t-value (coefficient / standard error)", y = NULL, colour = NULL) +
  theme_minimal(base_size = 11)
ggsave(file.path(OUT,"D4_importance_forest.png"), p_imp, width = 8, height = 4, dpi = 150)

# --- 10) KARTEN: Hillshade + Fallrichtung; Microrelief + Tilt ---------------
slope_rad  <- terra::terrain(dtm, v = "slope",  unit = "radians", neighbors = 8)
aspect_rad <- terra::terrain(dtm, v = "aspect", unit = "radians", neighbors = 8)
hill <- terra::shade(slope_rad, aspect_rad, angle = 45, direction = 315)
if (terra::ncell(hill) > 8e5) hill <- terra::aggregate(hill, fact = ceiling(sqrt(terra::ncell(hill)/8e5)), fun = "mean", na.rm = TRUE)
hill_df <- as.data.frame(hill, xy = TRUE); names(hill_df)[3] <- "shade"
res_map <- res_csv |> filter(is.finite(tilt), is.finite(azimuth), !is.na(position_class))
amax <- max(res_map$tilt, na.rm = TRUE); span <- max(diff(range(res_map$easting)), diff(range(res_map$northing)))
res_map <- res_map |> mutate(len = (tilt/amax)*(0.03*span),
  xend = easting + len*sin(azimuth*pi/180), yend = northing + len*cos(azimuth*pi/180))
p_map <- ggplot() +
  geom_raster(data = hill_df, aes(x, y, fill = shade), show.legend = FALSE) +
  scale_fill_gradient(low = "grey20", high = "grey96") +
  geom_segment(data = res_map, aes(easting, northing, xend = xend, yend = yend),
               colour = "grey10", linewidth = .3, arrow = grid::arrow(length = grid::unit(.05,"cm"))) +
  geom_point(data = res_map, aes(easting, northing, colour = position_class, size = tilt), alpha = .85) +
  scale_colour_manual(values = class_cols, name = "Position") +
  scale_size_continuous(name = sprintf("%s (deg)", TILT_COL), range = c(.4,3.5)) + coord_equal() +
  labs(title = "Position and direction of lean of individual stems on the terrain model",
       subtitle = sprintf("Background: hillshade of the terrain model. Point colour: position class; point size: tilt. n = %d stems.",
                          nrow(res_map)),
       x = "Easting (m)", y = "Northing (m)") + theme_minimal(base_size = 11)
ggsave(file.path(OUT,"tilt_map_on_dtm.png"), p_map, width = 10, height = 8, dpi = 150)
microrel_df <- as.data.frame(microrel_r, xy = TRUE); names(microrel_df)[3] <- "value"
microrel_df <- microrel_df[is.finite(microrel_df$value), ]
p_spatial <- ggplot() +
  geom_raster(data = microrel_df, aes(x, y, fill = value)) +
  geom_point(data = res_map, aes(easting, northing, size = tilt), shape = 21, colour = "white", fill = "#D85A30", alpha = .7, stroke = .4) +
  scale_fill_viridis_c(name = "Microrelief (m)", option = "magma", direction = -1) +
  scale_size_continuous(name = sprintf("%s (deg)", TILT_COL), range = c(.5,5)) + coord_equal() +
  labs(title = "Spatial distribution of local relief amplitude and stem tilt",
       subtitle = "Raster: elevation range within a moving window, a measure of local relief amplitude. Circles: stem positions, sized by tilt in the 0-1 m zone.",
       x = "Easting (m)", y = "Northing (m)") +
  theme_minimal(base_size = 11)
ggsave(file.path(OUT,"spatial_map.png"), p_spatial, width = 9, height = 7, dpi = 150)

# --- 11) ZUSAMMENFASSUNG ----------------------------------------------------
summary_tab <- data.frame(
  analyse = c("Logit","Logit","Spearman(TPI)","Magnitude","Klassen","Richtung","Richtung","Raum"),
  groesse = c(sprintf("OR@%gdeg",THRESH),"McFadden R2","rho","R2","epsilon^2",
              "cor.circ(Kopplung)","auf/ab % (Null-p)","Moran I"),
  wert = round(c(OR, mcf, unname(ct$estimate), summary(mod_red)$r.squared, eps2,
                 cc$cor, 100*obs_down, unname(mc$statistic)), 4),
  # FIX: p wird nie als exakt 0 ausgewiesen (nicht zitierfaehig) -> Untergrenze
  p = signif(vapply(c(summary(g)$coef["tpi_std","Pr(>|z|)"], NA, ct$p.value, NA, kw$p.value,
               cc$p.value, p_down, mc$p.value), fmt_p, numeric(1)), 3))
cat("\n=== ZUSAMMENFASSUNG ===\n"); print(summary_tab, row.names = FALSE)
write.csv(summary_tab, file.path(OUT,"stats_summary.csv"), row.names = FALSE)
write.csv(res_csv, file.path(OUT,"res_terrain_selfcontained.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(OUT,"microrelief_sessionInfo.txt"))
cat(sprintf("\n[fertig] Ergebnisse in: %s\n", OUT))






# --- 12) FELDVALIDIERUNG ----------------------------------------------------
# FIX: Der frueher hier angehaengte Feldvergleich ist in ein eigenes Skript
# ausgelagert:  files_production/microrelief_field_validation.R
# Gruende: (a) er schrieb nach matched_field_analysis/ statt nach OUT, wodurch
# model_vs_field.csv und die uebrigen Ergebnisse aus verschiedenen Laeufen
# stammten; (b) seine beiden abschliessenden ggplot()-Aufrufe hatten weder
# ggsave() noch print() und erzeugten unter source() nichts; (c) er berichtete
# Spearman bei n=5 ohne jede Unsicherheit. Aufruf nach diesem Skript:
#     source("files_production/rq3_microrelief/microrelief_field_validation.R")
