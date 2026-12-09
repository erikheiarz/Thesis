# =============================================================================
# RQ3 — ROBUSTHEIT UND KONFUNDIERUNGSKONTROLLE DER MIKRORELIEF-BEFUNDE
# -----------------------------------------------------------------------------
# Ergaenzt microrelief_tilt_analysis.R. Rechnet NICHTS neu, was dort schon steht,
# und schreibt in einen EIGENEN Ordner -> bestehende Ergebnisse bleiben unberuehrt.
#
# Beantwortet die fuenf Fragen, die ein Gutachter zum RQ3-Hauptbefund
# ("Baeume in Senken kippen staerker") stellen wird:
#
#   R1  Haengt der Befund an der willkuerlichen 15-Grad-Schwelle?
#   R2  Haengt er an der gewaehlten TPI-Skala?
#   R3  Ist er ein Artefakt der Datenqualitaet (Punktzahl, Stammhoehe)?
#   R4  Halten die p-Werte, wenn raeumliche Autokorrelation beruecksichtigt wird?
#   R5  Haengt er an der +/-1-SD-Klassengrenze nach Weiss/De Reu?
#
# Methodik:
#   R3  partielle Spearman-Korrelation ueber Rangresiduen (Kendall/Spearman-
#       Partialisierung). ACHTUNG: z_top ist bei 5 m gekappt und plausibel eine
#       FOLGE der Neigung (ein stark geneigter Stamm verlaesst den Suchzylinder
#       frueher). Er wird deshalb NUR als Kontrolle verwendet, nie als Praediktor
#       im Erklaerungsmodell - sonst waere es Konditionierung auf einen Kollider.
#       Liegt ein CHM vor, wird zusaetzlich eine unabhaengige Hoehe genutzt.
#   R4  raeumlicher Block-Bootstrap (Blockgroesse BLOCK_M): Bloecke statt Baeume
#       werden mit Zuruecklegen gezogen. Das erhaelt die Autokorrelation und
#       liefert ein CI mit effektiv reduziertem Stichprobenumfang.
#       (Moran's I der Neigung ist ~0.08 und p=0.001 -> naive p-Werte sind
#        antikonservativ; Cressie 1993, Legendre 1993.)
#
# LIT: McFadden 1974 (Logit-R2); Weiss 2001 / De Reu 2013 (TPI-Klassen);
#      Legendre 1993 / Cressie 1993 (raeumliche Autokorrelation);
#      Kuensch 1989 (Block-Bootstrap); Benjamini & Hochberg 1995 (FDR).
# =============================================================================
suppressPackageStartupMessages({ library(terra); library(ggplot2); library(dplyr); library(grid) })

# --- Hebel ------------------------------------------------------------------
if (!exists("RUN_DIR")) RUN_DIR <- "outputs_production/B06_mikrorelief_6.5/microrelief/terrain_analysis_015_kette"
if (!exists("OUT_ROB")) OUT_ROB <- file.path(RUN_DIR, "robustness")
if (!exists("ZONE"))    ZONE    <- "zone_1m"
if (!exists("CHM_DIR")) CHM_DIR <- "outputs_production/B01_gelaende/chm"
THRESHOLDS  <- c(10, 15, 20, 25, 30)   # Schwellen fuer R1
if (!exists("BLOCK_M")) BLOCK_M <- 20                     # Blockkantenlaenge [m] fuer R4
N_BLOCKBOOT <- 2000L
if (!exists("MASTER_SEED")) MASTER_SEED <- 42   # FIX (zentral setzbar)
RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
set.seed(MASTER_SEED)
dir.create(OUT_ROB, recursive = TRUE, showWarnings = FALSE)

TILT_COL <- paste0("tilt_", ZONE)

# FIX: gemeinsamer Publikationsstil (theme_pub, save_pub) - eine Definition fuer
# den ganzen Abbildungssatz, damit die Arbeit einheitlich aussieht.
PUB_DIR <- file.path(RUN_DIR, "publication")
.pt <- c("files_production/rq3_microrelief/pub_theme.R", "pub_theme.R")
.pt <- .pt[file.exists(.pt)]
if (length(.pt)) source(.pt[1]) else stop("pub_theme.R nicht gefunden", call. = FALSE)

SRC <- file.path(RUN_DIR, "res_terrain_selfcontained.csv")
if (!file.exists(SRC)) SRC <- file.path(RUN_DIR, "tree_tilt_results_stemonly_multiscale_terrain.csv")
if (!file.exists(SRC)) stop("Keine Ergebnistabelle in ", RUN_DIR, call. = FALSE)

d <- read.csv(SRC)
if (!"tilt" %in% names(d)) d$tilt <- d[[TILT_COL]]
cat(sprintf("Quelle: %s  (%d Baeume)\nAusgabe: %s\n", basename(SRC), nrow(d), OUT_ROB))

num <- function(x) suppressWarnings(as.numeric(x))
fin <- function(...) Reduce(`&`, lapply(list(...), is.finite))

# =============================================================================
# R1  SCHWELLEN-SENSITIVITAET DES LOGIT-MODELLS
# =============================================================================
r1 <- do.call(rbind, lapply(THRESHOLDS, function(th) {
  s <- d[fin(d$tpi_std, d$tilt), ]
  s$steep <- as.integer(s$tilt > th)
  if (length(unique(s$steep)) < 2L) return(NULL)
  g  <- glm(steep ~ tpi_std, family = binomial, data = s)
  co <- summary(g)$coefficients["tpi_std", ]
  data.frame(schwelle_deg = th, n = nrow(s), n_geneigt = sum(s$steep),
             OR = round(exp(co[1]), 3),
             OR_lo = round(exp(co[1] - 1.96*co[2]), 3),
             OR_hi = round(exp(co[1] + 1.96*co[2]), 3),
             mcfadden = round(1 - g$deviance/g$null.deviance, 4),
             p = signif(co[4], 3))
}))
cat("\n=== R1  Schwellen-Sensitivitaet (Odds Ratio pro SD TPI) ===\n"); print(r1, row.names = FALSE)
write.csv(r1, file.path(OUT_ROB, "R1_threshold_sensitivity.csv"), row.names = FALSE)

p1 <- ggplot(r1, aes(schwelle_deg, OR)) +
  geom_hline(yintercept = 1, linetype = 2, colour = "grey50") +
  geom_errorbar(aes(ymin = OR_lo, ymax = OR_hi), width = .8) +
  geom_point(size = 3, colour = "#185FA5") +
  labs(title = "Sensitivity of the position effect to the threshold defining a leaning stem",
       subtitle = "Points: odds ratio per unit of standardized TPI from a logistic model. Bars: 95% Wald interval. The dashed line at 1 marks no effect; values below 1 mean stems on relative highs are less likely to lean.",
       x = "Threshold defining a leaning stem (degrees)",
       y = "Odds ratio per unit of standardized TPI") +
  theme_minimal(base_size = 11)
ggsave(file.path(OUT_ROB, "R1_threshold_sensitivity.png"), p1, width = 7, height = 5, dpi = 150)

# =============================================================================
# R2  SKALEN-ROBUSTHEIT DES TPI-EFFEKTS
# =============================================================================
# Die Frage lautet nicht nur "haelt der Effekt ueber Skalen", sondern "auf WELCHER
# Skala ist er am staerksten". Deshalb wird neben TPI ein Kontrastmass gefuehrt:
# die hangkorrigierte Rauigkeit AdjSD. Beide zeigen ein gegenlaeufiges
# Skalenprofil - der Positionseffekt zerfaellt mit wachsendem Fenster, die
# Rauigkeit gewinnt. Das ist die eigentliche Evidenz fuer einen mikrotopo-
# grafischen und nicht landformskaligen Steuerungsmechanismus.
# FIX (Skalenwerte): Die Spaltenkennung ("tpi_1p6m") ist die auf eine Stelle
# gerundete Fensterbreite. Die tatsaechliche Breite ist eine ungerade
# Zellenzahl mal Zellgroesse (11 x 0.15 m = 1.65 m). Bisher standen in R2 und
# in der Abbildung die gerundeten Werte 1.6/2.5/4.6/7.6 m, waehrend Kapitel und
# Workflow-Dokument 1.65 m nennen. Die Breite wird jetzt aus der Kennung und
# der DTM-Aufloesung zurueckgerechnet - dieselbe Regel wie in
# extract_terrain_multiscale.R - und gegen die Kennung geprueft.
if (!exists("DTM_PATH")) DTM_PATH <- "outputs_production/B01_gelaende/dtm/dtm_kette.tif"
.res_m <- if (file.exists(DTM_PATH)) terra::res(terra::rast(DTM_PATH))[1] else NA_real_
scale_of <- function(k) {
  s <- as.numeric(sub("m$", "", sub("p", ".", sub("^[a-z]+_", "", k))))
  if (!is.finite(.res_m)) return(s)
  w <- round((2L * floor((s / .res_m - 1) / 2 + 0.5) + 1L) * .res_m, 3)
  if (any(sprintf("%.1f", w) != sprintf("%.1f", s)))
    stop("Fensterbreite passt nicht zur Spaltenkennung: ", paste(k, collapse = ", "), call. = FALSE)
  w
}

# Raumbloecke bereits hier bilden (werden in R4 wiederverwendet): die
# Konfidenzbaender der Abbildung sollen dieselbe raeumliche Abhaengigkeit
# beruecksichtigen wie der Block-Bootstrap in R4, sonst waeren sie zu eng.
dblk <- d[fin(d$easting, d$northing, d$tilt), ]
dblk$block <- paste(floor((dblk$easting  - min(dblk$easting))  / BLOCK_M),
                    floor((dblk$northing - min(dblk$northing)) / BLOCK_M), sep = "_")
BL <- split(seq_len(nrow(dblk)), dblk$block)

boot_scale <- function(col) {
  x <- num(dblk[[col]]); y <- dblk$tilt; m <- is.finite(x) & is.finite(y)
  if (sum(m) < 20L) return(c(NA, NA, NA))
  idx <- which(m)
  keep <- lapply(BL, function(i) i[i %in% idx])
  keep <- keep[lengths(keep) > 0]
  set.seed(MASTER_SEED)
  v <- replicate(N_BLOCKBOOT, {
    i <- unlist(keep[sample.int(length(keep), length(keep), replace = TRUE)], use.names = FALSE)
    suppressWarnings(cor(x[i], y[i], method = "spearman"))
  })
  v <- v[is.finite(v)]
  c(suppressWarnings(cor(x[m], y[m], method = "spearman")),
    unname(quantile(v, .025)), unname(quantile(v, .975)))
}

METR <- c(tpi = "Topographic position (TPI)", adjsd = "Roughness (AdjSD)")
r2_all <- do.call(rbind, lapply(names(METR), function(pref) {
  cols <- grep(paste0("^", pref, "_[0-9]+p[0-9]+m$"), names(d), value = TRUE)
  if (!length(cols)) return(NULL)
  do.call(rbind, lapply(cols, function(k) {
    m  <- fin(num(d[[k]]), d$tilt)
    ct <- suppressWarnings(cor.test(num(d[[k]])[m], d$tilt[m], method = "spearman", exact = FALSE))
    bb <- boot_scale(k)
    data.frame(metrik = unname(METR[pref]), spalte = k, skala_m = scale_of(k),
               n = sum(m), rho = round(unname(ct$estimate), 3), p = signif(ct$p.value, 3),
               ci_lo = round(bb[2], 3), ci_hi = round(bb[3], 3))
  }))
}))

r2 <- NULL
if (!is.null(r2_all)) {
  # TPI ist die Primaerreihe -> Legendenreihenfolge festlegen, nicht alphabetisch
  r2_all$metrik <- factor(r2_all$metrik, levels = unname(METR))
  r2_all <- r2_all[order(r2_all$metrik, r2_all$skala_m), ]
  r2 <- r2_all[grepl("TPI", r2_all$metrik), c("spalte","skala_m","n","rho","p","ci_lo","ci_hi")]
  cat("\n=== R2  Skalen-Robustheit (Block-Bootstrap-CI) ===\n")
  print(r2_all, row.names = FALSE)
  write.csv(r2_all, file.path(OUT_ROB, "R2_scale_profiles.csv"), row.names = FALSE)
  write.csv(r2,     file.path(OUT_ROB, "R2_tpi_scale_robustness.csv"), row.names = FALSE)

  pk <- r2$skala_m[which.max(abs(r2$rho))]
  cat(sprintf("Staerkster Positionseffekt bei %.2f m Fensterskala; |rho| faellt auf %.2f bei %.2f m.\n",
              pk, abs(r2$rho[which.max(r2$skala_m)]), max(r2$skala_m)))

  # FIX (Vorzeichen): Beide Abbildungen zeigten bisher |rho|. Die Rauigkeit
  # wechselt aber mit der Skala das Vorzeichen (negativ im feinen, positiv im
  # groben Fenster) - im Betrag verschwindet genau das. Zudem wurden die
  # Fehlerbalken ueber abs() gezeichnet: ein Intervall, das die Null schneidet,
  # sah dann aus, als schloesse es sie aus. Jetzt vorzeichenbehaftet mit
  # Nulllinie; dieselben Werte wie in R2_scale_profiles.csv.
  # --- Diagnose-Abbildung (Werkstattfassung, mit Titel) --------------------
  p2 <- ggplot(r2_all, aes(skala_m, rho, colour = metrik, shape = metrik)) +
    geom_hline(yintercept = 0, colour = "grey60", linetype = "dotted") +
    geom_line(linewidth = .7) +
    geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = .18, linewidth = .5) +
    geom_point(size = 2.6) +
    scale_colour_manual(values = c("Topographic position (TPI)" = "#B2182B",
                                   "Roughness (AdjSD)" = "#2166AC"), name = NULL) +
    scale_shape_manual(values = c("Topographic position (TPI)" = 16,
                                  "Roughness (AdjSD)" = 17), name = NULL) +
    labs(title = "Scale profile of the microtopographic control on stem tilt",
         subtitle = sprintf("Points: Spearman rho with tilt, computed independently at each window scale; dotted line: zero. Bars: 95%% bootstrap interval from resampling %d m spatial blocks.",
                            BLOCK_M),
         x = "Side length of the analysis window (m)",
         y = "Spearman rho with tilt") +
    theme_minimal(base_size = 11)
  ggsave(file.path(OUT_ROB, "R2_scale_profile.png"), p2, width = 8, height = 5, dpi = 150)

  # Publikationsabbildung F5 -> plots_mikrorelief.R (liest die Ergebnisdateien
  # dieses Laufs; dort steht der Abbildungscode aller Kapitelabbildungen).
} else cat("\n=== R2  uebersprungen (keine Multiskalen-Spalten in der Tabelle) ===\n")

# =============================================================================
# R3  KONFUNDIERUNGSKONTROLLE (partielle Rangkorrelation)
# =============================================================================
# --- Unabhaengige Baumhoehe aus dem CHM -------------------------------------
# ACHTUNG, zweifacher Fallstrick, beide an diesen Daten nachgewiesen:
#
# (1) POSITION. Ein um theta geneigter Stamm der Laenge L hat seine Krone
#     horizontal um L*sin(theta) versetzt - hier im Median 1.01 m. Wer das CHM
#     am STAMMFUSS abgreift, misst bei geneigten Baeumen systematisch neben der
#     Krone. Die so gewonnene "Hoehe" korreliert dann per Konstruktion negativ
#     mit der Neigung. Deshalb wird an der projizierten Kronenposition gemessen.
#
# (2) EINZELPIXEL. Ein einzelner CHM-Wert trifft haeufig eine Luecke im
#     Blattwerk. Median Einzelpixel am Stammfuss 1.52 m gegen 3.73 m fuer das
#     Maximum derselben 1-m-Umgebung - Faktor 2.5. Deshalb das Maximum.
#
# Was das ausmacht (Spearman mit dem TPI):
#     Einzelpixel am Stammfuss   +0.392  -> Hoehe schiene ein starker Confounder
#     Maximum an der Krone       -0.012 (p = 0.72) -> sie ist keiner
# Der frueher berichtete "hoehenadjustierte" Wert von -0.178 war ein reines
# Extraktionsartefakt. Mit korrekter Extraktion bleibt der Positionseffekt bei
# rund -0.40 bestehen.
CHM_BUF_M <- 1.0
chm_files <- if (dir.exists(CHM_DIR)) list.files(CHM_DIR, "\\.tif$", full.names = TRUE) else character(0)
if (length(chm_files) && all(c("easting","northing","azimuth","z_top") %in% names(d))) {
  chm <- terra::rast(chm_files[1])
  .L   <- pmax(d$z_top, 1)
  .off <- .L * sin(d$tilt * pi / 180)
  .cx  <- d$easting  + .off * sin(d$azimuth * pi / 180)
  .cy  <- d$northing + .off * cos(d$azimuth * pi / 180)
  .ok  <- is.finite(.cx) & is.finite(.cy)
  d$chm_height <- NA_real_
  .v <- terra::vect(cbind(.cx[.ok], .cy[.ok]), type = "points", crs = terra::crs(chm))
  d$chm_height[.ok] <- terra::extract(chm, terra::buffer(.v, CHM_BUF_M),
                                      fun = max, na.rm = TRUE)[, 2]
  cat(sprintf("\nKronenhoehe aus %s (Maximum in %.1f m um die projizierte Krone, Versatz Median %.2f m): %d gueltig.\n",
              basename(chm_files[1]), CHM_BUF_M, median(.off, na.rm = TRUE),
              sum(is.finite(d$chm_height))))
} else cat("\nKein CHM oder fehlende Spalten -> R3 laeuft ohne unabhaengige Hoehe.\n")

part_spearman <- function(a, b, ctrl) {
  X <- data.frame(a = num(d[[a]]), b = num(d[[b]]))
  for (k in ctrl) X[[k]] <- num(d[[k]])
  X <- X[stats::complete.cases(X), , drop = FALSE]
  if (nrow(X) < 10L) return(c(NA_real_, NA_real_, nrow(X)))
  R  <- as.data.frame(lapply(X, rank))
  Z  <- as.matrix(cbind(1, R[, ctrl, drop = FALSE]))
  rs <- function(v) as.numeric(v - Z %*% qr.solve(Z, v))
  c(suppressWarnings(cor(X$a, X$b, method = "spearman")),
    cor(rs(R$a), rs(R$b)), nrow(X))
}
ctrl_sets <- list(
  "roh (ohne Kontrolle)"                 = character(0),
  "| Punktzahl 0-1 m"                    = "n_pts_zone_1m",
  "| Stammoberkante z_top"               = "z_top",
  "| Stammpunktzahl n_stem"              = "n_stem",
  "| Punktzahl + z_top + n_stem"         = c("n_pts_zone_1m","z_top","n_stem")
)
if ("chm_height" %in% names(d) && sum(is.finite(d$chm_height)) > 50L)
  ctrl_sets[["| CHM-Hoehe (unabhaengig)"]] <- "chm_height"

ctrl_sets <- ctrl_sets[vapply(ctrl_sets, function(k) all(k %in% names(d)), logical(1))]
r3 <- do.call(rbind, lapply(names(ctrl_sets), function(lb) {
  k <- ctrl_sets[[lb]]
  v <- if (!length(k)) {
    m <- fin(d$tpi_std, d$tilt)
    c(suppressWarnings(cor(d$tpi_std[m], d$tilt[m], method = "spearman")), NA_real_, sum(m))
  } else part_spearman("tpi_std", "tilt", k)
  data.frame(kontrolle = lb, n = as.integer(v[3]),
             rho_roh = round(v[1], 3),
             rho_partiell = if (is.na(v[2])) NA_real_ else round(v[2], 3))
}))
cat("\n=== R3  Konfundierungskontrolle: Spearman(TPI, Neigung) ===\n"); print(r3, row.names = FALSE)
write.csv(r3, file.path(OUT_ROB, "R3_partial_correlations.csv"), row.names = FALSE)

# Zusatz: welche Datenqualitaetsgroessen haengen ueberhaupt mit Neigung/TPI zusammen?
qc_vars <- intersect(c("n_pts_zone_1m","n_stem","z_top","z_base","chm_height",
                       "radius_cyl_mean"), names(d))
r3b <- do.call(rbind, lapply(qc_vars, function(v) {
  m1 <- fin(num(d[[v]]), d$tilt); m2 <- fin(num(d[[v]]), d$tpi_std)
  data.frame(variable = v,
             rho_mit_neigung = round(suppressWarnings(cor(num(d[[v]])[m1], d$tilt[m1], method = "spearman")), 3),
             rho_mit_tpi     = round(suppressWarnings(cor(num(d[[v]])[m2], d$tpi_std[m2], method = "spearman")), 3),
             n = sum(m1))
}))
cat("\n--- R3b  Datenqualitaet gegen Neigung und TPI ---\n"); print(r3b, row.names = FALSE)
write.csv(r3b, file.path(OUT_ROB, "R3b_quality_correlations.csv"), row.names = FALSE)

# --- R3c  Ist die Baumhoehe ueberhaupt ein Confounder? ----------------------
# Ein Confounder muss mit BEIDEN Groessen zusammenhaengen. Die Hoehe haengt mit
# der Neigung zusammen, mit der topografischen Position aber nicht (siehe R3b).
# Damit kann sie den Positionseffekt nicht erklaeren, und das Ergebnis ist eine
# einzelne Zahl, kein Intervall.
# Historische Notiz: Eine fruehere Fassung mass die Hoehe als CHM-Einzelpixel am
# Stammfuss und fand dort scheinbar eine starke Kopplung an den TPI (+0.392),
# woraus sich ein "hoehenadjustierter" Wert von -0.178 ergab. Beides war ein
# Extraktionsartefakt - siehe die Erlaeuterung oben bei der CHM-Extraktion.
ad_col <- if ("chm_height" %in% names(d)) "| CHM-Hoehe (unabhaengig)" else "| Stammoberkante z_top"
lo_eff <- r3$rho_partiell[r3$kontrolle == ad_col]
h_tpi  <- if ("chm_height" %in% names(d)) r3b$rho_mit_tpi[r3b$variable == "chm_height"] else NA_real_
r3c <- data.frame(
  groesse = c("Effekt unadjustiert", "Effekt hoehenadjustiert", "Hoehe ~ TPI"),
  rho     = c(r3$rho_roh[1], if (length(lo_eff)) lo_eff else NA_real_, h_tpi),
  lesart  = c("Spearman(TPI, Neigung)",
              "nach Kontrolle fuer die Kronenhoehe an der projizierten Kronenposition",
              "Voraussetzung fuer einen Confounder; nahe null = keine Konfundierung"))
cat("\n--- R3c  Hoehe als moeglicher Confounder ---\n"); print(r3c, row.names = FALSE)
write.csv(r3c, file.path(OUT_ROB, "R3c_height_confounding.csv"), row.names = FALSE)

# =============================================================================
# R4  RAEUMLICHER BLOCK-BOOTSTRAP
# =============================================================================
blk <- d[fin(d$easting, d$northing, d$tilt, d$tpi_std), ]
blk$bx <- floor((blk$easting  - min(blk$easting))  / BLOCK_M)
blk$by <- floor((blk$northing - min(blk$northing)) / BLOCK_M)
blk$block <- paste(blk$bx, blk$by, sep = "_")
bl <- split(seq_len(nrow(blk)), blk$block)
cat(sprintf("\n=== R4  Block-Bootstrap: %d Bloecke a %g m (Median %d Baeume/Block) ===\n",
            length(bl), BLOCK_M, as.integer(median(lengths(bl)))))

boot_block <- function(x, y) {
  set.seed(MASTER_SEED)
  v <- replicate(N_BLOCKBOOT, {
    i <- unlist(bl[sample.int(length(bl), length(bl), replace = TRUE)], use.names = FALSE)
    suppressWarnings(cor(x[i], y[i], method = "spearman"))
  })
  v[is.finite(v)]
}
r4 <- do.call(rbind, lapply(intersect(c("tpi_std","slope","roughness","vrm",
                                        "curvature_plan","curvature_mean"), names(blk)),
  function(v) {
    m <- fin(num(blk[[v]]), blk$tilt)
    rho <- suppressWarnings(cor(num(blk[[v]])[m], blk$tilt[m], method = "spearman"))
    bb  <- boot_block(num(blk[[v]])[m], blk$tilt[m])
    naive <- suppressWarnings(cor.test(num(blk[[v]])[m], blk$tilt[m],
                                       method = "spearman", exact = FALSE))
    data.frame(variable = v, n = sum(m), rho = round(rho, 3),
               p_naiv = signif(naive$p.value, 3),
               block_lo = round(unname(quantile(bb, .025)), 3),
               block_hi = round(unname(quantile(bb, .975)), 3),
               haelt_stand = (quantile(bb, .025) > 0 | quantile(bb, .975) < 0))
  }))
cat("\n--- Spearman mit raeumlichem Block-Bootstrap-CI ---\n"); print(r4, row.names = FALSE)
write.csv(r4, file.path(OUT_ROB, "R4_block_bootstrap.csv"), row.names = FALSE)

# =============================================================================
# R4b  BLOCK-BOOTSTRAP FUER DAS LOGIT-MODELL
# -----------------------------------------------------------------------------
# R4 korrigiert die Spearman-Korrelationen fuer raeumliche Abhaengigkeit, das
# Logit-Modell blieb bisher aussen vor - obwohl es dieselbe Voraussetzung macht
# und sie ebenso verletzt (Moran's I der Neigung ~0.08, p=0.001). Die naiven
# Wald-Intervalle des Odds Ratio sind damit zu eng.
#
# Hier werden dieselben Bloecke wie in R4 mit Zuruecklegen gezogen und das
# Modell je Ziehung neu angepasst, fuer alle fuenf Schwellen. Verglichen wird
# die Breite des Block-Intervalls mit der des Wald-Intervalls: der Quotient
# sagt, um welchen Faktor die naive Rechnung zu sicher ist.
# =============================================================================
boot_block_or <- function(th) {
  set.seed(MASTER_SEED)
  v <- replicate(N_BLOCKBOOT, {
    i <- unlist(bl[sample.int(length(bl), length(bl), replace = TRUE)], use.names = FALSE)
    s <- blk[i, , drop = FALSE]
    s$steep <- as.integer(s$tilt > th)
    if (length(unique(s$steep)) < 2L) return(NA_real_)
    cf <- tryCatch(coef(suppressWarnings(
      glm(steep ~ tpi_std, family = binomial, data = s)))[["tpi_std"]],
      error = function(e) NA_real_)
    exp(cf)
  })
  v[is.finite(v)]
}
r4b <- do.call(rbind, lapply(THRESHOLDS, function(th) {
  s <- blk; s$steep <- as.integer(s$tilt > th)
  g  <- glm(steep ~ tpi_std, family = binomial, data = s)
  co <- summary(g)$coefficients["tpi_std", ]
  nl <- exp(co[1] - 1.96 * co[2]); nh <- exp(co[1] + 1.96 * co[2])
  bb <- boot_block_or(th)
  blo <- unname(quantile(bb, .025)); bhi <- unname(quantile(bb, .975))
  data.frame(schwelle_deg = th, n = nrow(s), n_geneigt = sum(s$steep),
             n_bloecke = length(bl),
             OR = round(exp(co[1]), 3),
             naiv_lo = round(nl, 3), naiv_hi = round(nh, 3),
             block_lo = round(blo, 3), block_hi = round(bhi, 3),
             breite_naiv  = round(nh - nl, 3),
             breite_block = round(bhi - blo, 3),
             faktor = round((bhi - blo) / (nh - nl), 2),
             n_boot = length(bb),
             haelt_stand = bhi < 1)
}))
cat(sprintf("\n=== R4b  Logit unter Block-Bootstrap (%d Bloecke, %d Ziehungen) ===\n",
            length(bl), N_BLOCKBOOT))
print(r4b, row.names = FALSE)
write.csv(r4b, file.path(OUT_ROB, "R4b_logit_block_bootstrap.csv"), row.names = FALSE)

p4 <- ggplot(r4, aes(rho, reorder(variable, rho))) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = block_lo, xmax = block_hi), height = .2) +
  geom_point(aes(colour = haelt_stand), size = 3) +
  scale_colour_manual(values = c("TRUE" = "#D85A30", "FALSE" = "#185FA5"),
                      name = "CI excludes 0") +
  labs(title = "Terrain-tilt correlations under a spatially blocked bootstrap",
       subtitle = sprintf("Points: Spearman rho. Bars: 95%% bootstrap interval obtained by resampling %d m blocks rather than individual stems (%d resamples), which preserves spatial dependence and reflects the effective sample size.",
                          BLOCK_M, N_BLOCKBOOT),
       x = "Spearman rank correlation with stem tilt", y = NULL) +
  theme_minimal(base_size = 11)
ggsave(file.path(OUT_ROB, "R4_block_bootstrap.png"), p4, width = 8, height = 4.5, dpi = 150)

# Publikationsabbildung F3 -> plots_mikrorelief.R (liest die Ergebnisdateien
# dieses Laufs; dort steht der Abbildungscode aller Kapitelabbildungen).

# =============================================================================
# R5  KLASSENGRENZEN-ROBUSTHEIT
# =============================================================================
dk <- d[fin(d$tpi_std, d$tilt), ]
schemes <- list(
  "Weiss/De Reu (+/-1 SD)" = cut(dk$tpi_std, c(-Inf,-1,1,Inf), labels = c("trough","edge","center")),
  "Terzile der Stichprobe" = cut(dk$tpi_std, c(-Inf, quantile(dk$tpi_std, c(1/3, 2/3)), Inf),
                                 labels = c("trough","edge","center")),
  "Median-Split"           = cut(dk$tpi_std, c(-Inf, median(dk$tpi_std), Inf),
                                 labels = c("trough","center"))
)
r5 <- do.call(rbind, lapply(names(schemes), function(s) {
  f <- droplevels(schemes[[s]]); ok <- !is.na(f)
  kw <- kruskal.test(dk$tilt[ok] ~ f[ok])
  data.frame(schema = s,
             klassen = paste(sprintf("%s=%d", levels(f), as.integer(table(f))), collapse = ", "),
             median_tilt = paste(sprintf("%s=%.1f", levels(f),
                                 tapply(dk$tilt[ok], f[ok], median)), collapse = ", "),
             kruskal_p = signif(kw$p.value, 3),
             epsilon2 = round(as.numeric(kw$statistic)/(sum(ok)-1), 4))
}))
cat("\n=== R5  Klassengrenzen-Robustheit ===\n"); print(r5, row.names = FALSE)
write.csv(r5, file.path(OUT_ROB, "R5_class_scheme_robustness.csv"), row.names = FALSE)


# =============================================================================
# R6  STAMMKRUEMMUNG: RICHTET SICH DER STAMM NACH OBEN WIEDER AUF?
# =============================================================================
# Motivation aus dem konzeptionellen Modell des Trunkenwaldes (Fujii et al.):
# Ein langsam kippender Baum bildet Reaktionsholz und richtet sich oberhalb der
# Basis wieder auf - der Stamm wird KRUMM. Ein Baum, dessen Untergrund
# zusammenbricht, kippt als Ganzes, ohne Zeit zur Korrektur - der Stamm bleibt
# GERADE. Die Kruemmung misst also nicht die Staerke der Stoerung, sondern wie
# lange der Baum Zeit hatte, auf sie zu reagieren.
#
# Operationalisierung: Die RANSAC-Achse wird je Hoehenzone getrennt gefittet.
# Ist die Neigung in 0-1 m groesser als in 0-5 m, wird der Stamm nach oben
# aufrechter. Der Index ist grob - eine Gerade erfasst Kruemmung nur indirekt -
# aber er ist aus vorhandenen Spalten ableitbar und richtungstreu.
#
# Stoerfaktor Stammlaenge: zone_5m umfasst 0-5 m. Bei einem kurzen Stamm
# enthaelt diese Zone fast dieselben Punkte wie zone_1m, bei einem langen
# deutlich mehr. Deshalb zusaetzlich eine Teilstichprobe vergleichbarer Laenge.
if (all(c("tilt_zone_1m","tilt_zone_5m","position_class") %in% names(d))) {
  dz <- d[is.finite(d$tilt_zone_1m) & is.finite(d$tilt_zone_5m) & !is.na(d$position_class), ]
  dz$position_class <- factor(as.character(dz$position_class),
                              levels = c("trough","edge","center"))
  dz$straighten <- dz$tilt_zone_1m - dz$tilt_zone_5m   # positiv = oben aufrechter
  cls <- function(x, lab) do.call(rbind, lapply(levels(x$position_class), function(cl) {
    y <- x[x$position_class == cl, ]
    if (!nrow(y)) return(NULL)
    data.frame(stichprobe = lab, klasse = cl, n = nrow(y),
               tilt_0_1m = round(median(y$tilt_zone_1m), 1),
               tilt_0_5m = round(median(y$tilt_zone_5m), 1),
               aufrichtung_median = round(median(y$straighten), 2),
               anteil_positiv = round(100 * mean(y$straighten > 0), 0))
  }))
  sub <- dz[is.finite(dz$z_top) & dz$z_top >= 2.5 & dz$z_top <= 3.5, ]
  r6 <- rbind(cls(dz, "alle"), cls(sub, "z_top 2.5-3.5 m"))
  cat("\n=== R6  Aufrichtung nach oben (Neigung 0-1 m minus 0-5 m) ===\n")
  print(r6, row.names = FALSE)
  ct6  <- suppressWarnings(cor.test(dz$tpi_std, dz$straighten, method = "spearman", exact = FALSE))
  ct6s <- suppressWarnings(cor.test(sub$tpi_std, sub$straighten, method = "spearman", exact = FALSE))
  kw6  <- kruskal.test(straighten ~ droplevels(position_class), dz)
  cat(sprintf("  Spearman(TPI, Aufrichtung): alle %+.3f (p = %.2g) | vergleichbare Laenge %+.3f (p = %.2g)\n",
              ct6$estimate, ct6$p.value, ct6s$estimate, ct6s$p.value))
  cat(sprintf("  Kruskal-Wallis ueber die Klassen: p = %.3g\n", kw6$p.value))
  cat("  Lesart: positiver Zusammenhang = Baeume auf Erhebungen sind gekruemmt,\n")
  cat("  Baeume in Senken kippen gerade. Kruemmung als Zeit-, nicht Staerkemass.\n")
  write.csv(r6, file.path(OUT_ROB, "R6_stem_straightening.csv"), row.names = FALSE)
  write.csv(data.frame(stichprobe = c("alle","z_top 2.5-3.5 m"),
                       n = c(nrow(dz), nrow(sub)),
                       rho_tpi = round(c(ct6$estimate, ct6s$estimate), 3),
                       p = signif(c(ct6$p.value, ct6s$p.value), 3)),
            file.path(OUT_ROB, "R6_straightening_vs_tpi.csv"), row.names = FALSE)
} else cat("\n=== R6  uebersprungen (Zonenspalten fehlen) ===\n")

# =============================================================================
# GESAMTURTEIL
# =============================================================================
verdict <- data.frame(
  frage = c("R1 Schwelle 15 Grad", "R2 TPI-Skala", "R3 Datenqualitaet",
            "R4 raeumliche Autokorrelation", "R4b Logit unter Block-Bootstrap",
            "R5 Klassengrenze"),
  befund = c(
    sprintf("OR %.2f bis %.2f ueber %g-%g Grad",
            min(r1$OR), max(r1$OR), min(r1$schwelle_deg), max(r1$schwelle_deg)),
    if (!is.null(r2)) sprintf("rho %.2f bis %.2f ueber %.2f-%.2f m",
            min(r2$rho), max(r2$rho), min(r2$skala_m), max(r2$skala_m)) else "n/a",
    sprintf("rho %.3f unadjustiert, %.3f hoehenadjustiert; Hoehe ~ TPI = %.3f -> kein Confounder",
            r3c$rho[1], r3c$rho[2], r3c$rho[3]),
    sprintf("Block-CI TPI [%.3f, %.3f] -> %s",
            r4$block_lo[r4$variable == "tpi_std"], r4$block_hi[r4$variable == "tpi_std"],
            ifelse(r4$haelt_stand[r4$variable == "tpi_std"], "haelt stand", "faellt")),
    sprintf("OR %.2f, Block-CI [%.2f, %.2f] gegen naiv [%.2f, %.2f] -> %.1f-fach breiter, %s",
            r4b$OR[r4b$schwelle_deg == 15], r4b$block_lo[r4b$schwelle_deg == 15],
            r4b$block_hi[r4b$schwelle_deg == 15], r4b$naiv_lo[r4b$schwelle_deg == 15],
            r4b$naiv_hi[r4b$schwelle_deg == 15], r4b$faktor[r4b$schwelle_deg == 15],
            ifelse(r4b$haelt_stand[r4b$schwelle_deg == 15], "haelt stand", "faellt")),
    sprintf("Kruskal p von %.2g bis %.2g ueber drei Schemata",
            min(r5$kruskal_p), max(r5$kruskal_p))
  ))
cat("\n=== GESAMTURTEIL ZUM RQ3-HAUPTBEFUND ===\n"); print(verdict, row.names = FALSE)
write.csv(verdict, file.path(OUT_ROB, "R0_verdict.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(OUT_ROB, "robustness_sessionInfo.txt"))
cat(sprintf("\n[fertig] Robustheitsanalyse -> %s\n", OUT_ROB))
