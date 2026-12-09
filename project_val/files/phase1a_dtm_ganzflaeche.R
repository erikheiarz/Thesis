# =============================================================================
# A0: DTM-WAHL MIT DEN STANDARDWERTEN VON lidR AUF DER GANZEN FLAECHE
# -----------------------------------------------------------------------------
# Seit 24.10.2026 (vorher: Gitter aus 80 Einstellungen, jetzt Anhang A0G,
# files/phase1a_dtm_gitter_anhang.R).
#   Stufe 1  zwei Bodenfilter mit den Standardwerten von lidR, jeweils x TIN:
#            CSF  csf()                      (= Rezept der frueheren Thesis-Wolke)
#            PMF deaktiviert seit 25.10.2026: Ganzflaechenlauf nach >22 h nicht fertig
#            MCC  mcc()
#   Stufe 2  der gewaehlte Filter x TIN und x KNN-IDW mit Standardwerten (k 10, p 2)
# Alle Filter klassifizieren die ganze Flaeche (keine Kachel). Bewertet wird an
# den S2-GNSS-Punkten der Kalibrierwolke: RMSE nach Abzug des mittleren
# Hoehenversatzes (sd_m), DTM-Hoehe bilinear. Liegen Varianten weniger als
# GLEICH_MM hinter der besten, entscheidet die feste Reihenfolge VORRANG_*;
# die Regel steht vor dem Lauf fest. Pyramidenecken und Leave-one-out: B00.
# Die Bodenklassen jedes Filters werden gespeichert (boden_<id>.rds, Reihenfolge
# der Ganzflaechenwolke) und von B00 und dem RANSAC-Vergleich A2S wiederverwendet.
# Aufruf aus project_val: Rscript files/phase1a_dtm_ganzflaeche.R
# =============================================================================
source("files/config.R")
source("../project/files_production/dtm_rezept.R")
suppressPackageStartupMessages({ library(lidR); library(terra); library(data.table); library(ggplot2) })
options(lidR.progress = FALSE)

DIR_OUT  <- file.path(OUT_ROOT, "A0_parametersuche")
VOLL     <- "../project/data/raw_las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped.copc.laz"
KAL      <- c("data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID1_2.copc.laz..las",
              "data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID4.copc.laz..las",
              "data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID5_6.copc.laz..las",
              "data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID3.copc.laz")
GNSS     <- "data/GNSS/DT_s2/s2_DT.csv"
DTM_RES  <- 0.15     # m
RAND     <- 2        # m Rasterstueck um die Kontrollpunkte
IN_KAL_M <- 0.5      # m, Kontrollpunkt liegt in der Kalibrierwolke, wenn ein Punkt naeher liegt
GLEICH_MM      <- 2                       # mm; darunter entscheidet die Vorrangreihenfolge
# VORRANG_FILTER <- c("CSF", "PMF", "MCC")  # bis 24.10.2026 nachmittags
# CSF zuerst: Rezept der frueheren Auswertung; PMF zuletzt: im Gitter (Anhang A0G)
# 5,5-12,9 % Boden um die Kontrollpunkte gegenueber 41-75 % bei CSF
VORRANG_FILTER <- c("CSF", "MCC")
VORRANG_INTERP <- c("TIN", "KNN")         # TIN zuerst: ohne Parameter
if (exists("DIR_TEST")) DIR_OUT <- DIR_TEST          # Funktionstest: eigener Ordner
dir.create(DIR_OUT, recursive = TRUE, showWarnings = FALSE)
set.seed(MASTER_SEED)
t_start <- Sys.time()

# --- Kandidaten: Standardwerte direkt aus den Funktionen von lidR -------------
fc <- formals(lidR::csf); fm <- formals(lidR::mcc); fk <- formals(lidR::knnidw); zh <- util_makeZhangParam()
FILTER <- data.table(param_id = c("CSF_STD", "PMF_STD", "MCC_STD"), algo = c("CSF", "PMF", "MCC"),
  ws = c(NA, paste(zh$ws, collapse = ";"), NA), th = c(NA, paste(zh$th, collapse = ";"), NA),
  class_threshold = c(fc$class_threshold, NA, NA), cloth_resolution = c(fc$cloth_resolution, NA, NA),
  rigidness = c(fc$rigidness, NA, NA), sloop_smooth = c(fc$sloop_smooth, NA, NA),
  mcc_s = c(NA, NA, fm$s), mcc_t = c(NA, NA, fm$t),
  entspricht_thesis = c(TRUE, FALSE, FALSE))
# PMF bleibt dokumentiert, ist aber kein aktiver Kandidat.
FILTER <- FILTER[algo %in% c("CSF", "MCC")]
INTERP <- data.table(method = c("TIN", "KNN"), k = c(NA_integer_, as.integer(fk$k)), p = c(NA_real_, fk$p))
if (exists("NUR")) FILTER <- FILTER[param_id %in% NUR]   # Funktionstest: wenige Filter
interpolator <- function(m, k, p) switch(m, TIN = tin(), KNN = knnidw(k = k, p = p), stop("unbekannt: ", m))
etikett <- function(m, k, p) if (m == "TIN") "TIN" else sprintf("KNN_k%d_p%g", k, p)

# --- Wolken, Kalibrierausschnitt, Kontrollpunkte ----------------------------
voll <- readLAS(VOLL, select = "xyz")
voll@data$Classification <- 0L
schluessel <- function(d) paste(round(d$X * 1000), round(d$Y * 1000), round(d$Z * 1000))
kal <- readLAS(KAL, select = "xyz")
in_kal <- schluessel(voll@data) %in% schluessel(kal@data)
if (sum(in_kal) != npoints(kal)) stop("Kalibrierwolke nicht eindeutig in der Ganzflaechenwolke: ",
                                      sum(in_kal), " von ", npoints(kal))
g <- read.csv(text = sub(",$", "", readLines(GNSS)))
g <- data.frame(punkt = paste("S2", g$Name), x = g$Easting, y = g$Northing, z_boden = g$Elevation - ROVER_H)
kx <- voll@data$X[in_kal]; ky <- voll@data$Y[in_kal]
g$abstand_kal_m <- vapply(seq_len(nrow(g)), function(i) sqrt(min((kx - g$x[i])^2 + (ky - g$y[i])^2)), 0)
g <- g[g$abstand_kal_m < IN_KAL_M, ]
if (nrow(g) < 3) stop("weniger als 3 GNSS-Punkte in der Kalibrierwolke")
lay <- lidR:::raster_materialize(lidR:::raster_layout(voll, DTM_RES))
fenster <- crop(lay, ext(min(g$x) - RAND, max(g$x) + RAND, min(g$y) - RAND, max(g$y) + RAND), snap = "out")
cat(sprintf("Ganzflaeche %d Punkte | Kalibrierwolke %d Punkte | %d Kontrollpunkte | Fenster %d Zellen\n",
            npoints(voll), sum(in_kal), nrow(g), ncell(fenster)))

bewerte <- function(boden, m, k, p) {
  r <- tryCatch(rasterize_terrain(boden, res = fenster, algorithm = interpolator(m, k, p)), error = function(e) NULL)
  if (is.null(r)) return(NULL)
  e <- terra::extract(r, cbind(g$x, g$y), method = "bilinear")[, 1] - g$z_boden
  ok <- is.finite(e)
  list(resid = e, kennz = data.table(n_valid = sum(ok), bias_m = mean(e[ok]), mae_m = mean(abs(e[ok])),
                                    rmse_m = sqrt(mean(e[ok]^2)), sd_m = sqrt(mean((e[ok] - mean(e[ok]))^2))))
}
boden_datei <- function(id) file.path(DIR_OUT, sprintf("boden_%s.rds", id))
boden_von <- function(id) { voll@data$Classification <- ifelse(readRDS(boden_datei(id)), 2L, 1L)
                            filter_poi(voll, Classification == 2L) }
# Gleichstandsregel: unter allen Varianten bis GLEICH_MM hinter der besten die mit
# dem hoechsten Vorrang
waehle <- function(d, spalte, vorrang) {
  k <- d[sd_m <= min(sd_m) + GLEICH_MM / 1000]
  k[order(match(get(spalte), vorrang), sd_m)][1]
}

# --- Stufe 1: jeder Filter auf der ganzen Flaeche x TIN ----------------------
ckpt <- file.path(DIR_OUT, "stage1_progress.csv")
S1 <- if (file.exists(ckpt) && isTRUE(get0("WEITER"))) fread(ckpt) else data.table()
# Ausgeschlossene Filter duerfen auch aus alten Zwischenstaenden nicht zur Wahl kommen.
if (nrow(S1)) S1 <- S1[param_id %in% FILTER$param_id]
for (i in seq_len(nrow(FILTER))) {
  r <- FILTER[i]
  if (nrow(S1) && r$param_id %in% S1$param_id && file.exists(boden_datei(r$param_id))) {
    cat(sprintf("[Stufe 1] %s: gespeichertes Ergebnis uebernommen\n", r$param_id))
    flush.console()
    next
  }
  cat(sprintf("[Stufe 1] %s: Klassifikation gestartet\n", r$param_id)); flush.console()
  t0 <- Sys.time()
  set.seed(MASTER_SEED)
  l <- suppressWarnings(classify_ground(voll, dtm_filter_aus(r), last_returns = FALSE))
  ist <- l@data$Classification == 2L
  rm(l); invisible(gc())
  saveRDS(ist, boden_datei(r$param_id))
  t_kl <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  b <- bewerte(boden_von(r$param_id), "TIN", NA, NA)
  if (is.null(b)) stop(r$param_id, ": TIN-DTM nicht berechenbar")
  if (nrow(S1)) S1 <- S1[param_id != r$param_id]
  S1 <- rbind(S1, cbind(r, n_ground = sum(ist), pct_ground = 100 * mean(ist),
              pct_ground_kal = 100 * mean(ist[in_kal]), b$kennz, time_s = t_kl), fill = TRUE)
  fwrite(S1, ckpt)
  cat(sprintf("[Stufe 1] %s  ohne Versatz %.3f cm  Boden %.1f %% (Kalibrierwolke %.1f %%)  %.0f s\n",
              r$param_id, 100 * b$kennz$sd_m, 100 * mean(ist), 100 * mean(ist[in_kal]), t_kl))
  flush.console()
}
setorder(S1, sd_m, rmse_m, param_id)
S1[, rank_s1 := .I]
w1 <- waehle(S1, "algo", VORRANG_FILTER)
S1[, gewaehlt := param_id == w1$param_id]
S1[, bewertet_auf := "ganze Flaeche"]
fwrite(S1, file.path(DIR_OUT, "stage1_ranking.csv"))
cat(sprintf("Stufe 1: %s gewaehlt (%.3f cm; beste %s %.3f cm; Gleichstand bis %g mm)\n",
            w1$param_id, 100 * w1$sd_m, S1$param_id[1], 100 * S1$sd_m[1], GLEICH_MM))

# --- Stufe 2: gewaehlter Filter x TIN und KNN-IDW ----------------------------
boden <- boden_von(w1$param_id)
S2 <- list(); RES <- list()
for (j in seq_len(nrow(INTERP))) {
  ip <- INTERP[j]
  t0 <- Sys.time()
  b <- bewerte(boden, ip$method, ip$k, ip$p)
  if (is.null(b)) next
  id <- paste(w1$param_id, etikett(ip$method, ip$k, ip$p), sep = "_")
  S2[[id]] <- cbind(data.table(combo_id = id, cls_id = w1$param_id, cls_algo = w1$algo, int_method = ip$method,
                               int_k = ip$k, int_p = ip$p), b$kennz,
                    time_interp_s = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  RES[[id]] <- data.table(combo_id = id, punkt = g$punkt, residuum_m = b$resid)
  cat(sprintf("[Stufe 2] %s  ohne Versatz %.3f cm\n", id, 100 * b$kennz$sd_m)); flush.console()
}
S2 <- rbindlist(S2)
setorder(S2, sd_m, rmse_m, combo_id)
S2[, rank_s2 := .I]
best <- waehle(S2, "int_method", VORRANG_INTERP)
S2[, gewaehlt := combo_id == best$combo_id]
fwrite(S2, file.path(DIR_OUT, "stage2_ranking.csv"))

# --- Entscheidung ------------------------------------------------------------
kb <- FILTER[param_id == best$cls_id]
W <- data.table(cls_id = best$cls_id, cls_algo = kb$algo, ws = kb$ws, th = kb$th,
                class_threshold = kb$class_threshold, cloth_resolution = kb$cloth_resolution,
                rigidness = kb$rigidness, sloop_smooth = kb$sloop_smooth, mcc_s = kb$mcc_s, mcc_t = kb$mcc_t,
                int_method = best$int_method, int_k = best$int_k, int_p = best$int_p, res_m = DTM_RES,
                sd_m = best$sd_m, rmse_m = best$rmse_m, bias_m = best$bias_m, mae_m = best$mae_m,
                n_valid = best$n_valid,
                abstand_bester_filter_mm = 1000 * (w1$sd_m - S1$sd_m[1]),
                abstand_beste_interp_mm = 1000 * (best$sd_m - S2$sd_m[1]),
                gleichstand_mm = GLEICH_MM, entspricht_thesis = kb$entspricht_thesis && best$int_method == "TIN",
                kontrollpunkte = paste(g$punkt, collapse = " "),
                regel = sprintf(paste0("Standardwerte von lidR; Stufe 1 CSF, MCC x TIN; PMF wegen Laufzeit ausgeschlossen, Stufe 2 TIN und KNN-IDW; ",
                                       "kleinste RMSE nach Abzug des mittleren Hoehenversatzes an S2-GNSS der ",
                                       "Kalibrierwolke; bis %g mm hinter der besten gilt die einfachere Variante ",
                                       "(Filter %s, Interpolation %s)"),
                                GLEICH_MM, paste(VORRANG_FILTER, collapse = " vor "), paste(VORRANG_INTERP, collapse = " vor ")),
                quelle = "files/phase1a_dtm_ganzflaeche.R", datum = format(Sys.time(), "%Y-%m-%d %H:%M"))
fwrite(W, file.path(DIR_OUT, "dtm_wahl.csv"))
dtm_pruefe_rezept(as.list(W))
fwrite(rbindlist(RES)[combo_id == best$combo_id][, c("x", "y", "z_boden") := .(g$x, g$y, g$z_boden)],
       file.path(DIR_OUT, "dtm_wahl_residuen.csv"))
saveRDS(list(classify_algo = kb$algo, classify_params = best$cls_id, interpolate_algo = best$int_method,
             interpolate_k = best$int_k, interpolate_p = best$int_p, rmse_m = best$rmse_m, sd_m = best$sd_m,
             bias_m = best$bias_m, mae_m = best$mae_m, n_validation = best$n_valid, n_plots = length(KAL),
             n_gnss_total = nrow(g), dtm_path = NA, las_path = NA, date_optimized = as.character(Sys.Date()),
             ganzflaeche = TRUE), file.path(DIR_OUT, "best_dtm_combo.rds"))

# --- Abbildungen ---------------------------------------------------------------
th_ <- theme_minimal(base_size = 11) + theme(plot.title = element_text(face = "bold"))
p1 <- ggplot(S1, aes(reorder(param_id, sd_m), 100 * sd_m, fill = gewaehlt)) + geom_col(width = 0.6) +
  geom_text(aes(label = sprintf("%.2f cm\n%.0f %% ground", 100 * sd_m, pct_ground)), vjust = -0.2, size = 3.2) +
  scale_fill_manual(values = c(`TRUE` = "#1D9E75", `FALSE` = "grey65"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = NULL, y = "RMSE without offset (cm)", title = "Stage 1: ground filters with lidR default values (x TIN)",
       subtitle = sprintf("%d GNSS points of plot S2 | whole area classified", nrow(g))) + th_
ggsave(file.path(DIR_OUT, "G1_stage1_rmse.png"), p1, width = 7, height = 5, dpi = 300, bg = "white")
p3 <- ggplot(S2, aes(combo_id, 100 * sd_m, fill = gewaehlt)) + geom_col(width = 0.5) +
  geom_text(aes(label = sprintf("%.2f cm", 100 * sd_m)), vjust = -0.3, size = 3.2) +
  scale_fill_manual(values = c(`TRUE` = "#1D9E75", `FALSE` = "grey65"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "RMSE without offset (cm)", title = sprintf("Stage 2: interpolation of %s", w1$param_id),
       subtitle = sprintf("Chosen: %s", best$combo_id)) + th_
ggsave(file.path(DIR_OUT, "G3_stage2_interp.png"), p3, width = 6, height = 5, dpi = 300, bg = "white")
writeLines(capture.output(sessionInfo()), file.path(DIR_OUT, "optimization_sessionInfo.txt"))

cat(sprintf("\nWahl: %s (%.3f cm ohne Versatz; %s) | Dauer %s\n", best$combo_id, 100 * best$sd_m,
            if (W$entspricht_thesis) "entspricht dem Rezept der Thesis-Wolke" else "nicht das Rezept der Thesis-Wolke",
            format(Sys.time() - t_start)))
cat(sprintf("[fertig] -> %s\n", DIR_OUT))
