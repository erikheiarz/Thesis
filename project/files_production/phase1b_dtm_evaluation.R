# =============================================================================
# PHASE 1b — DTM-BEWERTUNG OHNE HOEHENVERSATZ
# -----------------------------------------------------------------------------
# Bewertet dieselben DTM-Kandidaten wie Stufe 2 von phase1a_dtm_optimization.R
# (fuenf beste Klassifikationen x 16 Interpolationen) und zusaetzlich die
# Klassifikation des verwendeten DTM, an den GNSS-Punkten von S2 und an den
# Fusspunkten der S2-Pyramide. Die beiden Messkampagnen haben keinen
# gemeinsamen Hoehenbezug; je Kampagne wird deshalb der mittlere Versatz
# abgezogen und nur die verbleibende Abweichung bewertet. Leave-one-out prueft,
# ob der Sieger von einzelnen Punkten abhaengt. Gegenprobe zur Wahl in A0, ohne
# sie zu aendern: Gewaehlt wird nur an den GNSS-Punkten der Kalibrierwolke.
# Klassifikation und Interpolation wie in A0 auf der ganzen Flaeche.
#
# Aufruf aus dem Projektwurzelverzeichnis project:
#     Rscript files_production/phase1b_dtm_evaluation.R
# =============================================================================
suppressPackageStartupMessages({ library(lidR); library(terra) })

OUT      <- "outputs_production/B00_dtm_wahl/dtm_evaluation"
CLIPS    <- list.files("data/GNSS/DT_s2/las", full.names = TRUE)
RAW      <- "data/raw_las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped.copc.laz"
GNSS     <- "data/GNSS/DT_s2/s2_DT.csv"
PYRAMIDS <- "data/GNSS/pyramids/20230725_Pyramids.csv"
RANK1    <- "../project_val/outputs/A0_parametersuche/stage1_ranking.csv"
RANK2    <- "../project_val/outputs/A0_parametersuche/stage2_ranking.csv"
# Korrektur 15.12.2026: Der Emlid-Export hat die Antennenhoehe (1,934 m = Stab 1,80 m + Antenne 0,134 m) schon
# abgezogen. Die GNSS-Hoehen gelten also fuer den Boden, ein weiterer Abzug von 1,80 m war falsch. Die Pyramidenecken
# wurden ohne Stab gemessen, der Export zog die Stabhoehe trotzdem ab; sie wird hier wieder addiert. Beides verschiebt
# nur den konstanten Versatz um -1,80 m, der RMSE ohne Versatz und die DTM-Wahl bleiben gleich.
ROVER_H  <- 0               # m, Abzug von den GNSS-Hoehen S2 (bis 15.12.2026: 1.80)
# bis 23.10.2026 wurden 0.26 m (Pyramidenecken ueber dem Boden, nicht belegt) abgezogen
PYR_LEG  <- -1.80           # m, Abzug von den Hoehen der Pyramidenecken (bis 15.12.2026: 0)
HALB     <- 3               # m, halbe Kantenlaenge des Pyramidenausschnitts
DTM_RES  <- 0.15
# VERW     <- list(sloop_smooth = FALSE, class_threshold = 0.3, cloth_resolution = 0.3, rigidness = 2)   # verwendetes DTM: csf(FALSE, 0.3, 0.3, 2L) + tin() aus phase1_dtm.R, siehe dtm_herkunft.R
# VERW     <- list(sloop_smooth = FALSE, class_threshold = 0.3, cloth_resolution = 0.5, rigidness = 3)   # bis 23.10.2026; jetzt dtm_wahl() aus A0
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
set.seed(42)

# --- 1  Kontrollpunkte -------------------------------------------------------
g <- read.csv(text = sub(",$", "", readLines(GNSS)))
h <- readLASheader(RAW)
p <- read.csv(PYRAMIDS, check.names = FALSE)
p <- p[p$Easting > h@PHB[["Min X"]] & p$Easting < h@PHB[["Max X"]] &
       p$Northing > h@PHB[["Min Y"]] & p$Northing < h@PHB[["Max Y"]] &
       !grepl("center", p$Description, ignore.case = TRUE), ]
PKT <- rbind(
  data.frame(kampagne = "GNSS S2", punkt = paste("S2", g$Name), quelle = "gnss",
             x = g$Easting, y = g$Northing, z = g$Elevation - ROVER_H),
  data.frame(kampagne = "Pyramide S2", punkt = paste(p$Name, p$Description), quelle = "pyr",
             x = p$Easting, y = p$Northing, z = p$Elevation - PYR_LEG))
cat(sprintf("Kontrollpunkte: %d GNSS, %d Pyramidenfusspunkte\n",
            sum(PKT$quelle == "gnss"), sum(PKT$quelle == "pyr")))

# --- 2  Punktwolken ----------------------------------------------------------
# Seit 23.10.2026: jede Klassifikation auf der ganzen Flaeche (wie A0 und B01),
# interpoliert aus den Bodenpunkten der ganzen Flaeche, gerechnet nur in den
# Rasterstuecken um die Kontrollpunkte (Rasterlayout der ganzen Flaeche).
# lies <- function(...) { l <- readLAS(..., select = "xyzcr"); l@data$Classification <- 0L; l }
# WOLKE <- list(
#   gnss = lies(CLIPS),
#   pyr  = lies(RAW, filter = sprintf("-inside %f %f %f %f", mean(p$Easting) - HALB,
#                                     mean(p$Northing) - HALB, mean(p$Easting) + HALB,
#                                     mean(p$Northing) + HALB)))
VOLL <- readLAS(RAW, select = "xyz"); VOLL@data$Classification <- 0L
LAY <- lidR:::raster_materialize(lidR:::raster_layout(VOLL, DTM_RES))
fenster <- function(pk, rand) crop(LAY, ext(min(pk$x) - rand, max(pk$x) + rand, min(pk$y) - rand, max(pk$y) + rand),
                                   snap = "out")
FENSTER <- list(gnss = fenster(PKT[PKT$quelle == "gnss", ], 2), pyr = fenster(PKT[PKT$quelle == "pyr", ], HALB))

# --- 3  Kandidaten -----------------------------------------------------------
source("files_production/dtm_rezept.R")
W <- dtm_wahl()
r1 <- read.csv(RANK1); r2 <- read.csv(RANK2)
# Seit 24.10.2026: A0 vergleicht CSF und MCC mit Standardwerten; B00 bewertet
# alle aktiven Filter mit beiden Interpolationen aus Stufe 2 von A0.
if (any(!r1$algo %in% c("CSF", "PMF", "MCC")) || any(!r2$int_method %in% c("TIN", "KNN")))
  stop("Alte DTM-Rankings: zuerst A0 (Standardwerte, TIN/KNN-IDW) neu rechnen")
# ID_VERW <- r1$param_id[r1$algo == "CSF" & r1$sloop_smooth == VERW$sloop_smooth & r1$class_threshold == VERW$class_threshold &
#                        r1$cloth_resolution == VERW$cloth_resolution & r1$rigidness == VERW$rigidness]
ID_VERW <- W$cls_id
stopifnot(length(ID_VERW) == 1, ID_VERW %in% r1$param_id)
# KLASS <- r1[r1$param_id %in% c(unique(r2$cls_id), ID_VERW), ]   # bis 24.10.2026: nur Stufe-2-Klassifikationen
KLASS <- r1
# Kriging seit 23.10.2026 nicht mehr im Gitter (wie A0, Begruendung dort).
# INTERP <- rbind(data.frame(method = "TIN", k = NA, p = NA),
#                 expand.grid(method = "KNN", k = c(6, 10, 15, 20), p = c(1, 2, 3),
#                             stringsAsFactors = FALSE))
INTERP <- unique(data.frame(method = r2$int_method, k = r2$int_k, p = r2$int_p))
A0_DIR <- dirname(RANK1)

klassifiziere <- function(las, r) {
#   classify_ground(las, if (r$algo == "MCC") mcc(s = r$s, t = r$t) else
#     csf(sloop_smooth = r$sloop_smooth, class_threshold = r$class_threshold,
#         cloth_resolution = r$cloth_resolution, rigidness = as.integer(r$rigidness)))
  # Bodenklassen aus A0 (gleiche Ganzflaechenwolke, gleiche Punktreihenfolge)
  f <- file.path(A0_DIR, sprintf("boden_%s.rds", r$param_id))
  if (file.exists(f)) {
    ist <- readRDS(f)
    if (length(ist) != npoints(las)) stop("Bodenklassen aus A0 passen nicht zur Wolke: ", f)
    las@data$Classification <- ifelse(ist, 2L, 1L)
    return(filter_poi(las, Classification == 2L))
  }
  set.seed(42)
  filter_poi(suppressWarnings(classify_ground(las, dtm_filter_aus(r), last_returns = FALSE)), Classification == 2L)
}
interpoliere <- function(las, m, q)
  tryCatch(rasterize_terrain(las, res = FENSTER[[q]], algorithm = switch(m$method,
    TIN = tin(), KNN = knnidw(k = m$k, p = m$p), stop("Nur TIN oder KNN-IDW erlaubt"))),
    error = function(e) NULL)

# --- 4  Residuen aller Kandidaten -------------------------------------------
RES <- list()
for (i in seq_len(nrow(KLASS))) {
  boden <- klassifiziere(VOLL, KLASS[i, ])
  kl <- list(gnss = boden, pyr = boden)
  for (j in seq_len(nrow(INTERP))) {
    m <- INTERP[j, ]
    for (q in names(kl)) {
      d <- interpoliere(kl[[q]], m, q)
      pk <- PKT[PKT$quelle == q, ]
      z <- if (is.null(d)) NA else extract(d, cbind(pk$x, pk$y), method = "bilinear")[, 1]
      RES[[length(RES) + 1]] <- data.frame(cls_id = KLASS$param_id[i], int_method = m$method,
                                           int_k = m$k, int_p = m$p, pk[, c("kampagne", "punkt")],
                                           resid = z - pk$z)
    }
  }
  cat(sprintf("  %s fertig (%d/%d)\n", KLASS$param_id[i], i, nrow(KLASS)))
}
RES <- do.call(rbind, RES)
RES$kandidat <- paste0(RES$cls_id, "_", RES$int_method,
                       ifelse(is.na(RES$int_k), "", paste0("_k", RES$int_k)),
                       ifelse(is.na(RES$int_p), "", paste0("_p", RES$int_p)))
write.csv(RES, file.path(OUT, "residuen.csv"), row.names = FALSE)

# --- 5  Bewertung ohne Versatz -----------------------------------------------
ohne_versatz <- function(d) sqrt(mean((d$resid - ave(d$resid, d$kampagne))^2))
bewerte <- function(R) {
  R <- R[!R$kandidat %in% R$kandidat[!is.finite(R$resid)], ]
  e <- do.call(rbind, lapply(split(R, R$kandidat), function(d) data.frame(
    kandidat = d$kandidat[1], cls_id = d$cls_id[1], int_method = d$int_method[1],
    int_k = d$int_k[1], int_p = d$int_p[1],
    versatz_gnss = mean(d$resid[d$kampagne == "GNSS S2"]),
    versatz_pyramide = mean(d$resid[d$kampagne == "Pyramide S2"]),
    rmse_ohne_versatz_gnss = ohne_versatz(d[d$kampagne == "GNSS S2", ]),
    rmse_ohne_versatz = ohne_versatz(d))))
  e[order(e$rmse_ohne_versatz), ]
}
E <- bewerte(RES)
E$rang <- seq_len(nrow(E))
# E$verwendet <- E$cls_id == ID_VERW & E$int_method == "TIN"
# E$verwendet <- E$cls_id == ID_VERW & E$int_method == "KNN" & E$int_k == 15 & E$int_p == 1
E$verwendet <- E$cls_id == ID_VERW & E$int_method == W$int_method &
  (is.na(W$int_k) & is.na(E$int_k) | (!is.na(E$int_k) & !is.na(W$int_k) & E$int_k == W$int_k)) &
  (is.na(W$int_p) & is.na(E$int_p) | (!is.na(E$int_p) & !is.na(W$int_p) & E$int_p == W$int_p))
stopifnot(sum(E$verwendet) == 1)
write.csv(E, file.path(OUT, "kandidaten.csv"), row.names = FALSE)

# Gegenprobe: an den GNSS-Punkten muss die Streuung von phase1a herauskommen
v <- merge(E, r2, by = c("cls_id", "int_method", "int_k", "int_p"))
cat(sprintf("\nReproduktion phase1a: %d Kandidaten, groesste Differenz %.5f m\n",
            nrow(v), max(abs(v$rmse_ohne_versatz_gnss - sqrt(v$rmse_m^2 - v$bias_m^2)))))

# --- 6  Leave-one-out --------------------------------------------------------
sieger <- E$kandidat[1]
LOO <- do.call(rbind, lapply(unique(RES$punkt), function(pt) {
  e <- bewerte(RES[RES$punkt != pt, ])
  data.frame(ohne_punkt = pt, sieger = e$kandidat[1],
             rang_gesamtsieger = match(sieger, e$kandidat),
             rang_verwendet = match(E$kandidat[E$verwendet], e$kandidat))
}))
write.csv(LOO, file.path(OUT, "leave_one_out.csv"), row.names = FALSE)

# --- 7  Zusammenfassung ------------------------------------------------------
cat("\nBeste 10 ohne Hoehenversatz (m):\n")
print(head(E[, c("rang", "kandidat", "rmse_ohne_versatz", "rmse_ohne_versatz_gnss",
                 "versatz_gnss", "versatz_pyramide")], 10), row.names = FALSE, digits = 3)
cat("\nVerwendetes DTM:\n")
print(E[E$verwendet, c("rang", "kandidat", "rmse_ohne_versatz", "versatz_gnss", "versatz_pyramide")],
      row.names = FALSE, digits = 3)
cat(sprintf("\nLeave-one-out: Gesamtsieger %s gewinnt in %d von %d Faellen, schlechtester Rang %d\n",
            sieger, sum(LOO$sieger == sieger), nrow(LOO), max(LOO$rang_gesamtsieger)))
print(table(LOO$sieger))
