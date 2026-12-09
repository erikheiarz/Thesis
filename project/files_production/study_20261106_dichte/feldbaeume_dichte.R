# Feldbaeume im Dichtevergleich UAV-SfM ausgeduennt / ALS (06.11.2026, Wunsch der Nutzerin). Nur Lesen.
#
# Je Dichte und Methode: wie viele der Feldbaeume finden die ausgeduennte UAV-SfM-Wolke, die ALS-Daten und die
# UAV-SfM-Wolke in voller Dichte, und wie gross ist der RMSE gegen die Feldneigung.
#  Feldbaeume  FIELD aus files_production/ALS/config_als.R (S1 + S2, tilt_field = atan(h/v)); im Ausschnitt liegen
#              nur die fuenf S2-Baeume.
#  Zuordnung   match_pairs() aus files_production/ALS/phase6_5_results_report.R mit deckel = TRUE (ungarisch,
#              Sperrkosten ueber 2 m, wie Kapitel 5.2) - dieselbe Funktion wie Abbildung 27.
#  Neigung     ganzer Stamm (tilt_zone_total), wie Tabelle 23 und Abbildung 27.
#  RMSE        nur bei mindestens zwei Paaren (Kapitel 5.2). Zusaetzlich je Methode und Dichte der RMSE auf den
#              Feldbaeumen, die ausgeduennte UAV-SfM-Wolke und ALS beide gefunden haben.
# Die ALS-Zeilen muessen T5_validierung_uebersicht.csv (Zeilen "Feld") nach dem Neulauf von 6.5 gleichen; das
# Skript prueft das, wenn T5 nach der Korrektur geschrieben wurde.
#
# Aufruf aus project:  Rscript files_production/study_20261106_dichte/feldbaeume_dichte.R
suppressPackageStartupMessages(library(clue))
# Ordner des Dichtevergleichs; DICHTE_BASE = "S20261106_UAV_ALS_Dichte_ALSInlier" fuer den Lauf mit ALS-Mindest-Inliern
if (!exists("DICHTE_BASE")) DICHTE_BASE <- "S20261106_UAV_ALS_Dichte"
BASE <- file.path("outputs_production", DICHTE_BASE)
Z <- "tilt_zone_total"; MATCH_DIST_M <- 2.0
NIX <- data.frame(ref = numeric(0), res = numeric(0))

# Feldbaeume wie config_als.R (Block FIELD bis FIELD$northing, ohne die uebrige Konfiguration zu laden)
cfg <- readLines("files_production/ALS/config_als.R", encoding = "UTF-8")
a <- grep("^FIELD <- rbind\\(", cfg); b <- grep("^FIELD\\$northing", cfg)
stopifnot(length(a) == 1, length(b) == 1, b > a)
eval(parse(text = cfg[a:b]))
FIELD$fid <- seq_len(nrow(FIELD))
# Zuordnung wie Abbildung 27
for (x in parse("files_production/ALS/phase6_5_results_report.R", keep.source = FALSE))
  if (is.call(x) && identical(x[[1]], as.name("<-")) && identical(as.character(x[[2]]), "match_pairs")) eval(x)
stopifnot(is.function(match_pairs), "deckel" %in% names(formals(match_pairs)))

# Ausschnitt wie run_uav_ausduennung_als.R (Bbox der Methode-B-Referenz)
ub <- read.csv("outputs_production/B03_detektion/stem_only_tol010_min50/tree_tilt_results_stemonly_projectarea.csv")
ub <- ub[is.finite(ub$easting) & is.finite(ub$northing), ]
BB <- c(range(ub$easting), range(ub$northing))
im_bb <- function(r) r[is.finite(r$easting) & is.finite(r$northing) &
                       r$easting >= BB[1] & r$easting <= BB[2] & r$northing >= BB[3] & r$northing <= BB[4], ]
UAV <- c(A = "outputs_production/S20261027_Varianten/A/MCC/R3_P035/application/tilt/gridoptimum/tree_tilt_results_gridoptimum_harmonised.csv",
         B = "outputs_production/B03_detektion/stem_only_tol010_min50/tree_tilt_results_stemonly_projectarea.csv")
ALS <- c(A = "branchA_segmentation/tilt_A_segmented.csv", B = "branchB_stemonly_tiled/tilt_B_stemonly_tiled.csv")
DS <- data.frame(datensatz = c("2025 G", "2023 680 (FW)", "2025 680", "2025 R"), tag = c("d1182", "d318", "d120", "d101"),
                 ordner = c("als_2025_G", "als_2023_680", "als_2025_680", "als_2025_R"), dichte = c(118.2, 31.8, 12.0, 10.1))
DUENN <- c(A = "tilt/gridoptimum/tree_tilt_results_gridoptimum_harmonised.csv", B = "stem_only/tree_tilt_results_stemonly_projectarea.csv")

paare <- function(res) {
  if (is.null(res) || !nrow(res) || !Z %in% names(res)) return(data.frame(fid = integer(), tilt = numeric(), feld = numeric()))
  p <- match_pairs(FIELD, res, "fid", Z, deckel = TRUE)      # ref = Feldbaum-Nummer, res = Neigung
  data.frame(fid = as.integer(p$ref), tilt = p$res, feld = FIELD$tilt_field[as.integer(p$ref)])
}
kenn <- function(p) {
  e <- p$tilt - p$feld
  data.frame(n_feld = nrow(p), feldbaeume = paste(sprintf("%s-%d", FIELD$plot[p$fid], FIELD$tree[p$fid])[order(p$fid)], collapse = ";"),
             rmse = if (nrow(p) >= 2) sqrt(mean(e^2)) else NA_real_, bias = if (nrow(p) >= 2) mean(e) else NA_real_)
}
zeilen <- list(); gemeinsam <- list()
for (m in c("A", "B")) {
  zeilen[[length(zeilen) + 1]] <- cbind(datensatz = "UAV-SfM voll", dichte = NA, methode = m, quelle = "UAV-SfM voll",
                                        n_staemme = nrow(im_bb(read.csv(UAV[[m]]))), kenn(paare(im_bb(read.csv(UAV[[m]])))))
  for (i in seq_len(nrow(DS))) {
    rd <- im_bb(read.csv(file.path(BASE, m, DS$tag[i], DUENN[[m]])))
    ra <- read.csv(file.path("outputs_production/B07_als", DS$ordner[i], ALS[[m]]))   # wie phase6_5 (F_TILT_A/B)
    pd <- paare(rd); pa <- paare(ra)
    zeilen[[length(zeilen) + 1]] <- cbind(datensatz = DS$datensatz[i], dichte = DS$dichte[i], methode = m,
                                          quelle = "UAV-SfM ausgeduennt", n_staemme = nrow(rd), kenn(pd))
    zeilen[[length(zeilen) + 1]] <- cbind(datensatz = DS$datensatz[i], dichte = DS$dichte[i], methode = m,
                                          quelle = "ALS", n_staemme = nrow(ra), kenn(pa))
    ids <- intersect(pd$fid, pa$fid)
    r <- function(p) { p <- p[p$fid %in% ids, ]; if (nrow(p) >= 2) sqrt(mean((p$tilt - p$feld)^2)) else NA_real_ }
    gemeinsam[[length(gemeinsam) + 1]] <- data.frame(datensatz = DS$datensatz[i], dichte = DS$dichte[i], methode = m,
      n_gemeinsam = length(ids), rmse_ausgeduennt = r(pd), rmse_als = r(pa))
  }
}
T1 <- do.call(rbind, zeilen); T2 <- do.call(rbind, gemeinsam)
write.csv(T1, file.path(BASE, "feldbaeume_dichte.csv"), row.names = FALSE)
write.csv(T2, file.path(BASE, "feldbaeume_dichte_gemeinsam.csv"), row.names = FALSE)
print(T1, row.names = FALSE); cat("\nGemeinsame Feldbaeume (ausgeduennt und ALS):\n"); print(T2, row.names = FALSE)

# Gegenprobe mit T5 (Abbildung 27), sobald T5 nach der Korrektur geschrieben wurde
fix <- file.mtime("files_production/ALS_2025_G/phase6_5_results_report.R")
for (i in seq_len(nrow(DS))) {
  f <- file.path("outputs_production/B07_als", DS$ordner[i], "tabellen_3m", "T5_validierung_uebersicht.csv")
  if (!file.exists(f) || file.mtime(f) < fix) { cat("T5 noch vor der Korrektur:", DS$ordner[i], "\n"); next }
  t5 <- read.csv(f); t5 <- t5[t5$Referenz == "Feld", ]
  for (m in c("A", "B")) {
    z <- T1[T1$quelle == "ALS" & T1$datensatz == DS$datensatz[i] & T1$methode == m, ]
    t <- t5[t5$Zweig == m, ]
    # T5 gibt schon ab einem Paar einen RMSE an, dieses Skript erst ab zwei (Kapitel 5.2)
    ok <- t$n == z$n_feld && (z$n_feld < 2 || isTRUE(abs(t$rmse - z$rmse) < 0.01))
    cat(sprintf("T5 %s %s: n %d/%d, RMSE %s/%s %s\n", DS$ordner[i], m, t$n, z$n_feld, t$rmse, round(z$rmse, 2), if (ok) "gleich" else "ABWEICHUNG"))
    if (!ok) stop("Feldauswertung weicht von T5 ab: ", DS$ordner[i], " ", m)
  }
}
cat("Fertig:", file.path(BASE, "feldbaeume_dichte.csv"), "\n")
