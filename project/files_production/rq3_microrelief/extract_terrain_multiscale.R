# =============================================================================
# MULTISKALIGE TERRAIN-EXTRAKTION (MultiscaleDTM) -> TABELLE + SKALEN-SENSITIVITAET
# -----------------------------------------------------------------------------
# Berechnet ALLE Terrain-Variablen mit MultiscaleDTM (Ilich et al. 2023) ueber
# EIN konsistentes Framework und MEHRERE Fenster-Skalen, sampelt sie an jeder
# TreeID (Punkt; das Fenster IST die Analyse-Skala -> kein zusaetzlicher Buffer)
# und haengt sie an die Stem-Only-Tabelle aus Phase 2d an. Zusaetzlich:
# Skalen-Sensitivitaet (Spearman(Terrain, Tilt) je Skala) als Tabelle + Plot.
#
# Variablen je Skala (alles MultiscaleDTM; Doku: ailich.github.io/MultiscaleDTM):
#   slope, aspect      : Qfit  (qslope/qaspect; quadratische Anpassung, Wood 1996)
#   curvature          : Qfit  (profc=profile, planc=plan/tangential, meanc=mean)
#   tpi                : TPI(stand="sd")  (standardisierter TPI, De Reu 2013)
#   vrm                : VRM   (Vector Ruggedness Measure, Sappington et al. 2007)
#   adjsd              : AdjSD (slope-korrigierte Rauigkeit)
#
# Reproduzierbar: feste Skalen + Seed. terra nur fuer IO/Extraktion.
# =============================================================================
#knitr::opts_knit$set(root.dir = "C:/Users/erikh/OneDrive/Dokumente/project")
suppressPackageStartupMessages({ library(terra); library(MultiscaleDTM); library(ggplot2) })

# --- FIX (Absicherung): Eingaben und Schluesselspalten pruefen, statt spaeter
#     mit einer unverstaendlichen Meldung abzubrechen. Aendert keine Ergebnisse.
stop_if_missing <- function(path, label) {
  if (!file.exists(path)) stop(sprintf("%s nicht gefunden: %s", label, path), call. = FALSE)
}
required_cols <- function(df, cols, label = "Tabelle") {
  miss <- setdiff(cols, names(df))
  if (length(miss)) stop(sprintf("%s: Spalten fehlen: %s", label, paste(miss, collapse = ", ")), call. = FALSE)
}
safe_spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3L || length(unique(x[ok])) < 2L || length(unique(y[ok])) < 2L)
    return(data.frame(rho = NA_real_, p = NA_real_, n = sum(ok)))
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  data.frame(rho = unname(ct$estimate), p = ct$p.value, n = sum(ok))
}

# --- PARAMETER --------------------------------------------------------------
# FIX (Cross-Sensor-Hebel): Zuweisung nur, wenn nicht bereits von aussen gesetzt.
# Standalone-Lauf verhaelt sich unveraendert; phase7_2_microrelief_crosssensor.R
# kann DTM und Ausgabeordner umlenken, ohne dieses Skript zu kopieren.
if (!exists("DTM_PATH")) DTM_PATH <- "outputs_production/B01_gelaende/dtm/dtm_kette.tif"
if (!exists("STEM_CSV")) STEM_CSV <- "outputs_production/B03_detektion/stem_only/tree_tilt_results_stemonly_projectarea.csv"
if (!exists("OUT_DIR"))  OUT_DIR  <- "outputs_production/B06_mikrorelief_6.5/microrelief/terrain_analysis_015_kette"
if (!exists("SCALES_M"))        SCALES_M        <- c(1.5, 2.5, 4.5, 7.5)    # Fenster-Skalen [m] (-> ungerade Zellen gerundet)
if (!exists("PRIMARY_SCALE_M")) PRIMARY_SCALE_M <- 1.5                    # Primaer-Skala -> auch als Klarnamen-Spalten (fuer die Analyse)
if (!exists("ZONE"))            ZONE            <- "zone_1m"                # Tilt-Zone fuer die Sensitivitaet
if (!exists("MASTER_SEED"))     MASTER_SEED     <- 42
SEED <- MASTER_SEED
set.seed(SEED)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
TILT_COL <- paste0("tilt_", ZONE)

# --- DTM + Skalen-Tabelle ---------------------------------------------------
stop_if_missing(DTM_PATH, "DTM")                                              # FIX
dtm   <- terra::rast(DTM_PATH)
res_m <- terra::res(dtm)[1]
# FIX (Reproduzierbarkeit): R's round() rundet bei exakt .5 zur GERADEN Zahl.
# Fuer SCALES_M=1.5 bei res=0.15 m ist (s/res_m-1)/2 rechnerisch exakt 4.5; dass
# hier 11 statt 9 Zellen herauskommen, haengt allein daran, dass 1.5/0.15 als
# 10.000000000000002 auswertet. floor(x+0.5) macht diese Wahl deterministisch
# und erhaelt dabei GENAU das bisherige Ergebnis (11 Zellen = 1.65 m).
to_cells <- function(s) as.integer(max(3L, 2L*floor((s/res_m - 1)/2 + 0.5) + 1L))   # ungerade Zellenzahl
sc <- data.frame(req = SCALES_M)
sc$wc  <- vapply(sc$req, to_cells, integer(1))
sc$am  <- sc$wc * res_m                                                # tatsaechliche Skala [m]
sc$tag <- sub("\\.", "p", sprintf("%.1fm", sc$am))                     # 2.5 -> "2p5m"
cat(sprintf("DTM %.3f m | Skalen (m -> Zellen): %s\n", res_m,
            paste(sprintf("%.1f->%d", sc$am, sc$wc), collapse = ", ")))

# --- Stamm-Tabelle (Phase 2d) laden -----------------------------------------
stop_if_missing(STEM_CSV, "Stem-CSV")                                         # FIX
res <- read.csv(STEM_CSV)
required_cols(res, c("easting", "northing", TILT_COL), "Stem-CSV")            # FIX
res$tilt <- res[[TILT_COL]]
ok  <- is.finite(res$easting) & is.finite(res$northing)
pts <- terra::vect(res[ok, ], geom = c("easting","northing"), crs = terra::crs(dtm))

# --- je Skala: MultiscaleDTM rechnen + an TreeID sampeln (Punkt) -------------
metric_base <- c("slope","aspect","curvature_profile","curvature_plan","curvature_mean","tpi","vrm","adjsd")
for (i in seq_len(nrow(sc))) {
  wc <- sc$wc[i]; tag <- sc$tag[i]
  # FIX: include_scale = TRUE haengt die Fenstergroesse an die Ebenennamen
  # ("qslope_5x5" statt "qslope"), wodurch der Zugriff qf[["qslope"]] weiter
  # unten mit "[subset] invalid name(s)" scheitert (MultiscaleDTM 1.0.1).
  # Auf FALSE gestellt: Die Skala steckt ohnehin im `tag`, mit dem der Stack
  # unmittelbar danach umbenannt wird -> Werte und Ausgabespalten unveraendert.
  qf  <- MultiscaleDTM::Qfit(dtm, w = c(wc, wc), unit = "degrees",
                             metrics = c("qslope","qaspect","profc","planc","meanc", "features"), include_scale = FALSE, na.rm = TRUE)
  tpi <- MultiscaleDTM::TPI(dtm, w = max(1L, (wc - 1L) %/% 2L), shape = "circle", stand = "sd", na.rm = TRUE)
  vrm <- MultiscaleDTM::VRM(dtm, w = c(wc, wc), na.rm = TRUE)
  adj <- MultiscaleDTM::AdjSD(dtm, w = c(wc, wc), na.rm = TRUE)
  stk <- c(qf[["qslope"]], qf[["qaspect"]], qf[["profc"]], qf[["planc"]], qf[["meanc"]], tpi, vrm, adj)
  names(stk) <- paste0(metric_base, "_", tag)
  ex <- terra::extract(stk, pts)[, -1, drop = FALSE]                  # Punkt-Extraktion (Fenster = Skala)
  for (cn in names(stk)) { res[[cn]] <- NA_real_; res[[cn]][ok] <- ex[[cn]] }
  cat(sprintf("  Skala %-5s (%2d Zellen) extrahiert.\n", tag, wc))
}

# --- Primaer-Skala zusaetzlich als KLARNAMEN (fuer microrelief_tilt_analysis.R)
ip   <- which.min(abs(sc$am - PRIMARY_SCALE_M)); ptag <- sc$tag[ip]
alias <- c(tpi_std = "tpi", slope = "slope", roughness = "adjsd", vrm = "vrm",
           curvature_profile = "curvature_profile", curvature_plan = "curvature_plan",
           curvature_mean = "curvature_mean", aspect_circmean = "aspect")
for (plain in names(alias)) res[[plain]] <- res[[paste0(alias[[plain]], "_", ptag)]]
# FIX (Positionsklasse je TreeID): trough/edge/center aus standardisiertem TPI der
#      Primaer-Skala, Klassengrenzen bei +/-1 SD (Weiss 2001 / De Reu 2013) -> als Spalte.
#      Identisch zur Klassifikation in microrelief_tilt_analysis.R.
res$position_class <- cut(res$tpi_std, c(-Inf, -1, 1, Inf), labels = c("trough", "edge", "center"))
cat(sprintf("Primaer-Skala = %s -> Klarnamen: tpi_std, slope, roughness(=AdjSD), vrm, curvature_*, aspect_circmean, position_class\n", ptag))
cat("Positionsklasse (trough/edge/center):\n"); print(table(res$position_class, useNA = "ifany"))  # FIX

# --- Speichern --------------------------------------------------------------
OUT_CSV <- file.path(OUT_DIR, "tree_tilt_results_stemonly_multiscale_terrain.csv")
write.csv(res, OUT_CSV, row.names = FALSE)
cat(sprintf("[gespeichert] %s  (%d Zeilen x %d Spalten)\n", OUT_CSV, nrow(res), ncol(res)))

# --- SKALEN-SENSITIVITAET: Spearman(Terrain, Tilt) je Skala -----------------
metrics_lin <- c("slope","curvature_profile","curvature_plan","curvature_mean","tpi","vrm","adjsd")
sens <- do.call(rbind, lapply(seq_len(nrow(sc)), function(i){
  do.call(rbind, lapply(metrics_lin, function(m){
    col <- paste0(m, "_", sc$tag[i])
    out <- safe_spearman(res[[col]], res$tilt)                                # FIX (robust)
    data.frame(metric = m, scale_m = sc$am[i], rho = out$rho, p = out$p, n = out$n)
  }))
}))
sens$rho <- round(sens$rho, 3); sens$p <- signif(sens$p, 3)
cat("\n--- Skalen-Sensitivitaet: Spearman(Terrain, Tilt) je Skala ---\n"); print(sens, row.names = FALSE)
write.csv(sens, file.path(OUT_DIR, "scale_sensitivity.csv"), row.names = FALSE)
p_sens <- ggplot(sens, aes(scale_m, rho, colour = metric)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  geom_line() + geom_point(size = 2) +
  labs(title = "Dependence of the terrain-tilt relationship on the analysis scale",
       subtitle = sprintf("Lines: Spearman rank correlation between each terrain metric and stem tilt, computed independently at four window scales. Tilt measured in the %s zone; n = %d stems.",
                          sub("zone_", "0-", ZONE), sum(ok)),
       x = "Side length of the analysis window (m)",
       y = "Spearman rank correlation with stem tilt", colour = "Terrain metric") +
  theme_minimal(base_size = 11)
ggsave(file.path(OUT_DIR, "scale_sensitivity.png"), p_sens, width = 8, height = 5, dpi = 150)
cat("\n[fertig] Sensitivitaet -> scale_sensitivity.csv / scale_sensitivity.png\n")
