# =============================================================================
# PHASE 7.0 — FEHLENDE BODENKLASSIFIKATIONEN UND DTMs ERGAENZEN (0.15 / 0.50 m)
# -----------------------------------------------------------------------------
# ZWECK
#   Stellt fuer jede Punktwolke (UAV-SfM + ALS-Kampagnen) ein Bodenprodukt in
#   BEIDEN Rasterweiten bereit, damit im Mikrorelief-Vergleich Sensoreffekt und
#   Aufloesungseffekt getrennt werden koennen.
#
#   Es wird NUR gerechnet, was fehlt. Vorhandene Produkte aus dem laufenden
#   Workflow (insbesondere die ALS-DTMs in 0.50 m aus Phase 6.1) werden
#   uebernommen. Jede Zeile der Uebersicht weist aus, ob das Produkt
#   uebernommen oder neu gerechnet wurde — das gehoert in den Methodenteil.
#
# WARUM KEIN GEMEINSAMES ZELLGITTER ERZWUNGEN WIRD
#   Die Terrain-Werte werden in extract_terrain_multiscale.R an den BAUM-
#   POSITIONEN per Punkt-Extraktion abgegriffen, nicht Zelle gegen Zelle
#   verglichen. Die Raster muessen daher dieselbe Flaeche in derselben
#   Rasterweite abdecken, aber nicht deckungsgleich sein. Genau so arbeitet
#   auch die bestehende Kette. (Ein erzwungenes gemeinsames Template scheitert
#   bei 0.15 m ohnehin: die Weite ist binaer nicht exakt darstellbar, wodurch
#   x- und y-Aufloesung bei UTM-Koordinaten um ~1e-13 auseinanderfallen.)
#
# VERSUCHSPLAN, DER DADURCH MOEGLICH WIRD
#                    0.15 m        0.50 m
#     UAV-SfM        uav_015       uav_050
#     ALS            als_015       als_050
#     SENSOREFFEKT      = ALS gegen UAV bei gleicher Rasterweite
#     AUFLOESUNGSEFFEKT = 0.50 gegen 0.15 bei gleichem Sensor
#
# BEWUSSTE EINSCHRAENKUNG
#   Neu gerechnete Bodenpunkte laufen ueber EIN Verfahren (GROUND_ALGO) mit
#   identischen Parametern. Uebernommene Produkte tragen das Verfahren, mit dem
#   sie erzeugt wurden. Die Spalte `herkunft` in uebersicht.csv macht das
#   nachvollziehbar; wer die Klassifikation vollstaendig vereinheitlichen will,
#   setzt REUSE_EXISTING <- FALSE und rechnet alles neu.
#
# AUSGABE  outputs_production/cross_sensor/dtm_multires/
#            <dataset>/ground.laz, dtm_015.tif, dtm_050.tif, meta.csv
#            uebersicht.csv
#
# LITERATUR
#   Zhang et al. (2016) Remote Sens 8(6), 501.             [CSF]
#   Evans & Hudak (2007) IEEE TGRS 45(4), 1029-1038.       [MCC]
#   Roussel et al. (2020) Remote Sens Environ 251, 112061. [lidR]
# =============================================================================

# --- A. Setup ---------------------------------------------------------------

PROJECT_DIR <- Sys.getenv("ALS_PROJECT_DIR", unset = getwd())

.need <- c("lidR", "terra", "sf", "dplyr", "readr", "purrr", "tibble")
.miss <- .need[!vapply(.need, requireNamespace, logical(1), quietly = TRUE)]
if (length(.miss)) {
  stop("Fehlende Pakete: ", paste(.miss, collapse = ", "),
       "\ninstall.packages(c(", paste0('"', .miss, '"', collapse = ", "), "))")
}
suppressPackageStartupMessages({
  library(lidR); library(terra); library(sf)
  library(dplyr); library(readr); library(purrr); library(tibble)
})

RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
MASTER_SEED <- 42L
set.seed(MASTER_SEED)
# Fortschrittsbalken aus: sie fluten sonst die Logdatei und machen Fehlermeldungen
# unauffindbar. Auf das Ergebnis hat das keinen Einfluss.
options(lidR.progress = FALSE)

# --- B. Konfiguration -------------------------------------------------------

TARGET_EPSG  <- 32608L
RESOLUTIONS  <- c(0.15, 0.50)
AOI_COLLAR_M <- 5

# HEBEL: vorhandene Produkte uebernehmen statt neu zu rechnen.
REUSE_EXISTING <- TRUE

# HEBEL: Diese Datensaetze IMMER neu klassifizieren, auch bei REUSE_EXISTING.
#
#   Warum das noetig ist: Die uebernommenen ALS-Bodenwolken tragen das in
#   Phase 6.1 je Datensatz gewaehlte Verfahren (fuer die Ausgangswolke MCC),
#   die SfM-Wolke wurde hier mit CSF klassifiziert. Ein Sensorvergleich auf
#   dieser Basis waere KONFUNDIERT -- es unterscheiden sich Sensor UND
#   Klassifikationsverfahren gleichzeitig. Wer hier den ALS-Gewinner eintraegt,
#   erzwingt fuer ihn dasselbe Verfahren wie fuer SfM, sodass im Vergleich nur
#   noch der Sensor variiert.
RECLASSIFY_KEYS <- c("als_2025_G")

GROUND_ALGO <- "csf"                  # "csf" | "mcc" — nur fuer NEU gerechnete Boeden
# CSF_PARAMS  <- list(sloop_smooth = FALSE, class_threshold = 0.5,
#                     cloth_resolution = 0.5, rigidness = 1L)
# CSF_PARAMS  <- list(sloop_smooth = FALSE, class_threshold = 0.3,       # bis 23.10.2026 fest (CSF_011)
#                     cloth_resolution = 0.5, rigidness = 3L)
MCC_PARAMS  <- list(s = 1.5, t = 0.3)
# Bodenfilter und Interpolation der neu gerechneten Boeden: das DTM-Rezept der
# Kette (Entscheidung von Schritt A0, files_production/dtm_rezept.R).
source("files_production/dtm_rezept.R")
GROUND_ALGO <- "kette"

DTM_ALGO   <- "kette"                 # "kette" | "knnidw" | "tin" | "kriging"
# KNN_PARAMS <- list(k = 10L, p = 2)
# KNN_PARAMS <- list(k = 15L, p = 1)                                     # bis 23.10.2026 fest

# Punktwolke + optional vorhandene Produkte je Datensatz.
# ground/dtm050/dtm015 = NA bedeutet: liegt nicht vor, wird gerechnet.
# FIX: Der frueher gefuehrte Eintrag "als_basis"
# (data/ALS/2025/EN23766_merged_32608.copc.laz) ist ENTFERNT -- er ist dieselbe
# Aufnahme wie als_2025_G (identische Punktzahl 85.395.606 und Ausdehnung, nur
# anders kodiert). Zwei Fehlerquellen fielen damit zusammen weg:
#   (1) Doppelzaehlung derselben Wolke in allen Vergleichen,
#   (2) der Dateiname "32608" ist irrefuehrend -- die Daten liegen in EPSG:3413.
#       Mit src_epsg = 32608 suchte der -inside-Filter im falschen
#       Koordinatensystem und fand null Punkte.
DATASETS <- tribble(
  ~key,           ~cloud,                                                                   ~src_epsg, ~label,               ~ground_vorh,                                   ~dtm050_vorh,
  "sfm_uav",      "data/raw_las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped.laz", NA,       "UAV-SfM (P4MS)",     NA_character_,                                  NA_character_,
  "als_2025_G",   "data/ALS/2025/G/EN23766_merged.copc.laz",                                  3413L,   "ALS 2025 G",         "outputs_production/B07_als/als_2025_G/dtm/als_ground.laz",   "outputs_production/B07_als/als_2025_G/dtm/als_dtm.tif",
  "als_2025_R",   "data/ALS/2025/R/EN23766_merged.las",                                       3413L,   "ALS 2025 R",         "outputs_production/B07_als/als_2025_R/dtm/als_ground.laz",   "outputs_production/B07_als/als_2025_R/dtm/als_dtm.tif",
  "als_2025_680", "data/ALS/2025/680/EN23766_merged.las",                                     3413L,   "ALS 2025 680",       "outputs_production/B07_als/als_2025_680/dtm/als_ground.laz", "outputs_production/B07_als/als_2025_680/dtm/als_dtm.tif",
  "als_2023_680", "data/ALS/2023/EN23766_merged.las",                                         3413L,   "ALS 2023 680 (FW)",  "outputs_production/B07_als/als_2023_680/dtm/als_ground.laz", "outputs_production/B07_als/als_2023_680/dtm/als_dtm.tif"
)

AOI_FROM_CSV <- "outputs_production/B03_detektion/stem_only_tol010_min50/tree_tilt_results_stemonly_projectarea.csv"
DIR_OUT <- file.path(PROJECT_DIR, "outputs_production", "B08_sensorvergleich", "dtm_multires")
dir.create(DIR_OUT, recursive = TRUE, showWarnings = FALSE)

pj <- function(...) file.path(PROJECT_DIR, ...)
res_tag <- function(r) sprintf("%03d", round(r * 100))

cat("=== Phase 7.0: Fehlende Bodenprodukte ergaenzen (0.15 / 0.50 m) ===\n")
cat("  Projektwurzel:", PROJECT_DIR, "\n  Ausgabe:      ", DIR_OUT, "\n")
cat(sprintf("  Boden (neu): %s | Interpolation: %s | Uebernahme: %s\n\n",
            GROUND_ALGO, DTM_ALGO, REUSE_EXISTING))

# --- C. Projekt-AOI ---------------------------------------------------------
# Identisch zu aoi_bbox() im ALS-Workflow: min/max der UAV-Stammpositionen
# plus Verarbeitungskragen.

f_aoi <- pj(AOI_FROM_CSV)
if (!file.exists(f_aoi)) stop("AOI-Quelle nicht gefunden: ", f_aoi)
uav <- read_csv(f_aoi, show_col_types = FALSE)
uav <- uav[is.finite(uav$easting) & is.finite(uav$northing), ]

BB   <- c(xmin = min(uav$easting), xmax = max(uav$easting),
          ymin = min(uav$northing), ymax = max(uav$northing))
BB_C <- BB + c(-AOI_COLLAR_M, AOI_COLLAR_M, -AOI_COLLAR_M, AOI_COLLAR_M)
AOI_AREA <- unname((BB["xmax"] - BB["xmin"]) * (BB["ymax"] - BB["ymin"]))
# FIX: Die Punkte werden inklusive Kragen gezaehlt, also muss auch die Flaeche
# den Kragen enthalten. Vorher wurde durch die Flaeche OHNE Kragen geteilt, was
# die Dichte um den Flaechenfaktor (hier ~1.16) ueberschaetzt hat.
AOI_AREA_C <- unname((BB_C[["xmax"]] - BB_C[["xmin"]]) * (BB_C[["ymax"]] - BB_C[["ymin"]]))

cat(sprintf("--- AOI: %.1f x %.1f m = %.0f m2 (Kragen %g m) ---\n\n",
            BB["xmax"] - BB["xmin"], BB["ymax"] - BB["ymin"], AOI_AREA, AOI_COLLAR_M))

# --- D. Hilfsfunktionen -----------------------------------------------------

# AOI ins Quellsystem uebertragen, damit -inside greift, bevor die Wolke in
# den Speicher geht.
bbox_in_src <- function(epsg) {
  if (is.na(epsg) || epsg == TARGET_EPSG) return(BB_C)
  ecken <- as.matrix(expand.grid(x = c(BB_C[["xmin"]], BB_C[["xmax"]]),
                                 y = c(BB_C[["ymin"]], BB_C[["ymax"]])))
  p <- sf::sf_project(paste0("EPSG:", TARGET_EPSG), paste0("EPSG:", epsg), ecken)
  c(xmin = min(p[, 1]) - 20, xmax = max(p[, 1]) + 20,
    ymin = min(p[, 2]) - 20, ymax = max(p[, 2]) + 20)
}

klassifiziere <- function(las) {
  if (GROUND_ALGO == "kette")    classify_ground(las, dtm_bodenfilter(), last_returns = FALSE)
  else if (GROUND_ALGO == "csf") classify_ground(las, do.call(csf, CSF_PARAMS))
  else if (GROUND_ALGO == "mcc") classify_ground(las, do.call(mcc, MCC_PARAMS))
  else stop("GROUND_ALGO unbekannt: ", GROUND_ALGO)
}

interpolator <- function() {
  if (DTM_ALGO == "kette")        dtm_interpolator()
  else if (DTM_ALGO == "knnidw")  do.call(knnidw, KNN_PARAMS)
  else if (DTM_ALGO == "tin")     tin()
  else if (DTM_ALGO == "kriging") stop("Nur TIN oder KNN-IDW sind erlaubt")
  else stop("DTM_ALGO unbekannt: ", DTM_ALGO)
}

# FIX: rasterize_terrain() verlangt das Attribut `Classification` und wertet
# darin Klasse 2 aus. `select = "xyz"` verwirft es -> "LAS object does not
# contain 'Classification' attribute". Daher "xyzc" lesen und anschliessend
# Klasse 2 setzen: die hier geladenen Wolken sind per Konstruktion reine
# Bodenwolken, tragen die Klasse aber je nach Herkunft nicht mehr.
als_bodenwolke <- function(l) {
  if (is.null(l) || is.empty(l)) return(NULL)
  l@data[["Classification"]] <- 2L
  l
}

# Bodenpunkte aus einer Datei holen: erst mit Klassenfilter, sonst ohne
# (manche gespeicherten Bodenwolken tragen keine Klasse 2 mehr).
lade_boden_datei <- function(f) {
  fi <- sprintf("-keep_class 2 -inside %f %f %f %f",
                BB_C[["xmin"]], BB_C[["ymin"]], BB_C[["xmax"]], BB_C[["ymax"]])
  l <- suppressWarnings(tryCatch(readLAS(f, select = "xyzc", filter = fi),
                                 error = function(e) NULL))
  if (is.null(l) || is.empty(l)) {
    fi2 <- sprintf("-inside %f %f %f %f",
                   BB_C[["xmin"]], BB_C[["ymin"]], BB_C[["xmax"]], BB_C[["ymax"]])
    l <- suppressWarnings(tryCatch(readLAS(f, select = "xyzc", filter = fi2),
                                   error = function(e) NULL))
  }
  als_bodenwolke(l)
}

# Boden aus der Rohwolke neu klassifizieren (inkl. Umprojektion).
boden_neu <- function(f_in, src_epsg) {
  hdr <- readLASheader(f_in)
  epsg_file <- suppressWarnings(tryCatch(sf::st_crs(hdr)$epsg, error = function(e) NA))
  epsg <- if (!is.na(src_epsg)) src_epsg else epsg_file
  if (is.na(epsg)) { epsg <- TARGET_EPSG; cat("    kein CRS erkennbar -> Zielsystem angenommen\n") }

  bs <- bbox_in_src(epsg)
  las <- suppressWarnings(readLAS(f_in, select = "xyzc",
    filter = sprintf("-inside %f %f %f %f", bs[["xmin"]], bs[["ymin"]],
                     bs[["xmax"]], bs[["ymax"]])))
  if (is.null(las) || is.empty(las)) return(NULL)
  cat(sprintf("    eingelesen: %s Punkte (EPSG:%s)\n",
              format(npoints(las), big.mark = " "), epsg))

  las <- klassifiziere(las)
  las <- filter_poi(las, Classification == 2L)
  if (is.empty(las)) return(NULL)

  X <- las@data$X; Y <- las@data$Y; Z <- las@data$Z
  if (epsg != TARGET_EPSG) {
    p <- sf::sf_project(paste0("EPSG:", epsg), paste0("EPSG:", TARGET_EPSG), cbind(X, Y))
    X <- p[, 1]; Y <- p[, 2]
    cat(sprintf("    umprojiziert EPSG:%s -> EPSG:%d\n", epsg, TARGET_EPSG))
  }
  keep <- X >= BB_C[["xmin"]] & X <= BB_C[["xmax"]] &
          Y >= BB_C[["ymin"]] & Y <= BB_C[["ymax"]]
  g <- LAS(data.frame(X = X[keep], Y = Y[keep], Z = Z[keep], Classification = 2L))
  sf::st_crs(g) <- TARGET_EPSG
  g
}

# --- E. Verarbeitung je Datensatz -------------------------------------------

verarbeite <- function(key, cloud, src_epsg, label, ground_vorh, dtm050_vorh) {
  d_out <- file.path(DIR_OUT, key)
  dir.create(d_out, recursive = TRUE, showWarnings = FALSE)
  cat(sprintf("\n--- [%s] %s ---\n", key, label))
  t0 <- Sys.time()

  # --- Bodenwolke beschaffen ---
  f_gnd_out <- file.path(d_out, "ground.laz")
  gnd <- NULL; gnd_herkunft <- NA_character_

  # Erzwungene Neuklassifikation (siehe RECLASSIFY_KEYS): alle Uebernahmewege
  # ueberspringen, damit dieser Datensatz dasselbe Verfahren erhaelt wie die
  # uebrigen neu gerechneten.
  erzwinge_neu <- key %in% RECLASSIFY_KEYS
  if (erzwinge_neu) cat("  HEBEL RECLASSIFY_KEYS: Neuklassifikation erzwungen\n")

  if (!erzwinge_neu && REUSE_EXISTING && file.exists(f_gnd_out)) {
    gnd <- als_bodenwolke(readLAS(f_gnd_out, select = "xyzc"))
    gnd_herkunft <- "bereits in 7.0 erzeugt"
    cat("  Boden: vorhandene 7.0-Wolke\n")
  }
  if (is.null(gnd) && !erzwinge_neu && REUSE_EXISTING &&
      !is.na(ground_vorh) && file.exists(pj(ground_vorh))) {
    gnd <- lade_boden_datei(pj(ground_vorh))
    if (!is.null(gnd) && !is.empty(gnd)) {
      gnd_herkunft <- paste("uebernommen:", ground_vorh)
      cat("  Boden: uebernommen aus", ground_vorh, "\n")
      writeLAS(gnd, f_gnd_out)
    } else gnd <- NULL
  }
  if (is.null(gnd)) {
    f_in <- pj(cloud)
    if (!file.exists(f_in)) { cat("  Rohwolke fehlt -> uebersprungen\n"); return(NULL) }
    cat("  Boden: neu klassifiziert (", GROUND_ALGO, ")\n", sep = "")
    gnd <- boden_neu(f_in, src_epsg)
    if (is.null(gnd)) { cat("  keine Bodenpunkte\n"); return(NULL) }
    gnd_herkunft <- paste0("neu klassifiziert (", GROUND_ALGO, ")")
    writeLAS(gnd, f_gnd_out)
  }

  n_gnd <- npoints(gnd)
  if (n_gnd < 100L) { cat("  zu wenige Bodenpunkte\n"); return(NULL) }
  cat(sprintf("  Bodenpunkte: %s (%.1f Pkt/m2)\n",
              format(n_gnd, big.mark = " "), n_gnd / AOI_AREA_C))

  # --- DTM je Rasterweite: uebernehmen wo vorhanden, sonst rechnen ---
  zeilen <- map(RESOLUTIONS, function(r) {
    tag   <- res_tag(r)
    f_dtm <- file.path(d_out, sprintf("dtm_%s.tif", tag))
    herkunft <- NA_character_

    vorhanden <- if (tag == "050") dtm050_vorh else NA_character_

    # Bei erzwungener Neuklassifikation muss auch das DTM neu gerechnet werden,
    # sonst passte es nicht zur neuen Bodenwolke.
    if (!erzwinge_neu && REUSE_EXISTING && file.exists(f_dtm)) {
      herkunft <- "bereits in 7.0 erzeugt"
    } else if (!erzwinge_neu && REUSE_EXISTING && !is.na(vorhanden) &&
               file.exists(pj(vorhanden))) {
      rr <- terra::rast(pj(vorhanden))
      if (abs(terra::res(rr)[1] - r) < 1e-6) {
        terra::writeRaster(rr, f_dtm, overwrite = TRUE)
        herkunft <- paste("uebernommen:", vorhanden)
      }
    }
    if (is.na(herkunft)) {
      dtm <- rasterize_terrain(gnd, res = r, algorithm = interpolator())
      terra::writeRaster(dtm, f_dtm, overwrite = TRUE)
      herkunft <- paste0("neu gerechnet (", DTM_ALGO, ")")
    }

    d <- terra::rast(f_dtm)
    v <- terra::values(d, mat = FALSE)
    cat(sprintf("  DTM %.2f m: %-28s belegt %.1f %%\n", r,
                sub(":.*", "", herkunft), 100 * mean(!is.na(v))))

    # Bodenpunktabdeckung in dieser Rasterweite
    ce <- terra::cellFromXY(terra::rast(terra::ext(d), resolution = terra::res(d),
                                        crs = terra::crs(d)),
                            cbind(gnd@data$X, gnd@data$Y))
    ce <- ce[!is.na(ce)]

    tibble(key = key, label = label, res_m = r, dtm_path = f_dtm,
           dtm_herkunft = herkunft, ground_herkunft = gnd_herkunft,
           n_ground = n_gnd, density_m2 = round(n_gnd / AOI_AREA_C, 2),
           ground_coverage_pct = round(100 * length(unique(ce)) / terra::ncell(d), 2),
           filled_pct = round(100 * mean(!is.na(v)), 2))
  })

  out <- bind_rows(zeilen)
  write_csv(out, file.path(d_out, "meta.csv"))
  cat(sprintf("  fertig in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  out
}

erg <- pmap(list(DATASETS$key, DATASETS$cloud, DATASETS$src_epsg, DATASETS$label,
                 DATASETS$ground_vorh, DATASETS$dtm050_vorh), verarbeite)
uebersicht <- bind_rows(erg)
if (!nrow(uebersicht)) stop("Kein Datensatz konnte verarbeitet werden.")

# --- F. Uebersicht ----------------------------------------------------------

write_csv(uebersicht, file.path(DIR_OUT, "uebersicht.csv"))

cat("\n=== Uebersicht ===\n")
print(uebersicht |>
        select(key, res_m, n_ground, density_m2, ground_coverage_pct,
               filled_pct, dtm_herkunft) |>
        mutate(dtm_herkunft = sub(":.*", "", dtm_herkunft)) |>
        as.data.frame(), row.names = FALSE)

fehlend <- setdiff(DATASETS$key, unique(uebersicht$key))
if (length(fehlend)) cat("\nNicht verarbeitet:", paste(fehlend, collapse = ", "), "\n")

n_neu  <- sum(grepl("^neu", uebersicht$dtm_herkunft))
n_ueb  <- nrow(uebersicht) - n_neu
cat(sprintf(paste0(
  "\n=== Methodenbaustein ===\n",
  "Fuer %d Punktwolken liegen digitale Gelaendemodelle in den Rasterweiten\n",
  "%s m vor. Davon wurden %d Modelle aus dem laufenden Workflow uebernommen\n",
  "und %d neu aus den Rohpunkten gerechnet; neu klassifizierte Bodenpunkte\n",
  "nutzen durchgaengig %s mit identischen Parametern, die Interpolation\n",
  "erfolgte mit %s. Alle Modelle decken dieselbe Projekt-AOI ab (%.0f m2,\n",
  "Verarbeitungskragen %g m). Die Herkunft jedes Modells ist in\n",
  "uebersicht.csv spaltenweise ausgewiesen. Damit sind Sensoreffekt und\n",
  "Aufloesungseffekt in der Mikrorelief-Analyse getrennt bestimmbar.\n"),
  length(unique(uebersicht$key)),
  paste(sprintf("%.2f", RESOLUTIONS), collapse = " und "),
  n_ueb, n_neu, toupper(GROUND_ALGO), DTM_ALGO, AOI_AREA, AOI_COLLAR_M))

writeLines(capture.output(sessionInfo()), file.path(DIR_OUT, "sessionInfo.txt"))
cat("\nAusgabe:", DIR_OUT, "\n--- Phase 7.0 abgeschlossen ---\n")
