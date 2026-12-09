# =============================================================================
# DTM-REZEPT DER KETTE AUS DER ENTSCHEIDUNG VON SCHRITT A0
# -----------------------------------------------------------------------------
# Liest project_val/outputs/A0_parametersuche/dtm_wahl.csv (geschrieben von
# project_val/files/phase1a_dtm_ganzflaeche.R) und gibt Bodenfilter und
# Interpolator als lidR-Algorithmen zurueck. Jedes Skript, das das UAV-DTM
# rechnet, nimmt das Rezept von hier; im Code steht keine feste Einstellung.
# Seit 24.10.2026: CSF, PMF oder MCC mit den Standardwerten von lidR (A0),
# Interpolation TIN oder KNN-IDW; Kriging ist ausgeschlossen.
#
# Laden aus project oder project_val:
#     source("files_production/dtm_rezept.R")            # aus project
#     source("../project/files_production/dtm_rezept.R") # aus project_val
# =============================================================================

dtm_wahl_pfad <- function() {
  ort <- basename(normalizePath(getwd(), winslash = "/", mustWork = FALSE))
  switch(ort,
         project     = "../project_val/outputs/A0_parametersuche/dtm_wahl.csv",
         project_val = "outputs/A0_parametersuche/dtm_wahl.csv",
         stop("dtm_rezept.R: aus project oder project_val laden (getwd() = ", getwd(), ")", call. = FALSE))
}

# dtm_pruefe_rezept: nur CSF mit TIN oder KNN-IDW (24.10.2026 vormittags)
dtm_pruefe_rezept <- function(w) {
  if (!as.character(w$cls_algo) %in% c("CSF", "PMF", "MCC") ||
      length(w$int_method) != 1L || !w$int_method %in% c("TIN", "KNN"))
    stop("DTM-Rezept ist veraltet oder nicht erlaubt: CSF, PMF oder MCC mit TIN oder KNN-IDW. ",
         "Zuerst A0, danach B01 B00 A1 A2 neu rechnen.", call. = FALSE)
  invisible(w)
}

dtm_wahl <- function(pfad = dtm_wahl_pfad()) {
  if (exists("DTM_RECIPE_OVERRIDE", inherits = TRUE)) {
    w <- get("DTM_RECIPE_OVERRIDE", inherits = TRUE)
    dtm_pruefe_rezept(w)
    return(w)
  }
  if (!file.exists(pfad)) stop("DTM-Wahl fehlt: ", pfad, " - zuerst Schritt A0 rechnen", call. = FALSE)
  w <- utils::read.csv(pfad, stringsAsFactors = FALSE)
  if (nrow(w) != 1L) stop("dtm_wahl.csv muss genau eine Zeile haben: ", pfad, call. = FALSE)
  w <- as.list(w)
  dtm_pruefe_rezept(w)
  w
}

.dtm_zahlen <- function(x) as.numeric(strsplit(as.character(x), ";")[[1]])

# Bodenfilter aus einer Zeile mit den Spalten von dtm_wahl.csv bzw. stage1_ranking.csv
dtm_filter_aus <- function(r) switch(as.character(if (is.null(r$cls_algo)) r$algo else r$cls_algo),
  CSF = lidR::csf(sloop_smooth = as.logical(r$sloop_smooth), class_threshold = as.numeric(r$class_threshold),
                  cloth_resolution = as.numeric(r$cloth_resolution), rigidness = as.integer(r$rigidness)),
  PMF = lidR::pmf(ws = .dtm_zahlen(r$ws), th = .dtm_zahlen(r$th)),
  MCC = lidR::mcc(s = as.numeric(r$mcc_s), t = as.numeric(r$mcc_t)),
  stop("unbekannte Bodenklassifikation: ", if (is.null(r$cls_algo)) r$algo else r$cls_algo, call. = FALSE))

dtm_bodenfilter <- function(w = dtm_wahl()) dtm_filter_aus(w)

dtm_interpolator <- function(w = dtm_wahl()) switch(w$int_method,
  TIN     = lidR::tin(),
  KNN     = lidR::knnidw(k = as.integer(w$int_k), p = as.numeric(w$int_p)),
  stop("unbekannte Interpolation in dtm_wahl.csv: ", w$int_method, call. = FALSE))

dtm_aufloesung <- function(w = dtm_wahl()) as.numeric(w$res_m)

dtm_filter_text <- function(w) switch(as.character(w$cls_algo),
  CSF = sprintf("CSF (class threshold %g m, cloth resolution %g m, rigidness %d, %s slope smoothing)",
                as.numeric(w$class_threshold), as.numeric(w$cloth_resolution), as.integer(w$rigidness),
                if (as.logical(w$sloop_smooth)) "with" else "no"),
  PMF = sprintf("PMF (window sizes %s m, thresholds %s m)", gsub(";", "/", w$ws), gsub(";", "/", w$th)),
  MCC = sprintf("MCC (s = %g, t = %g)", as.numeric(w$mcc_s), as.numeric(w$mcc_t)))

dtm_rezept_text <- function(w = dtm_wahl()) {
  i <- switch(w$int_method, TIN = "TIN",
              KNN = sprintf("KNN-IDW (k = %d, p = %g)", as.integer(w$int_k), as.numeric(w$int_p)))
  sprintf("%s, %s + %s, %g m", w$cls_id, dtm_filter_text(w), i, as.numeric(w$res_m))
}

dtm_kennung <- function(w = dtm_wahl()) paste0(w$cls_id, "_", switch(w$int_method, TIN = "TIN",
  KNN = sprintf("KNN_k%d_p%g", as.integer(w$int_k), as.numeric(w$int_p))))
