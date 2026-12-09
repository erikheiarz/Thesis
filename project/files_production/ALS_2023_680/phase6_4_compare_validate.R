 # =============================================================================
# phase6_4_compare_validate.R — VERGLEICH + VALIDIERUNG
#   RMSE / Bias / MAE / Bland-Altman:  A vs B, A/B vs Feld, A/B vs UAV.
#   Validierungskaskade (indirekt): Feld -> UAV -> ALS (+ Phase-5-Kurve, falls da).
# =============================================================================
source("files_production/ALS_2023_680/config_als.R")
source("files_production/ALS_2023_680/_ransac_helpers.R")
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })

stopifnot(file.exists(F_TILT_A), file.exists(F_TILT_B))
resA <- read.csv(F_TILT_A); resB <- read.csv(F_TILT_B)
Z <- VAL_HEIGHT_ZONE

# --- Methodenliste: optional dritte Methode (NCut-verfeinertes A) ------------
# NCut ist eine VERFEINERUNG von Zweig A, kein eigenstaendiges Verfahren -> die
# Beschriftung macht das kenntlich. Bei aktivem Hebel gehen alle Ergebnisse in
# eigene *_3m-Ordner, damit die bestehenden Zwei-Methoden-Ausgaben erhalten bleiben.
NCUT_ON <- isTRUE(INCLUDE_NCUT_IN_COMPARISON) && file.exists(F_TILT_A_NCUT)
if (isTRUE(INCLUDE_NCUT_IN_COMPARISON) && !NCUT_ON)
  cat("[6.4] Hinweis: tilt_A_ncut.csv fehlt -> Rueckfall auf Zwei-Methoden-Vergleich.\n")
resNC <- if (NCUT_ON) read.csv(F_TILT_A_NCUT) else NULL
METHODS <- list("A_klassisch" = resA, "B_stemonly" = resB)
if (NCUT_ON) METHODS <- list("A_klassisch" = resA, "A_ncut" = resNC, "B_stemonly" = resB)
OUT_COMP <- if (NCUT_ON) file.path(OUT_RUN, "compare_3m") else DIRS$comp
dir.create(OUT_COMP, recursive = TRUE, showWarnings = FALSE)
cat(sprintf("[6.4] Vergleich ueber %d Methoden -> %s\n", length(METHODS), OUT_COMP))

# gematchte Paare (fuer Bland-Altman) ------------------------------------------
nn_pairs <- function(ref, res, ref_val, res_val, max_dist = MATCH_DIST_M) {
  if (nrow(ref) == 0 || is.null(res) || nrow(res) == 0) return(NULL)
  res <- res[is.finite(res[[res_val]]) & is.finite(res$easting), , drop = FALSE]
  if (nrow(res) == 0) return(NULL)
  d <- sqrt(outer(ref$easting, res$easting, `-`)^2 + outer(ref$northing, res$northing, `-`)^2)
  nn <- apply(d, 1, which.min); dmin <- apply(d, 1, min)
  ok <- dmin <= max_dist & is.finite(ref[[ref_val]])
  if (!any(ok)) return(NULL)
  data.frame(ref = ref[[ref_val]][ok], res = res[[res_val]][nn][ok])
}

# --- 1) Feldvalidierung aller Methoden ---------------------------------------
cat("\n=== Feldvalidierung (Zone:", Z, ") ===\n")
summ <- do.call(rbind, lapply(names(METHODS), function(nm)
  cbind(zweig = nm, validate_against_field(METHODS[[nm]], FIELD, Z, MATCH_DIST_M))))
print(summ, row.names = FALSE)

# --- 2) Interne Konsistenz: alle Methodenpaare -------------------------------
cat("\n=== Paarweise Konsistenz (Zone:", Z, ") ===\n")
pairs_idx <- utils::combn(names(METHODS), 2, simplify = FALSE)
cons <- do.call(rbind, lapply(pairs_idx, function(pp)
  cbind(paar = paste(pp[1], "vs", pp[2]),
        nn_validate(METHODS[[pp[1]]], METHODS[[pp[2]]], Z, Z, MATCH_DIST_M))))
print(cons, row.names = FALSE)
write.csv(cons, file.path(OUT_COMP, "konsistenz_paarweise.csv"), row.names = FALSE)

# --- 3) A/B vs UAV (falls UAV-Referenz vorhanden) ----------------------------
uav_ok <- FALSE
if (file.exists(UAV_REF_A_CSV) && file.exists(UAV_REF_B_CSV)) {
  # FIX (04.11.2026): je Zweig die eigene UAV-Referenz (A, A_ncut -> UAV-A; B -> UAV-B), gemeinsame Flaeche
  .bb  <- uav_common_bb()
  uav  <- read_uav_ref(UAV_REF_B_CSV, .bb); uavA <- read_uav_ref(UAV_REF_A_CSV, .bb)
  if (all(c("easting","northing", Z) %in% names(uav)) && all(c("easting","northing", Z) %in% names(uavA))) {
    uav_ok <- TRUE
    vUAV <- do.call(rbind, lapply(names(METHODS), function(nm)
      cbind(zweig = nm, nn_validate(if (grepl("^A", nm)) uavA else uav, METHODS[[nm]], Z, Z, MATCH_DIST_M))))
    cat("\n=== Methoden vs UAV (Zone:", Z, ") ===\n"); print(vUAV, row.names = FALSE)
    write.csv(vUAV, file.path(OUT_COMP, "validierung_vs_UAV.csv"), row.names = FALSE)
  } else {
    cat("\n[UAV] Spalten easting/northing/", Z, " fehlen in ", UAV_TILT_CSV, " -> uebersprungen.\n", sep = "")
  }
} else cat("\n[UAV] ", UAV_TILT_CSV, " nicht gefunden -> Quervergleich uebersprungen.\n", sep = "")

# --- 4) Ergebnistabelle + Plots ----------------------------------------------
write.csv(summ, file.path(OUT_COMP, "field_validation.csv"), row.names = FALSE)

map_df <- bind_rows(lapply(names(METHODS), function(nm) {
  r <- METHODS[[nm]]; if (is.null(r) || !nrow(r)) return(NULL); cbind(r, Zweig = nm) }))

if (!is.null(map_df) && nrow(map_df) > 0) {
  p_map <- ggplot(map_df, aes(easting, northing, colour = .data[[Z]])) +
    geom_point(size = 1.3, alpha = 0.85) +
    geom_point(data = FIELD, aes(easting, northing), inherit.aes = FALSE,
               shape = 4, size = 2.6, stroke = 1, colour = "red") +
    facet_wrap(~Zweig, nrow = 1) + coord_equal() + scale_colour_viridis_c(name = "Tilt (°)") +
    labs(title = sprintf("ALS-Stammneigung — %s (rote X = Feldbaeume)",
                         paste(names(METHODS), collapse = " vs. ")),
         x = "Easting (m)", y = "Northing (m)") + theme_minimal(base_size = 11)
  ggsave(file.path(OUT_COMP, "map_tilt.png"), p_map,
         width = 4 + 3.5*length(METHODS), height = 6, dpi = 200)
}

# Bland-Altman gegen Feld (alle Methoden)
ba_all <- bind_rows(lapply(names(METHODS), function(nm) {
  pr <- nn_pairs(FIELD, METHODS[[nm]], "tilt_field", Z)
  if (is.null(pr)) NULL else cbind(pr, Zweig = nm) }))
if (!is.null(ba_all) && nrow(ba_all) > 0) {
  ba_all$mean <- (ba_all$ref + ba_all$res) / 2
  ba_all$diff <- ba_all$res - ba_all$ref
  p_ba <- ggplot(ba_all, aes(mean, diff, colour = Zweig)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_point(size = 2, alpha = 0.8) +
    labs(title = "Bland-Altman: ALS vs. Feld (Tilt)",
         x = "Mittelwert (ALS + Feld)/2 (°)", y = "Differenz ALS - Feld (°)") +
    theme_minimal(base_size = 11)
  ggsave(file.path(OUT_COMP, "bland_altman_vs_field.png"), p_ba, width = 8, height = 5, dpi = 200)
}

# --- 5) Validierungskaskade (indirekt) + Phase-5-Kurve ------------------------
cat("\n=== Validierungskaskade (indirekt) ===\n")
cat(sprintf("  Feld -> ALS:  %s\n",
            paste(sprintf("%s RMSE=%s deg (n=%s)", summ$zweig, summ$rmse, summ$n_match),
                  collapse = " | ")))
if (uav_ok) cat("  Feld -> UAV -> ALS: UAV-Bruecke oben ausgewiesen.\n")
if (file.exists(SUBSAMPLE_CURVE)) {
  cat(sprintf("  Phase-5-Subsampling-Kurve gefunden (%s) -> ALS-Dichte dort einordnen (manueller Abgleich).\n",
              SUBSAMPLE_CURVE))
} else {
  cat("  Phase-5-Subsampling-Kurve nicht gefunden -> Abgleich ALS<->Dezimierungskurve separat ergaenzen.\n")
}
cat(sprintf("\n=== FERTIG === Ergebnisse in: %s\n", OUT_COMP))
