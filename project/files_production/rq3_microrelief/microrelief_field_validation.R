# =============================================================================
# RQ3 — FELDVALIDIERUNG DER MIKRORELIEF-GROESSEN (MODELL vs. FELD)
# -----------------------------------------------------------------------------
# Ausgelagert aus microrelief_tilt_analysis.R (frueher Abschnitt 12).
# Gegenueber der Inline-Fassung:
#   - schreibt nach OUT (Ordner des zugehoerigen Laufs), nicht nach
#     matched_field_analysis/ -> keine Mischung von Ergebnissen aus zwei Laeufen
#   - jede Korrelation mit EXAKTEM Permutationstest (n<=8 -> alle n!) statt eines
#     nackten rho. Bei n=5 ist jeder asymptotische p-Wert wertlos.
#   - zusaetzlich Jackknife (leave-one-out): zeigt, wie stark EIN Baum das
#     Ergebnis traegt. Das ist bei n=5 die ehrlichste Unsicherheitsangabe.
#   - Positionsklassen-Konfusionsmatrix Feld <-> DTM als Tabelle UND Abbildung.
#     Das ist der kritische Punkt fuer RQ3: die TPI-Klassifikation muss sich an
#     der einzigen verfuegbaren Bodenwahrheit messen lassen.
#   - beide Streudiagramme werden tatsaechlich gespeichert (vorher: ggplot()
#     ohne ggsave/print -> unter source() ohne jede Ausgabe).
#
# Hebel wie ueberall in der Pipeline: von aussen setzbar, sonst Standard.
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })

if (!exists("OUT"))        OUT        <- "outputs_production/B06_mikrorelief_6.5/microrelief/terrain_analysis_015_kette"
if (!exists("MASTER_CSV")) MASTER_CSV <- "outputs_production/B06_mikrorelief_6.5/matched_field_analysis/master_field_lidar.csv"
if (!exists("ZONE"))       ZONE       <- "zone_1m"
MODEL_CSV <- file.path(OUT, "res_terrain_selfcontained.csv")
TILT_COL  <- paste0("tilt_", ZONE)

stop_if_missing <- function(p, l) if (!file.exists(p)) stop(sprintf("%s nicht gefunden: %s", l, p), call. = FALSE)
stop_if_missing(MODEL_CSV,  "Modell-CSV")
stop_if_missing(MASTER_CSV, "Feld-CSV")

# --- exakter Permutationstest fuer Spearman (alle n! Permutationen, n <= 8) --
all_perms <- function(v) {
  if (length(v) <= 1L) return(matrix(v, 1))
  do.call(rbind, lapply(seq_along(v), function(i) cbind(v[i], all_perms(v[-i]))))
}
cor_exact <- function(x, y, label) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]; n <- length(x)
  if (n < 3L) return(data.frame(vergleich = label, n = n, rho = NA_real_, p_exakt = NA_real_,
                                jack_min = NA_real_, jack_max = NA_real_, robust = NA))
  rho <- suppressWarnings(cor(x, y, method = "spearman"))
  if (n <= 8L) {
    P  <- all_perms(seq_len(n))
    rs <- apply(P, 1, function(idx) suppressWarnings(cor(x, y[idx], method = "spearman")))
    p  <- mean(abs(rs) >= abs(rho) - 1e-12)          # zweiseitig, exakt
  } else {
    p <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE)$p.value)
  }
  jk <- vapply(seq_len(n), function(i) suppressWarnings(cor(x[-i], y[-i], method = "spearman")), numeric(1))
  data.frame(vergleich = label, n = n, rho = round(rho, 3), p_exakt = round(p, 4),
             jack_min = round(min(jk), 3), jack_max = round(max(jk), 3),
             robust = (sign(min(jk)) == sign(max(jk))) && all(abs(jk) > 0.3))
}

norm_pos <- function(s) {
  s <- tolower(trimws(s))
  ifelse(grepl("trough", s), "trough",
  ifelse(grepl("edge",   s), "edge",
  ifelse(grepl("cent",   s), "center", NA_character_)))
}

# --- Daten -------------------------------------------------------------------
mdl    <- read.csv(MODEL_CSV)
master <- read.csv(MASTER_CSV)
if (!"treeID" %in% names(master)) {                  # robust gegen doppelt gequotete Datei
  lines  <- read.csv(MASTER_CSV, header = FALSE, colClasses = "character")[[1]]
  master <- read.csv(text = paste(lines, collapse = "\n"))
}
if (!"treeID" %in% names(master)) stop("treeID fehlt in master_field_lidar.csv", call. = FALSE)

keep <- intersect(c("treeID","position_class","tpi_std","slope","roughness","vrm",
                    "curvature_plan","curvature_mean","aspect_circmean"), names(mdl))
val  <- merge(master, mdl[, keep], by = "treeID", all = FALSE)
if (!nrow(val)) stop("Kein treeID-Treffer zwischen Feld- und Modelltabelle.", call. = FALSE)

val$delta_alt <- if (all(c("d1_alt_cm","d2_alt_cm") %in% names(val))) val$d1_alt_cm - val$d2_alt_cm else NA_real_
val$field_pos <- norm_pos(val$position_cat)

cat(sprintf("\n=== RQ3 FELDVALIDIERUNG (n=%d gematchte Baeume; EXPLORATIV) ===\n", nrow(val)))
show <- intersect(c("treeID","dist_m","field_pos","position_class","tpi_std",
                    "tilt_field", TILT_COL, "tt_alt_cm","topo_diff_cm"), names(val))
print(val[, show], row.names = FALSE)

# --- 1) Korrelationen: exakter p-Wert + Jackknife ---------------------------
tab <- bind_rows(
  cor_exact(val[[TILT_COL]], val$tilt_field,   "LiDAR-Neigung ~ Feld-Neigung"),
  cor_exact(val$tt_alt_cm,   val[[TILT_COL]],  "H1: Auftautiefe (ALT) ~ Neigung"),
  cor_exact(val$tpi_std,     val$topo_diff_cm, "DTM-TPI ~ Feld-Hoehendifferenz"),
  cor_exact(val$delta_alt,   val[[TILT_COL]],  "H2: ALT-Asymmetrie ~ Neigung"),
  cor_exact(val$tt_sm_pct,   val[[TILT_COL]],  "H3: Bodenfeuchte ~ Neigung"),
  # Pruefung der naheliegenden Mediationskette Position -> Auftautiefe -> Neigung.
  # Ohne diese Zeile wuerde der Zusammenhang stillschweigend unterstellt, statt
  # geprueft zu werden. Sie gehoert deshalb in die Tabelle, unabhaengig vom Ausgang.
  cor_exact(val$tt_alt_cm,   val$tpi_std,      "Mediation: Auftautiefe (ALT) ~ TPI")
)
cat("\n--- Korrelationen (exakter Permutationstest; Jackknife = leave-one-out) ---\n")
print(tab, row.names = FALSE)
write.csv(tab, file.path(OUT, "V1_field_correlations.csv"), row.names = FALSE)

# --- 2) Positionsklasse: Feld gegen DTM -------------------------------------
lev <- c("trough","edge","center")
cm  <- val[!is.na(val$field_pos) & !is.na(val$position_class), ]
cm$field_pos      <- factor(cm$field_pos,                    levels = lev)
cm$position_class <- factor(as.character(cm$position_class), levels = lev)
n_ok  <- sum(as.character(cm$field_pos) == as.character(cm$position_class))
agree <- if (nrow(cm)) n_ok / nrow(cm) else NA_real_
conf  <- as.data.frame(table(Feld = cm$field_pos, DTM = cm$position_class))
cat(sprintf("\n--- Positionsklasse Feld <-> DTM: Uebereinstimmung %.0f%% (%d von %d) ---\n",
            100*agree, n_ok, nrow(cm)))
print(table(Feld = cm$field_pos, DTM = cm$position_class))
write.csv(conf, file.path(OUT, "V2_position_confusion.csv"), row.names = FALSE)
write.csv(data.frame(n = nrow(cm), treffer = n_ok, uebereinstimmung = round(agree, 3)),
          file.path(OUT, "V2_position_agreement.csv"), row.names = FALSE)

p_conf <- ggplot(conf, aes(DTM, Feld, fill = Freq)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = Freq), size = 5) +
  scale_fill_gradient(low = "grey92", high = "#D85A30", guide = "none") +
  labs(title = "Agreement between the field position record and the TPI classification",
       subtitle = sprintf("Cell values: number of matched stems. Cells on the diagonal are agreements. Overall agreement %.0f%% (%d of %d matched stems).",
                          100*agree, n_ok, nrow(cm)),
       x = "Position class derived from the terrain model (TPI, +/- 1 SD)",
       y = "Position class recorded in the field") +
  theme_minimal(base_size = 12)
ggsave(file.path(OUT, "V2_position_confusion.png"), p_conf, width = 6, height = 5, dpi = 150)

# --- 3) Streudiagramme (werden jetzt tatsaechlich gespeichert) --------------
mk <- function(xv, xl, yv, yl, ttl, r) {
  d <- val[is.finite(val[[xv]]) & is.finite(val[[yv]]), ]
  ggplot(d, aes(.data[[xv]], .data[[yv]])) +
    geom_smooth(method = "lm", formula = y ~ x, colour = "#D85A30", fill = "grey85") +
    geom_point(size = 3) +
    geom_text(aes(label = treeID), vjust = -1, size = 3, colour = "grey30") +
    labs(title = ttl,
         subtitle = sprintf("Points: matched stems, labelled by tree identifier. Line: least squares fit with 95%% confidence band. Spearman rho = %.2f, exact permutation p = %.3f, n = %d. Leave-one-out jackknife range %.2f to %.2f.",
                            r$rho, r$p_exakt, r$n, r$jack_min, r$jack_max),
         x = xl, y = yl) +
    theme_minimal(base_size = 11)
}
row <- function(k) tab[grepl(k, tab$vergleich, fixed = TRUE), ][1, ]   # FIX: nach Name, nicht nach Index
ggsave(file.path(OUT, "V3_alt_vs_tilt.png"),
       mk("tt_alt_cm", "Active layer thickness (cm)", TILT_COL, "Tilt 0-1 m (deg)",
          "Active layer thickness and stem tilt on the matched field trees", row("H1: Auftautiefe")), width = 7, height = 5, dpi = 150)
ggsave(file.path(OUT, "V3_tpi_vs_topodiff.png"),
       mk("topo_diff_cm", "Field height difference (cm)", "tpi_std", "TPI (standardized)",
          "Terrain-model position and the height difference measured in the field", row("DTM-TPI")), width = 7, height = 5, dpi = 150)

write.csv(val, file.path(OUT, "model_vs_field.csv"), row.names = FALSE)
cat(sprintf("\n[fertig] Feldvalidierung -> %s\n", OUT))
cat("  V1_field_correlations.csv | V2_position_confusion.{csv,png} | V3_*.png | model_vs_field.csv\n")
