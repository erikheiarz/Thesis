# =============================================================================
# PHASE 4d.3 — RELIEF- & UNTERGRUND-VARIABLEN AN GEMATCHTEN STAEMMEN
# -----------------------------------------------------------------------------
# Verwendet das in Phase 2d (Abschnitt H2) berechnete Hungarian-Matching
# (gespeichert als matched_stemonly_vs_field.csv) und prueft, ob die Excel-
# Rohwerte am Feldbaum die LiDAR-Stammneigung am gematchten RANSAC-Stamm
# vorhersagen.
#
# DATENFLUSS:
#   phase2d_stem_only_ransac.R
#     -> stem_only/tree_tilt_results_stemonly_projectarea.csv  (alle RANSAC-Staemme)
#     -> stem_only/matched_stemonly_vs_field.csv               (nur gematchte; SoT)
#
#   phase4d_relief_analysis_matched_trees.R   <-- DIESES SKRIPT
#     liest matched_stemonly_vs_field.csv  +  Excel-Rohwerte
#     joint per field_id -> master
#     korreliert Excel-Variable vs tilt_zone_2m (= LiDAR-Tilt am Match-Baum)
#
# WICHTIG — Datenintegritaet (Vorgabe des Autors):
#   - Excel-Werte werden 1:1 uebernommen, KEINE Mittelung.
#   - Literatur-Indikatoren (Fujii, Lloyd) in einem separat markierten Block.
#   - Single Source of Truth fuer die Matches ist Phase 2d.
#
# HYPOTHESEN (literaturgeleitet):
#   H1: Hoehere ALT-Werte am Stamm korrelieren mit Tilt        (Fujii 2022)
#   H2: Asymmetrische ALT (D1 vs D2) deutet auf Mound-Rising   (Lloyd 2003)
#   H3: Hoehere SM beschleunigt Permafrosttau                   (Rainfall paper)
#   H4: Position (Trough/Edge/Center) bestimmt Tilt             (Kokelj 2007)
#
# LITERATUR:
#   Efron & Tibshirani (1993) An Introduction to the Bootstrap. Chapman & Hall.
#   Fujii et al. (2022). Global Change Biology 28, 3920-3928.
#   Kokelj et al. (2007). Arctic Antarctic Alpine Res. 39, 99-109.
#   Kuhn, H.W. (1955). Naval Res. Logistics Quarterly 2, 83-97.
#   Lloyd et al. (2003). Permafrost & Periglacial Processes 14, 93-101.
# =============================================================================

# Pakete: tidyr-Bauwarnung gezielt unterdruecken, echte Warnungen bleiben sichtbar
suppressPackageStartupMessages(
  withCallingHandlers({
    library(readxl)
    library(dplyr)
    library(ggplot2)
    library(tidyr)
  }, warning = function(w) {
    if (grepl("wurde unter R Version|was built under R version",
              conditionMessage(w))) invokeRestart("muffleWarning")
  })
)

source("files_production/config_production.R")


# =============================================================================
# A. EINSTELLUNGEN
# =============================================================================
OUT_DIR <- PATH$out_matched
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Eingang: Match-CSV aus Phase 2d (Single Source of Truth)
INPUT_MATCH_CSV <- file.path(PATH$out_stem_only,
                             "matched_stemonly_vs_field.csv")

# Eingang: Excel-Feldwerte (volle Spaltenbreite — SM/ALT/T an TT/D1/D2)
INPUT_FIELD_XL  <- PATH$field_xlsx

# Statistik-Parameter
TILT_REF     <- "tilt_zone_1m"   # LiDAR-Tilt am gematchten Baum (Phase 2d Spalten-Name!)
N_BOOT       <- 1000L            # Bootstrap-Iterationen
MIN_N_COR    <- 4L               # Mindestpaare fuer Korrelation
BOOT_SEED    <- 10000L           # deterministische Basis fuer Bootstrap-RNG

stopifnot(exists("MASTER_SEED"))
set.seed(MASTER_SEED)


# =============================================================================
# B1. MATCH-CSV AUS PHASE 2d LADEN
# =============================================================================
cat("\n=== B1. Match-CSV aus Phase 2d laden ===\n")

if (!file.exists(INPUT_MATCH_CSV))
  stop("Match-CSV nicht gefunden: ", INPUT_MATCH_CSV,
       "\n  Bitte zuerst phase2d_stem_only_ransac.R (Abschnitt H) ausfuehren.")

matched <- read.csv(INPUT_MATCH_CSV, stringsAsFactors = FALSE)
cat(sprintf("  %d gematchte Baeume geladen aus:\n  %s\n",
            nrow(matched), INPUT_MATCH_CSV))

# Sanity: erwartete Spalten existieren
expected_cols <- c("field_id", "treeID", "dist_m",
                   "tilt_field", TILT_REF)
missing_cols <- setdiff(expected_cols, names(matched))
if (length(missing_cols) > 0)
  stop("Match-CSV fehlen Spalten: ", paste(missing_cols, collapse = ", "),
       "\n  Vorhanden: ", paste(names(matched), collapse = ", "))

cat(sprintf("  Ziel-Variable %s: %d finite Werte (von %d)\n",
            TILT_REF,
            sum(is.finite(matched[[TILT_REF]])),
            nrow(matched)))


# =============================================================================
# B2. EXCEL-ROHWERTE LADEN (volle Spaltenbreite)
# =============================================================================
cat("\n=== B2. Excel-Rohwerte laden ===\n")

field_full <- read_excel(
  INPUT_FIELD_XL,
  sheet     = FIELD_SHEET,    # = 1L
  skip      = 14L,            # Metadaten + Sub-Header ueberspringen
  col_names = FALSE
) |>
  select(
    field_id      = 1,
    h_cm          = 2,
    v_cm          = 3,
    azimuth_field = 4,
    position_cat  = 5,
    topo_diff_cm  = 6,
    tt_sm_pct     = 8,    # Stammposition
    tt_t_c        = 10,
    tt_alt_cm     = 11,
    d1_sm_pct     = 12,   # 1 m in Neigungsrichtung
    d1_t_c        = 14,
    d1_alt_cm     = 15,
    d2_sm_pct     = 16,   # 1 m gegen Neigungsrichtung
    d2_t_c        = 18,
    d2_alt_cm     = 19
  ) |>
  mutate(across(-position_cat,
                ~ suppressWarnings(as.numeric(.)))) |>
  filter(!is.na(field_id)) |>
  mutate(field_id = as.integer(field_id))

cat(sprintf("  %d Excel-Zeilen mit Rohwerten\n", nrow(field_full)))


# =============================================================================
# C. MASTER-TABELLE: Excel-Rohwerte + LiDAR-Tilt des Match-Baums
# =============================================================================
cat("\n=== C. Master-Tabelle bauen ===\n")

# Excel-Spalten, die NICHT in matched.csv stehen (h_cm/v_cm/azimuth_field stehen
# dort schon — wir behalten die Werte aus matched.csv als kanonisch)
excel_extra_cols <- c("position_cat", "topo_diff_cm",
                      "tt_sm_pct", "tt_t_c", "tt_alt_cm",
                      "d1_sm_pct", "d1_t_c", "d1_alt_cm",
                      "d2_sm_pct", "d2_t_c", "d2_alt_cm")

master <- matched |>
  left_join(field_full |> select(field_id, all_of(excel_extra_cols)),
            by = "field_id")

cat(sprintf("  Master-Tabelle: %d Zeilen x %d Spalten\n",
            nrow(master), ncol(master)))

# Diagnose: wie viele finite Werte hat jede Excel-Variable im Match-Set?
cat("  Diagnose finite Werte pro Excel-Variable:\n")
for (v in excel_extra_cols) {
  if (v %in% names(master)) {
    nfin <- sum(is.finite(suppressWarnings(as.numeric(master[[v]]))))
    cat(sprintf("    %-20s n_finite = %d\n", v, nfin))
  }
}

write.csv(master, file.path(OUT_DIR, "master_field_lidar.csv"),
          row.names = FALSE)
cat(sprintf("  Gespeichert: %s\n",
            file.path(OUT_DIR, "master_field_lidar.csv")))


print(master)

library(ggplot2)

ggplot(data = master) +
  geom_point(mapping=aes(x=tilt_zone_1m, y=d1_alt_cm, color=treeID))

#hier viele plots aus Workshop plotten!


# =============================================================================
# D. HELPER-FUNKTIONEN — typstabile Korrelations-Pipeline
# =============================================================================

# D1. Bootstrap-CI (Perzentil-Methode)
#     - deterministisch: set.seed(BOOT_SEED + i) je Iteration
#     - returnt benannten num(3); NA bei n < MIN_N_COR oder degeneriertem rs
bootstrap_cor <- function(x, y, n_boot = N_BOOT,
                          method = "spearman", seed_base = BOOT_SEED) {
  ok <- is.finite(x) & is.finite(y)
  x  <- x[ok]; y <- y[ok]; n <- length(x)
  if (n < MIN_N_COR)
    return(c(mean = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_))
  rs <- numeric(n_boot)
  for (i in seq_len(n_boot)) {
    set.seed(seed_base + i)
    idx   <- sample.int(n, n, replace = TRUE)
    rs[i] <- suppressWarnings(cor(x[idx], y[idx], method = method))
  }
  rs <- rs[is.finite(rs)]
  if (length(rs) < 2L)
    return(c(mean = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_))
  c(mean  = as.numeric(mean(rs)),
    ci_lo = as.numeric(unname(quantile(rs, 0.025))),
    ci_hi = as.numeric(unname(quantile(rs, 0.975))))
}

# D2. Eine Korrelations-Zeile (Spearman + Pearson + Bootstrap)
#     Strikte numerische Coercion -> verhindert spaeteres abs()/order()-Versagen
cor_row <- function(x, y, var_name, n_boot = N_BOOT) {
  # Sicherstellen, dass die Eingaben numerisch sind (Excel-Spalten koennten
  # als character durchgereicht werden, wenn der Import gestolpert ist)
  x <- suppressWarnings(as.numeric(x))
  y <- suppressWarnings(as.numeric(y))
  ok <- is.finite(x) & is.finite(y)
  n  <- sum(ok)
  if (n < MIN_N_COR) {
    cat(sprintf("    [skip] %-25s n=%d < %d\n", var_name, n, MIN_N_COR))
    return(NULL)
  }
  xo <- x[ok]; yo <- y[ok]

  ct_sp <- suppressWarnings(cor.test(xo, yo, method = "spearman",
                                     exact = FALSE))
  ct_pe <- cor.test(xo, yo, method = "pearson")
  bb    <- bootstrap_cor(x, y, n_boot = n_boot)

  sp_r <- as.numeric(unname(ct_sp$estimate))
  sp_p <- as.numeric(ct_sp$p.value)
  pe_r <- as.numeric(unname(ct_pe$estimate))
  pe_p <- as.numeric(ct_pe$p.value)
  b_m  <- as.numeric(bb["mean"])
  b_lo <- as.numeric(bb["ci_lo"])
  b_hi <- as.numeric(bb["ci_hi"])
  b_sig <- isTRUE(!is.na(b_lo) && !is.na(b_hi) && (b_lo > 0 || b_hi < 0))

  data.frame(
    variable    = as.character(var_name),
    n           = as.integer(n),
    spearman_r  = round(sp_r, 3),
    spearman_p  = signif(sp_p, 3),
    pearson_r   = round(pe_r, 3),
    pearson_p   = signif(pe_p, 3),
    boot_r_mean = round(b_m,  3),
    boot_ci_lo  = round(b_lo, 3),
    boot_ci_hi  = round(b_hi, 3),
    boot_signif = b_sig,
    stringsAsFactors = FALSE
  )
}

# D3. Robuste Liste->data.frame Reduktion (Fix gegen abs(NULL$col))
empty_cor_df <- function(extra_cols = NULL) {
  base <- data.frame(
    variable    = character(0),
    n           = integer(0),
    spearman_r  = numeric(0),
    spearman_p  = numeric(0),
    pearson_r   = numeric(0),
    pearson_p   = numeric(0),
    boot_r_mean = numeric(0),
    boot_ci_lo  = numeric(0),
    boot_ci_hi  = numeric(0),
    boot_signif = logical(0),
    stringsAsFactors = FALSE
  )
  for (cn in names(extra_cols)) base[[cn]] <- extra_cols[[cn]]
  base
}

bind_cor_rows <- function(rows_list, extra_cols = NULL) {
  rows_list <- Filter(Negate(is.null), rows_list)
  if (length(rows_list) == 0L) return(empty_cor_df(extra_cols))
  out <- dplyr::bind_rows(rows_list)
  out$spearman_r  <- as.numeric(out$spearman_r)
  out$boot_r_mean <- as.numeric(out$boot_r_mean)
  out$boot_ci_lo  <- as.numeric(out$boot_ci_lo)
  out$boot_ci_hi  <- as.numeric(out$boot_ci_hi)
  out
}


# =============================================================================
# E. KORRELATIONEN — EXCEL-ROHWERTE vs LiDAR-TILT
# =============================================================================
cat("\n=== E. Korrelationen: Excel-Rohwerte vs LiDAR-Tilt ===\n")
cat(sprintf("    Ziel-Variable: %s   (n_master=%d, n_boot=%d)\n\n",
            TILT_REF, nrow(master), N_BOOT))

# ROHWERT-Variablen aus Excel (NICHT abgeleitet!)
raw_field_vars <- c(
  "tt_alt_cm",  "d1_alt_cm",  "d2_alt_cm",
  "tt_sm_pct",  "d1_sm_pct",  "d2_sm_pct",
  "tt_t_c",     "d1_t_c",     "d2_t_c",
  "topo_diff_cm"
)
raw_field_vars <- intersect(raw_field_vars, names(master))

raw_results <- vector("list", length(raw_field_vars))
y_tilt      <- master[[TILT_REF]]
for (i in seq_along(raw_field_vars)) {
  v <- raw_field_vars[i]
  raw_results[[i]] <- cor_row(master[[v]], y_tilt, var_name = v)
}

raw_df <- bind_cor_rows(raw_results)
if (nrow(raw_df) > 0) names(raw_df)[1] <- "excel_variable"

# Sortieren NUR wenn data.frame nicht leer ist UND Spalte numerisch
if (nrow(raw_df) > 0 && is.numeric(raw_df$spearman_r) &&
    any(is.finite(raw_df$spearman_r))) {
  raw_df <- raw_df[order(-abs(raw_df$spearman_r)), ]
} else {
  cat("  [Hinweis] raw_df leer oder spearman_r ohne finite Werte -- ",
      "Sortierung uebersprungen.\n", sep = "")
}

cat("--- Tabelle: Rohwert vs LiDAR-Tilt (sortiert nach |r|) ---\n")
if (nrow(raw_df) > 0) {
  print(raw_df, row.names = FALSE)
} else {
  cat("  (leer)\n")
}

write.csv(raw_df,
          file.path(OUT_DIR, "correlations_raw_excel_vs_lidar.csv"),
          row.names = FALSE)


# =============================================================================
# F. LITERATUR-INDIKATOREN — explizit als Aggregat ausgewiesen
#    Diese Spalten sind NICHT in der Excel — sie sind interpretative
#    Konstruktionen aus der Permafrost-Literatur.
# =============================================================================
cat("\n=== F. Literatur-abgeleitete Indikatoren ===\n")

# Helfer: Division mit Schutz gegen 0 / NA
safe_div <- function(num, den)
  ifelse(is.finite(den) & den > 0, num / den, NA_real_)

master_lit <- master |>
  mutate(
    # Fujii et al. (2022, Fig. 1d): Hummock-Size-Indicator
    fujii_hummock_indicator = safe_div(
      pmax(tt_alt_cm, d1_alt_cm, d2_alt_cm, na.rm = FALSE),
      pmin(tt_alt_cm, d1_alt_cm, d2_alt_cm, na.rm = FALSE)),
    # Lloyd et al. (2003): ALT-Asymmetrie in Fallrichtung
    lloyd_delta_alt_falldir = d1_alt_cm - d2_alt_cm,
    # SM-/Temperatur-Asymmetrie (analog Rainfall paper)
    delta_sm_falldir        = d1_sm_pct - d2_sm_pct,
    delta_t_falldir         = d1_t_c    - d2_t_c
  )

lit_meta <- data.frame(
  variable = c("fujii_hummock_indicator", "lloyd_delta_alt_falldir",
               "delta_sm_falldir",        "delta_t_falldir"),
  source   = c("Fujii et al. 2022 (Fig. 1d)", "Lloyd et al. 2003",
               "Rainfall paper (analog)",     "Rainfall paper (analog)"),
  stringsAsFactors = FALSE
)

lit_results <- vector("list", nrow(lit_meta))
y_tilt_lit  <- master_lit[[TILT_REF]]
for (i in seq_len(nrow(lit_meta))) {
  v <- lit_meta$variable[i]
  if (!v %in% names(master_lit)) next
  row <- cor_row(master_lit[[v]], y_tilt_lit, var_name = v)
  if (!is.null(row)) row$source <- lit_meta$source[i]
  lit_results[[i]] <- row
}

lit_df <- bind_cor_rows(lit_results,
                        extra_cols = list(source = character(0)))
if (nrow(lit_df) > 0) names(lit_df)[1] <- "indicator"

if (nrow(lit_df) > 0 && is.numeric(lit_df$spearman_r) &&
    any(is.finite(lit_df$spearman_r))) {
  lit_df <- lit_df[order(-abs(lit_df$spearman_r)), ]
}

cat("--- Tabelle: Literatur-Indikatoren vs LiDAR-Tilt ---\n")
if (nrow(lit_df) > 0) {
  print(lit_df, row.names = FALSE)
} else {
  cat("  (leer)\n")
}

write.csv(lit_df,
          file.path(OUT_DIR, "correlations_literature_indicators.csv"),
          row.names = FALSE)


# =============================================================================
# G. KATEGORISCHE ANALYSE: Position (Kokelj 2007)
# =============================================================================
cat("\n=== G. Tilt nach Mikro-Position (Kokelj 2007) ===\n")

master_pos <- master |>
  mutate(position_cat = tolower(trimws(as.character(position_cat))),
         position_cat = case_when(
           is.na(position_cat) | position_cat == "" ~ NA_character_,
           grepl("hum",    position_cat) ~ "Hummock-Edge",
           grepl("trough", position_cat) ~ "Trough",
           grepl("center", position_cat) ~ "Center",
           grepl("edge",   position_cat) ~ "Edge",
           TRUE                          ~ "Other"
         ))

pos_summary <- master_pos |>
  filter(!is.na(position_cat)) |>
  group_by(position_cat) |>
  summarise(
    n               = dplyr::n(),
    tilt_lidar_mean = round(mean(.data[[TILT_REF]], na.rm = TRUE), 2),
    tilt_field_mean = round(mean(tilt_field,        na.rm = TRUE), 2),
    tt_alt_mean     = round(mean(tt_alt_cm,         na.rm = TRUE), 1),
    tt_sm_mean      = round(mean(tt_sm_pct,         na.rm = TRUE), 1),
    .groups = "drop"
  )
print(pos_summary, row.names = FALSE)
write.csv(pos_summary, file.path(OUT_DIR, "position_summary.csv"),
          row.names = FALSE)

pos_valid <- master_pos |>
  filter(!is.na(position_cat), is.finite(.data[[TILT_REF]]))
if (length(unique(pos_valid$position_cat)) >= 2 && nrow(pos_valid) >= 4) {
  kw <- kruskal.test(reformulate("position_cat", TILT_REF), data = pos_valid)
  cat(sprintf("Kruskal-Wallis: chi^2=%.2f, df=%d, p=%.3f (n=%d, Gruppen=%d)\n",
              as.numeric(kw$statistic), as.integer(kw$parameter),
              as.numeric(kw$p.value),
              nrow(pos_valid),
              length(unique(pos_valid$position_cat))))
} else {
  cat("  Zu wenige Gruppen oder Beobachtungen fuer Kruskal-Wallis.\n")
}


# =============================================================================
# H. VISUALISIERUNGEN
# =============================================================================
cat("\n=== H. Plots ===\n")

# H1. Scatter-Matrix Excel-Rohwerte (ohne T-Werte) vs LiDAR-Tilt
plot_vars <- intersect(
  c("tt_alt_cm", "d1_alt_cm", "d2_alt_cm",
    "tt_sm_pct", "d1_sm_pct", "d2_sm_pct",
    "topo_diff_cm"),
  names(master)
)

if (length(plot_vars) > 0 && nrow(master) >= MIN_N_COR) {
  scat_long <- master |>
    select(all_of(c(TILT_REF, plot_vars))) |>
    mutate(across(everything(), ~ suppressWarnings(as.numeric(.)))) |>
    pivot_longer(-all_of(TILT_REF),
                 names_to  = "variable",
                 values_to = "value") |>
    filter(is.finite(value), is.finite(.data[[TILT_REF]]))

  if (nrow(scat_long) > 0) {
    p_scatter <- ggplot(scat_long,
                        aes(x = value, y = .data[[TILT_REF]])) +
      geom_point(alpha = 0.85, colour = "#1D9E75", size = 3) +
      geom_smooth(method = "lm", colour = "#D85A30",
                  se = TRUE, linewidth = 0.6, formula = y ~ x) +
      facet_wrap(~ variable, scales = "free_x", ncol = 3) +
      labs(title    = sprintf("Excel-Rohwerte vs. %s (LiDAR)", TILT_REF),
           subtitle = sprintf("n=%d gematchte Baeume (Phase 2d Hungarian)",
                              nrow(master)),
           x = "Excel-Rohwert", y = sprintf("%s (deg)", TILT_REF)) +
      theme_minimal(base_size = 11)
    ggsave(file.path(OUT_DIR, "scatter_raw_vs_lidar.png"),
           p_scatter, width = 11, height = 7, dpi = 150)
    print(p_scatter)
  }
}

# Forest-Plot-Helper (Code-Duplikation H2/H3 vermieden)
forest_plot <- function(df, var_col, title, subtitle) {
  df <- df[is.finite(df$boot_r_mean) &
             is.finite(df$boot_ci_lo) &
             is.finite(df$boot_ci_hi), , drop = FALSE]
  if (nrow(df) == 0L) return(NULL)
  df$.lbl <- factor(df[[var_col]],
                    levels = df[[var_col]][order(df$boot_r_mean)])
  df$.sig <- factor(ifelse(df$boot_signif, "ja", "nein"),
                    levels = c("nein", "ja"))
  ggplot(df, aes(x = boot_r_mean, y = .lbl)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_errorbarh(aes(xmin = boot_ci_lo, xmax = boot_ci_hi),
                   height = 0.2, colour = "grey30") +
    geom_point(aes(colour = .sig), size = 3) +
    scale_colour_manual(values = c("nein" = "#185FA5", "ja" = "#D85A30"),
                        name   = "CI schliesst 0 aus", drop = FALSE) +
    labs(title = title, subtitle = subtitle,
         x = "Spearman r (Bootstrap-Mittel)", y = NULL) +
    theme_minimal(base_size = 11)
}

# H2. Forest-Plot der Bootstrap-CIs (Rohwerte)
p_forest_raw <- forest_plot(
  raw_df, var_col = "excel_variable",
  title    = "Bootstrap-CIs: Excel-Rohwerte vs LiDAR-Tilt",
  subtitle = sprintf("Spearman r, n_boot=%d, n_match=%d",
                     N_BOOT, nrow(master)))
if (!is.null(p_forest_raw)) {
  ggsave(file.path(OUT_DIR, "forest_raw_bootstrap.png"),
         p_forest_raw, width = 8, height = 5, dpi = 150)
  print(p_forest_raw)
}

# H3. Forest-Plot der Literatur-Indikatoren
p_forest_lit <- forest_plot(
  lit_df, var_col = "indicator",
  title    = "Bootstrap-CIs: Literatur-Indikatoren vs LiDAR-Tilt",
  subtitle = sprintf(
    "Aggregate aus Excel-Rohwerten (Quellen ausgewiesen) | n=%d",
    nrow(master)))
if (!is.null(p_forest_lit)) {
  ggsave(file.path(OUT_DIR, "forest_literature_indicators.png"),
         p_forest_lit, width = 8, height = 4, dpi = 150)
  print(p_forest_lit)
}


# =============================================================================
# I. METHODENBAUSTEIN
# =============================================================================
cat("\n--- Methodenbaustein fuer die Thesis ---\n")
cat(sprintf(paste0(
  "Das Hungarian-Matching von GNSS-Feldbaeumen zu RANSAC-Stem-Only-Staemmen\n",
  "wurde in Phase 2d (Abschnitt H2) durchgefuehrt und als CSV abgelegt; Phase\n",
  "4d laedt diese Match-Tabelle direkt als Single Source of Truth (n=%d).\n",
  "Die Excel-Feldwerte (Active Layer Thickness, Bodenfeuchte, Bodentemperatur,\n",
  "jeweils an drei Positionen TT/D1/D2 sowie topographischer Hoehenunterschied)\n",
  "wurden als ROHWERTE ohne Mittelung gegen die LiDAR-Stammneigung %s des\n",
  "gematchten Baums per Spearman-Rangkorrelation mit nicht-parametrischem\n",
  "95%%-Bootstrap-Konfidenzintervall (n_boot=%d, Efron & Tibshirani 1993)\n",
  "korreliert.\n\n",
  "Zusaetzlich wurden vier literaturabgeleitete Indikatoren explizit aus den\n",
  "Excel-Rohwerten konstruiert und als interpretative Aggregate ausgewiesen:\n",
  "  - Fujii-Hummock-Size-Indicator: max(ALT)/min(ALT) (Fujii et al. 2022, Fig. 1d)\n",
  "  - Lloyd-Delta-ALT: D1_ALT - D2_ALT (Lloyd et al. 2003)\n",
  "  - SM-/T-Asymmetrie in Fallrichtung\n",
  "Die kategorische Mikro-Position (Trough/Edge/Center/Hummock-Edge nach\n",
  "Kokelj et al. 2007) wurde per Kruskal-Wallis-Test evaluiert.\n\n",
  "Reproduzierbarkeit: MASTER_SEED=%d, BOOT_SEED=%d (deterministischer Bootstrap),\n",
  "MIN_N_COR=%d.\n\n",
  "Limitation: Bei n=%d gematchten Baeumen sind alle Tests statistisch\n",
  "unterpowered (minimal erreichbarer Spearman-p ~ 0.083 bei n=5). Befunde\n",
  "sind hypothesengenerierend, nicht konfirmatorisch.\n"),
  nrow(master),
  TILT_REF, N_BOOT,
  MASTER_SEED, BOOT_SEED, MIN_N_COR,
  nrow(master)))


# =============================================================================
# J. SESSION INFO + PARAMETER-LOG
# =============================================================================
sess_path <- file.path(OUT_DIR, "phase4d_matched_sessionInfo.txt")
writeLines(
  c(capture.output(sessionInfo()),
    "",
    "--- Parameter-Log ---",
    sprintf("Run-Datum       : %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    sprintf("MASTER_SEED     : %d", MASTER_SEED),
    sprintf("BOOT_SEED       : %d", BOOT_SEED),
    sprintf("N_BOOT          : %d", N_BOOT),
    sprintf("MIN_N_COR       : %d", MIN_N_COR),
    sprintf("TILT_REF        : %s", TILT_REF),
    sprintf("INPUT_MATCH_CSV : %s", INPUT_MATCH_CSV),
    sprintf("INPUT_FIELD_XL  : %s", INPUT_FIELD_XL),
    sprintf("n_matched       : %d", nrow(master))),
  sess_path)

message(sprintf("\n[Phase 4d.3] abgeschlossen. Ergebnisse in: %s", OUT_DIR))
