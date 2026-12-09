# ============================================================================
# Phase 6.7 — Gesamtvergleich aller ALS-Varianten (OHNE NCut)
# ----------------------------------------------------------------------------
# Traegt die Ergebnisse aller prozessierten ALS-Eingangswolken zusammen und
# erzeugt daraus Tabellen und Grafiken. Beruecksichtigt werden ausschliesslich
# die beiden Kernzweige:
#   Zweig A  = Einzelbaumsegmentierung (Li2012) + sequenzielles RANSAC
#   Zweig B  = segmentierungsfreies, seed-basiertes lokales RANSAC
# Der NCut-Zweig bleibt bewusst aussen vor (nicht fuer alle Datensaetze
# vorhanden -> waere kein fairer Vergleich).
#
# Alle Datensaetze bilden DIESELBE Flaeche ab und wurden mit identischem
# Ablauf prozessiert; sie unterscheiden sich nur in der Eingangswolke
# (Sensor / Kampagne / Punktdichte). Der Vergleich isoliert damit den
# Einfluss der Eingangsdaten.
#
# Referenz: 894 feldvalidierte UAV-Stem-Only-Neigungen.
# Zuordnung: bijektives Hungarian-Matching (Kuhn 1955) mit 2-m-Toleranz —
# identisch zu hungarian_validate() aus _ransac_helpers.R, damit die Zahlen
# mit den Einzelberichten (phase6_5) konsistent sind.
#
# Determinismus: keine Zufallsprozesse. Gleiche Eingabe -> gleiche Ausgabe.
#
# Ausgabe: outputs_production/als/gesamtvergleich/{tabellen,plots}
# ============================================================================

# --- A. Setup und Portabilitaet ---------------------------------------------

# Projektwurzel: per Umgebungsvariable ueberschreibbar, sonst aktuelles
# Arbeitsverzeichnis. Erlaubt den Lauf auf beliebigen Rechnern.
PROJECT_DIR <- Sys.getenv("ALS_PROJECT_DIR", unset = getwd())

.need <- c("dplyr", "tidyr", "ggplot2", "readr", "purrr", "tibble",
           "forcats", "scales", "clue", "lidR")
.miss <- .need[!vapply(.need, requireNamespace, logical(1), quietly = TRUE)]
if (length(.miss)) {
  stop("Fehlende Pakete: ", paste(.miss, collapse = ", "),
       "\nInstallation: install.packages(c(",
       paste0('"', .miss, '"', collapse = ", "), "))")
}

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(readr)
  library(purrr); library(tibble); library(forcats); library(scales)
  library(clue); library(lidR)
})

OUT      <- file.path(PROJECT_DIR, "outputs_production", "B07_als", "als", "gesamtvergleich")
OUT_TAB  <- file.path(OUT, "tabellen")
OUT_PLT  <- file.path(OUT, "plots")
for (p in c(OUT, OUT_TAB, OUT_PLT)) dir.create(p, recursive = TRUE, showWarnings = FALSE)

TILT_COL     <- "tilt_zone_total"   # Gesamtstamm-Neigung (robust gegen DTM-Versatz)
MATCH_DIST_M <- 2.0                 # Matching-Toleranz, wie in phase6_4

# FIX (04.11.2026): UAV-Referenz je Methode (A gegen UAV-Methode A, B gegen UAV-Methode B),
# beide auf die Bbox der B-Referenz zugeschnitten (gemeinsame Auswertungsflaeche).
F_UAV <- c("A segmentiert" = file.path(PROJECT_DIR, "outputs_production/S20261027_Varianten/A/MCC/R3_P035/application/tilt/gridoptimum/tree_tilt_results_gridoptimum_harmonised.csv"),
           "B stem-only"   = file.path(PROJECT_DIR, "outputs_production/B03_detektion/stem_only_tol010_min50/tree_tilt_results_stemonly_projectarea.csv"))

cat("--- Phase 6.7: Gesamtvergleich aller ALS-Varianten (ohne NCut) ---\n")
cat("  Projektwurzel:", PROJECT_DIR, "\n")
cat("  Ausgabe:      ", OUT, "\n\n")

# --- B. Datensatz- und Zweig-Definition -------------------------------------

# Reihenfolge spaeter nach Dichte, nicht nach dieser Liste.
# FIX: "Ausgangswolke" ist KEINE eigene Aufnahme. Die Quelldatei
# data/ALS/2025/EN23766_merged_32608.copc.laz hat exakt dieselbe Punktzahl
# (85.395.606) und Ausdehnung wie data/ALS/2025/G/EN23766_merged.copc.laz --
# dieselben Daten, nur anders kodiert (389 vs 481 MB). Der Dateiname "32608"
# ist irrefuehrend, beide liegen in EPSG:3413.
#   -> `art` trennt echte Aufnahmen von der Wiederholung. Tabellen fuehren
#      weiterhin alle Zeilen (die Wiederholung ist als Stabilitaetsmass
#      wertvoll), die dichteabhaengigen Grafiken zeigen nur die vier echten
#      Aufnahmen, damit eine Dichtestufe nicht doppelt erscheint.
DATASETS <- tribble(
  ~label,           ~dir,                              ~art,
  "2025 G",         "outputs_production/B07_als/als_2025_G",    "Aufnahme",
  "2023 680 (FW)",  "outputs_production/B07_als/als_2023_680",  "Aufnahme",
  "2025 680",       "outputs_production/B07_als/als_2025_680",  "Aufnahme",
  "2025 R",         "outputs_production/B07_als/als_2025_R",    "Aufnahme",
  "Ausgangswolke",  "outputs_production/B07_als/als",           "Wiederholung von 2025 G"
)

BRANCHES <- tribble(
  ~zweig,          ~datei,
  "A segmentiert", "branchA_segmentation/tilt_A_segmented.csv",
  "B stem-only",   "branchB_stemonly_tiled/tilt_B_stemonly_tiled.csv"
)

# --- C. Hilfsfunktionen ------------------------------------------------------

# Punktdichte aus dem LAS-Header der normalisierten Wolke (Punkte je m2).
dichte_von <- function(dir_abs) {
  f <- file.path(dir_abs, "norm", "als_nlas.laz")
  if (!file.exists(f)) return(NA_real_)
  h <- tryCatch(readLASheader(f), error = function(e) NULL)
  if (is.null(h)) return(NA_real_)
  n <- h@PHB[["Number of point records"]]
  a <- (h@PHB[["Max X"]] - h@PHB[["Min X"]]) * (h@PHB[["Max Y"]] - h@PHB[["Min Y"]])
  if (!is.finite(a) || a <= 0) return(NA_real_)
  round(n / a, 1)
}

# Bijektives Hungarian-Matching, spiegelt hungarian_validate() aus
# _ransac_helpers.R: (1) Vorfilter auf Detektionen mit mindestens einem
# Referenzbaum in Reichweite, (2) rechteckige Kostenmatrix ggf. transponiert,
# (3) Distanzschwelle nach der Zuordnung.
# Rueckgabe: Tibble der gematchten Paare (leer, wenn nichts passt).
match_paare <- function(res, uav) {
  leer <- tibble(als = numeric(0), uav = numeric(0), dist = numeric(0))
  if (is.null(res) || !nrow(res)) return(leer)
  if (!TILT_COL %in% names(res)) return(leer)

  r <- res |>
    filter(is.finite(.data[[TILT_COL]]), is.finite(easting), is.finite(northing))
  u <- uav |>
    filter(is.finite(.data[[TILT_COL]]), is.finite(easting), is.finite(northing))
  if (!nrow(r) || !nrow(u)) return(leer)

  # (1) Vorfilter: nur Detektionen nahe an mindestens einem Referenzbaum
  nah <- vapply(seq_len(nrow(r)), function(j) {
    any((u$easting - r$easting[j])^2 + (u$northing - r$northing[j])^2 <= MATCH_DIST_M^2)
  }, logical(1))
  r <- r[nah, , drop = FALSE]
  if (!nrow(r)) return(leer)

  # (2) Kostenmatrix (Zeilen = UAV, Spalten = ALS); solve_LSAP verlangt
  #     nrow <= ncol, daher ggf. transponieren.
  D  <- sqrt(outer(u$easting,  r$easting,  "-")^2 +
             outer(u$northing, r$northing, "-")^2)
  nr <- nrow(D); nc <- ncol(D)
  if (nr <= nc) {
    a  <- as.integer(solve_LSAP(D));    pr <- seq_len(nr); pc <- a
  } else {
    a  <- as.integer(solve_LSAP(t(D))); pc <- seq_len(nc); pr <- a
  }

  # (3) Distanzschwelle
  d  <- D[cbind(pr, pc)]
  ok <- d <= MATCH_DIST_M
  if (!any(ok)) return(leer)

  tibble(als  = r[[TILT_COL]][pc[ok]],
         uav  = u[[TILT_COL]][pr[ok]],
         dist = d[ok])
}

# Kennzahlen aus einem Paar-Tibble. n_ref = Groesse der UAV-Referenz.
kennzahlen <- function(paare, n_stems, n_ref) {
  if (!nrow(paare)) {
    return(tibble(n_stems = n_stems, gematcht = 0L, detekt = 0,
                  rmse = NA_real_, bias = NA_real_, mae = NA_real_,
                  r = NA_real_, r_lo = NA_real_, r_hi = NA_real_,
                  ks_d = NA_real_, ks_p = NA_real_))
  }
  d <- paare$als - paare$uav
  n <- nrow(paare)

  # Pearson-r nur bei ausreichender Streuung sinnvoll
  r <- if (n >= 3 && sd(paare$als) > 0 && sd(paare$uav) > 0) {
    suppressWarnings(cor(paare$als, paare$uav))
  } else NA_real_

  # Fisher-z-Konfidenzintervall (95 %)
  r_lo <- NA_real_; r_hi <- NA_real_
  if (is.finite(r) && n > 3) {
    z  <- atanh(r); se <- 1 / sqrt(n - 3)
    r_lo <- tanh(z - 1.96 * se); r_hi <- tanh(z + 1.96 * se)
  }

  # Kolmogorov-Smirnov auf Verteilungsgleichheit (gegen leere/kleine Gruppen abgesichert)
  ks_d <- NA_real_; ks_p <- NA_real_
  if (n >= 5) {
    kt <- tryCatch(suppressWarnings(ks.test(paare$als, paare$uav)),
                   error = function(e) NULL)
    if (!is.null(kt)) { ks_d <- unname(kt$statistic); ks_p <- kt$p.value }
  }

  tibble(n_stems = n_stems, gematcht = n, detekt = n / n_ref,
         rmse = sqrt(mean(d^2)), bias = mean(d), mae = mean(abs(d)),
         r = r, r_lo = r_lo, r_hi = r_hi, ks_d = ks_d, ks_p = ks_p)
}

# --- D. Daten einsammeln -----------------------------------------------------

for (f in F_UAV) if (!file.exists(f)) stop("UAV-Referenz nicht gefunden: ", f)
.ub <- read_csv(F_UAV[["B stem-only"]], show_col_types = FALSE) |>
  filter(is.finite(easting), is.finite(northing))
BB_UAV <- c(range(.ub$easting), range(.ub$northing))
uav_je <- lapply(F_UAV, function(f) read_csv(f, show_col_types = FALSE) |>
  filter(is.finite(.data[[TILT_COL]]), is.finite(easting), is.finite(northing),
         easting >= BB_UAV[1], easting <= BB_UAV[2], northing >= BB_UAV[3], northing <= BB_UAV[4]))
N_REF <- vapply(uav_je, nrow, integer(1))
uav <- uav_je[["B stem-only"]]   # fuer die Verteilungsgrafik unten (Referenz B)
cat("[D] UAV-Referenz A:", N_REF[["A segmentiert"]], "| B:", N_REF[["B stem-only"]], "\n")

kombis <- tidyr::crossing(DATASETS, BRANCHES)

sammeln <- function(label, dir, zweig, datei) {
  dir_abs <- file.path(PROJECT_DIR, dir)
  pfad    <- file.path(dir_abs, datei)
  res     <- if (file.exists(pfad)) read_csv(pfad, show_col_types = FALSE) else NULL
  n_stems <- if (is.null(res)) 0L else nrow(res)
  paare   <- match_paare(res, uav_je[[zweig]])

  cat(sprintf("  %-16s %-14s n=%5d  gematcht=%4d\n",
              label, zweig, n_stems, nrow(paare)))

  list(
    kennzahl = bind_cols(tibble(datensatz = label, zweig = zweig),
                         kennzahlen(paare, n_stems, N_REF[[zweig]])),
    paare    = if (nrow(paare)) mutate(paare, datensatz = label, zweig = zweig) else NULL,
    roh      = if (!is.null(res) && n_stems > 0 && TILT_COL %in% names(res)) {
                 tibble(datensatz = label, zweig = zweig,
                        tilt = res[[TILT_COL]]) |> filter(is.finite(tilt))
               } else NULL
  )
}

cat("[D] Ergebnisse einsammeln:\n")
gesammelt <- pmap(list(kombis$label, kombis$dir, kombis$zweig, kombis$datei), sammeln)

dichten <- DATASETS |>
  mutate(dichte = map_dbl(dir, ~ dichte_von(file.path(PROJECT_DIR, .x))))
cat("\n[D] Punktdichten (Pkt/m2):\n")
walk2(dichten$label, dichten$dichte,
      ~ cat(sprintf("  %-16s %s\n", .x, ifelse(is.na(.y), "n/a", .y))))

# Zentrale Tabellen
kennzahlen_tab <- map_dfr(gesammelt, "kennzahl") |>
  left_join(dichten |> select(label, dichte), by = c("datensatz" = "label")) |>
  left_join(DATASETS |> select(label, art), by = c("datensatz" = "label")) |>
  relocate(dichte, art, .after = datensatz) |>
  arrange(desc(dichte), zweig)

paare_lang <- map_dfr(gesammelt, "paare")
roh_lang   <- map_dfr(gesammelt, "roh")

# Faktor-Reihenfolge fuer alle Grafiken: absteigende Dichte
lvl <- kennzahlen_tab |> distinct(datensatz, dichte) |>
  arrange(desc(dichte)) |> pull(datensatz)
setze_lvl <- function(df) mutate(df, datensatz = factor(datensatz, levels = lvl))
kennzahlen_tab <- setze_lvl(kennzahlen_tab)
if (nrow(paare_lang)) paare_lang <- setze_lvl(paare_lang)
if (nrow(roh_lang))   roh_lang   <- setze_lvl(roh_lang)

# --- E. Tabellen -------------------------------------------------------------

schreib_tab <- function(df, name) {
  f <- file.path(OUT_TAB, name)
  write_csv(df, f)
  cat("  Tabelle:", name, "\n")
}

cat("\n[E] Tabellen schreiben:\n")

# G1 — Hauptuebersicht
schreib_tab(
  kennzahlen_tab |>
    mutate(across(c(detekt), ~ round(.x, 3)),
           across(c(rmse, bias, mae), ~ round(.x, 2)),
           across(c(r, r_lo, r_hi, ks_d), ~ round(.x, 3)),
           ks_p = signif(ks_p, 3)),
  "G1_uebersicht_alle_varianten.csv")

# G2 — Verteilungskennzahlen je Datensatz/Zweig, plus UAV-Referenz
verteilung <- roh_lang |>
  group_by(datensatz, zweig) |>
  summarise(n = n(), median = median(tilt), mean = mean(tilt),
            sd = sd(tilt), iqr = IQR(tilt),
            p10 = quantile(tilt, .10), p90 = quantile(tilt, .90),
            .groups = "drop")
uav_ref_zeile <- bind_rows(lapply(names(uav_je), function(z) mutate(uav_je[[z]], zweig = z))) |>
  group_by(zweig) |>
  summarise(datensatz = "UAV (Referenz)", n = n(),
            median = median(.data[[TILT_COL]]), mean = mean(.data[[TILT_COL]]),
            sd = sd(.data[[TILT_COL]]), iqr = IQR(.data[[TILT_COL]]),
            p10 = quantile(.data[[TILT_COL]], .10),
            p90 = quantile(.data[[TILT_COL]], .90))
schreib_tab(
  bind_rows(mutate(verteilung, datensatz = as.character(datensatz)), uav_ref_zeile) |>
    mutate(across(where(is.numeric), ~ round(.x, 2))),
  "G2_verteilungskennzahlen.csv")

# G3 — Inferenz: Korrelation mit Konfidenzintervall, KS-Test
schreib_tab(
  kennzahlen_tab |>
    select(datensatz, dichte, zweig, gematcht, r, r_lo, r_hi, ks_d, ks_p) |>
    mutate(r2 = round(r^2, 4),
           across(c(r, r_lo, r_hi, ks_d), ~ round(.x, 3)),
           ks_p = signif(ks_p, 3)),
  "G3_inferenz_r_ci_ks.csv")

# G4 — Dichte-Wirkung: kompakte Gegenueberstellung der beiden Zweige
schreib_tab(
  kennzahlen_tab |>
    select(datensatz, dichte, zweig, n_stems, detekt, rmse, r) |>
    pivot_wider(names_from = zweig,
                values_from = c(n_stems, detekt, rmse, r)) |>
    arrange(desc(dichte)),
  "G4_dichtewirkung_A_vs_B.csv")

# G5 — Alle gematchten Paare (Rohdaten fuer eigene Auswertungen)
if (nrow(paare_lang)) {
  schreib_tab(paare_lang |>
                select(datensatz, zweig, als, uav, dist) |>
                mutate(across(c(als, uav, dist), ~ round(.x, 3))),
              "G5_gematchte_paare.csv")
}

# --- F. Grafiken -------------------------------------------------------------

theme_als <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        plot.title    = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(colour = "grey30", size = 9.5),
        plot.caption  = element_text(colour = "grey45", size = 8, hjust = 0),
        strip.text    = element_text(face = "bold", size = 9),
        legend.position = "bottom")
FARBEN <- c("A segmentiert" = "#1f78b4", "B stem-only" = "#e31a1c")

sichern <- function(p, name, b = 9, h = 6) {
  f <- file.path(OUT_PLT, name)
  ggsave(f, p, width = b, height = h, dpi = 300, bg = "white")
  cat("  Grafik:", name, "\n")
}

cat("\n[F] Grafiken erzeugen:\n")

# Dichteabhaengige Grafiken nur ueber die echten Aufnahmen (siehe FIX oben):
# die Wiederholung liegt auf derselben Dichtestufe und wuerde sie verdoppeln.
hat_dichte <- kennzahlen_tab |> filter(is.finite(dichte), art == "Aufnahme")

# P1 — Detektionsrate gegen Punktdichte.
# Kernaussage: Die Dichte entscheidet, OB ein Stamm gefunden wird.
if (nrow(hat_dichte)) {
  p1 <- ggplot(hat_dichte, aes(dichte, detekt, colour = zweig)) +
    geom_line(linewidth = .7, alpha = .8) +
    geom_point(size = 3) +
    scale_colour_manual(values = FARBEN, name = NULL) +
    scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, NA)) +
    scale_x_log10(breaks = sort(unique(hat_dichte$dichte))) +
    labs(title = "Detektionsrate gegen Punktdichte",
         subtitle = "Zweig B bricht zwischen 118 und 32 Pkt/m² zusammen; Zweig A haelt deutlich laenger",
         x = "Punktdichte (Pkt/m², log-Skala)", y = "Detektionsrate gegen UAV-Referenz",
         caption = "Bijektives Hungarian-Matching, 2-m-Toleranz. Referenz: 894 UAV-Staemme.") +
    theme_als
  sichern(p1, "P1_detektionsrate_vs_dichte.png", 8, 5.5)
}

# P2 — RMSE gegen Punktdichte.
# Kernaussage: Die Genauigkeit ist NICHT dichtegetrieben (flach ueber Faktor 12).
rmse_dat <- hat_dichte |> filter(is.finite(rmse))
if (nrow(rmse_dat)) {
  p2 <- ggplot(rmse_dat, aes(dichte, rmse, colour = zweig)) +
    geom_hline(yintercept = mean(rmse_dat$rmse), linetype = "dashed",
               colour = "grey55", linewidth = .4) +
    geom_line(linewidth = .7, alpha = .8) +
    geom_point(size = 3) +
    scale_colour_manual(values = FARBEN, name = NULL) +
    scale_x_log10(breaks = sort(unique(rmse_dat$dichte))) +
    coord_cartesian(ylim = c(0, max(rmse_dat$rmse) * 1.25)) +
    labs(title = "Neigungs-RMSE gegen Punktdichte",
         subtitle = "Ueber eine Dichtespanne von Faktor 12 praktisch unveraendert — der Fehler ist nicht dichtegetrieben",
         x = "Punktdichte (Pkt/m², log-Skala)", y = "RMSE gegen UAV (Grad)",
         caption = "Gestrichelt: Mittelwert ueber alle Varianten. Nur Kombinationen mit gematchten Paaren.") +
    theme_als
  sichern(p2, "P2_rmse_vs_dichte.png", 8, 5.5)
}

# P3 — Einzelbaum-Korrelation mit 95 %-Konfidenzintervall (Forest-Plot).
# Zeigt, dass die r-Unterschiede zwischen den Datensaetzen nicht abgesichert sind.
ci_dat <- kennzahlen_tab |> filter(is.finite(r), is.finite(r_lo))
if (nrow(ci_dat)) {
  p3 <- ggplot(ci_dat, aes(r, fct_rev(datensatz), colour = zweig)) +
    geom_vline(xintercept = 0, colour = "grey55", linewidth = .4) +
    # FIX: geom_errorbarh() ist ab ggplot2 4.0.0 veraltet -> geom_errorbar()
    # mit orientation = "y" (identische Darstellung, zukunftssicher).
    geom_errorbar(aes(xmin = r_lo, xmax = r_hi), orientation = "y",
                  width = .22, position = position_dodge(width = .55),
                  linewidth = .6) +
    geom_point(size = 2.8, position = position_dodge(width = .55)) +
    scale_colour_manual(values = FARBEN, name = NULL) +
    labs(title = "Einzelbaum-Korrelation mit 95 %-Konfidenzintervall",
         subtitle = "Fisher-z-Intervalle; die Unterschiede zwischen den Datensaetzen sind nicht abgesichert",
         x = "Pearson-r (ALS gegen UAV)", y = NULL,
         caption = "Intervalle schliessen die Null aus = Korrelation real, aber durchweg schwach (r² = 1–11 %).") +
    theme_als
  sichern(p3, "P3_korrelation_konfidenzintervalle.png", 8, 5.5)
}

# P4 — Neigungsverteilungen aller Varianten gegen die UAV-Referenz.
if (nrow(roh_lang)) {
  uav_tilt <- uav |> filter(is.finite(.data[[TILT_COL]])) |> pull(TILT_COL)
  p4 <- ggplot(roh_lang, aes(tilt)) +
    geom_density(data = tibble(tilt = uav_tilt), aes(tilt),
                 inherit.aes = FALSE, fill = "grey75", colour = NA, alpha = .55) +
    geom_density(aes(colour = zweig), linewidth = .75) +
    scale_colour_manual(values = FARBEN, name = NULL) +
    facet_wrap(~ datensatz, ncol = 2) +
    coord_cartesian(xlim = c(0, 75)) +
    labs(title = "Neigungsverteilungen der ALS-Varianten gegen die UAV-Referenz",
         subtitle = "Graue Flaeche: UAV-Referenz (894 Staemme). Farbige Linien: ALS-Zweige.",
         x = "Stammneigung (Grad)", y = "Dichte",
         caption = "Verteilungstreue und Einzelbaum-Genauigkeit sind unabhaengige Eigenschaften.") +
    theme_als
  sichern(p4, "P4_neigungsverteilungen.png", 9, 7)
}

# P5 — Einzelbaum-Streudiagramm ALS gegen UAV.
if (nrow(paare_lang)) {
  p5 <- ggplot(paare_lang, aes(uav, als, colour = zweig)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey55",
                linetype = "dashed", linewidth = .4) +
    geom_point(alpha = .35, size = .9) +
    geom_smooth(method = "lm", se = FALSE, linewidth = .7, formula = y ~ x) +
    scale_colour_manual(values = FARBEN, name = NULL) +
    facet_grid(zweig ~ datensatz) +
    coord_equal(xlim = c(0, 75), ylim = c(0, 75)) +
    labs(title = "Einzelbaum-Vergleich: ALS gegen UAV",
         subtitle = "Gestrichelt: 1:1-Linie. Durchgezogen: lineare Anpassung.",
         x = "UAV-Neigung (Grad)", y = "ALS-Neigung (Grad)",
         caption = "Starke Streuung um die 1:1-Linie bei allen Varianten = schwache Einzelbaum-Zuordnung.") +
    theme_als + theme(legend.position = "none")
  sichern(p5, "P5_scatter_ALS_vs_UAV.png", 12, 6)
}

# P6 — Bland-Altman (Uebereinstimmung statt Korrelation).
if (nrow(paare_lang)) {
  ba <- paare_lang |> mutate(mittel = (als + uav) / 2, diff = als - uav)
  ba_stat <- ba |> group_by(datensatz, zweig) |>
    summarise(bias = mean(diff), lo = mean(diff) - 1.96 * sd(diff),
              hi = mean(diff) + 1.96 * sd(diff), .groups = "drop")
  p6 <- ggplot(ba, aes(mittel, diff, colour = zweig)) +
    geom_hline(yintercept = 0, colour = "grey55", linewidth = .4) +
    geom_point(alpha = .3, size = .9) +
    geom_hline(data = ba_stat, aes(yintercept = bias), linewidth = .5) +
    geom_hline(data = ba_stat, aes(yintercept = lo), linetype = "dotted", linewidth = .45) +
    geom_hline(data = ba_stat, aes(yintercept = hi), linetype = "dotted", linewidth = .45) +
    scale_colour_manual(values = FARBEN, name = NULL) +
    facet_grid(zweig ~ datensatz) +
    labs(title = "Bland-Altman: Uebereinstimmung ALS gegen UAV",
         subtitle = "Durchgezogen: Bias. Gepunktet: 95 %-Uebereinstimmungsgrenzen (Bland & Altman 1986).",
         x = "Mittelwert aus ALS und UAV (Grad)", y = "Differenz ALS − UAV (Grad)",
         caption = "Bias nahe null bei breiten Grenzen = korrekt im Mittel, unzuverlaessig im Einzelfall.") +
    theme_als + theme(legend.position = "none")
  sichern(p6, "P6_bland_altman.png", 12, 6)
}

# P7 — Absolute Stammzahlen je Variante.
p7 <- ggplot(kennzahlen_tab, aes(fct_rev(datensatz), n_stems, fill = zweig)) +
  geom_col(position = position_dodge(width = .8), width = .7) +
  geom_text(aes(label = n_stems), position = position_dodge(width = .8),
            hjust = -0.15, size = 2.9, colour = "grey25") +
  scale_fill_manual(values = FARBEN, name = NULL) +
  coord_flip(clip = "off") +
  expand_limits(y = max(kennzahlen_tab$n_stems, na.rm = TRUE) * 1.12) +
  labs(title = "Detektierte Staemme je ALS-Variante",
       subtitle = "Datensaetze nach absteigender Punktdichte",
       x = NULL, y = "Anzahl detektierter Staemme",
       caption = "Zweig B faellt bei duennen Wolken vollstaendig aus (0–17 Staemme).") +
  theme_als
sichern(p7, "P7_stammzahlen.png", 8, 5.5)

# --- G. Konsolenzusammenfassung ---------------------------------------------

cat("\n--- Zusammenfassung ---\n")
print(kennzahlen_tab |>
        select(datensatz, dichte, zweig, n_stems, gematcht, detekt, rmse, bias, r) |>
        mutate(detekt = round(detekt, 3),
               across(c(rmse, bias), ~ round(.x, 2)),
               r = round(r, 3)) |>
        as.data.frame(), row.names = FALSE)

cat("\nTabellen:", OUT_TAB, "\n")
cat("Grafiken:", OUT_PLT, "\n")
cat("--- Phase 6.7 abgeschlossen ---\n")
