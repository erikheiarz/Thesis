# Studienauswahl 27.10.2026: nur Datenpfade, keine Aenderung der Fits.
source("files_production/study_20261027/plan.R")
if (study_enabled()) {
  if (!exists("PATH_OVERRIDE")) PATH_OVERRIDE <- list()
  PATH_OVERRIDE$out_stem_only <- study_active_b_dir()
  PATH_OVERRIDE$seg_las <- study_active_a_seg()
}
# =============================================================================
# RAEUMLICHES MUSTER DER KACHELKARTEN - GEPRUEFT STATT ABGELESEN
# -----------------------------------------------------------------------------
# Abschnitt 6.3.1 beschrieb die Karte der vorsegmentierten Methode mit zwei
# Aussagen, die von der Abbildung abgelesen und nicht gerechnet waren:
#
#   "without a systematic gradient"
#   "the highest values occur singly and mostly at the margins"
#
# Dieses Skript prueft beide an T8_tiles_presegmented.csv und schreibt die
# Belegzahlen nach T31, damit der Kapiteltext sie liest statt sie zu behaupten.
#
# BEFUND, der die zweite Aussage umdeutet: Die Spitzenkacheln liegen zwar
# ueberwiegend am Rand, sie enthalten aber auch deutlich weniger Staemme.
# Der Median weniger Staemme streut zufaellig staerker. Die Randlage der
# Hoechstwerte ist damit vor allem ein Stichprobeneffekt, kein Randeffekt im
# Bestand.
#
# FIX: Prueft jetzt BEIDE Karten. Abschnitt 6.3.2 behauptete, die Pfeile der
# segmentierungsfreien Karte bildeten Zuege ueber benachbarte Kacheln hinweg -
# auch das war abgelesen. Die Nachbarkorrelation der Kachelmediane steht jetzt
# in T33; T31 bleibt unveraendert (gleiche Spalten, gleiche Werte).
#
# FIX: Beide Tabellen tragen zusaetzlich die Richtungseinheit in den Kacheln
# gegen Zufallsrichtungen: Ueberschuss von r je Kachel mit Block-Bootstrap-
# Intervall und Anteil signifikanter Kacheln (Abschnitt 5 unten). Die neuen
# Spalten sind hinten angehaengt.
#
# FIX: Dazu der Permutationstest (Abschnitt 6): haben Kacheln eine eigene
# Richtung ueber die Nordtendenz der Flaeche hinaus? Er braucht die Staemme
# selbst, deshalb bekommt pruefen() die Ergebnisdatei der Methode mit.
#
# FIX: Nachbarkorrelation zusaetzlich mit Permutationstest (Abschnitt 7),
# weil der p-Wert aus cor.test ueberlappende Nachbarmediane als unabhaengig
# behandelt. Dazu die Stammzahl in den Kacheln. Spalten hinten angehaengt.
#
# Aufruf aus dem Projektwurzelverzeichnis project:
#     Rscript files_production/chapter_63/tile_pattern_test.R
# =============================================================================

OUT  <- study_path("outputs_production/B05_neigung_6.3/chapter_63_uav_tilt")
TILE <- 10

pruefen <- function(datei, staemme) {
  T8 <- read.csv(file.path(OUT, datei))

  # --- 1  Gradient: haengt der Kachelmedian von der Lage ab? ----------------
  # Gewichtet mit der Stammzahl, damit Kacheln mit einem einzigen Stamm nicht
  # ebenso viel zaehlen wie Kacheln mit fuenfzehn.
  f  <- lm(med ~ tx + ty, data = T8, weights = n)
  fs <- summary(f)
  grad_p <- pf(fs$fstatistic[1], fs$fstatistic[2], fs$fstatistic[3],
               lower.tail = FALSE)

  # --- 2  Rand: weniger als 8 belegte Nachbarn ------------------------------
  nb <- sapply(seq_len(nrow(T8)), function(i)
    sum(abs(T8$tx - T8$tx[i]) <= TILE + 0.1 &
        abs(T8$ty - T8$ty[i]) <= TILE + 0.1) - 1)
  edge <- nb < 8
  top  <- T8$med >= quantile(T8$med, 0.9)

  # --- 3  Stichprobeneffekt: streuen Kacheln mit wenigen Staemmen staerker? -
  dev <- abs(T8$med - median(T8$med))
  c_n <- cor.test(T8$n, dev, method = "spearman", exact = FALSE)

  # --- 4  Klumpung: aehneln Kacheln ihren Nachbarn? -------------------------
  nbmed <- sapply(seq_len(nrow(T8)), function(i) {
    k <- abs(T8$tx - T8$tx[i]) <= TILE + 0.1 & abs(T8$ty - T8$ty[i]) <= TILE + 0.1
    k[i] <- FALSE
    if (!any(k)) NA else median(T8$med[k])
  })
  c_nb <- cor.test(T8$med, nbmed, method = "spearman", exact = FALSE)

  # --- 5  Richtungseinheit in den Kacheln gegen Zufallsrichtungen ----------
  # FIX (ersetzt den Vergleich zweier Mediane): r ist bei wenigen Staemmen
  # auch OHNE jede Vorzugsrichtung deutlich groesser als null, und zwar umso
  # mehr, je weniger Staemme eine Kachel hat. Die Differenz "Median r
  # beobachtet minus Median r bei Zufall" ist bei schiefer Verteilung und
  # kleinen n verzerrt - sie liess die segmentierungsfreie Methode (4 Staemme
  # je Kachel) viel einheitlicher erscheinen, als sie ist.
  #
  # Deshalb jetzt je Kachel der UEBERSCHUSS e = r - E[r | n]: beobachtetes r
  # minus dem Wert, den Zufallsrichtungen bei genau dieser Stammzahl ergeben.
  # Unter reinem Zufall ist der MITTELWERT von e exakt null. Seine
  # Unsicherheit liefert ein Block-Bootstrap: 30 x 30 m Bloecke aus 3 x 3
  # Kacheln werden mit Zuruecklegen gezogen, alle Kacheln eines Blocks
  # gemeinsam - benachbarte Kacheln sind nicht unabhaengig.
  ALPHA  <- 0.05
  B      <- 10000L   # Bootstrap-Wiederholungen, wie beim Feld-RMSE
  REPS_E <- 20000L   # Simulationen je Stammzahl fuer E[r | n]
  BLOCK  <- 30       # m Blockkante

  # (a) E[r | n]: mittleres r bei n zufaelligen Richtungen
  r_zufall <- function(n) {
    a <- runif(n, 0, 2 * pi)
    sqrt(mean(sin(a))^2 + mean(cos(a))^2)
  }
  set.seed(42)
  ns  <- sort(unique(T8$n))
  E_n <- setNames(vapply(ns, function(n) mean(replicate(REPS_E, r_zufall(n))), 1),
                  ns)
  med_n <- round(median(T8$n))

  # (b) Ueberschuss je Kachel
  exc <- T8$r - E_n[as.character(T8$n)]

  # (c) Rayleigh-Test je Kachel (Naeherung nach Zar)
  R_k <- T8$n * T8$r
  p_k <- exp(sqrt(1 + 4 * T8$n + 4 * (T8$n^2 - R_k^2)) - (1 + 2 * T8$n))
  sig <- p_k < ALPHA

  # (d) Block-Bootstrap fuer den mittleren Ueberschuss und den Anteil
  #     signifikanter Kacheln
  bloecke <- split(seq_len(nrow(T8)),
                   paste(floor(T8$tx / BLOCK), floor(T8$ty / BLOCK)))
  set.seed(42)
  boot <- replicate(B, {
    i <- unlist(bloecke[sample(length(bloecke), length(bloecke), replace = TRUE)])
    c(mean(exc[i]), mean(sig[i]))
  })
  ki <- function(v) unname(quantile(v, c(0.025, 0.975)))
  ki_exc <- ki(boot[1, ])
  ki_sig <- ki(boot[2, ])

  # --- 6  Permutationstest: eigene Richtung der Kacheln? ---------------------
  # FIX: Der Vergleich mit gleichverteilten Zufallsrichtungen enthaelt die
  # Nordtendenz der ganzen Flaeche mit - Zufallsrichtungen haben keine, echte
  # Kacheln erben sie. Hier werden deshalb die GEMESSENEN Azimute auf die
  # Staemme neu verteilt; Kachel- und Blockzugehoerigkeit bleiben fest. Die
  # Flaechentendenz steckt damit in der Nullverteilung, und geprueft wird nur,
  # ob Kacheln darueber hinaus eine eigene Richtung haben.
  # Zweite Variante: nur innerhalb der 30-m-Bloecke mischen. Sie haelt
  # grossraeumige Unterschiede der Richtung fest (etwa hangabhaengige), die
  # die flaechenweite Permutation sonst als Kachelstruktur werten koennte.
  NP <- 10000L
  S  <- read.csv(staemme)
  S  <- S[is.finite(S$tilt_zone_1m) & is.finite(S$azimuth_zone_1m) &
            is.finite(S$easting) & is.finite(S$northing), ]
  az <- S$azimuth_zone_1m * pi / 180
  gk <- as.integer(factor(paste(floor(S$easting / TILE), floor(S$northing / TILE))))
  gb <- split(seq_len(nrow(S)),
              paste(floor(S$easting / BLOCK), floor(S$northing / BLOCK)))
  mittel_r <- function(a) {
    n  <- as.vector(rowsum(rep(1, length(a)), gk))
    sn <- as.vector(rowsum(sin(a), gk))
    cs <- as.vector(rowsum(cos(a), gk))
    mean(sqrt((sn / n)^2 + (cs / n)^2))
  }
  r_obs <- mittel_r(az)
  if (abs(r_obs - mean(T8$r)) > 1e-9)
    stop("Kachel-r aus den Staemmen passt nicht zu ", datei, call. = FALSE)

  set.seed(42)
  perm_g <- replicate(NP, mittel_r(sample(az)))
  set.seed(42)
  perm_b <- replicate(NP, {
    a2 <- az
    for (ix in gb) a2[ix] <- az[ix][sample.int(length(ix))]
    mittel_r(a2)
  })
  p_perm <- function(v) (sum(v >= r_obs) + 1) / (length(v) + 1)

  # --- 7  Nachbarkorrelation mit Permutationstest ----------------------------
  # FIX: p_neighbour aus cor.test setzt unabhaengige Kacheln voraus. Die
  # Nachbarmediane benachbarter Kacheln ueberlappen aber - dieselbe Kachel geht
  # in bis zu acht Nachbarmediane ein -, und der p-Wert faellt zu klein aus.
  # Hier werden die Kachelmediane auf die belegten Positionen neu verteilt; die
  # Nachbarschaftsstruktur bleibt fest. Einseitig: geprueft wird, ob Kacheln
  # ihren Nachbarn AEHNLICHER sind als bei zufaelliger Anordnung. Eigener Seed
  # und nach allen bisherigen Zufallszahlen, damit die alten Spalten gleich
  # bleiben.
  nb_idx <- lapply(seq_len(nrow(T8)), function(i) {
    k <- abs(T8$tx - T8$tx[i]) <= TILE + 0.1 & abs(T8$ty - T8$ty[i]) <= TILE + 0.1
    k[i] <- FALSE
    which(k)
  })
  rho_nb <- function(m) {
    nm <- vapply(nb_idx, function(k) if (length(k)) median(m[k]) else NA_real_, numeric(1))
    cor(m, nm, method = "spearman", use = "complete.obs")
  }
  rho_nb_obs <- rho_nb(T8$med)
  if (abs(round(rho_nb_obs, 2) - round(unname(c_nb$estimate), 2)) > 1e-9)
    stop("Nachbarkorrelation weicht von cor.test ab: ", datei, call. = FALSE)
  set.seed(42)
  perm_nb <- replicate(NP, rho_nb(sample(T8$med)))

  data.frame(
    tiles                 = nrow(T8),
    median_r              = round(median(T8$r), 3),
    gradient_r2           = round(fs$r.squared, 3),
    gradient_p            = signif(grad_p, 3),
    edge_share_all_pc     = round(100 * mean(edge), 1),
    edge_share_top10_pc   = round(100 * mean(edge[top]), 1),
    median_stems_all      = median(T8$n),
    median_stems_top10    = median(T8$n[top]),
    rho_stems_vs_dev      = round(unname(c_n$estimate), 2),
    p_stems_vs_dev        = signif(c_n$p.value, 3),
    rho_neighbour         = round(unname(c_nb$estimate), 2),
    p_neighbour           = signif(c_nb$p.value, 3),
    # neu, angehaengt - die bisherigen Spalten bleiben unveraendert
    r_random_median_n     = round(E_n[[as.character(med_n)]], 3),
    # FIX: mittleres r bei Zufallsrichtungen ueber alle Kacheln - dieselbe
    # Groesse wie mean_r_tiles und perm_mean_r_global, damit Tabelle 3
    # durchgehend Mittelwerte vergleicht statt Median gegen Mittel.
    mean_r_random         = round(mean(E_n[as.character(T8$n)]), 4),
    mean_r_excess         = round(mean(exc), 3),
    mean_r_excess_lo      = round(ki_exc[1], 3),
    mean_r_excess_hi      = round(ki_exc[2], 3),
    tiles_sig_rayleigh    = sum(sig),
    tiles_sig_pc          = round(100 * mean(sig), 1),
    tiles_sig_pc_lo       = round(100 * ki_sig[1], 1),
    tiles_sig_pc_hi       = round(100 * ki_sig[2], 1),
    alpha                 = ALPHA,
    n_bootstrap           = B,
    reps_expectation      = REPS_E,
    block_m               = BLOCK,
    mean_r_tiles          = round(r_obs, 4),
    perm_mean_r_global    = round(mean(perm_g), 4),
    perm_excess_global    = round(r_obs - mean(perm_g), 3),
    perm_p_global         = round(p_perm(perm_g), 4),
    perm_mean_r_block     = round(mean(perm_b), 4),
    perm_excess_block     = round(r_obs - mean(perm_b), 3),
    perm_p_block          = round(p_perm(perm_b), 4),
    n_permutations        = NP,
    # FIX: Stammzahl in den Kacheln (Staemme mit Neigung und Azimut 0-1 m) -
    # erklaert, warum eine Methode weniger Kacheln belegt.
    stems_in_tiles        = sum(T8$n),
    rho_neighbour_perm_mean = round(mean(perm_nb), 3),
    p_neighbour_perm      = round((sum(perm_nb >= rho_nb_obs) + 1) / (NP + 1), 4))
}

R_seg <- pruefen("T8_tiles_presegmented.csv",
                 study_path("outputs_production/B03_detektion/tree_tilt/gridoptimum/tree_tilt_results_gridoptimum_harmonised.csv"))
R_stm <- pruefen("T9_tiles_segmentationfree.csv",
                 study_path("outputs_production/B03_detektion/stem_only/tree_tilt_results_stemonly_projectarea.csv"))

write.csv(R_seg, file.path(OUT, "T31_tile_pattern_presegmented.csv"), row.names = FALSE)
write.csv(R_stm, file.path(OUT, "T33_tile_pattern_segmentationfree.csv"), row.names = FALSE)

cat("\n--- vorsegmentiert (T31) ---\n"); print(t(R_seg))
cat("\n--- segmentierungsfrei (T33) ---\n"); print(t(R_stm))
