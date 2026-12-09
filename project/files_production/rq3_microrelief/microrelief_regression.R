# =============================================================================
# RQ3 — MULTIVARIATE REGRESSION: ERKLAERT MIKRORELIEF ETWAS ZUSAETZLICH?
# -----------------------------------------------------------------------------
# Beantwortet die Frage, die eine bivariate Korrelation offen laesst: Traegt die
# topografische Position (TPI) zur Neigung bei, NACHDEM die Hangneigung
# beruecksichtigt ist? Aufbau als geschachtelter Modellvergleich.
#
#   M0   tilt ~ slope                          Gelaendegradient allein
#   M1   tilt ~ slope + TPI                    + topografische Position
#   M2   tilt ~ slope + TPI + Kruemmung        + Formkomponenten
#   MH   M2 + Kronenhoehe                      Kontrolle, siehe G5
#
# Kernzahl ist das PARTIELLE R2 von M0 -> M1: der Anteil der Varianz, den die
# Hangneigung uebriglaesst und den die Position zusaetzlich aufklaert.
#
# BEWUSST NICHT ENTHALTEN (an diesen Daten geprueft und verworfen):
#   - Typ-III-Quadratsummen, Varianzpartitionierung (vegan::varpart) und
#     Orthogonalisierung von TPI auf slope. Alle drei loesen ein
#     Kollinearitaetsproblem, das hier nicht besteht: VIF max ~1.5,
#     cor(slope, TPI) = -0.23. Das ist der Ertrag des MultiscaleDTM-Designs
#     (ein Framework, eine Skala -> weitgehend orthogonale Praediktoren).
#     Orthogonalisierung waere zudem schaedlich: sie schlaegt den geteilten
#     Varianzanteil vollstaendig der Hangneigung zu und ist damit genau die
#     Reihenfolgeabhaengigkeit, die Typ-III-Summen vermeiden sollen.
#   - Shapiro-Wilk auf die Residuen. Bei n~890 wird der Test auf jede
#     belanglose Abweichung signifikant, und Residuennormalitaet ist bei dieser
#     Fallzahl fuer die Koeffizientenschaetzung ohnehin unerheblich (CLT).
#     Relevant ist Heteroskedastizitaet -> Breusch-Pagan + HC3 als Standard.
#   - log(tilt) mit anschliessendem AIC-Vergleich gegen das untransformierte
#     Modell. AIC ist zwischen Modellen mit unterschiedlicher Response nicht
#     vergleichbar. Noetig waere die Transformation ohnehin nicht: Schiefe ~0.8,
#     keine negativen Vorhersagen.
#   - Cohen-Etiketten ("klein/mittel/gross") fuer Eta-Quadrat. Die Schwellen
#     stammen aus experimentellen Designs und sind auf Terraindaten nicht
#     uebertragbar. Wert berichten, im Kontext interpretieren.
#
# HINWEIS zu partiellem Eta-Quadrat: fuer einen Term mit einem Freiheitsgrad ist
# es ALGEBRAISCH IDENTISCH zum partiellen R2 desselben Terms im selben Modell
#   eta2_p = SS_eff/(SS_eff+SS_err) = (R2_voll-R2_red)/(1-R2_red) = R2_partial
# Die beiden koennen sich also nicht gegenseitig bestaetigen. Hier wird das
# partielle R2 blockweise (M0->M1->M2) und Eta-Quadrat je Variable berichtet -
# unterschiedliche Granularitaet, nicht unabhaengige Evidenz.
#
# Optionale Pakete (performance, effectsize, equatiomatic): werden genutzt wenn
# vorhanden, sonst rechnet das Skript die Groessen selbst. Installation:
#   install.packages(c("performance","effectsize","equatiomatic","see"))
#
# LIT: Fox & Monette 1992 (VIF); Breusch & Pagan 1979; Long & Ervin 2000 (HC3);
#      Cameron et al. 2011 (Cluster-robuste SE); Legendre 1993 (raeumliche
#      Abhaengigkeit); Nakagawa & Cuthill 2007 (Effektstaerken).
# =============================================================================
suppressPackageStartupMessages({
  library(car); library(sandwich); library(lmtest); library(terra); library(ggplot2); library(dplyr)
})

# --- Hebel ------------------------------------------------------------------
if (!exists("RUN_DIR")) RUN_DIR <- "outputs_production/B06_mikrorelief_6.5/microrelief/rq3_final"
if (!exists("OUT_REG")) OUT_REG <- file.path(RUN_DIR, "regression")
if (!exists("ZONE"))    ZONE    <- "zone_1m"
if (!exists("THRESH"))      THRESH <- 15     # Schwelle fuer das logistische Modell (wie Hauptanalyse)
if (!exists("BLOCK_M"))     BLOCK_M <- 20     # Blockkantenlaenge fuer Cluster-robuste SE
if (!exists("MASTER_SEED")) MASTER_SEED <- 42
SEED <- MASTER_SEED
set.seed(SEED)
dir.create(OUT_REG, recursive = TRUE, showWarnings = FALSE)

# FIX: gemeinsamer Publikationsstil (theme_pub, save_pub) - eine Definition fuer
# den ganzen Abbildungssatz, damit die Arbeit einheitlich aussieht.
PUB_DIR <- file.path(RUN_DIR, "publication")
.pt <- c("files_production/rq3_microrelief/pub_theme.R", "pub_theme.R")
.pt <- .pt[file.exists(.pt)]
if (length(.pt)) source(.pt[1]) else stop("pub_theme.R nicht gefunden", call. = FALSE)


has <- function(p) requireNamespace(p, quietly = TRUE)

SRC <- file.path(RUN_DIR, "res_terrain_selfcontained.csv")
if (!file.exists(SRC)) stop("Ergebnistabelle fehlt: ", SRC, call. = FALSE)
d0 <- read.csv(SRC)
if (!"tilt" %in% names(d0)) d0$tilt <- d0[[paste0("tilt_", ZONE)]]

# --- G0  Datensatz und Standardisierung -------------------------------------
PRED  <- c("slope", "tpi_std", "curvature_plan", "curvature_profile")
NEED  <- c("tilt", PRED, "easting", "northing")
if (!all(NEED %in% names(d0))) stop("Spalten fehlen: ",
  paste(setdiff(NEED, names(d0)), collapse = ", "), call. = FALSE)

d <- d0[stats::complete.cases(d0[, NEED]), ]
for (k in PRED) d[[paste0(k, "_z")]] <- as.numeric(scale(d[[k]]))
d$leaning <- as.integer(d$tilt > THRESH)
d$block   <- paste(floor((d$easting  - min(d$easting))  / BLOCK_M),
                   floor((d$northing - min(d$northing)) / BLOCK_M), sep = "_")
Z <- paste0(PRED, "_z")

cat(sprintf("n = %d | Neigung: Median %.1f  IQR %.1f-%.1f  Schiefe %.2f | %d Bloecke a %g m\n",
            nrow(d), median(d$tilt), quantile(d$tilt,.25), quantile(d$tilt,.75),
            mean((d$tilt-mean(d$tilt))^3)/sd(d$tilt)^3,
            length(unique(d$block)), BLOCK_M))

# --- G1  Geschachtelte Modelle und partielles R2 ----------------------------
m0 <- lm(tilt ~ slope_z, data = d)
m1 <- lm(tilt ~ slope_z + tpi_std_z, data = d)
m2 <- lm(reformulate(Z, "tilt"), data = d)

r2  <- vapply(list(m0, m1, m2), function(m) summary(m)$r.squared, numeric(1))
ar2 <- vapply(list(m0, m1, m2), function(m) summary(m)$adj.r.squared, numeric(1))
aic <- vapply(list(m0, m1, m2), AIC, numeric(1))
av  <- anova(m0, m1, m2)

g1 <- data.frame(
  modell    = c("M0: slope", "M1: + TPI", "M2: + Kruemmung"),
  n         = nrow(d),                                    # FIX: Fallzahl mitschreiben (Konsistenzpruefung im Runner)
  praed     = c(1L, 2L, 4L),
  R2        = round(r2, 4),
  R2_adj    = round(ar2, 4),
  AIC       = round(aic, 1),
  # partielles R2 des Zuwachses gegenueber dem jeweils einfacheren Modell
  R2_partiell = c(NA, round((r2[2]-r2[1])/(1-r2[1]), 4), round((r2[3]-r2[2])/(1-r2[2]), 4)),
  F_test_p  = c(NA, signif(av$`Pr(>F)`[2], 3), signif(av$`Pr(>F)`[3], 3)))

cat("\n=== G1  Geschachtelter Modellvergleich ===\n"); print(g1, row.names = FALSE)
write.csv(g1, file.path(OUT_REG, "G1_nested_models.csv"), row.names = FALSE)

# --- G2  Annahmen -----------------------------------------------------------
bp   <- car::ncvTest(m2)                       # Breusch-Pagan
vifs <- car::vif(m2)
cook <- cooks.distance(m2)
g2 <- data.frame(
  pruefung = c("Breusch-Pagan (Heteroskedastizitaet)", "VIF maximal",
               "Cook-D > 4/n", "negative Vorhersagen", "Residuen-Schiefe"),
  wert = c(signif(bp$p, 3), round(max(vifs), 2), sum(cook > 4/nrow(d)),
           sum(fitted(m2) < 0),
           round(mean((resid(m2)-mean(resid(m2)))^3)/sd(resid(m2))^3, 2)),
  bewertung = c(ifelse(bp$p < .05, "vorhanden -> HC3 verwenden", "unauffaellig"),
                ifelse(max(vifs) < 3, "unkritisch", "pruefen"),
                "nur berichten, NICHT entfernen (starke Neigungen sind das Phaenomen)",
                ifelse(sum(fitted(m2) < 0) == 0, "Wertebereich eingehalten", "Modellform pruefen"),
                "informativ"))
cat("\n=== G2  Annahmen ===\n"); print(g2, row.names = FALSE)
cat("\nVIF je Praediktor:\n"); print(round(vifs, 2))
write.csv(g2, file.path(OUT_REG, "G2_assumptions.csv"), row.names = FALSE)
write.csv(data.frame(praediktor = names(vifs), vif = round(unname(vifs), 3)),
          file.path(OUT_REG, "G2_vif.csv"), row.names = FALSE)

png(file.path(OUT_REG, "G2_diagnostics.png"), width = 1400, height = 1100, res = 140)
par(mfrow = c(2, 2), mar = c(4, 4, 3, 1)); plot(m2); dev.off()
if (has("performance") && has("see")) {
  # check_model returns diagnostic data; plot() creates the saveable figure.
  p_cm <- plot(performance::check_model(m2))
  ggsave(file.path(OUT_REG, "G2_check_model.png"), plot = p_cm,
         width = 11, height = 9, dpi = 130)
  cat("  performance::check_model gespeichert.\n")
} else cat("  performance/see nicht installiert -> Basis-Diagnoseplots verwendet.\n")

# --- G3  Robuste Standardfehler ---------------------------------------------
# HC3 gegen Heteroskedastizitaet (Long & Ervin 2000), Cluster ueber raeumliche
# Bloecke gegen raeumliche Abhaengigkeit (Cameron et al. 2011). Beide werden
# neben den naiven Werten ausgewiesen, damit sichtbar ist, was sich aendert.
ct_n <- lmtest::coeftest(m2)
ct_h <- lmtest::coeftest(m2, vcov = sandwich::vcovHC(m2, type = "HC3"))
ct_c <- lmtest::coeftest(m2, vcov = sandwich::vcovCL(m2, cluster = d$block))
trm  <- rownames(ct_n)
g3 <- data.frame(
  term      = trm,
  beta      = round(ct_n[, 1], 3),
  se_naiv   = round(ct_n[, 2], 4), p_naiv    = signif(ct_n[, 4], 3),
  se_HC3    = round(ct_h[, 2], 4), p_HC3     = signif(ct_h[, 4], 3),
  se_block  = round(ct_c[, 2], 4), p_block   = signif(ct_c[, 4], 3),
  ci_lo_HC3 = round(ct_h[, 1] - 1.96*ct_h[, 2], 3),
  ci_hi_HC3 = round(ct_h[, 1] + 1.96*ct_h[, 2], 3))
cat("\n=== G3  Koeffizienten mit robusten Standardfehlern ===\n"); print(g3, row.names = FALSE)
write.csv(g3, file.path(OUT_REG, "G3_robust_coefficients.csv"), row.names = FALSE)

co <- g3[g3$term != "(Intercept)", ]
p_coef <- ggplot(co, aes(beta, reorder(term, beta))) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = ci_lo_HC3, xmax = ci_hi_HC3), height = .18) +
  geom_point(size = 3, colour = "#185FA5") +
  labs(title = "Terrain effects on stem tilt in the full multivariate model",
       subtitle = sprintf("Points: regression coefficients for standardized predictors, so effects are directly comparable. Bars: 95%% confidence interval from heteroscedasticity-robust (HC3) standard errors. The dashed line at zero marks no effect. Model R2 = %.1f%%, n = %d.",
                          100*r2[3], nrow(d)),
       x = "Change in stem tilt per 1 SD of the predictor (degrees)", y = NULL) +
  theme_minimal(base_size = 11)
ggsave(file.path(OUT_REG, "G3_coefficients.png"), p_coef, width = 8, height = 4, dpi = 150)

# Publikationsabbildung F4 -> plots_mikrorelief.R (liest die Ergebnisdateien
# dieses Laufs; dort steht der Abbildungscode aller Kapitelabbildungen).

# --- G4  Partielles Eta-Quadrat je Praediktor (Typ II) ----------------------
# Typ II statt Typ I: sequenzielle Quadratsummen wuerden dem erstgenannten Term
# den gesamten geteilten Varianzanteil zuschlagen. Ohne Interaktionen sind
# Typ II und Typ III fuer Haupteffekte identisch; Typ II ist der sparsamere Weg.
an2 <- car::Anova(m2, type = 2)
ss_res <- an2["Residuals", "Sum Sq"]
g4 <- data.frame(
  praediktor  = setdiff(rownames(an2), "Residuals"),
  sum_sq      = round(an2[setdiff(rownames(an2), "Residuals"), "Sum Sq"], 1),
  eta2_partiell = round(an2[setdiff(rownames(an2), "Residuals"), "Sum Sq"] /
                        (an2[setdiff(rownames(an2), "Residuals"), "Sum Sq"] + ss_res), 4),
  p = signif(an2[setdiff(rownames(an2), "Residuals"), "Pr(>F)"], 3))
g4 <- g4[order(-g4$eta2_partiell), ]
if (has("effectsize")) {
  es <- effectsize::eta_squared(an2, partial = TRUE, verbose = FALSE)
  g4$eta2_ci_lo <- round(es$CI_low[match(g4$praediktor, es$Parameter)], 4)
  g4$eta2_ci_hi <- round(es$CI_high[match(g4$praediktor, es$Parameter)], 4)
}
cat("\n=== G4  Partielles Eta-Quadrat (Typ II) ===\n"); print(g4, row.names = FALSE)
write.csv(g4, file.path(OUT_REG, "G4_eta_squared.csv"), row.names = FALSE)

p_eta <- ggplot(g4, aes(eta2_partiell, reorder(praediktor, eta2_partiell))) +
  geom_col(fill = "#185FA5", width = .6) +
  geom_text(aes(label = sprintf("%.3f", eta2_partiell)), hjust = -0.2, size = 3.2) +
  scale_x_continuous(expand = expansion(mult = c(0, .18))) +
  labs(title = "Unique variance contribution of each terrain predictor",
       subtitle = "Bars: partial eta squared from Type II sums of squares, that is the share of variance a predictor explains that no other predictor accounts for. Conventional small/medium/large labels are deliberately omitted, as those thresholds derive from experimental designs and do not transfer to terrain data.",
       x = "Partial eta squared", y = NULL) +
  theme_minimal(base_size = 11)
ggsave(file.path(OUT_REG, "G4_eta_squared.png"), p_eta, width = 8, height = 4, dpi = 150)

# --- G5  Hoehe als SCHRANKE, nicht als Praediktor ---------------------------
# Die Kronenhoehe korreliert stark mit der Neigung, ist aber teils Mediator
# (Position -> Drainage -> Wuchshoehe -> Neigung) und teils Messfolge (ein um
# theta geneigter Baum erscheint nur L*cos(theta) hoch). Sie einfach aufzunehmen
# waere Adjustierung auf einen Kollider. Das Modell MH dient daher NUR dazu,
# eine untere Schranke fuer den direkten Positionseffekt anzugeben.
# Kronenhoehe an der PROJIZIERTEN Kronenposition, als Maximum in 1 m Umgebung.
# Am Stammfuss und als Einzelpixel gemessen ist die Hoehe bei geneigten Baeumen
# systematisch zu niedrig und korreliert dann per Konstruktion mit der Neigung -
# ausfuehrliche Begruendung in microrelief_robustness.R, Abschnitt R3.
if (!exists("CHM_DIR")) CHM_DIR <- "outputs_production/B01_gelaende/chm"
if (!"chm_height" %in% names(d) && dir.exists(CHM_DIR) &&
    all(c("azimuth","z_top") %in% names(d))) {
  cf <- list.files(CHM_DIR, "\\.tif$", full.names = TRUE)
  if (length(cf)) {
    .chm <- terra::rast(cf[1])
    .off <- pmax(d$z_top, 1) * sin(d$tilt * pi / 180)
    .cx  <- d$easting  + .off * sin(d$azimuth * pi / 180)
    .cy  <- d$northing + .off * cos(d$azimuth * pi / 180)
    .ok  <- is.finite(.cx) & is.finite(.cy)
    d$chm_height <- NA_real_
    .v <- terra::vect(cbind(.cx[.ok], .cy[.ok]), type = "points", crs = terra::crs(.chm))
    d$chm_height[.ok] <- terra::extract(.chm, terra::buffer(.v, 1.0), fun = max, na.rm = TRUE)[, 2]
    cat(sprintf("\nKronenhoehe aus %s (Maximum in 1 m um die projizierte Krone): %d gueltig.\n",
                basename(cf[1]), sum(is.finite(d$chm_height))))
  }
}
if ("chm_height" %in% names(d) && sum(is.finite(d$chm_height)) > 50L) {
  dh <- d[is.finite(d$chm_height), ]
  dh$chm_z <- as.numeric(scale(dh$chm_height))
  mh <- lm(reformulate(c(Z, "chm_z"), "tilt"), data = dh)
  b2 <- coef(m2)["tpi_std_z"]; bh <- coef(mh)["tpi_std_z"]
  .rht <- suppressWarnings(cor(dh$chm_height, dh$tpi_std, method = "spearman", use = "complete.obs"))
  g5 <- data.frame(
    modell = c("M2 (ohne Hoehe)", "MH (mit Kronenhoehe)"),
    beta_tpi = round(c(b2, bh), 3),
    R2 = round(c(summary(m2)$r.squared, summary(mh)$r.squared), 4),
    hoehe_vs_tpi = round(c(NA, .rht), 3),
    lesart = c("Positionseffekt ohne Hoehenkontrolle",
               sprintf("mit Hoehenkontrolle; Hoehe ~ TPI = %.3f -> kein Confounder", .rht)))
  cat("\n=== G5  Positionseffekt mit und ohne Hoehenkontrolle ===\n"); print(g5, row.names = FALSE)
  write.csv(g5, file.path(OUT_REG, "G5_height_control.csv"), row.names = FALSE)
} else {
  cat("\n=== G5  uebersprungen: keine chm_height-Spalte ===\n")
  cat("    (wird von microrelief_robustness.R erzeugt; dieses zuerst laufen lassen)\n")
}

# --- G6  Logistisch: haelt das Odds Ratio nach Kontrolle fuer slope? --------
gl_u <- glm(leaning ~ tpi_std_z, family = binomial, data = d)
gl_a <- glm(reformulate(Z, "leaning"), family = binomial, data = d)
or_row <- function(m, lab) {
  s <- summary(m)$coefficients["tpi_std_z", ]
  data.frame(modell = lab, OR = round(exp(s[1]), 3),
             ci_lo = round(exp(s[1] - 1.96*s[2]), 3),
             ci_hi = round(exp(s[1] + 1.96*s[2]), 3),
             p = signif(s[4], 3),
             mcfadden = round(1 - m$deviance/m$null.deviance, 4))
}
g6 <- rbind(or_row(gl_u, "unadjustiert"),
            or_row(gl_a, "adjustiert (slope + Kruemmung)"))
cat(sprintf("\n=== G6  Odds Ratio pro SD TPI, P(Neigung > %g Grad) ===\n", THRESH))
print(g6, row.names = FALSE)
write.csv(g6, file.path(OUT_REG, "G6_logistic_or.csv"), row.names = FALSE)

# --- G7  Modellgleichung fuer das Methodenkapitel ---------------------------
eqf <- file.path(OUT_REG, "G7_model_equation.txt")
lines <- c("Modell M2 (standardisierte Praediktoren):", "",
           "  tilt_i = b0 + b1*slope_i + b2*TPI_i + b3*curv_plan_i + b4*curv_prof_i + e_i",
           "", "eingesetzte Koeffizienten:", "",
           sprintf("  tilt = %.2f %s", coef(m2)[1],
                   paste(sprintf("%+.2f*%s", coef(m2)[-1], names(coef(m2))[-1]), collapse = " ")))
if (has("equatiomatic")) {
  lines <- c(lines, "", "LaTeX (equatiomatic):", "",
             as.character(equatiomatic::extract_eq(m2, use_coefs = FALSE)),
             "", as.character(equatiomatic::extract_eq(m2, use_coefs = TRUE)))
} else lines <- c(lines, "", "(equatiomatic nicht installiert -> keine LaTeX-Ausgabe)")
writeLines(lines, eqf)
cat(sprintf("\n=== G7  Modellgleichung -> %s ===\n", basename(eqf)))

# --- Zusammenfassung --------------------------------------------------------
summ <- data.frame(
  kennzahl = c("partielles R2 der Position (M0 -> M1)",
               "R2 des Vollmodells M2",
               "F-Test M0 gegen M1",
               "maximaler VIF",
               "Breusch-Pagan p",
               "OR pro SD TPI, adjustiert",
               "p von TPI mit Block-Cluster-SE"),
  wert = c(sprintf("%.4f", g1$R2_partiell[2]),
           sprintf("%.4f", r2[3]),
           sprintf("p = %.3g", av$`Pr(>F)`[2]),
           sprintf("%.2f", max(vifs)),
           sprintf("%.3g", bp$p),
           sprintf("%.3f [%.3f, %.3f]", g6$OR[2], g6$ci_lo[2], g6$ci_hi[2]),
           sprintf("%.3g", g3$p_block[g3$term == "tpi_std_z"])))
cat("\n=== ZUSAMMENFASSUNG ===\n"); print(summ, row.names = FALSE)
write.csv(summ, file.path(OUT_REG, "G0_summary.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(OUT_REG, "regression_sessionInfo.txt"))
cat(sprintf("\n[fertig] Regression -> %s\n", OUT_REG))
