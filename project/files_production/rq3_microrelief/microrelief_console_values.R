# =============================================================================
# RQ3 - KENNZAHLEN, DIE BISHER NUR IN DER KONSOLE ODER IM BILD STANDEN
# -----------------------------------------------------------------------------
# microrelief_tilt_analysis.R druckt einige Kennzahlen nur auf die Konsole oder
# schreibt sie in einen Abbildungsuntertitel: die vergleichenden Rosen (7b), die
# Rosen je Positionsklasse (7c), die Mardia-Korrelation, den Hotspot-Chi-Quadrat-
# Test, das Vollmodell und die Bootstrap-Wichtigkeit. Wer diese Zahlen in einem
# Text zitiert, hat keine Datei, auf die er zeigen kann.
#
# Dieses Skript rechnet GENAU DIESE Kennzahlen aus der fertigen Ergebnistabelle
# des Laufs nach - mit demselben Code, denselben Parametern und demselben Seed
# wie die Hauptanalyse - und schreibt sie als Tabelle in den Laufordner.
# Es veraendert keine bestehende Datei.
#
# Aufruf aus dem Projektwurzelverzeichnis:
#     Rscript files_production/rq3_microrelief/microrelief_console_values.R
# oder mit gesetztem RUN_DIR fuer einen anderen Lauf.
# =============================================================================
suppressPackageStartupMessages({ library(circular); library(spdep); library(car); library(terra) })

if (!exists("RUN_DIR")) RUN_DIR <- "outputs_production/B06_mikrorelief_6.5/microrelief/rq3_chapter"
if (!exists("ZONE"))    ZONE    <- "zone_1m"
if (!exists("THRESH"))  THRESH  <- 15
if (!exists("MASTER_SEED")) MASTER_SEED <- 42
SLOPE_MIN <- 10
N_PERM    <- 2000L
N_BOOT    <- 1000L
RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
set.seed(MASTER_SEED)

f <- file.path(RUN_DIR, "res_terrain_selfcontained.csv")
if (!file.exists(f)) stop("Ergebnistabelle nicht gefunden: ", f, call. = FALSE)
res_csv <- read.csv(f, stringsAsFactors = FALSE)
res_csv$position_class <- factor(as.character(res_csv$position_class),
                                 levels = c("trough", "edge", "center"))
TILT_COL <- paste0("tilt_", ZONE)
if (!"tilt" %in% names(res_csv)) res_csv$tilt <- res_csv[[TILT_COL]]

# Primaerskala wie in der Hauptanalyse bestimmen (Spalte, die tpi_std entspricht)
PTAG <- NA_character_
cand <- grep("^tpi_[0-9]+p[0-9]+m$", names(res_csv), value = TRUE)
hit  <- cand[vapply(cand, function(k) isTRUE(all.equal(res_csv[[k]], res_csv$tpi_std)), logical(1))]
if (length(hit)) PTAG <- sub("^tpi_", "", hit[1])
pick_col <- function(base, fallback) {
  k <- if (!is.na(PTAG)) paste0(base, "_", PTAG) else NA_character_
  if (!is.na(k) && k %in% names(res_csv)) k else fallback
}
asp_col <- pick_col("aspect", "aspect_stem")
slp_col <- pick_col("slope",  "slope")
cat(sprintf("Lauf: %s | Primaerskala: %s | Aspect: %s\n", RUN_DIR, PTAG, asp_col))

W <- list()
add <- function(section, quantity, value, p = NA_real_, n = NA_integer_, note = "")
  W[[length(W) + 1L]] <<- data.frame(section = section, quantity = quantity,
    value = value, p = p, n = n, note = note, stringsAsFactors = FALSE)

# --- A  Klassen: Kruskal nur fuer geneigte Staemme (Abschnitt 6) -------------
d  <- res_csv[is.finite(res_csv$tilt) & !is.na(res_csv$position_class), ]
sub <- droplevels(d[d$tilt > THRESH, ])
kw_sub <- kruskal.test(tilt ~ position_class, data = sub)
add("6 classes", "Kruskal-Wallis, leaning stems only", round(unname(kw_sub$statistic), 3),
    signif(kw_sub$p.value, 3), nrow(sub))
kw_all <- kruskal.test(tilt ~ droplevels(d$position_class) , data = d)
add("6 classes", "Kruskal-Wallis, all stems", round(unname(kw_all$statistic), 3),
    signif(kw_all$p.value, 3), nrow(d))
add("6 classes", "epsilon squared, all stems",
    round(unname(kw_all$statistic) / (nrow(d) - 1), 4), NA, nrow(d))

# --- A1  Geometrie des Messfensters (Abschnitt 1 der Terrainrechnung) -------
# Dieselbe Rundungsregel wie extract_terrain_multiscale.R, damit im Text keine
# Zahl steht, die nicht aus dem Gelaendemodell folgt.
if (!exists("DTM_PATH")) DTM_PATH <- "outputs_production/B01_gelaende/dtm/dtm_kette.tif"
if (!exists("PRIMARY_SCALE_M")) PRIMARY_SCALE_M <- 1.5
if (file.exists(DTM_PATH)) {
  res_m <- terra::res(terra::rast(DTM_PATH))[1]
  to_cells <- function(s) as.integer(max(3L, 2L * floor((s / res_m - 1) / 2 + 0.5) + 1L))
  wc <- to_cells(PRIMARY_SCALE_M)
  rad <- max(1L, (wc - 1L) %/% 2L)
  add("0 window", "dtm resolution m", round(res_m, 3), NA, NA)
  add("0 window", "primary window cells", wc, NA, NA)
  add("0 window", "primary window m", round(wc * res_m, 2), NA, NA)
  add("0 window", "tpi circle radius cells", rad, NA, NA)
  add("0 window", "tpi circle radius m", round(rad * res_m, 2), NA, NA)
  add("0 window", "class boundary in local sd", 1, NA, NA)
}

# --- A2  Stichprobe und Logit-Kurve (Abschnitte 1, 3, 5) --------------------
add("1 sample", "stems in the table", nrow(res_csv), NA, nrow(res_csv))
add("1 sample", "columns in the terrain table", ncol(res_csv), NA, nrow(res_csv))
add("1 sample", "stems with a standardized TPI", sum(is.finite(res_csv$tpi_std)), NA, nrow(res_csv))
add("1 sample", "stems with tilt and TPI", sum(is.finite(res_csv$tpi_std) & is.finite(res_csv$tilt)),
    NA, nrow(res_csv))
for (cl in c("trough", "edge", "center"))
  add("3 classes", paste("share of stems in", cl),
      round(100 * mean(as.character(d$position_class) == cl), 1), NA, nrow(d))
d$steep <- as.integer(d$tilt > THRESH)
gl <- glm(steep ~ tpi_std, family = binomial, data = d)
qn <- stats::quantile(d$tpi_std, c(0, .05, .5, .95, 1), names = FALSE)
pr <- stats::predict(gl, newdata = data.frame(tpi_std = qn), type = "response")
lb <- c("lowest TPI", "5th percentile of TPI", "median TPI", "95th percentile of TPI", "highest TPI")
for (i in seq_along(qn))
  add("5 logistic", paste("fitted probability of leaning at the", lb[i]), round(pr[i], 3), NA, nrow(d),
      sprintf("TPI = %.2f", qn[i]))
add("5 logistic", "odds ratio per unit of standardized TPI", round(exp(unname(coef(gl)[2])), 4),
    signif(summary(gl)$coefficients[2, 4], 3), nrow(d))
add("5 logistic", "McFadden pseudo R2", round(1 - gl$deviance / gl$null.deviance, 4), NA, nrow(d))
# Kennzahlen, die das Kapitel zur Einordnung braucht: Ausgangslage, Einheiten,
# Devianzen und der praktische Nutzen des Modells.
add("5 logistic", "share of leaning stems percent", round(100 * mean(d$steep), 1), NA, nrow(d))
add("5 logistic", "intercept", round(unname(coef(gl)[1]), 4), NA, nrow(d))
add("5 logistic", "slope on the logit scale", round(unname(coef(gl)[2]), 4), NA, nrow(d))
add("5 logistic", "sd of the position index", round(stats::sd(d$tpi_std), 3), NA, nrow(d))
add("5 logistic", "odds ratio per sd of the sample",
    round(exp(unname(coef(gl)[2]) * stats::sd(d$tpi_std)), 3), NA, nrow(d))
add("5 logistic", "null deviance", round(gl$null.deviance, 1), NA, nrow(d))
add("5 logistic", "residual deviance", round(gl$deviance, 1), NA, nrow(d))
.half <- -unname(coef(gl)[1]) / unname(coef(gl)[2])
add("5 logistic", "position index at a fitted probability of one half", round(.half, 2), NA, nrow(d))
add("5 logistic", "share of stems above that value percent",
    round(100 * mean(d$tpi_std > .half), 1), NA, nrow(d))
add("5 logistic", "correctly classified percent",
    round(100 * mean((stats::predict(gl, type = "response") > 0.5) == d$steep), 1), NA, nrow(d))

# --- B  Richtung insgesamt (Abschnitt 7) ------------------------------------
dc <- res_csv[is.finite(res_csv$azimuth) & is.finite(res_csv[[asp_col]]) &
              is.finite(res_csv$tpi_std) & is.finite(res_csv$tilt) & res_csv$tilt > THRESH, ]
az  <- circular::circular(dc$azimuth,    units = "degrees", modulo = "2pi")
asp <- circular::circular(dc[[asp_col]], units = "degrees", modulo = "2pi")
ray <- circular::rayleigh.test(az)
cc  <- circular::cor.circular(az, asp, test = TRUE)
add("7 direction", "Rayleigh r", round(unname(ray$statistic), 3), signif(ray$p.value, 3), nrow(dc))
add("7 direction", "cor.circular lean ~ aspect", round(unname(cc$cor), 4),
    signif(cc$p.value, 3), nrow(dc))
circ_lin_R <- function(x, th) { th <- th * pi / 180
  rxc <- cor(x, cos(th)); rxs <- cor(x, sin(th)); rcs <- cor(cos(th), sin(th))
  sqrt((rxc^2 + rxs^2 - 2 * rxc * rxs * rcs) / (1 - rcs^2)) }
obsR <- circ_lin_R(dc$tpi_std, dc$azimuth)
set.seed(MASTER_SEED)
permR <- replicate(N_PERM, circ_lin_R(sample(dc$tpi_std), dc$azimuth))
add("7 direction", "Mardia circular-linear R, TPI to direction", round(obsR, 3),
    round((1 + sum(permR >= obsR)) / (1 + N_PERM), 3), nrow(dc))

# --- C  Vergleichende Rosen 7b ---------------------------------------------
db <- res_csv[is.finite(res_csv$azimuth) & is.finite(res_csv[[asp_col]]) &
              is.finite(res_csv[[slp_col]]) & is.finite(res_csv$tilt), ]
grp <- list(
  list(lab = sprintf("tilt>%g, all slopes", THRESH),            sub = db[db$tilt >  THRESH, ]),
  list(lab = sprintf("tilt>%g and slope>%g", THRESH, SLOPE_MIN), sub = db[db$tilt >  THRESH & db[[slp_col]] > SLOPE_MIN, ]),
  list(lab = sprintf("tilt<=%g and slope>%g", THRESH, SLOPE_MIN), sub = db[db$tilt <= THRESH & db[[slp_col]] > SLOPE_MIN, ]),
  list(lab = sprintf("tilt<=%g, all slopes", THRESH),           sub = db[db$tilt <= THRESH, ]))
for (gr in grp) {
  s <- gr$sub; n <- nrow(s)
  a1 <- circular::circular(s$azimuth,    units = "degrees", modulo = "2pi")
  a2 <- circular::circular(s[[asp_col]], units = "degrees", modulo = "2pi")
  ry  <- circular::rayleigh.test(a1)
  cc2 <- suppressWarnings(circular::cor.circular(a1, a2, test = TRUE))
  add("7b roses", paste("cor.circular", gr$lab), round(unname(cc2$cor), 3), signif(cc2$p.value, 3), n)
  add("7b roses", paste("Rayleigh r", gr$lab), round(unname(ry$statistic), 3), signif(ry$p.value, 3), n)
}

# --- D  Rosen je Positionsklasse 7c ----------------------------------------
dpc <- res_csv[is.finite(res_csv$azimuth) & is.finite(res_csv[[asp_col]]) &
               is.finite(res_csv$tilt) & res_csv$tilt > THRESH & !is.na(res_csv$position_class), ]
for (cl in c("trough", "edge", "center")) {
  s <- dpc[as.character(dpc$position_class) == cl, ]; n <- nrow(s)
  a1 <- circular::circular(s$azimuth,    units = "degrees", modulo = "2pi")
  a2 <- circular::circular(s[[asp_col]], units = "degrees", modulo = "2pi")
  ry  <- if (n >= 3) circular::rayleigh.test(a1) else list(statistic = NA, p.value = NA)
  cc2 <- if (n >= 3) suppressWarnings(circular::cor.circular(a1, a2, test = TRUE)) else list(cor = NA, p.value = NA)
  add("7c roses by class", paste("cor.circular", cl), round(unname(cc2$cor), 3), signif(cc2$p.value, 3), n)
  add("7c roses by class", paste("Rayleigh r", cl), round(unname(ry$statistic), 3), signif(ry$p.value, 3), n)
}

# --- E  Hotspots gegen Positionsklasse (Abschnitt 8) ------------------------
dm <- res_csv[is.finite(res_csv$tilt) & is.finite(res_csv$easting) & is.finite(res_csv$northing), ]
lw <- spdep::nb2listw(spdep::knn2nb(spdep::knearneigh(as.matrix(dm[, c("easting","northing")]), k = 8), sym = TRUE), style = "W")
set.seed(MASTER_SEED)
mc   <- spdep::moran.mc(dm$tilt, lw, nsim = 999)
lisa <- spdep::localmoran(dm$tilt, lw)
dm$lisa_p <- lisa[, ncol(lisa)]
xz <- as.numeric(scale(dm$tilt)); lagz <- spdep::lag.listw(lw, xz); sig <- dm$lisa_p < .05
dm$cluster <- "n.s."
dm$cluster[sig & xz > 0 & lagz > 0] <- "High-High (Hotspot)"
dm$cluster[sig & xz < 0 & lagz < 0] <- "Low-Low (Coldspot)"
dm$cluster[sig & xz > 0 & lagz < 0] <- "High-Low (Outlier)"
dm$cluster[sig & xz < 0 & lagz > 0] <- "Low-High (Outlier)"
hh <- dm[dm$cluster == "High-High (Hotspot)" & !is.na(dm$position_class), ]
add("8 space", "Moran I", round(unname(mc$statistic), 4), signif(mc$p.value, 3), nrow(dm))
add("8 space", "High-High hotspots, p<0.05 uncorrected", nrow(hh), NA, nrow(dm))
if (nrow(hh) >= 5) {
  chi <- suppressWarnings(chisq.test(table(dm$cluster == "High-High (Hotspot)", dm$position_class)))
  add("8 space", "chi square hotspot by position class", round(unname(chi$statistic), 3),
      signif(chi$p.value, 3), nrow(dm))
  for (cl in c("trough", "edge", "center")) {
    add("8 space", paste("share of hotspots in", cl),
        round(100 * mean(as.character(hh$position_class) == cl), 1), NA, nrow(hh))
    add("8 space", paste("share of all stems in", cl),
        round(100 * mean(as.character(dm$position_class) == cl, na.rm = TRUE), 1), NA, nrow(dm))
  }
}

# --- F  Magnitude: Vollmodell, reduziertes Modell, Wichtigkeit (Abschnitt 9) -
vars <- intersect(c("tpi_std","slope","roughness","tri","curvature_plan","vrm"), names(res_csv))
dr <- res_csv[complete.cases(res_csv[, c("tilt", vars)]), ]
dr[vars] <- scale(dr[vars])
mod_full <- lm(reformulate(vars, "tilt"), data = dr)
red_vars <- intersect(c("tpi_std","curvature_plan","vrm"), vars)
mod_red  <- lm(reformulate(red_vars, "tilt"), data = dr)
add("9 magnitude", "full model R2 percent", round(100 * summary(mod_full)$r.squared, 2), NA, nrow(dr),
    paste(vars, collapse = " + "))
add("9 magnitude", "reduced model R2 percent", round(100 * summary(mod_red)$r.squared, 2), NA, nrow(dr),
    paste(red_vars, collapse = " + "))
vif_full <- car::vif(mod_full)
for (v in names(vif_full)) add("9 magnitude", paste("VIF", v), round(unname(vif_full[[v]]), 2), NA, nrow(dr))
cr <- summary(mod_red)$coefficients
for (v in rownames(cr)[-1])
  add("9 magnitude", paste("beta", v), round(cr[v, "Estimate"], 3), signif(cr[v, "Pr(>|t|)"], 3), nrow(dr),
      sprintf("t = %.2f", cr[v, "t value"]))
set.seed(MASTER_SEED)
D <- dr[, c("tilt", vars)]
betas <- replicate(N_BOOT, coef(lm(tilt ~ ., data = D[sample(nrow(D), replace = TRUE), ]))[-1])
imp <- data.frame(var = vars, beta = rowMeans(betas), se = apply(betas, 1, sd))
imp$t <- imp$beta / imp$se
for (i in order(-abs(imp$t)))
  add("9 magnitude", paste("bootstrap t", imp$var[i]), round(imp$t[i], 2), NA, nrow(dr),
      sprintf("beta = %.3f", imp$beta[i]))

WD <- do.call(rbind, W)
out <- file.path(RUN_DIR, "W1_console_values.csv")
write.csv(WD, out, row.names = FALSE)
print(WD, row.names = FALSE)
cat(sprintf("\n[gespeichert] %s  (%d Kennzahlen)\n", out, nrow(WD)))
