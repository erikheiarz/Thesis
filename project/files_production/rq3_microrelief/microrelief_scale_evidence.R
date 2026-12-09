# =============================================================================
# RQ3 - BELEG FUER DIE GEWAEHLTE FENSTERGROESSE (Skalenevidenz)
# -----------------------------------------------------------------------------
# Frage: Warum wird die topografische Position in einem Fenster von rund 1,6 m
# gemessen und nicht in einem groesseren? Die Antwort darf nicht aus der
# Korrelation mit der Neigung stammen - das waere eine Auswahl nach dem
# Ergebnis. Sie muss aus dem GELAENDE selbst kommen.
#
# WARUM NICHT MIT GLEITENDEM MITTEL ENTTRENDET WIRD. Der erste Versuch zog ein
# gleitendes Mittel ueber 15 m ab und suchte das Maximum des Semivariogramms.
# Das Maximum lag bei 8,7 m - also nahe der halben Fensterbreite. Ein
# Hochpassfilter praegt der Restflaeche seine EIGENE Skala auf; das Ergebnis
# haette jede Fenstergroesse "bestaetigt", die man vorher gewaehlt hat. Diese
# Fassung entfernt stattdessen eine GLOBALE Trendflaeche (Ebene bzw. Polynom
# zweiter Ordnung). Eine Trendflaeche hat keine Fensterbreite und kann dem
# Variogramm deshalb keine Laenge aufdruecken.
#
# VORGEHEN
#   1  Trendflaeche (kleinste Quadrate) vom DTM abziehen: Grossform weg,
#      Mikrorelief unveraendert.
#   2  Semivariogramm der Restflaeche in Ost-West- und Nord-Sued-Richtung ueber
#      ALLE Zellenpaare je Abstand - keine Stichprobe, kein Binning-Fehler.
#   3  Geschachteltes Modell anpassen:
#         gamma(h) = nugget + c1 * Sph(h, a1) + c2 * Sph(h, a2),   a1 < a2
#      Die KURZE Reichweite a1 ist die charakteristische Laenge des
#      Mikroreliefs, also der Bultdurchmesser. Die lange Reichweite a2 gehoert
#      zur uebergeordneten Gelaendeform.
#   4  Kriterium fuer das Messfenster: gross genug, um einen Bult gegen seine
#      Umgebung zu stellen (>= a1), klein genug, um nicht mehrere Formen zu
#      mitteln (<= a2).
#
# Aufruf aus dem Projektwurzelverzeichnis:
#     Rscript files_production/rq3_microrelief/microrelief_scale_evidence.R
# =============================================================================
suppressPackageStartupMessages({ library(terra); library(ggplot2) })

if (!exists("DTM_PATH"))  DTM_PATH  <- "outputs_production/B01_gelaende/dtm/dtm_kette.tif"
if (!exists("STEM_CSV"))  STEM_CSV  <- "outputs_production/B03_detektion/stem_only/tree_tilt_results_stemonly_projectarea.csv"
if (!exists("OUT"))       OUT       <- "outputs_production/B06_mikrorelief_6.5/microrelief/rq3_chapter"
if (!exists("SCALES_M"))  SCALES_M  <- c(1.5, 2.5, 4.5, 7.5)
if (!exists("PRIMARY_SCALE_M")) PRIMARY_SCALE_M <- 1.5
if (!exists("TREND_ORDER")) TREND_ORDER <- 2      # Grad der globalen Trendflaeche
if (!exists("MAX_LAG_M"))   MAX_LAG_M   <- 25     # groesster Abstand im Variogramm [m]
if (!exists("MASTER_SEED")) MASTER_SEED <- 42
set.seed(MASTER_SEED)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

.pt <- c("files_production/rq3_microrelief/pub_theme.R", "pub_theme.R")
.pt <- .pt[file.exists(.pt)]
if (length(.pt)) source(.pt[1]) else stop("pub_theme.R nicht gefunden", call. = FALSE)
if (!exists("PUB_DIR")) PUB_DIR <- file.path(OUT, "publication")

if (!file.exists(DTM_PATH)) stop("DTM nicht gefunden: ", DTM_PATH, call. = FALSE)
dtm   <- terra::rast(DTM_PATH)
res_m <- terra::res(dtm)[1]
to_cells <- function(s) as.integer(max(3L, 2L * floor((s / res_m - 1) / 2 + 0.5) + 1L))

# --- 1  Ausschnitt auf die Flaeche, in der die Staemme stehen ---------------
if (file.exists(STEM_CSV)) {
  st <- read.csv(STEM_CSV)
  ok <- is.finite(st$easting) & is.finite(st$northing)
  bb <- terra::ext(min(st$easting[ok]) - 10, max(st$easting[ok]) + 10,
                   min(st$northing[ok]) - 10, max(st$northing[ok]) + 10)
  dtm <- terra::crop(dtm, terra::intersect(bb, terra::ext(dtm)))
  cat(sprintf("Ausschnitt auf die Stammflaeche: %d x %d Zellen\n", nrow(dtm), ncol(dtm)))
}

# --- 2  Globale Trendflaeche abziehen ---------------------------------------
xy <- terra::xyFromCell(dtm, seq_len(terra::ncell(dtm)))
z  <- terra::values(dtm)[, 1]
ok <- is.finite(z)
x0 <- (xy[, 1] - mean(xy[ok, 1])); y0 <- (xy[, 2] - mean(xy[ok, 2]))
trend <- if (TREND_ORDER >= 2)
  stats::lm(z ~ x0 + y0 + I(x0^2) + I(y0^2) + I(x0 * y0), subset = ok) else
  stats::lm(z ~ x0 + y0, subset = ok)
r <- rep(NA_real_, length(z))
r[ok] <- z[ok] - stats::predict(trend, newdata = data.frame(x0 = x0[ok], y0 = y0[ok]))
cat(sprintf("Trendflaeche Grad %d: R2 = %.3f, Restflaeche SD = %.3f m\n",
            TREND_ORDER, summary(trend)$r.squared, stats::sd(r[ok])))
m <- matrix(r, nrow = nrow(dtm), ncol = ncol(dtm), byrow = TRUE)
sill_emp <- stats::var(r[ok])

# --- 3  Semivariogramm ueber alle Zellenpaare je Abstand --------------------
k_max <- as.integer(floor(MAX_LAG_M / res_m))
nr <- nrow(m); nc <- ncol(m)
G <- do.call(rbind, lapply(seq_len(k_max), function(k) {
  dx <- m[, seq_len(nc - k), drop = FALSE] - m[, seq_len(nc - k) + k, drop = FALSE]
  dy <- m[seq_len(nr - k), , drop = FALSE] - m[seq_len(nr - k) + k, , drop = FALSE]
  fx <- is.finite(dx); fy <- is.finite(dy)
  gx <- 0.5 * mean(dx[fx]^2); gy <- 0.5 * mean(dy[fy]^2)
  data.frame(lag_m = k * res_m, gamma_ew = gx, gamma_ns = gy,
             gamma = 0.5 * (gx + gy), pairs = sum(fx) + sum(fy))
}))

# --- 4  Geschachteltes spaerisches Modell anpassen ---------------------------
# DREI Strukturen, nicht zwei. Mit zwei Strukturen legt die Anpassung einen
# Nugget von 0.0069 an, obwohl das Semivariogramm bei 0,15 m erst bei 0.0022
# steht - das Mikrorelief verschwindet dann im Nugget und die kurze Reichweite
# rutscht auf 4,6 m. Drei Strukturen loesen die kurze Form auf.
#
# Gewichte nach Cressie (1985): N(h)/gamma(h)^2. Ohne Gewichte dominieren die
# vielen langen Abstaende die Summe der Quadrate, und genau der kurze Bereich,
# um den es hier geht, wird am schlechtesten getroffen.
sph <- function(h, a) ifelse(h >= a, 1, 1.5 * (h / a) - 0.5 * (h / a)^3)
modell <- function(p, h) {
  n0 <- p[1]^2; c1 <- p[2]^2; c2 <- p[3]^2; c3 <- p[4]^2
  a1 <- p[5]^2; a2 <- a1 + p[6]^2; a3 <- a2 + p[7]^2
  n0 + c1 * sph(h, a1) + c2 * sph(h, a2) + c3 * sph(h, a3)
}
w <- G$pairs / pmax(G$gamma, 1e-8)^2
ziel <- function(p) sum(w * (modell(p, G$lag_m) - G$gamma)^2)
start <- c(sqrt(1e-4), sqrt(sill_emp * .15), sqrt(sill_emp * .25),
           sqrt(sill_emp * .60), sqrt(1.5), sqrt(5), sqrt(15))
fit <- stats::optim(start, ziel, method = "Nelder-Mead",
                    control = list(maxit = 50000, reltol = 1e-12))
for (i in 1:3)
  fit <- stats::optim(fit$par, ziel, method = "Nelder-Mead",
                      control = list(maxit = 50000, reltol = 1e-14))
p <- fit$par
nugget <- p[1]^2; c1 <- p[2]^2; c2 <- p[3]^2; c3 <- p[4]^2
a1 <- p[5]^2; a2 <- a1 + p[6]^2; a3 <- a2 + p[7]^2
G$fit <- modell(p, G$lag_m)
r2 <- 1 - sum((G$gamma - G$fit)^2) / sum((G$gamma - mean(G$gamma))^2)
cat(sprintf("Modell: nugget %.5f | c1 %.5f bei a1 = %.2f m | c2 %.5f bei a2 = %.2f m | c3 %.5f bei a3 = %.2f m | R2 %.4f
",
            nugget, c1, a1, c2, a2, c3, a3, r2))

# Anteil der Varianz, der auf die kurze Struktur entfaellt
anteil_kurz <- c1 / (c1 + c2 + c3)

S1 <- data.frame(
  quantity = c("trend order", "trend r squared", "residual sd m",
               "analysed cells", "nugget m2",
               "short range a1 m", "short sill c1 m2",
               "middle range a2 m", "middle sill c2 m2",
               "long range a3 m", "long sill c3 m2",
               "share of structured variance at the short range",
               "model r squared", "max lag m"),
  value = round(c(TREND_ORDER, summary(trend)$r.squared, stats::sd(r[ok]),
                  sum(ok), nugget, a1, c1, a2, c2, a3, c3, anteil_kurz, r2,
                  MAX_LAG_M), 4))

sc <- data.frame(requested_m = SCALES_M)
sc$cells    <- vapply(sc$requested_m, to_cells, integer(1))
sc$window_m <- round(sc$cells * res_m, 2)
sc$ge_short_range <- sc$window_m >= round(a1, 2)
sc$le_middle_range <- sc$window_m <= round(a2, 2)
sc$suitable       <- sc$ge_short_range & sc$le_middle_range
sc$primary        <- sc$requested_m == PRIMARY_SCALE_M

write.csv(G,  file.path(OUT, "S0_variogram.csv"), row.names = FALSE)
write.csv(S1, file.path(OUT, "S1_relief_scale.csv"), row.names = FALSE)
write.csv(sc, file.path(OUT, "S2_window_choice.csv"), row.names = FALSE)
cat("\n--- S1 ---\n"); print(S1, row.names = FALSE)
cat("\n--- S2 ---\n"); print(sc, row.names = FALSE)

# Publikationsabbildung F9 (und scale_evidence.png) -> plots_mikrorelief.R (liest die Ergebnisdateien
# dieses Laufs; dort steht der Abbildungscode aller Kapitelabbildungen).
writeLines(capture.output(sessionInfo()), file.path(OUT, "scale_evidence_sessionInfo.txt"))
cat("\n[fertig] Skalenevidenz in", OUT, "\n")
