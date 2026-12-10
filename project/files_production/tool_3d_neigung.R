# =============================================================================
# FARBSKALA, LEGENDE UND MASSSTAB DER 3D-ABBILDUNGEN
# -----------------------------------------------------------------------------
# Einheitlich fuer alle 3D-Abbildungen der Arbeit: jeder Stamm in der Farbe
# seiner Neigung ueber den untersten Meter (tilt_zone_1m) auf der Skala 0-60
# Grad (Obergrenze der Detektion), Farbverlauf wie in den Abbildungen von 6.3.
# Die Legende gibt es als grid-Objekt fuer zusammengesetzte Abbildungen und im
# rgl-Hintergrund fuer Einzelszenen; der Massstab ist ein Balken in der Szene.
#
# Wird von den 3D-Skripten mit source() geladen.
# =============================================================================
NEIGUNG_MAX   <- 60
NEIGUNG_PAL   <- colorRampPalette(c("#FFEDA0", "#FEB24C", "#FC4E2A", "#BD0026"))(100)
NEIGUNG_TITEL <- "Tilt over the lowest metre (°)"
NEIGUNG_TICKS <- seq(0, NEIGUNG_MAX, 15)

neigung_farbe <- function(tilt) {
  i <- pmin(pmax(round(tilt / NEIGUNG_MAX * 99) + 1, 1), 100)
  f <- NEIGUNG_PAL[i]
  f[!is.finite(tilt)] <- "grey50"
  f
}

massstab_laenge <- function(ausdehnung) {
  k <- c(1, 2, 5, 10, 20, 50, 100)
  k[which.min(abs(k - ausdehnung / 5))]
}

massstab3d <- function(x, y, z, laenge, richtung = "x") {
  dx <- if (richtung == "x") c(0, laenge) else c(0, 0)
  dy <- if (richtung == "x") c(0, 0) else c(0, laenge)
  h <- laenge / 12
  segments3d(x + dx, y + dy, c(z, z), col = "black", lwd = 5)
  segments3d(rep(x + dx, each = 2), rep(y + dy, each = 2), z + c(0, h, 0, h), col = "black", lwd = 3)
  text3d(x + mean(dx), y + mean(dy), z + 2 * h, texts = sprintf("%g m", laenge), cex = 1.1, col = "black")
}

neigung_legende3d <- function() {
  bgplot3d({
    par(mar = c(0, 0, 0, 0))
    plot.new()
    x0 <- 0.35; x1 <- 0.65; y0 <- 0.05; y1 <- 0.075
    rasterImage(as.raster(matrix(NEIGUNG_PAL, nrow = 1)), x0, y0, x1, y1)
    rect(x0, y0, x1, y1, border = "grey30")
    text(x0 + (x1 - x0) * NEIGUNG_TICKS / NEIGUNG_MAX, y0 - 0.02, NEIGUNG_TICKS, cex = 0.8)
    text(x0 - 0.01, (y0 + y1) / 2, NEIGUNG_TITEL, adj = 1, cex = 0.8)
  })
}

neigung_legende_grob <- function(breite = 0.45, schrift = 7.5) {
  x0 <- 0.5 - breite / 2
  grid::gTree(children = grid::gList(
    grid::rasterGrob(matrix(NEIGUNG_PAL, nrow = 1), x = 0.5, y = 0.62, width = breite, height = 0.3,
                     interpolate = TRUE),
    grid::rectGrob(x = 0.5, y = 0.62, width = breite, height = 0.3, gp = grid::gpar(fill = NA, col = "grey30")),
    grid::textGrob(NEIGUNG_TICKS, x = x0 + breite * NEIGUNG_TICKS / NEIGUNG_MAX, y = 0.22,
                   gp = grid::gpar(fontsize = schrift)),
    grid::textGrob(NEIGUNG_TITEL, x = x0 - 0.015, y = 0.62, hjust = 1, gp = grid::gpar(fontsize = schrift + 0.5))))
}
