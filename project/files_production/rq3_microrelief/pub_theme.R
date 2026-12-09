# =============================================================================
# RQ3 — GEMEINSAMER ABBILDUNGSSTIL FUER ARBEIT UND PUBLIKATION
# -----------------------------------------------------------------------------
# Wird von den Analyseskripten gesourct. Definiert EINEN Stil, damit der
# Abbildungssatz der Arbeit einheitlich wirkt, und EINE Speicherroutine, die
# jede Abbildung dreifach ablegt:
#
#   publication/F<n>_<name>.png   300 dpi, fuer Word
#   publication/F<n>_<name>.pdf   Vektor, fuer Druck und LaTeX
#   publication/F<n>_<name>.txt   vorgeschlagener Bildunterschriftentext
#
# Grundsatz: In der Publikationsfassung steht KEIN Titel im Bild. Die
# Bildunterschrift gehoert in den Fliesstext, wo sie zitierfaehig ist und
# mitnummeriert wird. Die Werkstattfassungen mit Titel und Untertitel bleiben
# unveraendert im jeweiligen Ergebnisordner - sie dienen der Kontrolle beim
# Rechnen, nicht der Abgabe.
#
# Format: 15 cm Breite entspricht dem Satzspiegel einer einspaltigen Arbeit;
# Schriftgroesse 13 pt im Plot ergibt nach Verkleinerung rund 9 pt im Dokument.
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(grid) })

# Farbpalette: rot fuer die Primaergroesse (topografische Position), blau fuer
# Kontrast- und Vergleichsgroessen, grau fuer Referenzlinien. Bewusst schmal
# gehalten und in Graustufen unterscheidbar.
PUB_COL <- c(primary = "#B2182B", secondary = "#2166AC",
             neutral = "#4D4D4D", light = "#BDBDBD")

theme_pub <- function(base_size = 13) {
  theme_classic(base_size = base_size) +
    theme(
      legend.position   = "top",
      legend.title      = element_blank(),
      legend.key.height = unit(12, "pt"),
      legend.margin     = margin(0, 0, 2, 0),
      axis.line         = element_line(linewidth = .4),
      axis.ticks        = element_line(linewidth = .4),
      axis.title.x      = element_text(margin = margin(t = 7)),
      axis.title.y      = element_text(margin = margin(r = 7)),
      strip.background  = element_blank(),
      strip.text        = element_text(face = "bold", size = base_size - 1),
      plot.margin       = margin(6, 10, 6, 6))
}

# save_pub(plot, nummer, kurzname, caption, breite_cm, hoehe_cm)
save_pub <- function(p, n, name, caption, w = 15, h = 10.5, dir = NULL) {
  d <- if (is.null(dir)) PUB_DIR else dir
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  stem <- file.path(d, sprintf("F%d_%s", n, name))
  ggsave(paste0(stem, ".png"), p, width = w, height = h, units = "cm", dpi = 300)
  tryCatch(ggsave(paste0(stem, ".pdf"), p, width = w, height = h, units = "cm",
                  device = grDevices::cairo_pdf),
           error = function(e) ggsave(paste0(stem, ".pdf"), p, width = w, height = h, units = "cm"))
  writeLines(c(sprintf("Figure %d. %s", n, caption[1]), "",
               if (length(caption) > 1) caption[-1] else NULL),
             paste0(stem, ".txt"))
  cat(sprintf("  [Publikation] F%d_%s.{png,pdf,txt}\n", n, name))
  invisible(stem)
}

# Basisgrafik (rose.diag, terra::plot) laesst sich nicht ueber ggsave fuehren.
save_pub_base <- function(draw, n, name, caption, w = 15, h = 8, dir = NULL) {
  d <- if (is.null(dir)) PUB_DIR else dir
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  stem <- file.path(d, sprintf("F%d_%s", n, name))
  png(paste0(stem, ".png"), width = w, height = h, units = "cm", res = 300)
  draw(); dev.off()
  tryCatch({ grDevices::cairo_pdf(paste0(stem, ".pdf"), width = w/2.54, height = h/2.54)
             draw(); dev.off() },
           error = function(e) { pdf(paste0(stem, ".pdf"), width = w/2.54, height = h/2.54)
                                 draw(); dev.off() })
  writeLines(c(sprintf("Figure %d. %s", n, caption[1]), "",
               if (length(caption) > 1) caption[-1] else NULL),
             paste0(stem, ".txt"))
  cat(sprintf("  [Publikation] F%d_%s.{png,pdf,txt}\n", n, name))
  invisible(stem)
}
