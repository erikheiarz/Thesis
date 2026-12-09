# =============================================================================
# R-PAKETE DER KETTE AUF EINEM NEUEN RECHNER INSTALLIEREN
# -----------------------------------------------------------------------------
# Installiert nur, was fehlt: CRAN-Pakete mit install.packages(), EBImage ueber
# Bioconductor. Die auf dem Ausgangsrechner verwendeten Versionen stehen in
# _lauf/UMGEBUNG.txt.
#
# Aufruf aus dem Kettenordner:
#     Rscript _lauf/pakete_installieren.R
# =============================================================================
cran <- c("lidR", "terra", "sf", "sp", "dplyr", "tidyr", "tibble", "purrr", "readr", "readxl", "writexl", "forcats",
          "ggplot2", "ggrepel", "gridExtra", "patchwork", "scales", "viridis", "RColorBrewer", "ragg", "png",
          "htmlwidgets", "rgl", "clue", "RANSAC", "RANN", "MultiscaleDTM", "future", "future.apply", "data.table",
          "car", "lmtest", "sandwich", "spdep", "circular", "flextable", "officer",
          "performance", "see", "effectsize", "equatiomatic")
fehlt <- setdiff(cran, rownames(installed.packages()))
if (length(fehlt)) install.packages(fehlt, repos = "https://cloud.r-project.org")
if (!requireNamespace("EBImage", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
  BiocManager::install("EBImage", update = FALSE, ask = FALSE)
}
noch <- setdiff(c(cran, "EBImage"), rownames(installed.packages()))
cat(if (length(noch)) paste("Nicht installiert:", paste(noch, collapse = ", ")) else "Alle Pakete vorhanden", "\n")
