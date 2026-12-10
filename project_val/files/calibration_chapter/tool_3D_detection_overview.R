# =============================================================================
# 3D-UEBERSICHT: WAS JEDE METHODE AUS DER GESAMTWOLKE HERAUSHOLT
# -----------------------------------------------------------------------------
# tool_3D_plot.R (segmentiert) und der Plotblock in phase2d_stem_only_ransac.R
# (segmentierungsfrei) zeichnen jeweils NUR die Punkte, die einer treeID
# zugeordnet sind. Damit sieht man, wie gut die gefundenen Staemme sitzen, aber
# nicht, WIE VIEL der Wolke die Methode liegen laesst.
#
# Dieses Skript legt beide Methoden auf denselben Hintergrund:
#
#   grau    die vollstaendige normalisierte Originalwolke (data/nlas/nlas.laz),
#           also der gemeinsame Ausgangspunkt beider Methoden
#   farbig  die Punkte der Staemme, fuer die eine RANSAC-Achse existiert -
#           in genau den Farben der bestehenden Abbildungen
#
# Die Farbpalette wird identisch zu den Ursprungsskripten aufgebaut (gleiche
# Reihenfolge der treeIDs, gleicher Farbtonverlauf), damit ein Baum in der
# neuen Abbildung dieselbe Farbe hat wie in der alten.
#
# NUR LESEN. Es wird keine bestehende Datei angefasst; beide Szenen landen in
# einem eigenen Ordner. Die Ursprungsskripte bleiben unveraendert.
#
# Aufruf aus dem Projektwurzelverzeichnis project_val:
#     source("files/calibration_chapter/tool_3D_detection_overview.R")
# =============================================================================
suppressPackageStartupMessages({ library(lidR); library(rgl) })
source("../project/files_production/tool_3d_neigung.R")

BASE_LAS  <- "outputs/A1_vorverarbeitung/data/nlas/nlas.laz"                      # gemeinsame Ausgangswolke
SEG_LAS   <- "outputs/A1_vorverarbeitung/data/seg_las/segmentierte_punktwolke_li2012_nlas_GNSS.laz"
SEG_CSV   <- "outputs/A2_detektion_parametertest_6.2/tree_tilt_results_RANSAC_li2012.csv"
STM_LAS   <- "outputs/A2_detektion_parametertest_6.2/stem_only/nlas_stems_only_with_treeID.laz"
STM_CSV   <- "outputs/A2_detektion_parametertest_6.2/stem_only/tree_tilt_results_stemonly_projectarea.csv"
FIELD_CSV <- "data/GNSS/DT_s2/s2_DT_names.csv"
OUT_DIR   <- "outputs/A2_detektion_parametertest_6.2/detection_overview"

for (f in c(BASE_LAS, SEG_LAS, SEG_CSV, STM_LAS, STM_CSV))
  if (!file.exists(f)) stop("Datei fehlt: ", f, call. = FALSE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Darstellung. Der Hintergrund ist klein und hell, die Stammpunkte sind gross
# und gesaettigt - der Kontrast traegt die Aussage, nicht die Beschriftung.
BG_COL <- "grey78"; BG_SIZE <- 1.3
PT_SIZE <- 3.2; CYL_SIDES <- 12; CYL_ALPHA <- 0.45; LABEL_CEX <- 0.62
if (!exists("VIEW")) VIEW <- list(yaw = pi/2, zoom = 0.42)

# Schalter fuer die Verwendung als Tafel in einer zusammengesetzten Abbildung.
# make_detection_overview_figure.R setzt sie vor dem source() und bekommt damit
# Szenen ohne eingebrannten rgl-Titel unter eigenem Dateinamen - die
# eigenstaendigen Fassungen bleiben davon unberuehrt.
if (!exists("SCENE_TITLE")) SCENE_TITLE <- TRUE
if (!exists("NAME_SUFFIX")) NAME_SUFFIX <- ""
if (!exists("WRITE_HTML"))  WRITE_HTML  <- TRUE

base <- readLAS(BASE_LAS)
if (is.empty(base)) stop("Ausgangswolke leer.")
cat(sprintf("Ausgangswolke: %d Punkte\n", nrow(base@data)))

fld <- if (file.exists(FIELD_CSV)) read.csv(FIELD_CSV) else NULL

# Gemeinsamer Ursprung beider Tafeln, aus der Ausgangswolke statt aus den
# Ergebnissen einer Methode. Nur so liegt derselbe Baum in beiden Tafeln auf
# demselben Achsenwert.
REF <- list(x = mean(range(base@data$X)), y = mean(range(base@data$Y)),
            z = min(base@data$Z))
cat(sprintf("Gemeinsamer Ursprung: %.2f %.2f %.2f
", REF$x, REF$y, REF$z))

# FIX: Der Zylinderradius der vorsegmentierten Tafel stand in tool_3D_plot.R
# fest auf 0.20 m und war damit rund dreimal so dick wie die gemessenen Staemme
# der segmentierungsfreien Tafel. Nebeneinander liest sich dieser Unterschied
# wie eine Eigenschaft der Methode, ist aber nur eine Zeichenvorgabe: die
# Ergebnistabelle des vorsegmentierten Laufs enthaelt ueberhaupt keinen Radius.
# Beide Tafeln bekommen deshalb dieselbe Staerke - den Median der tatsaechlich
# gemessenen Stammradien aus dem segmentierungsfreien Lauf.
RAD_REF <- median(read.csv(STM_CSV)$radius_cyl_median, na.rm = TRUE)
cat(sprintf("Zylinderradius beider Tafeln: %.3f m (Median der gemessenen Staemme)
", RAD_REF))

# -----------------------------------------------------------------------------
# Eine Szene bauen. tree_ids_pal legt die Farbzuordnung fest und wird bewusst
# von aussen uebergeben: sie muss der Konstruktion im jeweiligen Ursprungs-
# skript entsprechen, sonst verschieben sich alle Farben um einen Ton.
# -----------------------------------------------------------------------------
build_scene <- function(las_lab, res, tree_ids_pal, radius, titel, datei) {

  # FIX: auch ein einfacher data.frame wird angenommen. Der Umweg ueber eine
  # LAZ-Datei verliert die treeID-Spalte - writeLAS schreibt nur genormte
  # Attribute, angehaengte Spalten fallen lautlos weg. Wer die Punktzuordnung
  # ohnehin im Speicher hat, uebergibt sie direkt.
  d <- if (isS4(las_lab)) las_lab@data else las_lab
  d <- d[!is.na(d$treeID) & d$treeID > 0, ]
  # Nur Staemme mit Achse bleiben farbig. Ein Baum, den der Segmenter gefunden
  # hat, dem RANSAC aber keine Achse geben konnte, ist fuer die Neigungs-
  # messung nicht vorhanden und gehoert deshalb in den grauen Hintergrund.
  d <- d[d$treeID %in% res$treeID, ]

  cols <- neigung_farbe(res$tilt_zone_1m)
  names(cols) <- as.character(res$treeID)

  # FIX: Der Ursprung wird NICHT mehr je Methode aus deren eigenen Staemmen
  # gebildet. Das ergab zwischen den Tafeln einen Versatz von 1.29 m in Y, 0.23 m
  # in X und 0.39 m in Z - derselbe Baum stand in beiden Tafeln an verschiedenen
  # Achsenwerten, obwohl die Bildunterschrift direkte Vergleichbarkeit behauptet.
  # Bezug ist jetzt die Ausgangswolke, also fuer beide Tafeln dieselbe Groesse.
  x_ref <- REF$x; y_ref <- REF$y; z_ref <- REF$z

  # Fensterhoehe an den flachen, breiten Streifen angepasst. Bei quadratischem
  # Fenster stand die Szene als schmales Band in der Mitte und der Titel rutschte
  # aus dem Bild.
  open3d(); par3d(windowRect = c(20, 20, 2220, 1030))
  # FIX: Unter Last vergibt rgl das angeforderte Fenster nicht immer. Weil die
  # Voreinstellung der Kamera den Ausschnitt auf die Fenstermasse streckt,
  # entsteht dann eine andere Ansicht - zwei Tafeln, die nebeneinander gestellt
  # werden sollen, sind nicht mehr deckungsgleich. Die tatsaechliche Groesse
  # wird deshalb geprueft und gemeldet, statt still zu bleiben.
  wr <- par3d("windowRect")
  if (abs((wr[3] - wr[1]) - 2200) > 20 || abs((wr[4] - wr[2]) - 1010) > 20)
    warning(sprintf("Fenster %dx%d statt 2200x1010 - Ansicht weicht ab, Szene neu rendern!",
                    wr[3] - wr[1], wr[4] - wr[2]), call. = FALSE, immediate. = TRUE)
  bg3d("white")

  # 1) Gesamtwolke in Grau
  points3d(base@data$X - x_ref, base@data$Y - y_ref, base@data$Z - z_ref,
           col = BG_COL, size = BG_SIZE)

  # 2) Stammpunkte der erkannten Baeume, darueber gezeichnet
  pc <- cols[as.character(d$treeID)]
  pc[is.na(pc)] <- "grey40"
  points3d(d$X - x_ref, d$Y - y_ref, d$Z - z_ref, col = pc, size = PT_SIZE)

  # 3) Achsen als Zylinder plus schwarze Mittellinie
  for (i in seq_len(nrow(res))) {
    r <- res[i, ]
    if (!all(is.finite(c(r$easting, r$northing, r$z_base, r$x1, r$y1, r$z_top)))) next
    p0 <- c(r$easting - x_ref, r$northing - y_ref, r$z_base - z_ref)
    p1 <- c(r$x1      - x_ref, r$y1       - y_ref, r$z_top  - z_ref)
    ci <- cols[as.character(r$treeID)]; if (is.na(ci)) ci <- "grey40"
    rad <- if (is.function(radius)) radius(r) else radius
    m <- tryCatch(cylinder3d(center = rbind(p0, p1), radius = rad,
                             sides = CYL_SIDES, closed = -2),
                  error = function(e) NULL)
    if (!is.null(m)) shade3d(m, col = ci, alpha = CYL_ALPHA, lit = TRUE)
    lines3d(c(p0[1], p1[1]), c(p0[2], p1[2]), c(p0[3], p1[3]), col = "black", lwd = 2)
    text3d(p1[1], p1[2], p1[3] + 0.35, texts = ifelse(is.finite(r$tilt_zone_1m), sprintf("%.1f deg", r$tilt_zone_1m), ""),
           cex = LABEL_CEX, col = "black")
  }

  # 4) Feldpunkte
  if (!is.null(fld) && all(c("Easting", "Northing") %in% names(fld)))
    points3d(as.numeric(fld$Easting) - x_ref, as.numeric(fld$Northing) - y_ref,
             # FIX: gemeinsame Markerhoehe. Zuvor stand sie auf dem Median der
             # z_base der jeweiligen Methode und lag damit in den beiden Tafeln
             # 0.17 m verschieden hoch, obwohl die Bildunterschrift denselben
             # Bezug behauptet. Die Marke gehoert auf den Boden, wo der Punkt
             # eingemessen wurde.
             0, col = "red", size = 10)

  # FIX: kein aspect3d("iso") und kein view3d(). Beides kippte die Szene in eine
  # Draufsicht und schnitt sie an. Die Ursprungsskripte setzen die Kamera gar
  # nicht - rgl streckt den Bildausschnitt dann auf die Bounding Box, und genau
  # daraus entsteht die gewohnte laengliche Ansicht. Weil die Voreinstellung
  # deterministisch ist, bekommen beide Szenen dieselbe Kamera und bleiben
  # vergleichbar.
  # Die Flaeche ist ein 30 m langer, 9 m schmaler Streifen. Ohne gesetzte Kamera
  # blickt rgl ihn laengs an, wodurch er in die Tiefe flieht.
  #
  # FIX: view3d(theta, phi) ist hier NICHT der richtige Hebel. Seine Polarwinkel
  # setzen Y als Hochachse voraus (OpenGL-Konvention); die Punktwolke hat aber Z
  # oben. Der Aufruf ueberschreibt die Z-up-Ausrichtung, die open3d() von sich
  # aus setzt, und kippt die Szene in eine Draufsicht. Stattdessen wird die
  # voreingestellte Ansichtsmatrix beibehalten und die Szene nur um ihre eigene
  # Hochachse gedreht - das schwenkt den Streifen quer ins Bild und laesst die
  # Baeume stehen.
  par3d(userMatrix = par3d("userMatrix") %*% rotationMatrix(VIEW$yaw, 0, 0, 1),
        zoom = VIEW$zoom)
  axes3d(col = "grey30"); box3d(col = "grey30")
  mtext3d("X (m)", edge = "x", line = 2)
  mtext3d("Y (m)", edge = "y", line = 2)
  mtext3d("Z (m)", edge = "z", line = 2)
  massstab3d(min(base@data$X) - x_ref, min(base@data$Y) - y_ref, 0,
             massstab_laenge(max(diff(range(base@data$X)), diff(range(base@data$Y)))), richtung = "y")
  if (isTRUE(SCENE_TITLE)) neigung_legende3d()

  # Der Anteil im Titel sagt, wie viel der Ausgangswolke eingefaerbt ist. Er ist
  # NICHT zwischen den Methoden vergleichbar und darf nicht als Detektionsrate
  # gelesen werden: der Segmenter vergibt treeIDs an ganze Baeume samt Krone,
  # der segmentierungsfreie Weg nur an Punkte im Stammband bis 5 m Hoehe. Der
  # vorsegmentierte Lauf faerbt deshalb mehr Punkte bei WENIGER Staemmen. Die
  # zwischen den Methoden vergleichbare Zahl ist die Zahl der Staemme mit Achse.
  share <- 100 * nrow(d) / nrow(base@data)
  if (isTRUE(SCENE_TITLE))
    title3d(main = sprintf("%s | %d stems with a fitted axis | %.1f %% of the original cloud coloured",
                           titel, nrow(res), share), cex = 0.8)

  png <- file.path(OUT_DIR, paste0(datei, NAME_SUFFIX, ".png"))
  ok_png <- tryCatch({ snapshot3d(png, webshot = FALSE); TRUE },
                     error = function(e) FALSE)
  html <- file.path(OUT_DIR, paste0(datei, ".html"))
  ok_html <- if (!isTRUE(WRITE_HTML)) NA else tryCatch({
    htmlwidgets::saveWidget(rglwidget(width = 1500, height = 700), html, selfcontained = TRUE)
    TRUE }, error = function(e) tryCatch({
      htmlwidgets::saveWidget(rglwidget(width = 1500, height = 700), html, selfcontained = FALSE)
      TRUE }, error = function(e2) FALSE))
  close3d()

  cat(sprintf("%-24s %3d Staemme | farbig %6d Pkt (%.1f %%) | grau %6d Pkt | png %s | html %s\n",
              titel, nrow(res), nrow(d), share, nrow(base@data) - nrow(d),
              if (ok_png) "ok" else "-", if (isTRUE(ok_html)) "ok" else if (is.na(ok_html)) "uebersprungen" else "-"))
  invisible(data.frame(method = titel, stems = nrow(res), pts = nrow(d), share = share))
}

# Schalter fuer andere Skripte, die nur die Werkzeuge brauchen (build_scene,
# REF, RAD_REF, base, fld) und ihre eigenen Szenen bauen - etwa
# render_optimum_presegmented.R. Ohne ihn laeuft alles wie bisher.
if (isTRUE(get0("DEFINE_ONLY", ifnotfound = FALSE))) {
  cat("DEFINE_ONLY: Werkzeuge bereit, keine Szenen gebaut.\n")
} else {

# -----------------------------------------------------------------------------
# A. Vorsegmentiert (Li2012). Die Palette folgt tool_3D_plot.R: Farbtoene ueber
#    ALLE treeIDs des segmentierten LAS, nicht nur ueber die mit Achse.
# -----------------------------------------------------------------------------
seg <- readLAS(SEG_LAS)
res_seg <- read.csv(SEG_CSV)
res_seg <- res_seg[!is.na(res_seg$tilt_zone_total) & !is.na(res_seg$easting) &
                   !is.na(res_seg$northing) & !is.na(res_seg$x1) & !is.na(res_seg$y1) &
                   !is.na(res_seg$z_base) & !is.na(res_seg$z_top), ]
ids_seg <- sort(unique(seg@data$treeID[!is.na(seg@data$treeID) & seg@data$treeID > 0]))
cat(sprintf("Segmentiert: %d treeIDs im LAS, %d davon mit Achse\n",
            length(ids_seg), sum(ids_seg %in% res_seg$treeID)))
set.seed(42)
STATS_SEG <- build_scene(seg, res_seg, ids_seg, RAD_REF,
            "Pre-segmented (Li2012)", "detection_overview_presegmented")

# -----------------------------------------------------------------------------
# B. Segmentierungsfrei. Die Palette folgt phase2d_stem_only_ransac.R: Farbtoene
#    ueber die treeIDs der Ergebnistabelle, Zylinderradius je Stamm gemessen.
# -----------------------------------------------------------------------------
stm <- readLAS(STM_LAS)
res_stm <- read.csv(STM_CSV)
ids_stm <- sort(unique(res_stm$treeID))
set.seed(42)
STATS_STM <- build_scene(stm, res_stm, ids_stm,
            function(r) if (is.finite(r$radius_cyl_median)) r$radius_cyl_median else 0.06,
            "Segmentation-free", "detection_overview_segmentation_free")

cat(sprintf("\n[fertig] -> %s\n", OUT_DIR))

}
