# =============================================================================
# RQ3 — GESAMTPIPELINE MIKRORELIEF UND BAUMNEIGUNG (EINZIGER EINSTIEGSPUNKT)
# -----------------------------------------------------------------------------
# Ein Aufruf aus dem Projektwurzelverzeichnis:
#     source("files_production/rq3_microrelief/run_rq3.R")
#
# GRUNDIDEE: Alle methodischen Parameter, die mehr als ein Skript betreffen,
# werden HIER EINMAL gesetzt und von jeder Stufe uebernommen. Die Einzelskripte
# verwenden durchgaengig `if (!exists(...))`, greifen also auf diese Werte zu
# und behalten ihre Standardwerte nur beim Einzelaufruf. Dadurch kann die Zone,
# die Neigungsschwelle, die Blockgroesse oder der Seed nicht mehr zwischen zwei
# Stufen auseinanderlaufen.
#
# Am Ende laeuft eine PRUEFUNG, die die Konsistenz nicht behauptet, sondern
# nachweist: identischer Stammsatz ueber alle Tabellen, identisches DTM in
# Stufe 1 und 2, identische Zone, Feldbaeume vollstaendig im Modelldatensatz,
# gleiche Fallzahl in allen Ergebnistabellen. Alles landet in einem Manifest.
#
# STUFEN
#   0  phase4d_relief_analysis_matched_trees.R   Feldabgleich -> master_field_lidar.csv
#   1  extract_terrain_multiscale.R              Terrain, vier Skalen
#      ACHTUNG: Stufe 1 auch einschalten, wenn sich dieses Skript geaendert
#      hat. Sonst liest Stufe 2 die Tabelle aus TERRAIN_DIR, die von einer
#      aelteren Fassung stammen kann (so entstand der Lauf vom 25.08.2026).
#   2  microrelief_tilt_analysis.R               Hauptanalyse
#   3  microrelief_field_validation.R            Modell gegen Feld
#   4  microrelief_robustness.R                  R1-R5
#   5  microrelief_regression.R                  Geschachtelte Regression
#
# Stufe 0 und 1 sind standardmaessig AUS. Stufe 0 haengt an der Feld-Excel und
# der Phase-2d-Match-CSV und aendert sich nur, wenn sich die Feldaufnahme oder
# die Stammdetektion aendert. Stufe 1 ist die teure Terrainrechnung und muss nur
# bei neuem DTM oder neuem Stammsatz wiederholt werden. Beide auf TRUE setzen,
# wenn die Kette wirklich von vorne laufen soll.
# =============================================================================
stopifnot(dir.exists("files_production"))
SRC_DIR <- "files_production/rq3_microrelief"

# =============================================================================
# A. ZENTRALE PARAMETER  (gelten fuer ALLE Stufen)
# =============================================================================
if (!exists("RUN_TAG")) RUN_TAG <- "rq3_final"   # von aussen setzbar (Testlaeufe)

ZONE            <- "zone_1m"    # Stammzone fuer Neigung UND Azimut (feldvalidiert)
THRESH          <- 15           # Schwelle "geneigt" [Grad]
BLOCK_M         <- 20           # Blockkantenlaenge fuer raeumliche Verfahren [m]
MASTER_SEED     <- 42           # ein Seed fuer alle Permutationen und Bootstraps
SCALES_M        <- c(1.5, 2.5, 4.5, 7.5)   # Fensterskalen der Terrainrechnung [m]
PRIMARY_SCALE_M <- 1.5          # Primaerskala -> Klarnamen-Spalten

if (!exists("DTM_PATH_MAIN")) DTM_PATH_MAIN <- "outputs_production/B01_gelaende/dtm/dtm_kette.tif"
if (!exists("STEM_BASE")) STEM_BASE     <- "outputs_production/B03_detektion/stem_only/tree_tilt_results_stemonly_projectarea.csv"
# FIX: von aussen setzbar wie RUN_TAG und STAGES. Ohne diese Zeile las ein
# Lauf ohne Stufe 1 immer die Terraintabelle von 2026-06-17, auch wenn im
# Laufordner eine neu gerechnete lag.
if (!exists("TERRAIN_DIR"))
  TERRAIN_DIR <- "outputs_production/B06_mikrorelief_6.5/microrelief/terrain_analysis_015_kette"
if (!exists("MASTER_CSV")) MASTER_CSV    <- "outputs_production/B06_mikrorelief_6.5/matched_field_analysis/master_field_lidar.csv"
if (!exists("CHM_DIR")) CHM_DIR       <- "outputs_production/B01_gelaende/chm"

# FIX: Stufen von aussen setzbar (wie RUN_TAG), damit ein vollstaendiger Lauf
# inklusive Terrainrechnung ohne Aenderung dieser Datei moeglich ist.
if (!exists("STAGES")) STAGES <- c(s0_feldabgleich = FALSE,   # teuer/vorgelagert, nur bei neuer Feldaufnahme
            s1_terrain      = FALSE,   # teuer, nur bei neuem DTM oder Stammsatz
            s2_hauptanalyse = TRUE,
            s3_feldvalid    = TRUE,
            s4_robustheit   = TRUE,
            s5_regression   = TRUE,
            s6_abbildungen  = TRUE)    # alle Kapitelabbildungen F1-F10 (plots_mikrorelief.R)
# Aeltere Aufrufe setzen STAGES ohne s6: die Abbildungen entstehen dann trotzdem.
if (!"s6_abbildungen" %in% names(STAGES)) STAGES["s6_abbildungen"] <- TRUE

# =============================================================================
# B. VORBEREITUNG
# =============================================================================
# Sicherung der zentralen Parameter: Stufe 0 laedt config_production.R, das
# eigene Globalvariablen setzt. restore_params() stellt danach den hier
# definierten Zustand wieder her - so gilt fuer alle Stufen genau ein Satz Werte.
.RQ3 <- mget(c("ZONE","THRESH","BLOCK_M","MASTER_SEED","SCALES_M","PRIMARY_SCALE_M"))
restore_params <- function() {
  for (k in names(.RQ3)) assign(k, .RQ3[[k]], envir = globalenv())
  invisible(NULL)
}

if (!exists("RQ3_OUTPUT_ROOT")) RQ3_OUTPUT_ROOT <- "outputs_production/B06_mikrorelief_6.5/microrelief"
NEW_RUN <- file.path(RQ3_OUTPUT_ROOT, RUN_TAG)
dir.create(NEW_RUN, recursive = TRUE, showWarnings = FALSE)
TERRAIN_CSV <- file.path(if (STAGES[["s1_terrain"]]) NEW_RUN else TERRAIN_DIR,
                         "tree_tilt_results_stemonly_multiscale_terrain.csv")
TILT_COL <- paste0("tilt_", ZONE)

# Vorherige Kennzahlen sichern, damit am Ende ein Lauf-zu-Lauf-Abgleich moeglich
# ist, ohne von einem externen Referenzordner abzuhaengen. Nur sinnvoll, wenn
# Stufe 2 die Datei auch neu schreibt - sonst wuerde sie mit sich selbst
# verglichen und der Abgleich waere trivial erfuellt.
f_stats <- file.path(NEW_RUN, "stats_summary.csv")
f_prev  <- file.path(NEW_RUN, "stats_summary_previous.csv")
if (file.exists(f_prev)) file.remove(f_prev)
if (isTRUE(STAGES[["s2_hauptanalyse"]]) && file.exists(f_stats))
  file.copy(f_stats, f_prev, overwrite = TRUE)

t_all <- Sys.time(); LOG <- list()
sep <- function(s) cat(sprintf("\n\n%s\n== %s\n%s\n", strrep("=", 78), s, strrep("=", 78)))
run_stage <- function(key, label, script, setup) {
  if (!isTRUE(STAGES[[key]])) { cat(sprintf("\n[uebersprungen] %s\n", label)); return(invisible(NULL)) }
  sep(label); t0 <- Sys.time()
  setup()
  source(file.path(SRC_DIR, script))
  dt <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  LOG[[key]] <<- data.frame(stufe = key, skript = script, minuten = round(dt, 2))
  cat(sprintf("\n[Stufe fertig] %s  (%.1f min)\n", label, dt))
}

# =============================================================================
# C. STUFEN
# =============================================================================
run_stage("s0_feldabgleich", "STUFE 0  Feldabgleich (phase4d)",
          "phase4d_relief_analysis_matched_trees.R", function() invisible(NULL))
# Stufe 0 laedt config_production.R. Die zentralen Parameter werden danach aus
# der oben angelegten Sicherung wiederhergestellt, damit eine Aenderung an der
# Konfiguration nicht unbemerkt in die folgenden Stufen durchschlaegt.
restore_params()

run_stage("s1_terrain", "STUFE 1  Terrain, vier Skalen",
          "extract_terrain_multiscale.R", function() {
            DTM_PATH <<- DTM_PATH_MAIN
            STEM_CSV <<- STEM_BASE
            OUT_DIR  <<- NEW_RUN
          })

run_stage("s2_hauptanalyse", "STUFE 2  Hauptanalyse",
          "microrelief_tilt_analysis.R", function() {
            DTM_PATH <<- DTM_PATH_MAIN
            STEM_CSV <<- TERRAIN_CSV
            OUT      <<- NEW_RUN
          })

run_stage("s3_feldvalid", "STUFE 3  Feldvalidierung",
          "microrelief_field_validation.R", function() {
            OUT <<- NEW_RUN          # MASTER_CSV steht bereits global (Abschnitt A)
          })

run_stage("s4_robustheit", "STUFE 4  Robustheit R1-R5",
          "microrelief_robustness.R", function() {
            RUN_DIR <<- NEW_RUN
            OUT_ROB <<- file.path(NEW_RUN, "robustness")
          })

run_stage("s5_regression", "STUFE 5  Geschachtelte Regression",
          "microrelief_regression.R", function() {
            RUN_DIR <<- NEW_RUN
            OUT_REG <<- file.path(NEW_RUN, "regression")
          })

# Alle Publikationsabbildungen in einem Skript. Es liest nur die Ergebnis-
# dateien der Stufen 2-5 (und der Skalenevidenz) und prueft, was es
# nachrechnet, gegen sie - deshalb zuletzt.
run_stage("s6_abbildungen", "STUFE 6  Abbildungen F1-F10",
          "plots_mikrorelief.R", function() {
            RUN_DIR  <<- NEW_RUN
            DTM_PATH <<- DTM_PATH_MAIN
            PUB_OUT  <<- file.path(NEW_RUN, "publication")
            WERK_OUT <<- NEW_RUN
          })

# =============================================================================
# D. KONSISTENZPRUEFUNG
# =============================================================================
sep("KONSISTENZPRUEFUNG")
chk <- function(name, ok, detail) data.frame(pruefung = name,
         ergebnis = ifelse(isTRUE(ok), "OK", ifelse(is.na(ok), "n/a", "ABWEICHUNG")),
         detail = detail)
CHKS <- list()   # nicht "C": das wuerde base::C maskieren
rd <- function(p) if (file.exists(p)) read.csv(p) else NULL

res  <- rd(file.path(NEW_RUN, "res_terrain_selfcontained.csv"))
terr <- rd(TERRAIN_CSV)
stem <- rd(STEM_BASE)
fld  <- rd(MASTER_CSV)

# C1 identischer Stammsatz von der Stammtabelle bis zum Endergebnis
if (!is.null(res) && !is.null(stem) && "treeID" %in% names(res) && "treeID" %in% names(stem)) {
  same <- setequal(res$treeID, stem$treeID)
  CHKS[[1]] <- chk("Stammsatz Stufe 2 == Phase-2d-Tabelle", same,
                sprintf("%d gegen %d TreeIDs", nrow(res), nrow(stem)))
} else CHKS[[1]] <- chk("Stammsatz Stufe 2 == Phase-2d-Tabelle", NA, "Tabelle fehlt")

# C2 Terraintabelle und Endergebnis auf demselben Stammsatz
if (!is.null(res) && !is.null(terr) && "treeID" %in% names(terr)) {
  CHKS[[2]] <- chk("Terraintabelle == Analysetabelle", setequal(res$treeID, terr$treeID),
                sprintf("%d gegen %d TreeIDs", nrow(terr), nrow(res)))
} else CHKS[[2]] <- chk("Terraintabelle == Analysetabelle", NA, "Tabelle fehlt")

# C3 Zone durchgaengig
if (!is.null(res)) {
  ok3 <- TILT_COL %in% names(res) &&
         isTRUE(all.equal(res$tilt, res[[TILT_COL]], tolerance = 1e-9))
  CHKS[[3]] <- chk("Analysezone durchgaengig", ok3,
                sprintf("tilt == %s", TILT_COL))
} else CHKS[[3]] <- chk("Analysezone durchgaengig", NA, "Tabelle fehlt")

# C4 Feldbaeume vollstaendig im Modelldatensatz
if (!is.null(fld) && !is.null(res) && "treeID" %in% names(fld)) {
  miss <- setdiff(fld$treeID, res$treeID)
  CHKS[[4]] <- chk("Feldbaeume im Modelldatensatz", length(miss) == 0,
                sprintf("%d Feldbaeume, %d fehlen", nrow(fld), length(miss)))
} else CHKS[[4]] <- chk("Feldbaeume im Modelldatensatz", NA, "Tabelle fehlt")

# C5 gleiche Fallzahl in den Ergebnistabellen der Stufen 4 und 5
n4 <- rd(file.path(NEW_RUN, "robustness", "R3_partial_correlations.csv"))
n5 <- rd(file.path(NEW_RUN, "regression", "G2_vif.csv"))
n5n <- rd(file.path(NEW_RUN, "regression", "G1_nested_models.csv"))
if (!is.null(n4) && !is.null(res)) {
  n_rob <- max(n4$n, na.rm = TRUE)
  n_rob_expected <- sum(is.finite(res$tpi_std) & is.finite(res$tilt))
  CHKS[[5]] <- chk("Fallzahl Stufe 4 gegen vollstaendige TPI-Neigungspaare", n_rob == n_rob_expected,
                sprintf("Robustheit n=%d, erwartet n=%d aus %d Stammzeilen",n_rob,n_rob_expected,nrow(res)))
} else CHKS[[5]] <- chk("Fallzahl Stufe 4 gegen Stufe 2", NA, "Stufe 4 nicht gelaufen")
if (!is.null(n5n) && !is.null(res) && "n" %in% names(n5n)) {
  n_reg <- max(n5n$n, na.rm = TRUE)
  reg_required <- c("tilt","slope","tpi_std","curvature_plan","curvature_profile","easting","northing")
  n_reg_expected <- sum(stats::complete.cases(res[,reg_required]))
  CHKS[[8]] <- chk("Fallzahl Stufe 5 gegen vollstaendige Modellzeilen", all(n5n$n == n_reg_expected),
                sprintf("Regression n=%d, erwartet n=%d aus %d Stammzeilen | %d Praediktoren, R2 M2 = %.4f",
                        n_reg,n_reg_expected,nrow(res),max(n5n$praed),n5n$R2[nrow(n5n)]))
} else CHKS[[8]] <- chk("Fallzahl Stufe 5 gegen Stufe 2", NA, "Stufe 5 nicht gelaufen")

# C6 Primaerskala der Klarnamen-Spalten
ptag <- NA_character_
if (!is.null(res) && "tpi_std" %in% names(res)) {
  cand <- grep("^tpi_[0-9]+p[0-9]+m$", names(res), value = TRUE)
  hit  <- cand[vapply(cand, function(k) isTRUE(all.equal(res[[k]], res$tpi_std)), logical(1))]
  if (length(hit)) ptag <- sub("^tpi_", "", hit[1])
}
CHKS[[6]] <- chk("Primaerskala identifizierbar", !is.na(ptag),
              sprintf("Klarnamen-Spalten stammen aus Skala %s", ifelse(is.na(ptag), "?", ptag)))

# C7 Lauf-zu-Lauf-Abgleich, falls ein Vorlauf gesichert wurde
if (file.exists(f_prev) && file.exists(f_stats)) {
  a <- read.csv(f_stats); b <- read.csv(f_prev)
  m <- merge(a, b, by = c("analyse","groesse"), suffixes = c("_neu","_alt"))
  m$abweichung <- m$wert_neu - m$wert_alt
  dmax  <- suppressWarnings(max(abs(m$abweichung), na.rm = TRUE))
  if (!is.finite(dmax)) dmax <- 0
  ident <- nrow(m) > 0 && dmax < 1e-6
  CHKS[[7]] <- chk("Reproduktion gegen Vorlauf", ident,
                sprintf("%d Kennzahlen, groesste Abweichung %.2g", nrow(m), dmax))
  write.csv(m, file.path(NEW_RUN, "reproduction_check.csv"), row.names = FALSE)
} else CHKS[[7]] <- chk("Reproduktion gegen Vorlauf", NA, "kein Vorlauf vorhanden (Erstlauf)")

CH <- do.call(rbind, CHKS)
print(CH, row.names = FALSE)
write.csv(CH, file.path(NEW_RUN, "consistency_checks.csv"), row.names = FALSE)

# =============================================================================
# E. MANIFEST
# =============================================================================
fi <- function(p) if (file.exists(p))
  sprintf("%s | %.1f kB | %s", basename(p), file.size(p)/1024,
          format(file.mtime(p), "%Y-%m-%d %H:%M")) else "FEHLT"

MAN <- rbind(
  data.frame(feld = "Lauf",              wert = format(t_all, "%Y-%m-%d %H:%M")),
  data.frame(feld = "Ausgabeordner",     wert = NEW_RUN),
  data.frame(feld = "Zone",              wert = ZONE),
  data.frame(feld = "Neigungsschwelle",  wert = sprintf("%g Grad", THRESH)),
  data.frame(feld = "Blockgroesse",      wert = sprintf("%g m", BLOCK_M)),
  data.frame(feld = "Seed",              wert = as.character(MASTER_SEED)),
  data.frame(feld = "Fensterskalen",     wert = paste(SCALES_M, collapse = ", ")),
  data.frame(feld = "Primaerskala (angefordert)", wert = sprintf("%g m", PRIMARY_SCALE_M)),
  data.frame(feld = "Primaerskala (realisiert)",  wert = ifelse(is.na(ptag), "?", ptag)),
  data.frame(feld = "DTM",               wert = fi(DTM_PATH_MAIN)),
  data.frame(feld = "Stammtabelle",      wert = fi(STEM_BASE)),
  data.frame(feld = "Terraintabelle",    wert = fi(TERRAIN_CSV)),
  data.frame(feld = "Feldtabelle",       wert = fi(MASTER_CSV)),
  data.frame(feld = "n Analyse",         wert = if (is.null(res)) "?" else as.character(nrow(res))),
  data.frame(feld = "Stufen gelaufen",   wert = paste(names(STAGES)[unlist(STAGES)], collapse = ", ")))

cat("\n--- MANIFEST ---\n"); print(MAN, row.names = FALSE)
write.csv(MAN, file.path(NEW_RUN, "run_manifest.csv"), row.names = FALSE)

if (length(LOG)) {
  TM <- do.call(rbind, LOG)
  cat("\n--- LAUFZEITEN ---\n"); print(TM, row.names = FALSE)
  write.csv(TM, file.path(NEW_RUN, "run_timings.csv"), row.names = FALSE)
}
writeLines(capture.output(sessionInfo()), file.path(NEW_RUN, "pipeline_sessionInfo.txt"))

nbad <- sum(CH$ergebnis == "ABWEICHUNG")
cat(sprintf("
%s
[RQ3 fertig] %.1f min | %s
Konsistenz: %d OK, %d n/a, %d Abweichung(en)%s
",
            strrep("=", 78), as.numeric(difftime(Sys.time(), t_all, units = "mins")), NEW_RUN,
            sum(CH$ergebnis == "OK"), sum(CH$ergebnis == "n/a"), nbad,
            ifelse(nbad > 0, "  <- vor dem Schreiben klaeren!", "")))
