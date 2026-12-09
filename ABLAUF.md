> **25.10.2026: PMF im Standardlauf deaktiviert.** A0 vergleicht nur CSF und MCC,
> danach TIN gegen KNN-IDW. Grund: PMF war nach ueber 22 Stunden auf der ganzen
> Wolke noch nicht abgeschlossen. Auswahlvorrang innerhalb von 2 mm: CSF vor MCC.
> Der Starter setzt fuer A0 `WEITER <- TRUE`: vorhandene, vollstaendig gespeicherte
> CSF-/MCC-Zwischenstaende werden wiederverwendet. Fuer geaenderte Rohdaten oder
> Filterparameter muessen passende neue Zwischenstaende erzeugt werden.
> B00 und A2S verwenden die aktiven Filter aus dem A0-Ranking; die folgenden
> Angaben zu drei Filtern beschreiben den bisherigen Stand vom 24.10.2026.

> **Aktualisierung 24.10.2026 (nachmittags) – gilt vor älteren Abschnitten:**
> A0 vergleicht drei Bodenfilter mit den **Standardwerten von lidR** auf der ganzen
> Fläche, je mit TIN: `csf()` (= Rezept der früheren Thesis-Wolke), `pmf()` mit
> `util_makeZhangParam()` (Fenster 5/9/13/17 m, Schwelle 3 m) und `mcc()` (s = 1,5,
> t = 0,3). Auf dem gewählten Filter folgen TIN und KNN-IDW (k = 10, p = 2).
> Kriterium: RMSE ohne Höhenversatz an den 6 S2-GNSS-Punkten; liegen Varianten
> weniger als 2 mm hinter der besten, gilt die einfachere (CSF vor MCC vor PMF,
> TIN vor KNN; PMF zuletzt, weil es im Gitter nur 5,5–12,9 % Boden ergab). Die Pyramidenecken (eingetragene Höhen) und Leave-one-out prüfen
> in B00 alle sechs Kombinationen, entscheiden aber nicht. Das frühere Gitter aus
> 80 Einstellungen ist Anhang (Schritt A0G, Ergebnisse in
> `project_val/outputs/A0G_gitter_anhang`, nicht im Standardlauf). Neu ist Schritt
> **A2S** (`files/dtm_sensitivitaet_ransac.R`): dasselbe RANSAC-Kalibriergitter von
> Methode B auf allen drei Filtern, als Sensitivitätsanalyse (Bodenanteil gegen
> Fehler und Stammzahl), ohne Einfluss auf die Wahl. Der Umbau „nur CSF“ vom
> Vormittag ist damit ersetzt (Sicherung `_aufbau/stand_2026-10-24_csf_only/`).

# Kette mit einheitlichem DTM, Fassung 2

Stand: 23.10.2026. **Umgebaut, Teile geprüft; der Gesamtlauf steht aus.** Der
Ordnername nennt noch CSF_011 + KNN; das DTM wird seit dem 23.10.2026 aber in
Schritt A0 gewählt (siehe „Das DTM“ und „Änderungen vom 23.10.2026“). Die
Ergebnisse des ersten Laufs (21.–23.10.2026) liegen in
`_archiv/2026-10-23_vor_dtm_neuwahl/`.

## Was dieser Ordner ist

- Alle Skripte aus `Documents/project` und `Documents/project_val`, die in
  `Master_thesis_outline.docx` eingehen, im selben relativen Aufbau
  (`project/`, `project_val/`), dazu alle Eingabedaten. Es wird **nichts
  übernommen**: Jede Zahl, Tabelle und Abbildung entsteht in diesem Ordner neu.
- Code und Methodik entsprechen den Originalen. Ausnahmen sind nur die
  Änderungen unten. Jede Änderung liegt als Diff in `_aufbau/aenderungen/`,
  Herkunft und Prüfsumme jeder Datei in `HERKUNFT.csv`. Der Ordner wird mit
  `_aufbau/aufbau_kette.py` reproduzierbar erzeugt. Die Originalordner wurden
  dabei nur gelesen.
- `Master_thesis_outline.docx` hier ist eine nur gelesene Kopie. Der
  ALS-Generator liest daraus Textbausteine.

## Auf einen anderen Rechner übertragen

1. Den ganzen Ordner `MS_kette_CSF011_KNN_v2` kopieren, rund 4,5 GB.
   **Der Ordnername muss bleiben**: Die Konfigurationen brechen ab, wenn das
   Startverzeichnis nicht `…/MS_kette_CSF011_KNN_v2/project` bzw.
   `…/project_val` ist. Der Ort ist beliebig.
2. Voraussetzungen:
   - Windows
   - R unter `C:\Program Files\R`; `lauf.py` nimmt die neueste installierte
     Version. Gerechnet wird mit **R 4.6.1** (lidR 4.3.3). Der erste Lauf vom
     21.–23.10.2026 mischte R 4.4.2 (A0–B05) und 4.6.1 (ab B06); seine
     Ergebnisse liegen im Archiv und gehen nicht mehr ein
   - Python 3 mit `python-docx`
   - eine **angemeldete Desktop-Sitzung**: Die 3D-Abbildungen brauchen echte
     rgl-Fenster, sie laufen nicht in einer Sitzung ohne Bildschirm
3. Prüfen, ob alle Pakete und Eingaben da sind:
   ```
   python _lauf/lauf.py --pruefen
   ```
   Fehlende R-Pakete mit `install.packages()` nachinstallieren, fehlende
   Python-Module mit `pip install`.
4. Die R- und Paketversionen des Laufs werden beim ersten Schritt in
   `_lauf/UMGEBUNG.txt` festgehalten.

## Starten

Aus `MS_kette_CSF011_KNN_v2`:

```
python _lauf/lauf.py --liste
python _lauf/lauf.py A0 B01 B00 A1 A2 A2S A2W A2R A2P A3
python _lauf/lauf.py B02 B03 B04 B05 B06 B07 B08 B09
python _lauf/lauf.py --weiter B02K A2K B04K M5K B05K B06K B09K B10K
```

Die Reihenfolge der ersten Zeile ist neu: B01 (ganze Fläche mit dem in A0
gewählten Rezept) vor B00 und A1, weil A1 die Kalibrierwolke aus B01
ausschneidet; A2W trägt die Arbeitspunkte aus den Gittern von A2 ein, bevor
A2R und B03 sie verwenden.

- Jedes Skript läuft in einem eigenen R- bzw. Python-Prozess, aus `project_val`
  für A und aus `project` für B.
- Beim ersten Fehler bricht ein Schritt ab. Mit `--ab N` wird er ab dem N-ten
  Skript fortgesetzt, z. B. `python _lauf/lauf.py A2 --ab 9`.
- **Protokolle:**
  - `_lauf/STATUS.csv`: jeder Aufruf mit Rückgabewert und Dauer
  - `_lauf/AUSGABEN.csv`: jede erzeugte Datei mit Prüfsumme
  - `_lauf/protokolle/`: die Konsolenausgabe jedes Skripts
- **Die Kapitelschritte (…K)** bauen die DOCX-Kapitel. Ihre Generatoren prüfen
  jede Aussage gegen die Zahlen. Nach dem Lauf brechen sie dort ab, wo der
  Text noch das Original beschreibt (siehe „Nach dem Lauf“).

## Schritte und Reihenfolge

| Schritt | Ordner | Inhalt | Dauer (Schätzung) |
|---|---|---|---|
| A0 | `project_val/outputs/A0_parametersuche` | **`phase1a_dtm_ganzflaeche.R`**: CSF, PMF und MCC mit den Standardwerten von lidR auf der ganzen Fläche, je × TIN; auf dem gewählten Filter TIN gegen KNN-IDW (k 10, p 2). Bewertet an den 6 S2-GNSS-Punkten der Kalibrierwolke (RMSE ohne Höhenversatz), Gleichstandsregel 2 mm. Schreibt `dtm_wahl.csv` und die Bodenklassen je Filter (`boden_<id>.rds`) | siehe Zeitmessung unten |
| B01 | `project/outputs_production/B01_gelaende` | `phase1_dtm.R`, `phase2_preprocessing.R`: ganze Fläche mit dem Rezept aus `dtm_wahl.csv` klassifiziert, interpoliert (`dtm_kette.tif`, `las_gnd_kette.laz`), normalisiert und segmentiert | mittel |
| B00 | `…/B00_dtm_wahl` | `phase1b_dtm_evaluation.R`: dieselben Kandidaten auf der ganzen Fläche gegen GNSS **und** Pyramidenecken, Leave-one-out; nur Gegenprobe. **`pruefe_dtm_wahl.R`**: Wahl = Rang 1 von A0, B00 = A0 an den GNSS-Punkten, kein festes Rezept im Code, `dtm_kette.tif` trifft die Residuen von A0 | ~10 min |
| A1 | `project_val/outputs/A1_vorverarbeitung` | `phase1_2_preprocessing.R` und `phase2b_segmentation_quality.R`: Kalibrierwolke **aus B01 ausgeschnitten** (Klassen und normalisierte Höhen Punkt für Punkt gleich), CHM, Segmentierung, Segmentierungsgitter. **`pruefe_segmentierung.R`** | 1–2 h |
| A2 | `…/A2_detektion_parametertest_6.2` | Kalibrierung beider Methoden und beide Parametergitter: B 54 Kombinationen (Toleranz × Untergrenze 0,10/0,20/0,30 m × Obergrenze 5/6 m × Mindestinlier), A 18 Kombinationen (Toleranz × Obergrenze 5/6 m × Mindestinlier), Gitterabbildungen (7 Skriptaufrufe) | mehrere Stunden |
| A2S | `…/A2S_dtm_sensitivitaet` | **`dtm_sensitivitaet_ransac.R`**: RANSAC-Gitter von Methode B (54 Einstellungen) auf der Kalibrierwolke, normalisiert mit jedem der zwei aktiven Filter aus A0 (je TIN); getrennt nach Detektion (Stämme, zugeordnete Feldbäume und deren IDs je Filter) und Genauigkeit (Neigungs-RMSE nur auf den Feldbäumen, die beide aktiven Filter in derselben Einstellung zugeordnet haben, ab zwei), am Arbeitspunkt und gepaart über alle Einstellungen; phase2d schreibt dafür mit `GRID_MATCH_CSV` die Feldbäume je Einstellung (ohne die Variable unverändert); Tabelle `T_dtm_sensitivitaet.csv`, Abbildung `G_dtm_sensitivitaet.png`. Keine Wahl Seit 26.10.2026 auch Methode A (`dtm_sensitivitaet_methode_a.R`: Li2012, Achse je Krone, Zuordnung und Gitter mit dem Code der Kette; Spalten `a_*`) | B ~5 min, A ~20 min je Filter |
| A2W | `project/outputs_production/B03_detektion` | **`setze_arbeitspunkte.R`**: wählt nach `arbeitspunkt_regel.R` (meiste Stämme je Grad RMSE 0–1 m, alle Feldbäume) und trägt die Werte in die fünf Skripte ein, die den Arbeitspunkt verwenden; Protokoll `_lauf/arbeitspunkte_eingetragen.csv` | Sekunden |
| A2R | `project_val/outputs/A2_detektion_parametertest_6.2` | Läufe und Abbildungen am Arbeitspunkt, PCA-Sensitivität, Segmentierervergleich (13 Skriptaufrufe) | Stunden |
| A2P | `project/outputs_production/B03_detektion` | **`pruefe_arbeitspunkte.R`**: bricht ab, wenn ein Skript (auch der B-Hauptlauf, mit Untergrenze) nicht die Wahl der Kalibrierfläche verwendet (`arbeitspunkte_aus_kalibrierung.csv`) | Sekunden |
| A3 | `project_val/outputs/A3_subsampling_6.6` | Subsampling und OAT-Sensitivität | ~1,5 h |
| B02 | `…/B02_dtm_kapitel_6.1` | Kennzahlen, Abbildungen und Transekte zum DTM | mittel |
| B03 | `…/B03_detektion` | sieben Detektionsläufe, Methode A mit Gitteroptimum, Mindestinlier-Abbildung | je Stunden |
| B04 | `…/B04_methodenvergleich_6.4` | Methodenvergleich, Ausschlussgründe der Kronen (Tab. 8 in 6.3, `make_rejection_reasons.R`), Publikationsabbildungen und Tabellen | Minuten |
| B05 | `…/B05_neigung_6.3` | 24 Skripte zu 6.3 | Minuten |
| B06 | `…/B06_mikrorelief_6.5` | Mikrorelief (RQ3) | ~1 h |
| B07 | `…/B07_als` | je ALS-Datensatz DTM (6.1, ohne MCC), Normalisierung (6.2), Detektion (6.3a0–6.5); Segmentierergitter auf der Fläche der Kalibrierwolke (für das ALS-Methodenkapitel); Gesamtvergleich, Stabilität, Variantenläufe, Zonenvergleich | lang (ein Tag und mehr) |
| B08 | `…/B08_sensorvergleich` | Bodenprodukte UAV und ALS | mittel |
| B09 | `…/B09_als_kapitel_6.7_6.8` | Höhenbezug, H2-Abbildungen, ALS-3D-Abbildung | Minuten |
| Kapitel | jeweiliger Schrittordner | B02K 6.1 · A2K 6.2 · B04K 6.4 · M5K Methoden 5.3/5.4 · B05K 6.3 · B06K 6.5 und Anhang · B09K 6.7/6.8 und Methoden ALS · B10K 6.6, Methoden und Diskussion Subsampling | Sekunden |

Die Reihenfolge baut aufeinander auf. Die DTM-Wahl (A0, B00) steht vor jeder
Anwendung des DTM. Die Segmentierung wird geprüft, bevor auf ihr Achsen
angepasst werden. Die Arbeitspunkte der großen Fläche werden geprüft, bevor
sie dort angewendet werden.

## Das DTM

| | |
|---|---|
| Bodenklassifikation und Interpolation | **gewählt in A0**, nicht festgelegt: Rang 1 von Stufe 2 in `project_val/outputs/A0_parametersuche/dtm_wahl.csv` |
| Regel | kleinster RMSE ohne Höhenversatz an den 6 S2-GNSS-Punkten der Kalibrierwolke; bei Gleichstand kleinerer RMSE, dann Kennung. Klassifikation und Interpolation jeweils auf der ganzen Fläche; bewertet wird das Rasterstück um die Kontrollpunkte im Rasterlayout der ganzen Fläche (gleiche Werte wie das volle Raster, geprüft: ≤ 0,002 mm) |
| ohne MCC | Rechenzeit: auf den 46 208 Punkten der Kalibrierwolke brauchten die 25 MCC-Einstellungen der Original-Suche zusammen 28 h (8 s bis 11,9 h je Einstellung, Median 9 min), CSF 0,2–1,3 s; auf 9,8 Mio. Punkten ist das Gitter nicht rechenbar |
| gilt für | Kalibrier- und Anwendungsfläche (Normalisierung, Gelände), UAV-Boden im Sensorvergleich, ALS 2025 G in `phase7_0` |
| im Code | nur `files_production/dtm_rezept.R` liest die Entscheidung (`dtm_bodenfilter()`, `dtm_interpolator()`); `phase1_dtm.R`, `phase7_0_dtm_multires.R`, `phase1b_dtm_evaluation.R`, `terrain_quality_stats.R` und `phase7_1_ground_comparison.R` nutzen es. `pruefe_dtm_wahl.R` bricht ab, wenn irgendwo ein festes Rezept steht |
| Gegenprobe | B00 mit den Pyramidenecken (Anwendungsfläche) und Leave-one-out; geht nicht in die Wahl ein |

## Änderungen vom 23.10.2026

Sicherung des Skriptstands davor: `_aufbau/stand_2026-10-23_vor_dtm_neuwahl/`.
Wo diese Tabelle der folgenden widerspricht, gilt diese.

| Was | Vorher | Jetzt | Dateien |
|---|---|---|---|
| DTM-Wahl | CSF_011 + KNN k15 p1 fest, `pruefe_dtm_wahl.R` brach ab, wenn es nicht Sieger war | in A0 gewählt: jede Bodenklassifikation auf der ganzen Fläche, bewertet an den 6 GNSS-Punkten der Kalibrierwolke; Sieger in `dtm_wahl.csv` | `project_val/files/phase1a_dtm_ganzflaeche.R` (neu), `files_production/dtm_rezept.R` (neu) |
| Rezept im Code | als Zahlen in fünf Skripten | nur aus `dtm_wahl.csv` über `dtm_rezept.R` | `config_production.R`, `phase1_dtm.R`, `phase1b_dtm_evaluation.R`, `phase7_0_dtm_multires.R`, `terrain_quality_stats.R`, `phase7_1_ground_comparison.R`, `make_h2_publication.R` |
| Dateinamen | `dtm_CSF011_KNN.tif`, `las_gnd_CSF011.laz` u. a. | `dtm_kette.tif`, `las_gnd_kette.laz`, `transect_kette.png`, `terrain_analysis_015_kette`, `ttops_fws_kette.csv` | 34 Skripte |
| B00 | eigene Klassifikation der GNSS- und Pyramidenausschnitte | Klassifikation auf der ganzen Fläche wie A0; nur Gegenprobe | `phase1b_dtm_evaluation.R`, `pruefe_dtm_wahl.R` (neu geschrieben) |
| Kalibrierwolke (A1) | auf den vier Ausschnitten selbst klassifiziert und normalisiert | aus der Ganzflächen-Klassifikation und -Normalisierung von B01 ausgeschnitten; Gegenprobe gegen B01 | `project_val/files/phase1_2_preprocessing.R` |
| Gitter Obergrenze | 4 / 5 / 6 m | 5 / 6 m | `phase2d_stem_only_ransac.R` (project_val), `grid_presegmented_aligned.R`, Gitterkopien der Anwendungsskripte |
| Gitter Untergrenze (B) | fest 0,20 m | 0,10 / 0,20 / 0,30 m im Gitter; B: 54 Kombinationen, A: 18 | `phase2d_stem_only_ransac.R` (project_val), `make_grid_publication.R` |
| Zusatzgitter `TILT_GRID_CONFIG` | 81 Kombinationen über `--parameter-grid`, auch auf der Anwendungsfläche | deaktiviert (auskommentiert, Aufruf bricht ab) | `_lauf/parameter_grid/grid_config.R`, `_lauf/PARAMETERGITTER_A_B.md` |
| Arbeitspunkte | von Hand in die Skripte eingetragen, A2P prüfte | A2W trägt sie nach der Regel ein (protokolliert), A2P prüft | `setze_arbeitspunkte.R`, `arbeitspunkt_regel.R` (neu), `pruefe_arbeitspunkte.R` |
| B-Hauptlauf Anwendungsfläche | 0,10 m / 5 m / 80 fest | Kalibrier-Arbeitspunkt (mit Untergrenze); 0,10 m / 80 bleibt Variante (`phase2d_rerun_tol010_min80.R`) | `phase2d_stem_only_ransac.R` (project), `pruefe_arbeitspunkte.R` |
| Ablauf | A0 B00 A1 A2 A2P A3, dann B01 … | A0 B01 B00 A1 A2 A2W A2R A2P A3, dann B02 … | `_lauf/lauf.py` |
| Vorauswahl in A0 | alle 80 Bodenklassifikationen auf der ganzen Fläche (PMF ~35 min je Einstellung) | alle 80 auf einer Kachel um die GNSS-Punkte (Umrandung + 15 m); CSF zusätzlich alle auf der ganzen Fläche, nur dieser Wert zählt; PMF mit dem Kachelwert, auf der ganzen Fläche nur bis 5 mm hinter der besten. Geprüft an den GNSS-Punkten: PMF auf 40-, 50-, 60-m-Quadraten und 25 × 46 / 35 × 56 m gleich der ganzen Fläche; CSF auf Kacheln 0,004–0,57 mm anders, bei 0,002–0,1 mm Abstand zwischen den besten Kandidaten. A0 bricht ab, wenn eine PMF-Einstellung auf Kachel und ganzer Fläche verschieden ist | `phase1a_dtm_ganzflaeche.R`, `terrain_quality_stats.R` (T4b) |
| Kriging in Stufe 2 | TIN, 12 KNN-IDW, 3 Kriging | TIN, 12 KNN-IDW; Kriging auskommentiert (Original-Suche: bestes Kriging Rang 27 von 80, 8,67 gegenüber 8,44 cm; auf der ganzen Fläche 5–20 min je Einstellung gegenüber 3 s für KNN) | `phase1a_dtm_ganzflaeche.R`, `phase1b_dtm_evaluation.R` |
| Höhe der Pyramidenecken | eingetragene GNSS-Höhe minus 0,26 m (Ecken über dem Boden, nicht belegt) | eingetragene GNSS-Höhe ohne Abzug (`PYR_LEG <- 0`); RMSE ohne Versatz und DTM-Wahl unverändert, nur der Versatz der Pyramide ändert sich | `phase1b_dtm_evaluation.R` (gelesen von B00, ALS `phase6_1_dtm.R`, `terrain_quality_stats.R`, `phase7_2_dtm_vertical.R`, Kapitelgeneratoren) |
| Methode A | Kalibrierung ohne, Anwendung mit Lückentest | unverändert (im Methodenteil offen nennen) | – |

## Änderungen gegenüber den Originalskripten

### Methodisch (verändern Ergebnisse)

| Was | Original | Kette |
|---|---|---|
| DTM | Kalibrierung MCC_11 + KNN k10 p2, Anwendung A CSF + TIN, Anwendung B `nlas_thesis_stand.laz` | überall CSF_011 + KNN k15 p1; eine normalisierte Wolke für A und B |
| MCC | gerechnet in Parametersuche, DTM-Bewertung, Vorverarbeitung, Transekten, Bodenstatistik, Sensorvergleich, ALS-DTM | **auskommentiert, nicht gelöscht**. MCC-Aufrufe in `switch`-Zweigen sind durch `stop()` ersetzt |
| A0, B00 | Rankings übernommen | neu gerechnet, nur PMF und CSF |
| ALS-DTM | 2025 G, 2023 680, „ALS“: MCC + Kriging | je Datensatz Auswahl nur zwischen CSF und PMF (nach RMSE gegen GNSS); ALS-DTM und Normalisierung werden neu gerechnet |
| phase2b, Segmentierungsgitter | Punkte < 1,5 m vor der Segmentierung entfernt; GNSS gegen den höchsten Punkt (Baumspitze) gematcht | ganze Wolke ohne Boden segmentiert; gültig sind Bäume ≥ 1,5 m; gematcht wird der Stammfuß (Median x/y der Segmentpunkte 0,2–1,0 m); Bäume ohne Punkte in diesem Band zählen als Fehldetektion |
| Regel „Baum ≥ 1,5 m“ | – | auch in `phase1_2` (alle vier Segmentierungen), `phase2_preprocessing` und im Subsampling (erwartete Wirkung keine, da alle dort ≥ 2 m verlangen) |
| Seed | `phase3_tilt_gridoptimum.R` und `chapter_63/axis_residuals.R` (Zufallsstichprobe je Stamm) ohne Seed | `set.seed(42)` |
| Methode A auf der Kalibrierfläche und im Subsampling | ohne Lückentest, Subsampling ohne PCA-Filter; Lückentest nur auf der Anwendungsfläche (`phase3_tilt.R`, `HARMONISED`) | **unverändert wie in den Thesis-Ergebnissen** (Entscheidung 21.10.2026). Die Anpassungsfunktion der Kalibrierung ist bis auf die Pfade identisch mit dem Original; im Subsampling kommt nur die Regel „Baum ≥ 1,5 m“ hinzu |
| Methode B, Anwendung | 0,10 m / 80 | **unverändert** (Entscheidung 21.10.2026) |
| Arbeitspunkte aus der Kalibrierung | Methode B „gridoptimum“ 0,15 m / 5 m / 50, Methode A 0,05 m / 6 m / 50; gewählt nach „geringster Fehler bei höchster Detektionsrate“ (Results 6.2) | dieselbe Regel, als Formel: unter allen Einstellungen, die alle Feldbäume treffen, die mit den meisten Stämmen je Grad RMSE 0–1 m. Auf den neuen Gittern: **Methode B 0,10 m / 4 m / 50** (31 Stämme, 6,77°), **Methode A 0,05 m / 5 m / 50** (15 Stämme, 6,18°). Auf dem alten Gitter ergibt die Regel für B dieselbe Wahl wie die Thesis. Der 2×2-Versuch in 6.3 (0,10/0,15 m × 50/80) bleibt unverändert; seine 0,15/50-Zelle kommt aus `phase2d_gridoptimum_thesiscloud.R` (Entscheidung 22.10.2026) |

### Darstellung

| Was | Kette |
|---|---|
| 3D-Abbildungen 6.2 (Abb. 4, 6, 7), 6.4 (`F19`), 6.7 (`F1_als_methods_3d`) | jeder Stamm in der Farbe seiner Neigung 0–1 m, Skala 0–60° (gelb → rot wie in 6.3); Legende und Maßstabsbalken; Achsbeschriftung zeigt die Neigung 0–1 m. Gemeinsame Funktionen in `files_production/tool_3d_neigung.R` |
| Beschriftungen der Vergleichsabbildung 6.2 | Stammzahlen und Einstellungen aus den Ergebnissen statt fest eingetragen |
| Bodentransekte 6.1 | Spalten PMF und CSF (MCC auskommentiert) |
| Parametertabelle T6 (6.1) | optimiert gegen verwendet für CSF und KNN, ohne MCC-Zeilen |
| Methodenvergleich, Publikationsabbildungen | auf Basis des Gitteroptimums wie 6.4 (Original: älterer Lauf) |

### Aufbau

| Was | Kette |
|---|---|
| Ausgaben | je Schritt ein Ordner (A0–A3, B00–B10); datierte Ordnernamen fest (`segmenter_rerun_kette`, `zonenvergleich_lauf_kette_varianten_alle`) |
| Pfadwächter | Start nur aus dem Kettenordner; keine absoluten Pfade |
| Prüfskripte | `pruefe_dtm_wahl.R`, `pruefe_segmentierung.R`, `pruefe_arbeitspunkte.R` |
| Skripte für Dateien der Thesis, die im Original kein Skript hatten | `ALS/phase6_7b_sensor_vergleich.R` (`SENSOR_VERGLEICH.csv`), `make_rejection_reasons.R` (`T0b_rejection_reasons.csv`, Tab. 8 in 6.3), `calibration_chapter/make_optimum_comparison_figure.R` (`optimum_presegmented_comparison.png`, Abb. 4 in 6.2). Auf den Originaldaten byte-gleich bzw. mit denselben Beschriftungen |
| ergänzt | zweiter Aufruf von `make_grid_publication.R` (Gitter der vorsegmentierten Methode, 6.2 Abb. 3 / Tab. 2); Tafel der Ausgangskonfiguration in `render_optimum_presegmented.R`; ALS-Segmentierergitter auf der Fläche der Kalibrierwolke (`AREA_LAS`); Ordner für `phase7_2` |
| behobene Fehler | `make_detection_overview_figure.R` brach beim Zusammensetzen schon gerenderter Tafeln am Ende ab (Bildunterschrift brauchte Szenen aus derselben Sitzung); die Bildunterschrift wird dann übersprungen |
| alte Dalponte-CSV | Prüfungen auf die Altdatei entfernt; Dalponte wird in der Kette tatsächlich gerechnet |
| Startskript | löscht `ALS_PROJECT_DIR`, `ALS_PROJECT_VAL_DIR`, `PROJECT_DIR`, `TEILWEISE` und die Variantenschalter der Kapitelgeneratoren (`CH…_VARIANT/SOURCES/CHILD`) für die Kindprozesse; `Rplots.pdf` wandert ins Protokoll; `_lauf/UMGEBUNG.txt` hält bei jedem Start R- und Paketversionen fest |

## Nach dem Lauf: Kapiteltexte

Die Generatoren sind dieselben wie im Original und lesen nur Ergebnisse der
Kette. Ihre festen Sätze beschreiben aber die Methodik des Originals. Nach dem
Lauf werden sie in den Kettenkopien angepasst, belegt aus den CSVs:

- **6.1, Methoden Gelände und Methoden Mikrorelief:** Parametergitter ohne MCC,
  Vergleich mit GNSS und Pyramiden, Weg zu CSF_011 + KNN; ein DTM statt drei.
  Diese Generatoren lesen bisher `T7_dtm_provenance.csv` (aus dem nicht
  übernommenen `dtm_herkunft.R`) und Zeilen zu `las_gnd_CSF.laz` und
  `nlas_thesis_stand.laz`; sie brechen deshalb ab, bis sie angepasst sind
- **Methoden Segmentierung (5.3.1):** ganze Wolke, Regel ≥ 1,5 m,
  Matching am Stammfuß
- **Methoden 5.4:** Kalibrierwolke mit CSF_011 + KNN normalisiert
- **Methoden ALS:** ALS-DTM ohne MCC
- **alle Ergebnisteile 6.2–6.8 und die Diskussion Subsampling:** neue Zahlen
- **Bildunterschriften der 3D-Abbildungen:** Farbe nach Neigung, Maßstab

## Nicht in der Kette

- `chapter_terrain/dtm_herkunft.R`: untersucht die drei DTMs des Originals
- Workflow-Dokumente: Die Skripte dafür schreiben auf den Desktop.
- **Nicht mehr verwendet:**
  - Diagnoseskripte
  - alte Fassungen (Ergebniskapitel v1, Mikrorelief-Methoden v1)
  - `phase2c_manual_correct.R`
- **Nicht verwendete Experimente:** Top-down-Kontrolle,
  DTM-Sensitivität des Mikroreliefs
- **Cross-Sensor-Skripte `phase7_2_microrelief` … `phase7_9`:** Der Abschnitt
  „Cross-sensor analysis“ der Outline ist leer.

## Bekannte Punkte

- **Optionale Eingaben fehlen:** `subsampling_density` und
  `subsampling_variantA` (Dichtekopplung im ALS-Bericht) überspringen die
  Skripte; sie gehen in kein Kapitel ein.
- **Abbildung M6** des Methodenvergleichs wird übersprungen
  (`phase5/publication/T6…` entsteht in A3 unter
  `kalibrierflaeche_ausschnitte`); sie ist nicht in der Arbeit.
- **Leere Ordner:** Die Konfigurationen legen beim Laden alle ihre
  Pfadordner an, auch ungenutzte.
- **Drei B03-Läufe sind identisch** (`rerun_tol010_min80` = `stem_only`
  usw.), weil `nlas_thesis` jetzt dieselbe Wolke ist; sie bleiben als
  Reproduzierbarkeitsprüfung.
- **Datierte Ausgabeordner:** `rerun_segmenter_comparison.R` und `phase7_4`
  brechen ab, wenn ihr fester Ausgabeordner schon existiert. Vor einer
  Wiederholung den Ordner löschen.
- **Wiederholungen:** `phase7_0` (B08) und `run_als_varianten.R` (B07)
  überspringen, was schon vorhanden ist. Wird B07 wiederholt, vorher
  `B08_sensorvergleich` und `B07_als/als/varianten_protokoll` sowie die
  `run_*`-Ordner leeren.
- **Ordner nicht während des Laufs verschieben:** `phase1a` schreibt den Pfad
  der Bodenwolke absolut in `best_dtm_combo.rds`, das `phase1_2` liest. Den
  Ordner deshalb vor dem Start kopieren, nicht zwischen A0 und A1.
- **Aufbau:** `_aufbau/aufbau_kette.py` liest die Originale aus
  `C:\Users\erikh\Documents` und läuft nur auf diesem Rechner. Der fertige
  Ordner braucht ihn nicht. Er ist ein Stand vom 21.10.2026, belegt durch die
  Prüfsummen in `HERKUNFT.csv`; spätere Änderungen an den Originalen kommen
  nicht hinein.
- **Skripte nach einem Lauf ändern:** `aufbau_kette.py --skripte-erneuern --nach-lauf`
  erneuert nur die Skripte (Daten und Ergebnisse bleiben). Danach die
  betroffenen Schritte neu rechnen. So geschehen am 22.10.2026 für die
  Arbeitspunkte: A2 ab Skript 8 neu, dann weiter ab A2P.
- **Erster Lauf (21./22.10.2026):** A0 bis A2 ohne Fehler. Die DTM-Wahl
  (CSF_011 + KNN k15 p1) und die Segmentierung (Li2012 findet 6 von 6
  GNSS-Bäumen) wurden bestätigt. Mit dem neuen DTM sind die Feldfehler auf der
  Kalibrierfläche größer als in der Thesis (Methode B 4,38° → 6,77°,
  Methode A 3,79° → 6,18°, jeweils am gewählten Arbeitspunkt).
