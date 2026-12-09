# Studie vom 27 Oktober 2026

Diese Ergänzung verwendet die abgeschlossenen A0-, A1-, A2- und A2S-Ergebnisse.
Die bisherige Thesis und frühere Word-Kapitel werden nicht geändert.

## Feste Varianten

| Variante | Vorverarbeitung | Höhenfenster | Toleranz | Mindestzahl | Verwendung |
|---|---|---|---|---|---|
| A | MCC–TIN | bis 5 m, bisherige Stammwahl | 0,15 m | 50 Stammpunkte vor dem Fit | gewählter A-Workflow |
| B K | CSF–TIN und MCC–TIN | 0,10–6 m | 0,10 m | 50 Inlier | Übertragung der bisherigen Kalibrierkonfiguration |
| B A50 | CSF–TIN und MCC–TIN | 0,20–5 m | 0,10 m | 50 Inlier | CSF: Anwendung und Mikrorelief; MCC: Gegenprobe |
| B A80 | CSF–TIN | 0,20–5 m | 0,10 m | 80 Inlier | Mikrorelief-Gegenprobe |

Die 50 Stammpunkte von A und die 50 Inlier von B sind verschiedene Kriterien.
Die CSF-Anwendungsläufe werden wiederverwendet: A50 mit 1.450 und A80 mit
880 Stammkandidaten, jeweils fünf auswertbare Feldbäume und 8,63° RMSE im
untersten Meter. Die neuen MCC-Anwendungsergebnisse stehen erst nach dem Lauf fest.

## Reihenfolge

1. **S0** erzeugt MCC–TIN aus der gespeicherten A0-Bodenmaske. Die Rohwolke
   und ihre Ausdehnung bleiben gleich. Das Raster wird gegen das MCC-Kalibrier-DTM
   geprüft. Danach folgen die bestehende Normalisierung und Li2012-Segmentierung.
   MCC wird nicht erneut klassifiziert. Kleine negative Höhen bleiben erhalten.
2. **S1A** verwendet den bestehenden A-Anwendungsfit auf der CSF- und
   MCC-Kalibrierwolke sowie der MCC-Anwendungswolke: gleicher PCA-Filter,
   gleiche Parameter, Seeds und 0,5-m-Kontinuitätsregel. Diese Kalibrierprüfung
   bleibt von den früheren A2/A2S-Gittern mit anderer Kontinuitätsanforderung getrennt.
   Sie ist keine erneute vollständige Optimierung des A-Gitters.
3. **S1B** rechnet ausschließlich die zwei zusätzlichen MCC-Anwendungsvarianten K
   und A50 mit den bestehenden B-Detektionsfunktionen.
4. **S2** berichtet Kandidatenzahl und Feldbaumabdeckung getrennt von RMSE,
   Bias und MAE. Direkte Genauigkeitsvergleiche verwenden identische Feldbaum-IDs
   mit endlichen Werten in derselben Höhenzone. Unter zwei Paaren bleibt die
   Fehlerkennzahl leer. Feldzuordnungen werden gegen die nativen B-Dateien geprüft.
5. **B04/B05** erzeugen Methodenvergleich und Anwendungsdarstellungen für die
   gewählten Workflows. Das 2×2-Gitter enthält weiterhin vier verschiedene
   CSF-Läufe; es ersetzt den 80-Inlier-Lauf nicht durch den 50-Inlier-Lauf.
6. **B06** führt die bestehende Mikrorelief-Analyse getrennt für A50 und A80 aus.
   Beide verwenden dasselbe CSF-DTM und dieselben Statistikparameter. Jede Variante
   erhält ihre eigene Feldzuordnung, Terraintabelle und Fallzahlprüfung. Gemeinsame
   Stämme werden räumlich als gegenseitig nächste Nachbarn innerhalb 0,5 m
   bestimmt. Ihre Neigungen werden zusätzlich mit denselben Terrainwerten verglichen.
7. **B07/B08/B09** führen die bisherigen ALS- und Sensoranalysen weiter. Ihre
   UAV-Referenz ist jetzt der gewählte B-A50-Lauf. Die ALS-Verfahren werden
   durch diese Ergänzung nicht geändert.
8. **B02K/A2K/B04K/M5K/B05K/B06K/SD/B09K/B10K** erzeugen die zugehörigen
   Methoden-, Ergebnis- und Diskussionskapitel. SD ist die neue Diskussion zur
   Vorverarbeitung und Parameterübertragung. Das Dichteexperiment A3 bleibt ein
   gesondert gekennzeichnetes CSF-Kalibrierexperiment.

## Start in PowerShell

Die abgeschlossenen frühen Schritte A0 bis A3 und B03 müssen für diese Ergänzung
nicht erneut gerechnet werden. Geänderte Referenzdateien führen bewusst zum
Abbruch statt zur unbemerkten Mischung verschiedener Stände.

```powershell
Set-Location "C:\Users\erikh\MS_kette_CSF011_KNN_v2"
& "C:\Users\erikh\AppData\Local\Programs\Python\Python313\python.exe" -u -X utf8 "_lauf\lauf.py" S0 S1A S1B S2 B04 B05 B06 B07 B08 B09 B02K A2K B04K M5K B05K B06K SD B09K B10K
```

Bei einem Fehler hält der vorhandene Starter an. Fortsetzung innerhalb eines
Schritts: `python -u -X utf8 _lauf/lauf.py S1A --ab 2`, anschließend die noch
ausstehenden Schritte. Geprüfte vollständige S0/S1A/S1B/B06-Ergebnisse werden
wiederverwendet, wenn Eingabe- und Ausgabeprüfsummen unverändert sind.

## Dateien und wissenschaftliche Einordnung

- Neue wissenschaftliche UAV-Ausgaben: `project/outputs_production/S20261027/`.
- Kapitel: `S20261027/chapters/latest.csv`; ältere Fassungen bleiben in datierten
  Unterordnern. ALS-Kapitel: `S20261027/ALS_chapters/latest.json`.
- Varianten und Zuordnungen: `comparison/case_definitions.csv`, `field_pairs.csv`,
  `field_metrics.csv` und die Quellenmanifeste.
- Mikrorelief-Läufe: `microrelief/run_index.csv`; Vergleich:
  `microrelief_comparison/` einschließlich tatsächlicher Analysefallzahlen.
- Laufprotokolle, Paketversionen und Fehler bleiben unter `_lauf/`.

Die Wahl auf der Anwendungsfläche ist nachträglich. Die gleichen wenigen
Feldbäume bilden keine unabhängige Validierung. Unterschiedliche Ergebnisse
belegen eine Abhängigkeit vom Verarbeitungszusammenhang; Flächengröße, Nachbarschaft,
Kachelung und Seed-Verwendung werden nicht einzeln als Ursache isoliert.
Ein höherer Bodenanteil allein belegt keine höhere Detektionsgenauigkeit.
Die zentrierte GNSS-Abweichung und der rohe Höhenversatz werden getrennt berichtet.

Die Struktur folgt den Kriterien des Bewertungsbogens: begründete und
reproduzierbare Methoden, vollständige Ergebnisse, getrennte Interpretation und
kritische Diskussion. Sie ersetzt keine inhaltliche Prüfung der neuen Ergebnisse
und keine abschließende Bewertung der gesamten Thesis.
