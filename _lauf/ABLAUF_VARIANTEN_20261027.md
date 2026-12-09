# Abschlusslauf der Variantenstudie

Die Erweiterung verwendet die vorhandenen, getrennt normalisierten CSF–TIN- und MCC–TIN-Wolken. A0, die Bodenklassifikation und die Normalisierung werden damit nicht erneut gerechnet. Fläche, Feldreferenzen und die nativen A-Fitfunktionen bleiben erhalten. Kleine negative Höhen werden nicht auf null gesetzt.

## Reihenfolge

| Schritt | Aufgabe |
|---|---|
| V_CAL | Vier A-Konfigurationen mit PCA 1 m, 0,35 m und ohne PCA je DTM auf der Kalibrierfläche: 24 Fälle. Geprüfte vorhandene Referenzfits werden übernommen. |
| V_PLAN | Je DTM eine RANSAC-Konfiguration aus der Kalibrierung auswählen. Alle vier Konfigurationen mit PCA 1 m und am Kalibriersieger zusätzlich 0,35 m und ohne PCA übertragen. |
| V_APP | Die zwölf festgelegten Anwendungsfälle nacheinander rechnen. Vollständige, unveränderte Fälle werden bei Wiederaufnahme geprüft übernommen. |
| V_SEL | Feldabdeckung und Fehler auswerten; beste untersuchte A- und B-Varianten je DTM sowie für den Gesamtvergleich bestimmen. |
| V_AB | Vorhandene Methodenvergleichs- und Neigungsauswertungen mit den ausgewählten A-/B-Ergebnissen neu erzeugen. |
| V_MIC | Die ausgewählten B-Läufe je DTM mit ihrem jeweiligen Terrainmodell analysieren und gegenüberstellen. |
| B07 B08 B09 | Die vorhandenen ALS-Experimente mit ihrem eigenen festgelegten Protokoll fortführen. |
| V_K | Methoden-, Ergebnis-, Diskussions- und Anhangkapitel erzeugen und gegen ihre Quellen prüfen; ALS-Kapitel separat erzeugen und prüfen. |

```powershell
Set-Location "C:\Users\erikh\MS_kette_CSF011_KNN_v2"
$pythonExe = "C:\Users\erikh\AppData\Local\Programs\Python\Python313\python.exe"
& $pythonExe -u -X utf8 "_lauf\lauf.py" --pruefen
if ($LASTEXITCODE -ne 0) { throw "Vorprüfung fehlgeschlagen." }
& $pythonExe -u -X utf8 "_lauf\lauf.py" V_CAL V_PLAN V_APP V_SEL V_AB V_MIC B07 B08 B09 V_K
if ($LASTEXITCODE -ne 0) { throw "Lauf angehalten; siehe _lauf\STATUS.csv und das genannte Protokoll." }
```

Keine zweite Instanz parallel starten. Bei Abbruch den betroffenen Schritt mit `--ab` und der Skriptnummer fortsetzen, danach die folgenden Schritte starten. V_APP kann vollständig erneut aufgerufen werden: abgeschlossene Fälle besitzen eigene Eingabe- und Ausgabeprüfsummen. `--weiter` darf eine fehlgeschlagene wissenschaftliche Analyse nicht übergehen.

## Festgelegte A-Konfigurationen

| Kennung | Toleranz | Höhenobergrenze | Mindest-Stammpunkte vor dem Fit |
|---|---:|---:|---:|
| R0 | 0,15 m | 5 m | 50 |
| R1 | 0,15 m | 5 m | 30 |
| R2 | 0,10 m | 5 m | 30 |
| R3 | 0,05 m | 6 m | 50 |

Jede Konfiguration wird in der Kalibrierung mit P1 = 1 m, P035 = 0,35 m und Poff = ohne PCA getestet. Die Lückenregel bleibt 0,5 m, die Stammnähe 0,20 m und der Hauptseed 42. A behält seine quantilbasierten Stammendpunkte. Die Mindest-Stammpunktzahl von A ist nicht der Mindest-Inlierzahl von B gleichzusetzen. R1/R0 prüft die Punktzahl, R2/R1 die Toleranz. R3 verändert Toleranz und Höhenobergrenze gemeinsam.

## Auswahl und Grenzen

Zuerst zählt die größte Anzahl auswertbarer Feldbäume in 0–1 m. Unter gleich gut abdeckenden Varianten werden RMSE und danach MAE auf denselben tatsächlich zugeordneten Feldbaum-IDs verglichen. Nur bei numerischem Gleichstand entscheidet die Achsenzahl. Weniger als zwei gemeinsame Feldreferenzen verhindern eine automatische Auswahl. Kandidatenzahlen belegen keine vollständige oder richtige Detektion aller Bestandsbäume.

Die vorhandenen B-Varianten werden unverändert ausgewertet. Nach dem bisherigen Ergebnisstand gewinnen je DTM 0,20–5 m, Toleranz 0,10 m und 50 Inlier. Die Auswahl wird aus den Dateien erneut geprüft. Die frühere CSF-Variante mit 80 Inliern bleibt eine Referenz; sie ersetzt nicht den Vergleich CSF–TIN/MCC–TIN.

Vor Mikrorelief prüft die Kette, ob B gegenüber dem jeweils ausgewählten A bei mindestens gleicher Feldabdeckung einen höchstens gleich großen gemeinsamen Feld-RMSE besitzt. Das ist eine beschreibende Auswahlregel, kein Signifikanz- oder Äquivalenztest. Wenn sie nicht erfüllt ist, hält V_MIC für eine fachliche Entscheidung an. Ein besseres Abschneiden von B wird nicht vorweggenommen.

Die wenigen Feldbäume werden für Auswahl und Bewertung wiederverwendet. Die Ergebnisse sind deshalb keine unabhängige Validierung. Unterschiede zwischen Kalibrier- und Anwendungsfläche werden als Übertragungsbefund berichtet; ein isolierter ursächlicher Effekt der Flächengröße wird nicht behauptet. Der DTM-Vergleich verändert den gesamten Vorverarbeitungsschritt und isoliert nicht die Bodenpunktzahl als Ursache.

## Ergebnisse und Kapitel

Neue Auswertungen liegen unter `project/outputs_production/S20261027_Varianten/`: A-Fits in `A`, Tabellen und Auswahl in `comparison`, nachgelagerte A/B-Auswertungen in `B04` und `B05`, Mikrorelief in `microrelief` und `microrelief_comparison`.

Die Kapitel liegen in datierten Unterordnern von `chapters`, die ALS-Kapitel unter `ALS_chapters`. `chapters/latest.csv` und `latest.json` verweisen auf die aktuellen Fassungen. Abgabe- und Arbeitsfassung werden getrennt erzeugt; die Arbeitsfassung enthält Quellenprüfsummen. Alte Kapitel und `Master_thesis_outline.docx` werden nicht geändert. Geprüfte Eingabedateien, Ergebnisdateien und Fitparameter werden protokolliert.

Die bestehende Gliederung kann bleiben: Gelände in 6.1, Kalibrierung in 6.2, Anwendung in 6.3, Methodenvergleich in 6.4 und Mikrorelief in 6.5. Ausführliche Varianten- und PCA-Tabellen gehören in den Anhang. Das Subsampling-Experiment und die ALS-Experimente behalten ihre eigenen Referenzprotokolle; sie werden nicht als Wiederholung der neu gewählten UAV-Anwendungskonfiguration dargestellt. Diskussion und Fazit müssen anhand der tatsächlichen Ergebnisse aktualisiert werden.

Die technischen Prüfungen ersetzen den vollständigen Lauf mit den Messdaten nicht. Die endgültige Parameterauswahl und die neuen wissenschaftlichen Zahlen stehen erst nach diesem Lauf fest.

Die historischen B-Arbeitspunkt- und Toleranzdiagnosen bleiben kontrollierte Vergleiche unter CSF–TIN. Ihre Haupt- und Kontrollläufe werden nicht mit dem neu ausgewählten MCC-Lauf vermischt; die neuen Hauptverteilungen und der A/B-Vergleich verwenden dagegen die ausgewählten Workflows.
