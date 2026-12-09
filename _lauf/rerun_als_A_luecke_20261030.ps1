# Neulauf der ALS-Schritte, die von der Lueckenregel fuer Methode A betroffen sind (30.10.2026).
# Aenderung: phase6_3a_segmentation_ransac.R (ALS, ALS_2025_G, ALS_2023_680, ALS_2025_680, ALS_2025_R)
#            verwirft Achsen, deren Inlier eine senkrechte Luecke > max_inlier_z_gap (0.5 m) haben.
# Nicht betroffen und NICHT neu gerechnet: DTM/Normalisierung (6.1, 6.2), Methode B (6.3b), B08.
# Optional ($MitGitter): die Segmentierer-Vorauswahl 6.3a0 (je Datensatz ~3.5 h, nur fuer das
# Methodenkapitel; 2025 R ist dort nicht schaetzbar und wird ausgelassen).
#
# Start aus dem Kettenordner:
#   powershell -ExecutionPolicy Bypass -File _lauf\rerun_als_A_luecke_20261030.ps1
param([switch]$MitGitter)
$ErrorActionPreference = "Stop"
$KETTE = Split-Path -Parent $PSScriptRoot
Set-Location (Join-Path $KETTE "project")
$R = (Get-ChildItem "C:\Program Files\R\R-*\bin\Rscript.exe" | Sort-Object FullName | Select-Object -Last 1).FullName
$PROT = Join-Path $KETTE "_lauf\protokolle"
$STAMP = Get-Date -Format "yyyyMMdd_HHmmss"
$LISTE = Join-Path $PROT "RERUN_A_LUECKE_$STAMP.csv"
"beginn,schritt,rueckgabe,minuten,protokoll" | Out-File $LISTE -Encoding utf8
foreach ($v in "ALS_PROJECT_DIR", "ALS_PROJECT_VAL_DIR", "PROJECT_DIR", "TEILWEISE") { Remove-Item "Env:$v" -ErrorAction SilentlyContinue }

function Lauf([string]$name, [string[]]$arg) {
    $log = Join-Path $PROT ("RERUN_A_LUECKE_{0}_{1}.log" -f $STAMP, ($name -replace '[^A-Za-z0-9_.-]', '_'))
    $t0 = Get-Date
    Write-Host ("==> {0}" -f $name)
    # Windows PowerShell 5.1 macht R-Meldungen auf stderr sonst zu abbrechenden Fehlern
    $ErrorActionPreference = "Continue"
    & $R @arg *> $log
    $rc = $LASTEXITCODE
    $ErrorActionPreference = "Stop"
    $min = [math]::Round(((Get-Date) - $t0).TotalMinutes, 1)
    "{0},{1},{2},{3},{4}" -f $t0.ToString("yyyy-MM-dd HH:mm:ss"), $name, $rc, $min, $log | Out-File $LISTE -Append -Encoding utf8
    Write-Host ("    Rueckgabe {0}, {1} min, Protokoll {2}" -f $rc, $min, $log)
    if ($rc -ne 0) { throw "Abbruch bei $name (Rueckgabe $rc)" }
}

# 1) Je Datensatz: Methode A neu, danach Vergleich/Validierung und Bericht (lesen A und B)
foreach ($d in "ALS", "ALS_2025_G", "ALS_2023_680", "ALS_2025_680", "ALS_2025_R") {
    if ($MitGitter -and $d -ne "ALS_2025_R") { Lauf "$d/phase6_3a0_segmentation_grid.R" @("files_production/$d/phase6_3a0_segmentation_grid.R") }
    foreach ($s in "phase6_3a_segmentation_ransac.R", "phase6_4_compare_validate.R", "phase6_5_results_report.R") {
        Lauf "$d/$s" @("files_production/$d/$s")
    }
}
if ($MitGitter) {
    Lauf "ALS/phase6_3a0_segmentation_grid.R (Kalibrierwolke)" @("-e", "AREA_LAS <- '../project_val/outputs/A1_vorverarbeitung/data/nlas/nlas.laz'; source('files_production/ALS/phase6_3a0_segmentation_grid.R')")
}

# 2) Gesamtvergleich, Sensorvergleich, Stabilitaet
foreach ($s in "phase6_7_gesamtvergleich.R", "phase6_7b_sensor_vergleich.R", "phase6_8_stabilitaet.R") {
    Lauf "ALS/$s" @("files_production/ALS/$s")
}

# 3) Varianten (Zone 0-1 m, PCA): A-Varianten werden wegen des geaenderten Skripts neu gerechnet,
#    B-Varianten bleiben (unveraenderte Eingaben -> uebersprungen)
Lauf "run_als_varianten.R" @("-e", "STARTEN <- TRUE; OHNE_NCUT <- TRUE; source('files_production/cross_sensor/run_als_varianten.R')")

# 4) Zonenvergleich: fester Ausgabeordner muss frei sein -> bisherigen Stand archivieren
$ZV = "outputs_production\B07_als\als\zonenvergleich_lauf_kette_varianten_alle"
if (Test-Path $ZV) { Move-Item $ZV ("{0}_vor_luecke_{1}" -f $ZV, $STAMP) }
Lauf "phase7_4_als_zone_evaluation.R" @("-e", "LAUF_NAME <- 'zonenvergleich_lauf_kette_varianten_alle'; source('files_production/cross_sensor/phase7_4_als_zone_evaluation.R')")

# 5) B09: Hoehenbezug, H2-Abbildungen und -Tabellen, 3D-Abbildung, ALS-Abbildungen (ueber lauf.py, protokolliert in STATUS.csv)
Set-Location $KETTE
$ErrorActionPreference = "Continue"
python _lauf/lauf.py B09
if ($LASTEXITCODE -ne 0) { throw "Abbruch in B09" }
Write-Host "Fertig. Uebersicht: $LISTE"
