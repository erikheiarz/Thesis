# Neulauf der ALS-Kette mit methodenspezifischen UAV-Referenzen (04.11.2026).
# Aenderung (Sicherung: _lauf\sicherungen\ALS_referenz_20261104):
#   ALS-Methode A gegen UAV-Methode A  (S20261027_Varianten/A/MCC/R3_P035, MCC-TIN, R3, PCA 0,35 m)
#   ALS-Methode B gegen UAV-Methode B  (B03_detektion/stem_only_tol010_min50, CSF-TIN, A50)
#   gemeinsamer Ausschnitt = Bbox der B-Referenz (138 x 127 m, + 5 m Rand); vorher K-Lauf (stem_only) fuer beide.
#   Geaendert: ALS*/config_als.R, phase6_3a, phase6_3b, phase6_4; ALS/phase6_7_gesamtvergleich.R;
#              cross_sensor/phase7_4_als_zone_evaluation.R; make_h2_publication.R (Abb. 28).
# Neu gerechnet, weil der Ausschnitt sich aendert: 6.1 und 6.2 je Datensatz, danach 6.3a (ohne
# Segmentierervergleich), 6.3b, 6.4, 6.5, dann 6.7, 6.7b, Zonenvergleich 7.4, B08, B09 und Abb. 27.
# NICHT neu gerechnet (nicht berichtet): Ausgangswolke ALS/, 6.3a0, 6.8, Variantenlaeufe.
#
# Start aus dem Kettenordner:
#   powershell -ExecutionPolicy Bypass -File _lauf\rerun_als_referenz_20261104.ps1
$ErrorActionPreference = "Stop"
$KETTE = Split-Path -Parent $PSScriptRoot
Set-Location (Join-Path $KETTE "project")
$R = (Get-ChildItem "C:\Program Files\R\R-*\bin\Rscript.exe" | Sort-Object FullName | Select-Object -Last 1).FullName
$PROT = Join-Path $KETTE "_lauf\protokolle"
$STAMP = Get-Date -Format "yyyyMMdd_HHmmss"
$LISTE = Join-Path $PROT "RERUN_ALS_REFERENZ_$STAMP.csv"
"beginn,schritt,rueckgabe,minuten,protokoll" | Out-File $LISTE -Encoding utf8
foreach ($v in "ALS_PROJECT_DIR", "ALS_PROJECT_VAL_DIR", "PROJECT_DIR", "TEILWEISE") { Remove-Item "Env:$v" -ErrorAction SilentlyContinue }

function Lauf([string]$name, [string[]]$arg) {
    $log = Join-Path $PROT ("RERUN_ALS_REFERENZ_{0}_{1}.log" -f $STAMP, ($name -replace '[^A-Za-z0-9_.-]', '_'))
    $t0 = Get-Date
    Write-Host ("==> {0}" -f $name)
    $ErrorActionPreference = "Continue"     # R-Meldungen auf stderr nicht als Abbruch werten
    & $R @arg *> $log
    $rc = $LASTEXITCODE
    $ErrorActionPreference = "Stop"
    $min = [math]::Round(((Get-Date) - $t0).TotalMinutes, 1)
    "{0},{1},{2},{3},{4}" -f $t0.ToString("yyyy-MM-dd HH:mm:ss"), $name, $rc, $min, $log | Out-File $LISTE -Append -Encoding utf8
    Write-Host ("    Rueckgabe {0}, {1} min, Protokoll {2}" -f $rc, $min, $log)
    if ($rc -ne 0) { throw "Abbruch bei $name (Rueckgabe $rc)" }
}

# 0) Bisherigen Stand (Tabellen, keine Punktwolken/Raster) archivieren
$ARCH = "outputs_production\B07_als\_vor_referenz_$STAMP"
foreach ($d in "als_2025_G", "als_2023_680", "als_2025_680", "als_2025_R") {
    $src = "outputs_production\B07_als\$d"
    $basis = (Resolve-Path $src).Path
    Get-ChildItem $src -Recurse -Include *.csv, *.rds | ForEach-Object {
        $rel  = $_.FullName.Substring($basis.Length + 1)
        $ziel = Join-Path $ARCH (Join-Path $d $rel)
        New-Item -ItemType Directory -Force (Split-Path $ziel) | Out-Null
        Copy-Item $_.FullName $ziel
    }
}
$B09 = "outputs_production\B09_als_kapitel_6.7_6.8\ALS_RESULTS\02_results"
if (Test-Path $B09) { Copy-Item $B09 (Join-Path $ARCH "B09_02_results") -Recurse }
Write-Host "Archiv: $ARCH"

# 1) Je Datensatz: Ausschnitt/DTM, Normalisierung, Methode A, Methode B, Vergleich, Bericht
foreach ($d in "ALS_2025_G", "ALS_2023_680", "ALS_2025_680", "ALS_2025_R") {
    Lauf "$d/phase6_1_dtm.R" @("files_production/$d/phase6_1_dtm.R")
    Lauf "$d/phase6_2_normalize_chm.R" @("files_production/$d/phase6_2_normalize_chm.R")
    Lauf "$d/phase6_3a_segmentation_ransac.R" @("-e", "RUN_SEG_COMPARISON <- FALSE; source('files_production/$d/phase6_3a_segmentation_ransac.R')")
    foreach ($s in "phase6_3b_stemonly_tiled_ransac.R", "phase6_4_compare_validate.R", "phase6_5_results_report.R") {
        Lauf "$d/$s" @("files_production/$d/$s")
    }
}

# 2) Gesamtvergleich (Tabellen 22, 23) und Sensorvergleich (Eingabe fuer make_h2_publication.R)
foreach ($s in "phase6_7_gesamtvergleich.R", "phase6_7b_sensor_vergleich.R") {
    Lauf "ALS/$s" @("files_production/ALS/$s")
}

# 3) Zonenvergleich (unterster Meter): fester Ausgabeordner muss frei sein -> bisherigen Stand archivieren
$ZV = "outputs_production\B07_als\als\zonenvergleich_lauf_kette_varianten_alle"
if (Test-Path $ZV) { Move-Item $ZV ("{0}_vor_referenz_{1}" -f $ZV, $STAMP) }
Lauf "phase7_4_als_zone_evaluation.R" @("-e", "LAUF_NAME <- 'zonenvergleich_lauf_kette_varianten_alle'; source('files_production/cross_sensor/phase7_4_als_zone_evaluation.R')")

# 4) B08 (Bodenpunkte, Tabelle 24) und B09 (Abbildungen 26, 28, 29; Tabellen nach B09) ueber lauf.py
Set-Location $KETTE
$ErrorActionPreference = "Continue"
python _lauf/lauf.py B08
if ($LASTEXITCODE -ne 0) { throw "Abbruch in B08" }
python _lauf/lauf.py B09
if ($LASTEXITCODE -ne 0) { throw "Abbruch in B09" }

# 5) Abb. 27 neu zeichnen
Set-Location (Join-Path $KETTE "_thesis_kette9")
& $R "plots/abb_als_rmse_referenz.R"
if ($LASTEXITCODE -ne 0) { throw "Abbruch bei abb_als_rmse_referenz.R" }
Write-Host "Fertig. Uebersicht: $LISTE"
