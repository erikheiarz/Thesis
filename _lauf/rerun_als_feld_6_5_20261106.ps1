# Neulauf von Phase 6.5 je ALS-Datensatz nach der Korrektur der Feldzuordnung (06.11.2026).
# Aenderung (Sicherung: _lauf\sicherungen\ALS_feld_6_5_20261106): match_pairs() in allen fuenf
# phase6_5_results_report.R gibt Abstaenden ueber 2 m bei der FELDzuordnung vor solve_LSAP Sperrkosten
# (wie Kapitel 5.2 und study_20261027/summarise.R match_field). UAV-Paare unveraendert.
# Betroffen: tabellen_3m/T5_validierung_uebersicht.csv (Zeilen "Feld") und plots_3m je Datensatz,
# danach Abbildung 27 (_thesis_kette9/plots/abb_als_rmse_referenz.R). Keine ALS-Detektion wird neu gerechnet.
# Zusaetzlich (Schritt 3): Dichtevergleich UAV-SfM ausgeduennt mit den Mindest-Inliern des ALS-Ergebnisses derselben
# Dichte (nur dieser Vergleich), Ausgabe outputs_production/S20261106_UAV_ALS_Dichte_ALSInlier.
#
# Start aus dem Kettenordner:
#   powershell -ExecutionPolicy Bypass -File _lauf\rerun_als_feld_6_5_20261106.ps1
$ErrorActionPreference = "Stop"
$KETTE = Split-Path -Parent $PSScriptRoot
Set-Location (Join-Path $KETTE "project")
$R = (Get-ChildItem "C:\Program Files\R\R-*\bin\Rscript.exe" | Sort-Object FullName | Select-Object -Last 1).FullName
$PROT = Join-Path $KETTE "_lauf\protokolle"
$STAMP = Get-Date -Format "yyyyMMdd_HHmmss"
$LISTE = Join-Path $PROT "RERUN_ALS_FELD_6_5_$STAMP.csv"
"beginn,schritt,rueckgabe,minuten,protokoll" | Out-File $LISTE -Encoding utf8
foreach ($v in "ALS_PROJECT_DIR", "ALS_PROJECT_VAL_DIR", "PROJECT_DIR", "TEILWEISE") { Remove-Item "Env:$v" -ErrorAction SilentlyContinue }

function Lauf([string]$name, [string[]]$arg) {
    $log = Join-Path $PROT ("RERUN_ALS_FELD_6_5_{0}_{1}.log" -f $STAMP, ($name -replace '[^A-Za-z0-9_.-]', '_'))
    $t0 = Get-Date
    Write-Host ("==> {0}" -f $name)
    $ErrorActionPreference = "Continue"
    & $R @arg *> $log
    $rc = $LASTEXITCODE
    $ErrorActionPreference = "Stop"
    $min = [math]::Round(((Get-Date) - $t0).TotalMinutes, 1)
    "{0},{1},{2},{3},{4}" -f $t0.ToString("yyyy-MM-dd HH:mm:ss"), $name, $rc, $min, $log | Out-File $LISTE -Append -Encoding utf8
    Write-Host ("    Rueckgabe {0}, {1} min, Protokoll {2}" -f $rc, $min, $log)
    if ($rc -ne 0) { throw "Abbruch bei $name (Rueckgabe $rc)" }
}

# 0) Bisherige Tabellen archivieren
$ARCH = "outputs_production\B07_als\_vor_feld_6_5_$STAMP"
foreach ($d in "als_2025_G", "als_2023_680", "als_2025_680", "als_2025_R") {
    $src = "outputs_production\B07_als\$d\tabellen_3m"
    if (Test-Path $src) { New-Item -ItemType Directory -Force "$ARCH\$d" | Out-Null; Copy-Item $src "$ARCH\$d" -Recurse }
}
Write-Host "Archiv: $ARCH"

# 1) Phase 6.5 je Datensatz
foreach ($d in "ALS_2025_G", "ALS_2023_680", "ALS_2025_680", "ALS_2025_R") {
    Lauf "$d/phase6_5_results_report.R" @("files_production/$d/phase6_5_results_report.R")
}

# 2) Abbildung 27 neu zeichnen und Feldbaeume des Dichtevergleichs gegen T5 pruefen
Set-Location (Join-Path $KETTE "_thesis_kette9")
Lauf "abb_als_rmse_referenz.R" @("plots/abb_als_rmse_referenz.R")
Set-Location (Join-Path $KETTE "project")
Lauf "feldbaeume_dichte.R" @("files_production/study_20261106_dichte/feldbaeume_dichte.R")

# 3) Dichtevergleich mit den Mindest-Inliern des ALS-Ergebnisses derselben Dichte (nur dieser Vergleich;
#    nutzt die vorhandenen Ausduennungen und Segmentierungen, rechnet nur die Achsen neu)
Lauf "run_uav_ausduennung_als_inlier.R" @("files_production/study_20261106_dichte/run_uav_ausduennung_als_inlier.R")
Lauf "feldbaeume_dichte.R (ALS-Inlier)" @("-e", "DICHTE_BASE <- 'S20261106_UAV_ALS_Dichte_ALSInlier'; source('files_production/study_20261106_dichte/feldbaeume_dichte.R')")
Write-Host "Fertig. Liste: $LISTE"
