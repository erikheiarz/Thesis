# Stem tilt from UAV-SfM and ALS point clouds in a permafrost-affected boreal forest

Processing chain of the Master's thesis

> Heiarz, E. (2026): *Three-dimensional derivation from airborne laserscanning and UAV-SfM point clouds for permafrost feature and disturbed forest assessment: A remote sensing based investigation of leaning trees in boreal forest.* Master's thesis, Department of Geography and Regional Science, University of Graz.

This repository contains the R and Python scripts that compute the results reported in the thesis and its appendices. It does not contain point clouds, field data, intermediate products or the scripts that lay out figures and write the text of the chapters.

## Scope of the analysis

The study examines leaning black spruce stems in a hummocky permafrost landscape near Inuvik, Northwest Territories, Canada (plot EN23-766, about 68.05° N, 133.50° W). Stem axes and their tilt are derived from a UAV-SfM point cloud (survey of 26 July 2023) and transferred to four airborne laser scanning (ALS) datasets of the PERMAX campaigns 2023 and 2025. Five stems with tilt measured in the field, six GNSS ground points and three corners of a ground control pyramid serve as reference.

The chain addresses three research questions.

1. **RQ1, UAV-SfM.** How accurately can stem tilt be reconstructed, and does prior individual-tree segmentation improve detection and tilt estimation? Two methods are compared.
   - *Method A (pre-segmented).* Li et al. (2012) segmentation in `lidR`, a PCA-based stem filter, and one RANSAC line per crown segment.
   - *Method B (segmentation-free).* RANSAC lines fitted directly to the height-normalised point cloud after ground removal.

   Both methods are calibrated on a 282 m² calibration area against the field-measured stems and then applied to the application area of about 1.6 ha.
2. **RQ2, ALS transfer.** How do detection and tilt change when the workflow is applied to ALS data of 10.1 to 118.2 points per m²? The UAV-SfM cloud is thinned to the same densities to separate the effect of point density from that of the sensor.
3. **RQ3, microtopography.** Is stem tilt associated with the microtopographic position of a stem (topographic position index, slope and related terrain metrics at several scales)?

Two further analyses support the main results. A subsampling experiment tests the sensitivity of both methods to point density and to their parameters (one-at-a-time analysis). A ground point comparison relates detection to the ground coverage of each sensor.

## Repository structure

```
ABLAUF.md                  Description of the chain, step order and changes (German)
_lauf/                     Runner and protocol scripts
  lauf.py                  Main runner: one process per script, logs status and outputs
  ABLAUF_STUDIE_*.md       Description of the study steps S0-S2 (German)
  ABLAUF_VARIANTEN_*.md    Description of the variant steps V_* (German)
  kalibrierung_weiter.py   Runner for the Dalponte comparison, subsampling and ALS steps
  dalponte_anwendung.py    Runner for the Dalponte runs on the application area
  rerun_als_*.ps1          Documented reruns of the ALS steps (30.10., 04.11., 06.11.2026)
  pakete_installieren.R    Installs the required R packages
  parameter_grid/          Parameter grid engine used by the RANSAC scripts
project_val/files/         Calibration area: terrain model selection, segmentation,
                           parameter grids, subsampling
project/files_production/  Application area: terrain model, detection runs, variants,
                           microrelief, density experiments, ALS and sensor comparison
```

## Scripts behind the reported results

Paths are given relative to `project/files_production/` (application area) or `project_val/files/` (calibration area).

| Thesis section | Scripts |
|---|---|
| 5.3, 6.1 and A1 · Terrain model selection and quality | `phase1a_dtm_ganzflaeche.R` (val), `phase1_dtm.R`, `phase1b_dtm_evaluation.R`, `pruefe_dtm_wahl.R`, `dtm_rezept.R`, `chapter_terrain/terrain_quality_stats.R`, `study_20261027/prepare_mcc.R` (MCC–TIN cloud) |
| 5.3 · Height normalisation and segmentation | `phase2_preprocessing.R`, `phase1_2_preprocessing.R` (val), `phase2b_segmentation_quality.R` (val), `pruefe_segmentierung.R` (val) |
| 6.2 and A2 · Calibration of Method B, parameter grid | `tree_tilt_RANSAC_Cylinder_val.R`, `reconstruct_li2012_field_matching.R`, `phase2d_stem_only_ransac.R`, `calibration_chapter/grid_presegmented_aligned.R`, `calibration_chapter/rerun_segfree_at_grid_optimum.R`, `calibration_chapter/make_optimum_stats.R` (all val) |
| 5.4 and 6.2 · Selection rule for the working points | `arbeitspunkt_regel.R`, `setze_arbeitspunkte.R`, `pruefe_arbeitspunkte.R` |
| 6.2 and A2 · Calibration of Method A, RANSAC configurations R0 to R3 and PCA filter | `study_20261027/run_a_variant.R`, `phase3_tilt.R`, `study_20261027/variants.R`, `study_20261027/plan.R`, `study_20261027/analyse_a_variants.R`, `study_20261027/select_variant.R` |
| 6.2 and A2 · Li2012 against Dalponte2016 | `study_20261028/run_dalponte_calibration.R`, `study_20261028/common.R` |
| 6.3, 6.4, A3 and A4 · Both methods on the application area | `phase2d_*.R`, `study_20261027/run_b.R`, `study_20261027/run_a.R`, `study_20261027/plan_application_variants.R`, `study_20261027/run_a_application_variants.R`, `phase3_tilt_gridoptimum.R`, `study_20261027/summarise.R`, `chapter_63/field_rmse_gridoptimum.R`, `chapter_63/extract_crown_centroids.R`, `chapter_63/tile_pattern_test.R`, `chapter_63/min_inliers_two_tolerances.R`, `chapter_63/parameter_grid_statistics.R`, `make_rejection_reasons.R` |
| A4 · Dalponte2016 on the application area | `study_20261028/run_dalponte_application.R`, `study_20261028/run_dalponte_application_case.R`, `study_20261028/run_a_variant_dalponte.R`, `study_20261028/run_dalponte_application_best.R` |
| 5.5, 6.5 and A5 · Microtopography and stem tilt | `study_20261027/run_microrelief_dtm.R`, `study_20261027/compare_microrelief_dtm.R`, `rq3_microrelief/*.R` |
| 5.6, 6.6 and A6 · Subsampling and one-at-a-time sensitivity | `run_phase5_kalibrierflaeche.R` (val), `phase5_subsampling_clean_en.R` (val), `phase5_oat_presegmented.R` (val), `study_20261028/run_subsampling_calibration.R`, `study_20261028/prepare_li2012_subsampling.R` |
| 5.7, 6.7 and A7 · ALS terrain models, detection and parameter grids | `ALS*/config_als.R`, `ALS*/phase6_1_dtm.R` to `ALS*/phase6_5_results_report.R`, `ALS/phase6_7_gesamtvergleich.R`, `ALS/phase6_7b_sensor_vergleich.R` |
| 5.7 and 6.7 · UAV-SfM thinned to the ALS densities | `study_20261106_dichte/run_uav_ausduennung_als.R`, `study_20261106_dichte/run_uav_ausduennung_als_inlier.R`, `study_20261106_dichte/feldbaeume_dichte.R` |
| 5.7 and 6.7 · Ground points of UAV-SfM and ALS | `cross_sensor/phase7_0_dtm_multires.R`, `cross_sensor/phase7_1_ground_comparison.R` |

These scripts compute the detections, axes, tilts, matches and error statistics on which the figures and tables are based. Figures, Word tables and some descriptive summaries (tilt distributions by height zone and class, circular statistics) were produced from these outputs by separate scripts that are not part of this repository.

## Software

The results were computed on Windows 11 with

- R 4.6.1 with `lidR` 4.3.3, `terra` 1.9.50, `sf` 1.1.3, `dplyr` 1.2.1, `tidyr` 1.3.2, `data.table` 1.18.6.1, `clue` 0.3.68, `RANSAC` 0.1.0, `future` 1.80.0, `future.apply` 1.21.0, `ggplot2` 4.0.3, `patchwork` 1.3.2, `rgl` 1.3.36, `readxl` 1.6.0 and `EBImage` 4.54.0 (Bioconductor),
- Python 3.13 (standard library only for the runners).

`Rscript` stands for the `Rscript.exe` of the installed R version, for example `C:\Program Files\R\R-4.6.1\bin\Rscript.exe`. `lauf.py` uses the most recent R version under `C:\Program Files\R`. Missing R packages are installed with

```
Rscript _lauf/pakete_installieren.R
```

The random seed is fixed at 42 wherever sampling is involved.

## Input data

The input data are not included in this repository. The scripts expect them in the following layout.

```
project/data/raw_las/        UAV-SfM point cloud of plot EN23-766 (LAZ/COPC)
project/data/GNSS/DT_s1/     GNSS points and field measurements of plot S1
project/data/GNSS/DT_s2/     GNSS points and field measurements of plot S2, clipped clouds
project/data/GNSS/pyramids/  Corners of the ground control pyramids
project/data/ALS/2023/       ALS 2023, Riegl 680, full waveform
project/data/ALS/2025/G/     ALS 2025, sensor G
project/data/ALS/2025/680/   ALS 2025, Riegl 680
project/data/ALS/2025/R/     ALS 2025, sensor R
project_val/data/            Calibration area (UAV-SfM clip and GNSS data, same structure)
```

## Running the chain

1. Clone the repository into a folder named `MS_kette_CSF011_KNN_v2`. The configuration files (`config_production.R`, `config.R`) stop if the working directory is not `.../MS_kette_CSF011_KNN_v2/project` or `.../MS_kette_CSF011_KNN_v2/project_val`.

   ```
   git clone <repository URL> MS_kette_CSF011_KNN_v2
   ```

2. Copy the input data into `project/data/` and `project_val/data/`.
3. Start the steps from the chain folder in the order used for the thesis. Each script runs in its own R process, from `project_val/` for the calibration area and from `project/` for the application area.

   ```
   python _lauf/lauf.py --liste
   python _lauf/lauf.py --weiter A0 B01 B00 A1 A2 A2W A2R A2P A3
   python _lauf/lauf.py --weiter B02 B03 S0 S1A S1B S2
   python _lauf/lauf.py --weiter V_CAL V_PLAN V_APP V_SEL V_AB V_MIC
   ```

### High-level processing order

The main analysis follows this dependency order:

1. **A0 → B01 → B00:** Select a terrain-model recipe, apply it to the full area, and cross-check the selection.
2. **A1 → A2:** Prepare and assess the calibration area, then calibrate both stem-detection methods and their parameters.
3. **A2W → A2R → A2P:** Select working parameter sets from the calibration results, run the working-point analyses, and verify that the application runs use those settings.
4. **A3:** Test sensitivity to point subsampling and parameter changes.
5. **B02 → B03 → B04 → B05 → B06:** Evaluate the terrain model, detect stems across the application area, compare methods, analyse stem tilt, and assess microtopography.
6. **B07 → B08 → B09:** Process the ALS datasets, compare UAV and ALS ground products, and prepare the ALS chapter results.

The order matters: the terrain-model choice precedes its application; calibration determines the working points before the application-area runs. Chapter-generation steps (`…K`) are supplementary to the corresponding analyses.

4. The supplementary studies are started from `project/`.

   ```
   Rscript files_production/study_20261028/run_dalponte_calibration.R
   Rscript files_production/study_20261028/run_subsampling_calibration.R
   Rscript files_production/study_20261028/run_dalponte_application.R
   Rscript files_production/study_20261028/run_dalponte_application_best.R
   ```

5. The ALS datasets are processed in two parts. `lauf.py` first runs step B07 once for all datasets. The ALS steps were then rerun after corrections to the workflow, namely the vertical gap rule for Method A, the method-specific UAV-SfM references and the field matching. These corrections are contained in the scripts of this repository. The final state of the thesis is therefore obtained by the following calls from `project/` (PowerShell). The runners `_lauf/rerun_als_*.ps1` document the original reruns.

   ```
   python _lauf/lauf.py --weiter B07
   cd project
   foreach ($d in "ALS_2025_G", "ALS_2023_680", "ALS_2025_680", "ALS_2025_R") {
     Rscript files_production/$d/phase6_1_dtm.R
     Rscript files_production/$d/phase6_2_normalize_chm.R
     Rscript -e "RUN_SEG_COMPARISON <- FALSE; source('files_production/$d/phase6_3a_segmentation_ransac.R')"
     Rscript files_production/$d/phase6_3b_stemonly_tiled_ransac.R
     Rscript files_production/$d/phase6_4_compare_validate.R
     Rscript files_production/$d/phase6_5_results_report.R
   }
   Rscript files_production/ALS/phase6_7_gesamtvergleich.R
   Rscript files_production/ALS/phase6_7b_sensor_vergleich.R
   cd ..
   python _lauf/lauf.py B08
   ```

6. The density experiment thins the UAV-SfM cloud to the density of each ALS dataset. The second run keeps the thinned clouds and segmentations of the first run and uses the minimum inlier counts of the ALS result of the same density. It is the one reported in the thesis. All calls are made from `project/`.

   ```
   Rscript files_production/study_20261106_dichte/run_uav_ausduennung_als.R
   Rscript files_production/study_20261106_dichte/feldbaeume_dichte.R
   Rscript files_production/study_20261106_dichte/run_uav_ausduennung_als_inlier.R
   Rscript -e "DICHTE_BASE <- 'S20261106_UAV_ALS_Dichte_ALSInlier'; source('files_production/study_20261106_dichte/feldbaeume_dichte.R')"
   ```

Outputs are written to `project_val/outputs/<step>` and `project/outputs_production/<step>`. Every call is logged with its return code and duration in `_lauf/STATUS.csv`, every output file with its SHA-256 checksum in `_lauf/AUSGABEN.csv`, and the versions of R and the packages in `_lauf/UMGEBUNG.txt`.

### Notes on reproduction

- `lauf.py`, `kalibrierung_weiter.py`, `dalponte_anwendung.py` and the `rerun_als_*.ps1` runners also call scripts that are not part of this repository. These are the chapter and figure generators and checks without results in the thesis. Such calls fail with a missing-file error. With `--weiter`, `lauf.py` continues after the error. After each run, the failed calls in `_lauf/STATUS.csv` should be checked, and only calls to missing scripts are expected there. The other runners stop at the first missing script, which is why the steps above call the R scripts directly.
- `python _lauf/lauf.py --pruefen` requires the provenance file `HERKUNFT.csv`, which is not included.
- Processing the application area and the ALS datasets takes several hours per step, the ALS steps more than a day in total.
- `ABLAUF.md` documents all methodological decisions and changes to the original scripts.

## Citation

If you use these scripts, please cite the thesis.

> Heiarz, E. (2026): Three-dimensional derivation from airborne laserscanning and UAV-SfM point clouds for permafrost feature and disturbed forest assessment: A remote sensing based investigation of leaning trees in boreal forest. Master's thesis, University of Graz.

## Licence

No licence has been assigned. All rights remain with the author.
