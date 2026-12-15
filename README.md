# Stem tilt from UAV-SfM and ALS point clouds in a permafrost-affected boreal forest

Processing chain of the Master's thesis

> Heiarz, E. (2026): *Three-dimensional derivation from airborne laserscanning and UAV-SfM point clouds for permafrost feature and disturbed forest assessment: A remote sensing based investigation of leaning trees in boreal forest.* Master's thesis, Department of Geography and Regional Science, University of Graz.

This repository contains the R scripts that compute the results reported in the thesis and its appendices, and the Python runner that starts them in the documented order. Point clouds, field data and intermediate products are not included.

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
README.md                  This overview
ABLAUF.md                  Processing chain step by step, with links to every script
_lauf/
  lauf.py                  Runner: one R process per script, logs status, outputs and checksums
  A_VARIANTEN_20261027.csv RANSAC configurations R0-R3 of Method A
  A_PCA_STUFEN_20261027.csv PCA filter settings of Method A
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
| 6.2 and A2 · Calibration of Method B, parameter grid | `tree_tilt_RANSAC_Cylinder_val.R`, `reconstruct_li2012_field_matching.R`, `phase2d_stem_only_ransac.R`, `dtm_sensitivitaet_ransac.R`, `dtm_sensitivitaet_methode_a.R`, `calibration_chapter/grid_presegmented_aligned.R`, `calibration_chapter/rerun_segfree_at_grid_optimum.R`, `calibration_chapter/render_optimum_presegmented.R`, `calibration_chapter/make_optimum_stats.R` (all val) |
| 5.4 and 6.2 · Selection rule for the working points | `arbeitspunkt_regel.R`, `setze_arbeitspunkte.R`, `pruefe_arbeitspunkte.R` |
| 6.2 and A2 · Calibration of Method A, RANSAC configurations R0 to R3 and PCA filter | `study_20261027/run_a_variant.R`, `phase3_tilt.R`, `study_20261027/variants.R`, `study_20261027/plan.R`, `study_20261027/analyse_a_variants.R`, `study_20261027/select_variant.R` |
| 6.2 and A2 · Li2012 against Dalponte2016 | `study_20261028/run_dalponte_calibration.R`, `study_20261028/common.R` |
| 6.3, 6.4, A3 and A4 · Both methods on the application area | `phase2d_*.R`, `study_20261027/run_b.R`, `study_20261027/run_a.R`, `study_20261027/plan_application_variants.R`, `study_20261027/run_a_application_variants.R`, `phase3_tilt_gridoptimum.R`, `study_20261027/summarise.R`, `chapter_63/field_rmse_gridoptimum.R`, `make_chapter_method_comparison.R`, `chapter_63/make_chapter_63_figures_tables.R`, `chapter_63/extract_crown_centroids.R`, `chapter_63/tile_pattern_test.R`, `chapter_63/min_inliers_two_tolerances.R`, `chapter_63/parameter_grid_statistics.R`, `make_rejection_reasons.R` |
| A4 · Dalponte2016 on the application area | `study_20261028/run_dalponte_application.R`, `study_20261028/run_dalponte_application_case.R`, `study_20261028/run_a_variant_dalponte.R`, `study_20261028/run_dalponte_application_best.R` |
| 5.5, 6.5 and A5 · Microtopography and stem tilt | `study_20261027/run_microrelief_dtm.R`, `study_20261027/compare_microrelief_dtm.R`, `rq3_microrelief/*.R` |
| 5.6, 6.6 and A6 · Subsampling and one-at-a-time sensitivity | `run_phase5_kalibrierflaeche.R` (val), `phase5_subsampling_clean_en.R` (val), `phase5_oat_presegmented.R` (val), `study_20261028/run_subsampling_calibration.R`, `study_20261028/prepare_li2012_subsampling.R` |
| 5.7, 6.7 and A7 · ALS terrain models, detection and parameter grids | `ALS*/config_als.R`, `ALS*/phase6_1_dtm.R` to `ALS*/phase6_5_results_report.R`, `ALS/phase6_7_gesamtvergleich.R`, `ALS/phase6_7b_sensor_vergleich.R` |
| 5.7 and 6.7 · UAV-SfM thinned to the ALS densities | `study_20261106_dichte/run_uav_ausduennung_als.R`, `study_20261106_dichte/run_uav_ausduennung_als_inlier.R`, `study_20261106_dichte/feldbaeume_dichte.R` |
| 5.7 and 6.7 · Ground points of UAV-SfM and ALS | `cross_sensor/phase7_0_dtm_multires.R`, `cross_sensor/phase7_1_ground_comparison.R` |

These scripts compute the detections, axes, tilts, matches, error statistics and summary tables on which the figures and tables of the thesis are based. Some of them also write diagnostic figures.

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

The step-by-step description with links to every script is given in [ABLAUF.md](ABLAUF.md). In short, the repository is cloned into a folder named `MS_kette_CSF011_KNN_v2`, because the configuration files check this name, and the input data are copied into `project/data/` and `project_val/data/`. The chain is then started from that folder.

```
git clone https://github.com/erikheiarz/Thesis.git MS_kette_CSF011_KNN_v2
cd MS_kette_CSF011_KNN_v2
Rscript _lauf/pakete_installieren.R
python _lauf/lauf.py --pruefen
python _lauf/lauf.py A0 B01 B00 #Select the terrain model, apply it to the whole area and cross-check the selection.
python _lauf/lauf.py A1 A2 A2S #Prepare the calibration area, calibrate both detection methods on their parameter grids and run them under both ground filters.
python _lauf/lauf.py A2W A2R A2P #Select the working points, compute the detections at these points and check that every script uses them.
python _lauf/lauf.py A3 #Examine the sensitivity on the calibration area by subsampling and by changing single parameters.
python _lauf/lauf.py B02 B03 S0 S1A S1B S2 #Evaluate the terrain model, detect stems on the application area, derive MCC–TIN and compare all runs with the field-measured trees.
python _lauf/lauf.py V_CAL V_PLAN V_APP V_SEL V_AB V_MIC #Calibrate, transfer and select the variants of Method A, then compare the methods, evaluate stem tilt and analyse the microrelief.
python _lauf/lauf.py D_CAL SUB D_APP #Compare Li2012 with Dalponte2016, repeat the subsampling with the selected workflows and apply Dalponte2016 on the application area.
python _lauf/lauf.py B07 B08 DENS #Process the ALS datasets, compare the ground points of the sensors and thin the UAV-SfM cloud to the ALS densities.
```

Outputs are written to `project_val/outputs/<step>` and `project/outputs_production/<step>`. Every call is logged with its return code and duration in `_lauf/STATUS.csv`, every output file with its SHA-256 checksum in `_lauf/AUSGABEN.csv`, and the versions of R and the packages in `_lauf/UMGEBUNG.txt`. The complete chain takes about two to three days on a desktop computer, most of it in steps A0, V_APP and B07.

## Citation

If you use these scripts, please cite the thesis.

> Heiarz, E. (2026): Three-dimensional derivation from airborne laserscanning and UAV-SfM point clouds for permafrost feature and disturbed forest assessment: A remote sensing based investigation of leaning trees in boreal forest. Master's thesis, University of Graz.

## Licence

No licence has been assigned. All rights remain with the author.
