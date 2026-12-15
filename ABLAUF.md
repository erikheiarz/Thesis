# Processing chain

This document describes the order in which the scripts of this repository compute the results of the thesis. All steps are started with the runner [`_lauf/lauf.py`](_lauf/lauf.py) from the chain folder `MS_kette_CSF011_KNN_v2`. Each step has a short identifier (for example `A0` or `B07`) and consists of one or more scripts that run one after another, each in its own R process.

## Before the first run

1. Clone the repository into a folder named `MS_kette_CSF011_KNN_v2`. The configuration files [`config_production.R`](project/files_production/config_production.R) and [`config.R`](project_val/files/config.R) stop if the working directory is not `.../MS_kette_CSF011_KNN_v2/project` or `.../MS_kette_CSF011_KNN_v2/project_val`.
2. Copy the input data into `project/data/` and `project_val/data/` (see the README).
3. Install the R packages and check the setup.

   ```
   Rscript _lauf/pakete_installieren.R
   python _lauf/lauf.py --pruefen
   python _lauf/lauf.py --liste
   ```

   `--pruefen` reports missing R packages, scripts and input files. `--liste` shows all steps with their output folders and the number of script calls.

## Main order

1. **A0 → B01 → B00.** Select the terrain model, apply it to the whole area and cross-check the selection.
2. **A1 → A2 → A2S.** Prepare the calibration area, calibrate both detection methods on their parameter grids and compute the calibration area under both ground filters.
3. **A2W → A2R → A2P.** Select the working points, compute the detections at these points and check that every script uses them.
4. **A3.** Examine the sensitivity to point density by subsampling and to single parameter changes on the calibration area.
5. **B02 → B03 → S0 → S1A → S1B → S2.** Evaluate the terrain model, detect stems on the application area, derive the second terrain model (MCC–TIN), run both methods on it and compare all runs with the field measurements.
6. **V_CAL → V_PLAN → V_APP → V_SEL → V_AB → V_MIC.** Calibrate the configurations of Method A, transfer them to the application area, select the reported runs, compare the two methods, evaluate stem tilt and analyse the microrelief.
7. **D_CAL → SUB → D_APP.** Compare the segmentation algorithms Li2012 and Dalponte2016, repeat the subsampling with the selected workflows and apply Dalponte2016 on the application area.
8. **B07 → B08 → DENS.** Process the four ALS datasets, compare the ground points of the sensors and thin the UAV-SfM cloud to the ALS densities.

The order matters. The terrain model is selected before it is applied. The calibration fixes the working points before the detection runs on the application area. The configurations of Method A are selected on the calibration area before they are transferred. The ALS methods are compared with the UAV-SfM results of the same method, so the UAV-SfM runs must be complete before step B07.

## Running the chain

The complete chain is started with the following calls in this order.

```
python _lauf/lauf.py A0 B01 B00
python _lauf/lauf.py A1 A2 A2S
python _lauf/lauf.py A2W A2R A2P
python _lauf/lauf.py A3
python _lauf/lauf.py B02 B03 S0 S1A S1B S2
python _lauf/lauf.py V_CAL V_PLAN V_APP V_SEL V_AB V_MIC
python _lauf/lauf.py D_CAL SUB D_APP
python _lauf/lauf.py B07 B08 DENS
```

The runner stops at the first script that fails and names its log file. After the cause is fixed, the step is resumed from that script, for example from the fifth script of step A2.

```
python _lauf/lauf.py A2 --ab 5
```

## Steps in detail

Output folders are given relative to `project_val/` (calibration area) or `project/` (application area). The section numbers refer to the thesis.

### 1 Terrain model

| Step | Scripts | Output folder | Thesis |
|---|---|---|---|
| `A0` | [`phase1a_dtm_ganzflaeche.R`](project_val/files/phase1a_dtm_ganzflaeche.R) | `outputs/A0_parametersuche` | 5.3, 6.1, A1 |
| `B01` | [`phase1_dtm.R`](project/files_production/phase1_dtm.R), [`phase2_preprocessing.R`](project/files_production/phase2_preprocessing.R) | `outputs_production/B01_gelaende` | 5.3 |
| `B00` | [`phase1b_dtm_evaluation.R`](project/files_production/phase1b_dtm_evaluation.R), [`pruefe_dtm_wahl.R`](project/files_production/pruefe_dtm_wahl.R) | `outputs_production/B00_dtm_wahl` | 6.1, A1 |

- **A0** classifies the ground of the whole UAV-SfM cloud with CSF and MCC at the default values of `lidR`, interpolates each with TIN, and compares TIN with KNN-IDW (k = 10, p = 2) on the selected filter. The criterion is the RMSE without height offset at the six GNSS points of plot S2. If two variants differ by less than 2 mm, the simpler one is kept (CSF before MCC, TIN before KNN-IDW). The decision is written to `dtm_wahl.csv`.
- **B01** applies the selected recipe to the whole area, normalises the point heights and segments the trees.
- **B00** evaluates the same candidates against the GNSS points and the three pyramid corners, with leave-one-out. It is a cross-check only and does not change the selection. `pruefe_dtm_wahl.R` stops if a script uses a fixed recipe instead of the selection.

Only [`dtm_rezept.R`](project/files_production/dtm_rezept.R) reads the decision, and all scripts that need the terrain model use it.

### 2 Calibration area

| Step | Scripts | Output folder | Thesis |
|---|---|---|---|
| `A1` | [`phase1_2_preprocessing.R`](project_val/files/phase1_2_preprocessing.R), [`phase2b_segmentation_quality.R`](project_val/files/phase2b_segmentation_quality.R), [`pruefe_segmentierung.R`](project_val/files/pruefe_segmentierung.R) | `outputs/A1_vorverarbeitung` | 5.3, 5.4 |
| `A2` | [`tree_tilt_RANSAC_Cylinder_val.R`](project_val/files/tree_tilt_RANSAC_Cylinder_val.R), [`reconstruct_li2012_field_matching.R`](project_val/files/reconstruct_li2012_field_matching.R), [`phase2d_stem_only_ransac.R`](project_val/files/phase2d_stem_only_ransac.R), [`grid_presegmented_aligned.R`](project_val/files/calibration_chapter/grid_presegmented_aligned.R) | `outputs/A2_detektion_parametertest_6.2` | 6.2, A2 |
| `A2S` | [`dtm_sensitivitaet_ransac.R`](project_val/files/dtm_sensitivitaet_ransac.R), [`dtm_sensitivitaet_methode_a.R`](project_val/files/dtm_sensitivitaet_methode_a.R) | `outputs/A2S_dtm_sensitivitaet` | 5.4, 6.2 |

- **A1** cuts the calibration cloud from the classified and normalised whole-area cloud of B01, so that classes and normalised heights are identical point by point. It derives the canopy height model and segments the trees. Trees of at least 1.5 m are valid, and field trees are matched at the stem base (median x and y of the segment points between 0.2 and 1.0 m).
- **A2** runs the parameter grid of Method B (54 combinations of inlier tolerance, lower and upper height bound and minimum inlier count) and of Method A on the calibration area and evaluates each combination against the five field-measured trees.
- **A2S** repeats the grid of Method B on the calibration cloud normalised with each ground filter. Step S0 uses its MCC–TIN terrain model of the calibration area and step S2 its grid results.

### 3 Working points

| Step | Scripts | Output folder | Thesis |
|---|---|---|---|
| `A2W` | [`setze_arbeitspunkte.R`](project/files_production/setze_arbeitspunkte.R), [`arbeitspunkt_regel.R`](project/files_production/arbeitspunkt_regel.R) | `outputs_production/B03_detektion` | 5.4 |
| `A2R` | [`rerun_segfree_at_grid_optimum.R`](project_val/files/calibration_chapter/rerun_segfree_at_grid_optimum.R), [`render_optimum_presegmented.R`](project_val/files/calibration_chapter/render_optimum_presegmented.R), [`make_optimum_stats.R`](project_val/files/calibration_chapter/make_optimum_stats.R) | `outputs/A2_detektion_parametertest_6.2` | 6.2, A2 |
| `A2P` | [`pruefe_arbeitspunkte.R`](project/files_production/pruefe_arbeitspunkte.R) | `outputs_production/B03_detektion` | – |

- **A2W** selects the working point of each method with a fixed rule. Among all settings that match every field tree, it takes the one with the most stems per degree of RMSE over the lowest metre. It writes the values into the scripts that use them and logs them in `_lauf/arbeitspunkte_eingetragen.csv`.
- **A2R** computes both methods at the working points and the best setting per height zone.
- **A2P** stops if any script does not use the working points of the calibration area.

### 4 Subsampling on the calibration area

| Step | Scripts | Output folder | Thesis |
|---|---|---|---|
| `A3` | [`run_phase5_kalibrierflaeche.R`](project_val/files/run_phase5_kalibrierflaeche.R), [`phase5_subsampling_clean_en.R`](project_val/files/phase5_subsampling_clean_en.R), [`phase5_oat_presegmented.R`](project_val/files/phase5_oat_presegmented.R) | `outputs/A3_subsampling_6.6` | 5.6, 6.6, A6 |

- **A3** thins the calibration cloud randomly, homogenised per 1 m cell and by voxels, with five realisations per level, and runs the one-at-a-time sensitivity analysis of the parameters.

### 5 Application area

| Step | Scripts | Output folder | Thesis |
|---|---|---|---|
| `B02` | [`terrain_quality_stats.R`](project/files_production/chapter_terrain/terrain_quality_stats.R) | `outputs_production/B02_dtm_kapitel_6.1` | 6.1, A1 |
| `B03` | [`phase2d_stem_only_ransac.R`](project/files_production/phase2d_stem_only_ransac.R), [`phase2d_control_tol015.R`](project/files_production/phase2d_control_tol015.R), [`phase2d_tol010_min50_thesiscloud.R`](project/files_production/phase2d_tol010_min50_thesiscloud.R), [`phase2d_gridoptimum_thesiscloud.R`](project/files_production/phase2d_gridoptimum_thesiscloud.R), [`phase2d_stemonly_gridoptimum.R`](project/files_production/phase2d_stemonly_gridoptimum.R), [`phase3_tilt_gridoptimum.R`](project/files_production/phase3_tilt_gridoptimum.R) | `outputs_production/B03_detektion` | 6.3, A3 |
| `S0` | [`prepare_mcc.R`](project/files_production/study_20261027/prepare_mcc.R) | `outputs_production/S20261027/MCC_TIN` | 5.3 |
| `S1A` | [`run_a.R`](project/files_production/study_20261027/run_a.R) | `outputs_production/S20261027` | 6.3 |
| `S1B` | [`run_b.R`](project/files_production/study_20261027/run_b.R) | `outputs_production/S20261027` | 6.3, A4 |
| `S2` | [`summarise.R`](project/files_production/study_20261027/summarise.R) | `outputs_production/S20261027/comparison` | 6.3, 6.4, A4 |

- **B02** computes the quality measures of the selected terrain model.
- **B03** runs Method B on the application area at the working point and in the test of two tolerances (0.10 and 0.15 m) against two minimum inlier counts (50 and 80). The run with 0.10 m and 50 inliers (A50, 1,450 stems) is the UAV-SfM reference of Method B for the ALS comparison. The last script fits Method A on the application area.
- **S0** builds the MCC–TIN cloud from the stored MCC ground mask of A0, normalises it and segments it.
- **S1A and S1B** run Method A and the configurations K and A50 of Method B on the MCC–TIN cloud.
- **S2** matches all runs one-to-one with the field-measured trees within 2 m and computes RMSE, bias and MAE with percentile bootstrap intervals.

### 6 Variants of Method A, method comparison, tilt and microrelief

| Step | Scripts | Output folder | Thesis |
|---|---|---|---|
| `V_CAL` | [`run_a_variant.R`](project/files_production/study_20261027/run_a_variant.R), [`phase3_tilt.R`](project/files_production/phase3_tilt.R), [`variants.R`](project/files_production/study_20261027/variants.R), [`plan.R`](project/files_production/study_20261027/plan.R) | `outputs_production/S20261027_Varianten` | 5.4, 6.2, A2 |
| `V_PLAN` | [`plan_application_variants.R`](project/files_production/study_20261027/plan_application_variants.R) | same | 5.4 |
| `V_APP` | [`run_a_application_variants.R`](project/files_production/study_20261027/run_a_application_variants.R) | same | 6.3, A4 |
| `V_SEL` | [`analyse_a_variants.R`](project/files_production/study_20261027/analyse_a_variants.R), [`select_variant.R`](project/files_production/study_20261027/select_variant.R) | same | 6.3, A4 |
| `V_AB` | [`make_chapter_method_comparison.R`](project/files_production/make_chapter_method_comparison.R), [`make_rejection_reasons.R`](project/files_production/make_rejection_reasons.R), [`extract_crown_centroids.R`](project/files_production/chapter_63/extract_crown_centroids.R), [`make_chapter_63_figures_tables.R`](project/files_production/chapter_63/make_chapter_63_figures_tables.R), [`min_inliers_two_tolerances.R`](project/files_production/chapter_63/min_inliers_two_tolerances.R), [`parameter_grid_statistics.R`](project/files_production/chapter_63/parameter_grid_statistics.R), [`tile_pattern_test.R`](project/files_production/chapter_63/tile_pattern_test.R), [`field_rmse_gridoptimum.R`](project/files_production/chapter_63/field_rmse_gridoptimum.R) | same | 6.3, 6.4, A3 |
| `V_MIC` | [`run_microrelief_dtm.R`](project/files_production/study_20261027/run_microrelief_dtm.R), [`compare_microrelief_dtm.R`](project/files_production/study_20261027/compare_microrelief_dtm.R), [`rq3_microrelief/`](project/files_production/rq3_microrelief) | same | 5.5, 6.5, A5 |

- **V_CAL** fits the four RANSAC configurations R0 to R3 of Method A ([`A_VARIANTEN_20261027.csv`](_lauf/A_VARIANTEN_20261027.csv)) with the PCA filter at 1 m, at 0.35 m and without it ([`A_PCA_STUFEN_20261027.csv`](_lauf/A_PCA_STUFEN_20261027.csv)) on the calibration area under both terrain models, 24 runs in total.
- **V_PLAN** selects one configuration per terrain model from the calibration and defines the twelve runs on the application area.
- **V_APP** computes these twelve runs.
- **V_SEL** evaluates field coverage and error and selects the reported runs. The rule is the most matched field trees, then the lowest RMSE, then the lowest MAE.
- **V_AB** compares the two methods on their common domain. It computes the rejection reasons of the crowns, the tilt by height zone and class, the lean directions, the 10 × 10 m tiles and the effect of the minimum inlier count.
- **V_MIC** relates the tilt of the stems of Method B to the microtopographic position, each terrain model with its own stems. It computes the topographic position index and further terrain metrics at several window sizes, logistic and linear models, and the robustness checks.

### 7 Segmentation comparison, subsampling and Dalponte2016 on the application area

| Step | Scripts | Output folder | Thesis |
|---|---|---|---|
| `D_CAL` | [`run_dalponte_calibration.R`](project/files_production/study_20261028/run_dalponte_calibration.R), [`common.R`](project/files_production/study_20261028/common.R), [`workflow_extension.R`](project/files_production/study_20261028/workflow_extension.R) | `outputs_production/S20261028_Kalibrierung` | 5.4, 6.2, A2 |
| `SUB` | [`run_subsampling_calibration.R`](project/files_production/study_20261028/run_subsampling_calibration.R), [`prepare_li2012_subsampling.R`](project/files_production/study_20261028/prepare_li2012_subsampling.R) | `outputs_production/S20261028_Kalibrierung` | 5.6, 6.6, A6 |
| `D_APP` | [`run_dalponte_application.R`](project/files_production/study_20261028/run_dalponte_application.R), [`run_dalponte_application_case.R`](project/files_production/study_20261028/run_dalponte_application_case.R), [`run_dalponte_application_best.R`](project/files_production/study_20261028/run_dalponte_application_best.R), [`run_a_variant_dalponte.R`](project/files_production/study_20261028/run_a_variant_dalponte.R) | `outputs_production/S20261028_Dalponte_Anwendung` | A4 |

- **D_CAL** repeats the 24 calibration runs of Method A with the Dalponte2016 segmentation and compares both algorithms on the field trees matched by both.
- **SUB** repeats the subsampling with the configurations selected in the calibration (Method B with K on CSF–TIN, Method A with R3 and the PCA filter at 1 m on MCC–TIN).
- **D_APP** segments the application area with Dalponte2016, computes twelve supplementary runs and then fits the axes with the calibration winner of Dalponte2016 under each terrain model.

### 8 ALS datasets, sensor comparison and density experiment

| Step | Scripts | Output folder | Thesis |
|---|---|---|---|
| `B07` | per dataset in [`ALS`](project/files_production/ALS), [`ALS_2025_G`](project/files_production/ALS_2025_G), [`ALS_2023_680`](project/files_production/ALS_2023_680), [`ALS_2025_680`](project/files_production/ALS_2025_680) and [`ALS_2025_R`](project/files_production/ALS_2025_R): `phase6_1_dtm.R`, `phase6_2_normalize_chm.R`, `phase6_3a_segmentation_ransac.R`, `phase6_3b_stemonly_tiled_ransac.R`, `phase6_4_compare_validate.R`, `phase6_5_results_report.R`, then [`phase6_7_gesamtvergleich.R`](project/files_production/ALS/phase6_7_gesamtvergleich.R) and [`phase6_7b_sensor_vergleich.R`](project/files_production/ALS/phase6_7b_sensor_vergleich.R) | `outputs_production/B07_als` | 5.7, 6.7, A7 |
| `B08` | [`phase7_0_dtm_multires.R`](project/files_production/cross_sensor/phase7_0_dtm_multires.R), [`phase7_1_ground_comparison.R`](project/files_production/cross_sensor/phase7_1_ground_comparison.R) | `outputs_production/B08_sensorvergleich` | 5.7, 6.7 |
| `DENS` | [`run_uav_ausduennung_als.R`](project/files_production/study_20261106_dichte/run_uav_ausduennung_als.R), [`feldbaeume_dichte.R`](project/files_production/study_20261106_dichte/feldbaeume_dichte.R), [`run_uav_ausduennung_als_inlier.R`](project/files_production/study_20261106_dichte/run_uav_ausduennung_als_inlier.R) | `outputs_production/S20261106_UAV_ALS_Dichte*` | 5.7, 6.7 |

- **B07** processes each ALS dataset within the extent of the UAV-SfM reference of Method B (138 × 127 m plus a 5 m margin). It selects the terrain model at the GNSS points and pyramid corners, normalises the heights and runs both methods on their grids of 16 combinations of inlier tolerance and minimum inlier count. Each method is compared with the UAV-SfM result of the same method (Method A R3 with the PCA filter at 0.35 m on MCC–TIN, Method B A50 on CSF–TIN), and field trees are matched one-to-one within 2 m. The settings are in `config_als.R` of each dataset. The folder `ALS` holds a repetition of the 2025 G data, which enters the overall comparison but not the thesis. The last two scripts combine all datasets.
- **B08** compares the ground points of the UAV-SfM cloud and the ALS datasets within the common extent.
- **DENS** thins the UAV-SfM application cloud at random to the density of each ALS dataset (one realisation per density, seed 42) and processes it with the UAV-SfM configurations. The second run keeps the thinned clouds and segmentations and uses the minimum inlier counts of the ALS result of the same density. This second run is reported in the thesis.

## Logs

| File | Content |
|---|---|
| `_lauf/STATUS.csv` | every script call with step, setting, return code, duration and log file |
| `_lauf/AUSGABEN.csv` | every new or changed output file with step, script and SHA-256 checksum |
| `_lauf/UMGEBUNG.txt` | versions of R, Python and the main R packages at every start |
| `_lauf/protokolle/` | console output of every script call |

Outputs written outside the folder of their step are listed in the console and in `STATUS.csv`.

## Notes

- **Duration.** On the original machine, A0 took about 15 hours, B03 about 3 hours, V_APP about 8 hours and B07 about 21 hours. Most other steps take minutes to about an hour. Steps that find complete intermediate results reuse them. A0 does so through `WEITER <- TRUE`.
- **Random numbers.** All sampling uses the seed 42.
- **Ground heights of the control points.** The thesis results were computed with a further 1.80 m subtracted from the GNSS heights of plot S2, although the export already excludes the antenna height. The constants `ROVER_H` and `PYR_LEG` in [`phase1b_dtm_evaluation.R`](project/files_production/phase1b_dtm_evaluation.R), `ROVER_H` in [`config.R`](project_val/files/config.R) and `ELEVATION_OFFSET` in [`phase7_1_ground_comparison.R`](project/files_production/cross_sensor/phase7_1_ground_comparison.R) were corrected afterwards. This shifts the constant offsets between terrain model and control points by 1.80 m. The RMSE without offset and the selected terrain models do not change. The chain was not rerun after this correction, and the offsets reported in the thesis were adjusted accordingly.
- **Repeated runs.** Some scripts skip results that already exist. Before a step is repeated with changed inputs, its output folder should be removed.
- **Moving the folder.** A0 writes the absolute path of the ground classification into `best_dtm_combo.rds`, which A1 reads. The chain folder should therefore not be moved between A0 and A1.
- **Figures.** Some scripts also write diagnostic figures next to their tables. The figures of the thesis were laid out separately from these results.
