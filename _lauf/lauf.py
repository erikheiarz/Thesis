# =============================================================================
# STARTSKRIPT DER KETTE MIT LAUFPROTOKOLL, FASSUNG 2
# -----------------------------------------------------------------------------
# Fuehrt die Schritte aus ABLAUF.md aus, je Skript ein eigener Prozess aus dem
# Startverzeichnis der Flaeche. Vor und nach jedem Skript wird der Dateibestand
# unter project/ und project_val/ (ohne Skriptordner) verglichen; jede neue
# oder geaenderte Datei kommt mit Schritt, Skript und Pruefsumme in
# _lauf/AUSGABEN.csv, jeder Aufruf mit Rueckgabewert und Dauer in
# _lauf/STATUS.csv. Dateien ausserhalb des Schrittordners werden gemeldet.
# Bricht beim ersten Fehler ab, mit --weiter laeuft der Schritt bis zum Ende
# (fuer die Kapitelschritte, deren Generatoren bei geaenderten Zahlen bewusst
# abbrechen). Die Ausgabe jedes Skripts liegt in _lauf/protokolle/.
# Vor dem ersten Schritt werden R-, Python- und Paketversionen in
# _lauf/UMGEBUNG.txt geschrieben. Umgebungsvariablen, mit denen Skripte auf
# andere Projektordner umgelenkt wuerden, werden fuer die Kindprozesse
# geloescht. Rplots.pdf im Startverzeichnis wird zum Protokoll verschoben.
# Solange der Lauf dauert, verhindert er den Ruhezustand bei Leerlauf.
#
# Aufruf aus dem Kettenordner:
#     python _lauf/lauf.py --pruefen
#     python _lauf/lauf.py --liste
#     python _lauf/lauf.py A0 B00 A1 A2
#     python _lauf/lauf.py A2 --ab 5
#     python _lauf/lauf.py --weiter A2K M5K
# =============================================================================
import csv
import glob
import hashlib
import os
import re
import shutil
import subprocess
import sys
import time

NEU = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LAUF = os.path.join(NEU, "_lauf")
R_KANDIDATEN = glob.glob(os.path.join(os.environ.get("ProgramFiles", r"C:\Program Files"), "R", "R-*", "bin",
                                      "Rscript.exe"))
if not R_KANDIDATEN:
    sys.exit("Rscript.exe nicht gefunden")
RSCRIPT = max(R_KANDIDATEN, key=lambda p: [int(x) for x in re.findall(r"R-(\d+)\.(\d+)\.(\d+)", p)[0]])
OHNE_VARIABLEN = ("ALS_PROJECT_DIR", "ALS_PROJECT_VAL_DIR", "PROJECT_DIR", "TEILWEISE", "STUDY_LEGACY", "STUDY_TEST_ROOT", "STUDY_VARIANT_REPORT")
UMGEBUNG = {k: v for k, v in os.environ.items()
            if k.upper() not in OHNE_VARIABLEN and not re.match(r"CH[A-Z0-9]+_(VARIANT|SOURCES|CHILD)$", k.upper())}
UMGEBUNG["STUDY_PYTHON"] = sys.executable
UMGEBUNG["STUDY_RSCRIPT"] = RSCRIPT
OP = "outputs_production/"
FP = "files_production/"
C63 = FP + "chapter_63/"
M54 = FP + "chapter_methods_stem_detection/"
CAL = "files/calibration_chapter/"
ALS = [FP + v + "/" for v in ("ALS", "ALS_2025_G", "ALS_2023_680", "ALS_2025_680", "ALS_2025_R")]
ALLE_STUFEN = ("STAGES <- c(s0_feldabgleich = TRUE, s1_terrain = TRUE, s2_hauptanalyse = TRUE, s3_feldvalid = TRUE, "
               "s4_robustheit = TRUE, s5_regression = TRUE, s6_abbildungen = TRUE)")

# Seit 23.10.2026: A0 sucht das DTM auf der ganzen Flaeche (phase1a_dtm_ganzflaeche.R,
# Entscheidung dtm_wahl.csv). B01 rechnet die ganze Flaeche mit diesem Rezept, B00
# prueft es gegen GNSS und Pyramide, A1 schneidet die Kalibrierwolke aus B01 aus.
# Reihenfolge: A0 B01 B00 A1 A2 A2P A3 B02 B03 ...
# Seit 24.10.2026: A0 vergleicht CSF und MCC (PMF seit 25.10.2026 deaktiviert) mit den Standardwerten von lidR
# (dann TIN gegen KNN-IDW); A0G ist das fruehere Gitter als Anhang (nicht im
# Standardlauf); A2S laesst das RANSAC-Gitter von A2 auf allen aktiven Filtern laufen
# (Sensitivitaet, keine Wahl) und braucht A0 und A2.
SCHRITTE = [
    ("S0", "project", OP + "S20261027/MCC_TIN", [(FP + "study_20261027/prepare_mcc.R", "")]),
    ("S1A", "project", OP + "S20261027", [
      (FP + "study_20261027/run_a.R", "STUDY_FILTER <- 'CSF'; STUDY_AREA <- 'calibration'"),
      (FP + "study_20261027/run_a.R", "STUDY_FILTER <- 'MCC'; STUDY_AREA <- 'calibration'"),
      (FP + "study_20261027/run_a.R", "STUDY_FILTER <- 'MCC'; STUDY_AREA <- 'application'")]),
    ("S1B", "project", OP + "S20261027", [
      (FP + "study_20261027/run_b.R", "STUDY_CASE <- 'B_MCC_K'"),
      (FP + "study_20261027/run_b.R", "STUDY_CASE <- 'B_MCC_A50'")]),
    ("S2", "project", OP + "S20261027/comparison", [(FP + "study_20261027/summarise.R", "")]),
    ("SD", "project", OP + "S20261027/chapters", [(FP + "study_20261027/make_discussion.py", "")]),

    ("A0", "project_val", "outputs/A0_parametersuche",
     [("files/phase1a_dtm_ganzflaeche.R", "WEITER <- TRUE")]),
    ("A0G", "project_val", "outputs/A0G_gitter_anhang",
     [("files/phase1a_dtm_gitter_anhang.R", "")]),
    ("B01", "project", OP + "B01_gelaende", [(FP + "phase1_dtm.R", ""), (FP + "phase2_preprocessing.R", "")]),
    ("B00", "project", OP + "B00_dtm_wahl",
     [(FP + "phase1b_dtm_evaluation.R", ""), (FP + "pruefe_dtm_wahl.R", "")]),
    ("A1", "project_val", "outputs/A1_vorverarbeitung",
     [("files/phase2b_segmentation_quality.R", "source('files/phase1_2_preprocessing.R')"),
      ("files/pruefe_segmentierung.R", "")]),
    ("A2", "project_val", "outputs/A2_detektion_parametertest_6.2",
     [("files/" + s, "") for s in ["tree_tilt_RANSAC_Cylinder_val.R", "reconstruct_li2012_field_matching.R",
                                   "phase2d_stem_only_ransac.R", "make_chapter_parameter_validation.R"]]
     + [(CAL + "grid_presegmented_aligned.R", ""), ("files/make_grid_publication.R", ""),
        ("files/make_grid_publication.R",
         "GRID_DIR <- 'outputs/A2_detektion_parametertest_6.2/field_validation/grid_aligned_zone_1m'; "
         "PUB_DIR <- file.path(GRID_DIR, 'publication'); MIN_MATCH <- 4L")]),
    ("A2S", "project_val", "outputs/A2S_dtm_sensitivitaet",
     [("files/dtm_sensitivitaet_ransac.R", "")]),
    # A2W traegt die Arbeitspunkte nach der Regel aus den Gittern von A2 in die Skripte ein
    # (Protokoll _lauf/arbeitspunkte_eingetragen.csv); A2R rechnet am Arbeitspunkt weiter.
    ("A2W", "project", OP + "B03_detektion", [(FP + "setze_arbeitspunkte.R", "")]),
    ("A2R", "project_val", "outputs/A2_detektion_parametertest_6.2",
     [(CAL + s, "") for s in ["rerun_segfree_at_grid_optimum.R", "render_optimum_presegmented.R",
                                "render_segfree_optimum.R", "make_methods_comparison_figure.R",
                                "make_optimum_comparison_figure.R", "make_optimum_stats.R", "crown_occupancy.R", "test_low_minpts.R",
                                "pca_sensitivity.R"]]
     + [("files/pca_sensitivity_figure.R", "")]
     + [(CAL + s, "") for s in ["rerun_segmenter_comparison.R", "segmentation_facts.R",
                                "make_segmenter_rerun_publication.R"]]),
    ("A2P", "project", OP + "B03_detektion", [(FP + "pruefe_arbeitspunkte.R", "")]),
    ("A3", "project_val", "outputs/A3_subsampling_6.6",
     [("files/run_phase5_kalibrierflaeche.R", ""), ("files/phase5_oat_presegmented.R", ""),
      ("files/run_plots_kalibrierflaeche.R", "")]),
    ("B02", "project", OP + "B02_dtm_kapitel_6.1",
     [(FP + "chapter_terrain/" + s, "") for s in ["terrain_quality_stats.R", "plots_terrain.R",
                                                  "plot_ground_transects.R"]]),
    ("B03", "project", OP + "B03_detektion",
     [(FP + s, "") for s in ["phase2d_stem_only_ransac.R", "phase2d_control_tol015.R",
                               "phase2d_tol010_min50_thesiscloud.R", "phase2d_gridoptimum_thesiscloud.R",
                               "phase2d_rerun_tol010_min80.R", "phase2d_rerun_tol015_min80.R",
                               "phase2d_stemonly_gridoptimum.R"]]
     + [(FP + "phase3_tilt_gridoptimum.R", "HARMONISED <- TRUE"),
        (FP + "make_min_inliers_figure.R", ""), (FP + "make_min_inliers_table_docx.py", "")]),
    ("B04", "project", OP + "S20261027/B04",
     [(FP + "make_chapter_method_comparison.R", "SEG_VARIANT <- 'gridoptimum'"),
      (FP + "make_rejection_reasons.R", ""),
      (FP + "make_method_comparison_publication.R", ""), (FP + "make_method_comparison_table_docx.py", ""),
      (FP + "make_segmenter_table_docx.py", "")]),
    ("B05", "project", OP + "S20261027/B05",
     [(C63 + s, "") for s in ["extract_crown_centroids.R", "make_chapter_63_figures_tables.R",
                              "make_chapter_63_extended.R", "min_inliers_two_tolerances.R",
                              "parameter_grid_statistics.R", "parameter_grid_figure.R", "tile_pattern_test.R",
                              "ransac_repeatability.R", "ransac_outlier_check.R", "ransac_rerun_classes.R",
                              "ransac_tolerance_check.R", "section_noise_bias_check.R", "tilt_cap_check.R",
                              "field_rmse_gridoptimum.R", "compare_operating_points.R", "axis_residuals.R",
                              "implausible_tilts.R", "rq3_robustness_gridoptimum.R"]]
     + [(C63 + "make_field_area_comparison.R", e) for e in
        ["ONLY <- 'default'", "ONLY <- 'control'", "ONLY <- 'gridoptimum'", "COMPOSE <- TRUE"]]
     + [(C63 + "make_fullarea_3d_comparison.R", e) for e in
        ["ONLY <- 'presegmented'", "ONLY <- 'segmentationfree'", "ONLY <- 'tol010min50'", "COMPOSE <- TRUE"]]
     + [(C63 + "make_method_comparison_3d.R", e) for e in
        ["ONLY <- 'presegmented'", "ONLY <- 'segmentationfree'", "COMPOSE <- TRUE"]]
     + [(C63 + "make_3d_plot_gridoptimum.R", ""), (C63 + "compare_3d_operating_points.R", "")]
     + [(C63 + "make_phase2d_style_3d.R", e) for e in ["RUN <- 'control'", "RUN <- 'gridoptimum'"]]),
    ("B06", "project", OP + "S20261027", [
      (FP + "study_20261027/run_microrelief.R", "STUDY_CASE <- 'main_50'"),
      (FP + "study_20261027/run_microrelief.R", "STUDY_CASE <- 'control_80'"),
      (FP + "study_20261027/compare_microrelief.R", "")]),
    ("B07", "project", OP + "B07_als",
     [(v + s, "") for v in ALS for s in ["phase6_1_dtm.R", "phase6_2_normalize_chm.R",
                                         "phase6_3a0_segmentation_grid.R", "phase6_3a_segmentation_ransac.R",
                                         "phase6_3b_stemonly_tiled_ransac.R", "phase6_4_compare_validate.R",
                                         "phase6_5_results_report.R"]]
     + [(FP + "ALS/phase6_3a0_segmentation_grid.R",
         "AREA_LAS <- '../project_val/outputs/A1_vorverarbeitung/data/nlas/nlas.laz'")]
     + [(FP + "ALS/" + s, "") for s in ["phase6_7_gesamtvergleich.R", "phase6_7b_sensor_vergleich.R",
                                        "phase6_8_stabilitaet.R"]]
     + [(FP + "cross_sensor/run_als_varianten.R", "STARTEN <- TRUE; OHNE_NCUT <- TRUE"),
        (FP + "cross_sensor/phase7_4_als_zone_evaluation.R", "LAUF_NAME <- 'zonenvergleich_lauf_kette_varianten_alle'")]),
    ("B08", "project", OP + "B08_sensorvergleich",
     [(FP + "cross_sensor/phase7_0_dtm_multires.R", ""), (FP + "cross_sensor/phase7_1_ground_comparison.R", "")]),
    ("B09", "project", OP + "B09_als_kapitel_6.7_6.8",
     [(FP + "cross_sensor/phase7_2_dtm_vertical.R", ""),
      (FP + "make_h2_publication.R",
       "GRD_DIR <- '%sB08_sensorvergleich/ground_comparison'; PUB_DIR <- '%sB09_als_kapitel_6.7_6.8/ALS_RESULTS/"
       "02_results/h2'; SKIP_TABLE_DOCX <- TRUE" % (OP, OP))]
     + [(FP + "chapter_als/make_als_3d_comparison.R", e) for e in ["ONLY <- 'A'", "ONLY <- 'B'", "COMPOSE <- TRUE"]]
     + [(FP + "chapter_als/make_als_figures.R", "")]),
    ("B02K", "project", OP + "B02_dtm_kapitel_6.1",
     [(FP + "chapter_terrain/" + s, "") for s in ["make_chapter_terrain_docx.py", "verify_chapter_terrain.R",
                                                  "make_chapter_methods_terrain_docx.py",
                                                  "verify_chapter_methods_terrain.py"]]),
    ("A2K", "project_val", "outputs/A2_detektion_parametertest_6.2",
     [(CAL + "make_results_chapter_docx_v2.py", "")]),
    ("B04K", "project", OP + "B04_methodenvergleich_6.4",
     [(FP + "chapter_64/make_chapter_64_docx.py", ""), (FP + "chapter_64/verify_chapter_64.R", "")]),
    ("M5K", "project", OP + "B04_methodenvergleich_6.4",
     [(M54 + s, "") for s in ["stem_detection_inputs.R", "stem_detection_parameters.py",
                              "make_stem_detection_flowcharts.R", "make_chapter_methods_segmentation_docx.py",
                              "make_chapter_methods_stem_detection_v2_docx.py",
                              "verify_chapter_methods_stem_detection_v2.py"]]),
    ("B05K", "project", OP + "B05_neigung_6.3", [(C63 + "make_chapter_63_docx.py", ""), (C63 + "verify_chapter_63.R", "")]),
    ("B06K", "project", OP + "B06_mikrorelief_6.5",
     [(FP + "chapter_microrelief/" + s, "") for s in ["make_chapter_microrelief_docx.py", "verify_chapter_microrelief.R",
                                                      "make_chapter_methods_microrelief_v2_docx.py",
                                                      "verify_chapter_methods_microrelief_v2.py",
                                                      "make_appendix_microrelief_formulas_docx.py",
                                                      "verify_appendix_microrelief_formulas.py"]]),
    ("B09K", "project", OP + "B09_als_kapitel_6.7_6.8",
     [(FP + "chapter_als/" + s, "") for s in ["make_chapter_als_docx.py", "verify_chapter_als.py",
                                              "make_chapter_methods_als_docx.py", "verify_chapter_methods_als.py"]]),
    ("B10K", "project", OP + "B10_subsampling_kapitel_6.6",
     [(FP + "chapter_subsampling/" + s, "") for s in ["make_chapter_subsampling_docx.py", "verify_chapter_subsampling.R",
                                                      "make_chapter_methods_subsampling_docx.py",
                                                      "verify_chapter_methods_subsampling.py",
                                                      "make_chapter_discussion_subsampling_docx.py",
                                                      "verify_chapter_discussion_subsampling.py"]]),
]


def umgebung(schritte):
    f = os.path.join(LAUF, "UMGEBUNG.txt")
    pakete = ["lidR", "terra", "sf", "dplyr", "tidyr", "ggplot2", "clue", "RANSAC", "future", "future.apply",
              "data.table", "patchwork", "rgl", "EBImage", "readxl"]
    code = ("cat(R.version.string, '\\n'); for (p in c(%s)) cat(p, tryCatch(as.character(packageVersion(p)), "
            "error = function(e) 'fehlt'), '\\n')" % ", ".join("'%s'" % p for p in pakete))
    r = subprocess.run([RSCRIPT, "-e", code], capture_output=True, text=True, env=UMGEBUNG)
    try:
        import docx
        dv = getattr(docx, "__version__", "vorhanden")
    except ImportError:
        dv = "fehlt"
    os.makedirs(LAUF, exist_ok=True)
    with open(f, "a", encoding="utf-8") as fh:
        fh.write("== %s  Schritte: %s\n%s\nPython %s\npython-docx %s\n%s\n" % (
            time.strftime("%Y-%m-%d %H:%M:%S"), " ".join(schritte), RSCRIPT, sys.version.split()[0], dv, r.stdout))


def pruefen():
    skripte = [os.path.join(w, f) for r in ("project", "project_val") for w, _, fs in os.walk(os.path.join(NEU, r))
               for f in fs if f.endswith((".R", ".py")) and os.sep + "outputs" not in w]
    basis = {"base", "stats", "utils", "graphics", "grDevices", "methods", "parallel", "grid", "tools", "splines"}
    r_pak, r_opt, py_mod = set(), set(), set()
    for s in skripte:
        t = "\n".join(z for z in open(s, encoding="utf-8", errors="replace").read().splitlines()
                      if not z.lstrip().startswith("#"))
        if s.endswith(".R"):
            r_pak |= set(re.findall(r"(?:library|require)\(\s*([A-Za-z][\w.]*)\s*[,)]", t))
            r_pak |= set(re.findall(r"\b([A-Za-z][\w.]*)::", t))
            r_opt |= set(re.findall(r'(?:requireNamespace|has)\(\s*"([A-Za-z][\w.]*)"', t))
        else:
            py_mod |= set(re.findall(r"^\s*(?:import|from)\s+([A-Za-z_]\w*)", t, re.M))
    r_pak -= basis
    r_opt -= basis
    eigene = {os.path.splitext(f)[0] for s in skripte for f in [os.path.basename(s)]}
    py_mod = {m for m in py_mod if m not in sys.stdlib_module_names and m not in eigene}
    code = "x <- rownames(installed.packages()); cat(x, sep = '\\n')"
    da = set(subprocess.run([RSCRIPT, "-e", code], capture_output=True, text=True, env=UMGEBUNG).stdout.split())
    fehlt_r = sorted((r_pak - r_opt) - da)
    fehlt_opt = sorted(r_opt - da)
    import importlib.util
    fehlt_py = sorted(m for m in py_mod if importlib.util.find_spec(m) is None)
    fehlt_ein = []
    with open(os.path.join(NEU, "HERKUNFT.csv"), encoding="utf-8") as fh:
        for z in csv.DictReader(fh):
            if z["art"].startswith("Eingabe") and not os.path.exists(os.path.join(NEU, *z["datei_in_kette"].split("/"))):
                fehlt_ein.append(z["datei_in_kette"])
    frei = shutil.disk_usage(NEU).free / 1024 ** 3
    print("Rscript         : %s" % RSCRIPT)
    print("Python          : %s" % sys.version.split()[0])
    print("R-Pakete        : %d gebraucht, fehlen: %s" % (len(r_pak - r_opt), ", ".join(fehlt_r) or "keine"))
    print("R-Pakete, nur wenn vorhanden genutzt: fehlen: %s" % (", ".join(fehlt_opt) or "keine"))
    print("Python-Module   : %s, fehlen: %s" % (", ".join(sorted(py_mod)), ", ".join(fehlt_py) or "keine"))
    print("Eingabedateien  : fehlen: %s" % (", ".join(fehlt_ein) or "keine"))
    print("freier Speicher : %.0f GB" % frei)
    return not (fehlt_r or fehlt_py or fehlt_ein)


def is_office_lock(path):
    # Office owner files are transient lock metadata, not analysis results.
    return os.path.basename(path).startswith("~$") and path.lower().endswith((".docx", ".xlsx", ".xls", ".pptx"))


def bestand():
    b = {}
    for wurzel in ("project", "project_val"):
        for w, dirs, fs in os.walk(os.path.join(NEU, wurzel)):
            dirs[:] = [d for d in dirs if d not in ("files_production", "files", "__pycache__")]
            for f in fs:
                p = os.path.join(w, f)
                if is_office_lock(p):
                    continue
                try:
                    s = os.stat(p)
                except FileNotFoundError:
                    continue  # disappeared between directory listing and stat
                b[p] = (s.st_size, s.st_mtime_ns)
    return b


def sha(p, attempts=4):
    last = None
    for attempt in range(attempts):
        try:
            before = os.stat(p)
            h = hashlib.sha256()
            with open(p, "rb") as fh:
                for block in iter(lambda: fh.read(1 << 20), b""):
                    h.update(block)
            after = os.stat(p)
            if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
                raise OSError("Datei wurde waehrend der Pruefsummenbildung geaendert: " + p)
            return h.hexdigest()
        except OSError as error:
            last = error
            if attempt + 1 < attempts:
                time.sleep((0.2, 0.5, 1.0)[min(attempt, 2)])
    raise last


def anhaengen(name, kopf, zeilen):
    f = os.path.join(LAUF, name)
    neu = not os.path.exists(f)
    with open(f, "a", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        if neu:
            w.writerow(kopf)
        w.writerows(zeilen)


# Compact sensitivity study; each scientific fit has its own R process.
with open(os.path.join(LAUF, "A_VARIANTEN_20261027.csv"), encoding="utf-8-sig", newline="") as f:
    A_CONFIGS = list(csv.DictReader(f))
with open(os.path.join(LAUF, "A_PCA_STUFEN_20261027.csv"), encoding="utf-8-sig", newline="") as f:
    A_PCA = list(csv.DictReader(f))
VROOT = OP + "S20261027_Varianten"
prior_steps = {x[0]: x[3] for x in SCHRITTE}
SCHRITTE += [
    ("V_CAL", "project", VROOT, [(FP + "study_20261027/run_a_variant.R",
      "STUDY_FILTER <- '%s'; STUDY_SETTING <- '%s'; STUDY_PCA <- '%s'; STUDY_AREA <- 'calibration'" % (flt, cfg["setting"], pca["pca_id"]))
      for flt in ("CSF", "MCC") for cfg in A_CONFIGS for pca in A_PCA]),
    ("V_PLAN", "project", VROOT, [(FP + "study_20261027/plan_application_variants.R", "")]),
    ("V_APP", "project", VROOT, [(FP + "study_20261027/run_a_application_variants.R", "")]),
    ("V_SEL", "project", VROOT, [(FP + "study_20261027/analyse_a_variants.R", "")]),
    ("V_AB", "project", VROOT, prior_steps["B04"] + prior_steps["B05"]),
    ("V_MIC", "project", VROOT, [(FP + "study_20261027/run_microrelief_dtm.R", "STUDY_FILTER <- 'CSF'"),
      (FP + "study_20261027/run_microrelief_dtm.R", "STUDY_FILTER <- 'MCC'"),
      (FP + "study_20261027/compare_microrelief_dtm.R", "")]),
    ("V_K", "project", VROOT, [(FP + "study_20261027/build_variant_chapters.py", "")])]

def starte(id_, flaeche, ordner, skript, vorspann, nr):
    cwd = os.path.join(NEU, flaeche)
    if skript.endswith(".py"):
        cmd = [sys.executable, "-X", "utf8", skript]
    elif vorspann:
        cmd = [RSCRIPT, "-e", "%s; source('%s')" % (vorspann, skript)]
    else:
        cmd = [RSCRIPT, skript]
    os.makedirs(os.path.join(LAUF, "protokolle"), exist_ok=True)
    log = os.path.join(LAUF, "protokolle", "%s_%02d_%s.log" % (id_, nr, os.path.basename(skript)))
    vorher = bestand()
    t0 = time.time()
    beginn = time.strftime("%Y-%m-%d %H:%M:%S")
    with open(log, "w", encoding="utf-8") as fh:
        fh.write("# %s\n# %s\n\n" % (" ".join(cmd), beginn))
        fh.flush()
        child_env = UMGEBUNG.copy()
        if id_ in ("V_AB", "V_MIC", "V_K"):
            child_env["STUDY_VARIANT_REPORT"] = "1"
        if id_ == "V_AB": child_env["RGL_USE_NULL"] = "TRUE"
        rc = subprocess.call(cmd, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT, env=child_env)
    rplots = os.path.join(cwd, "Rplots.pdf")
    if os.path.exists(rplots) and os.path.getmtime(rplots) >= t0:
        shutil.move(rplots, log[:-4] + "_Rplots.pdf")
    nachher = bestand()
    neu = [p for p in nachher if vorher.get(p) != nachher[p]]
    soll = os.path.normcase(os.path.join(NEU, flaeche, *ordner.split("/")))
    zeilen, fremd, audit_errors = [], [], []
    blocking_audit_errors = []
    for p in sorted(neu):
        relative = os.path.relpath(p, NEU).replace("\\", "/")
        drin = os.path.normcase(p).startswith(soll + os.sep)
        if not drin:
            fremd.append(os.path.relpath(p, NEU))
        try:
            digest = sha(p)
        except OSError as error:
            digest = ""
            audit_errors.append([time.strftime("%Y-%m-%d %H:%M:%S"), id_, nr, relative,
                                type(error).__name__, str(error), rc])
            # A parallel step may exclusively hold its live log open on Windows.
            # Keep the audit warning, but do not fail this completed step for
            # an unreadable .log outside its own output directory. Data files
            # and logs belonging to the current step remain strict failures.
            if drin or not p.lower().endswith(".log"):
                blocking_audit_errors.append(audit_errors[-1])
        zeilen.append([time.strftime("%Y-%m-%d %H:%M:%S"), id_, ordner, skript, vorspann,
                       relative, nachher[p][0], digest,
                       "ja" if drin else "NEIN", "neu" if p not in vorher else "geaendert"])
    # Save the actual subprocess result before any further audit-file writes.
    # A logging failure must not erase evidence of a completed R script.
    minuten = (time.time() - t0) / 60
    anhaengen("STATUS.csv", ["beginn", "schritt", "nr", "skript", "einstellung", "rueckgabe", "minuten", "dateien",
                             "ausserhalb_schrittordner", "protokoll"],
              [[beginn, id_, nr, skript, vorspann, rc, "%.1f" % minuten, len(zeilen), len(fremd),
                os.path.relpath(log, NEU).replace("\\", "/")]])
    anhaengen("AUSGABEN.csv", ["zeit", "schritt", "schrittordner", "skript", "einstellung", "datei", "bytes", "sha256",
                               "im_schrittordner", "art"], zeilen)
    if audit_errors:
        anhaengen("PROTOKOLLFEHLER.csv", ["zeit", "schritt", "nr", "datei", "fehlertyp", "fehler", "rueckgabe_skript"], audit_errors)
    print("  %-55s %s  %d Dateien  %.1f min" % (skript + (" [" + vorspann + "]" if vorspann else ""),
                                               "ok" if rc == 0 else "FEHLER %d" % rc, len(zeilen), minuten))
    for p in fremd:
        print("    ausserhalb des Schrittordners: " + p)
    if audit_errors:
        for error in audit_errors:
            print("    PRUEFSUMME FEHLT: %s (%s)" % (error[3], error[5]))
        print("    Skript-Rueckgabewert %d ist in STATUS.csv erhalten; Lesefehler siehe PROTOKOLLFEHLER.csv." % rc)
        if blocking_audit_errors:
            # Stop for an unreadable result or a log of this step.
            return rc if rc else 3, log
        print("    WARNUNG: Nur fremde Laufprotokolle betroffen; dieser Schritt wird fortgesetzt.")
    return rc, log


if __name__ == "__main__":
    ids = [s[0] for s in SCHRITTE]
    argv = sys.argv[1:]
    ab = 1
    if "--ab" in argv:
        i = argv.index("--ab")
        ab = int(argv[i + 1])
        del argv[i:i + 2]
    weiter = "--weiter" in argv
    if "--pruefen" in argv:
        sys.exit(0 if pruefen() else 1)
    args = [a for a in argv if a not in ("--weiter", "--liste")]
    if "--liste" in argv or not args:
        n = 0
        for id_, flaeche, ordner, skripte in SCHRITTE:
            n += len(skripte)
            print("%-5s %-12s %-45s %d Skriptaufrufe" % (id_, flaeche, ordner, len(skripte)))
        print("%d Skriptaufrufe, %s" % (n, RSCRIPT))
        sys.exit(0)
    for a in args:
        if a not in ids:
            sys.exit("Unbekannter Schritt: %s (moeglich: %s)" % (a, ", ".join(ids)))
    if ab > 1 and len(args) != 1:
        sys.exit("--ab nur mit genau einem Schritt")
    # User decision 2026-10-28: chapter writing delegated to Claude.
    # Scientific B07/B08/B09 steps remain unchanged.
    delegation_path = os.path.join(LAUF, "KAPITEL_DELEGIERT_CLAUDE_20261028.json")
    if args == ["V_K"] and os.path.isfile(delegation_path):
        import json
        with open(delegation_path, encoding="utf-8") as delegation_stream:
            delegation = json.load(delegation_stream)
        if delegation.get("automatic_chapters_enabled") is False:
            record = {"status": "delegated_to_claude", "chapter_checks_performed": False,
                      "scientific_steps_changed": False, "returncode": 20,
                      "time": time.strftime("%Y-%m-%d %H:%M:%S"), "decision": delegation_path}
            with open(os.path.join(LAUF, "KAPITEL_GENERIERUNG_AUSGESETZT_20261028.json"),
                      "w", encoding="utf-8") as record_stream:
                json.dump(record, record_stream, ensure_ascii=False, indent=2)
            print("USER-REQUESTED STOP: chapter writing delegated to Claude; no chapters generated or verified.")
            print("Return code 20 denotes this documented scope change, not a scientific or technical failure.")
            sys.exit(20)
    umgebung(args)
    if os.name == "nt":
        import ctypes
        ctypes.windll.kernel32.SetThreadExecutionState(0x80000000 | 0x00000001)
    fehler = []
    for a in args:
        id_, flaeche, ordner, skripte = SCHRITTE[ids.index(a)]
        print("== %s -> %s/%s" % (id_, flaeche, ordner))
        for nr, (skript, vorspann) in enumerate(skripte, 1):
            if nr < ab:
                continue
            rc, log = starte(id_, flaeche, ordner, skript, vorspann, nr)
            if rc != 0:
                fehler.append(log)
                if not weiter:
                    sys.exit("Abbruch, Protokoll: " + log)
    if fehler:
        print("\n%d Aufrufe mit Fehler:" % len(fehler))
        for f in fehler:
            print("  " + f)
        sys.exit(1)
