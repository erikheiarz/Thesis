# =============================================================================
# RUNNER OF THE PROCESSING CHAIN
# -----------------------------------------------------------------------------
# Runs the steps described in ABLAUF.md. Each script is started in its own
# R or Python process from the working directory of its area (project_val/ for
# the calibration area, project/ for the application area). Before and after
# each script the file inventory under project/ and project_val/ (without the
# script folders) is compared. Every new or changed file is written with step,
# script and SHA-256 checksum to _lauf/AUSGABEN.csv, every call with return
# code and duration to _lauf/STATUS.csv. The console output of each script is
# kept in _lauf/protokolle/. The versions of R, Python and the main R packages
# are appended to _lauf/UMGEBUNG.txt before the first step. Environment
# variables that would redirect scripts to other project folders are removed
# for the child processes. The runner stops at the first failing script unless
# --weiter is given. While it runs, Windows is kept from going to sleep.
#
# Usage from the chain folder (MS_kette_CSF011_KNN_v2):
#     python _lauf/lauf.py --pruefen        check R packages, Python modules and input data
#     python _lauf/lauf.py --liste          list all steps
#     python _lauf/lauf.py A0 B01 B00       run steps in the given order
#     python _lauf/lauf.py A2 --ab 3        resume a step from its third script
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
    sys.exit("Rscript.exe not found under C:\\Program Files\\R")
RSCRIPT = max(R_KANDIDATEN, key=lambda p: [int(x) for x in re.findall(r"R-(\d+)\.(\d+)\.(\d+)", p)[0]])
OHNE_VARIABLEN = ("ALS_PROJECT_DIR", "ALS_PROJECT_VAL_DIR", "PROJECT_DIR", "TEILWEISE", "STUDY_LEGACY", "STUDY_TEST_ROOT",
                  "STUDY_VARIANT_REPORT")
UMGEBUNG = {k: v for k, v in os.environ.items() if k.upper() not in OHNE_VARIABLEN}
UMGEBUNG["STUDY_PYTHON"] = sys.executable
UMGEBUNG["STUDY_RSCRIPT"] = RSCRIPT
OP = "outputs_production/"
FP = "files_production/"
C63 = FP + "chapter_63/"
CAL = "files/calibration_chapter/"
ALS_DATASETS = ["ALS", "ALS_2025_G", "ALS_2023_680", "ALS_2025_680", "ALS_2025_R"]

# Input data expected by the scripts (not part of the repository).
EINGABEN = [
    "project/data/raw_las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped.copc.laz",
    "project/data/raw_las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped.laz",
    "project/data/GNSS/DT_s1/2023-07-28_DT_S1.xlsx",
    "project/data/GNSS/DT_s1/s1_DT.csv",
    "project/data/GNSS/DT_s2/2023-07-26_DT_S2.xlsx",
    "project/data/GNSS/DT_s2/s2_DT.csv",
    "project/data/GNSS/DT_s2/s2_DT_match.csv",
    "project/data/GNSS/DT_s2/s2_DT_match.xlsx",
    "project/data/GNSS/DT_s2/s2_DT_match_max_3.csv",
    "project/data/GNSS/DT_s2/s2_DT_names.csv",
    "project/data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID1_2.copc.laz..las",
    "project/data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID3.copc.laz",
    "project/data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID4.copc.laz..las",
    "project/data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID5_6.copc.laz..las",
    "project/data/GNSS/pyramids/20230725_Pyramids.csv",
    "project/data/ALS/2025/EN23766_merged_32608.copc.laz",
    "project/data/ALS/2025/G/EN23766_merged.copc.laz",
    "project/data/ALS/2023/EN23766_merged.las",
    "project/data/ALS/2025/680/EN23766_merged.las",
    "project/data/ALS/2025/R/EN23766_merged.las",
    "project_val/data/raw_las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS.laz",
    "project_val/data/raw_las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS.copc.laz",
    "project_val/data/GNSS/DT_s1/2023-07-28_DT_S1.xlsx",
    "project_val/data/GNSS/DT_s1/s1_DT.csv",
    "project_val/data/GNSS/DT_s2/2023-07-26_DT_S2.xlsx",
    "project_val/data/GNSS/DT_s2/s2_DT.csv",
    "project_val/data/GNSS/DT_s2/s2_DT_match.csv",
    "project_val/data/GNSS/DT_s2/s2_DT_match.xlsx",
    "project_val/data/GNSS/DT_s2/s2_DT_match_max_3.csv",
    "project_val/data/GNSS/DT_s2/s2_DT_names.csv",
    "project_val/data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID1_2.copc.laz..las",
    "project_val/data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID3.copc.laz",
    "project_val/data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID4.copc.laz..las",
    "project_val/data/GNSS/DT_s2/las/UAV_SfM_P4MS_EN23766_109_ground_classification_clipped_GNSS_ID5_6.copc.laz..las",
]

# Configurations R0-R3 of Method A and the three PCA filter settings.
with open(os.path.join(LAUF, "A_VARIANTEN_20261027.csv"), encoding="utf-8-sig", newline="") as f:
    A_CONFIGS = list(csv.DictReader(f))
with open(os.path.join(LAUF, "A_PCA_STUFEN_20261027.csv"), encoding="utf-8-sig", newline="") as f:
    A_PCA = list(csv.DictReader(f))
VROOT = OP + "S20261027_Varianten"

# Steps: (id, area, output folder, [(script, R code run before the script), ...])
SCHRITTE = [
    # --- 1  Terrain model ---------------------------------------------------
    ("A0", "project_val", "outputs/A0_parametersuche",
     [("files/phase1a_dtm_ganzflaeche.R", "WEITER <- TRUE")]),
    ("B01", "project", OP + "B01_gelaende", [(FP + "phase1_dtm.R", ""), (FP + "phase2_preprocessing.R", "")]),
    ("B00", "project", OP + "B00_dtm_wahl",
     [(FP + "phase1b_dtm_evaluation.R", ""), (FP + "pruefe_dtm_wahl.R", "")]),
    # --- 2  Calibration area --------------------------------------------------
    ("A1", "project_val", "outputs/A1_vorverarbeitung",
     [("files/phase2b_segmentation_quality.R", "source('files/phase1_2_preprocessing.R')"),
      ("files/pruefe_segmentierung.R", "")]),
    ("A2", "project_val", "outputs/A2_detektion_parametertest_6.2",
     [("files/" + s, "") for s in ["tree_tilt_RANSAC_Cylinder_val.R", "reconstruct_li2012_field_matching.R",
                                   "phase2d_stem_only_ransac.R"]]
     + [(CAL + "grid_presegmented_aligned.R", "")]),
    ("A2S", "project_val", "outputs/A2S_dtm_sensitivitaet", [("files/dtm_sensitivitaet_ransac.R", "")]),
    ("A2W", "project", OP + "B03_detektion", [(FP + "setze_arbeitspunkte.R", "")]),
    ("A2R", "project_val", "outputs/A2_detektion_parametertest_6.2",
     [(CAL + s, "") for s in ["rerun_segfree_at_grid_optimum.R", "render_optimum_presegmented.R",
                              "make_optimum_stats.R"]]),
    ("A2P", "project", OP + "B03_detektion", [(FP + "pruefe_arbeitspunkte.R", "")]),
    ("A3", "project_val", "outputs/A3_subsampling_6.6",
     [("files/run_phase5_kalibrierflaeche.R", ""), ("files/phase5_oat_presegmented.R", "")]),
    # --- 3  Application area --------------------------------------------------
    ("B02", "project", OP + "B02_dtm_kapitel_6.1", [(FP + "chapter_terrain/terrain_quality_stats.R", "")]),
    ("B03", "project", OP + "B03_detektion",
     [(FP + s, "") for s in ["phase2d_stem_only_ransac.R", "phase2d_control_tol015.R",
                             "phase2d_tol010_min50_thesiscloud.R", "phase2d_gridoptimum_thesiscloud.R",
                             "phase2d_stemonly_gridoptimum.R"]]
     + [(FP + "phase3_tilt_gridoptimum.R", "HARMONISED <- TRUE")]),
    ("S0", "project", OP + "S20261027/MCC_TIN", [(FP + "study_20261027/prepare_mcc.R", "")]),
    ("S1A", "project", OP + "S20261027", [
        (FP + "study_20261027/run_a.R", "STUDY_FILTER <- 'CSF'; STUDY_AREA <- 'calibration'"),
        (FP + "study_20261027/run_a.R", "STUDY_FILTER <- 'MCC'; STUDY_AREA <- 'calibration'"),
        (FP + "study_20261027/run_a.R", "STUDY_FILTER <- 'MCC'; STUDY_AREA <- 'application'")]),
    ("S1B", "project", OP + "S20261027", [
        (FP + "study_20261027/run_b.R", "STUDY_CASE <- 'B_MCC_K'"),
        (FP + "study_20261027/run_b.R", "STUDY_CASE <- 'B_MCC_A50'")]),
    ("S2", "project", OP + "S20261027/comparison", [(FP + "study_20261027/summarise.R", "")]),
    # --- 4  Variants of Method A, method comparison, tilt and microrelief ---------
    ("V_CAL", "project", VROOT, [(FP + "study_20261027/run_a_variant.R",
      "STUDY_FILTER <- '%s'; STUDY_SETTING <- '%s'; STUDY_PCA <- '%s'; STUDY_AREA <- 'calibration'"
      % (flt, cfg["setting"], pca["pca_id"])) for flt in ("CSF", "MCC") for cfg in A_CONFIGS for pca in A_PCA]),
    ("V_PLAN", "project", VROOT, [(FP + "study_20261027/plan_application_variants.R", "")]),
    ("V_APP", "project", VROOT, [(FP + "study_20261027/run_a_application_variants.R", "")]),
    ("V_SEL", "project", VROOT, [(FP + "study_20261027/analyse_a_variants.R", "")]),
    ("V_AB", "project", VROOT,
     [(FP + "make_chapter_method_comparison.R", "SEG_VARIANT <- 'gridoptimum'"), (FP + "make_rejection_reasons.R", "")]
     + [(C63 + s, "") for s in ["extract_crown_centroids.R", "make_chapter_63_figures_tables.R",
                                "min_inliers_two_tolerances.R", "parameter_grid_statistics.R", "tile_pattern_test.R",
                                "field_rmse_gridoptimum.R"]]),
    ("V_MIC", "project", VROOT, [(FP + "study_20261027/run_microrelief_dtm.R", "STUDY_FILTER <- 'CSF'"),
                                 (FP + "study_20261027/run_microrelief_dtm.R", "STUDY_FILTER <- 'MCC'"),
                                 (FP + "study_20261027/compare_microrelief_dtm.R", "")]),
    # --- 5  Segmentation comparison, subsampling, Dalponte on the application area
    ("D_CAL", "project", OP + "S20261028_Kalibrierung",
     [(FP + "study_20261028/run_dalponte_calibration.R", "")]),
    ("SUB", "project", OP + "S20261028_Kalibrierung",
     [(FP + "study_20261028/run_subsampling_calibration.R", "")]),
    ("D_APP", "project", OP + "S20261028_Dalponte_Anwendung",
     [(FP + "study_20261028/run_dalponte_application.R", ""),
      (FP + "study_20261028/run_dalponte_application_best.R", "")]),
    # --- 6  ALS datasets and sensor comparison ----------------------------------
    ("B07", "project", OP + "B07_als",
     [(FP + d + "/" + s, v) for d in ALS_DATASETS for s, v in [
         ("phase6_1_dtm.R", ""), ("phase6_2_normalize_chm.R", ""),
         ("phase6_3a_segmentation_ransac.R", "RUN_SEG_COMPARISON <- FALSE"),
         ("phase6_3b_stemonly_tiled_ransac.R", ""), ("phase6_4_compare_validate.R", ""),
         ("phase6_5_results_report.R", "")]]
     + [(FP + "ALS/phase6_7_gesamtvergleich.R", ""), (FP + "ALS/phase6_7b_sensor_vergleich.R", "")]),
    ("B08", "project", OP + "B08_sensorvergleich",
     [(FP + "cross_sensor/phase7_0_dtm_multires.R", ""), (FP + "cross_sensor/phase7_1_ground_comparison.R", "")]),
    ("DENS", "project", "outputs_production",
     [(FP + "study_20261106_dichte/run_uav_ausduennung_als.R", ""),
      (FP + "study_20261106_dichte/feldbaeume_dichte.R", ""),
      (FP + "study_20261106_dichte/run_uav_ausduennung_als_inlier.R", ""),
      (FP + "study_20261106_dichte/feldbaeume_dichte.R", "DICHTE_BASE <- 'S20261106_UAV_ALS_Dichte_ALSInlier'")]),
]


def umgebung(schritte):
    f = os.path.join(LAUF, "UMGEBUNG.txt")
    pakete = ["lidR", "terra", "sf", "dplyr", "tidyr", "ggplot2", "clue", "RANSAC", "future", "future.apply",
              "data.table", "patchwork", "rgl", "EBImage", "readxl"]
    code = ("cat(R.version.string, '\\n'); for (p in c(%s)) cat(p, tryCatch(as.character(packageVersion(p)), "
            "error = function(e) 'missing'), '\\n')" % ", ".join("'%s'" % p for p in pakete))
    r = subprocess.run([RSCRIPT, "-e", code], capture_output=True, text=True, env=UMGEBUNG)
    os.makedirs(LAUF, exist_ok=True)
    with open(f, "a", encoding="utf-8") as fh:
        fh.write("== %s  steps: %s\n%s\nPython %s\n%s\n" % (
            time.strftime("%Y-%m-%d %H:%M:%S"), " ".join(schritte), RSCRIPT, sys.version.split()[0], r.stdout))


def pruefen():
    skripte = [os.path.join(w, f) for r in ("project", "project_val") for w, _, fs in os.walk(os.path.join(NEU, r))
               for f in fs if f.endswith((".R", ".py")) and os.sep + "outputs" not in w]
    basis = {"base", "stats", "utils", "graphics", "grDevices", "methods", "parallel", "grid", "tools", "splines"}
    r_pak, r_opt = set(), set()
    for s in skripte:
        t = "\n".join(z for z in open(s, encoding="utf-8", errors="replace").read().splitlines()
                      if not z.lstrip().startswith("#"))
        if s.endswith(".R"):
            r_pak |= set(re.findall(r"(?:library|require)\(\s*([A-Za-z][\w.]*)\s*[,)]", t))
            r_pak |= set(re.findall(r"\b([A-Za-z][\w.]*)::", t))
            r_opt |= set(re.findall(r'(?:requireNamespace|has)\(\s*"([A-Za-z][\w.]*)"', t))
    r_pak -= basis
    r_opt -= basis
    code = "x <- rownames(installed.packages()); cat(x, sep = '\\n')"
    da = set(subprocess.run([RSCRIPT, "-e", code], capture_output=True, text=True, env=UMGEBUNG).stdout.split())
    fehlt_r = sorted((r_pak - r_opt) - da)
    fehlt_opt = sorted(r_opt - da)
    fehlt_ein = [e for e in EINGABEN if not os.path.exists(os.path.join(NEU, *e.split("/")))]
    fehlt_skript = sorted({"%s/%s" % (fl, s) for _, fl, _, sk in SCHRITTE for s, _ in sk
                           if not os.path.exists(os.path.join(NEU, fl, *s.split("/")))})
    frei = shutil.disk_usage(NEU).free / 1024 ** 3
    print("Rscript            : %s" % RSCRIPT)
    print("Python             : %s" % sys.version.split()[0])
    print("R packages         : %d required, missing: %s" % (len(r_pak - r_opt), ", ".join(fehlt_r) or "none"))
    print("R packages, used only if installed, missing: %s" % (", ".join(fehlt_opt) or "none"))
    print("Scripts            : missing: %s" % (", ".join(fehlt_skript) or "none"))
    print("Input data         : missing: %s" % (", ".join(fehlt_ein) or "none"))
    print("Free disk space    : %.0f GB" % frei)
    return not (fehlt_r or fehlt_ein or fehlt_skript)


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
                raise OSError("File changed while computing its checksum: " + p)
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
        if id_ in ("V_AB", "V_MIC"):
            # Results of the variant study are written to S20261027_Varianten.
            child_env["STUDY_VARIANT_REPORT"] = "1"
        if id_ == "V_AB":
            child_env["RGL_USE_NULL"] = "TRUE"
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
            # An unreadable log of another process does not fail this step.
            if drin or not p.lower().endswith(".log"):
                blocking_audit_errors.append(audit_errors[-1])
        zeilen.append([time.strftime("%Y-%m-%d %H:%M:%S"), id_, ordner, skript, vorspann,
                       relative, nachher[p][0], digest,
                       "yes" if drin else "NO", "new" if p not in vorher else "changed"])
    minuten = (time.time() - t0) / 60
    anhaengen("STATUS.csv", ["start", "step", "nr", "script", "setting", "return_code", "minutes", "files",
                             "outside_step_folder", "log"],
              [[beginn, id_, nr, skript, vorspann, rc, "%.1f" % minuten, len(zeilen), len(fremd),
                os.path.relpath(log, NEU).replace("\\", "/")]])
    anhaengen("AUSGABEN.csv", ["time", "step", "step_folder", "script", "setting", "file", "bytes", "sha256",
                               "in_step_folder", "kind"], zeilen)
    if audit_errors:
        anhaengen("PROTOKOLLFEHLER.csv", ["time", "step", "nr", "file", "error_type", "error", "script_return_code"],
                  audit_errors)
    print("  %-55s %s  %d files  %.1f min" % (skript + (" [" + vorspann + "]" if vorspann else ""),
                                            "ok" if rc == 0 else "ERROR %d" % rc, len(zeilen), minuten))
    for p in fremd:
        print("    outside the step folder: " + p)
    if audit_errors:
        for error in audit_errors:
            print("    CHECKSUM MISSING: %s (%s)" % (error[3], error[5]))
        print("    Return code %d is kept in STATUS.csv, read errors in PROTOKOLLFEHLER.csv." % rc)
        if blocking_audit_errors:
            return rc if rc else 3, log
        print("    WARNING: only logs of other processes affected, the step continues.")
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
            print("%-6s %-12s %-45s %d script calls" % (id_, flaeche, ordner, len(skripte)))
        print("%d script calls, %s" % (n, RSCRIPT))
        sys.exit(0)
    for a in args:
        if a not in ids:
            sys.exit("Unknown step: %s (possible: %s)" % (a, ", ".join(ids)))
    if ab > 1 and len(args) != 1:
        sys.exit("--ab requires exactly one step")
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
                    sys.exit("Stopped, log: " + log)
    if fehler:
        print("\n%d calls failed:" % len(fehler))
        for f in fehler:
            print("  " + f)
        sys.exit(1)
