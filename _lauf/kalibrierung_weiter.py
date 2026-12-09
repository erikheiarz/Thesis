"""Serial, separately logged calibration and density extension; user starts it."""
from pathlib import Path
from datetime import datetime
import argparse, atexit, csv, hashlib, json, os, subprocess, sys

root=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser()
parser.add_argument('--ab',type=int,default=1,choices=range(1,8))
parser.add_argument('--pruefen',action='store_true')
args=parser.parse_args()
rscript=Path(r'C:\Program Files\R\R-4.6.1\bin\Rscript.exe')
project=root/'project'
sub=project/'outputs_production/S20261028_Kalibrierung/subsampling'
env=os.environ.copy();env.update(RGL_USE_NULL='TRUE',STUDY_VARIANT_REPORT='1',STUDY_SUBSAMPLING_ROOT=str(sub))
env.pop('STUDY_TEST_ROOT',None)
for key in list(env):
    if key.startswith('STUDY_') and key not in ('STUDY_VARIANT_REPORT','STUDY_SUBSAMPLING_ROOT'):
        env.pop(key,None)

def active_runs():
    query="Get-CimInstance Win32_Process | Where-Object { $_.Name -in @('python.exe','pythonw.exe','Rscript.exe','R.exe','Rterm.exe','Rgui.exe') } | Select-Object ProcessId,Name,CommandLine | ConvertTo-Json -Compress"
    raw=subprocess.check_output(['powershell.exe','-NoProfile','-Command',query],text=True,encoding='utf-8',errors='replace')
    data=json.loads(raw) if raw.strip() else []
    if isinstance(data,dict):data=[data]
    active=[]
    for p in data:
        if p['ProcessId']==os.getpid():continue
        cmd=p.get('CommandLine')
        if cmd is None: raise SystemExit('Process command line unavailable; cannot exclude a parallel run')
        if p.get('Name','').lower() in ('r.exe','rterm.exe','rgui.exe','rscript.exe') or 'rscript.exe' in cmd.lower() or any(k in cmd.replace('\\','/').lower() for k in ('_lauf/lauf.py','_lauf/kalibrierung_weiter.py')):
            active.append(p)
    return active

required=[rscript,root/'_lauf/A_VARIANTEN_20261027.csv',root/'_lauf/A_PCA_STUFEN_20261027.csv',
 project/'files_production/study_20261028/common.R',
 project/'outputs_production/S20261027_Varianten/comparison/calibration_selection.csv',
 root/'project_val/outputs/A2_detektion_parametertest_6.2/stem_only/grid_zone_1m/grid_best_by_zone.csv']
missing=[str(p) for p in required if not p.is_file()]
if missing: raise SystemExit('Missing inputs: '+', '.join(missing))
if args.pruefen:
    for name in ('common.R','run_dalponte_calibration.R','run_subsampling_calibration.R','plots_calibration_subsampling.R','workflow_extension.R'):
        command=[str(rscript),'-e',f"parse(file='files_production/study_20261028/{name}'); cat('Syntax OK\\n')"]
        result=subprocess.run(command,cwd=project,env=env,stdout=subprocess.DEVNULL)
        if result.returncode: raise SystemExit(result.returncode)
    for name in ('ALS','ALS_2025_G','ALS_2023_680','ALS_2025_680','ALS_2025_R'):
        for script in ('config_als.R','phase6_1_dtm.R'):
            result=subprocess.run([str(rscript),'-e',f"invisible(parse(file='files_production/{name}/{script}'))"],cwd=project,env=env)
            if result.returncode:raise SystemExit(result.returncode)
    result=subprocess.run([str(rscript),'-e',"stopifnot(identical(as.numeric(formals(lidR::mcc)$s),1.5),identical(as.numeric(formals(lidR::mcc)$t),0.3))"],cwd=project,env=env)
    if result.returncode:raise SystemExit(result.returncode)
    print('Inputs, 15 R source files and MCC defaults verified. No scientific fits started.')
    raise SystemExit(0)
review=root/'_lauf/DALPONTE_ANWENDUNG_BEWERTUNG_20261028.json'
main_policy=root/'_lauf/HAUPTAUSWERTUNG_LI2012_20261028.json'
li2012_authorized=main_policy.exists() and json.loads(main_policy.read_text(encoding='utf-8')).get('li2012_downstream_authorized') is True
if review.exists() and json.loads(review.read_text(encoding='utf-8')).get('status')!='approved_for_downstream' and not li2012_authorized:
    raise SystemExit('STOP: Dalponte application supplement must be reviewed jointly before subsampling or ALS. Use dalponte_anwendung.py for the separate supplement only.')
if (root/'_lauf/VARIANTEN_UMBAU_AKTIV.txt').exists():raise SystemExit('Implementation/review still active; do not start yet')
if active_runs(): raise SystemExit('A Python/R calculation is still active. Let it finish; no second run was started.')
lock=root/'_lauf/KALIBRIERUNG_20261028.lock'
try:
    fd=os.open(lock,os.O_WRONLY|os.O_CREAT|os.O_EXCL)
except FileExistsError:
    raise SystemExit('Run lock exists: '+str(lock)+'. Check active processes before removing a stale lock.')
with os.fdopen(fd,'w',encoding='utf-8') as stream:stream.write(str(os.getpid()))
def unlock():
    if lock.exists() and lock.read_text(encoding='utf-8')==str(os.getpid()):lock.unlink()
atexit.register(unlock)
runtime_stamp=datetime.now().strftime('%Y%m%d_%H%M%S_%f')
runtime=root/'_lauf/protokolle'/('CAL28_runtime_'+runtime_stamp+'.json');runtime.parent.mkdir(exist_ok=True)
version_code="cat(R.version.string,'\\n'); for(p in c('lidR','sf','terra','RANSAC','dplyr','clue','ggplot2')) cat(p,as.character(packageVersion(p)),'\\n'); cat(capture.output(RNGkind()),sep='\\n')"
versions=subprocess.run([str(rscript),'-e',version_code],cwd=project,env=env,capture_output=True,text=True,encoding='utf-8',errors='replace',check=True)
runtime.write_text(json.dumps({'python':sys.version,'python_executable':sys.executable,'R_and_packages':versions.stdout,
 'source_sha256':{str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in (project/'files_production/study_20261028').glob('*') if p.is_file()},
 'resume_stage':args.ab},indent=2),encoding='utf-8')
steps=[
 ('Dalponte: 24 calibration cases and segmenter comparison',[str(rscript),'files_production/study_20261028/run_dalponte_calibration.R']),
 ('Calibration figures',[str(rscript),'files_production/study_20261028/plots_calibration_subsampling.R']),
 ('Density experiment with calibration-selected workflows',[str(rscript),'files_production/study_20261028/run_subsampling_calibration.R']),
 ('Updated density figures',[str(rscript),'files_production/study_20261028/plots_calibration_subsampling.R']),
 ('Preserve previous ALS outputs',[sys.executable,'-u','-X','utf8','../_lauf/archive_previous_als.py']),
 ('ALS with CSF/MCC and downstream outputs',[sys.executable,'-u','-X','utf8','../_lauf/lauf.py','B07','B08','B09']),
 ('All revised chapters and checks',[sys.executable,'-u','-X','utf8','../_lauf/lauf.py','V_K'])]
logs=root/'_lauf/protokolle';logs.mkdir(exist_ok=True)
status=root/'_lauf/STATUS_KALIBRIERUNG_20261028.csv'
for number,(title,command) in enumerate(steps,1):
    if number<args.ab:continue
    stamp=datetime.now().strftime('%Y%m%d_%H%M%S_%f')
    log=logs/f'CAL28_{number:02d}_{stamp}.log'
    print(f'[{number}/7] {title}',flush=True)
    with log.open('w',encoding='utf-8') as stream:
        if command:
            rc=subprocess.call(command,cwd=project,env=env,stdout=stream,stderr=subprocess.STDOUT)
    exists=status.exists()
    with status.open('a',encoding='utf-8',newline='') as stream:
        writer=csv.writer(stream)
        if not exists:writer.writerow(['time','step','title','returncode','log'])
        writer.writerow([stamp,number,title,rc,str(log)])
    print(f'  returncode={rc}; {log}',flush=True)
    if rc:raise SystemExit(rc)
print('Calibration, density, ALS and all revised chapter checks complete.',flush=True)
