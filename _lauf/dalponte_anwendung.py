"""Run only the separately stored application supplement; stop for human review."""
from pathlib import Path
from datetime import datetime
import argparse,ast,atexit,csv,json,os,subprocess,sys

root=Path(__file__).resolve().parents[1];project=root/'project'
rscript=Path(r'C:\Program Files\R\R-4.6.1\bin\Rscript.exe')
parser=argparse.ArgumentParser();parser.add_argument('--pruefen',action='store_true');parser.add_argument('--ab',type=int,choices=(1,2),default=1)
args=parser.parse_args()
env=os.environ.copy()
for key in list(env):
 if key.startswith('STUDY_') or key in ('ALS_PROJECT_DIR','ALS_PROJECT_VAL_DIR','PROJECT_DIR','TEILWEISE'):env.pop(key,None)
env['RGL_USE_NULL']='TRUE'
names=('run_dalponte_application.R','run_dalponte_application_case.R','plot_dalponte_application.R')
if args.pruefen:
 for name in names:
  subprocess.run([str(rscript),'-e',f"invisible(parse(file='files_production/study_20261028/{name}'))"],cwd=project,env=env,check=True)
 check="source('files_production/study_20261028/common.R'); d<-read.csv(variant_out('comparison','application_plan.csv')); stopifnot(nrow(d)==12L,all(d$filter %in% c('CSF','MCC')),all(table(d$filter)==6L),all(d$max_z_gap==.5)); x<-collect_variant_a('application',d); stopifnot(length(x$counts)==12L); cat('Twelve unchanged Li2012 reference cases verified; no scientific fits started\\n')"
 subprocess.run([str(rscript),'-e',check],cwd=project,env=env,check=True);raise SystemExit(0)
if (root/'_lauf/VARIANTEN_UMBAU_AKTIV.txt').exists():raise SystemExit('Implementation still active')
# Reuse the current process guard without executing the old starter's main body.
tree=ast.parse((root/'_lauf/kalibrierung_weiter.py').read_text(encoding='utf-8'))
guard=next(x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name=='active_runs')
exec(compile(ast.Module(body=[guard],type_ignores=[]),'existing_process_guard','exec'),globals())
if active_runs():raise SystemExit('Active Python/R calculation detected; no second run started')
lock=root/'_lauf/KALIBRIERUNG_20261028.lock'
try:fd=os.open(lock,os.O_WRONLY|os.O_CREAT|os.O_EXCL)
except FileExistsError:raise SystemExit('Run lock exists; check active processes first: '+str(lock))
with os.fdopen(fd,'w',encoding='utf-8') as f:f.write(str(os.getpid()))
def unlock():
 if lock.exists() and lock.read_text(encoding='utf-8')==str(os.getpid()):lock.unlink()
atexit.register(unlock)
gate=root/'_lauf/DALPONTE_ANWENDUNG_BEWERTUNG_20261028.json'
state={'status':'running','started':datetime.now().isoformat(),'joint_review_required':True,'subsampling_allowed':False,'als_allowed':False}
gate.write_text(json.dumps(state,indent=2),encoding='utf-8')
logs=root/'_lauf/protokolle';logs.mkdir(exist_ok=True)
status=root/'_lauf/STATUS_DALPONTE_ANWENDUNG_20261028.csv'
for number,(title,script) in enumerate((('Twelve supplementary application cases and paired comparisons',names[0]),('Supplementary tables and figures',names[2])),1):
 if number<args.ab:continue
 stamp=datetime.now().strftime('%Y%m%d_%H%M%S_%f');log=logs/f'DALAPP28_{number:02d}_{stamp}.log'
 print(f'[{number}/2] {title}',flush=True)
 with log.open('w',encoding='utf-8') as f:
  rc=subprocess.call([str(rscript),'files_production/study_20261028/'+script],cwd=project,env=env,stdout=f,stderr=subprocess.STDOUT)
 exists=status.exists()
 with status.open('a',encoding='utf-8',newline='') as f:
  w=csv.writer(f)
  if not exists:w.writerow(['time','step','title','returncode','log'])
  w.writerow([stamp,number,title,rc,str(log)])
 print(f'returncode={rc}; {log}',flush=True)
 if rc:
  state.update(status='failed',failed_stage=number,log=str(log));gate.write_text(json.dumps(state,indent=2),encoding='utf-8');raise SystemExit(rc)
state.update(status='awaiting_joint_review',completed=datetime.now().isoformat(),output=str(project/'outputs_production/S20261028_Dalponte_Anwendung'))
gate.write_text(json.dumps(state,indent=2),encoding='utf-8')
print('Supplement complete. STOP for joint review; subsampling and ALS were not started.',flush=True)
