"""Move previous ALS result folders into a recoverable, bounded archive once."""
from pathlib import Path
from datetime import datetime
import hashlib,json,shutil
root=Path(__file__).resolve().parents[1].resolve()
outputs=(root/'project/outputs_production').resolve()
state_path=root/'_lauf/ALS_CSF_MCC_ARCHIV_20261028.json'
sources=sorted((root/'project/files_production').glob('ALS*/config_als.R'))
signature={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}
if state_path.exists():
    state=json.loads(state_path.read_text(encoding='utf-8'))
    if state['source_sha256']!=signature:raise SystemExit('ALS configuration changed after archive planning; review before continuing')
else:
    archive=root/'_lauf/archiv'/('ALS_vor_CSF_MCC_'+datetime.now().strftime('%Y%m%d_%H%M%S'))
    state={'source_sha256':signature,'archive':str(archive),'completed':[],
           'planned':[name for name in ('B07_als','B08_sensorvergleich','B09_als_kapitel_6.7_6.8') if (outputs/name).exists()]}
    state_path.write_text(json.dumps(state,indent=2),encoding='utf-8')
for name in state['planned']:
    if name in state['completed']:continue
    source=(outputs/name).resolve();target=(Path(state['archive'])/name).resolve()
    # Check exact absolute bounds before moving any directory recursively.
    if source.parent!=outputs or not source.is_relative_to(root):raise SystemExit('Unsafe archive source: '+str(source))
    if not target.is_relative_to(root/'_lauf/archiv'):raise SystemExit('Unsafe archive destination: '+str(target))
    if target.exists() and source.exists():raise SystemExit('Both source and archive exist; inspect: '+str(source))
    if source.exists():
        target.parent.mkdir(parents=True,exist_ok=True)
        print(f'Archive {source} -> {target}',flush=True)
        shutil.move(str(source),str(target))
    elif not target.exists():raise SystemExit('Archive source and destination missing: '+name)
    state['completed'].append(name)
    state_path.write_text(json.dumps(state,indent=2),encoding='utf-8')
print('Previous ALS outputs retained at',state['archive'])
