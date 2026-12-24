from pathlib import Path
from subprocess import run
import sys, tempfile, shutil
temp=tempfile.TemporaryDirectory()
here=Path(temp.name)/'prior'
shutil.copytree(Path(__file__).resolve().parent/'prior',here)
ori={f:f.read_bytes() for f in here.glob('mom*.jsonl')}
for name in ['dual','witness','checkmin','adjacent','shifts','verifymix','lift2']:
    out=run([sys.executable,'-S','-B',name+'.py'],cwd=here,capture_output=True,check=True)
    if out.stdout.decode().splitlines()!=(here/(name+'.log')).read_text(encoding='utf-8-sig').splitlines():raise ValueError(name)
    print(name,'log matches',flush=True)
for f,v in ori.items():
    if f.read_bytes()!=v:raise ValueError(f.name)
    print(f.name,'bytewise identical',flush=True)
temp.cleanup()
print('PRIOR PASS')
