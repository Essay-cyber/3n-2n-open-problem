"""Run a packaged verification script with standard Python only and no socket/subprocess calls."""
import sys
def local_only(event,args):
    if event.startswith(('socket.', 'subprocess.', 'os.spawn','os.exec','ctypes.')) or event=='os.system':
        raise PermissionError('offline checks')
sys.addaudithook(local_only)
from pathlib import Path
import runpy
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
targets=('estimate72.py','rank75.py','audit72.py')
for name in (sys.argv[1:] or targets):
    if name not in targets:raise ValueError(name)
    runpy.run_path(str(base/name),run_name="__main__")

