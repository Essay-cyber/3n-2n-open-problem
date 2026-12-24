import sys,json
from pathlib import Path
d=json.loads(Path('bands114.json').read_text(encoding='utf8'))
a=[list(map(int,l.split())) for l in Path(sys.argv[1]).read_text(encoding='ascii').splitlines()]
if (len(a),a,d['goal'],d['low'],d['cut'])!=(190,d['bands'],1779700,44739275,300000000):
    raise SystemExit('band data mismatch')
print('F114 190 bands and endpoints match')
