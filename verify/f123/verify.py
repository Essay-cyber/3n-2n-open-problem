from pathlib import Path
from hashlib import sha256
top=Path(__file__).resolve().parent
lines=(top/'SHA256SUMS.txt').read_text(encoding='utf8').splitlines()
for line in lines:
    digest,name=line.split('  ',1)
    p=(top/name).resolve()
    if top not in p.parents or sha256(p.read_bytes()).hexdigest()!=digest:raise SystemExit('mismatch '+name)
print(len(lines),'files verified')
