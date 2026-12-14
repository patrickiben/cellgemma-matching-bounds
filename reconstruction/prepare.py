from pathlib import Path
import json,hashlib,shutil
s=Path(__file__).resolve().parent;w=Path.cwd();d=w/'audit_inputs';d.mkdir()
items={'costs.npz':w/'study/main/costs.npz','cohort.csv':w/'study/main/decisions.csv','designs.csv':w/'crt/designs.csv','geometry.py':s/'geometry.py'}
def dig(p):return hashlib.sha256(p.read_bytes()).hexdigest()
pins={k:dig(v) for k,v in items.items()}
for k,p in items.items():
 shutil.copyfile(p,d/k);assert dig(d/k)==pins[k]
with (w/'audit_manifest.json').open('x') as h:json.dump(pins,h,indent=2)
