from geometry import *
import json,csv,sys
from pathlib import Path
def write(f,z):
 with f.open("x") as h:json.dump(z,h,indent=2)
S=2**54
def ints(x):
    y=x*S
    assert np.isfinite(y).all() and np.max(abs(y))<2**56 and np.all(y==np.rint(y))
    return y.astype(np.int64)
def savecsv(path,lines):
    with path.open('x') as f:
        w=csv.DictWriter(f,fieldnames=list(lines[0]));w.writeheader();w.writerows(lines)
def load(root,name):
    ledger=list(csv.DictReader((Path.cwd()/'study'/name/'decisions.csv').open()))
    g=np.array([z['fold'] for z in ledger]);n=len(g)
    gates=[gate(Fraction(int(z['missing_N']),126),Fraction(int(z['missing_M']),126),Fraction(1,20)) for z in ledger]
    assert gates==[(int(z['rule']),bool(int(z['can_change']))) for z in ledger]
    with np.load(root/name/'costs.npz') as f:
        c=ints(np.array([[f[f'i{i}k{k}'] for i in range(n)] for k in (0,1)]))
    return ledger,g,gates,c
def block(a,hit):return a[np.ix_(hit,hit)].tolist()
