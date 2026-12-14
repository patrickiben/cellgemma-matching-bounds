"""Two actions in order naive and memory. Scores and boundaries are rational."""
from fractions import Fraction as F
from math import isfinite
from pathlib import Path
import json,hashlib,numpy as np
def hashfile(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def contract(project):
    pins=json.loads((project/'locked_inputs.json').read_text())
    if any(hashfile(project/k)!=v for k,v in pins.items()):raise ValueError("locked input changed")
    return json.loads((project/'contract.json').read_text())
def decision(zeros,genes,bound,preferred=None):
    if len(zeros)!=2 or genes<=0 or any(int(z)!=z or z<0 or z>genes for z in zeros):
        raise ValueError('invalid measurements')
    b=F(str(bound))
    if not 0<=b<=1:raise ValueError('invalid bound')
    s=[F(int(z),genes) for z in zeros]
    base=int(s[1]>s[0]); gap=abs(s[1]-s[0])
    reachable=gap<2*b
    approved=type(preferred) in (int,np.int64,np.int32) and preferred in (0,1)
    u=[min(F(1),max(F(0),v+(b if preferred==j else -b))) for j,v in enumerate(s)] if approved else s
    chosen=base if u[0]==u[1] else int(u[1]>u[0])
    if not reachable and chosen!=base:raise ArithmeticError('locked order changed')
    return base,chosen,reachable
def propose(deltas):
    # delta = forecast loss if revealing naive minus loss if revealing memory
    return [None if x is None or not isfinite(x) or x==0 else int(x>0) for x in deltas]
