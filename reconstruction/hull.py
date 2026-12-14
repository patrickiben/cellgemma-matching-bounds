"""Exact small-weight envelope for these fixed margins after solver-free verification."""
from fractions import Fraction as Q
from pathlib import Path
import json,sys,csv
from itertools import product
if not __debug__:raise RuntimeError('assertions required')
p=Path(sys.argv[1])
s=json.load(open(p/'stress/summary.json'));r=json.load(open(p/'stress/radii.json'));v=json.load(open(p/'verified.json'));rows=list(csv.DictReader((p/'decisions.csv').open()))
assert v['changes']==[8,11] and v['driver']==39 and len(r)==130
assert r[16]['t']==[8,0] and r[22]['t']==[11,0] and r[79]['t']==[39,1]
a,b,c=[Q(r[j]['radius']) for j in [16,22,79]];end=Q(12,100)
assert all(not r[j]['closed'] for j in [16,22,79])
assert a<b<c<end and b==Q(v['first_zero_open']) and c==Q(v['first_negative_open'])
assert min(map(Q,v['opposite_open'].values()))>end
# Lower bound: no negative from 8,11 until their own reversal, no new loss before c.
assert {tuple(t['t']) for t in r if t['radius'] and Q(t['radius'])<=end}=={(8,0),(8,1),(11,0),(11,1),(39,1)}
loss=lambda i,a:Q(float(rows[i]['loss_'+a]))
x,y,z=[(loss(i,'N')-loss(i,'M'))/65 for i in [8,11,39]]
assert x>y>0>z and Q(s['nominal']['gain'])==x+y
result=[]
for l,h,key,expect in [(Q(),a,None,x+y),(a,b,'switch8_0',y),(b,c,'switch11_0',Q(0)),(c,end,'new',z)]:
 if key:
  witness=s[key]
  assert Q(witness['at'])==l and Q(witness['until'])>h and Q(witness['right']['gain'])==expect
  assert Q(witness['exact']['gain'])==Q(result[-1]['mean'])
 result.append(dict(left=str(l),left_included=key is None,right_included=True,right=str(h),mean=str(expect),percent=float(h*100),gain=float(expect),witness=key))
for tag,e in [('switch11_0',Q(14,1000)),('new',end)]:
 assert Q(s[tag]['at'])<e<Q(s[tag]['until'])
 print(tag,[(t['t'],float((t['d']+e*Q(u))/(t['m']*2**54))) for u,t in zip(s[tag]['delta'],r,strict=True) if t['t'][0] in (8,11,39)])
print(result)
with Path(sys.argv[2]).open('x') as f:json.dump(result,f,indent=2)
