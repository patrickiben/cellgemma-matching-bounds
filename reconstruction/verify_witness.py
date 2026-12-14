from pathlib import Path
import json,hashlib,csv,sys,itertools,collections
from fractions import Fraction
import numpy as np
if not __debug__:raise RuntimeError('assertions required')
d,out,m=map(Path,sys.argv[1:]); h=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
pins=json.loads(m.read_text())
for f,v in pins.items():assert h(d/f)==v
assert h(Path(__file__).parent/'geometry.py')==pins["geometry.py"]
assert json.loads((out/'origin.json').read_text())['inputs']==pins
def rows(k):return list(csv.DictReader((d/k).open()))
cohort=rows('cohort.csv');masks=rows('designs.csv')
costs=np.load(d/'costs.npz',allow_pickle=False)
x={};g=collections.defaultdict(list)
for idx,r in enumerate(cohort):
 g[r['fold']].append(idx)
 if r['can_change']=='1':
  a,b=costs[f'i{idx}k1'].tolist()
  def integral(v):
   i,j=v.as_integer_ratio()
   assert (2**54)%j==0
   return i*(2**54//j)
  x[idx]=[[integral(l)-integral(t) for l,t in zip(u,v,strict=True)] for u,v in zip(a,b,strict=True)]
assert len(x)==57
def check(w,n,cells):
 z,p,u,v=w
 assert sorted(p)==list(range(n)) and len(u)==len(v)==n and all(type(i)==int for i in [z,*u,*v,*p])
 val=num=0
 for i,j,a in cells:
  assert u[i]+v[j]>=a
  if p[i]==j:val+=a;num+=1
 assert num==n and val==z==sum(u)+sum(v)
 return z
def read(s):
 with (out/(fold+s)).open() as f:
  for line in f:yield json.loads(line)
scores=json.loads((out/'scores.json').read_text());tc=te=total=0
for fold in sorted(g):
 z={}
 for (i,block,ii,w),(j,b,jj,neg,pos) in zip(read('.jsonl'),read('.known.jsonl'),strict=True):
  assert (i,block,ii)==(j,b,jj)
  key=(i,tuple(ii));assert key not in z and i in g[fold] and set(ii)<=set(g[b]) and b!=fold
  a=x[i];n=len(ii);m=len(g[b]);off=n
  links=[(r,n+s,a[l][t]) for r,l in enumerate(ii) for s,t in enumerate(g[b])]
  upper=check(w,n+m,itertools.chain(links,((s,r,-v) for r,s,v in links),((r,r,0) for r in range(n,n+m))))
  adj=[(r,s,a[l][t]) for r,l in enumerate(ii) for s,t in enumerate(ii)]
  low=-check(neg,n,((r,s,-v) for r,s,v in adj));high=check(pos,n,adj)
  nom=sum(a[l][l] for l in ii)
  assert low<=nom<=high and high-low<=upper
  degrees=[sum(max(L)-min(L) for L in [[a[l][t]-a[h0][t] for t in g[b]] for h0 in ii]) for l in ii]
  assert upper<=min(degrees)
  z[key]=(upper,low-nom,high-nom,min(degrees),Fraction(sum(degrees),n))
  tc+=1
 test=sorted(set(x)&set(g[fold])); train=set(range(65))-set(g[fold])
 result={}; seen=set()
 orig={i:sum(x[i][j][j] for j in train) for i in test}
 for row in [y for y in masks if y['fold']==fold]:
  j=int(row['index']);A=set(map(int,row['mask'].split('|')))
  for i in test:
   def a(t):return int(cohort[i]['rule']) if t==0 else int(t>0)
   for k,U in enumerate((A,train-A)):
    keys=[(i,tuple(t for t in g[b] if t in U)) for b in g if b!=fold]
    seen.update(keys)
    cost,dl,dh,best,avg=map(sum,zip(*(z[l] for l in keys)))
    lo=orig[i]+dl;hi=orig[i]+dh
    result[j,i,k]=(lo,hi,int(a(lo)==a(hi)),cost,best,avg)
 assert seen==set(z)
 for j,i,k,lo,hi,v in read('.intervals.jsonl'):
  assert result[j,i,k][:3]==(lo,hi,v);te+=1
 assert len(result)==344*len(test)*2
 amounts={j:tuple(map(sum,zip(*[result[j,i,k] for i in test for k in (0,1)]))) for j in range(1,345)}
 by={t["index"]:t for t in scores if t['fold']==fold}; assert len(by)==344
 for n,key in enumerate(['exact','min','avg'],3):
  for rank,j in enumerate(sorted(amounts,key=lambda t:amounts[t][n]),1):
   l,r,count,*_=amounts[j];a=by[j]
   assert (a[key],a['width'],a['stable'],a['denominator'])==(rank,r-l,count,2*len(train)*len(test)*2**54)
 print(fold,len(z),len(result),flush=True)
assert te==39216 and tc==sum(json.loads((out/'totals.json').read_text()).values())
for mode,row in json.loads((out/'stats.json').read_text())['all'].items():
 t=[r for r in scores if mode=='uniform' or r[mode]<=40]
 n=sum(2*r['n'] for r in t)
 vals=[sum(Fraction(r['width']*2*r['n'],r['denominator']) for r in t)/n,Fraction(sum(r['stable'] for r in t),n)]
 assert row['rational']==list(map(str,vals))
 print(mode,n,*map(float,vals))
print(tc,'unique robust optimizations,',3*tc,'dual checks,',te,'intervals')
