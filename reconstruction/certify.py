"""Solver-free verification of actions, all support values, and full-cohort common shocks."""
import numpy as np,json,sys,csv,itertools
from fractions import Fraction as Q
from pathlib import Path
if not __debug__:raise RuntimeError('assertions required')
def check(rowsfile,costfile,saved,report):
 n=65;S=2**54; J=list(range(n))
 rows=list(csv.DictReader(rowsfile.open()))
 assert list(map(lambda r:int(r['dev_id']),rows))==J,'identity/order'
 labs=[r['fold'] for r in rows];groups={h:[i for i in J if labs[i]==h] for h in set(labs)}
 assert len(groups)==6
 def get(k):return json.load((saved/(k+'.json')).open())
 cert=get('certs');radii=get('radii');summary=get('summary');swaps=get('swaps')
 keys=list(itertools.product(J,(0,1)))
 def asint(x):
  a,b=x.as_integer_ratio();assert S%b==0
  return a*(S//b)
 C={};D={};gaps={};L={}
 with np.load(costfile) as data:
  assert sorted(data.files)==sorted(f'i{i}k{k}' for i,k in keys),'cost census'
  for i,k in keys:
   a,b=data[f'i{i}k{k}'].tolist()
   assert len(a)==len(b)==65 and all(len(x)==n for x in a+b)
   c=[[asint(x)-asint(y) for x,y in zip(row,col,strict=True)] for row,col in zip(a,b,strict=True)]
   assert all((a[j][l]>0 and b[j][l]>0) if labs[j]==labs[l]!=labs[i] else a[j][l]==b[j][l]==0 for j in J for l in J)
   C[i,k]=c;D[i,k]=sum(r[j] for j,r in enumerate(c))
   gaps[i]=10*(int(rows[i]['missing_M'])-int(rows[i]['missing_N']))
   L[i]=[Q(float(rows[i]['loss_'+s])) for s in 'NM']
 def decision(i,x):
  v=gaps[i]+126*((x>0)-(x<0))
  return int(v>0 if v else gaps[i]>0)
 def at(t,p):return sum(C[t][j][p[j]] for j in J)
 for o in cert:
  i=o['i'];h=labs[i];p=o['p'];terms=o['terms']
  assert sorted(p)==J and all(labs[j]==labs[p[j]] and (labs[j]!=h or p[j]==j) for j in J),'permutation'
  assert set(o['certificates'])==set(groups)-{h} and all(t[0]==i for a,t in terms)
  total=0
  for lab,(z,pi,u,v) in o['certificates'].items():
   block=groups[lab];idx=range(len(block));assert sorted(pi)==list(idx)
   assert len(u)==len(v)==len(block) and all(type(x)==int for x in u+v+[z])
   assert all(p[j]==block[pi[a]] for a,j in enumerate(block))
   for l,j in enumerate(block):
    for r,k in enumerate(block):
     cost=sum(c*C[tuple(t)][j][k] for c,t in terms)
     assert -u[l]-v[r]>=cost,'infeasible bound'
     if p[j]==k:assert -u[l]-v[r]==cost,'slack selected arc'
   assert sum(u)+sum(v)==z,'dual sum'
   total-=z
  assert total==o['objective']==sum(a*at(tuple(t),p) for a,t in terms),'support value'
 def effects(vals):
  actions=[[decision(i,vals[i,k]) for i in J] for k in (0,1)]
  changed=[j for j in J if actions[0][j]!=actions[1][j]]
  delta=sum((L[i][actions[0][i]]-L[i][actions[1][i]] for i in J),Q())/n
  return dict(gain=str(delta),mean=float(delta),ids=changed,pair=[''.join(map(str,v)) for v in actions])
 nominal=effects(D);assert nominal==summary['nominal'],'contrast'
 assert len(radii)==len(keys)
 bounds={};rc={}
 for t,r in zip(keys,radii,strict=True):
  i,k=t;lo=cert[r['lo_id']];hi=cert[r['hi_id']]
  assert lo['terms']==[[-1,list(t)]] and hi['terms']==[[1,list(t)]]
  l,h=-lo['objective'],hi['objective'];d=D[t]
  assert (l,d,h,t)==(r['lo'],r['d'],r['hi'],tuple(r['t'])) and l<=d<=h,'cost identity'
  assert n-len(groups[labs[i]])==r['m']
  ref=int(gaps[i]>0);a=decision(i,d)
  assert ref==r['prior']==int(rows[i]['rule']) and r['enabled']==(abs(gaps[i])<126)==bool(int(rows[i]['can_change']))
  assert a==r['a']==int(rows[i]['T'+str(k)]),'policy'
  if decision(i,l)==decision(i,h):
   assert r['radius'] is None
  else:
   e=Q(r['radius']);u=h if a==0 else l
   assert 0<=e<=1 and (1-e)*d+e*u==0 and r['closed']==(decision(i,0)!=a),'crossing'
   assert decision(i,u)!=a;bounds[t]=e;rc[t]=r['closed']
 assert summary['unstable']==[sum(t[1]==k for t in bounds) for k in [0,1]]
 assert {tuple(o['swap']) for o in swaps}=={(j,l) for j in J for l in J if j<l and labs[j]==labs[l]} and len(swaps)==421,'swap census'
 for row in swaps:
  p=J.copy();a,b=row['swap'];p[a],p[b]=b,a
  assert row==dict(swap=[a,b],**effects({t:at(t,p) for t in keys}))
 assert summary['swapcounts']==[sum((Q(r['gain'])>0)-(Q(r['gain'])<0)==v for r in swaps) for v in (1,0,-1)]
 assert summary['worst']['mean']==min(x['mean'] for x in swaps)
 proof={}
 for name,s in summary.items():
  if not isinstance(s,dict) or 'bound' not in s:continue
  e=Q(s['at']); assert float(e)==s['bound']
  comps=[(Q(w),cert[j]['p']) for w,j in s['weights']]
  assert sum(w for w,_ in comps)==1 and all(w>0 for w,_ in comps)
  ds={t:sum(w*(at(t,p)-D[t]) for w,p in comps) for t in keys}
  assert list(map(Q,s['delta']))==list(ds.values()),'common shock'
  a=Q(s['example']);b=Q(s['until'])
  assert e<a<b<=1 and all(not e< -D[t]/v < b for t,v in ds.items() if v)
  for v,key in [(e,'exact'),(a,'right')]:
   assert effects({t:D[t]+v*ds[t] for t in keys})==s[key],'tie/limit'
  if 'lam' in s:
   i=int(name[8:]);lam=Q(s['lam']);A,B=-D[i,0],D[i,1];assert min(A,B)>0 and 0<lam<1
   dual=cert[s['boundCert']];p,q=lam.as_integer_ratio()
   assert dual['terms']==[[p*B,[i,0]],[(p-q)*A,[i,1]]],'normalized support'
   # The identity offsets add one to the normalized support.
   assert 1+Q(dual['objective'],q*A*B)==1/e==ds[i,0]/A==-ds[i,1]/B,'joint radius'
   proof[i]=e
 result=dict(supports=len(cert),margins=len(D),changes=nominal['ids'],swaps=len(swaps),average=nominal['mean'])
 if proof:
  pair=nominal['ids'];assert set(pair)==set(proof)
  assert all(gaps[i]<=0 and D[i,0]<0<D[i,1] and L[i][0]>L[i][1] for i in pair)
  critical=max(min((bounds[i,k],i,k) for k in (0,1)) for i in pair)
  adverse=min((v,i,k) for (i,k),v in bounds.items() if i not in pair)
  zero,i,k=critical;negative,j,l=adverse
  assert zero<negative<min(proof.values()) and not rc[i,k] and not rc[j,l]
  assert sum(v==negative for v in bounds.values())==1
  s=summary['switch%d_%d'%(i,k)]
  assert Q(s['at'])==zero and Q(s['exact']['gain'])>0 and Q(s['right']['gain'])==0
  assert s['right']['pair'][1]==nominal['pair'][1]
  a=summary['new']
  assert Q(a['at'])==negative and Q(a['exact']['gain'])==0 and Q(a['right']['gain'])<0 and a['right']['ids']==[j]
  result.update(first_zero_open=str(zero),first_negative_open=str(negative),driver=j,opposite_open={str(i):str(v) for i,v in proof.items()})
 with report.open('x') as f:json.dump(result,f,indent=2)
 print(result)
if __name__=='__main__':check(*map(Path,sys.argv[1:]))
