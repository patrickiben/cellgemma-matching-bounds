"""New analysis. Independent single margins and joint opposition to a common law."""
from pathlib import Path
import csv,sys,json,itertools as it
from fractions import Fraction as Q
import numpy as np
from geometry import assignment
if not __debug__:raise RuntimeError('requires assertions')
S=2**54
def dump(path,data):
 with path.open('x') as f:json.dump(data,f,indent=1,allow_nan=False)
def analyze(csvpath,cp,out):
 out.mkdir()
 rows=list(csv.DictReader(csvpath.open()));n=len(rows);G=[r['fold'] for r in rows]
 assert n==65 and [int(r['dev_id']) for r in rows]==list(range(n)) and len(set(G))==6
 ids=list(range(n));sets={h:[i for i in ids if G[i]==h] for h in sorted(set(G))}
 cost={}; d={}; m={}; baseline={};swing={};truth={};res=[];duals=[]
 tags=list(it.product(ids,[0,1]));gates={}
 with np.load(cp) as f:
  assert sorted(f.files)==sorted(f'i{i}k{k}' for i,k in tags)
  for i,k in tags:
   r=rows[i];x,y=int(r['missing_N']),int(r['missing_M'])
   gates[i]=(int(y>x),10*abs(y-x)<126)
   assert gates[i]==(int(r['rule']),bool(int(r['can_change'])))
   truth[i]=[Q.from_float(float(r['loss_'+a])) for a in ['N','M']]
   a=f[f'i{i}k{k}']*S
   assert a.shape==(2,n,n) and np.isfinite(a).all() and (a>=0).all() and a.max()<2**56 and (a==a.round()).all()
   keep=np.array([[G[j]==G[l]!=G[i] for l in ids] for j in ids])
   assert (a[:,~keep]==0).all() and (a[:,keep]>0).all()
   c=a.astype('i8')
   cost[i,k]=(c[0]-c[1]).tolist()
 def value(c,p):return sum(z[j] for z,j in zip(c,p,strict=True))
 def act(t,v):
  prior,enabled=gates[t[0]]
  return prior if not enabled or v==0 else int(v>0)
 def opt(i,terms):
  # Minimize negative objective, keeping a primal and dual in exact integers.
  p=ids.copy(); score=0; proof={}
  for h,J in sets.items():
   if G[i]==h:continue
   neg=[[-sum(b*cost[t][a][j] for b,t in terms) for j in J] for a in J]
   z,perm,u,v=assignment(neg);proof[h]=[z,perm,u,v]
   score-=z
   for a,j in zip(J,perm,strict=True):p[a]=J[j]
  assert score==sum(b*value(cost[t],p) for b,t in terms)
  duals.append(dict(i=i,terms=terms,p=p,objective=score,certificates=proof))
  return score,p,len(duals)-1
 def effect(actions):
  ids0=[i for i in ids if actions[i,0]!=actions[i,1]]
  gain=sum((truth[i][actions[i,0]]-truth[i][actions[i,1]] for i in ids0),Q())/n
  return {'gain':str(gain),'mean':float(gain),'ids':ids0,'pair':[''.join(str(actions[i,k]) for i in ids) for k in [0,1]]}
 for t in tags:
  i,k=t; d[t]=value(cost[t],ids);m[i]=n-len(sets[G[i]])
  a=baseline[t]=act(t,d[t]);assert a==int(rows[i]['T'+str(k)])
  assert abs(float(rows[i]['delta_T'+str(k)])-d[t]/(m[i]*S))<1e-11
  l,_,il=opt(i,[(-1,t)]);h,_,ih=opt(i,[(1,t)]);l=-l
  assert l<=d[t]<=h
  end=l if a else h
  if act(t,end)!=a:
   ep=Q(d[t],d[t]-end);assert 0<=ep<=1
   swing[t]=(ep,act(t,0)!=a,il if a else ih)
  res.append(dict(t=t,prior=gates[i][0],enabled=gates[i][1],a=a,d=d[t],m=m[i],lo=l,hi=h,
        lo_id=il,hi_id=ih,radius=str(swing[t][0]) if t in swing else None,
        closed=swing[t][1] if t in swing else False))
 nom=effect(baseline);diff=nom['ids'];print('nominal',nom)
 def endpoint(t,witness):return sum(w*value(cost[t],duals[j]['p']) for w,j in witness)
 def recheck(witness,ep):
  assert sum(w for w,j in witness)==1 and min(w for w,j in witness)>=0
  delta={t:endpoint(t,witness)-d[t] for t in tags}
  def at(e):return effect({t:act(t,d[t]+e*delta[t]) for t in tags})
  after=min([Q(1)]+[q for t in tags if delta[t] and ep<(q:=-Q(d[t],delta[t]))<=1])
  mid=(ep+after)/2
  return dict(at=str(ep),bound=float(ep),weights=[[str(w),j] for w,j in witness],exact=at(ep),right=at(mid),until=str(after),example=str(mid),delta=[str(delta[t]) for t in tags])
 allp=[]
 for J in sets.values():
  for i,j in it.combinations(J,2):
   p=ids.copy();p[i],p[j]=p[j],p[i]
   allp.append(dict(swap=[i,j],**effect({t:act(t,value(cost[t],p)) for t in tags})))
 summary=dict(nominal=nom,swaps=len(allp),swapcounts=[sum((Q(r['gain'])>0)-(Q(r['gain'])<0)==v for r in allp) for v in (1,0,-1)],
              worst=min(allp,key=lambda r:Q(r['gain'])),unstable=[sum(t[1]==j for t in swing) for j in (0,1)])
 ordered=sorted(swing,key=lambda t:swing[t][0])
 print('counts',summary['swapcounts'],summary['unstable'])
 print('leading',[(t,float(swing[t][0])) for t in ordered[:6]])
 def show(key,proof):
  summary[key]=proof;print(key,proof['bound'],proof['exact']['ids'],proof['right']['ids'],proof['right']['mean'],float(Q(proof['until'])))
 def opposition(i):
  # x=(m0(P)-m0(I))/abs(m0(I)), y=(m1(I)-m1(P))/m1(I)
  a,b=(i,0),(i,1);A=-d[a];B=d[b];assert min(A,B)>0 and gates[i][1]
  def support(lam):
   num,den=lam.as_integer_ratio()
   _,p,j=opt(i,[(num*B,a),((num-den)*A,b)])
   x=Q(value(cost[a],p),A)+1;y=1-Q(value(cost[b],p),B)
   return x,y,j
  L=support(Q(0));R=support(Q(1));trace=[]
  if L[0]>=L[1]:return L[1],Q(0),[(Q(1),L[2])],L[2],trace
  if R[0]<=R[1]:return R[0],Q(1),[(Q(1),R[2])],R[2],trace
  for _ in range(2000):
   x,y,j=L;u,v,k=R
   den=(u-v)+(y-x);lam=(y-v)/den;mix=(u-v)/den
   assert 0<=lam<=1 and 0<mix<1
   w=mix*x+(1-mix)*u;assert w==mix*y+(1-mix)*v
   pt=support(lam);z=lam*pt[0]+(1-lam)*pt[1];trace.append(pt[2])
   assert z>=w
   if z==w:return w,lam,[(mix,j),(1-mix,k)],pt[2],trace
   if pt[0]==pt[1]:return z,lam,[(Q(1),pt[2])],pt[2],trace
   if pt[0]<pt[1]:L=pt
   else:R=pt
  raise RuntimeError('support limit')
 if len(diff)==2 and all(gates[i]==(0,True) and d[i,0]<0<d[i,1] and truth[i][0]>truth[i][1] for i in diff):
  assert nom['mean']>0
  outside=next(t for t in ordered if t[0] not in diff)
  ep,closed,j=swing[outside]
  show('new',recheck([(Q(1),j)],ep))
  for i in diff:
   for k in (0,1):
    ep,closed,j=swing[i,k];show('switch'+str(i)+'_'+str(k),recheck([(Q(1),j)],ep))
   w,lam,wit,j,trace=opposition(i)
   # The paper reports two strict, interior solutions. Never infer
   # impossibility at w=1. Check a boundary problem separately.
   if w <= 1 or not 0 < lam < 1:
    raise ValueError('outside the two fitted interior cases: test X>w on the optimal face at equality')
   proof=recheck(wit,1/w)
   proof.update(lam=str(lam),boundCert=j,trace=trace)
   show('opposite'+str(i),proof)
 dump(out/'certs.json',duals);dump(out/'radii.json',res);dump(out/'swaps.json',allp);dump(out/'summary.json',summary)
if __name__=='__main__':analyze(*map(Path,sys.argv[1:]))
