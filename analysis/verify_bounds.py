"""Independent standard-library check. Numeric designs are upstream of this check."""
import csv,sys,io,json,hashlib,copy
from pathlib import Path
from fractions import Fraction as F
source_root=Path(sys.argv[1]);output_root=Path(sys.argv[2]);refit_root=Path(sys.argv[3])
if not __debug__: raise RuntimeError('assertions required')
assert sys.flags.isolated and len(sys.argv)==4
assert all(p.is_absolute() and p.resolve()==p for p in [source_root,output_root,refit_root])
assert not any(output_root.is_relative_to(p) for p in (source_root,refit_root))
output_root.mkdir()
h=lambda b:hashlib.sha256(b).hexdigest()
expected={'main':'418db83715f8022577fcfbe3598c58439d1df06dbd4b0d70dc2cb48a08568411','view':'5bdd9902ab6621047596c93e46ac8fc123a0face22339247c322b4d7be229ca3'}
used={};S=2**54
def read(p):
 raw=p.read_bytes();used[str(p)]=h(raw);return raw
def unique(pairs):
 d=dict(pairs);assert len(d)==len(pairs),'duplicate JSON field'
 return d
def verify(data,trial,cert):
 I=range(65);assert len(trial)==len(data)==len(cert['profiles'])==65
 G=sorted({q['fold'] for q in data});assert len(G)==6
 sets={g:[i for i in I if data[i]['fold']==g] for g in G}
 loss={};action={};mean={};delta={};edits=[];plain=[]
 for i,entry in enumerate(trial):
  r=data[i];grp=r['fold']
  assert int(r['dev_id'])==i and grp==entry['group']
  assert entry['zeros']==[int(r['missing_'+k]) for k in 'NM']
  z=entry['zeros']
  def decide(value):
   # Apply the literal clipped scoring rule in units of 1/1260.
   sign=int(value>0)-int(value<0)
   a,b=[min(1260,max(0,10*x+y)) for x,y in zip(z,[-63*sign,63*sign])]
   return int(b>a or (b==a and z[1]>z[0]))
  cost=[F(float(r['loss_'+k])) for k in 'NM']
  assert all(abs(float(x)-y)<1e-10 for x,y in zip(cost,entry['loss'],strict=True))
  for k in ('0','1'):
   assert abs(float(r['delta_T'+k])-entry['margin'+k])<1e-10
   assert decide(entry['margin'+k])==int(r['T'+k])
  own=int(r['T1']);base=int(r['T0']);avg=decide(entry['centroid'])
  assert cert['decisions']['center'][i]==avg
  if own!=avg:plain.append(i)
  loss[i]=cost[base]-cost[own];mean[i]=cost[base]-cost[avg]
  block=sets[grp];prof=cert['profiles'][i]
  assert prof['row']==i and prof['source']==block+['mean'] and len(prof['gains'])==len(block)
  assert set(entry['replace'])==set(map(str,block))
  scores=[entry['replace'][str(j)] for j in block]+[entry['centroid']]
  assert all(abs(x-y)<1e-10 and abs(x)>1e-10 for x,y in zip(scores,prof['margins'],strict=True)),'substituted margin'
  for pos,j in enumerate(block):
   a=decide(scores[pos]);action[i,j]=a
   if a!=own:edits.append([i,j])
   assert j!=i or own==a
   delta[i,j]=(cost[base]-cost[a])*S
   assert delta[i,j].denominator==1 and delta[i,j]==prof['gains'][pos]
 assert sorted(edits)==sorted(cert['swaps']) and sorted(plain)==sorted(cert['summary']['center_delta'])
 result={}
 for mode in ('any','no_self'):
  nodiag=mode=='no_self';supplied=cert['certificates'][mode];stats={}
  for side,sgn in [('min',1),('max',-1)]:
   total=0;assert set(supplied['dual'][side])==set(G)
   for name,B in sets.items():
    record=supplied['dual'][side][name];p=record['assignment'];u=record['row'];v=record['column']
    assert sorted(p)==list(range(len(B))) and len(u)==len(v)==len(B)
    assert record['exclude']==nodiag and sgn==record['sign']
    assert all(type(q)==int for q in (*u,*v,*p,record['objective']))
    for x,i in enumerate(B):
     assert not nodiag or p[x]!=x,'self match'
     for y,j in enumerate(B):
      if not nodiag or i!=j:assert u[x]+v[y]<=sgn*delta[i,j],'infeasible dual'
    attained=sum(delta[i,B[p[x]]] for x,i in enumerate(B))
    assert (sum(u)+sum(v))*sgn==attained==record['objective'],'primal dual gap'
    total+=attained
   stats[side]=total/(65*S)
  stats['mean']=sum(sum(delta[i,j] for i in B for j in B if i!=j or not nodiag)/(len(B)-int(nodiag)) for B in sets.values())/(65*S)
  assert {m:str(s) for m,s in stats.items()}==supplied['exact']
  result[mode]={m:float(s) for m,s in stats.items()}
 gain=sum(loss.values())/65;central=sum(mean.values())/65
 assert F(cert['exact_loss']['T0'])-F(cert['exact_loss']['T1'])==gain
 assert F(cert['exact_loss']['T0'])-F(cert['exact_loss']['center'])==central
 result.update(gain=float(gain),center=float(central),increment=float(gain-central),center_changes=plain,substitutions=len(action),changed=len(edits))
 return result
checks={}
for branch in ('main','view'):
 raw=read(source_root/(branch+'.csv'));assert h(raw)==expected[branch]
 obs=list(csv.DictReader(io.StringIO(raw.decode())))
 fit=json.loads(read(refit_root/(branch+'.json')),object_pairs_hook=unique)
 evidence=json.loads(read(source_root/(branch+'.json')),object_pairs_hook=unique)
 checks[branch]=verify(obs,fit,evidence)
def reject(original,why):
 try:verify(obs,fit,original)
 except AssertionError as err:
  assert str(err)==why;return why
 raise RuntimeError('Accepted broken witness')
controls=[]
broken=copy.deepcopy(evidence);broken['profiles'][64]['margins'][-1]+=1e-4
controls.append(reject(broken,'substituted margin'))
broken=copy.deepcopy(evidence);broken['certificates']['no_self']['dual']['max']['T']['row'][0]+=1
controls.append(reject(broken,'infeasible dual'))
broken=copy.deepcopy(evidence);target=broken['certificates']['no_self']['dual']['min']['BC']['assignment']
t=target.index(0);target[0],target[t]=target[t],target[0]
controls.append(reject(broken,'self match'))
with (output_root/'audit.json').open('x') as f:json.dump(dict(verified=checks,rejected=controls,inputs=used,python=sys.version,argv=sys.argv),f,indent=2)
print(json.dumps([checks,controls],indent=2))
