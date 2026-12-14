"""Recount source labels, test stored loss scale and verify the private QC quantities."""
from pathlib import Path
import json,io,gzip,csv,sys,hashlib
from collections import Counter,defaultdict
from fractions import Fraction as F
import numpy as np
source_root=Path(sys.argv[1]);output_root=Path(sys.argv[2])
if not __debug__: raise RuntimeError('assertions required')
assert sys.flags.isolated and np.__version__=='2.5.5' and len(sys.argv)==3
assert all(p.is_absolute() and p.resolve()==p for p in (source_root,output_root))
assert not output_root.is_relative_to(source_root)
output_root.mkdir()
sha=lambda x:hashlib.sha256(x).hexdigest()
data=Path(__file__).with_name('input-pins.json').read_bytes()
assert sha(data)=='c94f00a4d9ca7c95d0c4900f29b24facb036d0c486db5fba0ac4547c3c22b522'
pins=json.loads(data);used={}
def get(key):
 p=source_root/key;assert p.resolve()==p
 buf=p.read_bytes();assert sha(buf)==pins[key],key
 used[key]=pins[key];return buf
def js(key):return json.loads(get(key+'.json'))
def rows(key):return list(csv.DictReader(io.StringIO(get(key+'.csv').decode())))
def zipped(key):return csv.reader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(get('data/'+key+'.gz')))))
def out(name,content):
 with (output_root/(name+'.json')).open('x') as f:json.dump(content,f,indent=2,allow_nan=False)
panel=js('data/immune')['components'];syms=set().union(*panel.values())
meta=zipped('genemeta');ind=next(meta).index('index');genes=[r[ind] for r in meta]
cells=zipped('cellmeta');header=next(cells)
a,b,c=[header.index(x) for x in ('Cell_state','Time_point','Donor')]
cross=Counter();donors=set()
for record in cells:
 cross[record[a]+'_'+record[b]]+=1;donors.add(record[c])
mem=js('study/membership');full=js('study/cohort_checks')
assert sum(cross.values())==full['cells']==mem['unfiltered_cell_total'] and len(genes)==full['features']
assert sum(v['n'] for v in mem['views'].values())==mem['unique']==sum(mem['stages'].values())
population=dict(source_rows=sum(cross.values()),distinct_donor_labels=len(donors),labels=cross,features=len(genes),
  panel_size=len(syms),components=len(panel),missing=sorted(syms-set(genes)),matched=len(syms&set(genes)),viewer=mem['unique'],rest=mem['stages']['rest_uns_16h'])
groups=js('study/split')['group'];S=1<<54;ids=list(range(65))
folds={g:[i for i in ids if groups[i]==g] for g in sorted(set(groups))}
keys=[(i,k) for i in ids for k in (0,1)]
scale_check={};costs={};main='study/main/'
for branch in ('main','view'):
 mn=float('inf');n=0
 with np.load(io.BytesIO(get('study/'+branch+'/costs.npz')),allow_pickle=False) as arrays:
  assert set(arrays.files)=={f'i{i}k{k}' for i,k in keys}
  G=np.array(groups)
  for i,k in keys:
   A=arrays[f'i{i}k{k}'];support=(G[:,None]==G[None,:])&(G[:,None]!=G[i])
   assert A.shape==(2,65,65) and A.dtype==np.float64 and np.all(A[:,~support]==0)
   valid=A[:,support];assert np.isfinite(valid).all() and valid.min()>0
   mn=min(mn,float(valid.min()));n+=valid.size
   V=A*S;assert V.max()<2**62 and np.array_equal(V,np.floor(V))
   if branch=='main':
    u,v=V.astype(np.int64);costs[i,k]=(u-v).tolist()
 scale_check[branch]=dict(minimum=mn,positive_terms=n)
r=rows(main+'decisions');early=rows('crt/early')
assert [x['fold'] for x in r]==groups==[x['group'] for x in early]
assert [int(x['dev_id']) for x in r]==ids==[int(x['id']) for x in early]
zers=[int(x['missing_M'])-int(x['missing_N']) for x in r]
active={i for i,x in enumerate(zers) if 10*abs(x)<126}
assert active=={i for i in ids if int(r[i]['can_change'])}=={i for i in ids if float(early[i]['slack'])>0}
def action(i,t):
 return int(zers[i]>0) if i not in active or t==0 else int(t>0)
cert=js(main+'stress/certs');rad=js(main+'stress/radii');case=js(main+'stress/summary')['switch11_0']
assert len(rad)==len(keys)
assert len(case['weights'])==1 and F(case['weights'][0][0])==1
shock=cert[case['weights'][0][1]]['p']
assert sorted(shock)==ids and all(groups[v]==groups[j] for j,v in enumerate(shock))
first={};changed=[];by={};after={}
for (i,k),saved in zip(keys,rad,strict=True):
 C=costs[i,k];d=sum(C[j][j] for j in ids)
 assert saved['t']==[i,k] and d==saved['d'] and saved['m']==65-len(folds[groups[i]])
 by[i,k]=action(i,d);assert by[i,k]==int(r[i]['T'+str(k)])==saved['a']
 # Evaluate exactly one common mixture for all rows, using the same partner array.
 new=493*d+7*sum(C[j][shock[j]] for j in ids);after[i,k]=action(i,new)
 if after[i,k]!=by[i,k]:changed.append([i,k])
 for sign,name in ((-1,'lo'),(1,'hi')):
  w=cert[saved[name+'_id']];bounds=w['certificates']
  assert w['terms']==[[sign,[i,k]]] and set(bounds)==set(folds)-{groups[i]}
  total=0
  for g,(z,p,u,v) in bounds.items():
   B=folds[g];assert sorted(p)==list(range(len(B))) and len(B)==len(u)==len(v)
   assert all(type(q)==int for q in (z,*p,*u,*v))
   # A feasible upper bound and a permutation attaining it suffice.
   assert all(sign*C[j][l]+u[x]+v[y]<=0 for x,j in enumerate(B) for y,l in enumerate(B))
   attained=sum(sign*C[j][B[p[x]]] for x,j in enumerate(B))
   assert attained==-sum(u)-sum(v)==-z
   total+=attained
  assert total==sign*saved[name]
 extreme=saved['lo' if by[i,k] else 'hi']
 if action(i,extreme)==by[i,k]:assert saved['radius'] is None
 else:
  t=F(d,d-extreme);closed=action(i,0)!=by[i,k]
  assert t==F(saved['radius']) and saved['closed']==closed and 0<=t<=1
  first[i,k]=t
disagree=[i for i in ids if by[i,0]!=by[i,1]]
assert disagree==[8,11] and changed==[[8,0],[11,0]] and all(after[i,0]==after[i,1] for i in ids)
concordant=sorted(min((t,k,i) for (j,k),t in first.items() if j==i) for i in ids if i not in disagree and any(j==i for j,k in first))
thresholds=[dict(row=i,T=k,weight=str(t),pct=float(100*t),attained=rad[2*i+k]['closed']) for t,k,i in concordant]
assert concordant[0][2]==39 and concordant[0][0]<F(3,25)<concordant[1][0]
out('thresholds',dict(first_by_concordant_record=thresholds,change_at_1p4=changed,nominal_difference=disagree))
design=rows('crt/designs');reference=rows('crt/reference_plans');counts={}
recorded=js('calculation/stats')['all']
score={(x['fold'],x['index']):x for x in js('calculation/scores')}
assert len(score)==len(design)==344*6 and len(reference)==6000
widths=defaultdict(list);stable=Counter()
for g,members in folds.items():
 train=set(ids)-set(members);test=active.intersection(members)
 unique=defaultdict(set);seen=set()
 for plans,size in [(reference,1000),(design,344)]:
  filtered=[x for x in plans if x['fold']==g];assert len(filtered)==size
  for item in filtered:
   A=frozenset(map(int,item['mask'].split('|')))
   assert A<train and min(train) not in A and abs(2*len(A)-len(train))<=1
   for b,B in folds.items():
    if b==g:continue
    block=set(B)&A
    assert abs(len(B)-2*len(block))<=1
    if size==344:unique[b].update((frozenset(block),frozenset(set(B)-block)))
   if size==344:seen.add(A)
 assert len(seen)==344
 for policy in ('crt','exact','min','avg'):
  assert sorted(score[g,j][policy] for j in range(1,345))==list(range(1,345))
 expected={(i,b,sub) for i in test for b in unique for sub in unique[b]}
 actual=set();n=0
 for raw in get('calculation/'+g+'.jsonl').splitlines():
  i,b,sub,_=json.loads(raw);n+=1;actual.add((i,b,frozenset(sub)))
 assert n==len(expected) and expected==actual
 counts[g]=dict(open=len(test),distinct_blocks={b:len(v) for b,v in unique.items()},problems=n)
 events=set()
 for raw in get('calculation/'+g+'.intervals.jsonl').splitlines():
  j,i,k,lo,hi,s=json.loads(raw)
  assert (j,i,k) not in events and lo<=hi and s==int(action(i,lo)==action(i,hi))
  events.add((j,i,k))
  for policy in recorded:
   if policy=='uniform' or score[g,j][policy]<=40:
    widths[policy].append(F(hi-lo,len(train)*S));stable[policy]+=s
 assert events=={(j,i,k) for j in range(1,345) for i in test for k in (0,1)}
means={k:sum(v)/len(v) for k,v in widths.items()}
table={}
for name,mean in means.items():
 n=len(widths[name]);ratio=100*(1-mean/means['uniform'])
 assert recorded[name]['rational']==[str(mean),str(F(stable[name],n))]
 table[name]=dict(intervals=n,stable=stable[name],width=float(mean),exact=str(mean),pct_reduction=float(ratio))
result=dict(population=population,scale=scale_check,concordant=thresholds[:3],changed=changed,open=len(active),
 census=counts,unique_problems=sum(u['problems'] for u in counts.values()),widths=table)
out('checks',result);out('trace',dict(inputs=used,argv=sys.argv,python=sys.version,exe=sys.executable,numpy=np.__version__,numpy_path=np.__file__,
 linked={k:sha(Path(v.__file__).read_bytes()) for k,v in sys.modules.items() if k.startswith('numpy') and getattr(v,'__file__',None) and v.__file__.endswith('.so')}))
print(json.dumps(result,indent=1))
