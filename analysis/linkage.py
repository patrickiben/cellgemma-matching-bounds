"""Check held-out feature substitution by perturbing the saved paths. Then solve the constrained matchings."""
from pathlib import Path
import hashlib, sys, json, csv, io, math
from fractions import Fraction as F
import numpy as np
if not __debug__: raise RuntimeError('assertions required')
assert sys.flags.isolated and np.__version__=='2.5.5'
source_root=Path(sys.argv[1]); output_root=Path(sys.argv[2]); trial_root=Path(sys.argv[3])
assert len(sys.argv)==4 and all(p.is_absolute() and p.resolve()==p for p in (source_root,output_root,trial_root))
assert not any(output_root.is_relative_to(p) for p in (source_root,trial_root))
output_root.mkdir()
sha=lambda data:hashlib.sha256(data).hexdigest()
database=Path(__file__).with_name('input-pins.json').read_bytes()
assert sha(database)=='c94f00a4d9ca7c95d0c4900f29b24facb036d0c486db5fba0ac4547c3c22b522'
pins=json.loads(database);reads={}
def get(key):
 p=source_root/key
 assert p.resolve()==p
 raw=p.read_bytes();assert sha(raw)==pins[key],key
 reads[key]=pins[key];return raw
def arrays(key):
 with np.load(io.BytesIO(get(key)),allow_pickle=False) as f:return {k:f[k] for k in f.files}
def save(name,data):
 with (output_root/name).open('x') as f:json.dump(data,f,indent=2,allow_nan=False)
def centered_map(matrices,rows,target):
 # Independent route. Standardize in the primal design, diagonalize its Gram matrix.
 scaled=[]; factors=[]
 for m in matrices:
  centered=m[rows]-m[rows].mean(0)
  scale=np.linalg.norm(centered)*math.sqrt(len(matrices)/len(rows))
  scaled.append(centered/scale); factors.append(centered.T/scale**2)
 X=np.hstack(scaled);val,vector=np.linalg.eigh(X@X.T)
 dual=vector@((vector.T@(target[rows]-target[rows].mean(0)))/(val[:,None]+1))
 def perturb(changes):
  return sum(delta@factors[pos] for pos,delta in changes.items())@dual
 return perturb
def gate(counts,v):
 naive,memory=counts
 if v==0 or abs(memory-naive)*10>=126:return int(memory>naive)
 return int(v>0)
def opt(rows,side,exclude):
 # Minimize exact signed losses. Start with a cyclic assignment, cancel negative alternating cycles.
 n=len(rows);perm=list(range(1,n))+[0];support=range(n)
 c=[[v*side for v in line] for line in rows]
 assert n>=2
 while True:
  dist=[0]*n;prev=[None]*n
  for turn in support:
   changed=None
   for i in support:
    for j in support:
     if exclude and i==perm[j]:continue
     score=dist[j]+c[i][perm[j]]-c[j][perm[j]]
     if score<dist[i]:
      dist[i]=score;prev[i]=j;changed=i
   if changed is None:break
  if changed is None:break
  vertex=changed
  for _ in support:vertex=prev[vertex]
  cycle=[vertex]
  while prev[cycle[-1]]!=vertex:cycle.append(prev[cycle[-1]])
  step=perm[:]
  for i in cycle:step[i]=perm[prev[i]]
  assert sum(c[i][step[i]]-c[i][perm[i]] for i in support)<0
  perm=step
 assert sorted(perm)==list(support) and all(i!=j or not exclude for i,j in enumerate(perm))
 col=[None]*n
 for i,j in enumerate(perm):col[j]=c[i][j]-dist[i]
 # For minimization, a feasible lower bound matching the achieved value proves optimality.
 assert all(dist[i]+col[j]<=c[i][j] for i in support for j in support if not exclude or i!=j)
 z=sum(rows[i][perm[i]] for i in support)
 assert sum(dist)+sum(col)==side*z
 return dict(assignment=perm,objective=z,row=dist,column=col,sign=side,exclude=exclude)
def run(branch):
 d='study/'+branch+'/'
 candidate=json.loads((trial_root/(branch+'.json')).read_bytes())
 assert len(candidate)==65
 rows=list(csv.DictReader(io.StringIO(get(d+'decisions.csv').decode())))
 group=np.array(json.loads(get('study/split.json'))['group'])
 assert list(group)==[r['fold'] for r in rows] and len(group)==65
 ft=arrays(d+'features.npz');obs=arrays(d+'observations.npz')
 early=[ft[k] for k in ('change','ref','modules')]
 z=ft['z'];blocks=early+[ft['r0'],ft['r1'],z];a=ft['a'];y=ft['y']
 arms=np.hsplit(a,2)
 assert z.shape==(65,5120)
 pairs={}; errors=[]; changes=[]; direction=[]; cen=[]; diffs=[]; margins=[]; changesByFold={}
 scale=2**54; observed=[]; costs={};profiles=[];admissible=0
 for i,r in enumerate(rows):
  assert int(r['dev_id'])==i and group[i]==candidate[i]['group']
  oa=candidate[i];zeros=list(map(int,ft['missing'][i]))
  assert zeros==oa['zeros']==[int(r['missing_N']),int(r['missing_M'])]
  assert int(abs(zeros[0]-zeros[1])*10<126)==int(r['can_change'])
  admissible+=int(r['can_change'])
  for k in [0,1]:
   m=oa['margin'+str(k)]
   v=float(r['delta_T'+str(k)]); errors.append(abs(m-v))
   assert (m>0)==(v>0) and gate(zeros,m)==int(r['T'+str(k)])
  l=[float(r['loss_'+s]) for s in 'NM']
  assert np.array_equal(l,obs['loss'][i])
  errors.extend(abs(v-w) for v,w in zip(l,oa['loss'],strict=True))
  observed.append([int(q*scale) for q in l])
  assert all(F(q)*scale==observed[i][k] for k,q in enumerate(l))
  for label,key in [('none','reader_none'),('composed0','composed5'),('composed1','composed5_cg')]:
   errors.append(abs(oa[label]-obs['mae_'+key][i]))
  for label,s in [('always_naive',-1),('always_memory',1),('rule',0)]:
   assert gate(zeros,s)==int(r[label])
 for label in sorted(set(group)):
  te=np.flatnonzero(group==label);tr=np.flatnonzero(group!=label)
  archive=arrays(d+label+'-1.npz')
  assert np.array_equal(archive['train'],tr) and np.array_equal(archive['test'],te)
  dh=centered_map(blocks,tr,a);dy=centered_map(blocks+arms,tr,y)
  dr=[centered_map(early+[side],tr,y) for side in arms]
  scores=[]; proposals=[]
  for i0 in te:
   i=int(i0);q=candidate[i];zeros=q['zeros']
   assert set(map(int,q['replace']))==set(te)
   row=arrays(d+f'paths-{i}-1.npz')
   # Recompute from retained per-draw paths using only linear changes to those paths.
   dz=np.vstack([z[te],z[tr].mean(0)])-z[i]
   da=dh({5:dz}); n,m=np.hsplit(da,2)
   change=dy({5:dz,6:n,7:m})
   pred=row['pred']+archive['v']
   by=[]
   for j,inc in enumerate((n,m)):
    err=(row['NM'[j]]-pred)[None,:,:]+(dr[j]({3:inc})-change)[:,None,:]
    by.append(np.mean(np.abs(err),axis=2).mean(axis=1))
   errors.append(float(np.max(abs(np.stack(by,axis=1)-q['simulated']))))
   v=by[0]-by[1];original=float(rows[i]['delta_T1']); proposals.append(int(original>0))
   base=gate(zeros,original); assert base==int(rows[i]['T1'])
   action=[]; transferred=[q['replace'][str(j)] for j in te]+[q['centroid']]
   for col,score in enumerate(v):
    val=float(score);errors.append(abs(val-transferred[col]))
    assert val!=0 and ((val>0)==(transferred[col]>0)), 'substitution sign'
    resulting=gate(zeros,val);margins.append(abs(val))
    if col<len(te):
     donor=int(te[col])
     pairs[i,donor]=resulting
     if donor==i:errors.append(abs(original-val))
     if (val>0)!=(original>0):direction.append([i,donor])
     if base!=resulting:changes.append([i,donor])
     action.append(observed[i][int(rows[i]['T0'])]-observed[i][resulting])
    else:
     cen.append((i,resulting))
     if base!=resulting:diffs.append(i)
   scores.append(action)
   profiles.append(dict(row=i,source=te.tolist()+['mean'],margins=v.tolist(),gains=action))
  changesByFold[str(label)]=dict(ids=te.tolist(),proposed_memory=sum(proposals),actual_memory=sum(int(rows[i]['T1']) for i in te))
  costs[str(label)]=scores
 assert len(pairs)==sum((group==label).sum()**2 for label in set(group))
 assert len(cen)==len(set(i for i,_ in cen))==65
 assert max(errors)<1.e-10 and min(margins)>1.e-10
 A={name:[int(row[name]) for row in rows] for name in ('rule','T0','T1','always_naive','always_memory','L0','L1','train_fixed','T1_shift')}
 A['center']=[dict(cen)[j] for j in range(65)]
 nden=len(rows)*scale
 def loss(choices):return F(sum(observed[i][v] for i,v in enumerate(choices)),nden)
 losses={n:loss(v) for n,v in A.items()}
 for name in ('reader_none','composed5','composed5_cg'):
  losses[name]=sum(map(F,obs['mae_'+name].tolist()))/65
 losses['coin']=F(sum(sum(l) for l in observed),2*nden)
 optima={}
 for exclude in (False,True):
  key='no_self' if exclude else 'any'
  support={name:{label:opt(matrix,side,exclude) for label,matrix in costs.items()} for name,side in [('min',1),('max',-1)]}
  bounds={k:F(sum(sol['objective'] for sol in v.values()),nden) for k,v in support.items()}
  mean=sum(F(sum(val for i,row in enumerate(matrix) for j,val in enumerate(row) if i!=j or not exclude),len(matrix)-int(exclude)) for matrix in costs.values())/nden
  assert bounds['min']<=mean<=bounds['max']
  optima[key]=dict(summary={k:float(z) for k,z in dict(**bounds,mean=mean).items()},exact={k:str(z) for k,z in dict(**bounds,mean=mean).items()},dual=support)
 matched=losses['T0']-losses['T1']
 assert matched==F(sum(matrix[j][j] for matrix in costs.values() for j in range(len(matrix))),nden)
 for i,g in enumerate(group):
  own=list(map(int,np.flatnonzero(group==g)));assert pairs[i,own[own.index(i)-1]]==A['T1_shift'][i]
 if branch=='main':
  # Analytic cross-check of optimality. Only one sensitive recipient can get the unique moving vector.
  assert len(changes)==2 and {v[0] for v in changes}=={8,11} and {v[1] for v in changes}=={1}
  assert len(costs['BC'])==12 and all(A['T1'][i]!=A['T0'][i] for i in (8,11))
  assert [i for i in range(65) if A['T0'][i]!=A['T1'][i]]==[8,11]
  gains=[F(observed[i][0]-observed[i][1],nden) for i in (8,11)]
  assert min(gains)>0 and sum(gains)==matched
  for key,den in [('no_self',11),('any',12)]:
   proof=optima[key]['exact']
   assert F(proof['min'])==min(gains) and F(proof['max'])==matched and F(proof['mean'])==matched*(den-1)/den
 summary=dict(gains_vs_T0={k:float(losses['T0']-v) for k,v in losses.items()},loss={k:float(z) for k,z in losses.items()},fold=changesByFold,
  center_delta=diffs,admissible=admissible,proposal_changes=len(direction),pairs=len(pairs),action_changes=len(changes),affected=sorted(set(i for i,j in changes)),
  min_abs_score=float(min(margins)),max_error=float(max(errors)),shuffles={k:v['summary'] for k,v in optima.items()},
  delta_composed=float(losses['composed5_cg']-losses['composed5']),matched_vs_center=float(losses['center']-losses['T1']),
  changed={k:sum(vv!=aa for vv,aa in zip(seq,A['T1'])) for k,seq in A.items()})
 print(branch,json.dumps(summary,indent=1))
 save(branch+'.json',dict(summary=summary,exact_loss={k:str(z) for k,z in losses.items()},decisions=A,profiles=profiles,swaps=changes,proposal_swaps=direction,certificates=optima))
for definition in ('main','view'):run(definition)
save('trace.json',dict(used=reads,python=sys.executable,argv=sys.argv,numpy=np.__version__,numpy_path=np.__file__,linked={k:sha(Path(v.__file__).read_bytes()) for k,v in sys.modules.items() if k.startswith('numpy') and getattr(v,'__file__',None) and v.__file__.endswith('.so')}))
