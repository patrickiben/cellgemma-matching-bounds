"""Refit using the frozen numerical design. No decision, margin or loss file is read."""
import hashlib, json, sys, io
from pathlib import Path
import numpy as np
def sha(b):return hashlib.sha256(b).hexdigest()
if not __debug__: raise RuntimeError('assertions required')
assert sys.flags.isolated and np.__version__=='2.5.5'
source_root=Path(sys.argv[1])
output_root=Path(sys.argv[2])
assert len(sys.argv)==3 and source_root.is_absolute() and source_root.resolve()==source_root
assert output_root.is_absolute() and output_root.resolve()==output_root and not output_root.is_relative_to(source_root)
manifest=Path(__file__).with_name('input-pins.json').read_bytes()
assert sha(manifest)=='c94f00a4d9ca7c95d0c4900f29b24facb036d0c486db5fba0ac4547c3c22b522'
pins=json.loads(manifest)
used={}
def read(key):
 p=source_root/key
 assert p.resolve()==p
 b=p.read_bytes()
 if sha(b)!=pins[key]:raise ValueError('input mismatch '+key)
 used[key]=pins[key]
 return b
design=json.loads(read('study/split.json'))
params=json.loads(read('study/contract.json'))
assert params['bound']=='0.05' and params['ridge']==1 and params['panel_genes']==126
labels=np.array(design['group'])
assert len(labels)==len(set(design['dev']))==65 and len(set(labels))==6 and set(design['reserved_groups']).isdisjoint(labels)
output_root.mkdir()
def save(key,x):
 with (output_root/key).open('x') as f: json.dump(x,f,allow_nan=False,indent=1)
def train(blocks,target,indices):
 # Compute training-standardized dot products for each block. Retain a linear predictor.
 parts=[];gram=np.eye(len(indices))
 for b in blocks:
  raw=b[indices];center=raw.mean(0);a=raw-center
  scale=np.square(a).sum()/len(indices)*len(blocks)
  assert scale>1e-12
  parts.append((center,a.T/scale))
  gram+=a@a.T/scale
 y=target[indices];base=y.mean(0)
 dual=np.linalg.solve(gram,y-base)
 def predict(values):
  assert len(values)==len(parts)
  product=sum((x-c)@basis for x,(c,basis) in zip(values,parts,strict=True))
  return base+product@dual
 return predict
def piece(blocks,i):return [b[i] for b in blocks]
def arms(mat):return list(np.split(mat,2,axis=-1))
def fit_branch(name):
 with np.load(io.BytesIO(read('study/'+name+'/features.npz')),allow_pickle=False) as ar:
  assert set(ar.files)==set('change ref modules r0 r1 missing z a y'.split())
  e,p,b,m,u,h,a,y,zeros=[ar[k] for k in 'change ref modules r0 r1 z a y missing'.split()]
 assert all(len(arr)==65 and np.isfinite(arr).all() for arr in (e,p,b,m,u,h,a,y,zeros))
 assert h.shape==(65,5120) and y.shape==a.shape==(65,252) and zeros.shape==(65,2)
 early=[e,p,b]
 table={}
 for group in sorted(set(labels)):
  train_ids=np.flatnonzero(labels!=group); test_ids=np.flatnonzero(labels==group)
  assert len(train_ids)+len(test_ids)==65 and all(labels[test_ids]==group)
  readers=[train(early+[aa],y,train_ids) for aa in arms(a)]
  no_mid=train(early,y,train_ids)(piece(early,test_ids))
  losses=np.stack([abs(reader(piece(early,test_ids)+[aa[test_ids]])-y[test_ids]).mean(1) for aa,reader in zip(arms(a),readers)],axis=1)
  for local,row in enumerate(test_ids):
   table[int(row)]=dict(group=str(group),zeros=zeros[row].tolist(),loss=losses[local].tolist(),none=float(abs(no_mid[local]-y[row]).mean()))
  for flag in [0,1]:
   blocks=early+[m,u]+([h] if flag else [])
   first=train(blocks,a,train_ids); second=train(blocks+arms(a),y,train_ids)
   err1=np.zeros_like(a);err2=np.zeros_like(y);count=np.zeros(65,int)
   for inner in sorted(set(labels[train_ids])):
    fit=train_ids[labels[train_ids]!=inner]; val=np.flatnonzero(labels==inner)
    assert not set(fit)&set(test_ids) and not set(val)&set(test_ids)
    err1[val]=a[val]-train(blocks,a,fit)(piece(blocks,val))
    err2[val]=y[val]-train(blocks+arms(a),y,fit)(piece(blocks+arms(a),val))
    count[val]+=1
   assert np.array_equal(count,(labels!=group).astype(int))
   for row in test_ids:
    # Last row uses the training centroid. Other rows use all paired test embeddings in order.
    zquery=piece(blocks,[row]);nq=1
    if flag:
     zquery[-1]=np.concatenate([h[test_ids],h[train_ids].mean(0,keepdims=True)])
     nq=len(test_ids)+1
    mid=first(zquery)
    future=second(zquery+arms(mid))
    assert mid.shape==future.shape==(nq,252)
    # Add innovations through the two affine maps, independently of the evaluation row.
    residual1=err1[train_ids]; origin=piece(blocks,[row])
    if flag:origin[-1]=h[train_ids].mean(0,keepdims=True) # no query embedding even in the cancelling affine offset
    propagated=second(origin+arms(residual1))-second(origin+arms(np.zeros_like(residual1)))+err2[train_ids]
    totals=[]
    for reader,middle,innovation in zip(readers,arms(mid),arms(residual1),strict=True):
     baseq=piece(early,[row])
     central=reader(baseq+[middle])
     shifted=reader(baseq+[innovation])-reader(baseq+[np.zeros_like(innovation)])
     diff=(central-future)[:,None,:]+(shifted-propagated)[None,:,:]
     totals.append(abs(diff).mean((1,2)))
    score=totals[0]-totals[1]
    selfidx=int(np.flatnonzero(test_ids==row)[0]) if flag else 0
    dest=table[int(row)]
    dest['composed'+str(flag)]=float(abs(future[selfidx]-y[row]).mean())
    dest['margin'+str(flag)]=float(score[selfidx])
    if flag:
     dest['replace']={str(s):float(score[j]) for j,s in enumerate(test_ids)}
     dest['centroid']=float(score[-1])
     dest['all_mean']=float(abs(future[-1]-y[row]).mean())
     dest['simulated']=np.stack(totals,axis=1).tolist()
 assert sorted(table)==list(range(65))
 save(name+'.json',[table[i] for i in range(65)])
for version in ('main','view'):fit_branch(version)
save('inputs.json',used)
save('runtime.json',dict(python=sys.version,exe=sys.executable,argv=sys.argv,numpy=np.__version__,
 modules={key:[str(Path(mod.__file__)),sha(Path(mod.__file__).read_bytes())] for key,mod in list(sys.modules.items()) if getattr(mod,'__file__',None) and key.startswith('numpy') and (key=='numpy' or mod.__file__.endswith('.so'))}))
print('Two 65-row refits complete')
