"""Retrospective archive and consumer tests. Results live outside the source run."""
from pathlib import Path
import hashlib,sys,shutil,json,zipfile,csv,traceback,subprocess
import numpy as np
from analysis import require_features
from certify import check
from fractions import Fraction as Q
from itertools import product
if not __debug__: raise RuntimeError('Assertions required')
x=Path(sys.argv[1]).resolve(strict=True); w=x/'compute'; s=w/'study'; out=Path(sys.argv[2]); out.mkdir()
here=Path(__file__).resolve().parent
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):return json.loads(p.read_bytes())
def save(p,x):
 with p.open('x') as f:json.dump(x,f,indent=2)
def run(d,tag,*args):
 args=[sys.executable,'-B',*map(str,args)]
 with (d/(tag+'.out')).open('xb') as f,(d/(tag+'.err')).open('xb') as g:
  proc=subprocess.run(args,cwd=d,stdout=f,stderr=g)
 save(d/(tag+'.exit'),dict(argv=args,exit=proc.returncode))
 return proc.returncode
# Reconstruct every cell of the support from the retained unrounded paths.
for branch in ('main','view'):
 b=s/branch;d=out/branch;d.mkdir()
 for name in ('costs.npz','decisions.csv'):shutil.copyfile(b/name,d/name)
 with np.load(d/'costs.npz') as data:
  rows=list(csv.DictReader((d/'decisions.csv').open()));labs=np.array([r['fold'] for r in rows])
  assert len(rows)==65 and len(set(labs))==6
  assert set(data.files)=={f'i{i}k{k}' for i,k in product(range(65),range(2))}
  for i,k in product(range(65),range(2)):
   A=data[f'i{i}k{k}']; ix=np.flatnonzero(labs!=labs[i])
   with np.load(b/f'{labs[i]}-{k}.npz') as fold,np.load(b/f'paths-{i}-{k}.npz') as path:
    assert np.array_equal(fold['train'],ix)
    assert np.array_equal(fold['test'],np.flatnonzero(labs==labs[i]))
    assert np.array_equal(path['state'],fold['first'][list(fold['test']).index(i)]+fold['u'])
    m,n=np.nonzero(labs[ix,None]==labs[ix]); y=path['pred'][m]+fold['v'][n]
    assert y.shape==(len(m),252)
    for j,a in enumerate('NM'):
     z=np.zeros((65,65));z[ix[m],ix[n]]=np.abs(path[a][m]-y).sum(axis=1)/252
     assert np.array_equal(z,A[j]),(i,k,a)
 assert run(d,'assignment',here/'sensitivity.py',d/'decisions.csv',d/'costs.npz',d/'stress')==0
 assert run(d,'proof',here/'certify.py',d/'decisions.csv',d/'costs.npz',d/'stress',d/'verified.json')==0
 for name in ('verified.json','stress/summary.json','stress/certs.json','stress/radii.json','stress/swaps.json'):
  assert read(d/name)==read(b/name),name
 print(branch,'130 exact supports reconstructed. Refit assignments and solver-free verification agree.',flush=True)
d=out/'main'
assert run(out,'steps',here/'hull.py',d,out/'envelope.json')==0 and read(out/'envelope.json')==read(w/'envelope.json')
expected=sha(d/'stress/summary.json'); outcomes={}
def reject(tag,operation,typ,word):
 try:operation()
 except typ as err:
  detail=traceback.format_exc()
  if word not in detail: raise
  (out/(tag+'.trace')).write_text(detail)
  outcomes[tag]=[type(err).__name__,word]
 else:raise AssertionError('Accepted '+tag)
 assert sha(d/'stress/summary.json')==expected
 print('rejected',tag,word,flush=True)
def negative(tag,kind,reason,rows=d/'decisions.csv',cost=d/'costs.npz',stress=d/'stress'):
 reject(tag,lambda:check(rows,cost,stress,out/(tag+'-wrong.json')),kind,reason)
negative('absent',FileNotFoundError,'lost-costs',cost=out/'lost-costs.npz')
trunc=out/'cut.npz';trunc.write_bytes((d/'costs.npz').read_bytes()[:-49])
negative('truncated',zipfile.BadZipFile,'zip file',cost=trunc)
negative('other-branch',AssertionError,'infeasible bound',cost=out/'view/costs.npz')
for name,mode in [('swap',0),('duplicate',1)]:
 lines=(d/'decisions.csv').read_text().splitlines(True)
 if mode:lines[1]=lines[-1]
 else:lines[1],lines[-1]=lines[-1],lines[1]
 temp=out/(name+'.csv');temp.write_text(''.join(lines))
 negative(name,AssertionError,'identity/order',rows=temp)
for name in ('strict','factor'):
 folder=out/name;shutil.copytree(d/'stress',folder)
 path=folder/('radii.json' if name=='strict' else 'certs.json');r=read(path)
 if name=='strict':
  assert r[16]['t']==[8,0] and not r[16]['closed']
  r[16]['closed']=True
 else:r[0]['terms'][0][0]*=2
 path.write_text(json.dumps(r))
 negative(name,AssertionError,'crossing' if name=='strict' else 'slack selected arc',stress=folder)
 assert sha(folder/'summary.json')==expected
with np.load(d/'costs.npz') as z: arrays={name:z[name] for name in z.files}
c=arrays['i8k0'][0];j=np.flatnonzero(np.diag(c)>.5)[0]
v=c[j,j];c[j,j]=np.nextafter(v,np.inf)
assert v!=c[j,j] and f'{v:.12f}'==f'{c[j,j]:.12f}'
np.savez_compressed(out/'ulp.npz',**arrays)
save(out/'ulp.json',dict(i=8,k=0,index=int(j),before=v.hex(),after=c[j,j].hex()))
negative('rounded',AssertionError,'infeasible bound',cost=out/'ulp.npz')
for kind,name in [('count_inputs','cells.mtx.gz'),('weights','model-00001-of-00003.safetensors')]:
 fixture=out/kind;fixture.mkdir();(fixture/'roots').mkdir()
 shutil.copyfile(d/'stress/summary.json',fixture/'summary.json')
 assert run(fixture,'require',here/'stage.py',fixture,kind)!=0
 err=(fixture/'require.err').read_text()
 assert 'FileNotFoundError' in err and name in err and sha(fixture/'summary.json')==expected
 outcomes[kind]=['FileNotFoundError',name]
root=out/'data';root.mkdir()
for p in ['genemeta.gz','immune.json','official/decoders/parse/mean_delta_global.json']:
 (root/p).parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(w/'data'/p,root/p)
early=root/'early';shutil.copytree(w/'data/early',early)
with np.load(s/'main/features.npz') as f:
 args=(w,root,'main',[f['r0'],f['r1']],f['z'],read(s/'split.json'))
 require_features(*args)
 p=early/'00_0_real.npz';shutil.copyfile(early/'64_1_real.npz',p)
 info=read(early/'done.json');info['records'][p.name]=sha(p)
 (early/'done.json').write_text(json.dumps(info))
 reject('identity-with-rehashed-prompt',lambda:require_features(*args),AssertionError,"m['index']")
assert len(outcomes)==11 and not list(out.glob('*-wrong.json'))
save(out/'rejected.json',outcomes)
