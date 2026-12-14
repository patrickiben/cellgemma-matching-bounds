"""Translate native logs emitted by tracked.py, preserving the originals unmodified.
Covers the derived-input fit, assignment and independent certificate stages, not acquisition.
"""
from pathlib import Path
import json,sys,shutil,os,hashlib,subprocess
x=Path(sys.argv[1]).resolve();w=x/'compute';review=Path(sys.argv[2]);k=Path(__file__).parent
review.mkdir();a=review/'members';a.mkdir()
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def norm(d):return {(w/p).resolve().relative_to(x).as_posix():v for p,v in d.items()}
members={};staged={};claims={};consumed=[];steps=[];built=set()
for branch in ('main','view'):
 for label in ('fit','shock','cert'):
  tag=label+branch;raw=w/(tag+'.receipt.json');r=json.load(raw.open());b=json.load(open(w/(tag+'.before.json')))
  assert r['inputs']==b['inputs'] and r['args']==b['args'] and r['exit']==0
  assert json.load(open(x/'log'/(tag+'.exit')))['exit']==0
  for key in ('inputs','products'):r[key]=norm(r[key])
  assert label!='fit' or len([s for s in r['inputs'] if s.endswith('_real.npz')])==130
  assert label!='fit' or len([s for s in r['products'] if 'paths-' in s])==130
  for path,v in r['inputs'].items():
   if path in built:consumed.append(path);continue
   if path in staged:
    assert members[staged[path]]==v
    continue
   source=path
   src=k/Path(path).name if path.startswith('sources/src5/') else x/path
   assert sha(src)==v and sha(x/path)==v
   staged[path]=source;members[source]=v
   dest=a/source;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(src,dest)
  built.update(r['products'])
  name='profiles/normalized-'+tag+'.json'
  with (x/name).open('x') as f:json.dump(r,f,indent=1)
  steps.append(dict(reads=list(r['inputs']),writes=list(r['products']),receipt=name))
  claims[tag]=dict(requires=[staged[y] for y in r['inputs'] if y in staged],outputs=list(r['products']))
plan=dict(format='reader-v1',members=members,staged=staged,claims=claims,must_consume=sorted(set(consumed)),steps=steps)
with (review/'plan.json').open('x') as f:json.dump(plan,f,indent=1)
for args in [[],['--run',str(x)]]:
 subprocess.run([sys.executable,'-IBS',k/'check_release.py',str(review/'plan.json'),str(a)]+args,check=True)
