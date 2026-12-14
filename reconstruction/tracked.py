"""Record the named research inputs before use and all declared outputs immediately after."""
import sys,subprocess,hashlib,json,os
from pathlib import Path
if not __debug__:raise RuntimeError('assertions required')
x=Path.cwd(); src=Path(__file__).resolve().parent;w=x/'study';py=sys.executable
name,branch=sys.argv[1:]; out=w/branch;data=x/'data' if branch=='main' else x/'data/filtered'
def dig(p):
 with p.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
def read(keys):
 items={}
 for p in keys:
  if p.is_dir():files=[r for r in p.rglob('*') if r.is_file() and not r.name.startswith('.')]
  else:files=[p]
  for r in files:
   assert r.resolve()==r and r.stat().st_size
   items[os.path.relpath(r,x)]=dig(r)
 return items
def run(label,argv,inputs,outputs):
 f=x/(label+'.receipt.json')
 assert not f.exists() and not any(p.exists() for p in outputs)
 before=read(inputs);args=list(map(str,argv))
 with (x/(label+'.before.json')).open('x') as h:json.dump(dict(args=args,inputs=before),h,indent=1)
 status=subprocess.run(args).returncode
 assert before==read(inputs)
 rec=dict(args=args,exit=status,inputs=before,products=read(outputs) if not status else {})
 with f.open('x') as h:json.dump(rec,h,indent=1)
 if status:sys.exit(status)
if name=='fit':
 common=[w/'split.json',w/'contract.json',w/('cohort_checks.json' if branch=='main' else 'filtered_counts.json'),data/'mtx/counts.npz',data/'genemeta.gz',data/'immune.json',data/'early',data/'official/decoders/parse/mean_delta_global.json',x/'weights/official/tokenizer.json']
 run(name+branch,[py,'-Bu',src/'analysis.py',x,branch],common+[src/a for a in ['analysis.py','world.py','partition.py','rules.py','experiment.py','cohort.py','ple.py','fetch.py','blocks.py','local.py']],[out])
elif name=='shock':
 run(name+branch,[py,'-Bu',src/'sensitivity.py',out/'decisions.csv',out/'costs.npz',out/'stress'],[src/'sensitivity.py',src/'geometry.py',out/'decisions.csv',out/'costs.npz'],[out/'stress'])
elif name=='cert':
 run(name+branch,[py,'-Bu',src/'certify.py',out/'decisions.csv',out/'costs.npz',out/'stress',out/'verified.json'],[src/'certify.py',out/'decisions.csv',out/'costs.npz',out/'stress'],[out/'verified.json'])
else:raise ValueError(name)
