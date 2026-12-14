"""Allowlist individual study files, never a directory tree of earlier results."""
from pathlib import Path
import sys,hashlib,json,shutil
from stage_inputs import stage
x=Path(sys.argv[1]); kind=sys.argv[2]; code=Path(__file__).resolve().parent
src=x/'roots';out=x/'compute'/kind; role='raw'
if kind=='count_inputs':
 keys=['cells.mtx.gz','cellmeta.gz','genemeta.gz','immune.json','official/decoders/parse/mean_delta_global.json']
elif kind=='weights':
 keys=['model-%05d-of-00003.safetensors'%i for i in range(1,4)]+['official/'+s for s in ['config.json','files.json','tokenizer.json','tokenizer_config.json','generation_config.json','model.safetensors.index.json','controls_sample.json','decoders/parse/mean_delta_global.json']]
elif kind=='view_inputs':keys=['viewer/'+i+'.h5ad' for i in ['rest','16h','40h','5d','low']]
elif kind.startswith('src'):
 src=code; keys=sys.argv[3:];role='source';out=x/'sources'/kind
else:raise ValueError(kind)
def sha(q):
 with q.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
rows=[]
for k in keys:
 why='Study implementation. Creates new intermediates only.'
 typ=role
 if role=='raw':
    why='Sanger observation release. Cells and donor metadata are source observations.'
    if k=='immune.json':typ='definition';why='Published consilience-engine panel membership, fixed by commit'
    if k.startswith(('official','model-')):why='Immutable external pretrained model, prior or tokenizer. Inference is the first study-specific model operation.'
 if k=='contract.json':typ='definition';why='Study settings fixed in the original protocol, no outcomes.'
 rows.append(dict(path=k,role=typ,justification=why,sha256=sha(src/k)))
if (code/(kind+'.pins')).exists():
 pins=json.load(open(code/(kind+'.pins')))
 if {i['path']:i['sha256'] for i in rows}!=pins:raise ValueError('source bytes no longer match '+kind)
with (x/'profiles'/(kind+'.input.json')).open('x') as f:json.dump(rows,f,indent=2)
print('Staged',kind,stage(rows,src,out),flush=True)
