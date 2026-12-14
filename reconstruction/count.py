"""Count the public viewer subset on the FULL released feature axis with two independent readers."""
import hashlib,sys,numpy as np,json,subprocess,shutil,time,gzip,csv
from pathlib import Path
d,p,t,tools=map(Path,sys.argv[1:])

from local import stream
from fetch import BASE
from cohort import check
from rules import contract,hashfile
k=d/'filtered';k.mkdir(exist_ok=False);o=k/'mtx';o.mkdir()
for nm in ['cellmeta.gz','genemeta.gz','immune.json','official/decoders/parse/mean_delta_global.json']:
    (k/nm).parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(d/nm,k/nm)
cfg=json.load(open(t/'membership.json'))
mask=np.fromfile(d/'viewer/mask.bin','u1').astype(bool)
check(len(mask)==713403 and sum(mask)==cfg['unique'] and hashfile(d/'viewer/mask.bin')==cfg['mask_sha256'],'mask')
# Second membership computation, exact set correspondence independent of QC values and mask order.
names=set()
for path in (d/'viewer').glob('*.txt.gz'):
    for line in gzip.open(path,'rt'):names.add(line.split('\t',1)[0])
check(len(names)==sum(mask),'unique labels')
tags=np.array([r['index'] in names for r in csv.DictReader(gzip.open(d/'cellmeta.gz','rt'))])
check(np.array_equal(tags,mask),'membership disagreement')
rows=np.loadtxt(d/'mtx/groups.txt',dtype=int);orig=rows.copy();rows[~mask]=786
np.savetxt(o/'xmap',rows,fmt='%i')
with (d/'independent/groups_sorted').open() as f:
    check(int(f.readline())==786,'groups')
    genes=f.readline();ind=np.loadtxt(f,dtype=int)
ind[~tags]=786
with (o/'ymap').open('x') as f:
    f.write('787\n'+genes);np.savetxt(f,ind,fmt='%i')
st=time.monotonic();sha=hashlib.sha256()
with subprocess.Popen([str(tools/'collapse'),str(o/'xmap'),str(o/'main')],stdin=subprocess.PIPE) as a,subprocess.Popen([str(tools/'independent'),str(o/'ymap'),str(o/'other')],stdin=subprocess.PIPE) as b:
    for i,v in enumerate(stream(BASE+'.mtx.gz',5211165392)):
        a.stdin.write(v);b.stdin.write(v);sha.update(v)
        if i%24==0:print(i,round(time.monotonic()-st,2),flush=True)
    a.stdin.close();b.stdin.close();check(a.wait()==0 and b.wait()==0,'parsing')
check(sha.hexdigest()==json.load(open(p/'cohort_checks.json'))['matrix_sha256'],'stream')
x=np.fromfile(o/'main','<u8',787*23537).reshape(787,-1)
y=np.fromfile(o/'other','<u4',787*23537).reshape(787,-1)
order=np.load(d/'independent/checkmeta.npz')['order']
check(np.array_equal(x,y[np.r_[order,786]]),'parser disagreement')
q=np.load(d/'mtx/counts.npz')
check((q['x']>=x[:-1]).all() and np.array_equal(x.sum(0),q['x'].sum(0)),'partition')
retained=np.bincount(orig[mask],minlength=786)
with (o/'counts.npz').open('xb') as f:np.savez_compressed(f,x=x[:-1].astype('u4'),keys=q['keys'],batch=q['batch'],cells=retained)
r=dict(axis='full Sanger combined matrix',genes=x.shape[1],sha256=sha.hexdigest(),matched_cells=int(mask.sum()),matched_features=int(x.size),kept_umi=int(x[:-1].sum()),other_umi=int(x[-1].sum()),count_sha256=hashfile(o/'counts.npz'),wall_stream_and_verification_s=time.monotonic()-st)
print(r)
with (t/'filtered_counts.json').open('x') as f:json.dump(r,f,indent=2)
