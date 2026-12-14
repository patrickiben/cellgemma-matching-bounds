"""Read the public release, verify integrity, sum raw counts by donor/population/time."""
import collections,csv,gzip,hashlib,json,os,sys,time,subprocess,io,zlib
from pathlib import Path
import numpy as np
from local import stream
from fetch import BASE
SCHEMA=[(p,s,t) for p in ('CD4_Naive','CD4_Memory') for s,t in [('uns','16h'),('stim','16h'),('stim','40h'),('stim','5d')]]
HASH={'cellmeta.gz':'e9d762eff222550aa08333f04bfff16698313218c0568801296a1cba1fdd1008',
      'genemeta.gz':'fc666c062f5ad2fe3e8ca7ae5d8aecf6f94f1996be6d7583e770af9546d64fd9',
      'immune.json':'48ccff7f0cd94fd46b7bfdd9a342c5fd53223011a4bf4ad056f278fb16b68910'}
def check(v,msg):
    if not v:raise ValueError(msg)
def fetch_data(d):
    for f,sha in HASH.items():
        p=d/f
        if not p.exists():
            url=BASE+'_'+f[:4]+'Metadata.csv.gz' if f!='immune.json' else 'https://raw.githubusercontent.com/patrickiben/consilience-engine/46b2cd549db48dcd4a0975770fa96dbc01c707a9/examples/immune.json'
            with p.open('xb') as h:subprocess.run(['curl','-q','-fsSL','--retry','3',url],stdout=h,check=True)
        check(hashlib.sha256(p.read_bytes()).hexdigest()==sha,f)
def cells(d):
    with gzip.open(d/'cellmeta.gz','rt') as f:
        rr=csv.reader(f);h=next(rr)
        idx=[h.index(n) for n in ['Donor','Cell_type','Cell_state','Time_point','Cell_culture_batch','Sample_id','Plate','total_counts','n_genes_by_counts','index']]
        for r in rr:yield tuple(r[j] for j in idx)
def aggregate(d,out,binary):
    out.mkdir(exist_ok=False)
    fetch_data(d)
    g=list(csv.DictReader(gzip.open(d/'genemeta.gz','rt')))
    groups={}; donors={}; batch={}; different=collections.defaultdict(set)
    samples=collections.defaultdict(set);plates=collections.defaultdict(set)
    cell_n=[];cell_s=[];membership=[];barcodes=set()
    for donor,p,s,t,b,sm,pl,n,k,bc in cells(d):
        j=donors.setdefault(donor,len(donors));i=SCHEMA.index((p,s,t))
        check(batch.setdefault(j,b)==b,'batch overlaps');samples[sm].add(b);plates[pl].add(b)
        a=groups.setdefault((j,i),len(groups));different[a].add(sm)
        membership.append(a);cell_s.append(int(float(n)));cell_n.append(int(k));barcodes.add(bc)
    check((len(donors),len(groups),len(batch),len(barcodes),len(membership),len(g))==(106,786,106,713403,713403,23537),'keys')
    check(all(len(v)==1 for v in different.values()),'multiple physical samples within same aggregate')
    print(len(batch),len(plates),len(samples),len(set(batch.values())),sum(len(v)>1 for v in samples.values()),sum(len(v)>1 for v in plates.values()),flush=True)
    mapfile=out/'groups.txt';mapfile.write_text(''.join(str(i)+'\n' for i in membership))
    raw=out/'bulk.bin';start=time.monotonic()
    proc=subprocess.Popen([str(binary),str(mapfile),str(raw)],stdin=subprocess.PIPE)
    sha=hashlib.sha256();md5=hashlib.md5();seen=0
    try:
        for b in stream(BASE+'.mtx.gz',5211165392):
            sha.update(b);md5.update(b);proc.stdin.write(b);seen+=len(b)
            if seen%(512*2**20)==0:print('read',seen,round(time.monotonic()-start,1),flush=True)
        proc.stdin.close()
        check(proc.wait()==0,'matrix subprocess')
    finally:
        if proc.poll() is None:proc.terminate();proc.wait()
    check(seen==5211165392 and md5.hexdigest()=='874a536d5a12a375dff97a6520101d9b','Sanger object digest')
    print('matrix',sha.hexdigest(),round(time.monotonic()-start,1),flush=True)

    check(sha.hexdigest()=='7687c11b32cd55e10650635e3ea8ffd9059f36e76c4c295dbc59859e5eec9684','matrix hash')
if __name__=='__main__':aggregate(*map(Path,sys.argv[1:]))
