"""Compare independently parsed full streams and test support for post-QC filtering."""
import csv,gzip,sys,json,numpy as np,hashlib
from pathlib import Path
from cohort import check,HASH
def verify(d):
    n,g,b=713403,23537,786
    truth=d/'independent'
    check((truth/'sha256').read_text()=='7687c11b32cd55e10650635e3ea8ffd9059f36e76c4c295dbc59859e5eec9684','archive mismatch')
    with (d/'mtx/bulk.bin').open('rb') as f:
        x=np.fromfile(f,'<u8',b*g).reshape(b,g)
        a=np.fromfile(f,'<u8',n).astype('i8');an=np.fromfile(f,'<u4',n)
        bcn=np.fromfile(f,'<u4',g);check(f.read()==b'','extra binary')
    with (truth/'alternative.bin').open('rb') as f:
        y=np.fromfile(f,'<u4',b*g).reshape(b,g);ycn=np.fromfile(f,'<u4',g)
        stats=np.fromfile(f,'<u4',7*n).reshape(n,7)
        fp=np.fromfile(f,'<f4',g);check(f.read()==b'','extra binary')
    m=np.load(truth/'checkmeta.npz')
    check(np.array_equal(y[m['order']],x),'independent pseudobulk')
    check(np.array_equal(a,stats[:,0]) and np.array_equal(an,stats[:,1]) and np.array_equal(ycn,bcn),'independent row and column')
    c=m['meta'];miss=(c[:,0]-a).astype('i8');lost=(c[:,1]-an).astype('i8')
    check(np.all(miss>=lost) and np.all(lost>=0) and np.all((miss==0)==(lost==0)),'unexpected discordance')
    top=np.rint(c[:,4:]*c[:,0,None]/100)
    diff=top-stats[:,3:]
    check(np.allclose(top,c[:,4:]*c[:,0,None]/100,rtol=0,atol=.0001),'non-integral top k')
    check(np.all(diff>=0) and np.all(diff<=miss[:,None]),'impossible top-k')
    gdata=list(csv.DictReader(gzip.open(d/'genemeta.gz','rt')))
    totals=np.array([float(i['total_counts']) for i in gdata])
    check(np.array_equal(ycn,[int(i['n_cells_by_counts']) for i in gdata]),'columns')
    rec=dict(cells=n,features=g,groups=b,entries=int(bcn.sum()),UMIs=int(a.sum()),
        independently_matched_pseudobulk_elements=b*g,cell_umi_and_detection_disagreements_between_parsers=0,
        metadata_different_cells=int(sum(miss>0)),metadata_extra_umi=int(miss.sum()),metadata_extra_nonzero=int(lost.sum()),
        cell_topk_checks_passed=int(diff.size),cell_topk_exact=int((diff==0).sum()),max_missing_umi=int(miss.max()),
        gene_detection_matches=int(sum(ycn==[int(i['n_cells']) for i in gdata])),
        metadata_gene_total_disagreements=int(sum(x.sum(0)!=totals)),metadata_roundtrip_f32_disagreements=int(sum(fp!=totals.astype('f4'))),
        metadata_float32_maxdiff=float(max(abs(fp-totals.astype('f4')))),matrix_sha256=(truth/'sha256').read_text(),
        minimum_detecting_cells=int(min(bcn)),all_older_mito_estimates_within_one_umi=int(sum(abs(stats[:,2]-c[:,2]*c[:,3])<1.)))
    print(json.dumps(rec,indent=2))
    return rec


def finalize(d,out):
    from cohort import cells,SCHEMA,fetch_data
    fetch_data(d);rec=verify(d)
    check(rec['metadata_roundtrip_f32_disagreements']==0 and rec['all_older_mito_estimates_within_one_umi']==713403,'counts not reconciled')
    check(rec['metadata_extra_umi']==16083 and rec['metadata_extra_nonzero']==15114,'different release')
    donors={};batch={};groups={};membership=[]
    for donor,p,s,t,b,*_ in cells(d):
        j=donors.setdefault(donor,len(donors))
        check(batch.setdefault(j,b)==b,'batch')
        membership.append(groups.setdefault((j,SCHEMA.index((p,s,t))),len(groups)))
    check(np.array_equal(membership,np.loadtxt(d/'mtx/groups.txt',dtype=int)),'map')
    a=np.fromfile(d/'mtx/bulk.bin',dtype='<u8',count=len(groups)*23537).reshape(len(groups),23537)
    check(a.max()<2**32,'overflow')
    dest=d/'mtx/counts.npz'
    with dest.open('xb') as f:np.savez_compressed(f,x=a.astype('u4'),keys=np.array(list(groups)),batch=np.array(list(batch.values())),cells=np.bincount(membership))
    rec['count_cache_sha256']=hashlib.file_digest(dest.open('rb'),'sha256').hexdigest()
    with out.open('x') as f:json.dump(rec,f,indent=2)
if __name__=='__main__':finalize(*map(Path,sys.argv[1:]))
