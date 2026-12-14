"""Independent price and endpoint calculation. Requires a specified input manifest and a new output directory."""
import json,sys,csv,itertools as it,math,hashlib,os,time,platform
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,scipy
from scipy.optimize import linear_sum_assignment
from geometry import assignment
if not __debug__: raise RuntimeError("assertions required")
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,x):
 with p.open('x') as f:json.dump(x,f,indent=1)
def solve(a):
 n=len(a)
 assert a.shape==(n,n) and n>0 and a.dtype==np.int64
 p=linear_sum_assignment(a,maximize=True)[1]
 # Build an integer dual or discard the floating solver and use a second, exact algorithm.
 M=int(a.max()); assert max(M,abs(int(a.min())))<2**62
 idx=np.arange(n); val=a[idx,p]
 if int(val.min())>=-M and 8*n*max(1,M,abs(int(val.min())))<2**63:
  x=a[:,p]-val
  u=np.zeros(n,dtype=np.int64)
  for _ in range(n):
   y=(x+u).max(1)
   if (y==u).all():
    v=np.empty(n,dtype=np.int64);v[p]=val-u
    assert (u[:,None]+v>=a).all() and (u+v[p]==val).all() and sorted(p)==list(range(n))
    return [sum(map(int,val)),p.tolist(),u.tolist(),v.tolist()]
   u=y
 cost,perm,u,v=assignment((-a).tolist())
 return [-cost,perm,[-z for z in u],[-z for z in v]]
def common(c):
 k,n=c.shape
 L=max(1,int(abs(c).max()))*(n+k+1)
 assert L<2**62
 a=np.full((k+n,k+n),-L,dtype=np.int64)
 a[:k,k:]=c;a[k:,:k]=-c.T;np.fill_diagonal(a[k:,k:],0)
 z,p,u,v=solve(a)
 A=[j-k for j in p[:k]]; B={p[k+j]:j for j in range(n) if p[k+j]<k}
 assert len(B)==k and set(A)==set(B.values()) and all(p[k+j]==k+j or p[k+j]<k for j in range(n))
 assert sum(int(c[i,j])-int(c[i,B[i]]) for i,j in enumerate(A))==z>=0
 return [z,p,u,v]
def small():
 count=0
 for n in range(1,5):
  for k in range(1,n+1):
   for a in it.product(range(2),repeat=k*n):
    c=np.array(a,dtype=np.int64).reshape(k,n)
    z=common(c)[0]
    def width(J):
     s=[sum(a[i*n+j] for i,j in enumerate(p)) for p in it.permutations(J)]
     return max(s)-min(s)
    assert z==max(map(width,it.combinations(range(n),k)))
    count+=1
 for k in range(2,24):
  c=(np.arange(k)-np.arange(k)[:,None])%k
  assert common(c)[0]==k*(k-1)
 for k in range(8,42,2):
  for x,r in [([0,1]*(k//2),1),([0]*(k-1)+[k//4],k//4)]:
   c=np.outer(x,[1]+[0]*(2*k-1))
   assert common(c)[0]==r
 assert common(np.array([[0,100]],dtype=np.int64))[0]==0
 print('binary rectangles',count,'cyclic 2:23, spike 8:40 and one-row negative control passed')
def run(inp,out,manifest):
 assert inp.is_absolute() and out.is_absolute() and manifest.is_absolute()
 expected=json.loads(manifest.read_text())
 def check():
  for k,v in expected.items():assert digest(inp/k)==v,'input mismatch '+k
 check();out.mkdir()
 put(out/'origin.json',dict(inputs=expected,producer=digest(Path(__file__)),manifest=digest(manifest),
       python=sys.version,platform=platform.platform(),packages=[np.__version__,scipy.__version__]))
 def read(k):
  with (inp/k).open() as f:return list(csv.DictReader(f))
 ledger=read('cohort.csv'); g=[r['fold'] for r in ledger]; masks=read('designs.csv')
 assert [int(r['dev_id']) for r in ledger]==list(range(65)) and len(set(g))==6
 f=np.load(inp/'costs.npz',allow_pickle=False); scale=2**54; scores=[]; by={}
 for fold in sorted(set(g)):
  begin=time.monotonic()
  train={i for i in range(65) if g[i]!=fold}; n=len(train)
  test={i:int(r['rule']) for i,r in enumerate(ledger) if g[i]==fold and 10*abs(int(r['missing_N'])-int(r['missing_M']))<126}
  for i,r in test.items():assert r==int(int(ledger[i]['missing_M'])>int(ledger[i]['missing_N']))
  groups={b:tuple(i for i in range(65) if g[i]==b) for b in sorted(set(g)-{fold})}
  dic={}
  for i in test:
   arr=f['i%dk1'%i]*scale
   assert np.all(np.abs(arr)<2**56) and np.equal(np.rint(arr),arr).all() and arr.shape==(2,65,65)
   a,b=arr.astype(np.int64);dic[i]=a-b
   assert all((dic[i][l,t]==0) for l in range(65) for t in range(65) if l not in train or g[l]!=g[t])
  sub=[r for r in masks if r['fold']==fold]
  assert [int(r['index']) for r in sub]==list(range(1,345))
  cache={};den=2*scale*n*len(test);pool=[]
  with (out/(fold+'.jsonl')).open('x') as fi:
   for row in sub:
    A=set(map(int,row['mask'].split('|')));assert A<=train and abs(n-2*len(A))<=1
    prices=[0,0,Q()];sides=[]
    for i,prior in test.items():
     for U in (A,train-A):
      side=[]
      for block,cols in groups.items():
       I=tuple(l for l in cols if l in U);k=len(I);assert k and abs(2*k-len(cols))<=1
       key=(i,block,I)
       if key not in cache:
        a=dic[i][np.ix_(I,cols)]; h=dic[i][np.ix_(I,I)]
        exact=common(a)
        d=np.ptp(a[:,None,:]-a[None,:,:],axis=2)
        deg=[sum(map(int,r)) for r in d]
        weight=(exact[0],min(deg),Q(sum(deg),k))
        assert 0<=weight[0]<=weight[1]<=weight[2]
        print(json.dumps([i,block,I,exact],separators=(',',':')),file=fi)
        cache[key]=weight
       for b,w in enumerate(cache[key]):prices[b]+=w
       side.append(key)
      sides.append((i,prior,side))
    pool.append([int(row['index']),float(row['composite']),prices,sides])
  orders=[sorted(pool,key=f) for f in [lambda a:-a[1],lambda a:a[2][0],lambda a:a[2][1],lambda a:a[2][2]]]
  for k,order in enumerate(orders):
   def criterion(x):return -x[1] if k==0 else x[2][k-1]
   assert criterion(order[39])<criterion(order[40])
  ranks=[{p[0]:j+1 for j,p in enumerate(order)} for order in orders]
  put(out/(fold+'.ranking.json'),[[j,[str(t) for t in price],den,*[r[j] for r in ranks]] for j,_,price,_ in pool])
  # Only after fixing the entire ranking, restore the true correspondence (identity).
  measures={}
  with (out/(fold+'.known.jsonl')).open('x') as f2,(out/(fold+'.intervals.jsonl')).open('x') as f3:
   for j,_,price,sides in pool:
    length=stable=0
    for t,(i,prior,side) in enumerate(sides):
     lo=hi=sum(map(int,dic[i].diagonal()))
     for key in side:
      if key not in measures:
       I=key[2];a=dic[i][np.ix_(I,I)]
       low=solve(-a);high=solve(a);nom=sum(map(int,a.diagonal()))
       assert low[0]+high[0]<=cache[key][0] and -low[0]<=nom<=high[0]
       print(json.dumps([*key,low,high],separators=(',',':')),file=f2)
       measures[key]=(-low[0]-nom,high[0]-nom)
      l,h=measures[key];lo+=l;hi+=h
     def action(d):return prior if not d else int(d>0)
     same=int(action(hi)==action(lo));stable+=same;length+=hi-lo
     print(json.dumps([j,i,t%2,lo,hi,same]),file=f3)
    assert 0<=length<=price[0]
    scores.append(dict(fold=fold,index=j,n=len(test),width=length,denominator=den,stable=stable,
             **dict(zip(['crt','exact','min','avg'],[r[j] for r in ranks]))))
  assert len(measures)==len(cache)
  print(fold,len(cache),len(test),round(time.monotonic()-begin,2),flush=True)
  by[fold]=len(cache)
 f.close()
 assert len(scores)==2064
 put(out/'scores.json',scores)
 stats={}
 for fold in sorted(set(g))+['all']:
  bucket={}
  for method in ['uniform','crt','exact','min','avg']:
   t=[v for v in scores if fold in ['all',v['fold']] and (method=='uniform' or v[method]<=40)]
   m=sum(2*v['n'] for v in t); x=sum(Q(v['width'],v['denominator'])*2*v['n'] for v in t)/m
   y=Q(sum(v['stable'] for v in t),m)
   bucket[method]=dict(width=float(x),stable=float(y),rational=[str(x),str(y)],count=m)
  stats[fold]=bucket
  print(fold,[(k,round(v['width'],7),round(v['stable'],6)) for k,v in bucket.items()])
 put(out/'stats.json',stats);put(out/'totals.json',by);check()
if __name__=='__main__':
 if len(sys.argv)==1:small()
 else:run(*map(Path,sys.argv[1:]))
