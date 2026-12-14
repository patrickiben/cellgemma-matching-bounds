"""Exact groupwise derangement law for the downstream decisions. No sampling."""
from pathlib import Path
from math import comb, factorial, prod
from collections import Counter
from functools import cache
from fractions import Fraction as F
from itertools import permutations
import json, csv, sys, hashlib, io
source_root=Path(sys.argv[1])
output_root=Path(sys.argv[2])
if not __debug__: raise RuntimeError('assertions required')
assert sys.flags.isolated and len(sys.argv)==3
assert all(p.is_absolute() and p.resolve()==p for p in (source_root,output_root))
assert not output_root.is_relative_to(source_root)
output_root.mkdir()
def save(path,data):
 with (output_root/path).open('x') as out:json.dump(data,out,indent=1,allow_nan=False)
inputs={}
def read(path):
 data=(source_root/path).read_bytes()
 inputs[path]=hashlib.sha256(data).hexdigest()
 return data
@cache
def avoid(n,h):
 assert 0<=h<=n
 return sum((-1)**j*comb(h,j)*factorial(n-j) for j in range(h+1))
def masks(board):
 # Mark the smaller of the switch and keep sets. Then count intersections.
 n=len(board);active=[i for i,B in enumerate(board) if B]
 complement=0; rare=[]
 for t,i in enumerate(active):
  change=board[i];same=set(range(n))-{i}-change
  if len(same)<len(change):
   complement|=1<<t;chosen=same
  else:chosen=change
  rare.append(sum(1<<j for j in chosen))
 m=len(active);whole=(1<<n)-1;inc=[0]*(1<<m)
 def visit(q,used,forced,mask):
  if q==m:
   inc[mask]+=avoid(n-used.bit_count(),(whole^(used|forced)).bit_count())
   return
  visit(q+1,used,forced,mask)
  allowed=rare[q]&~used
  while allowed:
   col=allowed&-allowed
   visit(q+1,used|col,forced|(1<<active[q]),mask|(1<<q))
   allowed-=col
 visit(0,0,0,0)
 exact=inc.copy()
 for t in range(m):
  for mask in range(len(exact)):
   if not (mask>>t)&1:exact[mask]-=exact[mask|(1<<t)]
 assert min(exact)>=0 and sum(exact)==avoid(n,n)
 counts={tuple(i for t,i in enumerate(active) if ((mask^complement)>>t)&1):v for mask,v in enumerate(exact) if v}
 assert len(counts)==sum(v!=0 for v in exact)
 return counts,inc
def truth(board):
 return Counter(tuple(i for i,j in enumerate(p) if j in board[i])
                for p in permutations(range(len(board))) if all(i!=j for i,j in enumerate(p)))
for size in range(2,9):
 for case in (0,1,2):
  toy=[{j for j in range(size) if i!=j and (5*i+3*j+2*i*j)%7<case*3} for i in range(size)]
  assert masks(toy)[0]==truth(toy)
def calculate(branch):
 rows=list(csv.DictReader(io.StringIO(read(branch+'.csv').decode())))
 cert=json.loads(read(branch+'.json'))
 ids=range(len(rows));assert len(rows)==65==len(cert['profiles'])
 nominal=0;steps=[];labels=[r['fold'] for r in rows];graphs={};details={};changes=set()
 for i,r in enumerate(rows):
  assert int(r['dev_id'])==i and int(r['T1'])==cert['decisions']['T1'][i]
  losses=[F(float(r['loss_'+k]))*(2**54) for k in 'NM']
  assert all(x.denominator==1 for x in losses)
  a,b=map(int,losses);own=int(r['T1']);base=int(r['T0'])
  nominal+=(base-own)*(b-a)
  steps.append((2*own-1)*(b-a))
 for g in sorted(set(labels)):
  rows_g=[i for i in ids if labels[i]==g];n=len(rows_g);assert n>=2
  board=[]
  for t,i in enumerate(rows_g):
   p=cert['profiles'][i];assert p['row']==i and p['source']==rows_g+['mean']
   gap=int(rows[i]['missing_M'])-int(rows[i]['missing_N'])
   def pick(x):return int(gap>0) if 10*abs(gap)>=126 or x==0 else int(x>0)
   own=int(rows[i]['T1']);assert pick(p['margins'][t])==own
   marked={u for u,v in enumerate(p['margins'][:-1]) if pick(v)!=own}
   assert t not in marked
   board.append(marked);changes.update((i,rows_g[u]) for u in marked)
  table,inc=masks(board)
  if n<=8:assert table==truth(board)
  details[g]=dict(rows=rows_g,arcs=[sorted(B) for B in board],intersections=inc,
    patterns=[[[rows_g[t] for t in pattern],count] for pattern,count in sorted(table.items())])
  graphs[g]=[(sum(steps[rows_g[t]] for t in pattern),len(pattern),count) for pattern,count in table.items()]
 assert sorted(changes)==sorted(map(tuple,cert['swaps']))
 assert len(graphs)==6
 scale=len(rows)*2**54
 assert F(nominal,scale)==F(cert['exact_loss']['T0'])-F(cert['exact_loss']['T1'])
 events=Counter({(nominal,0):1})
 for g in sorted(graphs):
  updated=Counter()
  for (gain,size),old in events.items():
   for delta,r,c in graphs[g]:updated[gain+delta,size+r]+=old*c
  events=updated
 total=sum(events.values());assert total==prod(avoid(labels.count(g),labels.count(g)) for g in graphs)
 by_size=Counter();by_gain=Counter()
 for (x,k),c in events.items():by_size[k]+=c;by_gain[x]+=c
 checks=cert['certificates']['no_self']['exact']
 assert F(min(by_gain),scale)==F(checks['min']) and F(max(by_gain),scale)==F(checks['max'])
 assert F(sum(x*v for x,v in by_gain.items()),scale*total)==F(checks['mean'])
 assert F(sum(x*v for x,v in by_size.items()),total)==sum(F(1,labels.count(labels[i])-1) for i,j in changes)
 result={'same_actions':by_size[0],'positive':sum(v for x,v in by_gain.items() if x>0),
         'tie_baseline':by_gain[0],'tie_matched':by_gain[nominal],
         'better_than_matched':sum(v for x,v in by_gain.items() if x>nominal),
         'at_least_matched':sum(v for x,v in by_gain.items() if x>=nominal)}
 summary=dict(total=total,nominal=nominal,scale=scale,counts=result,
              ratios={k:str(F(v,total)) for k,v in result.items()},
              fractions={k:v/total for k,v in result.items()},changes=dict(sorted(by_size.items())))
 save(branch+'.json',dict(summary=summary,steps=steps,groups=details))
 print(branch,summary['fractions'],flush=True)
for tag in ('main','view'):calculate(tag)
save('trace.json',dict(inputs=inputs,python=sys.version,argv=sys.argv))
