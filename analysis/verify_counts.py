"""Reconstruct the binary changes from the separate refit, verify every subset count."""
import csv,json,io,sys,hashlib
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
from collections import defaultdict, Counter
from itertools import product
from math import factorial,prod
source_root=Path(sys.argv[1])
output_root=Path(sys.argv[2])
trial_root=Path(sys.argv[3])
if not __debug__: raise RuntimeError('assertions required')
assert sys.flags.isolated and len(sys.argv)==4
assert all(q.is_absolute() and q.resolve()==q for q in (source_root,output_root,trial_root))
assert not any(output_root.is_relative_to(q) for q in (source_root,trial_root))
output_root.mkdir()
inputs={}
def read(path):
 raw=path.read_bytes()
 inputs[str(path)]=hashlib.sha256(raw).hexdigest()
 return raw
@lru_cache(None)
def rem(n,f):
 # Introduce one more forbidden edge. Delete both endpoints for the subtraction.
 assert 0<=f<=n
 return factorial(n) if f==0 else rem(n,f-1)-rem(n-1,f-1)
def verify_group(G,changes,patterns):
 # Check all mixed moments by counting assignments onto target sets.
 n=len(G)
 sensitive=[r for r in G if changes[r]]
 tests={r:(changes[r] if 2*len(changes[r])<=n-1 else set(G)-changes[r]-{r}) for r in sensitive}
 usually={r for r in sensitive if tests[r]!=changes[r]}
 found=Counter()
 for ids,ct in patterns:
  assert sorted(set(ids))==ids and set(ids)<=set(sensitive) and type(ct)==int and ct>0
  key=sum(1<<sensitive.index(i) for i in set(ids)^usually)
  part=key
  while True:
   found[part]+=ct
   if part==0:break
   part=(part-1)&key
 for test in range(2**len(sensitive)):
  required=[r for s,r in enumerate(sensitive) if (test>>s)&1]
  sources={0:1}
  for r in sorted(required,key=lambda i:len(tests[i])):
   nxt=defaultdict(int)
   for j in tests[r]:
    bit=1<<G.index(j)
    for mask,v in sources.items():
     if bit&mask==0:nxt[mask|bit]+=v
   sources=nxt
  free=sum(1<<G.index(r) for r in G if r not in required)
  combinations=sum(v*rem(n-len(required),(free&~u).bit_count()) for u,v in sources.items())
  assert combinations==found[test],('intersection',test,combinations,found[test])
 return len(sensitive)
def verify(branch):
 obs=list(csv.DictReader(io.StringIO(read(source_root/(branch+'.csv')).decode())))
 trials=json.loads(read(trial_root/(branch+'.json')))
 law=json.loads(read(source_root/('count-'+branch+'.json')))
 assert len(obs)==len(trials)==65
 scale=65*2**54;loss=[];groups=defaultdict(list)
 for i,r in enumerate(obs):
  assert int(r['dev_id'])==i and r['fold']==trials[i]['group']
  groups[r['fold']].append(i)
  loss.append([Q(float(r['loss_'+v])) for v in 'NM'])
 assert set(groups)==set(law['groups']) and len(groups)==6
 changes={};dist=[];m=0
 for name,idx in groups.items():
  for i in idx:
   record=trials[i];x,y=record['zeros'];scores=record['replace']
   assert set(scores)=={str(j) for j in idx}
   def policy(j):
    d=scores[str(j)];direction=int(d>0)-int(d<0)
    a=max(0,min(1260,10*x-63*direction));b=max(0,min(1260,10*y+63*direction))
    return int(b>a or b==a and y>x)
   assert policy(i)==int(obs[i]['T1'])
   changes[i]={j for j in idx if policy(j)!=policy(i)}
  group=law['groups'][name];assert group['rows']==idx
  p=group['patterns'];assert len(set(tuple(key) for key,k in p))==len(p)
  m+=verify_group(idx,changes,p)
  def gain(sw):
   return sum(loss[i][int(obs[i]['T0'])]-loss[i][int(obs[i]['T1'])^int(i in sw)] for i in idx)
  dist.append([(gain(sw),c,len(sw)) for sw,c in p])
 denominator=prod(rem(len(v),len(v)) for v in groups.values())
 original=sum(loss[i][int(r['T0'])]-loss[i][int(r['T1'])] for i,r in enumerate(obs))
 histogram=Counter();different=Counter()
 for event in product(*dist):
  k=prod(o[1] for o in event)
  histogram[sum(o[0] for o in event)]+=k
  different[sum(o[2] for o in event)]+=k
 stats=law['summary']
 assert stats['scale']==scale and original*2**54==stats['nominal']
 assert denominator==sum(histogram.values())==stats['total']
 assert {int(k):v for k,v in stats['changes'].items()}==different
 checks=dict(same_actions=different[0],positive=sum(v for s,v in histogram.items() if s>0),
   tie_baseline=histogram[0],tie_matched=histogram[original],
   better_than_matched=sum(v for s,v in histogram.items() if s>original),
   at_least_matched=sum(v for s,v in histogram.items() if s>=original))
 assert stats['counts']==checks
 fractions={k:str(Q(v,denominator)) for k,v in checks.items()}
 assert stats['ratios']==fractions and stats['fractions']=={k:float(Q(q)) for k,q in fractions.items()}
 return dict(exact=fractions,sensitive=m,patterns=prod(map(len,dist)),total=denominator,
   min=str(min(histogram)/65),max=str(max(histogram)/65))
data={k:verify(k) for k in ('main','view')}
try:verify_group([0,1,2],{0:{1},1:set(),2:set()},[[[],2]])
except AssertionError as exc:assert exc.args[0][0]=='intersection'
else:raise AssertionError('accepted wrong pattern counts at a correct total')
with (output_root/'count-check.json').open('x') as f:json.dump(dict(result=data,inputs=inputs,python=sys.version,argv=sys.argv),f,indent=2)
print(json.dumps(data,indent=2))
