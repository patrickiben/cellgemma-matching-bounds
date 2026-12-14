"""An aggregate worked example. No model, data reader, NumPy or network required.

This checks the arithmetic conditional on the two savings and reversal sets.
Run the full reconstruction for the premise about those fitted decisions.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
import json, sys
from pathlib import Path
if not __debug__: raise RuntimeError('assertions required')
report=json.loads(Path(__file__).with_name('RESULTS.json').read_bytes())
gain8,gain11=map(Q,report['main_savings'])
assert gain8>gain11>0

# Assign one of twelve sources to each row. Disallow a fixed point.
# Keep counts indexed by the remaining columns and the total saving.
def count(source8,source11):
    @lru_cache(None)
    def visit(mask):
        if not mask:return {Q(0):1}
        row=12-mask.bit_count()
        result=Counter()
        for col in range(12):
            bit=1<<col
            if row==col or not mask & bit:continue
            value=gain8 if row==8 and col!=source8 else gain11 if row==11 and col!=source11 else Q(0)
            for subtotal,number in visit(mask-bit).items():result[subtotal+value]+=number
        return result
    return visit((1<<12)-1)
law=count(1,1)
total=sum(law.values())
assert set(law)=={gain8,gain11,gain8+gain11}
assert min(count(1,2))==0     # two available sources remove the obstruction
summary=report['branches']['main']
expected=summary['gains_complete_mismatch']
assert min(law)/65==Q(expected['min']) and max(law)/65==Q(expected['max'])
assert sum(k*v for k,v in law.items())/(65*total)==Q(expected['mean'])
assert Q(law[gain8+gain11],total)==Q(9,11)==Q(summary['counts']['exact']['same_actions'])
print('Assignments for the group of 12:',total)
for saving,ct in sorted(law.items()):
    print('Gain %.9f with fraction %s'%(float(saving/65),Q(ct,total)))
print('Giving the two recipients different erasing sources makes a zero gain feasible.')

# Independently test the prefix-rank calculation against complete enumerations.
def check_rank(m):
    G=range(m)
    deranged=[p for p in permutations(G) if all(p[i]!=i for i in G)]
    hits=0
    for s in range(1,m-1):
        allowed=[[mask for mask in range(1,1<<m) if not mask & (1<<i)] for i in range(s)]
        for choices in product(*allowed):
            reach={0}
            ranks=[]
            for eligible in choices:
                new={u|(1<<j) for u in reach for j in G if (eligible & ~u) & (1<<j)}
                reach.update(new)
                ranks.append(max(u.bit_count() for u in reach))
            weights=[(s-i)**2 for i in range(s)]+[0]
            formula=sum((weights[i]-weights[i+1])*ranks[i] for i in range(s))
            brute=max(sum(weights[i] for i in range(s) if choices[i] & (1<<p[i])) for p in deranged)
            assert brute==formula
            hits+=1
    return hits
print('Exhaustive erasure-set configurations with 3 to 5 labels checked:',sum(map(check_rank,range(3,6))))

