"""No application-specific inputs. All comparisons use integers and the prior wins ties."""
from fractions import Fraction
import numpy as np
def assignment(a):
    """Exact integer primal-dual Hungarian solution. Returns cost and certificate."""
    n=len(a)
    if not n or any(len(r)!=n for r in a) or any(type(x)!=int for r in a for x in r):
        raise ValueError('nonempty square Python integer matrix required')
    u=[0]*(n+1);v=u.copy();owner=u.copy()
    for new in range(1,n+1):
        owner[0]=new
        pred=[0]*(n+1);todo=list(range(1,n+1));dist=[None]*(n+1)
        marked=[];j=0
        while owner[j]:
            marked.append(j)
            i=owner[j];row=a[i-1];dx=None
            for h in todo:
                d=row[h-1]-u[i]-v[h]
                if dist[h] is None or d<dist[h]:dist[h]=d;pred[h]=j
                if dx is None or dist[h]<dx:dx=dist[h];k=h
            for h in marked:
                u[owner[h]]+=dx;v[h]-=dx
            for h in todo:dist[h]-=dx
            j=k;todo.remove(k)
        while j:
            old=pred[j];owner[j]=owner[old];j=old
    pi=[-1]*n
    for j,i in enumerate(owner[1:]):pi[i-1]=j
    obj=sum(a[i][j] for i,j in enumerate(pi))
    assert obj==sum(u[1:])+sum(v[1:]) and all(u[i+1]+v[j+1]<=x for i,row in enumerate(a) for j,x in enumerate(row))
    return obj,pi,u[1:],v[1:]
def ends(a,symmetric=False):
    """Endpoints doubled. Symmetric optimizer is the mean of assignment and inverse."""
    c=[[x+a[j][i] if symmetric else 2*x for j,x in enumerate(row)] for i,row in enumerate(a)]
    lo=assignment(c); neg=assignment([[-x for x in row] for row in c])
    return (lo[0],-neg[0]),[lo,neg]
def decide(margin,prior,unlocked):
    return prior if not unlocked or margin==0 else int(margin>0)
def actions(lo,hi,prior,unlocked):
    if lo>hi:raise ValueError('empty')
    return {decide(x,prior,unlocked) for x in (lo,hi)}
def gate(s0,s1,b):
    if min(s0,s1,b)<0 or max(s0,s1)>1:raise ValueError('outside score domain')
    return int(s1>s0),abs(s1-s0)<2*b
def crossing(d,lo,hi,prior,open_):
    """Infimum mixture weight for a possible change, and whether threshold itself works."""
    if not lo<=d<=hi:raise ValueError('nominal margin outside')
    if len(actions(lo,hi,prior,open_))==1:return None,False
    target=1-decide(d,prior,open_)
    opposite=hi if target else lo
    return Fraction(-d,opposite-d),prior==target
def prices(c):
    """Full-column row oscillations, invariant to column permutations."""
    return [[max(t)-min(t) for r in c for t in [[u-v for u,v in zip(s,r)]]] for s in c]
def width_bound(w,U):
    """Upper bound on an unnormalized matching interval width."""
    return Fraction(sum(w[i][j] for i in U for j in U),len(U)) if U else Fraction()
