"""Two transition population forecasts. Observation choice never enters the physical trajectory.
All models are fitted within technical training groups. No field from a held-out future is a selector input.
"""
import numpy as np
from dataclasses import dataclass
from cohort import check
def flat(x):
    return x.reshape(len(x),-1)
def error(y,p):
    return np.abs(y-p).mean(axis=-1)
class Ridge:
    """Equal block scale given by centered training RMS length. Linear kernel, intercept unpenalized."""
    def __init__(self,X,Y,lam=1.):
        n=len(Y);self.m=Y.mean(0);self.factors=[]
        K=np.zeros((n,n))
        for a in X:
            check(len(a)==n,'block shape')
            u=a.mean(axis=0);c=a-u;s=float(np.sum(c*c)/n)
            if s<=1.e-16:self.factors.append(None);continue
            K+=(c@c.T)/s;self.factors.append((c,u,s))
        self.alpha=np.linalg.solve(K/len(X)+lam*np.eye(n),Y-self.m)
    def local_weights(self,X):
        # Mean blockwise squared distance divided by training mean squared radius.
        d=np.zeros((len(X[0]),len(self.alpha)))
        for a,f in zip(X,self.factors):
            if f is None: continue
            c,u,s=f;v=a-u
            d+=(np.sum(v*v,axis=1)[:,None]+np.sum(c*c,axis=1)[None,:]-2*(v@c.T))/s
        d/=len(X)
        w=np.exp(d.min(1,keepdims=True)-d)
        return w/w.sum(1,keepdims=True)
    def __call__(self,X):
        check(len(self.factors)==len(X),'feature count')
        k=np.zeros((len(X[0]),len(self.alpha)))
        for a,f in zip(X,self.factors):
            if f is not None:
                c,u,s=f;k+=((a-u)@c.T)/s
        return self.m+(k/len(X))@self.alpha
def subset(blocks,idx):
    return [b[idx] for b in blocks]
def split(g):
    for v in np.unique(g):
        yield np.where(g!=v)[0],np.where(g==v)[0]
def parts(a):
    return list(np.split(a,2,axis=-1))

class Reader:
    # Same estimators in every comparison. No access to treatment labels, hidden vectors or unselected data.
    def __init__(self,early,A,Y):
        self.masks=[Ridge(early+[v],Y) for v in parts(A)]
        self.none=Ridge(early,Y);self.both=Ridge(early+parts(A),Y)
    def one(self,early,action,observed):
        return self.masks[action](early+[observed])
    def replay(self,early,A,Y):
        return np.stack([error(Y,self.one(early,j,a)) for j,a in enumerate(parts(A))],axis=1)

class Dynamics:
    # z16 -> z40 -> z120. Separate intervals, with early context carried to day five.
    def __init__(self,Z,A,Y):
        self.to40=Ridge(Z,A);self.to120=Ridge(Z+parts(A),Y)
    def transition(self,Z,A):
        return self.to120(Z+parts(A))
    def estimate(self,Z):
        a=self.to40(Z)
        return a,self.transition(Z,a)

@dataclass
class Frozen:
    reader: Reader
    direct: Ridge
    model: Dynamics
    innovations: tuple
    fixed: int
    def choose(self,early,Z):
        # Joint resampling: one complete error pair per inner-held-out donor, uniform weights.
        # Predictions are affine. Separate their mean and the propagated innovations
        # to integrate the full set of simulations without materializing repeated input blocks.
        a,y=self.model.estimate(Z)
        direct=self.direct(Z).ravel()
        u,v=self.innovations
        pret=[np.repeat(b[:1],len(u),axis=0) for b in Z]
        zero=np.zeros_like(u)
        ey=self.model.transition(pret,u)-self.model.transition(pret,zero)+v
        base=[np.repeat(b[:1],len(u),axis=0) for b in early]
        losses=[];local=[];weights=self.model.to40.local_weights(Z)
        for act,(aj,uj) in enumerate(zip(parts(a),parts(u))):
            center=self.reader.one(early,act,aj)
            offset=self.reader.one(base,act,uj)-self.reader.one(base,act,np.zeros_like(uj))
            by_draw=np.abs((center-y)[:,None,:]+(offset-ey)[None,:,:]).mean(2)
            losses.append(by_draw.mean(1))
            local.append((by_draw*weights).sum(1))
        return dict(D=direct,L=local[0]-local[1],T=losses[0]-losses[1],sim_losses=np.column_stack(losses),a=a,y=y)
    def literal(self,early,Z):
        # Slower explicit simulation for testing the affine shortcut.
        a=self.model.to40(Z);u,v=self.innovations
        costs=[]
        for du,dv in zip(u,v):
            obs=a+du
            future=self.model.transition(Z,obs)+dv
            costs.append(self.reader.replay(early,obs,future))
        return np.mean(costs,axis=0)

def train(g,early,Z,A,Y):
    check(len(np.unique(g))>=3,'training groups')
    n=len(g);u=np.empty_like(A);v=np.empty_like(Y);loss=np.zeros((n,2));hits=np.zeros(n,int)
    for left,right in split(g):
        hits[right]+=1
        zl,zr=subset(Z,left),subset(Z,right)
        m=Dynamics(zl,A[left],Y[left])
        u[right]=A[right]-m.to40(zr)
        v[right]=Y[right]-m.transition(zr,A[right])
        r=Reader(subset(early,left),A[left],Y[left])
        loss[right]=r.replay(subset(early,right),A[right],Y[right])
    check(np.all(hits==1),'crossfit')
    return Frozen(Reader(early,A,Y),Ridge(Z,loss[:,0:1]-loss[:,1:2]),Dynamics(Z,A,Y),(u,v),int(loss.mean(0).argmin()))
