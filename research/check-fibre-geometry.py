"""Exact geometry, quaternion fixture, and separate linearized Hessian diagnostic."""
import itertools as it
from collections import Counter
from random import Random
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

dirs=range(4)
def move(x,j,N,s=1):
    y=list(x);y[j]=(y[j]+s)%N;return tuple(y)
def path_swaps(x,d,N):
    v=[i%2 for i in x];r=tuple(i-j for i,j in zip(x,v))
    steps=[i for i in dirs if v[i]]+[d]
    target=([d,d]+[i for i in dirs if i!=d and v[i]]) if v[d] else [i for i in dirs if v[i] or i==d]
    orig=steps[:];swaps=[]
    for i,k in enumerate(target):
        j=steps.index(k,i)
        while j>i:
            a,b=steps[j-1:j+1]
            p=r
            for t in steps[:j-1]:p=move(p,t,N)
            swaps.append((p,min(a,b),max(a,b)))
            steps[j-1],steps[j]=b,a;j-=1
    assert steps==target
    return r,orig,target,swaps
def is_tree(e):
    x,d=e
    return x[d]%2==0 and all(x[j]%2==0 for j in range(d+1,4))
def is_pivot(e):
    x,d=e
    return x[d]%2==1 and all(x[j]%2==0 for j in dirs if j!=d)
def vertices(N):return it.product(range(N),repeat=4)
def plaq(x,a,b,N):
    return [((x,a),1),((move(x,a,N),b),1),((move(x,b,N),a),-1),((x,b),-1)]
def verify_counts(N):
    counts=Counter();weights=Counter()
    for x in vertices(N):
        for d in dirs:
            _,_,_,swaps=path_swaps(x,d,N)
            assert len(swaps)<=6
            for p in swaps:counts[p]+=1;weights[p]+=len(swaps)
    assert max(counts.values())==8 and max(weights.values())==20
    print("exact periodic overlap",N,max(counts.values()),max(weights.values()))
def mul(a,b):
    r,i,j,k=a;x,y,z,w=b
    return (r*x-i*y-j*z-k*w,r*y+i*x+j*w-k*z,r*z-i*w+j*x+k*y,r*w+i*z-j*y+k*x)
def conj(a):return (a[0],-a[1],-a[2],-a[3])
idq=(1,0,0,0)
def dist2(a,b):return sum((x-y)**2 for x,y in zip(a,b))
def exercise_quats(N,seed):
    rng=Random(seed)
    units=[tuple(s if i==j else 0 for i in dirs) for j in dirs for s in (-1,1)]
    U={(x,d):rng.choice(units) for x in vertices(N) for d in dirs}
    def hol(start,steps):
        z=idq;p=start
        for d in steps:z=mul(z,U[p,d]);p=move(p,d,N)
        return z
    def gauge(x):
        v=[i%2 for i in x];r=tuple(i-j for i,j in zip(x,v))
        return hol(r,[j for j in dirs if v[j]])
    G={x:gauge(x) for x in vertices(N)}
    lhs=0
    for x in vertices(N):
        for d in dirs:
            y=move(x,d,N);r,_,_,swaps=path_swaps(x,d,N)
            a=mul(mul(G[x],U[x,d]),conj(G[y]))
            v=hol(r,[d,d]) if x[d]%2 else idq
            lhs+=dist2(a,v)
    rhs=0
    for x in vertices(N):
        for a,b in it.combinations(dirs,2):
            z=idq
            for e,s in plaq(x,a,b,N): z=mul(z,U[e] if s==1 else conj(U[e]))
            rhs+=dist2(z,idq)
    assert lhs<=20*rhs
    print("quaternion exact fixture",N,seed,lhs,rhs)
def hessian(N):
    free=[(x,d) for x in vertices(N) for d in dirs if not(is_tree((x,d)) or is_pivot((x,d)))]
    assert len(free)==45*(N//2)**4
    index={e:i for i,e in enumerate(free)};rr=[];cc=[];vv=[];row=0
    for x in vertices(N):
        for a,b in it.combinations(dirs,2):
            for e,s in plaq(x,a,b,N):
                if e in index:rr.append(row);cc.append(index[e]);vv.append(s)
            row+=1
    D=sp.coo_matrix((vv,(rr,cc)),shape=(row,len(free)),dtype=float).tocsr()
    K=D.T@D
    lo=eigsh(K,k=1,which="SA",return_eigenvectors=False,tol=1e-7)[0]
    hi=eigsh(K,k=1,which="LA",return_eigenvectors=False,tol=1e-7)[0]
    assert lo>=1/20-1e-6 and hi<=24+1e-6
    print("linearized Hessian numerical control",N,len(free),lo,hi)
if __name__=="__main__":
    for N in (4,6,8):
        verify_counts(N)
        exercise_quats(N,4312+N)
        hessian(N)
