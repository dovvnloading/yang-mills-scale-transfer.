"""Relative cube Dirichlet Hessian; finite Gaussian calculation, not the Wilson limit."""
import itertools as it
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from collections import deque
from hashlib import sha256

dirs=range(4)
def shift(x,d,s=1):
    y=list(x);y[d]+=s;return tuple(y)
def edges(p):
    x,a,b=p
    return [((x,a),1),((shift(x,a),b),1),((shift(x,b),a),-1),((x,b),-1)]
def incident(e):
    x,d=e
    return {(shift(x,j,s),min(d,j),max(d,j)) for j in dirs if j!=d for s in [0,-1]}
I={(x,d) for x in it.product(range(2,6),range(4),range(4),range(4)) for d in dirs}
Vfree=set(it.product(range(3,6),range(1,4),range(1,4),range(1,4)))
T={(shift(x,0,-1),0) for x in Vfree}
assert T <= I and len(T)==81
E=((1,0,0,0),1)
assert E not in I and E[0][0]%2
cols=sorted(I-T)
idx={e:i for i,e in enumerate(cols)}
ps=sorted(set.union(*(incident(e) for e in I|{E})))
A=np.zeros((len(ps),len(cols)),dtype=np.int64)
B=np.zeros(len(ps),dtype=np.int64)
for k,p in enumerate(ps):
    for e,s in edges(p):
        if e in idx:A[k,idx[e]]=s
        if e==E:B[k]=s
M=sp.csr_matrix(A)
K=(M.T@M).toarray().astype(np.int64)
rhs=np.asarray(M.T@B,dtype=np.int64)
w=np.zeros(len(cols),dtype=np.int64)
for e in [((2,0,0,0),1),((2,1,0,0),1)]:w[idx[e]]=1
V=sp.csr_matrix(K,dtype=float)
x=spsolve(V,rhs)
coeff=-w@x
schur=B@B-rhs@x
print("size H, tree, remaining, affected p",len(I),len(T),len(cols),len(ps))
print("max solve residual",max(abs(K@x-rhs)), "a=",coeff,"s=",schur, "var e",1/schur)
print("candidate local conditional variance of half squared mean lower:",1.5*coeff**4/schur**2)
# Independent uniform box exterior connectivity check; hidden endpoints all in box.
bounds=[range(0,8),range(-2,6),range(-2,6),range(-2,6)]
vertices=set(it.product(*bounds))
edges0={(v,d) for v in vertices for d in dirs if shift(v,d) in vertices and (v,d) not in I|{E}}
adj={v:[] for v in vertices}
for v,d in edges0:
    wv=shift(v,d);adj[v].append(wv);adj[wv].append(v)
root=(0,-2,-2,-2);seen={root};q=deque([root])
while q:
    for v in adj[q.popleft()]:
        if v not in seen:seen.add(v);q.append(v)
assert vertices-seen==Vfree
print("box exterior connected including all boundary vertices, isolated interior",len(seen),len(vertices-seen))
# Exact nonzero coefficient certificate modulo a prime. All operations in int64 within bound.
def modular_solve(K,rhs,p):
    mat=np.column_stack((K,rhs))%p;n=len(K);det=1
    for j in range(n):
        piv=np.flatnonzero(mat[j:,j])
        if len(piv)==0:return None
        i=j+int(piv[0])
        if i!=j:mat[[i,j]]=mat[[j,i]];det=-det
        q=int(mat[j,j]);det=det*q%p
        mat[j,j:]=(mat[j,j:]*pow(q,-1,p))%p
        factors=mat[j+1:,j].copy()
        active=np.flatnonzero(factors)
        if len(active):
            rows=active+j+1
            mat[rows,j:]=(mat[rows,j:]-factors[active,None]*mat[j,None,j:])%p
    ans=np.zeros(n,dtype=np.int64)
    for j in range(n-1,-1,-1):
        ans[j]=(mat[j,-1]-mat[j,j+1:-1]@ans[j+1:])%p
    assert np.all((K@ans-rhs)%p==0)
    return det%p,ans
for p in (1009,1013,1019):
    r=modular_solve(K,rhs,p)
    if r is None:
        print("prime singular",p);continue
    det,y=r; residue=int(-w@y)%p
    print("prime, determinant, response residue",p,det,residue)
    if residue:
        print("EXACT NONZERO rational response certified")
        np.savez("relative_certificate.npz",K=K,rhs=rhs,w=w,solution=y,prime=p,det=det)
        break
else:raise RuntimeError("no certificate")
