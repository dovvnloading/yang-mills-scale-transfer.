"""Numerical Schur-score identity and exact shell support bookkeeping, N=8.
Linear additive Maxwell model only; not a Wilson simulation or a proof of mixing.
"""
from itertools import product,combinations
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve,cg
from pathlib import Path
import importlib.util
spec=importlib.util.spec_from_file_location("fiber",Path(__file__).with_name("check-fibre-geometry.py"))
f=importlib.util.module_from_spec(spec);spec.loader.exec_module(f)
N=8;nprime=4
free=[(x,d) for x in f.vertices(N) for d in f.dirs if not(f.is_tree((x,d)) or f.is_pivot((x,d)))]
index={e:i for i,e in enumerate(free)}
# One inner coarse direction-1 link anchored at (2,2,2,2).
anchor=(2,2,2,2);d0=1
def lifted(e):
    x,d=e
    return d==d0 and x[d]%2==1 and tuple(t-t%2 for t in x)==anchor
rr=[];cc=[];vv=[];src=[];row=0
for x in f.vertices(N):
    for a,b in combinations(f.dirs,2):
        s0=0
        for e,s in f.plaq(x,a,b,N):
            if e in index:rr.append(row);cc.append(index[e]);vv.append(s)
            if lifted(e):s0+=s
        src.append(s0);row+=1
D=sp.coo_matrix((vv,(rr,cc)),shape=(row,len(free)),dtype=float).tocsr()
K=(D.T@D).tocsr()
B=D.T@np.asarray(src)
inside=lambda x:all(1<=p<=4 for p in x)
collar=lambda x:all(0<=p<=5 for p in x) and not inside(x)
near=np.array([i for i,(x,d) in enumerate(free) if inside(x)])
far=np.array([i for i,(x,d) in enumerate(free) if not inside(x)])
assert not np.any(B[far])
Knn=K[near][:,near].tocsc(); Kfn=K[far][:,near].tocsr();Kff=K[far][:,far].tocsr()
# Exactly zero structural rows away from collar.
noncollar=np.array([i for i,k in enumerate(far) if not collar(free[k][0])])
assert Kfn[noncollar].nnz==0
score=Kfn@spsolve(Knn,B[near])
full,info=cg(K,B,rtol=1e-13,atol=1e-14,maxiter=10000)
assert info==0
M=-full[far]
schur_score=Kff@M-Kfn@spsolve(Knn,Kfn.T@M)
assert np.max(np.abs(score-schur_score))<1e-10
assert np.max(np.abs(score[noncollar]))==0
print("free, near, far, noncollar",len(free),len(near),len(far),len(noncollar))
print("Schur identity discrepancy",np.max(np.abs(score-schur_score)))
print("exact zero structural rows",len(noncollar),"of",len(far))
count=0
for x in f.vertices(N):
    rel=tuple((-a)%N for a in x)
    # Relative tail at origin: enlarged cube [0,nprime) and ring [-1,nprime].
    count+=all(i==N-1 or i<=nprime for i in rel) and not all(i<nprime for i in rel)
assert count==(nprime+2)**4-nprime**4
print("exact translated collar multiplicity",count)
