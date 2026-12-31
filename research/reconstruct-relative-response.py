"""Reconstruct a rational solution using modular CRT; only exact integer residuals are accepted."""
import numpy as np
from math import isqrt,lcm,gcd
from sympy import nextprime
from time import time
from pathlib import Path

f=np.load("relative_certificate.npz")
K=f["K"].astype(np.int64); rhs=f["rhs"].astype(np.int64);w=f["w"].astype(np.int64)
n=len(K)
row_idx=[np.flatnonzero(row).tolist() for row in K]
def solve_mod(p):
    mat=np.column_stack((K,rhs))%p
    for j in range(n):
        piv=np.flatnonzero(mat[j:,j])
        if len(piv)==0:return None
        i=j+int(piv[0])
        if i!=j:mat[[i,j]]=mat[[j,i]]
        q=int(mat[j,j]);mat[j,j:]=(mat[j,j:]*pow(q,-1,p))%p
        factors=mat[j+1:,j].copy();active=np.flatnonzero(factors)
        if len(active):
            rows=active+j+1
            mat[rows,j:]=(mat[rows,j:]-factors[active,None]*mat[j,None,j:])%p
    ans=np.zeros(n,dtype=np.int64)
    for j in range(n-1,-1,-1):
        ans[j]=(mat[j,-1]-mat[j,j+1:-1]@ans[j+1:])%p
    assert np.all((K@ans-rhs)%p==0)
    return list(map(int,ans))
def reconstruct(a,m):
    bound=isqrt(m//2)
    r0,r1=m,a
    t0,t1=0,1
    while abs(r1)>bound:
        q=r0//r1
        r0,r1=r1,r0-q*r1
        t0,t1=t1,t0-q*t1
    if not t1:return None
    if t1<0:r1,t1=-r1,-t1
    if t1>bound or gcd(t1,r1)!=1 or (a*t1-r1)%m:return None
    return (r1,t1)
m=1; a=[0]*n;p=100003; t=time()
for k in range(1,160):
    p=int(nextprime(p))
    v=solve_mod(p)
    if v is None:continue
    inv=pow(m,-1,p)
    a=[x+m*((y-x)%p*inv%p) for x,y in zip(a,v)]
    m*=p
    if k%5:continue
    rs=[reconstruct(x,m) for x in a]
    print("tried",k,"bits",m.bit_length(),"reconstructed",sum(x is not None for x in rs),"s",round(time()-t,1),flush=True)
    if any(x is None for x in rs):continue
    den=lcm(*(x[1] for x in rs))
    z=[x[0]*(den//x[1]) for x in rs]
    if any(sum(int(K[i,j])*z[j] for j in row_idx[i])!=den*int(rhs[i]) for i in range(n)):continue
    response=-sum(int(w[j])*z[j] for j in np.flatnonzero(w))
    assert response!=0 and den>0
    import json
    Path("rational_response.json").write_text(json.dumps({"denominator":str(den),"numerators":[str(x) for x in z],"response_numerator":str(response)}))
    print("EXACT RESIDUAL VERIFIED, denominator digits",len(str(den)),"response numerator",response,"denominator",den,flush=True)
    break
else:raise RuntimeError("no reconstruction")
