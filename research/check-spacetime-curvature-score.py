"""Exact geometry, parity and complex-transfer controls for CELL-SCORE-GAP."""
from fractions import Fraction as F
from itertools import product
from math import ceil


def require(ok, msg):
    if not ok:
        raise AssertionError(msg)


def add(x,v,L):
    return tuple((a+b)%L for a,b in zip(x,v))


def axis(i,s=1):
    return tuple(s*(j==i) for j in range(4))


def corners(axes):
    return [tuple(u[axes.index(i)] if i in axes else 0 for i in range(4))
            for u in product((0,1),repeat=len(axes))]


def faces(x,L):
    return {(add(x,u,L),i,j)
            for i in range(4) for j in range(i+1,4)
            for u in corners([a for a in range(4) if a not in (i,j)])}


def reflect(p,x,k,L):
    z,i,j=p
    out=list(z)
    # Reflection through the middle of cell x in axis k. A face
    # with extent one in that axis reflects its lower endpoint.
    out[k]=(2*x[k]+1-z[k]-(k in (i,j)))%L
    return tuple(out),i,j


def deleted(e,b):
    x,d=e
    return 1<=x[d]%b<=b-2 and all(x[k]%b==0 for k in range(4) if k!=d)


def safe(e):
    x,d=e
    return d==0 and all(x[k]%2 for k in (1,2,3))


def geometry(L,b,n):
    K=L//b
    cubes=0
    owner={}
    for x in product(range(L),repeat=4):
        f=faces(x,L)
        require(len(f)==24,"cell face count")
        for k in range(4):
            require({reflect(p,x,k,L) for p in f}==f,"not step symmetric")
        for p in f:
            owner[p]=owner.get(p,0)+1
        cubes+=1
    require(len(owner)==6*L**4 and all(k==4 for k in owner.values()),
            "plaquette counted four times")
    # Signed arbitrary coefficients (including spatial and temporal changes).
    w=lambda x: F((sum((k+1)*a for k,a in enumerate(x))*7+x[0]*x[2])%21-11)
    weighted={}
    incidence={}
    for z,i,j in owner:
        edges=((z,i),(add(z,axis(i),L),j),(add(z,axis(j),L),i),(z,j))
        selected=[e for e in edges if safe(e)]
        require(len(selected)<=1,"safe links share an incident plaquette")
        if selected:
            require(not any(deleted(e,b) for e in edges),"safe link impacts I")
            e=selected[0]
            c=sum(w(add(z,tuple(-a for a in u),L))
                  for u in corners([k for k in range(4) if k not in (i,j)]))/4
            weighted[e]=weighted.get(e,F(0))+c
            incidence[e]=incidence.get(e,0)+1
    hits=0
    for e,d in weighted.items():
        x,k=e
        expected=F(6,8)*sum(w(add(x,tuple(-a for a in u),L))
                            for u in corners([1,2,3]))
        require(incidence[e]==6 and d==expected,"signed coefficient sum")
        require(not deleted(e,b),"safe link not in W")
        cell=tuple(v//b for v in x)
        starts={tuple((cell[j]-h[j])%K for j in range(4))
                for h in product(range(n),repeat=4)}
        require(len(starts)==n**4,"aligned block count")
        hits+=len(starts)
    require(len(weighted)==L**4//8,"odd sublattice count")
    print(f"spacetime L={L},b={b}: {cubes} cells, {4*cubes} reflection rows, "
          f"{len(owner)} faces, {len(weighted)} safe links, {hits} hits")


def sampling():
    checks=0
    for L in (4,8,12,16,24,32,64,128):
        band=[k for k in range(-L//2,L//2) if 4*abs(k)<L]
        require(len(band)==2*ceil(F(L,4))-1,"band dimension")
        require(L*len(band)**3>=F(L**4,64),"volume dimension")
        for a,b in product(band,repeat=2):
            # Geometric-series sum on odd sites is zero unless the
            # difference is a multiple of L/2. In band this iff a=b.
            require(((a-b)%(L//2)==0)==(a==b),"spatial sampling alias")
            checks+=1
    # Nyquist cosine: not zero globally, identically zero on odd sites.
    alias=[1,0,-1,0]*2
    require(sum(x*x for x in alias)>0 and not any(alias[1::2]),"Nyquist adverse")
    # Positivity of total scalar susceptibility does not bound an
    # individual orientation if the covariance cancels in the sum.
    require(1+1-2==0,"orientation cancellation adverse")
    print(f"spacetime parity: {checks} exact no-alias pairs; Nyquist and orientation adverse")


# Exact complex rational arithmetic.
def q(a=0,b=0):
    return (F(a),F(b))


def plus(a,b):
    return a[0]+b[0],a[1]+b[1]


def neg(a):
    return -a[0],-a[1]


def times(a,b):
    return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])


def scl(a,x):
    return a[0]*x,a[1]*x


def conj(a):
    return a[0],-a[1]


def sumq(xs):
    r=q()
    for a in xs:
        r=plus(r,a)
    return r


def mm(a,b):
    return [[sumq(times(a[i][k],b[k][j]) for k in range(2))
             for j in range(2)] for i in range(2)]


def mp(a,n):
    r=[[q(i==j) for j in range(2)] for i in range(2)]
    for _ in range(n):
        r=mm(r,a)
    return r


def trace(a):
    return plus(a[0][0],a[1][1])


def adj(a):
    return [[conj(a[j][i]) for j in range(2)] for i in range(2)]


def transfer():
    checks=0
    T=[[q(F(3,4)),q(F(1,4))],[q(F(1,4)),q(F(3,4))]]
    for L in (4,8):
        Z=trace(mp(T,L))[0]
        paths=list(product((0,1),repeat=L))
        law={}
        for x in paths:
            mass=F(1)
            for t in range(L):
                mass*=T[x[t]][x[(t+1)%L]][0]
            law[x]=mass/Z
        require(sum(law.values())==1,"cyclic partition")
        for a,b,c in product((-1,0,2),repeat=3):
            B=[[q(a,c),q(b,-a)],[q(b,-a),q(c,b)]]
            mean=scl(trace(mm(B,mp(T,L-1))),1/Z)
            J=[[plus(B[i][j],neg(times(mean,T[i][j]))) for j in range(2)]
               for i in range(2)]
            score={x:[plus(scl(B[x[t]][x[(t+1)%L]],1/T[x[t]][x[(t+1)%L]][0]),neg(mean))
                      for t in range(L)] for x in paths}
            corr=[sumq(scl(times(conj(score[x][0]),score[x][t]),law[x])
                       for x in paths) for t in range(L)]
            for r in range(1,L):
                rhs=scl(trace(mm(mm(mm(adj(J),mp(T,r-1)),J),mp(T,L-r-1))),1/Z)
                require(corr[r]==rhs and rhs[0]>=0 and rhs[1]==0,
                        "complex-adjoint cyclic trace")
                checks+=1
            require(corr[0][0]>=0 and corr[0][1]==0,"true coincident variance")
            zero=scl(sumq(corr),L)
            roots=(q(1),q(0,1),q(-1),q(0,-1))
            for step in (1,2,3):
                chi=scl(sumq(times(roots[(step*r)%4],corr[r]) for r in range(L)),L)
                require(chi[1]==0 and 0<=chi[0]<=zero[0],"axis momentum squeeze")
                checks+=1
    imaginary=[[q(0,1),q()],[q(),q(0,-1)]]
    wrong=trace(mm(mm(mm(imaginary,T),imaginary),T))
    right=trace(mm(mm(mm(adj(imaginary),T),imaginary),T))
    require(wrong[0]<0<right[0],"transpose versus adjoint adverse")
    print(f"spacetime transfer: {checks} exact complex cyclic/profile checks; adjoint adverse")


if __name__=="__main__":
    geometry(8,4,1)
    geometry(12,4,2)
    geometry(16,8,1)
    sampling()
    transfer()
