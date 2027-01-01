"""Exact finite checks of physical-cell comparison and latent discrepancy.
Not a verification of the analytic measure statements for Wilson laws.
"""
from itertools import product
from fractions import Fraction as F
from math import prod
from random import Random

def require(ok,msg):
    if not ok:raise RuntimeError(msg)

def inside(x,o,r,N):
    return all((v-u)%N<w for v,u,w in zip(x,o,r))

def geometry():
    rows=0
    for n in (2,3,4,5):
        N=4*n+4;K=N//2
        for o in product((0,1,N-1),repeat=4):
            start=tuple(((v+1)//2)%K for v in o)
            r=tuple(n-v%2 for v in o)
            cells={tuple((a+i)%K for a,i in zip(start,idx)) for idx in product(*(range(w) for w in r))}
            for y in cells:
                for off in product((0,1),repeat=4):
                    x=tuple((2*a+b)%N for a,b in zip(y,off))
                    require(inside(x,o,(2*n,)*4,N),'complete-cell leaks outside actual tail cube')
                    rows+=1
            require(len(cells)==prod(r),'cell count')
            # Check a cell adjacent to each rectangle side fails containment.
            for d in range(4):
                for k in (-1,r[d]):
                    y=list(start);y[d]=(y[d]+k)%K
                    require(any(not inside(tuple((2*a+b)%N for a,b in zip(y,off)),o,(2*n,)*4,N) for off in product((0,1),repeat=4)),'partial-cell adverse')
        weight=sum(F(prod(n-a for a in ph),(2*n)**4) for ph in product((0,1),repeat=4))
        require(weight==F(2*n-1,2*n)**4,'phase normalization')
    print('latent cell geometry:',rows,'complete-cell tail memberships; partial-cell rejection and phase normalization')

def rect_count(A,r,N):
    origins=set()
    for x in A:
        for off in product(*(range(w) for w in r)):
            origins.add(tuple((v-i)%N for v,i in zip(x,off)))
    return F(len(origins),prod(r))

def monotonic():
    rng=Random(729);N=7;count=0
    # Nonseparable active sets and periodic seams.
    for n in (2,3,4):
        for _ in range(80):
            A={tuple(rng.randrange(N) for _ in range(4)) for _ in range(rng.randrange(1,8))}
            baseline=rect_count(A,(n,)*4,N)
            require(baseline>=1,'product BP coefficient')
            for ph in product((0,1),repeat=4):
                r=tuple(n-a for a in ph)
                require(rect_count(A,r,N)>=baseline,'normalized rectangle monotonicity')
                count+=1
    print('latent product form:',count,'exact rectangle ANOVA-coefficient comparisons')

def projection():
    # Two independent non-Haar cells given w; each cell has a coarse
    # bit and a discarded bit. Across w the marginal is dependent.
    xs=list(product((0,1),repeat=4))
    def weight(x,w):
        return F((2 if x[0]^x[1]^w else 1)*(3 if x[2]^x[3]^w else 1),48)
    # normalize each conditional w exactly.
    for w in (0,1):
        ws=[weight(x,w) for x in xs];z=sum(ws);ws=[v/z for v in ws]
        def proj(f,keep):
            buckets={}
            for x,v,p in zip(xs,f,ws):
                key=tuple(x[i] for i in keep)
                a,b=buckets.get(key,(F(0),F(0)));buckets[key]=(a+p*v,b+p)
            return [buckets[tuple(x[i] for i in keep)][0]/buckets[tuple(x[i] for i in keep)][1] for x in xs]
        def sub(f,g):return [a-b for a,b in zip(f,g)]
        def norm(a):return sum(w*x*x for w,x in zip(ws,a))
        rng=Random(87+w)
        for j in range(64):
            f=[F(rng.randrange(-5,6)) for x in xs]
            h=proj(f,(0,2));k=sub(f,h)
            energy=F(0)
            for keep in ((2,3),(0,1),()):
                pf=proj(f,keep);ph=proj(h,keep);pk=proj(k,keep)
                require(proj(pf,(0,2))==ph,'product coarse projection commutation')
                require(norm(sub(f,pf))==norm(sub(k,pk))+norm(sub(h,ph)),'joint orthogonal energy')
                if keep:energy+=norm(sub(k,pk))
            require(energy>=norm(k),'product fibre tensorization')
    print('latent product projections: 128 non-Haar conditional fixtures; commuting coarse projection and joint identity')

def density():
    count=0
    for eta in (F(1,8),F(1,16),F(1,100)):
        for a,b in product((-1,1),repeat=2):
            # Haar on Z/2; exact convolution and conditional discarded coordinate.
            for v in (-1,1):
                p={u:(1+a*eta*u)*(1+b*eta*u*v)/(1+a*b*eta**2*v) for u in (-1,1)}
                require(sum(p.values())==2,'conditional density normalization')
                require(all(abs(h-1)<=3*eta for h in p.values()),'pair fibre density bound')
                for c,d in product((-1,1),repeat=2):
                    q={u:(1+c*eta*u)*(1+d*eta*u*v)/(1+c*d*eta**2*v) for u in (-1,1)}
                    mix={u:(p[u]+2*q[u])/3 for u in p}
                    chi=sum((p[u]-mix[u])**2/(2*mix[u]) for u in p)
                    require(chi<=36*eta**2/(1-3*eta),'local latent chi-square')
                    count+=1
    require(F(36)/(1-3*F(1,8))<=58,'exponent constant')
    print('latent fibre density:',count,'exact conditional product/posterior mixture bounds')

if __name__=='__main__':
    geometry();monotonic();projection();density()
