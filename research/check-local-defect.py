"""Exact finite geometry and bad-boundary controls for the local defect note.

No interacting-lattice Monte Carlo and no certified probability integrals.
"""
from itertools import product, combinations
from random import Random
from fractions import Fraction
from math import cos, sin, exp, pi, fsum, log
from importlib.util import spec_from_file_location, module_from_spec
from pathlib import Path
spec = spec_from_file_location("nonlinear", Path(__file__).with_name("check-nonlinear-fibre.py"))
m = module_from_spec(spec)
spec.loader.exec_module(m)
dirs, one, zero = m.dirs, m.one, m.zero
mul, inv, step, anchor, kind, units = m.mul,m.inv,m.step,m.anchor,m.kind,m.units
require, add, scale, norm2 = m.require,m.add,m.scale,m.norm2


def edges(p,N):
    x,a,b=p
    return [(x,a),(step(x,a,N),b),(step(x,b,N),a),(x,b)]


def incidence(N):
    sites=list(product(range(N),repeat=4))
    allp=[(x,a,b) for x in sites for a,b in combinations(dirs,2)]
    inc={(x,d):set() for x in sites for d in dirs}
    for p in allp:
        for e in edges(p,N):
            inc[e].add(p)
    require(all(len(q)==6 for q in inc.values()),"incident count mismatch")
    neigh={e:{b for p in q for b in edges(p,N)}-{e} for e,q in inc.items()}
    require(max(map(len,neigh.values()))<=18,"neighbour count mismatch")
    return sites,inc,neigh


def path_plaqs(e,N):
    x,d=e
    _,_,records=m.swaps(tuple(t%2 for t in x),d)
    out=[]
    for pref,a,b in records:
        y=anchor(x)
        for j in pref:
            y=step(y,j,N)
        out.append((y,min(a,b),max(a,b)))
    return out


def local_geometry(N):
    rng=Random(837+N)
    sites,inc,neigh=incidence(N)
    free=[e for e in inc if kind(*e)=="free"]
    # Nontrivial pure gauge coarse V: R's plaquettes are identity, while
    # individual reference links can be far from identity.
    H={x:rng.choice(units) for x in sites if x==anchor(x)}
    V={(x,d):mul(h,inv(H[step(step(x,d,N),d,N)]))
       for x,h in H.items() for d in dirs}
    R={e:m.ref(V,*e) for e in inc}
    # Sets need not be connected for the stated energetic bound.
    seam=[e for e in free if e[0][0] in (0,N-1)]
    tests=[{rng.choice(free)},set(rng.sample(seam,8)),set(rng.sample(free,17)),
           set(rng.sample(free,64))]
    # One locally connected set, including its irregular boundary.
    connected={rng.choice(seam)}
    for _ in range(32):
        fringe={n for e in connected for n in neigh[e] if kind(*n)=="free"}-connected
        if fringe:
            connected.add(rng.choice(sorted(fringe)))
    tests.append(connected)
    for A in tests:
        P=set(p for e in A for p in inc[e])
        D=set(p for e in A for p in path_plaqs(e,N))
        require(len(P)<=6*len(A) and len(D)<=6*len(A),"local plaquette bound")
        require(all(m.plaq({e:(R[e],zero,zero) for e in edges(p,N)},*p,N)[0]==one
                    for p in P|D),"reference curvature")
        U={e:(R[e],zero,zero) for e in inc}
        for e in A:
            U[e]=(mul(rng.choice([q for q in units if q!=one]),R[e]),zero,zero)
        require(all(norm2(add(U[e][0],scale(-1,R[e])))>=1 for e in A),"not dense")
        s=sum(Fraction(norm2(add(m.plaq(U,*p,N)[0],scale(-1,one))),2) for p in P)
        require(s>=Fraction(len(A),40),"local energy lower estimate failed")
    return len(tests)


def wrong_boundary_fixture(N=4):
    _,inc,_=incidence(N)
    # Find an edge whose six incident plaquettes can all be switched by
    # exterior free links, while all tree and coarse-pivot links remain 1.
    for e,ps0 in inc.items():
        if kind(*e)!="free":
            continue
        ps=sorted(ps0)
        others=sorted({b for p in ps for b in edges(p,N) if b!=e and kind(*b)=="free"})
        basis={}
        for j,b in enumerate(others):
            col=sum((1<<i) for i,p in enumerate(ps) if b in edges(p,N))
            combo=1<<j
            while col and col.bit_length() in basis:
                u,v=basis[col.bit_length()]
                col^=u
                combo^=v
            if col:
                basis[col.bit_length()]=(col,combo)
        col,combo=63,0
        while col and col.bit_length() in basis:
            u,v=basis[col.bit_length()]
            col^=u
            combo^=v
        if col:
            continue
        neg=scale(-1,one)
        U={b:m.Jone for b in inc}
        changed=[b for j,b in enumerate(others) if combo>>j&1]
        for b in changed:
            U[b]=(neg,zero,zero)
        p0=[m.plaq(U,*p,N)[0] for p in ps]
        U[e]=(neg,zero,zero)
        p1=[m.plaq(U,*p,N)[0] for p in ps]
        require(p0==[neg]*6 and p1==[one]*6,"bad-boundary witness mismatch")
        print(f"exact dirty-boundary witness: edge {e}; changed {changed}; affected action 12 -> 0")
        return
    raise ValueError("no dirty-boundary witness found")


def replay_dirty_boundary(N):
    e=((0,0,1,1),0)
    x,d=e
    ps={(y,min(d,j),max(d,j)) for j in dirs if j!=d
        for y in (x,tuple((v-int(i==j))%N for i,v in enumerate(x)))}
    changed=[((0,0,0,1),0),((0,0,1,0),0),((0,0,1,1),1),
             ((0,0,1,1),2),((0,0,1,1),3),((0,N-1,1,1),0)]
    require(e not in changed and all(kind(*b)=="free" for b in [e,*changed]),
            "witness used a constrained link")
    U={b:m.Jone for p in ps for b in edges(p,N)}
    neg=scale(-1,one)
    for b in changed:
        require(b in U,"witness outside incident plaquettes")
        U[b]=(neg,zero,zero)
    require(all(m.plaq(U,*p,N)[0]==neg for p in ps),"dirty sign before flip")
    U[e]=(neg,zero,zero)
    require(all(m.plaq(U,*p,N)[0]==one for p in ps),"dirty sign after flip")


def conditional_weight_control():
    # Abstract rare event conditioned on an exterior bit; all calculations
    # rational. Even a test entirely supported on E satisfies weighted
    # bound through the actual conditional variance, not rarity alone.
    q=Fraction(1,1000)
    rows=[(0,0,Fraction(1,4)),(0,1,Fraction(1,4)),
          (1,0,(1-q)/2),(1,1,q/2)]
    tests=[(0,0,0,1000),(4,-7,1,8),(2,2,2,2)]
    for vals in tests:
        lhs=sum(p*f*f for (h,b,p),f in zip(rows,vals) if h==1 and b==1)
        var=mass=Fraction(0)
        cond=[(p,f) for (h,b,p),f in zip(rows,vals) if h==1]
        pH=sum(p for p,_ in cond)
        mean=sum(p*f for p,f in cond)/pH
        var=sum(p*(f-mean)**2 for p,f in cond)
        mass=sum(p*f*f for p,f in cond)
        require(lhs<=2*var+2*q*mass,"weighted defect inequality failed")
    print("exact rational weighted-defect fixtures passed")


def aligned_tail_controls():
    # Midpoint angle quadrature for the aligned conditional law.
    # These numerical diagnostics are not certified probability estimates.
    for r in (0.125,0.25):
        for beta in (0,20,100,1000):
            k=6*beta
            def integral(lo,hi):
                n=12000
                h=(hi-lo)/n
                return h*fsum(sin(t)**2*exp(-k*(1-cos(t)))
                              for t in (lo+(i+0.5)*h for i in range(n)))
            tail=integral(r,pi)/integral(0,pi)
            bound=r**3/8*exp(-12*beta*r*r)
            require(tail>=bound,"aligned conditional tail below lower bound")
    print("eight aligned conditional tail quadrature diagnostics passed")
    rho=1/16384
    print("global-box exponential rate threshold",3*rho*rho)


if __name__=="__main__":
    t=sum(local_geometry(N) for N in (4,6,8))
    print(f"{t} exact local region geometry/energy checks")
    wrong_boundary_fixture()
    for N in (4,6,8,16):
        replay_dirty_boundary(N)
    print("exact dirty-boundary replay at N=4,6,8,16")
    conditional_weight_control()
    aligned_tail_controls()
