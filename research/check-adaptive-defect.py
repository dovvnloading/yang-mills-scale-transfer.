"""Exact local reset, shell growth and prior adverse-boundary controls.
No simulation of a Wilson measure or certified continuum calculation.
"""
from fractions import Fraction
from itertools import product, combinations
from random import Random
from math import ceil, log2, exp, sqrt, fsum
from pathlib import Path
from importlib.util import spec_from_file_location, module_from_spec
spec=spec_from_file_location("local",Path(__file__).with_name("check-local-defect.py"))
local=module_from_spec(spec)
spec.loader.exec_module(local)
m=local.m
mul, inv, step, anchor, kind, units, one, zero = (
    local.mul,local.inv,local.step,local.anchor,local.kind,local.units,local.one,local.zero)
require, add, scale, norm2=local.require,local.add,local.scale,local.norm2


def distance(x,y,N):
    return max(min((a-b)%N,(b-a)%N) for a,b in zip(x,y))


def region(inc, center, j, N):
    return {e for e in inc if kind(*e)=="free" and distance(e[0],center,N)<=2*j}


def data(A,inc,N):
    P={p for e in A for p in inc[e]}
    T={p for e in A for p in local.path_plaqs(e,N)}
    H={e for p in P|T for e in local.edges(p,N)}-A
    return P,T,H


def cost(U,P,N):
    return sum(Fraction(norm2(add(m.plaq(U,*p,N)[0],scale(-1,one))),2) for p in P)


def compare(U,R,A,inc,N,center=None,j=None):
    P,T,H=data(A,inc,N)
    d=lambda e:norm2(add(U[e][0],scale(-1,R[e][0])))
    E=sum(d(e) for e in A)
    B=sum(d(e) for e in H)
    C=sum(2*cost(R,[p],N) for p in P|T)
    reset=U.copy()
    for e in A:
        reset[e]=R[e]
    gap=cost(U,P,N)-cost(reset,P,N)
    bound=Fraction(E,40)-15*B-Fraction(5,2)*C
    require(gap>=bound,"reset energy inequality")
    if center is not None:
        require(all(distance(e[0],center,N)<=2*(j+1) for e in H),"halo containment")
    return E,B,C,gap


def random_cases(N):
    rng=Random(5521+N)
    sites,inc,neigh=local.incidence(N)
    free=[e for e in inc if kind(*e)=="free"]
    # Random coarse fields, including nonflat references.
    V={(x,d):rng.choice(units) for x in sites if x==anchor(x) for d in range(4)}
    R={e:(m.ref(V,*e),zero,zero) for e in inc}
    U=R.copy()
    for e in free:
        U[e]=(rng.choice(units),zero,zero)
    count=0
    for size in (1,8,32):
        A=set(rng.sample(free,size))
        compare(U,R,A,inc,N)
        count+=1
    for j in (0,1,2):
        x=rng.choice(sites)
        A=region(inc,x,j,N)
        if A:
            compare(U,R,A,inc,N,x,j)
            count+=1
    return count


def prior_dirty_boundary(N):
    _,inc,_=local.incidence(N)
    target=((0,0,1,1),0)
    center=target[0]
    flips=[target,((0,0,0,1),0),((0,0,1,0),0),((0,0,1,1),1),
           ((0,0,1,1),2),((0,0,1,1),3),((0,N-1,1,1),0)]
    R={e:m.Jone for e in inc}
    U=R.copy()
    for e in flips:
        require(kind(*e)=="free","dirty fixture free ownership")
        U[e]=(scale(-1,one),zero,zero)
    # The target alone is at the old local action minimum,
    # but a grown block can lower its energy.
    require(cost(U,inc[target],N)==0,"target not at adverse-boundary mode")
    _,_,_,single_gap=compare(U,R,{target},inc,N)
    require(single_gap==-12,"uncollared single-link negative control")
    first=None
    for j in range(4):
        A=region(inc,center,j,N)
        E,B,C,gap=compare(U,R,A,inc,N,center,j)
        if E>=1 and 2400*B<=E:
            require(C==0 and gap>=Fraction(E,160),"adverse cluster reset failed")
            first=j
            print(f"N={N}: adverse-boundary single reset {single_gap}; growth j={j}, E={E}, B={B}, reset gap={gap}")
            break
    require(first==1,"did not exercise growth from dirty initial collar")


def dirty_but_eligible():
    # A large irregularly filled cube with one exterior negative link.
    # This collar violates an arbitrarily small uniform-clean condition
    # but its aggregate energy is small relative to the interior.
    N=8
    sites,inc,_=local.incidence(N)
    center=(0,0,0,0);j=1
    A=region(inc,center,j,N)
    _,_,H=data(A,inc,N)
    boundary=next(e for e in sorted(H) if kind(*e)=="free")
    R={e:m.Jone for e in inc}
    U=R.copy()
    for e in A:
        U[e]=(scale(-1,one),zero,zero)
    # Take a nonzero small chordal deviation with rational quaternion
    # coordinates (stereographic t=1/2 gives q=(3/5,4/5,0,0)).
    U[boundary]=((Fraction(3,5),Fraction(4,5),0,0),zero,zero)
    E,B,C,gap=compare(U,R,A,inc,N,center,j)
    require(B>Fraction(1,100) and 2400*B<=E,"nonclean aggregate collar failed")
    require(C==0 and gap>=Fraction(E,160),"eligible reset gap")
    print(f"N=8: nonclean aggregate collar E={E}, B={B}, reset gap={gap}")


def growth_certificates():
    for m0 in (0,4,16,32,64,128):
        r=Fraction(1,2**m0)
        k=128+8*m0
        J=2400*k
        W=4*J+1
        require(2**k*r*r > 16*W**4,"growth termination arithmetic")
    # Explicit finite growth with rough shells, then a quiet relative
    # collar: testing selection does not assume every link in a shell
    # was itself small.
    E=[Fraction(1)]
    for _ in range(20):
        E.append(E[-1]*Fraction(2401,2400)+Fraction(1,1000))
    E.append(E[-1]+E[-1]/4800)
    stop=next(j for j in range(len(E)-1) if 2400*(E[j+1]-E[j])<=E[j])
    require(stop==20,"adaptive selector failed")
    print("six exact radius certificates and 20-shell growth control passed")


def smoothing_diagnostic():
    # One free centre, one free staple link varying inside the chart;
    # indicator F is discontinuous but its conditional mean is smooth.
    N=4
    _,inc,neigh=local.incidence(N)
    target=((0,0,1,1),0)
    exterior=next(e for e in sorted(neigh[target]) if kind(*e)=="free")
    ps=inc[target]
    U={e:m.Jone for p in ps for e in local.edges(p,N)}
    a=1/65536
    beta=1e9
    n=12
    grid=[a*(-1+(2*i+1)/n) for i in range(n)]
    def quad(t):
        U[exterior]=m.chart((t,0,0),(1,0,0),one)
        rows=[]
        for z in product(grid,repeat=3):
            U[target]=m.chart(z,(0,0,0),one)
            S=dS=0.0
            for p in ps:
                P,P1,_=m.plaq(U,*p,N)
                diff=add(P,scale(-1,one))
                S+=norm2(diff)/2
                dS+=m.dot(diff,P1)
            w=exp(-beta*S)/sqrt(1-norm2(z))
            rows.append((w,float(z[0]>=0),-beta*dS))
        Z=fsum(w for w,_,_ in rows)
        F=fsum(w*f for w,f,_ in rows)/Z
        score=fsum(w*s for w,_,s in rows)/Z
        cov=fsum(w*(f-F)*(s-score) for w,f,s in rows)/Z
        return F,cov
    t=a/4
    h=1e-9
    _,cov=quad(t)
    fd=(quad(t+h)[0]-quad(t-h)[0])/(2*h)
    require(abs(cov-fd)<=1e-5*max(1,abs(cov)),"continuous conditional score diagnostic")
    print(f"bounded indicator conditional score: covariance {cov:.8g}; finite difference {fd:.8g}, relative difference {abs(cov-fd)/max(1,abs(cov)):.3g}")


if __name__=="__main__":
    print("exact random reset geometry/energy cases",sum(random_cases(N) for N in (4,6,8)))
    for N in (4,6,8):
        prior_dirty_boundary(N)
    dirty_but_eligible()
    growth_certificates()
    smoothing_diagnostic()
