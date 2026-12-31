"""Independent exact jet/overlap checks, plus nonlinear Hessian diagnostics.

Integer Q8 jets give exact path identities at arbitrary noncommuting
configurations. The chart checks use floating point directional Hessians,
not simulations of the Wilson law or certified spectral extrema.
"""
from collections import Counter
from itertools import product, combinations
from math import sqrt, fsum
from random import Random
from importlib.util import spec_from_file_location, module_from_spec
from pathlib import Path

spec = spec_from_file_location("bridge", Path(__file__).with_name("check-canonical-bridge.py"))
bridge = module_from_spec(spec)
spec.loader.exec_module(bridge)
mul, inv, step, anchor, kind, one, units = (
    bridge.mul, bridge.inv, bridge.step, bridge.anchor, bridge.kind,
    bridge.one, bridge.units)
dirs = range(4)
zero = (0, 0, 0, 0)
Jone = (one, zero, zero)


def require(condition, msg):
    if not condition:
        raise ValueError(msg)


def add(*xs):
    return tuple(map(sum, zip(*xs)))


def scale(c, x):
    return tuple(c*v for v in x)


def norm2(x):
    return sum(v*v for v in x)


def dot(a, b):
    return sum(x*y for x, y in zip(a,b))


def jm(a, b):
    q, v, w = a
    r, t, s = b
    return (mul(q,r), add(mul(v,r),mul(q,t)),
            add(mul(w,r),scale(2,mul(v,t)),mul(q,s)))


def ji(a):
    # The whole path is unit-valued, so inversion is conjugation
    # and its first and second derivatives are conjugated too.
    return tuple(inv(x) for x in a)


def hol(U, x, ds, N):
    j = Jone
    for d in ds:
        j = jm(j,U[x,d])
        x = step(x,d,N)
    return j, x


def plaq(U, x, a, b, N):
    return jm(jm(jm(U[x,a], U[step(x,a,N),b]),
                 ji(U[step(x,b,N),a])), ji(U[x,b]))


def swaps(p, d):
    ds = [j for j in dirs if p[j]] + [d]
    original = ds[:]
    target = ([d,d] + [j for j in dirs if j != d and p[j]]
              if p[d] else [j for j in dirs if p[j] or j == d])
    records = []
    for i, k in enumerate(target):
        j = ds.index(k,i)
        while j > i:
            a,b = ds[j-1:j+1]
            records.append((ds[:j-1],a,b))
            ds[j-1],ds[j] = b,a
            j -= 1
    require(ds == target, "wrong sorted path")
    return original, target, records


def ref(V, x, d):
    return V[anchor(x),d] if x[d]%2 else one


def exact_checks(N):
    rng = Random(717+N)
    sites = list(product(range(N),repeat=4))
    V = {(x,d):rng.choice(units) for x in sites if x == anchor(x) for d in dirs}
    U = {}
    for x in sites:
        for d in dirs:
            k = kind(x,d)
            q = one if k == "tree" else V[anchor(x),d] if k == "pivot" else rng.choice(units)
            a = rng.choice(units[2:]) if k == "free" else zero
            U[x,d] = q, mul(a,q), scale(-norm2(a),q)
    # Separate reference lift check: repeat the coarse plaquette only
    # when both of its active fine directions cross cell boundaries.
    R = {(x,d):(ref(V,x,d),zero,zero) for x in sites for d in dirs}
    pc = Counter()
    c = Counter()
    checked = 0
    for x in sites:
        for a,b in combinations(dirs,2):
            want = one
            if x[a]%2 and x[b]%2:
                y = anchor(x)
                ya = step(step(y,a,N),a,N)
                yb = step(step(y,b,N),b,N)
                want = mul(mul(mul(V[y,a],V[ya,b]),inv(V[yb,a])),inv(V[y,b]))
            require(plaq(R,x,a,b,N)[0] == want, "reference plaquette mismatch")
        for d in dirs:
            r = anchor(x)
            p = tuple(v%2 for v in x)
            original,target,records = swaps(p,d)
            j = Jone
            for pref,a,b in records:
                C,y = hol(U,r,pref,N)
                P = plaq(U,y,min(a,b),max(a,b),N)
                if a>b:
                    P=ji(P)
                j=jm(j,jm(jm(C,P),ji(C)))
                pc[y,min(a,b),max(a,b)] += len(records)
                h=r
                for t in pref:
                    c[h,t] += len(records)*len(pref)
                    h=step(h,t,N)
            A,_=hol(U,r,original,N)
            B,_=hol(U,r,target,N)
            require(j == jm(A,ji(B)), "telescoping jet mismatch")
            require(j == jm(U[x,d],(inv(ref(V,x,d)),zero,zero)),
                    "canonical fibre jet mismatch")
            checked += 1
    require(max(pc.values()) == 20 and max(c.values()) == 85, "overlap mismatch")
    print(f"N={N}: {checked} exact second-order path jets, overlaps 20/85")


def chart(q, v, R):
    s = sqrt(1-norm2(q))
    p=dot(q,v)
    a=(s,*q)
    b=(-p/s,*v)
    c=(-norm2(v)/s-p*p/s**3,0,0,0)
    return mul(a,R),mul(b,R),mul(c,R)


def nonlinear_case(N, seed):
    rng=Random(seed)
    sites=list(product(range(N),repeat=4))
    # Flat coarse connection with a nontrivial seam holonomy, then
    # arbitrary Q8 coarse gauge transformations; links need not be small.
    H={x:rng.choice(units) for x in sites if x==anchor(x)}
    V={}
    for x,h in H.items():
        for d in dirs:
            y=step(step(x,d,N),d,N)
            base=(0,1,0,0) if d==0 and x[0]==N-2 else one
            V[x,d]=mul(mul(h,base),inv(H[y]))
    # Nonzero coarse curvature from a small perturbation of one link.
    eps=1/2048
    a=(0,0,0,0)
    V[a,1]=chart((eps/8,0,0),(0,0,0),V[a,1])[0]
    U={}
    coordinates={}
    vnorm2=qnorm2=0.0
    for x in sites:
        for d in dirs:
            R=ref(V,x,d)
            if kind(x,d)=="free":
                u=tuple(rng.uniform(-eps/32,eps/32) for _ in range(3))
                v=tuple(rng.uniform(-1,1) for _ in range(3))
                U[x,d]=chart(u,v,R)
                coordinates[x,d]=(u,v,R)
                vnorm2+=norm2(v)
                qnorm2+=norm2(U[x,d][1])
            else:
                U[x,d]=(R,zero,zero)
    pnorm2=hess=maxcurv=0.0
    for x in sites:
        for a,b in combinations(dirs,2):
            P,P1,P2=plaq(U,x,a,b,N)
            diff=add(P,scale(-1,one))
            maxcurv=max(maxcurv,sqrt(norm2(diff)))
            pnorm2+=norm2(P1)
            hess+=norm2(P1)+dot(diff,P2)
    require(0 < maxcurv <= eps,"nonlinear fixture not in small-field domain")
    require(sqrt(qnorm2) <= sqrt(20*pnorm2)+2*eps*sqrt(85*qnorm2)+1e-8,
            "differentiated metric bound failed")
    require(vnorm2/40 <= hess <= 33*vnorm2, "nonlinear Hessian interval failed")
    # Independent second difference of scalar Wilson action using only
    # actual quaternion products, not first/second derivative propagation.
    def energy(t):
        W={}
        for e in U:
            if e not in coordinates:
                W[e]=U[e]
                continue
            u,v,R=coordinates[e]
            z=tuple(x+t*y for x,y in zip(u,v))
            W[e]=(mul((sqrt(1-norm2(z)),*z),R),zero,zero)
        return fsum(0.5*norm2(add(plaq(W,x,a,b,N)[0],scale(-1,one)))
                    for x in sites for a,b in combinations(dirs,2))
    dt=1e-6
    fd=(energy(dt)+energy(-dt)-2*energy(0))/dt**2
    require(abs(fd-hess) <= 1e-6*abs(hess), "independent action difference mismatch")
    print(f"N={N}: curvature {maxcurv:.8g}, Wilson Hessian Rayleigh quotient {hess/vnorm2:.8g}, "
          f"relative difference {abs(fd-hess)/abs(hess):.3g}")


def negative_control():
    N=4
    sites=list(product(range(N),repeat=4))
    U={(x,d):Jone for x in sites for d in dirs}
    e=next(e for e in U if kind(*e)=="free")
    neg=scale(-1,one)
    U[e]=(neg,(0,-1,0,0),one)
    hess=0
    for x in sites:
        for a,b in combinations(dirs,2):
            P,P1,P2=plaq(U,x,a,b,N)
            hess+=norm2(P1)+dot(add(P,neg),P2)
    require(hess == -6,"large-curvature negative Hessian control")
    print("outside small-field region: exact single-link geodesic Hessian -6")


if __name__ == "__main__":
    for N in (4,6):
        exact_checks(N)
        nonlinear_case(N,922+N)
    negative_control()
