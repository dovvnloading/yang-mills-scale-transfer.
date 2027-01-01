"""Checks the admitted new canonical collective-score interface.

Exact geometry only for the all-phase support check; finite nonlinear
conditional quadrature is a numerical diagnostic, not a spectral theorem.
"""
from itertools import product
from math import exp, fsum, sqrt, prod
from pathlib import Path
from importlib.util import spec_from_file_location, module_from_spec
spec=spec_from_file_location("local",Path(__file__).with_name("check-local-defect.py"))
local=module_from_spec(spec);spec.loader.exec_module(local)
m=local.m
step, anchor, kind, one, zero=m.step,m.anchor,m.kind,m.one,m.zero
require, mul, add, scale, norm2=m.require,m.mul,m.add,m.scale,m.norm2


def incident(e,N):
    x,d=e
    for j in range(4):
        if j==d:
            continue
        prev=tuple((a-int(k==j))%N for k,a in enumerate(x))
        for y in (x,prev):
            yield y,min(d,j),max(d,j)


def partner_offsets():
    table={}
    for parity in product((0,1),repeat=4):
        x=tuple(2+t for t in parity)
        for d in range(4):
            e=x,d
            if kind(*e)!="free":
                continue
            others={b for p in incident(e,8) for b in local.edges(p,8)
                    if kind(*b)=="free" and b!=e}
            offsets={tuple(a-b for a,b in zip(t,x)) for t,_ in others}
            require(all(max(map(abs,v))<=1 for v in offsets),"local tail step exceeds one")
            table[parity,d]=offsets
    return table


def phase_geometry(N,n,r):
    width=2*n+2*r
    y=(N//2-1,0,N//2-1,1)
    anchors={tuple(2*((a+b)%(N//2)) for a,b in zip(y,i))
             for i in product(range(n),repeat=4)}
    varied={ (tuple((a+b)%N for a,b in zip(h,p)),d)
            for h in anchors for p in product((0,1),repeat=4)
            for d in range(4) if p[d]==1}
    P={p for e in varied for p in incident(e,N)}
    source={b for p in P for b in local.edges(p,N) if kind(*b)=="free"}
    require(len(source)<=4*(2*n+2)**4,"source gradient count")
    require(len(varied)==32*n**4,"reference ownership")
    cases=0;rows=0
    for w in product((0,1),repeat=4):
        x0=tuple((2*a-b-r)%N for a,b in zip(y,w))
        rel=lambda x:tuple((a-b)%N for a,b in zip(x,x0))
        inside=lambda x:all(t<width for t in rel(x))
        require(all(inside(x) for x,d in varied|source),"direct mixed derivative not zero")
        depth=lambda x:min(min(t+1,width-t) for t in rel(x))
        require(all(depth(x)>=r-1 for x,d in source),"source-to-far margin")
        # Exact enumeration compressed into parity/face classes. A
        # coordinate in the deep interior has the same ±1 membership
        # as every other interior coordinate of that parity.
        classes=[(-1,1),(0,1),(1,(width-2)//2),(2,(width-2)//2),
                 (width-1,1),(width,1)]
        offsets=partner_offsets()
        shell_count=actual=0
        for group in product(classes,repeat=4):
            t=tuple(v for v,_ in group)
            if all(0<=v<width for v in t):
                continue
            count=prod(c for _,c in group)
            shell_count+=count
            p=tuple((a+b)%2 for a,b in zip(x0,t))
            for d in range(4):
                candidates=offsets.get((p,d),())
                pairs=[tuple(a+b for a,b in zip(t,o)) for o in candidates]
                near=[v for v in pairs if all(0<=a<width for a in v)]
                if near:
                    actual+=count
                    require(all(min(min(a+1,width-a) for a in v)==1 for v in near),
                            "near-facing derivative")
        require(shell_count==(width+2)**4-width**4,"translated collar")
        require(actual<=4*shell_count,"score row count")
        # Any far tail outside this collar has no plaquette with a near
        # tail, from the unit-tail geometry. Source and near-facing
        # supports therefore separate by at least r-2 graph steps.
        require(min(depth(x) for x,d in source)-1>=r-3,"buffer separation")
        rows+=actual;cases+=1
    print(f"N={N}, n={n}, r={r}: {cases} phases; {rows} exact collar score rows")
    return cases


def mixed_score_diagnostic():
    N=4
    _,inc,neigh=local.incidence(N)
    ref_anchor=(0,0,0,0); direction=0
    varied={(tuple(a+b for a,b in zip(ref_anchor,p)),direction)
            for p in product((0,1),repeat=4) if p[direction]==1}
    sps={p for e in varied for p in inc[e]}
    s_links={e for p in sps for e in local.edges(p,N)}
    # A near free link coupled to the coarse source, and a far free
    # neighbor with no direct reference mixed term.
    # Require nonzero linearized couplings to avoid selecting a symmetry-zero
    # covariance as our positive control. The quadrature remains nonlinear.
    def sign(p,e):
        return (1,1,-1,-1)[local.edges(p,N).index(e)]
    def source_coupling(e):
        return sum(sign(p,e)*sum(sign(p,b) for b in local.edges(p,N) if b in varied)
                   for p in inc[e])
    def far_coupling(e,b):
        return sum(sign(p,e)*sign(p,b) for p in inc[e]&inc[b])
    near,far=next((e,b) for e in sorted(s_links)
                 if kind(*e)=="free" and source_coupling(e)
                 for b in sorted(neigh[e])
                 if kind(*b)=="free" and b not in s_links and far_coupling(e,b))
    require(not (inc[far]&sps),"direct coarse/far term not zero")
    ps=sorted(sps|inc[near]|inc[far])
    links={b for p in ps for b in local.edges(p,N)}
    beta=2e8
    a=1/65536
    grid=[a*(-1+(2*i+1)/6) for i in range(6)]
    def chart_value(u):
        return (sqrt(1-norm2(u)),*u)
    def quad(v,Y):
        Rv=m.chart((v,0,0),(1,0,0),one)
        Qy=m.chart((Y,0,0),(1,0,0),one)
        terms=[]
        for z in product(grid,repeat=3):
            qz=(chart_value(z),zero,zero)
            UV={}; UY={}
            for e in links:
                R=Rv if e in varied else m.Jone
                Q=qz if e==near else (chart_value((Y,0,0)),zero,zero) if e==far else m.Jone
                UV[e]=m.jm(Q,R)
                UY[e]=m.jm(Qy if e==far else Q,(R[0],zero,zero))
            S=sv=sy=0.0
            for p in ps:
                pv,pv1,_=m.plaq(UV,*p,N)
                py,py1,_=m.plaq(UY,*p,N)
                diff=add(pv,scale(-1,one))
                require(norm2(add(pv,scale(-1,py)))<1e-24,"jet values differ")
                S+=norm2(diff)/2
                sv+=m.dot(diff,pv1)
                sy+=m.dot(diff,py1)
            # Conditional near law at fixed far y; its Haar factor.
            w=exp(-beta*S)/sqrt(1-norm2(z))
            terms.append((w,beta*sv,beta*sy))
        Z=fsum(w for w,_,_ in terms)
        mv=fsum(w*v for w,v,_ in terms)/Z
        my=fsum(w*y for w,_,y in terms)/Z
        cov=fsum(w*(v-mv)*(y-my) for w,v,y in terms)/Z
        return -my,cov,Z
    v=a/4;Y=a/5;h=1e-9
    score,cov,Z=quad(v,Y)
    fd=(quad(v+h,Y)[0]-quad(v-h,Y)[0])/(2*h)
    require(abs(fd-cov)<=1e-5*max(1,abs(cov)),"mixed marginal score derivative")
    require(abs(cov)>1,"degenerate score control")
    print(f"nonlinear mixed normalization score: near={near}, far={far}, covariance={cov:.8g}, "
          f"finite difference={fd:.8g}, relative error={abs(fd-cov)/abs(cov):.3g}")
    # Two coarse values with unnormalized prior factors. The fixed
    # factors can include their (Y-independent) marginal normalizers.
    # A rare prior state and large centred/noncentred test values stress
    # the normalized posterior derivative, not a generic theorem.
    def posterior(Y):
        s0,_,Z0=quad(-v,Y);s1,_,Z1=quad(v,Y)
        p0=(1e-5)*Z0; p1=(1-1e-5)*Z1
        w0=p0/(p0+p1);w1=p1/(p0+p1)
        g0,g1=1000.,-2.
        mean=w0*g0+w1*g1
        c=w0*w1*(g0-g1)*(s0-s1)
        return mean,c
    u,d=posterior(Y)
    fd2=(posterior(Y+h)[0]-posterior(Y-h)[0])/(2*h)
    require(abs(fd2-d)<=1e-5*max(1,abs(d)),"posterior derivative mismatch")
    print(f"rare-weight normalized posterior score: covariance={d:.8g}, finite difference={fd2:.8g}")


if __name__=="__main__":
    cases=sum(phase_geometry(N,n,r) for N,n,r in ((16,2,4),(20,3,5)))
    print(f"exact buffered source/collar checks: {cases} all-phase configurations")
    mixed_score_diagnostic()
