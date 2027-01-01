"""Checks the admitted new canonical collective-score interface.

Exact geometry only for the all-phase support check; finite nonlinear
conditional quadrature is a numerical diagnostic, not a spectral theorem.
"""
from itertools import product
from fractions import Fraction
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


def local_padding_and_rough_exterior():
    # The two-tail padding is required by the actual path swaps, not
    # just by the Wilson action's one-tail incidence.
    N=8; total=0
    for parity in product((0,1),repeat=4):
        x=tuple(2+i for i in parity)
        for d in range(4):
            e=x,d
            if kind(*e)!="free":
                continue
            for p in set(incident(e,N))|set(local.path_plaqs(e,N)):
                for y,_ in local.edges(p,N):
                    require(max(abs(a-b) for a,b in zip(x,y))<=2,
                            "near Hessian requires a plaquette outside the local padding")
                    total+=1
    # A rough -1 link lies well outside a seam-wrapping padded cube.
    # With reference V=1 its actual six plaquettes all have deficit 2,
    # but none can meet any of the near variables or required path links.
    N=20; width=12; origin=(18,18,18,18)
    rel=lambda x:tuple((a-b)%N for a,b in zip(x,origin))
    pad=lambda x:all(t<width+2 or t>=N-2 for t in rel(x))
    remote=(tuple((a+15)%N for a in origin),0)
    require(kind(*remote)=="free","remote witness is not a free link")
    for p in incident(remote,N):
        require(all(not pad(x) for x,d in local.edges(p,N)),
                "dirty remote plaquette touches local padding")
        U={b:(scale(-1,one) if b==remote else one,zero,zero)
              for b in local.edges(p,N)}
        value=m.plaq(U,*p,N)[0]
        require(value==scale(-1,one),"rough exterior control is not exact")
    # Exact Wilson action jet: the remote sign flip contributes a
    # constant 12 to S but leaves a local nonzero Hessian unchanged.
    near=(tuple((a+3)%N for a in origin),0)
    require(kind(*near)=="free" and pad(near[0]),"local jet not free")
    ps=set(incident(near,N))|set(incident(remote,N))
    require(len(ps)==12,"local/remote incident plaquettes overlap")
    def action_jet(rough):
        S=dS=ddS=0
        for p in ps:
            U={b:((one,(0,1,0,0),(-1,0,0,0)) if b==near else
                  (scale(-1,one),zero,zero) if rough and b==remote else m.Jone)
                 for b in local.edges(p,N)}
            q,dq,ddq=m.plaq(U,*p,N)
            S+=1-q[0]; dS-=dq[0]; ddS-=ddq[0]
        return S,dS,ddS
    clean=action_jet(False); dirty=action_jet(True)
    require(dirty==(clean[0]+12,clean[1],clean[2]) and clean[2]>0,
            "remote rough configuration changed the local Wilson derivatives")
    print(f"local Hessian padding: {total} exact path/incident tail rows; six remote negative plaquettes excluded; action jets {clean} -> {dirty}")


def remote_normalizer_control():
    # Arbitrary correlated distant-exterior weights. The normalized
    # likelihood ratios must depend only on the collar, even though
    # the absolute normalizers of the two coarse values differ.
    F=Fraction
    weights={(0,0):2,(0,1):13,(1,0):29,(1,1):3}
    kernel={0:{0:5,1:7},1:{0:6,1:8}}
    Z={v:sum(w*kernel[v][c] for (c,r),w in weights.items()) for v in kernel}
    require(Z[0]!=Z[1],"normalizer control is degenerate")
    def likelihood_ratio(c,r):
        w=weights[c,r]
        return F(w*kernel[0][c],Z[0])/F(w*kernel[1][c],Z[1])
    require(all(likelihood_ratio(c,0)==likelihood_ratio(c,1) for c in (0,1)),
            "normalized likelihood ratio depends on distant coordinate")
    ratios=[likelihood_ratio(c,r) for c,r in weights]
    cross=F(7*6,8*5)
    require(max(ratios)/min(ratios)==cross and min(ratios)<=1<=max(ratios),
            "common far base measure normalization mismatch")
    print("local exterior normalization: exact unequal normalizers and correlated remote weights")


def weighted_local_defect_controls():
    # State tuples (coarse v, far Y, chart label, exact mass).
    # These test the conditional-normalization and label algebra, not
    # physical fields, probabilities or energy absorption.
    F=Fraction
    def check(rows,expected_p_high):
        total=sum(w for _,_,_,w in rows)
        rows=[(v,y,l,F(w,total)) for v,y,l,w in rows]
        mean=sum(v*w for v,y,l,w in rows)
        rows=[(F(v)-mean,y,l,w) for v,y,l,w in rows]
        p=sum(w for g,y,l,w in rows if l==1)
        require((p>=F(1,2))==expected_p_high,"unexpected chart mass")
        def norm_projection(keys):
            groups={}
            for g,y,l,w in rows:
                k=keys(y,l);a,b=groups.get(k,(0,0));groups[k]=a+w,b+w*g
            return sum(b*b/a for a,b in groups.values() if a)
        overall=sum(w*g*g for g,y,l,w in rows)
        pred=norm_projection(lambda y,l:y)
        augmented=norm_projection(lambda y,l:(y,l))
        label=norm_projection(lambda y,l:l)
        bad=sum(w*g*g for g,y,l,w in rows if not l)
        good=[(g,y,w) for g,y,l,w in rows if l]
        gc=sum(g*w for g,y,w in good)/p
        gv=sum(w*(g-gc)**2 for g,y,w in good)
        # exact squared maximal correlation for a finite two-valued g:
        # conditional good-label prediction variance divided by gv
        goodgroups={}
        for g,y,w in good:
            a,b=goodgroups.get(y,(0,0));goodgroups[y]=a+w,b+w*(g-gc)
        gp=sum(b*b/a for a,b in goodgroups.values() if a)
        eps=gp/gv if gv else F(0)
        require(pred<=augmented<=overall,"conditional projection ordering")
        if p>=F(1,2):
            require(pred<=eps*overall+bad/p,"weighted X defect misses information")
            require(pred<=eps*overall+2*bad,"uniform coefficient two failed")
        else:
            require(pred<=overall,"low chart-mass fallback failed")
        return p,pred,label,eps,overall
    a=check([(-1,0,1,40),(-1,1,1,40),(1,0,1,41),(1,1,1,39),
             (-1,0,0,4),(1,1,0,12)],True)
    b=check([(1,1,1,3),(-1,0,0,1)],True)
    require(b[1]==b[2]==b[4]>0 and b[3]==0,
            "label-only adverse control did not defeat within-label contraction")
    c=check([(1,1,1,1),(-1,0,0,3)],False)
    require(c[1]==c[4],"low chart-mass case should be fully predictable")
    print("local exterior defect: three exact rational fixtures; label-only and low-mass adverse controls passed")


if __name__=="__main__":
    cases=sum(phase_geometry(N,n,r) for N,n,r in ((16,2,4),(20,3,5)))
    print(f"exact buffered source/collar checks: {cases} all-phase configurations")
    mixed_score_diagnostic()
    local_padding_and_rough_exterior()
    remote_normalizer_control()
    weighted_local_defect_controls()
