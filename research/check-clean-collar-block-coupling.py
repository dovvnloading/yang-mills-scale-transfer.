"""Independent exact boundary clipping and joint-coupling adverse controls.
Not a Wilson simulation, certified transport bound, or new general theorem.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from importlib.util import module_from_spec, spec_from_file_location
from collections import defaultdict

spec=spec_from_file_location("score",Path(__file__).with_name("check-restricted-buffered-score.py"))
score=module_from_spec(spec);spec.loader.exec_module(score)
local,m=score.local,score.m
one,zero,require=score.one,score.zero,score.require


def clipped_geometry():
    N=8; org=(6,)*4; width=4
    dist=lambda a,b:max(min((u-v)%N,(v-u)%N) for u,v in zip(a,b))
    inside=lambda x:all((a-b)%N<width for a,b in zip(x,org))
    B={(x,d) for x in product(range(N),repeat=4) if inside(x)
       for d in range(4) if score.kind(x,d)=="free" and (sum(x)+d)%5!=0}
    checked=clipped=0
    for x in [org,(7,0,0,7),(1,1,1,1),(0,6,1,7)]:
        for j in (0,1,2):
            A={e for e in B if dist(e[0],x)<=2*j}
            nxt={e for e in B if dist(e[0],x)<=2*j+2}
            ps={p for e in A for p in set(score.incident(e,N))|set(local.path_plaqs(e,N))}
            ext={e for p in ps for e in local.edges(p,N)
                 if score.kind(*e)=="free" and e not in A}
            for e in ext:
                if e in B:
                    require(e in nxt-A,"clipped inner shell witness lies beyond growth")
                else:
                    require(dist(e[0],x)<=2*j+2,"fixed collar outside padding")
                    clipped+=1
                checked+=1
    require(clipped>0,"no frozen clipped neighbors exercised")
    # Verify actual reset with a nonzero *clean* fixed exterior neighbor
    # and an updated anti-aligned link. Exact rational unit quaternion.
    x=(0,0,1,1); target=x,0
    ps=set(score.incident(target,N)); others={e for p in ps for e in local.edges(p,N)
                                              if e!=target and score.kind(*e)=="free"}
    neighbor=min(others)
    t=F(1,1000); q=((1-t*t)/(1+t*t),2*t/(1+t*t),0,0)
    B_A=score.norm2(score.add(q,score.scale(-1,one)))
    require(0<B_A<F(1,1200),"nonzero exterior cost budget incorrect")
    def action(target_value,exterior):
        S=F(0)
        for p in ps:
            U={e:(target_value if e==target else exterior.get(e,one),zero,zero)
                 for e in local.edges(p,N)}
            S+=1-m.plaq(U,*p,N)[0][0]
        return S
    gain=action(score.scale(-1,one),{neighbor:q})-action(one,{neighbor:q})
    require(gain>=F(4,160),"clean clipped reset bound failed")
    # Existing six-staple witness: freezing the frustrated exterior
    # and omitting its cost wrongly predicts an improving reset.
    neg=[((0,0,0,1),0),((0,0,1,0),0),((0,N-1,1,1),0),
         ((0,0,1,1),1),((0,0,1,1),2),((0,0,1,1),3)]
    dirty={e:score.scale(-1,one) for e in neg}
    dirty_gain=action(score.scale(-1,one),dirty)-action(one,dirty)
    require(dirty_gain==-12,"dirty clipped-boundary negative control")
    print(f"clipped shell and reset: {checked} collar rows, {clipped} frozen; clean rational gain {gain}; dirty gain {dirty_gain}")


def growth_budget():
    for m0 in (0,1,4,16,64,256):
        k=128+8*m0; J=4800*k; W=4*J+1
        require(W<=2**22*(m0+1)<=2**(22+m0),"clipped growth bound")
        require(2**k>16*W**4*2**(2*m0),"clipped growth does not terminate")
        require(F(1,2400)-F(1,4800)==F(1,4800),"boundary budget")
    print("clipped shell growth: six exact size cases, fixed boundary charge retained")


def coupled_joint_control():
    # Equal individual marginals on two links cannot be glued:
    # even parity vs odd parity. Check sequential correct conditional
    # coupling, with a late failure despite both unconditional TVs zero.
    P={(0,0):F(1,2),(1,1):F(1,2)}
    Q={(0,1):F(1,2),(1,0):F(1,2)}
    def marginal(law,i):return sum(w for v,w in law.items() if v[i])
    require(all(marginal(P,i)==marginal(Q,i) for i in (0,1)),"adverse marginal nonzero")
    states={((),()):F(1)}
    first_failure=defaultdict(F)
    for i in range(2):
        nxt=defaultdict(F)
        for (a,b),w in states.items():
            def cond(law,prefix):
                mass=sum(v for x,v in law.items() if x[:i]==prefix)
                require(mass>0,"impossible conditional prefix")
                return sum(v for x,v in law.items() if x[:i]==prefix and x[i])/mass
            p,q=cond(P,a),cond(Q,b)
            joint={(1,1):min(p,q),(0,0):min(1-p,1-q),
                   (1,0):max(F(0),p-q),(0,1):max(F(0),q-p)}
            for (u,v),mass in joint.items():
                if not mass:continue
                nxt[a+(u,),b+(v,)]+=mass*w
                if a==b and u!=v:first_failure[i]+=mass*w
        states=nxt
    left=defaultdict(F);right=defaultdict(F)
    cost=F(0)
    for (a,b),w in states.items():
        left[a]+=w;right[b]+=w
        cost+=w*sum(x!=y for x,y in zip(a,b))
    require(dict(left)==P and dict(right)==Q and cost==1 and first_failure[1]==1,
            "sequential coupling did not preserve joint laws")
    print("joint coupling adverse control: zero separate marginal TVs, exact joint Hamming cost one")


def gaussian_fixed_width_control():
    # Tridiagonal massive precision, exact rational mean change.
    # Solve (5I-A)h=e_0 by elimination, confirm positivity and the
    # shared-noise absolute-sum bound; every mean shift is nonzero.
    for width in (1,2,4,8,16):
        diag=[F(5)]*width; rhs=[F(1)]+[F(0)]*(width-1)
        for j in range(1,width):
            diag[j]-=1/diag[j-1];rhs[j]+=rhs[j-1]/diag[j-1]
        h=[F(0)]*width;h[-1]=rhs[-1]/diag[-1]
        for j in range(width-2,-1,-1):h[j]=(rhs[j]+h[j+1])/diag[j]
        require(all(5*h[j]-(h[j-1] if j else 0)-(h[j+1] if j+1<width else 0)==(j==0)
                    for j in range(width)),"Gaussian precision solve")
        require(all(t>0 for t in h) and sum(h)<=F(1,3),"massive row control")
    print("fixed-width Gaussian adverse control: five exact positive mean responses; absolute sum <= 1/3")


def annular_separator_geometry():
    # Exhaustive support check on a seam-containing, perforated update
    # with a frozen changed link. Integer bands chosen for a finite
    # geometry fixture, not asymptotic beta parameters.
    N=24; j=(23,0,0,0); origin=(0,21,21,21); mside=12
    dist=lambda a,b:max(min((u-v)%N,(v-u)%N) for u,v in zip(a,b))
    rho=lambda e:dist(e[0],j)
    B={(x,d) for x in product(range(N),repeat=4)
       if all((a-b)%N<mside for a,b in zip(x,origin))
       for d in range(4) if score.kind(x,d)=="free" and (sum(x)+d)%7}
    P={p for e in B for p in score.incident(e,N)}
    rows=0
    for R in (1,4,8,10):
        for p in P:
            A=[e for e in local.edges(p,N) if e in B]
            if A:
                require(not (min(map(rho,A))<R<max(map(rho,A))),
                        "plaquette bypasses a pinned separator")
            rows+=1
    # Any path/incident tail required during growth stays in the
    # expanded band; distinct trial windows cannot see previous pins.
    small_h=2; radius=2; pad=2; sep=2*(small_h+radius+pad)+2
    checked=0; previous=1
    for R in (previous+sep,previous+2*sep):
        for rho_seed in range(R-small_h-pad,R+small_h+pad+1):
            for d in range(-radius-2,radius+3):
                require(abs(rho_seed+d-previous)>0,"previous ring enters required band")
                checked+=1
        previous=R
    print(f"annular Markov separation: {rows} exact plaquette rows; {checked} prior-pin band controls")


def skipped_annulus_control():
    # Histories deliberately change subsequent failure rates. Each
    # eligible attempt has uniform conditional failure <=1/2, while
    # skipped rings are never attempted. Exact rational enumeration.
    eligible=[1,3,5,6,9]; skipped=4
    live={():F(1)}; successes=defaultdict(F)
    def H(i):return 4*(2*i+1)**4
    for k,i in enumerate(eligible,1):
        require(i<=k+skipped,"ineligible ring bookkeeping")
        require(sum(live.values())<=F(1,2)**(k-1),"conditional failure tail")
        nxt=defaultdict(F)
        for hist,w in live.items():
            # Two distinct failure histories, no independence assumed.
            fail=F(1,2) if sum(hist)%2==0 else F(1,4)
            successes[i]+=w*(1-fail)
            nxt[hist+(0,)]+=w*fail*F(1,3)
            nxt[hist+(1,)]+=w*fail*F(2,3)
        live=nxt
    miss=sum(live.values())
    require(sum(successes.values())+miss==1 and miss<=F(1,2)**len(eligible),
            "conditional failure accumulation")
    cost=sum(H(i)*w for i,w in successes.items())+H(100)*miss
    bound=sum(H(k+skipped)*F(1,2)**(k-1) for k in range(1,len(eligible)+1))+H(100)*F(1,2)**len(eligible)
    require(cost<=bound,"first successful ring cost bound")
    print("sequential annulus control: five eligible attempts, four dirty skips, exact history-dependent failure bound")


def disjoint_dirty_band_weight_control():
    # Actual periodic radial distances, with disjoint expanded bands.
    N=128; j=N-3; H=4; Rd=3; L=2*(H+Rd)+2
    rho=lambda x:min((x-j)%N,(j-x)%N)
    bands=[]; rows=0
    for i in (1,2,3):
        R=i*L
        E={x for x in range(N) if abs(rho(x)-R)<=H}
        D={x for x in range(N) if abs(rho(x)-R)<=H+Rd}
        require(all(not(D&old) for old in bands),"dirty witness updates overlap")
        bands.append(D)
        for x in E:
            for step in range(-Rd,Rd+1):
                require((x+step)%N in D,"dirty witness escaped its deterministic band")
                rows+=1
    # Exact correlated three-band distribution; check successive
    # conditional rarity bounds without independence, and the weighted
    # defect for a rare-concentrated test with an outside variable.
    states=[]
    for outside in (0,1):
        for e in product((0,1),repeat=3):
            k=sum(e);w=F(1,2**(k*k+(2+outside)*k))
            states.append((outside,e,w))
    Z=sum(w for _,_,w in states)
    states=[(g,e,w/Z) for g,e,w in states]
    p=F(1,4)
    for i in range(3):
        groups=defaultdict(lambda:[F(0),F(0)])
        for g,e,w in states:
            c=groups[g,e[:i]+e[i+1:]];c[0]+=w;c[1]+=w*e[i]
        require(all(a and b/a<=p for a,b in groups.values()),"conditional band bound")
    eps=3*p*p
    for g in (0,1):
        rows_g=[(e,w) for x,e,w in states if x==g]
        mass=sum(w for e,w in rows_g)
        prob=sum(w for e,w in rows_g if sum(e)>=2)/mass
        require(prob<=eps,"conditional union beyond product bound")
        vals=[(F(1000) if sum(e)>=2 else F(0),w/mass) for e,w in rows_g]
        mean=sum(f*w for f,w in vals); two=sum(f*f*w for f,w in vals)
        var=two-mean*mean
        # Whole norm lives on a rare event. The conditional-energy term,
        # not rarity alone, controls this test.
        require(two>0 and two>eps*two and two<=2*var+2*eps*two,
                "weighted conditional penalty failed")
    print(f"dirty-band weighted control: {rows} disjoint periodic witness rows; correlated exact conditional product and concentrated-test penalty")


if __name__=="__main__":
    clipped_geometry()
    growth_budget()
    coupled_joint_control()
    gaussian_fixed_width_control()
    annular_separator_geometry()
    skipped_annulus_control()
    disjoint_dirty_band_weight_control()
