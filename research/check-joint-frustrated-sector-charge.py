"""Exact geometry, cap isometry, and finite dependent-law projection controls.

The analytic S^3 cap bound and actual law inequalities are in the note;
the finite projection fixtures check algebra and adverse coverage, not a Wilson simulation.
"""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from random import Random
from math import prod

def require(ok,msg):
    if not ok: raise RuntimeError(msg)

def shift(x,d,k,N):
    y=list(x);y[d]=(y[d]+k)%N;return tuple(y)

def perimeter(x,N,length):
    a=[]
    for d,sign in ((0,1),(1,1),(0,-1),(1,-1)):
        for _ in range(length):
            if sign==1:
                a.append((x,d));x=shift(x,d,1,N)
            else:
                x=shift(x,d,-1,N);a.append((x,d))
    require(len(set(a))==4*length,'perimeter distinct')
    return a

def inside(x,o,m,N):
    return all((v-u)%N<m for v,u in zip(x,o))

def owner(raw,N):
    x,d=raw
    if any(x[i]%2 for i in range(4) if i!=d):return None
    c=tuple(v//2 for v in x)
    return c,d

def geometry():
    frows=crows=0; fpack=cpack=0
    for m in (8,9,12,16,23,31):
        N=8*((4*(m+8)+7)//8)
        k=(m-4)//4
        require(k>=1,'fine pack')
        for o in product((0,1,N-2,N-1),repeat=4):
            start=tuple((v+v%2)%N for v in o)
            witnesses=set()
            for idx in product(range(k),repeat=4):
                x=tuple((v+4*i)%N for v,i in zip(start,idx))
                require(all(v%2==0 for v in x),'fine anchor parity')
                p=perimeter(x,N,2)
                require(all(inside(v,o,m,N) and inside(shift(v,d,1,N),o,m,N)
                            for v,d in p),'fine perimeter in actual cube')
                require(not witnesses.intersection(p),'traced dependent perimeters overlap')
                witnesses.update(p);frows+=1
            require(len(witnesses)==8*k**4,'fine witness count')
            fpack+=1
    for n in (4,5,8,13):
        K=4*(n+8);N=2*K;k=(n-2)//2
        require(k>=1,'coarse pack')
        for o in product((0,1,K-2,K-1),repeat=4):
            rawset=set();coarseset=set()
            for idx in product(range(k),repeat=4):
                y=tuple((v+2*i)%K for v,i in zip(o,idx))
                p=perimeter(y,K,1)
                require(not coarseset.intersection(p),'coarse witness overlap')
                coarseset.update(p)
                for z,d in p:
                    require(inside(z,o,n,K),'coarse perimeter outside')
                    x=tuple(2*v for v in z)
                    for e in ((x,d),(shift(x,d,1,N),d)):
                        require(owner(e,N)==(z,d) and e not in rawset,'unique coarse raw ownership')
                        rawset.add(e)
                crows+=1
            require(len(rawset)==8*k**4,'coarse packed raw count')
            cpack+=1
    print('joint cap packing:',frows,'fine disjoint witness rows over',fpack,'cubes;',crows,'coarse witnesses over',cpack,'cubes')

def overlap():
    n=0
    for width in (2,3,4,8,12):
        N=8*((4*(width+8)+7)//8)
        for length in (1,2):
            for x in ((0,)*4,(N-2,N-2,N-1,N-1),(N-1,0,N-2,1)):
                support=perimeter(x,N,length)
                origins=set()
                for z,d in support:
                    for p in product(range(width),repeat=4):
                        o=tuple((v-i)%N for v,i in zip(z,p))
                        origins.add(o)
                bound=(width+(2 if length==1 else 4))**4
                require(len(origins)<=bound,'single violated witness overlap')
                require(all(any(inside(z,o,width,N) for z,d in support) for o in origins),'origin membership')
                n+=len(origins)
    print('joint compatibility overlap:',n,'exact origin memberships for violated witnesses')

def qmul(a,b):
    w,x,y,z=a;v,i,j,k=b
    return (w*v-x*i-y*j-z*k,w*i+x*v+y*k-z*j,w*j-x*k+y*v+z*i,w*k+x*j-y*i+z*v)

def inv(a):return (a[0],-a[1],-a[2],-a[3])

def qprod(xs):
    a=(F(1),F(0),F(0),F(0))
    for b in xs:a=qmul(a,b)
    return a

def stereo(x,y,z):
    d=x*x+y*y+z*z;return ((1-d)/(1+d),2*x/(1+d),2*y/(1+d),2*z/(1+d))

def dist2(a,b):return sum((x-y)**2 for x,y in zip(a,b))

def cap_isometry():
    rng=Random(82861);count=0
    def draw():return stereo(*(F(rng.randrange(-4,5),5) for _ in range(3)))
    c=(-1,0,0,0)
    for _ in range(12):
        q=[draw() for _ in range(8)]
        for j in range(8):
            a=qprod(q[:j]);b=qprod(q[j+1:])
            target=qprod([inv(a),c,inv(b)])
            for sign in (1,-1):
                u=q[j] if sign==1 else inv(q[j])
                u0=target if sign==1 else inv(target)
                require(dist2(qprod([a,u,b]),c)==dist2(q[j],u0),'wrong cap isometry')
                count+=1
    # Raw Wilson adversary: six parallel partners negative, each staple
    # mode -1, other edges of a 2x2 perimeter positive.
    N=8;x=(0,)*4;d=0
    neg={(shift(x,j,sign,N),d) for j in (1,2,3) for sign in (-1,1)}
    # Each Wilson plaquette containing the target uses exactly one of
    # these parallel edges; all its other links are positive.
    count_staple=0
    for j in (1,2,3):
        for z in (x,shift(x,j,-1,N)):
            edges={(z,d),(shift(z,d,1,N),j),(shift(z,j,1,N),d),(z,j)}
            require((x,d) in edges and len(edges&neg)==1,'raw negative staple')
            count_staple+=1
    require(not (set(perimeter(x,N,2))&neg),'negative staple changes other perimeter edge')
    print('raw dirty mode:',count_staple,'negative staples; other coarse perimeter edges positive')
    # Rational simple comparison used for constants: 400*19/12^3 < 5.
    require(F(400*19,12**3)<5 and 19*19>7**3,'cap upper constant')
    print('joint cap isometry:',count,'exact nonabelian signed-perimeter rows; rational constant')

# Exactly interacting discrete model. Three coarse bits are xor of two
# raw bits each; weights correlate neighboring coarse labels and raw bits.
states=list(product((0,1),repeat=6))
def cstate(x):return tuple(x[2*i]^x[2*i+1] for i in range(3))
coarse=list(product((0,1),repeat=3))
def inE(v):return all(v)
def weight(x):
    v=cstate(x)
    return (5**v.count(0))*(2 if v[0]==v[1] else 1)*(2 if x[0]==x[4] else 1)
W=[F(weight(x)) for x in states];W=[v/sum(W) for v in W]
CW=[sum(w for x,w in zip(states,W) if cstate(x)==v) for v in coarse]

def proj(xs,ws,f,update):
    buckets=defaultdict(lambda:[F(0),F(0)])
    keep=[i for i in range(len(xs[0])) if i not in update]
    key=lambda x:tuple(x[i] for i in keep)
    for x,w,v in zip(xs,ws,f):
        p=buckets[key(x)];p[0]+=w*v;p[1]+=w
    return [buckets[key(x)][0]/buckets[key(x)][1] for x in xs]
def inner(w,a,b):return sum(x*y*z for x,y,z in zip(w,a,b))
def norm(w,a):return inner(w,a,a)
def sub(a,b):return [x-y for x,y in zip(a,b)]
def energy(xs,ws,f,blocks):
    return sum(norm(ws,sub(f,proj(xs,ws,f,b))) for b in blocks)
def conditional_q(xs,ws,events,blocks):
    return max(max(proj(xs,ws,events,b)) for b in blocks)

def finite():
    fb=[{2*i,2*i+1,2*((i+1)%3),2*((i+1)%3)+1} for i in range(3)]
    cb=[{i,(i+1)%3} for i in range(3)]
    ex=[F(inE(cstate(x))) for x in states];ec=[F(inE(v)) for v in coarse]
    q=max(conditional_q(states,W,[F(cstate(x)[i//2]==1) for x in states],[{i}]) for i in range(6))
    qf=conditional_q(states,W,ex,fb);qc=conditional_q(coarse,CW,ec,cb)
    require(qf<=q*q and qc<=q*q and q<1,'dependent disjoint iteration')
    # Exterior-compatible: all untouched witnesses hold. Every complement
    # state can be compatible with at most two updates.
    for xs,ws,ev,bs,isfine in ((states,W,ex,fb,True),(coarse,CW,ec,cb,False)):
        for x,e in zip(xs,ev):
            if e:continue
            v=cstate(x) if isfine else x
            count=0
            for b in bs:
                covered={i//2 for i in b} if isfine else b
                count+=all(v[i] for i in range(3) if i not in covered)
            require(count<=2,'compatibility overlap')
    r=Random(9);tests=0;hpass=0
    fixtures=[[F(int(i==j)) for i in range(len(states))] for j in range(len(states))]
    fixtures += [[F(r.randrange(-10,11),3) for _ in states] for _ in range(100)]
    fixtures += [[(F(10**5) if e else F(1))*(-1 if x[0] else 1) for x,e in zip(states,ex)]]
    eps=F(1,2);df=qf*2/(eps*(1-qf));dc=qc*2/(eps*(1-qc))
    for f in fixtures:
        mean=inner(W,f,[F(1)]*len(f));f=[v-mean for v in f]
        fe=[v*e for v,e in zip(f,ex)];fh=sub(f,fe)
        def Q(g):
            g0=[sum(w*t for x,w,t in zip(states,W,g) if cstate(x)==y)/cw
                  for y,cw in zip(coarse,CW)]
            return g0,[g0[coarse.index(cstate(x))] for x in states]
        ge,Efe=Q(fe);gh,Efh=Q(fh);g,Ef=Q(f)
        De=energy(states,W,fe,fb);Dh=energy(states,W,fh,fb);D=energy(states,W,f,fb)
        Ce=energy(coarse,CW,ge,cb);Ch=energy(coarse,CW,gh,cb);C=energy(coarse,CW,g,cb)
        ke=norm(W,sub(fe,Efe));kh=norm(W,sub(fh,Efh))
        require(De>=3*(1-qf)*norm(W,fe),'localized joint charge')
        require(De>=(1-qf)*(ke+Ce),'localized split')
        require(D>=(1-eps)*De+Dh-df*norm(W,fh),'fine gluing')
        require(C<=(1+eps)*Ce+Ch+dc*norm(CW,gh),'coarse gluing')
        # Validate JOINT algebra on fixtures satisfying the *hypothesized*
        # complement inequality; not a claim that H-SPLIT was proved.
        a=b=F(1,4)
        if Dh>=a*kh+b*Ch:
            ap=min(a,(1-eps)*(1-qf));bp=min(b,(1-eps)*(1-qf)/(1+eps))
            require(D>=ap*(ke+kh)+bp*C-(df+bp*dc)*norm(W,f),'joint gluing')
            hpass+=1
        tests+=1
    require(hpass>0,'no applicable joint controls')
    # Local conjunction: just one cap has inactive updates. The cross
    # estimate omits them exactly; no factor counting the rest of the lattice.
    ev=[F(cstate(x)[0]==1) for x in states]
    active=[b for b in fb if b.intersection({0,1})]
    inactive=[b for b in fb if not b.intersection({0,1})]
    qlocal=conditional_q(states,W,ev,active)
    require(len(active)==2 and len(inactive)==1 and qlocal<=q,'local active cap')
    dl=2*qlocal/(eps*(1-qlocal))
    localtests=0
    for f in fixtures:
        fe=[v*e for v,e in zip(f,ev)];fh=sub(f,fe)
        DE=energy(states,W,fe,fb);DH=energy(states,W,fh,fb)
        require(DE>=len(active)*(1-qlocal)*norm(W,fe),'active local charge')
        require(inner(W,proj(states,W,fe,inactive[0]),proj(states,W,fh,inactive[0]))==0,'inactive cross')
        require(energy(states,W,f,fb)>=(1-eps)*DE+DH-dl*norm(W,fh),'local gluing')
        localtests+=1
    print('local conjunction:',localtests,'active/inactive exact controls')
    # Adverse: arbitrary parity E, all exterior fields compatible; B=1
    # falsely used with single-bit blocks destroys the lower glue inequality.
    n=8;D=F(0);De=Dh=F(n,4);q=F(1,2);badB=1
    invalid=(1-eps)*De+Dh-q*badB/(eps*(1-q))*F(1,2)
    require(invalid>D,'parity overlap negative control did not fail')
    print('joint gluing:',tests,'interacting exact L2 controls;',hpass,'JOINT implications; q_f=',qf,'q_c=',qc,'parity negative control')

def tower_geometry():
    # Independent direct owner: divide longitudinal tail coordinate
    # by depth; an off-line link is not in any coarse straight path.
    def raw_path(edge,b,N):
        x,d=edge
        a=tuple(b*v for v in x)
        return [(shift(a,d,h,N),d) for h in range(b)]
    def raw_owner(raw,b):
        x,d=raw
        if any(x[i]%b for i in range(4) if i!=d):return None
        return tuple(v//b for v in x),d
    rows=0;packs=0;controls=0
    for n in (2,3,4,6):
        m=2*n
        K=2*n+4
        M=2*K
        for b in (1,2,4,8):
            N=b*M
            # The two sides use different lifts, with same original L.
            for side,w,step,length,depth in ((M,m,4,2,b),(K,n,2,1,2*b)):
                for o in product((0,1,side-1),repeat=4):
                    start=tuple((v+(v%2 if length==2 else 0))%side for v in o)
                    k=w//step
                    all_marked=set();stage_seen=set();raw_seen=set()
                    for idx in product(range(k),repeat=4):
                        x=tuple((v+step*i)%side for v,i in zip(start,idx))
                        P=perimeter(x,side,length)
                        require(all(inside(v,o,w,side) and inside(shift(v,d,1,side),o,w,side)
                                    for v,d in P),'tower perimeter crosses cube')
                        require(not stage_seen.intersection(P),'tower stage overlap')
                        stage_seen.update(P)
                        raw=[]
                        for e in P:
                            path=raw_path(e,depth,N)
                            require(all(raw_owner(z,depth)==e for z in path),'stage exterior owns witness')
                            require(not raw_seen.intersection(path),'tower raw collision')
                            raw_seen.update(path);raw.extend(path);rows+=len(path)
                            if length==2:
                                # Independent equality to actual composition into a
                                # length-2b path checked later on the perimeter.
                                require(len(path)==b,'fine path length')
                        mark=raw[0];require(mark not in all_marked,'duplicate raw mark')
                        all_marked.add(mark)
                        require(raw_owner(mark,depth) in P,'mark not owned by updated edge')
                        if length==2:
                            coarse=perimeter(tuple(v//2 for v in x),side//2,1)
                            lift={z for e in coarse for z in raw_path(e,depth*2,N)}
                            require(set(raw)==lift,'two-step composition support mismatch')
                        controls+=1
                    require(k**4==len(all_marked) and k>=1,'smallest width packing')
                    packs+=1
    # Deliberate adverse control: a selected link on an outside stage path
    # cannot be used even if the perimeter itself touches the updated cube.
    o=(0,0,0,0);outside=((3,0,0,0),0);depth=4;N=32
    mark=raw_path(outside,depth,N)[0]
    require(not inside(raw_owner(mark,depth)[0],o,2,8),'outside mark negative control')
    # Check induction constants and exact prefix bounds with rational t.
    count=0
    for t in (F(1,2),F(1,4),F(1,20),F(1,100)):
        p=t*t
        d=32*t/(1-p)
        for a,b,lam in product((F(1,4),F(1,2),F(1)),repeat=3):
            if lam>a:continue
            ap=min(a,(1-t)*(1-p));bp=min(b,(1-t)*(1-p)/(1+t))
            require(min(ap,bp*lam)-d>=b*lam-45*t,'tower induction rounding')
            count+=1
    for t0 in (F(1,1000),F(1,100),F(1,2)):
        # Bound 16^(j-1)>=j without constructing huge exact powers.
        require(all(16**(j-1)>=j for j in range(1,17)),'tower width exponent')
        lam=F(1,2);prod_b=F(1);s=F(0)
        for j in range(1,8):
            b=1-F(1,2**(j+3));t=t0**j
            lam=b*lam-45*t;prod_b*=b;s+=t
            require(lam>=F(1,2)*prod_b-45*s,'prefix lower bound')
            require(s<=t0/(1-t0),'tower error sum')
    print('actual tower cap:',packs,'periodic cube/depth packs;',rows,'raw ownership rows;',controls,'perimeter marks/compositions;',count,'exact BP coefficient controls; exterior-mark negative control')

if __name__=='__main__':
    geometry()
    tower_geometry()
    overlap()
    cap_isometry()
    finite()
