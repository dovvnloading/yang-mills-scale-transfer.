"""Exact finite controls for ordered prism/physical-exterior orientation witness.

Checks symbolic free group identities, exact rational quaternion conjugation,
and periodic geometry. Does not prove the near-equality/measure inequalities.
"""
from fractions import Fraction as F
from itertools import product
from random import Random
from math import prod

def require(ok, message):
    if not ok:
        raise RuntimeError(message)

def inverse(w):
    return tuple(-v for v in reversed(w))

def reduce_word(*parts):
    s=[]
    for p in parts:
        for v in p:
            if s and s[-1]==-v:
                s.pop()
            else:
                s.append(v)
    return tuple(s)

def rotated(w,k):
    return w[k:]+w[:k]

def word_checks():
    n=8
    A=tuple(range(1,n+1));B=tuple(range(n+1,2*n+1))
    count=0
    # No product equals central in these symbolic tests; both ordered
    # telescopings must hold *before* substituting T=-1.
    for k in range(n):
        a=rotated(A,k); b=rotated(B,k)
        left=[];right=[]
        for i in range(n):
            pref=b[:i];suffix=b[i+1:]
            left.append(reduce_word(pref,(a[i],-b[i]),inverse(pref)))
            right.append(reduce_word(inverse(suffix),(-b[i],a[i]),suffix))
        require(reduce_word(*left)==reduce_word(a,inverse(b)),'left word')
        require(reduce_word(*right)==reduce_word(inverse(b),a),'right word')
        require(left[0]==(a[0],-b[0]) and right[-1]==(-b[-1],a[-1]),'first/last')
        new=rotated(a,1)
        D=(a[0],-b[0])
        require(reduce_word((b[0],),new,(-b[0],))==
                reduce_word(inverse(D),a,D),'bottom-frame base change')
        require(reduce_word((b[0],-a[0]),D)==(),'inverse shared wall')
        # Negative: wrong telescoping order is not generally equal.
        require(reduce_word(*reversed(left))!=reduce_word(a,inverse(b)),'bad ordering accepted')
        require(reduce_word(*left)!=reduce_word(inverse(b),a),'commuted T before central substitution')
        count+=1
    print('orientation words:',count,'cyclic basepoints, two ordered expansions, inverse wall, two adverse word controls')

def mul(a,b):
    w,x,y,z=a;v,i,j,k=b
    return (w*v-x*i-y*j-z*k,w*i+x*v+y*k-z*j,w*j-x*k+y*v+z*i,w*k+x*j-y*i+z*v)

def qinv(a):
    return (a[0],-a[1],-a[2],-a[3])

def qprod(seq):
    a=(F(1),F(0),F(0),F(0))
    for b in seq:a=mul(a,b)
    return a

def stereo(x,y,z):
    d=x*x+y*y+z*z
    q=((1-d)/(1+d),2*x/(1+d),2*y/(1+d),2*z/(1+d))
    require(sum(v*v for v in q)==1,'exact unit')
    return q

def qdot(a,b):
    return sum(x*y for x,y in zip(a,b))

def conj(g,a):
    return qprod([g,a,qinv(g)])

def im(a):
    return (F(0),*a[1:])

def quaternion_checks():
    r=Random(72767)
    def draw():return stereo(*(F(r.randrange(-5,6),6) for _ in range(3)))
    n=0;adverse=0
    for k in range(48):
        A=[draw() for _ in range(8)]
        B=[draw() for _ in range(7)]
        T=(-1,0,0,0)
        B.append(mul(qinv(qprod(B)),T))
        require(qprod(B)==T,'central bottom word')
        for i in range(8):
            a=A[i:]+A[:i]; b=B[i:]+B[:i]
            aa=qprod(a);bb=qprod(b)
            left=[qprod([qprod(b[:j]),a[j],qinv(b[j]),qinv(qprod(b[:j]))]) for j in range(8)]
            right=[qprod([qinv(qprod(b[j+1:])),qinv(b[j]),a[j],qprod(b[j+1:])]) for j in range(8)]
            require(qprod(left)==qprod(right)==mul(aa,T),'central products')
            D=left[0]
            require(conj(b[0],qprod(a[1:]+a[:1]))==conj(qinv(D),aa),'base change')
            require(qinv(D)==mul(b[0],qinv(a[0])),'reversed last factor')
            q=mul(aa,T)
            # Exact S^3 cosine identity: Re(D^-1 Q)=dot(D,Q).
            require(mul(qinv(D),q)[0]==qdot(D,q),'sphere cosine identity')
            n+=1

        # Gauge-invariant predictor, with independent gauges at roots x and w.
        # Axial normalization cancels because the norm of Im(P) is invariant.
        P,W,H,gx,gw=draw(),im(draw()),draw(),draw(),draw()
        u=im(P)
        score=qdot(u,conj(H,W))
        HP=qprod([gx,H,qinv(gw)])
        PP=conj(gx,P);WP=conj(gw,W)
        require(qdot(im(PP),conj(HP,WP))==score,'physical predictor gauge covariance')
        require(qdot(im(PP),im(PP))==qdot(u,u),'axis length')
        if qdot(im(PP),WP)!=qdot(u,W):
            adverse+=1
    require(adverse>0,'untransported predictor negative control')
    print('exact quaternion orientation:',n,'central cyclic products; 48 gauge-covariant predictors;',adverse,'untransported negative controls')

def add(x,d,n,N):
    y=list(x); y[d]=(y[d]+n)%N;return tuple(y)

def perimeter(a,N):
    path=[a]
    for d,s in ((0,1),(0,1),(1,1),(1,1),(0,-1),(0,-1),(1,-1),(1,-1)):
        path.append(add(path[-1],d,s,N))
    require(path[-1]==a,'closed perimeter')
    return tuple(zip(path[:-1],path[1:]))

def geometry():
    shared=0;faces=0
    for N in (8,12,16):
        for a in product(range(0,N,2),repeat=2):
            p=perimeter(a,N)
            for d in (0,1):
                for s in (-2,2):
                    z=add(a,d,s,N);q=perimeter(z,N)
                    common=[(i,j,e) for i,e in enumerate(p) for j,v in enumerate(q) if e==v[::-1]]
                    require(len(common)==2,'shared two oriented edges')
                    # Pick a shared corner where one edge begins; if p starts
                    # at the midpoint then swap the roles of the two tiles.
                    candidates=[(i,j,e) for i,j,e in common if all(x%2==0 for x in e[0])]
                    if not candidates:
                        candidates=[(j,i,e[::-1]) for i,j,e in common if all(x%2==0 for x in e[1])]
                        p0,q0=q,p
                    else:p0,q0=p,q
                    require(len(candidates)==1,'shared corner')
                    i,j,e=candidates[0]
                    rp=rotated(p0,i);rq=rotated(q0,(j+1)%8)
                    require(rp[0]==rq[-1][::-1],'first/reversed last')
                    # All corners reached via complete length-two coarse edges:
                    require(i%2==0 and (j+1)%2==0,'corner transport parity')
                    # Both pivots have central transports at V*, and
                    # checkerboard signs flip across periodic seams.
                    require((-1)**(sum(a)//2)==-((-1)**(sum(z)//2)),'staggered sign seam')
                    shared+=1
        # Upper perimeter rooted at (2y)+e3: its direction-1/2 links
        # have third parity odd. Neither a pivot nor dependence on V.
        for p in product(range(0,N,2),repeat=4):
            up=add(p,2,1,N)
            for a,b in perimeter(up[:2],N):
                fixed3=up[2]%2
                require(fixed3==1,'upper transverse parity')
                # Along a 1/2 oriented upper edge a pivot would require
                # exactly one odd coordinate, its own direction.
                d=next(i for i in range(2) if a[i]!=b[i])
                tail=a if add(a,d,1,N)==b else b
                parity=(tail[0]%2,tail[1]%2,up[2]%2,up[3]%2)
                require(not(parity[d]==1 and sum(parity)==1),'upper pivot leakage')
                faces+=1
    print('orientation geometry:',shared,'shared-corner neighbor cases;',faces,'upper edge support checks')

def exterior_predictor():
    rows=0;count_control=0
    # A cube with one-site margin is the cyclic interval [origin-1,origin+m].
    # If full loop support intersects it, its x1 projection intersects [x,x+2].
    # For the chosen w it can never also intersect [w,w+2].
    for m in range(2,81):
        N=8*((4*(m+8)+7)//8)
        ell=2*((m+7)//2)
        require(N>=4*(m+8) and ell%2==0 and ell//2<=m+4,'width path')
        for x in (0,1,N-2,N-1):
            supp={(x+i)%N for i in range(3)}
            outside={(x+ell+i)%N for i in range(3)}
            hits=0; bad=0
            for o in range(N):
                interval={(o+i)%N for i in range(-1,m+1)}
                if supp&interval:
                    hits+=1
                    require(not outside&interval,'predictor touches physical cube')
                    # A predictor one step away is not a valid substitute.
                    if {(x+2+i)%N for i in range(3)}&interval:bad+=1
                    rows+=1
            require(hits<=m+6 and bad>0,'origin count or adverse nearby predictor')
            count_control+=1
    print('physical predictor:',rows,'intersecting cyclic intervals;',count_control,'origin-count and near-predictor negative controls')

if __name__=='__main__':
    word_checks()
    quaternion_checks()
    geometry()
    exterior_predictor()
