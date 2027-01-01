"""Exact geometry and finite conditional-variance controls for aligned JUMP.
The actual Wilson density and all-volume bounds are handwritten mathematics.
"""
from itertools import product
from collections import defaultdict
from fractions import Fraction as F
from random import Random

def require(ok,msg):
    if not ok:raise RuntimeError(msg)

def shift(x,d,k,L):
    a=list(x);a[d]=(a[d]+k)%L;return tuple(a)
def inside(x,o,w,L):
    return all((a-b)%L<w for a,b in zip(x,o))
def path(y,d,b,L):
    x=tuple(b*v for v in y);return [(shift(x,d,i,L),d) for i in range(b)]
def owner(x,d,b):
    if any(x[i]%b for i in range(4) if i!=d):return None
    return tuple(v//b for v in x),x[d]%b
def is_I(edge,b):
    x,d=edge;o=owner(x,d,b);return o is not None and 1<=o[1]<=b-2
def staple_faces(x,d,L):
    for e in range(4):
        if e==d:continue
        for a in (x,shift(x,e,-1,L)):
            yield {(a,d),(shift(a,d,1,L),e),(shift(a,e,1,L),d),(a,e)}

def geometry():
    pathrows=cornerrows=staplerows=coverrows=0
    for b,n in ((4,2),(4,3),(8,2)):
        K=6*n;L=K*b;m=b*n
        for origin in ((0,)*4,(K-1,)*4,(K-1,0,K-1,0)):
            raw=tuple(b*v for v in origin)
            for idx in product(range(n),repeat=4):
                y=tuple((v+i)%K for v,i in zip(origin,idx))
                for d in range(4):
                    for x,e in path(y,d,b,L):
                        require(inside(x,raw,m,L) and owner(x,d,b)[0]==y,'path leaves aligned cube')
                        pathrows+=1
            for ph in product((0,b-1),repeat=4):
                x=tuple((v-i)%L for v,i in zip(raw,ph))
                aligned=tuple(((v+b-1)//b*b)%L for v in x)
                require(aligned==raw,'alignment preimages across seam')
                for corner in product((0,m-1),repeat=4):
                    z=tuple((v+w)%L for v,w in zip(raw,corner))
                    require(inside(z,x,m+b,L),'GRID containment')
                    cornerrows+=1
            # Only I coordinates in the one-tail collar may be influenced
            # by W in C. Enumerate candidate I paths from neighboring cells.
            outer=tuple((v-b)%L for v in raw)
            for idx in product(range(-1,n+1),repeat=4):
                y=tuple((v+i)%K for v,i in zip(origin,idx))
                for d in range(4):
                    for x,e in path(y,d,b,L)[1:-1]:
                        require(is_I((x,e),b),'path interior ownership')
                        affected=False
                        for P in staple_faces(x,e,L):
                            require(sum(is_I(z,b) for z in P)==1,'shared interior plaquette')
                            affected|=any(inside(z,raw,m,L) for z,j in P if (z,j)!=(x,e))
                            staplerows+=1
                        if affected:require(inside(x,outer,m+2*b,L),'finite-range dependence escapes buffer')
            # For an m-grid anchor z, each aligned origin in its m-cell
            # enlarged one b-cell on both sides fits the 3m cover z-b.
            for ph in product(range(n),repeat=4):
                start=tuple((v+b*i-b)%L for v,i in zip(raw,ph))
                for corner in product((0,m+2*b-1),repeat=4):
                    z=tuple((v+w)%L for v,w in zip(start,corner))
                    require(inside(z,outer,3*m,L),'enlarged cover containment')
                    coverrows+=1
        # Nonalignment genuinely splits a path.
        require(inside((1,0,0,0),(1,0,0,0),m,L) and not inside((0,0,0,0),(1,0,0,0),m,L),'partial path adverse')
    print('aligned jump geometry:',pathrows,'raw path tails;',cornerrows,'GRID corners;',staplerows,'interior staple rows;',coverrows,'enlarged cover corners; partial-path negative')

def variance():
    # W=(w0,w1,w2); I=(i0,i1,i2). Given W, I independent;
    # i0 depends on w0,w1, i1 on w1,w2, i2 on w2 only.
    xs=list(product((0,1),repeat=6))
    def p(x):
        w=F(2 if x[0]==x[1] else 1)*F(3 if x[1]==x[2] else 1)
        for j,target in enumerate((x[0]^x[1],x[1]^x[2],x[2])):
            w*=F(3,4) if x[3+j]==target else F(1,4)
        return w
    ws=[p(x) for x in xs];Z=sum(ws);ws=[w/Z for w in ws]
    def proj(f,keep):
        buckets=defaultdict(lambda:[F(0),F(0)])
        for x,w,v in zip(xs,ws,f):
            key=tuple(x[i] for i in keep);buckets[key][0]+=w*v;buckets[key][1]+=w
        return [buckets[tuple(x[i] for i in keep)][0]/buckets[tuple(x[i] for i in keep)][1] for x in xs]
    def energy(f,keep):
        q=proj(f,keep);return sum(w*(v-z)**2 for w,v,z in zip(ws,f,q))
    rng=Random(89)
    for _ in range(128):
        f=[F(rng.randrange(-50,51),3) for x in xs]
        H=proj(f,(0,1,2))
        # A contains w1; affected I are i0,i1; i2 is independent
        # of W_A given W_out=(w0,w2). In the inner cube only i1 updated.
        lhs=energy(f,(0,2,5))
        rhs=energy(f,(0,1,2,3,5))+energy(H,(0,2))
        require(lhs>=rhs,'ELIMINATION buffer/Jensen')
        require(energy(H,(0,2,5))<=energy(H,(0,2)),'raw marginal monotonicity')
    h=[F(x[1]) for x in xs]
    good=proj(h,(0,2,5));bad=proj(h,(0,2,3,5));baseline=proj(h,(0,2))
    require(good==baseline and bad!=baseline,'outside affected interior negative')
    print('aligned jump elimination: 128 exact dependent-law inequalities; omitted affected interior rejected')

def cross():
    # Two coarse bits and independent discarded bits under a mildly
    # coupled law; check the exact aligned expansion on all test fixtures.
    xs=list(product((0,1),repeat=4))
    def weight(x):return F(10+(1 if (x[0]^x[1])==x[2] else -1)+(1 if x[2]==x[3] else -1))
    ws=[weight(x) for x in xs];Z=sum(ws);ws=[w/Z for w in ws]
    def proj(f,keep):
        buckets=defaultdict(lambda:[F(0),F(0)])
        for x,w,v in zip(xs,ws,f):
            key=tuple(x[i] for i in keep);buckets[key][0]+=w*v;buckets[key][1]+=w
        return [buckets[tuple(x[i] for i in keep)][0]/buckets[tuple(x[i] for i in keep)][1] for x in xs]
    def norm(f):return sum(w*v*v for w,v in zip(ws,f))
    def sub(f,g):return [v-z for v,z in zip(f,g)]
    def dot(f,g):return sum(w*v*z for w,v,z in zip(ws,f,g))
    r=Random(7)
    for _ in range(128):
        f=[F(r.randrange(-12,13)) for x in xs];g=proj(f,(0,2));u=sub(f,g)
        for keep,c_keep in (((2,3),(2,)),((0,1),(0,))):
            h=sub(g,proj(g,c_keep));p=proj(h,keep)
            require(norm(sub(g,proj(g,keep)))==norm(h)-norm(p),'coarse Pythagoras')
            require(dot(sub(u,proj(u,keep)),sub(g,proj(g,keep)))==-dot(u,p),'collective cross sign')
    print('aligned jump cross: 256 exact projection identities')

if __name__=='__main__':
    geometry();variance();cross()
