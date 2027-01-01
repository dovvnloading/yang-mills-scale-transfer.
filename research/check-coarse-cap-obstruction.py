"""Exact support, word, and conditional-count controls; not a Wilson spectral test."""
from itertools import product,combinations
from fractions import Fraction as F


def require(ok,msg):
    if not ok:raise ValueError(msg)


def step(x,d,k,N):
    y=list(x);y[d]=(y[d]+k)%N;return tuple(y)


def anchor(x):return tuple(t-(t%2) for t in x)


def reduce_word(word):
    out=[]
    for l,s in word:
        if out and out[-1]==(l,-s):out.pop()
        else:out.append((l,s))
    return out


def inv(word):return [(l,-s) for l,s in reversed(word)]


def face(x,i,j,side,N):
    # positive raw edges with inverse traversal encoded explicitly
    w=[];z=x
    for d,s in [(i,1),(j,1),(i,-1),(j,-1)]:
        for _ in range(side):
            if s<0:z=step(z,d,-1,N)
            w.append(((z,d),s))
            if s>0:z=step(z,d,1,N)
    require(z==x,"face does not close")
    return w


def lift(word):
    return reduce_word([((anchor(x),d),s) for (x,d),s in word if x[d]%2])


def geometry():
    checked=packed=0
    for N in (4,6,8,10,12):
        for i,j in combinations(range(4),2):
            seen=set()
            for x in product(range(0,N,2),repeat=4):
                y=step(step(x,i,1,N),j,1,N)
                # both outgoing odd/odd crossing links are free, not pivots
                for d in (i,j):
                    require(y[d]%2 and any(y[k]%2 for k in range(4) if k!=d),
                            "odd/odd outgoing link is not a free crossing")
                target=[((x,i),1),((step(x,i,2,N),j),1),((step(x,j,2,N),i),-1),((x,j),-1)]
                require(lift(face(y,i,j,1,N))==target,"actual lift holonomy differs from coarse plaquette")
                checked+=1
            for x in product(range(0,4*(N//4),4),repeat=4):
                edges={e for e,s in face(x,i,j,2,N)}
                require(len(edges)==8 and not seen&edges,"packed raw perimeter repeated or shared")
                seen|=edges;packed+=1
            require(len(seen)==8*(N//4)**4,"packed perimeter count")
    print(f"coarse lift and perimeter: {checked} exact odd/odd faces; {packed} disjoint packed perimeters")
    # Exact nonabelian transported-word relation for both interior and seam locations.
    rows=0
    for N in (4,6,10):
        for i,j in combinations(range(4),2):
            for x in ((0,0,0,0),(N-2,)*4,(N-1,)*4):
                xi=step(x,i,1,N);xj=step(x,j,1,N);xij=step(xi,j,1,N)
                X=[((x,i),1)];Y=[((x,j),1)];Xtop=[((xj,i),1)]
                bottom=X+face(xi,i,j,1,N)+inv(X)+face(x,i,j,1,N)
                top=Xtop+face(xij,i,j,1,N)+inv(Xtop)+face(xj,i,j,1,N)
                tiled=reduce_word(bottom+Y+top+inv(Y))
                require(tiled==face(x,i,j,2,N),"nonabelian transported row product failed")
                rows+=1
    print(f"reference curvature: {rows} exact free-group tiled holonomy words")


def count_bound():
    # Dependent binary events with an explicit full-complement conditional
    # lower bound; they are deliberately NOT independent.
    K=5;states=list(product((0,1),repeat=K));raw={x:F(2)**(sum(x)**2) for x in states}
    total=sum(raw.values());mu={x:w/total for x,w in raw.items()}
    p=F(1)
    for i in range(K):
        for out in product((0,1),repeat=K-1):
            a=out[:i]+(0,)+out[i:];b=out[:i]+(1,)+out[i:]
            p=min(p,mu[b]/(mu[a]+mu[b]))
    require(0<p<1,"degenerate conditional bound")
    marginal=sum(w*x[0] for x,w in mu.items())
    require(sum(w*x[0]*x[1] for x,w in mu.items()) != marginal*marginal,
            "dependent negative control unexpectedly independent")
    for k in range(1,K+1):
        for a in (F(0),F(1,4),F(1,2),F(3,4),F(1)):
            moment=sum(w*a**sum(x[:k]) for x,w in mu.items())
            require(moment<=(1-p+p*a)**k,"conditional generating function bound")
    require(mu[(0,)*K]<=(1-p)**K,"zero-defect bound")
    # Uniform Haar lower bound arithmetic using pi<22/7 and sin t>=2t/pi.
    require(3*F(22,7)**3<100,"explicit Haar cap constant")
    require(F(48,400)==F(3,25) and 20**3*100==800000,"beta scaling coefficient")
    print(f"packed count: 25 exact Laplace/zero-defect controls on dependent signs (p={p}); Haar constant and beta scale")


if __name__=="__main__":
    geometry()
    count_bound()
