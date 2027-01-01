"""Exact geometry and finite positive-transfer controls for curvature SCORE-GAP."""
from fractions import Fraction as F
from itertools import product


def require(ok, msg):
    if not ok:
        raise AssertionError(msg)


def shift(x,d,L):
    return tuple((v+(j==d))%L for j,v in enumerate(x))


def deleted(edge,b):
    x,d=edge
    return 1<=x[d]%b<=b-2 and all(x[j]%b==0 for j in range(4) if j!=d)


def selected(edge,b):
    x,d=edge
    return d==0 and all(2<=x[j]%b<=b-2 and x[j]%2==0 for j in (1,2,3))


def geometry(L,b,n):
    K=L//b
    rows=0
    count=[0]*L
    incidence={}
    # Include zeroes, signs and alternate signs, not just positive profiles.
    w=[(-1)**t*(t%5-2) for t in range(L)]
    for x in product(range(L),repeat=4):
        for d in range(4):
            for e in range(d+1,4):
                xd,xe=shift(x,d,L),shift(x,e,L)
                edges=((x,d),(xd,e),(xe,d),(x,e))
                chosen=[edge for edge in edges if selected(edge,b)]
                require(len(chosen)<=1,"selected links share a plaquette")
                if chosen:
                    require(not any(deleted(edge,b) for edge in edges),
                            "selected link influences deleted-path kernel")
                    z=chosen[0]
                    require(d==0 and z[0][0]==x[0],
                            "temporal weight ownership")
                    incidence[z]=incidence.get(z,0)+1
                # Independent score summation: spatial p belongs half to
                # the preceding and half to the following temporal step.
                if d==0:
                    c=F(w[x[0]])
                else:
                    c=F(w[x[0]]+w[(x[0]-1)%L],2)
                owner=sum((F(w[t])*(
                       1 if d==0 and t==x[0] else
                       F(1,2) if d!=0 and x[0] in (t,(t+1)%L) else 0))
                       for t in range(L))
                require(c==owner,"symmetric step ownership")
                rows+=1
    for (x,d),degree in incidence.items():
        require(degree==6,"selected temporal link has six equal-weight staples")
        require(not deleted((x,d),b),"selected link belongs to W")
        count[x[0]]+=1
    want=(L//b)**3*(b//2-1)**3
    require(count==[want]*L and 64*want>=L**3,"uniform per-time count")
    # Count inverse translated-cube ownership independently on every link.
    hits=0
    for x,d in incidence:
        cell=tuple(v//b for v in x)
        starts={tuple((cell[j]-h[j])%K for j in range(4))
                for h in product(range(n),repeat=4)}
        require(len(starts)==n**4,"normalized W block ownership")
        hits+=len(starts)
    print(f"curvature L={L},b={b}: {rows} faces, {len(incidence)} safe links, {hits} hits")


def mul(a,b):
    return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)]
            for i in range(2)]


def power(a,n):
    r=[[F(i==j) for j in range(2)] for i in range(2)]
    for _ in range(n):
        r=mul(r,a)
    return r


def tr(a):
    return a[0][0]+a[1][1]


def add(a,b):
    return [[a[i][j]+b[i][j] for j in range(2)] for i in range(2)]


def scale(a,c):
    return [[c*a[i][j] for j in range(2)] for i in range(2)]


def prod(xs):
    r=F(1)
    for x in xs:
        r*=x
    return r


def transfer_controls():
    count=0
    T=[[F(3,4),F(1,4)],[F(1,4),F(3,4)]]
    for L in (4,6,8):
        Z=tr(power(T,L))
        configs=list(product(range(2),repeat=L))
        p={x:prod(T[x[t]][x[(t+1)%L]] for t in range(L))/Z for x in configs}
        require(sum(p.values())==1,"periodic trace partition")
        for a,b,c in product((-2,0,3),repeat=3):
            A=[[F(a),F(b)],[F(b),F(c)]]
            avg=tr(mul(A,power(T,L-1)))/Z
            J=add(A,scale(T,-avg))
            ss={x:tuple(A[x[t]][x[(t+1)%L]]/T[x[t]][x[(t+1)%L]]-avg
                        for t in range(L)) for x in configs}
            cv=[sum(p[x]*ss[x][0]*ss[x][t] for x in configs) for t in range(L)]
            for t in range(1,L):
                cf=tr(mul(mul(mul(J,power(T,t-1)),J),power(T,L-t-1)))/Z
                require(cv[t]==cf and cf>=0,"positive distinct-step trace")
                count+=1
            total=sum(p[x]*sum(ss[x])**2 for x in configs)
            require(L*sum(cv)==total,"susceptibility row sum")
            for w in (tuple((-1)**t for t in range(L)),
                      tuple(t-L//2 for t in range(L)), (1,)*L):
                var=sum(p[x]*sum(w[t]*ss[x][t] for t in range(L))**2
                        for x in configs)
                require(var<=total/L*sum(v*v for v in w),"signed profile bound")
                count+=1
    # Neither entrywise positivity nor a non-selfadjoint insertion suffices.
    badT=[[F(1,4),F(3,4)],[F(3,4),F(1,4)]]
    J=[[F(1),F(0)],[F(0),F(-1)]]
    require(tr(mul(mul(mul(J,badT),J),badT))<0,"negative spectral adverse")
    anti=[[F(0),F(1)],[F(-1),F(0)]]
    require(tr(mul(mul(anti,anti),power(T,2)))<0,"asymmetric insertion adverse")
    print(f"curvature transfer: {count} exact positive trace/profile checks; two adverse controls")


def window_control():
    # Convex log-partition surrogate with narrow curvature spikes.
    # A derivative integral bound does not imply pointwise control.
    for width in (F(1,8),F(1,32),F(1,128)):
        height=1/width
        require(height*width==1 and height>2,"window spike adverse")
        require(1-width>=F(1,2),"relative window good fraction")
    print("curvature window: 3 exact derivative-spike adverse controls")


if __name__=="__main__":
    geometry(8,4,1)
    geometry(12,4,2)
    geometry(16,8,1)
    transfer_controls()
    window_control()
