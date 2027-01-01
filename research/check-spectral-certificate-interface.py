"""Exact finite controls for the spectral certificate interface, not full SU(2) spectra."""
from fractions import Fraction as F
from itertools import product,combinations
from collections import defaultdict


def require(ok,msg):
    if not ok:raise ValueError(msg)


def matrices(states,raw,blocks):
    Z=sum(raw);pi=[w/Z for w in raw];n=len(states)
    V=[[int(i==j)*pi[i]-pi[i]*pi[j] for j in range(n)] for i in range(n)]
    D=[[F(0) for _ in states] for _ in states]
    for block in blocks:
        classes=defaultdict(list)
        for i,x in enumerate(states):
            classes[tuple(x[e] for e in range(len(x)) if e not in block)].append(i)
        for ids in classes.values():
            mass=sum(pi[i] for i in ids)
            for i in ids:
                for j in ids:D[i][j]+=int(i==j)*pi[i]-pi[i]*pi[j]/mass
    return D,V,pi


def quad(A,f):return sum(a*x*y for row,x in zip(A,f) for a,y in zip(row,f))


def psd(A):
    # Exact elimination on the quotient with one test coordinate fixed to zero.
    B=[row[1:] for row in A[1:]]
    rank=0
    while B:
        a=B[0][0]
        if a<0:return False,rank
        if a==0:
            if any(B[0]):return False,rank
            B=[row[1:] for row in B[1:]]
        else:
            B=[[B[i][j]-B[i][0]*B[0][j]/a for j in range(1,len(B))] for i in range(1,len(B))]
            rank+=1
    return True,rank


def bound(D,V,c):return psd([[d-c*v for d,v in zip(dr,vr)] for dr,vr in zip(D,V)])


def lifting_control():
    labels=list(product((0,1),repeat=2))
    raw=[F(3 if a==b else 1) for a,b in labels]
    D,V,_=matrices(labels,raw,({0},{1}))
    f=[F(a+b) for a,b in labels]
    require(quad(D,f)/quad(V,f)==F(1,2),"label upper test")
    require(bound(D,V,F(1,2))[0] and not bound(D,V,F(51,100))[0],"exact label gap certificate")
    # Unequal label-dependent within-bin probabilities: exact finite proxy for
    # independent restricted Haar. Each coordinate carries (label,internal).
    states=list(product(list(product((0,1),repeat=2)),repeat=2))
    def inner(a,b):return (F(1,3) if a==0 else F(3,4)) if b else (F(2,3) if a==0 else F(1,4))
    raw2=[F(3 if a==c else 1)*inner(a,b)*inner(c,d) for (a,b),(c,d) in states]
    D2,V2,pi=matrices(states,raw2,({0},{1}))
    f2=[F(a+c) for (a,b),(c,d) in states]
    require(quad(D2,f2)/quad(V2,f2)==F(1,2),"label energy not preserved")
    require(bound(D2,V2,F(1,2))[0] and not bound(D2,V2,F(51,100))[0],"label gap not whole 16-state gap")
    # Product internal residual conditional on both labels, compare energy ≥ variance.
    k=[(F(b)-inner(a,1))*(F(d)-inner(c,1)) for (a,b),(c,d) in states]
    require(sum(w*x for w,x in zip(pi,k))==0 and quad(D2,k)==2*quad(V2,k),"internal double-coordinate residual identity")
    print("spectral lift: exact 4-label and 16-state PSD certificates with gap 1/2; unequal within-bin masses and internal residual")


def barrier_control():
    states=list(product((0,1),repeat=2));E=[0,5,5,2]
    f=[F(x==(1,1)) for x in states]
    def height(block):
        vals=[]
        for i,x in enumerate(states):
            for j,y in enumerate(states):
                if f[i]==f[j] or any(x[a]!=y[a] for a in range(2) if a not in block):continue
                minimum=min(E[k] for k,z in enumerate(states) if all(z[a]==x[a] for a in range(2) if a not in block))
                vals.append(E[i]+E[j]-minimum)
        return min(vals)
    require(height({0})==height({1})==5 and height({0,1})==2,"shared exterior barrier")
    for n in (1,2,3,4,8):
        q=F(1,2**n);raw=[q**e for e in E]
        D,V,_=matrices(states,raw,({0},{1}));R=quad(D,f)/quad(V,f)
        require(q**3<R<4*q**3,"rare-basin exponent differs from barrier minus rare energy")
        D,V,_=matrices(states,raw,({0,1},))
        require(quad(D,f)==quad(V,f),"whole-block jump erased path barrier")
    print("endpoint height: exact rare-basin exponent 3 for single-site updates, zero for whole-block resampling")


def raw_two_link_control():
    # Two free canonical crossing links in a rough V* plaquette, all other
    # free links held at their actual central reference. This is a local
    # conditional test, not the full volume or a spectral-gap result for it.
    N=8;x=(1,1,1,0)
    def shift(x,d,k=1):
        y=list(x);y[d]=(y[d]+k)%N;return tuple(y)
    e=(x,0);g=(shift(x,0),1)
    for y,d in (e,g):
        require(y[d]%2 and any(y[k]%2 for k in range(4) if k!=d),"updated coordinate not free")
    def face(y,i,j):return ((y,i),(shift(y,i),j),(shift(y,j),i),(y,j))
    faces=[]
    for y in product(range(N),repeat=4):
        for i,j in combinations(range(4),2):
            p=face(y,i,j)
            if e in p or g in p:faces.append(p)
    require(len(faces)==11 and sum(e in p and g in p for p in faces)==1,"actual incident action")
    def reference(edge):
        y,d=edge
        return (-1)**(y[0]//2) if d==1 and y[1]%2 else 1
    states=list(product((-1,1),repeat=2));energies=[]
    for a,b in states:
        total=0
        for p in faces:
            sign=1
            for l in p:sign*=reference(l)*(a if l==e else b if l==g else 1)
            total+=1-sign
        energies.append(total)
    # Equal Haar hemisphere bins, representatives ±1 relative to reference,
    # beta=log(2); label probabilities exact rational, wide bins mean a very
    # weak continuum factor. We certify a small label matrix only.
    raw=[F(1,2**E) for E in energies]
    D,V,_=matrices(states,raw,({0},{1}))
    candidates=[(quad(D,f)/quad(V,f),f) for f in product((-1,0,1),repeat=4) if len(set(f))>1]
    r,test=min(candidates,key=lambda a:a[0]);c=F(1,2)
    while not bound(D,V,c)[0]:c/=2
    require(0<c<=r<=1,"rational Wilson conditional interval")
    print(f"actual two-link center-representative conditional: {len(faces)} incident faces, energies {energies}; label gap in [{c},{r}] (coarse-bin control only)")
    # The actual staggered observable is independent of every coarse pivot:
    # its positive face links at even anchors have even longitudinal parity.
    for y in product(range(0,N,2),repeat=4):
        require(all(x[d]%2==0 for x,d in face(y,0,1)),"staggered test depends on a coarse pivot")
    print("staggered test: all 256 even-anchor fine plaquettes independent of pivot values")



if __name__=="__main__":
    lifting_control()
    barrier_control()
    raw_two_link_control()
