"""Exact finite checks of grid coverage, strict locality and polynomial normalization.
Not a proof of the remaining jump, continuum construction or mass gap.
"""
from itertools import product, combinations
from fractions import Fraction as F
from collections import defaultdict
from math import prod

def require(ok,msg):
    if not ok:raise RuntimeError(msg)

def inside(x,o,n,L):return all((a-b)%L<n for a,b in zip(x,o))

def geometry():
    covered=separated=neighbors=0
    for n in (2,3,4):
        for K in (6,9,12):
            L=n*K
            # Every fine origin in an anchor cell has its smaller cube inside B_z.
            for z in ((0,)*4,(L-n,)*4,(L-n,0,L-n,0)):
                for phase in product(range(n),repeat=4):
                    o=tuple((a+b)%L for a,b in zip(z,phase))
                    for corner in product((0,n-1),repeat=4):
                        x=tuple((a+b)%L for a,b in zip(o,corner))
                        require(inside(x,z,2*n,L),'fine cube corner escapes anchor')
                        covered+=1
            # Exact pairwise axial minimum distance of two tail intervals.
            distances={}
            for delta in range(K):
                ds=min(min((a-b)%L,(b-a)%L) for a in range(2*n)
                       for b in ((delta*n+h)%L for h in range(2*n)))
                distances[delta]=ds
            count=0
            for off in product(range(K),repeat=4):
                if not any(off):continue
                far=any(min(d,K-d)>=3 for d in off)
                if far:
                    require(max(distances[d] for d in off)>=n+1,'nonneighbor collar overlap')
                    separated+=1
                else:count+=1
                if all(d%3==0 for d in off):
                    require(far,'same color interaction at seam')
            require(count<=624,'commutation degree')
            neighbors+=count
            # A color-2 modulus would incorrectly declare overlapping cubes independent.
            require(distances[2]==1,'mod-two adjacent collar negative')
    print('diagonal cover:',covered,'raw cube corner memberships;',separated,'periodic separated offsets;',neighbors,'neighbor offsets; mod-two negative')

def cheby(t,x):
    if t==0:return F(1)
    a,b=F(1),x
    for _ in range(1,t):a,b=b,2*x*b-a
    return b

def polynomial():
    count=0
    for s in (F(1,2),F(4,5),F(99,100)):
        for t in range(1,13):
            z=2/s-1
            normal=cheby(t,z)
            require(normal>=1,'Chebyshev normalizer')
            def p(x):return cheby(t,2*x/s-1)/normal
            require(p(F(1))==1,'pairing-preserving polynomial')
            for i in range(21):
                require(abs(p(s*i/20))<=1/normal,'spectral interval bound')
                count+=1
            require(cheby(t,z)!=1,'unscaled polynomial negative')
    print('diagonal Chebyshev:',count,'exact rational interval controls; unnormalized polynomial negative')

def locality():
    # A finite nearest-neighbor correlated binary Gibbs law.
    # Exact conditional projections for small blocks test actual covariance
    # pairing and collar dependence; a nonlocal omitted conditioning is adverse.
    N=8;xs=list(product((0,1),repeat=N))
    weights=[F(2**sum(x[i]==x[(i+1)%N] for i in range(N))) for x in xs]
    Z=sum(weights);weights=[w/Z for w in weights]
    def proj(f,update):
        keep=[i for i in range(N) if i not in update]
        buckets=defaultdict(lambda:[F(0),F(0)])
        for x,w,v in zip(xs,weights,f):
            key=tuple(x[i] for i in keep)
            buckets[key][0]+=w*v;buckets[key][1]+=w
        return [buckets[tuple(x[i] for i in keep)][0]/buckets[tuple(x[i] for i in keep)][1] for x in xs]
    def inner(f,g):return sum(w*a*b for w,a,b in zip(weights,f,g))
    def center(f):m=inner(f,[F(1)]*len(xs));return [a-m for a in f]
    f=center([F(x[4]) for x in xs]);g=center([F(x[0]) for x in xs])
    cov=inner(f,g);require(cov!=0,'vacuous covariance')
    P=proj(g,{7,0});require(inner(f,P)==cov,'projection pairing preservation')
    buckets={}
    for x,v in zip(xs,P):
        key=(x[6],x[1])
        if key in buckets:require(buckets[key]==v,'collar locality')
        else:buckets[key]=v
    require(inner(f,proj(g,{0,1,2,3,4,5,6,7}))!=cov,'nonlocal update adverse')
    print('diagonal pairing: exact correlated Gibbs covariance and collar identity; nonlocal negative')

def scales():
    count=0
    # Use log2 comparisons for a conservative A: q_W^b<=exp(-b/(4beta+1))
    # and choose A=10(4C+1). Test integer b and normalization, no float tails.
    for C in (1,2,5):
        A=10*(4*C+1)
        for k in (24,32,64,128,256):
            target=A*(k+1)**2;b=1<<(target-1).bit_length()
            n=2**k*2;L=6*(k+1)*n
            require(target<=b<2*target,'dyadic interval')
            if b>2**k:continue
            require(n%b==0 and L%b==0 and n//b>=2,'matched intermediate width')
            require(F(b-2,4*C*(k+1)+1)>F(9*(k+1)),'exponent margin')
            count+=1
    print('diagonal scale arithmetic:',count,'selected cutoff-volume trajectories; dyadic matched widths')

if __name__=='__main__':
    geometry();polynomial();locality();scales()
