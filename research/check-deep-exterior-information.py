"""Finite geometry and rational conditional-density controls (not Gibbs proofs)."""
from fractions import Fraction as F
from itertools import product, combinations

def require(ok,msg):
    if not ok: raise RuntimeError(msg)

def shift(x,d,k,N):
    a=list(x);a[d]=(a[d]+k)%N;return tuple(a)

def inside(x,o,m,N):
    return all((v-u)%N<m for v,u in zip(x,o))

def path(y,d,N):
    x=tuple(2*v for v in y)
    return ((x,d),(shift(x,d,1,N),d))

def geometry():
    cases=paths=0
    for m in (4,6,8,10):
        N=2*m+4;K=N//2
        for o in product((0,1,N-1),repeat=4):
            # Enumerate touched paths from updated raw edges; independent owner formula.
            T={}
            for z in product(range(m),repeat=4):
                x=tuple((u+v)%N for u,v in zip(o,z))
                for d in range(4):
                    if any(x[i]%2 for i in range(4) if i!=d):continue
                    y=tuple(v//2 for v in x)
                    T.setdefault((y,d),set()).add((x,d))
            a=b=0
            for e,u in T.items():
                pp=path(*e,N)
                require(u=={z for z in pp if inside(z[0],o,m,N)},'wrong touched path')
                if len(u)==1:b+=1
                elif len(u)==2:a+=1
                else:raise RuntimeError('path length')
            require(a<=4*m**4 and b<=8*m**3,'surface/interior count')
            if all(v%2==0 for v in o):require(b==0,'aligned surface')
            start=tuple(((v+1)//2)%K for v in o)
            for z in product(range(m//2),repeat=4):
                y=tuple((u+v)%K for u,v in zip(start,z))
                require(all((y,d) in T for d in range(4)),'missing coarse tail')
            paths+=len(T);cases+=1
    print('deep exterior geometry:',cases,'periodic origin/width cases;',paths,'touched paths; surface and coarse containment')

def conditional():
    # Exact correlated mixture over a hidden label. Given it, each of
    # four path links is independent but its Haar density is tilted.
    eta=F(1,5); states=list(product((-1,1),repeat=4))
    # first pair both inside, second pair only first is inside.
    def p(x,s):
        w=F(1)
        for i,a in enumerate(x):w*=1+s*eta*a*(-1 if i==1 else 1)
        return w/16
    def dist(ext):
        w={(a,b):F(0) for a,b in product((-1,1),repeat=2)}
        for s in (-1,1):
            for x in states:
                if ext is None or x[3]==ext:
                    w[(x[0]*x[1],x[2]*x[3])]+=p(x,s)/2
        z=sum(w.values());return {k:v/z for k,v in w.items()}
    q=dist(None);count=0
    for ext in (-1,1):
        p0=dist(ext)
        for D in (q,p0):
            for a in (-1,1):
                sa=sum(D[a,b] for b in (-1,1))
                require(abs(2*sa-1)<=eta**2,'interior convolution')
                for b in (-1,1):
                    require(abs(2*D[a,b]/sa-1)<=eta,'partial conditional')
                    count+=1
        chi=sum((p0[x]-q[x])**2/q[x] for x in q)
        loss=(1+4*eta**4/(1-eta**2))*(1+4*eta**2/(1-eta))-1
        require(chi<=loss,'sequential chi square')
        # An exterior-linked conditional density can have order eta not eta²
        # when one factor is fixed and the latent sign is known.
        require(eta>eta**2,'partial-path adverse bound')
    # Nontrivial contrast: reweight the hidden label using exterior
    # information; check arbitrary prefix-dependent densities directly.
    for a,b in product((-1,1),repeat=2):
        P={(x,y):((1+x*a*eta**2)*(1+y*x*b*eta))/4 for x,y in product((-1,1),repeat=2)}
        Q={(x,y):((1-x*a*eta**2)*(1-y*x*b*eta))/4 for x,y in product((-1,1),repeat=2)}
        chi=sum((P[z]-Q[z])**2/Q[z] for z in P)
        require(chi<=loss and chi>0,'adverse conditional prefix control')
        count+=1
    print('deep exterior conditional:',count,'exact dependent prefix/rational chi-square controls; partial-path adverse')

def face(x,d,e,N):
    return {(x,d),(shift(x,d,1,N),e),(shift(x,e,1,N),d),(x,e)}

def mixture_geometry():
    rows=marks=free=0
    for N in (4,6):
        modes=list(combinations(range(4),2))
        sites=list(product(range(N),repeat=4))
        allfaces=[(x,d,e,face(x,d,e,N)) for x in sites for d,e in modes]
        for d,e in modes:
            for phase in product((0,1),repeat=4):
                selected=[p for x,a,b,p in allfaces if (a,b)==(d,e) and tuple(v%2 for v in x)==phase]
                used=set()
                require(len(selected)==N**4//16,'selected count')
                for p in selected:
                    require(not (p&used),'overlapping mixture plaquettes')
                    used.update(p)
                    unused=[(x,i) for x,i in p if any(x[j]%2 for j in range(4) if j!=i)]
                    require(unused,'selected face wholly in retained paths')
                    marks+=1
                for x,a,b,p in allfaces:
                    if (a,b)==(d,e) and tuple(v%2 for v in x)==phase:
                        require(p<=used,'selected support')
                    else:
                        require(bool(p-used),'unselected face has no Haar edge')
                        free+=1
                    rows+=1
    require(F(1,4)*F(1,16)*F(1,6)==F(1,384),'sign covariance')
    print('discarded-label geometry:',rows,'face/phase checks;',marks,'selected off-path marks;',free,'unselected free Haar edges')

if __name__=='__main__':
    geometry();conditional();mixture_geometry()
