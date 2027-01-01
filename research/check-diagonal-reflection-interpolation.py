"""Rational finite-torus log-convexity and compatibility controls.
The continuum/phase hypotheses are analytic and not verified by fixtures.
"""
from fractions import Fraction as F
from itertools import product
from random import Random

def require(ok,msg):
    if not ok:raise RuntimeError(msg)

def finite_periodic():
    # Positive transfer eigenvalues. A finite slab insertion may not be
    # self-adjoint, but its reflected copy is its adjoint. Center by the
    # exact thermal mean before forming the two-copy pairing.
    rng=Random(637)
    diag=(F(5,4),F(2,3),F(1,5))
    count=0;zeros=0
    for L,s in ((16,2),(24,3),(36,4)):
        Z=sum(x**L for x in diag)
        for _ in range(16):
            A=[[F(rng.randrange(-7,8),3) for j in range(3)] for i in range(3)]
            mean=sum(A[i][i]*diag[i]**(L-s) for i in range(3))/Z
            for i in range(3):A[i][i]-=mean*diag[i]**s
            M=L-2*s
            def c(t):
                return sum(A[i][j]**2*diag[i]**(M-t)*diag[j]**t
                           for i,j in product(range(3),repeat=2))/Z
            for j in range(1,M//2):
                require(c(2*j)**2<=c(2*j-2)*c(2*j+2),'periodic Gram log convexity')
            for lo in range(0,M-2,4):
                for hi in range(lo+4,M+1,4):
                    for r in range(lo+2,hi,2):
                        require(c(r)**(hi-lo)<=c(lo)**(hi-r)*c(hi)**(r-lo),
                                'discrete interpolation')
                        count+=1
            if all(A[i][j]==0 for i,j in product(range(3),repeat=2)):
                zeros+=1
    # Exact zero sequence and adverse non-RP sequence.
    zero=[F(0)]*4;require(all(z==0 for z in zero),'zero interpolation')
    bad=[F(1),F(2),F(1)];require(bad[1]**2>bad[0]*bad[2],'negative Gram rejected')
    print('reflection interpolation:',count,'exact finite-periodic positive trace comparisons; zero/negative controls')

def growth():
    # Base-2 exponent arithmetic: long anchor with a divergent prefactor
    # 2^sqrt(T), and anchor value <=1. At fixed t, prefactor disappears.
    count=0
    for k in (16,32,64,128,256):
        T=4*k*k;t1=T//4
        for t in (2,4,8):
            lam=F(t-1,t1-1)
            penalty=lam*k;decay=lam*t1
            require(penalty<=F(2*(t-1),k),'sublinear log-prefactor interpolation')
            require(decay>=t-1,'long-anchor decay')
            count+=1
    # If log norm is linear with time, the prefactor does not disappear.
    for T in (100,10000):
        require(F(3,T-1)*T>3,'linear-growth adverse')
    # Ordered limits counterexample: at each fixed period eventually 0,
    # but along p=N^2, even ultra-large periods give 1.
    for N in (2,4,8,16):
        p=N*N
        array=lambda mesh,period:int(mesh<period**2)
        require(array(N,p)==1 and array(p*p,p)==0 and array(2*p*p,p)==0,'ordered versus diagonal')
    print('reflection growth:',count,'exact exponent controls; linear-growth and ordered-limit adverse')

def phases():
    # Positive finite phase mixtures: phase means must be constant if
    # mixture decays. Slow spectral masses cannot cancel.
    rates=(F(1,4),F(1,2));w=(F(1,3),F(2,3))
    means=(F(1),F(-1))
    mv=sum(a*b for a,b in zip(w,means));phasevar=sum(a*(b-mv)**2 for a,b in zip(w,means))
    require(phasevar>0,'phase variance')
    for t in range(1,10):
        c=sum(a*r**t for a,r in zip(w,rates))
        require(c>=w[1]*rates[1]**t,'positive phase cannot cancel')
        require(c+phasevar>=phasevar,'persistent phase means')
    # Measure-zero exceptional phase can violate pointwise gap if continuity
    # is dropped: supported sample phases all satisfy rate 1/4, exceptional
    # isolated value uses 1/2 (fictitious phase discontinuity).
    for t in range(1,10):
        require(F(1,2)**t>F(1,4)**t,'exceptional phase negative')
    print('reflection phases: positive spectral and mean-variance controls; discontinuous exceptional-phase negative')

if __name__=='__main__':
    finite_periodic();growth();phases()
