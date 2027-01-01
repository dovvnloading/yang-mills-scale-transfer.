"""Exact finite geometry and arithmetic for the explicit rough sector."""
from itertools import product,combinations
from collections import Counter
from fractions import Fraction as F
import random


def require(ok,msg):
    if not ok:raise ValueError(msg)


def shift(x,d,k,N):
    y=list(x);y[d]=(y[d]+k)%N;return tuple(y)


def face(x,i,j,N):
    return ((x,i),(shift(x,i,1,N),j),(shift(x,j,1,N),i),(x,j))


def tile(a,y,N):
    return {((a[0]+i)%N,(a[1]+j)%N,*y,0,1) for i,j in product(range(2),repeat=2)}


def walls(a,y,d,N):
    # Two long sides of each of the two directions in the prism.
    x=(*a,*y)
    return {(shift(shift(x,other,s,N),i,t,N),i,d)
            for i,other in ((0,1),(1,0)) for s in (0,2) for t in (0,1)}


def geometry_and_center():
    rows=checks=trials=0
    rng=random.Random(461)
    for N in (8,16):
        xs=list(product(range(N),repeat=4))
        anchors=list(product(range(0,N,2),repeat=2))
        ys=list(product(range(N),repeat=2))
        wall_count=Counter();tile_count=Counter()
        for a,y in product(anchors,ys):
            for plaquette in tile(a,y,N):tile_count[plaquette]+=1
            for d in (2,3):
                W=walls(a,y,d,N)
                require(len(W)==8,"wrong prism wall geometry")
                for plaquette in W:wall_count[plaquette]+=1
                rows+=1
        require(len(tile_count)==N**4 and max(tile_count.values())==1,"12 tiles not disjoint")
        require(max(wall_count.values())==2,"mixed wall overcount")
        # Constant flux raw trial, exact exponent mod eight, including seams.
        def qexp(x,d):return x[0]%8 if d==1 else 0
        for x in xs:
            for i,j in combinations(range(4),2):
                a,b,c,d=face(x,i,j,N)
                angle=(qexp(*a)+qexp(*b)-qexp(*c)-qexp(*d))%8
                require(angle==(1 if (i,j)==(0,1) else 0),"trial plaquette flux mismatch")
                trials+=1
        for x in product(range(0,N,2),repeat=4):
            for d in range(4):
                V=(qexp(x,d)+qexp(shift(x,d,1,N),d))%8
                require(V==(4*(x[0]//2%2) if d==1 else 0),"trial coarse product mismatch")
                trials+=1
        # Random raw central fields preserving all straight coarse products:
        # choose every raw edge then set the second edge of each coarse path.
        for _ in range(2):
            z={(x,d):rng.randrange(2) for x in xs for d in range(4)}
            for x in product(range(0,N,2),repeat=4):
                for d in range(4):
                    target=x[0]//2%2 if d==1 else 0
                    t=(shift(x,d,1,N),d);z[t]=target^z[(x,d)]
            signs={(x,i,j):sum(z[e] for e in face(x,i,j,N))%2 for x in xs for i,j in combinations(range(4),2)}
            B={(a,y):sum(signs[(p[:4],0,1)] for p in tile(a,y,N))%2 for a,y in product(anchors,ys)}
            require(all(B[a,y]==1 for a,y in product(anchors,ys) if all(v%2==0 for v in y)),"pinned coarse flux")
            cuts=0
            for a,y in product(anchors,ys):
                for d in (2,3):
                    yy=list(y);yy[d-2]=(yy[d-2]+1)%N
                    cut=B[a,y]^B[a,tuple(yy)]
                    side=sum(signs[p] for p in walls(a,y,d,N))%2
                    require(cut==side,"prism parity cancellation")
                    cuts+=cut;checks+=1
            n12=sum(v for (x,i,j),v in signs.items() if (i,j)==(0,1))
            mixed=sum(v for (x,i,j),v in signs.items() if i<2<=j)
            require(n12>=sum(B.values()) and 2*mixed>=cuts,"center energy support comparison")
            require(2*(n12+mixed)>=F(3,8)*N**4,"center energy lower bound")
    print(f"rough sector geometry: {rows} prism walls; {checks} central parity checks; {trials} trial flux/coarse rows")


def transverse_cut():
    N=4;ys=list(product(range(N),repeat=2));pinned={y for y in ys if all(x%2==0 for x in y)}
    unpinned=[y for y in ys if y not in pinned]
    vals=[]
    for v in product((0,1),repeat=len(unpinned)):
        B={**dict.fromkeys(pinned,1),**dict(zip(unpinned,v))}
        cut=sum(B[y]!=B[shift(y,d,1,N)] for y in ys for d in (0,1))
        vals.append(F(sum(B.values()))+F(cut,2))
    require(min(vals)==3*len(pinned),"transverse local bound not exact on 4-torus")
    delta=F(1,16);eps=delta/96
    require(F(7,10)**2<F(1,2) and F(3,8)-F(3,10)>delta,"trial-center gap arithmetic")
    require(24*eps==delta/4 and 4*eps==delta/24,"energy comparison ball arithmetic")
    require((delta/12-4*eps)/2==delta/48,"noncentral density arithmetic")
    print(f"transverse cut: {len(vals)} exact labelings; minimum {min(vals)}; rational gap and noncentral count constants")


class Q:
    def __init__(self,a=0,b=0):self.a,self.b=F(a),F(b)
    def __add__(self,z):
        if not isinstance(z,Q):z=Q(z)
        return Q(self.a+z.a,self.b+z.b)
    __radd__=__add__
    def __neg__(self):return Q(-self.a,-self.b)
    def __sub__(self,z):return self+-z
    def __mul__(self,z):
        if not isinstance(z,Q):z=Q(z)
        return Q(self.a*z.a+2*self.b*z.b,self.a*z.b+self.b*z.a)
    __rmul__=__mul__
    def __repr__(self):return f'{self.a}+{self.b}√2'
def v(*z):return tuple(Q(x) for x in z)
zero=v(0,0,0,0);one=v(1,0,0,0)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(a,s):return tuple(s*x for x in a)
def mul(A,B):
    a,x,y,z=A;b,u,v,w=B
    return (a*b-x*u-y*v-z*w,a*u+x*b+y*w-z*v,a*v-x*w+y*b+z*u,a*w+x*v-y*u+z*b)
q=(Q(0,F(1,2)),Q(),Q(),Q(0,F(1,2)))
powers=[one]
for _ in range(7):powers.append(mul(powers[-1],q))
def exp(x,d,trial):
    p=tuple(t%2 for t in x)
    if d==0:return -p[1] if trial else 0
    if d==1 and p[1]:return 4*(x[0]//2%2)+(2*p[0] if trial else 0)
    return 0
def direction(x,d):
    p=tuple(t%2 for t in x)
    if not (p[2] or p[3]):return zero
    if d==0:return v(0,0,1,0) if not p[0] and p[1] else v(0,1,0,0)
    if d==1 and not p[0]:return v(0,0,-1,0)
    return zero
def shift1(x,d):y=list(x);y[d]+=1;return tuple(y)
def free(x,d):
    p=tuple(t%2 for t in x)
    return not (p[d]==0 and not any(p[d+1:])) and not (p[d]==1 and sum(p)==1)
def jet_mul(A,B):
    a,da,dda=A;b,db,ddb=B
    return mul(a,b),add(mul(da,b),mul(a,db)),add(add(mul(dda,b),scale(mul(da,db),2)),mul(a,ddb))
def exact_noncommuting_descent():
  for trial in (True,):
    total=[Q(),Q(),Q()];count=0
    for x in product(range(2),repeat=4):
        for i,j in combinations(range(4),2):
            jet=(one,zero,zero)
            for y,d,s in ((x,i,1),(shift1(x,i),j,1),(shift1(x,j),i,-1),(x,j,-1)):
                b=direction(y,d)
                norm=sum(z.a*z.a+2*z.b*z.b for z in b)
                require(norm==0 or free(y,d),"witness moved a fixed canonical link")
                a=powers[s*exp(y,d,trial)%8]
                deriv=mul(a,b) if s==1 else scale(mul(b,a),-1)
                jet=jet_mul(jet,(a,deriv,scale(a,-norm)))
            for k,u in enumerate(jet):total[k]=total[k]+(Q(1) if k==0 else Q())-u[0]
            count+=1
    require(count==96 and total[0].a==16 and total[0].b==-8,"trial cell action")
    require(total[1].a==0 and total[1].b==0,"witness first derivative")
    require(total[2].a==24 and total[2].b==-18 and F(25,18)**2<2,"exact noncommuting negative curvature")
    print(f"fixed-fibre trial descent: {count} exact quaternion plaquette jets, second variation {total[2]} per parity cell")


# Fixed exact certificate from exploratory coordinate minimization and a
# longer-period Hessian search. No optimization or floats in this check.
RATIONAL_ROWS = [(1, -7, 10, -2), (1, 10, 7, 0), (1, 0, 0, 0), (1, -7, 10, -2), (1, 10, 7, 0), (1, -9, 13, -2), (1, 13, 9, 0), (1, 0, 0, 0), (1, 0, 0, 0), (1, -9, -1, -27), (1, -13, 0, -27), (1, 10, 7, 0), (1, 0, 0, 0), (1, 0, 0, 0), (1, -13, 0, -27), (1, 10, 7, 0), (1, 0, 0, 0), (1, -14, 0, -27), (1, 13, 9, 0), (1, 0, 0, 0), (1, 0, 0, 0), (1, -7, 10, -2), (1, 3, 2, 0), (1, 0, 0, 0), (1, 0, 0, 0), (1, -7, 10, -2), (1, 3, 2, 0), (1, 0, 0, 0), (1, -9, 13, -2), (1, 4, 3, 0), (1, 0, 0, 0), (1, 0, 0, 0), (1, 5, 9, -27), (-1, 6, -7, -63), (1, 5, 13, -26), (-1, 10, -12, -62), (1, 0, 0, 0), (1, 0, 0, 0), (1, 5, 13, -26), (-1, 10, -12, -62), (1, 0, 0, 0), (1, 5, 14, -26), (-1, 12, -14, -61), (1, 0, 0, 0), (1, 0, 0, 0)]
ALTERNATING_DIRECTIONS = [[2, 1, 0], [-1, -1, 0], [0, 0, 0], [2, 1, 0], [-1, -1, 0], [2, 1, 0], [-1, -1, 0], [0, 0, 0], [0, 0, 0], [1, 2, 1], [2, 2, 0], [-1, -1, 0], [0, 0, 0], [0, 0, 0], [2, 2, 0], [-1, -1, 0], [0, 0, 0], [2, 2, 0], [-2, -1, 0], [0, 0, 0], [0, 0, 0], [1, 1, 2], [1, -1, 0], [0, 0, 0], [0, 0, 0], [1, 1, 2], [1, -1, 0], [0, 0, 0], [1, 1, 2], [1, -1, 0], [0, 0, 0], [0, 0, 0], [-1, 3, 0], [-2, 2, -2], [-1, 3, 0], [-1, 2, -3], [0, 0, 0], [0, 0, 0], [-1, 3, 0], [-1, 2, -3], [0, 0, 0], [-1, 3, 0], [-1, 2, -3], [0, 0, 0], [0, 0, 0]]

def exact_period_expansion():
    P=list(product(range(2),repeat=4))
    free_keys=[(p,d) for p in P for d in range(4) if free(p,d)]
    require(len(free_keys)==len(RATIONAL_ROWS)==len(ALTERNATING_DIRECTIONS)==45,"trial free count")
    ids={key:i for i,key in enumerate(free_keys)}
    identity=(F(1),F(0),F(0),F(0))
    def m4(a,b):
        a0,a1,a2,a3=a;b0,b1,b2,b3=b
        return (a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0)
    def inverse(a):return (a[0],-a[1],-a[2],-a[3])
    def stereo(t,sign=1):
        z=sum(x*x for x in t);q=(sign*(1-z)/(1+z),*(sign*2*x/(1+z) for x in t))
        require(sum(x*x for x in q)==1,"rational stereographic unit")
        return q
    W=[stereo([F(x,64) for x in row[1:]],row[0]) for row in RATIONAL_ROWS]
    def field(x,d,t):
        p=tuple(v%2 for v in x);e=ids.get((p,d));R=(-1)**(x[0]//2) if d==1 and p[1] else 1
        if e is None:return tuple(R*v for v in identity)
        phase=(-1)**(x[0]//2+x[1]//2)
        q=stereo([t*phase*v for v in ALTERNATING_DIRECTIONS[e]])
        return tuple(R*v for v in m4(W[e],q))
    def get_energy(t):
        total=F(0);n=0
        for x in product(range(4),range(4),range(2),range(2)):
            for i,j in combinations(range(4),2):
                a,b,c,d=field(x,i,t),field(shift1(x,i),j,t),field(shift1(x,j),i,t),field(x,j,t)
                total+=1-m4(m4(m4(a,b),inverse(c)),inverse(d))[0]
                n+=1
        require(n==384,"period-expanded plaquette count")
        return total/4
    E0=get_energy(F(0));Eplus=get_energy(F(1,16));Eminus=get_energy(-F(1,16))
    require(E0<F(21,5) and Eplus<F(81,20),"exact rational energy brackets")
    require(E0-Eplus>F(1,10) and Eplus==Eminus,"exact symmetric period-expanding descent")
    print("period-expanding descent: exact unit rational quaternions, 384 plaquettes per supercell; energy drop >1/10 per parity cell")
    def stagger(t):
        total=F(0)
        for a,b in product(range(2),repeat=2):
            x=(2*a,2*b,0,0)
            u,v,w,z=field(x,0,t),field(shift1(x,0),1,t),field(shift1(x,1),0,t),field(x,1,t)
            total+=(-1)**(a+b)*m4(m4(m4(u,v),inverse(w)),inverse(z))[0]
        return total
    st=stagger(F(1,16))
    require(st>F(12,25) and stagger(-F(1,16))==-st,"rational staggered plaquette amplitude")
    print("gauge-invariant staggered test: exact supercell amplitude >12/25, opposite sign under period shift")



if __name__=="__main__":
    geometry_and_center()
    transverse_cut()
    exact_noncommuting_descent()
    exact_period_expansion()
