from itertools import product
from collections import Counter
from random import Random
from fractions import Fraction as F
R=Random(18909)
dirs=range(4)
def move(p,j,s):
    a=list(p); a[j]+=s; return tuple(a)
def e(x,y,z,t,d): return ((x,y,z,t),d)
def pos(p,j): return ((p,j),1)
def neg(p,j): return ((p,j),-1)
def edges(p,a,b):
    return [pos(p,a),pos(move(p,a,1),b),neg(move(p,b,1),a),neg(p,b)]
def inc(l):
    p,d=l
    return [(move(p,j,s), min(d,j),max(d,j)) for j in dirs if j!=d for s in [0,-1]]
def exterior(l):
    (x,y,z,t),d=l
    return not (2<=x<6 and all(0<=i<4 for i in (y,z,t)))
W=[pos((0,0,0,0),0),pos((1,0,0,0),0),pos((2,0,0,0),1),pos((2,1,0,0),1),neg((1,2,0,0),0),neg((0,2,0,0),0),neg((0,1,0,0),1),neg((0,0,0,0),1)]
r0,r1=W[2][0],W[3][0]
def supp(w): return {l for l,_ in w}
def odd(w): return {l for l,c in Counter(l for l,_ in w).items() if c%2}
def det(e,j):
    p,d=e; a=move(p,j,-1)
    return [neg(a,j),pos(a,d),pos(move(a,d,1),j)]
def red(w):
    out=[]
    for l,s in w:
        if out and out[-1]==(l,-s): out.pop()
        else: out.append((l,s))
    return out
survivors=[(p,q) for p,q in product(inc(r0),inc(r1)) if all(map(exterior,odd(W+edges(*p)+edges(*q))))]
assert len(survivors)==9
D={l for p in inc(r0)+inc(r1) for l,_ in edges(*p) if not exterior(l)}
assert (len(D),len({p for l in D for p in inc(l)}))==(17,75)
loops=[red(W[:2]+det(r0,j)+det(r1,k)+W[4:]) for j,k in product([0,2,3],repeat=2)]
assert len({frozenset(odd(w)) for w in loops})==9
S=set.union(*(supp(w) for w in loops))
assert (len(S),len({p for l in S for p in inc(l)}))==(19,89)
assert all(any(any(c%2 for i,c in enumerate(p) if i!=d) for p,d in supp(w)) for w in loops)
def mul(a,b):
    r,i,j,k=a; x,y,z,w=b
    return (r*x-i*y-j*z-k*w,r*y+i*x+j*w-k*z,r*z-i*w+j*x+k*y,r*w+i*z-j*y+k*x)
unit=(1,0,0,0)
U=[tuple(s if i==j else 0 for i in dirs) for j in dirs for s in (-1,1)]
def conj(a): return (a[0],-a[1],-a[2],-a[3])
def tr(w,m):
    a=unit
    for l,s in w: a=mul(a,m[l] if s==1 else conj(m[l]))
    return a[0]
# exact rational SU(2) quaternions, including non-coordinate elements
quats=U+[tuple(F(s,2) for s in signs) for signs in product([-1,1],repeat=4)]
count=0; nonzero=0
for j,k in product([0,2,3],repeat=2):
    p=(move(r0[0],j,-1),min(j,1),max(j,1))
    q=(move(r1[0],k,-1),min(k,1),max(k,1))
    assert (p,q) in survivors
    a,b=edges(*p),edges(*q)
    loop=red(W[:2]+det(r0,j)+det(r1,k)+W[4:])
    for _ in range(12):
        m={l:R.choice(quats) for l in supp(W+a+b)-{r0,r1}}
        rhs=tr(loop,m)*4
        joint=0
        for u,v in product(U,repeat=2):
            m[r0]=u;m[r1]=v
            joint+=tr(W,m)*tr(a,m)*tr(b,m)
        assert joint==rhs,(j,k,joint,rhs)
        count+=1
        nonzero+=rhs!=0
print("Nine survivors, local 17/75, exterior 19/89; exact rational trace checks",count,"of which nonzero:",nonzero)
