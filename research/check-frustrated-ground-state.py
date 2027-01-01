"""Exact integer angle/geometry control for the frozen checkerboard ground-state construction.

Angles in units pi/800, arithmetic mod 1600 for group multiplication. This
checks the Abelian saturation geometry, coarse holonomies and canonical gauge,
not the full nonabelian analytic argument or a numerical minimizer.
"""
from fractions import Fraction as F
from itertools import combinations, product
from collections import Counter, deque

Q = 800
MOD = 2 * Q
PAIRS = list(combinations(range(4), 2))

def require(condition, detail):
    if not condition:
        raise RuntimeError(detail)

def shift(x, d, k, N):
    y = list(x)
    y[d] = (y[d] + k) % N
    return tuple(y)

def theta(x, a, b):
    return Q if x[2] % 2 == x[3] % 2 == 0 else b if x[2] % 2 == x[3] % 2 == 1 else a

def raw(x, d, a, b):
    chi = (-1) ** (x[0] // 2 + x[1] // 2)
    if d == 0 and x[1] % 2 == 0:
        return chi * theta(x, a, b) // 8
    if d == 1 and x[0] % 2 == 0:
        return -chi * theta(x, a, b) // 8
    return 0

def curl(field, x, i, j, N):
    return field(x, i) + field(shift(x, i, 1, N), j) - field(shift(x, j, 1, N), i) - field(x, j)

def fixed(x, d):
    p = tuple(v % 2 for v in x)
    if p[d] == 0 and not any(p[d+1:]):
        return 0
    if p[d] == 1 and sum(p) == 1:
        return Q if d == 1 and x[0] // 2 % 2 else 0
    return None

def verify(N, a, b):
    require(N % 4 == 0 and a % 8 == b % 8 == Q % 8 == 0, 'period/angle divisibility')
    def U(x, d): return raw(x, d, a, b)
    # Exact coarse connection gauge equivalence; BFS also checks every seam.
    M = N // 2
    origin = (0,)*4
    gauges = {origin: 0}
    queue = deque([origin])
    rows = 0
    while queue:
        y = queue.popleft()
        x = tuple(2*v for v in y)
        for d in range(4):
            yn = shift(y,d,1,M)
            coarse = U(x,d) + U(shift(x,d,1,N),d)
            target = Q if d==1 and y[0]%2 else 0
            next_g = (gauges[y] + coarse - target) % MOD
            if yn not in gauges:
                gauges[yn] = next_g
                queue.append(yn)
            require(gauges[yn] == next_g, 'coarse gauge mismatch')
            rows += 1
    require(len(gauges) == M**4, 'coarse coverage')
    # Extend the gauge by products on the canonical tree.
    g = {}
    for x in product(range(N), repeat=4):
        y = tuple(v//2 for v in x)
        z = tuple(v*2 for v in y)
        val = gauges[y]
        for d in range(4):
            if x[d]%2:
                val += U(z,d)
                z = shift(z,d,1,N)
        require(z == x,'tree path')
        g[x] = val % MOD
    def C(x,d):return (g[x]+U(x,d)-g[shift(x,d,1,N)])%MOD
    wall = Counter()
    # Tile perimeter and positive transverse edge: independent incidence count.
    for x in product(range(0,N,2),range(0,N,2),range(N),range(N)):
        for d in (2,3):
            for k in (0,1):
                wall[(shift(x,0,k,N),0,d)] += 1
                wall[(shift(shift(x,0,k,N),1,2,N),0,d)] += 1
                wall[(shift(x,1,k,N),1,d)] += 1
                wall[(shift(shift(x,1,k,N),0,2,N),1,d)] += 1
    require(len(wall)==2*N**4 and set(wall.values())=={2},'each boundary wall counted twice')
    count=0; fixed_count=0; costs=Counter()
    for x in product(range(N),repeat=4):
        for d in range(4):
            f=fixed(x,d)
            if f is not None:
                require(C(x,d)==f,'tree/pivot changed')
                fixed_count+=1
        for i,j in PAIRS:
            p=curl(U,x,i,j,N)
            require((curl(C,x,i,j,N)-p)%MOD==0,'gauge changed plaquette')
            if (i,j)==(0,1):
                require(p==(-1)**(x[0]//2+x[1]//2)*theta(x,a,b)//4,'wrong 12 angle')
            elif i<2 and j>=2:
                diff=theta(x,a,b)-theta(shift(x,j,1,N),a,b)
                if (x[1-i]%2)==0:
                    require((x,i,j) in wall and abs(p)==abs(diff)//8,'wrong boundary wall angle')
                else:
                    require((x,i,j) not in wall and p==0,'non-boundary face')
            else:
                require(p==0,'34 curvature')
            costs[abs(p)]+=1
            count+=1
    require(fixed_count==19*N**4//16,'fixed link count')
    # The analytic expression uses four parity values and four parity edge pairs.
    expected=Counter()
    for angle in (Q,a,a,b):
        expected[angle//4]+=N**4//4
    for diff in (Q-a,Q-a,a-b,a-b):
        expected[abs(diff)//8]+=N**4//2
    expected[0]+=3*N**4
    require(costs==expected and count==6*N**4,'action multiplicity mismatch')
    return rows,count,len(wall),fixed_count

def rational_bound():
    A=F(183,2500);B=F(761,10000)
    u=2*(1-4*A);v=4*(1-B)**2-2
    require(u>0 and u*u>2 and v>0 and v*v>2,'radical comparisons')
    det=(2*A+2*B)*(A+B)-B*B
    a=B*(A+B)/det; b=B*B/det
    require(det>0 and 0<b<a<1,'quadratic minimizer')
    require((2*A+2*B)*a-B*b==B and (A+B)*b-B*a==0,'gradient')
    cost=A*(1+2*a*a+b*b)+B*((1-a)**2+(a-b)**2)
    require(cost>F(127,1000),'certified lower energy bound')
    u=F(2,7);v=F(1,7)
    upper=F(74,1000)+F(10,128)*(2*u*u+v*v+(1-u)**2+(u-v)**2)
    require(upper==F(7269,56000) and upper<F(13,100),'rational upper bound')
    print('rational ground energy bracket:',cost,'> 127/1000;',upper,'< 13/100')

if __name__=='__main__':
    for N,a,b in ((8,224,112),(8,0,0),(8,800,800),(16,224,112)):
        print('ground state geometry',N,a,b,verify(N,a,b))
    try:
        verify(6,224,112)
    except RuntimeError:
        print('nonperiodic coarse checkerboard rejected')
    else:
        raise RuntimeError('period guard failed')
    rational_bound()
