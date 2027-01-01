"""Structural controls for the repaired palindrome, not a proof of Wilson tails."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict


def require(ok,msg):
    if not ok: raise ValueError(msg)


def partition(N,width,shift):
    q=(N+width-1)//width
    ell=N//q
    starts=[]; cells=[]; z=shift
    for i in range(q):
        starts.append(z%N)
        n=ell+int(i<N%q)
        cells.append({(z+t)%N for t in range(n)})
        z+=n
    colors=[i%2 for i in range(q)]
    if q%2 and q>1:colors[-1]=2
    return ell,starts,cells,colors


def dist(N,a,b):return min((a-b)%N,(b-a)%N)
def ball(N,x,r):return {(x+t)%N for t in range(-r,r+1)}


def repair_geometry():
    # Scaled finite geometry only: D=2, six layers, A=(6+2)D.
    # Width and N reduced relative to analytic constants but strict cover holds.
    counts=separated=last_boundary=0
    D=2; layers=6; A=(layers+2)*D
    for N,w in ((320,160),(493,192),(512,200),(800,224)):
        for shift in (0,1,N-7):
            ell,_,_,_=partition(N,w,shift)
            require(2*A<ell//2,"fixture lacks padded repair cover")
            schedule=[]
            for s in (shift,shift+ell//2):
                _,_,cells,colors=partition(N,w,s)
                for c in range(3):
                    group=[C for C,k in zip(cells,colors) if c==k]
                    for i,C in enumerate(group):
                        for B in group[i+1:]:
                            # Check all two-tail expansions have no overlap with another cell.
                            require(not any((x+d)%N in B for x in C for d in range(-2,3)),
                                    "two-tail same-color interference")
                            separated+=1
                    schedule.append(group)
            for x in range(N):
                start=next(k for k,group in enumerate(schedule) if any(ball(N,x,A)<=C for C in group))
                R=(layers+1)*D
                owner=next(C for C in schedule[start] if ball(N,x,A)<=C)
                require(all(ball(N,y,D)<=owner for y in ball(N,x,R)),"initial interior growth not contained")
                for group in schedule[start+1:]:
                    R-=D
                    for y in ball(N,x,R):
                        for C in group:
                            if y in C:
                                require(ball(N,y,D)<=ball(N,x,R+D),"prior protected ball lacks clipped collar")
                                require(all(not(ball(N,y,D)&B) for B in group if B is not C),
                                        "other current cell can overwrite a frozen witness")
                    # Unupdated seeds retain prior bound in the smaller region.
                require(R>=D,"protected ball exhausted")
                last=next(C for group in reversed(schedule) for C in group if x in C)
                if not ball(N,x,D)<=last:last_boundary+=1
                counts+=1
    require(last_boundary>0,"last refresh boundary negative control missing")
    print(f"temporal repair geometry: {counts} seed/shift cases; {separated} separated same-color pairs; {last_boundary} last refreshed near a boundary")


def width_and_shift_geometry():
    count=0
    for N,m,b in ((513,512,32),(801,639,39),(1024,800,50),(1937,1536,96),(2241,1280,80)):
        require(m>=16*b and m<=N,"width premise")
        q=(N+m-1)//m;ell=N//q
        require(2*b<ell//2,"target-width cover margin")
        for s in (0,1,N-3):
            shifts=[partition(N,m,s+d)[2] for d in (0,ell//2)]
            for x in range(N):
                require(any(any(ball(N,x,b)<=C for C in cells) for cells in shifts),
                        "auxiliary cell has no containing target cell")
                count+=1
    # Count exact bad shifts for a small-radius cluster in a medium partition.
    for N,b,R in ((128,12,1),(129,20,2),(257,32,3),(300,50,4)):
        q=(N+b-1)//b;bad=0
        for s in range(N):
            _,_,cells,_=partition(N,b,s)
            if not any(ball(N,0,R+1)<=C for C in cells):bad+=1
        require(bad<=q*(2*R+3),"bad shift count")
    # Explicit conservative support propagation in the medium color order.
    # A good shift erases every member of the original cluster even if a
    # heat bath with discrepant exterior can spread to its entire cell.
    erased=0
    for N,b,R in ((128,12,1),(129,20,2),(257,32,3),(300,50,4)):
        for shift in range(N):
            _,_,cells,colors=partition(N,b,shift)
            initial=ball(N,0,R)
            if not any(ball(N,0,R+1)<=C for C in cells):continue
            for order in ((0,1,2),(2,1,0)):
                bad=set(initial)
                for c in order:
                    prior=set(bad)
                    for C,k in zip(cells,colors):
                        if k!=c:continue
                        exterior={y for x in C for y in ((x-1)%N,(x+1)%N) if y not in C}
                        bad-=C
                        if exterior&prior:bad|=C
                require(not bad,"interior shift failed to erase entire cluster")
                erased+=1
    print(f"cross-width geometry: {count} exact one-axis containment tests; four exact bad-shift counts; {erased} cluster erasure/order controls")


def make_kernels():
    N=4;states=list(product((0,1),repeat=N))
    raw=[F(2)**sum(x[i]==x[(i+1)%N] for i in range(N)) for x in states]
    Z=sum(raw);pi=[w/Z for w in raw]
    def P(U):
        groups=defaultdict(list)
        for i,x in enumerate(states):groups[tuple(x[k] for k in range(N) if k not in U)].append(i)
        K=[[F(0) for _ in states] for _ in states]
        for ids in groups.values():
            mass=sum(pi[i] for i in ids)
            for i in ids:
                for j in ids:K[i][j]=pi[j]/mass
        return K
    def mul(A,B):
        return [[sum(a*B[k][j] for k,a in enumerate(row) if a) for j in range(len(B))] for row in A]
    def act(A,f):return [sum(a*x for a,x in zip(row,f)) for row in A]
    def dot(f,g):return sum(w*a*b for w,a,b in zip(pi,f,g))
    return states,pi,P,mul,act,dot


def palindrome_and_group_energy():
    states,pi,P,mul,act,dot=make_kernels()
    # Different overlapping genuine heat baths; forward product not reversible.
    A=P({0,2});B=P({1,2});S=mul(A,B);K=mul(S,mul(B,A))
    require(any(pi[i]*S[i][j]!=pi[j]*S[j][i] for i,j in product(range(len(pi)),repeat=2)),
            "nonreversible forward control became reversible")
    require(all(sum(row)==1 for row in K) and all(pi[i]*K[i][j]==pi[j]*K[j][i]
            for i,j in product(range(len(pi)),repeat=2)),"palindrome not stationary reversible")
    U=P({0,2});U0=P({0});U1=P({2});L0=P({0,1});L1=P({2,3})
    def energy(Q,f):return dot(f,f)-dot(f,act(Q,f))
    for mask in range(1,2**len(pi)-1,17):
        f=[F((mask>>i)&1) for i in range(len(pi))]
        # Check actual noncommuting palette loss and positivity.
        require(dot(f,act(K,f))==dot(act(mul(B,A),f),act(mul(B,A),f)),
                "positive palindrome wrong half orientation")
        require(energy(U,f)<=energy(U0,f)+energy(U1,f)<=energy(L0,f)+energy(L1,f),
                "conditional product grouping/containing union comparison")
    # Pure product signs: union variance is one, singleton sum is n.
    for n in (1,2,3,4):
        signs=list(product((-1,1),repeat=n))
        f={x:F((-1)**sum(v==-1 for v in x)) for x in signs}
        require(sum(v*v for v in f.values())==2**n,"sign norm")
        for i in range(n):
            require(all(f[x]+f[x[:i]+(-x[i],)+x[i+1:]]==0 for x in signs),"sign conditional zero")
    print("palindrome and width comparison: exact 16-state correlated-ring finite heat-bath matrices; nonreversible forward control; 3,855 indicator functions and product-sign negative controls")


def radius_guard():
    # Prior dirty witness radius can be smaller than clipped radius even if s<a.
    # Choose exact dyadic exponents for the two thresholds.
    k_a=128+8*25
    k_s=128+8*45
    require(2400*k_s<4800*k_a,"negative radius guard")
    print("coarse budget radius adverse control: smaller threshold does not imply larger adaptive neighborhood")


if __name__=="__main__":
    repair_geometry()
    width_and_shift_geometry()
    palindrome_and_group_energy()
    radius_guard()
