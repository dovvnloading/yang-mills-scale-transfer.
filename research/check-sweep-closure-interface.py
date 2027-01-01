"""Exact controls of the normalized sweep comparison, not a proof of contraction."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict


def require(condition, message):
    if not condition:
        raise ValueError(message)


def translated_cell_controls():
    cases=links=0
    for N,m in ((4,4),(6,2),(8,3),(10,4),(12,5),(14,3),(16,6)):
        q=(N+m-1)//m
        intervals=[list(range(i*m,min(N,(i+1)*m))) for i in range(q)]
        colors=[i%2 for i in range(q)]
        if q%2 and q>1: colors[-1]=2
        require(F(m*q,N)**4<=16,"normalized averaging exceeds sixteen")
        for s in range(N):
            cells=[{(x+s)%N for x in I} for I in intervals]
            require(set.union(*cells)==set(range(N)) and sum(map(len,cells))==N,"partition coverage")
            for i,A in enumerate(cells):
                require(A<={(s+i*m+r)%N for r in range(m)},"cell outside side-m cube")
                for j,B in enumerate(cells):
                    if i>=j or colors[i]!=colors[j]:continue
                    require(all((x-y)%N not in (0,1,N-1) for x in A for y in B),
                            "same-color cells interact across periodic seam")
                    links+=len(A)*len(B)
            cases+=1
    print(f"shifted-cell comparison: {cases} exact one-axis phases, {links} separated pairs; normalized factor <=16")


def balanced_repair_cover():
    count=0
    for N in range(4,73,2):
        for m in range(2,N+1):
            q=(N+m-1)//m; ell=N//q; d=ell//2
            if d==0:continue
            lengths=[ell+int(i<N%q) for i in range(q)]
            starts=[];z=0
            for size in lengths:
                starts.append(z);z+=size
            require(z==N and max(lengths)<=m,"balanced partition")
            dist=lambda a,b:min((a-b)%N,(b-a)%N)
            shifted=[(b+d)%N for b in starts]
            require(min(dist(a,b) for a in starts for b in shifted)>=d,"shifted partition boundaries overlap")
            radius=(d-1)//2
            for y in range(N):
                require(any(min(dist(y,b) for b in S)>radius for S in (starts,shifted)),
                        "repair neighborhood misses both shifts")
                count+=1
    print(f"balanced 16-offset cover: {count} exact one-axis seed/width cases; padded local repair has a containing cell")


def conditional_product_control():
    # A finite correlated ring exercises conditional factorization
    # of disjoint non-neighbor blocks and the direction of tensorization.
    N=6; states=list(product((0,1),repeat=N))
    raw={x:F(2)**sum(x[i]==x[(i+1)%N] for i in range(N)) for x in states}
    Z=sum(raw.values()); law={x:w/Z for x,w in raw.items()}
    A={0,1}; B={3,4}; union=A|B
    groups=defaultdict(dict)
    for x,w in law.items():groups[x[2],x[5]][x[0:2],x[3:5]]=w
    for table in groups.values():
        z=sum(table.values()); left=defaultdict(F);right=defaultdict(F)
        for (a,b),w in table.items():left[a]+=w;right[b]+=w
        require(all(w*z==left[a]*right[b] for (a,b),w in table.items()),
                "same-color joint conditional law does not factor")
    f={x:F(sum((i+1)*v for i,v in enumerate(x)))+F(7)*x[0]*x[3] for x in states}
    def energy(U):
        outside=[i for i in range(N) if i not in U]
        g=defaultdict(lambda:[F(0),F(0)])
        for x,w in law.items():
            a=g[tuple(x[i] for i in outside)];a[0]+=w;a[1]+=w*f[x]
        return sum(law[x]*f[x]**2 for x in states)-sum(b*b/a for a,b in g.values())
    require(energy(union)<=energy(A)+energy(B),"union tensorization comparison")
    # Orthogonal residuals for the ordered two-block layer.
    # Work on the exact correlated law, conditioned on the exterior.
    def projection(seen):
        groups=defaultdict(lambda:[F(0),F(0)])
        for x,w in law.items():
            a=groups[tuple(x[i] for i in seen)];a[0]+=w;a[1]+=w*f[x]
        return {x:groups[tuple(x[i] for i in seen)][1]/groups[tuple(x[i] for i in seen)][0] for x in states}
    p0=projection((2,5));p1=projection((0,1,2,5))
    d1={x:p1[x]-p0[x] for x in states};d2={x:f[x]-p1[x] for x in states}
    require(sum(w*d1[x]*d2[x] for x,w in law.items())==0,"cell residuals not orthogonal")
    require(sum(w*(d1[x]**2+d2[x]**2) for x,w in law.items())==energy(union),
            "layer dissipation not equal to component sum")
    # A product of two independent mean-zero signs under product law:
    # union update variance one; each separate error is one. Not equality.
    print("conditional product control: four exact boundary slices; union tensorization and orthogonal residual identity")


def projection_and_rare_bottleneck():
    dot=lambda a,b:sum(x*y for x,y in zip(a,b))
    def proj(v,u):
        c=dot(v,u)/dot(u,u); return tuple(c*x for x in u)
    f=(F(2),F(1)); dirs=[(F(1),F(0)),(F(3),F(4)),(F(0),F(1))]
    individual=sum(dot(f,f)-dot(proj(f,u),proj(f,u)) for u in dirs)
    curr=f; loss=F(0)
    for u in dirs:
        nxt=proj(curr,u); loss+=dot(curr,curr)-dot(nxt,nxt);curr=nxt
    require(loss==dot(f,f)-dot(curr,curr) and loss<=4*individual,"sequential projection loss")
    # Reversible rare sticky-state control.
    eps,d=F(1,100),F(1,10000);pi=[(1-eps)/2,(1-eps)/2,eps]
    p=eps*d/(1-eps);P=[[(1-p)/2,(1-p)/2,p],[(1-p)/2,(1-p)/2,p],[d/2,d/2,1-d]]
    require(all(sum(row)==1 for row in P) and all(pi[i]*P[i][j]==pi[j]*P[j][i] for i,j in product(range(3),repeat=2)),"sticky control reversibility")
    values=[0,0,1];energy=sum(pi[i]*P[i][j]*(values[i]-values[j])**2/2 for i,j in product(range(3),repeat=2))
    var=eps*(1-eps)
    require(energy/var==d/(1-eps),"sticky test Rayleigh quotient")
    print(f"projection comparison and rare-state adverse control: exact Rayleigh quotient {energy/var}")


def exposure_and_selected_pair_controls():
    # Rare current or previously exposed coordinate, independent sign.
    p=F(1,1000)
    law={(b,x):(p if b else 1-p)/2 for b,x in product((0,1),(-1,1))}
    energy=sum(w*(b*x)**2 for (b,x),w in law.items())
    require(energy==p and sum(w*(b*x)**2*b for (b,x),w in law.items())==energy,
            "exposed witness can hold the entire martingale energy")
    require(sum(w*b*x for (b,x),w in law.items())==0,"current-cell increment not centered")
    require(all(sum(w*b*x for (bb,x),w in law.items() if bb==b)==0 for b in (0,1)),
            "earlier-cell witness increment not centered")
    # An independent future witness does factor out.
    future=sum(w*(b*x)**2*p for (b,x),w in law.items())
    require(future==p*energy,"future-cell rarity factor")

    # Interaction test, actual conditional expectation increments on product signs.
    # g= X0 + 2 X0 X1 + 3 X1 X2 + 4 X2, so residuals depend on the common prefix.
    vals=list(product((-1,1),repeat=3))
    g=lambda z:z[0]+2*z[0]*z[1]+3*z[1]*z[2]+4*z[2]
    def projection(prefix):
        rem=[g(prefix+t) for t in product((-1,1),repeat=3-len(prefix))]
        return F(sum(rem),len(rem))
    def increments(x,y):
        return [projection(x[:a]+(x[a],))-projection(x[:a]+(y[a],)) for a in range(3)]
    total=F(0);diag=F(0);diss=sum(F(g(x)**2,len(vals)) for x in vals)
    for x,y in product(vals,repeat=2):
        e=increments(x,y)
        # Symmetric in the current pair, depends on prior original sign as well.
        w=[int(x[a]+y[a]==0 and (a==0 or x[a-1]==1)) for a in range(3)]
        selected=[w[a]*e[a] for a in range(3)]
        total+=F(sum(selected)**2,len(vals)**2)
        diag+=F(sum(t*t for t in selected),len(vals)**2)
        for a in range(3):
            # Swap just current pair (past fixed).
            xs=x[:a]+(y[a],)+x[a+1:];ys=y[:a]+(x[a],)+y[a+1:]
            require(increments(xs,ys)[a]==-e[a],"paired difference not antisymmetric")
    require(total==diag and total<=4*diss,"symmetric post-selection loses orthogonality")
    # Non-symmetric selection creates coherent drift, even with same marginals.
    for n in (1,2,4,8):
        moment=sum(F((2*sum(x==1 for x in z))**2,2**n) for z in product((-1,1),repeat=n))
        require(moment==n*n+n,"non-symmetric post-selection control")
    # BUDGET: four independent anti-coupled pairs, additionally selected with an
    # independent fair coin. Conditional p_a=1/4, hence total B=1.
    n=4;total=mart=drift=diag=F(0)
    for z in product(product((-1,1),(0,1)),repeat=n):
        prob=F(1,4**n);e=[2*x for x,u in z];w=[int(x==1 and u) for x,u in z]
        selected=[a*b for a,b in zip(w,e)]
        b=F(1,2);m=[s-b for s in selected]
        total+=prob*sum(selected)**2;mart+=prob*sum(m)**2
        drift+=prob*(n*b)**2;diag+=prob*sum(a*a for a in e)
    require(diag==4*n and mart==3 and drift==4 and total==7,"conditional budget exact moments")
    require(total<=4*diag and mart<=diag and drift<=diag,"conditional budget bound")
    print("paired repair: exposed/future exact controls; 64 common-prefix pair rows; coherent drift n²+n; finite conditional budget")


def sector_density_comparison_control():
    # Exact shared sample space and fixed coordinate partitions; not a Wilson gap test.
    states=list(product((0,1),repeat=3))
    raw={x:F(1+sum(x)) for x in states}
    tilt={x:F(1+x[0]+2*x[1]) for x in states}
    z=sum(raw.values());z2=sum(raw[x]*tilt[x] for x in states)
    mu={x:raw[x]/z for x in states};nu={x:raw[x]*tilt[x]/z2 for x in states}
    ratios=[nu[x]/mu[x] for x in states];L,U=min(ratios),max(ratios)
    def energy(law,f,seen):
        g=defaultdict(lambda:[F(0),F(0)])
        for x,w in law.items():
            a=g[tuple(x[i] for i in seen)];a[0]+=w;a[1]+=w*f[x]
        return sum(law[x]*f[x]**2 for x in states)-sum(b*b/a for a,b in g.values())
    count=0
    for values in product((-1,0,1),repeat=len(states)):
        if len(set(values))==1:continue
        f=dict(zip(states,values));v=energy(mu,f,());v2=energy(nu,f,())
        require(L*v<=v2<=U*v,"variance density comparison")
        E=E2=F(0)
        for seen in ((0,),(1,),(2,),(0,1)):
            a,b=energy(mu,f,seen),energy(nu,f,seen)
            require(L*a<=b<=U*a,"conditional projection density comparison")
            E+=a;E2+=b
        require(L/U*E/v<=E2/v2<=U/L*E/v,"Rayleigh quotient density comparison")
        count+=1
    print(f"sector density comparison: {count} exact nonconstant tests; projection minima and quotient bounds")


if __name__=="__main__":
    translated_cell_controls()
    balanced_repair_cover()
    conditional_product_control()
    projection_and_rare_bottleneck()
    exposure_and_selected_pair_controls()
    sector_density_comparison_control()
