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


if __name__=="__main__":
    translated_cell_controls()
    balanced_repair_cover()
    conditional_product_control()
    projection_and_rare_bottleneck()
