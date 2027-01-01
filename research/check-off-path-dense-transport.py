"""Exact controls for dense W ownership and dependent-law comparison."""
from fractions import Fraction as F
from itertools import product


def require(ok, problem):
    if not ok:
        raise AssertionError(problem)


def geometry(L, b, n):
    K = L // b
    paths = {}
    owner = {}
    skipped = {}
    for d in range(4):
        for x in product(range(L), repeat=4):
            if x[d] % b:
                continue
            dense = any(x[j] % b for j in range(4) if j != d)
            edges = tuple((tuple((x[j] + (i if j == d else 0)) % L
                                 for j in range(4)), d) for i in range(b))
            key = (x, d)
            if dense:
                paths[key] = edges
                for e in edges:
                    require(e not in owner, "overlapping paths")
                    owner[e] = key
            else:
                for i, e in enumerate(edges):
                    skipped[e] = i not in (0, b-1)
    require(len(paths) == 4*K*(L**3-K**3), "dense count")
    require(len(owner) == b*len(paths), "complete paths")
    require(len(owner) + len(skipped) == 4*L**4, "raw coverage")
    require(not set(owner).intersection(skipped), "I intersection")
    require(sum(skipped.values()) == 4*K**4*(b-2), "deleted I count")
    # All tails of a path have one common cell, including the periodic last path.
    incidences = 0
    for key, edges in paths.items():
        cell = tuple(z//b for z in key[0])
        require(all(tuple(z//b for z in e[0]) == cell for e in edges),
                "partial path in aligned cube")
        # Independent inverse count: each cell has n possible starts per axis.
        origins = {tuple((cell[j]-u[j]) % K for j in range(4))
                   for u in product(range(n), repeat=4)}
        require(len(origins) == n**4, "path hit normalization")
        incidences += len(origins)
    shared = 0
    faces = 0
    for x in product(range(L), repeat=4):
        for d in range(4):
            for e in range(d+1, 4):
                xd = tuple((x[j]+(j == d)) % L for j in range(4))
                xe = tuple((x[j]+(j == e)) % L for j in range(4))
                keys = [owner[edge] for edge in ((x,d),(xd,e),(xe,d),(x,e))
                        if edge in owner]
                require(len(keys) == len(set(keys)), "two edges of same path in plaquette")
                shared += len(keys) >= 2
                faces += 1
    require(shared > 0, "adverse dense path shared-plaquette control")
    print(f"dense L={L}, b={b}: {len(paths)} paths, {incidences} hits, "
          f"{faces} faces, {shared} shared-path plaquettes")


def marginal(law, indices, values):
    return sum(p for x,p in law.items()
               if tuple(x[i] for i in indices) == values)


def projection(law, f, indices):
    out = {}
    for x in law:
        v = tuple(x[i] for i in indices)
        mass = marginal(law, indices, v)
        out[x] = sum(p*f[y] for y,p in law.items()
                     if tuple(y[i] for i in indices) == v)/mass
    return out


def norm(law, f):
    return sum(p*f[x]**2 for x,p in law.items())


def inner(law, f, g):
    return sum(p*f[x]*g[x] for x,p in law.items())


def sub(f,g):
    return {x:f[x]-g[x] for x in f}


def finite_dependent_control():
    # Three observed bits and a raw exterior label. Products interact;
    # perturbation includes all three simultaneously with an exterior sign.
    X = list(product((-1,1), repeat=4))
    checks = 0
    for a,b in product(range(-2,3), repeat=2):
        law = {x:F(256+a*x[0]*x[1]+b*x[0]*x[1]*x[2]*x[3],4096)
               for x in X}
        require(sum(law.values()) == 1, "law normalization")
        eta = F(1,64)
        # Uniform conditional controls for each observed bit given all other bits.
        for j in range(3):
            other = tuple(i for i in range(4) if i != j)
            for x in X:
                mass = marginal(law,other,tuple(x[i] for i in other))
                density = 2*law[x]/mass
                require(1-eta <= density <= 1+eta, "one-bit density")
                checks += 1
        coarse = (0,1,2)
        # Exterior fixes 0 and raw label 3; R fixes only 0.
        R, P = (0,), (0,3)
        rho2 = (1+4*eta**2/(1-eta))**2-1
        for i,j in product((1,3,7,15), repeat=2):
            f = {x:sum((i>>k&1)*x[k] for k in range(4))+
                 sum((j>>k&1)*x[k]*x[(k+1)%4] for k in range(4))
                 for x in X}
            g = projection(law,f,coarse)
            u = sub(f,g)
            h = sub(g,projection(law,g,R))
            Ph = projection(law,h,P)
            require(norm(law,Ph)<=rho2*norm(law,h), "conditional L2 contraction")
            pu = sub(u,projection(law,u,P))
            pg = sub(g,projection(law,g,P))
            require(inner(law,pu,pg)==-inner(law,u,Ph), "interference identity")
            checks += 2
            # Aggregate comparison with three real exterior projections.
            DW=lambda v: sum(norm(law,sub(v,projection(law,v,(k,3))))
                             for k in range(3))
            DH=lambda v: sum(norm(law,sub(v,projection(law,v,(k,))))
                             for k in range(3))
            t=F(1,8)
            require(t*t>=3*rho2 and 1-rho2-t>0, "positive cross budget")
            require(DW(f)>=DW(u)-t*norm(law,u)+(1-rho2-t)*DH(g),
                    "aggregate split")
            raw_packet={x:F(x[3]) for x in X}
            bound=(1+4*eta**2/(1-eta))**3-1
            require(norm(law,projection(law,raw_packet,coarse))
                    <=bound*norm(law,raw_packet), "packet dual contraction")
            checks += 2
    # If a complete product is in J, its projection cannot be small.
    law = {x:F(1,16) for x in X}
    f={x:F(x[0]) for x in X}
    require(norm(law,projection(law,f,(0,1,2)))==norm(law,f),
            "full-path observation adverse control")
    print(f"dense W: {checks} exact dependent-law checks, full-product adverse")


if __name__ == "__main__":
    geometry(12,4,2)
    geometry(16,4,3)
    finite_dependent_control()
