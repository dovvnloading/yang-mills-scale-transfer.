"""Exact Q8 coordinate reconstruction and periodic buffered-field bookkeeping.

This is a deterministic finite test of the algebraic interface, not a
sample of SU(2) Wilson or a conditional mixing test.
"""
from itertools import product
from random import Random
from fractions import Fraction

def require(condition):
    if not condition:
        raise ValueError("canonical bridge fixture failed")


dirs = range(4)
one = (1, 0, 0, 0)
units = [tuple(s if j == k else 0 for j in dirs)
         for k in dirs for s in (-1, 1)]


def mul(a, b):
    r, i, j, k = a
    x, y, z, w = b
    return (r*x-i*y-j*z-k*w, r*y+i*x+j*w-k*z,
            r*z-i*w+j*x+k*y, r*w+i*z-j*y+k*x)


def inv(a):
    return (a[0], -a[1], -a[2], -a[3])


def step(x, d, N):
    return tuple((v+int(j == d)) % N for j, v in enumerate(x))


def anchor(x):
    return tuple(v-v % 2 for v in x)


def kind(x, d):
    if x[d] % 2 == 0 and all(x[j] % 2 == 0 for j in range(d+1, 4)):
        return "tree"
    if x[d] % 2 == 1 and all(x[j] % 2 == 0 for j in dirs if j != d):
        return "pivot"
    return "free"


def extract(U, sites, N):
    T, V, z = {}, {}, {}
    for x in sites:
        a = anchor(x)
        t = one
        for d in dirs:
            if x[d] % 2:
                t = mul(t, U[a, d])
                a = step(a, d, N)
        T[x] = t
    for x in sites:
        for d in dirs:
            v = mul(mul(T[x], U[x, d]), inv(T[step(x, d, N)]))
            k = kind(x, d)
            if k == "tree":
                require(v == one)
            elif k == "pivot":
                a = anchor(x)
                require(v == mul(U[a, d], U[step(a, d, N), d]))
                V[a, d] = v
            else:
                z[x, d] = v
    return T, V, z


def restore(e, T, V, z, N):
    x, d = e
    k = kind(x, d)
    v = one if k == "tree" else V[anchor(x), d] if k == "pivot" else z[e]
    return mul(mul(inv(T[x]), v), T[step(x, d, N)])


def exercise(N):
    rng = Random(411 + N)
    sites = list(product(range(N), repeat=4))
    U = {(x, d): rng.choice(units) for x in sites for d in dirs}
    T, V, z = extract(U, sites, N)
    require(len(V) == 4*(N//2)**4 and len(z) == 45*(N//2)**4)
    require(all(restore(e, T, V, z, N) == u for e, u in U.items()))
    # Independent nonanchor gauge translations leave all (V,z) unchanged.
    H = {x: one if x == anchor(x) else rng.choice(units) for x in sites}
    Ug = {(x, d): mul(mul(H[x], u), inv(H[step(x, d, N)]))
          for (x, d), u in U.items()}
    Tg, Vg, zg = extract(Ug, sites, N)
    require(Vg == V and zg == z)
    require(all(Tg[x] == mul(T[x], inv(H[x])) for x in sites))
    L = N//2
    cases = outside_checks = 0
    # Mixed near-seam origins; all 16 phases; valid physical cubes.
    y = (L-1, 0, L-1, 1)
    for n, r in ((1, 1), (2, 1), (2, 2), (3, 1)):
        width = 2*n+2*r
        if width >= N:
            continue
        inner = {tuple((2*(q+i)) % N for q, i in zip(y, a))
                 for a in product(range(n), repeat=4)}
        G = {e: v for e, v in V.items() if e[0] not in inner}
        for w in product((0, 1), repeat=4):
            x0 = tuple((2*q-p-r) % N for q, p in zip(y, w))
            inside = lambda x: all((a-b) % N < width for a, b in zip(x, x0))
            require(all(inside(x) for x in sites if anchor(x) in inner))
            F = {e: u for e, u in U.items() if not inside(e[0])}
            Zout = {e: v for e, v in z.items() if not inside(e[0])}
            # F reconstructed from just (G,Zout,T); importantly full V
            # and near z aren't available to restore().
            require(all(restore(e, T, G, Zout, N) == u for e, u in F.items()))
            # Converse recovery uses only F and T, not near physical links.
            require(all(mul(mul(T[x], F[x, d]), inv(T[step(x, d, N)])) == v
                       for (x, d), v in Zout.items()))
            # Without T, canonical coarse/free fields are unchanged under H,
            # but physical far links can change. This rules out the naive identity.
            require(any(Ug[e] != u for e, u in F.items()))
            outside_checks += len(F)
            cases += 1
    print(f"N={N}: {len(U)} exact reconstructed links; {cases} buffered cases; "
          f"{outside_checks} exterior link reconstructions")
    return cases, outside_checks


def rare_sector_control():
    # Good sector: independent fair bits. Bad sector: two equal fair bits.
    # Single-coordinate heat bath: good variance / form = 1, bad form = 0.
    # A test localized on the bad sector keeps variance 1 at any rarity.
    for p in (Fraction(1, 2), Fraction(1, 100), Fraction(1, 10**6)):
        # f=(2a-1) * 1_bad (using unnormalized localized test)
        law = [(0, a, b, (1-p)/4) for a, b in product((0, 1), repeat=2)]
        law += [(1, a, a, p/2) for a in (0, 1)]
        vals = [((2*a-1)*v, mass) for v, a, b, mass in law]
        require(sum(t*m for t, m in vals) == 0)
        require(sum(t*t*m for t, m in vals) == p)
        for kept in (1, 2):
            groups = {}
            for row, (t, mass) in zip(law, vals):
                groups.setdefault((row[0], row[kept]), []).append((t, mass))
            require(all(len({t for t, _ in g}) == 1 for g in groups.values()))
        print(f"rare sector p={p}: normalized variance=1, cube form=0 "
              "(abstract negative control; not Wilson)")


if __name__ == "__main__":
    results = [exercise(N) for N in (6, 8, 10)]
    print("total cases, exterior links:", tuple(map(sum, zip(*results))))
    rare_sector_control()
