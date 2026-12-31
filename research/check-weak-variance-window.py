"""Independent finite checks of open-box triangular pivots and site reflections.
Not a simulation of the Wilson law or a proof of the conditional identities.
"""
from itertools import product

def shift(x,j,inc=1):
    p=list(x); p[j]+=inc; return tuple(p)

def tree(e):
    x,j=e
    return all(x[i]==0 for i in range(j))

def verify_open(n,d):
    tree_count=0
    pivots=set()
    for x in product(range(n),repeat=d):
        # Every nonorigin vertex has a unique incoming tree edge.
        if any(x):
            parents=[j for j in range(d) if x[j]>0 and tree((shift(x,j,-1),j))]
            assert parents==[next(i for i,v in enumerate(x) if v>0)]
        for j in range(d):
            if x[j]==n-1: continue
            if tree((x,j)):
                tree_count+=1
                continue
            i=next(i for i in range(j) if x[i]>0)
            p=shift(x,i,-1)
            assert tree((p,i)) and tree((shift(p,j),i))
            parent=(p,j)
            assert sum(p[:j])+1==sum(x[:j])
            assert x[j]<n-1 and p[i]<n-1
            key=(p,i,j)
            assert key not in pivots
            pivots.add(key)
    v=n**d
    assert tree_count==v-1
    assert len(pivots)==d*(n-1)*n**(d-1)-(v-1)
    assert d*v-(v-1)-len(pivots)==d*n**(d-1)
    return len(pivots)

def verify_array(n):
    # Explicit reflection of lower corners of oriented (0,1) plaquettes.
    array={(0,0,1,1)}
    for j in range(4):
        w=2
        while w<n:
            assert all(0<=p[j]<=w-(j<2) for p in array)
            assert all(0<p[j]<w for p in array) if j>=2 else True
            reflected={shift(p,j,(2*w-2*p[j]-(j<2))) for p in array}
            assert array.isdisjoint(reflected)
            array |= reflected
            w*=2
    assert len(array)==(n//2)**4
    assert len({tuple(x//2 for x in p) for p in array})==len(array)
    assert all(all(0<=x<n for x in p) for p in array)
    return len(array)

if __name__=='__main__':
    for d in (2,3,4):
        for n in (2,4,8,16):
            print("open pivots",d,n,verify_open(n,d))
    for n in (4,8,16,32):
        print("reflected sources",n,verify_array(n))
