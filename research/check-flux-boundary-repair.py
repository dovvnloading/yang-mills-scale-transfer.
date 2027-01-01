"""Exact word and tail-cube geometry controls for the flux obstruction.

The action and conditional probability inequalities in the companion note
are analytic arguments, not certified by these finite checks.
"""
from itertools import product, combinations
from fractions import Fraction as F

def require(ok, msg):
    if not ok:
        raise RuntimeError(msg)

def shift(x, d, k=1):
    z=list(x);z[d]+=k;return tuple(z)

def rect(x,y,w,h):
    out=[]
    for d,k,n in ((0,1,w),(1,1,h),(0,-1,w),(1,-1,h)):
        for _ in range(n):
            if k==1:out.append(((x,y),d,k))
            if d==0:x+=k
            else:y+=k
            if k==-1:out.append(((x,y),d,k))
    return out

def inv(w):
    return [(x,d,-k) for x,d,k in reversed(w)]

def reduce(w):
    out=[]
    for x,d,k in w:
        if out and out[-1]==(x,d,-k):
            out.pop()
        else:out.append((x,d,k))
    return out

def path(x,y,d,n):
    return [((x+i*(d==0),y+i*(d==1)),d,1) for i in range(n)]

def partition(m,phase):
    # Lifted square [-1,m]. The first even global anchor is 0 or 1;
    # require both endpoints lie among the updated tails.
    pos=-1;out=[]
    while pos<m:
        w=2 if pos>=0 and (pos+phase)%2==0 and pos+2<=m-1 else 1
        out.append((pos,w));pos+=w
    return out

def words():
    cases=tiles=0
    for m in range(4,29):
        for px,py in product((0,1),repeat=2):
            xs=partition(m,px);ys=partition(m,py)
            whole=[]
            cells=set();tiles_here=0
            for y,h in ys:
                row=[]
                for x,w in xs:
                    faces={(i,j) for i in range(x,x+w) for j in range(y,y+h)}
                    require(not (faces&cells),'overlapping tile faces')
                    cells.update(faces)
                    if w==h==2:
                        require((x+px)%2==0 and (y+py)%2==0 and 0<=x<=m-3 and 0<=y<=m-3,'coarse grid ownership')
                        tile=rect(x,y,w,h);tiles_here+=1
                    else:
                        tile=[]
                        # Independently assemble the remaining unit faces.
                        for j in range(y,y+h):
                            sub=[]
                            for i in range(x,x+w):
                                p=path(x,j,0,i-x)
                                sub=reduce(p+rect(i,j,1,1)+inv(p)+sub)
                            p=path(x,y,1,j-y)
                            tile=reduce(tile+p+sub+inv(p))
                        require(tile==rect(x,y,w,h),'strip face cancellation')
                    p=path(-1,y,0,x+1)
                    row=reduce(p+tile+inv(p)+row)
                p=path(-1,-1,1,y+1)
                whole=reduce(whole+p+row+inv(p))
            require(whole==rect(-1,-1,m+1,m+1),'nonabelian outer word')
            require(len(cells)==(m+1)**2,'square partition area')
            require(tiles_here>0,'vacuous tile count')
            cases+=1;tiles+=tiles_here
    wrong=reduce(rect(0,0,1,1)+rect(1,0,1,1))
    require(wrong!=rect(0,0,2,1),'missing-conjugator negative control')
    print('flux boundary free words:',cases,'mixed rectangle tilings;',tiles,'coarse face tiles; missing-conjugator rejection')

def faces(x,d,e):
    return ((x,d),(shift(x,d),e),(shift(x,e),d),(x,e))

def geom():
    total=full=boundary=planes=coarse=0
    for m in (4,5,8,9,12):
        for phase in (0,1):
            # Relative coordinates; wrap a lifted cube through the torus seam.
            N=2*m+8;offset=(N-2+phase,)*4
            def actual(x):return tuple((a+b)%N for a,b in zip(x,offset))
            def updated(edge):
                z,d=edge
                return all((a-b)%N<m for a,b in zip(z,offset))
            def lift(edge):
                x,d=edge
                return actual(x),d
            for d,e in combinations(range(4),2):
                # Directly enumerate possible adjacent bases and classify
                # all four raw edges, rather than assuming a slab count.
                a=b=c=0
                ranges=[range(-1,m) if k in (d,e) else range(m) for k in range(4)]
                for x in product(*ranges):
                    k=sum(updated(lift(edge)) for edge in faces(x,d,e))
                    if k:a+=1
                    if k==4:b+=1
                    if 0<k<4:c+=1
                    if k and (d,e)==(0,1):
                        require(-1<=x[0]<m and -1<=x[1]<m,'affected 12 face outside square')
                require(a==m**4+2*m**3,'affected face count')
                require(b==m*m*(m-1)**2,'fully updated count')
                require(c==4*m**3-m*m,'surface count')
                total+=a;full+=b;boundary+=c
            for z,t in product(range(m),repeat=2):
                for x,d,k in rect(-1,-1,m+1,m+1):
                    edge=((x[0],x[1],z,t),d)
                    require(not updated(lift(edge)),'pinned loop has updated raw link')
                    planes+=1
                # The naive interior boundary is NOT fixed.
                require(any(updated(lift(((x[0],x[1],z,t),d))) for x,d,k in rect(0,0,m-1,m-1)),
                        'inner-perimeter negative control')
            options=[range(phase,m-2,2),range(phase,m-2,2),range(phase,m,2),range(phase,m,2)]
            tcount=0
            for x in product(*options):
                # Offset parity equals phase. All four anchors are even globally.
                require(all(v%2==0 for v in actual(x)),'wrong actual anchor parity')
                for xy,d,k in rect(x[0],x[1],2,2):
                    require(updated(lift(((xy[0],xy[1],x[2],x[3]),d))),'coarse witness depends on exterior')
                tcount+=1
            if m>=8:
                require(tcount*256>=m**4,'tile density lower count')
            coarse+=tcount
    print('flux boundary geometry:',total,'affected faces;',full,'fully updated;',boundary,'mixed faces;',planes,'fixed perimeter edges;',coarse,'coarse tiles including seams; interior-perimeter rejection')

def algebra():
    # Rational checks of the constants and the two tile cost cases,
    # for exact deviations and nonnegative triangle deficits.
    theta=F(1,20);target=theta**2/80;count=0
    for v in product(range(9),repeat=4):
        a=[theta*F(i,2) for i in v];s=sum(a)
        for k in (0,1,2,6,7,8):
            z=k*theta
            if z>s:continue
            cost=theta*(s-z)/2+sum((t-theta)**2 for t in a)/20
            require(cost>=target,'tile surplus coefficient')
            count+=1
    require(F(1,5)-F(1,8)>=F(1,20),'large-angle tangent comparison')
    require(400*8*256==819200,'density exponent denominator')
    # Exact wrap control: q=i, area 4, q^4=1, boundary angle zero.
    # Thus the unwrapped angle M² theta cannot be substituted outside the regime.
    q=1j;require(q**4==1,'wrapped boundary negative control')
    print('flux surplus:',count,'exact rational angle-deficit controls; wrapped-angle rejection')

def dense_cover():
    rows=cases=0
    for b,n in ((4,2),(4,3),(6,3),(6,5),(8,7)):
        N=4*(2*n+b+2)
        for o in product((0,N//2-1),repeat=4):
            raw_origin=tuple(2*v for v in o)
            for idx in product(range(2*n//b),repeat=4):
                start=tuple((u+b*i)%N for u,i in zip(raw_origin,idx))
                for dx in product(range(b),repeat=4):
                    x=tuple((u+v)%N for u,v in zip(start,dx))
                    for d in range(4):
                        # Any retained raw path with this tail belongs to
                        # the coarse cell floor(x/2); no exterior path can.
                        # Non-path raw links cannot carry the exterior either.
                        y=tuple(v//2 for v in x)
                        require(all((v-u)%(N//2)<n for v,u in zip(y,o)),
                                'coarse exterior owns raw repair coordinate')
                        rows+=1
                cases+=1
        require(F(1)+F(b,2*n)<=2,'fine overlap ratio')
        require((1+F(b//2+1,n))**4<=81,'coarse overlap ratio')
    print('dense-sector cover:',cases,'packed raw repair cubes;',rows,'coarse exterior nonownership rows; overlap constants')

if __name__=='__main__':
    words();geom();algebra();dense_cover()
