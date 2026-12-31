"""Check the supplied rational response with exact sparse integer arithmetic.
No SciPy, floating point, or reconstruction algorithm is used.
"""
import itertools as it
import json,sys,re
from pathlib import Path
p=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("rational_response.json")
data=json.loads(p.read_text())
d=int(data["denominator"])
def require(ok,detail):
    if not ok: raise ValueError(detail)
require(d>0,"nonpositive denominator")
def move(x,i,s=1):
    y=list(x);y[i]+=s;return tuple(y)
I=[(x,j) for x in it.product(range(2,6),range(4),range(4),range(4)) for j in range(4)]
T={((x-1,y,z,t),0) for x,y,z,t in it.product(range(3,6),range(1,4),range(1,4),range(1,4))}
free=[e for e in I if e not in T]
values=list(map(int,data["numerators"]))
require(len(free)==len(values)==943,"wrong free-link count or vector length")
num=dict(zip(free,values)); e0=((1,0,0,0),1)
def signed_edges(p):
    x,a,b=p
    return ((x,a,1),(move(x,a),b,1),(move(x,b),a,-1),(x,b,-1))
def entry(p,e):
    return sum(s for x,i,s in signed_edges(p) if (x,i)==e)
def star(e):
    x,j=e
    for k in range(4):
        if k!=j:
            yield x,min(j,k),max(j,k)
            yield move(x,k,-1),min(j,k),max(j,k)
def curl(p):
    return sum(s*num.get((x,j),0) for x,j,s in signed_edges(p))
for e in free:
    residual=sum(entry(p,e)*(curl(p)-d*entry(p,e0)) for p in star(e))
    require(residual==0,("nonzero row residual",e,residual))
response=-num[((2,0,0,0),1)]-num[((2,1,0,0),1)]
require(response==int(data["response_numerator"]) and response!=0,"wrong or zero response")
# Exact simple rational lower control (a > 1/5).
require(5*response>d,"response does not exceed one fifth")
if len(sys.argv)>2:
    lean=Path(sys.argv[2]).read_text()
    for name,value in [("den",d),("response0",num[((2,0,0,0),1)]),("response1",num[((2,1,0,0),1)])]:
        m=re.search(r"^def "+name+r" : Int := (-?[0-9]+)$",lean,re.M)
        require(m is not None and int(m.group(1))==value,("Lean constant mismatch",name))
    print("Lean arithmetic constants match exact rational certificate")
print("943 exact sparse residual equations passed; rational response a>1/5")
print(f"a = {response}/{d}")
