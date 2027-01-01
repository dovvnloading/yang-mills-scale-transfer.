"""Check the research obligation ledger's metadata, not mathematical truth."""
from pathlib import Path
import hashlib,json,re,sys
ROOT=Path(__file__).resolve().parents[1]

def require(ok,msg):
    if not ok:raise ValueError(msg)

def check(root):
    data=json.loads((root/'research/proof-obligations.json').read_text())
    require(data.get('version')==1,'ledger version')
    states={'open','analytic_candidate','refuted','closed'}
    require(set(data.get('states',[]))==states,'ledger states')
    rows=data['obligations']; nodes={r['id']:r for r in rows}
    require(len(nodes)==len(rows),'duplicate proof obligation')
    require(data['active'] in nodes and nodes[data['active']]['state']=='open','active obligation must be open')
    require(data['root'] in nodes,'proof root missing')
    for key,r in nodes.items():
        require(re.fullmatch(r'[A-Z][A-Z0-9-]*',key),'invalid obligation id')
        require(r['state'] in states and r['kind'] in ('proof','infrastructure'),'invalid state or kind for '+key)
        for k in ('title','statement','stop_condition'):
            require(isinstance(r.get(k),str) and len(r[k].strip())>=10,'missing '+k+' for '+key)
        deps=r['depends_on']
        require(isinstance(deps,list) and len(set(deps))==len(deps) and all(x in nodes for x in deps),'invalid dependencies for '+key)
        for f in r['evidence']:
            p=Path(f);require(not p.is_absolute() and '..' not in p.parts and (root/p).is_file(),'missing evidence '+f)
        if r['state']=='closed':
            require(all(nodes[x]['state']=='closed' for x in deps),'closed obligation has unresolved prerequisites: '+key)
            proof=r.get('closure',{})
            require(isinstance(proof.get('review'),str) and len(proof['review'])>=20,'closed obligation needs semantic review')
            require(isinstance(proof.get('gate_run'),str) and proof['gate_run'].startswith('https://github.com/'),'closed obligation needs gate evidence')
            file=proof.get('file','');p=Path(file)
            require(not p.is_absolute() and '..' not in p.parts and (root/p).is_file(),'closed obligation needs pinned artifact')
            require(hashlib.sha256((root/p).read_bytes()).hexdigest()==proof.get('sha256'),'stale closed artifact hash')
            if r['kind']=='proof':
                require(p.suffix=='.lean' and p.parts[0]=='YangMillsScaleTransfer','proof closure needs checked Lean source')
                require(isinstance(proof.get('declaration'),str) and proof['declaration'] in (root/p).read_text(),'proof closure needs reviewed declaration')
            # Reference and digest checks cannot establish that a
            # declaration proves the intended statement, nor verify CI.
        elif r['state']=='refuted':
            require(bool(r.get('obstruction')),'refutation needs a concrete obstruction')
    visiting=set();done=set()
    def visit(x):
        require(x not in visiting,'cycle in proof program')
        if x in done:return
        visiting.add(x)
        for y in nodes[x]['depends_on']:visit(y)
        visiting.remove(x);done.add(x)
    visit(data['root'])
    require(done==set(nodes),'orphan obligation outside physical target')
    print(f"Proof program metadata: {len(nodes)} obligations; active {data['active']}; {sum(r['state']=='closed' for r in rows)} marked closed (not mathematical certification)")

if __name__=='__main__':
    try:check(ROOT)
    except (ValueError,KeyError,TypeError,IndexError) as exc:
        print(f"Proof program rejected: {exc}",file=sys.stderr);raise SystemExit(1)
