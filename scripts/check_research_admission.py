#!/usr/bin/env python3
"""Mechanical admission-record guard. It cannot judge novelty or correctness."""
import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys

KINDS={"new_estimate","obstruction","necessary_integration","validation_of_live_obligation"}
STATES={"proposal","review_ready"}
DOCS={"research/STATUS.md","research/PRIOR_ART.md","research/RESEARCH_POLICY.md","research/ROADMAP.md"}
TEXT_FIELDS=("target","existing_repo_check","advance","falsification","validation","limitations")
SOURCE_FIELDS=("locator","known","delta")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def safe_path(p):
    return (isinstance(p,str) and p and not p.startswith("/") and
            "\\" not in p and not any(c in p for c in "*?[]") and
            all(bit not in ("",".","..") for bit in p.split("/")))


def admission_path(p):
    return p.startswith("research/admissions/") and p.endswith(".json")


def sensitive(p):
    if p in DOCS or p.startswith("research/admissions/"):
        return False
    return (p=="YangMillsScaleTransfer.lean" or
            p.startswith("YangMillsScaleTransfer/") or p.startswith("research/"))


def substantive(value):
    return isinstance(value,str) and len(value.strip())>=20


def load_records(root):
    records={}
    directory=root/"research/admissions"
    for path in sorted(directory.glob("*.json")):
        rel=path.relative_to(root).as_posix()
        d=json.loads(path.read_text(encoding="utf-8"))
        require(isinstance(d,dict),f"{rel}: expected object")
        require(d.get("id")==path.stem and re.fullmatch(r"[a-z0-9][a-z0-9-]*",path.stem),
                f"{rel}: invalid id")
        require(d.get("kind") in KINDS,f"{rel}: invalid kind")
        require(d.get("status") in STATES,f"{rel}: invalid status")
        for field in TEXT_FIELDS:
            require(substantive(d.get(field)),f"{rel}: missing substantive {field}")
        paths=d.get("paths")
        require(isinstance(paths,list) and paths and all(safe_path(p) and sensitive(p) for p in paths),
                f"{rel}: paths must name exact mathematical artifacts")
        require(len(set(paths))==len(paths),f"{rel}: duplicate artifact")
        sources=d.get("prior_art")
        require(isinstance(sources,list) and len(sources)>=2,f"{rel}: at least two primary source entries")
        urls=set()
        for source in sources:
            require(isinstance(source,dict) and isinstance(source.get("url"),str) and
                    source["url"].startswith("https://"),f"{rel}: source URL required")
            urls.add(source["url"])
            for field in SOURCE_FIELDS:
                require(substantive(source.get(field)),f"{rel}: missing source {field}")
        require(len(urls)>=2,f"{rel}: cite distinct primary sources")
        digests=d.get("artifact_sha256")
        require(isinstance(digests,dict),f"{rel}: artifact_sha256 must be an object")
        if d["status"]=="review_ready":
            require(set(digests)==set(paths),f"{rel}: digests must cover paths")
            for value in digests.values():
                require(isinstance(value,str) and (value=="deleted" or
                    re.fullmatch(r"[0-9a-f]{64}",value)),f"{rel}: invalid digest")
        records[rel]=d
    return records


def changed_paths(root,base):
    result=subprocess.check_output(["git","diff","--name-only","-z","--no-renames",base,"--"],
                                   cwd=root)
    return set(result.decode("utf-8").strip("\0").split("\0"))- {""}


def check(root,base=None):
    records=load_records(root)
    print(f"Admission records structurally checked: {len(records)}")
    if base is None:
        return
    changed=changed_paths(root,base)
    targets=sorted(p for p in changed if sensitive(p))
    # An unchanged historical record cannot admit a new edit.
    fresh=[(p,d) for p,d in records.items() if p in changed]
    for p in targets:
        eligible=[(n,d) for n,d in fresh if p in d["paths"] and d["status"]=="review_ready"]
        require(len(eligible)==1,f"{p}: needs exactly one fresh review_ready admission record")
        n,d=eligible[0]
        path=root/PurePosixPath(p)
        actual=hashlib.sha256(path.read_bytes()).hexdigest() if path.is_file() else "deleted"
        require(d["artifact_sha256"][p]==actual,f"{p}: digest differs from admission {n}")
    print(f"Admission coverage checked: {len(targets)} changed mathematical artifacts")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[1])
    parser.add_argument("--base",help="PR base commit (build also checks staged changes)")
    args=parser.parse_args()
    try:
        check(args.root,args.base)
    except (ValueError,OSError,subprocess.CalledProcessError) as exc:
        print(f"Research admission rejected: {exc}",file=sys.stderr)
        return 1
    return 0


if __name__=="__main__":
    raise SystemExit(main())
