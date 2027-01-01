#!/usr/bin/env python3
"""Disposable tests of the structural admission guard, not mathematical novelty."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

GUARD=Path(__file__).with_name("check_research_admission.py").resolve()


def run(repo,*args):
    return subprocess.check_output(["git",*args],cwd=repo,text=True).strip()


def check(repo,base,expected,fragment=""):
    result=subprocess.run([sys.executable,str(GUARD),"--root",str(repo),"--base",base],
                          text=True,capture_output=True)
    if (result.returncode==0)!=expected or fragment not in result.stdout+result.stderr:
        raise RuntimeError(f"unexpected result {result.returncode}: {result.stdout} {result.stderr}")


def main():
    with TemporaryDirectory() as tmp:
        p=Path(tmp)
        run(p,"init","-q");run(p,"config","user.name","Admission test")
        run(p,"config","user.email","fixture@example.invalid")
        (p/"README.md").write_text("baseline")
        (p/"research/admissions").mkdir(parents=True)
        run(p,"add",".");run(p,"commit","-qm","baseline")
        base=run(p,"rev-parse","HEAD")
        check(p,base,True)
        target=p/"research/result.md";target.write_text("candidate mathematical result")
        run(p,"add",".")
        check(p,base,False,"needs exactly one fresh")
        record={"id":"fixture","status":"review_ready","kind":"new_estimate",
                "paths":["research/result.md"],
                "artifact_sha256":{"research/result.md":hashlib.sha256(target.read_bytes()).hexdigest()},
                "target":"Synthetic proposed theorem with exact hypotheses.",
                "existing_repo_check":"Synthetic comparison of existing results and boundary.",
                "prior_art":[{"url":"https://example.invalid/paper1","locator":"Fixture first theorem and version","known":"Synthetic established result for comparison.","delta":"Synthetic distinct conclusion and scope."},
                             {"url":"https://example.invalid/paper2","locator":"Fixture second theorem and version","known":"Synthetic established result for comparison.","delta":"Synthetic distinct conclusion and scope."}],
                "advance":"Synthetic live obligation advanced here.",
                "falsification":"Synthetic adverse boundary and counterexample.",
                "validation":"Synthetic validation with explicit evidence boundary.",
                "limitations":"Synthetic remaining mathematical hypotheses."}
        path=p/"research/admissions/fixture.json"
        def save():
            path.write_text(json.dumps(record))
            run(p,"add",".")
        save();check(p,base,True,"1 changed mathematical artifacts")
        record["status"]="proposal";save();check(p,base,False,"review_ready")
        record["status"]="review_ready";record["prior_art"].pop()
        save();check(p,base,False,"at least two primary")
        record["prior_art"].append({"url":"https://example.invalid/paper3","locator":"Third fixture statement and version","known":"Synthetic established result for comparison.","delta":"Synthetic distinct conclusion and scope."})
        save();check(p,base,True)
        target.write_text("modified result without updated digest")
        run(p,"add",".");check(p,base,False,"digest differs")
        record["artifact_sha256"]["research/result.md"]=hashlib.sha256(target.read_bytes()).hexdigest()
        save();check(p,base,True)
        run(p,"commit","-qm","admitted fixture")
        new_base=run(p,"rev-parse","HEAD")
        target.write_text("changed later without fresh record")
        run(p,"add",".");check(p,new_base,False,"needs exactly one fresh")
        print("Research admission negative controls passed: missing record, proposal, missing source, wrong digest, stale record.")
if __name__=="__main__":
    main()
