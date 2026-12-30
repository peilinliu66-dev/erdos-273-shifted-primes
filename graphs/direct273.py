"""Replay the maximal direct prefix subtrees by one rational evaluator.
The two pinned families have their own domain check in pincover273.
"""
from pathlib import Path
import json,sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from status273 import direct,pin_groups
from checkgrove273 import flatseq,check

def frontier():
    pinned=[tuple(json.loads(Path(n+'.pin').read_text())[0])for n in pin_groups]
    keep={}
    for name in direct:
        doc=json.loads(Path(name+'.json').read_text())
        check(len(doc)==8 and doc[1]==[],'unrestricted direct certificate')
        keep[name]=tuple(doc[0])
    for name,p in keep.items():
        if any(p[:len(k)]==k for k in pinned):continue
        if any(len(k)<len(p)and p[:len(k)]==k for k in keep.values()):continue
        yield name

def run():
    names=list(frontier())
    docs=[json.loads(Path(n+'.json').read_text())for n in names]
    results=list(flatseq(docs,'aq96',51))
    check(len(results)==len(names),'prefix count')
    missing=[]
    for n,(z,g,ok) in zip(names,results):
        print(n,z,ok,flush=True)
        if not ok:missing.append(n)
    check(not missing,('direct inequalities',missing))
    print('unrestricted prefix subtrees',len(names),'max',max(z for z,_,ok in results))
if __name__=='__main__':run()

