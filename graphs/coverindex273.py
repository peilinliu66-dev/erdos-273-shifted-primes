"""Structural exhaustion from the roots, without .open files or .log counts.
Integer/analytic verification of the individual inequalities is a separate step.
Run from graphs. Each row is read from an inequality certificate, not a proposal.
"""
import sys,gzip,json
from pathlib import Path
from collections import Counter
from bisect import bisect_left
from time import perf_counter
sys.path.insert(0,str(Path(__file__).resolve().parent))
import status273 as status
from math import gcd
from checkpolicy273 import S, B, check
from functools import cache

def segments():
    yield 'allfirst',0,3
    yield 'mixrt',4,6
    for n,d,e in [('waveA',7,8),('waveB',7,7),('waveB8',8,8),('waveC',7,7),
                  ('waveD',7,7),('pA',8,8),('pA9',9,9),('pC',7,7),('pD',7,7),
                  ('pH',6,6),('pH7',7,7),('mB',8,8),('mC8',8,8)]:
        yield n,d,e
    for part,seq in enumerate((status.a,status.b,status.c)):
        for src,n,d,end,lo,hi,*opt in seq:
            same=opt[1] if part and len(opt)>1 else (d==end)
            yield n,d+(not same),end

@cache
def starts():
    return [tuple(map(int,row.split()))for row in Path('../headchoices273.txt').read_text().splitlines()]

@cache
def choices(h,d):
    return sorted({t%d for t in range(144)if all(t%m!=a for a,m in zip(starts()[h],B))})

D=tuple(gcd(m,144)for m in S)
def offspring(h,p):
    d=D[len(p)]
    current=tuple(zip(B,starts()[h]))+tuple(zip(D,p))
    used=set()
    for a in choices(h,d):
        key=(a%2,*(gcd(a-z,m,d)for m,z in current if (a-z)%2==0))
        if key not in used:
            used.add(key)
            yield p+bytes((a,))

def loadrows():
    rows=[set()for _ in range(303)]
    count=Counter()
    files=set()
    for n,d,e in segments():
        for j in range(d,e+1):
            check((n,j)not in files,'duplicate job '+n)
            files.add((n,j))
            with gzip.open(status.store/f'{n}.{j}.cert.gz','rb')as f:
                cfg=json.loads(f.readline())
                check(cfg.get('d',j)==j,'wrong depth')
                mode=cfg.get('binary','front303')
                for line in f:
                    labels,sep,values=line.partition(b':')
                    a,*b=map(int,labels.split())
                    check(0<=a<303 and len(b)==j and sep and values.strip(),'row')
                    rows[a].add(bytes(b))
                    count[mode]+=1
    selected=set((status.store/'mixrt.skip').read_text().split())
    sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
    from select273 import domains
    domains(selected)
    for h,entry in enumerate(rows):
        if str(h)in selected:entry.add(b'')
        for s in (0,1):
            if f'{h}_10v{s}'in selected:entry.add(bytes([s]))
    direct=status.direct_keys(artifacts=False)
    for h,by in direct.items():
        for d,S0 in by.items():
            for k in S0:
                check(h==k[0]and len(k)==d,'direct key')
                rows[h].add(bytes(k[1:]))
    print('cert files',len(files),'row count',sum(count.values()),'by checker',dict(count),flush=True)
    return rows

def verify(h,entry):
    order=sorted(entry)
    hit=Counter()
    def first(p):
        if p in entry:
            hit[len(p)]+=1
            return None
        i=bisect_left(order,p)
        if len(p)==len(S)or i==len(order)or not order[i].startswith(p):return (h,*p)
        children=list(offspring(h,p))
        check(bool(children),'empty branching')
        for child in children:
            bad=first(child)
            if bad is not None:return bad
        return None
    return first(b''),hit

def run():
    t=perf_counter()
    check(len(starts())==303,'heads')
    rows=loadrows()
    opens={};leaves=Counter()
    for h,A in enumerate(rows):
        bad,used=verify(h,A)
        if bad is not None:opens[h]=bad
        else:leaves.update(used)
        rows[h]=None
    print('closed',303-len(opens),'first missing by head',opens)
    print('terminal prefixes in closed heads',sum(leaves.values()),dict(sorted(leaves.items())))
    print('seconds',round(perf_counter()-t,2))
    return opens
if __name__=='__main__':
    a=run()
    if '--complete'in sys.argv:check(not a,'unproved prefixes')

