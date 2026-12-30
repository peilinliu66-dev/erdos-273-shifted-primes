import gzip,json
from functools import cache
from math import gcd
from collections import defaultdict
from status273 import store as base
@cache
def points(key):
    from checkpolicy273 import points as original
    return {(t-key[1])%144:tuple(v)for t,v in original(key,partial=True)}
@cache
def perm(code,col,s):
    assert len(col)==9 and sorted(col)==list(range(9)) and 0<=code<128
    row=tuple(x^(code&1)^(((code>>(1+(x&1)))&1)<<1)^(((code>>(3+x%4))&1)<<2)for x in range(8))
    assert sorted(row)==list(range(8))
    for p,v in ((2,row),(3,col)):
        for u in range(len(v)):
            for w in range(u):
                assert gcd(u-w,len(v))==gcd(v[u]-v[w],len(v))
    # 81 is 1 mod 16 and 0 mod 9. 64 is 0 mod 16 and 1 mod 9.
    return tuple((81*(2*row[t//2%8]+s)+64*col[t%9])%144 for t in range(144))
def verify(a,b,m):
    assert a[0]==b[0] and len(a)==len(b) and a!=b and len(m)==20
    p=points(a);q=points(b)
    h=[perm(m[i*10],m[i*10+1:i*10+10],i)for i in range(2)]
    v={h[t%2][t]:r for t,r in p.items()}
    assert len(v)==len(p) and q.keys()<=v.keys()
    assert all(all(u>=s for u,s in zip(v[t],z))for t,z in q.items())
    return sum(map(sum,v.values()))>sum(map(sum,q.values()))
@cache
def byhead(name='front33'):
    with gzip.open(base/(name+'.moves.gz'),'rt',encoding='ascii')as stream:ans=json.load(stream)
    groups=defaultdict(dict)
    for a,b,m in ans:groups[a[0]][tuple(a)]=tuple(b)
    return groups
def extra(out,extensions):
    for k,rules in byhead().items():
        if k not in out:continue
        d=len(next(iter(rules)))
        known=out[k]
        left=extensions(known,d-1)
        settled=set()
        for b in set(rules.values()):
            if any(b[:j]in S for j,S in known.items()if j<=d) or next(left(b,d-1),None)is None:settled.add(b)
        if settled:known.setdefault(d,set()).update(a for a,b in rules.items()if b in settled)
