"""Explicit transports between residual boxes of the same depth. Never settle a row until its target is proved."""
import gzip,json,sys
from functools import cache
from pathlib import Path
from math import gcd
from collections import defaultdict
base=Path('D:/JSP273_tmp_20261229/graphs')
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
def build(name):
    rows=[tuple(map(int,s.split()))for s in (base/(name+'.rows')).read_text().splitlines()]
    ans=[];strict=0
    for s in (base/(name+'.maps')).read_text().splitlines():
        i,j,*m=map(int,s.split())
        assert 0<=i<len(rows)and 0<=j<len(rows)
        a,b=rows[i],rows[j]
        strict+=verify(a,b,tuple(m))
        ans.append((a,b,m))
    assert len(set(a for a,b,m in ans))==len(ans)
    assert not set(a for a,b,m in ans)&set(b for a,b,m in ans)
    dest=base/(name+'.moves.gz')
    with gzip.open(dest,'wt',encoding='ascii')as stream:json.dump(ans,stream,separators=(',',':'))
    print(name,'checked',len(ans),'strict',strict,'representatives',len(set(y for x,y,m in ans)),flush=True)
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
def representatives(rows,k):
    omit=byhead().get(k)
    if not omit:return rows
    d=len(next(iter(omit)))
    return [row for row in rows if row[:d]not in omit]
if __name__=='__main__':
    build(sys.argv[1] if len(sys.argv)>1 else 'front33')

