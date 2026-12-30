import poolrun273 as mainrun
from poolrun273 import *
from collections import defaultdict
def singleton(d,order):
    m,k,old=lowtable(d,order)
    out=old.splitlines()[:k]
    G=defaultdict(Fraction)
    def add(g,h,t):
        need=h|maskq(g)
        if need.bit_count()>1:G[g,need,maskq(g)&~h]+=t
    for (g,h),t in pool().items():add(g,h,t)
    for g in [*S[d:],*M]:add(g,0,1)
    for (g,h,drop),v in sorted(G.items()):
        assert h&drop==drop
        v*=10**15
        out.append(f'{gcd(g,144)} {h} {v//1} {ceil(v)} {g+N*drop}')
    return len(out),k,'\n'.join(out)
@cache
def gt(d):
    return singleton(d,orders()[0])
mainrun.groups=gt
if __name__=='__main__':
    if '--program' not in sys.argv:sys.argv.extend(['--program','mix273'])
    if '--checker' not in sys.argv:sys.argv.extend(['--checker','mixcheck273'])
    mainrun.main()
