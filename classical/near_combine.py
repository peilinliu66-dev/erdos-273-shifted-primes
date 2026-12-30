# Combine direct 96-cell output files on disjoint prime intervals.
from pathlib import Path
from itertools import product
import argparse
def combine(paths,out):
    keys=list(product(range(1,5),range(3),range(2),range(2),range(2)))
    sums={c:0 for c in keys};error=0
    for path in paths:
        rows=[tuple(map(int,s.split())) for s in Path(path).read_text().splitlines()]
        assert rows[0][0]==10**16 and [r[:5] for r in rows[1:]]==keys
        error+=rows[0][-1]
        for r in rows[1:]:
            assert r[5]>=r[6]>=0
            sums[r[:5]]+=r[5]-r[6]
    with Path(out).open('w',encoding='ascii') as f:
        print(10**16,5003,1155,0,error,file=f)
        for c in keys:print(*c,sums[c],0,file=f)
    print('common',error,'sum',sum(sums.values()),'total',sum(sums.values())+error,'at scale',10**16)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('out');p.add_argument('inputs',nargs='+')
    opt=p.parse_args();combine(opt.inputs,opt.out)
