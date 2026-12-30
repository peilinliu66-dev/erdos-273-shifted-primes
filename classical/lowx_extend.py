# Refine the W wheel on 10^10 < X <= 10^17. Positive correction only.
from pathlib import Path
import math,sys
import numpy as np
from near_price import Q,ceildiv,load
from mid_price import read
from near_cells import cell
from tail273 import smooth
from itertools import product

def lower(name):
    if name=="mid11":
        F,_,f,c,p=read(name+".bin")
        ar=np.maximum(0,f.astype(np.int64)-c.astype(np.int64))+p.astype(np.int64)
        grid=list(range(ar.shape[1]))
        R=10**14
    else:
        assert name in ["high32","high32far"]
        grid=load(name+".dat")[1]
        F=1<<58
        ar=np.fromfile(name+".full",dtype="<u8").reshape(480,len(grid))
        ar[:,-1]=0
        R=10**13
    x,d,steps=smooth(10**17)
    start=np.searchsorted(x,10**10+1)
    D=int(d.max())
    xs=x%1155
    upper=sum(ceildiv(int(v)*R,F) for v in ar.ravel())
    assert upper*(D+1)<2**63
    out=np.zeros(len(x)-start,np.int64)
    rem=d[start:]
    for z,h in zip((i for i in range(1,1155) if math.gcd(i,1155)==1),ar):
        keep=(np.gcd(1+z*xs,1155)==1).astype(np.int64)
        for a,b in steps:keep[a]+=keep[b]
        coeff=np.zeros(D+1,np.int64)
        for t,v in zip(grid,h):
            if t>=D:break
            coeff[t+1]=int(v)*R//F
        prices=np.cumsum(np.cumsum(coeff))
        out+=prices[rem]-prices[keep[start:]]
    assert min(out)>=0
    total=dict.fromkeys(product(range(1,5),range(3),range(2),range(2),range(2)),0)
    for xx,y in zip(x[start:].tolist(),out.tolist()):
        total[cell(xx)]+=16*Q*y//(77*R*xx)
    print(name,"weight",upper,"maxD",D,"saved",sum(total.values())/Q,flush=True)
    return total

def apply(src,dst,tables):
    head,*rows=[list(map(int,r.split())) for r in Path(src).read_text().splitlines()]
    assert head[0]==10**16 and len(rows)==96
    old={tuple(w[:5]):w[5] for w in rows}
    assert all(w[6]==0 for w in rows)
    assert all(list(t)==list(old) for t in tables)
    with Path(dst).open("w") as f:
        print(*head,file=f);v=head[4]
        for k,c in old.items():
            rebate=sum(t[k] for t in tables)*head[0]//Q
            val=max(0,c-rebate)
            v+=val;print(*k,val,0,file=f)
    print("upper",v,"common",head[4])
if __name__=="__main__":
    name=sys.argv[1]
    if name=="price":
        base=sys.argv[2]
        tables=[lower(c) for c in (("high32","high32far") if base=="high" else ("mid11",))]
        with Path(sys.argv[3]).open("w") as f:
            for k in tables[0]:print(*k,sum(t[k] for t in tables),file=f)
    elif name=="apply":
        src,dst,file=sys.argv[2:]
        table={tuple(t[:5]):t[5] for t in (list(map(int,z.split())) for z in Path(file).read_text().splitlines())}
        h=list(map(int,Path(src).read_text().splitlines()[0].split()))
        assert Path(file).stem==("wideXhigh" if h[1]==5003 else "wideXmid")
        apply(src,dst,[table])
    else:raise ValueError(name)
