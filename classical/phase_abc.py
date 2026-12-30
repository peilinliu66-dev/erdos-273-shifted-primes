# Reconstruct lower prices on A B C without repeating the direct screens.
from pathlib import Path
from fractions import Fraction
from phase_price import C,S,cell,ab,smooth,rows,ceildiv,htotal
import numpy as np
F=2**58
CUTOFF=[2000000,760000,235000]
def lower(k):
    j="ABC".index(k)
    L,R,count,A,*res=rows("phase_abc.txt")[j]
    assert len(res)==1155 and 0<A==sum(res)<2**60 and min(res)>=0
    header,*data=rows(f"upper{k}Mask.txt")
    assert header==[S,L,R,1,0] and [tuple(a[:5])for a in data]==C*4
    log=Path(f"upper{k}Mask.log").read_text().splitlines()
    assert log[-3].startswith("Rows %d / %d "%(count,count))
    assert log[-2].startswith("mass=")
    approx=Fraction(log[-2].split()[0].split("=")[1])
    # Printed with setprecision(11), at least 100 times the max decimal ulp as margin.
    b=F*(approx-Fraction(1,10**9))
    B=b.numerator//b.denominator
    assert 0<B<A and A-B<F//10**6
    grid=np.arange(1155,dtype=np.int64)
    test=(np.gcd(grid[:,None]*grid[None,:]+1,1155)==1).astype(np.int64)
    beta=(test@np.array(res,dtype=np.int64)).tolist()
    x,d,steps=smooth(10**12)
    xs=x.tolist()
    z=[beta[t%1155]for t in xs]
    edges=[(i,m) for a,b in steps for i,m in zip(a.tolist(),b.tolist())]
    for i,m in edges:z[i]+=z[m]
    best=[a if t<=CUTOFF[j] else 0 for a,t in zip(z,xs)]
    for i,m in edges:
        if best[i]<best[m]:best[i]=best[m]
    gap=[a-b for a,b in zip(z,best)]
    assert min(gap)>=0
    ids={c:i for i,c in enumerate(C)}
    loss=[0]*384
    for m in range(4):
        n=[0]*96;g=[0]*96;h=[0]*96
        for t,dd,v in zip(xs,d.tolist(),gap):
            num=F*16*ab(t,m)
            if not num:continue
            ix=ids[cell(t)]
            n[ix]+=num//(462*t)*dd
            g[ix]+=ceildiv(num,462*t)*v
            h[ix]+=dd
        for i,r in enumerate(C):
            t=ceildiv(htotal(r,m),4)
            assert t>=n[i]
            missing=A*t-B*n[i]+A*h[i]+g[i]
            loss[i+96*m]=1+ceildiv(S*(F+missing),F*F)
    vals=[max(0,r[5]-v) for r,v in zip(data,loss)]
    with Path(f"upper{k}MaskLower.txt").open("w")as f:
        print(*header,file=f)
        for c,v in zip(C*4,vals):print(*c,v,0,file=f)
    print(k,A,B,"lower",sum(vals),"upper",sum(r[5] for r in data),"positive",sum(v>0 for v in vals))
if __name__=="__main__":
    import sys
    for k in sys.argv[1:]:lower(k)
