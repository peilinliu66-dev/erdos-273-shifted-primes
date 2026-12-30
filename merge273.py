"""Combine disjoint upper bounds for the 96 reference cells of Erdos 273.
Run with Python 3 from the directory holding block273.txt.
Output scale is 10^16. Only the final common column of the header is extra.
"""
from itertools import product
import argparse
from pathlib import Path
S=10**16
R=list(product(range(1,5),range(3),range(2),range(2),range(2)))
def cell(x):
    return (min(4,(x&-x).bit_length()-1),2 if x%9==0 else int(x%3==0),
            int(x%5==0),int(x%7==0),int(x%11==0))
def ceil(x,y):
    return -(-x//y)
def show(x):
    return f"{x//S}.{x%S:016d}"
def load(path):
    h,*r=[tuple(map(int,t.split())) for t in Path(path).read_text().splitlines() if t.strip()]
    assert [x[:5] for x in r]==R and h[0]>=S and h[4]>=0
    v=[ceil((x[5]-x[6])*S,h[0]) for x in r]
    assert min(v)>=0
    print(path,show(sum(v)), "common",show(ceil(h[4]*S,h[0])))
    return v,ceil(h[4]*S,h[0])
def save(path,lo,X,delta):
    assert len(X)==96 and min(X)>=0 and delta>=0
    with Path(path).open('w',encoding='ascii') as f:
        print(S,lo,1155,0,delta,file=f)
        for r,z in zip(R,X):print(*r,z,0,file=f)
    print(path,show(sum(X)), "common",show(delta),"total",show(sum(X)+delta))
def add(x,y):
    return [a+b for a,b in zip(x,y)]
def rebate(path):
    h,*rows=[tuple(map(int,t.split())) for t in Path(path).read_text().splitlines() if t.strip()]
    nx,steps,done,den=h
    assert nx==len(rows) and steps==done and den==2**58
    grid=[2]
    for p in (2,3,5,7,11):
        for x in grid:
            if p*x<=10**17:grid.append(p*x)
    grid.sort()
    assert grid[:nx]==[x for x,z in rows]
    assert all(z>=0 for x,z in rows)
    best=dict(rows)
    out=dict.fromkeys(R,0)
    # Take the maximum on each divisibility cone before applying the mass.
    U=10**30
    for x in grid:
        g=best.get(x,0)
        for p in (2,3,5,7,11):
            if x%p==0 and x//p in best:
                g=max(g,best[x//p])
        best[x]=g
        out[cell(x)]+=16*U*g//(77*den*x)
    ans=[out[k]*S//U for k in R]
    print(path,"saving",show(sum(ans)))
    return ans
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--mid",default="classical/mid11int151cells.txt")
    p.add_argument("--tail",default="classical/high32intcells.txt")
    p.add_argument("--early",default="additive/early_100.txt")
    p.add_argument("--gpu-a",action="store_true")
    p.add_argument("--gpu-b",action="store_true")
    p.add_argument("--outer",action="store_true",
                   help="Use all eight disjoint high-divisor regions with the 151-prime screen")
    p.add_argument("--prefix",default="our")
    a=p.parse_args()
    early,err=load(a.early)
    mid,ep=load(a.mid)
    for run in ("A" if a.gpu_a else "")+("B" if a.gpu_b else ""):
        cut=rebate("gpu"+run+"273.txt")
        mid=[max(0,x-y) for x,y in zip(mid,cut)]
    if a.outer:
        from outer273 import selected
        for cmd in selected():
            assert cmd[12]=="151"
            cut=rebate(cmd[9])
            mid=[max(0,x-y) for x,y in zip(mid,cut)]
    for path in ("block273.txt","midA273.txt","midB273.txt","midC273.txt",a.tail):
        v,z=load(path)
        mid=add(mid,v)
        ep+=z
    save(a.prefix+"high273.txt",103,mid,ep)
    save(a.prefix+"all273.txt",13,add(early,mid),ep+err)
if __name__=="__main__":
    main()

