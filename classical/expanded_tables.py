# On larger X reprice only the same trial savings; keep their maximum.
import sys
from pathlib import Path
from near_price import Q,prices,primes
from hybrid_price import binpath
from lowx_extend import apply
from near_cells import cell
from itertools import product
from tail273 import smooth

def original(a,cutfile):
    if a.startswith("hx"):
        files=[binpath("hx%d.bin"%p) for p in primes(int(a[2:]))]
        g={}
        prices("high32.dat","high32_run.bin",middle=True,dual=["high32H.bin","high32I.bin","integral"],groups=g)
        return prices("high32.dat","high32_run.bin",middle=True,
                      dual=[binpath(a+"H.bin"),binpath(a+"I.bin"),"integral"],chosen=g,hybrid=files,cutfile=cutfile)
    assert a.startswith("mh")
    files=[binpath("m%s%d.bin"%(t,p)) for p in primes(int(a[2:])) for t in "he"]
    g={};h={}
    prices("mid.dat","mpf11.bin",middle=True,pulse="mpf11.meta",dual=["mdh11.bin","mdp11I.bin","integral"],groups=g)
    prices("mid.dat","mex151.bin",middle=True,pulse="mpf11.meta",extra="extra13.dat",
           dual=["medh151.bin","medp151I.bin","integral"],chosen=g,groups=h)
    return prices("mid.dat","mex151.bin",middle=True,pulse="mpf11.meta",extra="extra13.dat",
                  dual=[binpath(a+"H.bin"),binpath(a+"I.bin"),"integral"],chosen=h,hybrid=files,cutfile=cutfile)

def compare(src,dst,origfile,extra):
    x,_,steps=smooth(10**17)
    xs=x.tolist()
    def extension(ys,prices):
        assert list(ys)==xs[:len(ys)] and len(ys)==len(prices)
        raw=[y*p for y,p in zip(ys,prices)]+[0]*(len(xs)-len(ys))
        for a,b in steps:
            for i,j in zip(a.tolist(),b.tolist()):
                if raw[i]<raw[j]:raw[i]=raw[j]
        return raw
    raw=[list(map(int,t.split())) for t in Path(origfile).read_text().splitlines()]
    old=extension([t[0] for t in raw],[t[1] for t in raw])
    high=Path(origfile).stem.startswith("hx")
    extraPath=binpath(extra+".bin")
    hdr=list(map(int,Path(src).read_text().splitlines()[0].split()))
    if high:
        assert extra.startswith("exh") and hdr[1]==5003
        assert 13<=int(extra[3:])<=127
        new=extension(*prices("high32.dat",extraPath,middle=True))
    else:
        assert extra.startswith("exm") and hdr[1]==103
        assert 13<=int(extra[3:])<=97
        new=extension(*prices("mid.dat",extraPath,middle=True,pulse=extra+".meta"))
    total=dict.fromkeys(product(range(1,5),range(3),range(2),range(2),range(2)),0)
    for t,lo,hi in zip(xs,old,new):
        total[cell(t)]+=max(0,hi-lo)//t
    print("additional saving",sum(total.values())/Q)
    apply(src,dst,[total])
if __name__=="__main__":
    cmd=sys.argv[1]
    if cmd=="save":
        name,coeff=sys.argv[2:]
        x,b=original(name,binpath(coeff+"cuts.txt"))
        with Path(name+"orig.txt").open("w") as f:
            for y,z in zip(x,b):print(y,z,file=f)
    elif cmd=="apply":
        compare(*sys.argv[2:])
    else:raise ValueError(cmd)
