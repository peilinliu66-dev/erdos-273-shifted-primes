# Additional positive submeasure with at least one double rank p>=103.
from pathlib import Path
import struct,sys
from near_price import Q,prices
from tail273 import smooth
from near_cells import cell
import mid_errors,sq_errors
base=mid_errors.pulse_margins

def margins(meta,grid,pmax,coarse):
    # New - old. Undercharges in one of these two give overcharges in the other.
    old=base(meta+".meta",grid,pmax,coarse)
    sq=sq_errors.pulse_margins(meta+"sq.meta",grid,pmax,coarse)
    def add(a,b):return [[i+j for i,j in zip(v,w)] for v,w in zip(a,b)]
    return add(old[1],sq[0]),add(old[0],sq[1])

def evaluate(src,dst,meta,binfile):
    top,n,nq,g,nb=struct.unpack("<5i",Path(binfile).open("rb").read(20))
    assert 13<=top<=97
    mid_errors.pulse_margins=margins
    x,gain=prices("mid.dat",binfile,middle=True,pulse=meta)
    head,*rows=[list(map(int,s.split())) for s in Path(src).read_text().splitlines()]
    assert head[:4]==[10**16,103,1155,0]
    old={tuple(w[:5]):w[5] for w in rows}
    assert len(old)==96 and all(w[6]==0 and w[5]>=0 for w in rows)
    total=dict.fromkeys(old,0)
    xx,D,steps=smooth(10**17)
    xs=xx.tolist()
    assert x==xs[:n]
    vv=[a*b for a,b in zip(gain,x)]+[0]*(len(xs)-n)
    for a,b in steps:
        for i,j in zip(a.tolist(),b.tolist()):
            if vv[i]<vv[j]:vv[i]=vv[j]
    for z,t in zip(vv,xs):
        total[cell(t)]+=z//t
    print("Double rank residual saving",sum(total.values())/Q)
    with Path(dst).open("w",encoding="ascii") as f:
        print(*head,file=f);full=head[4]
        for k,z in old.items():
            upper=max(0,z-total[k]*head[0]//Q)
            print(*k,upper,0,file=f)
            full+=upper
    print("upper 1e-16",full,"common",head[4])
if __name__=="__main__":
    evaluate(*sys.argv[1:])
