# Subtract disjoint lower rebates for continued screening of high first powers.
from pathlib import Path
from near_cells import cell
from near_price import Q
from tail273 import smooth
def evaluate(src,dst,rebates):
    head,*rows=[list(map(int,s.split())) for s in Path(src).read_text().splitlines()]
    assert head[:4]==[10**16,5003,1155,0]
    old={tuple(w[:5]):w[5] for w in rows}
    assert len(old)==96 and all(w[6]==0 and w[5]>=0 for w in rows)
    total=dict.fromkeys(old,0)
    X,D,steps=smooth(10**17)
    xs=X.tolist()
    for candidate in rebates:
        hdr,*values=[list(map(int,s.split())) for s in Path(candidate).read_text().splitlines()]
        n,m,r,unit=hdr
        assert m==r and unit==2**58 and len(values)==n
        assert [x for x,z in values]==xs[:n] and all(z>=0 for x,z in values)
        v=[z for x,z in values]+[0]*(len(xs)-n)
        for a,b in steps:
            for i,j in zip(a.tolist(),b.tolist()):
                if v[i]<v[j]:v[i]=v[j]
        band=0
        for z,t in zip(v,xs):
            w=16*Q*z//(77*t*unit)
            total[cell(t)]+=w
            band+=w
        print('Direct lower on',candidate,band/Q)
    with Path(dst).open("w",encoding="ascii") as f:
        print(*head,file=f);full=head[4]
        for k,z in old.items():
            upper=max(0,z-total[k]*head[0]//Q)
            print(*k,upper,0,file=f)
            full+=upper
    print("upper 1e-16",full,"common",head[4])
if __name__=="__main__":
    import sys
    assert len(sys.argv)>=4
    evaluate(sys.argv[1],sys.argv[2],sys.argv[3:])
