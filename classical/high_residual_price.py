# Directed errors for the high-prime occupancy residual.
import near_price as np0
from near_price import S,U,Q,K,E,LO,primes,ceildiv,upward
from near_cells import cell
from pathlib import Path
from tail273 import smooth
import struct
def fft_errors(grid,l1,bands,f,g):
    # Bounds on an exact channel, a computed channel and their difference.
    # All values are scaled by S. Positive remainders are rounded upwards.
    X=[0];Y=[0];m0=len(primes(LO-1))
    for k,x in enumerate(l1[1:],1):
        a=ceildiv(x*S,U)
        e=m0*(10000+ceildiv((E*k+1)*S,U))+upward(a,f)
        X.append(a+e)
        Y.append(e)
    v=[S];w=[0]
    for k in range(1,K+1):
        a=ceildiv(sum(h*X[h]*v[k-h] for h in range(1,k+1)),S*k)
        e=ceildiv(sum(h*(Y[h]*v[k-h]+X[h]*w[k-h]) for h in range(1,k+1)),S*k)
        r=upward(a,400)
        v.append(a+r);w.append(e+r)
    u=[0]*len(grid);e=[0]*len(grid)
    v2=[0]*(K+1);w2=[0]*(K+1)
    f_in=Path("high32.dat").open()
    _,_,prefix,nb,*_=map(int,f_in.readline().split())
    for _ in range(prefix+2):f_in.readline()
    assert nb==len(bands)
    for z,x,y,alloc in bands:
        m,zeta=map(int,f_in.readline().split())
        seq=[sum(map(int,f_in.readline().split()[1:])) for _ in range(m)]
        assert m<=3000 and zeta==z and sum(seq)==x+y
        for j in range(K+1):f_in.readline()
        c=ceildiv((x+y)*S,U)
        ce=upward(2*c,f+40)
        p=2*c+ce
        diagerr=upward(ceildiv(4*sum(a*a for a in seq)*S,U*U),f+3*m+100)
        qerr=ceildiv(2*p*ce,S)+diagerr+upward(ceildiv(8*p*p,S),50)
        qp=ceildiv(2*c*c,S)+qerr
        for k in range(K,0,-1):
            if k>=2:
                a2=v2[k]+ceildiv(p*v2[k-1]+qp*(v2[k-2]+v[k-2]),S)
                er2=w2[k]+ceildiv(p*w2[k-1]+ce*v2[k-1]+qp*(w2[k-2]+w[k-2])+qerr*(v2[k-2]+v[k-2]),S)
                r2=upward(a2,96)
                v2[k]=a2+r2;w2[k]=er2+r2
            a=v[k]+ceildiv((2*c+ce)*v[k-1],S)
            er=w[k]+ceildiv((2*c+ce)*w[k-1]+ce*v[k-1],S)
            r=upward(a,40)
            v[k]=a+r;w[k]=er+r
        for k,(i,al,be,d) in enumerate(alloc):
            for t,a,b in [(i,al,be),(i+1,d-al,d-be)]:
                h=ceildiv(z*(x*a+y*b)*S,d*U*U)
                he=upward(ceildiv(z*c,U),f+80)
                mag=ceildiv((h+he)*v2[k],S)
                inc=ceildiv((h+he)*w2[k]+he*v2[k],S)
                r=upward(u[t]+mag,4)
                u[t]+=mag+r
                e[t]+=inc+r
    return [a+upward(b,g) for a,b in zip(e,u)]

def evaluate(src,dst,binfile):
    top,n,nq,g,nb=struct.unpack("<5i",Path(binfile).open("rb").read(20))
    assert top<128 and 13<=top<=127
    np0.fft_errors=fft_errors
    x,gain=np0.prices("high32.dat",binfile,middle=True)
    head,*rows=[list(map(int,s.split())) for s in Path(src).read_text().splitlines()]
    assert head[:4]==[10**16,5003,1155,0]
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
    print("Occupancy residual saving",sum(total.values())/Q)
    with Path(dst).open("w",encoding="ascii") as f:
        print(*head,file=f);full=head[4]
        for k,z in old.items():
            upper=max(0,z-total[k]*head[0]//Q)
            print(*k,upper,0,file=f)
            full+=upper
    print("upper 1e-16",full,"common",head[4])
if __name__=="__main__":
    import sys
    evaluate(*sys.argv[1:])
