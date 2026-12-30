# Recovering the excess price from the last, augmented prime band.
import sys,bisect,struct
from pathlib import Path
from itertools import product
import numpy as np
from near_price import S,U,Q,K,E,LO,primes,ceildiv,upward,load,quantize,transform_cost
from near_cells import cell
from tail273 import smooth
from lowx_extend import apply

def profile(rad):
    f=Path("high32.dat").open()
    _,_,prefix,nb,*_=map(int,f.readline().split())
    for _ in range(prefix+2):f.readline()
    target=[]
    last=5002
    def delta(p):return 410 if p<10007 else 430 if p<20011 else 460 if p<50021 else 480 if p<100003 else 500
    for band in range(nb):
        m,z=map(int,f.readline().split())
        seq=[list(map(int,f.readline().split())) for _ in range(m)]
        assert 0<m<=3000 and last<seq[0][0] and seq[-1][0]<=400000
        assert all(seq[k][0]<seq[k+1][0] for k in range(m-1))
        L=seq[0][0];R=seq[-1][0];last=R
        d=delta(L);assert d==delta(R)
        order=[]
        for k in range(K+1):
            f.readline()
            lo=32*(L-1)*d;hi=32*(R-1)*d
            den=1000<<(k+1)
            p=bisect.bisect_right(rad,lo//den)-1
            if p>=len(rad)-1 or hi>den*rad[-1]:order.append(None)
            else:
                assert rad[p]*den<=lo<=hi<=rad[p+1]*den
                order.append(p)
        target.append((m,z,sum(a+b for q,a,b in seq),order))
    return target

def errors(rad,f,g):
    _,_,l1,bands=load("high32.dat")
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
    u=[0]*(len(rad)-1);e=[0]*len(u)
    for m,z,c0,order in profile(rad):
        c=ceildiv(c0*S,U)
        ce=upward(2*c,f+40)
        h=ceildiv(z*c0*c0*S,U**3)
        he=upward(h,24*(f+m+100))
        for k,t in enumerate(order):
            if t is None:continue
            mag=ceildiv((h+he)*v[k],S)
            inc=ceildiv((h+he)*w[k]+he*v[k],S)
            r=upward(u[t]+mag,4)
            u[t]+=mag+r
            e[t]+=inc+r
        for k in range(K,0,-1):
            a=v[k]+ceildiv((2*c+ce)*v[k-1],S)
            er=w[k]+ceildiv((2*c+ce)*w[k-1]+ce*v[k-1],S)
            r=upward(a,40)
            v[k]=a+r;w[k]=er+r
    return [a+upward(b,g) for a,b in zip(e,u)]

def evaluate(src,dst,binfile):
    with Path(binfile).open("rb") as f:
        n,dmax,nk=struct.unpack("<3i",f.read(12))
        x=np.fromfile(f,dtype="<i4",count=n).tolist()
        D=np.fromfile(f,dtype="<i4",count=n).tolist()
        rad=np.fromfile(f,dtype="<i4",count=nk+1).tolist()
        tab=np.fromfile(f,dtype="<f8").reshape((n,32,2))
    assert dmax==max(D)<=864 and nk<=120
    assert np.all(tab>=0) and np.all(np.isfinite(tab))
    t=[transform_cost((3,5,7,11,r)) for r in primes(127)]
    mg=errors(rad,*transform_cost((3,5,7,11)))
    ms=errors(rad,max(a for a,b in t),max(b for a,b in t))
    print("ground",sum(mg)/S,"trial",len(t)*sum(ms)/S)
    total=dict.fromkeys(product(range(1,5),range(3),range(2),range(2),range(2)),0)
    xx,dd,steps=smooth(10**17)
    assert x==xx[:n].tolist() and D==dd[:n].tolist()
    # Corrections below are valid at every larger X by divisibility.
    vv=[0]*len(xx)
    for i,ymax in enumerate(D):
        # positive parts over bins are Lipschitz in the sum of absolute errors
        e=44*ymax*sum(a+len(t)*b for a,b,r in zip(mg,ms,rad[1:]) if r<32*ymax)
        gross=sum(max(0,quantize(A,0,-1)-quantize(B,0,1)) for A,B in tab[i])
        vv[i]=max(0,gross-ceildiv(e*Q,S))
    for a,b in steps:
        for i,j in zip(a.tolist(),b.tolist()):
            if vv[i]<vv[j]:vv[i]=vv[j]
    for z,t in zip(vv,xx.tolist()):total[cell(t)]+=16*z//(77*t)
    print("artificial",sum(total.values())/Q)
    if src is None:return [16*z//(77*t) for z,t in zip(vv,xx.tolist())]
    assert Path(src).read_text().splitlines()[0].split()[1]=="5003"
    apply(src,dst,[total])
if __name__=="__main__":
    evaluate(*sys.argv[1:])
