# Reserve the explicitly integrated part by each of the 96 low-rank cells.
from math import gcd,ceil
from pathlib import Path
import numpy as np
from near_price import Q,load,transform_cost,fft_errors,S,ceildiv
from tail273 import smooth
from itertools import product
def cell(x):
    return (min(4,(x&-x).bit_length()-1),2 if x%9==0 else int(x%3==0),
            int(x%5==0),int(x%7==0),int(x%11==0))
def cells(name,angfile,data,x,gain,before,far):
    gross,grid,l1,bands=load(data)
    f,g=transform_cost((3,5,7,11))
    err=fft_errors(grid,l1,bands,f,g)
    ar=np.fromfile(angfile,dtype='<f8').reshape(480,len(grid))
    smoothx,d,steps=smooth(10**10)
    assert smoothx[:len(x)].tolist()==x
    D=int(max(d))
    low=np.zeros(len(d),np.int64)
    high=low.copy()
    R=10**14;bound=0
    for z,h in zip((i for i in range(1,1155) if gcd(i,1155)==1),ar):
        y=(np.gcd(1+z*smoothx,1155)==1).astype(np.int64)
        for a,b in steps:y[a]+=y[b]
        A=np.zeros(D+1,np.int64);B=A.copy()
        for v,t,e in zip(h,grid,err):
            if t>=D:break
            u,w=float(v).as_integer_ratio()
            A[t+1]=max(0,u*R//w-ceildiv(e*R,S))
            B[t+1]=ceildiv(u*R,w)+ceildiv(e*R,S)
        bound+=sum(B.tolist())*D
        assert bound<2**63
        low+=np.cumsum(np.cumsum(A))[y]
        high+=np.cumsum(np.cumsum(B))[y]
    keys=list(product(range(1,5),range(3),range(2),range(2),range(2)))
    out={i:0 for i in keys};reserve=0
    for j,(t,l,h) in enumerate(zip(smoothx.tolist(),low.tolist(),high.tolist())):
        reserve+=16*l*Q//(77*t*R)
        up=ceildiv(16*h*Q,77*t*R)
        if j<len(gain):up-=gain[j]
        assert up>=0
        out[cell(t)]+=up
    residual=ceildiv((before-reserve)*10**16,Q)+far
    assert residual>=far
    total=residual
    with Path(name).open('w',encoding='ascii') as o:
        print(10**16,5003,1155,0,residual,file=o)
        for i in keys:
            v=ceildiv(out[i]*10**16,Q);total+=v
            print(*i,v,0,file=o)
    print('96 cells. Common error',residual*1e-16,'with far',far*1e-16,'upper',total*1e-16)

def direct(name,angfile,data,x,gain,gross_units,far):
    from near_prepare import wheel,CL
    gross,grid,l1,bands=load(data)
    assert gross_units==gross
    ar=np.fromfile(angfile,dtype='<u8').reshape(480,len(grid))
    F=1<<58
    disc=wheel(10**10)
    mx=[max(r[t] for k,r in disc.items() if k) for t in range(len(grid))]
    # The dummy final threshold is not part of the lower measure.
    ar[:,-1]=0
    masses=[sum(map(int,ar[:,j])) for j in range(len(grid))]
    used=sum(a*b for a,b in zip(mx,masses))*Q//(F*CL)
    sx,ds,steps=smooth(10**10)
    assert sx[:len(x)].tolist()==x
    xx,Dx,_=smooth(10**17)
    peak=int(Dx.max())
    R=10**13
    v=np.zeros(len(xx),np.int64)
    pivot=len(sx)
    def price(h,lim):
        B=np.zeros(lim+1,np.int64)
        for w,t in zip(h,grid):
            if t>=lim: break
            B[t+1]=ceildiv(int(w)*R,F)
        return np.cumsum(np.cumsum(B))
    assert sum(ceildiv(int(w)*R,F) for h in ar for w in h)*peak<2**63
    for z,h in zip((i for i in range(1,1155) if gcd(i,1155)==1),ar):
        y=(np.gcd(1+z*sx,1155)==1).astype(np.int64)
        for a,b in steps:y[a]+=y[b]
        v[:pivot]+=price(h,int(ds.max()))[y]
    v[pivot:]=price(masses,peak)[Dx[pivot:]]
    keys=list(product(range(1,5),range(3),range(2),range(2),range(2)))
    out={k:0 for k in keys}
    for j,(t,p) in enumerate(zip(xx.tolist(),v.tolist())):
        a=ceildiv(16*Q*p,77*t*R)
        if j<len(gain):a-=gain[j]
        out[cell(t)]+=a
    left=CL*77//32-int(((((16*CL)//77)//xx)*Dx).sum())
    assert left>=0
    residue=gross*Q//10**16-used+ceildiv(Q*left*sum(masses),F*CL)
    assert residue>=0
    common=ceildiv(residue*10**16,Q)+far
    total=common
    with Path(name).open('w',encoding='ascii') as o:
        print(10**16,5003,1155,0,common,file=o)
        for i in keys:
            a=max(0,ceildiv(out[i]*10**16,Q))
            print(*i,a,0,file=o)
            total+=a
    print('96 cells. Common error',common*1e-16,'with far',far*1e-16,'upper units 1e-16',total)
