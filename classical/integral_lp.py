# Optional experimental optimizer. A proof requires integer post-verification.
from pathlib import Path
import numpy as np
import struct,sys,os
def tmp(f):
    p=Path(os.environ.get('JSP_TMP_OUT','.'))/f
    return p if p.exists() else Path(f)
def load(name):
    a,z,c=[tmp(name+s+'.bin') for s in ('proposal','H','I')]
    with a.open('rb') as f:
        p,n,nq,g,b=struct.unpack('<5i',f.read(20));f.read(8)
        x=np.fromfile(f,'<i4',n);d=np.fromfile(f,'<i4',n)
        v=np.fromfile(f,'<f8').reshape(n,b,10)[:nq]
    with z.open('rb') as f:
        assert struct.unpack('<4i',f.read(16))==(p,nq,b,4)
        hist=np.memmap(z,mode='r',offset=20+8*nq,dtype='<f8').reshape(-1,3)
    with c.open('rb') as f:
        assert struct.unpack('<4i',f.read(16))==(p,nq,b,4)
        assert struct.unpack('<i',f.read(4))[0]==2**20
        coef=np.fromfile(f,'<i4',nq*b*2).reshape(nq,b,2)
        unit=np.memmap(c,mode='r',offset=20+8*nq*b,dtype='<u8')
    counts=np.concatenate(([0],np.cumsum((d[:nq]+1)*b*4)))
    assert len(hist)==len(unit)==counts[-1]
    return x[:nq],d[:nq],v,counts,hist,coef,unit
def old(r,b,t,k,lam):
    if not k:return 0
    a=0 if k==65 else max(2*(k*j/64-1)/(j*(j-1)) for j in range(2,131))
    val=-b*a-lam*t
    for (g,l),(m,s,y,h) in r.items():
        def slope(v):
            j=max(1,int(np.sqrt(v/lam)))
            return min(v/j+lam*j,v/(j+1)+lam*(j+1))
        z=slope(h)
        i=int((z+lam)/(2*lam));j=np.arange(1,66)
        pen=np.where(j<=i,0,lam*(j*j-i*i)-z*(j-i))
        alpha=min(slope(h+l)-z,np.min((1+pen)/j+a*(j-1)/2))
        val+=z*y+alpha*s-h*m
    return val
