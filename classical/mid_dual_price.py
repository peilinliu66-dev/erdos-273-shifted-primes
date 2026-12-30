# Exact lower certificates for the conditional integer quadratic bound.
from pathlib import Path
from math import isqrt
import struct
import numpy as np
from near_price import ceildiv,quantize,Q
class Dual:
    def __init__(self,paths,x,D,nq,pmax,nb,opts):
        self.opts=opts
        self.integral=len(paths)>2 and paths[2]=='integral'
        with Path(paths[0]).open('rb') as f,Path(paths[1]).open('rb') as g:
            top,n,b,s,t=struct.unpack('<5i',f.read(20))
            top1,n1,b1,s1,H=struct.unpack('<5i',g.read(20))
            assert (top,n,b,s)==(top1,n1,b1,s1)==(pmax,nq,nb,4)
            assert H==2**20 and H%64==0
            self.H=H
            assert np.fromfile(f,dtype='<i4',count=n).tolist()==x[:n]
            assert np.fromfile(f,dtype='<i4',count=n).tolist()==D[:n]
            self.co=np.fromfile(g,dtype='<i4',count=n*b*2).reshape(n,b,2)
            self.tab=np.fromfile(f,dtype='<f8').reshape(-1,3)
            self.h=np.fromfile(g,dtype='<u8')
            self.ofs=[0]
            for d in D[:n]:self.ofs.append(self.ofs[-1]+(d+1)*s*b)
            assert len(self.tab)==len(self.h)==self.ofs[-1]
    def bound(self,i,j,d,B,T,em,flo):
        k,l=map(int,self.co[i,j])
        if not k:return 0
        assert 1<=k<=(65 if self.integral else 64) and l>=1
        H=self.H;c=(0 if k==65 else k)*(H//64)
        def u(z):
            q=max(1,isqrt(z//l))
            return min(z//q+l*q,z//(q+1)+l*(q+1))
        _,a,b=(0,0,1) if k==65 else self.opts[k-1]
        def hits(z,h0):
            # s is a minimizer of h+l*v^2-z*v over nonnegative integer v.
            s=(z+l)//(2*l)
            hmin=h0+l*s*s-z*s
            assert hmin>=0
            j0=isqrt(2*b//a) if a else s
            j1=isqrt((2*b*(H+h0-hmin))//(2*l*b+H*a))
            def g(j):
                loss=l*j*j-z*j+h0-hmin if j>s else 0
                return (b*(H+loss)+H*a*j*(j-1)//2)//(b*j)
            ar=[]
            if s:
                e=max(1,min(s,j0));ar.extend([g(e),g(min(s,e+1))])
            e=max(s+1,j1);ar.extend([g(e),g(e+1)])
            return min(ar)
        t=4*(d+1)
        lo=self.ofs[i]+j*t
        h=self.h[lo:lo+t]
        rows=self.tab[lo:lo+t]
        w=-l*T
        mh=mu=ma=0
        for step in np.flatnonzero((h>0)|(rows[:,2]>0)).tolist():
            M,A,Y=rows[step]
            h0=int(h[step]);L=step%(d+1)
            z=u(h0)
            alpha=min(hits(z,h0) if self.integral else c,u(h0+L*H)-z)
            assert z>=0 and alpha>=0 and (L or alpha==0)
            mh=max(mh,h0);mu=max(mu,z);ma=max(ma,alpha)
            w+=z*quantize(Y,0,-1)+alpha*quantize(A,0,-1)-h0*quantize(M,0,1)
        w-=mh*em+(mu+ma)*flo
        return w//H-ceildiv(a*B,b)
