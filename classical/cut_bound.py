# Exact verification of optional LP trial coefficients.
from pathlib import Path
from near_price import quantize

def value(A,B,u,v,lam,a,K):
    # A unrestricted good boxes and B unrestricted discarded boxes,
    # each of capacity K and paying a*binom(j,2) for j hits.
    i=0 if A else K
    j=0 if B else K
    y=gain=0
    while i<K or j<K:
        good=i<K and (j>=K or v-a*i>=u-a*j)
        n,z=(A,v-a*i) if good else (B,u-a*j)
        if z<=lam*(2*y+1):break
        if lam:n=min(n,(z+lam-1)//(2*lam)-y)
        assert n>0
        gain+=z*n
        y+=n
        if n<(A if good else B):break
        if good:i+=1
        else:j+=1
    return gain-lam*y*y

def intercept(L,j,m,u,v,lam,a,H,K,limits=None):
    # If L>R, at most C discarded candidates can contribute hits to Y-A.
    C=max(0,m-L-(j*m+7)//8)
    y=m
    if limits is not None:
        m0,y0,c0=limits
        assert m0<=m and y0<=m0 and (not L or c0<=C)
        m=m0;y=y0 if L else m0;C=c0
    h=max(0,value(y,m-y,u,v,lam,a,K)-L*H)
    for R in range(L):
        h=max(h,value(R,C,u,v,lam,a,K)-R*H)
    return h

class Cuts:
    def __init__(self,file,nq,pmax,nb,geometry=None):
        self.geometry=None
        if geometry is not None:
            from cut_geometry import Geometry
            self.geometry=Geometry(*geometry)
        with Path(file).open() as f:
            H,nn,p,b=map(int,f.readline().split())
            assert H>0 and (nn,p,b)==(nq,pmax,nb) and pmax<=151 and nb==8
            self.H=H
            self.K=31
            self.rows={}
            for line in f:
                i,j,a,lam,*z=map(int,line.split())
                assert 0<=i<nq and 0<=j<nb and (i,j) not in self.rows
                assert min(a,lam,*z)>=0 and z and len(z)%3==0
                assert all(z[k]<z[k+3] for k in range(0,len(z)-3,3))
                self.rows[i,j]=(a,lam,z)
    def bound(self,i,j,d,B,T,em,flo,tab):
        if (i,j) not in self.rows:return 0
        a,lam,z=self.rows[i,j]
        out=-a*B-lam*T
        mh=mu=ma=0
        for k in range(0,len(z),3):
            slot,alpha,u=z[k:k+3]
            assert slot<len(tab)==4*(d+1)
            g,L=divmod(slot,d+1)
            m=(g+1)*d//4
            limits=self.geometry.get(i,j,g,L) if self.geometry is not None else None
            h=intercept(L,j,m,u,u+alpha,lam,a,self.H,self.K,limits)
            M,S,Y=tab[slot]
            out+=alpha*quantize(S,0,-1)+u*quantize(Y,0,-1)-h*quantize(M,0,1)
            mh=max(mh,h);mu=max(mu,u);ma=max(ma,alpha)
        return (out-mh*em-(mu+ma)*flo)//self.H
