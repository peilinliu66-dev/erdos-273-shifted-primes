# Exact possibilities for (m,y) within a conditional trial group.
from math import gcd
from tail273 import smooth
import numpy as np

class Geometry:
    def __init__(self,x,D,grid):
        xs,d,steps=smooth(x[-1])
        assert x==xs.tolist() and D==d.tolist() and max(x)<10**8
        z=np.asarray([i for i in range(1,1155) if gcd(i,1155)==1],dtype=np.int64)
        vals=(1+xs[:,None]*z[None,:])%1155
        self.m=(np.gcd(vals,105)==1).astype(np.int32)
        self.y=((self.m!=0)&(vals%11!=0)).astype(np.int32)
        for a,b in steps:
            self.m[a]+=self.m[b]
            self.y[a]+=self.y[b]
        self.d=D
        self.grid=grid
        self.i=-1
    def get(self,i,j,g,L):
        if self.i!=i:
            self.i=i
            self.bounds={}
            for m,y in set(zip(self.m[i].tolist(),self.y[i].tolist())):
                assert 0<=y<=m<=self.d[i]
                for t in self.grid:
                    if t>=m:break
                    k=(8*t//m,(4*m-1)//self.d[i],max(0,y-t))
                    a,b,c=self.bounds.get(k,(0,0,0))
                    self.bounds[k]=max(a,m),max(b,y),max(c,m-y)
        return self.bounds.get((j,g,L))
