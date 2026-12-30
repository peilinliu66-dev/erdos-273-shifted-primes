from tail273 import smooth,ceildiv
from pathlib import Path
import numpy as np
import sys,math
def read(path):
    with open(path,'rb') as f:
        F,G,J,tot,ret,seen=map(int,np.fromfile(f,dtype='<u8',count=6))
        v,c,p=np.fromfile(f,dtype='<u8').reshape(3,G,J)
    return F,tot-ret,v,c,p
def exact(path):
    F,err,v,c,p=read(path)
    x,d,steps=smooth(10**10)
    CL=10**17
    W=1155
    mass=(16*CL//77)//x
    D=int((mass*d).sum())
    big,dd,_=smooth(10**17)
    mb=(16*CL//77)//big
    dd0=dd[big>10**10];mb0=mb[big>10**10]
    J=v.shape[1]
    def price(y,w):
        h=np.zeros(max(J+1,int(max(y))+1),np.int64)
        np.add.at(h,y,w)
        return np.cumsum(np.cumsum(h[::-1]))[::-1][1:J+1]
    left=CL*77//32-int((mb*dd).sum())
    residual=left+price(dd0,mb0)
    values=[0]*4
    omitted=int(err)*CL*77//32
    hists=[v,c,np.maximum(v.astype(np.int64)-c.astype(np.int64),0),p]
    assert np.all(v<2**63) and np.all(c<2**63)
    for j,i in enumerate(i for i in range(1,W) if math.gcd(i,W)==1):
        y=(np.gcd(1+i*x,W)==1).astype(np.int64)
        for a,b in steps:y[a]+=y[b]
        pr=price(y,mass)+residual
        for r,h in enumerate(hists):values[r]+=sum(x*y for x,y in zip(pr.tolist(),h[j].tolist()))
    print('full, near, far, higher powers',*[v/(F*CL) for v in values])
    print('far plus powers upper units 1e-16',ceildiv((values[2]+values[3]+omitted)*10**16,F*CL))
if __name__=='__main__':exact(sys.argv[1])
