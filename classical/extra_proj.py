# Rank-mass proxy for an extra trial subset; no certified cost uses this table.
from itertools import product
from math import prod,log2,ceil
import numpy as np
from pathlib import Path
from tail273 import smooth
R=2**32
def read(meta="mpf11.meta"):
    p=[]; c=[];u=[];w=[]
    with open(meta) as f:
        def row():return list(map(int,f.readline().split()))
        C,start,n,*_=row()
        for i in range(n):
            q,E,z,*m=row();p.append(q);c.append(m[0]/R)
            b=np.array(m).reshape(E,3)/R
            u.append([1,*b.sum(axis=0)])
            if i>=start:w.append(np.array(row()).reshape(C,3))
            else:w.append(np.zeros((C,3),int))
    return np.array(p),np.array(c),np.array(u),np.array(w)
p,c,u,w=read()
grid=np.array(list(map(int,Path('mid.dat').read_text().splitlines()[1].split())))
x,D,_=smooth(10**12);sm=np.bincount(D,weights=16/77/x)
def phi(lam):
    sig=lam*np.arange(len(sm))
    d=np.zeros(len(sm)+2)
    np.add.at(d,sig.astype(int),sm*(1-sig%1));np.add.at(d,1+sig.astype(int),sm*(sig%1))
    a=np.cumsum(np.cumsum(d[::-1]))[::-1][1:]
    return np.r_[a,np.zeros(65537-len(a))][grid]
z=phi(.25);ang=(w[:,:,1]*z[w[:,:,0]]+w[:,:,2]*z[w[:,:,0]+1])/R
def cumulative(d):
    f=np.r_[1.,np.zeros(15)]
    for a in d:f=np.convolve(f,a)[:16]
    return f
def cells(bs,cap):
    out=[]
    for a,b in zip(bs,bs[1:]):
        h=(a<=p)&(p<b)
        v=p[h]
        d=np.zeros(cap+1);d[0]=1
        for t in c[h]:d[1:]+=d[:-1]*t
        sub=[]
        for j in range(cap+1):
            sub.append((d[j],prod(map(int,v[:j])),cumulative(u[h][j:])))
        out.append(sub)
    return out
def evaluate(bs,cap,limit):
    vv=cells(bs,cap);tag=[]
    for j,(a,b) in enumerate(zip(bs,bs[1:])):
        if a<103:continue
        h=(a<=p)&(p<b)
        if not h.any():continue
        qmin=min(p[h]);wt=ang[h].sum(axis=0)
        def remove(k):
            low=np.where(p<a)[0]
            f=u[low[np.argsort(-c[low])[k:]]]
            return cumulative(f)
        base=[remove(j) for j in range(10)]
        direct=np.zeros(10);simple=np.zeros(10);common=np.zeros((10,16))+1e7
        sets=0
        for l in product(range(cap+1),repeat=j):
            k=sum(l)
            if k>9:continue
            st=[v[r] for v,r in zip(vv,l)]
            nf=prod(a[0] for a in st)
            if nf==0:continue
            mind=prod(a[1] for a in st)
            if int(qmin)*mind<=limit:continue
            sets+=1
            simple[k]+=nf
            z=cumulative([a[2] for a in st])
            common[k]=np.minimum(common[k],z)
            direct[k]+=nf*sum(z[:16-k]*wt[k:])
        est=sum(sum(wt[i:]*base[i][:16-i])*a for i,a in enumerate(simple))
        mins=sum(sum(wt[i:]*common[i,:16-i])*a for i,a in enumerate(simple))
        tag.append([a,sets,round(direct.sum()*1e6),round(mins*1e6),round(est*1e6)])
    print('cap',cap,'R',limit,'q',bs)
    print(tag,'sum',np.array(tag).sum(axis=0)[2:])
if __name__=='__main__':
    for b in [[13,103,257,601,1201,2503,5003],[13,29,59,103,211,401,809,1601,3203,5003]]:
        for l in [10**11,10**12,10**13]:
            evaluate(b,3,l)
