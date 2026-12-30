"""Rational block-proxy common-address savings for graphs/verifysix273.py.

Invoke from highgain as python tagprice.py table1.txt,table2.txt six29_atlasD10 ...
For integration call tagprice.discount(data, tables), where data is the parsed six-address
certificate and tables is a sequence of non-overlapping blocktag output file paths.
The result is a nonnegative unnormalized Fraction to subtract from lateprice once.
"""
from pathlib import Path
import sys,json
from fractions import Fraction as F
from functools import lru_cache
from math import lcm
import numpy as np
here=Path(__file__).resolve().parent
root=here.parent
sys.path.insert(0,str(root/'graphs'))
from verifysix273 import H,N,base,lateprice

rho=[(8,4,2,1,1)[a-1]*(18,6,2,1)[b]*(1 if h&4 else 4)*(1 if h&2 else 6)*(1 if h&1 else 10)for a,b,h in H]
assert sum(rho)==3*N and len(H)==160
R=1<<60
K=lcm(*rho)

@lru_cache(None)
def blockprice():
    h,*rows=[list(map(int,t.split()))for t in (root/'classical'/'blockMask.txt').read_text().splitlines()]
    assert h==[10**18,300000000,1155,320,0] and len(rows)==384
    out=[]
    for c,(a,b,t) in enumerate(H):
        i=(min(a,4)-1)*24+min(b,2)*8+t
        sel=[j for j in range(4)if j&((a>=4)+2*(b>=2))==(a==5)+2*(b==3)]
        out.append(F(6*N*sum(rows[i+j*96][5]for j in sel),rho[c]*h[0]))
    return out

@lru_cache(16)
def aggregate(path):
    if Path(path).suffix!='.npz':return None
    with np.load(path,allow_pickle=False)as f:
        if 'aggregate' not in f.files:return None
        A=f['aggregate']
    assert A.shape==(2,160) and A.dtype==np.int64 and np.all(A>=0) and np.all(A[0]<=A[1])
    return A.tolist()

def residualcost(W,d,bounds):
    cap=[]
    class Term:
        def __rmul__(self,v):
            cap.append(v)
            return 0
    dummy=lateprice(W,d,[Term()for _ in H],[0]*160)
    assert dummy==0 and len(cap)==160
    value=0
    for c,row in enumerate(W):
        v=max(row)-cap[c]
        value+=v*(K//rho[c])*sum(x[int(v>0)][c] for x in bounds)
    return F(value*6*N,K*R)

def surcharge(W,d,paths=()):
    """Raw max-column bound on block minus its original dual charge, both unnormalized."""
    A=blockprice()
    ans=F(0)
    for c in range(160):
        m=max(W[c])
        ans+=m*A[c]
        if c==base(c):
            same=range(c,c+32,8)
            p=max(sum(sum(W[k][s::2])for k in same)for s in (0,1))
            ans+=max(0,p-sum(max(W[k])for k in same))*A[c]
    cost=ans-lateprice(W,d,A,[0]*160)
    bounds=[aggregate(str(Path(p).resolve())) for p in paths]
    if bounds and all(b is not None for b in bounds):cost=min(cost,residualcost(W,d,bounds))
    return cost

@lru_cache(8)
def load_table(path):
    path=Path(path)
    with path.open() as fh:header=list(map(int,fh.readline().split()))
    den,cutoff,delta,a,b,x,u,y=header
    assert (den,cutoff,delta)==(R,300000000,320)
    assert 103<=a<=b<5003 and 6<=u<=x<=3200000 and b<=y<=cutoff
    table=np.loadtxt(path,skiprows=1,dtype=np.int64,ndmin=2)
    assert table.shape[1]==163 and np.all(table>=0)
    assert table[0,0]>=a and table[-1,0]<=b and np.all(np.diff(table[:,0])>=0)
    assert np.all(table[:,1]<=y) and np.all(table[:,1]%table[:,0]==0)
    assert np.all(table[:,2]%6==0) and np.all(table[:,2]>=6) and np.all(table[:,2]<=u)
    return a,b,table

def matrix(W):
    return [[(max(row)-v)*(K//rho[c]) for v in row]for c,row in enumerate(W)]

@lru_cache(4)
def packed(path):
    groups=[]
    with np.load(path,allow_pickle=False) as z:
        a,b,bits,n=map(int,z['header'])
        assert bits==16 and 103<=a<=b<5003
        for i in range(n):
            cols=z['i'+str(i)]
            shift=z['s'+str(i)]
            T=z['v'+str(i)]
            assert T.dtype==np.uint16 and T.shape==(len(shift),len(cols))
            assert cols.dtype==shift.dtype==np.uint8 and len(cols)==len(set(cols)) and max(cols)<160
            assert np.all(shift[1:]>=shift[:-1]) and max(shift)<=60
            # At most 2^16 terms in each final integer sum.
            ix=np.unique(np.r_[0,np.flatnonzero(shift[1:]!=shift[:-1])+1,np.arange(0,len(shift),65536)]).astype(np.intp)
            groups.append((cols,T.astype(float),ix,shift[ix].tolist()))
    return a,b,groups

def packed_value(W,paths):
    src=sorted([packed(str(Path(p).resolve())) for p in paths],key=lambda z:z[0])
    assert all(t[1]<s[0]for t,s in zip(src,src[1:]))
    D=matrix(W)
    drop=max(0,max(max(row)for row in D).bit_length()-22)
    Q=np.array([[v>>drop for v in row]for row in D],dtype=np.float64)
    assert Q.max()<1<<22 and Q.min()>=0
    result=0
    for _,_,groups in src:
        for cols,T,ix,shifts in groups:
            # Binary64 is used only on nonnegative integers. Every product < 2^38
            # and every partial dot product < 160*2^38 < 2^46 is exact.
            vals=np.min(T@Q[cols],axis=1).astype(np.int64)
            sums=np.add.reduceat(vals,ix,dtype=np.int64)
            result+=sum(int(v)<<s for v,s in zip(sums,shifts))
    return F((result<<drop)*6*N,K*R)

def evaluate(W,paths,fast=True):
    """A rigorous unnormalized lower bound. Fast mode rounds the nonnegative entries down."""
    paths=tuple(paths)
    if any(Path(p).suffix=='.npz' for p in paths):
        assert all(Path(p).suffix=='.npz' for p in paths)
        return packed_value(W,paths)
    src=sorted((load_table(str(Path(p).resolve()))for p in paths),key=lambda z:z[0])
    assert all(t[1]<s[0]for t,s in zip(src,src[1:]))
    D=matrix(W)
    drop=0
    if fast:
        top=max(max(row)for row in D)
        drop=max(0,top.bit_length()-22)
        Q=np.array([[v>>drop for v in row]for row in D],dtype=np.int64)
        assert Q.max()<1<<22
    result=0
    for _,_,T in src:
        A=T[:,3:]
        if not fast:
            result+=sum(min(sum(int(v)*s for v,s in zip(row,Dcol)) for Dcol in zip(*D)) for row in A)
            continue
        # A term is < 2^32 * 2^22. Summing 160 products fits signed 64 bits.
        # The final accumulation uses Python integers.
        shift=np.array([max(0,int(a).bit_length()-32)for a in A.max(axis=1)],dtype=np.int64)
        reduced=A>>shift[:,None]
        assert reduced.max()<1<<32
        lower=np.min(reduced@Q,axis=1)
        result+=sum(int(v)<<int(t)for v,t in zip(lower,shift))
    return F((result<<drop)*6*N,K*R)

def discount(data,tables,fast=True):
    W,d=data[6:8]
    tables=tuple(tables)
    return max(F(0),evaluate(W,tables,fast)-surcharge(W,d,tables))
