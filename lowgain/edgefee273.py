"""Integral low fees with pure triggers and simultaneous edge deficits.

Uses the same doc and completed h1 Matching as triggerfee273. The discount
is the full amount to subtract, in units of total policy weight, not an
extra amount to add to older trigger or matching discounts.
"""
from fractions import Fraction
import numpy as np
import numba as nb
from checkpolicy273 import check
from jointmatch273 import DEN
import triggerfee273 as tr
L=tr.L
POS=(126,180,198,240,336,396,1008)

@nb.njit(cache=True)
def _arcs(den,ids,records,offsets,out,fill):
    # For each directed pair i -> j, the source-address prices already
    # include max_v C[i,u,j,v]. Fixing either endpoint lets us restore
    # its true joint price by removing max_v C - C.
    lo=np.zeros((144,144),np.int64)
    hi=np.zeros_like(lo)
    p=0
    while p<len(records):
        i,j=records[p,0],records[p,1]
        a,b=ids[i],ids[j]
        q=p
        while q<len(records) and records[q,0]==i and records[q,1]==j:
            u,v=records[q,2],records[q,3]
            lo[u,v]+=records[q,4]
            hi[u,v]+=records[q,5]
            q+=1
        if a<0 or (b>=0 and b<a):source=False
        else:source=True
        for u in range(den[i]):
            mx=0
            for v in range(den[j]):mx=max(mx,lo[u,v])
            if mx<=0:continue
            for v in range(den[j]):
                loss=mx-hi[u,v]
                if loss<=0:continue
                if source:
                    slot=a+u;label=j;addr=v
                else:
                    slot=b+v;label=i;addr=u
                if fill:
                    k=offsets[slot]
                    out[k,0]=label;out[k,1]=addr;out[k,2]=loss
                offsets[slot]+=1
        for k in range(p,q):
            u,v=records[k,2],records[k,3]
            lo[u,v]=0;hi[u,v]=0
        p=q

def _edges(joint,den,M):
    ids=np.full(len(den),-1,np.int64)
    ids[M]=np.cumsum(den[M])-den[M]
    ptr=np.zeros(int(den[M].sum())+1,np.int64)
    cap=joint.pairs()
    items=[]
    size=joint.scale*joint.total
    total=0
    for (t,i,j),v in joint.assign(cap,joint.record[-1]).items():
        if not v or (ids[i]<0 and ids[j]<0):continue
        # L == DEN. Each paid amount in units 1/L has the exact value
        # v * joint.unit / size, rounded outwards here.
        lo,r=divmod(v*joint.unit,size)
        hi=lo+int(r!=0)
        check(0<=lo<=hi,'nonnegative arc')
        total+=hi
        items.append((i,j,t%joint.D[i],t%joint.D[j],lo,hi))
    check(total<10**15,'arc range')
    rows=np.asarray(sorted(items),np.int64).reshape((-1,6))
    _arcs(den,ids,rows,ptr,np.empty((0,3),np.int64),False)
    ptr=np.cumsum(ptr)-ptr
    check(int(ptr[-1])<=20000000,'sparse arc storage')
    out=np.empty((int(ptr[-1]),3),np.int64)
    _arcs(den,ids,rows,ptr.copy(),out,True)
    return ids,ptr,out

@nb.njit(cache=True)
def _search(den,M,A,R,active,k,count,occupied,assignment,best,limit,saved,ids,ptr,edge):
    bound=0
    for j in range(len(den)):
        if assignment[j]>=0:
            bound+=A[j,assignment[j]]
        else:
            top=A[j,0]
            for v in range(1,den[j]):top=max(top,A[j,v])
            bound+=top
    if bound<=best[0]:return
    if k==count or best[1]>=limit:
        best[0]=bound
        return
    best[1]+=1
    i=M[k]
    order=np.argsort(-A[i,:den[i]])
    top=A[i,order[0]]
    for v in order:
        if bound+A[i,v]-top<=best[0]:break
        assignment[i]=v
        slot=ids[i]+v
        for u in range(ptr[slot],ptr[slot+1]):
            A[edge[u,0],edge[u,1]]-=edge[u,2]
        for t in active:
            if t%den[i]!=v:continue
            for j in range(len(den)):
                prev=occupied[t,j];x=R[t,k,j]
                saved[t,k,j]=prev
                if x>prev:
                    A[j,t%den[j]]-=x-prev
                    occupied[t,j]=x
        _search(den,M,A,R,active,k+1,count,occupied,assignment,best,limit,saved,ids,ptr,edge)
        for t in active:
            if t%den[i]!=v:continue
            for j in range(len(den)):
                prev=occupied[t,j];x=saved[t,k,j]
                if x<prev:
                    A[j,t%den[j]]+=prev-x
                    occupied[t,j]=x
        for u in range(ptr[slot],ptr[slot+1]):
            A[edge[u,0],edge[u,1]]+=edge[u,2]
        assignment[i]=-1

def make(doc,joint,which=None):
    if which is None:
        which=tr.DEFAULT[:5]+tuple(x for x in POS if x in joint.names)+tr.DEFAULT[5:]
    which=tuple(which)
    check(0<len(which)<=35 and len(set(which))==len(which),'marker names')
    # The old input checker constructs the complete five-axis kernel,
    # including widths, ranks and the h1 allocation. Here we allow a
    # remaining one-axis singleton in addition to a grouped pure marker.
    args,price=tr.pack(doc,joint,(-4,))
    mask=args[11]
    M=np.asarray([joint.names.index(x)for x in which],np.int64)
    den=args[-3]
    check(all(0<int(mask[i])<32 and int(mask[i])&(int(mask[i])-1)==0 for i in M),
          'pure supports only')
    axes=np.asarray([int(mask[i]).bit_length()-1 for i in M],np.int64)
    args=args[:-5]+(M,axes)+args[-3:]
    R=tr.kernel(*args)
    check(int(R.min())>=0 and int(R.max())<=10*L,'rebates')
    active=np.unique(args[3])
    return den,M,price,R,active

def solve(joint,packed,depths=None,limit=12000,show=False):
    den,M,A,R,active=packed
    ids,ptr,edge=_edges(joint,den,M)
    if depths is None:depths=tuple(d for d in (7,11,13,15,17,19,22) if d<=len(M))
    best=int(A.max(axis=1).sum())
    occupied=np.zeros((144,len(den)),np.int64)
    saved=np.empty_like(R)
    assignment=np.full(len(den),-1,np.int64)
    check(type(limit)==int and 1<=limit<=10**7,'node bound')
    for depth in depths:
        check(type(depth)==int and 0<depth<=len(M),'depth')
        top=np.zeros(2,np.int64)
        _search(den,M,A,R,active,0,depth,occupied,assignment,top,limit,saved,ids,ptr,edge)
        best=min(best,int(top[0]))
        if show:print('edges',depth,int(top[0]),int(top[1]),flush=True)
    return best

def discount(doc,joint,which=None,depths=None,limit=12000,show=False):
    best=solve(joint,make(doc,joint,which),depths,limit,show)
    if joint.limit is None:raw=sum(max(row)for row in joint.ages)
    else:raw=joint.limit(joint.names,dict(zip(joint.names,joint.ages)))
    charged=Fraction(raw,joint.scale)-joint.saving
    return max(Fraction(0),charged-Fraction(best*joint.total,L))
