"""Incremental maximization of exact union and edge rebates."""
from fractions import Fraction
import numpy as np
import numba as nb
from checkpolicy273 import check
import edgefee273 as edge
import triggerfee273 as tr
import unionfee273 as union
P=tr.P
L=tr.L
PLAN=(-4,-14,-3,-1,-2,180,126,-18,-13,-15,198,-16,336,240,-20,-17,-24,396,-21,-6,-19,1008,-22,-9)

@nb.njit(cache=True)
def _visit(den,M,A,R,active,k,count,occupied,assignment,best,limit,saved,ids,ptr,arcs,
           U,alive,history,original,orders,loc,values,bound):
    if bound<=best[0]:return
    if k==count or best[1]>=limit:
        best[0]=bound
        return
    best[1]+=1
    i=M[k]
    order=np.argsort(-A[i,:den[i]])
    top=values[k,i]
    for v in order:
        if bound+A[i,v]-top<=best[0]:break
        assignment[i]=v
        slot=ids[i]+v
        for u in range(ptr[slot],ptr[slot+1]):
            A[arcs[u,0],arcs[u,1]]-=arcs[u,2]
        for t in active:
            if t%den[i]!=v:continue
            a=alive[t]
            b=P-U[t,k]
            for j in range(len(den)):
                x=R[t,k,j]
                if not x:continue
                prev=occupied[t,j]
                saved[t,k,j]=prev
                z=max(x+prev*b//P,prev+x*a//P)
                if z>prev:
                    A[j,t%den[j]]-=z-prev
                    occupied[t,j]=z
            history[t,k]=a
            alive[t]=a*b//P
        nextbound=0
        for j in range(len(den)):
            a=assignment[j]
            if a>=0:
                val=A[j,a]
            else:
                a=loc[k,j]
                val=A[j,a]
                if val<values[k,j]:
                    for r in range(den[j]):
                        u=orders[j,r]
                        if original[j,u]<=val:break
                        if A[j,u]>val:
                            a=u
                            val=A[j,u]
            loc[k+1,j]=a
            values[k+1,j]=val
            nextbound+=val
        if nextbound>best[0]:
            _visit(den,M,A,R,active,k+1,count,occupied,assignment,best,limit,saved,ids,ptr,arcs,
                   U,alive,history,original,orders,loc,values,nextbound)
        for t in active:
            if t%den[i]!=v:continue
            alive[t]=history[t,k]
            for j in range(len(den)):
                if not R[t,k,j]:continue
                prev=occupied[t,j];x=saved[t,k,j]
                if x<prev:
                    A[j,t%den[j]]+=prev-x
                    occupied[t,j]=x
        for u in range(ptr[slot],ptr[slot+1]):
            A[arcs[u,0],arcs[u,1]]+=arcs[u,2]
        assignment[i]=-1

def solve(doc,joint,packed,depths=None,limit=12000,show=False,warm=0):
    den,M,A,R,active=packed
    ids,ptr,arcs=edge._edges(joint,den,M)
    U=union.bounds(doc,joint,M,active)
    check(0<=int(U.min())<=int(U.max())<=P,'trigger ceiling')
    check(int(R.sum(axis=1).max())*P<2**63,'scaled rebate')
    if depths is None:depths=tuple(d for d in (7,11,13,15,17,19,22) if d<=len(M))
    original=A.copy()
    orders=np.full(A.shape,-1,np.int64)
    for j,d in enumerate(den):orders[j,:d]=np.argsort(-A[j,:d])
    loc=np.empty((len(M)+1,len(den)),np.int64)
    values=np.empty_like(loc)
    loc[0]=orders[:,0]
    values[0]=A[np.arange(len(den)),loc[0]]
    start=best=int(values[0].sum())
    occupied=np.zeros((144,len(den)),np.int64)
    saved=np.empty_like(R)
    assignment=np.full(len(den),-1,np.int64)
    alive=np.full(144,P,np.int64)
    history=np.empty_like(U)
    check(type(limit)==int and 1<=limit<=10**7,'node bound')
    check(type(warm)==int and 0<=warm<=L,'initial reduction')
    for ix,depth in enumerate(depths):
        check(type(depth)==int and 0<depth<=len(M),'depth')
        top=np.zeros(2,np.int64)
        if ix and warm:top[0]=max(0,best-warm)
        _visit(den,M,A,R,active,0,depth,occupied,assignment,top,limit,saved,ids,ptr,arcs,
               U,alive,history,original,orders,loc,values,start)
        best=min(best,int(top[0]))
        if show:print('quick',depth,int(top[0]),int(top[1]),flush=True)
    return best

def discount(doc,joint,which=None,depths=None,limit=12000,show=False,warm=0):
    best=solve(doc,joint,edge.make(doc,joint,which),depths,limit,show,warm)
    if joint.limit is None:raw=sum(max(row)for row in joint.ages)
    else:raw=joint.limit(joint.names,dict(zip(joint.names,joint.ages)))
    charged=Fraction(raw,joint.scale)-joint.saving
    return max(Fraction(0),charged-Fraction(best*joint.total,L))
