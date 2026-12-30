"""Exact residual matching on a branch of assigned addresses."""
from fractions import Fraction
import numpy as np
import numba as nb
from checkpolicy273 import check
import edgefee273 as edge
import triggerfee273 as tr
import unionfee273 as union
P=tr.P
L=tr.L
from idlekernel273 import residual

@nb.njit(cache=True)
def _search(den,M,A,R,active,k,count,occupied,assignment,best,limit,saved,ids,ptr,arcs,
           U,alive,history,original,orders,loc,values,bound,ptr0,items,chosen):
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
        # A known absent donor can pay a secondary transfer.
        for e in range(ptr0[k],ptr0[k+1]):
            t=items[e,0]
            if t%den[i]==v:continue
            j=items[e,1]
            old=chosen[t,j];x=items[e,2];prev=occupied[t,j]
            chosen[t,j]+=x
            A[j,t%den[j]]-=max(prev,old+x)-max(prev,old)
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
                    A[j,t%den[j]]-=max(z,chosen[t,j])-max(prev,chosen[t,j])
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
            _search(den,M,A,R,active,k+1,count,occupied,assignment,best,limit,saved,ids,ptr,arcs,
                   U,alive,history,original,orders,loc,values,nextbound,ptr0,items,chosen)
        for t in active:
            if t%den[i]!=v:continue
            alive[t]=history[t,k]
            for j in range(len(den)):
                if not R[t,k,j]:continue
                prev=occupied[t,j];x=saved[t,k,j]
                if x<prev:
                    A[j,t%den[j]]+=max(prev,chosen[t,j])-max(x,chosen[t,j])
                    occupied[t,j]=x
        for u in range(ptr[slot],ptr[slot+1]):
            A[arcs[u,0],arcs[u,1]]+=arcs[u,2]
        for e in range(ptr0[k],ptr0[k+1]):
            t=items[e,0]
            if t%den[i]==v:continue
            j=items[e,1]
            old=chosen[t,j];x=items[e,2];prev=occupied[t,j]
            chosen[t,j]-=x
            A[j,t%den[j]]+=max(prev,old)-max(prev,old-x)
        assignment[i]=-1

def solve(doc,joint,packed,extra,depths=None,limit=12000,show=False,warm=0):
    den,M,A,R,active=packed
    ids,ptr,arcs=edge._edges(joint,den,M)
    U,ptr0,items=extra
    chosen=np.zeros((144,len(den)),np.int64)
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
        _search(den,M,A,R,active,0,depth,occupied,assignment,top,limit,saved,ids,ptr,arcs,
               U,alive,history,original,orders,loc,values,start,ptr0,items,chosen)
        best=min(best,int(top[0]))
        if show:print('idle',depth,int(top[0]),int(top[1]),flush=True)
    return best

MIX=(352,880,660,330,462,616,210)
def default_order(joint):
    pure=tr.DEFAULT[:5]+tuple(x for x in edge.POS if x in joint.names)+tr.DEFAULT[5:]
    keep=tuple(v for v in pure if v not in (1008,-19,-21,-24,-6))
    return pure,keep[:11]+tuple(v for v in MIX if v in joint.names)+keep[11:]

def make(doc,joint,plan=None,mode=3):
    pure,initial=default_order(joint)
    if plan is None:plan=initial
    plan=tuple(plan)
    check(0<len(plan)<=44 and len(set(plan))==len(plan),'additional donor names')
    check(type(mode)==int and 0<=mode<=4,'receiver ordering')
    args,A=tr.pack(doc,joint,(-4,))
    den=args[-3]
    M=np.asarray([joint.names.index(v)for v in plan],np.int64)
    inner=np.asarray([joint.names.index(v)for v in pure],np.int64)
    mask=args[11]
    check(all(0<int(mask[i])<32 and int(mask[i])&(int(mask[i])-1)==0 for i in inner),
          'pure supports only')
    axes=np.asarray([int(mask[i]).bit_length()-1 for i in inner],np.int64)
    charges=tr.kernel(*(args[:-5]+(inner,axes)+args[-3:]))
    check(int(charges.min())>=0 and int(charges.max())<=10*L,'rebates')
    R=np.zeros((144,len(plan),len(den)),np.int64)
    U=np.zeros((144,len(plan)),np.int64)
    active=np.unique(args[3])
    bounds=union.bounds(doc,joint,inner,active)
    for col,v in enumerate(plan):
        if v not in pure:continue
        idx=pure.index(v)
        R[:,col]=charges[:,idx]
        U[:,col]=bounds[:,idx]
    # Non-trigger donors have zero R and U. This leaves the trigger
    # product unchanged. They may still participate in directed edges.
    T=np.arange(144)
    high=A.max(axis=1)
    priority=np.array([high[j]-A[j,T%z]for j,z in enumerate(den)]).T.copy()
    if mode==2:priority[:,M]-=100000000
    if mode>=3:priority-=high//(100 if mode==3 else 10)
    payments=residual(*args,M,priority,mode)
    check(int(payments.min())>=0 and int(payments.max())<=10*L and
          int(payments.sum())<10**16,'secondary amounts')
    t,k,j=np.nonzero(payments)
    order=np.argsort(k)
    rows=np.c_[t,j,payments[t,k,j]][order]
    ptr=np.r_[0,np.cumsum(np.bincount(k,minlength=len(M)))]
    return (den,M,A,R,active),(U,ptr,rows)

def discount(doc,joint,plan=None,depths=None,limit=12000,show=False,mode=None,warm=0):
    h=doc[0][0]
    if mode is None:mode=3 if h in (1,2)else 0
    packed,extra=make(doc,joint,plan,mode)
    if depths is None:
        trial=(13,17,19) if h==1 else ((12,15,17) if h==2 else (13,17,19,21))
        depths=tuple(d for d in trial if d<=len(packed[1]))
    best=solve(doc,joint,packed,extra,depths,limit,show,warm)
    if joint.limit is None:raw=sum(max(row)for row in joint.ages)
    else:raw=joint.limit(joint.names,dict(zip(joint.names,joint.ages)))
    charged=Fraction(raw,joint.scale)-joint.saving
    return max(Fraction(0),charged-Fraction(best*joint.total,L))
