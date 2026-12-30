"""Exact lower bounds on combined pure-trigger rebates.
Same public discount(doc,joint) contract as edgefee273.
"""
from fractions import Fraction
import numpy as np
import numba as nb
from checkpolicy273 import check
import edgefee273 as edge
import triggerfee273 as tr
P=tr.P
L=tr.L

@nb.njit(cache=True)
def _search(den,M,A,R,active,k,count,occupied,assignment,best,limit,saved,ids,ptr,edge,U,alive,history):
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
            a=alive[t]
            b=P-U[t,k]
            for j in range(len(den)):
                prev=occupied[t,j];x=R[t,k,j]
                saved[t,k,j]=prev
                if x>0:
                    # Divide before multiplying high words, since a cumulative
                    # rebate may exceed 9e12 in units of 1/L.
                    left=(prev//P)*b+(prev%P)*b//P
                    right=(x//P)*a+(x%P)*a//P
                    z=max(x+left,prev+right)
                    if z>prev:
                        A[j,t%den[j]]-=z-prev
                        occupied[t,j]=z
            history[t,k]=a
            alive[t]=a*b//P
        _search(den,M,A,R,active,k+1,count,occupied,assignment,best,limit,saved,ids,ptr,edge,U,alive,history)
        for t in active:
            if t%den[i]!=v:continue
            alive[t]=history[t,k]
            for j in range(len(den)):
                prev=occupied[t,j];x=saved[t,k,j]
                if x<prev:
                    A[j,t%den[j]]+=prev-x
                    occupied[t,j]=x
        for u in range(ptr[slot],ptr[slot+1]):
            A[edge[u,0],edge[u,1]]+=edge[u,2]
        assignment[i]=-1

def bounds(doc,joint,M,active):
    key,_,pol=doc[:3]
    names=tuple(sorted(pol[0][-1]))
    group,block,A,_,_=tr.prep(names,tr.S[len(key)-1:])
    pts=dict(tr.points(key,partial=True))
    U=np.zeros((144,len(M)),np.int64)
    for k,i in enumerate(M):
        name=joint.names[i]
        j=group[name][1].bit_length()-1
        u=block[j][name][2]
        for t in active:
            den=max(1,pts[int(t)][j]-1)*A[j]
            U[t,k]=min(P,(u*P+den-1)//den)
    return U

def solve(doc,joint,packed,depths=None,limit=12000,show=False,warm=0):
    den,M,A,R,active=packed
    ids,ptr,arcs=edge._edges(joint,den,M)
    U=bounds(doc,joint,M,active)
    if depths is None:depths=tuple(d for d in (7,11,13,15,17,19,22) if d<=len(M))
    best=int(A.max(axis=1).sum())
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
        _search(den,M,A,R,active,0,depth,occupied,assignment,top,limit,saved,ids,ptr,arcs,U,alive,history)
        best=min(best,int(top[0]))
        if show:print('union',depth,int(top[0]),int(top[1]),flush=True)
    return best

def discount(doc,joint,which=None,depths=None,limit=12000,show=False,warm=0):
    best=solve(doc,joint,edge.make(doc,joint,which),depths,limit,show,warm)
    if joint.limit is None:raw=sum(max(row)for row in joint.ages)
    else:raw=joint.limit(joint.names,dict(zip(joint.names,joint.ages)))
    charged=Fraction(raw,joint.scale)-joint.saving
    return max(Fraction(0),charged-Fraction(best*joint.total,L))
