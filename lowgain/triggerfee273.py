"""Integer complement rebates after an h1 matching.

Given the same ordinary five-axis policy and the already evaluated Matching,
discount(doc, joint) is a Fraction that can be subtracted from compute's
gross numerator. No optimizer, external hints, new floats, or high-stage
adjustments. Assumes no pin and the usual integer-width low computation.
"""
from fractions import Fraction
from math import prod,lcm
from collections import defaultdict
import numpy as np
import numba as nb
from jointmatch273 import DEN,Matching
from checkpolicy273 import check
from intlow273 import basis,points,prep,S

L=10**12
P=10**6
DEFAULT=(-4,-14,-3,-1,-2,-18,-13,-15,-16,-19,-20,-21,-24,-17,-6,-22,-9)

@nb.njit(cache=True)
def kernel(n,R,wt,pt,order,priority,N,width,quant,step,Q,mask,axis,gs,
           markers,axes,den,frac,cut):
    m=len(markers)
    pay=np.zeros((144,m,n),np.int64)
    loc=np.full(n,-1,np.int64)
    cost=np.zeros(m,np.int64)
    theta=np.zeros(5,np.int64)
    lo=np.zeros(5,np.int64);hi=np.zeros(5,np.int64)
    alpha=np.zeros(5,np.int64);gamma=np.zeros(5,np.int64)
    score=np.zeros(5,np.int64)
    prob=np.zeros(32,np.int64);cap=np.zeros(32,np.int64)
    coeff=np.zeros(m,np.int64)
    work=np.empty(n,np.int64);bars=np.empty(n,np.int64)
    lens=np.empty(n,np.int64);total=np.empty(n,np.int64)
    present=np.zeros(129,np.int64)
    src=np.empty(n,np.int64);spent=np.empty(n,np.int64)
    for u in range(m):loc[markers[u]]=u
    for k in range(len(pt)):
        t=pt[k]
        for j in range(5):
            unit=axis[j]*R[k,j]*gs
            lo[j]=unit//P
            hi[j]=(unit+P-1)//P
            theta[j]=axis[j]*R[k,j]*(N[k,j]-gs)
            alpha[j]=N[k,j]*P//(R[k,j]*gs)
            gamma[j]=(N[k,j]*P+R[k,j]*gs-1)//(R[k,j]*gs)
            score[j]=0
        for u in range(m):
            p=axes[u];i=markers[u]
            cost[u]=max(0,min(P,(width[p,i]*N[k,p]-theta[p])//hi[p]))
            score[p]+=cost[u]*(144//den[i])
        # Initial pure charges. Higher score is earlier, ties by axis.
        for u in range(m):
            p=axes[u]
            if not cost[u]:continue
            for v in range(m):
                j=axes[v]
                if score[p]>score[j] or (score[p]==score[j] and p<j):
                    pay[t,u,markers[v]]+=(wt[k,0]*cost[v]//P)*cost[u]//P
        zmax=0
        prob[0]=wt[k,0];cap[0]=wt[k,1]
        for j in order[k]:
            b=1<<j
            for z in range(32):
                if z&~zmax:continue
                mass=prob[z];upper=cap[z]
                prob[z|b]=mass*alpha[j]//P
                cap[z|b]=(upper*gamma[j]+P-1)//P
                prob[z]=mass*(P-gamma[j])//P
                cap[z]=(upper*(P-alpha[j])+P-1)//P
                if not mass:continue
                any_trigger=False
                for u in range(m):
                    p=axes[u]
                    if p==j or (z>>p)&1:cred=0
                    elif (zmax>>p)&1:
                        # This earlier axis was inactive. Its reference mass
                        # is positive because the downward mass here is positive.
                        cred=min(P,cost[u]*P//(P-alpha[p]))
                    else:cred=cost[u]
                    coeff[u]=cred
                    if cred:any_trigger=True
                if not any_trigger:continue
                cnt=0
                present[:]=0
                for i in priority[k]:
                    if width[j,i]==0 or mask[i]&~(z|b):continue
                    work[cnt]=i
                    bars[cnt]=width[j,i]*N[k,j]
                    lens[cnt]=quant[j,i]
                    present[lens[cnt]]=1
                    total[cnt]=0
                    cnt+=1
                prev=0
                for q in range(1,129):
                    if not present[q]:continue
                    diff=step[j,q]-prev
                    prev=step[j,q]
                    weight=mass*(diff*P//Q[j])//P
                    if not weight:continue
                    upperw=(upper*((diff*P+Q[j]-1)//Q[j])+P-1)//P
                    num=0
                    need=theta[j]
                    for x in range(cnt):
                        if lens[x]<q:continue
                        i=work[x]
                        used=min(need,bars[x]);need-=used
                        width0=bars[x]-used
                        paid=width0//hi[j]
                        if paid:
                            high=(width0+lo[j]-1)//lo[j]
                            if upperw*high>=(cut+1)*P:
                                for v in range(num):
                                    # Upper bounds for every actual transfer.
                                    p=frac[t,src[v],i]
                                    if p:paid-=(p*min(high,spent[v])+P-1)//P
                            if loc[i]>=0:paid-=cost[loc[i]]
                            if paid>0:total[x]+=weight*paid//P
                        if used:
                            val=(used+lo[j]-1)//lo[j]
                            if upperw*val>=(cut+1)*P:
                                src[num]=i;spent[num]=val;num+=1
                for u in range(m):
                    if not coeff[u]:continue
                    for x in range(cnt):
                        if total[x]:
                            pay[t,u,work[x]]+=total[x]*coeff[u]//P
            zmax|=b
    return pay

@nb.njit(cache=True)
def search(den,M,A,R,active,k,count,occupied,assignment,best,limit,saved):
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
        for t in active:
            if t%den[i]!=v:continue
            for j in range(len(den)):
                prev=occupied[t,j];x=R[t,k,j]
                saved[t,k,j]=prev
                if x>prev:
                    A[j,t%den[j]]-=x-prev
                    occupied[t,j]=x
        search(den,M,A,R,active,k+1,count,occupied,assignment,best,limit,saved)
        for t in active:
            if t%den[i]!=v:continue
            for j in range(len(den)):
                prev=occupied[t,j];x=saved[t,k,j]
                if x<prev:
                    A[j,t%den[j]]+=prev-x
                    occupied[t,j]=x
        assignment[i]=-1

def pack(doc,obj,which):
    check(type(obj) is Matching and obj.record[0]=='h1' and DEN==L,'h1 proof')
    key,removed,pol=doc[:3]
    check(removed==[] and all(len(o)==5 for _,_,_,o,_ in pol),'ordinary policy')
    names=tuple(sorted(pol[0][-1]))
    group,block,A,_,_=prep(names,S[len(key)-1:])
    pts=dict(points(key,partial=True))
    gs,Z=basis(pol,pts)
    check(obj.names==list(group) and obj.scale==Z*prod(A)
          and obj.total==sum(v[1]for v in pol),'same unpinned evaluation')
    check(0<gs<=10**7 and 0<min(A)<=max(A)<=10**10
          and 0<len(pol)<=10**7 and 0<=obj.cut<=L,'scaling')
    n=len(group)
    check(0<n<=400 and 0<len(which)<=35 and len(set(which))==len(which),'trigger set')
    d=np.array(obj.D,np.int64)
    check(all(1<=x<=144 and not 144%x for x in obj.D),'address moduli')
    loc={x:i for i,x in enumerate(obj.names)}
    mark=np.array([loc[x]for x in which],np.int64)
    axes=[]
    for tag in which:
        mod,h,e,u=group[tag]
        check(tag<0 and 0<h<32 and h&(h-1)==0 and u>0,'pure group')
        axes.append(h.bit_length()-1)
    mask=np.array([h for _,h,_,_ in group.values()],np.int64)
    axis=np.array(A,np.int64)
    width=np.zeros((5,n),np.int64)
    quant=np.zeros_like(width)
    step=np.zeros((5,129),np.int64)
    H=prod(A);Q=[]
    for j in range(5):
        X=H//A[j];terms=sorted({v[3]for v in block[j].values()})
        q=lcm(*(X//v for v in terms))
        check(1<=q<2**31 and not X%q and 1<=len(terms)<=128,'rank units')
        Q.append(q)
        ind={v:k+1 for k,v in enumerate(terms)}
        for v,r in ind.items():
            check(0<v<=X and v%(X//q)==0,'rank positions')
            step[j,r]=v//(X//q)
        for m,(mod,a,u,v)in block[j].items():
            check(0<u<=2*A[j] and a==group[m][1]^(1<<j),'width')
            width[j,loc[m]]=u;quant[j,loc[m]]=ind[v]
    R=[];pt=[];N=[];wt=[];order=[];priority=[]
    for t,w,g,o,pr in pol:
        r=pts[t]
        v=[x[0]*(gs//x[1]) if isinstance(x,list) else x*(gs//100) for x in g]
        v=[min(y,i*gs)for y,i in zip(v,r)]
        check(0<=t<144 and tuple(sorted(pr))==names and len(names)==n and
              all(1<=r[j]<=11 and gs<=v[j]<=gs*r[j] and
                  A[j]*r[j]*gs>=100*P and A[j]*r[j]*(v[j]-gs)<2**63
                  for j in range(5)),'integer domain')
        R.append(r);pt.append(t);N.append(v)
        wt.append((w*L//obj.total,(w*L+obj.total-1)//obj.total))
        order.append(o);priority.append([loc[x]for x in pr])
    cap=obj.pairs()
    amounts=obj.assign(cap,obj.record[-1])
    frac=np.zeros((144,n,n),np.int64)
    A0=[[v*L for v in row]for row in obj.ages]
    edges=defaultdict(lambda:defaultdict(int))
    for (t,i,j),x in amounts.items():
        q,r=divmod(x,cap[t,i,j])
        check(not r and 0<=q<=L,'transfer fraction')
        frac[t,i,j]=(q*P+L-1)//L
        u,v=t%obj.D[i],t%obj.D[j]
        amount=x*obj.unit
        A0[j][v]-=amount
        edges[i,u,j][v]+=amount
    for (i,u,j),vals in edges.items():A0[i][u]+=max(vals.values())
    price=np.zeros((n,144),np.int64)
    size=obj.scale*obj.total
    for i,row in enumerate(A0):
        scaled=[(x+size-1)//size for x in row]
        check(0<=min(scaled)<=max(scaled)<100*L,'h1 price range')
        price[i,:len(row)]=scaled
    inputs=[np.asarray(a,np.int64)for a in (R,wt,pt,order,priority,N)]
    args=(n,*inputs,width,quant,step,np.asarray(Q,np.int64),mask,axis,gs,
          mark,np.asarray(axes,np.int64),d,frac,obj.cut)
    return args,price

def discount(doc,joint,which=DEFAULT,depths=(8,11,14,17),limit=12000,show=False):
    args,price=pack(doc,joint,which)
    R=kernel(*args)
    d=args[-3];M=args[-5]
    active=np.unique(args[3])
    # At this point every quantity in R is a lower bound in units 1/L.
    check(int(R.min())>=0 and int(R.max())<=10*L,'rebate range')
    # Prices in each column of a label can only decrease.
    best=int(price.max(axis=1).sum())
    occupied=np.zeros((144,len(d)),np.int64)
    saved=np.empty_like(R)
    assignment=np.full(len(d),-1,np.int64)
    check(type(limit)==int and 1<=limit<=10**7,'branch count')
    for depth in depths:
        check(type(depth)==int and 0<depth<=len(M),'branch depth')
        top=np.zeros(2,np.int64)
        search(d,M,price,R,active,0,depth,occupied,assignment,top,limit,saved)
        best=min(best,int(top[0]))
        if show:print('trigger',depth,int(top[0]),int(top[1]),flush=True)
    if joint.limit is None:raw=sum(max(row)for row in joint.ages)
    else:raw=joint.limit(joint.names,dict(zip(joint.names,joint.ages)))
    charged=Fraction(raw,joint.scale)-joint.saving
    return max(Fraction(0),charged-Fraction(best*joint.total,L))
