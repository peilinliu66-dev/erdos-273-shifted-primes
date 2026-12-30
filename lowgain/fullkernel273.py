"""Additional disjoint integer transfers from unused hinge capacities.

Recompute outward bounds for all hinges, including bars omitted by the
h1 seed. All quantities here are measured after division by policy weight.
"""
import numpy as np
import numba as nb
from triggerfee273 import P,L

@nb.njit(cache=True)
def conditioned(n,R,wt,pt,order,priority,N,width,quant,step,Q,mask,axis,gs,
             markers,axes,den,frac,cut,donors,rank,sortmode,places,counts):
    maxh=counts.max()
    block=np.zeros((5,144,1<<(maxh+1)),np.int64)
    edge=np.zeros((maxh,maxh),np.int64)
    amin=np.zeros(maxh,np.int64);bmin=np.zeros(maxh,np.int64)
    F=np.zeros(1<<maxh,np.int64);G=np.zeros(1<<maxh,np.int64)
    low=np.zeros(1<<maxh,np.int64)
    for j in range(maxh):
        for v in range(1<<j,1<<maxh,2<<j):low[v]=j
    mem=np.zeros(1<<maxh,np.int64)
    size=len(donors)
    pay=np.zeros((144,size,n),np.int64)
    back=np.zeros_like(pay)
    loc=np.full(n,-1,np.int64)
    for k in range(size):loc[donors[k]]=k
    prob=np.zeros(32,np.int64);cap=np.zeros(32,np.int64)
    present=np.zeros(129,np.int64)
    work=np.empty(n,np.int64);bars=np.empty(n,np.int64);lens=np.empty(n,np.int64)
    left=np.empty(n,np.int64);right=np.empty(n,np.int64)
    a=np.empty(n,np.int64);b=np.empty(n,np.int64)
    src=np.empty(n,np.int64);dst=np.empty(n,np.int64)
    for k,t in enumerate(pt):
        zmax=0
        prob[0]=wt[k,0];cap[0]=wt[k,1]
        for j in order[k]:
            short=places[j]
            h=counts[j]
            bit=1<<j
            unit=axis[j]*R[k,j]*gs
            vlo=unit//P
            vhi=(unit+P-1)//P
            theta=axis[j]*R[k,j]*(N[k,j]-gs)
            alpha=N[k,j]*P//(R[k,j]*gs)
            gamma=(N[k,j]*P+R[k,j]*gs-1)//(R[k,j]*gs)
            for z in range(32):
                if z&~zmax:continue
                mass=prob[z];upper=cap[z]
                prob[z|bit]=mass*alpha//P
                cap[z|bit]=(upper*gamma+P-1)//P
                prob[z]=mass*(P-gamma)//P
                cap[z]=(upper*(P-alpha)+P-1)//P
                if not mass or not theta:continue
                cnt=0;present[:]=0
                for i in priority[k]:
                    if width[j,i]==0 or mask[i]&~(z|bit):continue
                    work[cnt]=i
                    bars[cnt]=width[j,i]*N[k,j]
                    lens[cnt]=quant[j,i]
                    present[lens[cnt]]=1
                    cnt+=1
                prev=0
                for q in range(1,129):
                    if not present[q]:continue
                    diff=step[j,q]-prev
                    prev=step[j,q]
                    weight=mass*(diff*P//Q[j])//P
                    if not weight:continue
                    upperw=(upper*((diff*P+Q[j]-1)//Q[j])+P-1)//P
                    need=theta;ns=0;nd=0;anydonor=False
                    for x in range(cnt):
                        if lens[x]<q:continue
                        i=work[x]
                        used=min(need,bars[x]);need-=used
                        paid=bars[x]-used
                        if used:
                            src[ns]=i;ns+=1
                            left[i]=weight*(used//vhi)//P
                            a[i]=upperw*((used+vlo-1)//vlo)
                            if loc[i]>=0 and left[i]:anydonor=True
                        if paid:
                            dst[nd]=i;nd+=1
                            right[i]=weight*(paid//vhi)//P
                            b[i]=upperw*((paid+vlo-1)//vlo)
                    if not ns or not nd:continue
                    edge[:,:]=0
                    amin[:]=0;bmin[:]=0
                    for l in range(ns):
                        i=src[l]
                        if a[i]<(cut+1)*P:continue
                        for y in range(nd):
                            m=dst[y]
                            if b[m]<(cut+1)*P:continue
                            factor=frac[t,i,m]
                            if not factor:continue
                            value=(min(a[i],b[m])+P-1)//P
                            used=(value*factor+P-1)//P
                            left[i]-=used;right[m]-=used
                            if short[i]>=0 and short[m]>=0:
                                edge[short[i],short[m]]+=used
                    if sortmode:
                        for y in range(1,nd):
                            m=dst[y];l=y
                            while l and rank[t,dst[l-1]]>rank[t,m]:
                                dst[l]=dst[l-1];l-=1
                            dst[l]=m
                    for l in range(ns):
                        i=src[l]
                        if loc[i]<0 or left[i]<=0:continue
                        for y in range(nd):
                            m=dst[y]
                            if m==i or right[m]<=0:continue
                            value=min(left[i],right[m])
                            pay[t,loc[i],m]+=value
                            if loc[m]>=0:back[t,loc[m],i]+=value
                            left[i]-=value;right[m]-=value
                            if short[i]>=0 and short[m]>=0:
                                edge[short[i],short[m]]+=value
                            if not left[i]:break
                    for l in range(ns):
                        i=src[l]
                        if loc[i]>=0 or left[i]<=0:continue
                        for y in range(nd):
                            m=dst[y]
                            if loc[m]<0 or right[m]<=0:continue
                            value=min(left[i],right[m])
                            back[t,loc[m],i]+=value
                            left[i]-=value;right[m]-=value
                            if not left[i]:break
                    anyright=False
                    for l in range(ns):
                        i=src[l]
                        if short[i]>=0:amin[short[i]]=left[i]
                    for y in range(nd):
                        m=dst[y]
                        if short[m]>=0:
                            bmin[short[m]]=right[m]
                            anyright=True
                    if not anyright:continue
                    for x in range(h):
                        bitx=1<<x
                        for sub in range(bitx):
                            if sub:
                                y=low[sub]
                                mem[sub]=mem[sub&(sub-1)]+edge[x,y]+edge[y,x]
                            a0=mem[sub]
                            F[sub+bitx]=F[sub]+amin[x]+a0
                            G[sub+bitx]=G[sub]+bmin[x]+a0
                        y=bitx<<1
                        for sub in range(1,y):
                            block[j,t,y+sub]+=max(0,min(G[sub],F[y-1-sub]))
            zmax|=bit
    return pay,block,back
