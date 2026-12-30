"""Additional disjoint integer transfers from unused hinge capacities.

Recompute outward bounds for all hinges, including bars omitted by the
h1 seed. All quantities here are measured after division by policy weight.
"""
import numpy as np
import numba as nb
from triggerfee273 import P,L

@nb.njit(cache=True)
def residual(n,R,wt,pt,order,priority,N,width,quant,step,Q,mask,axis,gs,
             markers,axes,den,frac,cut,donors,rank,sortmode):
    size=len(donors)
    pay=np.zeros((144,size,n),np.int64)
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
                    if not anydonor or not nd:continue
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
                            left[i]-=value;right[m]-=value
                            if not left[i]:break
            zmax|=bit
    return pay
