"""Exact pair allocation on the low component of a fixed policy list."""
from pathlib import Path
from collections import defaultdict
from fractions import Fraction as F
import gzip,json,sys
class Joint:
    supports_bundles=True
    limit=None
    def __init__(self,record=None,cut=2*10**5,show=False):
        # cut is in units of 1.e-12. An ignored edge cannot lower the price.
        self.new=record is None
        self.cut=cut if self.new else record[0]
        self.show=show
        self.vec={} if self.new else dict(record[1])
        assert type(self.cut)==int and self.cut>=0
    def start(self,group,ages,scale,total):
        self.scale=scale
        self.total=total
        self.den=(scale*total+10**12-1)//10**12
        self.age=ages
        self.names=list(ages)
        self.ids={id(ages[m]):i for i,m in enumerate(self.names)}
        self.count=0
        self.edges=[]
    def slice(self,t,k,G,threshold,use,r):
        prior=[];need=threshold
        f=self.den
        minimum=self.cut*f
        # Below-zero need is minus the preexisting excess.
        for by,adr,h,u,q in use:
            if q<r:continue
            b=u*G
            delta=b-max(0,need)
            if delta*k>minimum:
                ix=self.ids[id(by)]
                paid=delta*k//f;lost=max(0,-need)
                added=False
                for m,w,d in prior:
                    if w<=lost or d%len(by)==0:continue
                    cap=min(paid,(w-lost)*k//f)
                    if cap<=self.cut:continue
                    self.edges.append((self.count,m,ix,t,cap,paid))
                    added=True
                if added:self.count+=1
            if b*k>minimum:prior.append((self.ids[id(by)],b,len(by)))
            need-=b
            if need<=0 and (not prior or -need>=max(w for _,w,_ in prior)):break
    def finish(self,main):
        ages=[self.age[m].copy() for m in self.names]
        f=self.den
        assert not self.new
        paths=defaultdict(lambda:defaultdict(int))
        used=[];last=-1
        for index in sorted(self.vec):
            assert type(index)==int and 0<=index<len(self.edges)
            amt=self.vec[index]
            assert type(amt)==int and amt>=0
            group,i,j,t,cap,limit=self.edges[index]
            if last!=group:remaining=limit;last=group
            amt=min(amt,cap,remaining)
            if not amt:continue
            remaining-=amt
            a=t%len(ages[i]);b=t%len(ages[j])
            ages[j][b]-=amt*f
            assert ages[j][b]>=0
            paths[i,a,j][b]+=amt*f
            used.append((index,amt))
        for (i,a,j),d in paths.items():ages[i][a]+=max(d.values())
        if self.limit is None:result=F(sum(max(r)for r in ages),self.scale)
        else:result=F(self.limit(self.names,dict(zip(self.names,ages))),self.scale)
        self.record=[self.cut,used]
        self.saving=main-min(main,result)
        if self.show:print('pair',self.count,len(self.edges),len(used),'saved',float(self.saving/self.total),flush=True)
        return min(main,result)
