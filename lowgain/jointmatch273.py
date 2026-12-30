"""Integer proof of uncapped backward matching in a hinge.
The optional LP only generates hints. Passing record=... does no optimization.
Use via checkgrove273.flatseq(...,joints=[Matching(record),...]).
"""
from fractions import Fraction
from collections import defaultdict
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
DEN=10**12

class Matching:
    supports_bundles=True
    limit=None
    def __init__(self,record=None,cut=1500000,prune=10000000,
                 margin=300000000,method='mix',show=False):
        self.record=record;self.show=show
        if record is not None:
            tag,cut,prune,margin,method,action=record
            assert tag=='h1'
        assert all(type(v)==int and v>=0 for v in (cut,prune,margin))
        self.cut=cut;self.prune=prune;self.margin=margin;self.method=method

    def start(self,group,ages,scale,total):
        self.names=list(group)
        self.D=[len(ages[m])for m in self.names]
        self.ages=[ages[m]for m in self.names]
        self.id={id(L):i for i,L in enumerate(self.ages)}
        self.scale=scale;self.total=total
        self.unit=(scale*total+DEN-1)//DEN
        self.minimum=(self.cut+1)*self.unit
        self.events=[]

    def slice(self,t,k,G,theta,use,r):
        if k*theta<self.minimum:return
        f=self.unit;floor=self.minimum
        need=theta
        src=[];dst=[]
        for L,a,h,b,q in use:
            if q<r:continue
            w=b*G
            v=min(w,need)
            if v*k>=floor:src.append((self.id[id(L)],v*k//f))
            if (w-v)*k>=floor:dst.append((self.id[id(L)],(w-v)*k//f))
            need-=v
        if src and dst:self.events.append((t,src,dst))

    def pairs(self):
        if hasattr(self.events,'aggregated'):return self.events.aggregated
        diff=[[max(L)-u for u in L]for L in self.ages]
        lim=self.margin*self.unit
        cap=defaultdict(int)
        for t,s,d in self.events:
            active=[(j,b) for j,b in d if diff[j][t%self.D[j]]<=lim]
            for i,a in s:
                for j,b in active:
                    if i!=j:cap[t,i,j]+=min(a,b)
        return {k:c for k,c in cap.items()if c>=self.prune}

    def assign(self,cap,action):
        # Unitless nonnegative fractions, scaled by DEN.
        amounts=defaultdict(int)
        X=defaultdict(int);Y=defaultdict(int)
        for t,i,j,q in action:
            assert all(type(k)==int for k in (t,i,j,q)) and q>=0
            assert (t,i,j) in cap
            z=min(q,DEN-X[t,i],DEN-Y[t,j])
            X[t,i]+=z;Y[t,j]+=z
            amounts[t,i,j]+=z*cap[t,i,j]
        return amounts

    def finish(self,main):
        cap=self.pairs()
        assert self.record is not None
        amounts=self.assign(cap,self.record[-1])
        prices=[[v*DEN for v in row]for row in self.ages]
        edges=defaultdict(lambda:defaultdict(int))
        for (t,i,j),v in amounts.items():
            a,b=t%self.D[i],t%self.D[j]
            charge=v*self.unit
            prices[j][b]-=charge
            assert prices[j][b]>=0
            edges[i,a,j][b]+=charge
        for (i,a,j),z in edges.items():prices[i][a]+=max(z.values())
        bill=sum(max(v)for v in prices) if self.limit is None else self.limit(self.names,dict(zip(self.names,prices)))
        result=Fraction(bill,self.scale*DEN)
        self.saving=max(Fraction(0),main-result)
        if self.show:print('events',len(self.events),'arcs',len(cap),'saving',float(self.saving/self.total),flush=True)
        return min(main,result)
