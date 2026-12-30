"""Integer-only recovery of a feasible fractional matching for every local hinge."""
from collections import defaultdict
from fractions import Fraction as F
from time import perf_counter
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
class Peeling:
    supports_bundles=True
    limit=None
    def __init__(self,hints,cut=35,show=False):
        self.rounds,self.names,self.I,self.J,self.plans=hints
        self.record=hints
        assert type(self.rounds)==int and 0<=self.rounds<=100
        self.cut=cut;self.show=show
    def start(self,group,ages,scale,total):
        self.scale=scale;self.total=total
        self.min=(self.cut*scale*total+10**12-1)//10**12
        assert sorted(self.names)==sorted(ages)
        self.ids={id(ages[m]):i for i,m in enumerate(self.names)}
        self.ages=[ages[m]for m in self.names]
        self.d=list(map(len,self.ages));self.cur=0
        self.corrections=defaultdict(int)
        self.edge=defaultdict(lambda:defaultdict(int))
        self.count=0
    def advance(self,t,w,pr):
        hint=self.plans[self.cur];self.cur+=1
        self.skip=hint is None
        if self.skip:return
        Y,E=hint
        assert len(Y)==len(self.names)and len(self.I)==len(self.J)==len(E)
        assert all(type(x)==int for x in Y+E)
        q={}
        for a,b,z in zip(self.I,self.J,E):
            assert type(a)==type(b)==int and 0<=a<len(Y) and 0<=b<len(Y) and a!=b
            v=Y[b]-z
            if v>=min(Y[a],Y[b]):continue
            h=(min(a,b),max(a,b))
            if h not in q or q[h][0]>v:q[h]=(v,a,b)
        self.Y=Y
        self.rank={self.names[i]:i for i in range(len(Y))}
        pos={self.rank[v]:j for j,v in enumerate(pr)}
        pred=defaultdict(list)
        for (a,b),(u,i,j) in q.items():
            if pos[a]>pos[b]:a,b=b,a
            pred[b].append((u,a,i,j))
        self.pred={i:sorted(v)for i,v in pred.items()}
    def slice(self,t,k,G,threshold,use,r):
        if self.skip or threshold*k<self.min:return
        # Actual width and original charge are computed from the cleared integers.
        b={};edges={};base={};need=threshold
        for by,adr,h,u,q in use:
            if q<r:continue
            i=self.ids[id(by)];w=u*G
            assert i not in b and w>0
            b[i]=w
            v=min(w,need)
            base[i]=w-v;need-=v
            if i in self.pred:
                z=[s for s in self.pred[i]if s[1]in b]
                if z:edges[i]=z
        if not edges or need>0:return
        Y=self.Y;remain=b.copy();th=threshold
        initial=[];pre=0;best=None
        for step in range(self.rounds+1):
            raw=pre;pay={};extra=initial.copy()
            above=-th;cp=None
            for j,x in remain.items():
                fee=max(0,above+x)-max(0,above)
                if above+x>0 and cp is None:cp=Y[j]
                if fee and j in edges:
                    over=max(0,above)
                    for v,i,a,h in edges[j]:
                        z=min(fee,remain[i]-over)
                        if z<=0:continue
                        extra.append((a,h,z));raw+=z*v
                        fee-=z
                        if not fee:break
                pay[j]=fee
                raw+=fee*Y[j];above+=x
            if best is None or raw<best:best=raw;keep=pay;trans=extra
            if step==self.rounds or not cp or th==0 or raw<=0:break
            gain=0
            for j,c in edges.items():
                budget=min(remain[j],th)
                if not budget:continue
                s=min(cp,Y[j])-cp
                for v,i,a,h in c:
                    w=min(budget,remain[i])
                    g=(min(cp,Y[i])+s-v)*w
                    if g>gain:gain=g;taken=(a,h,w,v)
            if not gain:break
            a,h,w,v=taken
            remain[a]-=w;remain[h]-=w;th-=w
            initial.append((a,h,w));pre+=v*w
        if not trans:return
        # Independent local check. Supplying a different search hint cannot bypass these inequalities.
        deg=defaultdict(int);coupons=0
        for a,h,v in trans:
            assert a!=h and a in b and h in b and type(v)==int and v>=0
            deg[a]+=v;deg[h]+=v;coupons+=v
            self.edge[a,t%self.d[a],h][t%self.d[h]]+=k*v
        for i,w in b.items():
            assert type(keep[i])==int and 0<=keep[i]<=w-deg[i]
            coupons+=w-keep[i]-deg[i]
            if keep[i]!=base[i]:
                self.corrections[i,t%self.d[i]]+=k*(keep[i]-base[i])
        assert coupons<=threshold
        self.count+=1
    def finish(self,main):
        assert self.cur==len(self.plans)
        ages=[r.copy()for r in self.ages]
        for (i,a),v in self.corrections.items():ages[i][a]+=v
        assert all(min(r)>=0 for r in ages)
        for (i,a,j),vals in self.edge.items():ages[i][a]+=max(vals.values())
        bill=sum(max(r)for r in ages) if self.limit is None else self.limit(self.names,dict(zip(self.names,ages)))
        self.saving=max(F(0),main-F(bill,self.scale))
        if self.show:print('events',self.count,'pair bills',len(self.edge),'save',float(self.saving/self.total),flush=True)
        return main-self.saving
