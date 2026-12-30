"""Rational 144-coordinate dual verification, specialized to the selected heads."""
import sys,json
from pathlib import Path
from collections import defaultdict,Counter
from fractions import Fraction as F
from math import gcd,lcm,prod,floor,ceil
from itertools import product,permutations,combinations
from functools import lru_cache
import numpy as np
from sympy import divisors,isprime
wd=Path(__file__).resolve().parent.parent
cells=list(product(range(1,5),range(3),range(2),range(2),range(2)))
A=np.loadtxt(wd/'curall273.txt',skiprows=1,dtype=np.int64)
K=(A[:,5]-A[:,6])/1.e16
ix={c:i for i,c in enumerate(cells)}
ps=(2,3,5,7,11)
small=(5,7,11)
mu=np.array([prod((1 if u==m else 1-1/p)*p**(-u) for p,m,u in zip(ps,(4,2,1,1,1),c)) for c in cells])
anchors=(4,6,12,16,18,36,72)
def allmods(M=5000):
  def gen(n=2,k=0):
    if n>1e10:return
    if n>2 and n not in anchors and isprime(n+1): yield n
    for j in range(k,5):yield from gen(n*ps[j],j)
  t=sorted(gen()); ms=[n for n in t if n<=M]
  cols={}
  for n in t:
    if n>M:
      g=gcd(n,144*385)
      cols[g]=cols.get(g,0.)+1/n
  return ms,cols
def ordp(m,p):
 k=0
 while m%p==0:k+=1;m//=p
 return k
def delta_values(p,mode):
 a={0.,1/p,2/p,3/p,4/p}
 a.update([.22,.32,.42,.55])
 if mode==0:a={0.,1/p,2/p,.39}
 if mode==2:a.update(t/100 for t in range(0,70,3))
 return np.array(sorted(x for x in a if x<=.68))
N=55440
V=[int(m) for m in divisors(N) if m>2 and isprime(m+1)]
WS=10**10
PS=10**22;FS=10**15
TS=PS
folder=wd/'graphs'
def read(ref='4'):
    raw=(folder/f'exacttransfer{ref}.out').read_text().splitlines()
    T=[list(map(int,line.split()))for line in raw]
    assert len(T)==120 and len(T[21])==2
    src={'long0':'rc0_22','long3':'rc3_22'}.get(ref,ref)
    R=np.array([list(map(int,line.split()))for line in (folder/f'rank{src}.in').read_text().splitlines()],dtype=np.int64)
    lo,hi=T[22],T[23];M=np.array(T[24:],dtype=np.int64)
    assert R.shape==(2,96) and M.shape==(96,96)
    assert int(M.sum())==T[21][1]==sum(x[3]for x in T[:21])
    assert sum(int(w)*t for w,t in zip(R.sum(axis=0),hi))==T[21][0]==sum(x[2]for x in T[:21])
    for i in range(96):
        assert 0<=lo[i]<=hi[i]
        assert int(M[i,:].sum())*(PS//FS)*WS*N<=int(R[0,i])*lo[i]
        assert int(M[:,i].sum())*(PS//FS)*WS*N<=int(R[1,i])*lo[i]
    return R,lo,hi,M
def asfloat(ref='4',cut=1.e-9):
    R,lo,hi,M=read(ref)
    R=R.astype(float)/WS;L=np.array(lo,dtype=float)/PS;U=np.array(hi,dtype=float)/PS
    M=M.astype(float)*(N/FS)
    M[(M<cut)|(R[0,:,None]<1.e-7)|(R[1,None,:]<1.e-7)]=0.
    return R,L,U,M
def smooth_tail(limit=10**10):
    q=(2,3,5,7,11)
    rem=F(3,2)*F(5,4)*F(7,6)*F(11,10)
    def visit(x,i):
        nonlocal rem
        if i==len(q):rem-=F(1,x);return
        while x<=limit:
            visit(x,i+1);x*=q[i]
    visit(2,0)
    assert rem>0
    return rem
def frac(x):
    return F(float(x)).limit_denominator(720)
class Credit:
 def add(self,a=0.,b=None):
   self.bounds.append((a,b));return len(self.bounds)-1
 def up(self,y):
   for c in cells:
     free=[i for i,m in enumerate((4,2,1,1,1)) if c[i]<m]
     for dim in (1,2):
       for axes in combinations(free,dim):
          row={}
          for bits in product(range(2),repeat=dim):
             a=list(c)
             for j,h in zip(axes,bits):a[j]+=h
             row[y[ix[tuple(a)]]]=(-1.)**(dim-sum(bits)+1)
          self.ineq.append((row,0.))
 def sig(self,d):
   if d not in self.keys:
     key={}
     out=[]
     for t in map(int,self.original):
        s=t%2
        k=(s,)+tuple(gcd(t-a,gcd(d,m)) for m,a in self.rules[s])
        out.append(key.setdefault(k,len(key)))
     self.keys[d]=np.array(out)
   return self.keys[d]
 def transfer(self,groups,kk):
    R,L,U,M=asfloat()
    Y=np.array([[self.add() for c in cells] for _ in range(2)],int)
    Z=np.array([[self.add() for c in cells] for _ in range(2)],int)
    for y in list(Y)+list(Z):self.up(y)
    for j in range(96):
       self.ineq.append(({Y[0,j]:1.,Y[1,j]:1.},U[j]))
       self.ineq.append(({Z[0,j]:1.,Z[1,j]:1.,self.Err[j]:-1/mu[j]},(K if kk is None else kk)[j]/mu[j]-L[j]))
       for s in [0,1]:self.eqs.append(({Y[s,j]:1.,Z[s,j]:1.,self.Y[s,j]:-1.},0.))
    for s in range(min(2,groups)):
       t={(a,b):self.add(0.,1.) for a,b in zip(*np.nonzero(M))}
       for i in range(96):
          if R[0,i]>0:
             row={Y[s,i]:1.}
             for b in np.nonzero(M[i])[0]:row[t[i,b]]=M[i,b]/R[0,i]
             self.ineq.append((row,U[i]))
          if R[1,i]>0:
             row={Y[1-s,i]:1.}
             for a in np.nonzero(M[:,i])[0]:row[t[a,i]]=-M[a,i]/R[1,i]
             self.ineq.append((row,U[i]-M[:,i].sum()/R[1,i]))
    self.sel=Y;self.rest=Z
class Verified(Credit):
 def transfer(self,groups,kk):
    self.mstart=len(self.ineq)
    super().transfer(groups,kk)
    self.mend=len(self.ineq)
 def setuphigh(self,groups):
    mu=[F([0,4,2,1,1][a]*[6,2,1][b]*[4,1][c]*[6,1][d]*[10,1][e],N) for a,b,c,d,e in cells]
    table='cur'
    if table:
        lines=[list(map(int,line.split())) for line in (wd/(table+'all273.txt')).read_text().splitlines() if line.strip()]
        assert lines[0][0]==10**16 and [tuple(x[:5]) for x in lines[1:]]==cells
        Kx=[F(x[5]-x[6],10**16)for x in lines[1:]]
        self.err=F(lines[0][-1],10**16)
        print('alt high',table,sum(Kx),self.err,flush=True)
    self.big=max((k+self.err)/u for k,u in zip(Kx,mu))
    self.special={0:({i:1 for i in self.Err},self.err)}
    for j in range(96):
        self.special[1+j]=({self.Y[0,j]:1,self.Y[1,j]:1,self.Err[j]:-1/mu[j]},Kx[j]/mu[j])
    if not groups:return
    R,lo,hi,M=read()
    RR,_,_,MM=asfloat()
    M=np.where(MM>0,M,0)
    assert np.all(M>=0)
    self.y1=self.rename[self.sel];self.y2=self.rename[self.rest]
    start=self.mend-sum(np.count_nonzero(RR[i]) for i in range(2))*min(2,groups)-192
    assert start>=self.mstart
    for j in range(96):
        assert Kx[j]/mu[j]>=F(lo[j],TS)
        self.special[start+2*j]=({self.y1[0,j]:1,self.y1[1,j]:1},F(hi[j],TS))
        self.special[start+2*j+1]=({self.y2[0,j]:1,self.y2[1,j]:1,self.Err[j]:-1/mu[j]},Kx[j]/mu[j]-F(lo[j],TS))
    j=start+192
    for s in range(min(2,groups)):
        t={}
        for i in range(96):
            for h in range(2):
                if not R[h,i]:continue
                v=self.y1[s^h,i]
                old=self.ineq[j][0]
                assert list(old)[0]==v
                denom=int(R[h,i])*FS
                z0=F(hi[i],TS)
                co={v:1}
                pos=np.flatnonzero((M.T if h else M)[i])
                assert len(pos)+1==len(old)
                for p,u in zip(pos,list(old)[1:]):
                    a,b=(p,i) if h else (i,p)
                    assert t.setdefault((a,b),u)==u
                    x=F(int(M[a,b])*N*WS,denom)
                    co[u]=-x if h else x
                    if h:z0-=x
                self.special[j]=(co,z0)
                j+=1
        assert len(set(t.values()))==len(t)==np.count_nonzero(M)
    assert j==self.mend
 def fixedrow(self,i):
    if i<len(self.eqs):
       old,b=self.eqs[i]
    else:
       i-=len(self.eqs)
       if i in self.special:
           return self.special[i]
       old,b=self.ineq[i]
    return {k:frac(v) for k,v in old.items()},frac(b)
P=(5,7,11)
def tags(m):return tuple(int(m%p==0)for p in P)
states=list(product(range(2),repeat=3))
@lru_cache(None)
def low144(M):
    raw,_=allmods(10**10);ms=[];ext=defaultdict(float)
    for m in raw:
        if m<=M or N%m==0:ms.append(m)
        else:
            d=gcd(m,144);ext[d,gcd(m,385)]+=d/m
    return ms,dict(ext)

class Stage144:
 def __init__(self,r,q,prev):
    self.r=r;self.q=q;self.axis=P.index(q);self.prev=prev
    self.ids=idx=np.array([i for i,m in enumerate(r.ms)if m%q==0 and all(m%p for p in P if p!=q and p not in prev)],int)
    self.num=1<<len(prev)
class Flex144(Credit):
 def __init__(self,inside,labels,M=7500,groups=1,mode=1,table='cur'):
    self.fixed=inside
    self.original=np.array([t for t in range(144)if all(t%m!=v%m for m,v in inside.items())],int)
    self.fixes=[(gcd(m,144),v)for m,v in (inside|labels).items()]
    self.rules=[[(m,v)for m,v in self.fixes if v%2==s]for s in (0,1)]
    self.keys={};self.codes=self.sig(144)
    self.scale=np.bincount(self.codes)
    self.uind=np.array([np.flatnonzero(self.codes==i)[0]for i in range(len(self.scale))])
    self.U=self.original[self.uind];self.n=len(self.U)
    self.ms,self.extra=low144(M)
    self.hi=list(self.extra);self.low=len(self.ms);self.nn=self.low+len(self.hi)
    self.labels=self.ms+[d for d,h in self.hi]
    self.bounds=[(-1.,3.)];self.eqs=[];self.ineq=[];self.pending=[];self.tests=[]
    self.zero=self.add(0.,0.);self.colmap=[]
    self.J=np.empty((self.n,self.nn),int)
    for j,m in enumerate(self.labels):
        d=gcd(m,144);orb=self.sig(d)
        mp={};index={}
        for t,k in zip(self.original,orb):
            a=int(t%d)
            if j<self.low and m in labels and (a-labels[m])%d:continue
            if k not in index:index[k]=self.add(0.,1.)
            mp[a]=index[k]
        self.J[:,j]=[mp.get(int(t%d),self.zero)for t in self.U]
        self.colmap.append(mp)
        if mp:
            from collections import Counter
            self.eqs.append((dict(Counter(mp.values())),1.))
    self.Y=np.array([[self.add()for c in cells]for _ in range(2)],int)
    self.H=np.array([[self.add()for st in states]for t in self.U],int)
    self.Err=[self.add()for c in cells]
    path=wd/(table+'all273.txt')
    vals=np.loadtxt(path,skiprows=1,dtype=np.int64)
    kk=(vals[:,5]-vals[:,6])/1.e16
    eps=int(path.read_text().splitlines()[0].split()[-1])/1.e16
    self.ineq.append(({j:1. for j in self.Err},eps))
    for i in range(96):
        self.ineq.append(({self.Y[0,i]:1.,self.Y[1,i]:1.,self.Err[i]:-1./mu[i]},kk[i]/mu[i]))
    for y in self.Y:self.up(y)
    self.transfer(groups,kk)
    self.expand144()
    self.ds=[delta_values(p,mode)for p in P]
    self.pcv=np.r_[[gcd(m,144)/m if gcd(m,385)==1 else 0. for m in self.ms],[self.extra[d,h] if h==1 else 0. for d,h in self.hi]]
    self.pcol=np.array([self.add(0.,1.) for t in self.U])
    self.stages={}
    for q in P:
        other=tuple(p for p in P if p!=q)
        for k in range(3):
            for prev in combinations(other,k):self.stages[q,prev]=Stage144(self,q,prev)
    self.order=[[self.stages[q,tuple(sorted(o[:j]))]for j,q in enumerate(o)]for o in permutations(P)]
    self.fixedcharge={}
    for z,t in enumerate(self.U):
        row={self.pcol[z]:1.}
        for i,w in zip(self.J[z],self.pcv):
            if i!=self.zero and w:row[i]=row.get(i,0.)-w
        self.ineq.append((row,0.))
    print('addresses',len(self.original),'orbits',self.n,'labels',self.nn,'cols',len(self.bounds),'rows',len(self.ineq),flush=True)
 def expand144(self):
    for y in self.H:
        for i,e in enumerate(states):
            for j,p in enumerate(P):
                if e[j]:continue
                k=i+(4>>j)
                self.ineq.append(({y[i]:1.,y[k]:-1.},0.))
                for j0 in range(j):
                    if not e[j0]:
                        f=4>>j0
                        self.ineq.append(({y[i]:-1.,y[k]:1.,y[i+f]:1.,y[k+f]:-1.},0.))
    for s in (0,1):
        t=np.flatnonzero(self.U%2==s)
        for i,f in enumerate(states):
            rows={z:defaultdict(float)for z in t}
            for a,b in product(range(1,5),range(3)):
                d=2**a*3**b
                orb=self.sig(d)
                rep=defaultdict(set)
                for x,j in zip(self.original,orb):
                    if x%2==s:rep[j].add(int(x%d))
                co={}
                for u,v in product(range(1+int(a>1)),range(1+int(b>0))):
                    idx=self.Y[s,ix[(a-u,b-v,*f)]]
                    co[idx]=(-1.)**(u+v+1)
                if len(rep)==1:
                    h=len(next(iter(rep.values())))
                    for z in t:
                        for k,w in co.items():rows[z][k]+=w/h
                else:
                    part={j:self.add()for j in rep}
                    self.ineq.append((co|{part[j]:len(v)for j,v in rep.items()},0.))
                    for z in t:rows[z][part[orb[self.uind[z]]]]-=1.
            for z in t:
                rows[z][self.H[z,i]]=1.
                self.ineq.append((dict(rows[z]),0.))
def choice(r,cap=198):
    # m=10 is fixed even, all other simple rows allowed all projected addresses.
    groups=[[m for m in V if m<=cap and m//gcd(m,144)==p]for p in P]
    opt={m:[0]if m==10 else sorted(set(map(int,r.original%gcd(m,144))))for g in groups for m in g}
    return groups,opt
class Hull144(Flex144):
 def __init__(self,a,b,M=7500,groups=1,mode=1,cap=198,params=None,**kwargs):
    super().__init__(a,b,M,groups,mode,**kwargs)
    hot,_=choice(self,cap)
    self.hulls={}
    for p,group in zip(P,hot):
        use=[m for m in group if m not in b]
        if not use:continue
        opt={m:sorted(set(map(int,self.original%gcd(m,144)))) for m in use}
        if params:
           for m,v in params.items():
              if m in opt:opt[m]=sorted(v)
        self.newaxis(p,use,opt)
    print('new total',len(self.bounds),len(self.eqs),flush=True)
 def newaxis(self,p,use,opt):
    ids=[self.ms.index(m)for m in use]
    assert all(m//gcd(m,144)==p for m in use)
    # Orbit-population counts of each ordered slot [a>=k].
    n=len(self.original);r=len(use)
    tags=np.eye(self.n,dtype=np.uint8)[self.codes]
    basis={}
    import itertools
    choices=product(*(opt[m]for m in use))
    seen=0
    while True:
        A=np.array(list(itertools.islice(choices,8192)),dtype=np.int16)
        if not len(A):break
        seen+=len(A)
        C=np.zeros((len(A),n),np.uint8)
        for j,m in enumerate(use):C+=A[:,j,None]==(self.original%gcd(m,144))
        H=np.stack([(C>k).astype(np.uint8)@tags for k in range(r)],axis=-1)
        for item in H:basis.setdefault(item.tobytes(),len(basis))
    H=np.frombuffer(b''.join(basis.keys()),dtype=np.uint8).reshape(-1,self.n,r)
    L=np.array([self.add(0.,1.)for k in basis])
    self.eqs.append(({l:1. for l in L},1.))
    alias={}
    for z in range(self.n):
        for j,k in enumerate(ids):
            v=H[:,z,j]
            if not v.max():slot=self.zero
            else:
                key=v.tobytes(),self.scale[z]
                slot=alias.get(key)
                if slot is None:
                    slot=self.add(0.,1.);alias[key]=slot
                    row={L[i]:-float(v[i])for i in np.flatnonzero(v)}
                    row[slot]=float(self.scale[z])
                    self.eqs.append((row,0.))
            self.J[z,k]=slot
    self.hulls[p]=(use,ids,H,L)
    print('hull',p,use,seen,len(L),len(alias),flush=True)
def kernel(r,stage):
    q=stage.q
    Q=q**max(ordp(r.ms[j],q)for j in stage.ids)
    order=(2,3)+stage.prev
    ex=np.array([[max(0,ordp(r.ms[j],p)-b)for p,b in zip(order,(4,2,0,0))]for j in stage.ids])
    lev=ex.max(axis=0)
    st=np.indices(lev+1).reshape(len(lev),-1).T
    R=prod(int(p)**int(k)for p,k in zip(order,lev))
    prob=np.array([prod((int(p)-1)*int(p)**(int(k-j)-1)if j<k else 1 for p,k,j in zip(order,lev,s))for s in st],np.int64)
    assert int(prob.sum())==R
    W=np.array([Q//q**ordp(r.ms[j],q)for j in stage.ids],np.int64)
    W=W[:,None]*np.all(ex[:,None,:]<=st[None,:,:],axis=2)
    cod=((st[:,2:]>0)@(1<<np.arange(len(stage.prev)))).astype(int)
    masks=(st[:,0]>0)+2*(st[:,1]>0)
    V=np.stack([prob*(cod==i)for i in range(stage.num)],axis=1)
    B=np.stack([prob*((cod+masks*stage.num)==i)for i in range(4*stage.num)],axis=1)
    return Q,R,W,V,B
class VF(Flex144,Verified):
 def setup144(self,labels,groups):
    self.rename=np.arange(len(self.bounds));self.setuphigh(groups)
    self.kernels={s:kernel(self,s)for s in self.stages.values()}
    self.hit=np.array([[bool(m in labels and N%m==0 and (t-labels[m])%gcd(m,144)==0)for m in self.ms]for t in self.U])
    self.exact=defaultdict(F)
    for m in allmods(10**10)[0]:
        if N%m and m not in self.ms:
            d=gcd(m,144);self.exact[d,gcd(m,385)]+=F(d,m)
    assert set(self.exact)==set(self.hi)
 def q144(self,s,z,order,G):
    Q,R,W,V,B=self.kernels[s]
    assert sorted(order)==list(range(len(s.ids)))
    g=G[s.axis];d=1-1/g
    a,b=d.numerator,d.denominator
    if Q*R*len(order)*b>=2**62:W=W.astype(object)
    x=np.maximum(0,np.cumsum(W[order],axis=0)*b-Q*a)
    h=x@V
    prices=np.empty_like(h);prices[order]=np.diff(h,axis=0,prepend=0)
    const=np.maximum(0,W[self.hit[z,s.ids]].sum(axis=0)*b-Q*a)@V
    den=Q*R*(b-a)
    mult=[prod(G[P.index(p)] if k>>j&1 else (p-G[P.index(p)])/(p-1) for j,p in enumerate(s.prev))for k in range(s.num)]
    def val(row):return sum((int(n)*v for n,v in zip(row,mult)),F(0))/den
    if hasattr(self,'maskprices'):
        hit=self.hit[z,s.ids]
        raw=W[order];fixed=(W*hit[:,None])[order]
        before=(np.cumsum(fixed,axis=0)-fixed)*b-Q*a
        lo=np.maximum(0,before+raw*b)-np.maximum(0,before)
        before=(np.cumsum(raw,axis=0)-raw)*b-Q*a
        diff=np.maximum(0,before+raw*b)-np.maximum(0,before)-lo
        assert np.min(diff)>=0
        full=(diff@B).reshape(-1,4,s.num);lows=lo@V
        for j,k in enumerate(order):
            col=s.ids[k]
            if hit[k] or self.J[z,col]==self.zero:continue
            self.maskprices[col]=[val(x)for x in full[j]]
            self.maskbase[col]=val(lows[j])
            assert sum(self.maskprices[col])+self.maskbase[col]==val(prices[k])
    return [val(t)for t in prices],val(const)
 def test144(self,z,mode):
    num,j,perms=mode
    G=tuple(1/(1-frac(self.ds[k][i])) for k,i in enumerate(j))
    assert len(perms)==len(G)==3 and 0<=num<6 and all(1<=g<=p for p,g in zip(P,G))
    c=F(1);p=[F(0)]*self.low
    for s,o in zip(self.order[num],perms):
        v,h=self.q144(s,z,o,G);c-=h
        for i,cost in zip(s.ids,v):p[i]=cost
    c=max(c,F(0))
    for i,m in enumerate(self.ms):
        if gcd(m,385)==1:p[i]=c*F(gcd(m,144),m)
    p.extend(self.exact[d,h]*(c if h==1 else prod(v for v,q in zip(G,P)if h%q==0))for d,h in self.hi)
    y=[prod(v/q if pos else 1-v/q for v,q,pos in zip(G,P,e))for e in states]
    assert min(p)>=0 and min(y)>=0 and sum(y)==1
    return p,y,c,prod(G)
B=(4,6,12,16,18,36,72)
rows=[tuple(map(int,x.split()))for x in (wd/'headchoices273.txt').read_text().splitlines()]
def build(k):
 return dict(zip(B,rows[k['target']])),dict(k.get('labels',[]))
def verify144(stem,detailed=False,high=None):
    data=json.loads(Path(stem+'.json').read_text())
    M,cut,mode,groups=data['params']
    assert not isinstance(cut,dict)or 'pin' not in cut,'Conditional extra-digit runs need separate checks.'
    assert not isinstance(cut,dict)or 'highref' not in cut or high is not None
    hull=isinstance(cut,dict) and 'target' in cut
    assert hull and set(cut)=={'target','labels','cap'}
    assert (M,cut['cap'],mode,groups)==(7500,198,1,1)
    assert not detailed and high is None and sys.argv[1:]==['--table=cur']
    class VH(Hull144,VF):pass
    a,b=build(cut)
    r=VH(a,b,M,groups,mode,cut['cap'],params={},table='cur')
    r.setup144(b,groups)
    W=np.full(len(r.bounds),F())
    if detailed:r.rawprice=np.full((r.n,r.nn),F())
    S=data['S']
    demand=F(0);tail=[F(0)]*r.n
    total=np.full((r.n,r.nn),F());pure=[F(0)]*r.n
    masked='--mask' in sys.argv
    mask=np.full((r.n,r.nn,4),F())if masked else None
    rebate=total.copy()
    for z,v,test in data['tests']:
        h=F(v,S);assert h>=0
        if masked:r.maskprices={};r.maskbase={}
        p,y,c,g=r.test144(z,test)
        demand+=h;tail[z]+=h*g;pure[z]+=h*c
        for i,x in enumerate(p):
            j=r.J[z,i]
            if detailed:r.rawprice[z,i]+=x*h
            if x and j!=r.zero:
                W[j]+=x*h;total[z,i]+=x*h
                if masked and i in r.maskprices:
                    rebate[z,i]+=h*r.maskbase[i]
                    for k,c1 in enumerate(r.maskprices[i]):mask[z,i,k]+=h*c1
                elif i>=r.low:rebate[z,i]+=x*h
        for j,x in zip(r.H[z],y):W[j]+=h*x
    u=F(0);pv=set(r.pcol)
    if hull:
        for _,ids,_,L in r.hulls.values():
            pv.update(L)
            pv.update(int(x) for x in r.J[:,ids].ravel()if x!=r.zero)
    if high is not None:
        u=high(r,W[r.H])
        W[r.H]=F()
    for i,n in (data['fixed']if high is None else ()):
        h=F(n,S)
        if i>=len(r.eqs):h=max(h,F())
        co,d=r.fixedrow(i)
        if pv.intersection(co)or(i<len(r.eqs)and d==1):continue
        u+=h*d
        for j,x in co.items():W[j]-=h*x
    assert W[0]==0
    xsum=F()
    if hull:
        import math
        r.hullcost=F()
        r.skip=set()
        for group,ids,H,L in r.hulls.values():
            r.skip.update(ids)
            rows=total[:,ids]/r.scale[:,None].astype(object)
            den=math.lcm(*(a.denominator for a in rows.ravel()))
            q=np.array([int(a*den) for a in rows.ravel()],object)
            prices=H.reshape(len(H),-1).astype(object)@q
            r.hullcost+=F(int(max(prices)),den)
            for j in r.J[:,ids].ravel():W[j]=0
        xsum+=r.hullcost
    for mp in r.colmap:
        count=Counter(mp.values())
        if count:xsum+=max(F(),max(W[i]/int(h)for i,h in count.items()))
        for i in count:W[i]=0
    tailcost=144*max(v/int(s)for v,s in zip(tail,r.scale))*smooth_tail()
    error=sum(v*(r.big if r.bounds[i][1]is None else frac(r.bounds[i][1]))for i,v in enumerate(W)if v>0)
    target=demand-u-tailcost-error
    if detailed:r.precise_margin=target-xsum
    for desc,val in [('demand',demand),('high',u),('tail',tailcost),('slack',error),('raw',xsum),('threshold',target),('margin',target-xsum)]:
        print(desc,floor(val*10**17),ceil(val*10**17))
    return (r,data,target)if detailed else target-xsum
