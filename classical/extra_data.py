# Positive submeasure for a second set of trial primes, supported on q*d>cutoff.
import argparse
from pathlib import Path
from functools import lru_cache
from fractions import Fraction
from math import prod
R=1<<32
B=1<<48
ONE=(B,)+(0,)*15
ZERO=(0,)*16
def mul(a,b):
    return tuple(sum(a[k]*b[i-k] for k in range(i+1))//B for i in range(16))
def initialize(path):
    bands={j:[] for j in range(7,25)}
    with open(path) as f:
        def row(): return list(map(int,f.readline().split()))
        width,start,np,cut,breakq,extra,gap=row()
        assert width==16 and start==21 and cut==extra==10**11
        for r in range(np):
            p,E,wt,*m=row()
            pay=[]
            if r>=start:
                d=row();pay=list(zip(d[::3],d[1::3],d[2::3]))
            t=[sum(m[j::3]) for j in range(3)]
            local=(B,*(x*(B//R) for x in t),*([0]*12))
            selected=t[0]
            twice=sum(m[4::3])
            assert 0<=selected<R and 0<=twice<R
            key=(p*p).bit_length()-1
            bands[key].append((p,local,wt,selected,twice,pay))
    return bands
class Make:
    def __init__(self,meta,cut,first,last,maxk):
        self.cut=cut
        self.n=maxk
        self.first=first;self.last=last
        self.bands=initialize(meta)
        # Node 0 is zero; node 1 is one; 2,3,... are blocks with 1 and 2 selected factors.
        self.uw={}
        self.norm=[Fraction(0),Fraction(1)]
        self.rows=[]
        self.keys={}
        for l in range(7,last):
            v=self.bands[l]
            for a,b in zip(v,v[1:]):assert all(s>=t for s,t in zip(a[1],b[1]))
            for r in range(3):
                pol=ONE
                for q,x,*_ in v[r:]:pol=mul(x,pol)
                self.uw[l,r]=pol
            c=sum(x[3] for x in v)
            t=sum(x[3]**2-2*R*x[4] for x in v)
            self.norm.extend([Fraction(c,R),Fraction(c*c-t,2*R*R)])
        self.available={(6,0):[0]}
        for l in range(7,last):
            for k in range(self.n+1):
                choices={a+l*r for r in range(min(k,2,len(self.bands[l]))+1)
                           for a in self.available.get((l-1,k-r),[])}
                self.available[l,k]=sorted(choices)
    def node(self,l,k,t):
        if k<0:return 0,ZERO
        s=self.available.get((l,k),())
        if not s or s[-1]<t:return 0,ZERO
        val=next(x for x in s if x>=t)
        return self.make(l,k,val)
    @lru_cache(None)
    def make(self,l,k,t):
        if l==6:return 1,ONE
        branch=[0]*3;terms=[]
        for r in range(min(2,k,len(self.bands[l]))+1):
            h,v=self.node(l-1,k-r,t-l*r)
            if h:
                branch[r]=h;terms.append(mul(v,self.uw[l,r]))
        assert terms
        poly=tuple(map(min,zip(*terms)))
        a,b,d=branch;j=(l-7)*2+2
        if b==d==0:return a,poly
        if a==d==0 and b==1:return j,poly
        if a==b==0 and d==1:return j+1,poly
        key=(a,b,d,j)
        if key not in self.keys:
            self.keys[key]=len(self.norm);self.rows.append(key)
            self.norm.append(self.norm[a]+self.norm[b]*self.norm[j]+self.norm[d]*self.norm[j+1])
        return self.keys[key],poly
    def coeffs(self,q,r):
        # New charges use the very same integer threshold slots as the old PULSE.
        p,_,w,_,_,pay=q;t,u,v=pay[r]
        h=8*(p-1);d=25<<r
        if h>=16*d:
            assert v==0 and u==w
            return t,1,0,1,w
        m,z=divmod(h,d)
        assert t==m and u==w*(d-z)//d and v==w*z//d
        return t,d-z,z,d,min(w,u*d//(d-z),v*d//z if z else w)
    def collect(self):
        out=[]
        for j in range(self.first,self.last+1):
            qs=self.bands[j];lo=qs[0][0]
            threshold=((self.cut*self.cut)//(lo*lo)).bit_length()
            used={}
            for k in range(1,self.n+1):
                v,poly=self.node(j-1,k,threshold)
                if v:used[k]=(v,poly)
            if not used:continue
            start=min(used)
            parts={}
            for q in qs:
                keys=tuple(a[0] for a in (self.coeffs(q,k) for k in range(start,16)))
                parts.setdefault(keys,[]).append(q)
            fees=[]
            for loc,v in parts.items():
                a,b=v[0],v[-1];h,l=a[0],b[0]
                for s in range(1+int(h!=l)):
                    rs=[];pay=[]
                    for q in v:
                        p=q[0]
                        w=min(self.coeffs(q,k)[-1] for k in range(start,16))
                        v0=w if h==l else w*(l-p)//(l-h)
                        v1=0 if h==l else w*(p-h)//(l-h)
                        if v0+v1:
                            for k in range(start,16):
                                i,m,n,d,_=self.coeffs(q,k)
                                ia,am,an,ad,_=self.coeffs(a,k)
                                ib,bm,bn,bd,_=self.coeffs(b,k)
                                assert ia==ib==i
                                for x,y,z in [(am,bm,m),(an,bn,n)]:
                                    assert Fraction(v0*x,ad)+Fraction(v1*y,bd)<=Fraction(w*z,d)
                        if (v0,v1)[s]>0:rs.append((p,(v0,v1)[s]))
                    q=(a,b)[s]
                    for k in range(start,16):
                        t,x,y,d,_=self.coeffs(q,k)
                        pay.append((t,x*B//d,y*B//d))
                    fees.append((rs,pay))
            out.append((j,threshold,used,start,fees))
        self.out=out
    def write(self,path):
        with Path(path).open('w',encoding='ascii') as f:
            def say(*x):print(*x,file=f)
            say(self.cut,self.last-7,len(self.rows),len(self.out))
            for j in range(7,self.last):
                v=self.bands[j]
                say(len(v))
                for p,_,_,c,a,_ in v:say(p,c,c*c-2*R*a)
            for v in self.rows:say(*v)
            for j,t,used,start,fees in self.out:
                say(j,t,len(used),start,len(fees))
                for k,(h,poly) in used.items():say(k,h,*poly[:16-k])
                for rs,pay in fees:
                    say(len(rs))
                    for u,v in rs:say(u,v)
                    for v in pay:say(*v)
    def costs(self):
        from extra_proj import phi
        z=phi(.25);other=0
        for j,t,g,start,fees in self.out:
            gain=0
            for raw,pay in fees:
                w=sum(b for _,b in raw)/R
                for l,(i,a,b) in enumerate(pay,start):
                    f=sum(float(self.norm[h])*u[l-k]/B for k,(h,u) in g.items() if k<=l)
                    gain+=f*w*(z[i]*a+z[i+1]*b)/B
            print('j',j,'threshold',t,'k min',start,'q transforms',len(fees),'proxy',gain)
            other+=gain
        print('sum proxy',other,'nodes',len(self.rows),'terms',sum(len(v[-1]) for v in self.out))
if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--meta',default='mpf11.meta');arg.add_argument('--output',default='extra13.dat')
    arg.add_argument('--cutoff',type=int,default=10**13);arg.add_argument('--first',type=int,default=17)
    arg.add_argument('--last',type=int,default=24);arg.add_argument('--maxk',type=int,default=10)
    arg.add_argument('--forecast',action='store_true')
    a=arg.parse_args()
    obj=Make(a.meta,a.cutoff,a.first,a.last,a.maxk);obj.collect();obj.write(a.output)
    if a.forecast:obj.costs()
