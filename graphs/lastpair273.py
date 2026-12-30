"""Exact evaluation of the last two coupled axes. The optional sixth entry
of a policy's order is the number of active rectangles to omit."""
from fractions import Fraction as F
from math import prod,lcm
from verifyflex273 import P,check

def factor(order,R,N,W):
    i,j,k=order[3:]
    check(type(k)==int and k>=1,'rectangle count')
    c=max(F(N[i],W[i]),F(N[j],W[j]))
    check((k+1)*c<=1,'joint cap')
    return 1/(1-k*c)

def common(P0,pts,gs,joint):
    if joint is not None:
        from jointlow273 import Joint
        from discount273 import Rebate
        check(type(joint) in (Joint,Rebate),'unverified joint-low option with paired axes')
    d=1
    for t,w,g,o,pr in P0:
        check(len(o) in (5,6) and sorted(o[:5])==list(range(5)),'axis order')
        if len(o)==5:continue
        R=pts[t]
        W=[gs*a for a in R]
        N=[min(y,x[0]*(gs//x[1]) if isinstance(x,list)else x*(gs//100)) for x,y in zip(g,W)]
        d=lcm(d,factor(o,R,N,W).denominator)
    return d

class Terminal:
    def __init__(self,order,R,N,W,age,A,group,t,pr):
        i,j,k=order[3:]
        self.i=i;self.j=j;self.k=k
        self.N=N;self.W=W
        self.mask=(1<<i)|(1<<j)
        f=factor(order,R,N,W)
        self.num=f.numerator;self.den=f.denominator
        C=A[i]*A[j];D=prod(A)//C
        self.rows=[]
        for m in pr:
            d,h,e,u=group[m]
            if h&self.mask!=self.mask:continue
            check(not u,'mixed label only')
            a=P[i]**(e[i]-1)*P[j]**(e[j]-1)
            b=prod(P[l]**(r-1)for l,r in enumerate(e) if l not in (i,j) and r>1)
            check(C%a==0 and D%b==0,'paired denominators')
            self.rows.append((age[m],t%d,h^self.mask,C//a,D//b))

    def adjust(self,v):
        for h in range(32):
            if h&self.mask==self.mask:
                check(v[h]%self.den==0,'pair scale')
                v[h]=(v[h]//self.den)*self.num

    def update(self,zmap):
        i=self.i;j=self.j;k=self.k
        W=self.W;N=self.N
        out={}
        for z,p in zmap.items():
            check(p%self.den==0 and not z&self.mask,'joint state')
            mass=p//self.den*self.num*N[i]*N[j]
            left=p*N[i]*W[j]-mass
            right=p*N[j]*W[i]-mass
            both=p*W[i]*W[j]-left-right-mass
            check(min(mass,left,right,both)>=0,'joint distribution')
            out[z]=both
            out[z|1<<i]=left
            out[z|1<<j]=right
            out[z|self.mask]=mass
            use=[a for a in self.rows if not a[2]&~z]
            prev=0
            for r in sorted({a[4]for a in use}):
                mul=mass*(r-prev)
                top=[0]*k
                for by,adr,h,v,q in use:
                    if q<r:continue
                    by[adr]+=mul*min(v,top[0])
                    if v>top[0]:
                        top[0]=v;top.sort()
                prev=r
        return out
