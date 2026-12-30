"""Pure-Python rational checks of ordered low-prime prices. No numerical solver required.
All data files are relative to this script. Upper prices rely on the analytic estimates in the notes.
"""
from fractions import Fraction as F
from pathlib import Path
from functools import cache
from math import gcd,isqrt,prod
from collections import defaultdict
from itertools import product
import json,sys

P=(2,3,5,7,11)
B=(4,6,12,16,18,36,72)
S=(10,22,28,30,40,42,60,66,88,112,126,180,198,240,336,396,1008)
N=55440
purekeys=((20,4),(18,2),(30,4),(48,1),(112,8),(126,8),(180,4),(198,16),(240,4),(336,8),(396,16),(1008,8),(28,8),(36,2),(16,1),(80,4),(66,16),(10,4),(144,2),(120,4),(144,1),(132,16),(360,4),(90,4),(22,16),(504,8),(168,8),(792,16),(72,2),(42,8),(84,8),(60,4),(720,4),(252,8),(176,16))
root=Path(__file__).resolve().parent.parent
H=tuple(product(range(1,6),range(4),range(8)))
def check(ok,name):
    if not ok:raise ValueError(name)
def points(key,partial=False):
    k=key[0]
    h=[tuple(map(int,q.split())) for q in (root/'headchoices273.txt').read_text().splitlines()]
    check(0<=k<303 and len(h)==303 and (2<=len(key)<=18 if partial else len(key)==18),'prefix format')
    check(all(0<=x<gcd(m,144) for m,x in zip(S,key[1:])), 'address')
    for t in range(144):
        if any(t%m==a for m,a in zip(B,h[k])):continue
        y=[2,3,5,7,11]
        for m,a in zip(S,key[1:]):
            d=gcd(m,144)
            if t%d==a:y[P.index(m//d)]-=1
        if min(y)>0:yield (t+key[1])%144,y
@cache
def labels():
    cap=10**10
    n=isqrt(cap+1)
    keep=bytearray([1])*(n+1);pr=[]
    for p in range(2,n+1):
        if not keep[p]:continue
        pr.append(p)
        for w in range(p*p,n+1,p):keep[w]=0
    def prime(n):
        for p in pr:
            if p*p>n:return True
            if n%p==0:return False
        return True
    def smooth(m=2,j=0):
        if j==5:
            yield m
        else:
            while m<=cap:
                yield from smooth(m,j+1)
                m*=P[j]
    pure=defaultdict(F);single={};other={}
    rest=prod(F(p,p-1) for p in P[1:])
    for m in smooth():
        rest-=F(1,m)
        if m<4 or m in B or m in S or not prime(m+1):continue
        d=gcd(144,m);v=m//d
        e=[]
        for j,p in enumerate(P):
            a=0
            while v%p==0:a+=1;v//=p
            e.append(a)
        check(v==1,'not smooth')
        h=sum(1<<i for i,a in enumerate(e) if a)
        if h.bit_count()==1:
            j=h.bit_length()-1
            pure[gcd(N,m),h]+=F(1,P[j]**(e[j]-1))
        elif max(e)==1:
            single[m]=(d,h)
        else:
            other[m]=(d,tuple(e))
    check(set(purekeys)==set(pure) and len(single)==44 and len(other)==3391 and rest>0,'pool')
    return pure,single,other,rest

@cache
def highprices(old=False,static=False):
    grid=list(product(range(1,5),range(3),range(2),range(2),range(2)))
    def rd(name):
        a,*rows=[list(map(int,s.split()))for s in (root/(name+'.txt')).read_text().splitlines()]
        check(a[0]==10**18 and len(rows)==384 and [tuple(t[:5])for t in rows]==grid*4 and all(t[6]==0 and t[5]>=0 for t in rows),'price '+name)
        return [x[5] for x in rows],a[4]
    def combine(names):
        x=[0]*384;y=0
        for v in names:
            u,e=rd(v)
            x=[i+j for i,j in zip(x,u)];y+=e
        return x,y
    major=['midMaskexm61r53B2_10','highMaskexh73','blockMask','upperAMask','upperBMask','upperCMask']
    minor=['midMaskLower10','highMaskLower','blockMaskLowerS','upperAMaskLower','upperBMaskLower','upperCMaskLower']
    if old:major,minor=major[:4],minor[:3]
    base,err=combine(['earlymask273']+['classical/'+s for s in major])
    disc,e=rd('admask273')
    low,e1=combine(['adlower273']+['classical/'+s for s in minor])
    top=list(base)if static else [x-y for x,y in zip(base,disc)]
    check(e==e1==0 and all(0<=x<=y for x,y in zip(low,top)), 'upper/lower consistency')
    cv={}
    for a,b,h in H:
        i=(min(a,4)-1)*24+min(b,2)*8+h
        mask=[j for j in range(4) if j&((a>=4)+2*(b>=2))==(a==5)+2*(b==3)]
        fac=sum((2,2,1,1)[j] for j in mask)
        mu=(4,2,1,1)[min(a,4)-1]*(6,2,1)[min(2,b)]*(1 if h&4 else 4)*(1 if h&2 else 6)*(1 if h&1 else 10)
        z=F(6*N,fac*mu*10**18)
        cv[a,b,h]=z*sum(top[i+j*96]for j in mask),z*sum(low[i+j*96]for j in mask),z*err
    return cv

def chargehigh(C,old=False):
    grid=highprices(old);pos=neg=err=F(0)
    ratio=defaultdict(F)
    for a,b,h in H:
        W=C[a,b,h]-C.get((a+1,b,h),0)-C.get((a,b+1,h),0)+C.get((a+1,b+1,h),0)
        u,l,e=grid[a,b,h]
        if W>0:
            pos+=W*u;err=max(err,W*e)
            if old:
                i=(min(a,4)-1)*24+min(b,2)*8+h
                k=(2 if a>=4 else 1)*((3 if b==3 else F(3,2)) if b>=2 else 1)
                mu=(4,2,1,1)[min(a,4)-1]*(6,2,1)[min(2,b)]*(1 if h&4 else 4)*(1 if h&2 else 6)*(1 if h&1 else 10)
                ratio[i]=max(ratio[i],W*k*N/mu)
        else:neg+=W*l
    if old:
        for name in ('midB273','midC273'):
            a,*rows=[list(map(int,s.split()))for s in (root/(name+'.txt')).read_text().splitlines()]
            check(a[4]==0 and len(rows)==96,'old residual')
            pos+=sum(ratio[i]*F(t[5]-t[6],a[0])for i,t in enumerate(rows))
    return pos,neg,err
def lower_u(y,pure,path,t):
    R=list(map(F,y))
    for i,z in path:
        a,h=purekeys[i];d=gcd(144,a)
        check(0<=z<d,'pure placement')
        if t%d==z:R[h.bit_length()-1]-=pure[a,h]
    return tuple(R)

def cert(key,path,policies,verbose=True):
    pure,single,other,rest=labels()
    check(sorted(j for j,z in path)==list(range(len(purekeys))), 'pure ids')
    pts=dict(points(key))
    weights=defaultdict(F);tot=0
    mix=defaultdict(lambda:defaultdict(F))
    high=defaultdict(lambda:defaultdict(F))
    linear=defaultdict(lambda:defaultdict(F))
    for t,w,gidx,order,priority in policies:
        check(t in pts and isinstance(w,int) and w>0 and len(gidx)==5 and min(gidx)>=100 and sorted(order)==list(range(5)) and sorted(priority)==sorted(single), 'policy')
        y=pts[t];R=lower_u(y,pure,path,t)
        check(min(R)>0,'empty point')
        gamma=[min(max(1,q),F(v,100))for q,v in zip(R,gidx)]
        Z=[F(b,q) for b,q in zip(gamma,R)]
        pr=[min(1,z) for z in Z]
        tot+=w
        weights[t]+=w*N*6*prod(Z)
        # Charge each of the 44 first-digit labels via ordered marginal increments.
        pvec={0:F(1)}
        for j in order:
            fresh={}
            for z,q in pvec.items():
                v=z|(1<<j)
                if pr[j]<1:fresh[z]=q*(1-pr[j])
                fresh[v]=q*pr[j]
                u=min(1,1/R[j])
                mass=fee=0
                for m in priority:
                    d,h=single[m]
                    if not (h>>j&1) or h&~v:continue
                    mass+=u
                    new=max(0,1+gamma[j]*(mass-1))
                    mix[m][t%d]+=w*q*(new-fee)
                    fee=new
            pvec=fresh
        check(sum(pvec.values())==1,'rank distribution')
        for a,b,h in H:
            d=2**min(a,4)*3**min(b,2)
            u=(1 if a<=4 else Z[0])*(1 if b<=2 else Z[1])
            for j in range(3):
                u*=Z[j+2] if h&(4>>j) else max(0,1-Z[j+2])
            high[a,b,h][t%d]+=w*u
        # The actual 11-smooth mixed labels with higher digits are priced separately.
        for mask in range(1,32):
            linear[t][mask]+=w*prod(gamma[j] for j in range(5)if mask>>j&1)
    check(tot>0,'empty certificate')
    rems={t:lower_u(pts[t],pure,path,t) for t in linear}
    prices={t:[[min(1,F(1,p**k)/R[j])for k in range(34)] for j,p in enumerate(P)]for t,R in rems.items()}
    # gamma_j <= R_j if R_j >=1 and gamma_j=1 otherwise.
    extra=F(0)
    for m,(d,e) in other.items():
        use=[(j,a-1) for j,a in enumerate(e) if a]
        h=sum(1<<j for j,k in use)
        by=defaultdict(F)
        for t,tab in prices.items():
            by[t%d]+=linear[t][h]*prod(tab[j][k] for j,k in use)
        extra+=max(by.values())
    main=sum(max(v.values())for v in mix.values())
    tail=rest*max(weights.values())
    high0=chargehigh({g:max(v.values()) for g,v in high.items()})
    total=(main+extra+tail+sum(high0))/tot
    if verbose:
        print('head',key[0],'policies',len(policies),'active',len(weights),'gross',tot)
        print('primary,extra,smooth,high+,high-,err',*[round(float(x/tot),12)for x in (main,extra,tail,*high0)])
        print('cost ceiling * 10^15',-((-total*10**15)//1),'reject' if total<1 else 'open')
        if '--old' in sys.argv:
            high1=chargehigh({g:max(v.values()) for g,v in high.items()},True)
            z=(main+extra+tail+sum(high1))/tot
            print('bS10 ceiling * 10^15',-((-z*10**15)//1),'reject' if z<1 else 'open')
    return total
if __name__=='__main__':
    for name in [x for x in sys.argv[1:]if x!='--old'] or ['policy191.json']:
        cert(*json.loads(Path(name).read_text()))

