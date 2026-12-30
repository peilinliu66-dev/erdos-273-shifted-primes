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
