# Erdos 273, rational upper bound for every q>cutoff.
# Python 3.10+ and NumPy, plus the C++17 prime_prefix program.
# Run python tail273.py --counter ./prime_prefix
import argparse
import math
import subprocess
import json
from pathlib import Path
import numpy as np

DEFAULT = list(zip(
 [2,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,151,503,1009,2003,5003,10007,20011,50021,100003,1000000],
 [0,326,300,267,339,328,301,327,313,339,329,324,319,335,345,352,342,348,352,348,363,371,251,220,250,259,273,310,320,360,385,420,500]))
S=10**65
L=10**17
R=1000
ABIL=62
BBIL=28
B=2**26
def ceildiv(x,y): return -(-x//y)
def mulup(x,a,b):return ceildiv(x*a,b)
def smooth(n):
    nums=[2]
    for p in (2,3,5,7,11):
        for x in nums:
            if x*p<=n:nums.append(x*p)
    nums=np.array(sorted(nums),dtype=np.int64)
    tau=np.ones(len(nums),dtype=np.int64)
    adds=[]
    for p in (2,3,5,7,11):
        divs=nums//2 if p==2 else nums
        power=p
        while power<=n:
            a=np.flatnonzero((divs%power==0)&(divs%(power*p)!=0))
            if len(a):
                b=np.searchsorted(nums,nums[a]//p)
                tau[a]+=tau[b]
                adds.append((a,b))
            power*=p
    return nums,tau,adds

def discount(lowlimit=10**10,wheel=1155):
    ar,tau,steps=smooth(lowlimit)
    mass=(16*L)//(77*ar)
    D=int((mass*tau).sum())
    m=int(tau.max())
    ans=np.full(m+1,D,dtype=np.int64)
    for i in range(1,wheel+1):
        if math.gcd(i,wheel)>1: continue
        y=(np.gcd(1+i*ar,wheel)==1).astype(np.int64)
        for a,b in steps:y[a]+=y[b]
        hist=np.zeros(m+1,dtype=np.int64)
        np.add.at(hist,y,mass)
        tails=np.cumsum(hist[::-1])[::-1]
        ys=np.cumsum(tails[::-1])[::-1]
        ans[:-1]=np.minimum(ans[:-1],D-ys[1:])
    big,td,_=smooth(10**17)
    mask=big>lowlimit
    tb=td[mask]; mb=((16*L)//77)//big[mask]
    M=max(int(tb.max()),m)
    hist=np.zeros(M+1,dtype=np.int64)
    np.add.at(hist,tb,mb)
    tails=np.cumsum(hist[::-1])[::-1]
    vals=np.cumsum(tails)-tails[0]
    vals[:m+1]+=ans
    vals[m+1:]+=D
    if int(vals[-1])*32>77*L: raise ArithmeticError("invalid discount")
    return list(map(int,vals))

def primes():
    sieve=np.ones(B+1,dtype=bool)
    sieve[:2]=False
    for k in range(2,math.isqrt(B)+1):
        if sieve[k]:sieve[k*k::k]=False
    return np.flatnonzero(sieve).tolist()

def small_rank(pr,gamma):
    coeff=[[0]*ABIL for _ in range(BBIL)]
    coeff[0][0]=S
    mean=S
    third=S*429//4
    for p in pr:
        if p<5:continue
        gn,gt=gamma(p)
        if p>=R+1:break
        third=mulup(third,gt*(p-1)**3+gn*(7*p*p-2*p+1),gt*(p-1)**3)
        if p<13:continue
        den=p*gt
        mean=mulup(mean,(den-gn)*(p*p-3)+gn*(p-1)*(2*p+3),den*(p*p-3))
        z=[[0]*ABIL for _ in range(BBIL)]
        for b in range(BBIL):
            for a in range(ABIL):
                x=coeff[b][a]
                t=z[b-1][a] if b else 0
                z[b][a]=x+t//(p*p)
                o=z[b][a-1] if a else 0
                coeff[b][a]=((den-gn)*x*p*p+gn*(p-1)*(o*p+t))//(den*p*p)
    return coeff,mean,third

def cp(M):
    f=[S*(R-1)**M//(R**M)]
    for k in range(1,ABIL):
        f.append(f[-1]*(M+k-1)//(R*k))
    return f

def stoploss(M,coeff,mean,disc,hnum,hden):
    f=cp(M)
    val=ceildiv(mean*77*(R-1)**M,32*(R-2)**M)
    for b,row in enumerate(coeff):
        t=3**b
        for a in range(ABIL):
            wt=sum(row[j]*f[a-j] for j in range(a+1))//S
            if not wt: continue
            mult=t<<a
            den=mult*hden
            y,r=divmod(hnum,den)
            if y+1>=len(disc):
                val-=(wt*mult*disc[-1])//L
            else:
                val-=(wt*mult*(disc[y]*(den-r)+disc[y+1]*r))//(L*den)
    if val<0:raise ArithmeticError("negative bound")
    return val

def funds(counter,k,cutoff,sched,ratio,wheel,lowlimit,countfile=None):
    def gamma(p):
        for a,gn,gt in reversed(sched):
            if a<=p:return gn,gt
        raise ValueError("incomplete schedule")
    if not (sched==sorted(sched) and sched[0]==(2,1,1) and gamma(11)==(1,1) and
            all(t>0 and t<=n<=min(a,2)*t for a,n,t in sched) and
            sched[-1][1]==2*sched[-1][2] and sched[-1][0]<=B):
        raise ValueError("require gamma=1 through 11, final 2 by B, values 1..2")
    if not 1001<=cutoff<=B or not (37<=k<=42) or wheel not in (1,3,15,105,1155) or not 10**6<=lowlimit<=10**12: raise ValueError
    n=2**k
    P=primes()
    co,mean,third=small_rank(P,gamma)
    d=discount(lowlimit,wheel)
    print("discount",d[0],d[-1],"at scale",L,flush=True)
    den=10**18
    al=0
    bound=0;blocks=0
    left=cutoff
    def block(right,number,M,gn,gt):
        nonlocal bound,left,blocks
        if number:
            c=stoploss(M,co,mean,d,(gn-gt)*left,gn)
            bound+=ceildiv(gn*number*c,gt*left)
            blocks+=1
        left=right
    # Integrate complete prime groups below B. Split at any schedule change.
    gn,gt=1,1;idx=0;number=0;next_bound=max(cutoff+1,cutoff+cutoff//ratio)
    for p in P:
        while idx+1<len(sched) and p>=sched[idx+1][0]:
            if p>cutoff and number:
                block(p-1,number,ceildiv(R*al,den),gn,gt);number=0
                print("q <=",p-1,"cost units 1e-16",ceildiv(bound*10**16,S),flush=True)
            idx+=1
            _,gn,gt=sched[idx]
        if p<=R:continue
        al+=ceildiv(den*(gt*(p-1)+p*(gn-gt)),p*gt*(p-1))
        if p>cutoff:
            number+=1
            if p>=next_bound:
                block(p,number,ceildiv(R*al,den),gn,gt)
                next_bound=p+p//ratio+1;number=0
    block(B,number,ceildiv(R*al,den),gn,gt)
    print("finite S-ceiling",bound,"blocks",blocks,"NB shape",ceildiv(R*al,den),flush=True)
    mid=bound
    txt=Path(countfile).read_text() if countfile else subprocess.check_output([str(Path(counter).resolve()),str(k)],text=True)
    lines=list(reversed([tuple(map(int,x.split())) for x in txt.splitlines()]))
    if lines[0]!=(B,len(P)) or lines[-1][0]!=n:raise ArithmeticError("wrong counter endpoints")
    oldpi=currpi=len(P);base=B
    for r,count in lines[1:]:
        al+=ceildiv(2*den*(count-oldpi),base)
        if (r-left)*ratio>=left or r==n:
            block(r,count-currpi,ceildiv(R*al,den),2,1)
            currpi=count
        base=r;oldpi=count
    M=ceildiv(R*al,den)
    print("large S-ceiling",bound-mid,"blocks",blocks,"NB shape",M,flush=True)
    third=ceildiv(third*(R-1)**M,(R-8)**M)
    last=ceildiv(32*2*5*8*third,27*k*2*3*n*n)
    bound+=last
    print("infinite S-ceiling",last,"S",S)
    print("q >",cutoff,"1e-16 ceiling",ceildiv(bound*10**16,S),
          "above B",ceildiv((bound-mid)*10**16,S),flush=True)
    return bound

def schedule(factor=1000,hi=0):
    z=[(2,1,1)]
    for q,t in DEFAULT[1:]:
        if q<103:z.append((q,factor,1000-t))
        elif q<5003 and hi:
            if q==103:z.append((103,1000,1000-hi))
        else:z.append((q,1000,1000-t))
    return z

if __name__=="__main__":
    arg=argparse.ArgumentParser()
    arg.add_argument('--counter',default='prime_prefix')
    arg.add_argument('--counts')
    arg.add_argument('--k',type=int,default=39)
    arg.add_argument('--ratio',type=int,default=32)
    arg.add_argument('--cutoff',type=int,default=B)
    arg.add_argument('--schedule')
    arg.add_argument('--factor',type=int,default=1000)
    arg.add_argument('--hi',type=int,default=0)
    arg.add_argument('--wheel',type=int,default=1155)
    arg.add_argument('--lowlimit',type=int,default=10**10)
    opt=arg.parse_args()
    if opt.ratio<1:raise ValueError
    sched=[tuple(r) for r in json.loads(Path(opt.schedule).read_text())] if opt.schedule else schedule(opt.factor,opt.hi)
    funds(opt.counter,opt.k,opt.cutoff,sched,opt.ratio,opt.wheel,opt.lowlimit,opt.counts)
