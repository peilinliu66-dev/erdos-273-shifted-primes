# Independent integer data for the finite large-prime estimate. Python >=3.10 + NumPy.
from tail273 import schedule,ceildiv,smooth
from math import gcd,isqrt
from pathlib import Path
from collections import defaultdict
import argparse,json,numpy as np
S=10**45
U=10**24
LO=5003
K=23
E=13
H=1155
CL=10**17

def down(x):return x*U//S
def up(x):return ceildiv(x*U,S)
def primes(B):
    a=np.ones(B+1,dtype=bool)
    a[:2]=0
    for i in range(2,isqrt(B)+1):
        if a[i]:a[i*i::i]=0
    return [int(p) for p in np.flatnonzero(a) if p>=13]
def multiply(a,b,roundup=True):
    f=ceildiv if roundup else int.__floordiv__
    return [f(sum(a[j]*b[t-j] for j in range(max(0,t-len(b)+1),min(t+1,len(a)))),S) for t in range(K+1)]
def rule(e):
    a=e+1
    k=a.bit_length()-1
    return [(k,2*(1<<k)-a,a),(k+1,2*a-2*(1<<k),a)]
def coeffs(p,n,d):
    # Positive polynomial 1+sum C[k,j] z^k chi(p)^j.
    # Entries are 1/S lower endpoints with an error <=2E/S.
    A=defaultdict(lambda:defaultdict(int))
    for e in range(1,E+1):
        for k,b,m in rule(e):
            if not b: continue
            c=S*n*(p-1)*b//((d*p-n)*p**e*m)
            for j in range(e+1): A[k][j]+=c
    return A
def logs(p,n,d):
    C=coeffs(p,n,d)
    R=[dict()]
    # L_k=C_k-sum_{h<k} h/k L_h C_{k-h}
    for k in range(1,K+1):
        a=defaultdict(int)
        for j,c in C.get(k,{}).items():a[j]+=k*S*c
        for t,ct in C.items():
            if t>=k:continue
            h=k-t
            for i,x in R[h].items():
                b=h*x
                if b:
                    for j,y in ct.items():a[i+j]-=b*y
        R.append({j:x//(k*S) for j,x in a.items()})
        for j,c in R[k].items():
            if down(c):yield k,j,down(c)
def tgrid():
    return [0,1,2,3]+[i*(1<<j) for j in range(14) for i in (4,5,6,7)]+[65536]
GRID=tgrid()

def wheel(low):
    x,d,steps=smooth(low)
    mass=((16*CL)//77)//x
    discount={}
    for i in range(0,H):
        if i and gcd(i,H)!=1:continue
        y=(np.gcd(1+i*x,H)==1).astype(np.int64)
        for a,b in steps:y[a]+=y[b]
        hist=np.zeros(int(d.max())+1,dtype=np.int64)
        np.add.at(hist,y,mass)
        tails=np.cumsum(hist[::-1])[::-1]
        f=np.cumsum(tails[::-1])[::-1]
        D=int((d*mass).sum())
        discount[i]=[D-int(f[t+1] if t+1<len(f) else 0) for t in GRID]
    xmax,tau,_=smooth(10**17)
    tb=tau[xmax>low];mb=((16*CL)//77)//xmax[xmax>low]
    for j,t in enumerate(GRID):
        w=int((mb*np.minimum(t,tb)).sum())
        for i in discount:discount[i][j]+=w
    return {i:[CL*77//32-y for y in a] for i,a in discount.items()}

def create(out,B,scale,low,sched,start=LO):
    def gamma(p):return next((n,d) for q,n,d in reversed(sched) if q<=p)
    assert sched==sorted(sched) and sched[0]==(2,1,1) and gamma(11)==(1,1)
    assert all(0<d<=n<=2*d for _,n,d in sched)
    P=primes(B)
    angles=[];l1=[0]*(K+1)
    coeff=[S]+[0]*K
    mean=S;zero=S
    def add(p):
        nonlocal mean,zero,coeff
        n,d=gamma(p)
        den=d*p
        zero=zero*(den-n)//den
        mean=ceildiv(mean*(d*(p-1)+n),d*(p-1))
        pol=[ceildiv(S*(den-n),den)]+[0]*(K)
        for e in range(1,E+1):
            for k,b,m in rule(e):
                if b:pol[k]+=ceildiv(S*n*(p-1)*(e+1)*b,d*p**(e+1)*m)
        coeff=multiply(coeff,pol,True)
    for p in P:
        if p>=LO:break
        n,d=gamma(p)
        add(p)
        for k,j,c in logs(p,n,d):
            angles.append((p,k,j,c))
            l1[k]+=abs(c)
    z0=down(zero)
    assert all(x<100*U for x in l1)
    periods={}
    for q in P:
        if q<LO:continue
        n,d=gamma(q)
        a=(q-1)*(n-d)
        assert a>=n
        k=(a//n).bit_length()-1
        cell=a*scale//(n*(1<<k))
        key=(n,d,k,cell,q>=start)
        periods.setdefault(key,[]).append(q)
    full=[0]*len(GRID)
    upper2=[0]*len(GRID)
    bands=[]
    clamped=0
    for (n,d,k,cell,active),qs in periods.items():
        L,R=qs[0],qs[-1]
        for p in qs:add(p)
        assert ceildiv((R-1)*(n-d),n)<65536*(1<<K)
        W=sum(ceildiv(S*n,d*q) for q in qs)
        W2=sum(ceildiv(S*n,d*q*(q-1)) for q in qs)
        bands.append((qs,n,d,L,R,down(zero),coeff.copy(),mean,W,W2,active))
    lower=[S]+[0]*K
    pos=0; outband=[]
    for qs,n,d,L,R,z,co,em,W,W2,active in bands:
        while pos<len(P) and P[pos]<=R:
            p=P[pos];pos+=1
            gn,gd=gamma(p)
            pol=[S*(gd*p-gn)//(gd*p)]+[0]*K
            for e in range(1,E+1):
                for k,b,m in rule(e):
                    if b:pol[k]+=S*gn*(p-1)*(e+1)*b//(gd*p**(e+1)*m)
            lower=multiply(lower,pol,False)
        assert all(l<=u for l,u in zip(lower,co))
        lost=em-sum(lower)
        assert 0<=lost 
        if active:
            full[0]+=ceildiv(W*lost,S)
            upper2[0]+=ceildiv(W2*lost,S)
        vals=[]
        w0=w1=x0=x1=0
        for q in qs:
            # Directed lower for the angular submeasure.
            mn=max(1,R-L)
            v1=U*n*(q-L)//(d*q*mn)
            v0=U*n*(mn-q+L)//(d*q*mn)
            vals.append([q,v0,v1])
            w0+=ceildiv(S*n*(mn-q+L),d*q*mn)
            w1+=ceildiv(S*n*(q-L),d*q*mn)
            x0+=ceildiv(S*n*(mn-q+L),d*q*mn*(q-1))
            x1+=ceildiv(S*n*(q-L),d*q*mn*(q-1))
        alloc=[]
        for j in range(K+1):
            if not active:
                alloc.append([len(GRID)-2,0,0,1])
                continue
            # Interpolation uses the same two grid points throughout each band.
            den=n*(1<<j)
            a0=(L-1)*(n-d);a1=(R-1)*(n-d)
            i=max(i for i,t in enumerate(GRID) if t*den<=a0)
            if i>=len(GRID)-1:
                i=len(GRID)-2
                a0=a1=GRID[-1]*den
                clamped+=1
            else:assert a1<=GRID[i+1]*den
            D=(GRID[i+1]-GRID[i])*den
            b0=GRID[i+1]*den-a0; b1=GRID[i+1]*den-a1
            e0=ceildiv(co[j]*(w0*b0+w1*b1),S*D)
            e1=ceildiv(co[j]*(w0*(D-b0)+w1*(D-b1)),S*D)
            full[i]+=e0; full[i+1]+=e1
            upper2[i]+=ceildiv(co[j]*(x0*b0+x1*b1),S*D)
            upper2[i+1]+=ceildiv(co[j]*(x0*(D-b0)+x1*(D-b1)),S*D)
            alloc.append([i,b0,b1,D])
        outband.append((vals,z,alloc))
    return P,angles,l1,z0,full,upper2,outband

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',default='near')
    parser.add_argument('--limit',type=int,default=400000)
    parser.add_argument('--start',type=int,default=LO)
    parser.add_argument('--scale',type=int,default=8)
    parser.add_argument('--low',type=int,default=10**10)
    parser.add_argument('--factor',type=int,default=1000)
    parser.add_argument('--schedule')
    opt=parser.parse_args()
    assert opt.scale>=4 and opt.scale&(opt.scale-1)==0
    sched=[tuple(s) for s in json.loads(Path(opt.schedule).read_text())] if opt.schedule else schedule(opt.factor)
    P,angles,l1,z0,full,upper2,bands=create(opt.output,opt.limit,opt.scale,opt.low,sched,opt.start)
    print('prepared',len(angles),'bands',len(bands),flush=True)
    t=wheel(opt.low)
    mx=[max(v[i] for k,v in t.items() if k) for i in range(len(GRID))]
    assert all(v[-1]==mx[-1] for v in t.values())
    baseline=ceildiv(sum(x*y for x,y in zip(full,mx)),CL)
    powers=ceildiv(sum(x*y for x,y in zip(upper2,t[0])),CL)
    print('baseline',baseline/S,'powers',powers/S,'base upper units 1e-16',ceildiv((powers+baseline)*10**16,S))
    print('abs prefix log norms',*[x/U for x in l1])
    print('grid',*[round(1e6*x*y/(CL*S)) for x,y in zip(mx,full)])
    with Path(opt.output+'.dat').open('w',encoding='ascii') as f:
        def row(*x):print(*x,file=f)
        row(K,E,len(angles),len(bands),len(GRID),z0,ceildiv((powers+baseline)*10**16,S))
        row(*GRID)
        row(*l1)
        for a in angles:row(*a)
        for v,z,alloc in bands:
            row(len(v),z)
            for a in v:row(*a)
            for a in alloc:row(*a)
        for i,r in t.items():
            if i:row(i,*[x-y for x,y in zip(mx,r)])
if __name__=='__main__':main()
