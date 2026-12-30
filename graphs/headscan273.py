import io,json,re,argparse,sys,os,gzip,subprocess
from fractions import Fraction
from functools import cache,lru_cache
from collections import defaultdict
from math import gcd
from pathlib import Path
from time import perf_counter
from shlex import quote
from sympy import divisors,isprime
import numpy as np
from status273 import store
F=Fraction
def workfile(name):
    if not re.fullmatch(r'[A-Za-z0-9_.-]+',name) or name in ('.','..'):
        raise ValueError(name)
    return store/name
def filename(name):return str(workfile(name))
def quoted(name):return quote(filename(name))
def command(code):subprocess.run(['bash','-c',code],check=True)
V=[d for d in divisors(55440) if d>=4 and isprime(d+1)]
def gaps(layout,n=720):
    x=np.arange(n)
    for m,r in layout.items():
        if n%m==0:x=x[x%m!=r]
    return x
N=55440
B=[m for m in V if 144%m==0]
S=[m for m in V if m//gcd(m,144) in (5,7,11)]
M=[m for m in V if m//gcd(m,144) in (35,55,77,385)]
P=(5,7,11)
def profile(k,depth=17):
    assert isinstance(k,dict)
    raw=k
    A={m:raw[m] for m in B}
    u=gaps(A,144)
    y=np.array([P]*len(u))
    for m in S[:depth]:
        d=gcd(m,144);i=P.index(m//d)
        y[:,i]-=(u%d==raw[m]%d)
    live=y.min(axis=1)>0
    return u[live],y[live],A,raw
ORDER=[(20,5),(18,3),(30,5),(48,2),(28,7),(36,3),(90,3),(16,2),(80,5),(176,2),(126,3),(112,2),(66,11),(10,5),(252,3),(144,3),(120,5),(336,2),(140,5),(80,2),(180,3),(126,7),(70,7),(144,2)]
Q=(2,3,5,7,11)
def ceil(x):return -(-x//1)
def smooth_groups(L=10**10):
    import math
    sieve=bytearray([1])*(math.isqrt(L+1)+1)
    primes=[]
    for i in range(2,len(sieve)):
        if sieve[i]:
            primes.append(i)
            for j in range(i*i,len(sieve),i):sieve[j]=0
    def prime(n):
        for t in primes:
            if t*t>n:return True
            if n%t==0:return False
        return True
    G=defaultdict(F);count=0
    def visit(m,i):
        nonlocal count
        if i==5:
            if N%m and prime(m+1):
                g=math.gcd(m,N)
                mask=sum(1<<j for j,p in enumerate(Q) if (m//g)%p==0)
                G[g,mask]+=F(g,m);count+=1
            return
        while m<=L:
            visit(m,i+1);m*=Q[i]
    visit(2,0)
    assert count==3518
    return G
@lru_cache(None)
def pool():
    return smooth_groups()
def maskq(g):
    return sum(1<<Q.index(p)for p in P if g%p==0)
AUG=[(88,11),(112,7),(126,7),(180,5),(198,11),(240,5),(336,7),(396,11),(1008,7)]
def lowtable(depth,order):
    G=defaultdict(Fraction)
    for (g,h),t in pool().items():G[g,h|maskq(g)]+=t
    for m in [*S[depth:],*M]:G[m,maskq(m)]+=1
    key=[]
    for g,p in order:
        i=(g,1<<Q.index(p))
        if i in G and i not in key:key.append(i)
    key+=sorted((k for k in G if k not in key and k[1].bit_count()==1),key=lambda i:-float(G[i])/i[0])
    pre=len(key);key+=sorted(set(G)-set(key))
    out=[]
    for g,h in key:
        d=gcd(g,144);v=G[g,h]*10**15
        out.append(f'{d} {h} {v//1} {ceil(v)} {g}')
    return len(out),pre,'\n'.join(out)
def orders():
    few=[(20,5),(30,5),(18,3),(126,7),(198,11)]
    rest=[(36,3),(88,11),(112,7),(48,2),(180,5),(240,5),(396,11)]
    return [ORDER[:4]+AUG+ORDER,
            few+rest+AUG+ORDER,
            few+[rest[j]for j in (2,1,4,0,5,3,6)]+AUG+ORDER,
            [few[j]for j in (2,3,4,1,0)]+rest+AUG+ORDER,
            [few[j]for j in (0,2,1,3,4)]+[rest[j] for j in (1,2,3,0,4,5,6)]+AUG+ORDER,
            [few[j]for j in (2,3,4,0,1)]+[rest[j] for j in (0,4,6,1,2,3,5)]+AUG+ORDER]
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
COST=10**15
def up(v):
    z=-(-v//1)
    assert 0<=z<10**18
    return z
@cache
def starts():
    rows=Path('../headchoices273.txt').read_text().splitlines()
    data=[tuple(map(int,row.split()))for row in rows]
    assert B==[4,6,12,16,18,36,72]and len(data)==303
    assert all(len(y)==len(B)and all(0<=a<b for a,b in zip(y,B))for y in data)
    return data
def layout(key):
    return dict(zip(B,starts()[key[0]]))|dict(zip(S,key[1:]))
@cache
def addresses(i,d):
    u=gaps(dict(zip(B,starts()[i])),144)
    return sorted(set(map(int,u%d)))
def children(key):
    h=len(key)-1
    assert 0<=h<len(S)
    d=gcd(S[h],144)
    previous=[(gcd(144,m),a)for m,a in layout(key).items()]
    seen=set()
    for a in addresses(key[0],d):
        color=(a%2,*(gcd(d,e,a-b)for e,b in previous if (a-b)%2==0))
        if color not in seen:
            seen.add(color)
            yield key+(a,)
@cache
def smoothcost():return up(N*COST*smooth_tail())
@cache
def groups(d):return lowtable(d,orders()[0])
def boards(keys,d):
    for key in keys:
        assert len(key)==1+d
        u,Y,_,_=profile(layout(key),d)
        assert len(u)>0
        yield u,Y
def certify(prefix,keys,d,weights,budget,models,depth,dynamic=2,late=None,binary='front303'):
    n,m,low=groups(d)
    assert len(keys)==len(weights)
    with gzip.open(workfile(prefix+'.verify.gz'),'wt',compresslevel=1)as f:
        print(len(keys),smoothcost(),file=f)
        for z,((u,Y),w)in enumerate(zip(boards(keys,d),weights)):
            assert len(w)==len(u)and 0<sum(w)<5*10**17 and min(w)>0
            print(z,dynamic,depth,2,3,len(u),n,m,file=f)
            for row in zip(u,*Y.T,w):print(*row,file=f)
            print(low,file=f)
    before=('LATE_MODEL='+quoted(late+'.split')+' ')if late else ''
    assert binary in ('front303','frontdeep') and type(budget)==int
    code='set -o pipefail; gzip -cd '+quoted(prefix+'.verify.gz')+' | '+before+'./'+binary+' '+str(budget)+' '+' '.join(quoted(k+'.integer')for k in models)+' > '+quoted(prefix+'.log')
    command(code)
    lines=workfile(prefix+'.log').read_text().splitlines()
    assert len(lines)==1+len(keys)and lines[-1].startswith('REPLAY ')
    data=[line.split()for line in lines[:-1]]
    assert all(int(r[0])==i and r[1]in ('0','1')for i,r in enumerate(data))
    return data
def readheads(s):
    if s=='all':return list(range(303))
    vals=set()
    for h in s.split(','):
        a,sep,b=h.partition('-')
        if sep:vals.update(range(int(a),int(b)+1))
        else:vals.add(int(a))
    assert vals and min(vals)>=0 and max(vals)<303
    return sorted(vals)
def loadkeys(prefix,d):
    return [tuple(map(int,q.split()))for q in workfile(prefix+'.'+str(d)+'.open').read_text().splitlines()]
def summary(d,keys,missing,nodes,t0,category='solve'):
    passed=len(keys)-len(missing)
    print(category,'depth',d,'rows',len(keys),'passed',passed,'left',len(missing),'heads left',len({x[0]for x in missing}),'nodes',nodes,'elapsed',round(perf_counter()-t0,2),flush=True)
def replay(args):
    t0=perf_counter();name=args.prefix
    keys=[(h,)for h in readheads(args.heads)]
    for d in range(args.until+1):
        if d:keys=[w for key in keys for w in children(key)]
        if not keys:break
        nodes=0
        todo=set(keys)
        with gzip.open(workfile(name+'.'+str(d)+'.cert.gz'),'rt')as f:
            settings=json.loads(f.readline())
            choices=[]
            for line in f:
                a,b=line.split(':')
                key=tuple(map(int,a.split()))
                todo.remove(key)
                choices.append((key,list(map(int,b.split()))))
        for h in range(0,len(choices),args.batch):
            group=choices[h:h+args.batch]
            data=certify(name+'.replay',[x[0]for x in group],d,[x[1]for x in group],**settings)
            assert all(x[1]=='1'for x in data)
            nodes+=sum(int(x[2])for x in data)
        missing=[key for key in keys if key in todo]
        assert missing==loadkeys(name,d)
        summary(d,keys,missing,nodes,t0,'replay')
        keys=missing
    return keys
