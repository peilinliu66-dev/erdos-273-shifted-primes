"""Rational verification of the six-address weights, S-assignments, and the late charge."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verifyflex273 import *
def dirs(c):
    a,b,h=H[c]
    return ([32] if a<5 else [])+([8] if b<3 else [])+[k for k in (1,2,4) if h&k==0]
def base(c):return (c//32)*32+c%8
def idx(r,c):return (r if c!=base(c) else r%2,c)
def authority(cond,rems,lifts,moves):
    C=defaultdict(F)
    for r,i,w in lifts:
        check(0<=i<160 and 0<=r<6 and idx(r,i)==(r,i) and type(w)==int and w>=0,'lift domain')
        C[r,i]=max(w,C[r,i])
    w=defaultdict(F)
    for c,(a,b,h) in enumerate(H):
        d=2**min(a,4)*3**min(b,2)
        need=(a==5)+2*(b==3)
        z=(h//4)*4+(h//2%2)*8+(h%2)*16
        v=[F(0)]*d
        for t,row in cond.items():
            if t not in rems:continue
            s=sum(max(0,row[z|l]) for l in range(4) if l&need==need)
            if s:
                v[t%d]+=s*prod(max(1,1/rems[t][k]) for k in range(5) if (z|need)>>k&1)
        for r in range(gcd(d,6)):
            t=max(C[r,c],max(v[r::gcd(d,6)]))
            w[r,c]+=t
            if a>1:w[idx(r,c-32)]-=t
            if b>0:w[idx(r,c-8)]-=t
            if a>1 and b>0:w[idx(r,c-40)]+=t
    for r,c,j,k,q in moves:
        check(0<=r<6 and 0<=c<160 and isinstance(q,int) and q>=0,'payment move')
        check(j in dirs(c) and (k==0 or k in dirs(c) and j!=k),'direction')
        if k:
            w[idx(r,c)]+=q;w[idx(r,c+j)]-=q;w[idx(r,c+k)]-=q;w[idx(r,c+j+k)]+=q
        else:w[idx(r,c)]-=q;w[idx(r,c+j)]+=q
    return w
def integral_authority(cond,rems,lifts,moves):
    # All t retain the original integer widths. Clear the mask masses once.
    from math import lcm
    check(set(cond)==set(rems) and all(len(v)==5 and min(v)>=1 for v in rems.values()),'integer box widths')
    scale=lcm(*(x.denominator for row in cond.values()for x in row.values()))
    rows={}
    for t,row in cond.items():
        check(set(row)==set(range(32)),'full mask support')
        a=[max(0,x.numerator)*(scale//x.denominator) for x in (row[z]for z in range(32))]
        u=[]
        for h in range(8):
            z=(h//4)*4+(h//2%2)*8+(h%2)*16
            a0,a1,a2,a3=a[z:z+4]
            u.extend((a0+a1+a2+a3,a1+a3,a2+a3,a3))
        rows[t]=u
    C=defaultdict(int);w=defaultdict(int)
    for r,i,m in lifts:
        check(0<=i<160 and 0<=r<6 and idx(r,i)==(r,i) and type(m)==int and m>=0,'lift domain')
        C[r,i]=max(m*scale,C[r,i])
    for c,(a,b,h) in enumerate(H):
        d=2**min(a,4)*3**min(b,2);step=gcd(d,6)
        j=4*h+(a==5)+2*(b==3)
        v=[0]*d
        for t,row in rows.items():v[t%d]+=row[j]
        for r in range(step):
            y=max(C[r,c],max(v[r::step]))
            w[r,c]+=y
            if a>1:w[idx(r,c-32)]-=y
            if b>0:w[idx(r,c-8)]-=y
            if a>1 and b>0:w[idx(r,c-40)]+=y
    for r,c,j,k,q in moves:
        check(0<=r<6 and 0<=c<160 and isinstance(q,int) and q>=0,'payment move')
        check(j in dirs(c) and (k==0 or k in dirs(c) and j!=k),'direction')
        q*=scale
        if k:
            w[idx(r,c)]+=q;w[idx(r,c+j)]-=q;w[idx(r,c+k)]-=q;w[idx(r,c+j+k)]+=q
        else:w[idx(r,c)]-=q;w[idx(r,c+j)]+=q
    return {p:F(x,scale)for p,x in w.items()}
@cache
def tables():
    grid=highprices(static=True)
    v,*rows=[list(map(int,l.split())) for l in (root/'earlymask273.txt').read_text().splitlines()]
    check(v==[10**18,10**11,26,101,0],'early mask')
    early=[]
    for a,b,h in H:
        i=(min(a,4)-1)*24+min(b,2)*8+h
        sub=[j for j in range(4)if j&((a>=4)+2*(b>=2))==(a==5)+2*(b==3)]
        fac=sum((2,2,1,1)[j]for j in sub)
        mu=(4,2,1,1)[min(a,4)-1]*(6,2,1)[min(b,2)]*(1 if h&4 else 4)*(1 if h&2 else 6)*(1 if h&1 else 10)
        early.append(F(6*N,fac*mu*10**18)*sum(rows[i+j*96][5] for j in sub))
    late=[grid[t][0]-v for t,v in zip(H,early)]
    check(min(late)>=0,'late bound')
    return early,late,[grid[t][2] for t in H]
def lateprice(W,d,prices,err):
    # variables (c,r) for r=0,1 denote a common base, r=2..7 denote the six local increments.
    due=defaultdict(int)
    for c,row in enumerate(W):
        for r,w in enumerate(row):
            due[base(c),r%2]+=w;due[c,r+2]+=w
    weights=defaultdict(int)
    for i,v in d:
        check(type(i)==type(v)==int and i>=0 and v>=0,'late dual')
        weights[i]+=v
    who=iter(range(100000))
    def nxt():return weights[next(who)]
    def cap(c,w):
        for r in range(2):due[base(c),r]-=w
        for r in range(2,8):due[c,r]-=w
    def move(c,r,j,k=0,w=None):
        if w is None:w=nxt()
        t=base(c) if r<2 else c
        if k:
            due[t,r]+=w;due[t+j,r]-=w;due[t+k,r]-=w;due[t+j+k,r]+=w
        else:due[t,r]-=w;due[t+j,r]+=w
    nxt()
    u=[]
    for c in range(160):
        a=nxt();u.append(a);cap(c,a)
        if c==base(c):
            a=nxt()
            for r in range(2,8):due[c,r]-=a
        dr=dirs(c)
        for j in dr:
            if j!=8 and c==base(c):
                for r in range(2):move(c,r,j)
            for r in range(2,8):move(c,r,j)
        for i,j in enumerate(dr):
            for k in dr[:i]:
                if 8 in (j,k):continue
                if c==base(c):
                    for r in range(2):move(c,r,j,k)
                else:
                    for r in range(6):
                        a=nxt();move(c,r%2,j,k,a);move(c,r+2,j,k,a)
    # Cover dual rounding defects by the corresponding true capacities.
    for (c,r),v in list(due.items()):
        if v>0:u[c]+=v;cap(c,v)
    check(max(due.values())<=0,'late dual')
    return sum(a*p for a,p in zip(u,prices))+max(a*p for a,p in zip(u,err))
def compute(data,joint=None,scope=()):
    check(len(data) in (8,9),'format')
    key,path,pol,shift,lifts,moves,W,late=data[:8]
    allowed=data[8] if len(data)==9 else None
    if len(data)==9:check(allowed is not None,'restricted extensions')
    check(len(W)==160 and all(len(v)==6 and min(v)>=0 and all(type(x)==int for x in v)for v in W),'terminal')
    check(path==[],'unrestricted pure groups')
    from intlow273 import ints
    tot,main,extra,tail,cond,rems=ints(key,pol,shift,joint,allowed,scope)
    low=main+extra+tail
    w=integral_authority(cond,rems,lifts,moves)
    early,lprices,eps=tables()
    ext=sum(max(0,v-W[c][r])* (early[c]+lprices[c]+eps[c]) for (r,c),v in w.items())
    lateval=lateprice(W,late,lprices,eps)
    fee=F(0)
    for c,row in enumerate(W):
        m=max(row);p=max(sum(row[::2]),sum(row[1::2]))
        fee+=m*early[c]+(p-m)*early[base(c)]
    print('head',key[0],'fixed',len(path),'policies',len(pol),'weight',tot)
    print('main extra tail rounding late early raw',*[round(float(x/tot),14) for x in (main,extra,tail,ext,lateval,fee,low+ext+lateval+fee)],flush=True)
    return tot,low+ext+lateval+fee
if __name__=='__main__':
    for path in sys.argv[1:]:compute(json.loads(Path(path).read_text()))

