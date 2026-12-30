# Lower bound on an enlarged positive-part functional before low-rank compression.
from pathlib import Path
from itertools import product
import numpy as np
from near_cells import cell
from tail273 import smooth,ceildiv
C=list(product(range(1,5),range(3),range(2),range(2),range(2)))
S=10**18
R=2**60
def rows(file):return [list(map(int,s.split())) for s in Path(file).read_text().splitlines() if s.strip()]
def htotal(k,m):
    a,b,c,d,e=k
    H=[4,2,1,1][a-1]*[6,2,1][b]*(1 if c else 4)*(1 if d else 6)*(1 if e else 10)
    n=[1,2,3,6 if m&1 else 4][a-1]*[2,4,9 if m&2 else 6][b]*(9 if c else 4)*(13 if d else 6)*(21 if e else 10)
    return ceildiv(R*H*n*(1 if m&2 else 2),55440*2*4*6*10*6)
def ab(x,m):
    a=1 if x%16 else 2*(int(x%32==0)==(m&1))
    b=(1 if m&2 else 2) if x%9 else 3*(int(x%27==0)==(m>>1))
    return a*b
def evaluate(upper='blockMask.txt',source='phase_alpha.txt',out='blockMaskLower.txt',screen=None):
    header,*prices=rows(upper)
    assert header==[S,300000000,1155,320,0] and [tuple(r[:5])for r in prices]==C*4
    (unit,top,delta,count),*ph=rows(source)
    assert (unit,top,delta,count)==(2**54,300000000,320,7558882)
    assert [r[0] for r in ph]==[10**9,250000000,50000000,15000000,3200000]
    allmass=sum(r[1]for r in ph)
    assert 0<allmass<2**63
    X,D,steps=smooth(10**12)
    xx=X.tolist();dd=D.tolist()
    pairs=[(i,j) for a,b in steps for i,j in zip(a.tolist(),b.tolist())]
    assert len(set(pairs))==len(pairs)
    grid=np.arange(1155,dtype=np.int64)
    test=(np.gcd(1+grid[:,None]*grid[None,:],1155)==1).astype(np.int64)
    err=[0]*len(xx)
    if screen:
        h,*t=rows(screen)
        assert h==[unit,top,delta,len(ph)] and len(t)==len(ph)
    for jphase,(L,mass,threshold,*w) in enumerate(ph):
        assert len(w)==1155 and min(w)>=0 and sum(w)<=mass
        if screen:
            a,b,c,s,*y=t[jphase]
            assert (a,b,c)==(L,mass,threshold) and 0<=max(y)<=s<=sum(w)
            assert min(y)>=0 and xx[len(y)-1]<=L<xx[len(y)]
            y+=[0]*(len(xx)-len(y))
        else:
            value=(test@np.asarray(w,dtype=np.int64)).tolist()
            y=[value[x%1155] if x<=L else 0 for x in xx]
        for a,b in pairs:y[a]+=y[b]
        best=[v if x<=L else 0 for x,v in zip(xx,y)]
        for a,b in pairs:
            if best[a]<best[b]:best[a]=best[b]
        gap=[min(threshold,v-z)for v,z in zip(y,best)]
        assert min(gap)>=0
        err=[a+b for a,b in zip(err,gap)]
        print('endpoint',L,'phase gap',sum(v*16/(77*x*unit)for x,v in zip(xx,gap)))
    values=[0]*384
    totalgap=0
    where={k:i for i,k in enumerate(C)}
    for m in range(4):
        loss=[0]*96
        hidden=[0]*96
        cost=[0]*96
        for x,d,gap in zip(xx,dd,err):
            w=16*R*ab(x,m)
            if not w:continue
            i=where[cell(x)]
            loss[i]+=d
            hidden[i]+=w//(462*x)*d
            cost[i]+=ceildiv(w,462*x)*gap
        for i,k in enumerate(C):
            total=htotal(k,m)
            assert total>=hidden[i]
            gap=cost[i]+allmass*(total-hidden[i]+loss[i])
            per=1+ceildiv(S*(unit+gap),unit*R)
            totalgap+=per
            j=96*m+i
            values[j]=max(0,prices[j][5]-per)
    with Path(out).open('w')as f:
        print(*header,file=f)
        for k,v in zip(C*4,values):print(*k,v,0,file=f)
    print('full gap',totalgap/S,'lower',sum(values),'at',S,'positive',sum(v>0 for v in values))
if __name__=='__main__':evaluate()
