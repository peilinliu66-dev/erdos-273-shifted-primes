# Lower endpoints for two monotone supermodular physical-label surrogates.
import argparse
from pathlib import Path
from math import isfinite
from near_price import S as ERR,Q,ceildiv,margins,load,quantize
from phase_price import ab,C,S,cell,rows
from tail_masks import F,smooth
from more_masks import inputs

def payment(kind,more,cap=127):
    high=kind=="high"
    if high:
        assert more==0 and 127<=cap<=251
        names=["hcw9","hcw4b","hcgpu","hdgpu"]
        upper="highMaskexh73.txt" if cap==127 else f"highMaskExt{cap}.txt"
        out="highMaskLower.txt" if cap==127 else f"highMaskLower{cap}.txt"
    elif kind=="mid":
        names=["mc11x","fc13A","fc13B","fc13C","../gpuA273","../gpuB273"]
        names+=["gpu_outer_"+k for k in "ABCDEFGI"]
        if more:names.extend(str(p.with_suffix('')) for k,p,n in inputs()[:more])
        upper="midMaskexm61r53B"+('2' if more==6 else '2_'+str(more) if more else '')+".txt"
        out="midMaskLower"+(str(more) if more else '')+".txt"
    else:raise ValueError(kind)
    x,d,f=smooth(10**17)
    xs=x.tolist()
    with Path(kind+("_first.txt" if cap==127 else f"_first{cap}.txt")).open() as file:
        P,N,nt,peak=map(int,file.readline().split())
        assert (P,N)==((cap,2048) if high else (151,512))
        assert max(d[:N])==peak
        gross=[]
        for i in range(N):
            a,b,v=file.readline().split()
            assert int(a)==xs[i] and int(b)==d[i] and isfinite(float(v)) and float(v)>=0
            gross.append(float(v))
        assert not file.read().strip()
    _,grid,l1,bands=load("high32.dat" if high else "mid.dat")
    assert nt==sum(t<peak for t in grid)
    if high:
        for _,_,_,alloc in bands:
            for a in alloc:
                if grid[a[0]+1]-grid[a[0]]>1:a[1]=a[2]=0
        over0,under1,_=margins(grid,l1,bands,P,105)
    else:
        from angular_errors import pulse_margins
        with open("angular.meta") as f0:
            assert list(map(int,f0.readline().split()))[3:6]==[10**11,0,10**11]
        under,over=pulse_margins("angular.meta",grid,P,105)
        over0,under1=over[0],under[1]
    direct=[0]*N
    for name in names:
        h,*t=rows(name+".txt")
        assert h[0]==len(t)>=N and h[1]==h[2]>0 and h[3]==F
        assert all(u==xs[i] and v>=0 for i,(u,v) in enumerate(t))
        for i in range(N):direct[i]+=t[i][1]
    err=[1+ceildiv(int(k)*Q*sum(u+v for t,u,v in zip(grid,over0,under1) if t<k),ERR) for k in d[:N]]
    v0=[quantize(z,e,-1)for z,e in zip(gross,err)]
    vals=[max(0,v-ceildiv(Q*y,F))for v,y in zip(v0,direct)]
    print("grid",P,N,nt,peak,xs[N-1],"gross",sum(v*16/(77*x*Q)for v,x in zip(v0,xs)),
          "direct",sum(v*16/(77*x*F)for v,x in zip(direct,xs)),
          "net",sum(v*16/(77*x*Q)for v,x in zip(vals,xs)),
          "margin",sum(v*16/(77*x*Q)for v,x in zip(err,xs)))
    vals+=[0]*(len(xs)-N)
    for a,b in f:
        for i,j in zip(a.tolist(),b.tolist()):
            if vals[i]<vals[j]:vals[i]=vals[j]
    pos={k:i for i,k in enumerate(C)}
    lo=[0]*384
    for x,v in zip(xs,vals):
        if v:
            j=pos[cell(x)]
            for m in range(4):
                lo[j+96*m]+=16*S*ab(x,m)*v//(462*x*Q)
    h,*u=rows(upper)
    assert h[:4]==[S,5003 if high else 103,1155,0]
    assert [tuple(t[:5])for t in u]==C*4
    assert all(0<=a<=b[5]+h[-1] for a,b in zip(lo,u))
    assert sum(max(0,a-b[5])for a,b in zip(lo,u))<=h[-1]
    with open(out,'w') as o:
        print(*h[:4],0,file=o)
        for k,v in zip(C*4,lo):print(*k,v,0,file=o)
    print("lower",sum(lo),"top",sum(z[5] for z in u)+h[-1],"positive",sum(v>0 for v in lo),"file",out)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("kind",choices=["high","mid"])
    p.add_argument("--more",type=int,default=0,choices=[0,6,7,8,9,10])
    p.add_argument("--cap",type=int,default=127)
    a=p.parse_args()
    payment(a.kind,a.more,a.cap)
