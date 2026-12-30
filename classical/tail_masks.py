# Masked charges at scale 10^18. Reusable with either zero-cut or extended numerical tails.
import os,sys
from pathlib import Path
from itertools import product
import numpy as np
from math import gcd
import near_price
from near_price import Q,ceildiv,load
from mid_price import read
from near_cells import cell
from tail273 import smooth
from hybrid_price import binpath

F=1<<58
S=10**18
class Grid:
    def __init__(self):
        self.x,self.d,self.steps=smooth(10**17)
        self.xs=self.x.tolist()
        self.n=len(self.xs)
        self.cost=[0]*self.n
        self.savings=[0]*self.n
    def base(self,name):
        if name=="mid11":
            den,_,f,c,p=read(name+".bin")
            ar=np.maximum(0,f.astype(np.int64)-c.astype(np.int64))+p.astype(np.int64)
            levels=range(ar.shape[1])
            R=10**14
            assert den==F
        else:
            assert name in ("high32","high32far")
            levels=load(name+".dat")[1]
            ar=np.fromfile(name+".full",dtype="<u8").reshape(480,len(levels))
            ar[:,-1]=0
            R=10**13
        D=int(self.d.max())
        upper=sum(ceildiv(int(v)*R,F) for v in ar.ravel())
        assert upper*(D+1)<2**63
        xs=self.x%1155
        v=np.zeros(self.n,dtype=np.int64)
        for z,h in zip((i for i in range(1,1155) if gcd(i,1155)==1),ar):
            y=(np.gcd(xs*z+1,1155)==1).astype(np.int64)
            for i,j in self.steps:y[i]+=y[j]
            coeff=np.zeros(D+1,np.int64)
            for t,w in zip(levels,h):
                if t>=D:break
                coeff[t+1]=ceildiv(int(w)*R,F)
            v+=np.cumsum(np.cumsum(coeff))[y]
        for i,z in enumerate(v.tolist()):
            self.cost[i]+=ceildiv(16*Q*z,77*R*self.xs[i])
        print(name,"gross",sum(self.cost)/Q,flush=True)
    def extend(self,x,v,prob=False):
        assert list(x)==self.xs[:len(x)] and len(x)==len(v)
        raw=[p*t for p,t in zip(v,x)] if prob else list(v)
        assert min(raw)>=0
        raw+=[0]*(self.n-len(raw))
        for a,b in self.steps:
            for i,j in zip(a.tolist(),b.tolist()):
                if raw[i]<raw[j]:raw[i]=raw[j]
        return [s//t for s,t in zip(raw,self.xs)]
    def pay(self,raw,reason):
        print("deduction",reason,sum(raw)/Q,flush=True)
        self.savings=[a+b for a,b in zip(self.savings,raw)]
    def trial(self,key,add):
        # Stored output from expanded_tables.py save.
        t=[tuple(map(int,s.split())) for s in Path(key+"orig.txt").read_text().splitlines()]
        ax=self.extend([z[0] for z in t],[z[1] for z in t],True)
        if add:
            high=key.startswith("hx")
            topname="high32.dat" if high else "mid.dat"
            assert add.startswith("exh" if high else "exm")
            assert 13<=int(add[3:])<=(127 if high else 97)
            bx=self.extend(*near_price.prices(topname,binpath(add+".bin"),middle=True,
                  pulse=None if high else add+".meta"),True)
            ax=[max(a,b) for a,b in zip(ax,bx)]
        self.pay(ax,key+"+"+str(add))
    def direct(self,path):
        h,*rows=[tuple(map(int,s.split())) for s in Path(path).read_text().splitlines()]
        nx,m,r,w=h
        assert w==F and len(rows)==nx and m==r
        xs=[x for x,_ in rows]
        val=[16*Q*z//(77*F) for _,z in rows]
        self.pay(self.extend(xs,val),path)
    def occupancy(self,profile):
        if profile.startswith("hr"):
            import high_residual_price as rp
            assert 13<=int(profile[2:])<=127
            saved=near_price.fft_errors
            near_price.fft_errors=rp.fft_errors
            try:
                d=near_price.prices("high32.dat",binpath(profile+".bin"),middle=True)
            finally:near_price.fft_errors=saved
        elif profile.startswith("mr"):
            import mid_errors
            import mid_residual_price as rp
            assert 13<=int(profile[2:])<=97
            saved=mid_errors.pulse_margins
            mid_errors.pulse_margins=rp.margins
            try:
                d=near_price.prices("mid.dat",binpath(profile+".bin"),middle=True,pulse=profile)
            finally:mid_errors.pulse_margins=saved
        else:raise ValueError(profile)
        self.pay(self.extend(*d,True),profile)
    def save(self,out,lo,common):
        keys=list(product(range(1,5),range(3),range(2),range(2),range(2)))
        vals=[dict.fromkeys(keys,0) for _ in range(4)]
        for x,p,g in zip(self.xs,self.cost,self.savings):
            k=cell(x)
            for mask in range(4):
                a=1 if x%16 else 2*(int(x%32==0)==(mask&1))
                b=(1 if mask&2 else 2) if x%9 else 3*(int(x%27==0)==(mask>>1))
                vals[mask][k]+=(p-g)*a*b
        value=common
        with Path(out).open("w") as f:
            print(S,lo,1155,0,common,file=f)
            for tab in vals:
                for k,c in tab.items():
                    z=max(0,ceildiv(S*c,6*Q))
                    value+=z
                    print(*k,z,0,file=f)
        print("total",out,value,"at",S,"common",common,flush=True)
def make(kind,extra=None,useb=False,pair="mr43"):
    g=Grid()
    if kind=="high":
        g.base("high32");g.base("high32far")
        g.trial("hx37",extra)
        g.pay(g.extend(*near_price.prices("high32far.dat","high32far_run.bin",middle=True,
                   dual=[binpath("high32farH.bin"),binpath("high32farI.bin"),"integral"]),True),"high32far")
        g.occupancy("hr61")
        from artificial_price import evaluate as recover
        g.pay(recover(None,None,binpath("artificial.bin")),"artificial")
        for t in ("hcw9","hcw4b","hcgpu","hdgpu"):g.direct(t+".txt")
        g.save("highMask"+(extra or "")+".txt",5003,37168215709100)
    elif kind=="mid":
        assert pair in ("mr43","mr53")
        g.base("mid11");g.trial("mh23",extra);g.occupancy(pair)
        for t in ("midpowers","midpowersB","mc11x","mc11p","fc13A","fc13B","fc13C","../gpuA273"):
            g.direct(t+".txt")
        for c in "ABCDEFGI":g.direct("gpu_outer_"+c+".txt")
        if useb:g.direct("../gpuB273.txt")
        g.save("midMask"+(extra or "")+("" if pair=="mr43" else pair[1:])+("B" if useb else "")+".txt",103,521055900)
    else:raise ValueError(kind)
if __name__=="__main__":
    make(sys.argv[1],next((a for a in sys.argv[2:] if a.startswith("ex")),None),"--gpu-b" in sys.argv,"mr53" if "--mr53" in sys.argv else "mr43")
