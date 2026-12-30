from mid_price import read
from near_price import prices,ceildiv,Q
from near_cells import cell
from itertools import product
from tail273 import smooth
from pathlib import Path
from math import gcd
import argparse, numpy as np
def collect(file,meta,trial,output,extras,pulse=None,dual=None,extra=None,hybrid=None,cutfile=None):
    F,loss,f,c,p=read(file)
    groups={}
    x,gain=prices(meta,trial,middle=True,pulse=pulse,dual=dual,groups=groups)
    if extra:
        old=sum(gain)
        assert len(extra) in (2,4,5)
        hgroups={} if hybrid else None
        tmp,gain=prices(meta,extra[0],middle=True,pulse=pulse,extra=extra[1],chosen=groups,dual=extra[2:],groups=hgroups)
        assert tmp==x and sum(gain)>=old
        print("extra higher trial gain", (sum(gain)-old)/Q)
    if hybrid:
        assert extra and pulse and len(hybrid)>=5
        old=sum(gain)
        tmp,gain=prices(meta,extra[0],middle=True,pulse=pulse,extra=extra[1],chosen=hgroups,dual=hybrid[:3],hybrid=hybrid[3:],cutfile=cutfile)
        assert tmp==x and sum(gain)>=old
        print("extra hybrid gain",(sum(gain)-old)/Q)
    if pulse:leak=0;nt=52
    else:n,w,leak,nt=np.fromfile(Path(meta).with_suffix('.stream'),count=4,dtype='<u8').tolist()
    assert F==2**58 and nt>=52
    assert np.all(f<2**63) and np.all(c<2**63) and np.all(p<2**63)
    first=(f.astype(np.int64)-c.astype(np.int64)).clip(min=0)
    powers=p.astype(np.int64)
    v=first+powers
    assert np.all(v>=0)
    discounts=[(x,[g*t for g,t in zip(gain,x)])]
    for extra in extras:
        temp=Path(extra).read_text().splitlines()
        nx,steps,rows,den=map(int,temp[0].split())
        assert den==F and len(temp)==1+nx and steps==rows
        xsline=[];saved=[]
        for j,line in enumerate(temp[1:]):
            xs,a=map(int,line.split())
            assert x[j]==xs
            xsline.append(xs);saved.append(16*a*Q//(77*den))
        discounts.append((xsline,saved))
    CL=10**17;R=10**14
    xl,dl,steps=smooth(10**10)
    xu,du,stepsu=smooth(10**17)
    peak=int(du.max())
    assert x==xl[:len(x)].tolist()
    # Before dividing by x, each genuine gain is nondecreasing under divisibility.
    gain=[0]*len(xu)
    for grid,lower in discounts:
        assert grid==xu[:len(grid)].tolist()
        raw=lower+[0]*(len(xu)-len(grid))
        for a,b in stepsu:
            for i,j in zip(a.tolist(),b.tolist()):
                if raw[i]<raw[j]:raw[i]=raw[j]
        print('gain within measured X',sum(v//t for v,t in zip(lower,grid))/Q,
              'extended by divisibility',sum(v//t for v,t in zip(raw,xu.tolist()))/Q)
        for j,val in enumerate(raw):gain[j]+=val
    gain=[g//t for g,t in zip(gain,xu.tolist())]
    charge=np.zeros(len(xu),np.int64)
    total=sum(v.ravel().tolist())
    assert (ceildiv(total*R,F)+v.size)*peak<2**63
    def prefix(h,n):
        ar=np.zeros(n+1,np.int64)
        for j,z in enumerate(h):
            if j>=n:break
            ar[j+1]=ceildiv(int(z)*R,F)
        return np.cumsum(np.cumsum(ar))
    m=int(dl.max())
    for r,h in zip((i for i in range(1,1155) if gcd(i,1155)==1),v):
        y=(np.gcd(1+r*xl,1155)==1).astype(np.int64)
        for a,b in steps:y[a]+=y[b]
        charge[:len(xl)]+=prefix(h,m)[y]
    assert total<2**63
    charge[len(xl):]=prefix(v.sum(axis=0),peak)[du[len(xl):]]
    keys=list(product(range(1,5),range(3),range(2),range(2),range(2)))
    out={k:0 for k in keys}
    for j,(t,s) in enumerate(zip(xu.tolist(),charge.tolist())):
        y=ceildiv(16*Q*s,77*t*R)
        if j<len(gain):y-=gain[j]
        out[cell(t)]+=y
    dx=CL*77//32-int(((((16*CL)//77)//xu)*du).sum())
    err=ceildiv(Q*77*(loss+leak),32*F)+ceildiv(Q*total*dx,CL*F)
    common=ceildiv(err*10**16,Q)
    ans=common
    with Path(output).open('w',encoding='ascii') as z:
        print(10**16,103,1155,0,common,file=z)
        for i in keys:
            a=max(0,ceildiv(out[i]*10**16,Q))
            print(*i,a,0,file=z)
            ans+=a
    print('leak+lost cost',err/Q,'all gains',sum(gain)/Q,'upper units 1e-16',ans)
if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('file')
    arg.add_argument('meta')
    arg.add_argument('trial')
    arg.add_argument('output')
    arg.add_argument('extras',nargs='*')
    arg.add_argument("--pulse")
    arg.add_argument("--dual",nargs="+")
    arg.add_argument("--extra",nargs="+")
    arg.add_argument("--hybrid",nargs="+")
    a=arg.parse_args()
    collect(a.file,a.meta,a.trial,a.output,a.extras,a.pulse,a.dual,a.extra,a.hybrid)
