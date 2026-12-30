# Outward integer margins and final scalar bounds for near_bound.cpp.
from math import isqrt
from fractions import Fraction
from pathlib import Path
import argparse,struct
import numpy as np
from near_prepare import S,U,E,K,ceildiv,primes,LO
Q=10**25
EPS=1<<52
def root(n):return 0 if n==0 else isqrt(n-1)+1
def upward(x,f=1):return ceildiv(x*f,EPS)+1
def load(path):
    with Path(path).open() as f:
        def row():return list(map(int,f.readline().split()))
        k,e,a,b,g,z0,gross=row()
        assert k==K and e==E
        grid=row();l1=row()
        for _ in range(a):f.readline()
        bands=[]
        for _ in range(b):
            n,z=row()
            x=y=0
            for _ in range(n):
                _,u,v=row()
                x+=u;y+=v
            bands.append((z,x,y,[row() for _ in range(K+1)]))
    return gross,grid,l1,bands
def stages(p):
    n=p-1;row=[]
    while n>1:
        r=2
        while n%r:r+=1
        row.append(r);n//=r
    return row
def transform_cost(ps):
    f=g=0
    for p in ps:
        for r in stages(p):
            c=40+6*r
            f+=c;g+=root(r)*c
    return f+20,g+20
def fft_errors(grid,l1,bands,f,g):
    # Bounds on an exact channel, a computed channel and their difference.
    # All values are scaled by S. Positive remainders are rounded upwards.
    X=[0];Y=[0];m0=len(primes(LO-1))
    for k,x in enumerate(l1[1:],1):
        a=ceildiv(x*S,U)
        e=m0*(10000+ceildiv((E*k+1)*S,U))+upward(a,f)
        X.append(a+e)
        Y.append(e)
    v=[S];w=[0]
    for k in range(1,K+1):
        a=ceildiv(sum(h*X[h]*v[k-h] for h in range(1,k+1)),S*k)
        e=ceildiv(sum(h*(Y[h]*v[k-h]+X[h]*w[k-h]) for h in range(1,k+1)),S*k)
        r=upward(a,400)
        v.append(a+r);w.append(e+r)
    u=[0]*len(grid);e=[0]*len(grid)
    for z,x,y,alloc in bands:
        c=ceildiv((x+y)*S,U)
        ce=upward(2*c,f+40)
        for k in range(K,0,-1):
            a=v[k]+ceildiv((2*c+ce)*v[k-1],S)
            er=w[k]+ceildiv((2*c+ce)*w[k-1]+ce*v[k-1],S)
            r=upward(a,40)
            v[k]=a+r;w[k]=er+r
        for k,(i,al,be,d) in enumerate(alloc):
            for t,a,b in [(i,al,be),(i+1,d-al,d-be)]:
                h=ceildiv(z*(x*a+y*b)*S,d*U*U)
                he=upward(ceildiv(z*c,U),f+80)
                mag=ceildiv((h+he)*v[k],S)
                inc=ceildiv((h+he)*w[k]+he*v[k],S)
                r=upward(u[t]+mag,4)
                u[t]+=mag+r
                e[t]+=inc+r
    return [a+upward(b,g) for a,b in zip(e,u)]
def margins(grid,l1,bands,pmax,coarse,extra=0):
    tr=[p for p in primes(pmax)]
    small=[p for p in (3,5,7,11) if coarse%p==0]
    groups=[[(3,5,7,11)],[(3,5,7,11,p) for p in tr],
            [(*small,r,p) for p in tr for r in tr if r<p]]
    out=[]
    for g in groups:
        f=max([0]+[transform_cost(ps)[0] for ps in g])
        h=max([0]+[transform_cost(ps)[1] for ps in g])
        errs=fft_errors(grid,l1,bands,f,h+extra)
        phi=1
        if g:
            for p in g[0]:
                if p<=11:phi*=p-1
        out.append([root(phi)*len(g)*x for x in errs])
        print('group',len(g),'DFT',f,h,'sum L2 margin',sum(out[-1])/S)
    return out
def quantize(y,e,sgn):
    a,b=float(y).as_integer_ratio()
    assert a>=0
    return max(0,sgn*ceildiv(sgn*a*Q*(10**9+sgn),b*10**9)+sgn*e)
def prices(data,binfile,cellfile=None,angfile=None,far=0,middle=False,pulse=None,dual=None,extra=None,groups=None,chosen=None,hybrid=None,cutfile=None):
    gross,grid,l1,bands=load(data)
    with Path(binfile).open('rb') as f:
        pmax,n,nq,coarse,NB=struct.unpack('<5i',f.read(20))
        rebate=struct.unpack('<d',f.read(8))[0]
        x=np.fromfile(f,dtype='<i4',count=n).tolist()
        D=np.fromfile(f,dtype='<i4',count=n).tolist()
        m=np.fromfile(f,dtype='<f8').reshape(n,NB,10)
    if pulse:
        from mid_errors import pulse_margins
        em,emlo=pulse_margins(pulse,grid,97 if extra else pmax,coarse)
        if extra:
            from extra_errors import extra_margins
            additional=extra_margins(extra,grid,pmax)
            for j,v in enumerate(additional):
                for t,w in enumerate(v):
                    em[j][t]+=w;emlo[j][t]+=w
    else:em=emlo=margins(grid,l1,bands,pmax,coarse,20 if middle else 0)
    wheel=quantize(rebate,ceildiv(77*sum(emlo[0])*Q,S*32),-1)
    opts=[]
    for k in range(1,65):
        c=max(Fraction(2*(k*j-64),64*j*(j-1)) for j in range(2,131))
        opts.append((k,c.numerator,c.denominator))
    if hybrid:
        from hybrid_price import Correction
        correction=Correction(hybrid,pmax,nq,NB,grid,l1,bands,pulse=pulse,extra=extra)
    if dual:
        from mid_dual_price import Dual
        selector=Dual(dual,x,D,nq,pmax,NB,opts)
    if cutfile:
        from cut_bound import Cuts
        assert dual and hybrid
        cuts=Cuts(cutfile,nq,pmax,NB,(x[:nq],D[:nq],grid))
    tot=0;gain=[];new=0
    table={}
    for i in range(n):
        d=D[i]
        if d not in table:
            e,f,h=[ceildiv(sum(a for t,a in zip(grid,v) if t<d)*Q,S) for v in em]
            a,b,_=[ceildiv(sum(z for t,z in zip(grid,v) if t<d)*Q,S) for v in emlo]
            table[d]=(e,a*d,e*d*d,b*d,f*d,h*d,(f+2*h)*d*d,b*d*d,b*d,h*d)
        v=0
        for group,r in enumerate(m[i]):
            if r[8]<=0 and r[3]<=0:
                if chosen is not None:
                    a0=chosen.get((i,group),0);v+=a0
                    if groups is not None:groups[i,group]=a0
                continue
            M,L,J,A,Y,B,T,Z,U1,V=[quantize(z,u,s) for z,u,s in
                  zip(r,table[d],(1,-1,1,-1,1,1,1,-1,-1,1))]
            if hybrid and i<nq:
                A,Y,B,T,Z,V=correction.apply(i,group,d,A,Y,B,T,Z,V)
            best=0
            for k,p,q in opts:
                value=k*U1//64-ceildiv(p*V,q)
                if value>best:best=value
                if i>=nq:continue
                disc=4096*J+k*k*T-128*k*Z
                assert disc>=0
                pen=max(0,ceildiv(k*Y-64*L+root(M*disc),128))
                value=k*A//64-ceildiv(p*B,q)-pen
                if value>best:best=value
            if dual and i<nq:
                value=selector.bound(i,group,d,B,T,table[d][0],table[d][3])
                if cutfile:
                    low=selector.ofs[i]+group*4*(d+1)
                    extra_value=cuts.bound(i,group,d,B,T,table[d][0],table[d][3],selector.tab[low:low+4*(d+1)])
                    value=max(extra_value,value)
                if value>best:
                    new+=16*(value-best)//(77*x[i]);best=value
            if chosen is not None:best=max(best,chosen.get((i,group),0))
            if groups is not None:groups[i,group]=best
            v+=best
        gain.append(16*v//(77*x[i]))
        tot+=gain[-1]
    if dual:print("extra conditional gain",new/Q)
    if middle:return x,gain
    ans=Q*gross//10**16-wheel-tot
    print('trials through',pmax,'wheels',wheel/Q,'trials',tot/Q)
    print('finite 1e-16 ceiling',ceildiv(ans*10**16,Q),'upper',ans/Q)
    if cellfile:
        from near_cells import cells,direct
        if angfile.endswith(".full"):
            direct(cellfile,angfile,data,x,gain,gross,far)
        else:cells(cellfile,angfile,data,x,gain,ans+tot,far)
    return ans
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('data');p.add_argument('bin')
    p.add_argument("--cells");p.add_argument("--wheel");p.add_argument("--far",type=int,default=0)
    p.add_argument("--dual",nargs="+")
    opt=p.parse_args()
    prices(opt.data,opt.bin,opt.cells,opt.wheel,opt.far,dual=opt.dual)
