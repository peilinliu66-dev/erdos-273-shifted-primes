# Integer sup-norm error propagation for the PULSE transfer.
from math import prod
from near_price import ceildiv,primes,S
FP=1<<56
R=1<<32
def pulse_margins(meta,grid,pmax,coarse,active=None):
    with open(meta) as f:
        def row():return list(map(int,f.readline().split()))
        C,start,np,cut,breakq,extra,gap=row()
        assert C==16 and start==21 and pmax<103
        ef=[0]*C
        mass=FP
        total=0
        suffix=[]
        for k in range(np):
            p,E,w,*m=row()
            assert E==(4 if p<103 else 2)
            local=[[0,0,0,0]]+[[0]+m[3*j:3*j+3] for j in range(E)]
            rate=sum((e+1)*sum(t) for e,t in enumerate(local))
            if k>=start:
                co=row();a=list(zip(co[::3],co[1::3],co[2::3]))
                assert len(a)==C and all(x+y<=w for _,x,y in a)
                total+=ceildiv(w*mass,R)
                suffix.append((local[1][1],local[2][1],local[2][2],a))
            else:
                nex=ef.copy()
                for b in range(E+1):
                    for j in range(1,4):
                        v=sum(t[j] for t in local[b:])
                        if v:
                            for i in range(j,C):nex[i]+=ceildiv(v*ef[i-j],R)+1
                ef=nex
            mass=ceildiv(mass*(R+rate),R)
    assert 3*mass<1<<64 and total<4*FP
    print('unnormalized mass upper',mass/FP,'weighted upper',total/FP,'event gap',gap)
    qlist=primes(pmax)
    trials=[[],[],[]]
    trials[0].append(1155)
    for p in (qlist if active is None else active):
        trials[1].append(1155*p)
        for q in qlist:
            if q<p or (active is not None and q>p):trials[2].append(coarse*p*q)
    phi=prod(p-1 for p in (3,5,7,11) if coarse%p==0)
    under=[];over=[]
    for j,mod in enumerate(trials):
        v=(480,480,phi)[j]
        z=[0]*len(grid);z1=z.copy()
        if mod:
            from collections import Counter
            bins=Counter(1<<(ceildiv(extra//103,n)-1).bit_length() for n in mod)
            for cap,mult in bins.items():
                E=ef.copy();B=[2*cap*gap]*C
                y=[0]*len(grid);y1=y.copy()
                for c,l,h,data in suffix:
                    for i,(t,x,b) in enumerate(data):
                        if x:
                            y[t]+=ceildiv(x*E[i],R)+1
                            y1[t]+=ceildiv(x*B[i],R)
                        if b:
                            y[t+1]+=ceildiv(b*E[i],R)+1
                            y1[t+1]+=ceildiv(b*B[i],R)
                    for i in reversed(range(1,C)):
                        E[i]+=ceildiv(2*c*E[i-1],R)+1+ceildiv(3*l*E[i-1],R)+1
                        B[i]+=ceildiv((c+l)*B[i-1],R)+1
                        if i>=2:
                            E[i]+=ceildiv(3*h*E[i-2],R)+1
                            B[i]+=ceildiv(h*B[i-2],R)+1
                for t,u in enumerate(y):
                    z[t]+=ceildiv(S*mult*v*(u+512),FP)
                    z1[t]+=ceildiv(S*mult*v*(y1[t]+512),FP)
        print('moduli',len(mod),'total possible under, over',sum(z)/S,sum(z1)/S)
        under.append(z);over.append(z1)
    return under,over
