# Directed norm and absolute error propagation for the extra angular filters.
from math import prod
from pathlib import Path
from near_price import S,ceildiv,root,transform_cost,upward,primes
R=1<<32
B=1<<48
def sumv(*xs):return sum(a for a,e in xs),sum(e for a,e in xs)
def times(x,y):
    a,e=x;b,f=y
    return ceildiv(a*b,S),ceildiv(a*f+b*e,S)
def mul(x,n,d):
    a,e=x;return ceildiv(a*n,d),ceildiv(e*n,d)
def roundv(x,c):
    a,e=x;r=upward(a,c)
    return a+r,e+r
def transform(file,grid,f,g):
    def source(a,b):
        return roundv((ceildiv(a*S,b),0),f)
    with Path(file).open() as fp:
        def row():return list(map(int,fp.readline().split()))
        cutoff,nb,nn,nz=row()
        assert cutoff==10**13
        vals=[(0,0),(S,0)]
        for _ in range(nb):
            n,=row();a=b=0
            for _ in range(n):
                p,u,v=row()
                a+=abs(u);b+=abs(v)
            x=source(a,R);y=source(b,R*R)
            vals.extend((x,roundv(mul(sumv(times(x,x),y),1,2),64)))
        for _ in range(nn):
            a,b,d,j=row()
            assert max(a,b,d,j+1)<len(vals)
            vals.append(roundv(sumv(vals[a],times(vals[b],vals[j]),times(vals[d],vals[j+1])),64))
        cost=[(0,0)]*len(grid)
        for _ in range(nz):
            _,_,size,start,nfee=row()
            m=[(0,0)]*16
            for _ in range(size):
                k,h,*u=row()
                for i,j in enumerate(u,k):m[i]=sumv(m[i],mul(vals[h],j,B))
            assert size<=16
            m=[roundv(v,80) for v in m]
            for _ in range(nfee):
                n,=row()
                q=source(sum(abs(row()[1]) for _ in range(n)),R)
                for j in range(start,16):
                    t,x,y=row()
                    w=roundv(times(m[j],q),64)
                    for i,v in [(t,x),(t+1,y)]:
                        if v:cost[i]=roundv(sumv(cost[i],mul(w,v,B)),4)
    return [e+upward(a,g) for a,e in cost]
def extra_margins(file,grid,pmax):
    ts=primes(pmax)
    p1=[(3,5,7,11,p) for p in ts if p>97]
    p2=[(3,5,7,p,s) for p in ts if p>97 for s in ts if s<p]
    result=[[0]*len(grid)]
    for group,degree in ((p1,480),(p2,48)):
        f,g=(max(transform_cost(ps)[i] for ps in group) for i in range(2))
        assert g<10000
        w=transform(file,grid,f,g)
        result.append([root(degree)*len(group)*a for a in w])
        print('further group',len(group),'transform',f,g,'L2 margin',sum(result[-1])/S)
    return result
