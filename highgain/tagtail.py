"""Bound the *aggregate* payments on selected labels, retaining their exact full-pool residual."""
from tagprice import *
from packtags import cell
from math import prod
V=1<<54
def val(u,p):
    i=0
    while u%p==0:u//=p;i+=1
    return i
def muexact(u,c):
    a,b,h=H[c]
    S=[(2,a,5),(3,b,3),(5,h//4,1),(7,h//2%2,1),(11,h%2,1)]
    return prod(F(1,p**max(v,val(u,p))) if v==k else F(p-1,p**(v+1)) if v>=val(u,p) else F(0)for p,v,k in S)
def smooth(xmax):
    v=[2]
    for p in (2,3,5,7,11):
        for x in v:
            if x*p<=xmax:v.append(x*p)
    return sorted(v)
def ceiling(t):return -((-t.numerator)//t.denominator)
def tail(alpha):
    h,*rows=[list(map(int,l.split()))for l in Path(alpha).read_text().splitlines()]
    den,cutoff,delta,a,b,x,u,y=h
    assert den==R and cutoff==300000000 and delta==320
    assert all(6<=v<=u and v%6==0 and n>=1 and z>=0 for v,z,n in rows)
    baseX=[(s,cell(s),16*R//(77*s))for s in smooth(x)]
    error=[F(0)for _ in H]
    for v,z,n in rows:
        p=[R*muexact(v,c)for c in range(160)]
        assert sum(p)==F(R,v)
        for s,c,j in baseX:
            if s%v==0:p[c]-=j
        assert min(p)>=0
        error=[e+d*F(z,V)+n for e,d in zip(error,p)]
    return h,[ceiling(e)for e in error]
def save(dest,source,alpha,tabs):
    h,e=tail(alpha)
    _,_,_,a,b,x,u,y=h; lower=[0]*160
    z=sorted((load_table(str(Path(t).resolve())),t)for t in tabs)
    assert z[0][0][0]==a and z[-1][0][1]==b
    def primes(maxp):return [k for k in range(2,maxp+1) if all(k%d for d in range(2,int(k**.5)+1))]
    assert all(sum(g<=k<=h for (g,h,t),_ in z)==1 for k in primes(b) if k>=a)
    for (g,h,t),src in z:
        with Path(src).open()as f:
            assert list(map(int,f.readline().split()))==[R,300000000,320,g,h,x,u,y]
        for c in range(160):
            arr=t[:,c+3]
            if len(arr)*int(arr.max())<1<<63:lower[c]+=int(arr.sum())
            else:lower[c]+=sum(map(int,arr))
    with np.load(source,allow_pickle=False)as f:
        arrays=dict(f)
    assert tuple(arrays['header'][:2])==(a,b)
    upper=[v+d for v,d in zip(lower,e)]
    assert min(lower)>=0 and max(upper)<1<<63
    arrays['aggregate']=np.array([lower,upper],dtype=np.int64)
    print('sum endpoints',sum(lower)/R,sum(upper)/R)
    np.savez(dest,**arrays)
if __name__=='__main__':save(sys.argv[1],sys.argv[2],sys.argv[3],sys.argv[4:])

