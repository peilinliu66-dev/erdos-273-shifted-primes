"""Exact integral evaluation of the low-stage proof when no pure group is fixed.
The only denominators are products of widths, gamma denominators, and prime powers.
Same mathematical operations as verifyflex273.verify(...,split=True,partial=True).
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verifyflex273 import *
from math import lcm
def basis(pols,pts):
    gscale=lcm(*(x[1]if isinstance(x,list)else 100 for _,_,gs,_,_ in pols for x in gs))
    side=[gscale*lcm(*(R[j]for R in pts.values())) for j in range(5)]
    return gscale,prod(side)
@cache
def prep(names,remain):
    group=spec([],names,remain)
    p,s,other,rest=labels()
    # A_j clears all unnormalised widths in direction j.
    A=[]
    for j in range(5):
        A.append(lcm(*(row[3].denominator if row[3] else P[j]**(row[2][j]-1)
                   for row in group.values()if row[2][j])))
    block={}
    for j in range(5):
        step={}
        for m,(d,h,e,u)in group.items():
            if not e[j]:continue
            w=A[j]*u.numerator//u.denominator if u else A[j]//P[j]**(e[j]-1)
            r=prod(P[i]**(k-1) for i,k in enumerate(e) if i!=j and k>1)
            check(w>0 and prod(A)%(A[j]*r)==0,'denominator')
            step[m]=(d,h^(1<<j),w,prod(A)//(A[j]*r))
        block[j]=step
    by=defaultdict(F)
    for m,(d,e)in other.items():
        if m in group:continue
        h=sum(1<<j for j,a in enumerate(e)if a)
        by[d,h]+=F(1,prod(b**(a-1)for b,a in zip(P,e)if a))
    return group,block,A,dict(by),rest
def limitation(key,allowed):
    if allowed is None:return None
    check(type(allowed)==list and len(allowed)>0 and type(allowed[0])==list,'bundle domain')
    first=len(key)-1;end=first+len(allowed[0])
    check(first<end<=len(S),'bundle width')
    names=tuple(S[first:end]);D=tuple(gcd(m,144)for m in names)
    check(all(type(row)==list and len(row)==len(names)and all(type(v)==int and 0<=v<d for v,d in zip(row,D))for row in allowed),'bundle addresses')
    options=[tuple((v+key[1])%d for v,d in zip(row,D))for row in allowed]
    def value(tag,price):
        take=[price[m]for m in names]
        check(all(len(v)==d for v,d in zip(take,D)),'bundle lengths')
        return sum(max(price[m])for m in tag if m not in names)+max(sum(v[a]for v,a in zip(take,row))for row in options)
    return value
def pin_coordinates(scope,pts,group,block,A):
    # One actual unit of width for each of the indicated pure groups.
    group=group.copy()
    block={j:row.copy() for j,row in block.items()}
    fixed=set();reservations=[]
    for i,domain in scope:
        check(type(i)==int and i in (-4,-14,-19) and i not in fixed,'distinct pin')
        fixed.add(i)
        a,h=purekeys[-i-1]
        d,mask,e,U=group[i]
        j=h.bit_length()-1
        m=d*P[j]
        check(h==mask==1<<j and e[j]==1 and U>1 and d==gcd(m,144)
             and a==gcd(m,N) and m not in B+S and 4<=m<=10**10 and
             all((m+1)%p for p in range(2,isqrt(m+1)+1)),'pin modulus')
        check(len(domain)>0 and len(set(domain))==len(domain)
             and all(type(v)==int and 0<=v<d for v in domain),'pin projection')
        if len(domain)>1:
            reservations.append((i,tuple(domain),U))
            continue
        for t,R in pts.items():
            if t%d==domain[0]:
                R[j]-=1
                check(R[j]>0,'pinned box')
        _,other,w,q=block[j][i]
        check(other==0 and w==A[j]*U,'unit group')
        block[j][i]=(d,other,w-A[j],q)
        group[i]=(d,h,e,U-1)
    def restrict(tags,ages):
        charge=sum(max(ages[i])for i in tags)
        for i,allowed,U in reservations:
            charge-=(max(ages[i])-max(ages[i][a] for a in allowed))/U
        return charge
    return group,block,restrict if reservations else None
def ints(key,P0,shifts,joint=None,allowed=None,scope=()):
    check(len(P0)>0,'strategy list')
    pts=dict(points(key,partial=True))
    names=tuple(sorted(P0[0][-1]))
    group,block,A,raw,rest=prep(names,S[len(key)-1:])
    gs,Z=basis(P0,pts)
    ages={m:[0]*row[0]for m,row in group.items()}
    import exactlow273
    paired=any(len(o)==6 for _,_,_,o,_ in P0)
    if paired:
        from lastpair273 import common,Terminal
        Z*=common(P0,pts,gs,joint)
    pairs=False;matching=False
    if joint is not None and not paired and exactlow273.enable() and exactlow273.os.environ.get('L273_PAIR')=='1':
        from jointlow273 import Joint
        pairs=type(joint) is Joint
        if exactlow273.os.environ.get('L273_MATCH')=='1' and type(joint).__module__=='jointmatch273':
            from jointmatch273 import Matching
            matching=type(joint) is Matching
            pairs=pairs or matching
    native=not paired and (joint is None or pairs) and exactlow273.enable()
    restrict=limitation(key,allowed)
    if scope:
        check(allowed is None and not paired,'pin proof format')
        group,block,restrict=pin_coordinates(scope,pts,group,block,A)
        gs,Z=basis(P0,pts)
    if joint is not None:
        if restrict is not None:
            check(getattr(joint,'supports_bundles',False),'combine low mechanisms')
            joint.limit=restrict
        joint.start(group,ages,Z*prod(A),sum(row[1] for row in P0))
    accel=[]
    probs={};lin={};tot=0
    for t,w,g,o,pr in P0:
        check(type(w)==int and w>0 and len(g)==5 and len(o) in (5,6) and sorted(o[:5])==list(range(5)) and
              tuple(sorted(pr))==names and t in pts,'policy')
        R=pts[t];tot+=w
        W=[gs*a for a in R]
        N1=[(x[0]*(gs//x[1]) if isinstance(x,list) else x*(gs//100)) for x in g]
        check(all(type(a)==int and a>=gs for a in N1),'gamma')
        N1=[min(u,v)for u,v in zip(N1,W)]
        if joint is not None and hasattr(joint,'advance'):joint.advance(t,w,pr)
        base=w*(Z//prod(W))
        row=lin.setdefault(t,[0]*32)
        prob=probs.setdefault(t,[0]*32)
        v=[base]
        for j in range(5):
            ny=[a*N1[j]for a in v]
            v=[a*W[j]for a in v]+ny
        duo=None
        if len(o)==6:
            duo=Terminal(o,R,N1,W,ages,A,group,t,pr)
            duo.adjust(v)
        for k,a in enumerate(v):row[k]+=a
        if native:
            accel.append((t,w,R,N1,o,pr))
            v=[base]
            for j in range(5):
                ny=[a*N1[j]for a in v]
                v=[a*(W[j]-N1[j])for a in v]+ny
            check(sum(v)==w*Z,'probabilities')
            for z,a in enumerate(v):prob[z]+=a
            continue
        zmap={0:base};remaining=prod(W)
        for j in o[:5]:
            remaining//=W[j]
            G=N1[j];threshold=A[j]*(G-gs)*R[j]
            items=block[j]
            rows=[(ages[m],t%items[m][0],*items[m][1:]) for m in pr if m in items]
            fresh={}
            for z,p in zmap.items():
                fresh[z|1<<j]=p*G
                if W[j]>G:fresh[z]=p*(W[j]-G)
                scale=p*remaining*(W[duo.i] if duo and j==duo.j else 1)
                if threshold==0:
                    for by,i,h,u,q in rows:
                        if not h&~z:by[i]+=scale*u*G*q
                else:
                    use=[a for a in rows if not a[2]&~z]
                    prev=0
                    for r in sorted({a[4]for a in use}):
                        need=threshold;k=scale*(r-prev)
                        if joint is not None:joint.slice(t,k,G,threshold,use,r)
                        for by,i,h,u,q in use:
                            if q<r:continue
                            b=u*G
                            if b>need:
                                by[i]+=k*(b-need);need=0
                            else:need-=b
                        prev=r
            if duo and j==duo.i:continue
            zmap=duo.update(zmap) if duo and j==duo.j else fresh
        check(sum(zmap.values())==w*Z,'probabilities')
        for z,v in zmap.items():prob[z]+=v
    shape=list(shapemoves([1]*5))
    for t,moves in shifts:
        check(t in probs,'shift point')
        for i,w in moves:
            check(type(w)==int and w>=0 and 0<=i<len(shape),'shape')
            for z,a in shape[i]:probs[t][z]+=a*w*Z
    cond={t:defaultdict(F,{k:F(v,Z)for k,v in enumerate(p)})for t,p in probs.items()}
    if native:
        main=exactlow273.total(group,block,A,Z,gs,tot,accel,restrict,ages if pairs else None)
        if pairs:
            if matching:from packedmatch273 import build
            else:from fastjoint273 import build
            build(joint,group,block,A,Z,gs,accel)
    elif restrict is not None:main=F(restrict(group,ages),Z*prod(A))
    else:main=F(sum(max(v)for v in ages.values()),Z*prod(A))
    if joint is not None:main=joint.finish(main)
    extra=F(0)
    for (d,h),f in raw.items():
        c=[0]*d
        for t,row in lin.items():c[t%d]+=row[h]
        extra+=f*max(c)/Z
    tail=N*6*max(row[31] for row in lin.values())*rest/Z
    return tot,main,extra,tail,cond,{t:pts[t] for t in probs}
if __name__=='__main__':
    from time import perf_counter
    for path in sys.argv[1:]:
        key,co,p,sh,*_=json.loads(Path(path).read_text())
        check(co==[],'free')
        a=perf_counter()
        b=ints(key,p,sh)
        print('integer',key,perf_counter()-a,float(sum(b[1:4])/b[0]),flush=True)
        if len(sys.argv)==2:
            a=perf_counter()
            c=verify(key,[],p,shifts=sh,budget=True,split=True,partial=True)
            print('Fraction',perf_counter()-a,[x==y for x,y in zip(b,c)][:4])
            assert b[:4]==c[:4] and set(b[4])==set(c[4]) and all(
                b[4][t][i]==c[4][t][i]for t in b[4]for i in range(32))

