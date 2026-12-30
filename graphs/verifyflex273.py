"""Verify low-axis tests with higher powers and unassigned pure groups.
Run from graphs/ with Python 3.10 or newer. Uses standard-library fractions."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from checkpolicy273 import *
def spec(kept,priority,remaining=()):
    pure,single,other,rest=labels()
    left=set(range(len(purekeys)))
    for j,z in kept:left.remove(j)
    check(set(-i-1 for i in priority if i<0)==left,'free pure groups')
    check(set(remaining)<=set(priority),'remaining one-digit placements')
    check(len(priority)==len(set(priority)) and set(single)<=set(priority),'sequence')
    group={}
    for i in priority:
        if i<0:
            a,h=purekeys[-1-i]
            j=h.bit_length()-1
            e=tuple(int(k==j) for k in range(5))
            group[i]=(gcd(a,144),h,e,pure[a,h])
        elif i in remaining:
            d=gcd(i,144);j=P.index(i//d)
            group[i]=(d,1<<j,tuple(int(k==j) for k in range(5)),F(1))
        elif i in single:
            d,h=single[i];group[i]=(d,h,tuple((h>>k)&1 for k in range(5)),0)
        else:
            d,e=other[i]
            h=sum(1<<j for j,a in enumerate(e)if a)
            group[i]=(d,h,e,0)
    return group
def atstage(priority,group,R,j):
    v=[]
    for m in priority:
        d,h,e,u=group[m]
        if not e[j]:continue
        cap=u/R[j] if u else min(1,F(1,P[j]**(e[j]-1))/R[j])
        q=prod(min(1,F(1,P[k]**(e[k]-1))/min(1,R[k]))for k in range(5)if k!=j and e[k]>1)
        v.append((m,d,h^(1<<j),cap,q))
    return v
def marginal(v,z,g):
    rows=[(m,d,u,q)for m,d,h,u,q in v if not (h&~z)]
    if not rows:return
    qs=sorted({q for m,d,u,q in rows});idx={a:i for i,a in enumerate(qs)}
    masses=[0]*len(qs);length=[b-a for a,b in zip([0]+qs,qs)]
    threshold=1-1/g
    for m,d,u,q in rows:
        val=0
        for k in range(idx[q]+1):
            b=masses[k]
            val+=length[k]*min(u,max(0,b+u-threshold))
            masses[k]+=u
        yield m,d,g*val
def shapemoves(R):
    from itertools import combinations
    J=[j for j in range(5) if R[j]>=1]
    fixed=sum(1<<j for j in range(5) if R[j]<1)
    for j in J:yield [(fixed,-1),(fixed|1<<j,1)]
    for i,j in combinations(J,2):
        b=(1<<i)|(1<<j)
        for z in range(32):
            if z&b or z&fixed!=fixed:continue
            yield [(z,1),(z|b,1),(z|1<<i,-1),(z|1<<j,-1)]
def inheritcols(cond,rems,data,side=None):
    pts,dual=data
    check(set(pts)>=set(cond) and len(set(pts))==len(pts) and set(dual)<=set(['2','3']) and dual,'insertion order')
    unspent={(t,z):max(0,w) for t,row in cond.items() for z,w in row.items()}
    result=defaultdict(F)
    for k,(key,part) in enumerate(dual.items()):
        primary=int(key)
        inh,alloc=part
        masses=defaultdict(lambda:defaultdict(F))
        for i,w in alloc:
            check(isinstance(w,int) and w>=0 and 0<=i<32*len(pts),'order allocation')
            t,z=pts[i//32],i%32
            if t not in rems:continue
            masses[t][z]+=w
            unspent[t,z]=unspent.get((t,z),0)-w
        if k+1==len(dual):
            for (t,z),w in unspent.items():
                if w>0:masses[t][z]+=w
        extra=defaultdict(lambda:defaultdict(F))
        for id0,id1,r,s in inh:
            a,b,h=H[id0];c,d,g=H[id1]
            check((a,b)==(c,d) and g>h and (h^g)in (1,2,4) and isinstance(s,int) and s>=0,'monotonicity')
            m=2**min(a,4) if primary==2 else 3**min(b,2)
            check(0<=r<m,'primary residue')
            for i in (range(1,a+1)if primary==3 else [a]):
                for j in (range(b+1)if primary==2 else [b]):
                    extra[i,j,h][r]-=s
                    extra[i,j,g][r]+=s
        for a,b,h in H:
            d=2**min(a,4)*3**min(b,2)
            m=2**min(a,4) if primary==2 else 3**min(b,2)
            need=(a==5)+2*(b==3)
            state=4*(h>>2)+8*((h>>1)&1)+16*(h&1)
            W=[F(0)]*d
            for t,row in masses.items():
                R=rems[t]
                s=sum(row[state|l]for l in range(4)if l&need==need)
                if s:
                    factor=prod(max(1,1/R[j])for j in range(5)if (state|need)>>j&1)
                    W[t%d]+=s*factor
            result[a,b,h]+=max(0,max(w+extra[a,b,h][v%m] for v,w in enumerate(W)if side is None or v%2==side))
    return dict(result)
def verify(key,path,policies,lift=None,shifts=None,budget=None,verbose=True,details=False,split=False,partial=False):
    pure,single,other,rest=labels()
    remaining=S[len(key)-1:] if partial else ()
    group=spec(path,policies[0][-1],remaining);order0=sorted(group)
    pts=dict(points(key,partial=partial))
    weights=defaultdict(F);tot=0
    mix=defaultdict(lambda:defaultdict(F))
    high=defaultdict(lambda:defaultdict(F))
    cond=defaultdict(lambda:defaultdict(F))
    linear=defaultdict(lambda:defaultdict(F))
    for t,w,gidx,order,priority in policies:
        limits=[F(*v) if isinstance(v,list) else F(v,100) for v in gidx]
        check(t in pts and isinstance(w,int) and w>0 and len(limits)==5 and min(limits)>=1 and sorted(order)==list(range(5)) and sorted(priority)==order0, 'policy')
        y=pts[t];R=lower_u(y,pure,path,t)
        check(min(R)>0,'empty point')
        gamma=[min(max(F(1),q),v)for q,v in zip(R,limits)]
        Z=[b/q for b,q in zip(gamma,R)]
        pr=[min(1,z) for z in Z]
        tot+=w
        weights[t]+=w*N*6*prod(Z)
        pvec={0:F(1)}
        for j in order:
            v=atstage(priority,group,R,j)
            fresh={}
            for z,q in pvec.items():
                if pr[j]<1:fresh[z]=q*(1-pr[j])
                fresh[z|(1<<j)]=q*pr[j]
                for m,d,b in marginal(v,z,gamma[j]):
                    mix[m][t%d]+=w*q*b
            pvec=fresh
        check(sum(pvec.values())==1,'rank distribution')
        for z,v in pvec.items():cond[t][z]+=w*v
        for mask in range(1,32):
            linear[t][mask]+=w*prod(gamma[j] for j in range(5)if mask>>j&1)
    check(tot>0,'empty certificate')
    rems={t:lower_u(pts[t],pure,path,t) for t in linear}
    for t,step in shifts or []:
        c=list(shapemoves(rems[t]))
        for k,v in step:
            check(isinstance(v,int) and v>=0,'shift')
            for z,q in c[k]:cond[t][z]+=v*q
    for t,row in (cond.items() if budget is None else []):
        R=rems[t]
        for a,b,h in H:
            d=2**min(a,4)*3**min(b,2)
            need=(a==5)+2*(b==3)
            state=4*(h>>2)+8*((h>>1)&1)+16*(h&1)
            s=sum(max(0,row[state|l])for l in range(4)if l&need==need)
            factor=prod(max(1,1/R[j])for j in range(5)if (state|need)>>j&1)
            high[a,b,h][t%d]+=s*factor
    prices={t:[[min(1,F(1,p**k)/R[j])for k in range(34)] for j,p in enumerate(P)]for t,R in rems.items()}
    extra=F(0)
    for m,(d,e) in other.items():
        if m in group:continue
        use=[(j,a-1) for j,a in enumerate(e) if a]
        h=sum(1<<j for j,k in use)
        by=defaultdict(F)
        for t,tab in prices.items():
            by[t%d]+=linear[t][h]*prod(tab[j][k] for j,k in use)
        extra+=max(by.values())
    main=sum(max(v.values())for v in mix.values())
    tail=rest*max(weights.values())
    if split:return tot,main,extra,tail,cond,rems
    columns=inheritcols(cond,rems,budget) if budget else {g:max(v.values()) for g,v in high.items()}
    if lift is not None:
        check(len(lift)==160 and all(isinstance(x,int) for x in lift),'lift')
        columns={g:max(columns[g],x) for g,x in zip(H,lift)}
    high0=chargehigh(columns)
    total=(main+extra+tail+sum(high0))/tot
    if verbose:
        print('head',key[0],'fixed',len(path),'ordered',len(group),'policies',len(policies),'active',len(weights),'gross',tot,flush=True)
        print('ordered,extra,smooth,high+,high-,err',*[round(float(x/tot),12)for x in (main,extra,tail,*high0)])
        print('cost ceiling * 10^15',-((-total*10**15)//1),'reject' if total<1 else 'open',flush=True)
    if details:return total,high0,mix
    return total
if __name__=='__main__':
    for name in sys.argv[1:]:verify(*json.loads(Path(name).read_text()))

