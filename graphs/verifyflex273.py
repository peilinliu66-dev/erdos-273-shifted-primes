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
