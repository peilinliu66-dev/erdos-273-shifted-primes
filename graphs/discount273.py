from checkpolicy273 import points,P,F,check
from jointlow273 import Joint
def bounds(d,group,chosen):
    # Every entry is an integer lower bound in units 10^-15 for its
    # probability in the filled sequential process, before address selection.
    scale=10**15
    pts=dict(points(d[0],partial=True))
    ids=sorted({i for pair in chosen for i in pair})
    X={i:[]for i in ids}
    if not ids:return X
    D={}
    for i in ids:
        _,h,e,u=group[i]
        D[i]=[(j,u or F(1,P[j]**(k-1)))for j,k in enumerate(e)if k>0]
    for t,w,gg,o,_ in d[2]:
        if len(o)==6:
            for i in ids:X[i].append(0)
            continue
        R=pts[t]
        gamma=[min(R[j],F(*v)if type(v)==list else F(v,100))for j,v in enumerate(gg)]
        for i in ids:
            end=max(D[i],key=lambda u:o.index(u[0]))[0]
            z=scale
            for j,s in D[i]:
                a=gamma[j]*s/R[j]
                if j==end:a=max(F(),min(F(1),a+1-gamma[j]))
                check(0<=a<=1,'event cap')
                z=z*a.numerator//a.denominator
            X[i].append(z)
    return X
def exact(d,group,fees,scale,chosen):
    check(type(chosen)==list,'edge list')
    root={i:i for i in fees}
    tree={i:[]for i in fees}
    for edge in chosen:
        check(type(edge)==list and len(edge)==2 and all(type(v)==int and v in fees for v in edge),'node')
        i,j=edge
        check(root[i]!=root[j] and group[i][1]&group[j][1]==0,'cycle or shared coordinate')
        a,b=root[i],root[j]
        root={k:a if v==b else v for k,v in root.items()}
    caps=bounds(d,group,chosen)
    for i,j in chosen:
        a,b=len(fees[i]),len(fees[j])
        mat=[[0]*b for _ in range(a)]
        for m,(t,w,*_)in enumerate(d[2]):
            mat[t%a][t%b]+=w*caps[i][m]*caps[j][m]
        mat=[[z*scale//10**30 for z in row]for row in mat]
        tree[i].append((j,mat));tree[j].append((i,list(zip(*mat))))
    def down(i,prev):
        r=fees[i].copy()
        for j,D in tree[i]:
            if j==prev:continue
            x=down(j,i)
            for a,row in enumerate(D):r[a]+=max(u-p for u,p in zip(x,row))
        return r
    return sum(max(down(i,None))for i in set(root.values()))
class Rebate(Joint):
    supports_bundles=False
    def __init__(self,d,record=None,chosen=None,greedy=True):
        super().__init__(record)
        self.d=d
        self.greedy=greedy
        self.chosen=chosen;self.limit=self.adjust
    def start(self,group,ages,scale,total):
        super().start(group,ages,scale,total)
        self.group=group
    def adjust(self,keys,fees):
        base=sum(max(row)for row in fees.values())
        assert self.chosen is not None
        result=exact(self.d,self.group,fees,self.scale,self.chosen)
        check(0<=result<=base,'forest upper')
        self.change=F(base-result,self.scale*self.total)
        return result
