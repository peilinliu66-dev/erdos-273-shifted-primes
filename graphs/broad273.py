import sys,os,io,gzip,json,subprocess
from pathlib import Path
import headscan273 as driver
from headscan273 import *
from functools import cache
@cache
def coords(k):
    return np.array([x for x in range(144) if all(x%m!=a for m,a in zip(B,starts()[k]))],int)
def render(key,swap=True):
    u=coords(key[0])
    a=np.full(len(u),5);b=np.full(len(u),7);c=np.full(len(u),11)
    rows={5:a,7:b,11:c}
    for m,y in zip(S,key[1:]):
        r=gcd(144,m)
        rows[m//r]-=u%r==y
    s=key[1] if swap else 0
    return [(int((x+s)%144),int(h),int(j),int(k))for x,h,j,k in zip(u,a,b,c)if min(h,j,k)>0]
def structures(keys,d):
    for k in keys:
        r=np.array(render(k))
        yield r[:,0],r[:,1:]
def branchkeys(keys):
    return [c for key in keys for c in children(key)]
def verifyfile(keys,name,d,batch=1000):
    driver.boards=structures
    t0=perf_counter()
    todo=set(keys)
    assert len(todo)==len(keys)
    nodes=0
    with gzip.open(workfile(name+'.'+str(d)+'.cert.gz'),'rt')as f:
        specs=json.loads(f.readline())
        part=[]
        def check():
            nonlocal nodes
            if not part:return
            data=driver.certify(name+'.check',[k for k,w in part],d,[w for k,w in part],**specs)
            assert all(x[1]=='1' for x in data)
            nodes+=sum(int(r[2])for r in data)
            part.clear()
        for line in f:
            k,w=line.split(':')
            key=tuple(map(int,k.split()))
            todo.remove(key)
            part.append((key,list(map(int,w.split()))))
            if len(part)==batch:check()
        check()
    left=[key for key in keys if key in todo]
    assert left==loadkeys(name,d)
    summary(d,keys,left,nodes,t0,'checked')
    return left
def pick(prefix,d,start,stop):
    return [k for k in loadkeys(prefix,d)if start<=k[0]<stop]
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['replay'])
    p.add_argument('prev')
    p.add_argument('name')
    p.add_argument('src')
    p.add_argument('d',type=int)
    p.add_argument('until',type=int)
    p.add_argument('--r0',type=int,default=0)
    p.add_argument('--r1',type=int,default=303)
    p.add_argument('--models',default='am14,am22')
    p.add_argument('--budget',type=int,default=80)
    p.add_argument('--iters',type=int,default=34)
    p.add_argument('--depth',type=int,default=26)
    p.add_argument('--batch',type=int,default=4096)
    p.add_argument('--ref',default='p14')
    p.add_argument('--same',action='store_true')
    args=p.parse_args()
    keys=pick(args.prev,args.d,args.r0,args.r1)
    mdl=[args.src+x for x in args.models.split(',')]
    for d in range(args.d+(not args.same),args.until+1):
        if not keys:break
        if d>args.d:keys=branchkeys(keys)
        print(args.name,'depth',d,'initial',len(keys),flush=True)
        if args.mode=='replay':keys=verifyfile(keys,args.name,d)
