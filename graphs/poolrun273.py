from broad273 import *
from fractions import Fraction
def environment(src):
    env=os.environ.copy()
    for k in ('POOLED_ONLY','NO_REPAIR'):env[k]='1'
    env['LOW_MODEL']=filename(src+'pure.lower')
    return env
def call(src,params,binary,req):
    assert binary in ('poolcheck273', 'mixcheck273', 'fastcheck273', 'volcheck273', 'foldcheck273', 'tricheck273', 'paricheck273', 'ratecheck273', 'netcheck273', 'capcheck273', 'unioncheck273', 'passcheck273', 'flagcheck273')
    program=filename(binary)
    cmd=[program,*map(str,params),filename(src+'pure.integer')]
    v=subprocess.run(cmd,env=environment(src),input=req.getvalue().encode('ascii'),stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    if v.returncode:
        raise RuntimeError((v.stderr+v.stdout[-160:]).decode('utf8','backslashreplace')[-1500:])
    return v.stdout.decode('ascii').splitlines(),v.stderr.decode('utf8','backslashreplace').splitlines()
def check(src,d,rows,budget,depth,step,binary):
    if not rows:return 0
    n,m,data=groups(d);s=io.StringIO()
    print(len(rows),smoothcost(),file=s)
    for i,(key,w)in enumerate(rows):
        pts=render(key);assert len(pts)==len(w)
        print(i,2,depth,2,step,len(pts),n,m,file=s)
        for p,a in zip(pts,w):print(*p,a,file=s)
        print(data,file=s)
    out,logs=call(src,[budget],binary,s)
    assert len(out)==len(rows)+1 and out[-1].startswith('REPLAY ')
    for i,r in enumerate(out[:-1]):
        assert r.split()[:2]==[str(i),'1'],(rows[i][0],r)
    return sum(int(r.split()[2])for r in out[:-1])
def sweep(keys,name,d,a):
    assert keys and len(set(keys))==len(keys)
    path=workfile(name+'.'+str(d)+'.cert.gz')
    remaining=[];nodes=checks=0
    t=perf_counter()
    args=dict(src=a.src,d=d,budget=a.budget,depth=a.depth,step=a.step)
    assert a.action=='replay'
    if a.action=='replay':
        todo=set(keys)
        batch=[]
        with gzip.open(path,'rt') as f:
            opt=json.loads(f.readline());assert opt['d']==d
            for r in f:
                k,w=r.split(':');k=tuple(map(int,k.split()))
                todo.remove(k);batch.append((k,list(map(int,w.split()))))
                if len(batch)>=min(1200,a.batch):
                    nodes+=check(**opt,rows=batch);batch.clear()
            nodes+=check(**opt,rows=batch)
        remaining=[k for k in keys if k in todo]
        assert remaining==loadkeys(name,d)
    summary(d,keys,remaining,nodes,t,name+' '+a.action)
    return remaining
def main():
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=['replay'])
    for k in ['prev','name','src']:p.add_argument(k)
    for k in ['d','until']:p.add_argument(k,type=int)
    p.add_argument('--same',action='store_true')
    p.add_argument('--program',default='pool273')
    p.add_argument('--checker',default='poolcheck273')
    for k,v in dict(r0=0,r1=303,batch=2048,iters=44,budget=165,depth=29,step=3,sample=0).items():
        p.add_argument('--'+k,type=int,default=v)
    a=p.parse_args()
    keys=pick(a.prev,a.d,a.r0,a.r1)
    if a.sample:keys=keys[::max(1,len(keys)//a.sample)][:a.sample]
    for d in range(a.d+(not a.same),a.until+1):
        if not keys:break
        if d>a.d:keys=branchkeys(keys)
        print('starting',d,len(keys),'over',len(set(k[0]for k in keys)),flush=True)
        keys=sweep(keys,a.name,d,a)
if __name__=='__main__':main()
