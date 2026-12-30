import sys
from pathlib import Path
sys.path.insert(0,str(Path('..').resolve()))
import select273 as sel
from headscan273 import *
import headscan273 as scan
def replayselected(args):
    name=args.prefix
    certs=set(workfile(name+'.skip').read_text().split())
    import subprocess
    subprocess.run([sys.executable,'-X','utf8','select273.py','replay',str(workfile(name+'.skip').resolve())],cwd='..',check=True)
    pre=argparse.Namespace(prefix='allfirst',heads='all',until=3,batch=1000)
    keys=[k for k in scan.replay(pre) if not sel.test(k[0],k[1],certs)]
    assert keys==loadkeys(name,3)
    for d in range(4,args.until+1):
        remaining={w for key in keys for w in children(key)}
        if not remaining:break
        with gzip.open(workfile(name+'.'+str(d)+'.cert.gz'),'rt')as f:
            settings=json.loads(f.readline())
            stack=[]
            def check():
                if stack:
                    rows=certify(name+'.check',[key for key,w in stack],d,[w for key,w in stack],**settings)
                    assert all(row[1]=='1' for row in rows)
                    stack.clear()
            for line in f:
                a,b=line.split(':')
                key=tuple(map(int,a.split()))
                remaining.remove(key)
                stack.append((key,list(map(int,b.split()))))
                if len(stack)>=args.batch:check()
            check()
        keys=loadkeys(name,d)
        assert len(remaining)==len(keys) and remaining==set(keys)
        print('checked',d,'left',len(keys))
    return keys
if __name__=='__main__':
    mode,name,src,r,u,l,it,de=sys.argv[1:]
    assert mode=='replay'
    replayselected(argparse.Namespace(prefix=name,heads='all',resume=int(r),until=int(u),batch=1000))
