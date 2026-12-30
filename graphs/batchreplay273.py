"""Bounded parallel replay for the independent numerical jobs in replay273.
Launch in graphs/. Run against stationary input files with all writers stopped.
Checkpoints support resuming interruptions with unchanged inputs, never a proof input.
"""
import os,sys,subprocess,argparse,concurrent.futures,time,threading,json
from pathlib import Path
from replay273 import schedule,check,s

def run():
    check(__debug__ and not os.environ.get('PYTHONOPTIMIZE'),'Python assertions required')
    check(Path.cwd().resolve()==Path(__file__).resolve().parent,'working directory')
    check(s.store.is_dir() and Path(os.environ.get('E273_TMP',s.store)).resolve()==s.store.resolve(),'proof input root')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('sections',nargs='+',choices=['initial','dense','pins','direct','groves'])
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int)
    p.add_argument('--skip',nargs='*',type=int,default=[])
    p.add_argument('--checkpoint',type=Path)
    p.add_argument('--resume',action='store_true')
    a=p.parse_args()
    rows={i:(k,c)for i,(k,c) in enumerate(schedule())if k in a.sections and i>=a.start and
          (a.stop is None or i<a.stop) and i not in a.skip}
    check(rows and a.workers>0,'nonempty job list')
    if a.checkpoint:
        if a.resume:
            for line in a.checkpoint.read_text(encoding='utf-8').splitlines():
                i,k,c=json.loads(line)
                check(rows.pop(i)==(k,c),'changed schedule')
        else:a.checkpoint.touch(exist_ok=False)
    else:check(not a.resume,'checkpoint required')
    start=time.monotonic()
    def worker(item):
        i,(k,c)=item
        t=time.monotonic()
        r=subprocess.run([sys.executable,'-X','utf8','-u',*c],stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        data=r.stdout.decode('utf-8',errors='replace')
        check(r.returncode==0 and data.strip(),(i,c,r.returncode,data[-2100:]))
        if k=='groves':check('checked'in data and 'replay '+c[2]+' ' in data,('empty group',i))
        return round(time.monotonic()-t,2),data.splitlines()[-1]
    failed=[]
    print('replaying',len(rows),'jobs',a.sections,'concurrent',a.workers,flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=a.workers)as ex:
        batch={ex.submit(worker,item):item for item in rows.items()}
        for j,f in enumerate(concurrent.futures.as_completed(batch),1):
            i,(k,c)=batch[f]
            try:dt,last=f.result()
            except Exception as e:
                print('FAILED',i,str(e),flush=True)
                failed.append(i)
                continue
            if a.checkpoint:
                with a.checkpoint.open('a',encoding='utf-8')as out:print(json.dumps([i,k,c]),file=out)
            print('passed',j,'of',len(batch),'number',i,dt,last[:130],flush=True)
    print('batch elapsed',round(time.monotonic()-start,2),'failures',sorted(failed),flush=True)
    check(not failed,'replay failed')
if __name__=='__main__':run()

