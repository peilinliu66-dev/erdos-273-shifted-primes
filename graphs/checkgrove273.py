"""Verify a list of six-address proposals. Files with .guess are not proof artifacts.
Only decisions verified by integer arithmetic and marked reject enter the bank.
d:/.../rigid/TASK.verified lines [index, key, upper, grid, reps, debit].
python -I checkgrove273.py replay TASK recomputes the inequalities from candidate data.
"""
import sys,os,json,contextlib,subprocess,tempfile,gzip
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from grove273 import folder,path,data
from ledgertotal273 import compute,pricefile,F,check
from time import perf_counter
from collections import Counter,defaultdict
from io import StringIO
def wsl(p):
    p=p.resolve().as_posix()
    return '/mnt/'+p[0].lower()+p[2:]if os.name=='nt'else p
def flatseq(docs,grid,reps,exe=None,base=None,joints=None,scopes=None,ladder=None):
    if scopes is None:scopes=[() for doc in docs]
    check(len(scopes)==len(docs),'scope count')
    if joints is None:joints=[None]*len(docs)
    check(len(joints)==len(docs),'joint plans')
    anchors=[]
    source_grid=grid
    idle=grid.endswith('z')
    combo=idle or grid.endswith('=')
    edges=combo or grid.endswith('#')
    head=grid.endswith('h')
    trigger=head or edges or grid.endswith('^')
    if ladder is not None:
        check(grid in ('ar12','ar36','ar96','aw36','aw96') and not any(scopes),'ladder grid')
        sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'lowgain'))
        from triggerfee273 import discount as complement
        from targetfee273 import discount as edgecut
    if trigger:
        grid=grid[:-1]
        check(not any(scopes),'no marked pins')
        sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'lowgain'))
        from triggerfee273 import discount as complement
        if combo:from targetfee273 import discount as edgecut
        elif edges:from edgefee273 import discount as edgecut
    if idle:from idlefee273 import discount as idlecut
    if head or ladder is not None:from headfee273 import discount as headcut
    adaptive=grid[:2] in ('aq','ar','aw','ac','aj','ak') and grid[2:] in ('12','36','96')
    extended=adaptive and grid[:2]=='ak'
    jensen=extended or (adaptive and grid[:2]=='aj')
    rankcap=jensen or (adaptive and grid[:2]=='ac')
    if adaptive:
        from adaptshift273 import amount as adapt_gain
        if exe is None:exe=wsl(folder.parent/'qshift273')
        if base is None:base=wsl(folder.parent/{'12':'shiftS','36':'shiftM','96':'shiftG'}[grid[2:]])
        grid={'aq':'fast','ar':'rank','aw':'wide','ac':'wide','aj':'wide','ak':'wide'}[grid[:2]]+('12' if grid[2:]=='12' else '96')
    wide=grid in ('wide12','wide96','wide384')
    ranked=wide or grid in ('rank12','rank96','rank384')
    fused=ranked or grid in ('fast12','fast96','fast384')
    if fused:
        if exe is None:exe=wsl(folder.parent/'fused273')
        grid='trim'+grid[4:]
    ext=grid in ('trim12','trim96','trim384')
    compact=ext or grid in ('save12','save96','save384')
    if compact:grid='tag'+grid[4:]
    tags=grid in ('tag12','tag96','tag384')
    if tags:
        highgain=Path(__file__).resolve().parent.parent/'highgain'
        sys.path.insert(0,str(highgain))
        from tagprice import discount
        tagfiles=[highgain/s for s in ('tag103-251.txt','tag257-509.txt')]
        if compact:tagfiles=[highgain/('tag509ext.npz' if ext else 'tag509.npz')]
        if ranked:
            if os.environ.get('L273_RAPID')=='1':
                from rapidrank import discount
            else:
                from rankprice import discount
            tagfiles=[highgain/'tag509rank.npz']
            if wide:tagfiles=[highgain/'rank600_103-251.npz',highgain/'rank420_257-701.npz']
            capfiles=[highgain/'rankcap103_251.npz',highgain/'rankcap257_701.npz']
            if rankcap:tagfiles=capfiles
            if jensen or ladder is not None:
                from jointjensen import discount as jointlate
                fast=os.environ.get('L273_RAPID')=='1'
                def latest(doc):return jointlate(doc,capfiles,fast=fast,qmax=701)
                if extended or ladder is not None:
                    from tailcorrection import combo as tailcombo
                    def extra(doc):return tailcombo(doc,capfiles,nstage=1,extend=True,tail=True,previous='joint',fast=fast)
        if grid=='tag384':
            grid='foldD_'
            if exe is None:exe=wsl(folder.parent/'plus273')
        else:grid='plus'+grid[3:]
    if grid.startswith('plus'):
        check(grid in ('plus12','plus96'),'extended table')
        grid='grid'+grid[4:]
        if exe is None:exe=wsl(folder.parent/'plus273')
    if grid.startswith('band'):
        check('@'not in grid and grid[4:].isdigit(),'batch table')
        grid='grid'+grid[4:]
        if exe is None:exe=wsl(folder.parent/'band273')
    if '@'in grid:
        grid,s=grid.split('@')
        for k in s.split('_'):
            tag,i=k.rsplit('.',1)
            anchors.append(data(path(tag,int(i)))[6])
        check(len(anchors)==1,'one static seed')
        if exe is None:exe=wsl(folder.parent/'static273')
    if exe is None:exe=wsl(folder.parent/'flat273')
    if base is None:base=wsl(folder.parent/grid)
    with tempfile.TemporaryDirectory(dir=folder)as tmp:
        args=[]
        for i,doc in enumerate(docs):
            f=Path(tmp)/str(i)
            f.write_text(pricefile(doc[6]));args.append(wsl(f))
        source=[]
        for j,W in enumerate(anchors):
            f=Path(tmp)/('seed'+str(j));f.write_text(pricefile(W));source.append(wsl(f))
        cmd=[exe,'run',base,str(reps),*source,*args]
        if os.name=='nt':cmd=['wsl.exe','-d','Ubuntu-22.04','--']+cmd
        with subprocess.Popen(cmd,stdout=subprocess.PIPE)as p:
            for f,doc,joint,scope in zip(args,docs,joints,scopes):
                tag,n=p.stdout.readline().decode('ascii').split()
                check(f==tag and int(n)>=0,'bank response')
                with contextlib.redirect_stdout(StringIO()):tot,hi=compute(doc,joint,scope)
                if tags:
                    latecut=latest(doc) if jensen else discount(doc,tagfiles)
                    if extended:latecut+=extra(doc)
                    hi-=latecut
                if trigger:
                    value=complement(doc,joint)
                    if edges:value=max(value,edgecut(doc,joint))
                    if idle:value=max(value,idlecut(doc,joint))
                    if head:value=max(value,headcut(doc,joint))
                    hi-=value
                if adaptive:hi-=adapt_gain(doc[6])
                hi-=F(int(n),10**15)
                if ladder is not None:
                    code=source_grid+'~'
                    if hi>=tot and (hi-tot)*10000<=tot*90:
                        paid=complement(doc,joint)
                        hi-=paid;code=source_grid+'^'
                        if hi>=tot and (hi-tot)*10000<=tot*63:
                            alt=edgecut(doc,joint)
                            if alt>paid:
                                hi-=alt-paid;paid=alt;code=source_grid+'='
                        if hi>=tot and (hi-tot)*10000<=tot*45:
                            jlate=latest(doc)
                            if jlate>latecut:
                                hi-=jlate-latecut;latecut=jlate;code='aj'+code[2:]
                            if hi>=tot and (hi-tot)*10000<=tot*39:
                                newer=jlate+extra(doc)
                                if newer>latecut:
                                    hi-=newer-latecut;latecut=newer;code='ak'+code[2:]
                        if hi>=tot and (hi-tot)*10000<=tot*35:
                            alt=headcut(doc,joint)
                            if alt>paid:
                                hi-=alt-paid;code=code[:-1]+'h'
                    ladder.append(code)
                x=hi/tot
                yield -((-x*10**15)//1),int(n),x<1
            check(not p.stdout.read().strip()and p.wait()==0,'table process')
@contextlib.contextmanager
def append_locked(f):
    # Open once and append only after obtaining the per-file OS lock.
    with f.open('a+b') as b:
        b.seek(0)
        if os.name=='nt':
            import msvcrt as lock
            lock.locking(b.fileno(),lock.LK_LOCK,1)
        else:
            import fcntl
            fcntl.flock(b.fileno(),fcntl.LOCK_EX)
        try:
            b.seek(0,2)
            yield b
            b.flush()
        finally:
            b.seek(0)
            if os.name=='nt':lock.locking(b.fileno(),lock.LK_UNLCK,1)
            else:fcntl.flock(b.fileno(),fcntl.LOCK_UN)
def read(task):
    f=path(task+'.verified')
    if not f.exists():return {}
    from status273 import result_lines
    out={}
    for line in result_lines(f):
        r=json.loads(line);i=r[0]
        if i in out:
            check(r[1]==out[i][1] and r[6:]==out[i][6:],'incompatible proof domains')
        out[i]=r
    return out
def certificates(task):
    return [json.loads(x)for x in path(task+'.guess').read_text().splitlines()]
def evaluate(task,grid='grid12',reps=30,limit=.991,part=0,width=1,replay=False,maxv=128,subset=None):
    if replay:
        pool=read(task);sets=defaultdict(list)
        for i,(idx,key,n,g,r,t,*tails) in pool.items():sets[g,r].append((i,key))
    else:
        C=certificates(task)
        acc=read(task); tested=path(task+f'.{grid}_{reps}.skip')
        seen=set(map(int,tested.read_text().split()))if tested.exists() else set()
        from status273 import direct_keys
        earlier=direct_keys(artifacts=False)  # candidate selection only
        from status273 import extensions
        tests={}
        def needed(k):
            d=len(k)-1
            rows=earlier.get(k[0],{})
            if any(tuple(k[:i])in p for i,p in rows.items()if i<=len(k)):return False
            if (k[0],d)not in tests:tests[k[0],d]=extensions(rows,d)
            return next(tests[k[0],d](tuple(k),d),None)is not None
        sets={(grid,reps):[(i,k)for i,(k,ct,u)in enumerate(C)if i%width==part and i not in acc and i not in seen and u<=limit and (subset is None or i in subset) and needed(k)]}
        passed=0
    t0=perf_counter()
    for (gr,times),rows in sets.items():
        if not replay:print('verify',task,gr,times,len(rows),flush=True)
        for a in range(0,len(rows),maxv):
            start=rows[a:a+maxv]
            docs=[data(path(task,i)) for i,k in start]
            supplied=set()
            for (i,k),doc in zip(start,docs):
                if not replay and not doc[7]:
                    from latefill273 import supply
                    supply(doc)
                    if doc[7]:supplied.add(i)
                check(doc[0]==k,'prefix')
                if replay:check(doc[8:]==pool[i][6:],'extension list')
                elif len(doc)>8:check(len(doc[8])==C[i][1],'extension count')
            done=[]
            joints=None;table=gr
            ladder=[] if gr.endswith('_') else None
            if gr.endswith(('~','^','#','=','z','h','_')):
                sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'lowgain'))
                from jointmatch273 import Matching
                from grove273 import write
                table=gr[:-1] if gr.endswith(('~','_')) else gr
                joints=[Matching(data(path(task+'.match',i)) if replay or path(task+'.match',i).exists() else None) for i,k in start]
            if gr.endswith('!'):
                from discount273 import Rebate
                from grove273 import write
                table=gr[:-1]
                joints=[Rebate(doc,data(path(task+'.pair',i)) if replay or path(task+'.pair',i).exists() else None,
                         data(path(task+'.tree',i)) if replay or path(task+'.tree',i).exists() else None)
                         for doc,(i,k) in zip(docs,start)]
            if gr.endswith('+'):
                from jointlow273 import Joint
                from grove273 import write
                table=gr[:-1]
                joints=[Joint(data(path(task+'.pair',i)) if replay or path(task+'.pair',i).exists() else None)for i,k in start]
            for num,((i,k),(up,debit,reject)) in enumerate(zip(start,flatseq(docs,table,times,joints=joints,ladder=ladder),strict=True)):
                actual=gr if ladder is None else ladder[num]
                if joints is not None and not replay:
                    write(path(task+('.match' if actual.endswith(('~','^','#','=','z','h'))else '.pair'),i),joints[num].record)
                    if gr.endswith('!'):
                        z=joints[num]
                        write(path(task+'.tree',i),z.chosen)
                        print('forest',task,i,up,'prior_ceiling_at_least',up+int(z.change*10**15//1),'edges',len(z.chosen),flush=True)
                    else:print('pair fee',task,i,up,flush=True)
                if replay:check(reject,'inequality must be strict')
                elif reject:
                    if i in supplied:
                        from grove273 import write
                        write(path(task,i),docs[num])
                    done.append([i,k,up,actual,times,debit,*docs[num][8:]]);passed+=1
                else:
                    with append_locked(tested)as f:f.write((str(i)+'\n').encode('ascii'))
                    print('open',task,i,round(up*1.e-15,7),flush=True)
                if not replay and done and ((num+1)%8==0 or num+1==len(start)):
                    with append_locked(path(task+'.verified'))as f:
                        f.write(''.join(json.dumps(r)+'\n'for r in done).encode('ascii'))
                    done.clear()
                docs[num]=None
                if joints is not None:joints[num]=None
        if replay:print('replay',task,gr,times,len(rows),'checked')
        else:print('accepted',task,gr,passed,'of',len(rows),'seconds',round(perf_counter()-t0,2),flush=True)
def stats(task):
    c=certificates(task);v=read(task);thresholds=(.968,.979,.984,.988,.990,.993,.996,1.,1.01,1.02,1.04)
    def summ(y):
        return {k:z for k,z in zip(thresholds,y)if z}
    print(task,len(v),'/',len(c),'prefixes',sum(ct for i,(key,ct,u)in enumerate(c)if i in v),'/',sum(a[1]for a in c))
    print('remaining',summ([sum(ct for i,(k,ct,u) in enumerate(c)if u<=z and i not in v)for z in thresholds]))
if __name__=='__main__':
    if sys.argv[1]=='replay':
        for name in sys.argv[2:]:evaluate(name,replay=True)
    elif sys.argv[1]=='stats':
        for name in sys.argv[2:]:stats(name)
    else:
        evaluate(sys.argv[1],sys.argv[2],int(sys.argv[3]),float(sys.argv[4]),*map(int,sys.argv[5:]))
