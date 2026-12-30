import sys,os,json,contextlib,subprocess,tempfile,gzip
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from grove273 import folder,path,data
from ledgertotal273 import compute,pricefile,F,check
from time import perf_counter
from collections import defaultdict
from io import StringIO
def native(p):return str(p.resolve())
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
        if exe is None:exe=native(folder.parent/'qshift273')
        if base is None:base=native(folder.parent/{'12':'shiftS','36':'shiftM','96':'shiftG'}[grid[2:]])
        grid={'aq':'fast','ar':'rank','aw':'wide','ac':'wide','aj':'wide','ak':'wide'}[grid[:2]]+('12' if grid[2:]=='12' else '96')
    wide=grid in ('wide12','wide96','wide384')
    ranked=wide or grid in ('rank12','rank96','rank384')
    fused=ranked or grid in ('fast12','fast96','fast384')
    if fused:
        if exe is None:exe=native(folder.parent/'fused273')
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
            from rankprice import discount
            tagfiles=[highgain/'tag509rank.npz']
            if wide:tagfiles=[highgain/'rank600_103-251.npz',highgain/'rank420_257-701.npz']
            capfiles=[highgain/'rankcap103_251.npz',highgain/'rankcap257_701.npz']
            if rankcap:tagfiles=capfiles
            if jensen or ladder is not None:
                from jointjensen import discount as jointlate
                fast=False
                def latest(doc):return jointlate(doc,capfiles,fast=fast,qmax=701)
                if extended or ladder is not None:
                    from tailcorrection import combo as tailcombo
                    def extra(doc):return tailcombo(doc,capfiles,nstage=1,extend=True,tail=True,previous='joint',fast=fast)
        if grid=='tag384':
            grid='foldD_'
            if exe is None:exe=native(folder.parent/'plus273')
        else:grid='plus'+grid[3:]
    if grid.startswith('plus'):
        check(grid in ('plus12','plus96'),'extended table')
        grid='grid'+grid[4:]
        if exe is None:exe=native(folder.parent/'plus273')
    if grid.startswith('band'):
        check('@'not in grid and grid[4:].isdigit(),'batch table')
        grid='grid'+grid[4:]
        if exe is None:exe=native(folder.parent/'band273')
    if '@'in grid:
        grid,s=grid.split('@')
        for k in s.split('_'):
            tag,i=k.rsplit('.',1)
            anchors.append(data(path(tag,int(i)))[6])
        check(len(anchors)==1,'one static seed')
        if exe is None:exe=native(folder.parent/'static273')
    if exe is None:exe=native(folder.parent/'flat273')
    if base is None:base=native(folder.parent/grid)
    with tempfile.TemporaryDirectory(dir=folder)as tmp:
        args=[]
        for i,doc in enumerate(docs):
            f=Path(tmp)/str(i)
            f.write_text(pricefile(doc[6]));args.append(native(f))
        source=[]
        for j,W in enumerate(anchors):
            f=Path(tmp)/('seed'+str(j));f.write_text(pricefile(W));source.append(native(f))
        cmd=[exe,'run',base,str(reps),*source,*args]
        with subprocess.Popen(cmd,stdout=subprocess.PIPE)as p:
            for f,doc,joint,scope in zip(args,docs,joints,scopes):
                tag,n=os.fsdecode(p.stdout.readline()).rstrip('\n').rsplit(None,1)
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
def evaluate(task,grid='grid12',reps=30,limit=.991,part=0,width=1,replay=False,maxv=128,subset=None):
    if replay:
        pool=read(task);sets=defaultdict(list)
        for i,(idx,key,n,g,r,t,*tails) in pool.items():sets[g,r].append((i,key))
    else:raise ValueError("replay only")
    t0=perf_counter()
    for (gr,times),rows in sets.items():
        if not replay:print('verify',task,gr,times,len(rows),flush=True)
        for a in range(0,len(rows),maxv):
            start=rows[a:a+maxv]
            docs=[data(path(task,i)) for i,k in start]
            supplied=set()
            for (i,k),doc in zip(start,docs):
                check(doc[0]==k,'prefix')
                if replay:check(doc[8:]==pool[i][6:],'extension list')
            done=[]
            joints=None;table=gr
            ladder=[] if gr.endswith('_') else None
            if gr.endswith(('~','^','#','=','z','h','_')):
                sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'lowgain'))
                from jointmatch273 import Matching
                table=gr[:-1] if gr.endswith(('~','_')) else gr
                joints=[Matching(data(path(task+'.match',i)) if replay or path(task+'.match',i).exists() else None) for i,k in start]
            if gr.endswith('!'):
                from discount273 import Rebate
                table=gr[:-1]
                joints=[Rebate(doc,data(path(task+'.pair',i)) if replay or path(task+'.pair',i).exists() else None,
                         data(path(task+'.tree',i)) if replay or path(task+'.tree',i).exists() else None)
                         for doc,(i,k) in zip(docs,start)]
            if gr.endswith('+'):
                from jointlow273 import Joint
                table=gr[:-1]
                joints=[Joint(data(path(task+'.pair',i)) if replay or path(task+'.pair',i).exists() else None)for i,k in start]
            for num,((i,k),(up,debit,reject)) in enumerate(zip(start,flatseq(docs,table,times,joints=joints,ladder=ladder),strict=True)):
                actual=gr if ladder is None else ladder[num]
                check(reject,'inequality must be strict')
                docs[num]=None
                if joints is not None:joints[num]=None
        if replay:print('replay',task,gr,times,len(rows),'checked')
if __name__=='__main__':
    assert sys.argv[1]=='replay'
    for name in sys.argv[2:]:evaluate(name,replay=True)
