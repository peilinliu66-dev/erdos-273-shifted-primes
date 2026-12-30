"""Replay entry point for the finite exclusion, conditional on the arithmetic tables.
Run in graphs/ with unoptimised Python assertions and the compiled integer checkers.
--plan only lists the separate computations. --run runs them in order.
An incomplete tree MUST fail the final command. See ../E273-复现入口.md.
"""
import argparse,sys,subprocess,os,shlex,json,gzip,tempfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import status273 as s
from checkpolicy273 import check,B

initial="""mixed273.py replay mixrt right 3 6 90 38 24
broad273.py replay mixrt waveA right 6 8 --r0 144 --r1 303
broad273.py replay mixrt waveB right 6 7 --r0 96 --r1 144
broad273.py replay waveB waveB8 deep 7 8 --r0 96 --r1 144
broad273.py replay mixrt waveC deep 6 7 --r0 48 --r1 96
broad273.py replay mixrt waveD deep 6 7 --r0 24 --r1 48
poolrun273.py replay waveA pA dnew 8 8 --same
poolrun273.py replay pA pA9 dnew 8 9
poolrun273.py replay waveC pC dnew 7 7 --same
poolrun273.py replay waveD pD dnew 7 7 --same
poolrun273.py replay mixrt pH dnew 6 6 --same --r0 0 --r1 24
poolrun273.py replay pH pH7 dnew 6 7
mixrun273.py replay waveB8 mB mnew 8 8 --same
mixrun273.py replay pC mC8 mnew 7 8"""

def schedule():
    yield 'origin',['replay273.py','--origin']
    for x in initial.splitlines():yield 'initial',x.split()
    for part,seq in enumerate((s.a,s.b,s.c)):
        for prev,name,d,stop,lo,hi,*more in seq:
            src=more[0] if more else 'bP10'
            same=more[1] if part and len(more)>1 else (d==stop)
            line=['sub273.py'if part else 'mixrun273.py','replay',prev,name,src,str(d),str(stop)]
            line+=([str(lo),str(hi)]if part else ['--r0',str(lo),'--r1',str(hi)])
            if same:line.append('--same')
            yield 'dense',line
    yield 'moves',['replay273.py','--moves']
    for g in s.pin_groups:yield 'pins',['pincover273.py',g]
    yield 'direct',['direct273.py']
    for g in s.groves:yield 'groves',['checkgrove273.py','replay',g]
    yield 'exhaustion',['coverindex273.py','--complete']

def check_moves():
    from transport273 import verify
    with gzip.open(s.store/'front33.moves.gz','rt',encoding='ascii')as stream:
        data=json.load(stream)
    sources=set();targets=set();depths={}
    for a,b,m in data:
        check(tuple(a)not in sources,'duplicate source')
        check(depths.setdefault(a[0],len(a))==len(a),'mixed transfer depths')
        verify(tuple(a),tuple(b),tuple(m))
        sources.add(tuple(a));targets.add(tuple(b))
    check(sources.isdisjoint(targets),'chain of box reductions')
    print('verified box transfers',len(sources))

def origin():
    from checkgrove273 import wsl
    from coverindex273 import starts
    root=Path(__file__).resolve().parent.parent
    prefix=['wsl.exe','-d','Ubuntu-22.04','--'] if os.name=='nt'else []
    with tempfile.TemporaryDirectory(dir=s.store)as tmp:
        exe=wsl(Path(tmp)/'starts')
        subprocess.run(prefix+['g++','-O3','-std=c++17',wsl(root/'heads273.cpp'),'-o',exe],check=True)
        lines=subprocess.check_output(prefix+[exe]).decode('ascii').splitlines()
    check(len(lines)==len(starts())==303,'shape count')
    for k,(z,line) in enumerate(zip(starts(),lines)):
        check(len(z)==len(B)and all(0<=a<m for a,m in zip(z,B)),'origin')
        raw=[t for t in range(144)if all(t%m!=a for a,m in zip(z,B))]
        even=sum(t%2==0 for t in raw)
        check([len(raw),even,len(raw)-even,*raw]==list(map(int,line.split())),('shape',k))
    print('verified roots',len(lines))

def main():
    check(__debug__ and not os.environ.get('PYTHONOPTIMIZE'),'do not run with optimised Python')
    check(Path.cwd().resolve()==Path(__file__).resolve().parent,'run from graphs/')
    check(s.store.is_dir() and Path(os.environ.get('E273_TMP',s.store)).resolve()==s.store.resolve(),'wrong proof input root')
    p=argparse.ArgumentParser(description=__doc__)
    mode=p.add_mutually_exclusive_group(required=True)
    for m in ['origin','moves','plan','run']:mode.add_argument('--'+m,action='store_true')
    p.add_argument('--section',choices=sorted({k for k,c in schedule()}))
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int)
    args=p.parse_args()
    if args.moves:return check_moves()
    if args.origin:return origin()
    done=0
    for i,(k,c)in enumerate(schedule()):
        if i<args.start or (args.stop is not None and i>=args.stop):continue
        if args.section and k!=args.section:continue
        print(i,k,shlex.join(['python','-X','utf8',*c]),flush=True)
        if args.run:
            subprocess.run([sys.executable,'-X','utf8','-u',*c],check=True)
        done+=1
    check(done>0,'empty range')
    print('jobs',done,'executed'if args.run else 'listed only')
if __name__=='__main__':main()

