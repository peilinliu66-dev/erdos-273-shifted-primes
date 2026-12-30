"""Verify the six-address test by running the integer evaluator for each disjoint q interval.
--read only combines existing integer outputs of those jobs, for use during generation.
Usage: python -I ledgertotal273.py six29_xx.json /absolute/path/to/ledger273
On Windows the path of the executable should be a WSL path.
"""
import tempfile,subprocess,os,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from concurrent.futures import ThreadPoolExecutor
from verifysix273 import *
Q=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101]
deep=[(5,5,150,512,600000000),(6,11,96,512,1300000000),(12,17,46,512,1300000000),
           (18,21,40,512,1300000000),(22,25,40,512,1300000000)]
fast=[(5,5,118,384,350000000),(6,10,61,256,500000000),(11,16,32,192,320000000),
           (17,21,22,160,255000000),(22,25,15,128,198000000)]
def pricefile(W):
    return '6\n'+''.join(' '.join(map(str,row))+'\n'for row in W)
def estimate(path,exe,workers=1,intervals=None):
    if intervals is None:intervals=deep if path.stem in ('six29_xx','six51_bulk51d13','six51_focusA51d13','six51_foc51d13','six37_core37d10','six38_core38d10','six29_deep160000_d15') else fast
    data=json.loads(path.read_text());W=data[6]
    check([i for a,b,*_ in intervals for i in range(a,b+1)]==list(range(5,26)),'all stages')
    text=pricefile(W)
    with tempfile.TemporaryDirectory(dir=path.parent) as td:
        if exe=='--read':
            folder=Path('D:/JSP273_tmp_20261229/graphs')
            check((folder/(path.stem+'.pay')).read_text()==text,'weights for the integer jobs')
        else:
            local=Path(td)/'WEIGHTS.txt'
            local.write_text(text)
            file=local.resolve().as_posix()
            if os.name=='nt':
                file='/mnt/'+file[0].lower()+file[2:]
        def task(job):
            a,b,k,width,cap=job
            if exe=='--read':
                s=(folder/f'{path.stem}_{a}_{b}.debit').read_text()
            else:
                cmd=['env',f'STARTQ={a}',exe,str(cap),str(width),str(k),str(b),file]
                if os.name=='nt':cmd=['wsl.exe','-d','Ubuntu-22.04','--']+cmd
                s=subprocess.check_output(cmd).decode('ascii')
            d=[list(map(int,row.split()))for row in s.splitlines()]
            check([q for q,x in d]==Q[a:b+1] and all(x>=0 for q,x in d),'stage interval')
            print('q',Q[a],Q[b],sum(x for q,x in d),flush=True)
            return sum(x for q,x in d)
        with ThreadPoolExecutor(max_workers=workers)as pool:debit=sum(pool.map(task,intervals))
    tot,gross=compute(data)
    val=(gross-F(debit,10**15))/tot
    print('loss units',debit,'ceiling * 10^15',-((-val*10**15)//1),'reject'if val<1 else 'open')
    return val
if __name__=='__main__':
    estimate(Path(sys.argv[1]),sys.argv[2],int(sys.argv[3])if len(sys.argv)>3 else 1)

