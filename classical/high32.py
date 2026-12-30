# Recompute the q>=5003 tables with 103<=p<=5002 distortion 0.32.
import argparse,os,re,subprocess,sys,json
from pathlib import Path

def compute(prefix,pmax,qlimit,blimit,threads,far=False):
    def trace(*a,wsl=False,log=None):
        cmd=list(map(str,a))
        if not wsl:cmd=[sys.executable,"-X","utf8"]+cmd
        elif os.name=="nt":cmd=["wsl.exe","-d","Ubuntu-22.04","--"]+cmd
        print(' '.join(cmd),flush=True)
        with Path(log).open('w',encoding='ascii') if log else open(os.devnull,'w') as f:
            p=subprocess.run(cmd,check=True,stdout=f if log else None)
    args=['--start',400001,'--limit',4000000] if far else []
    trace('near_prepare.py','--schedule','high32.json','--output',prefix,*args)
    trace('./near_spatial',prefix+'.dat','high32.params',prefix+'.full',wsl=True)
    residual=0
    if far:
        trace('tail273.py','--counts','prime39.txt','--cutoff',4000000,'--ratio',32,
              '--schedule','high32.json',log='high32tail.out')
        residual=int(re.search(r'q > 4000000 1e-16 ceiling (\d+) ',Path('high32tail.out').read_text())[1])
        print('additional infinite tail',residual,flush=True)
    trace('./near_bound',prefix,prefix+'_run',qlimit,blimit,pmax,threads,wsl=True,log=prefix+'_run.out')
    trace('near_price.py',prefix+'.dat',prefix+'_run.bin','--cells',
          'high32farcell.txt' if far else 'high32near.txt','--wheel',prefix+'.full','--far',residual)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--threads',type=int,default=1)
    p.add_argument('--pmax',type=int,default=127)
    p.add_argument('--second',type=int,default=47)
    p.add_argument('--stage',choices=('near','far','both','add'),default='both')
    p.add_argument('--qlimit',type=int,default=10000000)
    p.add_argument('--blimit',type=int,default=1000000000)
    a=p.parse_args()
    os.environ['OMP_NUM_THREADS']=os.environ['OPENBLAS_NUM_THREADS']='1'
    assert Path('high32.params').read_text().strip().splitlines()==[
        ' '.join(map(str,row)) for row in json.loads(Path('high32.json').read_text())]
    if a.stage in ('near','both'):
        compute('high32',a.pmax,a.qlimit,a.blimit,a.threads)
    if a.stage in ('far','both'):
        compute('high32far',a.second,1000000,100000000,a.threads,True)
    if a.stage in ('both','add'):
        from near_combine import combine
        combine(['high32near.txt','high32farcell.txt'],'high32cells.txt')
