"""Independent q>=5003 computation, keeping the archived prices read-only.

Python 3.10+, NumPy, GCC, GNU time, util-linux, little-endian x86-64.
GPU stage only: CUDA driver, CuPy, NVRTC. On Windows this runs Python
on Windows and launches the native C++ jobs in WSL. Use --work NEW_DIR
or --resume with a work directory made by this script. To restart after
a break use the same input tree. Finished commands are skipped and the
three near_bound jobs resume at a fully written prime boundary, if present.
The supplied hx29cuts.txt contains suggestions checked by integer arithmetic.
"""
import argparse
from array import array
from itertools import zip_longest
import json, os, shutil, struct, subprocess, sys, time
from pathlib import Path

ORIG = Path(__file__).resolve().parent
STAGES = ('gpu','base','moments','cpu','dual','hybrid','residual','masks')
MARK = 'Independent high273 version 1'
ROOT_FILES = 'gpu273.cpp gpu273.cu screen273.hpp compile273.py'.split()
LOCAL_FILES = """
angular_low.cpp angular_low_make.py angular_price.py artificial.cpp
artificial_price.py block_masks.cpp cut_apply.py cut_bound.py
cut_generate.py cut_geometry.py cut_lp.py dual_step.hpp
expanded_tables.py extra_hist.hpp fast_end.hpp high32.json
high32.params high32.py high_coupon.cpp high_discount.py
high_dual.py high_gpu.cpp high_residual.cpp high_residual_price.py
high_schedule.hpp hx29cuts.txt hybrid_bound.cpp hybrid_price.py
integral_lp.py lowx_extend.py mid.params mid_base.cpp
mid_coupon.cpp mid_dual_hist.cpp mid_dual_pick.cpp mid_dual_price.py
mid_errors.py mid_flow.hpp mid_price.py mid_pulse.hpp
mid_simd.hpp more_masks.py near_bound.cpp near_cells.py
near_combine.py near_fft.hpp near_prepare.py near_price.py
near_roots.py near_spatial.cpp phase_price.py prime_prefix.cpp
tail273.py tail_masks.py upper_masks.cpp
""".split()
DIRECT_COUNT = dict(hc9=18649486, hcw9=18649486, hcw4b=21188664,
                    hcgpu=411509082, hdgpu=25334436)
FLAGS = ('-O3','-std=c++17','-march=native','-ffp-contract=off','-fno-fast-math')

def log(*a):
    print(*a,flush=True)

def require(condition,msg):
    if not condition:
        raise ValueError(msg)

def rows(f):
    with f.open(encoding='ascii') as a:
        return [tuple(map(int,s.split())) for s in a if s.strip()]

def compare_ints(old,new):
    with old.open(encoding='ascii') as a,new.open(encoding='ascii') as b:
        for i,(u,v) in enumerate(zip_longest(a,b),1):
            require(u is not None and v is not None and u.split()==v.split(),
                    f'{old.name} differs at record {i}')
    log(old.name,'integer records agree')

def compare_angular(old,new):
    # The last column is excluded from the charge and residual.
    a=array('Q',old.read_bytes())
    b=array('Q',new.read_bytes())
    require(len(a)==len(b)==480*61,'wrong angular dimensions')
    n=sum(s!=t for i,(s,t) in enumerate(zip(a,b)) if i%61<60)
    require(not n,f'{old.name} changed in {n} active coordinates')
    log(old.name,'active columns agree, mass',sum(s for i,s in enumerate(b) if i%61<60))

def compare_direct(old,new,name):
    a,*u=rows(old)
    b,*v=rows(new)
    n=512 if name=='hc9' else 2048
    require(b==a==(n,DIRECT_COUNT[name],DIRECT_COUNT[name],1<<58),name+' direct header')
    require(len(u)==len(v)==n and all(x==y and min(z,w)>=0 for (x,z),(y,w) in zip(u,v)),
            name+' direct support')
    # Both upper and lower prices use the same raw direct differences.
    d=[y[1]-x[1] for x,y in zip(u,v)]
    log(name,'direct rows',n,'products',b[1],'delta range',min(d),max(d))
    require(not any(d),name+' changed, review both endpoints')


def merged_reserve(C,scale):
    # Reuse (5) before the two independent 10^-16 ceilings. All summands
    # are nonnegative bounds for the same disjoint charges as in the table.
    from near_prepare import wheel,CL,tgrid
    from near_price import load,Q,ceildiv
    from tail273 import smooth
    import numpy as np
    xx,dd,_=smooth(10**17)
    loss=CL*77//32-int(((((16*CL)//77)//xx)*dd).sum())
    F=2**58
    W=wheel(10**10)
    mx=[max(r[j] for i,r in W.items() if i) for j in range(len(tgrid()))]
    total=0
    for key in ('high32','high32far'):
        b,g,_,_=load(C/(key+'.dat'))
        require(g==tgrid(),'unexpected threshold grid')
        a=np.fromfile(C/(key+'.full'),dtype='<u8').reshape(480,len(g))
        a[:,-1]=0
        masses=[sum(map(int,a[:,j])) for j in range(len(g))]
        used=sum(t*v for t,v in zip(mx,masses))*Q//(CL*F)
        total+=b*Q//10**16-used+ceildiv(Q*loss*sum(masses),CL*F)
    parts=(C/'high32tail.out').read_text(encoding='ascii').splitlines()
    terms={s.split()[0]:int(s.split()[2]) for s in parts if ' S-ceiling ' in s}
    require(set(terms)=={'finite','large','infinite'} and
            any(s.startswith('infinite S-ceiling ') and s.endswith(' S '+str(10**65)) for s in parts),
            'unexpected tail format')
    return ceildiv((total*(10**65//Q)+sum(terms.values()))*scale,10**65)

def compare_price(old,new,lower=False):
    a,*u=rows(old)
    b,*v=rows(new)
    require(len(u)==len(v) in (96,384) and a[:4]==b[:4] and a[0] in (10**16,10**18),
            old.name+' cell header')
    require(all(i[:5]==j[:5] and len(i)==len(j)==7 and min(i[5]-i[6],j[5]-j[6])>=0
                for i,j in zip(u,v)),old.name+' cell order')
    require((not lower or a[4]==b[4]==0) and min(a[4],b[4])>=0,old.name+' residual')
    d=[(j[5]-j[6])-(i[5]-i[6]) for i,j in zip(u,v)]
    # V_i <= new_i + e_i implies V_i <= old_i + e_i + (new_i-old_i)_+.
    excess=sum(max(0,-k if lower else k) for k in d)
    ok=excess+b[4]<=a[4]
    if not lower and not ok and b[4]>0:
        exact=merged_reserve(new.parent,a[0])
        require(0<=exact<=b[4],'unrounded residual exceeds reported value')
        ok=excess+exact<=a[4]
        log('common residual after a single ceiling',exact)
    log(old.name,'lower' if lower else 'upper','new-old min/max',min(d),max(d),
        'changed',sum(k!=0 for k in d),'excess',excess,'common old/new',a[4],b[4],
        'scale',a[0],'covers archived price',ok)
    return ok

class Build:
    def __init__(self,opt):
        self.work=opt.work.resolve()
        self.local=self.work/'classical'
        self.opt=opt
        self.python=[sys.executable,'-B','-u']
        self.wsl=['wsl.exe','-d',opt.distro,'--'] if os.name=='nt' else []
        self.env=dict(os.environ,OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',
                      OPENBLAS_NUM_THREADS='1',NUMBA_NUM_THREADS='1',
                      PYTHONDONTWRITEBYTECODE='1',JSP_TMP_OUT=str(self.local))
        require(__debug__ and sys.byteorder=='little','run on little-endian with assertions enabled')
        require(self.work!=ORIG.parent and ORIG.parent not in self.work.parents,
                'work must be outside the project tree')
        flag=self.work/'.isolated5003'
        if not opt.resume:
            self.work.mkdir(parents=True,exist_ok=False)
            self.local.mkdir()
            for src,dst,files in [(ORIG.parent,self.work,ROOT_FILES),(ORIG,self.local,LOCAL_FILES)]:
                for f in files:
                    with (src/f).open('rb') as a,(dst/f).open('xb') as b:
                        shutil.copyfileobj(a,b)
            flag.write_text(MARK,encoding='ascii')
        require(flag.is_file() and flag.read_text(encoding='ascii')==MARK,'wrong workspace marker')
        require(self.local.resolve()==self.local,'unexpected work link')
        require(all((self.local/f).is_file() for f in LOCAL_FILES),'some inputs are missing')
        self.steps=self.work/'completed'
        self.steps.mkdir(exist_ok=True)
        self.cpus=['taskset','-c',opt.cpus] if opt.cpus else []
        self.bad=[]


    def run(self,label,args,*,root=False,output=None,native=False,gpu=False):
        flag=self.steps/label
        if flag.exists():
            return
        cwd=self.work if root else self.local
        args=list(map(str,args))
        if native:
            # CUDA reserves a large virtual aperture. Bound the address space
            # of CPU processes only, and report actual RSS in either case.
            limit=[] if gpu else ['prlimit','--as=4294967296','--']
            args=self.wsl+['/usr/bin/time','-f','rss_kib=%M_wall_sec=%e_user_sec=%U']+self.cpus+limit+args
        else:
            args=self.python+args
        start=time.monotonic()
        log('START',label,time.strftime('%H:%M:%S'))
        if output:
            with (cwd/output).open('wb') as f:
                subprocess.run(args,cwd=cwd,env=self.env,check=True,stdout=f)
        else:
            subprocess.run(args,cwd=cwd,env=self.env,check=True)
        sec=time.monotonic()-start
        log('DONE',label,round(sec,2))
        flag.write_text(str(sec),encoding='ascii')

    def cpp(self,exe,src,*defines):
        args=['g++',*FLAGS,*defines,src,'-o',exe]
        self.run('compile_'+exe,args,native=True)

    def exe(self,label,exe,*args,**kw):
        self.run(label,['./'+exe,*args],native=True,**kw)

    def py(self,label,src,*args,**kw):
        self.run(label,[src+'.py',*args],**kw)

    def direct(self,name):
        f=name+'.txt'
        compare_direct(ORIG/f,self.local/f,name)

    def price(self,name,lower=False):
        f=name+'.txt'
        if not compare_price(ORIG/f,self.local/f,lower):
            self.bad.append(name)

    def gpu(self):
        self.py('gpu_nvrtc','compile273',2048,4,root=True)
        self.run('compile_high_gpu',['g++',*FLAGS,'-DNX=2048','classical/high_gpu.cpp',
             '-L/usr/lib/wsl/lib','-lcuda','-o','classical/high_gpu'],root=True,native=True)
        for name,lo,hi,left,right in (('hdgpu',10007,20000,10**9,4*10**9),
                                     ('hcgpu',5003,10000,4*10**9,10**11)):
            for cap in (128,0):
                label=name+('_test' if cap else '')
                self.exe(label,'classical/high_gpu',lo,hi,left,right,2048,997,
                         cap,int(cap>0),'classical/'+label+'.txt',root=True,gpu=True)
            self.direct(name)


    def base(self):
        C=self.local
        require(json.loads((C/'high32.json').read_text())==[list(r) for r in rows(C/'high32.params')],
                'schedule mismatch')
        self.py('roots','near_roots')
        self.cpp('prime_prefix','prime_prefix.cpp')
        self.exe('pi39','prime_prefix',39,output='prime39.txt')
        compare_ints(ORIG/'prime39.txt',C/'prime39.txt')
        self.py('tail','tail273','--counts','prime39.txt','--cutoff',4000000,
                '--ratio',32,'--schedule','high32.json',output='high32tail.out')
        line=(C/'high32tail.out').read_text()
        require('q > 4000000 1e-16 ceiling 327095932658 ' in line,'unexpected tail')
        log(line)
        self.cpp('near_spatial','near_spatial.cpp')
        for key in ('high32','high32far'):
            extra=[] if key=='high32' else ['--start',400001,'--limit',4000000]
            self.py(key+'_prepare','near_prepare','--schedule','high32.json','--output',key,*extra)
            compare_ints(ORIG/(key+'.dat'),C/(key+'.dat'))
            self.exe(key+'_spatial','near_spatial',key+'.dat','high32.params',key+'.full')
            compare_angular(ORIG/(key+'.full'),C/(key+'.full'))

    def moments(self):
        self.cpp('near_bound','near_bound.cpp','-fopenmp')
        for key,p,lim,top in (('high32',127,10**7,10**9),('high32far',47,10**6,10**8)):
            self.moment(key,key+'_run',lim,top,p,self.opt.threads)

    def moment(self,key,label,lim,top,p,threads):
        # near_bound flushes one fixed-size file per completed prime, then
        # checks its grids, divisor counts and base rebate upon continuation.
        f=self.local/(label+'.bin')
        resume=[]
        if self.opt.resume and not (self.steps/label).exists() and f.is_file():
            size=f.stat().st_size
            if size>=28:
                with f.open('rb') as raw:
                    q,n,nq,w,nb=struct.unpack('<5i',raw.read(20))
                if (13<=q<=p and all(q%i for i in range(2,q)) and 0<nq<=n and
                    (w,nb)==(105,8) and size==28+n*(8+nb*10*8)):
                    resume.append(f.name)
                    log('Resuming',label,'after prime',q)
        self.exe(label,'near_bound',key,label,lim,top,p,threads,105,*resume)

    def cpu(self):
        self.cpp('high_coupon','high_coupon.cpp')
        self.cpp('high_wide','high_coupon.cpp','-DHIGH_WIDE')
        for name,hi,lo,up,cap in (('hc9',20000,5002,10**9,19200),
                                  ('hcw9',20000,5002,10**9,1108800),
                                  ('hcw4b',10000,10**9,4*10**9,1108800)):
            self.exe(name,'high_coupon' if name=='hc9' else 'high_wide',
                     'high32.params',5003,hi,lo,up,997,cap,1,name+'.txt',128)
            self.direct(name)

    def dual(self):
        self.cpp('mid_integral_pick','mid_dual_pick.cpp','-DSTRONGER')
        self.cpp('high_dual_hist','mid_dual_hist.cpp','-DHIGH_MARKS')
        for key,p,lim in (('high32',127,10**7),('high32far',47,10**6)):
            self.exe(key+'_H','high_dual_hist',key+'.dat',key+'H.bin',p,lim)
            self.exe(key+'_I','mid_integral_pick',key+'_run.bin',key+'H.bin',key+'I.bin')
        self.py('high_dual','high_dual')
        self.price('high32intcells')


    def hybrid(self):
        self.cpp('hybrid_bound','hybrid_bound.cpp','-fopenmp')
        for p in (13,17,19,23,29,31,37):
            key='hx'+str(p)
            self.exe(key,'hybrid_bound','high32.dat',key+'.bin',10**7,127,p,1)
            if p<23:
                continue
            self.exe(key+'_H','high_dual_hist','high32.dat',key+'H.bin',127,10**7,p)
            self.py(key+'_probe','hybrid_price',p,'--probe')
            self.exe(key+'_I','mid_integral_pick',key+'proposal.bin',key+'H.bin',key+'I.bin')
            if p<=29:
                self.py(key+'_price','hybrid_price',p)
            else:
                self.py(key+'_LP','cut_apply',key,'hx29cuts.txt')
            if p==23:
                self.py('hx23c9','high_discount','hx23cells.txt','hx23c9cells.txt','hc9.txt')
                self.price('hx23c9cells')
            elif p==29:
                self.py('hx29wide','high_discount','hx29cells.txt','hx29widecells.txt',
                        'hcw9.txt','hcw4b.txt')
                self.py('hx29gpu','high_discount','hx29widecells.txt','hx29gpucells.txt',
                        'hcgpu.txt','hdgpu.txt')
                self.price('hx29gpucells')
            else:
                self.py(key+'_lpgpu','high_discount',key+'lpwidecells.txt',key+'lpgpucells.txt',
                        'hcgpu.txt','hdgpu.txt')

    def residual(self):
        self.cpp('high_residual','high_residual.cpp')
        self.exe('hr61','high_residual','high32','hr61',10**7,10**9,61)
        for key in ('hx31','hx37'):
            self.py(key+'_hr','high_residual_price',key+'lpgpucells.txt',key+'r61cells.txt','hr61.bin')
        self.price('hx31r61cells')
        self.py('wideX','lowx_extend','price','high','wideXhigh.txt')
        self.py('hx37w','lowx_extend','apply','hx37r61cells.txt','hx37r61wcells.txt','wideXhigh.txt')
        self.py('hx37orig','expanded_tables','save','hx37','hx29')
        self.moment('high32','exh73',10**8,10**9,73,1)
        self.py('hx37exh73','expanded_tables','apply','hx37r61wcells.txt',
                'hx37r61xexh73cells.txt','hx37orig.txt','exh73')
        self.cpp('artificial','artificial.cpp')
        self.exe('artificial','artificial',10**7,'artificial.bin')
        self.py('hx37a','artificial_price','hx37r61xexh73cells.txt',
                'hx37r61xexh73acells.txt','artificial.bin')
        self.price('hx37r61xexh73acells')


    def masks(self):
        self.py('highMask','tail_masks','high','exh73')
        self.price('highMaskexh73')
        self.py('low_make','angular_low_make')
        self.cpp('angular_high','angular_low.cpp')
        self.exe('high_first','angular_high','high_first.txt')
        self.py('high_lower','angular_price','high')
        self.price('highMaskLower',True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--work',type=Path,required=True)
    p.add_argument('--resume',action='store_true')
    p.add_argument('--distro',default='Ubuntu-22.04')
    p.add_argument('--cpus',default='',help='Optional Linux taskset CPU list, e.g. 6,7')
    p.add_argument('--threads',type=int,choices=(1,2),default=1,
                   help='Only the two base moment computations can use two workers')
    p.add_argument('--start',choices=STAGES,default=STAGES[0])
    p.add_argument('--stop',choices=STAGES,default=STAGES[-1])
    p.add_argument('--prepare-only',action='store_true')
    opt=p.parse_args()
    require(STAGES.index(opt.start)<=STAGES.index(opt.stop),'empty stage range')
    build=Build(opt)
    log('Workspace',build.work)
    if opt.prepare_only:
        return
    for stage in STAGES[STAGES.index(opt.start):STAGES.index(opt.stop)+1]:
        log('STAGE',stage)
        getattr(build,stage)()
    require(not build.bad,'separate proof of old rounding needed for '+','.join(build.bad))
    log('Finished requested stages')

if __name__=='__main__':
    main()
