# Directed correction of previously obtained high-prime moments.
from near_price import Q, S, ceildiv, primes, root, transform_cost, fft_errors, quantize, prices
from pathlib import Path
import numpy as np
import struct
import os

def binpath(name, writing=False):
    # Permit temporary hybrid arrays on a separate working volume.
    directory=os.environ.get('JSP_TMP_OUT')
    if not directory:
        return name
    path=Path(directory)/name
    return str(path) if writing or path.exists() else name
def read_delta(files,top,nq,NB,twice=False):
    el=[];dr=np.zeros((nq,NB,10),np.float64)
    for file in files:
        with Path(file).open("rb") as f:
            p,m,v,g,b=struct.unpack("<5i",f.read(20))
            assert (p,m,g,b)==(top,nq,105,NB)
            dr+=np.fromfile(f,dtype="<f8").reshape(nq,NB,10)
            el.append(v)
    if twice:
        assert el[0::2]==el[1::2] and len(el)%2==0
        el=el[0::2]
    assert el==primes(max(el)) and max(el)<=top
    assert np.all(np.isfinite(dr)) and np.all(dr>=0)
    return el,dr
class Correction:
    def __init__(self,files,top,nq,NB,grid,l1,bands,pulse=None,extra=None):
        active,self.dr=read_delta(files,top,nq,NB,bool(pulse))
        self.grid=grid
        self.cached={}
        if pulse:
            from mid_errors import pulse_margins
            from extra_errors import transform
            assert top==151 and max(active)<=97 and extra
            under,over=pulse_margins(pulse,grid,97,1155,active)
            pair=[(3,5,7,11,p,s) for p in active for s in primes(top) if s>97]
            f,g=(max(transform_cost(ps)[i] for ps in pair) for i in range(2))
            assert g<=6000
            w=[root(480)*len(pair)*e for e in transform(extra,grid,f,g)]
            print('hybrid extra',len(pair),f,g,'sum',sum(w)/S)
            self.loss=[under[1],over[1],[x+y for x,y in zip(over[2],w)]]
            return
        single=[(3,5,7,11,p) for p in active]
        pair=[(3,5,7,11,p,r) for p in active for r in primes(top) if p!=r]
        self.loss=[]
        for group in (single,pair):
            f,g=(max(transform_cost(ps)[i] for ps in group) for i in range(2))
            assert g<=6000
            errs=fft_errors(grid,l1,bands,f,g)
            self.loss.append([root(480)*x*len(group) for x in errs])
            print("hybrid",len(group),f,g,"sum",sum(self.loss[-1])/S)
        self.loss.insert(0,self.loss[0])
    def apply(self,i,j,d,A,Y,B,T,Z,V):
        if d not in self.cached:
            self.cached[d]=[ceildiv(sum(z for z,t in zip(v,self.grid) if t<d)*Q,S) for v in self.loss]
        a0,a,b=self.cached[d]
        r=self.dr[i,j]
        A=max(0,A-quantize(r[3],a0*d,1))
        Y-=quantize(r[4],a*d,-1)
        B-=quantize(r[5],b*d,-1)
        T-=quantize(r[6],2*(a+b)*d*d,-1)
        Z=max(0,Z-quantize(r[7],a0*d*d,1))
        V-=quantize(r[9],b*d,-1)
        assert min(Y,B,T,V)>=0
        return A,Y,B,T,Z,V
def adjust(file,orig,corrections,twice=False):
    with Path(orig).open('rb') as f:
        raw=f.read(28)
        top,n,nq,g,NB=struct.unpack('<5i',raw[:20])
        x=f.read(8*n)
        tab=np.fromfile(f,dtype='<f8').reshape(n,NB,10)
    _,cr=read_delta(corrections,top,nq,NB,twice)
    assert np.max(cr-tab[:nq])<1e-10
    tab[:nq]=np.maximum(0,tab[:nq]-cr)
    with Path(file).open("wb") as f:
        f.write(raw+x);tab.tofile(f)
def merge(maxp,probe=False,cutfile=None):
    from near_cells import direct
    from near_combine import combine
    from near_price import load
    from tail273 import smooth
    p="high32"
    mark="hx"+str(maxp)
    files=[binpath(f"hx{k}.bin") for k in primes(maxp)]
    if not cutfile:adjust(binpath(mark+"proposal.bin",True),p+"_run.bin",files)
    if probe:return
    result=mark+("lp" if cutfile else "")
    grid={}
    x,beg=prices(p+".dat",p+"_run.bin",middle=True,dual=[p+"H.bin",p+"I.bin","integral"],groups=grid)
    y,gain=prices(p+".dat",p+"_run.bin",middle=True,dual=[binpath(mark+"H.bin"),binpath(mark+"I.bin"),"integral"],chosen=grid,hybrid=files,cutfile=cutfile)
    assert x==y and sum(gain)>=sum(beg)
    print("additional hybrid gain",(sum(gain)-sum(beg))/Q)
    xu,_,edges=smooth(10**17)
    assert xu[:len(x)].tolist()==x
    xn=xu.tolist()
    raw=[g*t for g,t in zip(gain,x)]+[0]*(len(xn)-len(x))
    for a,b in edges:
        for i,j in zip(a.tolist(),b.tolist()):
            if raw[i]<raw[j]:raw[i]=raw[j]
    val=[r//t for r,t in zip(raw,xn)]
    gross=load(p+".dat")[0]
    direct(result+"_dual.txt",p+".full",p+".dat",x,val,gross,0)
    combine([result+"_dual.txt","high32far_dual.txt"],result+"cells.txt")
if __name__=="__main__":
    import sys
    merge(int(sys.argv[1]),"--probe" in sys.argv)
