# Apply the integral conditional bound and extend by divisibility.
import os
os.environ["OPENBLAS_NUM_THREADS"]=os.environ["OMP_NUM_THREADS"]="1"
from near_price import prices,load,Q
from near_cells import direct
from near_combine import combine
from tail273 import smooth
def generate(prefix,rs=0):
    file=prefix+".dat"
    gross,*_=load(file)
    x,gain=prices(file,prefix+"_run.bin",middle=True,dual=[prefix+"H.bin",prefix+"I.bin","integral"])
    xu,_,edges=smooth(10**17)
    assert xu[:len(x)].tolist()==x
    xn=xu.tolist()
    raw=[g*t for g,t in zip(gain,x)]+[0]*(len(xn)-len(x))
    for a,b in edges:
        for i,j in zip(a.tolist(),b.tolist()):
            if raw[i]<raw[j]:raw[i]=raw[j]
    val=[r//t for r,t in zip(raw,xn)]
    print('monotonicity additional gain',(sum(val)-sum(gain))/Q)
    direct(prefix+"_dual.txt",prefix+".full",file,x,val,gross,rs)
if __name__=="__main__":
    import re
    from pathlib import Path
    residue=int(re.search(r'q > 4000000 1e-16 ceiling (\d+) ',Path('high32tail.out').read_text())[1])
    generate("high32")
    generate("high32far",residue)
    combine(["high32_dual.txt","high32far_dual.txt"],"high32intcells.txt")
