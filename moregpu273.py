"""Additional exact lower savings beyond 10^13 in disjoint regions.
Run from the working folder with the classical/gpu_taufast executable.
"""
import sys,subprocess
from pathlib import Path
from outer273 import selected
spec=[
('lo1',103,151,1,10,97,1,31),
('lo2',152,241,1,10,97,1,63),
('lo3',242,359,1,4,97,1,63),
('lo4',242,359,4,10,97,1,4096),
('H',702,1009,2,4,151,32,47),
('K',360,1009,1,2,151,1,31),
('J',1602,5002,1,2,151,32,47),
('low5',360,1009,2,4,151,1,31),
('mid5',360,1009,4,10,151,48,63),
('mid6',1010,1601,4,10,151,64,4096)]
def cmd(spec):
    k,a,b,s,t,p,l,u=spec
    return list(map(str,['./classical/gpu_taufast',a,b,s*10**13,t*10**13,1024,997,0,0,'gpu_more_'+k+'.txt',1,32768,p,l,u]))
def disjoint(x,y):
    for i in (1,3,13):
        m=max(int(x[i]),int(y[i]))
        n=min(int(x[i+1]),int(y[i+1]))
        if m>n or i==3 and m==n:return True
    return False
def additions():
    other=list(selected())
    for x in [('fcA',103,151,1,10,97,32,4096),('fcB',152,241,1,10,97,64,4096),
              ('fcC',242,359,1,4,97,64,4096)]:
        other.append(cmd(x))
    for x in spec:
        z=cmd(x)
        assert all(disjoint(z,t)for t in other)
        assert int(z[3])>=10**13 and ((int(z[2])<=359 and z[12]=='97') or (int(z[1])>=360 and z[12]=='151'))
        other.append(z)
        yield x[0],z
if __name__=='__main__':
    for k,z in list(additions()):
        if len(sys.argv)>1 and k not in sys.argv[1:]:continue
        dst=Path(z[9]);assert not dst.exists()
        log=dst.with_suffix('.log')
        with log.open('w') as f:
            subprocess.run((['wsl.exe','--']if sys.platform=='win32'else [])+z,stdout=f,stderr=f,check=True)
        print(k,log.read_text().splitlines()[-2],flush=True)

