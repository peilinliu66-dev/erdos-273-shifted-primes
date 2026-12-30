# Build optional LP trial parameters. Neither the optimizer nor its objective is trusted.
from cut_lp import test
from integral_lp import load,old,tmp
import time,sys,struct,os
from pathlib import Path
def proposal(name,count,out,startidx=0):
    xs,d,v,o,hist,co,h=load(name)
    with tmp(name+'H.bin').open('rb') as f:
        p,nq,nb,g=struct.unpack('<4i',f.read(16))
        assert (nq,nb,g)==(len(xs),8,4)
    H=2**24;raw=0.;iop=work=0;when=time.monotonic()
    with Path(out).open('w',encoding='ascii') as f:
        print(H,nq,p,nb,file=f)
        for i in range(startidx,min(count,nq)):
            D=int(d[i])
            for j,vec in enumerate(v[i]):
                if vec[0]<1e-22:continue
                start=o[i]+j*4*(D+1);r={}
                for j0 in range(4*(D+1)):
                    z=hist[start+j0]
                    if z[0]<=0 or z[2]<=0:continue
                    r[divmod(j0,D+1)]=(*z,float(h[start+j0])/2**20)
                if not r:continue
                b,t=vec[5],vec[6]
                k,lk=map(int,co[i,j])
                orig=old(r,b,t,k,lk/2**20)
                opt,it,x=test(r,b,t,D,j)
                # The threshold only controls how many candidate rows are retained.
                w=16/77/xs[i]
                raw+=max(0,opt-orig)*w
                iop+=1;work+=it
                if (opt-orig)*w<=1e-14:continue
                z=[max(0,round(a*H)) for a in x]
                row=[i,j,z[0],z[1]]
                for k,(g,L) in enumerate(r):
                    A,u=z[3+3*k:5+3*k]
                    if A or u:row.extend((g*(D+1)+L,A,u))
                if len(row)>4:print(*row,file=f)
            if i+1==count or (i+1)%100==0:
                f.flush()
                print(i+1,'x',xs[i],'groups',iop,'iterations',work,'raw gain',raw,'time',time.monotonic()-when,flush=True)
if __name__=='__main__':
    proposal(sys.argv[1],int(sys.argv[2]),sys.argv[3],int(sys.argv[4]) if len(sys.argv)>4 else 0)
