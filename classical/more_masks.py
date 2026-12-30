# Apply any verified prefix of ../moregpu273.py to the B table.
# The base includes all previous A--G,I, fc13A/B/C, gpuA273 and gpuB273 credits.
from pathlib import Path
from itertools import product
from argparse import ArgumentParser
import os,sys
from tail_masks import Grid,F,S,Q,cell
from phase_price import ab
def inputs():
    cwd=Path.cwd()
    root=Path(__file__).resolve().parent.parent
    assert cwd==root/"classical"
    sys.path.insert(0,str(root))
    from moregpu273 import additions,spec
    from outer273 import selected
    try:
        os.chdir(root)
        rows=list(additions())
        old=list(selected())
    finally:os.chdir(cwd)
    # (qlo,qhi, nlo,nhi, tau_lo,tau_hi), n in units of 10^13.
    used=[(103,151,1,10,32,4096),(152,241,1,10,64,4096),(242,359,1,4,64,4096)]
    used.extend((int(k[1]),int(k[2]),int(k[3])//10**13,int(k[4])//10**13,int(k[13]),int(k[14])) for k in old)
    assert len(used)==11 and len(rows)==len(spec)
    assert [k[0] for k in rows]==["lo1","lo2","lo3","lo4","H","K","J","low5","mid5","mid6"]
    counts=[139917,30135728,70324621,145159619,432418652,228462912,1408293377,247714437,384116672,299909138]
    ret=[]
    for (key,cmd),(name,l,r,v,w,p,c,d) in zip(rows,spec):
        assert key==name and cmd[9]=="gpu_more_"+key+".txt"
        assert list(map(int,cmd[1:9]+cmd[10:]))==[l,r,v*10**13,w*10**13,1024,997,0,0,1,32768,p,c,d]
        assert 103<=l<=r<=5002 and 1<=v<w<=10 and 1<=c<=d<=4096
        assert (r<=359 and p==97) or (l>=360 and p==151)
        for ll,rr,vv,ww,cc,dd in used:
            assert max(l,ll)>min(r,rr) or max(v,vv)>=min(w,ww) or max(c,cc)>min(d,dd)
        used.append((l,r,v,w,c,d))
        count=counts[len(ret)]
        ret.append((key,root/cmd[9],count))
    return ret

def main():
    parser=ArgumentParser()
    parser.add_argument("--count",type=int,required=True,choices=range(1,11))
    parser.add_argument("--out",default="midMaskexm61r53B2.txt")
    opt=parser.parse_args()
    source=Path("midMaskexm61r53B.txt")
    out=Path(opt.out)
    assert out.resolve()!=source.resolve()
    head,*tab=[tuple(map(int,s.split()))for s in source.read_text().splitlines() if s.strip()]
    keys=list(product(range(1,5),range(3),range(2),range(2),range(2)))
    assert head==(S,103,1155,0,521055900)
    assert [r[:5] for r in tab]==keys*4 and all(r[5]>=0 and r[6]==0 for r in tab)
    g=Grid()
    for key,path,count in inputs()[:opt.count]:
        with path.open()as f:
            assert list(map(int,f.readline().split()))==[1024,count,count,F]
        g.direct(path)
    credit=dict.fromkeys(product(range(4),keys),0)
    for x,v in zip(g.xs,g.savings):
        if not v:continue
        k=cell(x)
        for m in range(4):credit[m,k]+=v*ab(x,m)
    total=head[-1]
    with out.open('w',encoding='ascii')as f:
        print(*head,file=f)
        for i,row in enumerate(tab):
            a=credit[i//96,row[:5]]*S//(6*Q)
            z=max(0,row[5]-a);total+=z
            print(*row[:5],z,0,file=f)
    print('count',opt.count,'upper',total,'common',head[-1],'saved',sum(r[5] for r in tab)+head[-1]-total,'path',out)
if __name__=="__main__":main()
