"""Exchange groups with a common unresolved rank condition, in natural u order."""
from rankpack import *
from tagtail import tail

def larger_groups(T,kmax=9,stride=True):
    result=defaultdict(list)
    us=np.unique(T[:,2])
    canonical=[]
    for u in us:
        a,b,h=H[cell(int(u))]
        A=2**a*3**b*(5 if h&4 else 1)*(7 if h&2 else 1)*(11 if h&1 else 1)
        assert u%A==0
        canonical.append(A)
    sup=np.stack([support(int(v))for v in canonical])
    residual=us//np.array(canonical)
    key=np.searchsorted(us,T[:,2])
    idx=np.r_[0,1+np.flatnonzero(np.diff(T[:,1])!=0),len(T)]
    assert 1<=kmax<=11
    for a,b in zip(idx,idx[1:]):
        classes=defaultdict(list)
        for i in range(a,b):
            assert i==a or T[i,2]>T[i-1,2]
            classes[residual[key[i]]].append(i)
        for batch in classes.values():
            if stride:
                m=(len(batch)+kmax-1)//kmax
                sets=(batch[j::m] for j in range(m))
            else:
                sets=(batch[j:j+kmax] for j in range(0,len(batch),kmax))
            for U in sets:result[len(U)].append(U)
    return result,key,sup

def pack2(T,kmax,stride):
    g,key,sup=larger_groups(T,kmax,stride)
    out=[];shifts=[]
    print('classes',[(k,len(g[k]))for k in sorted(g)],flush=True)
    for k in sorted(g):
        for a in range(0,len(g[k]),512):
            buf,shift=one(T,np.array(g[k][a:a+512]),key,sup)
            out.append(buf);shifts.append(shift)
    return np.concatenate(out),np.concatenate(shifts)

def emit2(name,src,alpha,kmax=9,stride=True):
    a,b,T=load_table(src)
    h,e=tail(alpha)
    with Path(src).open()as f:
        assert list(map(int,f.readline().split()))==h
    lower=[]
    for c in range(160):
        arr=T[:,c+3]
        if len(arr)*int(arr.max())<1<<63:lower.append(int(arr.sum()))
        else:lower.append(sum(map(int,arr)))
    upper=[v+d for v,d in zip(lower,e)]
    assert min(lower)>=0 and max(upper)<1<<63
    A=np.array([lower,upper],dtype=np.int64)
    buf,shifts=pack2(T,kmax,stride)
    header=np.array([a,b,16,1],dtype=np.int64)
    np.savez(name,header=header,aggregate=A,rankbuf=buf,shifts=shifts)
    print('sum endpoints',sum(lower)/R,sum(upper)/R,'groups',len(shifts),'bytes',buf.nbytes)
if __name__=='__main__':
    emit2(sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4])if len(sys.argv)>4 else 9,sys.argv[5:]!=['chunk'])

