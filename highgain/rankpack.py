"""Pack same-n exchange classes, rounding adjacent marginal gaps down."""
from tagprice import *
from packtags import cell
from collections import defaultdict

def support(u):
    a,b,h=H[cell(u)]
    exact=(2**a*3**b*(5 if h&4 else 1)*(7 if h&2 else 1)*(11 if h&1 else 1)==u)
    if not exact:return None
    return np.array([a<=x and b<=y and h&z==h for x,y,z in H],dtype=bool)

def groups(T):
    # Within each n keep increasing original u priority. Exact support is needed
    # to permute two labels. For a single label no such restriction is necessary.
    result=defaultdict(list)
    supportMap={int(u):support(int(u))for u in np.unique(T[:,2])}
    us=np.array(sorted(supportMap))
    sup=np.stack([supportMap[v] if supportMap[v]is not None else np.ones(160,bool)for v in us])
    key=np.searchsorted(us,T[:,2])
    idx=np.r_[0,1+np.flatnonzero(np.diff(T[:,1])!=0),len(T)]
    for a,b in zip(idx,idx[1:]):
        batch=[]
        for i in range(a,b):
            assert i==a or T[i,2]>T[i-1,2]
            if supportMap[T[i,2]] is None:result[1].append([i]);continue
            batch.append(i)
            if len(batch)==11:result[11].append(batch);batch=[]
        if batch:result[len(batch)].append(batch)
    return result,key,sup

def one(T,idx,key,sup):
    m,k=idx.shape
    A=T[idx,3:]
    active=sup[key[idx]]
    assert k<=11 and k>=1
    if k==1:active=A>0
    assert np.all((A==0)|active)
    B=np.zeros_like(A,dtype=np.uint16)
    seen=np.zeros((m,160),dtype=bool)
    later=np.zeros((m,160),dtype=np.int64)
    cum=np.zeros_like(later)
    shift=np.array([max(0,int(v).bit_length()-16)for v in A.max(axis=(1,2))],dtype=np.uint16)
    mask=np.zeros((m,160),dtype=np.uint16)
    for i in reversed(range(k)):
        sel=active[:,i];v=A[:,i]
        assert np.all(v[sel]>=later[sel])
        gap=np.maximum(0,v-later-seen)
        cum+=(gap>>shift[:,None])*sel
        assert cum.min()>=0 and cum.max()<(1<<16)
        B[:,i]=cum*sel
        mask+=sel.astype(np.uint16)<<i
        seen|=sel;later[sel]=v[sel]
    keep=cum>0
    size=(active.sum(axis=1)+2)*keep
    lens=3+size.sum(axis=1)
    offsets=np.cumsum(lens)-lens
    buf=np.empty(int(lens.sum()),dtype=np.uint16)
    buf[offsets]=shift;buf[offsets+1]=k;buf[offsets+2]=keep.sum(axis=1)
    ptr=offsets[:,None]+3+np.cumsum(size,axis=1)-size
    buf[ptr[keep]]=np.nonzero(keep)[1]
    buf[ptr[keep]+1]=mask[keep]
    ptr+=2*keep
    for i in reversed(range(k)):
        sel=keep&active[:,i]
        buf[ptr[sel]]=B[:,i][sel]
        ptr+=sel
    assert np.all(ptr[:,-1]==offsets+lens)
    return buf,shift

def pack(T):
    g,key,sup=groups(T)
    out=[];shifts=[]
    for k in sorted(g):
        print(k,len(g[k]),flush=True)
        for a in range(0,len(g[k]),512):
            buf,shift=one(T,np.array(g[k][a:a+512]),key,sup)
            out.append(buf);shifts.append(shift)
    return np.concatenate(out),np.concatenate(shifts)

def emit(name,aggregatefile,tables):
    src=sorted((load_table(p)for p in tables),key=lambda z:z[0])
    assert all(t[1]<s[0] for t,s in zip(src,src[1:]))
    T=np.vstack([z[-1]for z in src])
    buf,shifts=pack(T)
    with np.load(aggregatefile,allow_pickle=False)as f:
        assert tuple(f['header'][:2])==(src[0][0],src[-1][1])
        A=f['aggregate']
    header=np.array([src[0][0],src[-1][1],16,1],dtype=np.int64)
    np.savez(name,header=header,aggregate=A,rankbuf=buf,shifts=shifts)
    print('groups',len(shifts),'bytes',buf.nbytes)
if __name__=='__main__':emit(sys.argv[1],sys.argv[2],sys.argv[3:])

