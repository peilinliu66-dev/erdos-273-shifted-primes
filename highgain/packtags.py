"""Pack blocktag rows by the lowest active rank; no change of tag allocation."""
from tagprice import load_table,Path,sys,np,H
def cell(u):
    return 32*sum(u%p==0 for p in (4,8,16,32))+8*sum(u%p==0 for p in (3,9,27))+4*(u%5==0)+2*(u%7==0)+(u%11==0)
def pack(name,src):
    items=sorted([load_table(str(Path(p).resolve())) for p in src],key=lambda z:z[0])
    assert all(a[1]<b[0]for a,b in zip(items,items[1:]))
    arrays={}
    groups=sorted(set(cell(v)for _,_,T in items for v in np.unique(T[:,2])))
    arrays['header']=np.array([items[0][0],items[-1][1],16,len(groups)],dtype=np.int64)
    for k,i in enumerate(groups):
        x,y,z=H[i]
        cols=np.array([j for j,(a,b,h) in enumerate(H)if a>=x and b>=y and h&z==z],dtype=np.uint8)
        part=[]
        for _,_,T in items:
            us=[v for v in np.unique(T[:,2])if cell(v)==i]
            ix=np.flatnonzero(np.isin(T[:,2],us))
            t=T[ix[:,None],3+cols[None,:]]
            # Any omitted cells would also be safe. Exact support is expected here.
            assert int(t.sum())==int(T[ix,3:].sum())
            part.append(t)
        A=np.vstack(part)
        shift=np.array([max(0,int(v).bit_length()-16) for v in A.max(axis=1)],dtype=np.uint8)
        order=np.argsort(shift)
        values=(A[order]>>shift[order,None])
        assert np.all(values>=0) and int(values.max())<1<<16
        arrays['i'+str(k)]=cols
        arrays['s'+str(k)]=shift[order]
        arrays['v'+str(k)]=np.ascontiguousarray(values,dtype=np.uint16)
    np.savez(name,**arrays)
if __name__=='__main__':pack(sys.argv[1],sys.argv[2:])

