"""Exact re-evaluation of rankcap tables using AVX512 and pruned subset DP."""
from rankprice import *
from time import perf_counter
@lru_cache(1)
def rapid():
    f=CDLL(str(here/('rapidr.dll'if os.name=='nt'else 'rapidr.so'))).rapidr
    f.argtypes=[c_void_p,c_longlong,c_longlong,c_void_p,c_void_p,c_void_p,c_int]
    f.restype=c_int
    return f
def fastcall(buf,s,M,mode=1):
    if mode!=1:return invoke(buf,s,M,mode)
    f=rapid()
    matrix=np.zeros((160,8),dtype=np.int64)
    matrix[:,:6]=M
    matrix[:,6]=M.max(1)
    out=np.empty(len(s),dtype=np.int64)
    scratch=np.empty(2048*11+8,dtype=np.int64)
    code=f(buf.ctypes.data,len(buf),len(s),matrix.ctypes.data,out.ctypes.data,(scratch.ctypes.data+63)&~63,mode)
    if code:raise ValueError('rapidr returned '+str(code))
    return out

@lru_cache(4)
def mapped(path):
    """Read-only maps for uncompressed NPZ members, with rankload validation."""
    from zipfile import ZipFile,ZIP_STORED
    import struct
    with np.load(path,allow_pickle=False) as f:
        a,b,bits,v=map(int,f['header'])
        assert 103<=a<=b<5003 and bits==16 and v==1
    def vector(name):
        with ZipFile(path) as z:info=z.getinfo(name+'.npy')
        assert info.compress_type==ZIP_STORED and not(info.flag_bits&1)
        with open(path,'rb')as fp:
            fp.seek(info.header_offset)
            header=fp.read(30)
            assert header[:4]==b'PK\x03\x04'
            fp.seek(sum(struct.unpack('<HH',header[-4:])),1)
            end=fp.tell()+info.file_size
            assert np.lib.format.read_magic(fp)==(1,0)
            shape,_,dt=np.lib.format.read_array_header_1_0(fp)
            start=fp.tell()
        assert len(shape)==1 and dt==np.uint16 and start+shape[0]*2==end
        return np.memmap(path,mode='r',offset=start,dtype=dt,shape=shape)
    buf=vector('rankbuf');sh=vector('shifts')
    assert sh.size and sh.max()<=60
    return a,b,buf,sh

def repayment(W,paths,mode=1):
    M,d=weights(W)
    total=0;ranges=[]
    for p in paths:
        a,b,buf,s=mapped(str(Path(p).resolve()))
        assert all(b<c or a>e for c,e in ranges)
        ranges.append((a,b))
        out=fastcall(buf,s,M,mode)
        total+=sum(v<<t for v,t in zip(out.tolist(),s.tolist()))
    return F((total<<d)*6*N,K*R)
def discount(data,tables,fast=True):
    tables=tuple(tables)
    W,z=data[6:8]
    return max(F(0),repayment(W,tables)-surcharge(W,z,tables))
if __name__=='__main__':
    for n in sys.argv[1:]:
        W=read(n)[6]
        M,d=weights(W)
        for p in ['rankcap103_251.npz','rankcap257_701.npz']:
            _,_,buf,s=rankload(p)
            for mode in (1,):
                t=perf_counter()
                a=fastcall(buf,s,M,mode)
                print(n,p,mode,perf_counter()-t,flush=True)
            t=perf_counter()
            b=invoke(buf,s,M)
            print('reference',perf_counter()-t,'equal',np.sum(a==b),len(b),flush=True)
            assert np.array_equal(a,b)
