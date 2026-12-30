"""Integer common-address bound with admissible exchanges inside each tag group."""
from tagprice import *
from ctypes import CDLL,c_void_p,c_longlong,c_int
import os
@lru_cache(1)
def solver():
    lib=CDLL(str((here/'ranktag.so').resolve()))
    f=lib.ranktag
    f.argtypes=[c_void_p,c_longlong,c_longlong,c_void_p,c_void_p,c_void_p,c_int]
    f.restype=c_int
    return f
@lru_cache(4)
def rankload(path):
    with np.load(path,allow_pickle=False)as f:
        a,b,bits,v=map(int,f['header'])
        assert 103<=a<=b<5003 and bits==16 and v==1
        buf=f['rankbuf'];shifts=f['shifts']
        assert buf.dtype==np.uint16 and buf.ndim==1 and buf.flags.c_contiguous
        assert shifts.dtype==np.uint16 and shifts.ndim==1 and max(shifts)<=60
    return a,b,buf,shifts
def weights(W):
    scaled=[[v*(K//rho[c]) for v in row]for c,row in enumerate(W)]
    drop=max(0,max(max(row)for row in scaled).bit_length()-22)
    out=[]
    for row in scaled:
        m=max(row)
        # Preserve both w_hat <= w and max(w_hat)-w_hat <= m-w.
        cap=max(0,(m>>drop)-int(drop>0))
        out.append([min(cap,v>>drop)for v in row])
    M=np.ascontiguousarray(out,dtype=np.int64)
    assert M.shape==(160,6) and M.min()>=0 and M.max()<1<<22
    return M,drop
def invoke(src,shift,M,mode=1):
    f=solver();out=np.empty(len(shift),dtype=np.int64)
    scratch=np.empty(2048*8,dtype=np.int64)
    code=f(src.ctypes.data,len(src),len(shift),M.ctypes.data,out.ctypes.data,scratch.ctypes.data,mode)
    if code:raise ValueError('ranktag returned '+str(code))
    return out
def repayment(W,paths,mode=1):
    paths=[Path(p).resolve()for p in paths]
    stream=sum(p.stat().st_size for p in paths)>75*1024**2
    load=rankload.__wrapped__ if stream else rankload
    M,drop=weights(W)
    amount=0
    ranges=[]
    for path in paths:
        a,b,buf,shifts=load(str(path))
        assert all(b<c or a>d for c,d in ranges)
        ranges.append((a,b))
        out=invoke(buf,shifts,M,mode)
        amount+=sum(v<<t for v,t in zip(out.tolist(),shifts.tolist()))
        del buf,shifts,out
    return F((amount<<drop)*6*N,K*R)
def discount(data,tables,fast=True):
    tables=tuple(tables)
    W,d=data[6:8]
    return max(F(0),repayment(W,tables)-surcharge(W,d,tables))
