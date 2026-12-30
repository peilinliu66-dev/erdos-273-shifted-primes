"""A rational Jensen discount for q=103 through 503 or 701.
Use discount(d, tables, qmax=...) once in place of rankprice.discount.
The joint branch uses the actual residual surcharge, not the cheaper
of that surcharge and the independent all-block bound.
"""
from rankprice import *
from tagtail import smooth
from packtags import cell
groups=((103,139),(149,251),(257,401),(409,503),(509,701))
@lru_cache(None)
def reduction(qmax=701):
    assert qmax in (139,251,401,503,701)
    xs=smooth(235000)
    total=[0]*160
    for a,b in groups:
        if b>qmax:break
        p=here/('jensen%d_%d.txt'%(a,b))
        h,*rows=[list(map(int,s.split())) for s in p.read_text().splitlines()]
        assert h==[1<<58,300000000,a,b,235000,17000000 if b<=251 else 9500000,100000000000]
        assert [x for x,_ in rows]==xs
        for x,v in rows:
            assert v>=0
            # Downward rounding at a common fine scale.
            total[cell(x)]+=((v*16)<<38)//(77*x)
    return [F(v*6*N,(1<<96)*rho[i])for i,v in enumerate(total)]
def solo(data,qmax=701):
    W,z=data[6:8]
    return lateprice(W,z,reduction(qmax),[0]*160)
def discount(data,tables,fast=True,qmax=701):
    tables=tuple(str(Path(p).resolve())for p in tables)
    allowed={'rankcap103_251.npz','rankcap257_701.npz','rank600_103-251.npz','rank420_257-701.npz'}
    assert all(Path(p).name in allowed for p in tables)
    W,z=data[6:8]
    from rankprice import repayment as price
    charge=price(W,tables)
    old=surcharge(W,z,tables)
    residual=residualcost(W,z,[aggregate(p)for p in tables])
    extra=solo(data,qmax)
    return max(extra,charge-old,charge-residual+extra)
