"""Optional certified q>701 exchange groups and linear tail filtering.
The default discount is standalone, replacing the previous rank or Jensen discount.
The function addition is a cheaper lower bound on the extra over an existing price.
"""
from rankprice import *
from tagtail import smooth,muexact
from packtags import cell
from jointjensen import solo
import rankprice
BASE={'rankcap103_251.npz','rankcap257_701.npz','rank600_103-251.npz','rank420_257-701.npz','tag509rank.npz'}
EXT=here/'rankadd709_1201.npz'

@lru_cache(1)
def linear_reduction():
    it=iter((here/'linear997_32.txt').read_text().splitlines())
    assert list(map(int,next(it).split()))==[1<<54,300000000,997,32]
    total=[0]*160
    for v,dn in [(10**9,19214),(250000000,57886),(50000000,435732),(15000000,1264234),(3200000,5781816)]:
        L,k,rows,alpha=map(int,next(it).split())
        xx=[u for u in smooth(v*32)if u>v]
        assert L==v and rows==dn and len(xx)==k and alpha>=0
        for z in xx:
            x,a=map(int,next(it).split())
            assert x==z and 0<=a<=alpha
            total[cell(x)]+=(a<<42)//x
    assert next(it,None) is None
    ans=[F(0)]*160
    for i,y in enumerate(total):
        if not y:continue
        a,b,h=H[i]
        u=2**a*3**b*(5 if h&4 else 1)*(7 if h&2 else 1)*(11 if h&1 else 1)
        assert cell(u)==i
        for c in range(160):
            ans[c]+=F(y*u*6*N,(1<<96)*rho[c])*muexact(u,c)
    return ans
def linear(d):
    W,z=d[6:8]
    return lateprice(W,z,linear_reduction(),[0]*160)

def exchange709(d,fast=True):
    """Unnormalized D2-C2. Add only on the residual branch or use addition()."""
    W,z=d[6:8]
    charge=rankprice.repayment(W,[EXT])
    return max(F(0),charge-residualcost(W,z,[aggregate(str(EXT))]))
def _terms(d,tables,jensen,tail,extend,fast):
    tables=tuple(str(Path(p).resolve())for p in tables)
    assert all(Path(p).name in BASE for p in tables)
    W,z=d[6:8]
    old=surcharge(W,z,tables)
    res=residualcost(W,z,[aggregate(p)for p in tables])
    J=solo(d) if jensen else F(0)
    extra=J+(linear(d)if tail else 0)+(exchange709(d,fast)if extend else 0)
    return tables,old,res,J,extra
