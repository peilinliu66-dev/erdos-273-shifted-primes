"""Directed extra prices from block terminal tiers and ABC linear envelopes."""
from lateplus import *
from functools import lru_cache
EXTS=((709,1201),(1202,2003),(2004,3001),(3002,4001),(4002,5002))
BASE_TO_ABC={0:(300000000,2400000000,2000000),1:(2400000000,24000000000,760000),2:(24000000000,100000000000,235000)}
@lru_cache(8)
def _stage(qlo,qhi):
    path=here/('ex4%d_%d.txt'%(qlo,qhi))
    h,*rows=[list(map(int,row.split()))for row in path.read_text().splitlines()]
    assert h==[1<<54,300000000,qlo,qhi,4,3200000,320000000]
    assert [t[0]for t in rows]==[x for x in smooth(320000000)if x>3200000]
    tot=[0]*160
    for x,v in rows:
        assert v>=0
        tot[cell(x)]+=(v*16<<42)//(77*x)
    return [F(a*6*N,(1<<96)*rho[c])for c,a in enumerate(tot)]
@lru_cache(8)
def _stages(count):
    assert 1<=count<=len(EXTS)
    return [sum(col)for col in zip(*[_stage(*p)for p in EXTS[:count]])]
def stage(d,count=1):
    if count==0:return F(0)
    return lateprice(d[6],d[7],_stages(count),[0]*160)
def combo(d,tables,nstage=1,abc_tables=(),tail=True,extend=False,fast=True,previous='rank'):
    """Additional over previous rank or jointjensen discount. Do not add lateplus again."""
    assert previous in ('rank','joint')
    paths,old,res,J,extra=_terms0(d,tables,True,tail,extend,fast)
    extra+=stage(d,nstage)
    assert not abc_tables
    gap=res-old
    assert gap>=0
    return max(F(0),extra-gap)-(max(F(0),J-gap)if previous=='joint'else F(0))
from lateplus import _terms as _terms0
