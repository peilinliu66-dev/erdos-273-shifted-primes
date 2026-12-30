"""Normalize the pointwise adaptive savings for the 160 terminal cells.
Use only with SHIFTQ_LAW rank tables in the early ledger.
"""
from functools import lru_cache
from verifysix273 import N,H,check,F,root

@lru_cache(1)
def discounts():
    header,*rows=[list(map(int,line.split()))for line in (root/'admask273.txt').read_text().splitlines()]
    check(header==[10**18,10**11,26,101,0] and len(rows)==384,'adaptive table')
    out=[]
    for a,b,h in H:
        i=(min(a,4)-1)*24+min(b,2)*8+h
        use=[i+96*j for j in range(4)if j&((a>=4)+2*(b>=2))==(a==5)+2*(b==3)]
        den=(8,4,2,1,1)[a-1]*(18,6,2,1)[b]*(1 if h&4 else 4)*(1 if h&2 else 6)*(1 if h&1 else 10)
        check(all(rows[j][:5]==[min(a,4),min(b,2),int(h&4>0),int(h&2>0),h%2]
                  and rows[j][5]>=0 and rows[j][6]==0 for j in use),'adaptive cell')
        out.append(F(6*N*sum(rows[j][5]for j in use),den*header[0]))
    return tuple(out)

def amount(W):
    return sum(max(row)*value for row,value in zip(W,discounts()))
