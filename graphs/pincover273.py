"""Verify a union of rectangular domains of actual pure moduli.
Each plan is [docname, style, grid, reps, [[group, domain],...], upper].
Run python -I pincover273.py NAME for every NAME.pin in this directory.
"""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from checkgrove273 import check,flatseq,data,folder
from functools import cache
from collections import defaultdict
from peelverify273 import Peeling

D={-4:48,-14:36,-19:144}

def document(n):
    return data(folder/(n+'.gz')) if n.startswith('pin/') else json.loads(Path(n+'.json').read_text())

def coverage(records):
    check(len(records)>0,'nonempty cover')
    axes=sorted({m for _,_,_,_,spec,_ in records for m,L in spec})
    regions=[]
    for name,style,grid,reps,spec,up in records:
        row={}
        for m,L in spec:
            check(m in D and m not in row and len(set(L))==len(L)>0 and
                all(type(v)==int and 0<=v<D[m]for v in L),'domain')
            row[m]=frozenset(L)
        regions.append(row)
        check(type(up)==int and up<=10**15 and type(reps)==int and reps>0,'fee')
    @cache
    def complete(j,I):
        if not I:return False
        if j==len(axes):return True
        m=axes[j]
        return all(complete(j+1,tuple(i for i in I if m not in regions[i] or a in regions[i][m]))
                   for a in range(D[m]))
    check(complete(0,tuple(range(len(records)))),'uncovered addresses')

def plan(n,style):
    if style=='n':return None
    if style=='p':return Peeling(data(folder.parent/(n+'.hint.gz')))
    if style=='j':
        from jointlow273 import Joint
        return Joint(data(folder.parent/(n+'.joint.gz')))
    raise ValueError(style)

def run(name,replay=True):
    key,records=json.loads(Path(name+'.pin').read_text())
    coverage(records)
    grouped=defaultdict(list)
    check(2<=len(key)<=18,'prefix')
    for n,style,g,r,spec,up in records:
        if not replay:continue
        d=document(n)
        check(len(d)==8 and d[0]==key,'matching unrestricted prefix')
        grouped[g,r].append((d,plan(n,style),spec,up,n))
    for (g,r),batch in grouped.items():
        docs,plans,scopes,ups,names=zip(*batch)
        row=list(flatseq(docs,g,r,joints=plans,scopes=scopes))
        check(len(row)==len(batch),'result count')
        for n,u,(top,_,ok)in zip(names,ups,row):
            check(ok and top<=u,'strict fee '+n)
            print(n,top,flush=True)
    return tuple(key)
if __name__=='__main__':
    for n in sys.argv[1:]:print(n,run(n))

