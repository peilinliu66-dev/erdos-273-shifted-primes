"""Partition survivors by the number of unresolved addresses for their head."""
import mixrun273 as m
import sys,os
from collections import Counter
from pathlib import Path
from time import perf_counter
import argparse
def partition(src,d,lo,hi):
    ks=m.loadkeys(src,d)
    c=Counter(k[0] for k in ks)
    return [k for k in ks if lo<=c[k[0]]<hi]
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=['replay'])
    for k in ['prev','name','src']:p.add_argument(k)
    for k in ['d','until','lo','hi']:p.add_argument(k,type=int)
    p.add_argument('--same',action='store_true')
    p.add_argument('--program',default='fast273')
    p.add_argument('--checker',default='fastcheck273')
    for k,v in dict(batch=512,iters=90,budget=800,depth=36,step=1).items():
        p.add_argument('--'+k,type=int,default=v)
    a=p.parse_args()
    keys=partition(a.prev,a.d,a.lo,a.hi)
    for d in range(a.d+(not a.same),a.until+1):
        if not keys:break
        if d>a.d:keys=m.branchkeys(keys)
        print('starting',d,len(keys),'over',len(set(k[0]for k in keys)),flush=True)
        keys=m.sweep(keys,a.name,d,a)
