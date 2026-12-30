# Generate a common unaugmented trial submeasure for the middle interval.
from pathlib import Path
import near_prepare as P
import argparse
def make(params='mid.params',out='mid.dat',scale=32):
    sc=[tuple(map(int,s.split())) for s in Path(params).read_text().splitlines()]
    P.LO=103
    P.GRID=list(range(16))+[j*(1<<e) for e in range(1,8) for j in range(8,16)]+[2048,65536]
    A,angles,l1,z0,f,f2,bands=P.create(out,5002,scale,10**10,sc,103)
    grid=P.GRID
    with Path(out).open('w',encoding='ascii') as w:
        def row(*a):print(*a,file=w)
        row(P.K,P.E,len(angles),len(bands),len(grid),z0,0)
        row(*grid)
        row(*l1)
        for a in angles:row(*a)
        for v,z,alloc in bands:
            row(len(v),z)
            for a in v:row(*a)
            for i,a,b,D in alloc:
                if grid[i+1]-grid[i]>1:
                    # Save at the upper grid point for the entire band.
                    row(i,0,0,D)
                else:row(i,a,b,D)
        import math
        for i in range(1,1155):
            if math.gcd(i,1155)==1:row(i,*([0]*len(grid)))
    print('bands',len(bands),'weights',len(angles),'grid',len(grid))
if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--params',default='mid.params')
    arg.add_argument('--out',default='mid.dat')
    arg.add_argument('--scale',type=int,default=32)
    a=arg.parse_args();make(a.params,a.out,a.scale)
