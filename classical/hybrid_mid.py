# Optional conditional moments for the 103 to 5002 range.
import os,sys
os.environ['OPENBLAS_NUM_THREADS']='1'
from hybrid_price import adjust,binpath
from near_price import primes
from mid_cells import collect
def run(a,probe=False,cutfile=None):
    assert a in primes(97)
    files=[binpath(f'm{t}{p}.bin') for p in primes(a) for t in 'he']
    mark=f'mh{a}'
    if not cutfile:adjust(binpath(mark+'proposal.bin',True),'mex151.bin',files,True)
    if probe:return
    result=mark+('lp' if cutfile else '')
    collect('mid11.bin','mid.dat','mpf11.bin',result+'cells.txt',
        ['midpowers.txt','midpowersB.txt','mc11x.txt','mc11p.txt','fc13A.txt','fc13B.txt','fc13C.txt'],
        'mpf11.meta',['mdh11.bin','mdp11I.bin','integral'],
        ['mex151.bin','extra13.dat','medh151.bin','medp151I.bin','integral'],
        [binpath(mark+'H.bin'),binpath(mark+'I.bin'),'integral',*files],cutfile=cutfile)
if __name__=='__main__':
    run(int(sys.argv[1]),'--probe' in sys.argv)
