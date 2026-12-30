# Apply integer LP certificates to the selected hybrid table.
import sys
def run(name,file):
    n=int(name[2:])
    if name[:2]=='mh':
        from hybrid_mid import run as merge
        merge(n,cutfile=file)
    elif name[:2]=='hx':
        from hybrid_price import merge
        from high_discount import evaluate
        merge(n,cutfile=file)
        evaluate(name+'lpcells.txt',name+'lpwidecells.txt',['hcw9.txt','hcw4b.txt'])
    else:raise ValueError(name)
if __name__=='__main__':
    run(*sys.argv[1:])
