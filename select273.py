"""Select and replay only positive rational dual witnesses."""
from pathlib import Path
import sys
base=Path(__file__).resolve().parent
def names():
    passed={'291_10v0','291_10v1'}|{f'{k}_10v0'for k in (150,200,250,286)}
    for path in ('solveheads273.log','sweep0_273.log','sweep1_273.log'):
        for row in (base/path).read_text('utf-8',errors='replace').splitlines():
            cols=row.split()
            if len(cols)==3 and cols[0]=='rational' and int(cols[2])>0:passed.add(cols[1])
    return passed
def test(k,s,certs):
    return str(k) in certs or f'{k}_10v{s}' in certs
def full(certs):
    return sorted(k for k in range(303) if all(test(k,s,certs)for s in (0,1)))
def save(path):
    proof=names()
    path.write_text(''.join(k+'\n'for k in sorted(proof)),encoding='ascii')
    return proof
def domains(keys):
    import json,re
    for key in keys:
        m=re.fullmatch(r'(\d+)(?:_10v([01]))?',key)
        if not m or not 0<=int(m[1])<303:raise ValueError(('unsupported head',key))
        _,params,mode,n=json.loads((base/'headcert273'/(key+'.json')).read_text())['params']
        lab=[] if m[2] is None else [[10,int(m[2])]]
        if set(params)!={'target','labels','cap'} or params['target']!=int(m[1]) or params['labels']!=lab:
            raise ValueError(('head domain mismatch',key,params))
def replaykeys(keys):
    keys=list(keys)
    domains(keys)
    from headbatch273 import replay,outdir
    for key in keys:assert replay(outdir/key)>0
if __name__=='__main__':
    if sys.argv[1]=='save':passed=save(Path(sys.argv[2]))
    elif sys.argv[1]=='replay':
        passed=set(Path(sys.argv[2]).read_text().split())
        replaykeys(sorted(passed))
    else:passed=names()
    complete=full(passed)
    print('Accepted witnesses',len(passed),'complete heads',len(complete))
    print(*complete)

