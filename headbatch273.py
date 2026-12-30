import sys,contextlib,io
from pathlib import Path
wd=Path(__file__).resolve().parent
outdir=wd/'headcert273'
from coverreview.verify144 import verify144
def replay(stem,verbose=False):
 opts=sys.argv
 try:
    sys.argv=[opts[0],'--table=cur']
    show=io.StringIO()
    with contextlib.redirect_stdout(show):r=verify144(str(stem))
    if verbose:print(show.getvalue().strip()[-500:])
    print('rational',stem.name,int(r*10**17),flush=True)
    return r
 finally:sys.argv=opts
