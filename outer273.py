"""Run the disjoint, high-divisor rebates after compiling classical/gpu_fast.cpp."""
from pathlib import Path
import subprocess,sys
def selected():
    lines=Path('classical/far_commands.txt').read_text().splitlines()
    for k in 'ABCDEFGI':
        cmd,=[l.split()for l in lines if l.startswith('./classical/gpu_taufast ')and f'_outer_{k}.txt ' in l]
        yield cmd
if __name__=='__main__':
    for cmd in selected():
        out=Path(cmd[9])
        if out.is_file() and out.stat().st_size:
            raise ValueError(out)
        log=out.with_suffix('.log')
        with log.open('w',encoding='utf8')as f:
            subprocess.run((['wsl.exe','--'] if sys.platform=='win32' else [])+cmd, stdout=f,stderr=f,check=True)
        print(out,log.read_text().splitlines()[-2],flush=True)

