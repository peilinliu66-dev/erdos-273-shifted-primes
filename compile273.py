"""Compile gpu273.cu with the available CuPy NVRTC, without a toolkit install."""
from cupy.cuda import compiler
import cupy as cp
from pathlib import Path
import sys
arch=cp.cuda.Device().compute_capability
n=int(sys.argv[1]) if len(sys.argv)>1 else 1024
h=int(sys.argv[2]) if len(sys.argv)>2 else 4
p=128 if n<=1024 else 224
assert n in (1024,2048) and h in (2,4,8)
data=compiler.compile_using_nvrtc(Path('gpu273.cu').read_text(encoding='utf-8'),
      options=(f'-DNX={n}',f'-DWARPS={h}',f'-DCAP={p}','-DGROUPS=256','--std=c++17'),arch=arch)[0]
out=Path(f'gpu273-{n}-{h}.cubin')
out.write_bytes(data)
print(out,arch,len(data))
