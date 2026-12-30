# Reuse the verified trial transfers with two local changes for a lower price.
from pathlib import Path
def change(s,a,b):
    assert s.count(a)==1,a
    return s.replace(a,b)
s=Path("near_fft.hpp").read_text()
s=change(s,'#include "mid_pulse.hpp"','#include "angular_pulse.hpp"')
s=change(s,'#ifndef LATE_MIDDLE\n   for(int k=K;k>=1;k--)', '#if 0\n   for(int k=K;k>=1;k--)')
s=change(s,'#ifdef LATE_MIDDLE\n   for(int k=K;k>=1;k--)', '#if 1\n   for(int k=K;k>=1;k--)')
s=change(s,'// One occupied prime at most per completed band, including the current band.', '// Price before the current band update. All its ranks must be zero.')
s=change(s,'    auto a=band.alloc[k];','    auto a=band.alloc[k];\n    if(data.grid[a.i+1]-data.grid[a.i]>1)a.a=a.b=0;')
Path('angular_fft.hpp').write_text(s)
s=Path('mid_pulse.hpp').read_text()
s=change(s,'#include "mid_simd.hpp"','#include "angular_simd.hpp"')
Path('angular_pulse.hpp').write_text(s)
s=Path('mid_simd.hpp').read_text()
s=change(s,'  check(u==1&&U(left)*p.p%look.M==1);', '''  if(u!=1){
      check(u==U(p.p));
      U c=p.force[0][1];
      for(auto &r:a)for(int k=C-1;k>=1;k--){
          r.f[k]+=mult(r.f[k-1],c);
          r.s[k]+=mult(r.s[k-1],c);
      }
      continue;
  }
  check(u==1&&U(left)*p.p%look.M==1);''')
Path('angular_simd.hpp').write_text(s)
s=Path("near_bound.cpp").read_text().split('struct Calc{')[0]
s=change(s,'#include "near_fft.hpp"','#include "angular_fft.hpp"')
Path("angular_smooth.hpp").write_text(s)
s=Path("mid_errors.py").read_text()
s=change(s,'and pmax<103','and pmax<=151')
Path('angular_errors.py').write_text(s)
