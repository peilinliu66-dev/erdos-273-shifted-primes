# Generate the second transfer and its integer error recursion from the old source.
from pathlib import Path

def replace(src,a,b):
    assert src.count(a)==1,(a,src.count(a))
    return src.replace(a,b)

def build():
    h=Path("mid_pulse.hpp").read_text()
    h=replace(h,"e=(p<103?4:1)","e=(p<103?4:2)")
    h=h.replace("MID_META","MID_SQ_META")
    h=replace(h,'#include "mid_simd.hpp"',Path("mid_simd.hpp").read_text())
    h=replace(h,"struct alignas(64) Twin",'''inline Reg dl2(Reg x){
 const Reg p=_mm512_setr_epi64(0,0,0,1,2,3,4,5);
 return _mm512_maskz_permutexvar_epi64(252,p,x);
}
inline Reg dh2(Reg x,Reg y){
 const Reg p=_mm512_setr_epi64(6,7,8,9,10,11,12,13);
 return _mm512_permutex2var_epi64(x,p,y);
}
struct alignas(64) Twin''')
    h=replace(h,"auto c=_mm512_set1_epi64(p.force[0][1]);",'''auto c=_mm512_set1_epi64(p.m[1][1]);
  auto l=_mm512_set1_epi64(p.m[2][1]);
  auto e2=_mm512_set1_epi64(p.m[2][2]);
  auto cl=_mm512_set1_epi64(p.m[1][1]+p.m[2][1]);
  check(p.e==2 && p.m[1][2]==0 && p.m[2][3]==0);''')
    a=h.index('   _mm512_store_si512(z.f.data(),')
    b=h.index('   Reg d0=',a)
    h=h[:a]+'''   const auto& v=a[idx[idx[h]]].f;
   Reg e0=_mm512_add_epi64(a0,_mm512_load_si512(v.data()));
   Reg e1=_mm512_add_epi64(a1,_mm512_load_si512(v.data()+8));
   Reg f0=_mm512_add_epi64(y0,product32(dl(a0),c));
   Reg f1=_mm512_add_epi64(y1,product32(dh(a0,a1),c));
   f0=_mm512_add_epi64(f0,product32(dl(e0),l));
   f1=_mm512_add_epi64(f1,product32(dh(e0,e1),l));
   _mm512_store_si512(z.f.data(),_mm512_add_epi64(f0,product32(dl2(e0),e2)));
   _mm512_store_si512(z.f.data()+8,_mm512_add_epi64(f1,product32(dh2(e0,e1),e2)));
   Reg s0=_mm512_add_epi64(b0,product32(dl(b0),cl));
   Reg s1=_mm512_add_epi64(b1,product32(dh(b0,b1),cl));
   _mm512_store_si512(z.s.data(),_mm512_add_epi64(s0,product32(dl2(b0),e2)));
   _mm512_store_si512(z.s.data()+8,_mm512_add_epi64(s1,product32(dh2(b0,b1),e2)));
''' +h[b:]
    h=replace(h,'  pulse::runfast(d,grp,count,values);','''  pulse::runfast(d,grp,count,values);
  vector<double> prev;
  initial::runfast(d,grp,count,prev);
  check(values.size()==prev.size());
  for(size_t i=0;i<values.size();i++)values[i]=max(0.,values[i]-prev[i]);''')
    h=h[:h.index("void run(const Data&")] + h[h.index("#ifdef PULSE_SIMD"):]
    h=h.replace("// Submeasure: powers through four below 103, at most one at every earlier p>=103.","// This second submeasure keeps exponents 1 and 2 at p>=103.")
    Path("mid_residual.cpp").write_text('''#include <immintrin.h>
#define LATE_PULSE
#define PULSE_SIMD
#define Hist EarlierHist
#define pulse initial
#include "near_fft.hpp"
#undef Hist
#undef pulse
namespace late {
''' +h+'''
}
#include "near_bound.cpp"
''')
    p=Path("mid_errors.py").read_text()
    p=replace(p,"4 if p<103 else 1","4 if p<103 else 2")
    p=replace(p,'suffix.append((local[1][1],a))','suffix.append((local[1][1],local[2][1],local[2][2],a))')
    p=replace(p,'assert 2*mass<1<<64 and total<1<<64','assert 3*mass<1<<64 and total<4*FP')
    p=replace(p,'for c,data in suffix:', 'for c,l,h,data in suffix:')
    p=replace(p,'''                        E[i]+=ceildiv(2*c*E[i-1],R)+1
                        B[i]+=ceildiv(c*B[i-1],R)+1''','''                        E[i]+=ceildiv(2*c*E[i-1],R)+1+ceildiv(3*l*E[i-1],R)+1
                        B[i]+=ceildiv((c+l)*B[i-1],R)+1
                        if i>=2:
                            E[i]+=ceildiv(3*h*E[i-2],R)+1
                            B[i]+=ceildiv(h*B[i-2],R)+1''')
    p=replace(p,'                    z[t]+=ceildiv(S*mult*v*u,FP)\n                    z1[t]+=ceildiv(S*mult*v*y1[t],FP)','''                    z[t]+=ceildiv(S*mult*v*(u+512),FP)
                    z1[t]+=ceildiv(S*mult*v*(y1[t]+512),FP)''')
    Path("sq_errors.py").write_text(p)
if __name__=="__main__":build()
