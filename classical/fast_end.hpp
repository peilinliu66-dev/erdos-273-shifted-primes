// One-step lower bound for d*p|T in a terminal product, given H_d(z).
// Include after namespace md { #include "mid_base.cpp" }. U=uint64_t, W=__uint128_t.
namespace fast_end {
struct Short {
 U one,two,rest;
 explicit Short(const md::PData& p){
   U a=p.coeff[0][0],b=p.high[0][0],c=0;
   for(int j=1;j<=4;j++)c+=p.high[1][j];
   one=W(p.coeff[1][1])*md::F/b;
   U one_up=md::ceildiv(W(p.high[1][1])*md::F,a);
   U all=md::ceildiv(W(c)*md::F,a);
   U t2=W(p.coeff[1][2])*md::F/b;
   U u=md::shiftup(W(one_up)*one_up);
   two=u>t2?u-t2:0;
   rest=md::shiftup(W(all)*all-W(one)*one);
 }
 inline void lower(const md::End& x,U peak,md::Vec& v)const{
    W h=W(peak)*rest;
    v[0]=0;v[1]=md::shift(W(x.a[0])*one);
    for(int k=2;k<=md::K;k++){
      W a=W(x.a[k-1])*one,b=W(x.b[k-2])*two+h;
      v[k]=a>b?md::shift(a-b):0;
    }
 }
};
inline U peak(const md::End& x){return *max_element(x.b.begin(),x.b.end());}
}
