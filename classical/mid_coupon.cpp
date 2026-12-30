// Additional disjoint trial coupons after the p<=97 bound for n>M.
// x<=19200 gives exactly 512 even 11-smooth u; the small table uses all of them.
#include "../screen273.hpp"
#define MID_LIBRARY
namespace md {
#include "mid_base.cpp"
}
#ifdef HIGH_WIDE
constexpr int N=2048,H=256,LINES=8;
#else
constexpr int N=512,H=128,LINES=8;
#endif
constexpr U LIMIT=U(1)<<52;
inline V sub_once(V x,V a){return _mm512_min_epu64(x,_mm512_sub_epi64(x,a));}
// Positive-inverse Montgomery, x always less than v. Each lane v is odd, 1<v<2^52.
template<int L> inline uint32_t fermat_batch(const U* a){
 V zero=_mm512_setzero_si512(),one=_mm512_set1_epi64(1),two=_mm512_set1_epi64(2);
 V R=_mm512_set1_epi64(LIMIT),v[L],bits[L],iv[L],r[L],x[L];
 for(int j=0;j<L;j++){
  v[j]=_mm512_load_si512(a+8*j);
  iv[j]=v[j];
  auto y=_mm512_cvttpd_epi64(_mm512_div_pd(_mm512_set1_pd(double(LIMIT)),_mm512_cvtepi64_pd(v[j])));
  r[j]=_mm512_sub_epi64(R,_mm512_mullo_epi64(v[j],y));
  r[j]=_mm512_mask_add_epi64(r[j],_mm512_cmp_epi64_mask(r[j],zero,_MM_CMPINT_LT),r[j],v[j]);
  x[j]=r[j]=sub_once(r[j],v[j]);
  bits[j]=_mm512_slli_epi64(_mm512_sub_epi64(v[j],one),12);
 }
 for(int k=0;k<5;k++){
  #pragma GCC unroll 4
  for(int j=0;j<L;j++)iv[j]=_mm512_madd52lo_epu64(zero,iv[j],_mm512_sub_epi64(two,_mm512_madd52lo_epu64(zero,iv[j],v[j])));
 }
 for(int t=0;t<52;t++){
  #pragma GCC unroll 4
  for(int j=0;j<L;j++){
   auto l=_mm512_madd52lo_epu64(zero,x[j],x[j]);
   auto y=_mm512_madd52lo_epu64(zero,l,iv[j]);
   auto b=_mm512_madd52hi_epu64(v[j],x[j],x[j]);
   auto z=_mm512_sub_epi64(b,_mm512_madd52hi_epu64(zero,y,v[j]));
   z=sub_once(z,v[j]);
   z=_mm512_mask_add_epi64(z,_mm512_movepi64_mask(bits[j]),z,z);
   x[j]=sub_once(z,v[j]);
   bits[j]=_mm512_add_epi64(bits[j],bits[j]);
  }
 }
 uint32_t res=0;
 for(int j=0;j<L;j++)res|=uint32_t(_mm512_cmpeq_epi64_mask(x[j],r[j]))<<(j*8);
 return res;
}
struct Coupon {
 int qa,qb,pmax;
 U lo,hi,stride,seen=0,rows=0,ntest=0;
 int terms,slots=0,stored=0,kmax=0;
 mt19937_64 rng{438900};
 md::Mark pay;
 alignas(64) U z[LINES][H],gain[N]={},num[LINES];
 alignas(64) uint16_t ct[N][LINES];
 alignas(64) U arr[32];
 int ptr=0,idx[32],line[32];
 W limit=0;
 int verify=0,fer=0;
 inline void flush(){
  if(!ptr)return;
  for(int i=ptr;i%8;i++)arr[i]=arr[ptr-1];
  uint32_t hits=ptr>24?fermat_batch<4>(arr):ptr>16?fermat_batch<3>(arr):ptr>8?fermat_batch<2>(arr):fermat_batch<1>(arr);
  for(int i=0;i<ptr;i++)if(hits>>i&1)ct[idx[i]][line[i]]+=256;
  ntest+=ptr;ptr=0;
 }
 void load(){
  prepare(19200,5003);
  assert(X.size()==N);
  for(auto a:X)kmax=max(kmax,a.cnt);
  assert(kmax<H&&kmax<256);
  wheel(pmax);assert(BLOCKS==8);
  terms=0;while(terms<int(screens.size())&&screens[terms].p<=97)terms++;
#ifdef FAR_COUPON
  assert(terms==24&&lo>=10000000000000ULL&&hi<=100000000000000ULL&&lo<hi);
  if(qa>=367)while(terms<int(screens.size())&&screens[terms].p<=151)terms++;
  else assert(qb<=359);
#else
  assert(terms==24&&lo>=100000000000ULL&&hi<=1000000000000ULL&&lo<hi);
#endif
 }
 inline void screen(U n,int j){
  for(int h=0;h<N/64;h+=8){
  V r=_mm512_set1_epi64(-1LL);
  auto mask=[&](int i){
   auto& sc=screens[i];
   return _mm512_loadu_si512(bits.data()+sc.offset+sc.rem(n)*BLOCKS+h);
  };
  for(int i=0;i<terms;i++)r=_mm512_and_si512(r,mask(i));
  alignas(64) U old[8],nw[8];
  _mm512_store_si512(old,r);
  for(int i=terms;i<int(screens.size());i++)r=_mm512_and_si512(r,mask(i));
  _mm512_store_si512(nw,r);
  for(int i=0;i<8;i++){
   for(U v=old[i];v;v&=v-1)ct[64*(i+h)+__builtin_ctzll(v)][j]=1;
   for(U v=nw[i];v;v&=v-1){
    int id=64*(i+h)+__builtin_ctzll(v);U y=n*X[id].x+1;
    if(y>=LIMIT||X[id].x>U(fer)){ct[id][j]+=256;continue;}
    idx[ptr]=id;line[ptr]=j;arr[ptr++]=y;if(ptr==32)flush();
   }
  }
  }
 }
 void check_raw(){
  for(int j=0;j<slots;j++)for(int k=0;k<N;k++){
   U y=num[j]*X[k].x+1;bool a=true,b=true;
   for(int p:primes){
    if(p<3)continue;if(p>pmax)break;
    if(y%p==0){if(unsigned(p)<=screens[terms-1].p)a=false;b=false;break;}
   }
   if(b&&y<LIMIT&&X[k].x<=U(fer))b=fermat(y);
   assert(ct[k][j]==unsigned(a)+256*unsigned(b));
  }
 }
 inline void finish(){
  if(!slots)return;flush();
  if(verify>0){check_raw();verify-=slots;}
  for(auto [i,h]:zetapairs){
   auto a=_mm_load_si128((const __m128i*)ct[i]);
   auto b=_mm_load_si128((const __m128i*)ct[h]);
   _mm_store_si128((__m128i*)ct[i],_mm_add_epi16(a,b));
  }
  for(int k=0;k<N;k++){
   U v=0;
   if(slots==LINES){
    #pragma GCC unroll 8
    for(int j=0;j<LINES;j++)v+=z[j][ct[k][j]&255]-z[j][ct[k][j]>>8];
   }else{
    for(int j=0;j<slots;j++)v+=z[j][ct[k][j]&255]-z[j][ct[k][j]>>8];
   }
   gain[k]+=v;
  }
  slots=0;memset(ct,0,sizeof ct);
 }
 inline void add(U n,const md::End& a){
  auto v=z[slots];
  fill_n(v,kmax+1,0);
  for(int k=0;k<=md::K;k++){
   if(!a.a[k])continue;
   auto y=pay[k];if(y.t>=kmax)continue;
   v[y.t+1]+=md::shift(W(y.a)*a.a[k]);
   if(y.t+1<kmax)v[y.t+2]+=md::shift(W(y.b)*a.a[k]);
  }
  U s=0,t=0;for(int i=1;i<=kmax;i++){s+=v[i];t+=s;v[i]=t;}
  if(!t)return;
  limit+=t;assert(limit<=(W)UINT64_MAX);
  num[slots]=n;
  screen(n,slots++);
  if(slots==LINES)finish();
 }
 inline void rec(int first,int stop,U n,const md::End& a){
  if(n>lo){
   seen++;
   if(stride==1||rng()%stride==0){rows++;add(n,a);}
  }
  for(int i=first;i<stop;i++){
   auto& p=md::primes[i];
   if(n*p.p>hi)break;
   U v=n;
   if(stride>1&&v*p.p>lo&&v*p.p*p.p>hi){
    seen++;if(rng()%stride)continue;
    auto b=md::mul(md::divideP(a,p),p,1);
    rows++;add(v*p.p,b);continue;
   }
   auto b=md::divideP(a,p);
   for(int e=1;e<=md::E&&v*p.p<=hi;e++){
    v*=p.p;auto h=md::mul(b,p,e);
    rec(i+1,stop,v,h);
   }
  }
 }
 void run(const string& param,const string& save){
  md::setup(param);load();memset(ct,0,sizeof ct);
  md::End base;base.a[0]=base.b[0]=md::F;
  double stamp=clock();
  for(int i=0;i<int(md::primes.size());i++){
   auto& p=md::primes[i];if(p.p>qb)break;
   if(p.p>=qa){
    pay=md::marks(p.p,p.n,p.d,p.p);
    rec(0,i,p.p,base);
    if(++stored%20==0){
     double elapsed=(clock()-stamp)/CLOCKS_PER_SEC;
     cout<<"q "<<p.p<<" rows "<<rows<<"/"<<seen<<" clock "<<elapsed<<" rows/s "<<rows/elapsed<<endl;
    }
   }
   base=md::mul(base,p,0);
  }
  finish();
  ofstream f(save);f<<N<<" "<<seen<<" "<<rows<<" "<<md::F<<"\n";
  long double val=0;
  for(int j=0;j<N;j++){
   f<<X[j].x<<" "<<gain[j]<<"\n";
   val+=((long double)gain[j])/md::F*16/77/X[j].x;
  }
  double elapsed=(clock()-stamp)/CLOCKS_PER_SEC;
  cout<<"rows "<<rows<<"/"<<seen<<" ntest "<<ntest<<" clock "<<elapsed<<" rows/s "<<rows/elapsed<<endl;
  cout<<setprecision(15)<<"gain "<<val<<" times stride "<<val*stride<<" largest cumulative "<<double(limit)/md::F<<endl;
 }
};
#ifndef MID_COUPON_LIBRARY
int main(int argc,char** argv){
 if(argc<10){
  cerr<<"mid_coupon params q_first q_last lo hi pmax fermat_cut stride file [verify]"<<endl;
  return 2;
 }
 Coupon s;
 s.qa=stoi(argv[2]);s.qb=stoi(argv[3]);
 s.lo=stoull(argv[4]);s.hi=stoull(argv[5]);s.pmax=stoi(argv[6]);
 s.fer=stoi(argv[7]);s.stride=stoull(argv[8]);s.verify=argc>10?stoi(argv[10]):0;
 assert(s.qa>=103&&s.qa<=s.qb&&s.qb<=5002&&s.pmax>=97&&s.pmax<=5002&&s.stride>0);
 s.run(argv[1],argv[9]);
}
#endif
