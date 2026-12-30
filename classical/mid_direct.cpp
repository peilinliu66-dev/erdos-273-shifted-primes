// Extra direct screening of first and higher powers, applied after the disjoint
// W=1155 / through-P tests. Uses the parent's CRT and Fermat routines.
#include "../screen273.hpp"
#define MID_LIBRARY
namespace md {
#include "mid_base.cpp"
}
using W128=__uint128_t;
struct Direct {
 U min_n,max_n,xmax,xfermat;
 int oldp,newp,kmax,limit,mode,stride;
 U steps=0,rows=0,ntests=0;
 mt19937_64 gen{23457};
 vector<pair<int,int>> edges;
 vector<uint32_t> cnt;
 vector<W128> gain;
 vector<U> cost;
 vector<unsigned> old_hits,new_hits;
 vector<U> posold,posnew;
 int n0,cap_pow;
 md::Mark h;
 void init(){
  prepare(xmax,5003);wheel(newp);
  n0=(int)X.size();
  cap_pow=upper_bound(X.begin(),X.end(),xfermat,[](U y,const Fiber& x){return y<x.x;})-X.begin();
  kmax=0;for(auto a:X)kmax=max(kmax,a.cnt);
  assert(kmax<65536&&X.size()<65536&&max_n<=(UINT64_MAX-1)/xmax&&min_n>newp);
  cnt.resize(n0);cost.resize(kmax+1);gain.resize(n0);
  posold.resize(BLOCKS);posnew.resize(BLOCKS);
  edges=zetapairs;
 }
 inline void screen(U n){
  auto* o=posold.data();auto* z=posnew.data();auto* a=cnt.data();
  fill_n(o,BLOCKS,~U(0));
  if(n0%64)o[BLOCKS-1]>>=64-n0%64;
  int j=0;
  for(;j<int(screens.size())&&screens[j].p<=unsigned(oldp);j++){
   const Screen& s=screens[j];auto w=bits.data()+s.offset+s.rem(n)*BLOCKS;
   for(int r=0;r<BLOCKS;r++)o[r]&=w[r];
  }
  copy_n(o,BLOCKS,z);
  for(;j<int(screens.size())&&screens[j].p<=unsigned(newp);j++){
   const Screen& s=screens[j];auto w=bits.data()+s.offset+s.rem(n)*BLOCKS;
   for(int r=0;r<BLOCKS;r++)z[r]&=w[r];
  }
  fill_n(a,n0,0);
  alignas(64) U arr[8];int ix[8],ptr=0;
  auto flush=[&](){
   U y=arr[ptr-1];
   for(int k=ptr;k<8;k++)arr[k]=y;
   unsigned hits=fastpow(_mm512_load_si512((const void*)arr),64-__builtin_clzll(y));
   for(int k=0;k<ptr;k++)a[ix[k]]+=((hits>>k)&1)<<16;
   ptr=0;
  };
  for(int b=0;b<BLOCKS;b++){
   for(U m=o[b];m;m&=m-1)a[64*b+__builtin_ctzll(m)]=1;
   for(U m=z[b];m;m&=m-1){
    int k=b*64+__builtin_ctzll(m);U y=n*X[k].x+1;
    if(k>=cap_pow||y>=(U(1)<<50)){a[k]+=1<<16;continue;}
    arr[ptr]=y;ix[ptr++]=k;ntests++;if(ptr==8)flush();
   }
  }
  if(ptr)flush();
  for(auto [i,j]:edges)a[i]+=a[j];
 }
 inline void value(U n,const md::End& x){
  rows++;
  auto z=cost.data();
  fill_n(z,kmax+1,0);
  for(int j=0;j<=md::K;j++){
   auto v=h[j];if(v.t>=kmax)continue;
   U w=x.a[j];
   z[v.t+1]+=md::shift(W128(w)*v.a);
   if(v.t+1<kmax)z[v.t+2]+=md::shift(W128(w)*v.b);
  }
  U slope=0,cum=0;
  for(int t=1;t<=kmax;t++){slope+=z[t];cum+=slope;z[t]=cum;}
  if(!cum)return;
  screen(n);
  auto* u=gain.data();
  for(int i=0;i<n0;i++){
   uint32_t c=cnt[i];unsigned y=c&65535,b=c>>16;
   u[i]+=z[y]-z[b];
  }
 }
 void rec(int i,int stop,U n,const md::End& x){
  if(n>min_n){
   steps++;
   if(stride==1||gen()%stride==0)value(n,x);
  }
  for(int r=i;r<stop;r++){
   const auto& p=md::primes[r];
   if(n*p.p>max_n)break;
   auto y=md::divideP(x,p);U d=n;
   for(int t=1;t<=md::E&&d*p.p<=max_n;t++){
    d*=p.p;
    auto w=md::mul(y,p,t);
    rec(r+1,stop,d,w);
   }
  }
 }
 void run(const string& schedule,int from,int to){
  md::setup(schedule);
  md::End base;base.a[0]=base.b[0]=md::F;
  double stamp=clock();
  for(int j=0;j<int(md::primes.size());j++){
   auto& p=md::primes[j];
   if(p.p>=from&&p.p<=to){
    for(U qa=(mode==1?U(p.p):U(p.p)*p.p);qa<=max_n;qa*=p.p){
     h=md::marks(p.p,p.n,p.d,qa);
     rec(0,j,qa,base);
     if(mode==1||qa>max_n/p.p)break;
    }
   }
   base=md::mul(base,p,0);
  }
  double t=(clock()-stamp)/CLOCKS_PER_SEC;
  cerr<<"completed "<<rows<<"/"<<steps<<" tests "<<ntests<<" seconds "<<t<<" rows/s "<<rows/t<<endl;
 }
 void show(const string& path){
  ofstream f(path);
  f<<n0<<" "<<steps<<" "<<rows<<" "<<md::F<<"\n";
  long double sum=0;
  for(int j=0;j<n0;j++){
   W128 v=gain[j];string s;
   do{s+=char('0'+v%10);v/=10;}while(v);
   reverse(s.begin(),s.end());
   f<<X[j].x<<" "<<s<<"\n";
   sum+=((long double)gain[j])/md::F*16/77/X[j].x;
  }
  cerr<<"gain "<<setprecision(15)<<sum<<" approximate by stride "<<sum*stride<<endl;
 }
};
int main(int argc,char**argv){
 if(argc<13){cerr<<"mid_direct params a from_q to_q lo_n hi_n x_max x_Fermat old_p new_p stride output"<<endl;return 1;}
 Direct A;
 A.mode=stoi(argv[2]);
 int from=stoi(argv[3]),to=stoi(argv[4]);
 A.min_n=stoull(argv[5]);A.max_n=stoull(argv[6]);
 A.xmax=stoull(argv[7]);A.xfermat=stoull(argv[8]);
 A.oldp=stoi(argv[9]);A.newp=stoi(argv[10]);A.stride=stoi(argv[11]);
 assert(103<=from&&from<=to&&to<=5002&&A.min_n<A.max_n&&A.stride>=1&&A.xmax<=10000000);
 assert((A.mode==1&&A.min_n>=300000000&&A.oldp>=11)||(A.mode==2&&A.oldp==11));
 assert(A.newp>=A.oldp&&A.newp<=5002);
 A.init();A.run(argv[1],from,to);A.show(argv[12]);
}
