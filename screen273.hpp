// E273: finite screens beyond Perez N14/N15/N17/N18.
// Exploratory standalone implementation. Only necessary primality tests.
#include <bits/stdc++.h>
#include <immintrin.h>
using namespace std;
using U=uint64_t;using W=__uint128_t;using V=__m512i;
constexpr int smallp[5]={2,3,5,7,11};
constexpr int GRID=55440;
struct Fiber{U x;int c; double prob; int cnt;};
vector<int> primes;vector<Fiber> X;
vector<pair<int,int>> zetapairs;
U max_X;
double delta(int p){
 static const unsigned pp[]={13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,151,503,1009,2003,5003,10007,20011,50021,100003,1000000};
 static const unsigned vv[]={326,300,267,339,328,301,327,313,339,329,324,319,335,345,352,342,348,352,348,363,371,251,220,250,259,273,310,320,360,385,420,500};
 return p<13 ? 0 : vv[upper_bound(begin(pp),end(pp),p)-begin(pp)-1]*.001;
}
double gammaQ(int p){return 1/(1-delta(p));}
void prepare(U Xmax,int Pmax){
 vector<bool> composite(Pmax+1,false);
 for(int i=2;i<=Pmax;i++)if(!composite[i]){primes.push_back(i);for(int t=2*i;t<=Pmax;t+=i)composite[t]=true;}
 max_X=Xmax;
 vector<U> a{2};
 for(int p:smallp)
   for(int i=0;i<(int)a.size();i++)if(a[i]<=Xmax/p)a.push_back(a[i]*p);
 sort(a.begin(),a.end());map<U,int> idx;
 int ix=0;
 for(U x:a){
    int e[5]={};U n=x/2;int dt=1;
    for(int i=0;i<5;i++){
       while(n%smallp[i]==0){e[i]++;n/=smallp[i];}
       dt*=e[i]+1;
    }
    int j=min(e[0],3)*24+min(e[1],2)*8+(e[2]>0)*4+(e[3]>0)*2+(e[4]>0);
    X.push_back({x,j,(16./77)/x,dt});idx[x]=ix++;
 }
 for(int p:smallp)for(int i=0;i<ix;i++)
   if(X[i].x/2%p==0)zetapairs.push_back({i,idx.at(X[i].x/p)});
}
inline bool fermat(U a){
 U x=1;
 for(int i=63-__builtin_clzll(a-1);i>=0;i--){
   x=(W)x*x%a;
   if((a-1)>>i&1){x+=x;if(x>=a)x-=a;}
 }
 return x==1;
}
// Montgomery using positive inverse and R=2^52. a<2^50, x<2a. high reduction
// x*x/R minus (x*x/a mod R)*a/R plus a is an integer in [0,2a).
inline __mmask8 fastpow(V a, int nbits){
 V zero=_mm512_setzero_si512(),two=_mm512_set1_epi64(2),R=_mm512_set1_epi64(1ULL<<52);
 V inv=a;
 for(int j=0;j<5;j++)inv=_mm512_madd52lo_epu64(zero,inv,_mm512_sub_epi64(two,_mm512_madd52lo_epu64(zero,inv,a)));
 V ratio=_mm512_cvttpd_epi64(_mm512_div_pd(_mm512_set1_pd(4503599627370496.),_mm512_cvtepi64_pd(a)));
 V r=_mm512_sub_epi64(R,_mm512_mullo_epi64(a,ratio));
 r=_mm512_mask_add_epi64(r,_mm512_cmp_epi64_mask(r,zero,_MM_CMPINT_LT),r,a);
 r=_mm512_min_epu64(r,_mm512_sub_epi64(r,a));
 V x=r,n2=_mm512_add_epi64(a,a);
 V bits=_mm512_slli_epi64(_mm512_sub_epi64(a,_mm512_set1_epi64(1)),0);
 bits=_mm512_sllv_epi64(bits,_mm512_set1_epi64(64-nbits));
 for(int i=0;i<nbits;i++){
    V L=_mm512_madd52lo_epu64(zero,x,x);
    V y=_mm512_madd52lo_epu64(zero,L,inv);
    V b=_mm512_madd52hi_epu64(a,x,x);
    x=_mm512_sub_epi64(b,_mm512_madd52hi_epu64(zero,y,a));
    x=_mm512_mask_add_epi64(x,_mm512_movepi64_mask(bits),x,x);
    x=_mm512_min_epu64(x,_mm512_sub_epi64(x,n2));
    bits=_mm512_add_epi64(bits,bits);
 }
 x=_mm512_min_epu64(x,_mm512_sub_epi64(x,a));
 return _mm512_cmpeq_epi64_mask(r,x);
}
constexpr int MAX=65536;
int BLOCKS;
struct Screen{
 unsigned p,offset;U reciprocal;
 unsigned rem(U n)const{
    U x=n-(U)((W(n)*reciprocal)>>64)*p;
    return x>=p?x-p:x;
 }
};
vector<Screen> screens;
vector<U> bits;
void wheel(int top){
 BLOCKS=(X.size()+63)/64;
 for(int p:primes)if(p>=3&&p<=top){
   size_t offset=bits.size();assert(offset<UINT32_MAX);
   bits.resize(offset+p*BLOCKS,~0ULL);
   screens.push_back({unsigned(p),unsigned(offset),~0ULL/p});
   vector<int> inv(p);inv[1]=1;
   for(int j=2;j<p;j++)inv[j]=p-int((U)(p/j)*inv[p%j]%p);
   for(int j=0;j<(int)X.size();j++){
      int r=X[j].x%p;
      if(!r)continue;
      bits[offset+BLOCKS*(p-inv[r])+j/64] ^= 1ULL<<(j%64);
   }
 }
}
struct Row {
 U masks[MAX/64],arr[8];int ix[8];
 uint32_t cnt[MAX];  // old in low 16; new in high 16
 U ntest=0;
 void eval(U n,int top,int extra=0,bool verify=false){
    int nx=X.size();
    assert(nx<=MAX&&n>2000&&n<(UINT64_MAX-1)/max_X);
    fill(masks,masks+BLOCKS,~0ULL);
    if(nx%64)masks[BLOCKS-1]>>=64-nx%64;
    for(const auto &sc:screens){
       if(sc.p>top)break;
       const U *data=bits.data()+sc.offset+sc.rem(n)*BLOCKS;
       for(int j=0;j<BLOCKS;j++)masks[j]&=data[j];
    }
    fill(cnt,cnt+nx,0);
    int ptr=0;
    auto flush=[&](){
       U m=arr[ptr-1];
       for(int i=ptr;i<8;i++)arr[i]=m;
       unsigned hits=fastpow(_mm512_loadu_si512((const void*)arr),64-__builtin_clzll(m));
       for(int i=0;i<ptr;i++)cnt[ix[i]]+=((hits>>i)&1u)<<16;
       ptr=0;
    };
    for(int j=0;j<BLOCKS;j++){
       for(U w=masks[j];w;w&=w-1){
          int k=j*64+__builtin_ctzll(w);
          cnt[k]=1;
          U y=n*X[k].x+1;
          if(extra && y<=U(extra)*1000000&&!fermat(y)){cnt[k]=0;continue;}
          ntest++;
          if(y>=(1ULL<<50)){
             if(fermat(y))cnt[k]+=65536;
          }else{
             arr[ptr]=y;ix[ptr]=k;
             if(++ptr==8)flush();
          }
       }
    }
    if(ptr)flush();

    if(verify)for(int j=0;j<nx;j++){
       U y=n*X[j].x+1;bool ok=1;
       for(int p:primes){if(p>top)break;if(y%p==0){ok=0;break;}}
       if(extra&&y<=U(extra)*1000000)ok=ok&&fermat(y);
       if((cnt[j]&1)!=ok||bool(cnt[j]>>16)!=(ok&&fermat(y))){cerr<<"mismatch "<<n<<" "<<X[j].x<<" "<<y<<" "<<cnt[j]<<" "<<ok<<"\n";abort();}
    }
    for(auto [j,k]:zetapairs)cnt[j]+=cnt[k];
 }
};

