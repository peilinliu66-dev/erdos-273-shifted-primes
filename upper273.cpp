// Upper charges for L < q*d <= R, s.t. 103<=q<5003.
// Integer combination of direct screens with a wheel majorant.
// Adapted rank-law expansion from classical/mid_base.cpp.
#include "screen273.hpp"
#define MID_LIBRARY
namespace md {
#include "classical/mid_base.cpp"
}
using V16=uint16_t;
constexpr U F=md::F,unit=10000000000000000ULL;
constexpr int J=md::J;
inline U up(W a,U b){W n=a/b+(a%b!=0);assert(n<=UINT64_MAX);return (U)n;}
inline U upq(W a,U b){return up(a,b);}
inline U plusc(U a,U b){assert(a+b>=a);return a+b;}
struct Bin{
 U amount=0,exactMass=0;
 vector<U> linear,score;
 U wheel[1155][J+1]={};
 int nx,mx;
 void prepareBuf(int n,int m){
    nx=n;mx=m;linear.resize(nx);score.resize(nx);
 }
 void finish(int stride,int nAll,vector<W>&upper){
    // Every y is bounded by the number of even divisors.
    vector<W> yhat(nAll,0),F0(nAll,0);
    for(int j=0;j<nx;j++) yhat[j]=linear[j];
    vector<U> yy(nAll);
    for(int i=0;i<1155;i++){
       U w=0;for(U v:wheel[i])w=plusc(w,v);
       if(!w)continue;
       vector<W> cum(mx+1);
       U s=0;
       for(int t=0;t<mx;t++){
          if(t<J)s=plusc(s,wheel[i][t]);
          cum[t+1]=cum[t]+s;
       }
       for(int j=0;j<nAll;j++){
          yy[j]=gcd(1+i*(X[j].x%1155),U(1155))==1;
          if(j>=nx&&yy[j])yhat[j]+=w;
       }
       for(auto [j,k]:zetapairs)yy[j]+=yy[k];
       for(int j=0;j<nAll;j++)F0[j]+=cum.at(yy[j]);
    }
    for(auto [j,k]:zetapairs)yhat[j]+=yhat[k];
    vector<W> G(nAll),D(nAll);
    for(int i=0;i<nx;i++){
       assert(yhat[i]>=score[i]&&F0[i]>=score[i]);
       G[i]=F0[i]-score[i];
       D[i]=yhat[i]-score[i];
    }
    for(auto [j,k]:zetapairs){
       G[j]=max(G[j],G[k]);D[j]=max(D[j],D[k]);
    }
    long double bound=0,raw=0,lin=0,rawD=0;
    for(int i=0;i<nAll;i++){
       assert(G[i]<=F0[i]&&D[i]<=yhat[i]);
       W v=min(F0[i]-G[i],yhat[i]-D[i]);
       upper[i]+=v;
       auto pi=X[i].prob;
       bound+=pi*(long double)v;
       raw+=pi*(long double)F0[i];
       lin+=pi*(long double)(yhat[i]-D[i]);
       rawD+=pi*(long double)(F0[i]-G[i]);
    }
    cerr<<setprecision(11)<<"mass="<<(long double)amount/F*stride<<" base="<<raw/F*stride
        <<" viaGain="<<rawD/F*stride<<" viaLinear="<<lin/F*stride<<" joint="<<bound/F*stride<<endl;
 }
};
struct Stage{
 U L,R,xcut,xpow,stride,seen=0,used=0,ntest=0;
 int qmin,qmax,nx,mx=0,mxall=0;
 mt19937_64 rng{78523};
 vector<pair<int,int>> pred;
 Bin bin;
 md::Mark mark;
 V16 cnt[MAX];
 U masks[MAX/64],vals[8],z[MAX];
 int ids[8];U full=0;
 void init(int P){
   prepare(1000000000000ULL,5003);
   nx=0;
   for(auto&x:X){
      mxall=max(mxall,x.cnt);
      if(x.x<=xcut){nx++;mx=max(mx,x.cnt);}
   }
   assert(nx<=MAX&&mx<65536&&R*xcut<UINT64_MAX-1);
   auto v=std::move(X);X.assign(v.begin(),v.begin()+nx);
   wheel(P);X=std::move(v);
   for(auto e:zetapairs)if(e.first<nx)pred.push_back(e);
   bin.prepareBuf(nx,mxall);
 }
 inline void eval(U n,U wt){
    fill_n(masks,BLOCKS,~U(0));if(nx%64)masks[BLOCKS-1]>>=64-nx%64;
    for(auto const& s:screens){
       const U *data=bits.data()+s.offset+s.rem(n)*BLOCKS;
       for(int j=0;j<BLOCKS;j++)masks[j]&=data[j];
    }
    fill_n(cnt,nx,0);int ptr=0;
    auto flush=[&](){
       U a=vals[ptr-1];for(int l=ptr;l<8;l++)vals[l]=a;
       unsigned hit=fastpow(_mm512_loadu_si512((const void*)vals),64-__builtin_clzll(a));
       for(int l=0;l<ptr;l++)cnt[ids[l]]=(hit>>l)&1u;
       ptr=0;
    };
    for(int j=0;j<BLOCKS;j++)for(U t=masks[j];t;t&=t-1){
       int k=64*j+__builtin_ctzll(t);
       U u=X[k].x;
       if(u>xpow||n*u+1>=(1ULL<<50)){cnt[k]=1;continue;}
       vals[ptr]=n*u+1;ids[ptr]=k;ntest++;
       if(++ptr==8)flush();
    }
    if(ptr)flush();
    for(int j=0;j<nx;j++)bin.linear[j]+=wt*cnt[j];
    for(auto [i,k]:pred)cnt[i]+=cnt[k];
    for(int j=0;j<nx;j++)bin.score[j]+=z[cnt[j]];
 }
 void add(U n,const md::End& x,U exact){
    full=plusc(full,exact);used++;
    U *r=bin.wheel[n%1155];
    fill_n(z,mx+1,0);
    U wt=0;
    for(int j=0;j<=md::K;j++){
       auto m=mark[j];
       U a=md::shift(W(x.a[j])*m.a),b=md::shift(W(x.a[j])*m.b);
       r[m.t]+=a;r[m.t+1]+=b;
       if(m.t<mx)z[m.t+1]+=a;
       if(m.t+1<mx)z[m.t+2]+=b;
       wt+=a+b;
    }
    assert(wt<=exact);
    bin.amount=plusc(bin.amount,wt);
    assert(W(bin.amount)*mx<UINT64_MAX);
    for(int j=1;j<=mx;j++)z[j]+=z[j-1];
    for(int j=1;j<=mx;j++)z[j]+=z[j-1];
    if(wt)eval(n,wt);
 }
 void advance(int lo,int stop,U n,const md::End& x,U w){
    if(n>L){seen++;if(stride==1||rng()%stride==0)add(n,x,w);}
    for(int i=lo;i<stop;i++){
       auto &p=md::primes[i];if(n*p.p>R)break;
       md::End y=md::divideP(x,p);
       U d=n,prob=up(W(w)*p.n,U(p.p)*p.d);
       for(int k=1;k<=md::E&&d*p.p<=R;k++){
          d*=p.p;
          advance(i+1,stop,d,md::mul(y,p,k),prob);
          prob=up(prob,p.p);
       }
    }
 }
 void run(const string& file){
    md::setup(file);
    md::End base;base.a[0]=base.b[0]=F;
    auto tm=clock();int k=0;
    for(int j=0;j<(int)md::primes.size();j++){
       auto &p=md::primes[j];
       if(p.p>=qmin&&p.p<=qmax){
          mark=md::marks(p.p,p.n,p.d,p.p);
          advance(0,j,p.p,base,up(W(F)*p.n,U(p.d)*p.p));
          if(++k%40==0)cerr<<p.p<<" "<<used<<" "<<1.*(clock()-tm)/CLOCKS_PER_SEC<<"s"<<endl;
       }
       base=md::mul(base,p,0);
    }
    cerr<<"Rows "<<used<<" / "<<seen<<" nx="<<nx<<" tests="<<ntest<<" cpu="<<1.*(clock()-tm)/CLOCKS_PER_SEC<<"s"<<endl;
 }
 void report(){
    vector<W> z(X.size());
    bin.finish(stride,X.size(),z);
    W cells[96]={};U count[96]={};
    for(int i=0;i<(int)X.size();i++){
       auto f=X[i];U den=77*f.x;
       U pi=up(W(F)*16,den);
       count[f.c]=plusc(count[f.c],U(W(F)*16/den)*f.cnt);
       W a=z[i]*pi;assert(a/pi==z[i]&&cells[f.c]<=~W(0)-a);
       cells[f.c]+=a;
    }
    int i=0;W sum=0;U err=0;
    cout<<unit<<" "<<L<<" "<<R<<" "<<stride<<" 0\n";
   for(int a=1;a<=4;a++)for(int b=0;b<=2;b++)
   for(int c=0;c<=1;c++)for(int d=0;d<=1;d++)for(int e=0;e<=1;e++,i++){
      int wt2[]={4,2,1,1},wt3[]={6,2,1};
      int e2[]={1,2,3,5},e3[]={2,4,7};
      U m=wt2[a-1]*wt3[b]*(c?1:4)*(d?1:6)*(e?1:10);
      U num=e2[a-1]*e3[b]*(c?9:4)*(d?13:6)*(e?21:10);
      U dtotal=upq(W(F)*m*num,GRID*2*4*6*10);
      assert(dtotal>=count[i]);
      W loss=W(full)*(dtotal-count[i])+W(full-bin.amount)*count[i];
      U s=upq(W(upq(cells[i]+loss,F))*unit,F);
      err+=upq(W(upq(loss,F))*unit,F);
      sum+=s;
      cout<<a<<" "<<b<<" "<<c<<" "<<d<<" "<<e<<" "<<s<<" 0\n";
   }
   cerr<<setprecision(11)<<"weight="<<full*1.L/F*stride<<" error="<<err*1.L/unit*stride<<" joint including error="<<sum*1.L/unit*stride<<(stride>1?" SAMPLE ONLY":"")<<endl;
 }
} A;
int main(int argc,char**argv){
 if(argc<10){cerr<<"upper273 qmin qmax L R Xmax Xfermat sieve stride params\n";return 1;}
 A.qmin=stoi(argv[1]);A.qmax=stoi(argv[2]);A.L=stoull(argv[3]);A.R=stoull(argv[4]);
 A.xcut=stoull(argv[5]);A.xpow=stoull(argv[6]);int top=stoi(argv[7]);A.stride=stoull(argv[8]);
 assert(103<=A.qmin&&A.qmax<=5002&&A.L>=300000000&&A.R<=1000000000000ULL&&A.R>A.L);
 assert(top>=11&&top<=5003&&A.xcut>=2&&A.xcut<=10000000&&A.stride>=1);
 A.init(top);A.run(argv[9]);A.report();
}

