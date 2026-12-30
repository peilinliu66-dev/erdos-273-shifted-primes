// E273 explicit disjoint extra gains. Host compiles on Linux / WSL.
#include "screen273.hpp"
#define MID_LIBRARY
namespace md {
#include "classical/mid_base.cpp"
}
#ifndef NX
#define NX 1024
#endif
#ifndef WARPS
#define WARPS 4
#endif
constexpr int CAP=(NX<=1024?128:224),GROUPS=256;
using u64=unsigned long long;using u32=uint32_t;
struct Sample {u64 n;u32 dz[CAP];};
struct Prime{u64 inv;u32 p,start;};
using ptr=unsigned long long;
extern "C" {
 int cuInit(unsigned);
 int cuDevicePrimaryCtxRetain(void**,int);
 int cuCtxSetCurrent(void*);
 int cuCtxSynchronize();
 int cuModuleLoad(void**,const char*);
 int cuModuleGetFunction(void**,void*,const char*);
 int cuMemAlloc_v2(ptr*,size_t);
 int cuMemcpyHtoD_v2(ptr,const void*,size_t);
 int cuMemcpyDtoH_v2(void*,ptr,size_t);
 int cuMemsetD8_v2(ptr,unsigned char,size_t);
 int cuLaunchKernel(void*,unsigned,unsigned,unsigned,unsigned,unsigned,unsigned,unsigned,void*,void**,void**);
 int cuGetErrorString(int code,const char**msg);
}
static inline void check(int e){
 if(!e)return;const char* a=nullptr;cuGetErrorString(e,&a);
 cerr<<"CUDA error "<<e<<" "<<(a?a:"?")<<endl;exit(2);
}
ptr gpu(size_t n,const void* data=nullptr){
 ptr p;check(cuMemAlloc_v2(&p,n));
 if(data)check(cuMemcpyHtoD_v2(p,data,n));else check(cuMemsetD8_v2(p,0,n));
 return p;
}
template<class T>ptr upload(const vector<T>&v){return gpu(v.size()*sizeof(T),v.data());}
auto origin=chrono::steady_clock::now();
double timer(){return chrono::duration<double>(chrono::steady_clock::now()-origin).count();}
struct Worker{
 vector<Sample> pool;int count=0,pn=0,p97=0,H=0;
 int cap=0,verify=0;
 int selprime=0;
 u64 seen=0,done=0,stop=0,batch=0,checks=0;
 double tk=0;
 U lower,upper;int first,last,oldp=97,newp,stride=1;
 u64 weights=0,terms=0;
 string output;
 ptr gp,gm,gv,ge,gs,gt,gb,gd;
 void *ctx,*mod,*fn;
 md::Mark mark;
 void setup(int xpow,int cutoff,int buf){
   prepare(2000000,5003);assert(X.size()>=NX);X.resize(NX);
   cap=min(NX,xpow);
   assert(upper<=(UINT64_MAX-1)/X.back().x&&lower>=100000000000ull&&cutoff>=oldp);
   vector<u32> values,edges,start{0},masks;
   map<U,int> loc;int mx=0;
   for(auto x:X){
      int k=values.size();loc[x.x]=k;values.push_back(x.x);mx=max(mx,x.cnt);
   }
   assert(mx<=CAP);
   for(unsigned p:smallp){
      U pow=p;
      while(pow<=X.back().x/2){
         int prev=edges.size();
         for(int i=0;i<NX;i++)if(values[i]/2%pow==0&&values[i]/2/pow%p){
             edges.push_back((i<<16)+loc.at(values[i]/p));
         }
         if(int(edges.size())>prev)start.push_back(edges.size());
         pow*=p;
      }
   }
   H=start.size()-1;
   vector<Prime> pr;
   for(unsigned p:primes)if(p>2&&p<=unsigned(cutoff)){
      u32 base=(u32)masks.size();pr.push_back({~0ull/p,p,base});
      masks.resize(base+p*(NX/32),~0u);
      vector<int> inv(p);inv[1]=1;
      for(unsigned j=2;j<p;j++)inv[j]=p-int((U)(p/j)*inv[p%j]%p);
      for(unsigned j=0;j<NX;j++){
          u32 r=values[j]%p;
          if(r)masks[base+(p-inv[r])*(NX/32)+(j/1024)*32+j%32]^=1u<<((j>>5)&31u);
      }
      if(p<=unsigned(oldp))p97++;
   }
   pn=pr.size();newp=cutoff;batch=buf;
   check(cuInit(0));check(cuDevicePrimaryCtxRetain(&ctx,0));check(cuCtxSetCurrent(ctx));
   auto file=string("gpu273-")+to_string(NX)+"-"+to_string(WARPS)+".cubin";
   check(cuModuleLoad(&mod,file.c_str()));check(cuModuleGetFunction(&fn,mod,"gain273"));
   gp=upload(pr);gm=upload(masks);gv=upload(values);ge=upload(edges);gs=upload(start);
   gt=gpu(NX*GROUPS*sizeof(u64));gb=gpu(batch*sizeof(Sample));gd=gpu((verify?batch:1)*NX*sizeof(u32));
   pool.resize(batch);
   cerr<<"init nx "<<NX<<" max "<<X.back().x<<" tau "<<mx<<" levels "<<H<<" masks "<<masks.size()<<" time "<<timer()<<endl;
 }
 void cross(){
    vector<u32> a(NX*count);check(cuMemcpyDtoH_v2(a.data(),gd,a.size()*4));
    vector<U> sums(NX);
    for(int k=0;k<count;k++){
       Sample &z=pool[k];U x=z.n;
       u64 f[CAP+1]={};u64 c=0;
       for(int j=0;j<CAP;j++){c+=z.dz[j];f[j+1]=f[j]+c;}
       vector<int> b(NX,0);
       for(int j=0;j<NX;j++){
          U m=x*X[j].x+1;bool o=true,t=true;
          for(int p:primes)if(p>2&&p<=newp&&m%p==0){if(p<=oldp)o=false;t=false;break;}
          if(t&&j<cap&&m<(1ull<<62))t=fermat(m);
          b[j]=o+(t<<16);
       }
       for(auto [i,l]:zetapairs)if(i<NX)b[i]+=b[l];
       for(int j=0;j<NX;j++){
          if(a[k*NX+j]!=unsigned(b[j])){
              cerr<<"Mismatch n="<<x<<" u="<<X[j].x<<" dev="<<a[k*NX+j]<<" cpu="<<b[j]<<endl;abort();
          }
          sums[j]+=f[b[j]&65535]-f[b[j]>>16];
       }
    }
    auto z=collect();assert(z==sums);
    checks+=count;
 }
 void flush(){
   if(!count)return;
   double t=timer();
   check(cuMemcpyHtoD_v2(gb,pool.data(),count*sizeof(Sample)));
   void *args[]={&gb,&count,&gp,&p97,&pn,&gm,&gv,&ge,&gs,&H,&cap,&gt,&verify,&gd};
   check(cuLaunchKernel(fn,(count+WARPS-1)/WARPS,1,1,32*WARPS,1,1,0,nullptr,args,nullptr));
   if(verify)check(cuCtxSynchronize());tk+=timer()-t;
   if(verify)cross();
   done+=count;count=0;
 }
 vector<U> collect(){
    vector<u64> z(NX*GROUPS);check(cuMemcpyDtoH_v2(z.data(),gt,z.size()*sizeof(u64)));
    vector<U> out(NX);
    for(int i=0;i<NX*GROUPS;i++){assert(z[i]<=UINT64_MAX-out[i%NX]);out[i%NX]+=z[i];}
    return out;
 }
 void add(U n,const md::End& x){
   auto& sample=pool[count];sample.n=n;auto z=sample.dz;
   fill_n(z,CAP,0);
   U mass=0;
   for(int j=0;j<=md::K;j++){
     auto m=mark[j];int t=m.t;
     if(t>=CAP)continue;
     U aa=md::shift(W(x.a[j])*m.a),bb=md::shift(W(x.a[j])*m.b);
     mass+=aa+bb;
     z[t]+=aa;
     if(t+1<CAP)z[t+1]+=bb;
   }
   if(!mass)return;
   assert(mass<=UINT32_MAX&&weights<UINT64_MAX/CAP-mass);
   weights+=mass;
   if(++count==int(batch))flush();
 }
 void rec(int i,int lim,U n,const md::End& x){
   if(n>lower){
     if(!(seen++%stride))add(n,x);
     if(stop&&seen>=stop)throw int(1);
   }
   for(int j=i;j<lim;j++){
     auto&p=md::primes[j];if(n*p.p>upper)break;
     auto base=md::divideP(x,p);U d=n;
     for(int k=1;k<=md::E&&d*p.p<=upper;k++){
       d*=p.p;
       rec(j+1,lim,d,md::mul(base,p,k));
     }
   }
 }
 void show(bool final=false){
    auto z=collect();long double gain=0.;
    for(int i=0;i<NX;i++)gain+=ldexpl((long double)z[i],-58)*16/77/X[i].x;
    cerr<<"q "<<selprime<<" seen "<<seen<<" done "<<done<<" checked "<<checks<<" gpu "<<tk<<" time "<<timer()<<" gain "<<setprecision(14)<<gain<<setprecision(7)<<" rows/s "<<(done/timer())<<endl;
    if(final){
       ofstream f(output);assert(f);
       f<<NX<<" "<<seen<<" "<<seen<<" "<<md::F<<"\n";
       for(int j=0;j<NX;j++)f<<X[j].x<<" "<<z[j]<<"\n";
       f.close();assert(f);
    }
 }
 void run(){
   md::setup("classical/mid.params");
   md::End pre;pre.a[0]=pre.b[0]=md::F;double start=timer();
   try{
   for(int j=0;j<(int)md::primes.size();j++){
      auto &p=md::primes[j];if(p.p>last)break;
      if(p.p>=first){
        selprime=p.p;
        mark=md::marks(p.p,p.n,p.d,p.p);
        rec(0,j,p.p,pre);
        if(timer()-start>45){show();start=timer();}
      }
      pre=md::mul(pre,p,0);
   }
   }catch(int t){cerr<<"SAMPLE ONLY "<<t<<endl;}
   flush();show(stop==0&&stride==1);
 }
} worker;

int main(int argc,char **argv){
  if(argc<10){cerr<<"gpu273 qlo qhi L R xmax_index newp maxrows verify outfile [stride] [batch]"<<endl;return 1;}
  auto &v=worker;
  v.first=stoi(argv[1]);v.last=stoi(argv[2]);v.lower=stoull(argv[3]);v.upper=stoull(argv[4]);
  v.stop=stoull(argv[7]);v.verify=stoi(argv[8]);v.output=argv[9];
  if(argc>10)v.stride=stoi(argv[10]);int size=argc>11?stoi(argv[11]):32768;
  assert(v.first>=103&&v.last<=5002&&v.first<=v.last&&v.lower<v.upper&&v.stride>0&&size>0);
  if(v.verify){assert(v.stop>0&&v.stop<=32768);size=v.stop;}
  v.setup(stoi(argv[5]),stoi(argv[6]),size);
  v.run();
}

