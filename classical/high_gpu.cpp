// Private host variant for the first-power high-prime rebates.
// The original host and device kernels live in the parent directory.
#define main original_gpu_main
#include "../gpu273.cpp"
#undef main
#include "fast_end.hpp"
#include "high_schedule.hpp"
struct HighGPU:Worker {
 vector<fast_end::Short> shortp;
 U leaves=0;
 void setup_high(int xpow,int cutoff,int buf){
   prepare(2000000,5003);assert(X.size()>=NX);X.resize(NX);
   cap=min(NX,xpow);
   assert(upper<=(UINT64_MAX-1)/X.back().x&&lower>=1000000000ull&&cutoff>=oldp);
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
 void emit(U n,const md::End& a){
#ifdef FAST_ONLY
   if(count+1>=int(batch))count=0;
#endif
   if(!(seen++%stride))add(n,a);
   if(stop&&seen>=stop)throw 1;
 }
 void rec_high(int i,int end,U n,const md::End& a){
   if(n>lower)emit(n,a);
   for(int j=i;j<end;j++){
     auto& p=md::primes[j];U v=n*p.p;
     if(v>upper)return;
     if(v*p.p>upper){
       U peak=fast_end::peak(a);md::End leaf;
       for(;j<end;j++){
         U nn=n*md::primes[j].p;
         if(nn>upper)return;
         if(nn<=lower)continue;
         shortp[j].lower(a,peak,leaf.a);
         emit(nn,leaf);leaves++;
       }
       return;
     }
     auto b=md::divideP(a,p);U r=n;
     for(int k=1;k<=md::E&&r*p.p<=upper;k++){
       r*=p.p;rec_high(j+1,end,r,md::mul(b,p,k));
     }
   }
 }
 void run_high(){
   string name="classical/high32.params";
   md::setup(name);md::extend_schedule(name,last);
   for(auto& p:md::primes)shortp.emplace_back(p);
   md::End a;a.a[0]=a.b[0]=md::F;double begin=timer();
   try {
    for(int i=0;i<int(md::primes.size());i++){
     auto& p=md::primes[i];
     if(p.p>=first&&p.p<=last){
       selprime=p.p;
       mark=md::high_marks(p.p,p.n,p.d);
       rec_high(0,i,p.p,a);
#ifndef FAST_ONLY
       if(timer()-begin>45){show();begin=timer();}
#endif
     }
     a=md::mul(a,p,0);
    }
   }catch(int){cerr<<"SAMPLE ONLY "<<stop<<endl;}
#ifdef FAST_ONLY
   cout<<"high host only "<<seen<<" rate "<<seen/(timer()-begin)<<" lower weight "<<weights<<" leaves "<<leaves<<endl;
#else
   flush();show(stop==0&&stride==1);
   cerr<<"shortcut leaves "<<leaves<<endl;
#endif
 }
};
int main(int argc,char** argv){
 if(argc<10){cerr<<"high_gpu qlo qhi L R xmax_index newp maxrows verify outfile [stride] [batch]"<<endl;return 1;}
 static HighGPU v;
 v.first=stoi(argv[1]);v.last=stoi(argv[2]);v.lower=stoull(argv[3]);v.upper=stoull(argv[4]);
 v.oldp=127;v.stop=stoull(argv[7]);v.verify=stoi(argv[8]);v.output=argv[9];
 if(argc>10)v.stride=stoi(argv[10]);
 int size=argc>11?stoi(argv[11]):32768;
 int cap=stoi(argv[5]),end=stoi(argv[6]);
 assert(v.first>=5003&&v.last<=20000&&v.first<=v.last);
 assert(v.upper<=100000000000ULL&&v.lower>=1000000000ULL&&v.lower<v.upper);
 assert(v.first>10000||v.lower>=4000000000ULL);
 assert(v.stride>0&&size>0&&end>=127&&end<=5002&&cap>0&&cap<=NX);
 if(v.verify){assert(v.stop>0&&v.stop<=32768);size=v.stop;}
#ifdef FAST_ONLY
 v.batch=max(2,size);v.pool.resize(v.batch);
#else
 v.setup_high(cap,end,size);
#endif
 v.run_high();return 0;
}
