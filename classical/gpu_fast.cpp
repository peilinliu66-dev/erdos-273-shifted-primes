// CPU leaf shortcut for ../gpu273.cpp. Same kernels and output format.
// Run from the parent directory, as for the original binary.
#define main original_gpu_main
#include "../gpu273.cpp"
#undef main
#include "fast_end.hpp"

struct FastGPU {
 int lowerTau=1,upperTau=4096;
 static constexpr U CEIL=100000000000001ULL;
 U minprod[670][513]{};
 void compute(){
   for(int i=int(md::primes.size());i>=0;i--){
     minprod[i][1]=1;
     for(int t=2;t<=lowerTau;t++){
       U v=CEIL;
       if(i<int(md::primes.size())){
         U p=md::primes[i].p,n=1;
         for(int e=1;n<=(CEIL-1)/p;e++){
           n*=p;U r=minprod[i+1][(t+e)/(e+1)];
           if(r<=v/n)v=n*r;
         }
       }
       minprod[i][t]=v;
     }
   }
 }
 inline bool good(int i,U n,int tau){
   return tau<=upperTau && n<=w.upper/minprod[i][(lowerTau+tau-1)/tau];
 }
 Worker& w;
 vector<fast_end::Short> tab;
 U leaves=0;
 explicit FastGPU(Worker& s):w(s){}
 inline void emit(U n,const md::End& x){
#ifdef FAST_ONLY
   if(w.count+1>=int(w.batch))w.count=0;
#endif
   if(!(w.seen++%w.stride))w.add(n,x);
   if(w.stop&&w.seen>=w.stop)throw 1;
 }
 void rec(int first,int lim,U n,int tau,const md::End& x){
   if(n>w.lower&&tau>=lowerTau)emit(n,x);
   for(int j=first;j<lim;j++){
     auto& p=md::primes[j];
     U v=n*p.p;
     if(v>w.upper||tau*2>upperTau)return;
     if(lowerTau>tau*2&&!good(j,n,tau))return;
     if(v*p.p>w.upper){
       if(2*tau<lowerTau)return;
       U peak=fast_end::peak(x);
       md::End leaf;
       for(;j<lim;j++){
         U nn=n*md::primes[j].p;
         if(nn>w.upper)return;
         if(nn<=w.lower)continue;
         tab[j].lower(x,peak,leaf.a);
         emit(nn,leaf);leaves++;
       }
       return;
     }
     auto base=md::divideP(x,p);U r=n;
     for(int k=1;k<=md::E&&r*p.p<=w.upper;k++){
       r*=p.p;
       int c=tau*(k+1);
       if(c>upperTau)break;
       if(c<lowerTau&&!good(j+1,r,c))continue;
       rec(j+1,lim,r,c,md::mul(base,p,k));
     }
   }
 }
 void run(){
   md::setup("classical/mid.params");
   for(auto& p:md::primes)tab.emplace_back(p);
   compute();
   md::End pre;pre.a[0]=pre.b[0]=md::F;
   double start=timer();
   try{
    for(int j=0;j<int(md::primes.size());j++){
      auto& p=md::primes[j];if(p.p>w.last)break;
      if(p.p>=w.first){
        w.selprime=p.p;w.mark=md::marks(p.p,p.n,p.d,p.p);
        rec(0,j,p.p,1,pre);
#ifndef FAST_ONLY
        if(timer()-start>45){w.show();start=timer();}
#endif
      }
      pre=md::mul(pre,p,0);
    }
   }catch(int){cerr<<"SAMPLE ONLY "<<w.stop<<endl;}
#ifndef FAST_ONLY
   w.flush();w.show(w.stop==0&&w.stride==1);
#else
   double elapsed=timer()-start;
   cout<<"host only "<<w.seen<<" cpu rows/s "<<w.seen/elapsed<<" mass "<<w.weights<<" elapsed "<<elapsed<<endl;
#endif
   cerr<<"shortcut leaves "<<leaves<<endl;
 }
};
int main(int argc,char**argv){
 if(argc<10){
   cerr<<"gpu_fast qlo qhi L R xmax_index newp maxrows verify outfile [stride] [batch] [oldp] [tau_min] [tau_max]"<<endl;
   return 1;
 }
 auto& v=worker;
 v.first=stoi(argv[1]);v.last=stoi(argv[2]);v.lower=stoull(argv[3]);v.upper=stoull(argv[4]);
 v.stop=stoull(argv[7]);v.verify=stoi(argv[8]);v.output=argv[9];
 if(argc>10)v.stride=stoi(argv[10]);
 int size=argc>11?stoi(argv[11]):32768;
 if(argc>12)v.oldp=stoi(argv[12]);
 assert(v.first>=103&&v.last<=5002&&v.first<=v.last&&v.lower<v.upper);
 assert(v.upper<=100000000000000ULL&&v.stride>0&&size>0&&(v.oldp==97||v.oldp==151));
 if(v.verify){assert(v.stop>0&&v.stop<=32768);size=v.stop;}
#ifdef FAST_ONLY
 v.batch=max(2,size);v.pool.resize(v.batch);
#else
 v.setup(stoi(argv[5]),stoi(argv[6]),size);
#endif
 static FastGPU t(v);
 if(argc>13)t.lowerTau=stoi(argv[13]);if(argc>14)t.upperTau=stoi(argv[14]);
 assert(t.lowerTau>=1&&t.lowerTau<=512&&t.lowerTau<=t.upperTau&&t.upperTau<=4096);
 t.run();return 0;
}
