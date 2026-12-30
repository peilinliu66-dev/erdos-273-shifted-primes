// Conditional linear mass for even divisors, prime powers charged separately.
#define FLAT_BANK
#include "ledger273.cpp"
#undef main
u64 hi,lo;
int qidx;
struct Buck{u128 pre=0,raw=0,drop=0;};
Buck cell[160];
u64 seen[2];
u64 low[5]={5,3,1,1,1};
int jump[5]={32,8,4,2,1};
void rec(int i,u64 d,u64 mass,int c){
   if(!mass)return;
   if(i==qidx){
      int q=pp[i];
      if(d<=lo){cell[c].pre+=mass;++seen[0];return;}
      ++seen[1];
      cell[c].raw+=mass;
      assert(d<UINT64_MAX/q);
      if(!good(q*d+1))cell[c].drop+=mass;
      return;
   }
   int p=pp[i];
   rec(i+1,d,mass,c);
   int e=!i;
   while(d<=hi/p){
       d*=p;++e;
       if(i<5){
           if(e<=low[i])c+=jump[i];else mass/=p;
       }else if(e==1)mass=fl(u128(mass)*1000,(1000-th[i])*p);
       else mass/=p;
       if(!mass)break;
       rec(i+1,d,mass,c);
   }
}
int main(int argc,char**argv){
    lo=100000000000ull;hi=stoull(argv[1]);assert(hi>=lo&&hi<=10000000000000000ull);
    for(qidx=5;qidx<=25;qidx++){
        seen[0]=seen[1]=0;
        for(auto&x:cell)x=Buck{};
        rec(0,2,S,0);
        cerr<<pp[qidx]<<" "<<seen[0]<<" "<<seen[1]<<endl;
        ofstream f(string(argv[2])+to_string(pp[qidx])+".lin");assert(f);
        for(auto &x:cell)f<<number(x.pre)<<" "<<number(x.raw)<<" "<<number(x.drop)<<"\n";
        f.close();assert(f);
    }
    return 0;
}
