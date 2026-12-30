// Independent high direct coupons on the unaugmented prefix T_{<q}.
#define MID_COUPON_LIBRARY
#include "mid_coupon.cpp"
#undef MID_COUPON_LIBRARY
#include "high_schedule.hpp"
struct Higher:Coupon{
 void go(const string& param,const string& save){
   md::setup(param);md::extend_schedule(param,qb);
   prepare(N==2048?1108800:19200,5003);assert(X.size()==N);
   for(auto a:X)kmax=max(kmax,a.cnt);
   assert(kmax<H&&kmax<256);
   wheel(pmax);assert(BLOCKS==N/64);terms=0;
   while(terms<int(screens.size())&&screens[terms].p<=127)terms++;
   assert(terms==30&&lo>=5002&&hi<=100000000000ULL&&lo<hi);
   memset(ct,0,sizeof ct);
   md::End base;base.a[0]=base.b[0]=md::F;double stamp=clock();
   auto report=[&](){
    double elapsed=(clock()-stamp)/CLOCKS_PER_SEC;
    long double val=0;
    for(int j=0;j<N;j++)val+=((long double)gain[j])/md::F*16/77/X[j].x;
    cout<<"rows "<<rows<<"/"<<seen<<" ntest "<<ntest<<" cpu "<<elapsed<<" rows/s "<<rows/elapsed<<endl;
    cout<<setprecision(14)<<"gain "<<val<<" times stride "<<val*stride<<" largest cumulative "<<double(limit)/md::F<<endl;
   };
   int point=10000;
   for(int i=0;i<int(md::primes.size());i++){
     auto& p=md::primes[i];if(p.p>qb)break;
     if(p.p>=qa){
       pay=md::high_marks(p.p,p.n,p.d);
       rec(0,i,p.p,base);
       if(p.p>point){cout<<"q "<<p.p<<" ";report();point*=2;}
     }
     base=md::mul(base,p,0);
   }
   finish();report();
   ofstream f(save);f<<N<<" "<<seen<<" "<<rows<<" "<<md::F<<"\n";
   for(int j=0;j<N;j++)f<<X[j].x<<" "<<gain[j]<<"\n";
   assert(f);
 }
};
int main(int argc,char**argv){
 if(argc<10){cerr<<"high_coupon params q_first q_last lo hi pmax fermat_cut stride file [verify]"<<endl;return 1;}
 Higher s;s.qa=stoi(argv[2]);s.qb=stoi(argv[3]);
 s.lo=stoull(argv[4]);s.hi=stoull(argv[5]);
 s.pmax=stoi(argv[6]);s.fer=stoi(argv[7]);s.stride=stoull(argv[8]);s.verify=argc>10?stoi(argv[10]):0;
 assert(s.qa>=5003&&s.qb<=400000&&s.qa<=s.qb&&s.pmax>=127&&s.pmax<=5002&&s.stride>0);
 assert(s.hi>=U(s.qb));
 s.go(argv[1],argv[9]);
}
