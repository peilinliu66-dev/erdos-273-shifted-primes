// Extra W-to-direct savings on higher powers q^a*d in (10^11,10^12].
#define MID_COUPON_LIBRARY
#include "mid_coupon.cpp"
#undef MID_COUPON_LIBRARY
struct Powers:Coupon{
 void apply(const string& param,const string& save){
  qa=103;qb=5002;lo=100000000000ULL;hi=1000000000000ULL;
  pmax=443;fer=19200;stride=1;verify=32;
  md::setup(param);load();memset(ct,0,sizeof ct);
  terms=4;assert(screens[terms-1].p==11&&screens[terms].p==13);
  double stamp=clock();
  md::End base;base.a[0]=base.b[0]=md::F;
  for(int i=0;i<int(md::primes.size());i++){
   auto& p=md::primes[i];int q=p.p;
   if(q>=qa&&q<=qb){
    for(U z=U(q)*q;z<=hi;z*=q){
     pay=md::marks(q,p.n,p.d,z);
     rec(0,i,z,base);
     if(z>hi/q)break;
    }
    if(++stored%100==0)cout<<"q "<<q<<" rows "<<rows<<" clock "<<(clock()-stamp)/CLOCKS_PER_SEC<<endl;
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
  cout<<setprecision(15)<<"gain "<<val<<" largest cumulative "<<double(limit)/md::F<<endl;
 }
};
int main(int argc,char**argv){
 if(argc!=3)return 2;
 Powers s;s.apply(argv[1],argv[2]);
}
