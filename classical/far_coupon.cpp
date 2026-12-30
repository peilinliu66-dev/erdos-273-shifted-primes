// Additional disjoint coupons above 1e13. q<=359 from 97 and q>=367 from 151.
#define FAR_COUPON
#define MID_COUPON_LIBRARY
#include "mid_coupon.cpp"
constexpr int CAP=512;
U minprod[670][CAP+1];
void minima(){
 for(int i=int(md::primes.size());i>=0;i--){
  minprod[i][1]=1;
  for(int j=2;j<=CAP;j++){
   U v=1000000000000001ULL;
   if(i<int(md::primes.size())){
    U p=md::primes[i].p,x=1;
    for(int e=1;x<=1000000000000000ULL/p;e++){
     x*=p;U w=minprod[i+1][(j+e)/(e+1)];
     if(w<=v/x)v=x*w;
    }
   }
   minprod[i][j]=v;
  }
 }
}
struct Subset:Coupon{
 int cutoff=64;
 inline bool good(int i,U n,int tau)const{return n<=hi/minprod[i][(cutoff+tau-1)/tau];}
 void search(int first,int last,U n,int tau,const md::End& a){
  if(n>lo&&tau>=cutoff){
   seen++;
   if(stride==1||rng()%stride==0){rows++;add(n,a);}
  }
  for(int i=first;i<last;i++){
   auto& p=md::primes[i];
   if(!good(i,n,tau))return;
   U r=n;
   if(r>hi/(U(p.p)*p.p)){
    if(r*p.p<=lo)continue;
    if(stride>1){
     seen++;
     if(rng()%stride==0){rows++;add(r*p.p,md::mul(md::divideP(a,p),p,1));}
     continue;
    }
   }
   auto b=md::divideP(a,p);
   for(int e=1;e<=md::E&&r<=hi/p.p;e++){
    r*=p.p;int c=tau*(e+1);
    if(!good(i+1,r,c))continue;
    auto h=md::mul(b,p,e);
    search(i+1,last,r,c,h);
   }
  }
 }
 void go(const string& param,const string& save){
  md::setup(param);load();minima();memset(ct,0,sizeof ct);
  double stamp=clock();
  md::End base;base.a[0]=base.b[0]=md::F;
  auto print=[&](){
   long double val=0;for(int j=0;j<N;j++)val+=((long double)gain[j])/md::F*16/77/X[j].x;
   double elapsed=(clock()-stamp)/CLOCKS_PER_SEC;
   cout<<"rows "<<rows<<"/"<<seen<<" ntest "<<ntest<<" clock "<<elapsed<<" rows/s "<<rows/elapsed<<" gain "<<setprecision(12)<<val<<" *stride "<<val*stride<<endl;
  };
  for(int i=0;i<int(md::primes.size());i++){
   auto& p=md::primes[i];if(p.p>qb)break;
   if(p.p>=qa){
    pay=md::marks(p.p,p.n,p.d,p.p);
    search(0,i,p.p,1,base);
    if(++stored%10==0){cout<<"q "<<p.p<<" ";print();}
   }
   base=md::mul(base,p,0);
  }
  finish();print();
  ofstream f(save);f<<N<<" "<<seen<<" "<<rows<<" "<<md::F<<"\n";
  for(int j=0;j<N;j++)f<<X[j].x<<" "<<gain[j]<<"\n";
  assert(f);
 }
};
int main(int argc,char**argv){
 if(argc<11){
  cerr<<"far_coupon params q_first q_last lo hi pmax fermat_cut stride file tau_min [verify]"<<endl;return 1;
 }
 Subset s;s.qa=stoi(argv[2]);s.qb=stoi(argv[3]);s.lo=stoull(argv[4]);s.hi=stoull(argv[5]);
 s.pmax=stoi(argv[6]);s.fer=stoi(argv[7]);s.stride=stoull(argv[8]);s.cutoff=stoi(argv[10]);s.verify=argc>11?stoi(argv[11]):0;
 assert(s.qa>=103&&s.qa<=s.qb&&s.qb<=5002&&s.pmax>=151&&s.pmax<=5002&&s.stride>0&&s.cutoff>=1&&s.cutoff<=CAP);
 s.go(argv[1],argv[9]);
}
