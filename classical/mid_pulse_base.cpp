// Explicit finite boundary events for the full W=1155 charge.
#define MID_LIBRARY
#include "mid_base.cpp"
using SVec=array<int64_t,K+1>;
vector<array<SVec,G>> impulses;
vector<End> prefix;
vector<U> qvalue,qlimit;
int start_index;
U entered=0,deleted=0;
array<pair<int,int>,20> factors;
void register_bound(int depth,U d,int qidx,bool entering){
 End y=prefix[qidx];
 for(int i=0;i<depth;i++){
  auto [p,e]=factors[i];
  y=mul(divideP(y,primes[p]),primes[p],e);
 }
 auto& pulse=impulses[qidx][pos[d%MW]];
 for(int k=0;k<=K;k++){
  auto t=entering?int64_t(y.a[k]):-int64_t(y.b[k]);
  ck(!__builtin_add_overflow(pulse[k],t,&pulse[k]));
 }
 if(entering)entered++;else deleted++;
}
void list_d(int first,U d,int depth){
 int j=max(first,start_index);
 if(j>=int(primes.size())||d>qlimit[j])return;
 register_bound(depth,d,j,true);
 int z=upper_bound(qlimit.begin()+j,qlimit.end(),d,greater<U>())-qlimit.begin();
 if(z<int(primes.size()))register_bound(depth,d,z,false);
 seen+=z-j;
 for(int i=first;i<z-1;i++){
  U prod=d;
  for(int h=1;h<=E;h++){
   prod*=primes[i].p;
   if(prod>qlimit[max(start_index,i+1)])break;
   ck(depth<int(factors.size()));
   factors[depth]={i,h};
   list_d(i+1,prod,depth+1);
  }
 }
}
int main(int argc,char**argv){
 if(argc!=4&&argc!=6)return 1;
 cutoff=stoull(argv[2]);ck(cutoff<=1000000000000ULL);
 int breakq=argc==6?stoi(argv[4]):0;
 U extra=argc==6?stoull(argv[5]):cutoff;ck(extra>=cutoff&&extra<=1000000000000ULL);
 setup(argv[1]);
 End base;base.a[0]=base.b[0]=F;
 for(auto& p:primes){
  qvalue.push_back(p.p);prefix.push_back(base);base=mul(base,p,0);
  qlimit.push_back((p.p<=breakq?extra:cutoff)/p.p);
 }
 start_index=lower_bound(qvalue.begin(),qvalue.end(),103)-qvalue.begin();
 impulses.resize(primes.size());list_d(0,1,0);
 cout<<"products "<<seen<<" inserted "<<entered<<" deleted "<<deleted<<endl;
 array<Vec,G> current{};
 for(int j=0;j<int(primes.size());j++){
  auto& p=primes[j];
  if(j>=start_index){
   full(p.p,p.n,p.d);
   auto h=marks(p.p,p.n,p.d,p.p);
   for(int i=0;i<G;i++){
    auto& x=current[i];
    auto& pulse=impulses[j][i];
    auto& row=cut[pos[(p.p*res[i])%MW]];
    for(int k=0;k<=K;k++){
     __int128 z=__int128(x[k])+pulse[k];
     x[k]=z<0?0:U(z);
     inc(row[h[k].t],shift(W(x[k])*h[k].a));
     inc(row[h[k].t+1],shift(W(x[k])*h[k].b));
    }
    for(int k=K;k>=0;k--){
     W v=0;for(int r=0;r<=min(k,4);r++)v+=W(x[k-r])*p.coeff[0][r];
     x[k]=shift(v);
    }
   }
  }
  angular(p);
 }
 ck(total>=ret);
 ofstream f(argv[3],ios::binary);U hd[6]={F,G,J,total,ret,seen};
 f.write((const char*)hd,sizeof hd);
 f.write((const char*)val,sizeof val);
 f.write((const char*)cut,sizeof cut);
 f.write((const char*)powers,sizeof powers);
 ck(bool(f));
 cout<<"reserve on total mass "<<double(total-ret)/F<<endl;
}
