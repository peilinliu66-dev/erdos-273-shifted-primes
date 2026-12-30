// Exact lower angular weights on W=1155. No floating-point arithmetic.
#include "near_fft.hpp"
using namespace late;
using J=__uint128_t;
constexpr U F=U(1)<<58;
constexpr int G=480;
static int pos[H],res[G];
static array<array<U,G>,K+1> dp,nxt;
static void inc(U& a,U b){
 if(__builtin_add_overflow(a,b,&a))throw overflow_error("mass");
}
static void advance(int p,int n,int d){
 check(0<d&&d<=n&&n<=2*d&&n<=10000&&p>=13&&p<=10000000);
 U z=U(J(F)*(d*U(p)-n)/(d*U(p)));
 for(int k=0;k<=K;k++)for(int j=0;j<G;j++)nxt[k][j]=J(z)*dp[k][j]>>58;
 int perm[E+1][G];
 for(int j=0;j<G;j++)perm[0][j]=j;
 J num=J(F)*n*(p-1),den=J(d)*p;
 for(int e=1;e<=E;e++){
  den*=p;
  if(num<den)break;
  for(int j=0;j<G;j++)perm[e][j]=pos[(U(res[perm[e-1][j]])*p)%H];
  int a=e+1,k=0;while((2<<k)<=a)k++;
  for(int b=0;b<=1;b++){
   int wt=b?2*a-(2<<k):(2<<k)-a;
   U c=U(num*wt/(den*a));if(!c)continue;
   for(int t=k+b;t<=K;t++)for(int j=0;j<G;j++){
    U x=U(J(c)*dp[t-k-b][j]>>58);
    if(x)for(int h=0;h<=e;h++)inc(nxt[t][perm[h][j]],x);
   }
  }
 }
 dp.swap(nxt);
}
static U scale_weight(I v){return U((v<<34)/(T>>24));}
int main(int argc,char** argv){
 if(argc!=4)return 1;
 ifstream input(argv[1]),params(argv[2]);ofstream out(argv[3],ios::binary);
 vector<array<int,3>> schedule;
 int a,b,c;
 while(params>>a>>b>>c)schedule.push_back({a,b,c});
 check(!schedule.empty());
 int nr=0;for(int r=1;r<H;r++)if(gcd(r,H)==1){pos[r]=nr;res[nr++]=r;}
 check(nr==G);dp[0][pos[1]]=F;
 auto add=[&](int p){
  for(auto j=schedule.rbegin();j!=schedule.rend();j++)if((*j)[0]<=p){advance(p,(*j)[1],(*j)[2]);return;}
  throw runtime_error("no schedule");
 };
 for(int p=13;p<5003;p+=2){
  bool ok=true;for(int j=2;j*j<=p;j++)if(p%j==0){ok=false;break;}
  if(ok)add(p);
 }
 int k,e,A,M,L;input>>k>>e>>A>>M>>L;check(k==K&&e==E&&M>0&&L>0);
 string line;getline(input,line);for(int j=0;j<A+2;j++)getline(input,line);
 vector<U> gross(size_t(G)*L);
 for(int band=0;band<M;band++){
  int N;input>>N;readI(input);
  array<U,G> W0{},W1{};
  for(int j=0;j<N;j++){
   int p;input>>p;add(p);
   inc(W0[pos[p%H]],scale_weight(readI(input)));
   inc(W1[pos[p%H]],scale_weight(readI(input)));
  }
  for(int t=0;t<=K;t++){
   int i;U al,be,d;input>>i>>al>>be>>d;
   check(i>=0&&i+1<L&&al<=d&&be<=d&&d>0);
   for(int r=0;r<G;r++){
    U l=(J(W0[r])*al+J(W1[r])*be)/d;
    U h=(J(W0[r])*(d-al)+J(W1[r])*(d-be))/d;
    if(!l&&!h)continue;
    for(int s=0;s<G;s++)if(dp[t][s]){
     int index=pos[res[r]*res[s]%H]*L+i;
     inc(gross[index],J(dp[t][s])*l>>58);
     inc(gross[index+1],J(dp[t][s])*h>>58);
    }
   }
  }
 }
 check(bool(input));
 out.write((const char*)gross.data(),gross.size()*sizeof(U));check(bool(out));
}
