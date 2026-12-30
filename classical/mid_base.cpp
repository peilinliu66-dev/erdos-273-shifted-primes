// Independent first-pass estimate for 103<=q<5003.
// Lower angular full weights, minus lower near weights, plus a full reserve.
// Only cross-stage input is gamma_p through p=5002.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <cmath>
#include <string>
#include <vector>
#include <stdexcept>
using namespace std;
using U=uint64_t;using W=__uint128_t;
constexpr int K=23,E=13,MW=1155,G=480,Q=5002,J=1602;
constexpr U F=U(1)<<58;
using Vec=array<U,K+1>;
struct End{Vec a{},b{};};
struct PData{
 int p,n,d;
 U coeff[E+1][5]={}; // floor of conditional rank probability after forcing p^e
 U high[E+1][5]={};
};
struct Term{int t;U a,b;};
using Mark=array<Term,K+1>;
static vector<PData> primes;
static int pos[MW],res[G];
static U val[G][J],powers[G][J],tmp[G][K+1],dp[G][K+1];
static U mean=F,total=0,ret=0,seen=0;
static U cutoff;
inline void ck(bool x){if(!x)throw runtime_error("arithmetic failure");}
inline U ceildiv(W v,U d){return (v+d-1)/d;}
inline U shift(W x){return U(x>>58);}
inline U shiftup(W x){return U((x+F-1)>>58);}
inline void inc(U& v,U x){if(__builtin_add_overflow(v,x,&v))throw overflow_error("mass");}
void setup(const string& file){
 vector<array<int,3>> s;int p,n,d;ifstream in(file);while(in>>p>>n>>d)s.push_back({p,n,d});
 ck(!s.empty());
 int g=0;for(int r=1;r<MW;r++)if(gcd(r,MW)==1){pos[r]=g;res[g++]=r;}
 ck(g==G);
 for(int p=13;p<=Q;p+=2){
  bool ok=true;for(int j=2;j*j<=p;j++)if(p%j==0){ok=false;break;}if(!ok)continue;
  auto it=s.rbegin();while((*it)[0]>p)++it;
  int n=(*it)[1],d=(*it)[2];
  ck(n>=d&&n<=2*d&&n<=2000&&p*d>n);
  auto& x=primes.emplace_back(PData{p,n,d});
  x.coeff[0][0]=W(F)*(p*d-n)/(p*d);x.high[0][0]=x.coeff[0][0]+1;
  W u=W(F)*n*(p-1),v=W(d)*p;
  for(int e=1;e<=E;e++){
   if(v<=u)v*=p;
   int a=e+1,k=0;while((2<<k)<=a)k++;
   for(int b=0;b<=1;b++){
    int wt=b?2*a-(2<<k):(2<<k)-a;
    U floorv=v<=u?U(u*wt/(v*a)):0;
    for(int t=0;t<=e;t++){
     x.coeff[t][k+b]+=floorv;x.high[t][k+b]+=floorv+(wt>0);
    }
   }
  }
 }
 dp[pos[1]][0]=F;
}
End mul(const End& x,const PData& p,int forced){
 End out;
 for(int k=0;k<=K;k++){
  W l=0,h=0;
  for(int j=0;j<=min(k,4);j++){
   l+=W(x.a[k-j])*p.coeff[forced][j];
   h+=W(x.b[k-j])*p.high[forced][j];
  }
  out.a[k]=shift(l);out.b[k]=shiftup(h);
 }
 return out;
}
End divideP(const End& x,const PData& p){
 End z;
 for(int k=0;k<=K;k++){
  W l=0,h=0;
  for(int j=1;j<=min(k,4);j++){
   l+=W(z.a[k-j])*p.coeff[0][j];
   h+=W(z.b[k-j])*p.high[0][j];
  }
  W X=W(x.a[k])*F,Y=W(x.b[k])*F;
  ck(l<=Y);
  z.a[k]=X>h?U((X-h)/p.high[0][0]):0;
  z.b[k]=ceildiv(Y-l,p.coeff[0][0]);
  ck(z.b[k]>=z.a[k]);
 }
 return z;
}
void angular(const PData& pd){
 int p=pd.p,n=pd.n,d=pd.d;
 mean=ceildiv(W(mean)*(d*(p-1)+n),U(d)*(p-1));
 U z=pd.coeff[0][0];
 for(int i=0;i<G;i++)for(int j=0;j<=K;j++)tmp[i][j]=shift(W(dp[i][j])*z);
 int idx[E+1][G];for(int i=0;i<G;i++)idx[0][i]=i;
 W num=W(F)*n*(p-1),den=W(d)*p;
 for(int e=1;e<=E;e++){
  den*=p;if(den>num)break;
  for(int i=0;i<G;i++)idx[e][i]=pos[(res[idx[e-1][i]]*p)%MW];
  int a=e+1,k=0;while((2<<k)<=a)k++;
  for(int b=0;b<=1;b++){
   int wt=b?2*a-(2<<k):(2<<k)-a;
   U c=U(num*wt/(den*a));if(!c)continue;
   for(int i=0;i<G;i++)for(int j=k+b;j<=K;j++){
    U f=shift(W(c)*dp[i][j-k-b]);if(f)for(int t=0;t<=e;t++)inc(tmp[idx[t][i]][j],f);
   }
  }
 }
 for(int i=0;i<G;i++)copy_n(tmp[i],K+1,dp[i]);
}
inline Mark marks(int q,int n,int d,U qa){
 Mark m;
 for(int k=0;k<=K;k++){
  U den=U(n)<<k, h=U(n-d)*(q-1),w=U(W(F)*n/(U(d)*qa));
  int t=h/den;U r=h%den;ck(t+1<J);
  m[k]={t,U(W(w)*(den-r)/den),U(W(w)*r/den)};
 }
 return m;
}
void full(int q,int n,int d){
 inc(total,ceildiv(W(mean)*n,U(d)*(q-1)));
 int iota=1;
 for(U qa=q;qa<=1000000000000000ULL;){
  iota=iota*q%MW;
  auto m=marks(q,n,d,qa);
  for(int i=0;i<G;i++){
   auto& a=qa==U(q)?val[pos[iota*res[i]%MW]]:powers[pos[iota*res[i]%MW]];
   for(int k=0;k<=K;k++){
    U x=shift(W(dp[i][k])*m[k].a),y=shift(W(dp[i][k])*m[k].b);
    inc(a[m[k].t],x);inc(a[m[k].t+1],y);
    inc(ret,x+y);
   }
  }
  if(qa>1000000000000000ULL/q)break;
  qa*=q;
 }
}
U cut[G][J];
void near_terms(int i,int stop,U n,const End& x,const Mark& h){
 auto& row=cut[pos[n%MW]];seen++;
 for(int j=0;j<=K;j++){
  if(!x.a[j])continue;
  inc(row[h[j].t],shift(W(x.a[j])*h[j].a));
  inc(row[h[j].t+1],shift(W(x.a[j])*h[j].b));
 }
 for(int r=i;r<stop;r++){
  const auto& p=primes[r];if(n*p.p>cutoff)break;
  End z=divideP(x,p);
  U y=n;
  for(int t=1;t<=E&&y*p.p<=cutoff;t++){
   y*=p.p;End w=mul(z,p,t);
   near_terms(r+1,stop,y,w,h);
  }
 }
}
#ifndef MID_LIBRARY
int main(int argc,char**argv){
 if(argc!=4){cerr<<"mid_base schedule.params cutoff output"<<endl;return 1;}
 cutoff=stoull(argv[2]);ck(cutoff<=100000000000000ULL);
 setup(argv[1]);
 End prefix;prefix.a[0]=prefix.b[0]=F;
 for(int j=0;j<int(primes.size());j++){
  auto& p=primes[j];
  if(p.p>=103){
   full(p.p,p.n,p.d);
   if(U(p.p)<=cutoff)near_terms(0,j,p.p,prefix,marks(p.p,p.n,p.d,p.p));
  }
  prefix=mul(prefix,p,0);angular(p);
 }
 ck(total>=ret);
 ofstream f(argv[3],ios::binary);
 U hd[6]={F,G,J,total,ret,seen};
 f.write((const char*)hd,sizeof hd);
 f.write((const char*)val,sizeof val);
 f.write((const char*)cut,sizeof cut);
 f.write((const char*)powers,sizeof powers);
 ck(bool(f));
 cout<<"count "<<seen<<" residual unit "<<total-ret<<" scaled "<<double(total-ret)/F<<endl;
}

#endif
