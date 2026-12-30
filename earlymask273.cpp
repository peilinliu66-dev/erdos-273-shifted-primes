// Automatic specialization from additive/early_bound.cpp by buildmask273.py
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <iostream>
#include <limits>
#include <vector>
using namespace std;
using u64=uint64_t;
using u128=__uint128_t;
constexpr int pp[]={2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101};
constexpr int th[]={0,0,0,0,0,326,300,267,339,328,301,327,313,339,329,324,319,335,345,352,342,348,352,348,363,371};
constexpr int r0=5,r1=25;
inline bool good(u64 y) {
 for(int j=1;j<25;j++) if(y%pp[j]==0) return y==pp[j];
 u64 x=1,b=2;
 for(u64 v=y-1;v;v>>=1) {
  if(v&1)x=((u128)x*b)%y;
  b=((u128)b*b)%y;
 }
 return x==1;
}

#include <cassert>
#include <fstream>
// Perez notes 7 and 18, rigorous integer implementation. Inputs M, scale NUM, DEN, optional per-q gamma file.
constexpr u64 S=1000000000000000000ULL, GRID=55440;
struct Gamma {u64 n,d;};
struct State {u64 v,div,pre,prob; int parent,prev;short cell;};
struct Level {vector<int> start;int n;};
vector<State> X;
Level L[26];Gamma g[26];
u64 cnt[96],base[96],expden[96],expnum[96];int cellvals[96][5];
u64 fl(u128 a,u64 b){assert(b && a/b<((u128)1<<64));return a/b;}
u64 ce(u128 a,u64 b){return fl(a+b-1,b);}
template<typename H> void weights(int a,int b,int c,int d,int e,H h){
 for(int i=a;i<4;i++)for(int j=b;j<3;j++)for(int k=c;k<2;k++)for(int l=d;l<2;l++)for(int m=e;m<2;m++)
  h(i,j,k,l,m,i*24+j*8+k*4+l*2+m);
}
int arbitrary6(u64 v,int m){
    int e=v%16?1:2*(int((v%32)==0)==(m&1));
    int f=v%9?(m&2?1:2):3*(int((v%27)==0)==((m>>1)&1));
    return e*f;
}
int main(int argc,char **argv){
 u64 M=argc>1?strtoull(argv[1],nullptr,10):1000000000ULL;
 assert(M>=2&&M<=100000000000ULL);
 u64 mul=argc>2?atoi(argv[2]):1,den=argc>3?atoi(argv[3]):1;
 int last=argc>5?atoi(argv[5]):25;
 assert(last>=5&&last<=25);
 for(int i=0;i<=last;i++)g[i]=i<5?Gamma{1,1}:Gamma{1000*mul,(1000-th[i])*den};
 if(argc>4&&string(argv[4])!="-"){
  ifstream fs(argv[4]);for(int i=5;i<=last;i++){fs>>g[i].n>>g[i].d;assert(fs);}
 }
 for(int i=5;i<=last;i++){auto [n,d]=g[i];assert(d&&n>=d&&n<=d*pp[i]&&n<=1000000);}
 weights(0,0,0,0,0,[](int a,int b,int c,int d,int e,int i){
   int ww[]={4,2,1,1},tt[]={6,2,1};cnt[i]=ww[a]*tt[b]*(c?1:4)*(d?1:6)*(e?1:10);
   base[i]=(2<<a)*(b?b==1?3:9:1)*(c?5:1)*(d?7:1)*(e?11:1);
   int dd[]={1,2,3,5},ee[]={2,4,7};
   expnum[i]=dd[a]*ee[b]*(c?9:4)*(d?13:6)*(e?21:10);expden[i]=2*4*6*10;
   int w[]={a,b,c,d,e};copy(w,w+5,cellvals[i]);
 });
 auto t0=chrono::steady_clock::now();
 auto tm=[&](){return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
 X.reserve(M==100000000000ULL?18500000:100000);
 X.push_back({2,S/2,fl((u128)S*16,77*2),fl((u128)S*16,77*2),0,0,0});
 for(int i=0;i<last;i++){
  int p=pp[i],n=X.size();L[i].n=n;auto [a,b]=g[i];
  vector<int> idx(n);for(int j=0;j<n;j++)idx[j]=j;
  for(u64 power=1;power<=M/p;){
   power*=p;int prev=X.size();L[i].start.push_back(prev);
   for(int j=0;j<n;j++){
    if(X[j].v>M/power)continue;
    auto x=X[j];u64 v=x.v*power;
    short cell=x.cell+(i==0?min((int)L[i].start.size(),3)*24:i==1?min((int)L[i].start.size(),2)*8:i<5?1<<(4-i):0);
    u64 u=i<5?S/v:fl((u128)x.div*a,b*power);
    u64 r=i<5?fl((u128)S*16,77*v):fl((u128)x.prob*a,b*power);
    u64 w=i<5?r:fl((u128)r*(p-1),p);
    X.push_back({v,u,r,w,j,idx[j],cell});idx[j]=X.size()-1;
   }
   if((int)X.size()==prev)break;
  }
  if(i>=5)for(int j=0;j<n;j++)X[j].prob=fl((u128)X[j].prob*(p*b-a),p*b);
  L[i].start.push_back(X.size());
 }
 L[last].n=X.size();cerr<<"states "<<X.size()<<" tt "<<tm()<<"\n";
 vector<u64> z(X.size());vector<int> loc(X.size()),mapx(X.size());
 u64 sum[4][96]={},all=0,Rprod=S;
 for(int i=5;i<=last;i++){
  int q=pp[i],n=L[i].n;auto [a,b]=g[i];
  vector<u64> powers;for(u64 k=q;;k*=q){powers.push_back(k);if(k>=1000000)break;}
  u64 Q=powers.back();
  u128 rem[96][4]={},discount[4][96]={};
  for(int j=0;j<n;j++){
   auto &x=X[j];u64 w=0;
   for(auto power:powers)if(good(x.v*power+1))w+=Q/power;
   z[j]=w;rem[x.cell][(x.v%32==0)+2*(x.v%27==0)]+=(u128)x.div*((Q-1)/(q-1)-w);
  }
  for(int t=i-1;t>=0;t--){
   auto &l=L[t];fill(loc.begin(),loc.begin()+l.n,-1);
   for(int v=l.n;v<L[t+1].n;v++){loc[v]=X[v].prev;z[v]+=z[loc[v]];}
   for(int u=t+1;u<i;u++){
    auto &h=L[u];
    for(size_t k=0;k+1<h.start.size();k++){
     int left=h.start[k],right=h.start[k+1];
     for(int v=left;v<right;v++)mapx[X[v].parent]=v;
     for(int v=left;v<right;v++){
      int old=loc[X[v].parent];
      loc[v]=(old<0?-1:mapx[old]);
      if(old>=0)z[v]+=z[loc[v]];
     }
    }
   }
  }
  for(int j=0;j<n;j++){
   auto &x=X[j];u64 w=min(a*z[j],(a-b)*Q);
   if(j>=L[5].n)w-=min(a*z[x.prev],(a-b)*Q);
   for(int k=0;k<4;k++)discount[k][x.cell]+=(u128)x.pre*w*arbitrary6(x.v,k);
  }
  for(int mask=0;mask<4;mask++){
  int portion=mask<2?2:1;
  u128 sub[96]={};
  for(int c=0;c<96;c++){
   int *rr=cellvals[c];
   weights(rr[0],rr[1],rr[2],rr[3],rr[4],[&](int,int,int,int,int,int k){
    u128 pool=rem[c][0];
      if(mask&1)pool+=rem[c][1]*2;
      if(mask&2)pool+=rem[c][2]*3;
      if(mask==3)pool+=rem[c][3]*6;
      sub[k]+=pool*(cnt[k]*base[c])*portion/GRID;
   });
  }
  u64 st=0;
  for(int c=0;c<96;c++){
   u64 num=expnum[c];
   if(cellvals[c][0]==3)num=num/5*(mask&1?6:4);
   if(cellvals[c][1]==2)num=num/7*(mask&2?9:6);
   u64 full=ce((u128)Rprod*cnt[c]*num*a*portion,6*GRID*expden[c]*b*(q-1));
   u64 deduction=fl(sub[c]*a+discount[mask][c],6*Q*b);
   assert(full>=deduction);sum[mask][c]+=full-deduction;st+=full-deduction;
  }
  all+=st;}
  Rprod=ce((u128)Rprod*(b*(q-1)+a),b*(q-1));
  cerr.precision(12);cerr<<q<<" "<<0/(double)S<<" "<<all/(double)S<<" tt "<<tm()<<"\n";
 }
 cout<<S<<' '<<M<<' '<<last+1<<' '<<pp[last]<<" 0\n";
 for(int mask=0;mask<4;mask++)for(int c=0;c<96;c++){
  auto* x=cellvals[c];cout<<x[0]+1<<' '<<x[1]<<' '<<x[2]<<' '<<x[3]<<' '<<x[4]<<' '<<sum[mask][c]<<" 0\n";
 }
}
