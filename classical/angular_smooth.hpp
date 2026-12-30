// Independent large-prime sieve with one matrix for each single or paired trial.
#include "angular_fft.hpp"
#include <cstdio>
#include <tuple>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace late;
constexpr int NB=8;
struct Measure{
 double M=0,L=0,J=0,A=0,Y=0,B=0,Q=0,Z=0,U=0,V=0;
 Measure& operator+=(const Measure& a){
  M+=a.M;L+=a.L;J+=a.J;A+=a.A;Y+=a.Y;B+=a.B;Q+=a.Q;Z+=a.Z;U+=a.U;V+=a.V;return *this;
 }
};
struct Record{int x,u,v;};
struct Smooth{
 int lq,lb,n,nq,G;
 vector<int> x,D;
 Group W,g;
 vector<pair<int,int>> edges;
 vector<int> wres,gres;
 vector<vector<int>> y,m;
 vector<vector<unsigned char>> wc,gc;
 vector<vector<Record>> pairs;
 Smooth(int qlimit,int blimit,int coarse):lq(qlimit),lb(blimit),W(1155),g(coarse){
  G=g.N;
  check(lq>=2&&lb>=lq&&lb<=1000000000);
  x={2};
  for(int p:{2,3,5,7,11})for(size_t i=0;i<x.size();i++)if(x[i]<=lb/p)x.push_back(x[i]*p);
  sort(x.begin(),x.end());n=x.size();nq=upper_bound(x.begin(),x.end(),lq)-x.begin();
  D.assign(n,1);
  for(int p:{2,3,5,7,11})for(int i=0;i<n;i++)if(x[i]%(2*p)==0){
   int j=lower_bound(x.begin(),x.end(),x[i]/p)-x.begin();check(x[j]*p==x[i]);
   edges.emplace_back(i,j);D[i]+=D[j];
  }
  auto classify=[&](const Group& u,vector<int>& res,vector<vector<int>>& cnt,vector<vector<unsigned char>>& mask){
   res.resize(u.N);cnt.assign(u.N,vector<int>(n));mask.assign(u.N,vector<unsigned char>(n));
   for(int r=1;r<u.baseM;r++){
    int h=u.low(r);if(h<0)continue;
    res[h]=r;
    for(int i=0;i<n;i++)cnt[h][i]=mask[h][i]=(gcd(1+int64_t(x[i])*r,u.baseM)==1);
    for(auto ij:edges)cnt[h][ij.first]+=cnt[h][ij.second];
   }
  };
  classify(W,wres,y,wc);classify(g,gres,m,gc);
  vector<vector<pair<int,int>>> div(nq);
  for(int i=0;i<nq;i++)div[i].emplace_back(i,x[i]);
  for(auto ij:edges)if(ij.first<nq){
   auto& v=div[ij.second];div[ij.first].insert(div[ij.first].end(),v.begin(),v.end());
  }
  vector<Record> raw;
  for(int i=0;i<nq;i++)for(auto [u,a]:div[i])for(auto [v,b]:div[i])
   if(int64_t(a/gcd(a,b))*b==x[i])raw.push_back({i,u,v});
  pairs.resize(G);
  for(int h=0;h<G;h++){
   auto& a=pairs[h];a.reserve(raw.size()/3);
   auto& c=gc[h];
   for(auto& v:raw)if(c[v.u]&&c[v.v])a.push_back(v);
  }
  cout<<"smooth "<<nq<<" "<<n<<" Dmax "<<*max_element(D.begin(),D.end())<<" lcm "<<raw.size()<<endl;
 }
 vector<int> hit(int p)const{
  Axis a(p,1);vector<int> r(n);
  for(int i=0;i<n;i++){
   int b=a.ix[x[i]%p];check(b>=0);r[i]=((p-1)/2+(p-1)-b)%(p-1);
  }
  return r;
 }
 void extend(vector<double>& r,int nk,int nlim)const{
  for(auto ij:edges)if(ij.first<nlim){
   auto a=r.data()+size_t(ij.first)*nk;
   auto b=r.data()+size_t(ij.second)*nk;
   for(int j=0;j<nk;j++)a[j]+=b[j];
  }
 }
};
