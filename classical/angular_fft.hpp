// Group transfer for the large-prime part of Erdos 273.
// Requires GCC or Clang with signed __int128 and IEEE binary64, default nearest.
#pragma once
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
namespace late {
using namespace std;
using I=__int128_t;
using U=uint64_t;
constexpr int K=23,E=13;
constexpr I T=I(1000000000000LL)*1000000000000LL;
constexpr I CL=I(100000000000000000LL);
constexpr int H=1155;
inline double now(){return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();}
inline void check(bool a,const string& s="bad input"){if(!a)throw runtime_error(s);}
inline I readI(istream& f){
 string s;f>>s;check(!s.empty()&&s.size()<=28);
 I v=0;for(size_t i=s[0]=='-';i<s.size();++i){check('0'<=s[i]&&s[i]<='9');v=v*10+s[i]-'0';}
 return s[0]=='-'?-v:v;
}
struct C{
 double r=0,i=0;
 C operator+(C b)const{return {r+b.r,i+b.i};}
 C operator-(C b)const{return {r-b.r,i-b.i};}
 C operator*(C b)const{return {r*b.r-i*b.i,r*b.i+i*b.r};}
 C operator*(double b)const{return {r*b,i*b};}
 C conj()const{return {r,-i};}
 C&operator+=(C b){r+=b.r;i+=b.i;return *this;}
};
using Vec=vector<C>;
static C roots[256][256];
inline void readroots(){
 ifstream f("near_roots.dat");
 for(int n=1;n<256;n++)for(int j=0;j<n;j++){
  long long a,b;f>>a>>b;roots[n][j]={a/1e18,b/1e18};
 }check(bool(f),"roots");
}
struct Axis{
 int p,n,step;
 vector<int> ix,res;
 Axis(int p_,int step_):p(p_),n(p_-1),step(step_),ix(p,-1),res(n){
  check(n<=255&&p>=3,"invalid axis");
  for(int g=2;g<p;g++){
   int x=1,k=0;
   do{ix[x]=k;res[k++]=x;x=x*g%p;}while(x!=1&&k<n);
   if(k==n)return;
  }
  throw runtime_error("not prime");
 }
};
struct Stage{
 int n,r,m,stride;
 Stage(int n_,int r_,int s):n(n_),r(r_),m(n/r),stride(s){}
 template<bool back> void run(Vec& a)const{
  size_t L=a.size();
  size_t jump=size_t(m)*stride;
  if(r==2){
   for(size_t base=0;base<L;base+=2*jump)for(int j=0;j<m;j++){
    C z=roots[n][j];if(back)z=z.conj();
    C* u=a.data()+base+size_t(j)*stride;C* v=u+jump;
    if(j==0){
     for(int h=0;h<stride;h++){
      C x=u[h],y=v[h];u[h]=x+y;v[h]=x-y;
     }
    }else if(back){
     for(int h=0;h<stride;h++){
      C x=u[h],y=v[h]*z;u[h]=x+y;v[h]=x-y;
     }
    }else{
     for(int h=0;h<stride;h++){
      C x=u[h],y=v[h];u[h]=x+y;v[h]=(x-y)*z;
     }
    }
   }
   return;
  }
  constexpr int tile=32;
  C buf[128*tile];
  for(size_t base=0;base<L;base+=r*jump)for(int j=0;j<m;j++){
   C* u=a.data()+base+size_t(j)*stride;
   for(int first=0;first<stride;first+=tile){
    int len=min(tile,stride-first);
    for(int h=0;h<r;h++){
     C* x=u+first+h*jump;
     if(back&&j>0&&h>0){
      C w=roots[n][h*j].conj();
      for(int l=0;l<len;l++)buf[h*tile+l]=x[l]*w;
     }else copy_n(x,len,buf+h*tile);
    }
    for(int h=0;h<r;h++){
     C* y=u+first+h*jump;
     copy_n(buf,len,y);
     for(int b=1;b<r;b++){
      const C* x=buf+b*tile;
      if(h==0){
       for(int l=0;l<len;l++)y[l]+=x[l];
      }else{
       C w=roots[r][(h*b)%r];if(back)w=w.conj();
       for(int l=0;l<len;l++)y[l]+=x[l]*w;
      }
     }
     if(!back&&j>0&&h>0){
      C w=roots[n][h*j];
      for(int l=0;l<len;l++)y[l]=y[l]*w;
     }
    }
   }
  }
 }
};
struct Group{
 vector<Axis> axes;
 vector<Stage> plan;
 int N=1,G=1,baseM=1;
 Group(int W,int p=0,int s=0){
  for(int q:{3,5,7,11})if(W%q==0){push(q);G*=q-1;baseM*=q;}
  if(p)push(p);
  if(s)push(s);
  check(W==baseM);
 }
 void push(int p){
  axes.emplace_back(p,N);
  int n=p-1;
  while(n>1){
   int r=2;while(n%r)r++;
   check(r<=127,"radix");plan.emplace_back(n,r,N);n/=r;
  }
  N*=p-1;
 }
 int index(int v,int power=1)const{
  if(!power)return 0;
  int x=0;
  for(auto& a:axes){
   int z=a.ix[v%a.p];
   if(z<0)return -1;
   x+=((power*z)%a.n)*a.step;
  }
  return x;
 }
 int low(int v)const{
  int x=0;
  for(auto& a:axes)if(a.p<=11){
   int z=a.ix[v%a.p];
   if(z<0)return -1;
   x+=z*a.step;
  }
  return x;
 }
 void forward(Vec& a)const{for(auto& f:plan)f.run<false>(a);}
 void inverse(Vec& a)const{for(auto it=plan.rbegin();it!=plan.rend();++it)it->run<true>(a);}
};
#ifdef LATE_MIDDLE
#include "mid_flow.hpp"
#endif
struct LogTerm{int p,k,j;I x;};
struct Mark{int p;I a,b;};
struct Allocation{int i;double a,b;};
struct Band{
 vector<Mark> v;
 I z;
 array<Allocation,K+1> alloc;
};
struct Data{
 vector<LogTerm> logs;
 vector<Band> bands;
 vector<int> grid;
 vector<vector<double>> delta;
 I z0;
 long long gross;
 Data(const string& name){
  ifstream f(name);
#ifdef LATE_MIDDLE
  mid_flow.init(name);
#endif
  int k,e,a,b,g;f>>k>>e>>a>>b>>g;z0=readI(f);f>>gross;
  check(k==K&&e==E&&a>=0&&b>0&&g>0&&g<=256,"metadata");
  grid.resize(g);for(int& x:grid)f>>x;
  for(int i=0;i<=K;i++)readI(f);
  logs.resize(a);
  for(auto& v:logs){f>>v.p>>v.k>>v.j;v.x=readI(f);}
  bands.resize(b);
  for(auto& w:bands){
   int n;f>>n;w.z=readI(f);w.v.resize(n);
   for(auto& v:w.v){f>>v.p;v.a=readI(f);v.b=readI(f);}
   for(auto& e:w.alloc){
    long long a,b,d;f>>e.i>>a>>b>>d;e.a=double(a)/d;e.b=double(b)/d;
    check(d>0&&a>=0&&a<=d&&b>=0&&b<=d&&e.i+1<g,"alloc");
   }
  }
  delta.resize(H);
  for(int j=0;j<480;j++){
   int i;f>>i;check(i>0&&i<H&&delta[i].empty(),"wheel");
   delta[i].resize(g);
   for(auto& v:delta[i])v=double(readI(f))/CL;
  }
  check(bool(f),"finish");
 }
};
#ifdef LATE_PULSE
#include "angular_pulse.hpp"
#else
struct Hist{
 Group grp;
 int Tn,N;
 vector<double> values;
 Hist(const Data& data,int w,int p,int s,int count):grp(w,p,s),Tn(count),N(grp.N){
  check(count>0&&count<=int(data.grid.size()));
  vector<Vec> V(K+1,Vec(N));
  vector<I> raw(N);
  {
   vector<Vec> F(K+1,Vec(N));
   for(int k=1;k<=K;k++){
    fill(raw.begin(),raw.end(),0);
    for(auto& l:data.logs)if(l.k==k){
     int ix=grp.index(l.p,l.j);if(ix>=0)raw[ix]+=l.x;
    }
    for(int j=0;j<N;j++)F[k][j].r=double(raw[j])/double(T);
    grp.forward(F[k]);
   }
   // Products are divided by the common zero-rank probability.
   for(auto& x:V[0])x.r=1;
   for(int k=1;k<=K;k++){
    for(int h=1;h<=k;h++){
     auto& f=F[h];auto& v=V[k-h];auto& z=V[k];
     for(int j=0;j<N;j++)z[j]+=(f[j]*v[j])*double(h);
    }
    for(auto& z:V[k])z=z*(1./k);
   }
  }
  vector<Vec> mass(count,Vec(N));
  Vec A(N),B(N),Z(N);
  vector<I> rawb(N);
  for(auto& band:data.bands){
   fill(raw.begin(),raw.end(),0);fill(rawb.begin(),rawb.end(),0);
   I c=0;
   for(auto& v:band.v){
    int ix=grp.index(v.p);check(ix>=0);
    raw[ix]+=v.a;rawb[ix]+=v.b;c+=v.a+v.b;
   }
   double base=double(c)/double(T),z=double(band.z)/double(T);
   for(int j=0;j<N;j++){
    A[j]={double(raw[j])/double(T),0};B[j]={double(rawb[j])/double(T),0};
   }
   grp.forward(A);grp.forward(B);
   for(int j=0;j<N;j++)Z[j]=A[j]+B[j]+C{base,0};
   // Price before the current band update. All its ranks must be zero.
#if 0
   for(int k=K;k>=1;k--)for(int j=0;j<N;j++)V[k][j]+=Z[j]*V[k-1][j];
#endif
   for(int k=0;k<=K;k++){
    auto a=band.alloc[k];
    if(data.grid[a.i+1]-data.grid[a.i]>1)a.a=a.b=0;
    if(a.i>=count)continue;
    double l0=a.a*z,l1=a.b*z;
    auto& low=mass[a.i];
    for(int j=0;j<N;j++)low[j]+=(A[j]*l0+B[j]*l1)*V[k][j];
    if(a.i+1<count){
     double r0=(1-a.a)*z,r1=(1-a.b)*z;
     auto& hi=mass[a.i+1];
     for(int j=0;j<N;j++)hi[j]+=(A[j]*r0+B[j]*r1)*V[k][j];
    }
   }
#if 1
   for(int k=K;k>=1;k--)for(int j=0;j<N;j++)V[k][j]+=Z[j]*V[k-1][j];
#endif
  }
  V.clear();
  values.resize(size_t(count)*N);
  for(int k=0;k<count;k++){
   grp.inverse(mass[k]);
   for(int j=0;j<N;j++)values[size_t(j)*count+k]=max(0.,mass[k][j].r/double(N));
  }
#ifdef LATE_MIDDLE
  mid_flow.subtract(grp,count,values);
#endif
 }
 const double* at(int i)const{return values.data()+size_t(i)*Tn;}
};
#endif
}
