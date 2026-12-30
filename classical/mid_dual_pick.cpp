// Floating optimization of a proposal only. All certified inequalities are evaluated in Python.
#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
constexpr int SCALE=1<<20;
struct Metr{double M,L,J,A,Y,B,T,Z,U1,V;};
struct First{double m,a,y;};
struct Node{First t;int pos,l;};
template<class T> void readn(ifstream& f,T* dst,size_t n){f.read((char*)dst,n*sizeof(T));assert(f);}
template<class T> void put(ofstream& f,const T* src,size_t n){f.write((const char*)src,n*sizeof(T));assert(f);}
struct Co{double c,b,p;int k,it;};
struct Est{
 double c=0,lam=0,a=0;
 int k=0,lk=0;
};
double aa[66];
inline int trial(double h,double inv){return max(1,int(.5+sqrt(.25+h*inv)));}
#ifdef STRONGER
#include "dual_step.hpp"
#endif
inline double solve(const Node& v,double c,double lm,double inv,U* out=nullptr){
 const double l=v.l,m=v.t.m,A=v.t.a,Y=v.t.y;
 if(m<=0||Y<=0)return 0;
 double mu=min(6400.,max(0.,Y/m));
 double lo=0,hi=lm*(mu+1)*(mu+2);
 // The objective is concave in h, with derivatives determined by the active integers.
 for(int it=0;it<(out?24:12);it++){
  double h=(lo+hi)*.5;
  int s=trial(h,inv),t=trial(h+l,inv);
  double u=h/s+lm*s,w=(h+l)/t+lm*t;
#ifdef STRONGER
  auto a=hitupper(s,h,u,lm,aa[int(c*64)]);
  if(a.first<w)t=a.second;
  double der=(Y-A)/s+A/t;
#else
  double der=(u+c<=w||s==t)?Y/s:(Y-A)/s+A/t;
#endif
  if(der<=m)hi=h;else lo=h;
 }
 double h=lo;
 if(out){
   U z=llround(h*SCALE);*out=z;h=z/double(SCALE);
 }
 int s=trial(h,inv),t=trial(h+l,inv);
 double u=h/s+lm*s,w=(h+l)/t+lm*t;
#ifdef STRONGER
 return u*(Y-A)+min(w,hitupper(s,h,u,lm,aa[int(c*64)]).first)*A-h*m;
#else
 return u*Y+min(c,w-u)*A-h*m;
#endif
}
int main(int argc,char**argv){
 if(argc!=4)return 1;
 ifstream f(argv[1],ios::binary),g(argv[2],ios::binary);
 int hd[5],hh[5];readn(f,hd,5);readn(g,hh,5);double rb;readn(f,&rb,1);
 int p=hd[0],n=hd[1],nq=hd[2],nb=hd[4],ng=hh[3];
 assert(hh[0]==p&&hh[1]==nq&&hh[2]==nb&&hd[3]==105);
 vector<int> x(n),D(n),xs(nq),ds(nq);
 readn(f,x.data(),n);readn(f,D.data(),n);readn(g,xs.data(),nq);readn(g,ds.data(),nq);
 assert(equal(xs.begin(),xs.end(),x.begin())&&equal(ds.begin(),ds.end(),D.begin()));
 vector<Metr> sums(nq*nb);readn(f,sums.data(),sums.size());
 vector<size_t> offsets(nq+1);
 for(int i=0;i<nq;i++)offsets[i+1]=offsets[i]+(D[i]+1)*ng*nb;
 vector<First> rows(offsets.back());readn(g,rows.data(),rows.size());
 vector<U> h(rows.size());vector<int> coef(nq*nb*2);
 for(int k=1;k<=64;k++)for(int j=2;j<=130;j++)aa[k]=max(aa[k],2.*(k*j/64.-1)/(j*(j-1)));
 double cost=0,orig=0,gain=0;
 vector<Node> data;
 for(int i=0;i<nq;i++)for(int b=0;b<nb;b++){
  int j=i*nb+b;auto a=sums[j];if(a.M<1e-26)continue;
  data.clear();
  int low=offsets[i]+b*ng*(D[i]+1);
  for(int q=low;q<low+ng*(D[i]+1);q++)if(rows[q].m>0&&rows[q].y>0){
    data.push_back({rows[q],q,(q-low)%(D[i]+1)});
  }
  if(data.empty())continue;
  double old=0,eff=0,best=0;
  Est pick;
  for(int k=1;k<=64;k++){
   double c=k/64.;
   double disc=max(0.,a.J-2*c*a.Z+c*c*a.T);
   old=max({old,c*a.A-aa[k]*a.B-.5*(c*a.Y-a.L+sqrt(a.M*disc)),c*a.U1-aa[k]*a.V});
  }
  auto test=[&](int k,double lam){
   int lk=max(1,int(round(min(32.,lam)*SCALE)));lam=lk/double(SCALE);
   double c=k/64.,u=-aa[k]*a.B-lam*a.T,inv=1/lam;
   for(auto& v:data)u+=solve(v,c,lam,inv);
   if(u>best){best=u;pick={c,lam,aa[k],k,lk};}
  };
  for(int k=16;k<=64;k+=4){
   double c=k/64.;double disc=max(0.,a.J-2*c*a.Z+c*c*a.T)/a.M;
   double seed=c*c/(4*sqrt(max(1e-8,disc)));
   for(double f:{.6,1.,1.33,1.8,2.65,4.,8.})test(k,seed*f);
  }
#ifdef STRONGER
  double power=a.M/max(a.T,a.M);
  for(double f:{.05,.1,.25,.5,1.,2.,4.})test(65,f*power);
#endif
  if(pick.k){
   int k0=pick.k;double l0=pick.lam;
   for(int k=max(1,k0-3);k<=min(64,k0+3);k++)for(double f:{.8,.9,1.,1.1,1.23})test(k,l0*f);
   double v=-pick.a*a.B-pick.lam*a.T;
   for(auto& z:data)v+=solve(z,pick.c,pick.lam,1/pick.lam,&h[z.pos]);
   coef[2*j]=pick.k;coef[2*j+1]=pick.lk;eff=v;
  }
  double w=16./(77.*x[i]);
  orig+=w*old;cost+=w*max(old,eff);gain+=w*(max(old,eff)-old);
 }
 cout<<setprecision(14)<<"raw old "<<orig<<" new "<<cost<<" difference "<<gain<<endl;
 ofstream out(argv[3],ios::binary);hh[4]=SCALE;put(out,hh,5);put(out,coef.data(),coef.size());put(out,h.data(),h.size());
}
