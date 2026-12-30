// A conditional first-moment table for the integer quadratic saving bound.
#include <immintrin.h>
#ifdef EXTRA_MARKS
#include <cstring>
#define Hist PreviousHist
#include "near_fft.hpp"
#undef Hist
namespace late {
#include "extra_hist.hpp"
}
#elif !defined(HIGH_MARKS)
#define LATE_PULSE
#define PULSE_SIMD
#endif
#define NEAR_LIB
#include "near_bound.cpp"
using namespace late;
constexpr int NG=4;
struct First{double M=0,A=0,Y=0;};
int main(int argc,char**argv){
#ifdef EXTRA_MARKS
 if(argc!=5)return 2;
 int top=stoi(argv[3]);check(top>97&&top<=251);
 int begin=101;
#elif defined(HIGH_MARKS)
 if(argc!=5&&argc!=6)return 2;
 int exact=argc==6?stoi(argv[5]):11;
 int top=stoi(argv[3]);check(top>11&&top<=251);
 int begin=13;
#else
 if(argc!=4&&argc!=5){cerr<<"mid_dual_hist input.dat output.bin pmax [exact]"<<endl;return 2;}
 int exact=argc==5?stoi(argv[4]):11;
 int top=stoi(argv[3]);check(top<=101);
 int begin=13;
#endif
#ifdef HIGH_MARKS
 int xd=stoi(argv[4]);
#else
 int xd=1000000;
#endif
 readroots();Data d(argv[1]);Smooth f(xd,xd,105);
 int count=f.n;
 vector<int> upto(1+*max_element(f.D.begin(),f.D.end()));
 for(int i=0;i<int(upto.size());i++)upto[i]=lower_bound(d.grid.begin(),d.grid.end(),i)-d.grid.begin();
 int nt=upto.back();vector<size_t> offset(count+1,0);
 for(int i=0;i<count;i++)offset[i+1]=offset[i]+(f.D[i]+1)*NG*NB;
 vector<First> vals(offset.back());
#ifdef MEDIAN_SPLIT
 vector<vector<int>> cls(count);
 for(int i=0;i<count;i++){
  auto &v=cls[i];v.assign(f.D[i]+1,0);
  for(const auto& a:f.m)v[a[i]]++;
  int old=0;
  for(auto& e:v){
   int tmp=e;e=min(NG-1,NG*(old*2+tmp)/(2*f.G));old+=tmp;
  }
 }
#endif
 auto read=[&](int i,int m,int k,int L)->First&{
  int g=min((NG*m-1)/f.D[i],NG-1),b=d.grid[k]*NB/m;
#ifdef MEDIAN_SPLIT
  g=cls[i][m];
#endif
  return vals[offset[i]+(b*NG+g)*(f.D[i]+1)+L];
 };
 auto stamp=now();
#ifdef EXTRA_MARKS
 ifstream old(argv[4],ios::binary);int h0[5];
 old.read((char*)h0,sizeof h0);
 check(h0[0]==97&&h0[1]==count&&h0[2]==NB&&h0[3]==NG&&h0[4]==nt);
 vector<int> x(count),D(count);
 old.read((char*)x.data(),count*sizeof(int));old.read((char*)D.data(),count*sizeof(int));
 check(x==f.x&&D==f.D);
 old.read((char*)vals.data(),vals.size()*sizeof(First));
 check(bool(old));
#else
 Hist main(d,1155,0,0,nt);
 for(int r=0;r<480;r++){
  int g=f.g.low(f.wres[r]);auto w=main.at(r);
  for(int i=0;i<count;i++){
   int m=f.m[g][i],y=f.y[r][i];
   for(int k=0;k<upto[m];k++)read(i,m,k,max(0,y-d.grid[k])).M+=w[k];
  }
 }
#endif
 vector<double> a(size_t(count)*nt),b(a.size());
 for(int p=begin;p<=top;p+=2)if(prime(p)){
  Hist h(d,1155,p,0,nt);auto hp=f.hit(p);
  for(int r=0;r<480;r++){
   int g=f.g.low(f.wres[r]);
   fill(a.begin(),a.end(),0);fill(b.begin(),b.end(),0);
   for(int i=0;i<count;i++)if(f.gc[g][i]){
    auto w=h.at(r+480*hp[i]);
    copy_n(w,nt,b.data()+size_t(i)*nt);
    if(f.wc[r][i])copy_n(w,nt,a.data()+size_t(i)*nt);
   }
   f.extend(a,nt,count);f.extend(b,nt,count);
   for(int i=0;i<count;i++){
    int m=f.m[g][i],y=f.y[r][i];
    auto v=a.data()+size_t(i)*nt;auto u=b.data()+size_t(i)*nt;
    for(int k=0;k<upto[m];k++){
     int L=max(0,y-d.grid[k]);auto& z=read(i,m,k,L);
#if !defined(EXTRA_MARKS)
     double gross=p<=exact?v[k]:u[k];
#else
     double gross=u[k];
#endif
     z.Y+=gross;z.A+=L?v[k]:gross;
    }
   }
  }
  cout<<"through "<<p<<" time "<<now()-stamp<<endl;
 }
 ofstream out(argv[2],ios::binary);int hd[]={top,count,NB,NG,nt};
 out.write((const char*)hd,sizeof hd);
 out.write((const char*)f.x.data(),count*sizeof(int));out.write((const char*)f.D.data(),count*sizeof(int));
 out.write((const char*)vals.data(),sizeof(First)*vals.size());
 check(bool(out));
 cout<<"states "<<vals.size()<<" nonempty "<<count_if(vals.begin(),vals.end(),[](auto& v){return v.M>0;})<<endl;
}
