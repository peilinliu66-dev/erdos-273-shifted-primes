#include <cstring>
#define Hist PreviousHist
#include "near_fft.hpp"
#undef Hist
namespace late {
#include "extra_hist.hpp"
}
#define NEAR_LIB
#include "near_bound.cpp"
int main(int argc,char**argv){
 if(argc!=6){cerr<<"extra_bound mid.dat base.bin output P threads"<<endl;return 1;}
 double t0=now();readroots();
 Data d(argv[1]);
 ifstream in(argv[2],ios::binary);int hd[5];double r;
 in.read((char*)hd,sizeof hd);in.read((char*)&r,sizeof r);
 int start=hd[0],last=stoi(argv[4]),threads=stoi(argv[5]);
 check(start>=97&&last<=251&&last>start&&hd[3]==105&&hd[4]==NB&&r==0);
 Smooth f(1000000,10000000,105);Calc a(d,f);
 vector<int> x(a.n),D(a.n);check(a.n==hd[1]&&a.nq==hd[2]);
 in.read((char*)x.data(),x.size()*sizeof(int));in.read((char*)D.data(),D.size()*sizeof(int));
 in.read((char*)a.measures.data(),sizeof(Measure)*a.measures.size());
 check(in&&x==f.x&&D==f.D);
 for(int p=start+2;p<=last;p+=2)if(prime(p)){
  vector<int> work;
  for(int s=p-2;s>=13;s-=2)if(prime(s))work.push_back(s);
  work.insert(work.begin(),0);
  double t1=now();
  #pragma omp parallel for schedule(dynamic,1) num_threads(threads)
  for(int j=0;j<int(work.size());j++){
   int s=work[j];
   Calc one(d,f);
   if(!s)one.single(p);else one.pair(p,s);
   #pragma omp critical
   a.join(one);
  }
  cout<<"times "<<now()-t1<<" total "<<now()-t0<<" ";
  summarize(a,p,argv[3]);
 }
}
