// Independent large-prime sieve with one matrix for each single or paired trial.
#include "near_fft.hpp"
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
struct Calc{
 const Data& d;
 const Smooth& f;
 int nt,ntq,n,nq,G;
 vector<int> upto;
 double rebate=0;
 vector<Measure> measures;
 Calc(const Data& d_,const Smooth& f_):d(d_),f(f_){
  n=f.n;nq=f.nq;G=f.G;
  int v=*max_element(f.D.begin(),f.D.end());
  for(int x=0;x<=v;x++)upto.push_back(lower_bound(d.grid.begin(),d.grid.end(),x)-d.grid.begin());
  nt=upto.back();
  ntq=upto[*max_element(f.D.begin(),f.D.begin()+nq)];
  measures.resize(n*NB);
 }
 inline Measure& pick(int i,int t,int m){return measures[i*NB+t*NB/m];}
 void base(){
  Hist h(d,1155,0,0,d.grid.size());
  for(int a=0;a<480;a++){
   int r=f.wres[a];int b=f.g.low(r);check(b>=0);
   auto w=h.at(a);
   for(size_t k=0;k<d.grid.size();k++)rebate+=w[k]*d.delta[r][k];
   for(int i=0;i<nq;i++){
    int y=f.y[a][i],m=f.m[b][i];check(y<=m);
    for(int k=0;k<upto[m];k++){
     int t=d.grid[k],L=max(0,y-t);auto& z=pick(i,t,m);
     z.M+=w[k];z.L+=w[k]*L;z.J+=w[k]*(L*L);
    }
   }
  }
 }
 void single(int p){
  Hist h(d,1155,p,0,nt);
  vector<double> a(size_t(n)*nt),b(a.size()),coarse(size_t(G)*(p-1)*ntq);
  auto hp=f.hit(p);
  for(int r=0;r<480;r++){
   int g=f.g.low(f.wres[r]);check(g>=0);
   for(int u=0;u<p-1;u++){
    auto w=h.at(r+480*u);
    auto out=coarse.data()+size_t(g+(G*u))*ntq;
    for(int k=0;k<ntq;k++)out[k]+=w[k];
   }
   fill(a.begin(),a.end(),0);fill(b.begin(),b.end(),0);
   for(int i=0;i<n;i++)if(f.gc[g][i]){
    auto w=h.at(r+480*hp[i]);
    copy_n(w,nt,b.data()+size_t(i)*nt);
    if(f.wc[r][i])copy_n(w,nt,a.data()+size_t(i)*nt);
   }
   f.extend(a,nt,n);f.extend(b,nt,nq);
   for(int i=0;i<n;i++){
    int y=f.y[r][i],m=f.m[g][i];
    auto S=a.data()+size_t(i)*nt;auto Sp=b.data()+size_t(i)*nt;
    for(int k=0;k<upto[i<nq?m:y];k++){
     int t=d.grid[k],L=max(0,y-t);
     auto& z=pick(i,t,m);
     if(i<nq){
      z.A+=L>0?S[k]:Sp[k];
      z.Y+=Sp[k];z.Z+=Sp[k]*L;
     }
     if(L>0)z.U+=L*S[k]/y;
    }
   }
  }
  vector<double> q(size_t(nq)*ntq);
  for(int r=0;r<G;r++){
   fill(q.begin(),q.end(),0);
   for(auto t:f.pairs[r])if(hp[t.u]==hp[t.v]){
    auto w=coarse.data()+size_t(r+G*hp[t.u])*ntq;
    auto dest=q.data()+size_t(t.x)*ntq;
    for(int k=0;k<ntq;k++)dest[k]+=w[k];
   }
   f.extend(q,ntq,nq);
   for(int i=0;i<nq;i++){
    int m=f.m[r][i];auto v=q.data()+size_t(i)*ntq;
    for(int k=0;k<upto[m];k++)pick(i,d.grid[k],m).Q+=v[k];
   }
  }
 }
 void pair(int p,int s){
  Hist h(d,f.g.baseM,p,s,nt);
  vector<double> q(size_t(nq)*ntq),b(size_t(n)*nt);
  auto hp=f.hit(p),hs=f.hit(s);
  for(int &x:hp)x*=G;
  for(int &x:hs)x*=G*(p-1);
  for(int r=0;r<G;r++){
   fill(q.begin(),q.end(),0);fill(b.begin(),b.end(),0);
   for(int i=0;i<n;i++)if(f.gc[r][i])
      copy_n(h.at(r+hp[i]+hs[i]),nt,b.data()+size_t(i)*nt);
   for(auto t:f.pairs[r]){
    auto w=h.at(r+hp[t.u]+hs[t.v]);
    auto dest=q.data()+size_t(t.x)*ntq;
    for(int k=0;k<ntq;k++)dest[k]+=w[k];
   }
   f.extend(q,ntq,nq);f.extend(b,nt,n);
   for(int i=0;i<n;i++){
    int m=f.m[r][i];auto B=b.data()+size_t(i)*nt;
    for(int k=0;k<upto[m];k++){
     int t=d.grid[k];auto& z=pick(i,t,m);
     if(i<nq){z.Q+=2*q[size_t(i)*ntq+k];z.B+=B[k];}
     z.V+=(m-t)*B[k]/m;
    }
   }
  }
 }
 void join(const Calc& z){
  for(size_t i=0;i<measures.size();i++)measures[i]+=z.measures[i];
 }
};

static bool prime(int p){
 if(p<2)return false;
 for(int i=2;i*i<=p;i++)if(p%i==0)return false;
 return true;
}
static void summarize(const Calc& a,int upto,const string& name){
 double tot=0,lin=0;
 vector<double> out(12);
 for(int i=0;i<a.n;i++){
  double w=16./(77.*a.f.x[i]);
  for(int j=0;j<NB;j++){
   auto z=a.measures[i*NB+j];
   double best=0,other=0;
   for(int k=1;k<=64;k++){
    double c=k/64.,p=0;
    int h=max(2,128/k);
    for(int e=max(2,h-1);e<=h+2;e++)p=max(p,2*(c*e-1)/(e*(e-1)));
    double pen=.5*(c*z.Y-z.L+sqrt(max(0.,z.M*(z.J+c*c*z.Q-2*c*z.Z))));
    best=max(best,c*z.A-p*z.B-pen);
    other=max(other,c*z.U-p*z.V);
   }
   tot+=w*max(best,other);lin+=w*other;
   out[int(log10(a.f.x[i]))]+=w*max(best,other);
  }
 }
 cout<<setprecision(12)<<"trials "<<upto<<" rebate "<<a.rebate<<" raw moment gain "<<tot<<" linear "<<lin<<" raw cost "<<a.d.gross/1e16-a.rebate-tot<<" decades";
 for(auto x:out)cout<<" "<<lround(x*1e6);cout<<endl;
 ofstream f(name+".bin",ios::binary);
 int hd[]={upto,a.n,a.nq,a.f.g.baseM,NB};
 f.write(reinterpret_cast<const char*>(hd),sizeof hd);
 f.write(reinterpret_cast<const char*>(&a.rebate),sizeof a.rebate);
 f.write(reinterpret_cast<const char*>(a.f.x.data()),sizeof(int)*a.n);
 f.write(reinterpret_cast<const char*>(a.f.D.data()),sizeof(int)*a.n);
 f.write(reinterpret_cast<const char*>(a.measures.data()),sizeof(Measure)*a.measures.size());
 check(bool(f),"write");
}
#ifndef NEAR_LIB
int main(int argc,char**argv){
 if(argc<6){cerr<<"usage: near_bound input_prefix output_prefix xmaxQ xmaxB lastprime [threads] [coarse] [resume]"<<endl;return 2;}
 double t0=now();
 readroots();
 Data d(string(argv[1])+".dat");
 string out=argv[2];
 int limq=atoi(argv[3]),limb=atoi(argv[4]),maxp=atoi(argv[5]);
 int threads=argc>=7?atoi(argv[6]):1,coarse=argc>=8?atoi(argv[7]):105;
 Smooth f(limq,limb,coarse);
 Calc a(d,f);a.base();
 int start=11;
 if(argc>8){
  ifstream in(argv[8],ios::binary);
  int hd[5];double r;
  in.read(reinterpret_cast<char*>(hd),sizeof hd);in.read(reinterpret_cast<char*>(&r),sizeof r);
  check(in&&hd[1]==a.n&&hd[2]==a.nq&&hd[3]==coarse&&hd[4]==NB&&r==a.rebate,"wrong input for resume");
  vector<int> x(a.n),D(a.n);
  in.read(reinterpret_cast<char*>(x.data()),sizeof(int)*a.n);
  in.read(reinterpret_cast<char*>(D.data()),sizeof(int)*a.n);
  in.read(reinterpret_cast<char*>(a.measures.data()),sizeof(Measure)*a.measures.size());
  check(in&&x==f.x&&D==f.D);
  start=hd[0];
 }
 cout<<"first stage "<<start<<" seconds "<<now()-t0<<endl;
 for(int p=start+2;p<=maxp;p+=2)if(prime(p)){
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
  summarize(a,p,out);
 }
}

#endif
