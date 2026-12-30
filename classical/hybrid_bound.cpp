// Corrections for trial primes whose hits are counted only after the complete W wheel.
#ifdef HYBRID_PULSE
#include <immintrin.h>
#define LATE_PULSE
#define PULSE_SIMD
#endif
#ifdef HYBRID_EXTRA
#include <cstring>
#define Hist PreviousHist
#include "near_fft.hpp"
#undef Hist
namespace late {
#include "extra_hist.hpp"
}
#endif
#define NEAR_LIB
#include "near_bound.cpp"
struct Hybrid {
 const Data& d;
 const Smooth& f;
 int nt,n;
 vector<int> upto,miss;
 vector<Measure> z;
 Hybrid(const Data& data,const Smooth& sf):d(data),f(sf),n(sf.n),miss(n,-1),z(n*NB){
   check(f.G==48&&f.n==f.nq);
   for(int i=0;i<=*max_element(f.D.begin(),f.D.end());i++)
      upto.push_back(lower_bound(d.grid.begin(),d.grid.end(),i)-d.grid.begin());
   nt=upto.back();Axis a(11,1);
   for(int i=0;i<n;i++)if(f.x[i]%11){
     miss[i]=((15-a.ix[f.x[i]%11])%10)*48;
     check((1+int64_t(f.x[i])*f.wres[miss[i]])%11==0);
   }
 }
 Measure& pick(int i,int t,int m){return z[i*NB+t*NB/m];}
 void go(int a,int b){
   bool diag=b==a;
   Hist h(d,1155,a,diag?0:b,nt);
   auto p=f.hit(a),r=f.hit(b);
   for(int &v:p)v*=480;
   for(int &v:r)v*=480*(a-1);
   vector<double> q(size_t(n)*nt),c(q.size());
   for(int g=0;g<48;g++){
     fill(q.begin(),q.end(),0);fill(c.begin(),c.end(),0);
     // A distinct ordered pair of u,v first belongs to x=lcm(u,v).
     for(auto t:f.pairs[g]){
       int u=t.u,v=t.v;
       if(diag&&p[u]!=p[v])continue;
       int id=g+p[u]+(diag?0:r[v]);
       auto dest=q.data()+size_t(t.x)*nt;
       auto plus=[&](int s){
         auto w=h.at(id+s);
         for(int k=0;k<nt;k++)dest[k]+=w[k];
       };
       if(miss[u]>=0&&(a<=b||miss[u]!=miss[v]))plus(miss[u]);
       if(diag&&miss[v]>=0&&miss[v]!=miss[u])plus(miss[v]);
     }
     // Off diagonal, B loses the collision on each omitted candidate once,
     // at the smaller of its two trial primes.
     if(b>a){
       for(int i=0;i<n;i++)if(miss[i]>=0&&f.gc[g][i])
         copy_n(h.at(g+miss[i]+p[i]+r[i]),nt,c.data()+size_t(i)*nt);
       f.extend(c,nt,n);
     }
     f.extend(q,nt,n);
     for(int i=0;i<n;i++){
       int m=f.m[g][i];
       auto qq=q.data()+size_t(i)*nt;
       auto cc=c.data()+size_t(i)*nt;
       for(int k=0;k<upto[m];k++){
         int t=d.grid[k];auto& u=pick(i,t,m);
         u.Q+=(diag?1:2)*qq[k];
         if(b>a){u.B+=cc[k];u.V+=cc[k]*(m-t)/m;}
       }
     }
   }
   if(diag){
    for(int l=0;l<480;l++){
     int g=l%48;
     fill(c.begin(),c.end(),0);
     for(int i=0;i<n;i++)if(f.gc[g][i]&&!f.wc[l][i])
       copy_n(h.at(l+p[i]),nt,c.data()+size_t(i)*nt);
     f.extend(c,nt,n);
     for(int i=0;i<n;i++){
       int m=f.m[g][i],y=f.y[l][i];
       auto cc=c.data()+size_t(i)*nt;
       for(int k=0;k<upto[m];k++){
        int t=d.grid[k],L=max(0,y-t);
        auto& u=pick(i,t,m);
        u.Y+=cc[k];u.Z+=L*cc[k];if(!L)u.A+=cc[k];
       }
     }
    }
   }
 }
};
int main(int argc,char**argv){
 if(argc!=7){
  cerr<<"hybrid_bound file.dat output xlim top new_exact_prime threads"<<endl;
  return 1;
 }
 readroots();Data d(argv[1]);
 int xlim=stoi(argv[3]),top=stoi(argv[4]),a=stoi(argv[5]),th=stoi(argv[6]);
 check(a<=top&&prime(a)&&prime(top)&&a>=13);
 Smooth f(xlim,xlim,105);
 Hybrid all(d,f);
 vector<int> slots;
#ifdef HYBRID_PULSE
 check(a<=97&&top==151);
 for(int j=97;j>=13;j--)if(prime(j))slots.push_back(j);
#elif defined(HYBRID_EXTRA)
 check(a<=97&&top==151);
 for(int j=top;j>=101;j--)if(prime(j))slots.push_back(j);
#else
 for(int j=top;j>=13;j--)if(prime(j))slots.push_back(j);
#endif
 double stamp=now();
 #pragma omp parallel for schedule(dynamic,1) num_threads(th)
 for(int i=0;i<int(slots.size());i++){
   Hybrid one(d,f);one.go(a,slots[i]);
   #pragma omp critical
   {
    for(size_t j=0;j<one.z.size();j++)all.z[j]+=one.z[j];
    cout<<"through "<<a<<" "<<slots[i]<<" time "<<now()-stamp<<endl;
   }
 }
 ofstream file(argv[2],ios::binary);
 int hd[5]={top,f.n,a,105,NB};
 file.write((char*)hd,sizeof hd);
 file.write((char*)all.z.data(),all.z.size()*sizeof(Measure));
 check(bool(file));
}
