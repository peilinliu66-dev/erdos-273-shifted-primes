// Additional occupancy 2 in high-prime bands, excluding the original submeasure.
#define Hist BaselineHist
#include "near_fft.hpp"
#undef Hist
namespace late {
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
  vector<Vec> R(K+1,Vec(N)); Vec A(N),B(N),Z(N),D(N),q2(N);
  vector<I> rawb(N);
  for(auto& band:data.bands){
   fill(raw.begin(),raw.end(),0);fill(rawb.begin(),rawb.end(),0);
   I c=0; fill(D.begin(),D.end(),C{});
   for(auto& v:band.v){
    int ix=grp.index(v.p);check(ix>=0);
    raw[ix]+=v.a;rawb[ix]+=v.b;c+=v.a+v.b;
    // Sum the exact diagonal of Z^2 (rounded only in floating arithmetic).
    double h=double(v.a+v.b)/double(T);double h2=h*h;
    D[0].r+=h2; D[ix].r+=2*h2; D[grp.index(v.p,2)].r+=h2;
   }
   double base=double(c)/double(T),z=double(band.z)/double(T);
   for(int j=0;j<N;j++){
    A[j]={double(raw[j])/double(T),0};B[j]={double(rawb[j])/double(T),0};
   }
   grp.forward(A);grp.forward(B);grp.forward(D);
   for(int j=0;j<N;j++)Z[j]=A[j]+B[j]+C{base,0};
   for(int j=0;j<N;j++)q2[j]=(Z[j]*Z[j]-D[j])*.5;
   // At most two occupied primes per band; R excludes the old measure.
   for(int k=K;k>=2;k--)for(int j=0;j<N;j++){
    R[k][j]+=Z[j]*R[k-1][j]+q2[j]*(V[k-2][j]+R[k-2][j]);
    V[k][j]+=Z[j]*V[k-1][j];
   }
   for(int j=0;j<N;j++)V[1][j]+=Z[j]*V[0][j];
   for(int k=0;k<=K;k++){
    auto a=band.alloc[k];
    if(a.i>=count)continue;
    double l0=a.a*z,l1=a.b*z;
    auto& low=mass[a.i];
    for(int j=0;j<N;j++)low[j]+=(A[j]*l0+B[j]*l1)*R[k][j];
    if(a.i+1<count){
     double r0=(1-a.a)*z,r1=(1-a.b)*z;
     auto& hi=mass[a.i+1];
     for(int j=0;j<N;j++)hi[j]+=(A[j]*r0+B[j]*r1)*R[k][j];
    }
   }
#ifdef LATE_MIDDLE
   for(int k=K;k>=1;k--)for(int j=0;j<N;j++)V[k][j]+=Z[j]*V[k-1][j];
#endif
  }
  V.clear();R.clear();
  values.resize(size_t(count)*N);
  for(int k=0;k<count;k++){
   grp.inverse(mass[k]);
   for(int j=0;j<N;j++)values[size_t(j)*count+k]=max(0.,mass[k][j].r/double(N));
  }

 }
 const double* at(int i)const{return values.data()+size_t(i)*Tn;}
};
}
#include "near_bound.cpp"
