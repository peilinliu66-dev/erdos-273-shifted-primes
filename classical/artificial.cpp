// Lower bound on artificial mass from augmenting T_{<q} to complete bands.
#define NEAR_LIB
#include "near_bound.cpp"
#include <cstring>
using Pair=array<double,2>;
using F2=array<Vec,2>;
constexpr int ZDEN=32;
static vector<int> radial(int ymax){
 vector<int> v={0};
 for(int a=1;a<=8192;a*=2)for(int i=8;i<16;i++)if(i*a<=2*ZDEN*ymax)v.push_back(i*a);
 check(v.back()>=ZDEN*ymax);
 return v;
}
static int delta1000(int p){
 if(p<5003||p>400000)throw runtime_error("range");
 return p<10007?410:p<20011?430:p<50021?460:p<100003?480:500;
}
struct ArtHist{
 Group grp;
 int Tn,N;
 vector<Pair> values;
 ArtHist(const Data& data,int trial,const vector<int>& rad):grp(1155,trial,0),Tn(rad.size()-1),N(grp.N){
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
   for(auto& x:V[0])x.r=1;
   for(int k=1;k<=K;k++){
    for(int h=1;h<=k;h++){
     auto& f=F[h];auto& v=V[k-h];auto& z=V[k];
     for(int j=0;j<N;j++)z[j]+=(f[j]*v[j])*double(h);
    }
    for(auto& z:V[k])z=z*(1./k);
   }
  }
  vector<F2> mass(Tn,F2{Vec(N),Vec(N)});
  Vec A(N),B(N),D(N),Z(N);
  for(auto& band:data.bands){
   fill(raw.begin(),raw.end(),0);
   fill(A.begin(),A.end(),C{});fill(D.begin(),D.end(),C{});
   I c=0;
   int prev=400001;
   for(auto it=band.v.rbegin();it!=band.v.rend();++it){
    auto& v=*it;check(v.p<prev);prev=v.p;
    int ix=grp.index(v.p);check(ix>=0);
    raw[ix]+=v.a+v.b;c+=v.a+v.b;
    double h=double(v.a+v.b)/double(T);
    A[ix].r+=h*(double(c)/double(T));
    D[grp.index(v.p,2)].r+=h*h;
   }
   double base=double(c)/double(T),z=double(band.z)/double(T);
   for(int j=0;j<N;j++)B[j]={double(raw[j])/double(T),0};
   grp.forward(A);grp.forward(B);grp.forward(D);
   for(int j=0;j<N;j++){
    Z[j]=B[j]+C{base,0};
    B[j]=(B[j]*B[j]+D[j])*(.5*z);
    A[j]=A[j]*z;
   }
   int L=band.v.front().p,H=band.v.back().p,del=delta1000(L);check(del==delta1000(H));
   for(int k=0;k<=K;k++){
    long long h1=1LL*ZDEN*(L-1)*del,h2=1LL*ZDEN*(H-1)*del,den=1000LL<<(k+1);
    int low=upper_bound(rad.begin(),rad.end(),int(h1/den))-rad.begin()-1;
    if(low>=Tn)continue;
    check(den*rad[low]<=h1);
    // h2 may reach the endpoint, in which case the old upper endpoint is still valid.
    int high=lower_bound(rad.begin(),rad.end(),int((h2+den-1)/den))-rad.begin();
    if(high>Tn)continue;
    check(high<=low+1,"radial straddle");
    for(int j=0;j<N;j++){
     mass[low][0][j]+=A[j]*V[k][j];
     mass[low][1][j]+=B[j]*V[k][j];
    }
   }
   for(int k=K;k>=1;k--)for(int j=0;j<N;j++)V[k][j]+=Z[j]*V[k-1][j];
  }
  V.clear();
  values.resize(size_t(N)*Tn);
  for(int k=0;k<Tn;k++)for(int l=0;l<2;l++){
   grp.inverse(mass[k][l]);
   for(int j=0;j<N;j++)values[size_t(j)*Tn+k][l]=max(0.,mass[k][l][j].r/double(N));
  }
 }
 const Pair* at(int i)const{return values.data()+size_t(i)*Tn;}
};

constexpr int BINS=32;
struct CalcArt{
 const Data& d;
 int n,K,MAX;
 vector<int> xs,ymax,rad,rs;
 vector<pair<int,int>> edges;
 vector<array<Pair,BINS>> out;
 CalcArt(const Data&data,int limit):d(data){
  check(limit>=10000&&limit<=1000000000);
  xs.push_back(2);
  for(int p:{2,3,5,7,11})for(int i=0;i<int(xs.size());i++)if(xs[i]<=limit/p)xs.push_back(xs[i]*p);
  sort(xs.begin(),xs.end());n=xs.size();ymax.assign(n,1);
  for(int p:{2,3,5,7,11})for(int i=0;i<n;i++)if(xs[i]%(2*p)==0){
    int j=lower_bound(xs.begin(),xs.end(),xs[i]/p)-xs.begin();
    edges.emplace_back(i,j);ymax[i]+=ymax[j];
  }
  MAX=*max_element(ymax.begin(),ymax.end());
  rad=radial(MAX);K=rad.size()-1;out.resize(n);
  Group w(1155);rs.assign(480,0);
  for(int r=1;r<1155;r++)if(w.low(r)>=0)rs[w.low(r)]=r;
  cerr<<"count "<<n<<" D "<<MAX<<" K "<<K<<endl;
 }
 void trial(int p){
  ArtHist hist(d,p,rad);
  vector<int> hit(n);
  if(p){
   Axis a(p,1);
   for(int i=0;i<n;i++){
    int b=a.ix[xs[i]%p];check(b>=0);
    hit[i]=480*(((p-1)/2+(p-1)-b)%(p-1));
   }
  }
  vector<Pair> totals(size_t(n)*K);
  vector<int> yl(n);
  for(int r=0;r<480;r++){
   for(int i=0;i<n;i++){
    int ok=gcd(1+int64_t(rs[r])*xs[i],1155)==1;
    yl[i]=ok;
    if(p){
     auto h=totals.data()+size_t(i)*K;
     if(ok)copy_n(hist.at(r+hit[i]),K,h);
     else fill_n(h,K,Pair{0.,0.});
    }
   }
   for(auto [i,j]:edges){
    yl[i]+=yl[j];
    if(!p)continue;
    auto u=totals.data()+size_t(i)*K;
    auto v=totals.data()+size_t(j)*K;
    for(int k=0;k<K;k++){u[k][0]+=v[k][0];u[k][1]+=v[k][1];}
   }
   for(int i=0;i<n;i++){
    auto h=p?totals.data()+size_t(i)*K:hist.at(r);
    int y=yl[i];if(!y)continue;
    int cap=ZDEN*y;
    for(int k=0;k<K&&rad[k+1]<cap;k++){
     int w=cap-rad[k+1],b=(rad[k+1]*BINS)/cap;
     double c=min(1.,double(rad[k])/w);
     double z=h[k][0]*c+h[k][1];
     out[i][b][p!=0]+=p?z:z*(double(w)/ZDEN);
    }
   }
  }
  cerr<<"trial "<<p<<" time "<<double(clock())/CLOCKS_PER_SEC<<endl;
 }
 void save(const string& dst){
  ofstream f(dst,ios::binary);
  int header[3]={n,MAX,K};f.write((char*)header,sizeof header);
  f.write((char*)xs.data(),sizeof(int)*n);f.write((char*)ymax.data(),sizeof(int)*n);
  f.write((char*)rad.data(),sizeof(int)*(K+1));
  f.write((char*)out.data(),sizeof(out[0])*n);check(bool(f));
  double approx=0;
  for(int i=0;i<n;i++)for(auto [a,b]:out[i])approx+=16.*max(0.,a-b)/(77.*xs[i]);
  cerr<<"raw "<<setprecision(12)<<approx<<endl;
 }
};
int main(int argc,char**argv){
  if(argc!=3)return 2;
  readroots();Data d("high32.dat");
  CalcArt a(d,stoi(argv[1]));
  a.trial(0);
  for(int p=13;p<=127;p+=2)if(prime(p))a.trial(p);
  a.save(argv[2]);return 0;
}
