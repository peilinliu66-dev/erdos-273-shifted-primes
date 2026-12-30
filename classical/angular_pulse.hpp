// PULSE-style finite subtraction in integer arithmetic. Included in namespace late.
// Submeasure: powers through four below 103, at most one at every earlier p>=103.
namespace pulse {
using Wide=__uint128_t;
constexpr int Kp=15,C=Kp+1,LP=4;
constexpr U R=U(1)<<32,FP=U(1)<<56,FA=U(1)<<60;
using Row=array<U,C>;
struct Local{
 int p=0,n=0,d=0,e=0;
 U m[5][LP]{},force[5][LP]{};
 U wt=0;
 void init(int prime,int num,int den,U& zero){
  p=prime;n=num;d=den;e=(p<103?4:1);
  check(d>0&&d<=n&&n<=2*d&&n<=2000);
  // Current q uses the pre-update zero mass.
  wt=U(Wide(zero)*n/(Wide(d)*p*(FA/R)));
  zero=U(Wide(zero)*(p*d-n)/(p*d));
  Wide x=Wide(R)*n*(p-1),y=d*p-n;
  for(int a=1;a<=e;a++){
   y*=p;
   int v=a+1,k=0;while((2<<k)<=v)++k;
   for(int h=0;h<2;h++){
    int w=h?2*v-(2<<k):(2<<k)-v;
    m[a][k+h]=U(x*w/(y*v));
    for(int b=0;b<=a;b++)force[b][k+h]+=m[a][k+h];
   }
  }
  force[0][0]=R;
 }
};
struct Span{Row a{},b{};};
inline U down(Wide x){return U(x>>32);}
inline U up(Wide x){return U((x+R-1)>>32);}
inline Span times(const Span& v,const U* m){
 Span z;
 for(int k=0;k<C;k++){
  Wide l=0,h=0;
  for(int j=0;j<=min(k,LP-1);j++){
   l+=Wide(m[j])*v.a[k-j];h+=Wide(m[j])*v.b[k-j];
  }
  z.a[k]=down(l);z.b[k]=up(h);
 }
 return z;
}
inline Span divide(const Span& v,const U* m){
 Span z;
 for(int k=0;k<C;k++){
  Wide l=0,h=0;
  for(int j=1;j<=min(k,LP-1);j++){
   l+=Wide(m[j])*z.a[k-j];h+=Wide(m[j])*z.b[k-j];
  }
  z.a[k]=max(v.a[k],up(h))-up(h);
  z.b[k]=v.b[k]-down(l);
  check(z.a[k]<=z.b[k]&&z.b[k]<4*FA,"invalid finite bounds");
 }
 return z;
}
struct Atom{U d; Row v;};
struct Jump{
 vector<Atom> add,sub;
};
struct Payment{int t;U x,y;};
struct Schedule{
 vector<Local> p;
 vector<U> lim;
 vector<Span> pre;
 vector<Jump> events;
 vector<array<Payment,C>> pay;
 int start=0;
 array<pair<int,int>,20> factors;
 U ne=0,nd=0,maxgap=0,cut=0,extra=0;
 int qtop=0;
 Schedule(const Data& data){
  const char* src=getenv("MID_PARAMS");const char* b=getenv("MID_R");
  check(src&&b,"set MID_PARAMS and MID_R");
  cut=stoull(b);extra=cut;
  if(getenv("MID_EXTRA")){extra=stoull(getenv("MID_EXTRA"));qtop=stoi(getenv("MID_BREAK"));}
  check(cut>=300000000&&extra>=cut&&extra<=1000000000000ULL);
  ifstream f(src);vector<array<int,3>> table;int a,n,d;
  while(f>>a>>n>>d)table.push_back({a,n,d});
  check(!table.empty());
  U zero=FA;
  Span prefix;prefix.a[0]=prefix.b[0]=FA;
  for(int j=13;j<=5002;j+=2){
   bool ok=true;for(int k=2;k*k<=j;k++)if(j%k==0){ok=false;break;}if(!ok)continue;
   auto s=table.rbegin();while((*s)[0]>j)s++;
   Local v;v.init(j,(*s)[1],(*s)[2],zero);
   p.push_back(v);lim.push_back((j<=qtop?extra:cut)/j);
   pre.push_back(prefix);prefix=times(prefix,v.force[0]);
   for(int i=0;i<C;i++)check(prefix.b[i]<4*FA,"prefix too large");
   if(j<103)start++;
   array<Payment,C> h{};
   if(j>=103)for(int i=0;i<C;i++){
    U num=U(v.n-v.d)*(j-1),den=U(v.n)<<i;
    U t=num/den,r=num%den;
    if(t<16)h[i]={int(t),U(Wide(v.wt)*(den-r)/den),U(Wide(v.wt)*r/den)};
    else{
     int g=lower_bound(data.grid.begin(),data.grid.end(),int(t+(r>0)))-data.grid.begin();
     check(g<int(data.grid.size()));h[i]={g,v.wt,0};
    }
   }
   pay.push_back(h);
  }
  events.resize(p.size());
  double then=now();enumerate(0,1,0);
  cout<<"event count "<<ne<<" deleted "<<nd<<" gap "<<maxgap<<" clock "<<now()-then<<endl;
  string file=getenv("MID_META")?getenv("MID_META"):"pulse.meta";
  ofstream o(file);o<<C<<" "<<start<<" "<<p.size()<<" "<<cut<<" "<<qtop<<" "<<extra<<" "<<maxgap<<"\n";
  for(size_t i=0;i<p.size();i++){
   auto& v=p[i];o<<v.p<<" "<<v.e<<" "<<v.wt;
   for(int h=1;h<=v.e;h++)for(int j=1;j<LP;j++)o<<" "<<v.m[h][j];
   o<<"\n";
   if(int(i)>=start){for(auto& y:pay[i])o<<y.t<<" "<<y.x<<" "<<y.y<<" ";o<<"\n";}
  }
  check(bool(o));
 }
 void event(U d,int depth,int ix,bool add){
  Span v=pre[ix];
  for(int j=0;j<depth;j++){
   auto [i,e]=factors[j];auto& r=p[i];
   v=times(divide(v,r.force[0]),r.force[e]);
  }
  auto& a=add?events[ix].add:events[ix].sub;
  Atom z;z.d=d;
  for(int i=0;i<C;i++){
   U l=v.a[i]>>4,h=(v.b[i]+15)>>4;
   check(l<=h);
   maxgap=max(maxgap,h-l);
   z.v[i]=add?l:h;
  }
  a.push_back(z);ne++;nd+=!add;
 }
 void enumerate(int first,U d,int depth){
  int j=max(first,start);
  if(j>=int(p.size())||d>lim[j])return;
  event(d,depth,j,true);
  int z=upper_bound(lim.begin()+j,lim.end(),d,greater<U>())-lim.begin();
  if(z<int(p.size()))event(d,depth,z,false);
  for(int i=first;i<z-1;i++){
   U u=d;
   for(int h=1;h<=p[i].e;h++){
    u*=p[i].p;
    if(u>lim[max(start,i+1)])break;
    factors[depth]={i,h};
    enumerate(i+1,u,depth+1);
   }
  }
 }
};
inline U mult(U x,U c){return (x>>32)*c+((U(uint32_t(x))*c)>>32);}
struct Lookup{
 unsigned M=1,N;
 U inv;
 vector<int> id;
 vector<U> val;
 Lookup(const Group& g):N(g.N){
  for(auto& a:g.axes)M*=a.p;
  inv=~U(0)/M;id.resize(M);val.resize(N);
  for(unsigned i=0;i<M;i++){
   int j=g.index(i);
   if(j>=0)val[j]=i;
   id[i]=j;
  }
 }
 inline int get(U n)const{
  U x=n-U((Wide(n)*inv)>>64)*M;
  return id[x>=M?x-M:x];
 }
};
void earlier(const Local& p,const Lookup& l,vector<Row>& f,vector<Row>& t){
 t=f;
 for(unsigned i=0;i<l.N;i++){
  auto& a=f[i];U v=l.val[i];
  for(int j=0;j<=p.e;j++){
   int h=l.get(v);if(h<0)break;
   auto& b=t[h];
   for(int k=1;k<LP;k++)if(p.force[j][k]){
    U c=p.force[j][k];
    for(int r=k;r<C;r++)b[r]+=mult(a[r-k],c);
   }
   v=v*p.p%l.M;
  }
 }
 f.swap(t);
}
void event_apply(const vector<Atom>& v,bool add,const Lookup& l,vector<Row>& s){
 for(auto& a:v){
  int r=l.get(a.d);if(r<0)continue;
  auto& z=s[r];
  if(add){
   for(int k=0;k<C;k++)z[k]+=a.v[k];
  }else for(int k=0;k<C;k++)z[k]=max(z[k],a.v[k])-a.v[k];
 }
}
inline const Schedule& common(const Data& d){static const Schedule t(d);return t;}
void run(const Data& d,const Group& g,int count,vector<double>& out){
 const Schedule& table=common(d);
 Lookup look(g);int n=g.N;
 vector<Row> F(n),S(n),tmp(n);F[look.get(1)][0]=FP;
 for(int j=0;j<table.start;j++)earlier(table.p[j],look,F,tmp);
 vector<U> hist(size_t(n)*count);
 for(int j=table.start;j<int(table.p.size());j++){
  auto& v=table.p[j];auto& co=table.pay[j];
  auto& e=table.events[j];
  event_apply(e.sub,false,look,S);
  event_apply(e.add,true,look,S);
  U c=v.force[0][1];
  for(int i=0;i<n;i++){
   int h=look.get(look.val[i]*v.p);
   auto& x=F[i];auto& y=F[h];auto& z=tmp[h];auto& w=S[i];
   auto* m=hist.data()+size_t(h)*count;
   for(int k=0;k<C;k++){
    auto a=co[k];if(a.t>=count)continue;
    U r=max(x[k],w[k])-w[k];
    m[a.t]+=mult(r,a.x);
    if(a.y&&a.t+1<count)m[a.t+1]+=mult(r,a.y);
   }
   z[0]=y[0];
   for(int k=1;k<C;k++)z[k]=y[k]+mult(x[k-1]+y[k-1],c);
   for(int k=C-1;k>=1;k--)w[k]+=mult(w[k-1],c);
  }
  F.swap(tmp);
 }
 out.resize(hist.size());for(size_t i=0;i<hist.size();i++)out[i]=double(hist[i])/double(FP);
}
#ifdef PULSE_SIMD
#include "angular_simd.hpp"
#endif
}
struct Hist{
 Group grp;int Tn,N;vector<double> values;
 Hist(const Data& d,int w,int p,int s,int count):grp(w,p,s),Tn(count),N(grp.N){
#ifdef PULSE_SIMD
  pulse::runfast(d,grp,count,values);
#else
  pulse::run(d,grp,count,values);
#endif
 }
 const double* at(int i)const{return values.data()+size_t(i)*Tn;}
};
