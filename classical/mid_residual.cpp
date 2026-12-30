#include <immintrin.h>
#define LATE_PULSE
#define PULSE_SIMD
#define Hist EarlierHist
#define pulse initial
#include "near_fft.hpp"
#undef Hist
#undef pulse
namespace late {
// PULSE-style finite subtraction in integer arithmetic. Included in namespace late.
// This second submeasure keeps exponents 1 and 2 at p>=103.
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
  p=prime;n=num;d=den;e=(p<103?4:2);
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
  string file=getenv("MID_SQ_META")?getenv("MID_SQ_META"):"pulse.meta";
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
#ifdef PULSE_SIMD
// Included in namespace late::pulse. Equivalent fixed-point updates in destination order.
using Reg=__m512i;
inline Reg product32(Reg x,Reg c){
 return _mm512_add_epi64(_mm512_mul_epu32(_mm512_srli_epi64(x,32),c),_mm512_srli_epi64(_mm512_mul_epu32(x,c),32));
}
inline Reg dl(Reg x){
 const Reg p=_mm512_setr_epi64(0,0,1,2,3,4,5,6);
 return _mm512_maskz_permutexvar_epi64(254,p,x);
}
inline Reg dh(Reg x,Reg y){
 const Reg p=_mm512_setr_epi64(7,8,9,10,11,12,13,14);
 return _mm512_permutex2var_epi64(x,p,y);
}
inline Reg dl2(Reg x){
 const Reg p=_mm512_setr_epi64(0,0,0,1,2,3,4,5);
 return _mm512_maskz_permutexvar_epi64(252,p,x);
}
inline Reg dh2(Reg x,Reg y){
 const Reg p=_mm512_setr_epi64(6,7,8,9,10,11,12,13);
 return _mm512_permutex2var_epi64(x,p,y);
}
struct alignas(64) Twin{Row f{},s{};};
struct Terms{
 alignas(64) Row x{},y{};
 int k0=0,k1=0,k2=0,nt=0,off[16]{};
 Terms(const array<Payment,C>& p,int count){
  while(k0<16&&p[k0].t>=count)k0++;
  k1=k0;while(k1<16&&p[k1].t>=16)k1++;
  k2=k1;while(k2<16&&p[k2].t>0)k2++;
  check(k2>=6&&k2<=11&&count>=17);nt=count;
  for(int k=k0;k<16;k++){
   x[k]=p[k].x;y[k]=p[k].y;off[k]=p[k].t;
   check(p[k].t<count&&(p[k].y==0||p[k].t+1<count)&&p[k].x<R&&p[k].y<R);
   if(k<k1)check(!p[k].y);
   if(k>=k2)check(!p[k].t);
  }
 }
};
void runfast(const Data& d,const Group& g,int count,vector<double>& out){
 const Schedule& table=common(d);Lookup look(g);int n=g.N;
 vector<Twin> a(n),b(n);
 {
  vector<Row> f(n),tmp(n);f[look.get(1)][0]=FP;
  for(int j=0;j<table.start;j++)earlier(table.p[j],look,f,tmp);
  for(int i=0;i<n;i++)a[i].f=f[i];
 }
 vector<U> hist(size_t(n)*count);
 vector<unsigned> idx(n+32);
 for(int j=table.start;j<int(table.p.size());j++){
  auto& p=table.p[j];auto& ev=table.events[j];
  for(auto& e:ev.sub){
   int h=look.get(e.d);if(h<0)continue;
   auto& r=a[h].s;
   for(int k=0;k<C;k++)r[k]=max(r[k],e.v[k])-e.v[k];
  }
  for(auto& e:ev.add){
   int h=look.get(e.d);if(h<0)continue;
   auto& r=a[h].s;
   for(int k=0;k<C;k++)r[k]+=e.v[k];
  }
  // Every multiplication by p in the unit group is a permutation.
  unsigned left=1,right=0;
  U u=p.p,v=look.M;
  while(v){U h=u/v;auto t=u%v;u=v;v=t;unsigned w=(left+look.M-(h*right)%look.M)%look.M;left=right;right=w;}
  check(u==1&&U(left)*p.p%look.M==1);
  for(int i=0;i<n;i++)idx[i]=look.get(look.val[i]*left);
  Terms pay(table.pay[j],count);
  auto c=_mm512_set1_epi64(p.m[1][1]);
  auto l=_mm512_set1_epi64(p.m[2][1]);
  auto e2=_mm512_set1_epi64(p.m[2][2]);
  auto cl=_mm512_set1_epi64(p.m[1][1]+p.m[2][1]);
  check(p.e==2 && p.m[1][2]==0 && p.m[2][3]==0);
  const Reg p0=_mm512_load_si512(pay.x.data()),p1=_mm512_load_si512(pay.x.data()+8);
  const Reg q0=_mm512_load_si512(pay.y.data()),q1=_mm512_load_si512(pay.y.data()+8);
  const unsigned mask=(1u<<pay.k2)-1;
  for(int h=0;h<n;h++){
   const auto& r=a[idx[h]];
   const auto& y=a[h];
   auto& z=b[h];
   const auto& pre=a[idx[h+16]];
   __builtin_prefetch(&pre.f[0],0,2);__builtin_prefetch(&pre.f[8],0,2);
   __builtin_prefetch(&pre.s[0],0,2);__builtin_prefetch(&pre.s[8],0,2);
   Reg u0=_mm512_load_si512(r.f.data()),u1=_mm512_load_si512(r.f.data()+8);
   Reg w0=_mm512_load_si512(r.s.data()),w1=_mm512_load_si512(r.s.data()+8);
   Reg y0=_mm512_load_si512(y.f.data()),y1=_mm512_load_si512(y.f.data()+8);
   Reg b0=_mm512_load_si512(y.s.data()),b1=_mm512_load_si512(y.s.data()+8);
   Reg a0=_mm512_add_epi64(u0,y0),a1=_mm512_add_epi64(u1,y1);
   const auto& v=a[idx[idx[h]]].f;
   Reg e0=_mm512_add_epi64(a0,_mm512_load_si512(v.data()));
   Reg e1=_mm512_add_epi64(a1,_mm512_load_si512(v.data()+8));
   Reg f0=_mm512_add_epi64(y0,product32(dl(a0),c));
   Reg f1=_mm512_add_epi64(y1,product32(dh(a0,a1),c));
   f0=_mm512_add_epi64(f0,product32(dl(e0),l));
   f1=_mm512_add_epi64(f1,product32(dh(e0,e1),l));
   _mm512_store_si512(z.f.data(),_mm512_add_epi64(f0,product32(dl2(e0),e2)));
   _mm512_store_si512(z.f.data()+8,_mm512_add_epi64(f1,product32(dh2(e0,e1),e2)));
   Reg s0=_mm512_add_epi64(b0,product32(dl(b0),cl));
   Reg s1=_mm512_add_epi64(b1,product32(dh(b0,b1),cl));
   _mm512_store_si512(z.s.data(),_mm512_add_epi64(s0,product32(dl2(b0),e2)));
   _mm512_store_si512(z.s.data()+8,_mm512_add_epi64(s1,product32(dh2(b0,b1),e2)));
   Reg d0=_mm512_sub_epi64(_mm512_max_epu64(u0,w0),w0);
   Reg d1=_mm512_sub_epi64(_mm512_max_epu64(u1,w1),w1);
   Reg t0=product32(d0,p0),t1=product32(d1,p1),v0=product32(d0,q0),v1=product32(d1,q1);
   alignas(64) Row first,second;
   _mm512_store_si512(first.data(),t0);_mm512_store_si512(first.data()+8,t1);
   _mm512_store_si512(second.data(),v0);_mm512_store_si512(second.data()+8,v1);
   auto* m=hist.data()+size_t(h)*count;
   auto keep0=_mm512_add_epi64(_mm512_maskz_mov_epi64(~mask,t0),_mm512_maskz_mov_epi64((~mask)>>8,t1));
   auto keep1=_mm512_add_epi64(_mm512_maskz_mov_epi64(~mask,v0),_mm512_maskz_mov_epi64((~mask)>>8,v1));
   m[0]+=U(_mm512_reduce_add_epi64(keep0));m[1]+=U(_mm512_reduce_add_epi64(keep1));
   for(int i=pay.k0;i<pay.k1;i++)m[pay.off[i]]+=first[i];
   for(int i=pay.k1;i<pay.k2;i++){m[pay.off[i]]+=first[i];m[pay.off[i]+1]+=second[i];}
  }
  a.swap(b);
 }
 out.resize(hist.size());for(size_t i=0;i<hist.size();i++)out[i]=double(hist[i])/double(FP);
}

#endif
}
struct Hist{
 Group grp;int Tn,N;vector<double> values;
 Hist(const Data& d,int w,int p,int s,int count):grp(w,p,s),Tn(count),N(grp.N){
#ifdef PULSE_SIMD
  pulse::runfast(d,grp,count,values);
  vector<double> prev;
  initial::runfast(d,grp,count,prev);
  check(values.size()==prev.size());
  for(size_t i=0;i<values.size();i++)values[i]=max(0.,values[i]-prev[i]);
#else
  pulse::run(d,grp,count,values);
#endif
 }
 const double* at(int i)const{return values.data()+size_t(i)*Tn;}
};

}
#include "near_bound.cpp"
