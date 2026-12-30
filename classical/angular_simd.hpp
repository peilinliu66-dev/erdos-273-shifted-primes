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
  if(u!=1){
      check(u==U(p.p));
      U c=p.force[0][1];
      for(auto &r:a)for(int k=C-1;k>=1;k--){
          r.f[k]+=mult(r.f[k-1],c);
          r.s[k]+=mult(r.s[k-1],c);
      }
      continue;
  }
  check(u==1&&U(left)*p.p%look.M==1);
  for(int i=0;i<n;i++)idx[i]=look.get(look.val[i]*left);
  Terms pay(table.pay[j],count);
  auto c=_mm512_set1_epi64(p.force[0][1]);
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
   _mm512_store_si512(z.f.data(),_mm512_add_epi64(y0,product32(dl(a0),c)));
   _mm512_store_si512(z.f.data()+8,_mm512_add_epi64(y1,product32(dh(a0,a1),c)));
   _mm512_store_si512(z.s.data(),_mm512_add_epi64(b0,product32(dl(b0),c)));
   _mm512_store_si512(z.s.data()+8,_mm512_add_epi64(b1,product32(dh(b0,b1),c)));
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
