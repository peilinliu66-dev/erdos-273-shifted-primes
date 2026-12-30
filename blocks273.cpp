// E273 first power, q*d<=M
#include "screen273.hpp"
using V16=uint16_t;
constexpr int J=18;
constexpr U ONE=1ULL<<54,PROB=1ULL<<59;
U upq(W a,U b){W z=a/b+(a%b!=0);assert(z<=UINT64_MAX);return z;}
U flq(W a,U b){W z=a/b;assert(z<=UINT64_MAX);return z;}
U checked(U a,U b){assert(a+b>=a);return a+b;}
int delta1000=320,fast=0;
int frac(int p){return p<103?1000-(int)lround(1000*delta(p)):1000-delta1000;}
U M=300000000;
struct Phase{
 U nTop,umax;
 int len=0,maxD=0;
 vector<U> discount;
 U rem[1155]={};
 vector<pair<int,int>> pred;
};
vector<Phase> phases;
int phase(U n){
 for(int k=0;k<(int)phases.size();k++)if(n<=phases[k].nTop)return k;
 abort();
}
void init(){
 prepare(1000000000000ULL,5003);
 if(fast==1)phases={{50000,5000000},{500000,2000000},{5000000,400000},{50000000,30000},{50000000000ULL,5000}};
 else if(fast==2)phases={{50000,50000000},{500000,12000000},{5000000,2000000},{50000000,240000},{50000000000ULL,40000}};
 else phases={{200000,1000000000},{1000000,250000000},{10000000,50000000},{50000000,15000000},{500000000,3200000},{2400000000ULL,450000},{50000000000ULL,45000}};
 int mx=0;
 for(auto &ph:phases){
    for(auto x:X)if(x.x<=ph.umax){ph.len++;ph.maxD=max(ph.maxD,x.cnt);}
    for(auto g:zetapairs)if(g.first<ph.len)ph.pred.push_back(g);
    mx=max(mx,ph.len);ph.discount.resize(X.size());
 }
 auto all=move(X);X.assign(all.begin(),all.begin()+mx);wheel(997);X=move(all);
}
struct Raw {
 U masks[MAX/64],arr[8];int ix[8];
  U ntest=0;
 void eval(U n,int idx,V16* cnt){
    int nx=phases[idx].len,blk=(nx+63)/64;
    fill(masks,masks+blk,~0ULL);if(nx%64)masks[blk-1]>>=64-nx%64;
    for(const auto &sc:screens){
       if(sc.p>=2*n+1)break;
       const U *data=bits.data()+sc.offset+sc.rem(n)*BLOCKS;
       for(int j=0;j<blk;j++)masks[j]&=data[j];
    }
    fill(cnt,cnt+nx,0);
    int ptr=0;
    auto flush=[&](){
       U m=arr[ptr-1];
       for(int i=ptr;i<8;i++)arr[i]=m;
       unsigned hits=fastpow(_mm512_loadu_si512((const void*)arr),64-__builtin_clzll(m));
       for(int i=0;i<ptr;i++)cnt[ix[i]]=(hits>>i)&1u;
       ptr=0;
    };
    for(int j=0;j<blk;j++){
       for(U w=masks[j];w;w&=w-1){
          int k=j*64+__builtin_ctzll(w);
          
          U y=n*X[k].x+1;
          
          ntest++;
          if(y>=(1ULL<<50)){
             cnt[k]=1;
          }else{
             arr[ptr]=y;ix[ptr]=k;
             if(++ptr==8)flush();
          }
       }
    }
    if(ptr)flush();

 }
} raw;
struct Poly{
 U a[J+1]={};
 void add(const Poly&b){for(int j=0;j<=J;j++)a[j]=checked(a[j],b.a[j]);}
 Poly diff(const Poly&b)const{
    Poly ret;
    for(int j=0;j<=J;j++){assert(a[j]>=b.a[j]);ret.a[j]=a[j]-b.a[j];}
    return ret;
 }
};
struct PInfo{
  int p;U num,den;
  PInfo(int x):p(x),num(1000*(p-1)),den(p*frac(p)-1000){}
};
struct Block{
   U d,prob;
   int tier,nfac,fac[9],power[9],suff[10],parent[9];
   U alpha=0;
   V16* y=nullptr;
};
struct Node{
 int id,idx;
 Poly mass;
};
vector<U> lin;
U aTot=0;
// Jensen lattice for tau(B*e), interpolate (v+1)/(v+l+1) in 2^-j.
const int TailP=15;
struct Gen {
 vector<PInfo> R;
 int n;
 U zero=PROB;
 Poly id;
 struct List{ Poly a[8][TailP+1]; };
 vector<List> prob;
 vector<vector<Poly>> tmp;
 vector<vector<unsigned char>> init;
 vector<int> base;
 static inline Poly mul(const Poly &a,const Poly &b){
    W accum[J+1]={};
    W ax=0,bx=0;
    for(int k=0;k<=J;k++){ax+=a.a[k];bx+=b.a[k];}
    assert(ax<16*PROB&&bx<16*PROB);
    for(int k=0;k<=J;k++)if(a.a[k]){
       U h=a.a[k];
       for(int j=0;j<J-k;j++)accum[j+k]+=W(h)*b.a[j];
       for(int j=J-k;j<=J;j++)accum[J]+=W(h)*b.a[j];
    }
    Poly u;
    for(int k=0;k<=J;k++)u.a[k]=upq(accum[k],PROB);
    return u;
 }
 Gen(int q){
    id.a[0]=PROB;
    for(int p:primes)if(p>=13&&p<q){
       R.emplace_back(p);U t=p*frac(p);
       zero=upq(W(zero)*(t-1000),t);
    }
    zero=upq(W(zero)*1000,q*frac(q));
    n=R.size();prob.resize(n);base.resize(n,1);
    tmp.resize(n+1);init.resize(n+1);
    for(int i=1;i<=n;i++){tmp[i].resize(i);init[i].resize(i);}
    for(int i=0;i<n;i++){
       auto [p,num,den]=R[i];
       for(int v=0;v<=7;v++){
          Poly *a=prob[i].a[v];U z=v?PROB:upq(W(PROB)*num,den);
          for(int l=1;l<TailP;l++){
             z=upq(z,p);
             int A=l+v+1,E=v+1,k=0;
             while(2*E<=A)E*=2,k++;
             a[l].a[k]=upq(W(z)*(2*E-A),A);
             a[l].a[k+1]=upq(W(z)*(2*A-2*E),A);
          }
          a[TailP].a[J]=upq(z,p-1);
          for(int l=TailP-1;l>0;l--)a[l].add(a[l+1]);
          a[0]=a[1];a[0].add(id);
       }
    }
 }
 const Poly& seg(int a,int b){
    if(a==b)return id;
    if(init[b][a])return tmp[b][a];
    init[b][a]=1;
    tmp[b][a]=mul(prob[a].a[0][0],seg(a+1,b));
    return tmp[b][a];
 }
 int cut(int i,U cap){
    int l=1,p=R[i].p;
    while(cap>=U(p)&&l<TailP){cap/=p;l++;}
    return l;
 }
 // First nonzero factor comes from [a,b), all unmarked.
 Poly first(int a,int b,U cap){
    if(a==b)return {};
    int j=a;
    while(j<b&&R[j].p<=cap)j++;
    Poly r=seg(j,b).diff(id);
    for(int i=a;i<j;i++)r.add(mul(prob[i].a[0][cut(i,cap)],seg(i+1,b)));
    return r;
 }
 void split(const Block& x,U cap,Poly* f){
    Poly tail=id;
    for(int k=x.nfac;k>=0;k--){
       int a=(k?x.fac[k-1]+1:0),b=k==x.nfac?n:x.fac[k];
       Poly right=tail;
       if(k==x.nfac)f[k]=id;
       else{
          int v=x.power[k];assert(v>=1&&v<=7);
          auto* z=prob[b].a[v];
          f[k]=mul(z[cut(b,cap)],tail);
          right=mul(z[0],tail);
       }
       if(a<b)f[k].add(mul(first(a,b,cap),right));
       if(k)tail=(a==b)?right:mul(seg(a,b),right);
    }
 }
};
struct Run {
 Gen g; int q;
 vector<Block> A;
 unordered_map<U,int> at;
 vector<vector<Node>> actions;
 vector<V16> hold;
 Run(int prime):g(prime),q(prime){}
 void enumerate(Block x){
    A.push_back(x);
    int last=x.nfac?x.fac[x.nfac-1]:-1;
    for(int r=max(last,0);r<g.n;r++){
       auto [p,m,h]=g.R[r];if(x.d*p>M/q)break;
       Block y=x;y.d*=p;
       if(last==r){
          y.power[y.nfac-1]++;y.prob=upq(y.prob,p);
       }else{
          assert(y.nfac<9);y.fac[y.nfac]=r;y.power[y.nfac++]=1;
          y.prob=upq(W(y.prob)*m,h*p);
       }
       enumerate(y);
    }
 }
 void apply(int idx,int top,U w){
    auto &x=A[idx];x.alpha=checked(x.alpha,w);
    for(int i=0;i<x.nfac&&x.fac[i]<=top;i++)apply(x.parent[i],x.fac[i],w);
 }
 void build(){
    Block x{};x.d=1;x.prob=g.zero;enumerate(x);
    sort(A.begin(),A.end(),[](const auto& a,const auto& b){return a.d<b.d;});
    actions.resize(g.n+1);
    size_t len=0;
    for(int i=0;i<(int)A.size();i++){
       auto &x=A[i];at[x.d]=i;
       x.tier=phase(q*x.d);len+=phases[x.tier].len;
       x.suff[x.nfac]=1;
       for(int k=x.nfac-1;k>=0;k--){
          x.parent[k]=at.at(x.d/g.R[x.fac[k]].p);
          x.suff[k]=x.suff[k+1]*(x.power[k]+1);
       }
    }
    hold.resize(len);size_t cur=0;
    for(auto&x:A){
       x.y=hold.data()+cur;cur+=phases[x.tier].len;
       assert((U)X[phases[x.tier].len-1].x<(UINT64_MAX-1)/(q*x.d));
       assert(U(x.suff[0])*phases[x.tier].maxD<65536);
    }
    for(int i=(int)A.size()-1;i>=0;i--){
       auto &x=A[i];
       Poly table[10];g.split(x,M/(q*x.d),table);
       int l=0;
       for(int k=0;k<=x.nfac;k++){
          int h=k==x.nfac?g.n:x.fac[k]+1;
          Poly f=table[k];
          U sum=0;
          for(auto &v:f.a){
             W n=W(x.prob)*v;
             static_assert(W(PROB)*PROB/ONE==W(1)<<64);
             v=U(n>>64)+bool(U(n));sum=checked(sum,v);
          }
          actions[l].push_back({i,k,f});
          if(sum)apply(i,l-1,sum);
          l=h;
       }
    }
    for(auto &v:actions)reverse(v.begin(),v.end());
 }
 void load(bool verify){
    for(auto &x:A){
       auto &ph=phases[x.tier];
       U n=q*x.d;
       raw.eval(n,x.tier,x.y);
       if(verify&&x.d<=80){
          for(int i=0;i<ph.len;i++){
             U y=n*X[i].x+1;
             bool ok=true;
             for(int p:primes){if(p>997||p>=2*n+1)break;if(y%p==0){ok=false;break;}}
             if(y<(1ULL<<50))ok=ok&&fermat(y);
             assert(ok==x.y[i]);
          }
       }
       aTot=checked(aTot,x.alpha);
       for(int i=0;i<ph.len;i++)if(x.y[i])lin[i]+=x.alpha;
       ph.rem[n%1155]=checked(ph.rem[n%1155],x.alpha);
       for(auto [i,j]:ph.pred)x.y[i]+=x.y[j];
    }
 }
 void cost(){
   // A degree J or larger pays undiscounted linear cost.
   U lookup[6000];
   U H=U(delta1000)*(q-1);
   for(int l=0;l<=g.n;l++)for(const auto &t:actions[l]){
      Block &x=A[t.id];int k=t.idx;
      auto &ph=phases[x.tier];
      if(k){
         auto *src=A[x.parent[k-1]].y;
         for(int j=0;j<ph.len;j++)x.y[j]+=src[j];
      }
      U den=1000*x.suff[k];int lim=H/den+1;
      U slope=0;for(int j=0;j<J;j++)slope=checked(slope,t.mass.a[j]);
      if(!slope)continue;
      U base=0;int lo=0;
      for(int j=J-1;j>=0;j--){
          U denom=den<<j;
          int hi=H/denom;
          if(lo<=hi){
             assert(W(base)+W(slope)*hi<=UINT64_MAX);
             for(int y=lo;y<=hi;y++)lookup[y]=base+slope*y;
             lo=hi+1;
          }
          U w=t.mass.a[j];
          base=checked(base,flq(W(H)*w,denom));
          slope-=w;
      }
      assert(lo==lim&&lim<6000);lookup[lim]=base;
      for(int j=0;j<ph.len;j++){
         U v=lookup[min(lim,(int)x.y[j])];
         ph.discount[j]=checked(ph.discount[j],v);
      }
   }
 }
};
constexpr U R=1ULL<<60,unit=10000000000000000ULL;
void report(){
   vector<W> z(lin.begin(),lin.end());
   for(auto &ph:phases){
      U cache[1155]={};
      for(int r=0;r<1155;r++)if(ph.rem[r])for(int u=0;u<1155;u++)
         if(gcd(1+r*u,1155)==1)cache[u]+=ph.rem[r];
      for(int j=ph.len;j<(int)X.size();j++)z[j]+=cache[X[j].x%1155];
      for(auto [i,j]:zetapairs)ph.discount[i]=max(ph.discount[i],ph.discount[j]);
   }
   for(auto [i,j]:zetapairs)z[i]+=z[j];
   W cells[96]={};
   U dused[96]={};
   for(int j=0;j<(int)X.size();j++){
      auto &x=X[j];
      U denom=77*x.x;
      U w=upq(W(R)*16,denom);
      dused[x.c]=checked(dused[x.c],flq(W(R)*16,denom)*x.cnt);
      for(auto &ph:phases){assert(z[j]>=ph.discount[j]);z[j]-=ph.discount[j];}
      W a=z[j]*w;
      assert(a/w==z[j]&&cells[x.c]<=~W(0)-a);
      cells[x.c]+=a;
   }
   W sum=0;U err=0;
   int i=0;
   cout<<unit<<" "<<M<<" 1155 "<<delta1000<<" 0\n";
   for(int a=1;a<=4;a++)for(int b=0;b<=2;b++)
   for(int c=0;c<=1;c++)for(int d=0;d<=1;d++)for(int e=0;e<=1;e++,i++){
      int wt2[]={4,2,1,1},wt3[]={6,2,1};
      int e2[]={1,2,3,5},e3[]={2,4,7};
      U m=wt2[a-1]*wt3[b]*(c?1:4)*(d?1:6)*(e?1:10);
      U num=e2[a-1]*e3[b]*(c?9:4)*(d?13:6)*(e?21:10);
      U dtotal=upq(W(R)*m*num,GRID*2*4*6*10);
      assert(dtotal>=dused[i]);
      W loss=W(aTot)*(dtotal-dused[i]);
      U s=upq(W(upq(cells[i]+loss,ONE))*unit,R);
      err+=upq(W(upq(loss,ONE))*unit,R);
      sum+=s;
      cout<<a<<" "<<b<<" "<<c<<" "<<d<<" "<<e<<" "<<s<<" 0\n";
   }
   cerr<<setprecision(11)<<"aTot="<<aTot*1./ONE<<" eval="<<raw.ntest<<" tail="<<(double)err/unit<<" total="<<(double)sum/unit<<endl;
}
int main(int argc,char**argv){
 if(argc<6){cerr<<"near273 Q1 Q2 cutoff delta1000 fast [verify]\n";return 1;}
 int lo=atoi(argv[1]),hi=atoi(argv[2]);M=stoull(argv[3]);delta1000=atoi(argv[4]);fast=atoi(argv[5]);
 assert(lo>=103&&hi<5003&&lo<=hi&&M>=hi&&M<=50000000000ULL&&delta1000>0&&delta1000<=500);
 init();lin.resize(X.size());U seen=0;
 auto t=clock();int k=0;
 for(int q:primes)if(q>=lo&&q<=hi){
    Run f(q);f.build();f.load(argc>6);f.cost();seen+=f.A.size();k++;
    if(k%25==0)cerr<<q<<" "<<seen<<" "<<1.*(clock()-t)/CLOCKS_PER_SEC<<"s"<<endl;
 }
 report();cerr<<"n="<<seen<<" secs="<<(clock()-t)*1./CLOCKS_PER_SEC<<endl;
}

