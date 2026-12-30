// Backward distortion on p=13,...,101. Shares only the prime screen and state types.
#define main original_early
#include "additive/early_bound.cpp"
#undef main
constexpr u64 F=1000000000000ULL;
struct Box{u64 l=0,h=0,d=0;};
inline u64 roundRatio(u128 x,u64 y,bool up){return up?ce(x,y):fl(x,y);}
inline u64 value(u64 s,u64 L,u64 delta,bool up){
  if(s<delta&&L<=F-s)return roundRatio((u128)F*L,F-s,up);
  return roundRatio((u128)F*(L+s-delta),F-delta,up);
}
inline u64 saving(u64 s,u64 L,u64 delta){
  if(s>=delta)return 0;
  return (u128)F*(delta-s)*min(L,F-s)/((u128)(F-delta)*(F-s));
}
int main(int argc,char**argv){
  const u64 M=argc>=2?stoull(argv[1]):100000000;
  const int last=25,first=5;
  assert(M>=100&&M<=100000000000ULL);
  auto t0=chrono::steady_clock::now();
  auto elapsed=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  X.reserve(M>1000000000?18500000:100000);
  X.push_back({2,1,0,0,0,0,0});
  for(int i=0;i<=last;i++){
    int p=pp[i],n=X.size();L[i].n=n;
    if(i==last)break;
    vector<int> link(n);for(int j=0;j<n;j++)link[j]=j;
    for(u64 power=1;power<=M/p;){
      power*=p;int prev=X.size();L[i].start.push_back(prev);int e=L[i].start.size();
      for(int j=0;j<n;j++){
        auto x=X[j];
        if(x.v>M/power)continue;
        auto cell=short(x.cell+(i==0?min(e,3)*24:i==1?min(e,2)*8:i<5?1<<(4-i):0));
        X.push_back({x.v*power,x.div*(e+1),0,0,j,link[j],cell});
        link[j]=X.size()-1;
      }
      if((int)X.size()==prev)break;
    }
    L[i].start.push_back(X.size());
  }
  cerr<<"size "<<X.size()<<" start "<<elapsed()<<"\n";
  vector<Box> B(X.size());
  vector<u64> z(X.size());
  vector<int> loc(X.size()),mapx(X.size());
  u64 tail=0;
  for(int i=last;i>=first;i--){
    int q=pp[i],n=L[i].n;
    u64 delta=F/1000*th[i];
    vector<u64> powers;for(u64 k=q;;k*=q){powers.push_back(k);if(k>=1000000)break;}
    u64 Q=powers.back();
    for(int j=0;j<n;j++){
      auto &x=X[j];u64 w=0;
      for(auto power:powers)if(good(x.v*power+1))w+=Q/power;
      z[j]=w;
    }

    for(int t=i-1;t>=0;t--){
      auto &l=L[t];fill(loc.begin(),loc.begin()+l.n,-1);
      for(int v=l.n;v<L[t+1].n;v++){loc[v]=X[v].prev;z[v]+=z[loc[v]];}
      for(int u=t+1;u<i;u++){
        auto &h=L[u];
        for(size_t k=0;k+1<h.start.size();k++){
          int left=h.start[k],right=h.start[k+1];
          for(int v=left;v<right;v++)mapx[X[v].parent]=v;
          for(int v=left;v<right;v++){
            int old=loc[X[v].parent];
            loc[v]=(old<0?-1:mapx[old]);
            if(old>=0)z[v]+=z[loc[v]];
          }
        }
      }
    }
    vector<u64> ll(n),lh(n),dd(n);
    vector<int> far(n,-1);
    if(i<last){
      u64 power=q;
      auto& h=L[i];
      for(size_t k=0;k+1<h.start.size();k++){
        power*=q;
        for(int v=h.start[k];v<h.start[k+1];v++){
          int j=X[v].parent;
          auto f=B[v],a=B[j];far[j]=v;
          assert(f.h>=a.l);
          if(f.l>a.h)ll[j]+=fl((u128)(f.l-a.h)*(q-1),power);
          lh[j]+=ce((u128)(f.h-a.l)*(q-1),power);
          dd[j]+=fl((u128)f.d*(q-1),power);
        }
      }
    }
    for(int j=0;j<n;j++){
      auto &x=X[j];auto &a=B[j];
      u64 b=Q*(q-1);
      u128 c=((u128)z[j]*(q-1)+x.div)*F;
      u64 s0=fl(c,b),s1=ce(c,b),power=q;int k=0;
      while(power<=M/x.v){power*=q;k++;}
      if(k&&i<last){
        assert(far[j]>=0);
        auto f=B[far[j]];
        if(f.l>a.h)ll[j]+=fl(f.l-a.h,power);
        lh[j]+=ce(f.h-a.l,power);
      }
      lh[j]+=ce((u128)x.div*tail*q,power*(q-1));
      assert(lh[j]>=ll[j]);
      u64 u=(F-delta)*q;
      a.d=fl((u128)a.d*(u-F)+(u128)dd[j]*F*q,u)+saving(s1,ll[j],delta);
      a.l+=value(s0,ll[j],delta,false);
      a.h+=value(s1,lh[j],delta,true);
      assert(a.l<=a.h&&a.h<=5000000*F);
    }
    tail+=ce((u128)(tail+F)*F,(F-delta)*(q-1));
    cerr<<q<<" "<<n<<" "<<elapsed()<<'\n';
  }
  u64 save[96]={},total=0;
  long double lower=0,upper=0;
  for(int j=0;j<L[first].n;j++){
    auto& x=X[j];
    save[x.cell]+=fl((u128)B[j].d*16*(S/F),77*x.v);
    lower+=16.L*B[j].l/F/(77*x.v);upper+=16.L*B[j].h/F/(77*x.v);
  }
  cout<<S<<' '<<M<<" 26 101 0\n";
  weights(0,0,0,0,0,[&](int a,int b,int c,int d,int e,int j){
    cout<<a+1<<' '<<b<<' '<<c<<' '<<d<<' '<<e<<" "<<save[j]<<" 0\n";
    total+=save[j];
  });
  if(argc>=3){
    ofstream f(argv[2]);assert(f);
    f<<S<<' '<<M<<" 26 101 0\n";
    for(int m=0;m<4;m++){
      u64 cut[96]={};
      for(int j=0;j<L[first].n;j++){
        auto &x=X[j];
        int e=x.v%16?1:2*(int((x.v%32)==0)==(m&1));
        int b=x.v%9?(m&2?1:2):3*(int((x.v%27)==0)==((m>>1)&1));
        cut[x.cell]+=fl((u128)B[j].d*16*e*b*(S/F),77*x.v*6);
      }
      weights(0,0,0,0,0,[&](int a,int b,int c,int d,int e,int j){
        f<<a+1<<' '<<b<<' '<<c<<' '<<d<<' '<<e<<" "<<cut[j]<<" 0\n";
      });
    }
  }
  cerr.precision(13);cerr<<"total discount "<<total/(double)S<<" new partial "<<lower<<" "<<upper<<"\n";
}

