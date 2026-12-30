// Variant of ../graphs/exacttransfer.cpp splitting overflow masks on 2,3,5.
// C++17. No floating point is used in any price or capacity.
#include <bits/stdc++.h>
using namespace std;
using u64=uint64_t; using u128=__uint128_t;
constexpr int P[]={2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101};
constexpr int T[]={0,0,0,0,0,326,300,267,339,328,301,327,313,339,329,324,319,335,345,352,342,348,352,348,363,371};
constexpr int N=55440;
constexpr u64 WS=10000000000ULL,FS=1000000000000000ULL;
constexpr u128 PS=(u128)10000000*FS,CS=(PS/FS)*WS*N;
using Cell=array<u64,96>;using Wide=array<u128,96>;
int D[96];vector<int> divs[96];
string st(u128 a){if(!a)return "0";string z;while(a){z.push_back('0'+a%10);a/=10;}reverse(z.begin(),z.end());return z;}
u128 ceildiv(u128 a,u128 d){return a/d+(a%d!=0);}
inline u64 cap(u64 w,u128 p){return (u64)((p*w)/CS);}
bool good(u64 y){
 for(int j=1;j<25;j++)if(y%P[j]==0)return y==P[j];
 u64 x=1,b=2;
 for(u64 v=y-1;v;v>>=1){
   if(v&1)x=((u128)x*b)%y;
   b=((u128)b*b)%y;
 }
 return x==1;
}
u64 activation(int q,u64 d,u64 Dq){
 assert(d<=100000000000ULL);
 u64 a=1;
 for(u64 v=q;;v*=q){
  assert((u128)d*v+1<=(u128)ULLONG_MAX);
  if(good(v*d+1))a+=Dq/v;
  if(v>=1000000)break;
 }
 return a;
}
struct Law{
 u128 lo=16*PS/77,hi=ceildiv(16*PS,77);
 void scale(u64 a,u64 b){lo=lo*a/b;hi=ceildiv(hi*a,b);}
};
struct Single{
 static constexpr int src=288,snk=289,n=290,maxe=7000;
 int head[n],level[n],ptr[n],to[maxe],nxt[maxe],edges;
 u64 amt[maxe];
 void init(){memset(head,-1,sizeof(head));edges=0;}
 void add(int a,int b,u64 c){
   if(!c)return;
   assert(edges+2<=maxe);
   to[edges]=b;amt[edges]=c;nxt[edges]=head[a];head[a]=edges++;
   to[edges]=a;amt[edges]=0;nxt[edges]=head[b];head[b]=edges++;
 }
 bool bfs(){
   int Q[n];int b=0,e=0;memset(level,-1,sizeof(level));level[src]=0;Q[e++]=src;
   while(b<e){int u=Q[b++];
      for(int a=head[u];a>=0;a=nxt[a])if(amt[a]&&level[to[a]]<0){
         int v=to[a];level[v]=level[u]+1;Q[e++]=v;
      }
   } return level[snk]>=0;
 }
 u64 dfs(int x,u64 c){
    if(x==snk)return c;
    for(int &i=ptr[x];i>=0;i=nxt[i]){
       int v=to[i];if(!amt[i]||level[v]!=level[x]+1)continue;
       u64 f=dfs(v,min(c,amt[i]));if(!f)continue;
       amt[i]-=f;amt[i^1]+=f;return f;
    }
    level[x]=-1;return 0;
 }
 u64 flow(){
    u64 sum=0;while(bfs()){
       memcpy(ptr,head,sizeof(head));
       while(auto f=dfs(src,~u64(0)))sum+=f;
    }
    return sum;
 }
};
Single G;

struct Net{
 struct Edge{int v;long long c;};
 vector<vector<int>> adj;
 vector<Edge> E;
 vector<int> level,ptr,rank=vector<int>(2,-1);
 Net(int n=2):adj(n){}
 int node(int r=-1){rank.push_back(r);adj.emplace_back();return adj.size()-1;}
 
 void edge(int a,int b,long long c){
    if(c<=0)return;
    adj[a].push_back(E.size());E.push_back({b,c});
    adj[b].push_back(E.size());E.push_back({a,0});
 }
 bool bfs(){
    int n=adj.size();
    level.assign(n,-1);level[0]=0;
    vector<int> Q;Q.reserve(n);Q.push_back(0);
    for(size_t j=0;j<Q.size();j++){
       int x=Q[j];
       if(level[1]>=0&&level[x]>=level[1])break;
       for(int i:adj[x]){
          auto e=E[i];
          if(e.c>0&&level[e.v]<0){level[e.v]=level[x]+1;Q.push_back(e.v);}
       }
    }
    return level[1]>=0;
 }
 long long dfs(int v,long long cap){
    if(v==1)return cap;
    for(int&j=ptr[v];j<(int)adj[v].size();j++){
       int i=adj[v][j];auto&e=E[i];
       if(!e.c||level[e.v]!=level[v]+1)continue;
       auto f=dfs(e.v,min(cap,e.c));
       if(f){e.c-=f;E[i^1].c+=f;return f;}
    }
    level[v]=-1;return 0;
 }
 u64 maxflow(){
    long long ans=0;
    while(bfs()){ptr.assign(adj.size(),0);while(auto f=dfs(0,LLONG_MAX))ans+=f;}
    return ans;
 }
};

constexpr int NC=384; int offset=0;
struct Term{int g,x;u64 w;};
u64 singleflow(const Wide&labels,const Wide&h,const Cell&W0,const Cell&W1){
    G.init();
    for(int e=0;e<96;e++)if(h[e]){
       u64 a=cap(W0[e],h[e]),b=cap(W1[e],h[e]);
       if(!a&&!b)continue;
       G.add(288,e+96,a);G.add(e+192,289,b);
       for(auto g:divs[e]){
          if(a)G.add(e+96,g,cap(W0[e],labels[g]));
          if(b)G.add(g,e+192,cap(W1[e],labels[g]));
       }
    }
    return G.flow();
}
void jointadd(Net&G,const vector<Term>&items,const Cell&A,const Wide&h,
    const Cell&W0,const Cell&W1,u128 pr,u64 den){
    vector<u128> X;
    for(auto it:items)X.push_back(pr*it.w/den);
    for(int e=0;e<96;e++)if(h[e]){
       u64 a=cap(W0[e],h[e]),b=cap(W1[e],h[e]);
       if(!a&&!b)continue;
       int y=G.node(e+offset),z=G.node(e+offset);
       G.edge(0,y,a);G.edge(z,1,b);
       u64 d=0;
       for(int i:divs[e])d+=A[i];
       for(size_t j=0;j<items.size();j++){
          auto t=items[j];if(D[e]%D[t.g])continue;
          G.edge(y,t.x,cap(W0[e],X[j]));
          G.edge(t.x,z,cap(W1[e],X[j]));
          assert(d>=t.w);d-=t.w;
       }
       G.edge(y,z,cap(min(W0[e],W1[e]),pr*d/den));
    }
}
using Transfer=array<array<u64,NC>,NC>;
template<size_t k> void match_hubs(Transfer& M, array<long long,k>&a,array<long long,k>&b, int base=0){
 long long di=0;
 for(int i=0;i<(int)k;i++){
   auto c=min(a[i],b[i]);M[base+i][base+i]+=c;a[i]-=c;b[i]-=c;di+=a[i]-b[i];
 }
 if(di!=0){cerr<<"unbalanced "<<di;exit(5);}
 int i=0,j=0;
 while(i<(int)k&&j<(int)k){
    if(!a[i]){i++;continue;}
    if(!b[j]){j++;continue;}
    auto x=min(a[i],b[j]);M[base+i][base+j]+=x;a[i]-=x;b[j]-=x;
 }
}
void singles(Transfer&M){
 for(int g=0;g<96;g++)if(G.head[g]>=0){
    array<long long,96> left={},right={};
    for(int k=G.head[g];k>=0;k=G.nxt[k]){
       if(k&1)left[G.to[k]-96]+=G.amt[k];
       else right[G.to[k]-192]+=G.amt[k^1];
    }
    match_hubs(M,left,right,offset);
 }
}
struct Bucket{int q;vector<pair<int,u64>> pairs[2];u64 val;};
vector<Bucket> buckets;
void jointmatch(Transfer&M,const Net&net,int q,int nshared){
 for(int j=2;j<(int)net.adj.size();j++){
   auto &I=net.adj[j];
   if(net.rank[j]>=0){
      for(auto i:I)if(!(i&1)&&net.rank[net.E[i].v]>=0)
         M[net.rank[j]][net.rank[net.E[i].v]]+=net.E[i^1].c;
      continue;
   }
   array<long long,NC> left={},right={};
   for(auto i:I){
      if(i&1)left[net.rank[net.E[i].v]]+=net.E[i].c;
      else right[net.rank[net.E[i].v]]+=net.E[i^1].c;
   }
   u64 z=accumulate(left.begin(),left.end(),0ULL);
   assert(z==accumulate(right.begin(),right.end(),0ULL));
   if(j<nshared && z>0){
      buckets.emplace_back();
      auto& t=buckets.back();t.q=q;t.val=z;
      for(int i=0;i<NC;i++){
        if(left[i])t.pairs[0].push_back({i,left[i]});
        if(right[i])t.pairs[1].push_back({i,right[i]});
      }
   }else match_hubs(M,left,right);
 }
}


int main(int argc,char**argv){
 int lim=argc>1?atoi(argv[1]):1500000,last=argc>2?atoi(argv[2]):25;
 int shared=argc>3?atoi(argv[3]):16,gate=argc>4?atoi(argv[4]):5000;
 assert(lim>=1&&lim<=1500000&&last<=25&&last>=5);

 array<Cell,4> W0s,W1s;
 for(int m=0;m<4;m++){
   auto&W0=W0s[m];auto&W1=W1s[m];for(auto&x:W0)cin>>x;for(auto&x:W1)cin>>x;
   assert(cin);
   assert(accumulate(W0.begin(),W0.end(),0ULL)+accumulate(W1.begin(),W1.end(),0ULL)<=10000*WS);
 }
 int m=0;
 for(int a=2;a<=16;a*=2)for(int b=1;b<=9;b*=3)for(int c=1;c<=5;c*=5)
 for(int d=1;d<=7;d*=7)for(int e=1;e<=11;e*=11)D[m++]=a*b*c*d*e;
 for(int i=0;i<96;i++)for(int j=0;j<96;j++)if(D[i]%D[j]==0)divs[i].push_back(j);
 static Transfer total={};Wide Hs[4]={},Us[4]={};u128 reward=0;u64 flow=0;
 auto start=chrono::steady_clock::now();
 auto clock=[&](){return chrono::duration<double>(chrono::steady_clock::now()-start).count();};
 Law base;
 for(int qi=5;qi<=last;qi++){
  int q=P[qi];u64 lastpow=q;
  while(lastpow<1000000)lastpow*=q;
  u64 Dq=lastpow*(q-1),den=Dq*(1000-T[qi]),th=Dq*T[qi];
  vector<int> allowed(lim+1,1);
  for(int p=2;p<=lim;p++)if(allowed[p]==1){
    if(p>=q){for(int j=p;j<=lim;j+=p)allowed[j]=0;}
    else{for(int j=p;j<=lim;j+=p)allowed[j]=2;}
  }
  vector<int> idx(lim+1,-1),V;
  for(int t=1;t<=lim;t++)if(allowed[t]){idx[t]=V.size();V.push_back(t);}
  size_t nv=V.size();vector<Cell>B(nv);
  for(int j=0;j<(int)nv;j++){
    int v=V[j];
    for(int k=0;k<96;k++)if(gcd(v,N/D[k])==1)
       B[j][k]=activation(q,(u64)v*D[k],Dq);
  }
  static Transfer matched,alt;memset(&matched,0,sizeof(matched));memset(&alt,0,sizeof(alt));Net net;vector<vector<Term>> shares;
  for(int j=0;j<(int)nv&&V[j]<=shared;j++){
    shares.emplace_back();
    for(int k=0;k<96;k++)if(B[j][k]*10000>=Dq)
        shares.back().push_back({k,net.node(),B[j][k]});
  }
  for(int r=0;r<qi;r++)for(int j=0;j<(int)nv;j++)if(V[j]%P[r]==0){
    auto &src=B[idx[V[j]/P[r]]];auto &dst=B[j];for(int k=0;k<96;k++)dst[k]+=src[k];
  }
  int nshared=net.adj.size();u64 independent=0,rest=0;
  u128 paid=0;
  for(int j=0;j<(int)nv;j++){
    Wide h={},labels={};
    int v=V[j];Law prob=base;
    int mask=(v%2==0)+2*(v%3==0);
    offset=mask*96;
    auto&W0=W0s[mask];auto&W1=W1s[mask];auto&H=Hs[mask];auto&U=Us[mask];
    for(int r=5;r<qi;r++)if(v%P[r]==0)
       prob.scale((P[r]-1)*1000,P[r]*(1000-T[r])-1000);
    prob.scale(1,v);
    for(int e=0;e<96;e++){
       u64 x=0;
       for(auto i:divs[e])x+=B[j][i];x*=1000;
       labels[e]=prob.lo*B[j][e]*1000/den;
       if(x<=th)continue;
       h[e]=prob.lo*(x-th)/den;
       H[e]+=h[e];
       u128 obj=ceildiv(prob.hi*(x-th),den);U[e]+=obj;paid+=obj*(W0[e]+W1[e]);
    }
    if(!h[95])continue;
    u64 f=singleflow(labels,h,W0,W1);
    if(V[j]<=gate&&net.E.size()<6400000){
      vector<Term> items;
      for(int l=0;l<(int)shares.size();l++)if(V[j]%V[l]==0)
         items.insert(items.end(),shares[l].begin(),shares[l].end());
      Cell remain=B[j];
      for(auto t:items){
        assert(t.w<=remain[t.g]);remain[t.g]-=t.w;
      }
      for(int g=0;g<96;g++)if(remain[g])items.push_back({g,net.node(),remain[g]});
      jointadd(net,items,B[j],h,W0,W1,prob.lo*1000,den);
      independent+=f;if(f)singles(alt);
    }else{rest+=f;if(f)singles(matched);}
  }
  u64 joint=net.maxflow();u64 score=rest+max(joint,independent);
  size_t lastind=buckets.size();
  if(joint>=independent)jointmatch(matched,net,q,nshared);
  u64 check=0;
  for(int i=0;i<NC;i++)for(int j=0;j<NC;j++){
     u64 v=matched[i][j]+(joint>=independent?0:alt[i][j]);
     total[i][j]+=v;check+=v;
  }
  for(size_t j=lastind;j<buckets.size();j++)
     check+=buckets[j].val;
  assert(check==score);
  reward+=paid;flow+=score;
  cout<<q<<' '<<nv<<' '<<st(paid)<<' '<<score<<' '<<joint<<' '<<independent<<endl;
  cerr<<"q "<<q<<" vertices "<<nv<<" edges "<<net.E.size()/2<<" seconds "<<clock()<<"\n";
  base.scale(q*(1000-T[qi])-1000,q*(1000-T[qi]));
 }
 cout<<st(reward)<<" "<<flow<<"\n";
 for(auto&H:Hs){for(auto x:H)cout<<st(x)<<" ";cout<<endl;}
 for(auto&U:Us){for(auto x:U)cout<<st(x)<<" ";cout<<endl;}
 for(int i=0;i<NC;i++)for(int j=0;j<NC;j++)if(total[i][j])cout<<i<<' '<<j<<' '<<total[i][j]<<'\n';
 cout<<"buckets "<<buckets.size()<<"\n";
 for(auto&b:buckets){cout<<b.q;
    for(auto&row:b.pairs){cout<<" "<<row.size();for(auto [i,v]:row)cout<<" "<<i<<" "<<v;}
    cout<<"\n";
 }
}
