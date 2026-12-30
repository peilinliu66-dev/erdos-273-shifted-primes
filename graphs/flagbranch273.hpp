// Numerical experiment only: projected 144-address box and parity allocations.
#define main oldmain
#define applygroup legacy_applygroup
#include "boxbound.cpp"
#undef applygroup
#include "flagfees273.hpp"
// For a mixed group with p exactly to the first power:
// if a base address has only one available first digit of p, its label
// is either impossible there or puts no further constraint on that axis.
int drops(const Group&g){return (g.addr-1)/55440;}
int actualmask(const Group&g,int i){
    int single=(depcount[i]==1?4:0)|(rowcount[i]==1?8:0)|(colcount[i]==1?16:0);
    return g.mask&~(single&drops(g));
}
void applygroup(int d,int a,vector<Remap>&save,bool undo=false){
    auto &g=groups[d];int p=__builtin_ctz(g.mask);
    if(!undo){
        save.clear();save.reserve(g.fiber[a].size());
        for(int i:g.fiber[a]){
            u64 old=surv[p][i];if(!old)continue;
            u64 fee=g.lo/g.den[i],now=old>fee?old-fee:0;
            save.push_back({i,old,now,{}});
            auto&r=save.back();surv[p][i]=now;
            for(int u=0;u<32;u++)if(!(u&g.mask)){
                u64 x=cur[u][i];r.old[u]=x;
                cur[u][i]=((u128)x*now+old-1)/old;
            }
        }
    }
    for(int j:g.affected){
        auto&t=groups[j];
        for(auto&r:save){
            int i=r.index,z=actualmask(t,i),v=t.den[i];
            if(z&g.mask)continue;
            u64 delta=cap::cost(j,i,r.old[z])-cap::cost(j,i,cur[z][i]);
            if(undo)t.cost[t.bin[i]]+=delta;else t.cost[t.bin[i]]-=delta;
        }
    }
    if(undo)for(auto&r:save){
        surv[p][r.index]=r.ratio_old;
        for(int u=0;u<32;u++)if(!(u&g.mask))cur[u][r.index]=r.old[u];
    }
}


#undef main
using Row=array<double,96>;
Row K,mu,rem;
double eps;
struct Sparse{vector<pair<int,double>> A;};
vector<Sparse> carry;
struct PairRows{Sparse a,b;};
vector<PairRows> pairflows;
Row extra0{},extra1{};
vector<int> lower_order,upper_targets[96];
void init_transport(){
 for(int i=0;i<96;i++){
    lower_order.push_back(i);
    for(int j=i+1;j<96;j++)
      if(i/24<=j/24&&i/8%3<=j/8%3&&((i%8)&(j%8))==i%8)upper_targets[i].push_back(j);
    sort(upper_targets[i].begin(),upper_targets[i].end(),[](int a,int b){return rem[a]<rem[b];});
 }
 sort(lower_order.begin(),lower_order.end(),[](int a,int b){return rem[a]>rem[b];});
}
double transport(const Row &a,const Row &b){
 Row z;double gain=0.;
 for(int i=0;i<96;i++)z[i]=a[i]-b[i];
 for(int i:lower_order){
    if(z[i]==0)continue;
    for(int j:upper_targets[i])if(z[i]*z[j]<0){
       double v=min(abs(z[i]),abs(z[j]));
       gain+=v*rem[i];v=copysign(v,z[i]);z[i]-=v;z[j]+=v;
       if(z[i]==0)break;
    }
 }
 return gain;
}
void read_rows(int nr){
 init_transport();
 auto row=[](Sparse &r){int n;cin>>n;for(int j=0;j<n;j++){int i;double p;cin>>i>>p;r.A.emplace_back(i,p);}};
 if(nr>=0){
    carry.resize(nr);
    for(auto&r:carry)row(r);
 }else{
    pairflows.resize(-nr);
    for(auto&x:extra0)cin>>x;
    for(auto&x:extra1)cin>>x;
    for(auto&r:pairflows){row(r.a);row(r.b);}
 }
}
bool joint=false;
int budget=1000,mode=0;
double threshold;
inline double ge(double x){return max(x,0.);}
template<class T>void form(T*W,int code,int offset){
    static double C[2][5][4][8],mass[144][8],bins[144][8];
    for(int z=0;z<n;z++){
        double a=ge(double(depcount[z])*surv[2][z]/S-1.),
               b=ge(double(rowcount[z])*surv[3][z]/S-1.),
               c=ge(double(colcount[z])*surv[4][z]/S-1.);
        double r=double(w[z])/H/(depcount[z]*rowcount[z]*colcount[z]);
        if(!(code&1))r*=ge(2.*surv[0][z]/S-1.);
        if(!(code&2))r*=ge(1.5*surv[1][z]/S-.5);
        for(int k=0;k<8;k++)mass[z][k]=r*(k&4?1.:a)*(k&2?1.:b)*(k&1?1.:c);
    }
    for(int a=0;a<4;a++)for(int b=0;b<3;b++){
        int d=(2<<a)*(b==0?1:b==1?3:9);
        memset(bins,0,d*8*sizeof(double));
        for(int z=0;z<n;z++){
            int t=x[z]%d;for(int k=0;k<8;k++)bins[t][k]+=mass[z][k];
        }
        for(int k=0;k<8;k++)for(int s=0;s<2;s++){
          double c=0.;for(int j=s;j<d;j+=2)c=max(c,bins[j][k]);
          if(a&&b)c=max(c,C[s][a-1][b][k]+C[s][a][b-1][k]-C[s][a-1][b-1][k]);
          C[s][a][b][k]=c;
        }
    }
    for(int i=0;i<96;i++){
       int h=i%8,b=i/8%3,a=i/24;
       for(int s=0;s<2;s++)W[s][offset+i]=ge(C[s][a][b][h]-C[s][a+1][b][h]-C[s][a][b+1][h]+C[s][a+1][b+1][h]);
    }
}
struct Mask{
    using Q=array<double,384>;
    struct Cut{int i,j;double a,b;};
    vector<Cut> cuts;vector<PairRows> buckets;
    Row residual;Q total;
    void read(string file){
        ifstream src(file);for(auto &x:residual)src>>x;for(auto &x:total)src>>x;
        int n;src>>n;cuts.resize(n);
        for(auto &v:cuts)src>>v.i>>v.j>>v.a>>v.b;
        src>>n;buckets.resize(n);
        auto bind=[&](Sparse &s){
            int m;src>>m;s.A.resize(m);
            for(auto &p:s.A)src>>p.first>>p.second;
        };
        for(auto &v:buckets){bind(v.a);bind(v.b);}
        assert(src);
    }
    double fee(Q*W,Row *X){
        double ans=0.,err=0.;
        for(int i=0;i<384;i++)ans+=total[i]*(W[0][i]+W[1][i]);
        for(int i=0;i<96;i++){
            double x=max(X[0][i],X[1][i]);ans+=residual[i]*x;err=max(err,x/mu[i]);
            assert(abs(residual[i]-rem[i])<1.e-8);
        }
        for(auto &v:cuts)ans-=min(W[0][v.i]*v.a,W[1][v.j]*v.b);
        for(auto&v:buckets){
            double a=0.,b=0.;
            for(auto [i,p]:v.a.A)a+=p*W[0][i];
            for(auto [i,p]:v.b.A)b+=p*W[1][i];
            ans-=min(a,b);
        }
        return ans+eps*err-transport(X[0],X[1]);
    }
};
vector<Mask> models;
double high(double target=-1.0){
    Row W[2];double rest=0.,extra=0.;
    form(W,3,0);
    for(int i=0;i<96;i++){
       double w=max(W[0][i],W[1][i]);rest+=w*rem[i];extra=max(extra,w/mu[i]);
    }
    double value=rest+eps*extra-transport(W[0],W[1]);
    for(auto &v:carry){
        double a=0.,b=0.;
        for(auto [i,p]:v.A){a+=p*W[0][i];b+=p*W[1][i];}
        value+=max(a,b);
    }
    if(!pairflows.empty()){
       for(int i=0;i<96;i++)value+=extra0[i]*W[0][i]+extra1[i]*W[1][i];
       for(auto&v:pairflows){
          double a=0.,b=0.;
          for(auto [i,p]:v.a.A)a+=p*W[0][i];
          for(auto [i,p]:v.b.A)b+=p*W[1][i];
          value+=max(a,b);
       }
    }
    if(!models.empty()&&value>target){
        Mask::Q T[2];
        for(int z=0;z<3;z++)form(T,z,96*z);
        for(int i=0;i<96;i++)for(int s=0;s<2;s++)T[s][288+i]=W[s][i];
        for(auto &m:models){
            if(&m!=&models.front()&&value-target>.0015)break;
            value=min(value,m.fee(T,W));
            if(value<target)break;
        }
    }
    return value;
}
int first=0,step=3;
u64 symmetry=0;
int permute_address[64][144],nperm=0;
u64 moves[145][144]={},smaller[145][144]={};
void make_permutations(){
    if(nperm)return;
    auto add=[](auto fn){
       int z=nperm++;bool seen[144]={};
       for(int j=0;j<144;j++){
          int u=permute_address[z][j]=fn(j);
          assert(0<=u&&u<144&&!seen[u]);seen[u]=true;
       }
       for(int d=2;d<=144;d+=2)if(144%d==0){
          for(int j=0;j<144;j++)assert(permute_address[z][j]%d==permute_address[z][j%d]%d);
          for(int j=0;j<d;j++){
             int u=permute_address[z][j]%d;
             if(u!=j)moves[d][j]|=u64(1)<<z;
             if(u<j)smaller[d][j]|=u64(1)<<z;
          }
       }
    };
    for(int d:{2,4,8})for(int a=0;a<d;a++)
      add([=](int j){return j%d!=a?j:(j+144+(j/d%2?-1:1)*9*d)%144;});
    for(int e=0;e<2;e++)for(int d:{1,3})for(int a=0;a<d;a++)
    for(int b=0;b<3;b++)for(int c=b+1;c<3;c++)
      add([=](int j){
          if(j%2!=e||j%d!=a)return j;
          int h=(j/d)%3,q=(h==b?c:h==c?b:h);
          return (j+432+(q-h)*64*d)%144;
      });
    assert(nperm==38);
}
void symmetries(bool average=false){
    symmetry=0;
    if(!getenv("SYMMETRY")&&average)return;
    make_permutations();
    int pos[144],parent[144];fill_n(pos,144,-1);
    auto root=[&](int i){while(parent[i]!=i)i=parent[i];return i;};
    for(int i=0;i<n;i++){pos[x[i]]=i;parent[i]=i;}
    for(int z=0;z<nperm;z++){
        bool ok=true;
        for(int i=0;i<n&&ok;i++){
            int j=pos[permute_address[z][x[i]]];
            ok=j>=0&&depcount[i]==depcount[j]&&rowcount[i]==rowcount[j]&&colcount[i]==colcount[j]&&(average||w[i]==w[j]);
        }
        if(!ok)continue;
        symmetry|=u64(1)<<z;
        if(average)for(int i=0;i<n;i++)parent[root(i)]=root(pos[permute_address[z][x[i]]]);
    }
    if(average){
       u64 sum[144]={};int amount[144]={};
       for(int i=0;i<n;i++){sum[root(i)]+=w[i];amount[root(i)]++;}
       for(int i=0;i<n;i++)w[i]=sum[root(i)]/amount[root(i)];
    }
}
struct AnchorSym{
    u64 old;
    AnchorSym(int d,int a):old(symmetry){symmetry&=~moves[d][a];}
    ~AnchorSym(){symmetry=old;}
};
int dynamic_order=0;
double temp_factor=.22;
vector<int> source_ids,active_ids;
int pick_next(int d,double dist){
    if(!dynamic_order||d<max(0,dynamic_order/10))return d;
    double T=max(1.5e-4,dist*temp_factor)*H;
    int best=d;double mx=-1;
    for(int i=d;i<k;i++){
        auto &g=groups[i];
        double q=current(i);
        if(!q)continue;
        int n=0;double mass=0.;
        for(auto p:g.order){
           double b=double(upper(g.cost[p.second],g.hi));
           if(q-b>min(3.0*T,dist*H))continue;
           ++n;mass+=exp((b-q)/T);
        }
        double gain=q/log(1.5+mass);
        switch(dynamic_order%10){
         case 2:gain=q/(mass+.2);break;
         case 3:gain=q/(1+n);break;
         case 4:gain=q/(1.+.4*mass);break;
         case 5:gain=q*(g.mask==1?.55:1.)/log(1.5+mass);break;
         case 6:gain=q*(g.mask==4?1.4:g.mask==1?.55:1.)/log(1.5+mass);break;
         case 7:gain=q*(g.mask==4?1.3:g.mask==1?.75:1.)/(1.+.4*mass);break;
        }
        if(gain>mx){mx=gain;best=i;}
    }
    return best;
}
struct OrderGuard{
   int pos,choice;
   OrderGuard(int d,int j):pos(d),choice(j){
      if(!dynamic_order)return;
      if(d!=j){swap(groups[d],groups[j]);swap(source_ids[d],source_ids[j]);}
      active_ids[d]=source_ids[d];
      auto &g=groups[d];g.affected.clear();
      for(int r=d+1;r<m;r++)if(!(groups[r].mask&g.mask)||(g.mask&drops(groups[r])))g.affected.push_back(r);
   }
   ~OrderGuard(){if(pos!=choice){swap(groups[pos],groups[choice]);swap(source_ids[pos],source_ids[choice]);}}
};
double initial_loss,final_loss,margin;
int ncalc;
bool credit_enabled=true;
long long suc=0,att=0;
u64 edgesave(int d){
    if(d>=k||n>64||m>1500)return 0;
    static int winner[1500];static u64 gap[1500],address[1500];
    static bool used[1500];
    vector<int> open;
    for(int j=d;j<m;j++){
       auto &g=groups[j];
       u64 a=0,b=0;int ix=-1;
       for(auto v:g.order){
          if(v.first<=b)break;
          u64 u=g.cost[v.second];
          if(u>a){b=a;a=u;ix=v.second;}
          else b=max(b,u);
       }
       gap[j]=upper(a,g.hi)-upper(b,g.hi);
       if(gap[j]<10000000000ULL){gap[j]=0;continue;}
       winner[j]=ix;used[j]=false;
       u64 bits=0;for(int v=0;v<n;v++)if(g.bin[v]==ix)bits|=u64(1)<<v;
       address[j]=bits;open.push_back(j);
    }
    u64 save=0;
    for(int i:open){
       if(i>=k)break;
       if(!gap[i])continue;
       auto &p=groups[i];int h=__builtin_ctz(p.mask);
       for(int j:open){
          if(j<=i||used[j]||!gap[j])continue;
          auto &r=groups[j];if(r.mask&p.mask)continue;
          u64 mask=address[i]&address[j];if(!mask)continue;
          u64 amt=0;
          while(mask){
            int z=__builtin_ctzll(mask);mask&=mask-1;
            u64 v=surv[h][z];if(!v)continue;
            u64 l=p.lo/p.den[z],a=cur[actualmask(r,z)][z],b=(u128)a*min(v,l)/v;
            amt+=(a+r.den[z]-1)/r.den[z]-(a-b+r.den[z]-1)/r.den[z];
          }
          u64 gain=min({gap[i],gap[j],(u64)((u128)amt*r.hi/S)});
          if(!gain)continue;
          gap[i]-=gain;gap[j]-=gain;used[j]=true;save+=gain;
          if(!gap[i])break;
       }
    }
    return save;
}
bool search(int d,u64 total,double hi){
    nodes++;
    u64 bound=total;for(int j=d;j<m;j++)bound+=current(j);
    double gross=double(bound)/H-threshold;
    if(d&&gross+hi<0){margin=max(margin,gross+hi);return true;}
    if(!d||(d>=first&&(d-first)%step==0)||d==dep){
       ncalc++;hi=min(hi,high(-gross));
    }
    if(!d)initial_loss=gross+hi;
    if(gross+hi<0){margin=max(margin,gross+hi);return true;}
    if(credit_enabled&&gross+hi<.004&&d<min(k,19)){
       att++;
       double tight=gross+hi-double(edgesave(d))/H;
       if(tight<0){suc++;margin=max(margin,tight);return true;}
    }
    if(d>=dep||nodes>=budget||gross+hi>.024&&mode){
       first=d;final_loss=gross+hi;return false;
    }
    OrderGuard order(d,pick_next(d,gross+hi));
    auto &g=groups[d];u64 pre=current(d);
    vector<pair<u64,int>> options;
    for(auto p:g.order){
        int a=p.second;u64 cost=upper(g.cost[a],g.hi);
        double z=(double(bound-pre+cost)/H)-threshold+hi;
        if(z>0)options.push_back({cost,a});
        else margin=max(margin,z);
    }
    sort(options.rbegin(),options.rend());
    vector<Remap> save;
    for(auto [val,a]:options){
        if(smaller[g.d][a]&symmetry)continue;
        AnchorSym anchor(g.d,a);
        solution[d]=a;
        applygroup(d,a,save);
        if(!search(d+1,total+val,hi))return false;
        applygroup(d,a,save,true);
    }
    return true;
}
void loadrow(){
 cin>>n>>m>>k;
 dep=min(dep,k);
 x.resize(n);depcount.resize(n);rowcount.resize(n);colcount.resize(n);w.resize(n);
 source_ids.resize(k);active_ids.resize(k);
 iota(source_ids.begin(),source_ids.end(),0);active_ids=source_ids;
 groups.clear();groups.resize(m);solution.resize(k);
 for(int i=0;i<n;i++)cin>>x[i]>>depcount[i]>>rowcount[i]>>colcount[i]>>w[i];
 for(int j=0;j<m;j++){
    auto&g=groups[j];cin>>g.d>>g.mask>>g.lo>>g.hi>>g.addr;assert(cin&&g.d>0&&g.mask>=0&&g.mask<32&&g.lo<=g.hi);
    g.cost.assign(g.d,0);g.bin.resize(n);g.den.resize(n);
    if(j<k){assert(__builtin_popcount(g.mask)==1);g.fiber.resize(g.d);}
    for(int i=0;i<n;i++){g.bin[i]=x[i]%g.d;int a=g.den[i]=(g.addr%5==0?depcount[i]:1)*(g.addr%7==0?rowcount[i]:1)*(g.addr%11==0?colcount[i]:1);assert(a>=1&&a<=385);g.cost[g.bin[i]]+=(w[i]+a-1)/a;if(j<k)g.fiber[g.bin[i]].push_back(i);}
    for(int a=0;a<g.d;a++)if(g.cost[a])g.order.push_back({g.cost[a],a});
    sort(g.order.rbegin(),g.order.rend());
 }
 for(int j=0;j<k;j++)for(int r=j+1;r<m;r++)if(!(groups[j].mask&groups[r].mask)||(groups[j].mask&drops(groups[r])))groups[j].affected.push_back(r);
 cur.assign(32,w);surv.assign(5,vector<u64>(n,S));
}
#ifndef FRONT_AS_LIB
int main(int argc,char**argv){
 ios::sync_with_stdio(false);
 start=(double)clock()/CLOCKS_PER_SEC;
 budget=argc>1?atoi(argv[1]):1000;
 dep=argc>2?atoi(argv[2]):24;
 int root=argc>3?atoi(argv[3]):4;
 step=argc>4?atoi(argv[4]):3;
 mode=argc>5?atoi(argv[5]):0;
 int nr;cin>>nr>>eps;
 for(auto &v:mu)cin>>v;
 for(auto &v:rem)cin>>v;
 read_rows(nr);
 int id;
 cout.precision(10);
 while(cin>>id>>threshold){
    loadrow();
    final_loss=0.;margin=-1.;nodes=0;first=root;ncalc=0;
    bool good=::search(0,0,1.);
    cout<<id<<' '<<good<<' '<<nodes<<' '<<ncalc<<' '<<initial_loss<<' '<<(good?margin:final_loss)<<' '<<(good?0:first)<<' '<<elapsed();
    if(!good)for(int i=0;i<first;i++)cout<<' '<<solution[i];
    cout<<"\n";
 }
}
#endif
