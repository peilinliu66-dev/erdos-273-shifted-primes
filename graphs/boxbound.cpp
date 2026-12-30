// Upper bound for projected 11-smooth labels with a fixed ordered list of pure overflow groups.
// Input weights and the lower/upper totals are scaled integers.
#include <bits/stdc++.h>
using namespace std;
using u64=uint64_t;
using u128=__uint128_t;
constexpr u64 S=1000000000000000ULL;
constexpr u64 H=1000000000000000000ULL;
inline u64 upper(u64 x,u64 c){return ((u128)x*c+S-1)/S;}
struct Group{
 int d,mask,addr;
 u64 lo,hi;
 vector<int> bin,den;
 vector<u64> cost;
 vector<vector<int>> fiber;
 vector<pair<u64,int>> order;
 vector<int> affected;
};
int n,m,k,dep;
vector<int> x,depcount,rowcount,colcount,solution;
vector<u64> w;
vector<Group> groups;
vector<vector<u64>> cur,surv;
array<long long,128> visits{},prunes{};
u64 limit,initial,largest=0;
long long nodes=0;
double start;
inline double elapsed(){return (double)clock()/CLOCKS_PER_SEC-start;}
u64 current(int i){
 auto &g=groups[i];u64 mx=0;
 for(auto p:g.order){if(p.first<=mx)break;mx=max(mx,g.cost[p.second]);}
 return upper(mx,g.hi);
}
struct Remap{
 int index;
 u64 ratio_old,ratio_new;
 array<u64,32> old;
};
void applygroup(int d,int a,vector<Remap>&save,bool undo=false){
 auto &g=groups[d];int p=__builtin_ctz(g.mask);
 if(!undo){
    save.clear();save.reserve(g.fiber[a].size());
    for(int i:g.fiber[a]){
        u64 old=surv[p][i];if(!old)continue;
        u64 fee=g.lo/g.den[i];u64 now=old>fee?old-fee:0;
        save.push_back({i,old,now,{}});
        auto&r=save.back();
        surv[p][i]=now;
        for(int u=0;u<32;u++)if(!(u&g.mask)){
            u64 x=cur[u][i];
            r.old[u]=x;
            cur[u][i]=((u128)x*now+old-1)/old;
        }
    }
    for(int j:g.affected){
        auto &t=groups[j];int z=t.mask;
        for(auto&r:save){int i=r.index,v=t.den[i];t.cost[t.bin[i]]-=(r.old[z]+v-1)/v-(cur[z][i]+v-1)/v;}
    }
 }else{
    for(int j:g.affected){
        auto &t=groups[j];int z=t.mask;
        for(auto&r:save){int i=r.index,v=t.den[i];t.cost[t.bin[i]]+=(r.old[z]+v-1)/v-(cur[z][i]+v-1)/v;}
    }
    for(auto&r:save){
        surv[p][r.index]=r.ratio_old;
        for(int u=0;u<32;u++)if(!(u&g.mask))cur[u][r.index]=r.old[u];
    }
 }
}
bool dfs(int d,u64 total){
    visits[d]++;nodes++;
    u64 bound=total;for(int j=d;j<m;j++)bound+=current(j);
    if(!d){initial=bound;cout<<"initial "<<bound<<" limit "<<limit<<" difference "<<(long long)initial-(long long)limit<<endl;}
    if(bound<=limit){largest=max(largest,bound);prunes[d]++;return true;}
    if(d>=dep||nodes>1500000){
        cout<<"open "<<d<<" bound "<<bound<<" loss "<<initial-bound<<" path";
        for(int i=0;i<d;i++)cout<<' '<<solution[i];cout<<endl;
        return false;
    }
    auto &g=groups[d];u64 pre=current(d);
    vector<pair<u64,int>> options;
    for(auto p:g.order){
        int a=p.second;u64 cost=upper(g.cost[a],g.hi);
        if(bound-pre+cost>limit)options.push_back({cost,a});
        else largest=max(largest,bound-pre+cost);
    }
    sort(options.rbegin(),options.rend());
    vector<Remap> save;
    for(auto [val,a]:options){
        solution[d]=a;
        applygroup(d,a,save);
        if(!dfs(d+1,total+val))return false;
        applygroup(d,a,save,true);
    }
    return true;
}
int main(int argc,char**argv){
 start=(double)clock()/CLOCKS_PER_SEC;
 cin>>n>>m>>k;
 limit=argc>1?strtoull(argv[1],0,10):66800000000000000ULL;
 dep=argc>2?min(k,atoi(argv[2])):k;
 x.resize(n);depcount.resize(n);rowcount.resize(n);colcount.resize(n);w.resize(n);groups.resize(m);solution.resize(k);
 for(int i=0;i<n;i++)cin>>x[i]>>depcount[i]>>rowcount[i]>>colcount[i]>>w[i];
 for(int j=0;j<m;j++){
    auto&g=groups[j];cin>>g.d>>g.mask>>g.lo>>g.hi>>g.addr;assert(cin&&g.d>0&&g.mask>=0&&g.mask<32&&g.lo<=g.hi);
    g.cost.assign(g.d,0);g.bin.resize(n);g.den.resize(n);
    if(j<k){assert(__builtin_popcount(g.mask)==1);g.fiber.resize(g.d);}
    for(int i=0;i<n;i++){g.bin[i]=x[i]%g.d;int a=g.den[i]=(g.addr%5==0?depcount[i]:1)*(g.addr%7==0?rowcount[i]:1)*(g.addr%11==0?colcount[i]:1);assert(a>=1&&a<=385);g.cost[g.bin[i]]+=(w[i]+a-1)/a;if(j<k)g.fiber[g.bin[i]].push_back(i);}
    for(int a=0;a<g.d;a++)if(g.cost[a])g.order.push_back({g.cost[a],a});
    sort(g.order.rbegin(),g.order.rend());
 }
 for(int j=0;j<k;j++)for(int r=j+1;r<m;r++)if(!(groups[j].mask&groups[r].mask))groups[j].affected.push_back(r);
 cur.assign(32,w);surv.assign(5,vector<u64>(n,S));
 bool ok=dfs(0,0);
 cout<<(ok?"PASS":"INCOMPLETE")<<" nodes "<<nodes<<" upper "<<largest<<" time "<<elapsed()<<"\n";
 for(int i=0;i<=dep;i++)if(visits[i])cout<<i<<' '<<visits[i]<<' '<<prunes[i]<<"\n";
 return 0;
}
