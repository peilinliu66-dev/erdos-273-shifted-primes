// Exact common-address repayments inside the published E273 block proxy.
// All rates w and thresholds T are exactly those in ../blocks273.cpp.
// Only a finite choice of candidate tags and physical ranks is used.
#define main original_blocks273_main
#include "../blocks273.cpp"
#undef main
#include "tagcaps.hpp"

namespace blocktag {
struct Anchor {
    U u;
    vector<int> xs;
    vector<pair<int,int>> mob;
};
vector<Anchor> anchors;
struct Label {
    int a;
    U n;
    vector<U> pay;
};
vector<int> cell;
vector<U> mass;
U maxn, rows=0, acts=0, paid=0;
int n, step;
vector<Label> labels;
vector<vector<int>> by;
vector<int> actives;
vector<V16> held;
struct Measure {
    U lookup[4096]={}, rate[4096]={};
    U all=0;
    int lim=0;
    void make(const Node &t,const Block &b,int q){
        U H=U(delta1000)*(q-1),den=1000*b.suff[t.idx];
        lim=int(H/den)+1;assert(lim>0&&lim<4096);
        U slope=0;for(int j=0;j<J;j++)slope=checked(slope,t.mass.a[j]);
        all=checked(slope,t.mass.a[J]);if(!all)return;
        U base=0;int left=0;
        for(int j=J-1;j>=0;j--){
            U dv=den<<j;int end=int(H/dv);
            assert(W(base)+W(slope)*end<=UINT64_MAX);
            for(;left<=end;left++)lookup[left]=base+slope*left;
            U w=t.mass.a[j];base=checked(base,flq(W(H)*w,dv));slope-=w;
        }
        assert(left==lim&&slope==0);lookup[lim]=base;
        for(int v=1;v<=lim;v++){
            assert(lookup[v]>=lookup[v-1]&&lookup[v]-lookup[v-1]<=all);
            rate[v]=all-(lookup[v]-lookup[v-1]);
        }
        assert(rate[lim]<=all);
    }
};
void init_local(int xmax,int umax){
    assert(xmax<=3200000&&xmax>=umax&&umax>=6);
    prepare(xmax,5003);wheel(997);
    n=X.size();assert(n<=MAX);
    phases={{M,U(xmax)}};phases[0].len=n;
    for(auto&e:X)phases[0].maxD=max(phases[0].maxD,e.cnt);
    phases[0].pred=zetapairs;lin.resize(n);
    held.resize(n);
    for(int i=0;i<n;i++){
        U u=X[i].x;
        int a=0,b=0;
        for(int p:{4,8,16,32})if(u%p==0)a++;
        for(int p:{3,9,27})if(u%p==0)b++;
        cell.push_back(32*a+8*b+4*(u%5==0)+2*(u%7==0)+(u%11==0));
        mass.push_back(flq(W(R)*16,77*u));
        if(u%6||u>U(umax))continue;
        anchors.push_back({u});auto& s=anchors.back();
        for(int j=0;j<n;j++){
            if(X[j].x%u==0)s.xs.push_back(j);
            if(u%X[j].x==0){
                U z=u/X[j].x;int sig=1;
                for(int p:smallp)if(z%p==0){z/=p;sig=-sig;}
                if(z==1)s.mob.push_back({j,sig});
            }
        }
        assert(!s.mob.empty());
    }
}
void init_labels(const Run&r){
    labels.clear();by.clear();
    for(auto&b:r.A){
        U m=b.d*r.q;
        if(m>maxn)break;
        by.emplace_back(anchors.size(),-1);
        for(int j=0;j<int(anchors.size());j++){
            auto&a=anchors[j];int cnt=0;
            if(a.u>tagcap(r.q,m))break;
            for(auto [i,s]:a.mob)cnt+=s*int(b.y[i]);
            assert(cnt==0||cnt==1);
            if(!cnt)continue;
            by.back()[j]=labels.size();
            labels.push_back({j,m,vector<U>(a.xs.size())});
        }
    }
}
// Select the divisors s=B'b, b|A, for which n=q s<=maxn.
// This traversal includes every selected n exactly once.
void enumerate_labels(const Run&r,const Block&b,int k,U s){
    if(!k){
        if(s*r.q<=maxn){
            int i=r.at.at(s);
            assert(i>=0&&i<int(by.size())&&s==r.A[i].d);
            actives.push_back(i);
        }
        return;
    }
    int p=r.g.R[b.fac[k-1]].p;
    for(int e=0;e<=b.power[k-1];e++){
        enumerate_labels(r,b,k-1,s);
        if(e<b.power[k-1]){assert(s%p==0);s/=p;}
    }
}
void run(int q){
    Run r(q);r.build();r.load(false);
    init_labels(r);
    rows+=r.A.size();
    Measure meas;
    for(int l=0;l<=r.g.n;l++)for(auto&t:r.actions[l]){
        auto&b=r.A[t.id];int k=t.idx;
        if(k){
            auto *src=r.A[b.parent[k-1]].y;
            for(int i=0;i<n;i++)b.y[i]+=src[i];
        }
        meas.make(t,b,q);if(!meas.all)continue;
        acts++;
        actives.clear();enumerate_labels(r,b,k,b.d);
        if(actives.empty())continue;
        sort(actives.begin(),actives.end());
        assert(adjacent_find(actives.begin(),actives.end())==actives.end());
        copy(b.y,b.y+n,held.begin());paid++;
        // Priority order is increasing u, then increasing n.
        // At remaining count v the next label receives
        // sum_j [ (w_j v - T_j)_+ - (w_j(v-1)-T_j)_+ ].
        for(int a=0;a<int(anchors.size());a++)for(int i:actives){
            if(anchors[a].u>tagcap(q,q*r.A[i].d))break;
            int tag=by[i][a];if(tag<0)continue;
            auto&rep=labels[tag].pay;
            auto&idx=anchors[a].xs;
            for(size_t z=0;z<idx.size();z++){
                int j=idx[z];int v=held[j];assert(v>=1);
                held[j]=v-1;
                U h=v>meas.lim?meas.all:meas.rate[v];
                rep[z]=checked(rep[z],h);
            }
        }
    }
    for(auto& L:labels){
        W total[160]={};
        auto&idx=anchors[L.a].xs;
        for(size_t z=0;z<idx.size();z++){
            int j=idx[z];W d=W(mass[j])*L.pay[z];
            assert(total[cell[j]]<=~W(0)-d);
            total[cell[j]]+=d;
        }
        bool useful=false;
        for(W v:total)if(v>=ONE)useful=true;
        if(!useful)continue;
        cout<<q<<' '<<L.n<<' '<<anchors[L.a].u;
        for(auto v:total)cout<<' '<<flq(v,ONE);
        cout<<'\n';
    }
    cout.flush();
}
int start(int argc,char**argv){
    if(argc<6){cerr<<"blocktag qlo qhi xmax umax nmax [progress_every]\n";return 2;}
    int lo=atoi(argv[1]),hi=atoi(argv[2]),xmax=atoi(argv[3]),umax=atoi(argv[4]);
    maxn=stoull(argv[5]);step=argc>6?atoi(argv[6]):5;
    assert(lo>=103&&hi<5003&&lo<=hi&&maxn>=U(hi)&&maxn<=M&&step>0);
    init_local(xmax,umax);
    cout<<R<<' '<<M<<' '<<delta1000<<' '<<lo<<' '<<hi<<' '<<xmax<<' '<<umax<<' '<<maxn<<'\n'<<flush;
    int cnt=0,last=0;
    for(int q:primes)if(q>=lo&&q<=hi){
        run(q);last=q;
        if(cnt++%step==0)cerr<<q<<" rows="<<rows<<" active="<<acts<<" selected="<<paid<<" cpu="<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
    cerr<<"done "<<last<<" rows="<<rows<<" active="<<acts<<" selected="<<paid<<" cpu="<<double(clock())/CLOCKS_PER_SEC<<endl;
    return 0;
}
}
int main(int argc,char**argv){return blocktag::start(argc,argv);}

