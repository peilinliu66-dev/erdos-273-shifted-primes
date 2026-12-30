// Improve the block labels that enter only linearly, beyond the original L(n).
// For each such u record the total rounded block weight of products n
// excluded by additional exact trial division, in units of 2^-54.
#define main old_blocks273_main
#include "../blocks273.cpp"
#undef main
namespace linear {
constexpr int K=5;
constexpr U top[K]={200000,1000000,10000000,50000000,300000000};
constexpr U L[K]={1000000000,250000000,50000000,15000000,3200000};
struct Item{U n,weight;};
vector<Item> labels[K];
vector<U> indexlist(U x){
    vector<U> v={2};
    for(int p:smallp)for(int i=0;i<int(v.size());i++)if(v[i]<=x/p)v.push_back(v[i]*p);
    sort(v.begin(),v.end());
    return v;
}
void build(){
    prepare(2,5003);
    phases={{M,2}};phases[0].len=1;phases[0].maxD=1;
    U rows=0;
    for(int q:primes)if(q>=103&&q<5003){
        Run r(q);r.build();
        for(auto&b:r.A){
            U n=q*b.d;
            int t=lower_bound(top,top+K,n)-top;assert(t<K);
            labels[t].push_back({n,b.alpha});rows++;
        }
    }
    assert(rows==7558882);
}
void sieve(int t,int bound,int mult){
    X.clear();screens.clear();bits.clear();
    for(U x:indexlist(L[t]*mult))if(x>L[t])X.push_back({x});
    assert(X.size()<=MAX&&!X.empty());
    wheel(bound);
    vector<U> mass(X.size());
    U wheelmass[1155]={};
    vector<U> mask(BLOCKS);
    U sum=0;
    for(auto it:labels[t]){
        U n=it.n,w=it.weight;sum=checked(sum,w);
        wheelmass[n%1155]=checked(wheelmass[n%1155],w);
        fill(mask.begin(),mask.end(),~0ULL);
        if(X.size()%64)mask.back()>>=64-X.size()%64;
        for(auto&s:screens){
            const U *row=bits.data()+s.offset+s.rem(n)*BLOCKS;
            for(int j=0;j<BLOCKS;j++)mask[j]&=row[j];
        }
        for(int j=0;j<BLOCKS;j++)for(U v=mask[j];v;v&=v-1){
            int i=64*j+__builtin_ctzll(v);
            mass[i]+=w;
        }
    }
    U old[1155]={};
    for(int u=0;u<1155;u++)for(int n=0;n<1155;n++)
        if(gcd(1+u*n,1155)==1)old[u]=checked(old[u],wheelmass[n]);
    long double raw=0;
    cout<<L[t]<<' '<<X.size()<<' '<<labels[t].size()<<' '<<sum<<'\n';
    for(int i=0;i<int(X.size());i++){
        U a=old[X[i].x%1155],b=mass[i];
        assert(a>=b);
        cout<<X[i].x<<' '<<a-b<<'\n';
        raw+=(a-b)/(long double)ONE/X[i].x;
    }
    cout.flush();
    cerr<<"L="<<L[t]<<" u="<<X.size()<<" labels="<<labels[t].size()<<" raw="<<setprecision(12)<<raw<<" cpu="<<double(clock())/CLOCKS_PER_SEC<<endl;
}
int start(int argc,char**argv){
    assert(argc==3);
    int bound=atoi(argv[1]),mult=atoi(argv[2]);assert(bound>=13&&bound<=997&&mult>=2&&mult<=200);
    build();cerr<<"all labels, cpu "<<double(clock())/CLOCKS_PER_SEC<<endl;
    cout<<ONE<<' '<<M<<' '<<bound<<' '<<mult<<'\n';
    for(int t=0;t<K;t++)sieve(t,bound,mult);
    return 0;
}
}
int main(int argc,char**argv){return linear::start(argc,argv);}
