// Improve the lower discount for a single terminal tier without changing the proxy.
#define main old_blocks273_main
#include "../blocks273.cpp"
#undef main
namespace ext {
constexpr U top[5]={200000,1000000,10000000,50000000,300000000};
constexpr U L[5]={1000000000,250000000,50000000,15000000,3200000};
int nx,small,tier;
vector<U> out;
void init(int t,U xmax){
    tier=t;assert(t>0&&t<5&&xmax>L[t]&&xmax<=1000000000);
    prepare(xmax,5003);
    nx=X.size();small=0;
    for(auto x:X)if(x.x<=L[t])small++;
    assert(nx<=MAX&&small>0);
    auto all=move(X);X.assign(all.begin(),all.begin()+small);
    wheel(997);X=move(all);
    phases={{M,xmax}};phases[0].len=nx;
    for(auto&e:X)phases[0].maxD=max(phases[0].maxD,e.cnt);
    phases[0].discount.resize(nx);
    out.resize(nx);lin.resize(nx);
}
void run(int q){
    Run r(q);r.build();
    auto& ph=phases[0];ph.len=small;
    for(auto&b:r.A){
        U n=q*b.d;
        if(n>top[tier])break;
        raw.eval(n,0,b.y);
        for(auto [i,j]:zetapairs)b.y[i]+=b.y[j];
    }
    ph.len=nx;
    for(auto&v:r.actions)for(auto&t:v){
        U d=q*r.A[t.id].d;
        if(d<=top[tier-1]||d>top[tier])t.mass={};
    }
    fill(ph.discount.begin(),ph.discount.end(),0);
    r.cost();
    for(int i=0;i<nx;i++)out[i]=checked(out[i],ph.discount[i]);
}
int start(int argc,char**argv){
    assert(argc==6);
    int qlo=atoi(argv[1]),qhi=atoi(argv[2]),t=atoi(argv[3]),step=atoi(argv[5]);
    U xmax=stoull(argv[4]);assert(qlo>=103&&qhi<5003&&qlo<=qhi&&step>0);
    init(t,xmax);
    int k=0;
    for(int q:primes)if(q>=qlo&&q<=qhi){
        run(q);
        if(k++%step==0)cerr<<q<<" cpu="<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
    vector<U> v(nx);
    copy(out.begin(),out.begin()+small,v.begin());
    for(auto [i,j]:zetapairs)v[i]=max(v[i],v[j]);
    long double raw=0,abs=0;
    cout<<ONE<<' '<<M<<' '<<qlo<<' '<<qhi<<' '<<t<<' '<<L[t]<<' '<<xmax<<'\n';
    for(int i=small;i<nx;i++){
        assert(out[i]>=v[i]);U z=out[i]-v[i];
        cout<<X[i].x<<' '<<z<<'\n';
        raw+=z*X[i].prob/ONE;abs+=out[i]*X[i].prob/ONE;
    }
    cerr<<"n="<<nx<<" small="<<small<<" gain="<<setprecision(12)<<raw<<" full="<<abs<<" cpu="<<double(clock())/CLOCKS_PER_SEC<<endl;
    return 0;
}
}
int main(int argc,char**argv){return ext::start(argc,argv);}
