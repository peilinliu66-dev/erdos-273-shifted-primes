// Rebuild the exact linear charge and number of selected labels for each u.
#define main original_blocks273_main
#include "../blocks273.cpp"
#undef main
#include "tagcaps.hpp"
int main(int argc,char **argv){
    if(argc!=6){cerr<<"tagtail qlo qhi xmax umax nmax\n";return 2;}
    int lo=atoi(argv[1]),hi=atoi(argv[2]),xmax=atoi(argv[3]),umax=atoi(argv[4]);U maxn=stoull(argv[5]);
    assert(lo>=103&&hi<5003&&lo<=hi&&maxn>=U(hi)&&maxn<=M);
    assert(xmax<=3200000&&xmax>=umax&&umax>=6);
    prepare(umax,5003);wheel(997);
    int n=X.size();assert(n<=MAX);
    phases={{M,U(umax)}};phases[0].len=n;
    for(auto&e:X)phases[0].maxD=max(phases[0].maxD,e.cnt);
    vector<U> alpha(n),labels(n);
    vector<V16> y(n);
    for(int q:primes)if(q>=lo&&q<=hi){
        Run r(q);r.build();
        for(auto&b:r.A){
            U nt=q*b.d;
            if(nt>maxn)break;
            raw.eval(nt,0,y.data());
            for(int i=0;i<n;i++)if(y[i]&&X[i].x%6==0&&X[i].x<=tagcap(q,nt)){
                alpha[i]=checked(alpha[i],b.alpha);
                labels[i]++;
            }
        }
    }
    cout<<R<<' '<<M<<' '<<delta1000<<' '<<lo<<' '<<hi<<' '<<xmax<<' '<<umax<<' '<<maxn<<'\n';
    for(int i=0;i<n;i++)if(labels[i])cout<<X[i].x<<' '<<alpha[i]<<' '<<labels[i]<<'\n';
    cerr<<"cpu "<<double(clock())/CLOCKS_PER_SEC<<'\n';
    return 0;
}

