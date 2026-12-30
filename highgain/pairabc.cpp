// A lower bound on Jensen savings for matched primary products in block and A/B/C.
#define main original_upper273_main
#include "../upper273.cpp"
#undef main
namespace blockpair {
constexpr U M=300000000, R=U(1)<<60;
struct Engine {
    Stage trial{};
    vector<V16> y;
    vector<U> slope,odd;
    U cutoff=17000000, top=100000000000ULL;
    int first=103,last=251,qidx=0,small=0;
    md::Mark marks;
    U used=0,seen=0;
    vector<U> repayments;
    void init(int xmax){
        assert(xmax>=100&&xmax<=235000);
        trial.xcut=xmax;trial.R=top;trial.init(997);
        y.resize(trial.nx);
        slope.resize(trial.mx+1);odd.resize(trial.mx+1);
        repayments.resize(trial.nx);
    }
    static md::End zero(md::End x,const md::PData &p){
        for(int j=0;j<=md::K;j++){
            x.a[j]=md::shift(W(x.a[j])*p.coeff[0][0]);
            x.b[j]=md::shiftup(W(x.b[j])*p.high[0][0]);
        }
        return x;
    }
    void pair(U n,const md::End &all,const md::End &part){
        seen++;
        U n0=n/small;
        assert(n%small==0&&n0<=M&&n0>cutoff&&n>M&&n<=top);
        fill(slope.begin(),slope.end(),0);
        fill(odd.begin(),odd.end(),0);
        U tot=0;
        for(int j=0;j<=md::K;j++){
            auto &m=marks[j];U v=min(all.a[j],part.a[j]);
            if(!v)continue;
            if(m.t<trial.mx){
                U swap=md::shift(W(v)*min(m.a,m.b));
                odd[m.t]=plusc(odd[m.t],swap);tot=plusc(tot,swap);
            }
            for(int i=0;i<2;i++){
                int t=m.t+i;
                if(t<=0||t>=trial.mx)continue;
                U a=md::shift(W(v)*(i?m.b:m.a));
                if(a){slope[t+1]=plusc(slope[t+1],a);tot=plusc(tot,a);}
            }
        }
        if(!tot)return;
        used++;
        for(int t=1;t<=trial.mx;t++)slope[t]=plusc(slope[t],slope[t-1]);
        for(int t=1;t<=trial.mx;t++)slope[t]=plusc(slope[t],slope[t-1]);
        trial.xpow=trial.xcut;trial.eval(n0,0);
        copy_n(trial.cnt,trial.nx,y.begin());
        trial.xpow=n<=2400000000ULL?465000:n<=24000000000ULL?140000:25000;
        trial.eval(n,0);
        for(int j=0;j<trial.nx;j++){
            int a=y[j],b=trial.cnt[j],h=(a+b)/2;
            U one=plusc(slope[a],slope[b]);
            U two=plusc(slope[h],slope[a+b-h]);
            assert(one>=two);
            U gain=one-two;
            if((a+b)&1)gain=plusc(gain,odd[h]);
            repayments[j]=plusc(repayments[j],gain);
        }
    }
    void walk(int start,U n,U cap,const md::End &all,const md::End &part){
        if(n>M&&n>cutoff*small)pair(n,all,part);
        for(int r=start;r<qidx;r++){
            const auto&p=md::primes[r];
            if(n*p.p>cap)break;
            auto a=md::divideP(all,p),b=md::divideP(part,p);
            U v=n;
            for(int e=1;e<=7&&v*p.p<=cap;e++){
                v*=p.p;
                if(e!=1&&e!=3&&e!=7)continue;
                walk(r+1,v,cap,md::mul(a,p,e),md::mul(b,p,e));
            }
        }
    }
    void handle(int id,const md::End &base){
        qidx=id;
        auto&q=md::primes[id];
        marks=md::marks(q.p,q.n,q.d,q.p);
        auto restricted=base;
        for(int i=0;i<id;i++){
            auto &p=md::primes[i];
            small=p.p;
            U cap=min(top,M*p.p);
            if(cutoff*p.p>=cap)break;
            auto a=md::divideP(base,p);
            auto b=md::divideP(restricted,p);
            walk(i+1,U(q.p)*p.p,cap,md::mul(a,p,1),md::mul(b,p,1));
            restricted=zero(b,p);
        }
    }
    void run(int info){
        md::setup("../classical/mid.params");
        md::End base;base.a[0]=base.b[0]=F;
        int nq=0;
        for(int i=0;i<int(md::primes.size());i++){
            auto &p=md::primes[i];
            if(p.p>last)break;
            if(p.p>=first){
                handle(i,base);
                if(nq++%info==0){
                    double gain=0;
                    for(int j=0;j<trial.nx;j++)gain+=repayments[j]*X[j].prob/F;
                    cerr<<p.p<<" "<<seen<<" "<<used<<" gain="<<setprecision(12)<<gain<<" cpu="<<double(clock())/CLOCKS_PER_SEC<<endl;
                }
            }
            base=md::mul(base,p,0);
        }
        cout<<F<<' '<<M<<' '<<first<<' '<<last<<' '<<trial.xcut<<' '<<cutoff<<' '<<top<<'\n';
        for(int j=0;j<trial.nx;j++)cout<<X[j].x<<' '<<repayments[j]<<'\n';
        cerr<<"done "<<seen<<" "<<used<<" cpu="<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
};
Engine eng;
int start(int argc,char**argv){
    if(argc<7){cerr<<"pairabc qlo qhi xmax n0cut ntop progress_every\n";return 2;}
    eng.first=atoi(argv[1]);eng.last=atoi(argv[2]);
    eng.cutoff=stoull(argv[4]);eng.top=stoull(argv[5]);
    assert(eng.first>=103&&eng.first<=eng.last&&eng.last<5003);
    assert(eng.top>M&&eng.top<=100000000000ULL&&eng.cutoff>1000&&eng.cutoff<M);
    eng.init(atoi(argv[3]));eng.run(atoi(argv[6]));
    return 0;
}
}
int main(int argc,char**argv){return blockpair::start(argc,argv);}

