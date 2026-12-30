// Each lane uses the same incidence sets. Only price, mass and plan differ.
#define BAND_AS_LIB
#define EXTRA_BAND
#include "band273.cpp"
namespace band273 {
struct Fast : Pack {
    void run(Slice& s,Bill273* bills,int d,int reps,u128*out){
        count=d;
        Row273 r;
        array<vector<u64>,lanecount> vals;
        array<vector<u128>,lanecount> rigid;
        r.init(s.K,6,s.base);r.pin=s.pick;
        size_t len=0;
        for(const auto&t:s.items){assert(t.n<t.m.count());len+=6*t.m.count();}
        r.col.reserve(len);r.plan.reserve(len);
        for(const auto&t:s.items)for(int j=0;j<6;j++)r.add(t.m,j,t.n,0);
        assert(r.n==int(s.items.size()*6));
        price.resize(r.n);direct.resize(r.dim);pot.resize(r.dim);
        const u64 unit=Bill273::unit,T=unit*Bank273::grid;
        for(int h=0;h<count;h++){
            auto& B=bills[h];auto& l=lanes[h];auto& rv=rigid[h];rv.resize(r.dim);
            for(int c=0;c<160;c++)l.paid+=(s.cut[0][c]*B.P[c]+s.cut[1][c]*B.M[c])/Bank273::grid;
            for(int i=0;i<s.K;i++){
                u128 v[6]={};
                for(int c=0;c<160;c++)if(s.fixed[i][c]){
                    u64 a=s.fixed[i][c];
                    for(int j=0;j<6;j++)v[j%r.len[i]]+=u128(a)*B.W[c][j];
                }
                for(int j=0;j<r.len[i];j++){
                    u128 val=(v[j]+T-1)/T;
                    rv[r.start[i]+j]=val*Row273::D;
                    direct[r.start[i]+j].a[h]=double(val)*1.e-19;
                }
            }
            auto& vv=vals[h];vv.resize(r.n);
            fill(r.pot.begin(),r.pot.end(),0.);
            int n=0;
            for(const auto& t:s.items){
                u128 col[6]={};
                for(auto& v:t.rows)for(int j=0;j<6;j++)col[j]+=u128(v.mass)*B.W[v.cell][j];
                for(int j=0;j<6;j++){
                    assert(col[j]/T<UINT64_MAX);
                    vv[n]=ce(col[j],T);
                    double value=double(vv[n])*1.e-19;price[n].a[h]=value;
                    for(int i=r.pos[n];i<r.end[n];i++)r.pot[r.col[i]]+=value;
                    ++n;
                }
            }
            for(int i=0;i<r.dim;i++)pot[i].a[h]=r.pot[i];
        }
        const auto& a=r;
        x.resize(a.dim);z.resize(a.dim);grad.resize(a.dim);scl.resize(a.dim);u.resize(a.dim);
        y.resize(a.plan.size());
        for(int k=0;k<s.K;k++){
            int lo=a.start[k],hi=lo+a.len[k];
            V mx=f(1.e-31f);
            for(int j=lo;j<hi;j++)mx=vmax(mx,vmax(pot[j],f(.3f)*direct[j].a));
            for(int j=lo;j<hi;j++)scl[j]=f(.38f)/mx;
        }
        for(int pin=0;pin<(s.pick<0?1:a.len[s.pick]);pin++){
            solve(a,pin,reps);
            for(int h=0;h<count;h++){
                auto& l=lanes[h];r.rigid.swap(rigid[h]);r.bill.swap(vals[h]);
                r.chosen=pin;
                for(size_t i=0;i<y.size();i++)r.plan[i]=y[i].a[h];
                l.bound=max(l.bound,r.accounting(r.plan));
                r.rigid.swap(rigid[h]);r.bill.swap(vals[h]);
            }
        }
        for(int h=0;h<count;h++){
            const auto& l=lanes[h];
            out[h]+=l.paid<=l.bound*unit?0:l.paid-l.bound*unit;
        }
    }
};
}
int main(int argc,char**argv){
    using namespace band273;
    assert(argc>=5&&string(argv[1])=="run");
    int reps=stoi(argv[3]);assert(reps>=0);
    vector<Slice> s(26);
#ifdef EXTRA_BAND
    vector<extra273::Simple> aug(26);
#endif
    for(int i=5;i<26;i++){
        s[i].read(argv[2]+to_string(pp[i])+".tiny",true);
        assert(s[i].q==pp[i]);
#ifdef EXTRA_BAND
        string fn=argv[2];assert(s[i].K==512);
        aug[i].load(s[i],fn.substr(0,fn.find_last_of('/')+1));
#endif
    }
    for(int j=4;j<argc;j+=lanecount){
        int n=min(lanecount,argc-j);Bill273 fees[lanecount];u128 ans[lanecount]={};
        for(int k=0;k<n;k++)fees[k].read(argv[j+k]);
        for(int i=5;i<26;i++){
            auto c=clock();
#ifdef EXTRA_BAND
            for(int k=0;k<n;k++)ans[k]+=aug[i].savings(fees[k]);
#endif
            int it=i==5?min(32,2*reps):i<=10?reps:i<15?reps/2:min(11,reps/2);
#ifdef ORIGINAL_STEPS
            it=i==5?2*reps:i<=10?reps:reps/2;
#endif
            Fast p;p.run(s[i],fees,n,it,ans);
            if(getenv("TIMED"))cerr<<s[i].q<<" "<<double(clock()-c)/CLOCKS_PER_SEC<<"\n";
        }
        for(int k=0;k<n;k++)cout<<argv[j+k]<<" "<<number(ans[k])<<endl;
    }
}
