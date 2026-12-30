// Collapse quiescent rows with a common integral allocation and retain a small,
 // adaptively priced subset. Input derived by g++ -DMAKE_BANK ledger273.cpp.
#define FLAT_BANK
#include "ledger273.cpp"
#undef main
#include "bank273.hpp"
template<class T> void rd(istream& f,T&v){f.read((char*)&v,sizeof v);assert(f);}
template<class T> void wr(ostream& f,const T&v){f.write((const char*)&v,sizeof v);}
struct Ticket{
    Mask m;
    vector<Bank273::Weight> rows;
    int n;double importance;
    void get(istream& f){
        int k;rd(f,n);rd(f,k);rd(f,m);
        assert(0<n&&n<=m.count()&&0<k&&k<=160);
        rows.resize(k);
        double sum=0.;
        for(auto& v:rows){
            rd(f,v.cell);rd(f,v.mass);
            assert(v.cell>=0&&v.cell<160);
            int a=v.cell/32,b=v.cell/8%4,h=v.cell%8;
            double s=(8>>min(3,a))*(b==0?18:b==1?6:b==2?2:1)*(h&4?1:4)*(h&2?1:6)*(h&1?1:10);
            sum+=s*v.mass;
        }
        int z=m.count();
        importance=sum*min(n,z-n)/pow(z,.62);
    }
    void put(ostream& f)const{
        int k=rows.size();wr(f,n);wr(f,k);wr(f,m);
        for(auto& v:rows){wr(f,v.cell);wr(f,v.mass);}
    }
    template<class F>void take(const Mask&base,F fun)const{
        int v=n;
        for(int i=0;i<2;i++)for(int b=0;b<WIDTH;b++)
        for(u64 sel=m.v[b]&(i?base.v[b]:~base.v[b]);sel;sel&=sel-1){
            fun(b*64+__builtin_ctzll(sel));if(!--v)return;
        }
        assert(false);
    }
};
struct Slice{
    int q,K,pick;
    Mask base;
    u128 cut[2][160]={};
    vector<Ticket> items;
    vector<array<u64,160>> fixed;
    void read(const string& name,bool compact){
        ifstream f(name,ios::binary);assert(f);
        size_t len;
        rd(f,q);rd(f,K);rd(f,base);rd(f,pick);rd(f,cut);rd(f,len);
        assert(K<=64*WIDTH&&K>0);items.resize(len);
        for(auto& it:items)it.get(f);
        fixed.resize(K);
        if(compact)for(auto& r:fixed)rd(f,r);
        assert(f.peek()==EOF);
    }
    void shrink(int quota,const string& name){
        size_t m=0;
        sort(items.begin(),items.end(),[](auto& x,auto& y){return x.importance>y.importance;});
        int len=0;
        double total=0.,used=0.;
        for(auto& t:items){
            total+=t.importance;
            if(m<size_t(quota)&&t.importance>0){m+=t.m.count();len++;used+=t.importance;continue;}
            t.take(base,[&](int i){
                assert(i<K);
                for(auto& v:t.rows){
                    auto&z=fixed[i][v.cell];assert(z<=UINT64_MAX-v.mass);
                    z+=v.mass;
                }
            });
        }
        items.resize(len);
        ofstream f(name,ios::binary);assert(f);
        size_t k=items.size();
        wr(f,q);wr(f,K);wr(f,base);wr(f,pick);wr(f,cut);wr(f,k);
        for(auto& t:items)t.put(f);
        for(auto& r:fixed)wr(f,r);
        f.close();assert(f);
        cerr<<q<<" tickets "<<k<<" edges "<<m<<" proxy "<<used/total<<"\n";
    }
    u128 tariff(Bill273& fee,int reps){
        auto start=clock();
        Row273 rows;rows.init(K,6,base);
        const u64 unit=Bill273::unit,V=unit*Bank273::grid;
        u128 paid=0;
        for(int c=0;c<160;c++)paid+=(cut[0][c]*fee.P[c]+cut[1][c]*fee.M[c])/Bank273::grid;
        for(int i=0;i<K;i++){
            u128 v[6]={};
            for(int c=0;c<160;c++)if(fixed[i][c]){
                u64 z=fixed[i][c];
                for(int r=0;r<6;r++)v[r%rows.len[i]]+=u128(z)*fee.W[c][r];
            }
            for(int k=0;k<rows.len[i];k++){
                int j=rows.start[i]+k;
                u128 u=(v[k]+V-1)/V;
                rows.rigid[j]=u*Row273::D;rows.direct[j]=double(u)*1.e-19;
            }
        }
        for(auto& t:items){
            u128 bill[6]={};
            for(auto& v:t.rows){
                for(int r=0;r<6;r++)bill[r]+=u128(v.mass)*fee.W[v.cell][r];
            }
            for(int r=0;r<6;r++)if(bill[r]){
                assert(bill[r]/V<UINT64_MAX);
                rows.add(t.m,r,t.n,ce(bill[r],V));
            }
        }
        rows.pin=pick;
        auto orig=rows.plan;u128 worst=0;
        for(int a=0;a<(pick<0?1:rows.len[pick]);a++){
            rows.chosen=a;
            if(a)rows.plan=orig;
            u128 cost=rows.eval(reps,.38);
            worst=max(worst,cost);
        }
        if(getenv("TIMED"))cerr<<q<<" "<<rows.col.size()<<" time "<<double(clock()-start)/CLOCKS_PER_SEC<<"\n";
        return paid<=worst*unit?0:paid-worst*unit;
    }
};
#ifdef BANK_AS_LIB
#define main oldflatbankmain273
#endif
int main(int argc,char**argv){
    ios::sync_with_stdio(false);
    if(string(argv[1])=="compact"){
        for(int i=5;i<26;i++){
            string tag=to_string(pp[i]);
            int cap=stoi(argv[4]);if(i==5)cap=cap/2;
            Slice t;t.read(argv[2]+tag+".rack",false);
            assert(t.q==pp[i]);t.shrink(cap,argv[3]+tag+".tiny");
        }
        return 0;
    }
    assert(string(argv[1])=="run");
    int reps=stoi(argv[3]);assert(reps>=0);
    vector<Slice> s(26);
    for(int i=5;i<26;i++){
        s[i].read(argv[2]+to_string(pp[i])+".tiny",true);assert(s[i].q==pp[i]);
    }
    for(int j=4;j<argc;j++){
        Bill273 fee;fee.read(argv[j]);
        u128 tot=0;
        for(int i=5;i<26;i++){
            u128 v=s[i].tariff(fee,(i==5?reps*2:i<=10?reps:max(0,reps/2)));
            tot+=v;
            if(getenv("TIMED"))cerr<<"debit "<<number(v)<<"\n";
        }
        cout<<argv[j]<<" "<<number(tot)<<endl;
    }
}
