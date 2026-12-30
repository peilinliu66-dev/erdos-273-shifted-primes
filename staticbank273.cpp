// A feasible plan computed from one seed can be re-priced against unrelated coefficients.
#define BANK_AS_LIB
#include "flatbank273.cpp"
#undef main
struct Fixed273{
    static constexpr u64 D=Row273::D,V=Bill273::unit*Bank273::grid;
    int K,pick; Mask base;
    struct Coeff{u64 amount;int c,r;};
    struct Batch{
        vector<Coeff> terms;
        vector<int> starts;
    };
    vector<Batch>batches;
    u128 cut[2][160];
    void setup(Slice& s,Bill273& fee,int reps){
        K=s.K;pick=s.pick;base=s.base;
        for(int i=0;i<2;i++)for(int j=0;j<160;j++)cut[i][j]=s.cut[i][j];
        Row273 rows;rows.init(K,6,base);
        for(int i=0;i<K;i++){
            u128 v[6]={};
            for(int c=0;c<160;c++)if(s.fixed[i][c]){
                u64 z=s.fixed[i][c];
                for(int r=0;r<6;r++)v[r%rows.len[i]]+=u128(z)*fee.W[c][r];
            }
            for(int j=0;j<rows.len[i];j++){
                int k=rows.start[i]+j;
                u128 u=(v[j]+V-1)/V;
                rows.rigid[k]=u*D;rows.direct[k]=double(u)*1.e-19;
            }
        }
        for(auto&t:s.items){
            assert(t.n<t.m.count()&&t.n>0);
            u128 bill[6]={};
            for(auto&v:t.rows)for(int r=0;r<6;r++)bill[r]+=u128(v.mass)*fee.W[v.cell][r];
            for(int r=0;r<6;r++){
                assert(bill[r]/V<UINT64_MAX);
                rows.add(t.m,r,t.n,ce(bill[r],V));
            }
        }
        vector<float> init=rows.plan;rows.pin=pick;
        for(int a=0;a<(pick<0?1:rows.len[pick]);a++){
            vector<float> plan;
            rows.plan=init;
            rows.chosen=a;
            rows.eval(reps,.38,&plan);
            vector<u128> raw(K*160*6);
            size_t head=0;
            for(auto&t:s.items)for(int r=0;r<6;r++){
                u64 left=D*t.n;
                int cnt=t.m.count();
                for(int b=0;b<WIDTH;b++)for(u64 z=t.m.v[b];z;z&=z-1){
                    int i=64*b+__builtin_ctzll(z);assert(i<K);
                    assert(head<plan.size());
                    double p=plan[head++];
                    assert(isfinite(p)&&p>=0&&p<=1);
                    u64 value=min(left,u64(D*p+.5));
                    --cnt;
                    if(left>cnt*D)value=max(value,left-cnt*D);
                    assert(value<=left&&value<=D);
                    if(value)for(auto&v:t.rows)raw[(i*160+v.cell)*6+r]+=u128(value)*v.mass;
                    left-=value;
                }
                assert(!left&&!cnt);
            }
            assert(head==plan.size());
            Batch batch;
            for(int i=0;i<K;i++){
                batch.starts.push_back(batch.terms.size());
                for(int c=0;c<160;c++)for(int r=0;r<6;r++){
                    u128 val=u128(s.fixed[i][c])+(raw[(i*160+c)*6+r]+D-1)/D;
                    assert(val<=UINT64_MAX);
                    if(val)batch.terms.push_back({u64(val),c,r});
                }
            }
            batch.starts.push_back(batch.terms.size());
            batches.push_back(move(batch));
        }
    }
    u128 fee(Bill273& B){
        u128 paid=0;
        for(int c=0;c<160;c++)paid+=(cut[0][c]*B.P[c]+cut[1][c]*B.M[c])/Bank273::grid;
        u128 worst=0;
        for(int a=0;a<int(batches.size());a++){
            auto&h=batches[a];u128 q=0;
            for(int i=0;i<K;i++){
                u128 v[6]={};
                for(int j=h.starts[i];j<h.starts[i+1];j++){
                    auto&z=h.terms[j];v[z.r]+=u128(z.amount)*B.W[z.c][z.r];
                }
                int l=base.test(i)?2:6;
                if(l==2)for(int j=2;j<6;j++)v[j%2]+=v[j];
                u128 t=(i==pick?v[a]:*max_element(v,v+l));
                q+=(t+V-1)/V;
            }
            worst=max(worst,q);
        }
        return paid<=worst*Bill273::unit?0:paid-worst*Bill273::unit;
    }
};
int main(int argc,char**argv){
    ios::sync_with_stdio(false);
    assert(string(argv[1])=="run");
    int reps=stoi(argv[3]);assert(reps>0);
    vector<Fixed273> s(26);
    Bill273 src;src.read(argv[4]);
    for(int i=5;i<26;i++){
        Slice t;t.read(argv[2]+to_string(pp[i])+".tiny",true);
        assert(t.q==pp[i]);
        s[i].setup(t,src,(i==5?reps*2:i<=10?reps:reps/2));
    }
    if(getenv("TIMED"))cerr<<"setup "<<double(clock())/CLOCKS_PER_SEC<<"\n";
    for(int j=5;j<argc;j++){
        Bill273 fee;fee.read(argv[j]);
        u128 tot=0;for(int i=5;i<26;i++)tot+=s[i].fee(fee);
        cout<<argv[j]<<" "<<number(tot)<<endl;
    }
    if(getenv("TIMED"))cerr<<"end "<<double(clock())/CLOCKS_PER_SEC<<"\n";
}
