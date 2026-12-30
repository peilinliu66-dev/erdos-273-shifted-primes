// Aggregate selected point payments before choosing W. File is regenerated from
// the rank enumeration. Each charge credit rounded down, each row rounded up.
struct Bank273 {
    static constexpr u64 grid=1000;
    struct Weight{int cell; u64 mass;};
    using Bundle=vector<Weight>;
    unordered_map<Mask,Bundle,Key> T[64*WIDTH+1];
    int g=6;
    u128 cut[2][160]={};
    string path;
    void read(const string& dir){path=dir;}
    void reset(){
        for(auto&v:T)v.clear();
        for(auto&v:cut) for(auto&x:v)x=0;
    }
    void add(const Mask& m,const Mask& base,int id,u64 B,u64 C,u64 delta,u64 div,u64 mass){
        if(!m.count()||!mass)return;
        const u64 D=1000*div,b=1000*B,c=1000*C,fee=delta*div;
        const u64 y0=max(fee,b)-fee,y=max(fee,b+c)-fee;
        const u64 a=min(y0,D*(m&base).count()),h=min(y-y0,D*(m&~base).count());
        if(a+h==0)return;
        cut[0][id]+=u128(mass)*a*grid/D;
        cut[1][id]+=u128(mass)*h*grid/D;
        int t=(a+h)/D;u64 left=(a+h)%D;
        auto offer=[&](int n,u64 num){
            if(n==0||num==0)return;
            assert(n<=m.count());
            auto& p=T[n][m];u64 amount=ce(u128(mass)*num*grid,D);
            for(auto& v:p)if(v.cell==id){
                assert(v.mass<=UINT64_MAX-amount);v.mass+=amount;return;
            }
            p.push_back({id,amount});
        };
        offer(t,D-left);offer(t+1,left);
    }
    u128 solve(int K,int q,const Mask& base,int reps,int pick){
        ofstream f(path+to_string(q)+".rack",ios::binary);
        auto emit=[&](auto& v){f.write((const char*)&v,sizeof v);};
        size_t len=0,col=0,nnz=0,sparse=0;
        for(auto& x:T)len+=x.size();
        emit(q);emit(K);emit(base);emit(pick);emit(cut);emit(len);
        for(int n=1;n<=K;n++)for(auto& p:T[n]){
            const auto& m=p.first;
            auto& a=p.second;
            int k=a.size();int z=m.count();nnz+=k;col+=z;
            sparse+=n<z?z:0;
            emit(n);emit(k);emit(m);
            for(auto& v:a){emit(v.cell);emit(v.mass);}
        }
        f.close();assert(f);
        cerr<<q<<" rows "<<len<<" coeff "<<nnz<<" idx "<<col<<" free "<<sparse<<"\n";
        return 0;
    }
};
