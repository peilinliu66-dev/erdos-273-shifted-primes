// The iteration proposes allocations only. Score the allocations by integer arithmetic.
#include <numeric>
#include <unordered_map>
#include <iomanip>
constexpr int MAXR=6;
#ifndef WIDTH
#define WIDTH 8
#endif
struct Mask {
    u64 v[WIDTH]={};
    int count()const{int z=0;for(auto u:v)z+=__builtin_popcountll(u);return z;}
    void set(int h){v[h/64]|=1ull<<(h%64);}
    bool test(int i)const{return v[i/64]>>(i%64)&1;}
    Mask& operator|=(const Mask& m){for(int i=0;i<WIDTH;i++)v[i]|=m.v[i];return *this;}
    Mask operator&(const Mask& m)const{Mask t;for(int i=0;i<WIDTH;i++)t.v[i]=v[i]&m.v[i];return t;}
    Mask operator~()const{Mask t;for(int i=0;i<WIDTH;i++)t.v[i]=~v[i];return t;}
    bool operator==(const Mask& m)const{for(int i=0;i<WIDTH;i++)if(v[i]!=m.v[i])return false;return true;}
};
struct Key{
    size_t operator()(const Mask& m)const{
        u64 z=1283;
        for(auto a:m.v)z=(z^a)*28971179ull+(z>>7);
        return z;
    }
};

struct Row273{
    vector<int> pos,end,quota,col;
    vector<double> mass;
    vector<u64> bill;
    vector<u128> rigid;
    static constexpr u64 D=1ull<<24;
    u128 accounting(const vector<float>& guess)const{
        vector<u128> f=rigid;
        for(int i=0;i<n;i++){
            u64 remaining=quota[i]*D;
            for(int j=pos[i];j<end[i];j++){
                // The kept amount also leaves enough room to finish in the suffix.
                double v=guess[j];assert(isfinite(v)&&0.<=v&&v<=1.);
                u64 t=min({u64(v*D+.5),D,remaining});
                u64 rest=u64(end[i]-j-1)*D;
                if(remaining>rest)t=max(t,remaining-rest);
                assert(t<=D&&t<=remaining);
                f[col[j]]+=u128(bill[i])*t;
                remaining-=t;
            }
            assert(!remaining);
        }
        u128 paid=0;
        for(int i=0;i<(int)start.size();i++){
            int a=start[i],b=a+len[i];
            if(i==pin){assert(chosen>=0&&chosen<len[i]);paid+=f[a+chosen];}
            else paid+=*max_element(f.begin()+a,f.begin()+b);
        }
        return (paid+D-1)/D;
    }
    vector<float> plan;
    int n=0,dim=0,mod=0; int pin=-1,chosen=-1;
    vector<int> start,len;
    vector<double> direct,pot;
    void init(int K,int g,const Mask& base){
        mod=g;
        for(int i=0;i<K;i++){
            start.push_back(dim);len.push_back((base.test(i))?2:g);dim+=len.back();
        }
        rigid.assign(dim,0);pot.assign(dim,0.);direct.assign(dim,0.);
    }
    void add(const Mask& mask,int r,int t,u64 price){
        double v=double(price)*1.e-19;
        int z=mask.count();
        assert(t<=z&&t>0);
        if(t<z){
            assert(col.size()+z<2000000000u);bill.push_back(price);pos.push_back(col.size());quota.push_back(t);mass.push_back(v);
        }
        for(int b=0;b<WIDTH;b++)for(u64 m=mask.v[b];m;m&=m-1){
            int u=64*b+__builtin_ctzll(m);
            int slot=start[u]+r%len[u];
            if(t==z){direct[slot]+=v;rigid[slot]+=u128(price)*D;}
            else{
                col.push_back(slot);
                pot[slot]+=v;
                plan.push_back(double(t)/z);
            }
        }
        if(t<z){end.push_back(col.size());n++;}
    }
    u128 eval(int reps,double step,vector<float>* proposal=nullptr){
        vector<double> x(dim),f(dim),u(dim),scl(dim),z(dim),avg(dim);
        for(int k=0;k<int(start.size());k++){
            int a=start[k],b=a+len[k];double mx=0.;
            for(int j=a;j<b;j++)mx=max(mx,pot[j]);
            for(int j=a;j<b;j++){
                scl[j]=step/max(mx,direct[j]*.3+1.e-35);
                scl[j]=step/max(mx,1.e-32+*max_element(direct.begin()+a,direct.begin()+b)*.3);
                x[j]=1./len[k];
            }
        }
        double lo=0.,up=1.e9,cur=0.;
        vector<float> best;
        for(int it=0;it<=reps;it++){
            f=direct;
            for(int i=0;i<n;i++)for(int j=pos[i];j<end[i];j++)f[col[j]]+=plan[j]*mass[i];
            cur=0.;
            for(int k=0;k<int(start.size());k++){
                int a=start[k],b=a+len[k];double q=*max_element(f.begin()+a,f.begin()+b);
                if(k==pin){
                    cur+=f[a+chosen];
                    for(int j=a;j<b;j++){
                        x[j]=avg[j]=double(j==a+chosen);z[j]=x[j]/step;
                    }
                    continue;
                }
                cur+=q;double ix[MAXR];int l=b-a;
                for(int j=a;j<b;j++)ix[j-a]=u[j]=x[j]+(f[j]-q)*scl[j];
                while(true){
                    double v=(accumulate(ix,ix+l,0.)-1.)/l;
                    int g=0;for(int j=0;j<l;j++)if(ix[j]>v)ix[g++]=ix[j];
                    if(g==l){
                        for(int j=a;j<b;j++){
                            double h=max(0.,u[j]-v);z[j]=(2*h-x[j])/step;x[j]=h;
                            avg[j]+=(h-avg[j])*2./(it+2.);
                        }
                        break;
                    }
                    l=g;assert(l>0);
                }
            }
            if(cur<up){best=plan;up=cur;}
            if(it==reps)break;
            for(int i=0;i<n;i++){
                int a=pos[i],b=end[i];
                double raw[64*WIDTH],sum=0.;
                for(int j=a;j<b;j++)sum+=raw[j-a]=plan[j]-z[col[j]];
                double m=(sum-quota[i])/(b-a),l=-1.-1./step,h=1.+1./step;
                for(int c=0;c<25;c++){
                    double w=0.;int act=0;
                    for(int j=0;j<b-a;j++){
                        double v=raw[j]-m;
                        w+=max(0.,min(1.,v));act+=(v>=0.&&v<=1.);
                    }
                    if(abs(w-quota[i])<1.e-10)break;
                    if(w>quota[i])l=m;else h=m;
                    double y=m+(w-quota[i])/act;
                    m=(l<y&&y<h)?y:(l+h)*.5;
                }
                for(int j=a;j<b;j++)plan[j]=max(0.,min(1.,raw[j-a]-m));
            }
        }
        assert(best.size()==plan.size());if(proposal)*proposal=best;return accounting(best);
    }
};

struct Bill273{
    int g=6;
    u64 W[160][6]={},P[160]={},M[160]={};
    static constexpr u64 unit=1000000000ULL;
    u128 saved=0;
    using Fees=array<u64,6>;
    unordered_map<Mask,Fees,Key> T[64*WIDTH+1];
    void read(const string& file){
        ifstream f(file);
        int dim;f>>dim;assert(f&&dim==g);
        for(int j=0;j<160;j++){
            u64 sums[2]={};
            for(int r=0;r<g;r++){
                u64 w;f>>w;assert(f&&w<=100000000000000ULL);
                W[j][r]=w;M[j]=max(M[j],w);sums[r&1]+=w;
            }
            P[j]=max(sums[0],sums[1]);
        }
    }
    void reset(){for(auto&t:T)t.clear();saved=0;}
    void add(const Mask& m,const Mask& base,int id,u64 B,u64 C,u64 delta,u64 div,u64 mass){
        if(!m.count()||mass==0)return;
        const u64 D=1000*div;
        const u64 b=1000*B,c=1000*C,fee=delta*div;
        const u64 y0=max(fee,b)-fee,y=max(fee,b+c)-fee;
        const u64 a=min(y0,D*(m&base).count()),h=min(y-y0,D*(m&~base).count());
        if(a+h==0)return;
        saved+=u128(mass)*((u128(P[id])*a+u128(M[id])*h)/D);
        u64 t=(a+h)/D,left=(a+h)%D;
        auto offer=[&](int n,u64 num){
            if(n==0||num==0)return;
            assert(n<=m.count());
            auto &val=T[n][m];
            for(int r=0;r<6;r++)if(W[id][r]){
                u64 x=ce(u128(mass)*W[id][r],unit);
                u64 price=ce(u128(x)*num,D);
                assert(val[r]<=UINT64_MAX-price);
                val[r]+=price;
            }
        };
        offer(t,D-left);offer(t+1,left);
    }
    u128 solve(int K,int q,const Mask& base,int reps,int pick){
        Row273 rows;rows.init(K,g,base);
        for(int i=1;i<=64*WIDTH;i++)for(auto &it:T[i]){
            auto& m=it.first;auto& val=it.second;
            for(int r=0;r<6;r++)if(val[r])rows.add(m,r,i,val[r]);
        }
        rows.pin=pick;
        auto orig=rows.plan;u128 worst=0;
        for(int a=0;a<(pick<0?1:rows.len[pick]);a++){
            rows.chosen=a;
            if(a)rows.plan=orig;
            u128 cost=rows.eval(reps,.38);
            worst=max(worst,cost);
        }
        return (saved<=worst*unit?0:saved-worst*unit);
    }
};
